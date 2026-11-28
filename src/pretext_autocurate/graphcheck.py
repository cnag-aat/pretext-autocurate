"""Junction check (`graph-check`): every join between two contigs in a layout, against an
assembly graph (Flye's or hifiasm's), with Hi-C contact where the graph disputes a join.

Layouts: the YaHS AGP the map was built from, and the layout any savestate gives (the tool's
or a curator's). A junction is a contig end next to another contig end, inside a chromosome
(painted) or an unpainted scaffold; pieces tagged aside (Haplotig, Unloc, ...) are skipped.

What the graph says about a junction (`graph` column):
  confirmed         the two ends are each other's nearest contig end along the graph
  via_piece         a path joins them, through a small contig in between (a gap fill or an allele)
  path_not_nearest  a path joins them, but another contig end comes first
  contradicted      no path within reach, and one end's nearest contig end is another one that
                    leads back to it, with nothing else as near (the graph joins it elsewhere)
  loop_piece        that other end is a small contig whose two ends both lead back here (a
                    repeat unit the assembly left out): no dispute
  piece_at_end      that other end is a small contig hanging there: no dispute (it may go here)
  tip / repeat      no path: the graph stops at an end, or branches into repeats there
  no_path           no path within reach otherwise
  off_graph         an end not found on the graph
  inside_contig     the layout cut inside a contig there: the graph has no contig end
For contradicted joins the Hi-C end contact of the join and of the graph's alternative are
compared: the alternative clearly stronger is a suggested rejoin, otherwise it is for review.
Joins of the input the layout broke, where the graph confirms them, are listed (`broken`), and
so are pairs of free ends (object ends) the graph joins unambiguously (`graph_join`).
"""
import collections

from .graph import FLIP, Layout

COLS = ["layout", "kind", "object", "object_mb", "left", "right", "graph", "graph_kb", "other", "other_at",
        "hic_join", "hic_other", "verdict", "note"]
HIC_SUGGEST = (2.0, 0.3)          # the alternative's contact: at least 2x the join's and 0.3


def _exit(c, o):
    return f"{c}{o}"


def input_junctions(layout):
    """Junctions of the YaHS AGP: [dict(object, pos_bp, left=(contig, exit o), right=(contig,
    exit o leaving it backwards))]."""
    out = []
    for sc, a, oa, b, ob, ge, gs in layout.neighbours():
        out.append(dict(object=sc, pos_bp=ge, left=(a, oa), right=(b, FLIP[ob]), cut=False))
    return out


def object_ends(layout):
    """Free ends of the YaHS scaffolds: [(object, (contig, exit o), object bp)]."""
    out = []
    for sc, lst in layout.scaffolds.items():
        a, b = layout.place[lst[0]], layout.place[lst[-1]]
        out += [(sc, (lst[0], FLIP[a.orient]), b.end), (sc, (lst[-1], b.orient), b.end)]
    return out


def state_layout(pt, st, layout):
    """The objects a savestate gives, as lists of contigs: [(object, [(contig, orientation,
    cut on its left, cut on its right, piece)])], chromosomes (runs of one paint id) first, then
    each unpainted piece. Pieces tagged aside are left out; contigs cut by a piece boundary
    belong to the piece holding most of them."""
    from .mapstate import MapState
    from .score import ASIDE
    ms = MapState(pt).replay(st.edits)
    paint, flags = dict(st.scaffs), dict(st.meta_flags)
    bpp = pt.bp_per_pix
    runs, cur, lone = [], None, []
    for i, c in enumerate(ms.contigs):
        if set(st.tag_names(flags.get(i, 0))) & ASIDE:
            continue
        name = pt.names[c.scaffold]
        # the piece's range from its pixels (start_coord is the first pixel in map order: the
        # high end of an inverted piece)
        px = ms.pix[c.start:c.start + c.length]
        s0 = int(pt.scaffold_start[c.scaffold])
        lo, hi = (int(px.min()) - s0) * bpp, (int(px.max()) - s0 + 1) * bpp
        ctgs = []
        for k in layout.scaffolds.get(name, []):
            p = layout.place[k]
            ov = min(p.end, hi) - max(p.start, lo)
            if ov <= 0 or ov < 0.5 * min(p.end - p.start, hi - lo):
                continue
            ctgs.append((k, p.orient, p.start < lo - 1.5 * bpp, p.end > hi + 1.5 * bpp, i))
        if c.inverted:
            ctgs = [(k, FLIP[o], r, l_, i) for k, o, l_, r, i in reversed(ctgs)]
        if not ctgs:
            continue
        sid = paint.get(i, 0)
        if not sid:
            lone.append((f"{name}:{int(lo)}-{int(hi)}", ctgs))
            continue
        if cur is None or cur[0] != sid:
            cur = (sid, [])
            runs.append(cur)
        cur[1].extend(ctgs)
    return [(f"chromosome_{sid}", ctgs) for sid, ctgs in runs] + lone


def layout_junctions(objs, layout):
    """Junctions and free ends of `state_layout` objects."""
    out, ends = [], []
    for obj, ctgs in objs:
        pos = 0
        for x, y in zip(ctgs, ctgs[1:]):
            pos += layout.place[x[0]].end - layout.place[x[0]].start
            out.append(dict(object=obj, pos_bp=pos, left=(x[0], x[1]), right=(y[0], FLIP[y[1]]),
                            cut=x[3] or y[2]))
        f, l_ = ctgs[0], ctgs[-1]
        size = sum(layout.place[k[0]].end - layout.place[k[0]].start for k in ctgs)
        if not f[2]:
            ends.append((obj, (f[0], FLIP[f[1]]), size))
        if not l_[3]:
            ends.append((obj, (l_[0], l_[1]), size))
    return out, ends


def classify(eg, L, R, margin=2.0, floor=10000, small=None):
    """What the graph says about the junction of contig ends L and R (each (contig, the
    orientation one leaves it by there)): dict(graph, bp, other=(side, (contig, o), bp)).
    `small(contig)`: a contig of a small scaffold; one that the graph puts at an end of the
    junction does not dispute it (`loop_piece`: both its ends lead back to that end, an
    unresolved repeat; `piece_at_end`: it hangs there)."""
    if L[0] == R[0]:
        return dict(graph="inside_contig", bp=None, other=None)
    ra, rb = eg.nearest(*L), eg.nearest(*R)
    if ra is None or rb is None:
        return dict(graph="off_graph", bp=None, other=None)
    dab = next((d for d, q, o in ra if (q, o) == R), None)
    dba = next((d for d, q, o in rb if (q, o) == L), None)
    d = dab if dab is not None else dba
    first = lambda r: (r[0][1], r[0][2]) if r else None
    if first(ra) == R and first(rb) == L:
        return dict(graph="confirmed", bp=d, other=None)
    if d is not None:
        side, r, far = (L, ra, R) if first(ra) != R else (R, rb, L)
        q, oq = first(r)
        r2 = eg.nearest(q, FLIP[oq])
        if r2 and r2[0][1] == far[0]:
            return dict(graph="via_piece", bp=d, other=(side, (q, oq), r[0][0]))
        return dict(graph="path_not_nearest", bp=d, other=(side, (q, oq), r[0][0]))
    pieces = []
    for side, r in ((L, ra), (R, rb)):
        if not r:
            continue
        dz, z, oz = r[0]
        unamb = len(r) == 1 or r[1][0] > margin * max(dz, floor)
        back = eg.nearest(z, oz)
        if not (unamb and back and (back[0][1], back[0][2]) == side):
            continue
        if small is None or not small(z):
            return dict(graph="contradicted", bp=None, other=(side, (z, oz), dz))
        far = eg.nearest(z, FLIP[oz])
        loop = bool(far) and (far[0][1], far[0][2]) == side
        pieces.append(dict(graph="loop_piece" if loop else "piece_at_end", bp=None, other=(side, (z, oz), dz)))
    if pieces:
        return pieces[0]
    st = {eg.end_state(*L), eg.end_state(*R)}
    return dict(graph="repeat" if "repeat" in st else "tip" if "tip" in st else "no_path", bp=None, other=None)


class HiC:
    """End contact between two contig ends on the map (allhaps' adjacency: contact over what
    adjacent sequence shows at those distances; 1 = as if adjacent)."""

    def __init__(self, pt, layout):
        from .allhaps.common import _signal
        self.pt, self.layout = pt, layout
        self.sg = _signal(pt)
        self.g = self.sg.decay_long(230)
        self.idx = {n: i for i, n in enumerate(pt.names)}

    def _range(self, c):
        p = self.layout.place[c]
        if p.scaffold not in self.idx:
            return None
        s, bpp = int(self.pt.scaffold_start[self.idx[p.scaffold]]), self.pt.bp_per_pix
        lo, hi = s + int(p.start // bpp), s + int((p.end - 1) // bpp)
        return (lo, hi) if hi - lo + 1 >= 2 else None

    def join(self, A, B):
        """Contact between leaving contig end A and entering contig end B (both given as
        (contig, the orientation one leaves it by there)); None for contigs under 2 px."""
        from .allhaps.arrange import _adjacency
        P, Q = self._range(A[0]), self._range(B[0])
        if P is None or Q is None:
            return None
        rP = A[1] != self.layout.place[A[0]].orient       # A's end is at the low pixel end
        rQ = B[1] == self.layout.place[B[0]].orient       # B's entry end is at the high pixel end
        return _adjacency(self.sg, self.g, P, rP, Q, rQ)


def check(eg, layout, juncs, hic=None, where=None, layout_name="", kind=None, ends=None, max_join_bp=300_000,
          min_object_bp=1_000_000, small=None):
    """Rows (COLS) for junctions `juncs` (input_junctions / layout_junctions); `kind(j)` names
    each ('yahs', 'new', 'broken'); `where(contig)`: where a contig is in this layout (text);
    `ends`: free ends [(object, end, object bp)] for graph_join rows (joins extending an object
    of at least `min_object_bp`)."""
    rows = []
    for j in juncs:
        L, R = j["left"], j["right"]
        k = kind(j) if kind else "yahs"
        c = dict(graph="inside_contig", bp=None, other=None) if j.get("cut") else classify(eg, L, R, small=small)
        row = dict(layout=layout_name, kind=k, object=j["object"], object_mb=round(j["pos_bp"] / 1e6, 3),
                   left=_exit(*L), right=_exit(R[0], FLIP[R[1]]), graph=c["graph"],
                   graph_kb="" if c["bp"] is None else round(c["bp"] / 1e3, 1), other="", other_at="",
                   hic_join="", hic_other="", verdict="", note="")
        if c["other"] is not None:
            side, (z, oz), dz = c["other"]
            row["other"] = f"{'left' if side == L else 'right'} end -> {z} ({dz / 1e3:.1f} kb)"
            row["other_at"] = where(z) if where else layout.place[z].scaffold
        v = c["graph"]
        if v == "confirmed":
            row["verdict"] = "review: the layout broke a join the graph confirms" if k == "broken" else "keep"
        elif v == "via_piece":
            row["verdict"] = "keep" if k != "broken" else "review: the layout broke a join the graph confirms"
            row["note"] = "a small contig fills the gap (or is an allele there)"
        elif v == "contradicted" and k != "broken":
            side, (z, oz), dz = c["other"]
            other_end = (z, oz)
            hj = hic.join(L, (R[0], R[1])) if hic else None
            ho = (hic.join(side, other_end) if side == L else hic.join(other_end, side)) if hic else None
            row["hic_join"] = "" if hj is None else round(hj, 2)
            row["hic_other"] = "" if ho is None else round(ho, 2)
            if hj is not None and ho is not None and ho >= HIC_SUGGEST[0] * hj and ho >= HIC_SUGGEST[1]:
                row["verdict"] = f"suggest: cut here, join {_exit(*side)} to {z} (graph and Hi-C agree)"
            elif ho is None or hj is None:
                row["verdict"] = "review: the graph joins this end elsewhere (too small for Hi-C)"
            else:
                row["verdict"] = "review: the graph joins this end elsewhere, Hi-C keeps the join"
        elif v in ("loop_piece", "piece_at_end"):
            row["verdict"] = "keep" if k != "broken" else ""
            row["note"] = ("a small contig whose two ends both lead back to this end (an unresolved repeat)"
                           if v == "loop_piece" else "a small contig hangs at this end (it may belong here)")
        elif v == "path_not_nearest":
            row["verdict"] = "keep" if k != "broken" else ""
            row["note"] = "a path joins them, but another contig end is nearer"
        else:
            row["verdict"] = "" if k == "broken" else "Hi-C only"
        if k == "broken" and not row["verdict"]:
            continue
        if k == "broken" and where:
            row["other_at"] = f"now {L[0]}: {where(L[0])}; {R[0]}: {where(R[0])}"
            # a contig taken out of the chromosome that is one branch of a bubble: popped, fine
            gone = [x for x in (L[0], R[0]) if where(x) == "aside or not placed"]
            if len(gone) == 2:
                continue                    # taken out together (a stretch set aside): no order lost
            if gone:
                # the stretch taken out: from the gone contig along the input scaffold, away from
                # the side still in place, up to the next contig in place
                x = gone[0]
                lst = layout.scaffolds[layout.place[x].scaffold]
                k, step = lst.index(x), (1 if x == R[0] else -1)
                stretch = []
                while 0 <= k < len(lst) and where(lst[k]) == "aside or not placed":
                    stretch.append(lst[k])
                    k += step
                b = None
                if 0 <= k < len(lst):
                    y = lst[k]
                    py = layout.place[y]
                    if step == 1:                   # L kept; round the stretch to y's start
                        b = eg.bubble(L, (y, FLIP[py.orient]), stretch)
                    else:                           # R kept; from y's end round to R
                        b = eg.bubble((y, py.orient), R, stretch)
                    bp = sum(layout.place[x_].end - layout.place[x_].start for x_ in stretch)
                    row["note"] = (f"{len(stretch)} contig(s), {bp / 1e3:.0f} kb, taken out ({', '.join(stretch[:3])}"
                                   f"{'...' if len(stretch) > 3 else ''})")
                    row["verdict"] = ("review: possible over-purge: the graph has no way round the contig(s) taken out "
                                      "(the only copy of that sequence)")
                else:
                    row["verdict"] = "review: the scaffold end beyond this join was taken out"
                if b is not None:
                    d, met = b
                    row["verdict"] = "ok: bubble popped"
                    row["note"] = (f"{', '.join(stretch[:3])}{'...' if len(stretch) > 3 else ''} taken out; the graph goes "
                                   f"round {'it' if len(stretch) == 1 else 'them'} ({d / 1e3:.1f} kb)" +
                                   (f" through {', '.join(met)} (the other allele is kept)" if met else
                                    " through sequence no contig in the map has (the other allele was purged, or both "
                                    "alleles share it)"))
        rows.append(row)
    if ends:
        free = {e: obj for obj, e, _ in ends}
        size = {obj: n for obj, _, n in ends}
        done = set()
        for obj, e, _ in ends:
            r = eg.nearest(*e)
            if not r or r[0][0] > max_join_bp:
                continue
            dz, z, oz = r[0]
            f = (z, oz)
            if f not in free or free[f] == obj or frozenset([e, f]) in done \
                    or max(size[obj], size[free[f]]) < min_object_bp:
                continue
            back = eg.nearest(*f)
            unamb = len(r) == 1 or r[1][0] > 2.0 * max(dz, 10000)
            if not back or (back[0][1], back[0][2]) != e or not unamb:
                continue
            done.add(frozenset([e, f]))
            h = hic.join(e, f) if hic else None
            rows.append(dict(layout=layout_name, kind="graph_join", object=obj, object_mb="", left=_exit(*e),
                             right=_exit(z, FLIP[oz]), graph="confirmed", graph_kb=round(dz / 1e3, 1),
                             other=free[f], other_at=where(z) if where else layout.place[z].scaffold,
                             hic_join="" if h is None else round(h, 2), hic_other="",
                             verdict=("suggest: join (graph and Hi-C agree)" if h is not None and h >= 0.3
                                      else "review: the graph joins these ends" + ("" if h is not None else " (too small for Hi-C)")),
                             note="free ends of two objects the graph joins, each the other's nearest"))
    return rows


def where_in(objs, layout):
    """{contig: 'object at x Mb'} for a state_layout."""
    out = {}
    for obj, ctgs in objs:
        pos = 0
        for k, *_ in ctgs:
            out[k] = f"{obj} {pos / 1e6:.2f} Mb"
            pos += layout.place[k].end - layout.place[k].start
    return out


def run(pt, eg, layout, states, hic=True, small_px=150):
    """Rows for the input layout and for each (name, SaveState) in `states`. Contigs of YaHS
    scaffolds under `small_px` pixels are small pieces (placement's limit)."""
    H = HiC(pt, layout) if hic else None
    sc_bp = {sc: layout.place[lst[-1]].end for sc, lst in layout.scaffolds.items()}
    small = lambda c: sc_bp[layout.place[c].scaffold] < small_px * pt.bp_per_pix
    rows = []
    inp = input_junctions(layout)
    yj = {frozenset([j["left"], j["right"]]) for j in inp}
    rows += check(eg, layout, inp, H, None, "input", ends=object_ends(layout), small=small)
    for name, st in states:
        objs = state_layout(pt, st, layout)
        juncs, ends = layout_junctions(objs, layout)
        made = {frozenset([j["left"], j["right"]]) for j in juncs}
        w = where_in(objs, layout)
        kind = lambda j: "yahs" if frozenset([j["left"], j["right"]]) in yj else "new"
        rows += check(eg, layout, juncs, H, lambda c: w.get(c, "not placed"), name, kind, ends, small=small)
        broken = [j for j in inp if frozenset([j["left"], j["right"]]) not in made]
        rows += check(eg, layout, broken, H, lambda c: w.get(c, "aside or not placed"), name, lambda j: "broken",
                      small=small)
    return rows


def write(rows, path):
    with open(path, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in COLS) + "\n")


def summary(rows):
    """Lines: per layout and kind, counts of each graph class and verdict."""
    out = []
    by = collections.defaultdict(collections.Counter)
    ver = collections.defaultdict(collections.Counter)
    for r in rows:
        by[(r["layout"], r["kind"])][r["graph"]] += 1
        v = r["verdict"].split(":")[0] if r["verdict"] else "-"
        ver[(r["layout"], r["kind"])][v] += 1
    for k in by:
        out.append(f"{k[0]} {k[1]}: {sum(by[k].values())}: " + ", ".join(f"{g} {n}" for g, n in by[k].most_common())
                   + " | " + ", ".join(f"{g} {n}" for g, n in ver[k].most_common()))
    return out


def load_graph(a, layout, pt_names):
    """EndGraph from the command's graph options (Flye: --flye-gfa with --fasta; hifiasm: --gfa
    and --utg-gfa)."""
    from . import endgraph
    if a.flye_gfa:
        from . import flye
        import os
        gr = flye.FlyeGraph(a.flye_gfa)
        ends = flye.locate_ends(gr, layout, a.fasta, os.path.join(a.work_dir, "flye"), threads=a.threads,
                                minimap2=a.minimap2)
        return endgraph.from_flye(gr, ends), f"Flye graph: {len(ends)} of {2 * len(layout.place)} contig ends on it"
    from .graph import Graph, UnitigGraph
    gr = Graph(a.gfa)
    utg = UnitigGraph(a.utg_gfa)
    eg = endgraph.from_hifiasm(layout, gr, utg)
    return eg, f"hifiasm unitig graph: {len(eg.starts)} of {2 * len(layout.place)} contig ends on it"


def cmd(a):
    """`graph-check`."""
    import os
    import sys
    from . import Pretext, SaveState
    if bool(a.flye_gfa) == bool(a.gfa):
        sys.exit("error: give --flye-gfa (with --fasta) or --gfa with --utg-gfa")
    if a.flye_gfa and not a.fasta:
        sys.exit("error: --flye-gfa needs --fasta (the scaffolds of the map, to find the contigs on Flye's graph)")
    if a.gfa and not a.utg_gfa:
        sys.exit("error: --gfa needs --utg-gfa (the unitig graph the contig ends are placed on)")
    pt = Pretext(a.map, load_graphs=False)
    layout = Layout(a.yahs_agp, names=set(pt.names))
    if a.contaminants:
        # non-target sequence is left out altogether: no junctions, and not a partner on the graph
        from .contam import read_list
        bad = set(read_list(a.contaminants))
        for sc in [s for s in layout.scaffolds if s in bad]:
            for c in layout.scaffolds.pop(sc):
                del layout.place[c]
        print(f"left out {len(bad & set(pt.names))} non-target scaffold(s) from {a.contaminants}", file=sys.stderr)
    a.work_dir = a.work_dir or os.path.join(os.path.dirname(a.out) or ".", "work")
    eg, msg = load_graph(a, layout, pt.names)
    print(msg, file=sys.stderr)
    states = [(os.path.basename(s), SaveState.load(s)) for s in a.savestate]
    rows = run(pt, eg, layout, states, hic=not a.no_hic)
    write(rows, a.out)
    for line in summary(rows):
        print(line)
    print(f"{len(rows)} rows in {a.out}", file=sys.stderr)


class GraphView:
    """What `run` takes from the graph, worked out once per run (all levels): the class of every
    YaHS join by its gap pixel, the bubble test for a stretch, and joins between free scaffold
    ends the graph makes (each the other's nearest, unambiguously)."""

    def __init__(self, pt, eg, layout, small_px=150, max_join_bp=300_000, min_object_bp=1_000_000):
        self.pt, self.eg, self.layout = pt, eg, layout
        self.max_join_bp, self.min_object_bp = max_join_bp, min_object_bp
        idx = {n: i for i, n in enumerate(pt.names)}
        bpp = pt.bp_per_pix
        sc_bp = {sc: layout.place[lst[-1]].end for sc, lst in layout.scaffolds.items()}
        small = lambda c: sc_bp[layout.place[c].scaffold] < small_px * bpp
        self.at = {}                                     # gap pixel -> (class, junction)
        for j in input_junctions(layout):
            p = layout.place[j["left"][0]]
            if p.scaffold not in idx:
                continue
            q = int(pt.scaffold_start[idx[p.scaffold]] + (p.end - 1) // bpp)
            self.at[q] = (classify(eg, j["left"], j["right"], small=small), j)
        self.free_joins = []
        ends = object_ends(layout)
        free = {e: sc for sc, e, _ in ends}
        done = set()
        for sc, e, n in ends:
            r = eg.nearest(*e)
            if not r or r[0][0] > max_join_bp:
                continue
            dz, z, oz = r[0]
            f = (z, oz)
            if f not in free or free[f] == sc or frozenset([e, f]) in done:
                continue
            if max(n, sc_bp[free[f]]) < min_object_bp:
                continue
            back = eg.nearest(*f)
            unamb = len(r) == 1 or r[1][0] > 2.0 * max(dz, 10000)
            if not back or (back[0][1], back[0][2]) != e or not unamb:
                continue
            done.add(frozenset([e, f]))
            self.free_joins.append(dict(a=sc, a_end=self._end(sc, e), b=free[f], b_end=self._end(free[f], f),
                                        bp=dz, ends=(e, f)))

    def exit_at(self, scaffold, bp, end, tol):
        """The contig exit at a piece end of YaHS scaffold `scaffold`: end h (the piece starts at
        `bp`; leaving its first contig backwards) or t (it ends at `bp`). None unless a contig
        boundary lies within `tol` bp (a cut inside a contig has no graph end)."""
        best = None
        for c in self.layout.scaffolds.get(scaffold, []):
            p = self.layout.place[c]
            d = abs((p.start if end == "h" else p.end) - bp)
            if d <= tol and (best is None or d < best[0]):
                best = (d, c)
        if best is None:
            return None
        o = self.layout.place[best[1]].orient
        return (best[1], FLIP[o] if end == "h" else o)

    def mate(self, e, margin=2.0, floor=10_000):
        """(bp between, exit) of the contig end the graph joins exit `e` to: each the other's
        nearest, within max_join_bp, and unambiguous from both (the next end at least `margin`
        times as far, `floor` bp at least). None otherwise."""
        r = self.eg.nearest(*e)
        if not r or r[0][0] > self.max_join_bp or (len(r) > 1 and r[1][0] <= margin * max(r[0][0], floor)):
            return None
        f = (r[0][1], r[0][2])
        back = self.eg.nearest(*f)
        if not back or (back[0][1], back[0][2]) != tuple(e) or \
                (len(back) > 1 and back[1][0] <= margin * max(back[0][0], floor)):
            return None
        return r[0][0], f

    def _end(self, sc, e):
        """'h' or 't': which end of YaHS scaffold sc the contig exit e is."""
        lst = self.layout.scaffolds[sc]
        return "h" if e[0] == lst[0] and e[1] == FLIP[self.layout.place[lst[0]].orient] else "t"

    def junction(self, q, tol=1):
        """(class dict, junction) of the YaHS join whose gap is at pixel q (within tol), or None."""
        for d in sorted(range(-tol, tol + 1), key=abs):
            if q + d in self.at:
                return self.at[q + d]
        return None

    def holds(self, q):
        """Text if the graph holds the join at pixel q together (confirmed, or through a small
        contig), else None."""
        x = self.junction(q)
        if x is None or x[0]["graph"] not in ("confirmed", "via_piece"):
            return None
        c, j = x
        kb = "" if c["bp"] is None else f", {c['bp'] / 1e3:.1f} kb between"
        return (f"the assembly graph joins {j['left'][0]} and {j['right'][0]} here"
                + (" directly" if c["graph"] == "confirmed" else f" through {c['other'][1][0]}") + kb)

    def confirmed(self, q):
        x = self.junction(q)
        return x is not None and x[0]["graph"] == "confirmed"

    def way_round(self, scaffold, bp0, bp1):
        """For a stretch of YaHS scaffold `scaffold` (bp0-bp1, from the map: pixel precision):
        ('round', bp, contigs met) if the graph goes round its contigs, ('none', None, []) if it
        cannot, None if the graph cannot tell (no contig on either side, or segments unknown)."""
        lst = self.layout.scaffolds.get(scaffold)
        if not lst:
            return None
        P = self.layout.place
        tol = 1.5 * self.pt.bp_per_pix
        ks = [k for k, c in enumerate(lst) if P[c].start >= bp0 - tol and P[c].end <= bp1 + tol]
        if not ks or ks[0] == 0 or ks[-1] == len(lst) - 1:
            return None
        a, b = lst[ks[0] - 1], lst[ks[-1] + 1]
        stretch = [lst[k] for k in ks]
        if self.eg.segments is None or not any(self.eg.segments(c) for c in stretch):
            return None
        r = self.eg.bubble((a, P[a].orient), (b, FLIP[P[b].orient]), stretch)
        if r is None:
            return ("none", None, [])
        return ("round", r[0], r[1])
