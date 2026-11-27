"""Flye's assembly graph (`assembly_graph.gfa`): edges, links between them, and each Flye contig
as a path of edges (`P` lines). Used to fill Hi-C scaffold gaps with small scaffolds.

The contigs in the map (YaHS scaffolds of purge_dups' output, for instance) are found on Flye's
contigs by their ends: the first and last kb of each contig (from the scaffold FASTA and the
YaHS AGP) are aligned with minimap2 to Flye's contigs, written from the GFA. Leaving a contig at
one end is leaving a Flye contig at a known point, so the graph gives, for every contig end,
the nearest other contig ends along it (bp of sequence in between, purge_dups' trimming
included; the path may pass through sequence purge_dups removed, such as the other haplotype).

A small scaffold fills a YaHS gap when its two ends lead, in the graph, to the two contigs on
either side of the gap: its start to one side and its end to the other (which also gives its
strand), and the two sides lead back to it. Two or more small scaffolds that fill one gap are
the two alleles of a bubble: one goes in, the others are its haplotigs.
"""
import collections
import os
import subprocess

from .graph import FLIP, Faidx, Layout
from .homology import find_tool

END_BP = 5000                      # sequence aligned at each contig end (past most shared repeat edges)
MARGIN, FLOOR_BP = 2.0, 10000      # a fill is unambiguous when other ends are 2x as far (10 kb at least)


class FlyeGraph:
    """Edges (length, depth), oriented links, Flye contigs as edge paths."""

    def __init__(self, path):
        self.path = str(path)
        self.length, self.depth, self.offset = {}, {}, {}
        self.adj = collections.defaultdict(set)        # (edge, o) -> {(edge, o)}
        self.paths = {}                                # Flye contig -> [(edge, o)]
        pos = 0
        with open(self.path, "rb") as f:
            for raw in f:
                t = raw[:2]
                if t == b"S\t":
                    c = raw.rstrip(b"\r\n").split(b"\t")
                    e = c[1].decode()
                    self.length[e] = len(c[2])
                    self.offset[e] = pos
                    for tag in c[3:]:
                        if tag.startswith(b"dp:i:"):
                            self.depth[e] = int(tag[5:])
                elif t == b"L\t":
                    c = raw.decode().rstrip("\r\n").split("\t")
                    self.adj[(c[1], c[2])].add((c[3], c[4]))
                    self.adj[(c[3], FLIP[c[4]])].add((c[1], FLIP[c[2]]))
                elif t == b"P\t":
                    c = raw.decode().split("\t")
                    self.paths[c[1]] = [(x[:-1], x[-1]) for x in c[2].split(",")]
                pos += len(raw)
        if not self.paths:
            raise ValueError(f"{self.path}: no P lines (Flye's contigs as paths of edges); is it Flye's assembly_graph.gfa?")

    def contig_length(self, ctg):
        return sum(self.length[e] for e, _ in self.paths[ctg])

    def write_contigs(self, out):
        """Flye's contigs as FASTA (edge sequences joined: Flye's links have no overlap)."""
        comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
        tmp = out + ".tmp"
        with open(self.path, "rb") as g, open(tmp, "w") as f:
            def seq(e):
                g.seek(self.offset[e])
                return g.readline().split(b"\t", 3)[2].decode()
            for ctg, es in self.paths.items():
                s = "".join(seq(e) if o == "+" else seq(e).translate(comp)[::-1] for e, o in es)
                f.write(f">{ctg}\n")
                for i in range(0, len(s), 100):
                    f.write(s[i:i + 100] + "\n")
        os.replace(tmp, out)

    def exit_node(self, ctg, o):
        """The oriented edge one leaves Flye contig `ctg` by, traversed in orientation `o`."""
        e, eo = self.paths[ctg][-1] if o == "+" else self.paths[ctg][0]
        return (e, eo) if o == "+" else (e, FLIP[eo])


def locate_ends(gr, layout, fasta, workdir, threads=4, minimap2=None):
    """Where each contig of `layout` (YaHS AGP) leaves Flye's contigs:
    {(contig, o): (flye contig, its orientation, bp of it past the contig end)}; leaving the
    contig in orientation o ('+': at its end, '-': at its start). Ends whose best two hits are
    equally good on different Flye contigs (repeats) are left out."""
    exe = find_tool("minimap2", minimap2)
    if exe is None:
        raise RuntimeError("minimap2 not found (needed to find the contigs on Flye's graph)")
    os.makedirs(workdir, exist_ok=True)
    ref = os.path.join(workdir, "flye_contigs.fa")
    if not os.path.exists(ref) or os.path.getmtime(ref) < os.path.getmtime(gr.path):
        gr.write_contigs(ref)
    fa = Faidx(fasta)
    q = os.path.join(workdir, "contig_ends.fa")
    with open(q, "w") as f:
        for c, p in layout.place.items():
            n = min(END_BP, p.end - p.start)
            s = fa.fetch(p.scaffold, p.start, p.end)
            if p.orient == "-":
                s = s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
            f.write(f">{c}|h\n{s[:n]}\n>{c}|t\n{s[-n:]}\n")
    paf = os.path.join(workdir, "contig_ends_vs_flye.paf")
    with open(paf + ".tmp", "w") as out:
        subprocess.run([exe, "-x", "asm5", "-c", "-N", "5", "-p", "0.9", "-t", str(threads), ref, q], stdout=out,
                       stderr=subprocess.DEVNULL, check=True)
    os.replace(paf + ".tmp", paf)
    hits = collections.defaultdict(list)
    with open(paf) as f:
        for line in f:
            c = line.split("\t")
            hits[c[0]].append((int(c[9]), c[5], int(c[6]), int(c[7]), int(c[8]), c[4], int(c[1]), int(c[2]), int(c[3])))
    out = {}
    for qn, hs in hits.items():
        c, side = qn.rsplit("|", 1)
        hs.sort(key=lambda h: -h[0])
        best = hs[0]
        same = [h for h in hs if h[0] == best[0] and h[1] != best[1]]
        stem = c.rsplit("_", 1)[0]
        if same:
            named = [h for h in [best] + same if h[1] == stem]
            if len(named) != 1:
                continue
            best = named[0]
        m, t, tlen, ts, te, strand, qlen, qs, qe = best
        if qe - qs < 0.8 * qlen or m < 0.9 * (qe - qs):     # most of the end, at assembly-level identity
            continue
        if side == "h":
            # the contig's first base on the Flye contig; leaving the contig at its start
            if strand == "+":
                out[(c, "-")] = (t, "-", max(0, ts - qs))
            else:
                out[(c, "-")] = (t, "+", max(0, tlen - (te + qs)))
        else:
            if strand == "+":
                out[(c, "+")] = (t, "+", max(0, tlen - (te + (qlen - qe))))
            else:
                out[(c, "+")] = (t, "-", max(0, ts - (qlen - qe)))
    return out


def EndGraph(gr, ends, limit=1_000_000):
    """Distances between contig ends along Flye's graph (an `endgraph.EndGraph`)."""
    from .endgraph import from_flye
    return from_flye(gr, ends, limit=limit)


def gap_fills(eg, layout, small):
    """Small scaffolds (names in `small`) whose ends the graph links to the two contigs on either
    side of a YaHS gap. Returns [dict(scaffold, left, right, gap_bp (scaffold bp after the left
    contig), pieces=[dict(name, strand, bp_left, bp_right, back, unique, alt_bp)])], `back`: both
    gap sides lead back to this piece (or to another piece of the same gap) first; `unique`: also,
    from the piece's two ends, any other contig end is at least MARGIN times as far; `alt_bp`: the
    nearest such other end."""
    def outer(sc):
        lst = layout.scaffolds[sc]
        a, b = layout.place[lst[0]], layout.place[lst[-1]]
        return (lst[0], FLIP[a.orient]), (lst[-1], b.orient)     # leaving at its start / its end

    first = lambda e: (lambda r: (r[0][1], r[0][2], r[0][0]) if r else None)(eg.nearest(*e))
    by_gap = collections.defaultdict(list)
    small = [s for s in small if s in layout.scaffolds]
    for s in small:
        h, t = outer(s)
        fh, ft = first(h), first(t)
        if fh is None or ft is None or fh[0] == ft[0]:
            continue
        ph, pt_ = layout.place.get(fh[0]), layout.place.get(ft[0])
        if ph is None or pt_ is None or ph.scaffold != pt_.scaffold or ph.scaffold in small:
            continue
        if abs(ph.k - pt_.k) != 1:
            continue
        L, R = (fh, ft) if ph.k < pt_.k else (ft, fh)
        pl, pr = layout.place[L[0]], layout.place[R[0]]
        # the left contig must be left by its end as laid out, the right one by its start
        if L[1] != pl.orient or R[1] != FLIP[pr.orient]:
            continue
        strand = "+" if L is fh else "-"
        by_gap[(pl.scaffold, L[0], R[0])].append(dict(name=s, strand=strand, bp_left=L[2], bp_right=R[2]))
    out = []
    for (sc, a, b), pieces in by_gap.items():
        names = {p["name"] for p in pieces}
        ra = eg.nearest(a, layout.place[a].orient) or []
        rb = eg.nearest(b, FLIP[layout.place[b].orient]) or []
        back = lambda r: bool(r) and layout.place[r[0][1]].scaffold in names
        # The nearest other contig end from each end of the piece: one about as near would be another
        # place for it. (Other ends near a gap side are not: a branch there that does not reach the
        # other side, like icParCrui scaffold_1417 beside scaffold_846, is another piece's question,
        # and from one side the other side of the gap is the path through the other allele.)
        alt = lambda r, ok: next((d for d, q, _ in r if not ok(q)), None)
        for p in pieces:
            h, t = outer(p["name"])
            alts_p = [alt(eg.nearest(*e) or [], lambda q: q in (a, b)) for e in (h, t)]
            p["back"] = back(ra) and back(rb)
            d = max(p["bp_left"], p["bp_right"])
            # unambiguous: both sides lead back to the gap's pieces, and from the piece's two ends any
            # other contig end is at least MARGIN times as far (with a floor for direct links)
            p["unique"] = p["back"] and all(x is None or x > MARGIN * max(d, FLOOR_BP) for x in alts_p)
            p["alt_bp"] = min((x for x in alts_p if x is not None), default=None)
        out.append(dict(scaffold=sc, left=a, right=b, gap_bp=layout.place[a].end, pieces=pieces))
    return out


def find_fills(gfa, agp, fasta, names, workdir, threads=4, minimap2=None, max_px=150, bp_per_pix=1.0,
               npix=None, limit=1_000_000, leave_out=(), keep=None):
    """`gap_fills` from the files, for the map's small scaffolds (under `max_px`, from `npix`
    {name: pixels}). Also returns counts for a log line. `leave_out`: scaffolds left out
    altogether (non-target sequence). `keep`: a dict that receives the layout and the end
    graph ('layout', 'eg') for further use."""
    lay = Layout([agp], names=set(names))
    for sc in [s_ for s_ in lay.scaffolds if s_ in set(leave_out)]:
        for c in lay.scaffolds.pop(sc):
            del lay.place[c]
    gr = FlyeGraph(gfa)
    ends = locate_ends(gr, lay, fasta, workdir, threads=threads, minimap2=minimap2)
    eg = EndGraph(gr, ends, limit=limit)
    small = {s for s in lay.scaffolds if npix is not None and 0 < npix.get(s, 0) < max_px}
    fills = gap_fills(eg, lay, small)
    info = dict(contig_ends=2 * len(lay.place), located=len(ends), fills=len(fills),
                bubbles=sum(1 for f in fills if len(f["pieces"]) > 1))
    if keep is not None:
        keep.update(layout=lay, eg=eg)
    return fills, info
