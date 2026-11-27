"""Contig ends on an assembly graph, for Flye's graph and hifiasm's unitig graph alike: where the
graph goes from each end of the contigs in the map, which other contig ends it reaches first,
and what the end looks like when it reaches none (a tip, or a repeat hub).

A node is an oriented graph segment (Flye edge or hifiasm unitig). Each contig end is a start
node (the segment one leaves the contig by) plus the bp of that segment's contig past the end
(trimming); entering another contig at an end is reaching the reverse of its start node.
"""
import collections
import heapq

from .graph import FLIP

flip = lambda n: (n[0], FLIP[n[1]])


class EndGraph:
    """`starts`: {(contig, o): (node, bp)}: leaving contig `contig` in orientation o ('+': at
    its end, '-': at its start) is leaving `node`, `bp` of sequence past the contig's end.
    `adj`: {node: iterable of (next node, overlap bp)}; `length`: {segment: bp}; `depth`:
    {segment: read depth} (optional); `direct`: {(contig, o): [(contig, its exit o, overlap)]},
    contig links of their own (hifiasm's contig graph)."""

    def __init__(self, starts, adj, length, depth=None, limit=1_000_000, direct=None, group=None,
                 segments=None):
        """`group(contig)`: a label (the haplotype); only contigs of the same label are reached.
        `segments(contig)`: the graph segments that are the contig's own sequence (for `bubble`)."""
        self.starts, self.adj, self.length, self.limit = starts, adj, length, limit
        self.group, self.segments = group, segments
        self.depth = depth or {}
        self.direct = direct or {}
        self.entry = collections.defaultdict(list)        # node -> [(contig, its exit o, bp)]
        for (c, o), (n, rem) in starts.items():
            self.entry[flip(n)].append((c, o, rem))
        long_ = [(self.depth[s], L) for s, L in length.items() if s in self.depth and L >= 50000]
        self.typical_depth = _weighted_median(long_) if long_ else None
        self._cache = {}

    def nearest(self, c, o, want=4, keep=None, avoid=None):
        """The nearest other contig ends leaving contig c in orientation o: [(bp between, contig,
        the orientation one leaves that contig by at the end reached)], nearest first; None if
        the end is not on the graph. `keep(contig)` restricts the contigs counted; paths do not
        enter the segments in `avoid`."""
        key = (c, o, want)
        cacheable = keep is None and not avoid
        if cacheable and key in self._cache:
            return self._cache[key]
        if (c, o) not in self.starts:
            return None
        start, rem = self.starts[(c, o)]
        found, seen = [], {c}
        if self.group is not None:
            g0, keep0 = self.group(c), keep
            keep = (lambda q: self.group(q) == g0) if keep0 is None else (lambda q: self.group(q) == g0 and keep0(q))
        for d_, od, ov in self.direct.get((c, o), ()):
            if d_ not in seen and (keep is None or keep(d_)):
                seen.add(d_)
                found.append((-ov, d_, od))
        dist, pq = {start: 0}, [(0, start)]
        while pq and len(found) < want:
            d, x = heapq.heappop(pq)
            if d > dist.get(x, 1e18) or d > self.limit:
                continue
            for q, oq, remq in self.entry.get(x, ()):
                if q not in seen and (keep is None or keep(q)):
                    seen.add(q)
                    found.append((rem + d + remq, q, oq))
            step = 0 if x == start else self.length[x[0]]
            for m, ov in self.adj.get(x, ()):
                if avoid and m[0] in avoid:
                    continue
                nd = d + max(0, step - ov)
                if nd < dist.get(m, 1e18):
                    dist[m] = nd
                    heapq.heappush(pq, (nd, m))
        found.sort()
        if cacheable:
            self._cache[key] = found
        return found

    def bubble(self, L, R, xs):
        """Are contigs xs (a stretch) one branch of a bubble between contig ends L and R (each
        (contig, the orientation one leaves it by there))? The path from L to R that avoids the
        stretch's own segments: (bp, [contigs met on the way]) or None (no other path, or the
        segments are unknown)."""
        if self.segments is None:
            return None
        xs = set(xs)
        own = set().union(*(self.segments(x) for x in xs)) - self.segments(L[0]) - self.segments(R[0])
        if not own:
            return None
        r = self.nearest(*L, want=6, keep=lambda q: q not in xs, avoid=own)
        if not r:
            return None
        met = []
        for d, q, oq in r:
            if (q, oq) == R:
                return d, met
            met.append(q)
        return None

    def end_state(self, c, o):
        """'off' (not on the graph), 'tip' (the graph stops there), 'repeat' (it branches three
        ways or more, or runs into sequence at twice the typical depth or more), else 'open'."""
        if (c, o) not in self.starts:
            return "off"
        n, _ = self.starts[(c, o)]
        nxt = list(self.adj.get(n, ()))
        if not nxt and not self.direct.get((c, o)):
            return "tip"
        if len(nxt) >= 3:
            return "repeat"
        if self.typical_depth and any(self.depth.get(m[0], 0) >= 2 * self.typical_depth for m, _ in nxt):
            return "repeat"
        return "open"


def _weighted_median(pairs):
    pairs = sorted(pairs)
    half, acc = sum(w for _, w in pairs) / 2, 0
    for v, w in pairs:
        acc += w
        if acc >= half:
            return v
    return pairs[-1][0]


def from_flye(gr, ends, limit=1_000_000):
    """EndGraph of Flye's graph (`flye.FlyeGraph`) and the contig ends `flye.locate_ends` found."""
    starts = {k: (gr.exit_node(f, fo), rem) for k, (f, fo, rem) in ends.items()}
    adj = {n: [(m, 0) for m in v] for n, v in gr.adj.items()}
    # a contig's own segments: the edges of the Flye contig(s) its ends are on that no other Flye
    # contig uses (repeat edges shared between contigs are no one's own)
    uses = collections.Counter(e for p in gr.paths.values() for e in {e for e, _ in p})
    flye_of = collections.defaultdict(set)
    for (c, o), (f, fo, rem) in ends.items():
        flye_of[c].add(f)
    seg = lambda c: {e for f in flye_of.get(c, ()) for e, _ in gr.paths[f] if uses[e] == 1}
    return EndGraph(starts, adj, gr.length, gr.depth, limit=limit, segments=seg)


def from_hifiasm(layout, graph, utg, limit=1_000_000):
    """EndGraph of hifiasm's unitig graph (`graph.UnitigGraph`), contig ends placed by their
    outermost reads (`graph.Graph` from the contig GFAs' A lines), with the contig graph's own
    links as direct links. Contig ends reach only contigs of their own haplotype."""
    from .graph import _hap_of
    starts = {}
    for c in layout.place:
        for o in "+-":
            n = utg.end_node(graph, c, "t" if o == "+" else "h")
            if n is not None:
                starts[(c, o)] = (n if o == "+" else flip(n), 0)
    direct = {}
    for (c, o), v in graph.out.items():
        # leaving c in o enters d in od: that is d's end one leaves it by in FLIP[od]
        direct[(c, o)] = [(d, FLIP[od], ov) for d, od, ov in v]
    hap = {c: _hap_of(layout, c) for c in layout.place}
    return EndGraph(starts, utg.adj, utg.length, utg.depth, limit=limit, direct=direct,
                    group=lambda c: hap.get(c))
