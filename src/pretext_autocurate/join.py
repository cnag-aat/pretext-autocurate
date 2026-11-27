"""Joining and orienting chromosome-scale pieces from contact between their ends.

Two ends are joined when each is the other's best partner, the contact between their
terminal windows is at the level the map shows for truly adjacent sequence, and the next
best partner of either end is clearly weaker. An end carrying a telomere signal is a
chromosome end and is never joined (telomeres also cluster and share repeats, which gives
strong end-to-end contact between different chromosomes). The outermost pixels of each end
are skipped for the same reason.
"""
from dataclasses import dataclass, field
import itertools

import numpy as np


@dataclass
class Params:
    """Join thresholds; sizes in full-resolution pixels, scores as contact / expectation."""
    min_px: int = 150          # only pieces longer than this are joined here
    window: int = 100          # px of each end compared
    skip: int = 10             # outermost px ignored
    score_min: float = 0.6     # contact / expectation for adjacent ends
    margin: float = 0.8        # next best partner must be below this x the score
    tel_factor: float = 5.0    # telomeric end: track above this x its 99th percentile ...
    tel_floor: float = 50.0    # ... and above this value
    tel_px: int = 10           # px at each end searched for telomere signal


@dataclass
class Join:
    """A mutual-best end pair, accepted or not (reported either way)."""
    a: int                     # unit index in the (segmented) map
    a_end: str                 # 'h' (first pixel) or 't'
    b: int
    b_end: str
    score: float
    second: float              # best competing score of either end
    accepted: bool
    reason: str
    # the runners-up: (score, one of the two ends, the other end it would pair with instead)
    alts: list = field(default_factory=list)


def _window(pt, s, end, W, K):
    """Terminal window of unit `s` at end 'h'/'t': (first px, last px, reversed).

    Skips K px at the end and takes up to W px (at most half the unit). `reversed` is True
    for a tail, so index 0 of the window is always the pixel nearest the end.
    """
    a, L = int(pt.scaffold_start[s]), int(pt.scaffold_npix[s])
    W = max(1, min(W, L // 2 - K))
    return (a + K, a + K + W - 1, False) if end == "h" else (a + L - K - W, a + L - K - 1, True)


def end_score(pt, sg, x, y, W, K, g):
    """Contact between ends x and y ((unit, 'h'|'t')) relative to abutting sequence.

    Sums the block between the two terminal windows and divides by what the decay curve `g`
    predicts if the ends were joined: pixel i from one end and j from the other are then
    i + j + 1 + 2K px apart. About 1 for truly adjacent ends.
    """
    a0, a1, r1 = _window(pt, *x, W, K)
    b0, b1, r2 = _window(pt, *y, W, K)
    B = sg.block(a0, a1, b0, b1).astype(np.float64)
    i = np.arange(a1 - a0 + 1)
    j = np.arange(b1 - b0 + 1)
    i, j = (i[::-1] if r1 else i), (j[::-1] if r2 else j)
    expect = g[np.minimum(i[:, None] + j[None, :] + 1 + 2 * K, len(g) - 1)]
    return float(B.sum() / expect.sum())


def telomeric_ends(pt, units, p):
    """Set of (unit, 'h'|'t') ends whose first/last `tel_px` px carry a telomere peak.

    An end made by a cut (a piece of a SegmentedMap) shares its edge with the piece on the
    other side, so a telomere right at the cut would count for both. With the strand tracks
    the telomere goes to one side only: a head needs `telomere_5p` (a chromosome's left end),
    a tail `telomere_3p` (xgTylRafi scaffold_2 at 53.94 Mb: a 5p telomere starting the next
    piece kept the piece before it from joining). Original scaffold ends keep the strand-free
    test: it also stops joins made by subtelomeric contact between chromosome ends."""
    tel = pt.graphs.get("telomere")
    if tel is None:
        return set()
    # peak = well above the track's own 99th percentile (scale-free), with an absolute floor
    thr = max(p.tel_floor, p.tel_factor * float(np.percentile(tel, 99)))
    t5, t3 = pt.graphs.get("telomere_5p"), pt.graphs.get("telomere_3p")
    raw = getattr(pt, "pt", pt)                 # the uncut map behind a SegmentedMap
    so, n = raw.orig_scaffold, len(raw.orig_scaffold)
    out = set()
    for s in units:
        a, L = int(pt.scaffold_start[s]), int(pt.scaffold_npix[s])
        b = a + L - 1
        cut_h = t5 is not None and t3 is not None and a > 0 and so[a - 1] == so[a]
        cut_t = t5 is not None and t3 is not None and b + 1 < n and so[b + 1] == so[b]
        # a cut end's window takes in the pixel across the cut (a pixel spans tens of kb)
        if (t5[a - 1:a + p.tel_px].max() if cut_h else tel[a:a + p.tel_px].max()) >= thr:
            out.add((s, "h"))
        if (t3[b - p.tel_px + 1:b + 2].max() if cut_t else tel[a + L - p.tel_px:a + L].max()) >= thr:
            out.add((s, "t"))
    return out


def find_joins(pt, sg, params=None, ranked=None):
    """Returns (joins, chains). A chain is a list of (unit, reversed) in chromosome order.
    `ranked`: a dict filled with every end's three best partner ends, [(score, end)]."""
    p = params or Params()
    units = [int(s) for s in np.nonzero(pt.scaffold_npix > p.min_px)[0]]
    ends = [(s, e) for s in units for e in "ht"]
    g = sg.decay_long(2 * (p.window + p.skip) + 2)
    sc = {}                                     # symmetric end-pair scores, all pairs
    for x, y in itertools.combinations(ends, 2):
        if x[0] != y[0]:
            sc[(x, y)] = sc[(y, x)] = end_score(pt, sg, x, y, p.window, p.skip, g)
    best = {x: sorted(((sc[(x, y)], y) for y in ends if y[0] != x[0]), reverse=True)[:3] for x in ends}
    if ranked is not None:
        ranked.update(best)
    tel = telomeric_ends(pt, units, p)
    joins, link = [], {}
    for x in ends:
        if len(best[x]) < 2:
            continue
        (s1, y), (s2, _) = best[x][:2]
        # mutual best only, each pair once (x < y); far-below-threshold pairs not reported
        if not (best[y][0][1] == x and x < y) or s1 < 0.5 * p.score_min:
            continue
        second = max(s2, best[y][1][0])
        if x in tel or y in tel:
            ok, why = False, "an end carries a telomere signal: chromosome end, not joined"
        elif s1 < p.score_min:
            ok, why = False, "end-to-end contact below the level of adjacent sequence"
        elif second > p.margin * s1:
            ok, why = False, "another end fits almost as well: order unresolved"
        else:
            ok, why = True, "mutual best ends at the contact level of adjacent sequence"
        alts = sorted([(s2, x, best[x][1][1]), (best[y][1][0], y, best[y][1][1])], key=lambda t: -t[0])
        joins.append(Join(x[0], x[1], y[0], y[1], s1, second, ok, why, alts))
        if ok:
            link[x], link[y] = y, x
    # walk the paths
    chains, seen = [], set()
    other = {"h": "t", "t": "h"}

    def walk(s, enter):
        """Follow accepted links from unit `s`, entered at end `enter`; returns the chain."""
        chain = []
        while s not in seen:
            seen.add(s)
            chain.append((s, enter == "t"))            # entered at its tail: reversed
            nxt = link.get((s, other[enter]))
            if nxt is None:
                break
            s, enter = nxt
        return chain

    for s in units:                                    # start at free ends
        for e in "ht":
            if s not in seen and (s, e) not in link:
                chains.append(walk(s, e))
    for s in units:                                    # rings (all ends joined): open anywhere
        if s not in seen:
            chains.append(walk(s, "h"))
    out = []
    for ch in chains:                                  # keep the longest unit forward
        big = max(ch, key=lambda u: pt.scaffold_npix[u[0]])
        if big[1]:
            ch = [(s, not r) for s, r in reversed(ch)]
        out.append(ch)
    return joins, out
