"""Long reads aligned to the assembly (`run --bam`): a coverage track when the map has none, and
how many haplotypes the reads show at two copies of one sequence.

Two copies A and B of a stretch in one assembly (the two sides of a gap, a scaffold end that is
another's other haplotype, a candidate haplotig and where its Hi-C line points) are either
  haplotypic   the two alleles of one locus: in a diploid each copy carries one haplotype;
  duplication  a segmental or tandem duplication the genome carries: each copy carries both;
  collapsed    more haplotypes than that at a copy: a collapsed repeat or paralog family.
Read depth alone often cannot tell (icLarUrsu scaffold_11 at 54.11 Mb: 849 kb on both sides of
the gap at 0.77% divergence, coverage 0.93 / 0.88; the curated haplotig overlap scaffold_16 /
scaffold_22 shows 0.93 / 0.91), so the reads are read at the bases where A and B differ
(copy sites), after Paraphase (PacBio: every read of every copy scored at the differences, copy
number = haplotypes) and Secphase (a read's place judged at the copy differences):

1. A is aligned to B (minimap2 asm20 --cs, the heaviest collinear chain); its SNVs are the copy
   sites. Sites within 5 bp of an indel, in clusters (3 within 10 bp: misaligned stretches)
   and, for ONT, next to homopolymers of 3 or more are dropped.
2. Every read aligned at A or B (primary and supplementary; any MAPQ, since near-identical
   copies score 0) votes at each copy site it covers: A's base or B's base. A read whose
   votes agree (80% ONT, 90% HiFi, at least 5 sites) carries A's or B's haplotype, wherever
   the aligner put it: a read misplaced at random between near-identical copies still counts
   for the right one. The haplotypes carrying each copy = reads of that kind per site over the
   haploid depth: the diploid depth of the assembly / 2 (`diploid_depth`, from depth peaks over
   windows of the whole assembly, or `--read-depth`; not the flanks of the pair, which in an
   assembly that still holds haplotigs are often haplotigs themselves: icLarUrsu). Copies of
   1 Mb or more are also classed per 500 kb window (part of a copy may be duplicated).
3. Heterozygous SNVs inside each copy (copy sites excluded) against the flanks at diploid depth:
   a copy holding one haplotype has none (beyond the error floor: about 8-11 per 10 kb with ONT
   R10 SUP reads on icLarUrsu); a duplicated copy holds both haplotypes and is as heterozygous
   as the flanks.

Thresholds follow the tools that use them: allele fraction for a het site >= 0.2 (HiFi) or
0.25 (ONT; Clair3 takes candidates from 0.08, NucFreq calls a second base from 0.1, Paraphase
0.11: these are candidate finders, a call needs more), base quality >= 20 (HiFi) or 15 (ONT;
Secphase uses BAQ 20 / 10, LongPhase 12), reads of mean quality >= 20 / 15 (the end of an ONT
run drops to Q10-15). Single-haplotype assemblies (single mode) only for now."""
import math
import os
import re
import subprocess
import tempfile
import threading
from dataclasses import dataclass

import numpy as np

PROFILES = {
    # min_bq: per-base quality at a site; min_read_q: mean read quality (error-probability mean);
    # agree: share of a read's copy-site votes for one copy; het_af: allele fraction of a het site;
    # homopolymer: drop sites next to runs this long (0: keep; ONT errors are homopolymer indels)
    # het_floor: het SNVs per 10 kb a single haplotype shows from read errors alone (ONT R10 SUP on
    # icLarUrsu: 6-11 inside haplotypic copies, against 37-156 in diploid sequence; HiFi: a guess)
    "ont": dict(min_bq=15, min_read_q=15.0, agree=0.8, het_af=0.25, homopolymer=3, het_floor=10.0),
    "hifi": dict(min_bq=20, min_read_q=20.0, agree=0.9, het_af=0.2, homopolymer=0, het_floor=2.0),
}
MIN_VOTES = 5            # copy sites a read must cover to be counted for a copy
MIN_SITES = 5            # copy sites a pair needs before the reads can tell the copies apart
HET_MIN_DEPTH = 8
HET_MIN_ALT = 3

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _CODE[ord(_b)] = _CODE[ord(_b.lower())] = _i
_COMP = str.maketrans("acgtACGT", "tgcaTGCA")


def _pysam():
    try:
        import pysam
    except ImportError:
        raise RuntimeError("--bam needs pysam: conda install -n pretext-autocurate -c bioconda pysam") from None
    return pysam


def open_bam(path, threads=1):
    """An indexed BAM/CRAM (pysam), or RuntimeError saying what is missing."""
    pysam = _pysam()
    if not os.path.exists(path):
        raise RuntimeError(f"{path} not found")
    b = pysam.AlignmentFile(path, threads=max(1, int(threads)))
    if not b.has_index():
        b.close()
        raise RuntimeError(f"{path} has no index: samtools index {path}")
    return b


def guess_read_type(path):
    """('ont' | 'hifi', why): from the aligner's preset or platform in the header, else from
    base qualities (HiFi reads are mostly Q30 and above, ONT simplex below)."""
    with open_bam(path) as b:
        hdr = b.header.to_dict()
        for pg in hdr.get("PG", []):
            cl = pg.get("CL", "")
            if re.search(r"(?:\s-[a-zA-Z]*x\s*|-x)(map-ont|lr:hq)(?![\w:])", cl):     # -x / -ax / -cx
                return "ont", "minimap2 preset in the BAM header"
            if re.search(r"(?:\s-[a-zA-Z]*x\s*|-x)(map-hifi|map-pb|lr:hqae)(?![\w:])", cl):
                return "hifi", "minimap2 preset in the BAM header"
        for rg in hdr.get("RG", []):
            pl = rg.get("PL", "").upper()
            if pl in ("ONT", "NANOPORE"):
                return "ont", "platform in the BAM header"
            if pl == "PACBIO":
                return "hifi", "platform in the BAM header"
        qs = []
        for r in b.fetch(until_eof=True):
            if r.is_secondary or r.query_qualities is None:
                continue
            qs.append(float(np.median(np.asarray(r.query_qualities))))
            if len(qs) >= 200:
                break
    if not qs:
        return "ont", "no base qualities in the BAM: ONT thresholds (the looser ones)"
    med = float(np.median(qs))
    return ("hifi" if med >= 30 else "ont"), f"median base quality {med:.0f}"


# --------------------------------------------------------------------------- coverage track

def coverage_track(path, pt, threads=4):
    """Mean read depth per map pixel (primary and supplementary alignments, any MAPQ, as the
    maps' own coverage tracks count), pixels placed by position in the whole assembly as
    PretextGraph places them (tracks.gap_track). Exact per pixel: the bases of each read in
    each pixel, from sorted read starts and ends (no per-base array)."""
    names, lens = list(pt.names), [int(x) for x in pt.scaffold_len_bp()]
    off, o = {}, 0
    for n, ln in zip(names, lens):
        off[n], o = o, o + ln
    starts, ends = [], []
    with open_bam(path, threads) as b:
        for n in b.references:
            if n not in off:
                continue
            s0, e0 = [], []
            for r in b.fetch(n):
                if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate:
                    continue
                s0.append(r.reference_start)
                e0.append(r.reference_end)
            if s0:
                starts.append(np.asarray(s0, dtype=np.int64) + off[n])
                ends.append(np.asarray(e0, dtype=np.int64) + off[n])
    npix, bpp = int(pt.npix), float(pt.bp_per_pix)
    if not starts:
        return np.zeros(npix), 0
    S, E = np.sort(np.concatenate(starts)), np.sort(np.concatenate(ends))
    ps, pe = np.concatenate([[0], np.cumsum(S)]), np.concatenate([[0], np.cumsum(E)])
    bnd = np.minimum(np.round(np.arange(npix + 1) * bpp).astype(np.int64), o)
    bnd[-1] = o
    cs, ce = np.searchsorted(S, bnd, "left"), np.searchsorted(E, bnd, "left")
    F = cs * bnd - ps[cs] - (ce * bnd - pe[ce])        # read bases before each boundary
    width = np.maximum(np.diff(bnd), 1)
    return np.diff(F) / width, len(S)


def write_coverage_bedgraph(pt, cov, path):
    """The per-pixel coverage as a bedgraph in scaffold coordinates (for PretextGraph), rounded to
    integers: PretextGraph misreads a decimal value (icParCrui: a depth of 202.03 stored as 8594;
    CLAWS gives it bedtools genomecov's integers)."""
    names, lens = list(pt.names), [int(x) for x in pt.scaffold_len_bp()]
    bpp = float(pt.bp_per_pix)
    o = 0
    with open(path, "w") as f:
        for n, ln in zip(names, lens):
            p = int(o / bpp)
            while p < len(cov):
                a, b = max(o, int(round(p * bpp))), min(o + ln, int(round((p + 1) * bpp)))
                if a >= o + ln:
                    break
                if b > a:
                    f.write(f"{n}\t{a - o}\t{b - o}\t{int(round(cov[p]))}\n")
                p += 1
            o += ln


# --------------------------------------------------------------------------- copy sites

@dataclass
class CopySites:
    """SNVs between copy A and copy B: pos_a / pos_b 0-based on each scaffold, base_a / base_b
    (0-3: ACGT) as read on each scaffold's forward strand."""
    a: tuple                  # (name, start, end): the chain's span on A
    b: tuple
    strand: str
    pos_a: np.ndarray
    pos_b: np.ndarray
    base_a: np.ndarray
    base_b: np.ndarray
    aligned_bp: int
    divergence: float


def _runs(codes):
    """Length of the run of identical bases each position belongs to."""
    n = len(codes)
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    brk = np.concatenate([[True], codes[1:] != codes[:-1]])
    ids = np.cumsum(brk) - 1
    return np.bincount(ids)[ids]


def _cs_walk(q0, q1, t0, strand, cs):
    """SNVs [(t, q, tbase, qbase)] and indel target positions of a minimap2 --cs string; q is
    the query position on its forward strand (counted down from q1 - 1 on '-'), qbase as in
    the cs string (the reverse complement on '-')."""
    snv, indel = [], []
    qi, ti = (q0 if strand == "+" else q1 - 1), t0
    step = 1 if strand == "+" else -1
    for m in re.finditer(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)|~[a-z]{2}(\d+)[a-z]{2}", cs):
        if m.group(1):
            k = int(m.group(1))
            qi, ti = qi + step * k, ti + k
        elif m.group(2):
            snv.append((ti, qi, m.group(2), m.group(3)))
            qi, ti = qi + step, ti + 1
        elif m.group(4):
            indel.append(ti)
            qi += step * len(m.group(4))
        elif m.group(5):
            indel.extend((ti, ti + len(m.group(5))))
            ti += len(m.group(5))
        else:                                   # intron (spliced presets only): skip the target
            ti += int(m.group(6))
    return snv, indel


def copy_sites(fa, A, B, strand, minimap2, homopolymer=0, max_gap=200_000, min_block=2000):
    """The copy sites of regions A and B ((name, start, end) each; B runs along A in `strand`):
    minimap2 asm20 of B against A, the heaviest collinear chain, its SNVs filtered as the
    module docstring says. None when nothing aligns in that strand."""
    from .overlap import _chain
    (an, a0, a1), (bn, b0, b1) = A, B
    aseq, bseq = fa.fetch(an, a0, a1), fa.fetch(bn, b0, b1)
    if not aseq or not bseq:
        return None
    with tempfile.TemporaryDirectory() as d:
        q, t = os.path.join(d, "q.fa"), os.path.join(d, "t.fa")
        with open(q, "w") as f:
            f.write(f">q\n{bseq}\n")
        with open(t, "w") as f:
            f.write(f">t\n{aseq}\n")
        r = subprocess.run([minimap2, "-x", "asm20", "-c", "--cs", "--secondary=no", "-t", "1", t, q],
                           capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"minimap2 failed: {r.stderr.strip()[-300:]}")
    bl = []
    for line in r.stdout.splitlines():
        c = line.split("\t")
        if len(c) < 12 or c[4] != strand or int(c[10]) < min_block:
            continue
        de = next((float(x[5:]) for x in c[12:] if x.startswith("de:f:")), float("nan"))
        cs = next((x[5:] for x in c[12:] if x.startswith("cs:Z:")), "")
        bl.append((int(c[2]), int(c[3]), int(c[7]), int(c[8]), int(c[10]), de, cs))
    chain, _ = _chain(bl, strand, max_gap)
    if not chain:
        return None
    snv, indel = [], []
    for q0, q1, t0, _, _, _, cs in chain:
        s_, i_ = _cs_walk(q0, q1, t0, strand, cs)
        snv += s_
        indel += i_
    w = sum(x[4] for x in chain)
    div = sum(x[4] * x[5] for x in chain) / w if w else float("nan")
    span_a = (an, a0 + min(x[2] for x in chain), a0 + max(x[3] for x in chain))
    span_b = (bn, b0 + min(x[0] for x in chain), b0 + max(x[1] for x in chain))
    empty = lambda: np.zeros(0, dtype=np.int64)
    if not snv:
        return CopySites(span_a, span_b, strand, empty(), empty(), empty(), empty(), w, div)
    snv.sort()
    t = np.array([x[0] for x in snv], dtype=np.int64)
    qq = np.array([x[1] for x in snv], dtype=np.int64)
    ta = _CODE[np.frombuffer("".join(x[2] for x in snv).encode(), np.uint8)]
    qs = "".join(x[3] for x in snv)
    qb = _CODE[np.frombuffer((qs if strand == "+" else qs.translate(_COMP)).encode(), np.uint8)]
    keep = (ta < 4) & (qb < 4) & (ta != qb)
    if indel:                                   # within 5 bp of an indel
        ind = np.sort(np.asarray(indel, dtype=np.int64))
        j = np.searchsorted(ind, t)
        near = np.minimum(np.abs(ind[np.minimum(j, len(ind) - 1)] - t), np.abs(ind[np.maximum(j - 1, 0)] - t))
        keep &= near > 5
    lo, hi = np.searchsorted(t, t - 5, "left"), np.searchsorted(t, t + 6, "left")
    keep &= (hi - lo) < 3                       # clusters: misaligned stretches
    if homopolymer:
        ra, rb = _runs(_CODE[np.frombuffer(aseq.encode(), np.uint8)]), _runs(_CODE[np.frombuffer(bseq.encode(), np.uint8)])
        nb_a = lambda x: np.maximum(np.maximum(ra[np.clip(x - 1, 0, len(ra) - 1)], ra[x]), ra[np.clip(x + 1, 0, len(ra) - 1)])
        nb_b = lambda x: np.maximum(np.maximum(rb[np.clip(x - 1, 0, len(rb) - 1)], rb[x]), rb[np.clip(x + 1, 0, len(rb) - 1)])
        keep &= (nb_a(t) < homopolymer) & (nb_b(qq) < homopolymer)
    return CopySites(span_a, span_b, strand, t[keep] + a0, qq[keep] + b0, ta[keep], qb[keep], w, div)


# --------------------------------------------------------------------------- reads

_ERR_P = np.power(10.0, -np.arange(256, dtype=np.float64) / 10.0)     # error probability of each Phred value


def _mean_q(q):
    """Mean read quality as sequencers report it: from the mean error probability. `q`: Phred
    values (a table lookup, not a power per base: this runs for every read fetched)."""
    return -10.0 * math.log10(max(float(np.mean(_ERR_P[q])), 1e-10))


def _blocks(read):
    """Aligned (M, =, X) blocks of a read: reference starts, query starts, lengths."""
    rs, qs, ln = [], [], []
    r, q = read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):
            rs.append(r)
            qs.append(q)
            ln.append(n)
            r += n
            q += n
        elif op in (1, 4):
            q += n
        elif op in (2, 3):
            r += n
    return np.asarray(rs, dtype=np.int64), np.asarray(qs, dtype=np.int64), np.asarray(ln, dtype=np.int64)


def _reads(bam, name, s, e, prof):
    """(read, bases 0-4, qualities, blocks) of the usable alignments over [s, e)."""
    for r in bam.fetch(name, max(0, s), e):
        if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate or not r.query_sequence:
            continue
        q = r.query_qualities
        q = np.full(r.query_length, 30, dtype=np.uint8) if q is None else np.frombuffer(q, dtype=np.uint8)
        if _mean_q(q) < prof["min_read_q"]:
            continue
        yield r, _CODE[np.frombuffer(r.query_sequence.encode(), np.uint8)], q, _blocks(r)


def _at(blocks, pos):
    """Query positions of reference positions `pos` (sorted) in a read; mask of those aligned."""
    rs, qs, ln = blocks
    if len(rs) == 0 or len(pos) == 0:
        return np.zeros(len(pos), dtype=bool), np.zeros(len(pos), dtype=np.int64)
    j = np.maximum(np.searchsorted(rs, pos, "right") - 1, 0)
    inside = (pos >= rs[j]) & (pos < rs[j] + ln[j])
    return inside, qs[j] + pos - rs[j]


def _votes(bam, name, pos, own, other, prof, out, tag):
    """Each read at copy `tag` ('a' / 'b') over sites `pos` (any order) whose bases are `own`
    here and `other` on the other copy: out[(read name, tag, start)] = (site indices, vote:
    +1 own copy's base, -1 the other copy's, 0 neither)."""
    if len(pos) == 0:
        return
    order = np.argsort(pos)
    sp = pos[order]
    for r, seq, q, bl in _reads(bam, name, int(sp[0]), int(sp[-1]) + 1, prof):
        lo, hi = np.searchsorted(sp, r.reference_start), np.searchsorted(sp, r.reference_end)
        if hi <= lo:
            continue
        idx = order[lo:hi]
        inside, qp = _at(bl, sp[lo:hi])
        ok = inside & (q[np.where(inside, qp, 0)] >= prof["min_bq"])
        idx, qp = idx[ok], qp[ok]
        if len(idx) == 0:
            continue
        base = seq[qp]
        v = np.where(base == own[idx], 1, np.where(base == other[idx], -1, 0)).astype(np.int8)
        out[(r.query_name, tag, r.reference_start)] = (idx, v)


@dataclass
class HetScan:
    sites: int                # candidate heterozygous SNVs (allele fraction, strands)
    callable_bp: int          # positions with depth >= HET_MIN_DEPTH (excluded ones not counted)
    depth: float              # median depth over the region's bases (N excluded)
    phased: int = 0           # of the candidates, those the reads link to a neighbouring candidate
    pos: object = None        # candidates: positions, reference and alternative bases (0-3)
    ref: object = None
    alt: object = None
    alleles: object = None    # {read key: (candidate indices, +1 alt / -1 ref / 0 other)}
    signs: object = None      # phase of each candidate in the largest linked block (+1 / -1, 0 outside)

    @property
    def per10kb(self):
        return 1e4 * self.sites / self.callable_bp if self.callable_bp >= 5000 else float("nan")

    @property
    def phased10kb(self):
        return 1e4 * self.phased / self.callable_bp if self.callable_bp >= 5000 else float("nan")


# Phasing (LongPhase's idea, simplified to a few Mb): two candidate het sites near each other are
# linked when the reads covering both carry their alleles together, nearly all "parallel" (ref with
# ref, alt with alt) or nearly all "crossed". A read error is not linked to anything, so counting
# only linked sites removes the error floor (ONT R10 SUP on icLarUrsu: 6-11 candidates per 10 kb
# inside one haplotype). LongPhase gives up on an edge at minor/major > 0.7; a site here needs one
# edge with minor <= 15% of >= 4 reads.
LINK_READS, LINK_MINOR, LINK_SPAN = 4, 0.15, 3


def _bases_at(bam, name, pos, prof):
    """{(read name, start): (indices into the sorted positions `pos`, base codes)} of the usable
    reads, bases of quality >= min_bq only."""
    out = {}
    if len(pos) == 0:
        return out
    for r, seq, q, bl in _reads(bam, name, int(pos[0]), int(pos[-1]) + 1, prof):
        lo, hi = np.searchsorted(pos, r.reference_start), np.searchsorted(pos, r.reference_end)
        if hi <= lo:
            continue
        inside, qp = _at(bl, pos[lo:hi])
        ok = inside & (q[np.where(inside, qp, 0)] >= prof["min_bq"])
        if ok.any():
            out[(r.query_name, r.reference_start)] = (np.arange(lo, hi)[ok], seq[qp[ok]])
    return out


KEEP_READS_BP = 2_000_000


def _bases_from(kept, pos, rel, ref):
    """_bases_at from het_scan's kept reads: `pos` the sorted sites, `rel` the same relative to
    the window (indices into `ref`)."""
    out = {}
    for key, r0, r1, rs, ln, dpos, dbase, low in kept:
        lo, hi = np.searchsorted(pos, r0), np.searchsorted(pos, r1)
        if hi <= lo:
            continue
        p = pos[lo:hi]
        j = np.maximum(np.searchsorted(rs, p, "right") - 1, 0)
        ok = (p >= rs[j]) & (p < rs[j] + ln[j])
        x = rel[lo:hi]
        if len(low):
            i = np.minimum(np.searchsorted(low, x), len(low) - 1)
            ok &= low[i] != x
        if not ok.any():
            continue
        base = ref[x].copy()
        if len(dpos):
            i = np.minimum(np.searchsorted(dpos, x), len(dpos) - 1)
            hit = dpos[i] == x
            base[hit] = dbase[i[hit]]
        out[key] = (np.arange(lo, hi)[ok], base[ok])
    return out


def _link(n, alleles):
    """Linkage between candidates up to LINK_SPAN apart: (linked mask, edges [(i, j, sign)])
    from {read: (indices, +1 / -1 / 0)}; sign +1 parallel, -1 crossed."""
    par = np.zeros((n, LINK_SPAN), dtype=np.int32)
    cro = np.zeros((n, LINK_SPAN), dtype=np.int32)
    for idx, v in alleles.values():
        m = v != 0
        idx, v = idx[m], v[m]
        for d in range(1, LINK_SPAN + 1):
            if len(idx) <= d:
                break
            off = idx[d:] - idx[:-d]
            ok = (off >= 1) & (off <= LINK_SPAN)
            i, o = idx[:-d][ok], off[ok] - 1
            same = (v[:-d] * v[d:])[ok] > 0
            par[i[same], o[same]] += 1             # a read's sites are distinct: no repeated pairs
            cro[i[~same], o[~same]] += 1
    tot = par + cro
    strong = (tot >= LINK_READS) & (np.minimum(par, cro) <= LINK_MINOR * tot)
    linked = np.zeros(n, dtype=bool)
    edges = []
    for o in range(LINK_SPAN):
        ii = np.nonzero(strong[:, o])[0]
        ii = ii[ii + o + 1 < n]
        linked[ii] = True
        linked[ii + o + 1] = True
        edges += [(int(i), int(i + o + 1), 1 if par[i, o] > cro[i, o] else -1) for i in ii]
    return linked, edges


def _block_signs(n, edges):
    """Phase (+1 / -1) of each candidate in the largest connected block of edges, 0 elsewhere."""
    adj = {}
    for i, j, sg in edges:
        adj.setdefault(i, []).append((j, sg))
        adj.setdefault(j, []).append((i, sg))
    sign, best = np.zeros(n, dtype=np.int8), None
    seen = set()
    for st in adj:
        if st in seen:
            continue
        comp, cur, stack = {st: 1}, [], [st]
        while stack:
            x = stack.pop()
            cur.append(x)
            for y, sg in adj[x]:
                if y not in comp:
                    comp[y] = comp[x] * sg
                    stack.append(y)
        seen |= set(comp)
        if best is None or len(comp) > len(best):
            best = comp
    for i, sg in (best or {}).items():
        sign[i] = sg
    return sign


def read_haplotype(idx, v, signs, agree=0.8):
    """+1 / -1: the phase block's haplotype a read's alleles follow (>= 2 sites, `agree` of them),
    else 0."""
    w = signs[idx] * v
    w = w[w != 0]
    if len(w) < 2:
        return 0
    f = float((w > 0).mean())
    return 1 if f >= agree else -1 if f <= 1 - agree else 0


def het_scan(bam, fa, name, s, e, prof, exclude=None, phase=True):
    """Heterozygous SNVs in [s, e) from the reads aligned there: candidates at depth >= 8, the
    second base in >= 3 reads at allele fraction het_af .. 1 - het_af (ONT: on both strands, not
    next to a homopolymer); with `phase`, those linked to a neighbour (`_link`) are counted as
    phased and the largest linked block's phases kept. `exclude`: positions not to count (copy
    sites, +-2 bp)."""
    s, e = max(0, int(s)), min(fa.length(name), int(e))
    L = e - s
    if L <= 0:
        return HetScan(0, 0, float("nan"))
    ref = _CODE[np.frombuffer(fa.fetch(name, s, e).encode(), np.uint8)]
    starts, ends = [], []                       # aligned blocks, for the depth (one bincount at the end)
    alt = np.zeros((L, 4, 2), dtype=np.uint16)
    # what phasing needs of each read, kept from this pass instead of fetching the reads again:
    # aligned blocks, bases unlike the reference and low-quality positions (regions over
    # KEEP_READS_BP fetch again)
    kept = [] if phase and L <= KEEP_READS_BP else None
    for r, seq, q, (rs, qs, ln) in _reads(bam, name, s, e, prof):
        if len(rs) == 0:
            continue
        cum = np.cumsum(ln) - ln
        k = np.arange(int(ln.sum()), dtype=np.int64)
        rpos, qpos = k + np.repeat(rs - cum, ln), k + np.repeat(qs - cum, ln)
        m = (rpos >= s) & (rpos < e)
        if not m.any():
            continue
        a0, a1 = np.clip(rs, s, e) - s, np.clip(rs + ln, s, e) - s
        starts.append(a0)
        ends.append(a1)
        rp, qp = rpos[m] - s, qpos[m]
        b = seq[qp]
        good = q[qp] >= prof["min_bq"]
        unlike = b != ref[rp]
        mm = unlike & (b < 4) & (ref[rp] < 4) & good
        if mm.any():
            alt[rp[mm], b[mm], int(r.is_reverse)] += 1     # a read's reference positions are distinct
        if kept is not None:
            d = unlike & good
            kept.append(((r.query_name, r.reference_start), r.reference_start, r.reference_end, rs, ln,
                         rp[d].astype(np.int32), b[d], rp[~good].astype(np.int32)))
    diff = np.zeros(L + 1, dtype=np.int64)
    if starts:
        diff += np.bincount(np.concatenate(starts), minlength=L + 1)
        diff -= np.bincount(np.concatenate(ends), minlength=L + 1)
    depth = np.cumsum(diff)[:L]
    tot = alt.sum(axis=2, dtype=np.int32)
    best = tot.argmax(axis=1)
    n_alt = tot[np.arange(L), best]
    af = n_alt / np.maximum(depth, 1)
    ok = depth >= HET_MIN_DEPTH
    if exclude is not None and len(exclude):
        x = np.asarray(exclude, dtype=np.int64) - s
        for d in range(-2, 3):
            y = x + d
            ok[y[(y >= 0) & (y < L)]] = False
    if prof["homopolymer"]:
        run = _runs(ref)
        nb = np.maximum(np.maximum(np.concatenate([[0], run[:-1]]), run), np.concatenate([run[1:], [0]]))
        ok &= nb < prof["homopolymer"]
    het = ok & (n_alt >= HET_MIN_ALT) & (af >= prof["het_af"]) & (af <= 1 - prof["het_af"])
    if prof["homopolymer"]:                     # ONT: the second base on both strands
        strands = alt[np.arange(L), best]
        het &= (strands[:, 0] > 0) & (strands[:, 1] > 0)
    real = ref < 4
    med = float(np.median(depth[real])) if real.any() else float("nan")
    hs = HetScan(int(het.sum()), int(ok.sum()), med)
    if hs.sites and phase:
        k = np.nonzero(het)[0]
        hs.pos, hs.ref, hs.alt = k + s, ref[k], best[k].astype(np.uint8)
        al = {}
        bases = _bases_from(kept, hs.pos, k, ref) if kept is not None else _bases_at(bam, name, hs.pos, prof)
        for key, (idx, b) in bases.items():
            al[key] = (idx, np.where(b == hs.alt[idx], 1, np.where(b == hs.ref[idx], -1, 0)).astype(np.int8))
        linked, edges = _link(len(k), al)
        hs.phased, hs.alleles, hs.signs = int(linked.sum()), al, _block_signs(len(k), edges)
    return hs


# --------------------------------------------------------------------------- the call

@dataclass
class ReadCall:
    """What the reads say about a pair of copies (see the module docstring)."""
    kind: str                 # haplotypic | duplication | collapsed | unclear | too_similar | no_reads
    sites: int = 0            # copy sites
    reads: int = 0            # reads voting at the copy sites
    hap_a: float = float("nan")    # haplotypes carrying copy A (reads with A's bases / haploid depth)
    hap_b: float = float("nan")
    misplaced: float = float("nan")  # of the reads that chose a copy, share aligned at the other one
    mixed: float = float("nan")      # share of reads with no clear majority
    het_a: float = float("nan")      # het SNVs per 10 kb inside each copy, and in the flanks
    het_b: float = float("nan")
    het_flank: float = float("nan")
    haploid: float = float("nan")    # haploid read depth (Reads.diploid() / ploidy)
    divergence: float = float("nan")
    windows: dict = None             # 500 kb windows along copy A by depth class: {class: n}
    phase: list = None               # Continuity at each copy end that opens onto diploid sequence
    why: str = ""

    def text(self):
        """Evidence text for a decision row."""
        if self.kind in ("no_reads", "too_similar"):
            return f"reads: {self.why}"
        het = lambda x: "n/a" if x != x else f"{x:.1f}"
        return (f"reads: {self.kind} ({self.why}; {self.sites} copy sites, {self.reads} reads, haplotypes carrying "
                f"each copy {self.hap_a:.1f} / {self.hap_b:.1f} at haploid depth {self.haploid:.0f}, "
                f"{self.misplaced:.0%} of placed reads aligned at the other copy, {self.mixed:.0%} mixed; phased het "
                f"SNVs per 10 kb {het(self.het_a)} / {het(self.het_b)}, diploid flanks {het(self.het_flank)}"
                + (f"; 500 kb windows: " + ", ".join(f"{n} {k}" for k, n in sorted(self.windows.items(), key=lambda x: -x[1]))
                   if self.windows else "")
                + "".join("; " + p.text() for p in (self.phase or [])) + ")")


def _depth_class(ha, hb, ploidy):
    """haplotypic / duplication / collapsed / unbalanced from the haplotypes at each copy."""
    if max(ha, hb) > ploidy + 0.6:
        return "collapsed"
    if 0.5 <= ha <= 1.5 and 0.5 <= hb <= 1.5:
        return "haplotypic"
    if 1.5 < ha <= ploidy + 0.6 and 1.5 < hb <= ploidy + 0.6:
        return "duplication"
    return "unbalanced"


def diploid_depth(bam, min_read_q=0.0, n=2000, win=10_000, dense_step=50_000, min_windows=300):
    """(depth, why): the read depth of ordinary diploid sequence in a single-haplotype assembly,
    from windows across the assembly. Window depths (log2) form peaks: diploid sequence, and in an
    assembly that still holds haplotigs a peak at half that depth (icLarUrsu: the flanks of several
    copies are themselves at haploid depth, so the flanks of one pair are no reference). The
    higher of two peaks a factor of 2 apart is diploid; otherwise the tallest peak. A sliced BAM
    leaves most windows empty: then windows every `dense_step` over every sequence. Only reads of
    mean quality >= `min_read_q` count, as in the haplotype counts (icLarUrsu: 84 with every read,
    69 without the reads under Q15 from the end of an ONT run)."""
    names, lens = list(bam.references), list(bam.lengths)

    def depth_at(name, a):
        tot = 0
        for r in bam.fetch(name, a, a + win):
            if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate:
                continue
            if min_read_q and r.query_qualities is not None and \
                    _mean_q(np.frombuffer(r.query_qualities, dtype=np.uint8)) < min_read_q:
                continue
            tot += min(r.reference_end, a + win) - max(r.reference_start, a)
        return tot / win

    big = [(nm, ln) for nm, ln in zip(names, lens) if ln >= 1_000_000] or list(zip(names, lens))
    G = sum(ln for _, ln in big)
    step = max(win, G // n)
    d = []
    for nm, ln in big:
        d += [depth_at(nm, a) for a in range(0, ln - win, step)]
    d = [x for x in d if x > 0]
    how = f"{len(d)} windows of {win // 1000} kb"
    if len(d) < min_windows:                     # sliced BAM: look everywhere, densely
        d, ds = [], max(win, min(dense_step, sum(lens) // (5 * min_windows)))
        for nm, ln in zip(names, lens):
            d += [x for x in (depth_at(nm, a) for a in range(0, max(ln - win, 1), ds)) if x > 0]
        how = f"{len(d)} windows of {win // 1000} kb with reads (sliced BAM)"
    if len(d) < 20:
        return float("nan"), "too few windows with reads"
    x = np.log2(np.asarray(d))
    bins = np.arange(x.min() - 0.1, x.max() + 0.15, 0.05)
    h, _ = np.histogram(x, bins)
    h = np.convolve(h, np.ones(5) / 5, mode="same")
    mid = (bins[:-1] + bins[1:]) / 2
    pk = [i for i in range(1, len(h) - 1) if h[i] >= h[i - 1] and h[i] > h[i + 1] and h[i] >= 0.1 * h.max()]
    top = max(pk, key=lambda i: h[i])
    up = [i for i in pk if abs(mid[i] - mid[top] - 1) <= 0.25 and h[i] >= 0.2 * h[top]]
    best = max(up, key=lambda i: h[i]) if up else top
    peaks = ", ".join(f"{2 ** mid[i]:.0f}" for i in sorted(pk, key=lambda i: -h[i])[:3])
    return float(2 ** mid[best]), f"{how}; depth peaks at {peaks}"


def _verdict(c, ploidy, floor=0.0):
    """Fill c.kind / c.why from the counts. Diploid single-haplotype assembly: one haplotype per
    copy is haplotypic, `ploidy` per copy a duplication, more a collapse. Heterozygosity is
    compared above the reads' error floor, and only against a background clearly above it."""
    ha, hb = c.hap_a, c.hap_b
    het_in = np.nanmax([c.het_a, c.het_b]) if not (c.het_a != c.het_a and c.het_b != c.het_b) else float("nan")
    bg = c.het_flank - floor
    ratio = max(het_in - floor, 0.0) / bg if c.het_flank == c.het_flank and bg >= 10 else float("nan")
    k = _depth_class(ha, hb, ploidy)
    if k == "collapsed":
        c.kind = "collapsed"
        c.why = f"a copy carries {max(ha, hb):.1f} haplotypes (more than the {ploidy} a duplication would)"
    elif k == "haplotypic":
        if ratio == ratio and ratio > 0.4:
            c.kind = "unclear"
            c.why = (f"one haplotype per copy by depth, but the copies are {ratio:.0%} as heterozygous as the "
                     f"flanks above the read error floor (a haplotypic copy has no het sites of its own)")
        else:
            c.kind = "haplotypic"
            c.why = "one haplotype per copy" + (f", the copies {ratio:.0%} as heterozygous as the flanks"
                                                  if ratio == ratio else "")
    elif k == "duplication":
        c.kind = "duplication"
        c.why = f"both haplotypes at each copy" + (f", the copies {ratio:.0%} as heterozygous as the flanks"
                                                   if ratio == ratio else "")
    else:
        c.kind = "unclear"
        c.why = f"unbalanced: {ha:.1f} and {hb:.1f} haplotypes"
    ph = c.phase or []
    allelic, same = [p for p in ph if p.kind == "allelic"], [p for p in ph if p.kind == "same"]
    if c.kind == "haplotypic":
        if same and not allelic:
            c.kind = "unclear"
            c.why += ("; but phasing shows both flank haplotypes going on into one copy (not two alleles of "
                      "one locus)")
        elif allelic:
            c.why += f"; shown by phasing across {len(allelic)} end(s)"
            if same:
                c.why += (f", but at {', '.join(f'{p.name} {p.bp / 1e6:.2f} Mb' for p in same)} both flank "
                          "haplotypes go on into one copy (the alleles part later than the copies' alignment starts)")
    elif c.kind == "duplication" and allelic and not same:
        c.why += "; but phasing shows the flank's two haplotypes going on into different copies"
    return c


@dataclass
class Continuity:
    """Phasing across one end of a copy (Reads.continuity): the diploid sequence past the end is
    phased into two haplotypes (h1, h2); the reads crossing the end carry copy A's or copy B's
    bases at the copy sites near it. allelic: one haplotype goes on into each copy (the copies are
    the two alleles of this locus); same: both go into one copy; else too few reads."""
    name: str
    bp: int
    copy: str                 # 'A' / 'B': whose end
    h1a: int = 0
    h1b: int = 0
    h2a: int = 0
    h2b: int = 0
    kind: str = "insufficient"

    def text(self):
        where = f"{self.name} {self.bp / 1e6:.2f} Mb (copy {self.copy}'s end)"
        if self.kind == "allelic":
            return (f"phased across {where}: the flank's two haplotypes go on into the two copies "
                    f"({self.h1a}+{self.h2b} / {self.h1b}+{self.h2a} reads: A,B / B,A)")
        if self.kind == "same":
            return (f"phased across {where}: both flank haplotypes go on into one copy "
                    f"(haplotype 1: {self.h1a} A, {self.h1b} B; haplotype 2: {self.h2a} A, {self.h2b} B)")
        return (f"phased across {where}: too few reads to tell (haplotype 1: {self.h1a} A, {self.h1b} B; "
                f"haplotype 2: {self.h2a} A, {self.h2b} B)")


def _classify_continuity(c, n=3, dom=4):
    if c.h1a >= n and c.h2b >= n and c.h1a >= dom * c.h1b and c.h2b >= dom * c.h2a:
        c.kind = "allelic"
    elif c.h1b >= n and c.h2a >= n and c.h1b >= dom * c.h1a and c.h2a >= dom * c.h2b:
        c.kind = "allelic"
        c.h1a, c.h1b, c.h2a, c.h2b = c.h2a, c.h2b, c.h1a, c.h1b          # report as h1 -> A
    elif ((c.h1a >= n and c.h1a >= dom * c.h1b and c.h2a >= n and c.h2a >= dom * c.h2b) or
          (c.h1b >= n and c.h1b >= dom * c.h1a and c.h2b >= n and c.h2b >= dom * c.h2a)):
        c.kind = "same"
    return c


class Reads:
    """The reads of one BAM against the assembly in `fasta` (graph.Faidx; None: junction
    counts only, no copies). Thread-safe: each thread opens the BAM once."""

    def __init__(self, bam, fasta, read_type="auto", minimap2=None, threads=4, ploidy=2, flank_bp=300_000,
                 read_depth=None, repeats=None):
        from .graph import Faidx
        from .homology import find_tool
        open_bam(bam).close()                       # fail early: pysam, file, index
        self.bam, self.threads, self.ploidy, self.flank_bp = bam, int(threads), ploidy, flank_bp
        self.fa = Faidx(fasta) if fasta else None
        if read_type in (None, "auto"):
            read_type, self.type_why = guess_read_type(bam)
        else:
            self.type_why = "given"
        self.read_type, self.prof = read_type, PROFILES[read_type]
        self.mm = find_tool("minimap2", minimap2) if fasta else None
        if fasta and self.mm is None:
            raise RuntimeError("--bam needs minimap2 (the copies are aligned to find where they differ)")
        self._local = threading.local()
        self._jcache = {}
        self._lock = threading.Lock()
        self._depth = (float(read_depth), "given") if read_depth else None
        self.mask = RepeatMask(repeats) if repeats else None     # unique anchors outside repeats

    def diploid(self):
        """(diploid read depth, how it was found): given, or diploid_depth() once."""
        with self._lock:
            if self._depth is None:
                self._depth = diploid_depth(self._bam(), self.prof["min_read_q"])
        return self._depth

    def _bam(self):
        b = getattr(self._local, "bam", None)
        if b is None:
            b = self._local.bam = open_bam(self.bam)
        return b

    def copies(self, A, B, strand):
        """ReadCall for copy A and copy B ((name, start, end), B along A in `strand`); `flanks`:
        Haplotypes are counted against diploid() / ploidy; the background heterozygosity comes from
        `flank_bp` next to the aligned copies (only stretches at diploid depth)."""
        bam, prof = self._bam(), self.prof
        if self.fa is None or self.mm is None:
            raise RuntimeError("copies need --fasta and minimap2")
        cs = copy_sites(self.fa, A, B, strand, self.mm, prof["homopolymer"])
        if cs is None:
            return ReadCall("too_similar", why="the two copies do not align in the expected orientation")
        c = ReadCall("unclear", sites=len(cs.pos_a), divergence=cs.divergence)
        D, _ = self.diploid()
        if D != D:
            c.kind, c.why = "no_reads", "no read depth for the assembly (give --read-depth)"
            return c
        c.haploid = D / self.ploidy
        # background heterozygosity from the flanks at diploid depth only (others may be haplotigs)
        flanks = flanks_around(self.fa, cs.a, cs.b, self.flank_bp)
        fl = [het_scan(bam, self.fa, n, s, e, prof) for n, s, e in flanks if e - s >= 20_000]
        fl = [f for f in fl if f.depth == f.depth and 0.75 * D <= f.depth <= 1.3 * D]
        cal = sum(f.callable_bp for f in fl)
        c.het_flank = 1e4 * sum(f.phased for f in fl) / cal if cal >= 20_000 else float("nan")
        if c.sites < MIN_SITES:
            c.kind = "too_similar"
            c.why = (f"the copies differ at {c.sites} usable sites over {cs.aligned_bp / 1e3:.0f} kb "
                     f"({cs.divergence:.2%} divergence): the reads cannot tell them apart")
            return c
        votes = {}
        _votes(bam, A[0], cs.pos_a, cs.base_a, cs.base_b, prof, votes, "a")
        _votes(bam, B[0], cs.pos_b, cs.base_b, cs.base_a, prof, votes, "b")
        n = len(cs.pos_a)
        car = {"a": np.zeros(n), "b": np.zeros(n)}        # reads carrying each copy's bases, per site
        placed = mis = mixed = used = 0
        for (_, tag, _), (idx, v) in votes.items():
            dec = v[v != 0]
            if len(dec) < MIN_VOTES:
                continue
            used += 1
            own = float((dec > 0).mean())
            if own >= prof["agree"]:
                kind = tag
            elif own <= 1 - prof["agree"]:
                kind = "b" if tag == "a" else "a"
            else:
                mixed += 1
                continue
            placed += 1
            mis += kind != tag
            car[kind][idx] += 1
        c.reads = used
        if used == 0:
            c.kind, c.why = "no_reads", "none at the copies"
            return c
        c.misplaced, c.mixed = mis / max(placed, 1), mixed / used
        c.hap_a, c.hap_b = float(np.median(car["a"])) / c.haploid, float(np.median(car["b"])) / c.haploid
        if cs.a[2] - cs.a[1] >= 1_000_000:           # long copies: by window too (part may be duplicated)
            w = {}
            for s0 in range(cs.a[1], cs.a[2], 500_000):
                m = (cs.pos_a >= s0) & (cs.pos_a < s0 + 500_000)
                if m.sum() >= 50:
                    k = _depth_class(float(np.median(car["a"][m])) / c.haploid,
                                     float(np.median(car["b"][m])) / c.haploid, self.ploidy)
                    w[k] = w.get(k, 0) + 1
            c.windows = w
        ha_scan = het_scan(bam, self.fa, *cs.a, prof, exclude=cs.pos_a)
        hb_scan = het_scan(bam, self.fa, *cs.b, prof, exclude=cs.pos_b)
        c.het_a, c.het_b = ha_scan.phased10kb, hb_scan.phased10kb
        c.phase = [self.continuity(cs, w, bp, d) for w, bp, d in self.copy_ends(cs)]
        return _verdict(c, self.ploidy, prof["het_floor"])

    def continuity(self, cs, which, bp, d, near=50_000, wd=60_000):
        """Continuity at the end `bp` of copy `which` ('a' / 'b' of CopySites cs); the diploid
        sequence lies from bp on (d = +1) or before it (d = -1). Copy sites within `near` of the end
        decide which copy a read carries (votes from both copies' alignments, by read name: a
        crossing read may align straight on through one copy or split); `wd` of diploid sequence
        past the end is phased (het_scan) and each read's haplotype read off its largest block."""
        bam, prof = self._bam(), self.prof
        name = (cs.a if which == "a" else cs.b)[0]
        mine = cs.pos_a if which == "a" else cs.pos_b
        out = Continuity(name, int(bp), which.upper())
        sel = np.nonzero(np.abs(mine - bp) <= near)[0]
        if len(sel) < MIN_SITES:
            return out
        votes = {}
        _votes(bam, cs.a[0], cs.pos_a[sel], cs.base_a[sel], cs.base_b[sel], prof, votes, "a")
        _votes(bam, cs.b[0], cs.pos_b[sel], cs.base_b[sel], cs.base_a[sel], prof, votes, "b")
        carry = {}                                   # read name -> [votes for A's base, for B's]
        for (rn, tag, _), (_, v) in votes.items():
            x = carry.setdefault(rn, [0, 0])
            own, oth = int((v > 0).sum()), int((v < 0).sum())
            x[0] += own if tag == "a" else oth
            x[1] += oth if tag == "a" else own
        lo, hi = (bp, bp + wd) if d > 0 else (bp - wd, bp)
        hs = het_scan(bam, self.fa, name, lo, hi, prof)
        if hs.signs is None or int((hs.signs != 0).sum()) < 5:
            return out
        hap = {}
        for (rn, _), (idx, v) in hs.alleles.items():
            h = read_haplotype(idx, v, hs.signs, prof["agree"])
            if h:
                hap.setdefault(rn, set()).add(h)
        for rn, hh in hap.items():
            if len(hh) != 1 or rn not in carry:
                continue
            na, nb = carry[rn]
            if na + nb < MIN_VOTES:
                continue
            f = na / (na + nb)
            k = "a" if f >= prof["agree"] else "b" if f <= 1 - prof["agree"] else None
            if k is None:
                continue
            h = next(iter(hh))
            attr = ("h1" if h > 0 else "h2") + k
            setattr(out, attr, getattr(out, attr) + 1)
        return _classify_continuity(out)

    def copy_ends(self, cs, wd=60_000):
        """The ends of the two aligned copies that open onto other sequence (not a scaffold end,
        not facing the other copy across a gap): [(which, bp, d)]."""
        out = []
        for which, (nm, a0, a1) in (("a", cs.a), ("b", cs.b)):
            other = cs.b if which == "a" else cs.a
            L = self.fa.length(nm)
            for bp, d in ((a0, -1), (a1, 1)):
                lo, hi = (bp - wd, bp) if d < 0 else (bp, bp + wd)
                if lo < 0 or hi > L:
                    continue
                if other[0] == nm and lo < other[2] + 1000 and hi > other[1] - 1000:
                    continue
                if "N" * 100 in self.fa.fetch(nm, lo, hi):   # a gap right there: nothing to phase across
                    continue
                out.append((which, bp, d))
        return out

    def many(self, jobs):
        """copies() for each (A, B, strand), `threads` at a time; a failure is a
        'unclear' call saying why."""
        from concurrent.futures import ThreadPoolExecutor

        def one(j):
            try:
                return self.copies(*j)
            except Exception as e:                  # one bad region must not stop the run
                return ReadCall("unclear", why=f"error: {e}")
        with ThreadPoolExecutor(max_workers=max(1, self.threads)) as ex:
            return list(ex.map(one, jobs))


def flanks_around(fa, A, B, bp):
    """Ordinary sequence next to two copies: `bp` before the first and after the last on each
    scaffold, away from both copies (a gap's two sides share one scaffold)."""
    out = []
    regs = sorted([A, B])
    for name in {A[0], B[0]}:
        rs = sorted(r for r in regs if r[0] == name)
        lo, hi = min(r[1] for r in rs), max(r[2] for r in rs)
        L = fa.length(name)
        if lo > 0:
            out.append((name, max(0, lo - bp), lo))
        if hi < L:
            out.append((name, hi, min(L, hi + bp)))
    return out


# --------------------------------------------------------------------------- joins

# Split reads across a junction (curator, 2026-11-24): curators are asked whether long reads
# support a join. A read supports joining end X of one piece to end Y of another when two
# consecutive alignments of it (in read order: primary, supplementary, from the SA tag) leave
# the first piece through X and enter the second through Y. Only unique alignments count as
# support: a read through a repeat shows the ends are compatible, not that they belong together.
JOIN_MAPQ = 20           # both alignments at least this MAPQ
JOIN_ANCHOR = 3000       # and at least this many reference bases each
JOIN_INNER = 50_000      # read bases between the two alignments (missing sequence at a gap)

_CIG = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass
class End:
    """A piece end: the sequence of the piece lies before `bp` ('t', its tail) or from `bp` on
    ('h', its head), 0-based on scaffold `name`; `tol`: how far an alignment end may be."""
    name: str
    bp: int
    side: str
    tol: int = 20_000


@dataclass
class Seg:
    name: str
    start: int                # 0-based reference [start, end)
    end: int
    strand: str
    q0: int                   # read bases [q0, q1) in the read's own (sequencing) orientation
    q1: int
    mapq: int

    def exit(self):
        """Where the read leaves this alignment, going forwards along the read: (side, bp)."""
        return ("t", self.end) if self.strand == "+" else ("h", self.start)

    def entry(self):
        return ("h", self.start) if self.strand == "+" else ("t", self.end)


def _seg(name, pos0, strand, ops, mapq):
    """A Seg from CIGAR ops [(char, n)] (clips included)."""
    lead = trail = aln = ref = 0
    seen = False
    for ch, n in ops:
        if ch in "SH":
            if seen:
                trail += n
            else:
                lead += n
        elif ch in "M=X":
            aln, ref, seen = aln + n, ref + n, True
        elif ch == "I":
            aln, seen = aln + n, True
        elif ch in "DN":
            ref, seen = ref + n, True
    tot = lead + aln + trail
    q0, q1 = (lead, lead + aln) if strand == "+" else (tot - lead - aln, tot - lead)
    return Seg(name, pos0, pos0 + ref, strand, q0, q1, int(mapq))


def read_segments(r):
    """Every alignment of read record `r` (itself and its SA tag), in read order."""
    segs = [_seg(r.reference_name, r.reference_start, "-" if r.is_reverse else "+",
                 [("MIDNSHP=X"[op], n) for op, n in r.cigartuples], r.mapping_quality)]
    if r.has_tag("SA"):
        for x in r.get_tag("SA").split(";"):
            if not x:
                continue
            nm, pos, st, cig, mq = x.split(",")[:5]
            segs.append(_seg(nm, int(pos) - 1, st, [(c, int(n)) for n, c in _CIG.findall(cig)], mq))
    return sorted(segs, key=lambda s: s.q0)


def _near(end, name, side_bp, any_side=False):
    side, bp = side_bp
    return end.name == name and (any_side or end.side == side) and abs(bp - end.bp) <= end.tol


class RepeatMask:
    """Repeat intervals of the assembly (a BED, e.g. Red's) for the long-read join counts. MAPQ
    is a property of a whole alignment: one that runs from unique sequence into a repeat keeps a
    high MAPQ from its unique part, while its repeat part may belong to another copy (curator,
    2026-11-26). With a mask a read is unique support only with `anchor` bp of non-repeat
    sequence aligned on each side of a point, or in each of its two split alignments."""

    def __init__(self, path):
        raw = {}
        with open(path) as f:
            for line in f:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c = line.split("\t")
                raw.setdefault(c[0], []).append((int(c[1]), int(c[2])))
        self.iv = {}
        for name, xs in raw.items():
            xs.sort()
            m = []
            for a, b in xs:
                if m and a <= m[-1][1]:
                    m[-1][1] = max(m[-1][1], b)
                else:
                    m.append([a, b])
            st = np.array([a for a, _ in m], dtype=np.int64)
            en = np.array([b for _, b in m], dtype=np.int64)
            self.iv[name] = (st, en, np.concatenate([[0], np.cumsum(en - st)]))
        self.path = path

    def _rep_below(self, name, x):
        """Repeat bp before position x (x may be an array)."""
        t = self.iv.get(name)
        if t is None:
            return np.zeros_like(x) if isinstance(x, np.ndarray) else 0
        st, en, cum = t
        k = np.searchsorted(st, x, "left")             # intervals starting before x
        over = np.where(k > 0, np.maximum(0, en[np.maximum(k - 1, 0)] - x), 0)
        return cum[k] - over

    def free(self, name, a, b):
        """Non-repeat bp in [a, b)."""
        return max(0, int((b - a) - (self._rep_below(name, b) - self._rep_below(name, a))))

    def reach(self, name, a, b, need, need_b=None):
        """(the first x with `need` non-repeat bp in [a, x), the last x with `need_b` (default
        `need`) in [x, b)); None when [a, b) holds fewer than the two together."""
        need_b = need if need_b is None else need_b
        F = lambda x: x - self._rep_below(name, x)
        fa, fb = F(a), F(b)
        if fb - fa < need + need_b:
            return None

        def inv(target):                                # least x in [a, b] with F(x) >= target
            lo, hi = a, b
            while lo < hi:
                mid = (lo + hi) // 2
                if F(mid) >= target:
                    hi = mid
                else:
                    lo = mid + 1
            return lo
        return inv(fa + need), inv(fb - need_b)


def _anchored(mask, name, a, b, need):
    """Unique-support length test for an alignment [a, b): `need` bp, of non-repeat sequence
    when there is a mask."""
    return (mask.free(name, a, b) if mask is not None else b - a) >= need


@dataclass
class JoinCount:
    unique: int = 0           # reads joining the two ends as laid out, both alignments unique
    weak: int = 0             # the same through a low-MAPQ or short alignment
    other: int = 0            # reads linking the two ends another way round
    straight: int = -1        # junctions as assembled: unique reads aligned straight across (-1: n/a)

    def text(self, assembled=False):
        if assembled:
            s = f"long reads: {self.straight} unique across in one alignment, {self.unique} split across as assembled"
        else:
            s = f"long reads: {self.unique} unique split read(s) join these ends this way"
        if self.weak:
            s += f", {self.weak} more through a repeat or a short alignment (compatible, not support)"
        if self.other:
            s += f", {self.other} link them another way round"
        return s


def join_count(bam, e1, e2, mapq=JOIN_MAPQ, anchor=JOIN_ANCHOR, inner=JOIN_INNER, mask=None):
    """JoinCount of the reads around end e1 whose consecutive alignments go from e1 to e2 (or
    e2 to e1), each counted once."""
    best = {}
    lo, hi = max(0, e1.bp - e1.tol - 1), e1.bp + e1.tol + 1
    for r in bam.fetch(e1.name, lo, hi):
        if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate or not r.has_tag("SA"):
            continue
        segs = read_segments(r)
        k = 0
        for s, t in zip(segs, segs[1:]):
            if t.q0 - s.q1 > inner:
                continue
            ex, en = s.exit(), t.entry()
            way = ((_near(e1, s.name, ex) and _near(e2, t.name, en)) or
                   (_near(e2, s.name, ex) and _near(e1, t.name, en)))
            if way:
                good = min(s.mapq, t.mapq) >= mapq and _anchored(mask, s.name, s.start, s.end, anchor) and \
                    _anchored(mask, t.name, t.start, t.end, anchor)
                k = max(k, 3 if good else 2)
            elif ((_near(e1, s.name, ex, True) and _near(e2, t.name, en, True)) or
                  (_near(e2, s.name, ex, True) and _near(e1, t.name, en, True))):
                k = max(k, 1)
        if k:
            best[r.query_name] = max(best.get(r.query_name, 0), k)
    v = list(best.values())
    return JoinCount(v.count(3), v.count(2), v.count(1))


JOIN_CLIP = 1000            # a read clipped by this much on a side goes on elsewhere there ...
JOIN_CLIPPED_ANCHOR = 10_000  # ... so on that side it must align this far past a point to count


def _span(r, name, anchor, mask=None):
    """(first, last) point a read alignment runs straight across, or None: `anchor` bp aligned
    (outside repeats with a mask) before the point and after it. On a side where the read is
    clipped (the rest of it aligns elsewhere) it needs JOIN_CLIPPED_ANCHOR: icLarUrsu scaffold_1
    at the 71.90 Mb gap, 47 reads with MAPQ 60 all end their alignment 3.6-3.7 kb past the gap,
    in a repeat, and go on elsewhere: a breakpoint, not reads across it."""
    cig = r.cigartuples or []
    clip = lambda op: op[1] if op[0] in (4, 5) else 0
    nl = JOIN_CLIPPED_ANCHOR if cig and clip(cig[0]) >= JOIN_CLIP else anchor
    nr = JOIN_CLIPPED_ANCHOR if cig and clip(cig[-1]) >= JOIN_CLIP else anchor
    if mask is not None:
        return mask.reach(name, r.reference_start, r.reference_end, nl, nr)
    x0, x1 = r.reference_start + nl, r.reference_end - nr
    return (x0, x1) if x1 >= x0 else None


def straight_count(bam, name, a, b, mapq=JOIN_MAPQ, anchor=JOIN_ANCHOR, mask=None):
    """Unique reads aligned in one piece from `anchor` bp before a to `anchor` bp after b (a
    gap [a, b), or a = b for a point)."""
    n, seen = 0, set()
    for r in bam.fetch(name, max(0, a - 1), b + 1):
        if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate or r.mapping_quality < mapq:
            continue
        sp = _span(r, name, anchor, mask)
        if sp is not None and sp[0] <= a and sp[1] >= b and r.query_name not in seen:
            seen.add(r.query_name)
            n += 1
    return n


def straight_min(bam, name, lo, hi, ref=150_000, step=1000, mapq=JOIN_MAPQ, anchor=JOIN_ANCHOR, mask=None):
    """(fewest unique reads aligned in one piece across a point of lo, lo + step, .. hi, that
    point, the median over the points within `ref` of the window). A cut placed by pixel is off
    the real junction by up to a pixel or so: away from it reads run straight across, at it (a
    chimeric contig) next to none do. The median is the local rate of such reads (icLarUrsu ONT:
    about 50 in diploid sequence at a depth of 66); not the most, which a collapsed repeat nearby
    inflates (78-114 around scaffold_13's inversion)."""
    xs = np.arange(max(0, lo - ref), hi + ref + 1, step)
    n = np.zeros(len(xs), dtype=np.int64)
    seen = set()
    for r in bam.fetch(name, max(0, xs[0] - anchor), xs[-1] + anchor):
        if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate or r.mapping_quality < mapq:
            continue
        key = (r.query_name, r.reference_start)
        if key in seen:
            continue
        seen.add(key)
        sp = _span(r, name, anchor, mask)
        if sp is None:
            continue
        a, b = np.searchsorted(xs, sp[0]), np.searchsorted(xs, sp[1], "right")
        if b > a:
            n[a:b] += 1
    near = np.flatnonzero((xs >= lo) & (xs <= hi))
    if len(near) == 0:
        return 0, lo, 0
    i = int(near[np.argmin(n[near])])
    return int(n[i]), int(xs[i]), int(np.median(n))


def snap_to_gap(fa, name, bp, side, win):
    """The base where a run of N within `win` of bp starts (for a tail) or ends (for a head),
    and whether one was found. A cut at a gap is placed by pixel; the gap is the real end."""
    if fa is None:
        return bp, False
    a = max(0, bp - win)
    best = None
    for m in re.finditer(r"[Nn]{10,}", fa.fetch(name, a, bp + win, upper=False)):
        x = a + (m.start() if side == "t" else m.end())
        if best is None or abs(x - bp) < abs(best - bp):
            best = x
    return (best, True) if best is not None else (bp, False)


def _join(self, e1, e2, masked=True):
    """JoinCount for ends e1, e2; `masked`: unique anchors outside the repeat mask (if any)."""
    mask = self.mask if masked else None
    key = (e1.name, e1.bp, e1.side, e1.tol, e2.name, e2.bp, e2.side, e2.tol, mask is not None)
    if key not in self._jcache:
        self._jcache[key] = join_count(self._bam(), e1, e2, mask=mask)
    return self._jcache[key]


def _across(self, name, a, b, masked=True):
    """JoinCount for an unbroken stretch [a, b) of one scaffold (a cut point or a gap): reads
    straight across and split as assembled."""
    mask = self.mask if masked else None
    key = ("across", name, a, b, mask is not None)
    if key not in self._jcache:
        c = join_count(self._bam(), End(name, a, "t", 5000), End(name, b, "h", 5000), mask=mask)
        c.straight = straight_count(self._bam(), name, a, b, mask=mask)
        self._jcache[key] = c
    return self._jcache[key]


def _straight_min(self, name, lo, hi, masked=True):
    mask = self.mask if masked else None
    key = ("smin", name, lo, hi, mask is not None)
    if key not in self._jcache:
        self._jcache[key] = straight_min(self._bam(), name, lo, hi, mask=mask)
    return self._jcache[key]


Reads.join = _join
Reads.across = _across
Reads.straight_min = _straight_min


def piece_end(reads, name, bp, side, length, px_bp):
    """An End for a layout piece end at pixel-derived `bp`: exact at a scaffold end, else snapped
    to a gap within 1.5 px, else tolerant by 1.5 px."""
    if bp <= 0 or bp >= length:
        return End(name, max(0, min(bp, length)), side, 20_000)
    win = int(1.5 * px_bp) + 1000
    x, ok = snap_to_gap(reads.fa, name, bp, side, win)
    return End(name, x, side, 20_000 if ok else max(20_000, win))


def write_junctions(reads, pt, st, path):
    """Every junction between consecutive pieces of one output scaffold in the layout of `st`,
    with the long reads that join it (a TSV); returns (junctions, those with no unique read)."""
    from .layout import build_layout
    lens = dict(zip(pt.names, (int(x) for x in pt.scaffold_len_bp())))
    bpp = float(pt.bp_per_pix)
    pieces = build_layout(pt, st)
    n = none = 0
    with open(path, "w") as f:
        f.write("out_scaffold\tleft\tright\tkind\tunique_reads\tweak_reads\tother_way\tstraight_reads\tevidence\n")
        for p, q in zip(pieces, pieces[1:]):
            if p.out_scaffold != q.out_scaffold:
                continue
            assembled = p.name == q.name and p.strand == q.strand and (
                q.start_bp == p.end_bp + 1 if p.strand == "+" else p.start_bp == q.end_bp + 1)
            desc = lambda x: f"{x.name}:{x.start_bp}-{x.end_bp}{x.strand}"
            if assembled:
                at = p.end_bp if p.strand == "+" else q.end_bp
                x, ok = snap_to_gap(reads.fa, p.name, at, "t", int(1.5 * bpp) + 1000)
                y = snap_to_gap(reads.fa, p.name, x, "h", 1000)[0] if ok else x
                c = reads.across(p.name, x, y)
            else:
                e1 = piece_end(reads, p.name, p.end_bp if p.strand == "+" else p.start_bp - 1,
                               "t" if p.strand == "+" else "h", lens[p.name], bpp)
                e2 = piece_end(reads, q.name, q.start_bp - 1 if q.strand == "+" else q.end_bp,
                               "h" if q.strand == "+" else "t", lens[q.name], bpp)
                c = reads.join(e1, e2)
            n += 1
            none += (c.straight if assembled else c.unique) <= 0 and c.unique <= 0
            f.write(f"{p.out_scaffold}\t{desc(p)}\t{desc(q)}\t{'as_assembled' if assembled else 'join'}\t{c.unique}\t"
                    f"{c.weak}\t{c.other}\t{'' if c.straight < 0 else c.straight}\t{c.text(assembled)}\n")
    return n, none


# --------------------------------------------------------------------------- where a copy ends

def _copy_end(self, name, edge, head, upto, w=250_000):
    """Where the reads along a scaffold, from `edge` inwards (a head: edge is its start; a tail:
    its end), stop showing one haplotype and show two: (bp from the edge, or None; windows as
    (bp from the edge, depth, het per 10 kb)).

    A window is diploid when its depth (reads >= the quality filter) is >= 0.8 of the diploid
    depth and its heterozygosity >= 2.5 x the error floor; the copy ends at the first of three
    diploid windows in a row (repeats make single windows noisy: icLarUrsu scaffold_14 8.50-8.75
    Mb at depth 81, 39 het per 10 kb inside one haplotype; and two in a row are not enough:
    5.25-5.75 Mb at depth 58 and 52 passed when the diploid depth estimate went from 67 to 65,
    moving the end 4 Mb from the real switch at 9.25 Mb). None when the first windows are
    already diploid (no single-haplotype stretch at the edge) or no switch within `upto`."""
    D, _ = self.diploid()
    bam, prof = self._bam(), self.prof
    L = self.fa.length(name)
    win = []
    for k in range(int(math.ceil(min(upto, L) / w))):
        a, b = (edge + k * w, min(L, edge + (k + 1) * w)) if head else (max(0, edge - (k + 1) * w), edge - k * w)
        if b - a < w // 2:
            break
        h = het_scan(bam, self.fa, name, a, b, prof)
        win.append((k * w, h.depth, h.phased10kb))
    dip = [d == d and h == h and d >= 0.8 * D and h >= 2.5 * prof["het_floor"] for _, d, h in win]
    if len(dip) < 4 or sum(dip[:4]) >= 2:
        return None, win
    for k in range(len(dip) - 2):
        if dip[k] and dip[k + 1] and dip[k + 2]:
            return win[k][0], win
    return None, win


Reads.copy_end = _copy_end
