"""Long reads at two copies (reads.py): a toy primary assembly with copy A, a gap and copy B,
reads simulated from two haplotypes and aligned with minimap2, then counted.

  haplotypic   haplotype 1 carries A, haplotype 2 carries B (the gap is a bubble assembled
               twice): one haplotype per copy, no het sites inside the copies;
  duplication  both haplotypes carry A and B (a tandem duplication), with het SNVs in each:
               two haplotypes per copy;
  collapsed    both haplotypes carry A, B and two more copies of B: B holds four.
"""
import os
import random
import subprocess
import tempfile
import unittest

import numpy as np

from pretext_autocurate.homology import find_tool

try:
    import pysam
except ImportError:
    pysam = None

MM = find_tool("minimap2")


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(rng, s, rate):
    """SNVs at `rate` (no homopolymer care: the test uses HiFi thresholds)."""
    s = list(s)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _reads(rng, hap, depth, length=12_000, err=0.002):
    out = []
    n = int(depth * len(hap) / length)
    for _ in range(n):
        a = rng.randrange(0, max(1, len(hap) - length))
        r = _mutate(rng, hap[a:a + length], err)
        if rng.random() < 0.5:
            r = r[::-1].translate(str.maketrans("ACGT", "TGCA"))
        out.append(r)
    return out


def _bam(d, asm, haps, depth=15):
    rng = random.Random(7)
    fa, fq = os.path.join(d, "asm.fa"), os.path.join(d, "reads.fq")
    with open(fa, "w") as f:
        f.write(f">scaffold_1\n{asm}\n")
    with open(fq, "w") as f:
        k = 0
        for h in haps:
            for r in _reads(rng, h, depth):
                f.write(f"@r{k}\n{r}\n+\n{'?' * len(r)}\n")         # Q30
                k += 1
    sam = os.path.join(d, "reads.sam")
    with open(sam, "w") as f:
        subprocess.run([MM, "-ax", "map-hifi", "-t", "4", fa, fq], stdout=f, stderr=subprocess.DEVNULL, check=True)
    bam = os.path.join(d, "reads.bam")
    pysam.sort("-o", bam, sam)
    pysam.index(bam)
    return fa, bam


@unittest.skipUnless(pysam is not None and MM, "needs pysam and minimap2")
class TestCopies(unittest.TestCase):
    L_FLANK, L_COPY, GAP = 150_000, 60_000, 200

    def setUp(self):
        rng = random.Random(1)
        self.fl, self.fr = _rand(rng, self.L_FLANK), _rand(rng, self.L_FLANK)
        self.A = _rand(rng, self.L_COPY)
        self.B = _mutate(rng, self.A, 0.01)                 # 1% apart
        self.asm = self.fl + self.A + "N" * self.GAP + self.B + self.fr
        self.rng = rng
        self.d = tempfile.mkdtemp()

    def _call(self, haps, sub=""):
        from pretext_autocurate.reads import Reads
        d = os.path.join(self.d, sub)
        os.makedirs(d, exist_ok=True)
        fa, bam = _bam(d, self.asm, haps)
        rd = Reads(bam, fa, "hifi", threads=1, flank_bp=100_000)
        a0 = self.L_FLANK
        A = ("scaffold_1", a0, a0 + self.L_COPY)
        b0 = a0 + self.L_COPY + self.GAP
        B = ("scaffold_1", b0, b0 + self.L_COPY)
        return rd.copies(A, B, "+")

    def _het(self, s):
        return _mutate(self.rng, s, 0.002)                  # heterozygosity 0.2%

    def test_haplotypic(self):
        h1 = self.fl + self.A + self.fr
        h2 = self._het(self.fl) + self.B + self._het(self.fr)
        c = self._call([h1, h2], "hap")
        self.assertEqual(c.kind, "haplotypic", c.text())
        self.assertAlmostEqual(c.hap_a, 1.0, delta=0.4)
        self.assertAlmostEqual(c.hap_b, 1.0, delta=0.4)
        kinds = [p.kind for p in c.phase]               # the two outer ends: flank haplotypes part
        self.assertIn("allelic", kinds, c.text())
        self.assertNotIn("same", kinds, c.text())

    def test_duplication(self):
        h1 = self.fl + self.A + self.B + self.fr
        h2 = self._het(self.fl) + self._het(self.A) + self._het(self.B) + self._het(self.fr)
        c = self._call([h1, h2], "dup")
        self.assertEqual(c.kind, "duplication", c.text())
        self.assertGreater(c.het_a, 5)
        kinds = [p.kind for p in c.phase]               # both haplotypes go on into each copy
        self.assertIn("same", kinds, c.text())
        self.assertNotIn("allelic", kinds, c.text())

    def test_collapsed(self):
        h1 = self.fl + self.A + self.B + self.B + self.B + self.fr
        h2 = self._het(self.fl) + self.A + self.B + self.B + self.B + self._het(self.fr)
        c = self._call([h1, h2], "col")
        self.assertEqual(c.kind, "collapsed", c.text())

    def _gap_row(self, haps, sub):
        """curate._reads_at_gaps on the toy's gap, as the single pass runs it."""
        from pretext_autocurate.curate import _reads_at_gaps
        from pretext_autocurate.overlap import Side, align_overlap
        from pretext_autocurate.reads import Reads
        d = os.path.join(self.d, sub)
        os.makedirs(d, exist_ok=True)
        fa, bam = _bam(d, self.asm, haps)
        rd = Reads(bam, fa, "hifi", threads=1, flank_bp=100_000)
        g0 = self.L_FLANK + self.L_COPY
        g1 = g0 + self.GAP
        al = align_overlap(rd.fa, Side("scaffold_1", g1, True), Side("scaffold_1", g0, False), 100_000,
                           minimap2=MM, threads=1, min_block=5000)
        g = dict(scaffold="scaffold_1", gap=(g0, g1), al=al, ok=True, switch={"kind": "switch"})
        _reads_at_gaps(rd, [g])
        return g

    def test_gap_kept_for_duplication(self):
        h1 = self.fl + self.A + self.B + self.fr
        h2 = self._het(self.fl) + self._het(self.A) + self._het(self.B) + self._het(self.fr)
        g = self._gap_row([h1, h2], "gdup")
        self.assertEqual(g["reads"].kind, "duplication", g["reads"].text())
        self.assertTrue(g["reads_keep"])
        self.assertFalse(g["ok"])
        self.assertIsNone(g["switch"])

    def test_gap_closed_for_haplotypic(self):
        h1 = self.fl + self.A + self.fr
        h2 = self._het(self.fl) + self.B + self._het(self.fr)
        g = self._gap_row([h1, h2], "ghap")
        self.assertEqual(g["reads"].kind, "haplotypic", g["reads"].text())
        self.assertTrue(g["ok"])
        self.assertIsNotNone(g["switch"])

    def test_copy_end(self):
        """From the gap into copy B and on: one haplotype over B (60 kb), two in the flank after."""
        from pretext_autocurate.reads import Reads
        h1 = self.fl + self.A + self.fr
        h2 = self._het(self.fl) + self.B + self._het(self.fr)
        d = os.path.join(self.d, "end")
        os.makedirs(d, exist_ok=True)
        fa, bam = _bam(d, self.asm, [h1, h2])
        rd = Reads(bam, fa, "hifi", threads=1)
        g1 = self.L_FLANK + self.L_COPY + self.GAP
        sw, win = rd.copy_end("scaffold_1", g1, True, 140_000, w=20_000)
        self.assertEqual(sw, 60_000, win)

    def test_coverage_track(self):
        from pretext_autocurate.reads import coverage_track

        class Toy:                                  # what coverage_track reads of a map
            names = ["scaffold_1"]
            npix = 64
            def __init__(s, n):
                s.total_len, s.bp_per_pix = n, n / 64
            def scaffold_len_bp(s):
                return np.array([s.total_len])
        h1 = self.fl + self.A + self.fr
        fa, bam = _bam(os.path.join(self.d), self.asm, [h1, h1])
        cov, n = coverage_track(bam, Toy(len(self.asm)))
        self.assertGreater(n, 0)
        mid = np.median(cov)
        self.assertAlmostEqual(mid, 30, delta=8)             # 2 x 15x over the flanks
        self.assertEqual(len(cov), 64)


if __name__ == "__main__":
    unittest.main()


def _bam_multi(d, seqs, genome_haps, depth=15):
    """Like _bam, with several scaffolds ({name: seq})."""
    rng = random.Random(11)
    fa, fq = os.path.join(d, "asm.fa"), os.path.join(d, "reads.fq")
    with open(fa, "w") as f:
        for n, s in seqs.items():
            f.write(f">{n}\n{s}\n")
    with open(fq, "w") as f:
        k = 0
        for h in genome_haps:
            for r in _reads(rng, h, depth):
                f.write(f"@r{k}\n{r}\n+\n{'?' * len(r)}\n")
                k += 1
    sam, bam = os.path.join(d, "reads.sam"), os.path.join(d, "reads.bam")
    with open(sam, "w") as f:
        subprocess.run([MM, "-ax", "map-hifi", "-t", "4", fa, fq], stdout=f, stderr=subprocess.DEVNULL, check=True)
    pysam.sort("-o", bam, sam)
    pysam.index(bam)
    return fa, bam


@unittest.skipUnless(pysam is not None and MM, "needs pysam and minimap2")
class TestJoins(unittest.TestCase):
    """scaffold_1 = X, scaffold_2 = Y, scaffold_3 = X2 + gap + Z (a misjoin); the genome is
    X + revcomp(Y) (scaffold_1's tail to scaffold_2's tail) and X2 and Z apart; scaffold_5 =
    W1 + gap + W2 is right; scaffold_6 = V1 + V2 with no gap is a chimeric contig (V1 and V2 apart)."""

    @classmethod
    def setUpClass(cls):
        from pretext_autocurate.reads import Reads
        rng = random.Random(5)
        X, Y, X2, Z, W1, W2, V1, V2 = (_rand(rng, 120_000) for _ in range(8))
        rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
        cls.d = tempfile.mkdtemp()
        seqs = {"scaffold_1": X, "scaffold_2": Y, "scaffold_3": X2 + "N" * 200 + Z, "scaffold_5": W1 + "N" * 200 + W2,
                "scaffold_6": V1 + V2}
        fa, bam = _bam_multi(cls.d, seqs, [X + rc(Y), X2, Z, W1 + W2, V1, V2] * 2)
        cls.rd = Reads(bam, fa, "hifi", threads=1, read_depth=30)

    def test_join_this_way(self):
        from pretext_autocurate.reads import End
        c = self.rd.join(End("scaffold_1", 120_000, "t"), End("scaffold_2", 120_000, "t"))
        self.assertGreaterEqual(c.unique, 10, c.text())
        self.assertEqual(c.other, 0, c.text())

    def test_join_wrong_way(self):
        from pretext_autocurate.reads import End
        c = self.rd.join(End("scaffold_1", 120_000, "t"), End("scaffold_2", 0, "h"))
        self.assertEqual(c.unique, 0, c.text())

    def test_misjoin_at_gap(self):
        c = self.rd.across("scaffold_3", 120_000, 120_200)
        self.assertEqual(c.straight + c.unique, 0, c.text(True))

    def test_joined_correctly_at_gap(self):
        c = self.rd.across("scaffold_5", 120_000, 120_200)
        self.assertGreaterEqual(c.straight + c.unique, 10, c.text(True))

    def _veto(self, name, bp, at_gap):
        """curate._veto_cut on a contact cut at bp (a map of 10 kb pixels); True if vetoed."""
        from pretext_autocurate.curate import _veto_cut
        from pretext_autocurate.misjoin import Cut

        class Raw:
            bp_per_pix = 10_000
        c = Cut(name, 0, bp, at_gap, 0.1, 0.1, True, "contact")
        _veto_cut(self.rd, Raw(), c)
        return not c.apply, c.reason

    def test_veto_correct_gap(self):
        v, why = self._veto("scaffold_5", 118_000, True)
        self.assertTrue(v, why)

    def test_no_veto_misjoin_at_gap(self):
        v, why = self._veto("scaffold_3", 118_000, True)
        self.assertFalse(v, why)

    def test_veto_inside_sequence(self):
        v, why = self._veto("scaffold_1", 60_000, False)
        self.assertTrue(v, why)

    def test_no_veto_chimeric_contig_off_by_a_pixel(self):
        """The cut placed 9 kb off the junction: reads run straight across that point, none at the
        junction itself."""
        v, why = self._veto("scaffold_6", 129_000, False)
        self.assertFalse(v, why)


class TestRepeatMask(unittest.TestCase):
    def test_free_and_reach(self):
        from pretext_autocurate.reads import RepeatMask
        d = tempfile.mkdtemp()
        bed = os.path.join(d, "r.bed")
        with open(bed, "w") as f:
            f.write("s1\t100\t200\ns1\t150\t300\ns1\t500\t600\n")     # merged: 100-300, 500-600
        m = RepeatMask(bed)
        self.assertEqual(m.free("s1", 0, 1000), 700)
        self.assertEqual(m.free("s1", 120, 250), 0)
        self.assertEqual(m.free("s1", 250, 550), 200)
        self.assertEqual(m.free("s2", 0, 50), 50)
        # 150 free bp from 0: 0-100, then 300-350 (100-300 is repeat); back from 1000: 850
        self.assertEqual(m.reach("s1", 0, 1000, 150), (350, 850))
        self.assertIsNone(m.reach("s1", 0, 400, 150))


@unittest.skipUnless(pysam is not None and MM, "needs pysam and minimap2")
class TestJoinsMasked(unittest.TestCase):
    """The genome of TestJoins with the join's two ends masked as repeats: the split reads that
    join them have no unique anchor left, so they no longer count as unique support."""

    def test_masked_join_is_weak(self):
        from pretext_autocurate.reads import Reads, End
        TestJoins.setUpClass()
        bed = os.path.join(TestJoins.d, "rep.bed")
        with open(bed, "w") as f:
            f.write("scaffold_1\t0\t120000\nscaffold_2\t0\t120000\n")
        rd = Reads(TestJoins.rd.bam, None, "hifi", threads=1, read_depth=30, repeats=bed)
        c = rd.join(End("scaffold_1", 120_000, "t"), End("scaffold_2", 120_000, "t"))
        self.assertEqual(c.unique, 0, c.text())
        self.assertGreaterEqual(c.weak, 10, c.text())
