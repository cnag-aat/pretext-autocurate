"""flye.py: Flye graph parsing and gap fills on a small hand-made graph (no minimap2 needed)."""
import os
import tempfile
import unittest

from pretext_autocurate.flye import EndGraph, FlyeGraph, gap_fills
from pretext_autocurate.graph import Layout

# Flye contigs L, P, H, R: one edge each. L -> P -> R and L -> H -> R (a bubble: P and H are the
# two alleles between L and R).
GFA = """H\tVN:Z:1.0
S\te1\tAAAAAAAAAA\tdp:i:20
S\te2\tCCCCC\tdp:i:10
S\te3\tGGGGGGGGGG\tdp:i:20
S\te4\tTTTTT\tdp:i:10
L\te1\t+\te2\t+\t0M\tRC:i:5
L\te2\t+\te3\t+\t0M\tRC:i:5
L\te1\t+\te4\t+\t0M\tRC:i:5
L\te4\t+\te3\t+\t0M\tRC:i:5
P\tL\te1+\t*
P\tP\te2+\t*
P\tR\te3+\t*
P\tH\te4+\t*
"""
# YaHS: scaffold_1 = cL, gap, cR; the two alleles are small scaffolds, cH laid out reversed.
AGP = """scaffold_1\t1\t1000\t1\tW\tcL\t1\t1000\t+
scaffold_1\t1001\t1100\t2\tN\t100\tscaffold\tyes\tproximity_ligation
scaffold_1\t1101\t2100\t3\tW\tcR\t1\t1000\t+
scaffold_2\t1\t500\t1\tW\tcP\t1\t500\t+
scaffold_3\t1\t500\t1\tW\tcH\t1\t500\t-
"""


class FlyeTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.gfa, self.agp = os.path.join(d, "g.gfa"), os.path.join(d, "y.agp")
        with open(self.gfa, "w") as f:
            f.write(GFA)
        with open(self.agp, "w") as f:
            f.write(AGP)

    def tearDown(self):
        self.tmp.cleanup()

    def test_graph(self):
        g = FlyeGraph(self.gfa)
        self.assertEqual(g.length["e1"], 10)
        self.assertEqual(g.depth["e2"], 10)
        self.assertIn(("e2", "+"), g.adj[("e1", "+")])
        self.assertIn(("e1", "-"), g.adj[("e2", "-")])          # the reverse link
        self.assertEqual(g.exit_node("L", "-"), ("e1", "-"))
        out = os.path.join(self.tmp.name, "c.fa")
        g.write_contigs(out)
        self.assertIn(">P\nCCCCC\n", open(out).read())

    def test_bubble_fill(self):
        g = FlyeGraph(self.gfa)
        lay = Layout([self.agp])
        # each contig end on its Flye contig (contig, exit orientation) -> (flye, o, bp past the end)
        ends = {("cL", "+"): ("L", "+", 0), ("cL", "-"): ("L", "-", 0),
                ("cR", "+"): ("R", "+", 0), ("cR", "-"): ("R", "-", 0),
                ("cP", "+"): ("P", "+", 200), ("cP", "-"): ("P", "-", 100),
                ("cH", "+"): ("H", "+", 0), ("cH", "-"): ("H", "-", 0)}
        fills = gap_fills(EndGraph(g, ends), lay, {"scaffold_2", "scaffold_3"})
        self.assertEqual(len(fills), 1)
        f = fills[0]
        self.assertEqual((f["scaffold"], f["left"], f["right"], f["gap_bp"]), ("scaffold_1", "cL", "cR", 1000))
        got = {p["name"]: (p["strand"], p["bp_left"], p["bp_right"], p["back"]) for p in f["pieces"]}
        self.assertEqual(got, {"scaffold_2": ("+", 100, 200, True), "scaffold_3": ("-", 0, 0, True)})

    def test_ambiguous_when_a_piece_end_has_another_contig_as_near(self):
        # P's end also leads straight into contig X (edge e5): P could go before X as well as before R
        with open(self.gfa, "w") as f:
            f.write(GFA + "S\te5\tACGTA\tdp:i:20\nL\te2\t+\te5\t+\t0M\tRC:i:5\nP\tX\te5+\t*\n")
        with open(self.agp, "a") as f:
            f.write("scaffold_5\t1\t500\t1\tW\tcX\t1\t500\t+\n")
        g = FlyeGraph(self.gfa)
        lay = Layout([self.agp])
        ends = {("cL", "+"): ("L", "+", 0), ("cR", "-"): ("R", "-", 0), ("cX", "-"): ("X", "-", 0),
                ("cP", "+"): ("P", "+", 0), ("cP", "-"): ("P", "-", 0)}
        fills = gap_fills(EndGraph(g, ends), lay, {"scaffold_2"})
        p, = fills[0]["pieces"]
        self.assertTrue(p["back"])
        self.assertFalse(p["unique"])
        self.assertEqual(p["alt_bp"], 0)

    def test_no_fill_when_sides_are_not_neighbours(self):
        g = FlyeGraph(self.gfa)
        agp = AGP.replace("scaffold_1\t1101\t2100\t3\tW\tcR", "scaffold_4\t1\t1000\t1\tW\tcR")
        with open(self.agp, "w") as f:
            f.write(agp.replace("scaffold_1\t1001\t1100\t2\tN\t100\tscaffold\tyes\tproximity_ligation\n", ""))
        lay = Layout([self.agp])
        ends = {("cL", "+"): ("L", "+", 0), ("cR", "-"): ("R", "-", 0),
                ("cP", "+"): ("P", "+", 0), ("cP", "-"): ("P", "-", 0)}
        self.assertEqual(gap_fills(EndGraph(g, ends), lay, {"scaffold_2"}), [])


if __name__ == "__main__":
    unittest.main()
