"""graphcheck.classify and endgraph.bubble on small hand-made graphs (no files needed)."""
import collections
import os
import tempfile
import unittest

from pretext_autocurate.endgraph import EndGraph
from pretext_autocurate.graph import Layout
from pretext_autocurate.graphcheck import classify


def graph(links, lengths, starts, segments=None):
    """links: [(a, oa, b, ob)] between segments; starts: {(contig, o): (segment, o)}."""
    adj = collections.defaultdict(list)
    flip = {"+": "-", "-": "+"}
    for a, oa, b, ob in links:
        adj[(a, oa)].append(((b, ob), 0))
        adj[(b, flip[ob])].append(((a, flip[oa]), 0))
    return EndGraph({k: (v, 0) for k, v in starts.items()}, adj, lengths, segments=segments)


def ends(contig, seg):
    """A contig lying on one segment, forward: its two exits."""
    return {(contig, "+"): (seg, "+"), (contig, "-"): (seg, "-")}


class ClassifyTest(unittest.TestCase):
    def test_confirmed(self):
        eg = graph([("a", "+", "b", "+")], {"a": 100, "b": 100}, {**ends("A", "a"), **ends("B", "b")})
        self.assertEqual(classify(eg, ("A", "+"), ("B", "-"))["graph"], "confirmed")

    def test_via_piece(self):
        # A -> p -> B: the junction A|B skips small contig P
        eg = graph([("a", "+", "p", "+"), ("p", "+", "b", "+")], {"a": 100, "p": 50, "b": 100},
                   {**ends("A", "a"), **ends("P", "p"), **ends("B", "b")})
        c = classify(eg, ("A", "+"), ("B", "-"))
        self.assertEqual(c["graph"], "via_piece")
        self.assertEqual(c["other"][1][0], "P")

    def test_contradicted_by_a_large_contig(self):
        # A's end leads only to Z; B is a tip
        eg = graph([("a", "+", "z", "+")], {"a": 100, "z": 100, "b": 100},
                   {**ends("A", "a"), **ends("Z", "z"), **ends("B", "b")})
        c = classify(eg, ("A", "+"), ("B", "-"), small=lambda c: False)
        self.assertEqual(c["graph"], "contradicted")
        self.assertEqual(c["other"][1], ("Z", "-"))
        # the same alternative as a small piece hanging there does not dispute the join
        c = classify(eg, ("A", "+"), ("B", "-"), small=lambda c: c == "Z")
        self.assertEqual(c["graph"], "piece_at_end")

    def test_loop_piece(self):
        # small contig L's two ends both lead back into A's end (a repeat unit left out)
        eg = graph([("a", "+", "l", "+"), ("l", "+", "a", "-")], {"a": 100, "l": 20, "b": 100},
                   {**ends("A", "a"), **ends("L", "l"), **ends("B", "b")})
        c = classify(eg, ("A", "+"), ("B", "-"), small=lambda c: c == "L")
        self.assertEqual(c["graph"], "loop_piece")

    def test_tip(self):
        eg = graph([], {"a": 100, "b": 100}, {**ends("A", "a"), **ends("B", "b")})
        self.assertEqual(classify(eg, ("A", "+"), ("B", "-"))["graph"], "tip")


class BubbleTest(unittest.TestCase):
    def test_popped_and_overpurged(self):
        # A -> h -> B and A -> x -> B: H is one allele of a bubble; without x, H is the only way
        segs = {"A": {"a"}, "H": {"h"}, "B": {"b"}}
        links = [("a", "+", "h", "+"), ("h", "+", "b", "+")]
        st = {**ends("A", "a"), **ends("H", "h"), **ends("B", "b")}
        lengths = {"a": 100, "h": 50, "x": 60, "b": 100}
        eg = graph(links + [("a", "+", "x", "+"), ("x", "+", "b", "+")], lengths, st, segments=lambda c: segs.get(c, set()))
        d, met = eg.bubble(("A", "+"), ("B", "-"), ["H"])
        self.assertEqual((d, met), (60, []))           # round H through x, sequence no contig has
        eg = graph(links, lengths, st, segments=lambda c: segs.get(c, set()))
        self.assertIsNone(eg.bubble(("A", "+"), ("B", "-"), ["H"]))   # no way round: H is the only copy


class VetoTest(unittest.TestCase):
    def test_cut_at_a_join_the_graph_holds(self):
        from pretext_autocurate.curate import _graph_veto
        from pretext_autocurate.misjoin import Cut

        class View:
            holds = staticmethod(lambda q: "the assembly graph joins A and B here directly" if q == 10 else None)
        c = Cut("s1", 10, 50000, True, 0.1, 0.1, True, "misjoin")
        _graph_veto(View, c)
        self.assertFalse(c.apply)
        self.assertIn("not cut", c.reason)
        c = Cut("s1", 20, 90000, True, 0.1, 0.1, True, "misjoin")
        _graph_veto(View, c)
        self.assertTrue(c.apply)


class InputJunctionsTest(unittest.TestCase):
    def test_neighbours(self):
        from pretext_autocurate.graphcheck import input_junctions
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "y.agp")
            with open(p, "w") as f:
                f.write("s1\t1\t100\t1\tW\tA\t1\t100\t+\ns1\t101\t200\t2\tN\t100\tscaffold\tyes\tproximity_ligation\n"
                        "s1\t201\t300\t3\tW\tB\t1\t100\t-\n")
            j, = input_junctions(Layout([p]))
        self.assertEqual((j["left"], j["right"]), (("A", "+"), ("B", "+")))   # leaving B backwards = '+' for a '-' contig


class ChainEndsTest(unittest.TestCase):
    def test_free_ends(self):
        from pretext_autocurate.curate import _free_ends, _link
        chains = []
        self.assertTrue(_link(chains, 0, 1, "t", "t"))          # 0 forward, then 1 reversed
        self.assertEqual(_free_ends(chains, [0, 1, 2]), {(0, "h"), (1, "h"), (2, "h"), (2, "t")})
        self.assertTrue(_link(chains, 2, 1, "t", "h"))          # a free end it named is one _link takes
        self.assertEqual(_free_ends(chains, [0, 1, 2]), {(0, "h"), (2, "h")})

    def test_exit_at_and_mate(self):
        from pretext_autocurate.graphcheck import GraphView
        gv = object.__new__(GraphView)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "y.agp")
            with open(p, "w") as f:
                f.write("s1\t1\t100\t1\tW\tA\t1\t100\t+\ns1\t101\t200\t2\tN\t100\tscaffold\tyes\tproximity_ligation\n"
                        "s1\t201\t300\t3\tW\tB\t1\t100\t-\n")
            gv.layout = Layout([p])
        self.assertEqual(gv.exit_at("s1", 0, "h", 10), ("A", "-"))
        self.assertEqual(gv.exit_at("s1", 104, "t", 10), ("A", "+"))
        self.assertEqual(gv.exit_at("s1", 200, "h", 10), ("B", "+"))   # leaving a reversed contig backwards
        self.assertIsNone(gv.exit_at("s1", 150, "t", 10))               # inside a gap / contig: no end
        gv.max_join_bp = 300_000
        gv.eg = graph([("a", "+", "b", "+")], {"a": 100, "b": 100}, {**ends("A", "a"), **ends("B", "b")})
        self.assertEqual(gv.mate(("A", "+")), (0, ("B", "-")))
        self.assertIsNone(gv.mate(("A", "-")))                          # a tip
        gv.eg = graph([("a", "+", "b", "+"), ("a", "+", "c", "+")], {"a": 100, "b": 100, "c": 100},
                      {**ends("A", "a"), **ends("B", "b"), **ends("C", "c")})
        self.assertIsNone(gv.mate(("A", "+")))                          # two ends as near: ambiguous


if __name__ == "__main__":
    unittest.main()
