"""Block score and boost (D44) on a toy network."""
import unittest

import numpy as np
import pandas as pd

from metaboenrich.blend import block_x, boost, gene_block, reaction_block, reaction_sides
from metaboenrich.network import Graph


def toy():
    # A -> r1 -> B (forward only, gene G1); B <-> r2 <-> C (reversible, G2); D <- r3 <- E written D -> E but
    # running backward only (G3)
    ids = ["A", "B", "C", "D", "E", "r1", "r2", "r3"]
    ix = {k: i for i, k in enumerate(ids)}
    is_r = np.array([k.startswith("r") for k in ids])
    edges = [(ix["A"], ix["r1"]), (ix["B"], ix["r1"]), (ix["B"], ix["r2"]), (ix["C"], ix["r2"]),
             (ix["D"], ix["r3"]), (ix["E"], ix["r3"])]
    sides = ["substrate", "product", "substrate", "product", "substrate", "product"]
    arcs = [(ix["A"], ix["r1"]), (ix["r1"], ix["B"]),
            (ix["B"], ix["r2"]), (ix["r2"], ix["C"]), (ix["C"], ix["r2"]), (ix["r2"], ix["B"]),
            (ix["E"], ix["r3"]), (ix["r3"], ix["D"])]
    g = Graph(node_ids=ids, node_names=ids, is_reaction=is_r, edges=np.array(edges), arcs=np.array(arcs),
              reaction_genes={ix["r1"]: ["G1"], ix["r2"]: ["G2"], ix["r3"]: ["G3"]}, index=ix, edge_side=sides)
    return g, ix


class TestBlend(unittest.TestCase):
    def test_block_score(self):
        g, ix = toy()
        # A up 2, B down 1, E up 0.5, D down 0.5
        x = block_x([ix["A"], ix["E"]], [ix["B"], ix["D"]], {ix["A"]: 2, ix["B"]: 1, ix["E"]: 0.5, ix["D"]: 0.5})
        rb = reaction_block(x, reaction_sides(g))
        self.assertAlmostEqual(rb[ix["r1"]], 3.0)          # substrate up 2, product down 1
        self.assertAlmostEqual(rb[ix["r2"]], 1.0)          # reversible: |-1 - 0|
        self.assertAlmostEqual(rb[ix["r3"]], 1.0)          # backward only: E (up) is consumed, D (down) made
        x_dec = block_x([ix["B"], ix["D"]], [ix["A"], ix["E"]], {ix["A"]: 2, ix["B"]: 1, ix["E"]: 0.5, ix["D"]: 0.5},
                        sources_are="decreased")
        self.assertEqual(x, x_dec)                          # orientation only says which list is which
        gb = gene_block(x, reaction_sides(g), g, ["G1", "G2", "G3", "G4"])
        self.assertEqual(gb["G4"], 0.0)

    def test_boost(self):
        wr = pd.Series({"a": 1.0, "b": 2.0, "c": 3.5, "d": 3.5})       # c, d unscored (tied at the bottom)
        bl = pd.Series({"b": 1.0, "c": 6.0})
        t = boost(wr, bl, lam=0.3)
        self.assertAlmostEqual(t.loc["a", "boost_score"], 1.0)
        self.assertAlmostEqual(t.loc["b", "boost_score"], 0.75 * 1.3)
        self.assertAlmostEqual(t.loc["c", "boost_score"], (1 - 2.5 / 4) * 2.8)
        self.assertEqual(list(t.sort_values("boost_rank").index), ["c", "a", "b", "d"])
        self.assertEqual(t.loc["d", "block_score"], 0.0)


if __name__ == "__main__":
    unittest.main()
