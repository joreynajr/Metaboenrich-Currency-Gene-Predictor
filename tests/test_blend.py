"""Block score and boost (D44) on a toy network."""
import unittest

import numpy as np
import pandas as pd

from metaboenrich.blend import block_x, boost, gene_block, gof_x, reaction_block, reaction_sides, steered_prep
from metaboenrich.network import Graph
from metaboenrich.walk import absorbing_walk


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

    def test_gof_polarity(self):
        g, ix = toy()
        x = block_x([ix["A"]], [ix["B"]], {ix["A"]: 2, ix["B"]: 1})
        lof = reaction_block(x, reaction_sides(g))
        gof = reaction_block(gof_x(x), reaction_sides(g))
        self.assertAlmostEqual(lof[ix["r1"]], 3.0)
        self.assertNotIn(ix["r1"], gof)                     # forward-only: substrate up / product down is not GoF
        self.assertAlmostEqual(gof[ix["r2"]], lof[ix["r2"]])  # reversible: either reading
        xg = block_x([ix["B"]], [ix["A"]], {ix["A"]: 1, ix["B"]: 2})   # A down, B up: r1 overactive
        self.assertAlmostEqual(reaction_block(gof_x(xg), reaction_sides(g))[ix["r1"]], 3.0)

    def test_side_mean(self):
        # S -> r1 -> P1 + P2 (forward only). Each side is a mean over its measured metabolites (D46).
        ids = ["S", "P1", "P2", "r1"]
        ix = {k: i for i, k in enumerate(ids)}
        g = Graph(node_ids=ids, node_names=ids, is_reaction=np.array([k.startswith("r") for k in ids]),
                  edges=np.array([(0, 3), (1, 3), (2, 3)]), arcs=np.array([(0, 3), (3, 1), (3, 2)]),
                  reaction_genes={3: ["G1"]}, index=ix, edge_side=["substrate", "product", "product"])
        sd = reaction_sides(g)
        x = block_x([0], [1, 2], {0: 2, 1: 2, 2: 2})
        self.assertAlmostEqual(reaction_block(x, sd)[3], 4.0)                  # 2 - mean(-2, -2), not 2 + 4
        x1 = block_x([0], [1], {0: 2, 1: 2})
        self.assertAlmostEqual(reaction_block(x1, sd, measured=[0, 1])[3], 4.0)     # P2 not measured: left out
        self.assertAlmostEqual(reaction_block(x1, sd, measured=[0, 1, 2])[3], 3.0)  # P2 measured, unchanged
        # steering reads the same side means: forward score 4 -> weight exp(-2 * 4) on the only choice
        tgt = [1, 2]
        for meas in (None, [0, 1, 2]):
            res = absorbing_walk(g, [0], tgt, {0: 2, 1: 2, 2: 2}, prep=steered_prep(g, tgt, x, 2.0, measured=meas))
            self.assertGreater(res.conductivity[3], 0)

    def test_steered_walk(self):
        # Fork: S -> r1 -> T1 and S -> r2 -> T2, both forward only. S up, T1 down: r1 shows the block pattern.
        ids = ["S", "T1", "T2", "r1", "r2"]
        ix = {k: i for i, k in enumerate(ids)}
        edges = [(ix["S"], ix["r1"]), (ix["T1"], ix["r1"]), (ix["S"], ix["r2"]), (ix["T2"], ix["r2"])]
        arcs = [(ix["S"], ix["r1"]), (ix["r1"], ix["T1"]), (ix["S"], ix["r2"]), (ix["r2"], ix["T2"])]
        g = Graph(node_ids=ids, node_names=ids, is_reaction=np.array([k.startswith("r") for k in ids]),
                  edges=np.array(edges), arcs=np.array(arcs), reaction_genes={ix["r1"]: ["G1"], ix["r2"]: ["G2"]},
                  index=ix, edge_side=["substrate", "product", "substrate", "product"])
        src, tgt = [ix["S"]], [ix["T1"], ix["T2"]]
        phi = {ix["S"]: 1.0, ix["T1"]: 1.0, ix["T2"]: 0.5}
        x = block_x(src, tgt, phi)
        share = {}
        for beta in (0.0, 2.0):
            res = absorbing_walk(g, src, tgt, phi, prep=steered_prep(g, tgt, x, beta))
            share[beta] = res.conductivity[ix["r1"]] / (res.conductivity[ix["r1"]] + res.conductivity[ix["r2"]])
        self.assertAlmostEqual(share[0.0], 0.5)
        # r1 scores 2, r2 scores 1.5: weights exp(-4) vs exp(-3)
        self.assertAlmostEqual(share[2.0], np.exp(-4) / (np.exp(-4) + np.exp(-3)))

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
