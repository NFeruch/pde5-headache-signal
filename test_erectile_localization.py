import io
import unittest

import pandas as pd

from cavernosum import matrix
from erectile_localization import compare, inventory, summaries
from localization import pair_support


class ErectileLocalizationTest(unittest.TestCase):
    def test_original_counts_and_conditional_means(self):
        d, _, _ = matrix(io.StringIO(",a,b,c\nPDE5A,0,1,3\nG,1,2,3\n"), counts=["PDE5A"])
        d = d.rename(columns={"PDE5A": "pde5a"})
        one, two = inventory(d)
        self.assertEqual(d.depth.tolist(), [1, 3, 6])
        self.assertEqual((one["positive"], one["positive_mean"]), (2, 2))
        self.assertEqual((two["positive"], two["positive_mean"]), (1, 3))
        self.assertEqual(two["fraction"], 1/3)
        self.assertEqual(one["total"], two["total"])
        self.assertEqual(two["mean_counts"], 4/3)
        self.assertIsNone(next(inventory(d.iloc[:0]))["fraction"])
        self.assertTrue(pd.isna(next(inventory(d.iloc[:1]))["positive_mean"]))

    def test_depth_subtraction_and_overlapping_reference(self):
        parts = {}
        for i, label in enumerate(["CC SMC", "Vessel SMC", "PC", "EC", "FB"]):
            ids = range(20) if label == "EC" else range(20*i, 20*i + 20)
            part = pd.DataFrame(dict(label=label, pde5a=[0, 1] * 10,
                                     depth=[10, 11] * 10), index=ids)
            if i < 3:
                parts["primary", label] = parts["strict", label] = part
            else:
                parts["broad", label] = part
        pairs = pd.DataFrame(compare(parts))
        self.assertEqual(len(pairs), 140)
        self.assertTrue(pairs.loc[pairs.b == "EC", "overlap"].eq(20).all())
        self.assertTrue(pairs.loc[pairs.depth == "excluding_PDE5A", "support"].eq(0).all())
        self.assertTrue(pairs.loc[pairs.depth == "total", "support"].eq(20).all())

    def test_equal_donors_and_group_suppression(self):
        stats, pairs = [], []
        for i, n in enumerate([10, 20, 50, 30, 30]):
            key = dict(sample=str(i), donor=str(i), group="Normal" if i < 3 else "DMED",
                       view="strict")
            d = pd.DataFrame(dict(label=["A"] * n + ["B"] * n, depth=list(range(n)) * 2,
                                  pde5a=[int(i == 0)] * n + [0] * n))
            stats.extend(dict(**key, label="A", **row) for row in inventory(d.iloc[:n]))
            pairs.extend(dict(**key, a="A", b="B", depth="total", **row)
                         for row in pair_support(d, ("A", "B"), 0))
        tables = summaries(pd.DataFrame(stats), pd.DataFrame(pairs))
        self.assertEqual(tables["inventory"].majority.sum(), 2)
        summary = tables["summary"].set_index(["group", "cutoff", "floor"])
        ok = summary.loc["Normal", 1, 10]
        self.assertAlmostEqual(ok.mean_pp, 100/3)
        self.assertEqual((ok.higher, ok.tied, ok.lower), (1, 2, 0))
        self.assertEqual((ok.loo_min_pp, ok.loo_max_pp), (0, 50))
        failed = summary.loc["Normal", 1, 30]
        self.assertEqual(failed.failed_samples, "0 1")
        self.assertTrue(pd.isna(failed.mean_pp) and pd.isna(failed.tied))
        self.assertTrue(summary.loc[("DMED", 1, 30), "eligible"])
        self.assertTrue(pd.isna(summary.loc[("DMED", 1, 30), "loo_min_pp"]))
        diagnostics = tables["pairs"]
        self.assertTrue(diagnostics.loc[~diagnostics.supported, "difference_pp"].isna().all())
