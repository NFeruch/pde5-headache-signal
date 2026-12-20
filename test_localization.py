import unittest
from unittest.mock import patch

import pandas as pd
from scipy.sparse import csr_matrix

from localization import measurements, PDE5A, inventory, pair_support, contrasts


class AlignmentTest(unittest.TestCase):
    @patch("localization.directories", return_value="fixture")
    @patch("localization.read_10x")
    def test_original_depth_and_alignment(self, read, locate):
        read.return_value = (csr_matrix([[0, 2], [5, 8]]),
                             pd.DataFrame([[PDE5A, "PDE5A"], ["b", "B"]]),
                             pd.Index(["X", "Y"]))
        meta = pd.DataFrame(dict(sample=["a", "a", "b"], barcode=["Y", "X", "X"],
                                 label=["A", "B", "A"]))
        expected = {"a": 2, "b": 1}
        result = measurements(None, meta, expected)
        self.assertEqual(result.depth.tolist(), [10, 5, 5])
        self.assertEqual(result.pde5a.tolist(), [2, 0, 0])
        for bad in (meta.iloc[:2], meta.assign(barcode="X"), meta.assign(label="")):
            with self.assertRaises(ValueError):
                measurements(None, bad, expected)


class DetectionTest(unittest.TestCase):
    def test_absent_and_zero(self):
        data = pd.DataFrame(dict(sample=["a", "a", "b"], label=["X", "X", "Y"],
                                 pde5a=[1, 2, 0]))
        stats = inventory(data)
        self.assertEqual(stats.fraction.dropna().tolist(), [1, 0, .5, 0])

    def test_minimum_weights_and_clipping(self):
        data = pd.DataFrame(dict(label=list("AAABABBB"), depth=[1]*4 + [2]*4,
                                 pde5a=[1, 1, 1, 0, 0, 0, 0, 0]))
        one, two = pair_support(data, ("A", "B"), 2)
        self.assertEqual(one["support"], 2)
        self.assertEqual(one["difference_pp"], 50)
        self.assertEqual(two["difference_pp"], 0)
        data.loc[0, "depth"] = 0
        self.assertEqual(next(pair_support(data, ("A", "B"), 2))["retained_a"], 3)

    def test_stop_and_equal_weight(self):
        data = pd.DataFrame([(s, label, i, int(s == "a" and label == "A"))
                             for s, n in zip("abc", (10, 20, 30))
                             for label in "AB" for i in range(n)],
                            columns=["sample", "label", "depth", "pde5a"])
        pairs, summary = contrasts(data, ("A", "B"))
        raw = summary.query("bins == 0 and cutoff == 1 and floor == 10").iloc[0]
        self.assertAlmostEqual(raw.mean_pp, 100 / 3)
        self.assertEqual((raw.loo_min_pp, raw.loo_max_pp), (0, 50))
        self.assertTrue(summary.query("floor == 30").mean_pp.isna().all())
        data.loc[data["sample"] == "b", "depth"] = 1
        pairs, summary = contrasts(data, ("A", "B"))
        self.assertTrue(pairs.query("bins > 0").difference_pp.isna().all())
        self.assertTrue(summary.query("bins > 0").mean_pp.isna().all())

    def test_unequal_weights_and_disjoint_ranges(self):
        d = pd.DataFrame(dict(label=list("AAABAABB"),
                              depth=[1]*4 + [2]*4, pde5a=[1]*3 + [0]*5))
        result = next(pair_support(d, ("A", "B"), 2))
        self.assertAlmostEqual(result["difference_pp"], 100/3)
        d["depth"] = d.label.map({"A": 1, "B": 2})
        self.assertEqual(next(pair_support(d, ("A", "B"), 2))["support"], 0)
