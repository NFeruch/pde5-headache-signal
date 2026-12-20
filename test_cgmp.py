import unittest

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

import cgmp


class FeatureTest(unittest.TestCase):
    def test_alias_collision_and_missing(self):
        rows = [[f"ENSG{i}", name] for i, name in enumerate(cgmp.PANEL + ["MRVI1"])]
        audit = []
        values = cgmp.resolve("a", pd.DataFrame(rows), csr_matrix((5, 3)), audit)
        self.assertTrue(np.isnan(values["PRKG1"]))
        self.assertEqual(values["IRAG1"].tolist(), [0, 0, 0])
        self.assertIn(("a", "IRAG1", "ENSG4", "ENSG4", "MRVI1", "alias"), audit)
        for extra in (["ENSG5", "IRAG1"], ["ENSG4.1", "other"]):
            with self.assertRaises(ValueError):
                cgmp.resolve("a", pd.DataFrame(rows + [extra]), csr_matrix((6, 3)), [])


class DetectionTest(unittest.TestCase):
    def test_depth_and_fixed_margins(self):
        a = np.array([True, False, False, True, True, False])
        b = np.array([True, False, False, False, True, True])
        result = cgmp.baseline(a, b, np.array([1, 1, 1, 2, 2, 2]), 2)
        self.assertAlmostEqual(result["expected"], 5/3)
        self.assertEqual(result["shared_bins"], 2)
        self.assertEqual(result["support"], 2)
        tied = cgmp.baseline(a, ~np.zeros(6, bool), np.ones(6), 10)
        self.assertEqual((tied["variable_bins"], tied["occupied_bins"]), (0, 1))

    def test_conditional_and_unavailable(self):
        d = pd.DataFrame(0, index=range(3), columns=cgmp.GENES)
        d["PDE5A"] = [2, 1, 0]
        d["PRKG1"] = [1, 0, 0]
        d["IRAG1"] = np.nan
        markers, pairs, depths = [], [], []
        cgmp.measure(d.assign(depth=4), {}, markers, pairs, depths)
        one, two = [p for p in pairs if p["second"] == "PRKG1"]
        self.assertEqual((one["second_given_first"], one["first_given_second"]), (.5, 1))
        self.assertTrue(np.isnan(two["first_given_second"]))
        self.assertEqual(two["joint"], 0)
        self.assertTrue(all(p["status"] == "unavailable" for p in pairs if p["second"] == "IRAG1"))
        self.assertEqual(len(pairs), 22)

    def test_no_partial_means(self):
        d = pd.DataFrame(dict(key="x", N=[1, 3, 9], rate=[0., 0., 1.], other=[1, 1, np.nan]))
        row = cgmp.summarize(d, ["key"], ["rate", "other"]).iloc[0]
        self.assertEqual((row.rate, row.rate_loo_min, row.rate_loo_max), (1/3, 0, .5))
        self.assertEqual(row.other_samples, 2)

    def test_group_stop_preserves_individual(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch

        data = pd.DataFrame(0, index=range(60), columns=cgmp.GENES)
        data["sample"] = np.repeat(["A", "B", "C"], 20)
        data["depth"] = np.tile(np.repeat(np.arange(10) + 5, 2), 3)
        data["PDE5A"] = data["PRKG1"] = np.tile([1, 0], 30)
        data.loc[40:, "PRKG1"] = np.nan
        with tempfile.TemporaryDirectory() as tmp, patch.object(
            cgmp, "populations", return_value=[("score", "2", data)]
        ), patch.object(cgmp, "PAIRS", [("PDE5A", "PRKG1")]):
            out = Path(tmp) / "tables"
            cgmp.report(data, pd.DataFrame(), out)
            means = pd.read_csv(out / "depth_means.csv")
            self.assertFalse(means.eligible.any())
            self.assertTrue(means.excess_pp.isna().all())
            diag = pd.read_csv(out / "depth.csv")
            rows = diag.query("bins == 10 and cutoff == 1 and basis == 'total'")
            self.assertEqual(rows.supported_10.tolist(), [True, True, False])
            self.assertFalse(rows.supported_30.any())
            self.assertEqual(rows.excess_pp.dropna().tolist(), [25, 25])
            self.assertEqual(rows.status.iloc[-1], "unavailable")
