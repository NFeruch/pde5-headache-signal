import unittest

import pandas as pd

from mural import PANEL, SECONDARY, RGS5, PDE5A, resolve, discrepancies


class IdentityTest(unittest.TestCase):
    def test_duplicate_symbol_resolved_only_by_id(self):
        rows = [[PDE5A, "PDE5A"]] + [[f"ENSG{i}", g] for i, g in enumerate(PANEL + SECONDARY)]
        genes = pd.DataFrame(rows + [[g, "RGS5"] for g in reversed(list(RGS5.values()))])
        self.assertEqual(resolve(genes)["RGS5_coding"], len(genes)-1)
        for bad in (genes.iloc[:-1], pd.concat([genes, genes.iloc[[1]]])):
            with self.assertRaises(ValueError):
                resolve(bad)

    def test_discrepancies(self):
        d = pd.DataFrame(dict(sample="x", RGS5_coding=[0, 2, 1, 2], final_RGS5=[1, 0, 2, 2]))
        row = discrepancies(d, "all").iloc[0]
        self.assertEqual((row.changed, row.lost, row.gained, row.altered), (3, 1, 1, 1))


class ProfileTest(unittest.TestCase):
    def test_overlap_and_absent_strata(self):
        from mural import classify, clusters, distribution, MARKERS
        d = pd.DataFrame(0, index=range(4), columns=MARKERS)
        d.loc[[0, 1], ["MYH11", "CNN1"]] = 5
        d.loc[[0, 2], ["KCNJ8", "ABCC9"]] = 1
        d["RGS5_coding"] = 5
        d = classify(d.assign(pde5a=[1, 2, 0, 1], depth=100,
                              sample=list("aabc"), author=[1, 1, 1, 2]))
        self.assertEqual(d.membership.tolist(), ["both", "MYH11_CNN1", "KCNJ8_ABCC9", "neither"])
        self.assertEqual(d.score.tolist(), [2, 2, 0, 0])
        counts = distribution(d, "score", range(5))
        self.assertEqual(len(counts), 20)
        self.assertTrue(counts.query("N == 0").fraction_1.isna().all())
        stats, markers, summary = clusters(d, "author")
        self.assertEqual(stats.N.sum(), 4)
        self.assertEqual(len(markers), 6 * len(MARKERS))
        self.assertTrue(summary.dominated.all())

    def test_supported_diagnostics_and_coupling(self):
        from mural import MARKERS, classify, comparisons
        rows = []
        for sample, n in [("a", 20), ("b", 5)]:
            for high in [0, 1]:
                for i in range(n):
                    rows.append(dict(sample=sample, depth=20+i, pde5a=high,
                                     MYH11=high, CNN1=high))
        d = pd.DataFrame(rows).reindex(columns=["sample", "depth", "pde5a"] + MARKERS, fill_value=0)
        diagnostic, summary = comparisons(classify(d))
        self.assertFalse(summary.eligible.any())
        self.assertTrue(summary.mean_pp.isna().all())
        ten = diagnostic.query("panel == 'score' and cutoff == 1 and floor == 10 and bins == 10")
        self.assertTrue(ten.query("sample == 'b'").difference_pp.isna().all())
        a = ten.query("sample == 'a'").set_index("depth_basis")
        self.assertEqual(a.loc["total", "difference_pp"], 100)
        self.assertLess(a.loc["excluded", "support"], a.loc["total", "support"])
