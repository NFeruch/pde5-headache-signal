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
