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
