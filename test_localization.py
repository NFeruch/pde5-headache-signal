import unittest
from unittest.mock import patch

import pandas as pd
from scipy.sparse import csr_matrix

from localization import measurements, PDE5A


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
