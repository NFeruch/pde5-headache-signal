import unittest
from pathlib import Path
import tempfile

import pandas as pd

from recovery import directories, match


class MatchingTest(unittest.TestCase):
    def test_tumor_and_ambiguous_directories(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("MEN01_TUMOR", "MEN01", "MEN01_DURA"):
                folder = root / name
                folder.mkdir()
                (folder / "matrix.mtx").touch()
                if name == "MEN01":
                    self.assertEqual(directories(root, "MEN01").parent, folder)
            with self.assertRaises(ValueError):
                directories(root, "MEN01")

    def test_barcode_alignment(self):
        ids = pd.Index(["A-1", "B-1", "C-1"])
        self.assertEqual(match(ids, pd.Index(["C", "A"])).tolist(), [2, 0])
        for bad in (["D"], ["A", "A"], ["A", "A-1"]):
            with self.assertRaises(ValueError):
                match(ids, pd.Index(bad))
