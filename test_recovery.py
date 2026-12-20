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


class AuditTest(unittest.TestCase):
    def test_identity_and_values(self):
        from scipy.sparse import csr_matrix
        from recovery import audit, PDE5A

        x = csr_matrix([[1, 2, 3], [0, 1, 0], [4, 0, 0], [1, 0, 0], [0, 0, 1]])
        genes = pd.DataFrame([[PDE5A, "PDE5A"], ["a", "A"], ["b", "B"], ["c", "C"], ["d", "D"]])
        ids = pd.Index(["X", "Y", "Z"])
        final = (csr_matrix([[0, 0], [1, 0], [0, 5], [0, 0]]),
                 pd.Index(["PDE5A", "A", "B", "D"]), pd.Index(["Y", "X"]))
        summary, rows = audit("MEN01", (x, genes, ids), final)
        self.assertEqual(summary["lost"], 2)
        self.assertEqual(summary["retained_value_changes"], 1)
        self.assertEqual(rows.prevalence.tolist(), [3, 1, 1, 1, 1])
        self.assertEqual(rows.status.tolist(), ["lost", "exact", "discordant", "absent_row", "uninformative"])
        genes.loc[2, 1] = "A"
        self.assertEqual(audit("MEN01", (x, genes, ids), final)[0]["excluded_features"], 2)
        genes.loc[0, 0] = "wrong"
        with self.assertRaises(ValueError):
            audit("MEN01", (x, genes, ids), final)

    def test_archive_and_boundary(self):
        import shutil
        import subprocess
        import zipfile
        import numpy as np
        from scipy.io import mmwrite
        from scipy.sparse import csr_matrix
        from recovery import extract, run, PDE5A

        if not shutil.which("7z"):
            self.skipTest("7z unavailable")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            extracted = root / "output"
            extracted.mkdir()
            folder = root / "MEN01"
            folder.mkdir()
            (folder / "features.tsv").write_text(f"{PDE5A}\tPDE5A\na\tA\nb\tB\n")
            (folder / "barcodes.tsv").write_text("".join(f"C{i}-1\n" for i in range(101)))
            raw = csr_matrix((np.arange(101) < np.array([[99], [100], [101]])).astype(int))
            mmwrite(folder / "matrix.mtx", raw)
            shutil.copytree(folder, root / "MEN01_TUMOR")
            subprocess.run(["7z", "a", "raw.7z", "MEN01", "MEN01_TUMOR"], cwd=root,
                           check=True, stdout=subprocess.DEVNULL)
            with zipfile.ZipFile(root / "raw.zip", "w") as outer:
                outer.write(root / "raw.7z", "Raw_Files/scRNA_Raw_Files.7z")
            extract(root / "raw.zip", extracted)
            final = (csr_matrix([[0], [1], [1]]), pd.Index(["PDE5A", "A", "B"]),
                     pd.Index(["MEN01_C0"]))
            run(extracted, final, {"MEN01": 1}, root / "results")
            result = pd.read_csv(root / "results/samples.csv").iloc[0]
            self.assertEqual(result.exceptions_ge_100, 0)
            self.assertEqual(result.exceptions_ge_101, 1)
            bands = pd.read_csv(root / "results/band.csv")
            self.assertEqual(bands.band.tolist(), [99, 100, 101])
            self.assertEqual(bands.status.tolist(), ["lost", "exact", "exact"])
