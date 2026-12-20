import gzip
import io
import tarfile
import unittest

import pandas as pd

from cavernosum import audit, matrix, panel


class CavernosumTest(unittest.TestCase):
    def test_invalid_matrix(self):
        for row in ("G,", "G,NA", "G,nan", "G,inf", "G,-1", "G,0.5", "G,1x",
                    "G,1,2", "G,0\nG,1", ",1", "G,99999999999999999999"):
            with self.subTest(row=row), self.assertRaises(ValueError):
                matrix(io.StringIO(",a\n" + row))
        with self.assertRaises(ValueError):
            matrix(io.StringIO(",a,a\nG,1,2"))

    def test_panel(self):
        rows = list(panel(["GUCY1A3", "IRAG1", "MRVI1", "ACTA2"]))
        self.assertEqual(len(rows), 14)
        self.assertIn(("IRAG1", "IRAG1|MRVI1", "ambiguous"), rows)
        self.assertIn(("GUCY1A1", "GUCY1A3", "alias"), rows)
        self.assertIn(("PDE5A", "", "unavailable"), rows)
        self.assertIn(("ACTA2", "ACTA2", "exact"), rows)

    def run_archive(self, total=2, copies=1):
        meta = pd.DataFrame(dict(sample="D", sample2="Diabetes_2", disease="DMED",
                                 nCount_RNA=total, nFeature_RNA=1, seurat_7clusters="SMC",
                                 subtype="SMC2"), index=["A-1_2"])
        ref = pd.DataFrame(dict(sample="GSM1", title="Diabetes_2", donor="D", group="DMED",
                                cellID=["SMC", "unresolved"], N=[1, 1]))
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w") as archive:
            payload = gzip.compress(b',A.1,B.1\n"PDE5A",0,0\nG,2,3\n')
            member = tarfile.TarInfo("GSM1_Diabetes_2_gene_matrix.csv.gz")
            member.size = len(payload)
            for _ in range(copies):
                archive.addfile(member, io.BytesIO(payload))
        raw.seek(0)
        with tarfile.open(fileobj=raw) as archive:
            return audit(archive, meta, ref, {"GSM1": 2})

    def test_inventory(self):
        tables = self.run_archive()
        self.assertEqual(tables["samples"].unmatched.item(), 1)
        self.assertEqual(tables["samples"].nonzero_entries.item(), 2)
        self.assertIn("SMC2", tables["annotations"].label.tolist())
        self.assertEqual(tables["features"].iloc[0].status, "exact")

    def test_reconciliation(self):
        for args in (dict(total=3), dict(copies=0), dict(copies=2)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                self.run_archive(**args)
