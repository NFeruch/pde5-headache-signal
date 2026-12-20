import gzip
import io
import tarfile
import unittest
from unittest.mock import patch

import pandas as pd

from cavernosum import audit, matrix, panel
from smooth_muscle import report, MFB_FIELDS
from erectile_localization import report as localization_report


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

    def run_archive(self, total=2, copies=1, analyze=audit):
        meta = pd.DataFrame(dict(sample="D", sample2="Diabetes_2", disease="DMED",
                                 nCount_RNA=total, nFeature_RNA=1, seurat_7clusters="SMC",
                                 subtype="SMC2", seurat_11clusters="CC SMC",
                                 seurat_12clusters="CC SMC"), index=["A-1_2"])
        meta[MFB_FIELDS] = None
        ref = pd.DataFrame(dict(sample="GSM1", title="Diabetes_2", donor="D", group="DMED",
                                cellID=["SMC", "unresolved"], N=[1, 1]))
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w") as archive:
            payload = gzip.compress(b',A.1,B.1\n"PDE5A",0,0\nDES,2,3\n')
            member = tarfile.TarInfo("GSM1_Diabetes_2_gene_matrix.csv.gz")
            member.size = len(payload)
            for _ in range(copies):
                archive.addfile(member, io.BytesIO(payload))
        raw.seek(0)
        with tarfile.open(fileobj=raw) as archive:
            return analyze(archive, meta, ref, {"GSM1": 2})

    def test_inventory(self):
        tables = self.run_archive()
        self.assertEqual(tables["samples"].unmatched.item(), 1)
        self.assertEqual(tables["samples"].nonzero_entries.item(), 2)
        self.assertIn("SMC2", tables["annotations"].label.tolist())
        self.assertEqual(tables["features"].iloc[0].status, "exact")

    def test_identity_report(self):
        tables = self.run_archive(analyze=report)
        inv = tables["inventory"]
        counts = inv[(inv["sample"] == "overall") & (inv.field == MFB_FIELDS[0])
                     & inv.other_field.isna()]
        self.assertEqual(counts.loc[counts.label.isna(), "N"].item(), 1)
        self.assertEqual(counts.loc[counts.label == "unmatched", "N"].item(), 1)
        pop = tables["populations"]
        cc = pop[(pop.view == "primary") & (pop.population == "CC SMC")]
        self.assertTrue(cc["sparse"].item() and cc.majority.item())
        self.assertEqual(pop.loc[pop.view == MFB_FIELDS[0], "annotated_for_mfb"].item(), 0)
        genes = tables["markers"]
        self.assertEqual(genes.loc[(genes.view == "strict") & (genes.population == "CC SMC")
                                   & (genes.gene == "DES"), "detected"].item(), 1)

    def test_localization_archive(self):
        pilot = pd.DataFrame(dict(sample=["GSM1"], gene=["PDE5A"], detected=[0]))
        with patch("erectile_localization.pd.read_csv", return_value=pilot):
            tables = self.run_archive(analyze=localization_report)
            self.assertEqual(tables["checks"].unmatched.item(), 1)
            rows = tables["inventory"]
            self.assertEqual(rows.loc[rows.view == "strict", "N"].sum(), 2)
            self.assertTrue(tables["summary"].mean_pp.isna().all())
            pilot["detected"] = 1
            with self.assertRaisesRegex(ValueError, "pilot detection mismatch"):
                self.run_archive(analyze=localization_report)

    def test_reconciliation(self):
        for args in (dict(total=3), dict(copies=0), dict(copies=2)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                self.run_archive(**args)
