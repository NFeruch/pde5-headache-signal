from contextlib import chdir
import csv
import gzip
import hashlib
import io
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from cavernosum import matrix
from erectile_codetection import (
    EXCLUDED, depth_bins, excess_summaries, inventory, marginal_expectation, report, run,
)
from erectile_localization import inventory as localization_inventory
from smooth_muscle import BROAD, MFB_FIELDS, PRIMARY


def counts(a, b):
    return pd.DataFrame(dict(PDE5A=a, PRKG1=b, joint=np.minimum(a, b),
                             depth=np.add(a, b), subtype=None))


class CodetectionTest(unittest.TestCase):
    def test_manual_expectation_and_fixed_bounds(self):
        for b, difference in [([1, 1, 0, 0], 1), ([0, 0, 1, 1], -1), ([1, 0, 1, 0], 0)]:
            with self.subTest(b=b):
                part = counts([1, 1, 0, 0], b)
                row = marginal_expectation(part, depth_bins(part.depth * 0, 10), 1)
                self.assertEqual(row["expected"], 1)
                self.assertEqual(row["observed"], 1 + difference)
                self.assertEqual(row["excess_pp"], 25 * difference)
                self.assertEqual((row["informative_strata"], row["informative_cells"]), (1, 4))
        fixed = counts([1, 1, 1, 1], [1, 1, 0, 0])
        row = marginal_expectation(fixed, depth_bins(fixed.depth * 0, 5), 1)
        self.assertEqual((row["observed"], row["expected"]), (2, 2))
        self.assertEqual((row["fixed_strata"], row["informative_cells"]), (1, 0))

    def test_crossed_subtype_and_tied_bins(self):
        part = counts([1, 1, 0, 0, 1, 1, 0, 0], [1, 1, 0, 0, 1, 1, 0, 0])
        part["subtype"] = ["a", "a", "a", "a", None, None, None, None]
        d = pd.Series([2, 2, 2, 2, 4, 4, 4, 4])
        strata = depth_bins(d, 10)
        self.assertFalse(strata.isna().any())
        row = marginal_expectation(part, strata, 1)
        self.assertEqual((row["strata"], row["expected"], row["informative_cells"]), (2, 2, 8))
        row = marginal_expectation(part, strata * 0, 1)
        self.assertEqual((row["strata"], row["expected"]), (2, 2))

    def test_inventory_reconciles_at_both_cutoffs(self):
        part = counts([0, 1, 2, 3, 0], [2, 0, 1, 2, 0])
        for row, prior in zip(inventory(part), localization_inventory(part.rename(columns={"PDE5A": "pde5a"}))):
            self.assertEqual(row["pde5a"], prior["positive"])
            self.assertEqual(row["pde5a_fraction"], prior["fraction"])
            self.assertEqual(sum(row[k] for k in ("both", "pde5a_only", "prkg1_only", "neither")), row["N"])
            self.assertEqual(row["both"] + row["pde5a_only"], row["pde5a"])
            self.assertEqual(row["both"] + row["prkg1_only"], row["prkg1"])
            self.assertEqual(row["prkg1_given_pde5a"], row["both"] / row["pde5a"])
            self.assertEqual(row["pde5a_given_prkg1"], row["both"] / row["prkg1"])
        zero = next(inventory(counts([0], [0])))
        self.assertEqual(zero["both_fraction"], 0)
        self.assertIsNone(zero["prkg1_given_pde5a"])
        empty = next(inventory(part.iloc[:0]))
        self.assertEqual(empty["both"], 0)
        self.assertIsNone(empty["both_fraction"])
        row = marginal_expectation(part.iloc[:0], pd.Series(dtype=int), 1)
        self.assertEqual((row["N"], row["strata"]), (0, 0))
        self.assertTrue(np.isnan(row["excess_pp"]))

    def test_excess_support_and_leave_one_out(self):
        rows = pd.DataFrame(dict(group="Normal", view="strict", label="CC SMC", depth="total",
                                 cutoff=1, bins=10, sample=["x", "y", "z"],
                                 N=[10, 40, 60], informative_strata=[1, 1, 1],
                                 observed=[2, 0, 0], expected=[0, 4, 0], excess_pp=[20, -10, 0]))
        individual, summary = excess_summaries(rows)
        first, stopped, _ = summary.itertuples()
        self.assertAlmostEqual(first.mean_pp, 10 / 3)
        self.assertEqual((first.higher, first.tied, first.lower), (1, 1, 1))
        self.assertEqual((first.loo_min_pp, first.loo_max_pp), (-5, 10))
        self.assertEqual(stopped.failed_samples, "x")
        self.assertTrue(np.isnan(stopped.mean_pp) and np.isnan(stopped.higher))
        self.assertTrue(individual.loc[~individual.supported, "excess_pp"].isna().all())
        rows.loc[0, "informative_strata"] = 0
        _, summary = excess_summaries(rows)
        self.assertFalse(summary.eligible.any())
        _, summary = excess_summaries(rows.iloc[1:].assign(group="DMED"))
        self.assertTrue(summary.eligible.iloc[0])
        self.assertTrue(summary.loo_min_pp.isna().all())

    def test_missing_and_ambiguous_genes_and_pilot_mismatch(self):
        pilot = pd.DataFrame(dict(sample=["GSM1"], gene=["PDE5A"], detected=[0]))
        d = pd.DataFrame(dict(sample=["GSM1"], donor=["D"], group=["DMED"], PDE5A=[1]))
        for genes, error in [(["PDE5A"], "missing PRKG1"), (["PRKG1"], "missing PDE5A"),
                             (["PDE5A", "PRKG1"], "pilot detection mismatch")]:
            with self.subTest(genes=genes), patch("erectile_codetection.pd.read_csv", return_value=pilot):
                with patch("erectile_codetection.validated_samples", return_value=[(d, d, genes, 1)]):
                    with self.assertRaisesRegex(ValueError, error):
                        report(None, None, None, None)
        for gene in ("PDE5A", "PRKG1"):
            with self.assertRaisesRegex(ValueError, "duplicate identifiers"):
                matrix(io.StringIO(f",a\n{gene},0\n{gene},1\n"), counts=[gene])

    def test_eight_donor_archive(self):
        with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
            fixture()
            meta = pd.read_csv("data/metadata.csv", index_col=0)
            # The synthetic archive has a local digest. The publisher metadata digest stays pinned.
            with patch("cavernosum.author_metadata", return_value=meta):
                run(Path("first"), report)
                run(Path("second"), report)
            result = {p.stem: pd.read_csv(p) for p in Path("first").glob("*.csv")}
            self.assertEqual({k: len(v) for k, v in result.items()},
                             dict(checks=8, inventory=176, pairs=6720, summary=2520,
                                  excess=2880, excess_summary=1080))
            for first in Path("first").glob("*.csv"):
                self.assertEqual(first.read_bytes(), (Path("second") / first.name).read_bytes())
        self.assertTrue(result["checks"].unmatched.eq(1).all())
        inv = result["inventory"]
        for cutoff in (1, 2):
            rows = inv[inv.cutoff == cutoff]
            self.assertTrue(rows[rows.view == "strict"].N.gt(50).all())
            self.assertTrue(rows[rows.view == "discordant"].N.isin([0, 1, 2]).all())
            self.assertTrue(rows[rows.view == "broad"].N.gt(50).all())
            self.assertTrue((rows.both + rows.pde5a_only + rows.prkg1_only + rows.neither).eq(rows.N).all())
            self.assertTrue((rows.both + rows.pde5a_only).eq(rows.pde5a).all())
            self.assertTrue((rows.both + rows.prkg1_only).eq(rows.prkg1).all())
        pairs = result["pairs"]
        self.assertTrue(pairs.loc[(pairs.view == "primary") & pairs.b.isin(["EC", "FB"]), "overlap"].eq(1).all())
        self.assertTrue(pairs.loc[pairs.depth == EXCLUDED, "shared_bins"].eq(0).all())
        principal = pairs.query("view == 'strict' and outcome == 'joint' and a == 'CC SMC' "
                                "and b == 'Vessel SMC' and depth == 'total' and bins == 10 "
                                "and cutoff == 1 and floor == 10")
        self.assertTrue(principal.supported.all())
        self.assertEqual(set(principal.query("group == 'DMED'").donor), {"LZ046", "LZ052"})
        excess = result["excess"]
        self.assertTrue(excess.loc[excess.depth == EXCLUDED, "strata"].ge(1).all())
        cc = excess.query("view == 'primary' and label == 'CC SMC' and cutoff == 1")
        for row in cc.itertuples():
            populations = inv[(inv["sample"] == row.sample) & (inv.cutoff == 1)]
            selected = populations[populations.view.isin(["primary", "broad"])]
            self.assertEqual(row.bin_base_N, selected.N.sum() - 2)
            self.assertEqual(row.observed, selected.query("view == 'primary' and label == 'CC SMC'").both.item())


def fixture():
    donors = ("LZ037", "LZ043", "LZ044", "LZ040", "LZ041", "LZ045", "LZ046", "LZ052")
    titles = ("Normal_1", "Normal_2", "Normal_3", "non-DM_1", "non-DM_2", "non-DM_3",
              "Diabetes_1", "Diabetes_2")
    groups = ("Normal",) * 3 + ("non-DM",) * 3 + ("DMED",) * 2
    Path("data").mkdir()
    Path("qc/results").mkdir(parents=True)
    pilot, sizes, refs, metadata = [], [], [], []
    with tarfile.open("data/cc.tar", "w") as archive:
        for i, (donor, title, group) in enumerate(zip(donors, titles, groups)):
            gsm = f"GSM{6255907+i}"
            labels = [("SMC", "CC SMC"), ("SMC", "Vessel SMC"), ("PC", "PC"), ("EC", None), ("FB", None)]
            labels = [label for label in labels for _ in range(54 + i)]
            labels += [("EC", "CC SMC"), ("FB", "CC SMC"), ("SMC", "PC"), (None, None)]
            barcodes = [f"B{j}" for j in range(len(labels))]
            ids = [b + ".1" if i == 7 else f"{donor} {b}-1" for b in barcodes]
            n = len(ids)
            a = [j % 4 for j in range(n)]
            b = [(j + i) % 3 for j in range(n)]
            background = [30] * n
            depth = np.array(a) + np.array(b) + background
            merged = pd.DataFrame(dict(sample=donor, sample2=title, disease=group,
                                       nCount_RNA=depth, nFeature_RNA=1 + (np.array(a)>0) + (np.array(b)>0),
                                       **{BROAD: [x[0] for x in labels], PRIMARY: [x[1] for x in labels]}),
                                  index=[b + ("-1_2" if i == 7 else "-1_1") for b in barcodes])
            merged[MFB_FIELDS] = None
            metadata.append(merged.iloc[:-1])
            freq = merged[BROAD].fillna("unresolved").value_counts()
            refs.extend(dict(sample=gsm, title=title, donor=donor, group=group, cellID=k, N=v)
                        for k, v in freq.items())
            pilot.append(dict(sample=gsm, gene="PDE5A", detected=np.count_nonzero(a)))
            sizes.append(dict(sample=gsm, rows=3))
            stream = io.StringIO()
            csv.writer(stream).writerows([["", *ids], ["PDE5A", *a], ["PRKG1", *b], ["G", *background]])
            data = gzip.compress(stream.getvalue().encode())
            member = tarfile.TarInfo(f"{gsm}_{title.replace('non-DM_', 'non-DM')}_gene_matrix.csv.gz")
            member.size = len(data)
            archive.addfile(member, io.BytesIO(data))
    pd.concat(metadata).to_csv("data/metadata.csv")
    for path, rows in [("erectile.csv", pilot), ("qc/results/scRNA.csv", refs), ("qc/results/features.csv", sizes)]:
        pd.DataFrame(rows).to_csv(path, index=False)
    Path("sums").write_text(hashlib.sha256(Path("data/cc.tar").read_bytes()).hexdigest() + "  data/cc.tar\n")
