from contextlib import chdir
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

from erectile_decomposition import (
    ENDPOINTS, PAIR, bin_omissions, distributions, group_summaries, indicators,
    measure, report, run,
)
from localization import pair_strata, pair_support
from test_erectile_codetection import fixture


def pair(cc, vessel, depths=None):
    counts = pd.DataFrame([*cc, *vessel], columns=["PDE5A", "PRKG1"])
    counts["depth"] = depths if depths is not None else counts.sum(axis=1)
    counts["excluded"] = counts.PDE5A + counts.PRKG1
    counts["joint"] = counts[["PDE5A", "PRKG1"]].min(axis=1)
    counts["label"] = [PAIR[0]] * len(cc) + [PAIR[1]] * len(vessel)
    return counts.assign(**indicators(counts.PDE5A, counts.PRKG1))


def analyze(data, bins=0):
    return measure(pair_strata(data, PAIR, bins), bins)


class DecompositionTest(unittest.TestCase):
    def test_missing_features_stop_before_reporting(self):
        d = pd.DataFrame(dict(sample=["GSM1"], donor=["D"], group=["Normal"]))
        pilot = pd.DataFrame(dict(sample=["GSM1"], gene=["PDE5A"], detected=[0]))
        for genes, missing in [([], "PDE5A"), (["PDE5A"], "PRKG1"), (["PRKG1"], "PDE5A")]:
            with self.subTest(genes=genes), patch("erectile_codetection.pd.read_csv", return_value=pilot):
                with patch("erectile_codetection.validated_samples", return_value=[(d, d, genes, 0)]):
                    with self.assertRaisesRegex(ValueError, f"missing {missing}"):
                        report(None, None, None, None)

    def test_complete_grid_marginals_and_distributions(self):
        part = pair([(0, 0), (0, 4), (1, 0), (2, 3), (9, 12)], [])
        joint, marginal, desc = distributions(part, {})
        self.assertEqual((len(joint), len(marginal), len(desc)), (36, 12, 4))
        self.assertEqual(sum(r["cells"] for r in joint), 5)
        cell = {(r["pde5a_category"], r["prkg1_category"]): r for r in joint}
        self.assertEqual(cell["0", "0"]["cells"], 1)
        self.assertEqual(cell["0", "4"]["cells"], 1)
        self.assertEqual(cell["1", "0"]["cells"], 1)
        self.assertEqual(cell["1", "1"]["fraction"], 0)
        self.assertEqual(cell[">=5", ">=5"]["pde5a_counts"], 9)
        self.assertEqual(cell[">=5", ">=5"]["prkg1_counts"], 12)
        self.assertEqual(sum(r["total_counts"] for r in marginal if r["gene"] == "PDE5A"), 12)
        pde5a = {r["category"]: r for r in marginal if r["gene"] == "PDE5A"}
        self.assertEqual(pde5a["0"]["positive_fraction"], 0)
        self.assertEqual(pde5a[">=5"]["positive_fraction"], 1 / 3)
        self.assertEqual((desc[0]["mean"], desc[0]["median"], desc[1]["mean"]), (2.4, 1, 4))
        for empty, n in ((part.iloc[:0], 0), (pair([(0, 0)], []), 1)):
            grid, margins, statistics = distributions(empty, {})
            self.assertEqual(sum(r["cells"] for r in grid), n)
            self.assertTrue(all(r["positive_fraction"] is None for r in margins))
            self.assertEqual(statistics[1]["N"], 0)
            self.assertTrue(pd.isna(statistics[1]["mean"]))
            self.assertTrue(pd.isna(statistics[1]["p95"]))
        self.assertEqual(analyze(part)[2]["support"], 0)

    def test_signed_categories_and_signs(self):
        for loss, outcome in [((1, 2), "l_a"), ((2, 1), "l_b"), ((1, 1), "l_ab")]:
            with self.subTest(loss=loss):
                _, result, _ = analyze(pair([(0, 0)], [loss]))
                self.assertEqual(result["r_pp"], 100)
                self.assertEqual(result["d_j22_pp"], 0)
                self.assertEqual(result[f"contribution_{outcome}_pp"], 100)
                self.assertEqual(sum(result[f"contribution_{k}_pp"] for k in ENDPOINTS[4:]), 100)
        _, result, _ = analyze(pair([(1, 2), (2, 2)], [(2, 1), (0, 0)]))
        self.assertEqual(result["d_j22_pp"], 50)
        self.assertEqual(result["r_pp"], 0)
        self.assertEqual((result["contribution_l_a_pp"], result["contribution_l_b_pp"]), (-50, 50))
        self.assertEqual(result["d_j21_pp"], 0)
        self.assertEqual(result["d_j12_pp"], 100)

    def test_depth_weights_exactly_reconcile(self):
        d = pair([(1, 2), (2, 2), (0, 0), (2, 1), (0, 0)],
                 [(2, 1), (1, 1), (2, 2)], [15, 15, 15, 20, 20, 15, 20, 20])
        rows, values, diag = analyze(d, 2)
        self.assertEqual((diag["support"], diag["shared_bins"]), (3, 2))
        self.assertEqual([row["weight"] for row in rows], [Fraction(1, 3), Fraction(2, 3)])
        self.assertEqual(values["cc_j11"], Fraction(5, 9))
        self.assertEqual(values["vessel_j22"], Fraction(1, 3))
        self.assertEqual(values["r_pp"], Fraction(200, 9))
        self.assertEqual(sum(row["weighted_r_pp"] for row in rows), values["r_pp"])
        older = list(pair_support(d, PAIR, 2, "joint"))
        for key, row in zip(("d_j11_pp", "d_j22_pp"), older):
            self.assertAlmostEqual(values[key], row["difference_pp"])
        equal = d.iloc[[0, 3, 5, 6]]
        shared, _, _ = analyze(equal, 2)
        self.assertEqual([row["weight"] for row in shared], [Fraction(1, 2)] * 2)
        for depths in ([15] * 8, [15] * 5 + [25] * 3):
            self.assertEqual(analyze(d.assign(depth=depths), 2)[2]["shared_bins"], 0)
        out = analyze(d.assign(depth=d.depth-d.excluded), 2)[2]
        self.assertEqual(out["depth_min_cc"], 11)
        self.assertEqual(out["depth_min_vessel"], 12)

    def test_bin_omission_support_and_renormalization(self):
        d = pair([(2, 2)] * 4 + [(0, 0)] * 4 + [(1, 2)] * 8,
                 [(0, 0)] * 4 + [(1, 2)] * 4 + [(0, 0)] * 8,
                 [10] * 4 + [20] * 4 + [30] * 8 + [10] * 4 + [20] * 4 + [30] * 8)
        # Three observed depths yield three shared bins with these requested quantiles.
        rows, _, _ = analyze(d, 20)
        self.assertEqual([row["minimum"] for row in rows], [4, 4, 8])
        omitted = list(bin_omissions(rows, 10))
        self.assertEqual(omitted[0]["r_pp"], Fraction(-100, 3))
        self.assertFalse(omitted[-1]["supported"])
        self.assertIsNone(omitted[-1]["r_pp"])
        self.assertEqual(omitted[-1]["reasons"], "below_support_floor")
        self.assertEqual(list(bin_omissions(rows[:2], 1))[0]["reasons"], "fewer_than_two_shared_bins")

    def test_group_donor_sensitivity_and_stopping(self):
        m = [
            pair([(0, 0)], [(1, 1)]),
            pair([(2, 2)] + [(1, 2)] * 3 + [(0, 0)] * 6, [(0, 0)] * 4),
            pair([(1, 2)] + [(0, 0)] * 4, [(0, 0)] * 3),
        ]
        records = [dict(group="Normal", sample=f"GSM{i}", donor=f"D{i}", view="strict",
                        depth="total", bins=10, floor=10, supported=True,
                        majority_cc=i == 1, majority_vessel=False, **analyze(d)[1])
                   for i, d in enumerate(m)]
        pairs, summary = group_summaries(pd.DataFrame(records))
        row = summary.iloc[0]
        self.assertTrue(pairs.group_eligible.all())
        self.assertEqual(row.mean_r_pp, Fraction(50, 3))
        self.assertEqual((row.r_pp_loo_min, row.r_pp_loo_max), (-25, 40))
        self.assertEqual(row.r_pp_changes_without, "D0")
        self.assertEqual(row.majority_cc_donors, "D1")
        records[0]["supported"] = False
        pairs, summary = group_summaries(pd.DataFrame(records))
        self.assertEqual(summary.failed_samples.item(), "GSM0")
        self.assertFalse(pairs.group_eligible.any())
        self.assertTrue(summary.mean_r_pp.isna().all())
        group = group_summaries(pd.DataFrame(records[1:]).assign(group="DMED"))[1]
        self.assertTrue(group.eligible.item())
        self.assertTrue(group.r_pp_loo_min.isna().all())

    def test_eight_donor_archive_and_byte_identical_rerun(self):
        with TemporaryDirectory() as tmp, chdir(tmp):
            fixture()
            meta = pd.read_csv("data/metadata.csv", index_col=0)
            with patch("cavernosum.author_metadata", return_value=meta):
                run(Path("first"), report)
                run(Path("second"), report)
            tables = {p.stem: pd.read_csv(p) for p in Path("first").glob("*.csv")}
            for first in Path("first").glob("*.csv"):
                self.assertEqual(first.read_bytes(), (Path("second") / first.name).read_bytes())
        self.assertEqual({k: len(v) for k, v in tables.items() if k not in ("bins", "bin_omissions")},
                         dict(checks=8, joint_counts=1152, marginal_counts=384, distributions=128,
                              pairs=336, summary=126, reconciliation=11))
        self.assertTrue(tables["checks"].unmatched.eq(1).all())
        recon = tables["reconciliation"]
        self.assertTrue(recon[["j11_agrees", "j22_agrees"]].eq(True).all().all())
        self.assertEqual(set(recon.loc[recon.group.eq("DMED"), "donor"].dropna()), {"LZ046", "LZ052"})
        pairs = tables["pairs"]
        excluded = pairs[pairs.depth.str.startswith("excluding")]
        self.assertTrue(excluded.shared_bins.eq(0).all() and excluded.r_pp.isna().all())
        binned = pairs.query("bins > 0 and floor == 10")
        self.assertEqual(len(tables["bins"]), binned.shared_bins.sum())
        principal = binned.query("view == 'strict' and depth == 'total' and bins == 10")
        self.assertEqual(len(tables["bin_omissions"]), principal.shared_bins.sum())
        dist = tables["distributions"].query("subset == 'all' and gene == 'PDE5A'")
        n = dist.pivot(index=["sample", "label"], columns="view", values="N")
        self.assertTrue((n.primary-n.strict).eq(n.index.get_level_values("label").map(
            {"CC SMC": 2, "Vessel SMC": 0})).all())
