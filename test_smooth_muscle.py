import unittest

import pandas as pd

from cgmp import GENES, ALIASES
from smooth_muscle import (BROAD, CHECK, FIELDS, MARKERS, PRIMARY, concordance,
                           describe, inventory, populations)


class SmoothMuscleTest(unittest.TestCase):
    def setUp(self):
        self.d = pd.DataFrame({
            BROAD: ["SMC", "EC", "PC", "SMC", None],
            PRIMARY: ["CC SMC", "CC SMC", "PC", "Vessel SMC", None],
            CHECK: ["CC SMC", "PC", "CC SMC", "Vessel SMC", None],
            "matched": [True, True, True, True, False],
            "depth": [4, 6, 8, 10, 12],
            "DES": [True, False, False, False, False],
            "ACTG2": [True, True, False, False, False],
            "PECAM1": [False] * 5,
        })
        for field in FIELDS[1:4]:
            self.d[field] = ["MFB", "MFB", "PC", None, None]

    def test_same_totals_different_barcodes(self):
        cc = concordance(self.d).iloc[0]
        self.assertEqual((cc.both, cc.only_11, cc.only_12), (1, 1, 1))
        masks = {(v, p): m for v, p, m in populations(self.d)}
        for label in ["CC SMC", "PC", "Vessel SMC"]:
            strict, discord = masks["strict", label], masks["discordant", label]
            self.assertFalse((strict & discord).any())
            self.assertTrue((strict | discord).equals(masks["primary", label]))
        self.assertEqual(masks["discordant", "CC SMC"].sum(), 1)
        self.assertTrue(masks["unclassified", "unmatched"].iloc[-1])

    def test_mfb_overlap_and_missingness(self):
        tab = inventory(self.d[FIELDS])
        cross = tab[(tab.field == FIELDS[1]) & (tab.other_field == PRIMARY)]
        self.assertEqual(cross.N.sum(), 5)
        self.assertEqual(cross.loc[cross.label.isna(), "N"].sum(), 2)
        self.assertEqual(cross.loc[cross.label == "MFB", "other_label"].item(), "CC SMC")

    def test_scores_and_missing_features(self):
        self.assertTrue(MARKERS.isdisjoint(GENES + list(ALIASES.values())))
        tables = describe(self.d)
        scores = tables["scores"].set_index(["view", "population", "panel"])
        self.assertEqual(scores.loc[("primary", "CC SMC", "cavernosal"), "mean_detected"], 1.5)
        self.assertTrue(pd.isna(scores.loc[("primary", "CC SMC", "endothelial"), "mean_detected"]))
        markers = tables["markers"].set_index(["view", "population", "gene"])
        self.assertEqual(markers.loc[("primary", "CC SMC", "PECAM1"), "fraction"], 0)
        self.assertTrue(pd.isna(markers.loc[("discordant", "PC", "DES"), "fraction"]))
