import unittest

import pandas as pd

from eligibility import eligibility, identifiers


class EligibilityTest(unittest.TestCase):
    def test_floors(self):
        for floor in (10, 30, 50):
            for n in (floor - 1, floor, floor + 1):
                rows = pd.DataFrame(dict(group=["a", "a", "b"], donor=[1, 2, 3],
                                         sample=[1, 2, 3], cellID="EC", N=[100, n, 100]))
                result = eligibility(rows)
                self.assertEqual(result[f"group_{floor}"].tolist(), [n >= floor] * 2 + [True])
                self.assertEqual(result[f"all_groups_{floor}"].tolist(), [n >= floor] * 3)

    def test_inventory(self):
        rows = pd.DataFrame(dict(group="a", donor=[1, 2, 2], sample=[1, 2, 2],
                                 cellID=["NP", "NF", "unresolved"], N=[100, 10, 80]))
        result = eligibility(rows)
        absent = result[(result.donor == 2) & (result.cellID == "NP")]
        self.assertEqual(absent.status_10.item(), "absent")
        self.assertEqual(absent.sample_N.item(), 90)
        self.assertFalse(result.group_10.any())

    def test_aliases(self):
        self.assertEqual(identifiers("GUCY1A3"), "GUCY1A1")
        self.assertEqual(identifiers("GUCY1A1"), "GUCY1A3")
        self.assertEqual(identifiers("GUCY1A1 GUCY1A3"), "absent")
        with self.assertRaises(ValueError):
            identifiers("")
