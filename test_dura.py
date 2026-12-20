import gzip
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np

from dura import matrix, compare, read_prefix


def fixture(genes=("a", "b"), cells=("x", "y"), values=(1., 2.)):
    return matrix(SimpleNamespace(
        Dim=(2, 2), Dimnames=(genes, cells), x=np.array(values),
        i=np.array([0, 1]), p=np.array([0, 1, 2]),
    ))


class DuraTest(unittest.TestCase):
    def test_alignment(self):
        compare(fixture(), fixture(("b", "a"), ("y", "x"), (2., 1.)))
        with self.assertRaisesRegex(ValueError, "labels"):
            compare(fixture(), fixture(cells=("x", "z")))
        with self.assertRaisesRegex(ValueError, "values"):
            compare(fixture(), fixture(values=(2., 1.)))

    def test_invalid_counts_and_labels(self):
        for value in (0, -1, 0.5, np.inf, np.nan):
            with self.assertRaises(ValueError):
                fixture(values=(1., value))
        with self.assertRaises(ValueError):
            fixture(cells=("x", "x"))

    def test_unrecognized_stream(self):
        with tempfile.NamedTemporaryFile() as f:
            f.write(gzip.compress(b"counts dgCMatrix\0\0\0\xfe\0\0\0\xfe"))
            f.flush()
            with self.assertRaisesRegex(ValueError, "serialization"):
                read_prefix(f.name)
