import io
import unittest

import pandas as pd

from geo_qc import align, coverage, read_cells, summarize


class GeoTest(unittest.TestCase):
    def test_duplicate_barcodes(self):
        with self.assertRaises(ValueError):
            read_cells(io.BytesIO(b'"",a,a\nPDE5A,0,1\n'))

    def test_missing_feature_and_zero(self):
        d, genes = read_cells(io.BytesIO(b'"",a,b\nPDE5A,0,2\n'))
        absent = coverage(genes)["absent"].split()
        self.assertIn("PRKG1", absent)
        self.assertNotIn("PDE5A", absent)
        self.assertEqual(d.features.tolist(), [0, 1])
        self.assertEqual(d.depth.tolist(), [0, 2])

    def test_unmatched_labels(self):
        d, _ = read_cells(io.BytesIO(b'"",a,b\nGENE,1,2\n'))
        meta = pd.DataFrame(dict(nCount_RNA=[1], nFeature_RNA=[1], cellID=["EC"]), index=["a"])
        joined = align(d, meta).assign(group="Normal", donor="A", sample="one")
        stats = summarize(joined, ["cellID"])
        self.assertEqual(stats.N.sum(), 2)
        self.assertEqual(stats.loc[stats.cellID.isna(), "depth_p50"].item(), 2)
        with self.assertRaises(ValueError):
            align(d, meta.rename(index={"a": "c"}))
        with self.assertRaises(ValueError):
            align(d, pd.concat([meta, meta]))
