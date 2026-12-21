import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
import rdata
from scipy.sparse import csc_matrix
from rdata.conversion.to_r import build_r_object, DEFAULT_CLASS_MAP
from rdata.parser import RObjectType

from external_data import R_CONSTRUCTORS, REGISTRY, artifacts, audit_join, brain_qc, fetch, receipt, sparse_rds, validate


def tenx_fixture(root, entries, shape="3 2", barcodes="a\nb\n"):
    raw = "%%MatrixMarket matrix coordinate integer general\n"
    raw += f"{shape} {len(entries)}\n" + "\n".join(entries) + "\n"
    files = {"sample_barcodes.tsv.gz": barcodes,
             "sample_features.tsv.gz": "G1\tPDE5A\tGene Expression\n"
                                      "G2\tPDE5A\tGene Expression\n"
                                      "G3\tPRKG1\tGene Expression\n",
             "sample_matrix.mtx.gz": raw}
    path = root / "sample.tar"
    with tarfile.open(path, "w") as archive:
        for name, payload in files.items():
            encoded = gzip.compress(payload.encode())
            member = tarfile.TarInfo(name)
            member.size = len(encoded)
            archive.addfile(member, io.BytesIO(encoded))
            files[name] = len(encoded)
    asset = dict(name=path.name, bytes=path.stat().st_size)
    bundle = dict(format="10x_tar", archive=path.name, members=files, entries=len(entries),
                  shape=[3, 2], files=[asset])
    (root / "SHA256SUMS").write_text(receipt(root, [asset]))
    return dict(access="public", source_ids={"sample": "GSM-test"}, bundles={"sample": bundle})


def write_sparse(path, values=(1, 2, 0), indices=(0, 1, 1), columns=2):
    def constructor(slots, converter):
        attrs = converter.convert_to_r_attributes(vars(slots))
        # The writer supports the NILVALUE payload and attribute list shared by S4.
        return build_r_object(RObjectType.NILVALUE, is_object=True, attributes=attrs)

    slots = SimpleNamespace(x=np.array(values, dtype=float), i=np.array(indices, dtype=np.int32),
                            p=np.arange(columns + 1, dtype=np.int32) * 2 if columns != 2 else np.array([0, 2, 3], dtype=np.int32),
                            Dim=np.array([2, columns], dtype=np.int32),
                            Dimnames=[np.array(["PDE5A", "MYH11"]), np.array(["a", "b"] if columns == 2 else list(map(str, range(columns))))],
                            **{"class": np.array(["dgCMatrix"])})
    classes = dict(DEFAULT_CLASS_MAP)
    classes[SimpleNamespace] = constructor
    rds = rdata.conversion.convert_python_to_r_data(slots, format_version=2, constructor_dict=classes)
    content = bytearray(rdata.unparser.unparse_data(rds, file_type="rds", file_format="xdr"))
    # XDR header v2 is the two-byte magic followed by three 32-bit integers.
    if content[17] != RObjectType.NILVALUE.value:
        raise ValueError("Unexpected synthetic R serialization header")
    content[14:18] = bytes([0, 0, 3, RObjectType.S4.value])  # Object and attribute flags.
    path.write_bytes(gzip.compress(gzip.compress(content)))


class ExternalDataTest(unittest.TestCase):
    def test_qc_diagnostics(self):
        matrix = csc_matrix([[1, 2, 3, 0], [4, 0, 1, 0], [0, 0, 0, 0]])
        labels = pd.DataFrame({"nCount_RNA": [2, 4, 0], "nFeature_RNA": [1, 1, 0],
                               "percent.mt": [75, 25, 0]})
        qc = brain_qc(matrix, ["MT-A", "B", "C"], [1, 2, 3], labels)
        self.assertEqual(qc["features"]["signed_mismatches"], dict(min=1, median=1, max=1))
        self.assertEqual(qc["features"]["author_over_deposited"]["median"], 0.75)
        self.assertAlmostEqual(qc["counts"]["pearson"], 1)
        self.assertEqual(qc["min_cells_3"]["retained_features"], 1)
        self.assertEqual(qc["min_cells_3"]["counts"]["signed_mismatches"]["min"], -1)
        self.assertEqual(qc["percent_mt"]["author"], dict(matches=0, compared=2, zero_denominators=1))
        labels["nCount_RNA"] = [0, 12, 0]
        qc = brain_qc(matrix, ["MT-A", "B", "C"], [1, 2, 3], labels)
        self.assertEqual(qc["percent_mt"]["author"], dict(matches=1, compared=1, zero_denominators=2))
        self.assertEqual(qc["percent_mt"]["deposited"]["matches"], 0)
        self.assertEqual(qc["counts"]["deposited_minus_author"], dict(min=-8, median=0, max=2))

    def test_matrix_market_and_missing_annotations(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dataset = tenx_fixture(root, ["1 1 2", "3 2 1", "2 2 0"])
            report = validate(dataset, root)["bundles"]["sample"]
            self.assertEqual((report["cells"], report["features"], report["donors"]), (2, 3, 1))
            self.assertEqual(report["explicit_zeros"], 1)
            self.assertEqual(report["without_annotation_row"], 2)
            self.assertEqual(report["panel"]["PDE5A"], {"rows": 2, "status": "ambiguous"})
            self.assertEqual(report["panel"]["PRKG1"]["status"], "present")
            self.assertEqual(report["panel"]["MYH11"]["status"], "absent")
            dataset["bundles"]["sample"]["members"].pop("sample_features.tsv.gz")
            with self.assertRaisesRegex(ValueError, "archive members"):
                validate(dataset, root)

    def test_malformed_matrix_market(self):
        cases = [
            (["1 1 1"], "2 3", "a\nb\n", "dimensions"),
            (["1 1 -1"], "3 2", "a\nb\n", "nonnegative integers"),
            (["1 1 1.5"], "3 2", "a\nb\n", "nonnegative integers"),
            (["1 1 1x"], "3 2", "a\nb\n", "nonnegative integers"),
            (["1 1 1 2"], "3 2", "a\nb\n", "nonnegative integers"),
            (["4 1 1"], "3 2", "a\nb\n", "Invalid 10x coordinate"),
            (["1 1 1", "1 1 2"], "3 2", "a\nb\n", "coordinates"),
            (["1 1 1"], "3 2", "a\na\n", "duplicate"),
        ]
        for entries, shape, barcodes, reason in cases:
            with self.subTest(reason=reason), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                dataset = tenx_fixture(root, entries, shape, barcodes)
                with self.assertRaisesRegex(ValueError, reason):
                    validate(dataset, root)

    def test_streamed_sparse_matches_standard_reader(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "counts.gz"
            columns = 1100
            write_sparse(path, np.arange(2 * columns), np.tile([0, 1], columns), columns)
            ref = rdata.read_rds(path, constructor_dict=R_CONSTRUCTORS)
            cells, rows, matrix, zeros = sparse_rds(path, [2, columns])
            self.assertEqual(matrix.shape, tuple(ref.Dim))
            for actual, expected in zip((rows, cells, matrix.indices, matrix.indptr, matrix.data),
                                        (*ref.Dimnames, ref.i, ref.p, ref.x)):
                np.testing.assert_array_equal(actual, expected)
            np.testing.assert_array_equal(matrix.sum(axis=0).A1, ref.x.reshape(-1, 2).sum(axis=1))
            self.assertEqual(zeros, 1)
            raw = gzip.decompress(gzip.decompress(path.read_bytes()))
            for bad in (b"B" + raw[1:], raw + b"!", raw[:100]):
                path.write_bytes(gzip.compress(gzip.compress(bad)))
                with self.assertRaises(ValueError):
                    sparse_rds(path, [2, columns])

    def test_nested_rds_validation_and_joins(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            counts, meta, labels = (root / name for name in ("counts.rds.gz", "meta.rds.gz", "labels.txt"))
            write_sparse(counts)
            metadata = pd.DataFrame(dict(SampleID=["s", "s"], PatientID=["d", "d"]),
                                    index=pd.Index(["a", "b"], dtype=object), dtype=object)
            rdata.write_rds(meta, metadata)
            labels.write_text("sample\tdonor\tcelltype\tnCount_RNA\tnFeature_RNA\na\ts\td\tMural\t3\t2\n"
                              "c\ts\td\tEndo\t1\t1\n")
            files = [dict(name=p.name, bytes=p.stat().st_size) for p in (counts, meta, labels)]
            bundle = dict(format="sparse_rds", shape=[2, 2], counts=counts.name, metadata=meta.name,
                          annotations=labels.name, files=files, labels=["celltype"],
                          join={"sample": "SampleID", "donor": "PatientID"})
            (root / "SHA256SUMS").write_text(receipt(root, files))
            dataset = dict(access="public", bundles={"first": bundle})
            result = validate(dataset, root)["bundles"]["first"]
            self.assertEqual((result["matched_annotations"], result["annotation_only"]), (1, 1))
            self.assertEqual(result["missing_label"], {"celltype": 1})
            self.assertEqual(result["author_features_mismatches"], 0)
            self.assertEqual(result["author_counts_mismatches"], 0)
            self.assertFalse(result["biological_eligible"])
            self.assertIsNone(result["qc"]["counts"]["pearson"])
            self.assertIsNone(result["qc"]["percent_mt"])
            other = root / "other.rds.gz"
            other.write_bytes(counts.read_bytes())
            other_bundle = dict(bundle, counts=other.name,
                                files=[dict(name=other.name, bytes=other.stat().st_size)])
            dataset["bundles"]["second"] = other_bundle
            (root / "SHA256SUMS").write_text(receipt(root, files + other_bundle["files"]))
            combined = validate(dataset, root)
            self.assertEqual(combined["overlaps"]["first/second"],
                             {"barcodes": 2, "libraries": 1, "donors": 1})
            self.assertEqual(combined["duplicated_artifacts"], ["counts.rds.gz", "other.rds.gz"])
            for values, indices, error in [((1.5, 2, 0), (0, 1, 1), "integers"),
                                          ((np.nan, 2, 0), (0, 1, 1), "integers"),
                                          ((1, -2, 0), (0, 1, 1), "integers"),
                                          ((1, 2, 0), (0, 0, 1), "duplicate")]:
                with self.subTest(values=values, indices=indices):
                    write_sparse(counts, values, indices)
                    with self.assertRaisesRegex(ValueError, error):
                        sparse_rds(counts, [2, 2])

    def test_join_failures(self):
        ids = pd.Index(["a", "b"])
        meta = pd.DataFrame(dict(SampleID=["s", "s"], PatientID=["d", "d"]), index=ids)
        labels = pd.DataFrame(dict(donor=["d"], celltype=[""]), index=["a"])
        fields = ["celltype"]
        mapping = {"donor": "PatientID"}
        report = audit_join(ids, meta, labels, mapping, fields)
        self.assertEqual(report["missing_label"], {"celltype": 2})
        for adjusted, error in [(meta.iloc[:1], "metadata mismatch"),
                                (meta.assign(PatientID=["d", "other"]), "multiple donors"),
                                (meta.assign(PatientID=["d", " "]), "Missing donor")]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                audit_join(ids, adjusted, labels, mapping, fields)
        with self.assertRaisesRegex(ValueError, "conflict"):
            audit_join(ids, meta, labels.assign(donor="other"), mapping, fields)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            audit_join(ids, meta, pd.concat([labels, labels]), mapping, fields)

    def test_anonymous_acquisition_receipt_and_refusals(self):
        tracked = json.loads(REGISTRY.read_text())
        self.assertEqual(len(artifacts(tracked["GSE259348"])), 1)
        self.assertEqual(len(artifacts(tracked["GSE173731"])), 6)
        for key in ("HRA010374", "syn34512705"):
            with self.assertRaisesRegex(ValueError, "No anonymous acquisition"):
                artifacts(tracked[key])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            asset = dict(name="asset", bytes=3, url="https://example.org/asset",
                         observed_sha256=hashlib.sha256(b"new").hexdigest())
            dataset = dict(access="public", bundles={"test": {"files": [asset]}})
            with patch("external_data.urlopen", return_value=io.BytesIO(b"new")) as open_public:
                fetch(dataset, root)
                fetch(dataset, root)
                open_public.assert_called_once_with(asset["url"], timeout=90)
            (root / "asset").write_bytes(b"old")
            with self.assertRaisesRegex(ValueError, "metadata snapshot"):
                fetch(dataset, root)
            (root / "asset").write_bytes(b"longer")
            with self.assertRaisesRegex(ValueError, "byte size"):
                fetch(dataset, root)
            asset.pop("observed_sha256")
            (root / "asset").write_bytes(b"old")
            with self.assertRaisesRegex(ValueError, "SHA256SUMS mismatch"):
                validate(dataset, root)
            with patch("external_data.urlopen") as open_public:
                with self.assertRaisesRegex(ValueError, "No anonymous acquisition"):
                    fetch(dict(access="controlled", bundles={}), root)
                open_public.assert_not_called()
