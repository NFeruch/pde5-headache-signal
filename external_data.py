"""Acquire and qualify the public Task 013 count exports without biological contrasts."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
from shutil import copyfileobj
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np
import pandas as pd
import rdata
from rdata.parser._xdr import ParserXDR
from scipy.sparse import csc_matrix

from geo_qc import unique
from smooth_muscle import MARKERS

REGISTRY = Path(__file__).with_name("external_datasets.json")
PANEL = sorted({"PDE5A", "PRKG1"} | MARKERS)
R_CONSTRUCTORS = dict(rdata.conversion.DEFAULT_CLASS_MAP)
R_CONSTRUCTORS["dgCMatrix"] = lambda value, _: value


def artifacts(dataset):
    if dataset["access"] != "public" or not dataset["bundles"]:
        raise ValueError("No anonymous acquisition route for this dataset")
    return [f for bundle in dataset["bundles"].values() for f in bundle["files"]]


def fingerprint(path, spec):
    if path.stat().st_size != spec["bytes"]:
        raise ValueError(f"{path.name}: unexpected byte size")
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if spec.get("observed_sha256", digest) != digest:
        raise ValueError(f"{path.name}: differs from the recorded public metadata snapshot")
    return digest


def receipt(root, files):
    return "".join(f"{fingerprint(root / f['name'], f)}  {f['name']}\n" for f in files)


def fetch(dataset, root):
    files = artifacts(dataset)
    root.mkdir(parents=True, exist_ok=True)
    manifest = root / "SHA256SUMS"
    if manifest.exists():
        if manifest.read_text() != receipt(root, files):
            raise ValueError("Local SHA256SUMS mismatch")
        return
    with TemporaryDirectory(dir=root) as tmp:
        for spec in files:
            dest = root / spec["name"]
            if not dest.exists():
                staged = Path(tmp) / dest.name
                with urlopen(spec["url"], timeout=90) as remote, staged.open("xb") as stream:
                    copyfileobj(remote, stream)
                fingerprint(staged, spec)
                staged.replace(dest)
    with manifest.open("x") as stream:
        stream.write(receipt(root, files))


def identifiers(values):
    ids = unique(values)
    if not len(ids) or any(not isinstance(x, str) or not x.strip() for x in ids):
        raise ValueError("Expected nonempty textual identifiers")
    return ids


def check_shape(shape, genes, cells, expected):
    if shape != (len(genes), len(cells)) or any(
        target is not None and target != actual for target, actual in zip(expected, shape)
    ):
        raise ValueError(f"Unexpected feature-by-observation dimensions {shape}")


def count_values(data):
    zeros = 0
    for start in range(0, len(data), 1_000_000):
        block = data[start:start + 1_000_000]
        if not np.isfinite(block).all() or (block < 0).any() or (block != np.floor(block)).any():
            raise ValueError("Counts must be finite nonnegative integers")
        zeros += np.count_nonzero(block == 0)
    return int(zeros)


def integer_triplet(line):
    tokens = line.split()
    if len(tokens) != 3 or not all(x.isdigit() for x in tokens):
        raise ValueError("Matrix Market coordinates and counts must be nonnegative integers")
    return tuple(map(int, tokens))


def matrix_market(stream, genes, cells, bundle):
    if stream.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
        raise ValueError("Unexpected Cell Ranger Matrix Market header")
    line = stream.readline()
    while line.startswith(b"%"):
        line = stream.readline()
    rows, columns, entries = integer_triplet(line)
    shape = (rows, columns)
    check_shape(shape, genes, cells, bundle["shape"])
    if entries != bundle["entries"]:
        raise ValueError("Unexpected 10x coordinate count")
    # Preserve each coordinate until duplicates have been checked. Sparse conversion
    # would combine duplicate entries and SciPy's reader can truncate bad count tokens.
    positions = np.empty(entries, dtype=np.int64)
    zeros = seen = 0
    for line in stream:
        row, column, count = integer_triplet(line)
        if seen == entries or not 1 <= row <= rows or not 1 <= column <= columns:
            raise ValueError("Invalid 10x coordinate or extra entry")
        positions[seen] = (row - 1) * columns + column - 1
        seen += 1
        zeros += count == 0
    if seen != entries:
        raise ValueError("Truncated 10x coordinate list")
    positions.sort()
    if np.any(positions[1:] == positions[:-1]):
        raise ValueError("Duplicate 10x matrix coordinates")
    return shape, entries, zeros


def tenx(root, bundle):
    with tarfile.open(root / bundle["archive"], "r:") as archive:
        members = archive.getmembers()
        expected = bundle["members"]
        if (len(members) != len(expected) or any(not m.isfile() for m in members)
                or {m.name: m.size for m in members} != expected):
            raise ValueError("Unexpected 10x archive members or member sizes")
        barcode, feature, matrix = (next(n for n in expected if n.endswith(suffix)) for suffix in
                                    ("_barcodes.tsv.gz", "_features.tsv.gz", "_matrix.mtx.gz"))

        def tsv(name):
            with archive.extractfile(name) as src, gzip.open(src, "rt") as stream:
                return list(csv.reader(stream, delimiter="\t", strict=True))

        barcodes, features = tsv(barcode), tsv(feature)
        if any(len(x) != 1 for x in barcodes) or any(len(x) != 3 or x[2] != "Gene Expression" for x in features):
            raise ValueError("Expected a 10x Gene Expression barcode/feature table")
        cells = identifiers(x[0] for x in barcodes)
        genes = identifiers(x[0] for x in features)
        with archive.extractfile(matrix) as src, gzip.open(src, "rb") as stream:
            shape, entries, zeros = matrix_market(stream, genes, cells, bundle)
    return cells, [x[1] for x in features], shape, entries, zeros


class StreamingXDR(ParserXDR):
    """Use pinned rdata's object parser with bounded reads for numeric slots."""

    def __init__(self, stream):
        super().__init__(memoryview(b""), expand_altrep=True,
                         altrep_constructor_dict=rdata.parser.DEFAULT_ALTREP_MAP)
        self.file = stream

    def _parse_array_values(self, dtype, length):
        if length < 0:
            raise ValueError("Unsupported XDR vector length")
        if length < 1024:
            return super()._parse_array_values(dtype, length)
        values = np.empty(length, dtype=dtype)
        buf = memoryview(values).cast("B")
        offset = 0
        while offset < len(buf):
            size = self.file.readinto(buf[offset:offset + 1024 * 1024])
            if not size:
                raise ValueError("Truncated XDR vector")
            offset += size
        if not np.dtype(dtype).newbyteorder(">").isnative:
            values.byteswap(inplace=True)
        return values


def sparse_rds(path, expected):
    with gzip.open(path, "rb") as outer, gzip.open(outer, "rb") as stream:
        if stream.read(2) != b"X\n":
            raise ValueError("Expected double-gzip XDR serialization")
        parsed = StreamingXDR(stream).parse_all()
        if parsed.object.info.type != rdata.parser.RObjectType.S4 or stream.read(1):
            raise ValueError("Expected a single XDR S4 object")
        obj = rdata.conversion.convert(parsed, constructor_dict=R_CONSTRUCTORS)
    if list(getattr(obj, "class", ())) != ["dgCMatrix"] or not all(
        hasattr(obj, slot) for slot in ("x", "i", "p", "Dim", "Dimnames")
    ):
        raise ValueError("Expected an R dgCMatrix with dimensions and names")
    if obj.Dimnames is None or len(obj.Dimnames) != 2 or any(x is None for x in obj.Dimnames):
        raise ValueError("Missing R sparse matrix dimension names")
    for slot in (obj.Dim, obj.i, obj.p, obj.x):
        if (slot.ndim != 1 or np.ma.is_masked(slot)
                or slot.dtype != (np.float64 if slot is obj.x else np.int32)):
            raise ValueError("Invalid dgCMatrix slot type or missing value")
    rows, cells = map(identifiers, obj.Dimnames)
    shape = tuple(map(int, obj.Dim))
    check_shape(shape, rows, cells, expected)
    if len(obj.p) != shape[1] + 1 or obj.p[-1] != len(obj.i) or len(obj.i) != len(obj.x):
        raise ValueError("Invalid R sparse matrix indices or slots")
    matrix = csc_matrix((obj.x, obj.i, obj.p), shape=shape)
    matrix.check_format(full_check=True)
    if not matrix.has_canonical_format:
        raise ValueError("Unsorted or duplicate R sparse matrix coordinates")
    return cells, rows, matrix, count_values(matrix.data)


def panel(symbols):
    hits = Counter(symbols)
    return {name: {"rows": hits[name], "status": ("present" if hits[name] == 1 else
                                                 "ambiguous" if hits[name] else "absent")} for name in PANEL}


def valid_labels(series):
    return series.notna() & series.astype("string").str.strip().ne("").fillna(False)


def audit_join(cells, meta, labels, mapping, fields):
    meta_ids, label_ids = map(identifiers, (meta.index, labels.index))
    missing = len(cells.difference(meta_ids))
    extra = len(meta_ids.difference(cells))
    if missing or extra:
        raise ValueError(f"Matrix/donor metadata mismatch ({missing} matrix-only, {extra} metadata-only)")
    for key in ("SampleID", "PatientID"):
        if not valid_labels(meta[key]).all():
            raise ValueError(f"Missing donor assignment in {key}")
    if meta.groupby("SampleID", observed=True).PatientID.nunique().gt(1).any():
        raise ValueError("A library maps to multiple donors")
    shared = cells.intersection(label_ids)
    for label, mapping_key in mapping.items():
        if not labels.loc[shared, label].astype("string").eq(
                meta.loc[shared, mapping_key].astype("string")).fillna(False).all():
            raise ValueError(f"Author annotations conflict with {mapping_key}")
    known = labels.loc[shared, fields].apply(valid_labels)
    return dict(libraries=meta.SampleID.nunique(), donors=meta.PatientID.nunique(),
                donors_with_multiple_libraries=int(meta.groupby("PatientID", observed=True)
                                                   .SampleID.nunique().gt(1).sum()),
                metadata_only=extra, unassigned_donor=missing, annotation_rows=len(labels),
                matched_annotations=len(shared), annotation_only=len(label_ids.difference(cells)),
                without_annotation_row=len(cells.difference(label_ids)),
                missing_label={k: int(len(cells) - known[k].sum()) for k in fields})


def distribution(values):
    if not len(values):
        return None
    return dict(min=float(values.min()), median=float(np.median(values)), max=float(values.max()))


def compare_qc(observed, reported):
    valid = observed != 0
    delta = observed - reported
    different = delta[delta != 0]
    correlation = None
    if len(delta) and np.ptp(observed) and np.ptp(reported):
        correlation = float(np.corrcoef(observed, reported)[0, 1])
    return dict(mismatches=len(different), deposited_minus_author=distribution(delta),
                signed_mismatches=distribution(different), pearson=correlation,
                zero_denominators=int((~valid).sum()),
                author_over_deposited=distribution(reported[valid] / observed[valid]))


def brain_qc(counts, symbols, pos, matched):
    # Canonical CSC guarantees at most one positive entry per gene per column.
    frequency = np.zeros(counts.shape[0], dtype=np.int64)

    def positive(column):
        start, end = counts.indptr[column:column + 2]
        values = counts.data[start:end]
        keep = values > 0
        return counts.indices[start:end][keep], values[keep]

    for column in range(counts.shape[1]):
        rows, _ = positive(column)
        frequency[rows] += 1
    retained = frequency >= 3
    mt = np.array([name.startswith("MT-") for name in symbols])
    totals = np.empty((5, len(pos)))
    for i, column in enumerate(pos):
        rows, values = positive(column)
        selected = values[retained[rows]]
        totals[:, i] = values.sum(), len(rows), selected.sum(), len(selected), values[mt[rows]].sum()

    def author(field):
        values = pd.to_numeric(matched[field], errors="raise").to_numpy(dtype=float)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"Invalid author {field}")
        return values

    depth, features, filtered_depth, filtered_features, mito = totals
    reported = author("nCount_RNA")
    detected = author("nFeature_RNA")
    qc = dict(counts=compare_qc(depth, reported), features=compare_qc(features, detected),
              min_cells_3=dict(retained_features=int(retained.sum()),
                               counts=compare_qc(filtered_depth, reported),
                               features=compare_qc(filtered_features, detected)),
              mitochondrial_features=int(mt.sum()), percent_mt=None)
    if mt.any() and "percent.mt" in matched:
        percent = author("percent.mt")
        qc["percent_mt"] = {}
        for key, denominator in (("deposited", depth), ("author", reported)):
            valid = denominator > 0
            matches = np.isclose(100 * mito[valid] / denominator[valid], percent[valid],
                                 rtol=1e-7, atol=1e-8)
            qc["percent_mt"][key] = dict(matches=int(matches.sum()), compared=len(matches),
                                         zero_denominators=int((~valid).sum()))
    return qc


def audit_brain(root, bundle):
    cells, symbols, counts, zeros = sparse_rds(root / bundle["counts"], bundle["shape"])
    meta = rdata.read_rds(root / bundle["metadata"])
    labels = pd.read_csv(root / bundle["annotations"], sep="\t", index_col=0, dtype=str,
                         keep_default_na=False)
    join = audit_join(cells, meta, labels, bundle["join"], bundle["labels"])
    # QC totals on author-selected cells may reflect a narrower feature universe.
    pos = cells.get_indexer(cells.intersection(labels.index))
    matched = labels.loc[cells[pos]]
    qc = brain_qc(counts, symbols, pos, matched)
    totals = {f"author_{key}_mismatches": qc[key]["mismatches"] for key in ("counts", "features")}
    return (dict(features=counts.shape[0], cells=counts.shape[1], stored_entries=counts.nnz,
                 explicit_zeros=zeros, panel=panel(symbols), qc=qc,
                 biological_eligible=False, **join, **totals),
            dict(barcodes=set(cells), libraries=set(meta.SampleID), donors=set(meta.PatientID)))


def validate(dataset, root):
    files = artifacts(dataset)
    manifest = receipt(root, files)
    if (root / "SHA256SUMS").read_text() != manifest:
        raise ValueError("Local SHA256SUMS mismatch")
    report, seen, overlaps = {}, {}, {}
    for name, bundle in dataset["bundles"].items():
        if bundle["format"] == "10x_tar":
            _, symbols, shape, nnz, zeros = tenx(root, bundle)
            report[name] = dict(features=shape[0], cells=shape[1], stored_entries=nnz,
                                explicit_zeros=zeros, panel=panel(symbols), libraries=1,
                                donors=1, annotation_rows=0, without_annotation_row=shape[1],
                                matched_annotations=0, annotation_only=0,
                                sample_provenance=dataset["source_ids"])
        elif bundle["format"] == "sparse_rds":
            report[name], identities = audit_brain(root, bundle)
            for previous, identifiers_seen in seen.items():
                overlaps[f"{previous}/{name}"] = {k: len(v & identifiers_seen[k])
                                                   for k, v in identities.items()}
            seen[name] = identities
        else:
            raise ValueError(f"{name}: unsupported registry format")
    hashes = {name: digest for digest, name in (line.split("  ", 1) for line in manifest.splitlines())}
    duplicates = {digest for digest, count in Counter(hashes.values()).items() if count > 1}
    return dict(bundles=report, overlaps=overlaps, sha256=hashes,
                duplicated_artifacts=sorted(name for name, digest in hashes.items() if digest in duplicates))


def main():
    registry = json.loads(REGISTRY.read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("fetch", "validate"))
    parser.add_argument("dataset", choices=registry)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    dataset = registry[args.dataset]
    if args.action == "fetch":
        fetch(dataset, args.directory)
    else:
        report = validate(dataset, args.directory)
        print(json.dumps(dict(dataset=args.dataset, **report), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
