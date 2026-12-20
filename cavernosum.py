"""Offline GSE206528 measurement and annotation audit."""
import csv
import gzip
import hashlib
from pathlib import Path
import sys
import tarfile

import numpy as np
import pandas as pd

from cgmp import ALIASES, GENES
from geo_qc import author_metadata, cells, unique
from mural import PANEL


def matrix(stream, markers=(), *, counts=()):
    hits = {}
    rows = csv.reader(stream, strict=True)
    ids = unique(next(rows)[1:])
    if not len(ids) or (ids.str.strip() == "").any():
        raise ValueError("Missing cell identifiers")
    depth = np.zeros(len(ids), dtype=np.int64)
    detected = np.zeros_like(depth)
    genes = []
    peak = 0
    for row in rows:
        if len(row) != len(ids) + 1 or not row[0].strip():
            raise ValueError(f"Invalid matrix row {rows.line_num}")
        gene, *tokens = row
        # Bound each token before conversion so even a full column fits int64.
        for i, token in enumerate(tokens):
            if not (token.isascii() and token.isdecimal() and len(token) <= 12):
                raise ValueError(f"{gene}, column {i + 2}: invalid count {token!r}")
        values = np.asarray(tokens, dtype=np.int64)
        depth += values
        detected += values > 0
        if gene in markers:
            hits[gene] = values > 0
        if gene in counts:
            hits[gene] = values
        peak = max(peak, values.max())
        genes.append(gene)
    return pd.DataFrame(dict(depth=depth, features=detected, **hits), index=ids), unique(genes), peak


def panel(genes):
    for gene in GENES + PANEL:
        hits = [name for name in (gene, ALIASES.get(gene)) if name in genes]
        status = "unavailable"
        if len(hits) > 1:
            status = "ambiguous"
        elif hits:
            status = "exact" if hits[0] == gene else "alias"
        yield gene, "|".join(hits), status


def annotations(meta):
    for field, values in meta.items():
        labels = values.dropna().astype(str)
        distinct = labels.nunique()
        if 0 < distinct <= 100:
            for label, n in labels.value_counts().items():
                yield field, distinct, label, n, values.isna().sum()
        else:
            yield field, distinct, None, len(labels), values.isna().sum()


def validated_samples(archive, meta, baseline, sizes, markers=(), *, counts=()):
    matched = 0
    remaining = set(baseline["sample"])
    for member in archive:
        gsm, name = member.name.split("_", 1)
        if not member.isfile() or gsm not in remaining:
            raise ValueError(f"Unexpected member {member.name}")
        remaining.remove(gsm)
        ref = baseline[baseline["sample"] == gsm]
        title = name.split("_gene")[0].replace("non-DM", "non-DM_")
        if title != ref.title.unique().item():
            raise ValueError(f"{gsm}: title mismatch")
        with gzip.open(archive.extractfile(member), "rt", newline="") as stream:
            d, genes, peak = matrix(stream, markers, counts=counts)
        if len(genes) != sizes[gsm] or len(d) != ref.N.sum():
            raise ValueError(f"{gsm}: unexpected gene by cell dimensions")
        subset = meta[meta.sample2 == title]
        joined = cells(d, subset, gsm)
        donor, group = ref.donor.unique().item(), ref.group.unique().item()
        if not joined.donor.eq(donor).all() or not joined.group.eq(group).all():
            raise ValueError(f"{gsm}: clinical identity mismatch")
        if joined.depth_mismatch.any() or joined.features_mismatch.any():
            raise ValueError(f"{gsm}: author RNA totals or feature counts disagree")
        frequencies = joined.cellID.fillna("unresolved").value_counts()
        if frequencies.to_dict() != ref.set_index("cellID").N.to_dict():
            raise ValueError(f"{gsm}: annotation inventory changed")
        matched += len(subset)
        yield joined, subset, genes, peak
    if remaining or matched != len(meta):
        raise ValueError("Incomplete matrix or metadata inventory")


def audit(archive, meta, baseline, sizes):
    samples, features, labels = [], [], []
    for d, subset, genes, peak in validated_samples(archive, meta, baseline, sizes):
        gsm, donor, group = d.iloc[0][["sample", "donor", "group"]]
        samples.append((gsm, donor, group, len(genes), len(d), len(subset),
                        len(d) - len(subset), d.features.sum(), peak,
                        d.depth.min(), d.depth.max(), d.features.min(), d.features.max()))
        features.extend((gsm, *row) for row in panel(genes))
        labels.extend((gsm, *row) for row in annotations(subset))
    return {
        "samples": pd.DataFrame(samples, columns=(
            "sample donor group rows cells matched unmatched nonzero_entries max_entry "
            "min_depth max_depth min_features max_features").split()),
        "features": pd.DataFrame(features, columns=["sample", "gene", "source", "status"]),
        "annotations": pd.DataFrame(labels, columns="sample field distinct label N missing".split()),
    }


def run(out, report):
    path = Path("data/cc.tar")
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if f"{digest}  {path}" not in Path("sums").read_text().splitlines():
        raise ValueError("Unexpected GSE206528 archive")
    ref = pd.read_csv("qc/results/scRNA.csv")
    sizes = pd.read_csv("qc/results/features.csv", index_col="sample").rows
    with tarfile.open(path) as archive:
        tables = report(archive, author_metadata(), ref, sizes)
    out.mkdir(parents=True)
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]), audit)
