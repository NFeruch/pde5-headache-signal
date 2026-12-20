import gzip, hashlib, sys
import rdata, numpy as np, pandas as pd
from scipy.sparse import csc_matrix


def read_prefix(path):
    # Only the pinned stream has this header and embedded object layout.
    with gzip.open(path) as f:
        b = f.read(310000000)
    marker = b"Matrix\x00\x00\x00\xfe\x00\x00\x00\xfe"
    start = b.index(b"counts") + len(b"counts")
    end = b.index(marker, b.index(b"dgCMatrix", start)) + len(marker)
    if hashlib.sha256(b[:end]).hexdigest() != (
        "fa229815024c1b5d0b72714bf997e90e330378ba887f8eee211a6933d1372f2f"
    ):
        raise ValueError("Unrecognized dura serialization")
    return rdata.conversion.convert(
        rdata.parser.parse_data(b[:24] + b[start:end], extension=".rds")
    )


def matrix(a):
    genes, barcodes = map(pd.Index, a.Dimnames)
    for labels, n in zip((genes, barcodes), a.Dim, strict=True):
        if len(labels) != n or not labels.is_unique or labels.hasnans or "" in labels:
            raise ValueError("Invalid matrix labels")
    x = csc_matrix((a.x, a.i, a.p), shape=a.Dim)
    x.check_format(full_check=True)
    if (not x.has_canonical_format or x.nnz != len(a.x)
            or not np.isfinite(x.data).all() or (x.data <= 0).any()
            or (x.data != np.floor(x.data)).any()):
        raise ValueError("Invalid sparse counts")
    return x, genes, barcodes


def compare(prefix, full):
    x, genes, barcodes = prefix
    y, rows, cols = full
    i, j = rows.get_indexer(genes), cols.get_indexer(barcodes)
    if x.shape != y.shape or (i < 0).any() or (j < 0).any():
        raise ValueError("RNA counts labels differ")
    if (x != y[i, :][:, j]).nnz:
        raise ValueError("RNA counts values differ")
    print("Aligned RNA counts match", x.shape, x.nnz)


def report(x, genes, barcodes):
    d = pd.DataFrame(index=barcodes)
    for g in ["PDE5A", "PRKG1", "KCNJ8", "ABCC9", "MYH11"]:
        i = np.where(genes == g)[0]
        if len(i) != 1:
            raise ValueError(f"Missing gene {g}")
        d[g] = x[i, :].toarray()[0]
    print(len(d), (d > 0).sum())
    pd.DataFrame(
        {"N": len(d), "positive": (d > 0).sum(), "two_plus": (d >= 2).sum()}
    ).to_csv("dura.csv", mode="x")
    (d > 0).assign(N=1).groupby(d.index.str.split("_").str[0]).sum().to_csv(
        "dura_prefix.csv", mode="x"
    )
    groups = d.index.str.split("_").str[0]
    audit = []
    for label in groups.unique():
        sub = x[:, groups == label]
        audit.append(
            [
                label,
                sub.shape[1],
                len(np.unique(sub.indices)),
                np.median(sub.sum(axis=0).A1),
                sub.max(),
            ]
        )
    pd.DataFrame(
        audit, columns=["prefix", "cells", "genes_seen", "median_total", "max_entry"]
    ).to_csv("coverage.csv", index=False, mode="x")

    # Exploratory control for sample-specific detection across the entire matrix.
    counts = pd.DataFrame(
        {key: x[:, groups == key].getnnz(axis=1) for key in groups.unique()},
        index=genes,
    )
    present = counts.gt(0)
    matched = present.eq(present.loc["PDE5A"], axis="columns").all(axis=1)
    totals = counts.sum(axis=1)
    pd.DataFrame({
        "minimum_cells": [1, totals.loc["PDE5A"]],
        "eligible": [(totals >= n).sum() for n in (1, totals.loc["PDE5A"])],
        "matching_pattern": [(matched & (totals >= n)).sum() for n in (1, totals.loc["PDE5A"])],
    }).to_csv("dura_control.csv", index=False, mode="x")


if __name__ == "__main__":
    path = sys.argv[2] if len(sys.argv) > 2 else "data/dura-prefix.rds"
    prefix = matrix(read_prefix(path))
    if len(sys.argv) > 1:
        compare(prefix, matrix(rdata.read_rds(sys.argv[1])))
    report(*prefix)
