import gzip, rdata, numpy as np, pandas as pd, hashlib
from scipy.sparse import csc_matrix

with gzip.open("data/dura-prefix.rds") as f:
    b = f.read(310000000)
start = b.index(b"counts") + 6
end = b.index(b"Matrix\x00\x00\x00\xfe\x00\x00\x00\xfe", b.index(b"dgCMatrix")) + 14
assert (
    hashlib.sha256(b[:end]).hexdigest()
    == "fa229815024c1b5d0b72714bf997e90e330378ba887f8eee211a6933d1372f2f"
)
print(start, end, hashlib.sha256(b[:end]).hexdigest())
a = rdata.conversion.convert(
    rdata.parser.parse_data(b[:24] + b[start:end], extension=".rds")
)
print(a.Dim, a.Dimnames[1][:4])
x = csc_matrix((a.x, a.i, a.p), shape=a.Dim)
x.check_format(full_check=True)
assert x.has_canonical_format and (a.x > 0).all() and np.all(a.x == np.floor(a.x))
d = pd.DataFrame(index=a.Dimnames[1])
for g in ["PDE5A", "PRKG1", "KCNJ8", "ABCC9", "MYH11"]:
    i = np.where(a.Dimnames[0] == g)[0]
    assert len(i) == 1
    d[g] = x[i, :].toarray()[0]
print(len(d), (d > 0).sum())
pd.DataFrame(
    {"N": len(d), "positive": (d > 0).sum(), "two_plus": (d >= 2).sum()}
).to_csv("dura.csv")
assert d.index.is_unique
(d > 0).assign(N=1).groupby(d.index.str.split("_").str[0]).sum().to_csv(
    "dura_prefix.csv"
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
).to_csv("coverage.csv", index=False)

# Exploratory control for sample-specific detection across the entire matrix.
counts = pd.DataFrame(
    {key: x[:, groups == key].getnnz(axis=1) for key in groups.unique()},
    index=a.Dimnames[0],
)
assert counts.index.is_unique
present = counts.gt(0)
matched = present.eq(present.loc["PDE5A"], axis="columns").all(axis=1)
totals = counts.sum(axis=1)
pd.DataFrame({
    "minimum_cells": [1, totals.loc["PDE5A"]],
    "eligible": [(totals >= n).sum() for n in (1, totals.loc["PDE5A"])],
    "matching_pattern": [(matched & (totals >= n)).sum() for n in (1, totals.loc["PDE5A"])],
}).to_csv("dura_control.csv", index=False)
