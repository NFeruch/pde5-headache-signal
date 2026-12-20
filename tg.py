import rdata, pandas as pd, numpy as np
from scipy.sparse import csc_matrix

a = rdata.read_rds("data/GSE197289_snRNA-seq_human_raw_counts.RDS.gz")
m = pd.read_csv("data/GSE197289_snRNA-seq_human_barcode_meta.csv.gz")
if not m.V1.is_unique or not np.array_equal(a.Dimnames[1], m.V1):
    raise ValueError("Barcode mismatch or duplicates")
x = csc_matrix((a.x, a.i, a.p), shape=a.Dim)
if not np.array_equal(x.sum(axis=0).A1, m.nCount_RNA):
    raise ValueError("RNA totals disagree with metadata")
print(np.mean(x.sum(axis=0).A1 == m.nCount_RNA), m.groupby(["class", "donor"]).size())
genes = "PDE5A PRKG1 GUCY1A1 GUCY1A3 ABCC9 KCNJ8 MYH11 CALCA".split()
for g in genes:
    i = np.where(a.Dimnames[0] == g)[0]
    if len(i):
        m[g] = (x[i, :].toarray()[0] > 0).astype(int)
m["N"] = 1
m["both"] = m.PDE5A * m.PRKG1
for key in ["class", "cellID"]:
    d = m.groupby([key, "donor"])[["N"] + [g for g in genes if g in m] + ["both"]].sum()
    print(d)
    d.to_csv(key + ".csv", mode="x")
for g in ["PDE5A", "PRKG1"]:
    v = x[np.where(a.Dimnames[0] == g)[0], :].toarray()[0]
    m[g + "_2"] = (v >= 2).astype(int)
m["both_2"] = m.PDE5A_2 * m.PRKG1_2
m.groupby(["class", "donor"])[["N", "PDE5A_2", "PRKG1_2", "both_2"]].sum().to_csv(
    "sensitivity.csv", mode="x"
)
rows = []
for donor, group in m[m["class"] == "neuron"].groupby("donor"):
    for k in (5, 10, 20):
        strata = group.groupby(
            ["cellID", pd.qcut(group.nCount_RNA, k, duplicates="drop")], observed=True
        )
        for suffix in ("", "_2"):
            s = strata[["N", "PDE5A" + suffix, "PRKG1" + suffix]].sum()
            expected = (s["PDE5A" + suffix] * s["PRKG1" + suffix] / s.N).sum()
            rows.append(
                [
                    donor,
                    k,
                    2 if suffix else 1,
                    len(group),
                    group["both" + suffix].sum(),
                    round(expected, 2),
                ]
            )
pd.DataFrame(
    rows, columns=["donor", "bins", "threshold", "N", "observed", "expected"]
).to_csv("overlap.csv", mode="x", index=False)
