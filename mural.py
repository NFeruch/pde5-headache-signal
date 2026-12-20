"""Exploratory localization within the author's mural population."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from localization import contrasts, load
from recovery import PDE5A

CLUSTERS = ["seurat_clusters", "seurat_clusters_modified"]
PANEL = ["MYH11", "CNN1", "ACTA2", "TAGLN"]
SECONDARY = "LMOD1 MYLK NOTCH3 PDGFRB CSPG4 MCAM KCNJ8 ABCC9 HIGD1B COX4I2".split()
RGS5 = {"RGS5_coding": "ENSG00000143248", "RGS5_noncoding": "ENSG00000232995"}
MARKERS = PANEL + SECONDARY + list(RGS5)


def resolve(genes):
    ids, symbols = genes[0], genes[1]
    duplicate = ids.duplicated(False)
    rows = {}
    for marker in ["PDE5A"] + MARKERS:
        match = ids.eq(RGS5[marker]) if marker in RGS5 else symbols.eq(marker)
        if match.sum() != 1:
            raise ValueError(f"Expected one feature for {marker}")
        i = np.flatnonzero(match)[0]
        if (not ids.iloc[i].startswith("ENSG") or duplicate.iloc[i]
                or (marker == "PDE5A" and ids.iloc[i] != PDE5A)):
            raise ValueError(f"Invalid or ambiguous ID for {marker}")
        rows[marker] = i
    if len(set(rows.values())) != len(rows):
        raise ValueError("Marker rows overlap")
    return rows


def read_data():
    audit = []

    def markers(sample, genes, counts):
        rows = resolve(genes)
        for key, i in rows.items():
            audit.append((sample, key, genes.iloc[i, 0], genes.iloc[i, 1]))
        return {key: counts[rows[key]].toarray().ravel() for key in MARKERS}

    data = load(markers)
    ids = pd.DataFrame(audit, columns=["sample", "marker", "ensembl", "source_symbol"])
    if ids.groupby("marker").ensembl.nunique().ne(1).any():
        raise ValueError("Inconsistent Ensembl IDs across samples")
    return data, ids


def discrepancies(data, scope):
    a, b = data.RGS5_coding, data.final_RGS5
    flags = pd.DataFrame(dict(N=1, original=a, final=b, changed=a.ne(b),
                              lost=(a > 0) & (b == 0), gained=(a == 0) & (b > 0),
                              altered=(a > 0) & (b > 0) & (a != b)))
    return flags.groupby(data["sample"]).sum().reset_index().assign(scope=scope)


def classify(data):
    detected = data[MARKERS].gt(0)
    first = detected[PANEL[:2]].sum(axis=1)
    second = detected[["KCNJ8", "ABCC9"]].sum(axis=1)
    return data.assign(score=detected[PANEL].sum(axis=1),
                       MYH11_CNN1=first, KCNJ8_ABCC9=second,
                       membership=np.select([(first == 2) & (second == 2), first == 2, second == 2],
                                            ["both", "MYH11_CNN1", "KCNJ8_ABCC9"], "neither"))


def distribution(data, field, levels):
    grid = pd.MultiIndex.from_product([sorted(data["sample"].unique()), levels],
                                      names=["sample", field])
    d = data.assign(positive_1=data.pde5a.ge(1), positive_2=data.pde5a.ge(2))
    groups = d.groupby(["sample", field])
    stats = groups[["positive_1", "positive_2"]].sum()
    stats["N"] = groups.size()
    stats = stats.reindex(grid, fill_value=0).reset_index()
    stats["scope"] = "sample"
    totals = stats.groupby(field)[["N", "positive_1", "positive_2"]].sum().reset_index()
    stats = pd.concat([stats, totals.assign(scope="pooled")], ignore_index=True)
    for k in (1, 2):
        stats[f"fraction_{k}"] = stats[f"positive_{k}"] / stats.N
    return stats


def clusters(data, field):
    levels = sorted(data[field].unique())
    stats = distribution(data, field, levels).query("scope == 'sample'").copy()
    groups = data.groupby(["sample", field])
    depth = groups.depth.quantile([.25, .5, .75]).unstack()
    depth.columns = ["depth_p25", "depth_median", "depth_p75"]
    stats = stats.join(depth, on=["sample", field])
    stats["share"] = stats.N / stats.groupby(field).N.transform("sum")
    stats["majority"] = stats.share > .5
    positive = data[MARKERS].gt(0).groupby([data["sample"], data[field]]).sum()
    markers = stats[["sample", field, "N"]].join(positive, on=["sample", field])
    markers = markers.melt(["sample", field, "N"], var_name="marker", value_name="positive")
    markers["positive"] = markers.positive.fillna(0).astype(int)
    markers["fraction"] = markers.positive / markers.N
    summaries = []
    for cluster, block in stats.groupby(field):
        for k in (1, 2):
            rates = block[f"fraction_{k}"].dropna()
            loo = (rates.sum() - rates) / (len(rates) - 1) if len(rates) >= 3 else pd.Series(dtype=float)
            summaries.append(dict(cluster=cluster, cutoff=k, samples=len(rates), N=block.N.sum(),
                                  dominated=block.majority.any(), mean_fraction=rates.mean(),
                                  loo_min=loo.min(), loo_max=loo.max()))
    return [frame.rename(columns={field: "cluster"}).assign(field=field)
            for frame in (stats, markers, pd.DataFrame(summaries))]


def comparisons(data):
    panels = {"score": PANEL, "MYH11_CNN1": PANEL[:2], "KCNJ8_ABCC9": ["KCNJ8", "ABCC9"]}
    samples, summaries = [], []
    for panel, genes in panels.items():
        labels = np.where(data[panel] >= 2, "at_least_two", "below_two")
        reduced = data.depth - data.pde5a - data[genes].sum(axis=1)
        if reduced.lt(0).any():
            raise ValueError("Negative residual depth")
        for basis, depth in [("total", data.depth), ("excluded", reduced)]:
            pair = data.assign(label=labels, depth=depth)
            rows, summary = contrasts(pair, ("at_least_two", "below_two"), diagnostics=True)
            for frame, output in [(rows, samples), (summary, summaries)]:
                if basis == "excluded":
                    frame = frame[frame.bins > 0]
                output.append(frame.assign(panel=panel, depth_basis=basis))
    return pd.concat(samples), pd.concat(summaries)


def report(data, identities, out, label):
    mural = data[data.label.str.casefold() == label.casefold()]
    if mural.label.nunique() != 1 or set(mural["sample"]) != set(data["sample"]):
        raise ValueError(f"Check mural label and sample coverage: {data.label.unique()}")
    mural = classify(mural)
    outputs = {"identities": identities,
               "rgs5": pd.concat([discrepancies(data, "all"), discrepancies(mural, "mural")]),
               "scores": distribution(mural, "score", range(5)),
               "membership": distribution(mural, "membership",
                                          ["both", "MYH11_CNN1", "KCNJ8_ABCC9", "neither"])}
    for key in ("MYH11_CNN1", "KCNJ8_ABCC9"):
        outputs[key] = distribution(mural, key, range(3))
    for key, frames in zip(("clusters", "markers", "cluster_means"),
                           zip(*(clusters(mural, field) for field in CLUSTERS))):
        outputs[key] = pd.concat(frames)
    outputs["diagnostics"], outputs["summary"] = comparisons(mural)
    out.mkdir(parents=True)
    for name, frame in outputs.items():
        frame.to_csv(out / f"{name}.csv", index=False, na_rep="NA")


if __name__ == "__main__":
    report(*read_data(), Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else "Mural cells")
