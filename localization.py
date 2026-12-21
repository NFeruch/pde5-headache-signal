"""Exploratory sample-level localization from original dura RNA counts."""
import hashlib
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

from recovery import ARCHIVE, PDE5A, directories, extract, match, read_10x

RDS = Path("data/Final_CD45_neg_Dura.rds")
PRIMARY = ("Mural cells", "Fibroblasts", "Endothelial cells")


def measurements(root, meta, expected, markers=None):
    if (meta.isna().any().any() or meta.eq("").any().any()
            or meta.groupby("sample").size().to_dict() != expected):
        raise ValueError("Incomplete annotations or sample inventory mismatch")
    frames = []
    for sample, part in meta.groupby("sample"):
        x, genes, ids = read_10x(directories(root, sample))
        pos = match(ids, pd.Index(part.barcode))
        target = genes[0].eq(PDE5A)
        if target.sum() != 1 or not target.equals(genes[1].eq("PDE5A")):
            raise ValueError(f"{sample}: missing or ambiguous PDE5A")
        counts = x[:, pos]
        if markers:
            part = part.assign(**markers(sample, genes, counts))
        frames.append(part.assign(depth=counts.sum(axis=0).A1,
                                  pde5a=counts[target.to_numpy()].toarray().ravel()))
    return pd.concat(frames, ignore_index=True)


def load(markers=None):
    for path, digest in [(ARCHIVE, "61828ab2073e64da271dff565f80a06d"),
                         (RDS, "63fc74ba2d15ab1ac9cd9b6ada022833")]:
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "md5").hexdigest() != digest:
                raise ValueError(f"Checksum mismatch for {path}")
    expected = pd.read_csv("coverage.csv", index_col="prefix").cells.to_dict()
    if sum(expected.values()) != 12037:
        raise ValueError("Unexpected final population size")
    return read_inputs(RDS, ARCHIVE, expected, markers)


def read_inputs(rds, archive, expected, markers=None):
    with tempfile.TemporaryDirectory(dir="data") as tmp:
        root = Path(tmp)
        annotations = root / "annotations.csv"
        subprocess.run(["R", "--vanilla", "--slave", "-f", "annotations.R",
                        "--args", rds, annotations] + (["clusters"] if markers else []), check=True)
        meta = pd.read_csv(annotations, keep_default_na=False,
                           dtype={"seurat_clusters": str, "seurat_clusters_modified": str})
        extract(archive, root)
        return measurements(root, meta, expected, markers)


def inventory(data):
    grid = pd.MultiIndex.from_product(
        [sorted(data["sample"].unique()), sorted(data.label.unique())],
        names=["sample", "label"])
    rows = []
    for cutoff in (1, 2):
        d = data.assign(positive=data.pde5a >= cutoff)
        stats = d.groupby(["sample", "label"]).positive.agg(N="size", positive="sum")
        stats = stats.reindex(grid, fill_value=0).reset_index()
        stats["fraction"] = stats.positive / stats.N
        stats["majority"] = 2 * stats.N > stats.groupby("label").N.transform("sum")
        rows.append(stats.assign(cutoff=cutoff))
    return pd.concat(rows, ignore_index=True)


def pair_strata(part, pair, bins):
    d = part[part.label.isin(pair)].copy()
    limits = d.groupby("label").depth.agg(["min", "max"]).reindex(pair)
    edges = None
    if bins:
        labels, edges = pd.qcut(d.depth, bins, labels=False, duplicates="drop", retbins=True)
        d["bin"] = labels
        d = d[d.depth.between(limits["min"].max(), limits["max"].min())]
    else:
        d["bin"] = 0
    counts = d.groupby(["bin", "label"]).size().unstack("label").reindex(columns=pair).fillna(0)
    return d, counts[counts.gt(0).all(axis=1)], edges, limits


def pair_support(part, pair, bins, count="pde5a"):
    d, counts, _, _ = pair_strata(part, pair, bins)
    yield from pair_rates(d, counts, bins, count)


def pair_rates(d, counts, bins, count):
    strata = d.groupby(["bin", "label"])
    weights = counts.min(axis=1)
    sizes = counts.sum()
    support = dict(bins=bins, shared_bins=len(weights), support=int(weights.sum()),
                   retained_a=int(sizes.iloc[0]), retained_b=int(sizes.iloc[1]))
    for cutoff in (1, 2):
        if len(weights):
            rates = strata[count].agg(lambda x: (x >= cutoff).mean()).unstack("label")
            a, b = np.average(rates.loc[weights.index, counts.columns], axis=0, weights=weights)
        else:
            a = b = np.nan
        yield dict(**support, cutoff=cutoff, fraction_a=a, fraction_b=b,
                   difference_pp=100 * (a - b))


def contrasts(data, primary, diagnostics=False):
    rows = []
    for a, b in combinations(primary, 2):
        for sample, part in data.groupby("sample"):
            for bins in (0, 10, 5, 20):
                for row in pair_support(part, (a, b), bins):
                    rows.append(dict(sample=sample, a=a, b=b, **row))
    return summarize_contrasts(pd.DataFrame(rows), diagnostics)


def summarize_contrasts(pairs, diagnostics, extra_keys=()):
    keys = ["a", "b", "bins", "cutoff", *extra_keys]
    summaries = []
    individual = []
    for key, block in pairs.groupby(keys):
        bins = block.bins.iloc[0]
        for floor in (10, 30, 50):
            ok = supported_pair(block.support, block.shared_bins, bins, floor)
            record = dict(zip(keys, key), floor=floor, eligible=ok.all(),
                          failed_samples=" ".join(block.loc[~ok, "sample"]))
            record.update(mean_a=np.nan, mean_b=np.nan, mean_pp=np.nan,
                          loo_min_pp=np.nan, loo_max_pp=np.nan)
            if ok.all():
                diff = block.difference_pp
                record.update(mean_a=block.fraction_a.mean(), mean_b=block.fraction_b.mean(),
                              mean_pp=diff.mean())
                record.update(leave_one_out(diff))
            summaries.append(record)
            if diagnostics:
                diagnostic = block.assign(floor=floor, supported=ok, group_eligible=ok.all())
                diagnostic.loc[~ok, ["fraction_a", "fraction_b", "difference_pp"]] = np.nan
                individual.append(diagnostic)
    # Keep support for stopped sensitivities, suppress estimates for the entire pair.
    summary = pd.DataFrame(summaries)
    if diagnostics:
        return pd.concat(individual, ignore_index=True), summary
    pairs = pairs.merge(summary[summary.floor == 10][keys + ["eligible"]], on=keys)
    pairs.loc[~pairs.eligible, ["fraction_a", "fraction_b", "difference_pp"]] = np.nan
    return pairs, summary


def supported_pair(support, shared_bins, bins, floor):
    return (support >= floor) & (shared_bins >= (2 if bins else 1))


def leave_one_out(diff):
    if len(diff) < 3:
        return dict(loo_min_pp=np.nan, loo_max_pp=np.nan)
    loo = (diff.sum() - diff) / (len(diff) - 1)
    return dict(loo_min_pp=loo.min(), loo_max_pp=loo.max())


def report(data, out, primary=PRIMARY):
    labels = data.label.unique()
    primary = [label for name in primary for label in labels if name.casefold() == label.casefold()]
    if len(primary) != 3 or len(set(primary)) != 3:
        raise ValueError(f"Expected three primary labels. Available: {sorted(data.label.unique())}")
    stats = inventory(data)
    stats["primary"] = stats.label.isin(primary)
    means = stats.groupby(["primary", "label", "cutoff"]).agg(
        pooled_N=("N", "sum"), samples_present=("fraction", "count"),
        mean_fraction=("fraction", "mean"))
    pairs, summary = contrasts(data, primary)
    out.mkdir(parents=True)
    for name, frame in [("primary", stats[stats.primary]), ("secondary", stats[~stats.primary]),
                        ("means", means.reset_index()), ("pairs", pairs), ("summary", summary)]:
        frame.to_csv(out / f"{name}.csv", index=False, na_rep="NA")


if __name__ == "__main__":
    report(load(), Path(sys.argv[1]), tuple(sys.argv[2:]) or PRIMARY)
