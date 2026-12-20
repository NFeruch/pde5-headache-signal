"""Exploratory co-detection from original dura RNA counts."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from localization import PRIMARY, load
from mural import CLUSTERS, PANEL
from recovery import PDE5A

GENES = "PDE5A GUCY1A1 GUCY1B1 PRKG1 IRAG1 KCNMA1 KCNMB1 KCNJ8 ABCC9 PDE1A".split()
ALIASES = {"GUCY1A1": "GUCY1A3", "GUCY1B1": "GUCY1B3", "IRAG1": "MRVI1"}
PAIRS = [("PDE5A", b) for b in GENES[1:]] + [("GUCY1A1", "GUCY1B1"), ("KCNJ8", "ABCC9")]


def resolve(sample, genes, counts, audit):
    ids = genes[0].str.replace(r"\.\d+$", "", regex=True)
    duplicate = ids.duplicated(False)
    values = {}
    for gene in GENES + PANEL:
        names = [gene, ALIASES[gene]] if gene in ALIASES else [gene]
        hits = np.flatnonzero(genes[1].isin(names))
        if not len(hits):
            if gene in PANEL:
                raise ValueError(f"{sample}: missing score marker {gene}")
            audit.append((sample, gene, None, None, None, "unavailable"))
            values[gene] = np.nan
            continue
        i = hits[0]
        if (len(hits) != 1 or duplicate.iloc[i] or not ids.iloc[i].startswith("ENSG")
                or (gene == "PDE5A" and ids.iloc[i] != PDE5A)):
            raise ValueError(f"{sample}: ambiguous feature {gene}")
        symbol = genes.iloc[i, 1]
        audit.append((sample, gene, genes.iloc[i, 0], ids.iloc[i], symbol,
                      "exact" if symbol == gene else "alias"))
        values[gene] = counts[i].toarray().ravel()
    return values


def read_data():
    audit = []
    data = load(lambda sample, genes, counts: resolve(sample, genes, counts, audit))
    features = pd.DataFrame(audit, columns=["sample", "gene", "original_id", "ensembl",
                                            "original_symbol", "status"])
    if (features.groupby("gene").ensembl.nunique().gt(1).any()
            or features.groupby("ensembl").gene.nunique().gt(1).any()):
        raise ValueError("Inconsistent feature mapping across samples")
    return data, features


def populations(data, primary):
    labels = {name.casefold(): name for name in data.label.unique()}
    if (len(primary) != 3 or len({name.casefold() for name in primary}) != 3
            or len(labels) != data.label.nunique() or any(name.casefold() not in labels for name in primary)):
        raise ValueError("Supply mural, fibroblast and endothelial labels in order")
    for name in primary:
        label = labels[name.casefold()]
        yield "Final_Celltypes", label, data[data.label == label]
    mural = data[data.label == labels[primary[0].casefold()]]
    for field in CLUSTERS:
        for label, group in mural.groupby(field):
            yield field, label, group
    score = mural[PANEL].gt(0).sum(axis=1)
    for level in range(5):
        yield "score", str(level), mural[score == level]
    yield "binary", ">=2", mural[score >= 2]
    yield "binary", "<2", mural[score < 2]


def baseline(a, b, depth, bins):
    """Fixed-margin expectation on all cells, support on common depth only."""
    edges = np.unique(np.quantile(depth, np.linspace(0, 1, bins + 1)))
    index = np.searchsorted(edges[1:-1], depth, side="left")
    n = np.bincount(index)
    na = np.bincount(index, weights=a)
    nb = np.bincount(index, weights=b)
    expected = (na * nb / n.clip(min=1)).sum()
    variable = (na > 0) & (na < n) & (nb > 0) & (nb < n)
    shared = support = 0
    if a.any() and not a.all():
        lo = max(depth[a].min(), depth[~a].min())
        hi = min(depth[a].max(), depth[~a].max())
        keep = (depth >= lo) & (depth <= hi)
        left = np.bincount(index[keep & a], minlength=len(n))
        right = np.bincount(index[keep & ~a], minlength=len(n))
        minima = np.minimum(left, right)
        shared, support = np.count_nonzero(minima), minima.sum()
    return dict(expected=expected, variable_bins=variable.sum(), occupied_bins=(n > 0).sum(),
                shared_bins=shared, support=support)


def measure(part, key, markers, pairs, depths):
    n = len(part)
    counts = {g: part[g].to_numpy() for g in GENES}
    depth = part.depth.to_numpy()
    for cutoff in (1, 2):
        base = dict(**key, cutoff=cutoff, N=n)
        detected = {}
        for gene, x in counts.items():
            row = dict(**base, gene=gene, status="absent_population" if not n else "unavailable")
            if n and np.isfinite(x).all():
                detected[gene] = x >= cutoff
                row.update(status="measured", positive=detected[gene].sum(),
                           fraction=detected[gene].mean(), total_counts=x.sum())
            markers.append(row)
        for first, second in PAIRS:
            pair = dict(**base, first=first, second=second)
            a, b = detected.get(first), detected.get(second)
            ok = a is not None and b is not None
            status = "measured" if ok else ("unavailable" if n else "absent_population")
            row = dict(**pair, status=status, first_n=np.nan, second_n=np.nan,
                       first_rate=np.nan, second_rate=np.nan, joint=np.nan, joint_rate=np.nan,
                       first_given_second=np.nan, second_given_first=np.nan)
            if ok:
                joint = (a & b).sum()
                row.update(first_n=a.sum(), second_n=b.sum(), first_rate=a.mean(),
                           second_rate=b.mean(), joint=joint, joint_rate=joint/n,
                           second_given_first=joint/a.sum() if a.any() else np.nan,
                           first_given_second=joint/b.sum() if b.any() else np.nan)
            pairs.append(row)
            for basis in ("total", "excluded"):
                if ok:
                    z = depth if basis == "total" else depth - counts[first] - counts[second]
                    if (z < 0).any():
                        raise ValueError("Negative residual depth")
                for bins in (10, 5, 20):
                    result = dict(**pair, basis=basis, bins=bins, status=status,
                                  support=np.nan, expected_rate=np.nan, excess_pp=np.nan)
                    if ok:
                        stats = baseline(a, b, z, bins)
                        result.update(stats, observed=joint, expected_rate=stats["expected"]/n,
                                      excess_pp=100*(joint-stats["expected"])/n)
                        if stats["variable_bins"] == 0:
                            result["status"] = "fixed_margins"
                        elif stats["shared_bins"] < 2:
                            result["status"] = "insufficient_bins"
                    depths.append(result)


def summarize(table, keys, metrics):
    rows = []
    for key, block in table.groupby(keys):
        row = dict(zip(keys, key), pooled_N=block.N.sum())
        for metric in metrics:
            row[metric] = row[metric + "_loo_min"] = row[metric + "_loo_max"] = np.nan
            values = block[metric]
            row[metric + "_samples"] = values.count()
            if values.notna().all():
                row[metric] = values.mean()
                if len(values) >= 3:
                    loo = (values.sum() - values) / (len(values) - 1)
                    row[metric + "_loo_min"] = loo.min()
                    row[metric + "_loo_max"] = loo.max()
        rows.append(row)
    return pd.DataFrame(rows)


def report(data, features, out, primary=PRIMARY):
    markers, pairs, depths = [], [], []
    for field, label, group in populations(data, primary):
        for sample in sorted(data["sample"].unique()):
            part = group[group["sample"] == sample]
            measure(part, dict(sample=sample, field=field, population=label), markers, pairs, depths)
    markers, pairs, depths = map(pd.DataFrame, (markers, pairs, depths))
    base = ["field", "population", "cutoff"]
    pair_keys = base + ["first", "second"]
    depth_keys = pair_keys + ["basis", "bins"]
    outputs = dict(features=features, markers=markers, pairs=pairs)
    outputs["marker_means"] = summarize(markers, base + ["gene"], ["fraction"])
    outputs["pair_means"] = summarize(pairs, pair_keys, [
        "first_rate", "second_rate", "joint_rate", "second_given_first", "first_given_second"])
    summaries = []
    for floor in (10, 30, 50):
        passed = depths.status.eq("measured") & depths.support.ge(floor)
        depths[f"supported_{floor}"] = passed
        block = depths.copy()
        block.loc[~passed, ["expected_rate", "excess_pp"]] = np.nan
        summary = summarize(block, depth_keys, ["expected_rate", "excess_pp"])
        failed = depths.loc[~passed].groupby(depth_keys)["sample"].agg(" ".join)
        summary = summary.join(failed.rename("failed_samples"), on=depth_keys)
        summary["floor"] = floor
        summary["eligible"] = summary.excess_pp_samples == data["sample"].nunique()
        summaries.append(summary)
    depths.loc[~depths.supported_10, ["expected_rate", "excess_pp"]] = np.nan
    outputs["depth"] = depths
    outputs["depth_means"] = pd.concat(summaries)
    out.mkdir(parents=True)
    for name, frame in outputs.items():
        frame.to_csv(out / f"{name}.csv", index=False, na_rep="NA")


if __name__ == "__main__":
    report(*read_data(), Path(sys.argv[1]), tuple(sys.argv[2:]) or PRIMARY)
