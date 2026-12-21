"""Exploratory within-donor PDE5A localization in GSE206528."""
from pathlib import Path
import sys

import pandas as pd

from cavernosum import run, validated_samples
from localization import pair_support, summarize_contrasts
from smooth_muscle import KEY, populations

PAIRS = [("CC SMC", "Vessel SMC"), ("CC SMC", "PC"), ("Vessel SMC", "PC"),
         ("CC SMC", "EC"), ("CC SMC", "FB")]


def inventory(part):
    counts = part.pde5a
    n = len(part)
    depth = part.depth.quantile([.25, .5, .75])
    for cutoff in (1, 2):
        positive = counts[counts >= cutoff]
        yield dict(cutoff=cutoff, N=n, positive=len(positive),
                   fraction=len(positive) / n if n else None,
                   total=counts.sum(), mean_counts=counts.mean(),
                   positive_mean=positive.mean(), depth_p25=depth.loc[.25],
                   depth_p50=depth.loc[.5], depth_p75=depth.loc[.75])


def compare(parts, count="pde5a", excluded="pde5a", excluded_name="excluding_PDE5A"):
    for view in ("strict", "primary"):
        for a, b in PAIRS:
            left = parts[view, a]
            right = parts["broad" if b in ("EC", "FB") else view, b]
            overlap = len(left.index.intersection(right.index))
            pair = pd.concat([left, right], ignore_index=True)
            for depth, settings in [("total", (0, 10, 5, 20)), (excluded_name, (10, 5, 20))]:
                if depth == excluded_name:
                    pair = pair.assign(depth=pair.depth - pair[excluded])
                for bins in settings:
                    for row in pair_support(pair, (a, b), bins, count):
                        yield dict(view=view, a=a, b=b, overlap=overlap, depth=depth, **row)


def summaries(stats, pairs):
    keys = ["group", "view", "label", "cutoff"]
    grouped = stats.groupby(keys)
    stats["majority"] = 2 * stats.N > grouped.N.transform("sum")
    means = grouped.agg(pooled_N=("N", "sum"), donors=("donor", "size"),
                        present=("fraction", "count"), mean_fraction=("fraction", "mean"),
                        mean_counts=("mean_counts", "mean"),
                        donors_positive=("positive_mean", "count"),
                        positive_mean=("positive_mean", "mean")).reset_index()

    diagnostics, summary = pair_summaries(pairs)
    return dict(inventory=stats, means=means, pairs=diagnostics, summary=summary)


def pair_summaries(pairs, extra=()):
    extra = ["group", "view", "depth", *extra]
    diagnostics, summary = summarize_contrasts(pairs, True, extra)
    settings = extra + ["a", "b", "bins", "cutoff", "floor"]
    diff = diagnostics.difference_pp
    directions = diagnostics.assign(higher=diff > 0, tied=diff == 0, lower=diff < 0)
    directions = directions.groupby(settings).agg(
        donors=("donor", "size"), supported=("supported", "sum"),
        higher=("higher", "sum"), tied=("tied", "sum"), lower=("lower", "sum"))
    summary = summary.join(directions, on=settings, validate="one_to_one")
    summary.loc[~summary.eligible, ["higher", "tied", "lower"]] = pd.NA
    return diagnostics, summary


def report(archive, meta, baseline, sizes):
    pilot = pd.read_csv("erectile.csv")
    expected = pilot[pilot.gene == "PDE5A"].set_index("sample").detected
    stats, pairs, checks = [], [], []
    for d, subset, genes, _ in validated_samples(archive, meta, baseline, sizes, counts=["PDE5A"]):
        key = d.iloc[0][KEY].to_dict()
        gsm = key["sample"]
        if "PDE5A" not in genes or (d.PDE5A >= 1).sum() != expected[gsm]:
            raise ValueError(f"{gsm}: missing PDE5A or pilot detection mismatch")
        d["matched"] = d.index.isin(subset.index)
        checks.append(dict(**key, symbol="PDE5A", cells=len(d), matched=len(subset),
                           unmatched=len(d) - len(subset), positive=int(expected[gsm])))
        parts = {}
        for view, label, mask in populations(d):
            if view not in ("strict", "primary", "discordant", "broad"):
                continue
            part = d.loc[mask, ["depth", "PDE5A"]].rename(columns={"PDE5A": "pde5a"})
            parts[view, label] = part.assign(label=label)
            stats.extend(dict(**key, view=view, label=label, **row) for row in inventory(part))
        pairs.extend(dict(**key, **row) for row in compare(parts))
    tables = summaries(pd.DataFrame(stats), pd.DataFrame(pairs))
    tables["checks"] = pd.DataFrame(checks)
    return tables


if __name__ == "__main__":
    run(Path(sys.argv[1]), report)
