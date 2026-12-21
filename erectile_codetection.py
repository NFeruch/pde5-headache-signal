"""Exploratory donor-level PDE5A and PRKG1 co-detection in GSE206528."""
from fractions import Fraction
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from cavernosum import run, validated_samples
from erectile_localization import compare, pair_summaries
from localization import leave_one_out
from smooth_muscle import BROAD, KEY, PRIMARY, populations

GENES = ["PDE5A", "PRKG1"]
EXCLUDED = "excluding_PDE5A_PRKG1"
FLOORS = (10, 30, 50)


def inventory(part):
    n = len(part)
    quartiles = part.depth.quantile([.25, .5, .75]).tolist()
    for cutoff in (1, 2):
        pde5a, prkg1 = (part[gene].ge(cutoff) for gene in GENES)
        counts = dict(pde5a=pde5a.sum(), prkg1=prkg1.sum(), both=(pde5a & prkg1).sum(),
                      pde5a_only=(pde5a & ~prkg1).sum(), prkg1_only=(~pde5a & prkg1).sum(),
                      neither=(~pde5a & ~prkg1).sum())
        yield dict(cutoff=cutoff, N=n, **counts,
                   **{f"{k}_fraction": v / n if n else None for k, v in counts.items()},
                   prkg1_given_pde5a=counts["both"] / counts["pde5a"] if counts["pde5a"] else None,
                   pde5a_given_prkg1=counts["both"] / counts["prkg1"] if counts["prkg1"] else None,
                   depth_p25=quartiles[0], depth_p50=quartiles[1], depth_p75=quartiles[2])


def depth_bins(depth, bins):
    if depth.empty:
        return pd.Series(index=depth.index, dtype=int)
    edges = np.unique(depth.quantile(np.linspace(0, 1, bins + 1)))
    return pd.Series(np.searchsorted(edges[1:-1], depth, side="left"), index=depth.index)


def marginal_expectation(part, strata, cutoff):
    counts = part[GENES + ["joint"]].ge(cutoff)
    counts["bin"] = strata
    counts["subtype"] = part.subtype
    grouped = counts.groupby(["bin", "subtype"], dropna=False)
    margins = grouped[GENES + ["joint"]].sum()
    n = grouped.size()
    lower = (margins.PDE5A + margins.PRKG1 - n).clip(lower=0)
    upper = margins[GENES].min(axis=1)
    informative = lower < upper
    observed = int(margins.joint.sum())
    expected = sum(Fraction(int(a) * int(b), int(size))
                   for a, b, size in zip(margins.PDE5A, margins.PRKG1, n))
    diff = observed - expected
    return dict(N=len(part), observed=observed, expected=float(expected),
                observed_minus_expected=float(diff),
                excess_pp=float(100 * diff / len(part)) if len(part) else np.nan,
                strata=len(n), informative_strata=int(informative.sum()),
                fixed_strata=int((~informative).sum()), informative_cells=int(n[informative].sum()))


def expectation(parts, d):
    for view in ("strict", "primary"):
        selected = {label: part for (kind, label), part in parts.items() if kind in (view, "broad")}
        # Use the union of barcodes for the edges, even when a reference overlaps a mural label.
        base = d.loc[d.index.isin(pd.concat(selected.values()).index)]
        for depth, values in (("total", base.depth), (EXCLUDED, base.depth - base.excluded)):
            for bins in (5, 10, 20):
                strata = depth_bins(values, bins)
                for label, part in selected.items():
                    for cutoff in (1, 2):
                        row = marginal_expectation(part, strata.reindex(part.index), cutoff)
                        yield dict(view=view, label=label, depth=depth, bins=bins,
                                   cutoff=cutoff, bin_base_N=len(base), **row)


def excess_summaries(rows):
    keys = ["group", "view", "label", "depth", "bins", "cutoff"]
    individual, summaries = [], []
    for key, block in rows.groupby(keys):
        for floor in FLOORS:
            ok = block.N.ge(floor) & block.informative_strata.gt(0)
            eligible = ok.all()
            donor = block.assign(floor=floor, supported=ok, group_eligible=eligible)
            donor.loc[~ok, "excess_pp"] = np.nan
            individual.append(donor)
            row = dict(zip(keys, key), floor=floor, donors=len(block), supported=int(ok.sum()),
                       eligible=eligible, failed_samples=" ".join(block.loc[~ok, "sample"]),
                       mean_observed_fraction=np.nan, mean_expected_fraction=np.nan,
                       mean_pp=np.nan, higher=None, tied=None, lower=None,
                       loo_min_pp=np.nan, loo_max_pp=np.nan)
            if eligible:
                diff = block.excess_pp
                row.update(mean_observed_fraction=(block.observed / block.N).mean(),
                           mean_expected_fraction=(block.expected / block.N).mean(),
                           mean_pp=diff.mean(), higher=int(diff.gt(0).sum()),
                           tied=int(diff.eq(0).sum()), lower=int(diff.lt(0).sum()),
                           **leave_one_out(diff))
            summaries.append(row)
    return pd.concat(individual, ignore_index=True), pd.DataFrame(summaries)


def codetection_samples(archive, meta, baseline, sizes):
    pilot = pd.read_csv("erectile.csv")
    expected = pilot[pilot.gene == "PDE5A"].set_index("sample").detected
    for d, subset, genes, _ in validated_samples(archive, meta, baseline, sizes, counts=GENES):
        key = d.iloc[0][KEY].to_dict()
        for gene in GENES:
            if gene not in genes:
                raise ValueError(f"{key['sample']}: missing {gene}")
        positive = int(d.PDE5A.ge(1).sum())
        if positive != expected[key["sample"]]:
            raise ValueError(f"{key['sample']}: PDE5A pilot detection mismatch")
        checks = dict(**key, pde5a_symbol="PDE5A", prkg1_symbol="PRKG1", cells=len(d),
                      matched=len(subset), unmatched=len(d) - len(subset),
                      pde5a=positive, prkg1=int(d.PRKG1.ge(1).sum()))
        d["matched"] = d.index.isin(subset.index)
        d["joint"] = d[GENES].min(axis=1)
        d["excluded"] = d[GENES].sum(axis=1)
        yield d, key, checks


def report(archive, meta, baseline, sizes):
    checks, stats, pairs, residuals = [], [], [], []
    for d, key, check in codetection_samples(archive, meta, baseline, sizes):
        checks.append(check)
        parts = {}
        columns = ["depth", "joint", "excluded", *GENES]
        for view, label, mask in populations(d):
            if view not in ("strict", "primary", "discordant", "broad"):
                continue
            subtype = PRIMARY if view == "broad" else BROAD
            part = d.loc[mask & d.matched, [*columns, subtype]].rename(columns={subtype: "subtype"})
            parts[view, label] = part.assign(label=label)
            stats.extend(dict(**key, view=view, label=label, **row) for row in inventory(part))
        for outcome in ("joint", "PRKG1"):
            pairs.extend(dict(**key, outcome=outcome, **row)
                         for row in compare(parts, outcome, "excluded", EXCLUDED))
        residuals.extend(dict(**key, **row) for row in expectation(parts, d))
    inv = pd.DataFrame(stats)
    inv["majority"] = 2 * inv.N > inv.groupby(["group", "view", "label", "cutoff"]).N.transform("sum")
    pairs, summary = pair_summaries(pd.DataFrame(pairs), ["outcome"])
    excess, excess_summary = excess_summaries(pd.DataFrame(residuals))
    return dict(checks=pd.DataFrame(checks), inventory=inv, pairs=pairs, summary=summary,
                excess=excess, excess_summary=excess_summary)


if __name__ == "__main__":
    run(Path(sys.argv[1]), report)
