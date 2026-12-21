"""Post hoc decomposition of the GSE206528 joint detection threshold reversal."""
from fractions import Fraction
from itertools import product
from math import isclose
from pathlib import Path
import sys

import pandas as pd

from erectile_codetection import EXCLUDED, FLOORS, GENES, codetection_samples, run
from localization import leave_one_out, pair_rates, pair_strata, supported_pair
from smooth_muscle import KEY, populations

PAIR = ("CC SMC", "Vessel SMC")
SIDES = ("cc", "vessel")
ENDPOINTS = ("j11", "j21", "j12", "j22", "l_a", "l_b", "l_ab")
LOSSES = ENDPOINTS[4:]
CATEGORIES = range(6)  # 5 represents all counts >=5.
DIRECTIONS = ("d_j11_pp", "d_j22_pp", "r_pp")
RATE_FIELDS = [f"{side}_{k}" for side in SIDES for k in ENDPOINTS]
PP_FIELDS = [f"d_{k}_pp" for k in ENDPOINTS] + ["r_pp"] + [f"contribution_{k}_pp" for k in LOSSES]
SETTINGS = ["group", "view", "depth", "bins", "floor"]


def indicators(a, b):
    return dict(j11=(a >= 1) & (b >= 1), j21=(a >= 2) & (b >= 1),
                j12=(a >= 1) & (b >= 2), j22=(a >= 2) & (b >= 2),
                l_a=(a == 1) & (b >= 2), l_b=(a >= 2) & (b == 1),
                l_ab=(a == 1) & (b == 1))


def verify(values):
    if (values["j11"] - values["j22"] != sum(values[k] for k in LOSSES)
            or values["j21"] - values["j22"] != values["l_b"]
            or values["j12"] - values["j22"] != values["l_a"]):
        raise ValueError("Joint endpoints do not reconcile with the loss categories")


def distributions(part, key):
    n = len(part)
    a, b = (part[g].clip(upper=5) for g in GENES)
    levels = ["a", "b"]
    grid = pd.MultiIndex.from_product([CATEGORIES, CATEGORIES], names=levels)
    categories = part[GENES].assign(a=a, b=b).groupby(levels)
    joint = categories[GENES].sum().assign(cells=categories.size()).reindex(grid, fill_value=0)
    counts = dict.fromkeys(ENDPOINTS, 0)
    joint_rows = []
    for (i, j), (sum_a, sum_b, cells) in joint.iterrows():
        for endpoint, hit in indicators(i, j).items():
            counts[endpoint] += int(cells) * hit
        joint_rows.append(dict(**key, pde5a_category=category(i), prkg1_category=category(j),
                               N=n, cells=cells, fraction=cells / n if n else None,
                               pde5a_counts=sum_a, prkg1_counts=sum_b))
    verify(counts)
    if (joint.cells.sum() != n or not joint[GENES].sum().equals(part[GENES].sum())
            or counts != dict(part[list(ENDPOINTS)].sum())):
        raise ValueError("Count-category totals do not match the original observations")
    marginal, descriptions = [], []
    for gene, level in zip(GENES, levels):
        by_category = joint.groupby(level=level).sum()
        positive_n = n - by_category.loc[0, "cells"]
        for i, row in by_category.iterrows():
            positive_cells = row.cells if i else 0
            marginal.append(dict(**key, gene=gene, category=category(i), N=n, cells=row.cells,
                                 fraction=row.cells / n if n else None, total_counts=row[gene],
                                 positive_N=positive_n, positive_cells=positive_cells,
                                 positive_fraction=positive_cells / positive_n if positive_n else None))
        for subset, values in (("all", part[gene]), ("positive", part.loc[part[gene] > 0, gene])):
            p25, median, p75, p90, p95 = values.quantile([.25, .5, .75, .9, .95])
            descriptions.append(dict(**key, gene=gene, subset=subset, N=len(values),
                                     total_counts=values.sum(), mean=values.mean(),
                                     p25=p25, median=median, p75=p75, p90=p90, p95=p95))
    return joint_rows, marginal, descriptions


def category(value):
    return ">=5" if value == 5 else str(value)


def contrasts(cc, vessel):
    delta = {k: 100 * (cc[k] - vessel[k]) for k in ENDPOINTS}
    verify(delta)
    contributions = {f"contribution_{k}_pp": -delta[k] for k in LOSSES}
    r = delta["j22"] - delta["j11"]
    if sum(contributions.values()) != r:
        raise ValueError("Signed contributions do not sum to the reversal")
    return dict(**{f"d_{k}_pp": v for k, v in delta.items()}, r_pp=r, **contributions)


def estimates(rows):
    if not rows:
        return {}
    support = sum(row["minimum"] for row in rows)
    rates = []
    for side in SIDES:
        values = {k: sum(row["minimum"] * Fraction(row[f"{side}_{k}_n"], row[f"N_{side}"])
                         for row in rows) / support for k in ENDPOINTS}
        verify(values)
        rates.append(values)
    cc, vessel = rates
    return {**{f"cc_{k}": v for k, v in cc.items()},
            **{f"vessel_{k}": v for k, v in vessel.items()}, **contrasts(cc, vessel)}


def measure(strata, bins):
    retained, counts, edges, limits = strata
    common = limits.notna().all().all()
    ranges = dict(depth_min_cc=limits.loc[PAIR[0], "min"], depth_max_cc=limits.loc[PAIR[0], "max"],
                  depth_min_vessel=limits.loc[PAIR[1], "min"], depth_max_vessel=limits.loc[PAIR[1], "max"],
                  common_min=limits["min"].max() if common else None,
                  common_max=limits["max"].min() if common else None)
    sums = retained.groupby(["bin", "label"])[list(ENDPOINTS)].sum()
    rows = []
    for index, sizes in counts.iterrows():
        denominators = dict(zip(SIDES, map(int, sizes)))
        row = dict(bin=int(index), minimum=min(denominators.values()))
        if bins:
            row.update(depth_lower=edges[int(index)], depth_upper=edges[int(index) + 1])
        for side, label in zip(SIDES, PAIR):
            values = sums.loc[index, label].to_dict()
            verify(values)
            row[f"N_{side}"] = denominators[side]
            row.update({f"{side}_{k}_n": int(v) for k, v in values.items()})
        rows.append(row)
    support = sum(row["minimum"] for row in rows)
    for row in rows:
        row["weight"] = Fraction(row["minimum"], support)
        row["weighted_r_pp"] = row["weight"] * estimates([row])["r_pp"]
    estimate = estimates(rows)
    if rows and sum(row["weighted_r_pp"] for row in rows) != estimate["r_pp"]:
        raise ValueError("Shared-bin contributions do not sum to the donor reversal")
    return rows, estimate, dict(bins=bins, support=support, shared_bins=len(rows), **ranges,
                               **{f"retained_{s}": sum(r[f"N_{s}"] for r in rows) for s in SIDES})


def bin_omissions(rows, floor):
    for i, omitted in enumerate(rows):
        remaining = rows[:i] + rows[i + 1:]
        support = sum(row["minimum"] for row in remaining)
        supported = supported_pair(support, len(remaining), 10, floor)
        reasons = []
        if len(remaining) < 2:
            reasons.append("fewer_than_two_shared_bins")
        if support < floor:
            reasons.append("below_support_floor")
        values = estimates(remaining) if supported else {}
        yield dict(omitted_bin=omitted["bin"], support=support, shared_bins=len(remaining),
                   supported=supported, reasons=" ".join(reasons),
                   **{k: values.get(k) for k in DIRECTIONS})


def sign(value):
    return int(value > 0) - int(value < 0)


def group_summaries(pairs):
    individual, summaries = [], []
    for key, block in pairs.groupby(SETTINGS):
        eligible = block.supported.all()
        individual.append(block.assign(group_eligible=eligible))
        row = dict(zip(SETTINGS, key),
                   eligible=eligible, donors=len(block), supported=int(block.supported.sum()),
                   failed_samples=" ".join(block.loc[~block.supported, "sample"]))
        for side in SIDES:
            row[f"majority_{side}_donors"] = " ".join(block.loc[block[f"majority_{side}"], "donor"])
        means = {k: sum(block[k]) / len(block) if eligible else None for k in RATE_FIELDS + PP_FIELDS}
        row.update({f"mean_{k}": v for k, v in means.items()})
        if eligible:
            rates = [{k: means[f"{side}_{k}"] for k in ENDPOINTS} for side in SIDES]
            for values in rates:
                verify(values)
            expected = contrasts(*rates)
            if any(means[k] != v for k, v in expected.items()):
                raise ValueError("Equal-donor decomposition failed")
        for k in PP_FIELDS:
            loo = leave_one_out(block[k]) if eligible else dict(loo_min_pp=None, loo_max_pp=None)
            row.update({f"{k}_loo_min": loo["loo_min_pp"], f"{k}_loo_max": loo["loo_max_pp"]})
        for k in DIRECTIONS:
            signs = block[k].map(sign) if eligible else None
            for direction, code in (("positive", 1), ("negative", -1), ("tied", 0)):
                row[f"{k}_{direction}"] = int(signs.eq(code).sum()) if eligible else None
        row["negative_to_positive"] = (means["d_j11_pp"] < 0 < means["d_j22_pp"]) if eligible else None
        for k in ("d_j22_pp", "r_pp", "negative_to_positive"):
            affected = None
            if eligible and len(block) >= 3:
                affected = []
                for i, item in block.iterrows():
                    remainder = block.drop(i)
                    if k == "negative_to_positive":
                        changed = (sum(remainder.d_j11_pp) < 0 < sum(remainder.d_j22_pp)) != row[k]
                    else:
                        changed = sign(sum(remainder[k])) != sign(means[k])
                    if changed:
                        affected.append(item.donor)
                affected = " ".join(affected)
            row[f"{k}_changes_without"] = affected
        summaries.append(row)
    return pd.concat(individual, ignore_index=True), pd.DataFrame(summaries)


def compare_principal(pairs, summary, replay):
    rows = []
    principal = "view == 'strict' and depth == 'total' and bins == 10 and floor == 10"
    donors = pairs.query(principal)
    grouped = summary.query(principal)
    for unit, table in (("donor", donors), ("group", grouped)):
        for row in table.to_dict("records"):
            ids = [row["sample"]] if unit == "donor" else donors.loc[donors.group.eq(row["group"]), "sample"]
            ref = [replay[sample] for sample in ids]
            supported = row["supported"] if unit == "donor" else row["eligible"]
            if bool(supported) != all(check[0] for check in ref):
                raise ValueError("Principal support differs from Task 011 replay")
            result = dict(unit=unit, group=row["group"], donor=row.get("donor"),
                          sample=row.get("sample"), supported=bool(supported))
            for i, cutoff in enumerate(("j11", "j22"), 1):
                key = f"d_{cutoff}_pp"
                current = float(row[key if unit == "donor" else "mean_" + key]) if supported else None
                previous = sum(check[i] for check in ref) / len(ref) if supported else None
                agrees = isclose(current, previous, rel_tol=0, abs_tol=1e-10) if supported else None
                result.update({key: current, f"task011_{key}": previous,
                               f"{cutoff}_delta_pp": current - previous if supported else None,
                               f"{cutoff}_agrees": agrees})
            rows.append(result)
    return rows


def report(archive, meta, baseline, sizes):
    checks, joints, marginals, stats, pairs, diagnostics, omissions = ([] for _ in range(7))
    replay = {}
    for d, key, check in codetection_samples(archive, meta, baseline, sizes):
        checks.append(check)
        d = d.assign(**indicators(d.PDE5A, d.PRKG1))
        parts = {(v, label): d.loc[mask & d.matched].assign(label=label)
                 for v, label, mask in populations(d) if v in ("strict", "primary") and label in PAIR}
        for (view, label), part in parts.items():
            joint, marginal, desc = distributions(part, dict(**key, view=view, label=label))
            joints.extend(joint)
            marginals.extend(marginal)
            stats.extend(desc)
        for view in ("strict", "primary"):
            part = pd.concat([parts[view, label] for label in PAIR])
            for depth, settings in (("total", (0, 5, 10, 20)), (EXCLUDED, (5, 10, 20))):
                basis = part if depth == "total" else part.assign(depth=part.depth - part.excluded)
                for bins in settings:
                    strata = pair_strata(basis, PAIR, bins)
                    shared, values, support = measure(strata, bins)
                    base = dict(**key, view=view, depth=depth)
                    if bins:
                        diagnostics.extend(dict(**base, bins=bins, **row) for row in shared)
                    if (view, depth, bins) == ("strict", "total", 10):
                        previous = list(pair_rates(*strata[:2], bins, "joint"))
                        ref = previous[0]
                        replay[key["sample"]] = (
                            supported_pair(ref["support"], ref["shared_bins"], bins, 10),
                            *(row["difference_pp"] for row in previous))
                        omissions.extend(dict(**base, bins=bins, floor=10, **row)
                                         for row in bin_omissions(shared, 10))
                    for floor in FLOORS:
                        ok = supported_pair(support["support"], support["shared_bins"], bins, floor)
                        pairs.append(dict(**base, **support, floor=floor, supported=ok,
                                          **(values if ok else {})))
    pairs = pd.DataFrame(pairs)
    pairs = pairs.reindex(columns=[k for k in pairs if k not in RATE_FIELDS + PP_FIELDS]
                         + RATE_FIELDS + PP_FIELDS)
    desc = pd.DataFrame(stats)
    desc["majority"] = pd.NA
    all_cells = desc["subset"].eq("all")
    n = desc.loc[all_cells, "N"]
    desc.loc[all_cells, "majority"] = 2 * n > desc[all_cells].groupby(
        ["group", "view", "label", "gene"]).N.transform("sum")
    majority = desc.loc[all_cells & desc.gene.eq(GENES[0])].set_index([*KEY, "view", "label"]).majority
    for side, label in zip(SIDES, PAIR):
        pairs = pairs.join(majority.xs(label, level="label").rename(f"majority_{side}"),
                           on=[*KEY, "view"], validate="many_to_one")
    pairs, summary = group_summaries(pairs)
    return {
        "checks": pd.DataFrame(checks), "joint_counts": pd.DataFrame(joints),
        "marginal_counts": pd.DataFrame(marginals), "distributions": desc,
        "pairs": floats(pairs), "summary": floats(summary),
        "bins": floats(pd.DataFrame(diagnostics, columns=[
            *KEY, "view", "depth", "bins", "bin",
            "minimum", "depth_lower", "depth_upper",
            *(k for s in SIDES for k in [f"N_{s}", *(f"{s}_{e}_n" for e in ENDPOINTS)]),
            "weight", "weighted_r_pp"])),
        "bin_omissions": floats(pd.DataFrame(omissions, columns=[
            "sample", "donor", "group", "view", "depth", "bins", "floor", "omitted_bin",
            "support", "shared_bins", "supported", "reasons", *DIRECTIONS])),
        "reconciliation": pd.DataFrame(compare_principal(pairs, summary, replay)),
    }


def floats(table):
    return table.map(lambda value: float(value) if isinstance(value, Fraction) else value)


if __name__ == "__main__":
    run(Path(sys.argv[1]), report)
