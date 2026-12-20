"""Offline validation of existing GSE206528 author identities."""
from itertools import combinations
from pathlib import Path
import sys

import pandas as pd

from cavernosum import validated_samples, run

FIELDS = [f"seurat_{i}clusters" for i in range(7, 13)]
BROAD, *MFB_FIELDS, PRIMARY, CHECK = FIELDS
EXPECTED = {"CC SMC": "SMC", "Vessel SMC": "SMC", "PC": "PC"}
PANELS = {
    "contractile": ["ACTA2", "MYH11"],
    "endothelial": ["PECAM1", "VWF"],
    "fibroblast": ["LUM", "COL1A1", "PDGFRA"],
    "pericyte": ["THY1", "STEAP4"],
    "cavernosal": ["DES", "ACTG2"],
    "vascular": ["RERGL", "NET1"],
}
MARKERS = {gene for genes in PANELS.values() for gene in genes}
KEY = ["sample", "donor", "group"]
POP = ["view", "population"]


def inventory(labels):
    rows = []
    for field in FIELDS:
        for label, n in labels[field].value_counts(dropna=False).items():
            rows.append((field, label, None, None, n))
    for a, b in combinations(FIELDS, 2):
        for (x, y), n in labels.groupby([a, b], dropna=False).size().items():
            rows.append((a, x, b, y, n))
    return pd.DataFrame(rows, columns=["field", "label", "other_field", "other_label", "N"])


def populations(d):
    for label, broad in EXPECTED.items():
        primary = d[PRIMARY].eq(label).fillna(False)
        agrees = d[BROAD].eq(broad).fillna(False)
        yield "primary", label, primary
        yield "strict", label, primary & agrees
        yield "discordant", label, primary & ~agrees
    for label in ["EC", "FB"]:
        yield "broad", label, d[BROAD].eq(label).fillna(False)
    for field in MFB_FIELDS:
        yield field, "MFB", d[field].eq("MFB").fillna(False)
    yield "unclassified", "unmatched", ~d.matched


def describe(d):
    stats, detection, scores = [], [], []
    for view, label, mask in populations(d):
        cells = d.loc[mask]
        n = len(cells)
        depth = cells.depth.quantile([.25, .5, .75])
        eligible = d[view].count() if view in MFB_FIELDS else None
        stats.append((view, label, n, eligible, *depth))
        if view == "unclassified":
            continue
        for panel, genes in PANELS.items():
            for gene in genes:
                hits = cells[gene].sum() if gene in cells else None
                rate = hits / n if n and hits is not None else None
                detection.append((view, label, n, panel, gene, gene in cells, hits, rate))
            complete = all(g in cells for g in genes)
            mean = cells[genes].sum(axis=1).mean() if n and complete else None
            scores.append((view, label, n, panel, len(genes), complete, mean))
    return {
        "populations": pd.DataFrame(stats, columns=POP + ["N", "annotated_for_mfb", "depth_p25", "depth_p50", "depth_p75"]),
        "markers": pd.DataFrame(detection, columns=POP + [
            "N", "panel", "gene", "available", "detected", "fraction"]),
        "scores": pd.DataFrame(scores, columns=POP + [
            "N", "panel", "panel_size", "complete", "mean_detected"]),
    }


def concordance(d):
    rows = []
    for label in EXPECTED:
        a = d[PRIMARY].eq(label).fillna(False)
        b = d[CHECK].eq(label).fillna(False)
        rows.append((label, (a & b).sum(), (a & ~b).sum(), (b & ~a).sum()))
    return pd.DataFrame(rows, columns=["population", "both", "only_11", "only_12"])


def report(archive, meta, baseline, sizes):
    tables = {}
    inventories = []
    for d, subset, _, _ in validated_samples(archive, meta, baseline, sizes, MARKERS):
        key = d.iloc[0][KEY].to_dict()
        d["matched"] = d.index.isin(subset.index)
        labels = d[FIELDS].copy()
        labels.loc[~d.matched] = "unmatched"
        inventories.append(labels)
        parts = describe(d)
        parts["concordance"] = concordance(d)
        parts["inventory"] = inventory(labels)
        for name, part in parts.items():
            tables.setdefault(name, []).append(part.assign(**key))
    all_labels = pd.concat(inventories, ignore_index=True)
    overall = dict.fromkeys(KEY, "overall")
    tables["inventory"].append(inventory(all_labels).assign(**overall))
    tables["concordance"].append(concordance(all_labels).assign(**overall))
    result = {name: pd.concat(parts, ignore_index=True) for name, parts in tables.items()}
    pop = result["populations"]
    pop["sparse"] = pop.N < 10
    pop["group_N"] = pop.groupby(["group", *POP]).N.transform("sum")
    pop["majority"] = 2 * pop.N > pop.group_N
    return result


if __name__ == "__main__":
    run(Path(sys.argv[1]), report)
