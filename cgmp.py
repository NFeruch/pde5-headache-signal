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
    if len(set(primary)) != 3 or len(primary) != 3:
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
