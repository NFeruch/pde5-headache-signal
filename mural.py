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
    rows = {}
    for marker in ["PDE5A"] + MARKERS:
        match = ids.eq(RGS5[marker]) if marker in RGS5 else symbols.eq(marker)
        if match.sum() != 1:
            raise ValueError(f"Expected one feature for {marker}")
        i = np.flatnonzero(match)[0]
        if (not ids.iloc[i].startswith("ENSG") or ids.duplicated(False).iloc[i]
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
