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


def measurements(root, meta, expected):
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
        frames.append(part.assign(depth=counts.sum(axis=0).A1,
                                  pde5a=counts[target.to_numpy()].toarray().ravel()))
    return pd.concat(frames, ignore_index=True)


def load():
    for path, digest in [(ARCHIVE, "61828ab2073e64da271dff565f80a06d"),
                         (RDS, "63fc74ba2d15ab1ac9cd9b6ada022833")]:
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "md5").hexdigest() != digest:
                raise ValueError(f"Checksum mismatch for {path}")
    expected = pd.read_csv("coverage.csv", index_col="prefix").cells.to_dict()
    with tempfile.TemporaryDirectory(dir="data") as tmp:
        root = Path(tmp)
        annotations = root / "annotations.csv"
        subprocess.run(["R", "--vanilla", "--slave", "-f", "annotations.R",
                        "--args", RDS, annotations], check=True)
        meta = pd.read_csv(annotations, keep_default_na=False)
        extract(ARCHIVE, root)
        return measurements(root, meta, expected)
