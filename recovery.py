"""Compare original 10x expression counts with the verified final RNA matrix."""
import gzip
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

import numpy as np
import pandas as pd
from scipy.io import mmread

from dura import matrix, read_prefix

ARCHIVE = Path("data/RawData_210723.zip")
PDE5A = "ENSG00000138735"


def extract(path, root):
    nested = root / "scRNA_Raw_Files.7z"
    with zipfile.ZipFile(path) as archive:
        with archive.open("Raw_Files/scRNA_Raw_Files.7z") as src, nested.open("xb") as dst:
            shutil.copyfileobj(src, dst)
    subprocess.run(["7z", "x", str(nested.resolve()), "-xr!*_TUMOR", "-aos"],
                   cwd=root, check=True, stdout=subprocess.DEVNULL)


def directories(root, sample):
    candidates = []
    for path in root.rglob("matrix.mtx*"):
        parts = path.relative_to(root).parts
        if any(part.upper().endswith("_TUMOR") for part in parts):
            continue
        if any(re.fullmatch(sample + r"(_DURA)?", part, re.I) for part in parts):
            candidates.append(path)
    if len(candidates) != 1:
        raise ValueError(f"{sample}: expected one non-tumor matrix, found {candidates}")
    return candidates[0]


def read_10x(path):
    def table(pattern):
        file, = path.parent.glob(pattern)
        return pd.read_csv(file, sep="\t", header=None, dtype=str, keep_default_na=False)

    ids = pd.Index(table("barcodes.tsv*")[0])
    genes = table("features.tsv*" if list(path.parent.glob("features.tsv*")) else "genes.tsv*")
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as stream:
        x = mmread(stream).tocsr()
    if x.shape != (len(genes), len(ids)) or not np.isfinite(x.data).all() or (
        (x.data <= 0).any() or (x.data != np.floor(x.data)).any()
    ):
        raise ValueError("Invalid original counts or dimensions")
    if 2 in genes:
        keep = genes[2].eq("Gene Expression")
        genes, x = genes.loc[keep], x[keep.to_numpy()]
    return x, genes.iloc[:, :2].reset_index(drop=True), ids


def match(ids, final):
    if not ids.is_unique or not final.is_unique:
        raise ValueError("Duplicate barcode")
    positions = ids.get_indexer(final)
    if (positions < 0).any():
        # Accept a single-library suffix only when the mapping stays one-to-one.
        ids = ids.str.removesuffix("-1")
        final = final.str.removesuffix("-1")
        if not ids.is_unique or not final.is_unique:
            raise ValueError("Ambiguous barcode suffix")
        positions = ids.get_indexer(final)
    if (positions < 0).any():
        raise ValueError("Unmatched final barcode")
    return positions
