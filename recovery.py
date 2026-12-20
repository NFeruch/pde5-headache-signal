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


def audit(sample, original, final):
    x, genes, ids = original
    y, names, barcodes = final
    positions = match(ids, barcodes)
    symbols = genes[1].str.replace("_", "-", regex=False)
    valid = (genes[0].ne("") & symbols.ne("") & ~genes[0].duplicated(False)
             & ~symbols.duplicated(False))
    target = genes[0].eq(PDE5A)
    if (target.sum() != 1 or not target.equals(symbols.eq("PDE5A"))
            or not valid[target].item() or "PDE5A" not in names):
        raise ValueError(f"{sample}: ambiguous or missing PDE5A identity")

    # Original prevalence uses every source cell, before selecting final barcodes.
    rows = x[valid.to_numpy()]
    prevalence = rows.getnnz(axis=1)
    before = rows[:, positions]
    loc = names.get_indexer(symbols[valid])
    present = loc >= 0
    after = y.tocsr()[loc[present]]
    changed = np.zeros(len(loc), dtype=int)
    changed[present] = (before[present] != after).getnnz(axis=1)
    initial = before.getnnz(axis=1)
    retained = np.zeros(len(loc), dtype=int)
    retained[present] = after.getnnz(axis=1)
    status = np.select(
        [~present, (initial == 0) & (retained == 0), retained == 0, changed == 0],
        ["absent_row", "uninformative", "lost", "exact"], default="discordant")
    table = pd.DataFrame(dict(sample=sample, prevalence=prevalence, status=status,
                              original_positive=initial, final_positive=retained,
                              changed_entries=changed))
    table["genes"] = 1
    k = np.flatnonzero(target[valid])[0]
    j = names.get_loc("PDE5A")
    a, b = before[k].toarray().ravel(), y[j].toarray().ravel()
    summary = dict(sample=sample, original_cells=x.shape[1], matched=len(positions),
                   excluded_features=int((~valid).sum()), audited=len(loc),
                   unmapped_final=len(names) - present.sum(), gene_id=PDE5A,
                   original=int(initial[k]), final=int(retained[k]),
                   lost=int(((a > 0) & (b == 0)).sum()), gained=int(((a == 0) & (b > 0)).sum()),
                   altered_positive=int(((a > 0) & (b > 0) & (a != b)).sum()),
                   original_sum=int(a.sum()), final_sum=int(b.sum()))
    # Only rows with original signal in the matched cells can show loss.
    visible = (initial > 0) & (retained > 0)
    lost = (initial > 0) & (status == "lost")
    summary["highest_lost"] = max(prevalence[lost], default=None)
    summary["lowest_visible"] = min(prevalence[visible], default=None)
    summary["retained_value_changes"] = int(changed[visible].sum())
    for cutoff in (100, 101):
        summary[f"exceptions_ge_{cutoff}"] = int(
            (visible & (prevalence < cutoff)).sum() + (lost & (prevalence >= cutoff)).sum()
        )
    return summary, table


def run(root, final, expected, out):
    y, names, labels = final
    split = labels.str.partition("_", expand=False)
    samples = np.array([row[0] for row in split])
    barcodes = np.array([row[2] for row in split])
    if set(samples) != set(expected):
        raise ValueError("Final sample inventory mismatch")
    summaries, tables = [], []
    for sample, n in expected.items():
        mask = samples == sample
        if mask.sum() != n or not all(barcodes[mask]):
            raise ValueError(f"{sample}: invalid final inventory")
        original = read_10x(directories(root, sample))
        summary, table = audit(sample, original, (y[:, mask], names, pd.Index(barcodes[mask])))
        summaries.append(summary)
        tables.append(table)
    data = pd.concat(tables, ignore_index=True)
    data["band"] = pd.cut(data.prevalence, [-1, 98, 99, 100, 101, np.inf],
                          labels=["0-98", "99", "100", "101", "102+"])
    out.mkdir(parents=True)
    pd.DataFrame(summaries).to_csv(out / "samples.csv", index=False)
    for key in ("prevalence", "band"):
        groups = data.groupby(["sample", key, "status"], observed=True)
        groups[["genes", "original_positive", "final_positive", "changed_entries"]].sum().to_csv(
            out / f"{key}.csv")


def main(out):
    with ARCHIVE.open("rb") as stream:
        if hashlib.file_digest(stream, "md5").hexdigest() != "61828ab2073e64da271dff565f80a06d":
            raise ValueError("Original ZIP checksum mismatch")
    path = Path("data/dura-prefix.rds")
    if not path.exists():
        path = Path("data/Final_CD45_neg_Dura.rds")
    with path.open("rb") as stream:
        digest = hashlib.sha256(stream.read(128 * 1024**2)).hexdigest()
    if f"{digest}  data/dura-prefix.rds" not in Path("sums").read_text().splitlines():
        raise ValueError("Final matrix prefix checksum mismatch")
    expected = pd.read_csv("coverage.csv", index_col="prefix").cells.to_dict()
    with tempfile.TemporaryDirectory(dir="data") as tmp:
        root = Path(tmp)
        extract(ARCHIVE, root)
        run(root, matrix(read_prefix(path)), expected, out)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
