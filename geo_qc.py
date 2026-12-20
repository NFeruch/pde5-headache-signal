import csv, gzip, tarfile
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy.sparse import csc_matrix


def unique(ids):
    ids = pd.Index(ids)
    if ids.hasnans or not ids.is_unique or "" in ids:
        raise ValueError("Missing or duplicate identifiers")
    return ids


def read_cells(stream):
    ids = unique(next(csv.reader([next(stream).decode()]))[1:])
    depth = np.zeros(len(ids), dtype=np.int64)
    features = np.zeros_like(depth)
    seen = []
    for line in stream:
        gene, raw = line.split(b",", 1)
        seen.append(gene.strip(b'"').decode())
        values = np.fromstring(raw, dtype=np.int64, sep=",")
        if len(values) != len(ids) or (values < 0).any():
            raise ValueError("Invalid RNA counts")
        depth += values
        features += values > 0
    return pd.DataFrame(dict(depth=depth, features=features), index=ids), unique(seen)


def align(frame, meta):
    unique(frame.index)
    if len(unique(meta.index).difference(frame.index)):
        raise ValueError("Metadata without matrix columns")
    joined = frame.join(meta, validate="one_to_one")
    matched = joined.index.isin(meta.index)
    for observed, reported in [("depth", "nCount_RNA"), ("features", "nFeature_RNA")]:
        joined[observed + "_mismatch"] = matched & joined[observed].ne(joined[reported])
    return joined


def nuclei():
    a = rdata.read_rds("data/GSE197289_snRNA-seq_human_raw_counts.RDS.gz")
    meta = pd.read_csv("data/GSE197289_snRNA-seq_human_barcode_meta.csv.gz", index_col="V1")
    x = csc_matrix((a.x, a.i, a.p), shape=a.Dim)
    if not meta.index.equals(pd.Index(a.Dimnames[1])) or len(meta) != 38028:
        raise ValueError("Unexpected nucleus IDs")
    d = align(pd.DataFrame(dict(depth=x.sum(axis=0).A1, features=(x > 0).getnnz(axis=0)),
                           index=meta.index), meta)
    d["sample"] = d.donor.map({1: "GSM5912714", 2: "GSM5912715", 3: "GSM5912716"})
    d["group"] = "unspecified"
    return d, unique(a.Dimnames[0])


def cells(d, meta, gsm):
    title = meta.sample2.unique().item()
    donor = meta["sample"].unique().item()
    if title == "Diabetes_2":
        d.index = d.index.str.replace(r"\.1$", "-1", regex=True) + "_2"
    else:
        if not d.index.str.startswith(donor + " ").all():
            raise ValueError("Unexpected donor prefix")
        d.index = d.index.str.removeprefix(donor + " ") + "_1"
    joined = align(d, meta)
    return joined.assign(donor=donor, sample=gsm, group=meta.disease.unique().item(),
                         title=title, cellID=joined.seurat_7clusters)


def coverage(genes):
    panel = "PDE5A PRKG1 GUCY1A1 GUCY1A3 ABCC9 KCNJ8 MYH11 CALCA".split()
    return dict(rows=len(genes), absent=" ".join(g for g in panel if g not in genes))


def summarize(d, keys):
    grouped = d.groupby(["group", "donor", "sample"] + keys, dropna=False)
    stats = grouped[["depth_mismatch", "features_mismatch"]].sum()
    stats["N"] = grouped.size()
    for metric in ("depth", "features"):
        for q in (25, 50, 75):
            stats[f"{metric}_p{q}"] = grouped[metric].quantile(q / 100)
    stats = stats.reset_index()
    labels = stats.groupby(["group", "cellID"], dropna=False)
    stats["donors_seen"] = labels.donor.transform("nunique")
    stats["donors_available"] = stats.groupby("group").donor.transform("nunique")
    stats["majority"] = 2 * stats.N > labels.N.transform("sum")
    return stats


def author_metadata():
    digest = hashlib.sha256(Path("data/metadata.csv").read_bytes()).hexdigest()
    if digest != "ae10669f06a9c552c446eaa9b046bc95a93faa3a8bd15bc6f55a895a721637b9":
        raise ValueError("Unexpected author metadata")
    return pd.read_csv("data/metadata.csv", index_col=0, low_memory=False)


def main(out):
    tg, genes = nuclei()
    inventory = {sample: coverage(genes) for sample in tg["sample"].unique()}
    meta = author_metadata()
    pilot = pd.read_csv("erectile.csv").groupby("sample").cells.first().to_dict()
    frames = []
    with tarfile.open("data/cc.tar") as archive:
        for member in archive:
            gsm, name = member.name.split("_", 1)
            title = name.split("_gene")[0].replace("non-DM", "non-DM_")
            with gzip.open(archive.extractfile(member)) as stream:
                d, genes = read_cells(stream)
            if len(d) != pilot.pop(gsm):
                raise ValueError("Pilot count mismatch")
            frames.append(cells(d, meta[meta.sample2 == title], gsm))
            inventory[gsm] = coverage(genes)
    cc = pd.concat(frames)
    if pilot or len(cc) != 64993 or cc.nCount_RNA.count() != len(meta):
        raise ValueError("Incomplete sample or metadata coverage")
    out.mkdir(parents=True)
    summarize(tg, ["class", "cellID"]).to_csv(out / "snRNA.csv", index=False, na_rep="unresolved")
    summarize(cc, ["title", "cellID"]).to_csv(out / "scRNA.csv", index=False, na_rep="unresolved")
    pd.DataFrame(inventory).T.to_csv(out / "features.csv", index_label="sample")


if __name__ == "__main__":
    import sys
    main(Path(sys.argv[1]))
