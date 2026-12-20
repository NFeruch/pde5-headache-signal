# PDE5 headache signal

Exploratory reanalysis of human RNA data. No drug exposure or headache outcomes were measured in this analysis. See PILOT.md for study sources and PLAN.md for the exploratory extension.

## What changed
Among 1,108 PDE5A-positive neuronal nuclei, 1,022 also had PRKG1. Grouping by donor, author cellID and ten bins of total RNA per donor gives 992.65 expected overlaps under conditional independence. The difference is modest and concentrated in the two larger donors. See overlap.csv for five and twenty bins and stricter thresholds. This descriptive comparison cannot establish a mechanism.

The first sparse counts object in Zenodo 6473604 Final_CD45_neg_Dura.rds has 12,037 columns. All 170 PDE5A detections occur in MEN05 and MEN08. MYH11 and KCNJ8 are also confined to those prefixes. Other prefixes contain thousands of detected genes. Cell composition or sample-specific filtering could explain zeros. Do not assume each prefix had the same genes available. Verify assay identity, original feature lists and sample labels before biological interpretation.

## Reproduce
Use Linux with Python 3.12, Bash, curl and GNU coreutils. From the repository root in a fresh checkout run

    python3.12 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python -O -m unittest -v
    bash reproduce.sh full

Full mode requires R and Matrix. It checks the publisher MD5 before native loading, checks a separate 128 MiB extract against the pilot SHA-256, records assay and metadata summaries in inspection.txt, then compares the prefix against RNA counts by gene, barcode and value. It expects a legacy Seurat RNA assay with a dgCMatrix counts slot. Review the inspection output before interpreting labels. If the layout differs, investigate before changing the reader.

Use `bash reproduce.sh geo` for GEO alone or `bash reproduce.sh pilot` for GEO plus the range request. Pilot mode checks the downloaded SHA-256 and a local fingerprint of the embedded matrix before reconstructing its R stream. It cannot verify the complete object, assay or donors. See [task 001 verification](tasks/001-results.md).

Full mode uses flock (util-linux). Rerun `bash fetch.sh full` to resume an interrupted transfer from `data/Final_CD45_neg_Dura.rds.part`. Only a matching publisher MD5 permits publication. If the checksum fails or the server refuses ranges, move the partial file aside to restart.

Inputs are cached in data/. A checksum failure stops the run and preserves the existing file. Move a bad cache entry aside before retrying. Each run writes to a fresh directory under runs/ and compares generated tables byte for byte with the committed CSVs. Direct scripts refuse to replace CSVs. PILOT.md preserves the original procedure.

Source https://zenodo.org/records/6473604. AI-assisted, unpublished, no independent review.

## Sample coverage control
After observing the two-prefix pattern, we checked every gene in the matrix. Of 13,012 genes with at least one detection, 326 (including PDE5A) appeared exclusively in both MEN05 and MEN08. Among 11,163 genes detected in at least 170 cells, 183 shared that pattern. This descriptive check cannot distinguish cell composition from differences in upstream filtering. See dura_control.csv.
