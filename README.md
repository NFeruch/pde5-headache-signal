# PDE5 headache signal

Exploratory reanalysis of human RNA data. No drug exposure or headache outcomes were measured in this analysis. See PILOT.md for study sources and PLAN.md for the exploratory extension.

## What changed
Among 1,108 PDE5A-positive neuronal nuclei, 1,022 also had PRKG1. Grouping by donor, author cellID and ten bins of total RNA per donor gives 992.65 expected overlaps under conditional independence. The difference is modest and concentrated in the two larger donors. See overlap.csv for five and twenty bins and stricter thresholds. This descriptive comparison cannot establish a mechanism.

The first sparse counts object in Zenodo 6473604 Final_CD45_neg_Dura.rds has 12,037 columns. All 170 PDE5A detections occur in MEN05 and MEN08. MYH11 and KCNJ8 are also confined to those prefixes. Other prefixes contain thousands of detected genes. Cell composition or sample-specific filtering could explain zeros. Do not assume each prefix had the same genes available. Verify assay identity, original feature lists and sample labels before biological interpretation.

## Reproduce
Follow PILOT.md, then run python dura.py. The downloader requests only the first 128 MiB of the Zenodo file, enough for the complete first matrix. The script checks the decompressed matrix prefix against our local fingerprint, not the publisher's full-file checksum. It reconstructs an R serialization stream for that object using the original header and validates sparse structure and unique column labels. This is a file-specific pilot reader. Prefixes are barcode groups, not independently verified donors. No direct cross-tissue comparisons.

Source https://zenodo.org/records/6473604. AI-assisted, unpublished, no independent review.

## Sample coverage control
After observing the two-prefix pattern, we checked every gene in the matrix. Of 13,012 genes with at least one detection, 326 (including PDE5A) appeared exclusively in both MEN05 and MEN08. Among 11,163 genes detected in at least 170 cells, 183 shared that pattern. This descriptive check cannot distinguish cell composition from differences in upstream filtering. See dura_control.csv.
