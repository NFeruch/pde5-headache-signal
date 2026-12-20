# Task 002 measurement decisions

Use [GSE197289](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197289) human snRNA metadata class and cellID, mapping donors 1–3 to RNA_human_donor1–3 (GSM5912714–16). Pool technical libraries and sides within donor. For [GSE206528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206528), GEO supplies eight matrices. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9314400/) reports eight donors and links the [author metadata](https://github.com/zlyingithub/single-cell-sequence-of-human-corpora-cavernosa/tree/c187d5bfe55ae973d5e0002f9f99d46cf6254537). Use sample2 (matching GEO titles), disease and seurat_7clusters (seven major populations). Join within sample using the entire barcode with the final merge suffix restored. For Diabetes_2 convert terminal .1 to -1 and append _2. Require unique keys and retain unmatched columns separately. Audit RNA counts and features independently.

Report quartiles of column sums and positive feature counts. Keep unrepresented combinations absent and missing identities explicit. Flag strict majorities (>50% of a label within assay and disease) for review. Prefer populations represented in every donor with at least ten observations each for descriptive follow-up. This exploratory screen guards against single-digit strata and does not establish power. No pathway-based label tuning or depth-based exclusions.

## Reproduce from the repository root

Use the README Python environment, curl and bsdtar (libarchive with RAR5 support). Start with a fresh output directory name. The script verifies the extracted metadata SHA-256 before joining.

    bash reproduce.sh geo
    curl -fsSL https://raw.githubusercontent.com/zlyingithub/single-cell-sequence-of-human-corpora-cavernosa/c187d5bfe55ae973d5e0002f9f99d46cf6254537/metadata.rar -o data/metadata.rar
    echo '4ad311a8f397eda2dbc5d5054fb842e59a56a2ce05274b02b7dfd79a7b514b86  data/metadata.rar' | sha256sum -c -
    bsdtar -xkf data/metadata.rar -C data metadata.csv
    python geo_qc.py runs/check002
    for f in qc/results/*.csv; do cmp "$f" "runs/check002/${f##*/}"; done

The recorded run used libarchive via Python libarchive-c for extraction. In rows from the first seven samples, remove the checked donor prefix and space and append _1 to the remaining barcode. The eighth sample uses the Diabetes_2 rule above. Each sample is one donor. Use sample2 because sample1 has alternative disease terms and is missing for LZ052.

In snRNA.csv and scRNA.csv, N includes every column assigned to the row. p25 and p75 give the interquartile interval with linear interpolation. Mismatch counts refer only to joined records. For scRNA, cellID carries seurat_7clusters and unresolved counts missing annotations. `features.csv` lists missing pilot symbols in each supplied matrix. A blank absent field means all panel symbols have rows. The snRNA row universe is shared across the merged matrix and cannot establish prior donor-specific retention.
