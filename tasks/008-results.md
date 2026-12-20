# Task 008 — Architect-reported real-data verification

The architect approved 0b2fb48f3ca1a9ea77efd36297b272dd700ed720
(merge a6268d2). These results were reported by text, without an independent
implementer run or reconstruction of aggregate files.

All 34 tests passed normally and under optimized Python, including 7z.
SHA-256 matched pinned values for cc.tar, metadata.rar and metadata.csv.
Checksums verified for all three generated CSVs. Each of eight matrices
contained 33,694 unique gene rows. All 2,189,874,142 entries were nonnegative
integers. No malformed or missing values, duplicate identifiers within
matrices or dimension discrepancies were found.

| GSM | Cells | Matched | Unmatched | Depth | Features |
|---|---:|---:|---:|---:|---:|
|6255907|8357|8340|17|1302–29836|803–5798|
|6255908|5571|5554|17|1245–29551|801–6444|
|6255909|11644|11554|90|1152–29770|801–6131|
|6255910|5906|5902|4|1291–29687|801–5947|
|6255911|2853|2839|14|1229–29786|803–6382|
|6255912|11179|11128|51|1132–29948|801–6815|
|6255913|9058|9043|15|1210–29836|802–6316|
|6255914|10425|10380|45|1220–27328|801–5420|

Of 64,993 cells, 64,740 reproduced author nCount_RNA and nFeature_RNA
and 253 were unmatched. Count scale is consistent with unnormalized UMIs.
Untouched Cell Ranger provenance remains unproven.

All eight matrices resolved 14 symbols each. The 88 exact mappings covered
PDE5A, PRKG1, KCNMA1, KCNMB1, KCNJ8, ABCC9, PDE1A, MYH11, CNN1, ACTA2
and TAGLN. The remaining 24 of 112 used GUCY1A3 → GUCY1A1, GUCY1B3 →
GUCY1B1 and MRVI1 → IRAG1. Symbols alone cannot establish stable Ensembl IDs.

## Additional architect inspection

seurat_11clusters and seurat_12clusters agreed exactly for the following
labels. The right column gives seurat_7clusters counts.

| Label | N | Broad labels |
|---|---:|---|
| CC SMC | 3719 | 3260 SMC, 424 EC, 29 PC, 6 FB |
| Vessel SMC | 3978 | 3978 SMC |
| PC | 1803 | 1336 PC, 457 SMC, 10 FB |

seurat_8clusters, seurat_9clusters and seurat_10clusters each contained
2,431 MFB labels and lacked annotations for all 10,380 matched Diabetes_2
cells. MFB overlapped substantially with CC SMC and PC. Equivalence to
published SMC4 remains unresolved.
