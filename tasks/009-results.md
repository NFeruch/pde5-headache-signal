# Task 009 — Architect-reported verification and decision

The architect approved f9c0b550fd5c0d3cee6a3a0585d85f2da1ac1cec
(merge 35b4f70). The architect reported these real-data results by text.
The implementer did not independently reproduce them.

All 38 tests passed normally and under optimized Python, including 7z.
Both original input checksums and all five output checksums passed.
Independent architect checks reproduced annotation inventories, membership
comparisons, population counts, marker detections, panel means and majority
and sparsity flags. Output rows were inventory 3,549, concordance 27,
populations 120, markers 1,456 and scores 672.

All 64,993 cells were retained, including 64,740 matched and 253 unmatched.
Fields 11 and 12 agreed by barcode across all eight donors for all three labels.

| Population | Primary | Strict | Discordant |
|---|---:|---:|---:|
| CC SMC | 3719 | 3260 | 459 |
| Vessel SMC | 3978 | 3978 | 0 |
| PC | 1803 | 1336 | 467 |

All 13 markers were available. All six predefined panel directions held
in every donor for both primary and strict populations. Each view had
seven within-group majority flags and no sparse rows. Thirteen discordant
rows were sparse.

In an additional independent architect diagnostic, both PECAM1 and VWF
were detected in 330/459 discordant versus 26/3260 strict CC SMC cells.
Both endothelial and both contractile markers were detected in 320/459
versus 25/3260, respectively. No specific contamination mechanism follows.

MFB membership was identical across fields 8–10 (2,431 observed cells).
All 10,380 matched Diabetes_2 cells lacked these annotations. SMC4
equivalence remains unresolved. All SMC1–4 correspondences are provisional.

## Architect decision for subsequent signaling work

Use strict CC SMC, Vessel SMC and PC as principal populations. Retain
[Task 009](009.md) primary author populations as mandatory sensitivity
analyses and report discordant cells separately. Keep the historical names.
