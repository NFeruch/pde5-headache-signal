# Task 011 — Architect-reported verification and decision

The architect approved `239a7f2583dac0a09e3747a4d79edd52c3a7a1f3`
(merged in `59c6b6ea5d99b9e31905b9fddaeb2ffc79fcfbdd`). The architect
independently executed and reviewed [Task 011](011.md) on the original
GSE206528 inputs and reported the results by text. The implementer
verified the synthetic fixtures separately. The aggregate CSVs from the
architect's run were not reconstructed.

## Reproducibility and checks

Python 3.12.16, 7-Zip 25.01, NumPy 2.3.5, pandas 3.1.2,
SciPy 1.17.0 and rdata 1.1.0. All 48 tests passed normally and under
optimized Python. Two fresh real-data runs produced byte-identical
outputs.

| Input | SHA-256 |
|---|---|
| `data/cc.tar` | `4acecfadcc4d9c3869679eff4793f11b7972754c148e9b5f490d97b9e39e316d` |
| `data/metadata.csv` | `ae10669f06a9c552c446eaa9b046bc95a93faa3a8bd15bc6f55a895a721637b9` |

| Output | Rows | SHA-256 |
|---|---:|---|
| `checks.csv` | 8 | `b42adafd7abdca778d32ec44c3a4999caf05adc654afc59e490fc63e4d35e176` |
| `inventory.csv` | 176 | `b6318c4da6f580f2d4687e12a5d97e7acef56386dc3ce57422c60185635698b6` |
| `pairs.csv` | 6,720 | `4cd71e8c321d4fedd6e87c83c48bffeb5ba13c9c5b0eaf59b822729a0d5370f2` |
| `summary.csv` | 2,520 | `77e32c164efca688b3f0053743feae5101c1e7f0136adbdd4baf1a15817710e8` |
| `excess.csv` | 2,880 | `a4a936e65adead2ada613e1e9cf94132c33bf64e4427cdd544be46664314252c` |
| `excess_summary.csv` | 1,080 | `31d0897fb10848e22e3156e84cfd9599f2655e27743a32c860489687c21049b4` |

The recount covered 64,993 columns, including 64,740 matched and 253
unmatched. Across all columns, 19,256 had PDE5A detections and 11,984 had
PRKG1 detections at ≥1 count. The independent raw matrix recount verified
unique target rows, barcode joins, RNA depth and feature totals.

Independent calculations verified inventories, contingency cells,
conditional rates, quartiles, population membership reconciliation,
overlaps, majority flags, paired estimates, depth adjustment, support,
expectation strata, fixed margins, suppression, group summaries,
direction counts and leave-one-out estimates. The architect found no
result-changing discrepancies.

## Principal contrast and sensitivity

Principal contrast is strict CC SMC minus Vessel SMC in joint detection
at ≥1 count for both genes, adjusted for total RNA depth with 10 bins
and floor 10. All differences and ranges are in percentage points (pp).

| Group | Equal-donor mean | Leave-one-out range |
|---|---:|---:|
| Normal | −3.2684 | [−11.6593, +5.1425] |
| non-DM | −5.2357 | [−10.7856, +0.5300] |
| DMED | +2.2336 | — |

| Group | Donor | Principal | Adjusted ≥2 |
|---|---|---:|---:|
| Normal | LZ037 | +13.51 | +9.54 |
| Normal | LZ043 | −20.09 | +15.32 |
| Normal | LZ044 | −3.23 | +3.49 |
| non-DM | LZ040 | −4.80 | +3.69 |
| non-DM | LZ041 | +5.86 | +8.58 |
| non-DM | LZ045 | −16.77 | −17.42 |
| DMED | LZ046 | −2.63 | −2.63 |
| DMED | LZ052 | +7.10 | +5.42 |

The two-donor DMED mean is descriptive only.

| Comparison or excess estimate (pp) | Normal | non-DM | DMED |
|---|---:|---:|---:|
| CC SMC − Vessel SMC, raw strict joint ≥1 | −0.4643 | +2.7525 | +10.5165 |
| CC SMC − Vessel SMC, adjusted primary joint ≥1 | −5.6229 | −9.0434 | −0.0747 |
| CC SMC − Vessel SMC, adjusted strict joint ≥2 | +9.4517 | −1.7171 | +1.3941 |
| CC SMC − Vessel SMC, adjusted strict PRKG1 ≥1 | −2.1919 | −4.3803 | +0.8830 |
| CC SMC − Vessel SMC, adjusted strict PRKG1 ≥2 | +6.9582 | −3.8320 | +0.5497 |
| CC SMC, principal excess joint detection | +0.9155 | +0.4885 | +1.1165 |
| Vessel SMC, principal excess joint detection | +1.0107 | +0.6039 | +1.1245 |
| CC SMC − PC, principal joint settings | +9.0925 | +5.8737 | +11.4003 |
| Vessel SMC − PC, principal joint settings | +9.0942 | +12.0521 | +9.5652 |
| CC SMC − EC, principal joint settings | +37.1496 | +53.3829 | +48.0934 |
| CC SMC − FB, principal joint settings | +32.9444 | +42.5756 | +47.8143 |

| Support check | Supported or eligible | Total |
|---|---:|---:|
| Donor paired estimates | 5,464 | 6,720 |
| Group paired summaries | 1,624 | 2,520 |
| Donor excess estimates | 2,718 | 2,880 |
| Group excess summaries | 930 | 1,080 |

## Architect interpretation

At ≥2 counts and floor 10, adjusted joint differences were positive in
all three Normal donors under both annotation views across 5, 10 and 20
bins and both depth definitions. Equal-donor means ranged from +8.305 to
+10.808 pp for strict and +8.225 to +12.192 pp for primary. Higher floors
did not restore complete Normal-group support. The threshold reversal
remains exploratory and the ≥1 cutoff remains principal. RNA detection
provides no evidence of functional activity on its own.
