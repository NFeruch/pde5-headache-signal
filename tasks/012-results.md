# Task 012 — Architect-reported verification and decision

The architect approved `56a275f589b7a10ca24f4624d0ccf7c320632c8a`
(merged in `45ce1fc09ed54e41fa75b9587a2b69bc37acfd3b`). The architect
independently executed and reviewed [Task 012](012.md) on the original
GSE206528 inputs and reported the results by text. The implementer
verified synthetic fixtures separately. This record contains the
architect's reported findings and fingerprints.

## Reproducibility and checks

Python 3.12.16, 7-Zip 25.01, NumPy 2.3.5, pandas 3.1.2,
SciPy 1.17.0 and rdata 1.1.0. All 55 tests passed normally and under
optimized Python. Two fresh real-data runs produced byte-identical
outputs across all nine CSVs.

| Input | SHA-256 |
|---|---|
| `data/cc.tar` | `4acecfadcc4d9c3869679eff4793f11b7972754c148e9b5f490d97b9e39e316d` |
| `data/metadata.csv` | `ae10669f06a9c552c446eaa9b046bc95a93faa3a8bd15bc6f55a895a721637b9` |

| Output | Rows | SHA-256 |
|---|---:|---|
| `bin_omissions.csv` | 78 | `51b55cd16d222c79ebbbf6c40a411b02839d77405168afc09069d5b582cb423a` |
| `bins.csv` | 1,045 | `786d319c623eb69594059b22190585de8c634b66c66a7b0888260a4dbb5a496e` |
| `checks.csv` | 8 | `b42adafd7abdca778d32ec44c3a4999caf05adc654afc59e490fc63e4d35e176` |
| `distributions.csv` | 128 | `f33eae668ce3765fd9a2daedb1cc606743b070108cfec8f80fff63894160be1d` |
| `joint_counts.csv` | 1,152 | `b9c11b6b3a81bb4210ec25ed818a7ba7460394a21883a11fdd67387e35bfd9ce` |
| `marginal_counts.csv` | 384 | `2e14e8652b057c389559edffcfab2d569a1e309eec28c895412bfc55b6182b41` |
| `pairs.csv` | 336 | `e494c2cd394c68dd89230415ab1cda960b661f2b16de8f780dffb20b8c17bc7c` |
| `reconciliation.csv` | 11 | `30d63f39816e4e77dc696b592d2410d2536595d4306ce1d0a012629f69396273` |
| `summary.csv` | 126 | `f9b0fe74f6520e4aa2dff0515b28672d585fae4347ebe35a05222a3a324c273e` |

The independent raw matrix recount covered 64,993 columns, with 64,740
matched and 253 unmatched. Across all columns, 19,256 had PDE5A
detections and 11,984 had PRKG1 detections at ≥1 count.

The architect independently verified distributions, uncapped sums,
measured zeros, quantiles, majority flags, both decomposition identities,
common weights, depth edges, support, suppression, bin and donor
omissions, and group summary calculations. All 22 rounded principal
comparisons passed the specified [Task 011](011-results.md)
tolerances. The architect also compared both endpoints across all
336 matched settings against the archived Task 011 results and
reported no discrepancies.

## Principal decomposition

The setting is strict CC SMC minus Vessel SMC, adjusted for total RNA
depth with 10 bins and floor 10. All values are in percentage points
(pp). J11, J21, J12 and J22 are the oriented contrasts at the indicated
PDE5A and PRKG1 cutoffs. R is J22 minus J11. The last three columns
are the signed contributions to R for PDE5A=1 with PRKG1≥2,
PRKG1=1 with PDE5A≥2, and both genes at count one, respectively.
DMED means are descriptive only.

| Group | J11 | J21 | J12 | J22 | R | A | B | AB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Normal | −3.2684 | −0.3946 | +7.4949 | +9.4517 | +12.7202 | +1.9569 | +9.8463 | +0.9170 |
| non-DM | −5.2357 | −4.8375 | −3.5200 | −1.7171 | +3.5186 | +1.8029 | +3.1204 | −1.4047 |
| DMED | +2.2336 | +4.1876 | +0.9554 | +1.3941 | −0.8395 | +0.4387 | −2.7935 | +1.5153 |

| Group | Donor | J11 | J22 | R | A | B | AB |
|---|---|---:|---:|---:|---:|---:|---:|
| Normal | LZ037 | +13.5134 | +9.5393 | −3.9741 | +2.2358 | +2.2222 | −8.4321 |
| Normal | LZ043 | −20.0902 | +15.3211 | +35.4113 | +0.7576 | +34.0188 | +0.6349 |
| Normal | LZ044 | −3.2284 | +3.4949 | +6.7233 | +2.8773 | −6.7020 | +10.5480 |
| non-DM | LZ040 | −4.8042 | +3.6919 | +8.4960 | +3.2193 | +5.2161 | +0.0606 |
| non-DM | LZ041 | +5.8642 | +8.5802 | +2.7160 | +2.1914 | −0.2160 | +0.7407 |
| non-DM | LZ045 | −16.7671 | −17.4234 | −0.6563 | −0.0020 | +4.3612 | −5.0156 |
| DMED | LZ046 | −2.6321 | −2.6269 | +0.0052 | +1.3048 | −3.7022 | +2.4026 |
| DMED | LZ052 | +7.0993 | +5.4151 | −1.6842 | −0.4274 | −1.8848 | +0.6280 |

## Support and sensitivity

Of 336 donor comparisons, 258 were supported. Of 126 group summaries,
73 were eligible. All 78 principal bin omissions retained support.

In Normal, principal leave-one-donor-out R ranged from +1.3746 to
+21.0673 pp. Removing LZ043 eliminated the negative-to-positive reversal
in all 12 eligible adjusted configurations. The principal J11 and J22
without LZ043 were +5.1425 and +6.5171 pp. The PRKG1 single-count
contribution without LZ043 ranged from −2.9824 to −1.8067 pp across those
settings. Across supported adjusted Normal settings, R ranged from
+12.720 to +14.348 pp under strict and +14.868 to +16.181 pp under
primary labels. Higher floors did not preserve complete adjusted Normal
group support.

The Normal group reversal persisted under every single-bin omission
in the principal setting. Recomputed group R ranged from +11.271 to
+14.115 pp. All Normal donors retained positive J22 under each omission.
The architect reported these individual sign changes (zero-based bins).

| Contrast | Donor and bins |
|---|---|
| J11 | LZ044 (5) |
| J22 | LZ040 (8) |
| R | LZ041 (2, 7), LZ045 (5, 9), LZ046 (2, 3, 6, 7, 9) |

In non-DM, principal leave-one-donor-out R ranged from +1.0299 to
+5.6060 pp. Removing LZ045 changed the sign of group J22.

## Architect interpretation

The PRKG1 single-count category was the largest signed contribution to
the Normal group reversal. Both the attribution and the reversal were
sensitive to donor inclusion. The positive Normal J22 contrast was
more stable within these data and remains exploratory. The approval
covers the reported count decomposition and excludes further threshold
optimization, mechanistic attribution, and functional or therapeutic
conclusions.
