# Task 003 — eligibility audit

The [frozen plan](../analysis/PLAN.md) precedes the audit. All three GEO SHA-256 checks passed. Regenerating Task 002 from the matrices and pinned metadata reproduced all three tables byte for byte. No new detection or contrast estimates were calculated.

| Planned pair | 10 | 30 | 50 |
|---|---|---|---|
| TG PEP and NF | Eligible | Eligible | Ineligible |
| SMC and EC in each of Normal, non-DM and DMED | Eligible | Eligible | Eligible |

[Trigeminal inventory](../analysis/results/snRNA.csv) retains 38,028 nuclei. Donor 3 has 36 PEP nuclei and no NP row in Task 002. The new explicit NP row denotes an absent population. The ten-nucleus screen agrees with Task 002. [Erectile inventory](../analysis/results/scRNA.csv) retains 64,993 cells including 253 unresolved. SWC passes only within non-DM at ten, consistent with deferring comparisons across groups. Non-DM PC fails at 30 and MAC at 50.

Each status describes a donor at the indicated floor. Group flags require every donor and all-groups flags require every group in that assay. sample_N includes unresolved cells. label_N and majority refer to the group total for that label. These denominators do not measure gene detection. A measured zero would require an available feature and a nonempty denominator.

[Identifier audit](../analysis/results/features.csv) uses the verified Task 002 panel inventory after unique row checks. The three TG samples share a single GUCY1A1 row in the merged matrix. Each of eight erectile matrices supplies GUCY1A3. See the [dated correction](002-results.md). No aliases were summed.

## Reproduction

Use the [Task 002 environment and metadata](../qc/README.md) and fresh output paths.

    bash fetch.sh geo
    python geo_qc.py runs/task003
    python eligibility.py runs/task003 runs/audit003
    for f in analysis/results/*.csv; do cmp "$f" "runs/audit003/${f##*/}"; done
    python -m unittest
    python -O -m unittest

All 11 tests passed in each mode. Review the comparable-depth support rule before Task 004. Eligibility alone cannot establish depth overlap.
