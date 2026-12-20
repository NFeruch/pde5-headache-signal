# Task 001 verification

Baseline `49a12a8b733dd4887f3555570bbb01aa77eea9e2` after fetching main and fast-forwarding work from 45955a7. Linux x86-64, Debian 13, 30 GiB disk available, 16 GiB memory available and 16 GiB cgroup limit, no swap. Python 3.12.14 in the existing isolated .venv matched requirements.txt (numpy 2.3.5, pandas 3.1.2, rdata 1.1.0, scipy 1.17.0). R was initially absent. For a synthetic smoke check only, Debian packages extracted under /tmp supplied R 4.5.0, Matrix 1.7-3 and lattice 0.22-7. SeuratObject was unavailable.

## Pilot reproduction — pass

The architect independently ran commit `469fc6a` with authenticated cached inputs. All four tests passed under both normal and optimized Python. All nine CSVs matched the GitHub reference files byte for byte, including dura.csv, dura_prefix.csv, coverage.csv and dura_control.csv. This verifies pilot reproduction. Complete-object validation remains pending.

### Initial implementation run

After inspecting fetch.sh, I used the following baseline commands. The download stopped at Zenodo. I proceeded with the three verified inputs only.

    source .venv/bin/activate
    mkdir /tmp/pilot001
    git archive HEAD | tar -x -C /tmp/pilot001
    cd /tmp/pilot001
    mkdir original
    mv *.csv original/
    bash -x fetch.sh
    sha256sum -c sums
    python tg.py
    python cc.py
    for f in *.csv; do cmp "$f" "original/$f"; done

NCBI served all three files with matching SHA-256. Both baseline and hardened runs matched class.csv, cellID.csv, sensitivity.csv, overlap.csv and erectile.csv byte for byte. The expected rdata warning about the missing dgCMatrix constructor leaves the slots available. Ordered barcodes and RNA totals passed.

| Donor | Neuronal nuclei | PDE5A ≥1 | Both ≥1 | Expected, ten bins |
|---|---:|---:|---:|---:|
| 1 | 1946 | 602 | 560 | 544.12 |
| 2 | 1785 | 482 | 439 | 425.53 |
| 3 | 142 | 24 | 23 | 23.00 |

Inventory across 38,028 nuclei gives 3,873 neuronal, 1,108 PDE5A positive and 1,022 joint detections. Rounded donor expectations sum to 992.65. The code bins depth within donor then crosses bins with cellID. PLAN.md could be read as binning within each subtype. I preserved the implemented endpoint. Eight erectile samples total 64,993 cells and 19,256 PDE5A detections.

In the initial implementation run, no fresh comparison was possible for dura.csv, dura_prefix.csv, coverage.csv or dura_control.csv. In the archived tables, coverage sizes agree with every prefix and sum to 12,037. All five gene totals agree with dura.csv. MEN05 and MEN08 contribute 64 and 106 PDE5A detections. The 326 matching genes (183 at ≥170 cells) and two-count totals cannot be recomputed from those summaries.

## Complete object — blocked

Both `bash fetch.sh full` and `bash fetch.sh pilot` returned curl error 22, HTTP 403. Zenodo explicitly restricted the network for unusual traffic. Direct, range, download query, record API and file content API requests failed, including an outside-sandbox retry of the file. No full MD5, assay identity, layer dimensions, identifiers, annotations, donor mapping, command history or aligned count equality could be verified. Supply the untouched [file](https://zenodo.org/records/6473604/files/Final_CD45_neg_Dura.rds) as data/Final_CD45_neg_Dura.rds or restore Zenodo access. Full mode accepts only MD5 63fc74ba2d15ab1ac9cd9b6ada022833 and derives the independently fingerprinted prefix without a second network request.

### What the paper resolves

[PMC9088131, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9088131/) reports Cell Ranger 3.0.1, GRCh38-3.0.0 and Seurat cell QC (<500 features, >10% mitochondrial transcripts, sample-specific upper 7% of counts, plus >6,000 features for DURA08). The authors normalized by chemistry, selected variable features, integrated batches and rescaled subsets. These steps do not establish which genes survived in each RNA counts matrix. I found no per-sample minimum-cell rule for genes in the reported methods or supplementary tables.

[Additional file 1, Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9088131.1/13073_2022_1051_MOESM1_ESM.docx) lists DURA05/06 as 3′ and DURA08/09/10/11/13 as 5′. MEN08, for example, denotes a separate tumor. If suffixes correspond, each chemistry includes both positive and zero groups. [Additional file 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC9088131.1/13073_2022_1051_MOESM3_ESM.xlsx) reports 20,551–25,539 genes per original dura library. Those metrics cover broader cell populations than the pilot subset.

The five zero groups still have 8,152–10,899 detected genes and 63–184 PRKG1-positive columns each. MEN09 has higher median total counts than positive MEN08. Neither an empty library nor a simple median-depth ordering explains the split. Shared patterns across hundreds of genes warrant checking upstream filtering. Cell composition, sampling variation, and absent features filled with zeros at merge remain possible. Even exact agreement with the full processed matrix cannot distinguish these. Compare pre-merge feature lists and counts for the retained barcodes with source matrices and processing code before treating zeros as measurements. No protein activity or headache causality follows.

## Hardening — pass on available inputs

From the repository root with .venv active, `bash reproduce.sh geo` and `PYTHONOPTIMIZE=1 bash reproduce.sh geo` passed. Both `python -m unittest -v` and `python -O -m unittest -v` passed four tests covering interrupted and corrupt downloads, existing files, serialization mismatch, label checks, invalid counts, reorderings and changed values. A temporary two-cell S4 fixture with a five-gene dgCMatrix passed native export via `R --vanilla --slave -f inspect.R`, Python slot reading, self-comparison and all four report writers. This fixture did not exercise actual Seurat metadata or authenticate the pilot stream. The architect subsequently verified the pilot outputs as recorded above. Full mode remains unverified on study data.
