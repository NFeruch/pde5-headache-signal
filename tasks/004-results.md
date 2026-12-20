# Task 004 — Dura measurement recovery

## Architect verification — passed

The architect ran unmodified recovery.py at 2e7ef37 against both verified publisher files with Python 3.12.16, pinned dependencies and standalone 7za 25.01 exposed as 7z. All 15 tests passed normally and under -O. All 12,037 cells matched. All seven sample targets agreed. PDE5A fell from 308 to 170 detections, with 138 losses, no gains and no altered positives.

Across gene-sample vectors the architect reported 72,764 exact positive, 17,435 completely lost, 731 uninformative shared and zero discordant vectors. Each sample had 23 unmapped final features. Minimum visible prevalence was 100 in every sample, yet 263 exceptions to retention at ≥100 and a highest lost prevalence of 118 rule out that simple deterministic rule. The precise implementation remains unknown.

No verification ZIP accompanied the handoff. These results come from the architect. No aggregate CSVs were reconstructed.

## Earlier implementation environment

**Independent study audit blocked by acquisition.** Zenodo returned HTTP 403 for range requests for both study files, citing unusual network traffic. Retrying the ZIP outside the sandbox also returned 403. Neither file was cached. The smallest intervention is to supply the original ZIP and the first 128 MiB of the final RDS (or the full RDS) in data/.

## Evidence available

[Reference table](../recovery/reference.csv) pairs architect-supplied targets with the committed dura_prefix.csv. Sample denominators agree with coverage.csv and sum to 12,037. All seven pilot totals match the final targets (170 positives). The architect's original targets sum to 308. This aggregate difference cannot verify individual losses or unchanged retained counts. The analysis does not read these targets.

[Ensembl GRCh38](https://rest.ensembl.org/lookup/id/ENSG00000138735?content-type=application/json) identifies ENSG00000138735 as human PDE5A, HGNC:8784. Checking each original feature list, matching the cells and establishing the retention pattern remain pending. The [architect's validation](001-full-validation.md) establishes that the pinned final matrix matches native RNA counts.

## Reproduction

Use Python 3.12 with requirements.txt and a 7-Zip command named 7z on PATH. The local archive test used Debian 7zip 25.01 standalone 7za under that name. Place [RawData_210723.zip](https://zenodo.org/records/6473604/files/RawData_210723.zip) in data/ alongside dura-prefix.rds or Final_CD45_neg_Dura.rds. Use a fresh output path and allow disk space for the nested archive and extracted matrices.

    python -m unittest -v
    python -O -m unittest -v
    python recovery.py runs/recovery004

All 15 tests passed in both modes, including a synthetic ZIP containing Raw_Files/scRNA_Raw_Files.7z, a tumor directory, reordered barcodes, changed and missing values, ambiguous features and prevalence 99, 100 and 101. No study-derived recovery tables were generated.

The script verifies ZIP MD5 61828ab2073e64da271dff565f80a06d and the final prefix SHA-256 before analysis. It expects one Matrix Market 10x directory per sample beneath a matching MEN name or MEN name with _DURA, excluding _TUMOR. It supports plain and gzipped matrix, barcode and feature files. These layout assumptions remain untested on the source. Within sample, match exact barcodes first, allowing only a unique terminal -1 normalization. Stop on unmatched cells or ambiguous matrices. No external donor crosswalk is inferred.

## Reading the aggregate outputs

- samples.csv reports matched and source sizes, feature exclusions, PDE5A detections, count sums, paired losses, gains and changed positives. Compare sample, matched, original and final with the reference table after running. Audit all final cells regardless of annotation.
- prevalence.csv groups genes by positive cells in the entire original sample. Exclude empty or duplicated IDs and symbols after Seurat underscore-to-hyphen conversion. Match remaining symbols exactly. Inspect unmapped final rows separately before drawing conclusions about naming differences.
- band.csv highlights the boundary. For each shared row compare every aligned count. Exact means an unchanged positive vector, lost means all matched signal disappeared, discordant means other differences, and uninformative means both vectors are zero. Absent final rows are separate. The retained_value_changes field counts unequal entries among genes positive on both sides.
- Compare highest lost and lowest visible prevalence and exceptions to ≥100 and >100. Only shared rows positive in the original matched subset inform these diagnostics. A perfect split would still leave the precise filtering implementation and timing unresolved. No biological contrasts were performed.
