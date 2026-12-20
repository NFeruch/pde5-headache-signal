# Task 001 — complete dura object validation

Architect follow-up to [the implementation report](001-results.md), 2026-12-19. The complete [Zenodo record 6473604](https://zenodo.org/records/6473604) Final_CD45_neg_Dura.rds was reconstructed from overlapping HTTP downloads. Size 2,652,332,524 bytes. Publisher MD5 63fc74ba2d15ab1ac9cd9b6ada022833 and the repository SHA-256 for its first 128 MiB both passed.

## Result

Used inspect.R and dura.py at d128d1a, with R 4.5.0 and Matrix 1.7-3. Ran the inspection and comparison steps directly in an isolated directory with the verified file under data/. The complete wrapper and fresh remote transfer were not tested together. Run bash reproduce.sh full to repeat the core comparison.

Seurat 3.2.0, active RNA assay. Counts, data and scale.data each 13,013 × 12,037. The integrated assay has empty counts and 11,516 × 12,037 data and scale.data. Native RNA counts and the pilot matrix match exactly after alignment, including all 25,772,904 nonzero entries. All four dura tables matched byte for byte. Metadata order, RNA totals, feature counts, sample prefixes and active labels agreed for every column.

## Exploratory follow-up

Cells with at least one PDE5A count / total for each author label. All remaining samples had zero detections.

| Author annotation | MEN05 | MEN08 | Other five combined | All |
|---|---:|---:|---:|---:|
| Mural cells | 19/176 | 74/592 | 0/600 | 93/1368 |
| Fibroblasts | 41/1028 | 11/694 | 0/2410 | 52/4132 |
| Endothelial cells | 4/482 | 12/3247 | 0/2428 | 16/6157 |
| Putative tumor cluster | 0/1 | 8/130 | 0/1 | 8/132 |
| Immune overlap | 0/32 | 1/81 | 0/135 | 1/248 |

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9088131/) reports matching population sizes. Keep the object's Sample labels verbatim. The paper uses DURA identifiers for dura and MEN for tumor in Table S1. Internal prefix agreement does not independently prove an external crosswalk. Excluding the last two categories leaves 161 detections among 11,657 cells.

All seven samples include mural cells. Their total absence cannot explain the split. Smaller subpopulations, sampling, different sequencing depths and pre-merge gene filtering remain unresolved. The command history includes integration, scaling and clustering but does not establish original per-sample retention. The five zeros are observations in a processed matrix only. Do not select only positive samples for inference, compare across tissues directly, or infer drug response.

## Additional R checks after inspect.R

```r
x <- obj@assays[["RNA"]]@counts
m <- obj@meta.data
stopifnot(identical(rownames(m),colnames(x)),all(m$nCount_RNA==colSums(x)),all(m$nFeature_RNA==diff(x@p)),all(m$Sample==sub("_.*","",colnames(x))),all(as.character(m$Final_Celltypes)==as.character(obj@active.ident)))
for(s in unique(m$Sample)){
 i <- which(m$Sample==s)
 y <- x[,i]
 n <- rowSums(y>0)
 print(list(sample=s,genes_at_1_to_10=tabulate(n,10)))
 print(table(m$Final_Celltypes[i],y["PDE5A",]>0))
}
```
