library(Matrix)
args <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(args[1])
m <- obj@meta.data
ids <- colnames(obj@assays[["RNA"]]@counts)
stopifnot(identical(ids, rownames(m)), !anyDuplicated(ids),
          identical(as.character(m$Sample), sub("_.*", "", ids)),
          !anyNA(m$Final_Celltypes))
out <- data.frame(sample = m$Sample, barcode = sub("^[^_]+_", "", ids),
                     label = m$Final_Celltypes)
if (length(args) == 3) {
    x <- obj@assays[["RNA"]]@counts
    stopifnot(sum(rownames(x) == "RGS5") == 1)
    out$final_RGS5 <- as.numeric(x["RGS5", ])
    clusters <- m[, c("seurat_clusters", "seurat_clusters_modified")]
    stopifnot(!anyNA(clusters))
    out <- cbind(out, clusters)
}
write.csv(out, args[2], row.names = FALSE)
