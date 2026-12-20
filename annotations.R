library(Matrix)
args <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(args[1])
m <- obj@meta.data
ids <- colnames(obj@assays[["RNA"]]@counts)
stopifnot(identical(ids, rownames(m)), !anyDuplicated(ids),
          identical(as.character(m$Sample), sub("_.*", "", ids)),
          !anyNA(m$Final_Celltypes))
write.csv(data.frame(sample = m$Sample, barcode = sub("^[^_]+_", "", ids),
                     label = m$Final_Celltypes), args[2], row.names = FALSE)
