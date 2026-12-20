library(Matrix)
if (requireNamespace("SeuratObject", quietly = TRUE))
    print(packageVersion("SeuratObject"))

obj <- readRDS("data/Final_CD45_neg_Dura.rds")
print(class(obj))
print(obj@version)
print(obj@active.assay)
for (name in names(obj@assays)) {
    a <- obj@assays[[name]]
    print(list(assay = name, class = class(a), slots = names(attributes(a))))
    for (layer in intersect(c("counts", "data", "scale.data"), names(attributes(a))))
        print(list(layer = layer, dimensions = dim(slot(a, layer))))
    if (!is.null(attr(a, "layers"))) print(lapply(a@layers, dim))
}
print(lapply(obj@commands, function(cmd) cmd@call.string))
x <- obj@assays[["RNA"]]@counts
stopifnot(inherits(x, "dgCMatrix"), validObject(x))
print(lapply(dimnames(x), head))
meta <- obj@meta.data
stopifnot(identical(rownames(meta), colnames(x)), identical(names(obj@active.ident), colnames(x)))
print(names(meta))
prefix <- sub("_.*", "", colnames(x))
print(table(prefix, obj@active.ident))
for (field in grep("ident|donor|patient|sample|cell.?type|annot|tissue", names(meta),
                   value = TRUE, ignore.case = TRUE)) {
    print(field)
    print(table(prefix, meta[[field]], useNA = "ifany"))
}
stopifnot(!file.exists("RNA.rds"))
saveRDS(x, "RNA.rds", compress = FALSE)
