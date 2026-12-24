args <- commandArgs(trailingOnly = TRUE)
base <- "."
.libPaths(c("../depth/runtime/Rlibrary", .libPaths()))
suppressPackageStartupMessages(library(Matrix))
cat("Reading published Seurat object without altering it\n")
flush.console()
x <- readRDS(gzcon(gzfile(file.path(base, "covid19/GSE161918_AllBatches_SeuratObj.rds.gz"), "rb")))
cat("Object class:", class(x), "\n")
flush.console()
meta <- attr(x, "meta.data")
assays <- attr(x, "assays")
cat("Cells:", nrow(meta), "assays:", paste(names(assays), collapse = ", "), "\n")
write.table(data.frame(barcode = rownames(meta), meta, check.names = FALSE), gzfile(file.path(base,
  "audit/covid_object_metadata.tsv.gz")), sep = "\t", row.names = FALSE, quote = FALSE)
out <- list(object_class = class(x), metadata_dim = dim(meta), metadata_columns = colnames(meta),
  assays = list())
for (n in names(assays)) {
  a <- assays[[n]]
  cc <- attr(a, "counts")
  dd <- attr(a, "data")
  out$assays[[n]] <- list(counts_dim = dim(cc), data_dim = dim(dd), counts_class = class(cc),
    data_class = class(dd))
  if (!is.null(rownames(cc)))
    writeLines(rownames(cc), file.path(base, "audit", paste0("covid_", n, "_features.txt")))
}
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = TRUE), file.path(base, "audit/covid_object_schema.json"))
cat(paste(colnames(meta), collapse = " | "), "\n")
print(out$assays)
