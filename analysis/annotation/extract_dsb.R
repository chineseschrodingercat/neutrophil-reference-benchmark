old <- normalizePath("../depth", winslash = "/")
.libPaths(c(file.path(old, "runtime", "Rlibrary"), .libPaths()))
library(Matrix)
f <- "../studies/covid19/GSE161918_AllBatches_SeuratObj.rds.gz"
o <- readRDS(gzcon(gzfile(f, "rb")))
m <- attr(o, "meta.data")
a <- attr(attr(o, "assays")[["CITE"]], "data")
ii <- which(m$Sorted == "N")
stopifnot(identical(colnames(a), rownames(m)), identical(colnames(a)[ii], readLines("inputs/liu/barcodes.txt")))
keys <- c("CD66b", "CD15", "CD16", "CD193", "CD3", "CD19", "CD56", "CD14", "HLA-DR", "CD20", "CD5",
  "CD11b", "CD10", "CD41", "CD79b")
stopifnot(all(keys %in% rownames(a)))
xx <- t(as.matrix(a[keys, ii]))
stopifnot(all(is.finite(xx)), any(xx < 0))
tmp <- "inputs/liu/dsb.tsv.gz"
g <- gzfile(paste0(tmp, ".part"), "wt")
write.table(data.frame(barcode = rownames(xx), xx, check.names = FALSE), g, sep = "\t", row.names = FALSE,
  quote = FALSE)
close(g)
stopifnot(file.rename(paste0(tmp, ".part"), tmp))
print(dim(xx))
print(range(xx))
