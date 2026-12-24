source("libpaths.R")
dir.create("inputs/reference", recursive = TRUE, showWarnings = FALSE)
e <- new.env()
n <- load("sources/31562957_covid.combined_final.Robj", envir = e)
stopifnot(identical(n, "covid.combined_final"))
z <- e[[n]]
m <- attr(z, "meta.data")
x <- attr(attr(z, "assays")[["RNA"]], "counts")
stopifnot(length(unique(rownames(m))) == nrow(m), ncol(x) == 80994, identical(rownames(m), colnames(x)),
  min(x@x) >= 0, all(x@x == round(x@x)))
print(table(m$celltype1, m$celltype2))
print(summary(colSums(x) - m$nCount_RNA))
write.table(data.frame(barcode = rownames(m), sample = m$patientID, group = m$celltype1, subgroup = m$celltype2,
  umi = m$nCount_RNA), "inputs/reference/meta.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(rownames(x), "inputs/reference/RNA_features.txt")
writeBin(x@i, "inputs/reference/RNA.i", size = 4L)
writeBin(x@p, "inputs/reference/RNA.p", size = 4L)
writeBin(as.integer(x@x), "inputs/reference/RNA.x", size = 4L)
writeLines("PASS", "inputs/reference/SUCCESS")
