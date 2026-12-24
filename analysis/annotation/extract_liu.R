# Read archived object directly. Retain un-enriched observations and their exact cell keys.
base <- normalizePath("..", winslash = "/")
.libPaths(c(file.path(base, "depth/runtime/Rlibrary"), .libPaths()))
suppressPackageStartupMessages(library(Matrix))
out <- "inputs/liu"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
p <- file.path(base, "studies/covid19/GSE161918_AllBatches_SeuratObj.rds.gz")
cat("Reading source", as.character(Sys.time()), "\n")
flush.console()
x <- readRDS(gzcon(gzfile(p, "rb")))
m <- attr(x, "meta.data")
a <- attr(x, "assays")
stopifnot(nrow(m) == 411902, !anyDuplicated(rownames(m)), all(m$Sorted %in% c("Y", "N")))
keep <- which(m$Sorted == "N")
stopifnot(length(keep) == 260456)
writeLines(rownames(m)[keep], file.path(out, "barcodes.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
for (name in c("CITE", "RNA")) {
  z <- attr(a[[name]], "counts")
  stopifnot(identical(colnames(z), rownames(m)), is(z, "dgCMatrix"))
  cat("Matrix", name, dim(z), "\n")
  flush.console()
  w <- z[, keep, drop = FALSE]
  stopifnot(all(colSums(w) == m[[paste0("nCount_", name)]][keep]))
  writeLines(rownames(w), file.path(out, paste0(name, "_features.txt")))
  writeBin(w@i, file.path(out, paste0(name, ".i")), size = 4L)
  writeBin(w@p, file.path(out, paste0(name, ".p")), size = 4L)
  con <- file(file.path(out, paste0(name, ".x")), "wb")
  for (k in seq(1, length(w@x), by = 2e+06)) {
    v <- w@x[k:min(k + 1999999, length(w@x))]
    stopifnot(all(v == as.integer(v)), all(v >= 0))
    writeBin(as.integer(v), con, size = 4L)
  }
  close(con)
  cat("DONE", name, nrow(w), ncol(w), length(w@x), "\n")
  flush.console()
  rm(w)
  gc()
}
writeLines("CITE and RNA exact identity and library totals PASS", file.path(out, "SUCCESS"))
