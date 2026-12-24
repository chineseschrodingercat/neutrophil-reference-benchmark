root <- normalizePath("../benchmark", winslash = "/", mustWork = TRUE)
old <- normalizePath("../depth", winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(old, "runtime/Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(BiocParallel)
  library(jsonlite)
})
register(SerialParam())
ref <- readRDS(file.path(old, "reference/BlueprintEncodeData.rds"))
out <- list()
for (s in c("hatje__Donor1_RBCdepl_10Xfixed", "kwok__S066", "abc__nBM1", "plaque__GSM8029950")) {
  p <- file.path(root, "inputs", s)
  m <- read.delim(file.path(p, "r_metadata.tsv"))
  genes <- readLines(file.path(p, "genes.tsv"))
  x <- as(readMM(gzfile(file.path(p, "counts.mtx.gz"))), "CsparseMatrix")
  rownames(x) <- genes
  colnames(x) <- m$barcode
  q <- m$frozen_QC %in% c(TRUE, "True", "TRUE")
  z <- x[, q, drop = FALSE]
  # Direct native convenience call with native pruning on the exact QC query population.
  sr <- SingleR(test = z, ref = ref, labels = ref$label.main, genes = "de", de.method = "classic",
    BPPARAM = SerialParam())
  saved <- read.delim(gzfile(file.path(root, "R_results", s, "SingleR.tsv.gz")), check.names = FALSE)
  stopifnot(identical(saved$barcode, m$barcode))
  pr <- ifelse(is.na(sr$pruned.labels), "unknown", sr$pruned.labels)
  ok1 <- identical(as.character(sr$labels), as.character(saved$SingleR_label[q]))
  ok2 <- identical(as.character(pr), as.character(saved$SingleR_pruned_frozen_QC[q]))
  err <- max(abs(sr$scores[, "Neutrophils"] - saved$SingleR_neut_score[q]))
  stopifnot(ok1, ok2, err < 1e-10)
  out[[s]] <- list(n = sum(q), labels_identical = ok1, pruning_identical = ok2, max_neutrophil_score_difference = err)
  cat("PARITY_PASS", s, sum(q), "\n")
  rm(x, z, sr)
  gc()
}
write_json(out, file.path(root, "audit/SingleR_native_parity.json"), pretty = TRUE, auto_unbox = TRUE)
