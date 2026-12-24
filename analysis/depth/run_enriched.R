root <- normalizePath("../depth", winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(root, "runtime", "Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SingleR)
  library(BiocParallel)
  library(jsonlite)
})
set.seed(120918)
options(mc.cores = 2)
register(SerialParam())
ref <- readRDS(file.path(root, "reference", "BlueprintEncodeData.rds"))
out <- file.path(root, "R_results")
dir.create(out, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
dirs <- list.dirs(file.path(root, "R_inputs"), recursive = FALSE, full.names = TRUE)
if (length(args)) dirs <- dirs[basename(dirs) %in% args]
for (p in dirs) {
  if (!file.exists(file.path(p, "ready.json")))
    next
  gsm <- basename(p)
  cat("START", gsm, format(Sys.time()), "\n")
  flush.console()
  o <- file.path(out, gsm)
  dir.create(o, showWarnings = FALSE)
  if (file.exists(file.path(o, "depth_complete.json"))) {
    cat("CACHED", gsm, "\n")
    next
  }
  meta <- read.delim(file.path(p, "candidate_metadata.tsv"), check.names = FALSE)
  genes <- readLines(file.path(p, "genes.tsv"))
  x <- as(readMM(gzfile(file.path(p, "candidates.mtx.gz"))), "CsparseMatrix")
  stopifnot(ncol(x) == nrow(meta), nrow(x) == length(genes))
  rownames(x) <- genes
  colnames(x) <- meta$barcode
  qc <- meta$frozen_qc_pass %in% c(TRUE, "True", "TRUE")
  # Reference-derived features and classifier parameters never use target labels.
  built <- trainSingleR(ref, labels = ref$label.main, genes = "de", de.method = "classic", test.genes = genes,
    BPPARAM = SerialParam())
  for (fraction in c(1, 0.5, 0.25)) {
    if (fraction == 1)
      xx <- x else {
      xx <- as(readMM(gzfile(file.path(p, paste0("candidates_depth", fraction, ".mtx.gz")))),
        "CsparseMatrix")
      rownames(xx) <- genes
      colnames(xx) <- meta$barcode
    }
    totals <- colSums(xx)
    ng <- colSums(xx > 0)
    mt <- colSums(xx[startsWith(genes, "MT-"), , drop = FALSE])
    qcf <- totals >= 300 & ng >= 200 & ifelse(totals > 0, mt/totals <= 0.2, FALSE)
    pred <- data.frame(barcode = meta$barcode, SingleR_label = "QC_fail", SingleR_pruned = "QC_fail",
      SingleR_delta = NA_real_, SingleR_neut_score = NA_real_, SingleR_monocyte_score = NA_real_)
    if (any(qcf)) {
      sr <- classifySingleR(xx[, qcf, drop = FALSE], trained = built, BPPARAM = SerialParam())
      pred$SingleR_label[qcf] <- sr$labels
      pred$SingleR_pruned[qcf] <- ifelse(is.na(sr$pruned.labels), "unknown", sr$pruned.labels)
      pred$SingleR_delta[qcf] <- sr$delta.next
      pred$SingleR_neut_score[qcf] <- sr$scores[, "Neutrophils"]
      pred$SingleR_monocyte_score[qcf] <- sr$scores[, "Monocytes"]
      rm(sr)
    }
    write.table(pred, gzfile(file.path(o, paste0("SingleR_depth", fraction, ".tsv.gz"))), sep = "\t",
      row.names = FALSE, quote = FALSE)
  }
  write_json(list(GSM = gsm, nQC = sum(qc)), file.path(o, "depth_complete.json"), auto_unbox = TRUE)
  cat(gsm, sum(qc), format(Sys.time()), "\n")
  rm(x, built)
  gc()
}
writeLines(capture.output(sessionInfo()), file.path(out, "session_enriched.txt"))
