root <- normalizePath("../benchmark", winslash = "/", mustWork = TRUE)
old <- normalizePath("../depth", winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(old, "runtime", "Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
  library(jsonlite)
})
register(SerialParam())
options(mc.cores = 2)
args <- commandArgs(trailingOnly = TRUE)
group <- as.integer(args[1])
groups <- as.integer(args[2])
datasets <- args[-c(1, 2)]
ref <- readRDS(file.path(old, "reference", "BlueprintEncodeData.rds"))
trained_cache <- new.env()
dirs <- list.dirs(file.path(root, "inputs"), recursive = FALSE)
if (length(datasets)) dirs <- dirs[vapply(basename(dirs), function(x) any(startsWith(x, paste0(datasets,
  "__"))), logical(1))]
if (nzchar(Sys.getenv("BENCHMARK_SAMPLES"))) dirs <- dirs[basename(dirs) %in% readLines(Sys.getenv("BENCHMARK_SAMPLES"))]
dirs <- dirs[(seq_along(dirs) - 1)%%groups == group]
for (p in dirs) {
  if (!file.exists(file.path(p, "ready.json")))
    next
  sid <- basename(p)
  o <- file.path(root, "R_results", sid)
  dir.create(o, showWarnings = FALSE, recursive = TRUE)
  if (file.exists(file.path(o, "complete.json")))
    next
  cat("START", sid, as.character(Sys.time()), "\n")
  flush.console()
  m <- read.delim(file.path(p, "r_metadata.tsv"), check.names = FALSE)
  genes <- readLines(file.path(p, "genes.tsv"))
  x <- as(readMM(gzfile(file.path(p, "counts.mtx.gz"))), "CsparseMatrix")
  stopifnot(ncol(x) == nrow(m), nrow(x) == length(genes))
  rownames(x) <- genes
  colnames(x) <- m$barcode
  q1 <- m$frozen_QC %in% c(TRUE, "True", "TRUE")
  q2 <- m$alternative_QC %in% c(TRUE, "True", "TRUE")
  nz <- colSums(x) > 0
  # Training uses the frozen reference and exact available feature set, never test labels.
  if (!file.exists(file.path(o, "SingleR.tsv.gz"))) {
    key <- unname(tools::md5sum(file.path(p, "genes.tsv")))
    if (!exists(key, envir = trained_cache, inherits = FALSE))
      assign(key, trainSingleR(ref, labels = ref$label.main, genes = "de", de.method = "classic",
        test.genes = genes, BPPARAM = SerialParam()), envir = trained_cache)
    built <- get(key, envir = trained_cache, inherits = FALSE)
    sr <- classifySingleR(x[, nz, drop = FALSE], trained = built, prune = FALSE, BPPARAM = SerialParam())
    pred <- data.frame(barcode = m$barcode, SingleR_label = "zero_counts", SingleR_delta = NA_real_,
      SingleR_neut_score = NA_real_, SingleR_monocyte_score = NA_real_)
    pred$SingleR_label[nz] <- sr$labels
    pred$SingleR_delta[nz] <- sr$delta.next
    pred$SingleR_neut_score[nz] <- sr$scores[, "Neutrophils"]
    pred$SingleR_monocyte_score[nz] <- sr$scores[, "Monocytes"]
    thresholds <- list()
    for (domain in c("provided_cell_set", "frozen_QC", "alternative_QC")) {
      qc <- switch(domain, provided_cell_set = nz, frozen_QC = q1 & nz, alternative_QC = q2 &
        nz)
      out <- rep("QC_fail", length(qc))
      sel <- qc[nz]
      if (any(sel)) {
        ss <- sr[sel, , drop = FALSE]
        pruned <- pruneScores(ss)
        out[qc] <- ifelse(pruned, "unknown", ss$labels)
        thresholds[[domain]] <- as.list(pruneScores(ss, get.thresholds = TRUE))
      }
      pred[[paste0("SingleR_pruned_", domain)]] <- out
    }
    write.table(pred, gzfile(file.path(o, "SingleR.tsv.gz")), sep = "\t", row.names = FALSE,
      quote = FALSE)
    write_json(thresholds, file.path(o, "SingleR_pruning_thresholds.json"), pretty = TRUE,
      auto_unbox = TRUE)
    rm(sr, pred)
    gc()
    cat("SINGLER_DONE", sid, as.character(Sys.time()), "\n")
    flush.console()
  }
  if (!file.exists(file.path(o, "scDblFinder.tsv.gz"))) {
    ds <- data.frame(barcode = m$barcode, scDblFinder_score = NA_real_, scDblFinder_class = "not_run_QC_fail",
      partition = NA_character_)
    idx <- which(q1)
    failures <- list()
    if (length(idx) >= 100) {
      barcode_hash <- function(s) {
        h <- 0
        for (v in utf8ToInt(s)) h <- (h * 131 + v)%%2147483647
        h
      }
      hashes <- vapply(m$barcode[idx], barcode_hash, numeric(1))
      idx <- idx[order(hashes, m$barcode[idx])]
      splits <- split(idx, ceiling(seq_along(idx)/15000))
      for (j in seq_along(splits)) {
        ii <- splits[[j]]
        partition <- paste0(sid, "_part", j)
        ds$partition[ii] <- partition
        if (length(ii) < 100) {
          ds$scDblFinder_class[ii] <- "not_run_partition_lt100"
          next
        }
        set.seed(140918 + sum(utf8ToInt(sid)) + j)
        ans <- tryCatch(scDblFinder(SingleCellExperiment(list(counts = x[, ii, drop = FALSE])),
          clusters = FALSE, BPPARAM = SerialParam(), verbose = FALSE), error = function(e) e)
        if (inherits(ans, "error")) {
          failures[[partition]] <- conditionMessage(ans)
          ds$scDblFinder_class[ii] <- "runtime_failure"
        } else {
          ds$scDblFinder_score[ii] <- ans$scDblFinder.score
          ds$scDblFinder_class[ii] <- as.character(ans$scDblFinder.class)
        }
        rm(ans)
        gc()
        cat("DOUBLET_PART", partition, as.character(Sys.time()), "\n")
        flush.console()
      }
    } else ds$scDblFinder_class[q1] <- "not_run_sample_lt100"
    write.table(ds, gzfile(file.path(o, "scDblFinder.tsv.gz")), sep = "\t", row.names = FALSE,
      quote = FALSE)
    write_json(failures, file.path(o, "doublet_failures.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  write_json(list(sample = sid, n = nrow(m), frozen_QC = sum(q1), alternative_QC = sum(q2), unfiltered_ambient_background_available = FALSE,
    annotation_domain = "source-provided cell set", complete_time = as.character(Sys.time())),
    file.path(o, "complete.json"), pretty = TRUE, auto_unbox = TRUE)
  cat("DONE", sid, as.character(Sys.time()), "\n")
  flush.console()
  rm(x, m)
  gc()
}
writeLines(capture.output(sessionInfo()), file.path(root, "audit", paste0("R_session_group", group,
  "_", paste(datasets, collapse = "_"), ".txt")))
