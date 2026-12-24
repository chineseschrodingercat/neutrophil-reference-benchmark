# Run from quality. Rebuild full SingleR scores and prune within each sample and mask.
base <- normalizePath("..", winslash = "/")
old <- file.path(base, "depth")
benchmark_dir <- file.path(base, "benchmark")
.libPaths(c(file.path(old, "runtime", "Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(BiocParallel)
})
register(SerialParam())
options(mc.cores = 1)
stopifnot(as.character(packageVersion("SingleR")) == "2.14.2")
a <- commandArgs(trailingOnly = TRUE)
worker <- as.integer(a[1])
workers <- as.integer(a[2])
dir.create("native", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), sprintf("native/session_%d.txt", worker))
ref <- readRDS(file.path(old, "reference", "BlueprintEncodeData.rds"))
cache <- new.env()
common <- paste0("MT-", c("ATP6", "CO1", "CO2", "CO3", "CYB", "ND1", "ND2", "ND3", "ND4", "ND4L",
  "ND5", "ND6"))
low <- function(y) {
  d <- mad(y)
  if (d == 0)
    rep(TRUE, length(y)) else y >= median(y) - 3 * d
}
high <- function(y) {
  d <- mad(y)
  if (d == 0)
    rep(TRUE, length(y)) else y <= median(y) + 3 * d
}
process_sample <- function(id) {
  out <- file.path("native", paste0(id, ".tsv.gz"))
  if (file.exists(out))
    return(invisible(NULL))
  cat(format(Sys.time()), " START ", id, "\n")
  flush.console()
  p <- file.path(benchmark_dir, "inputs", id)
  oldlabels <- read.delim(gzfile(file.path(benchmark_dir, "R_results", id, "SingleR.tsv.gz")),
    check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  meta <- read.delim(file.path(p, "r_metadata.tsv"), check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  g <- readLines(file.path(p, "genes.tsv"))
  stopifnot(all(common %in% g))
  x <- as(readMM(gzfile(file.path(p, "counts.mtx.gz"))), "CsparseMatrix")
  stopifnot(ncol(x) == nrow(meta), nrow(x) == length(g), !anyDuplicated(meta$barcode), identical(meta$barcode,
    oldlabels$barcode))
  rownames(x) <- g
  colnames(x) <- meta$barcode
  u <- colSums(x)
  ng <- diff(x@p)
  nz <- u > 0
  mt <- colSums(x[startsWith(g, "MT-"), , drop = FALSE])
  cr <- colSums(x[g %in% common, , drop = FALSE])
  rr <- colSums(x[g %in% c("MT-RNR1", "MT-RNR2"), , drop = FALSE])
  gene <- ng >= 100 & ng <= 2500
  main <- u >= 300 & ng >= 200
  mm <- list(source = rep(TRUE, length(u)), primary = main & 5 * mt <= u, alt = gene & 10 * mt <
    u, alt_no_rr = gene & 10 * (mt - rr) < u, alt_no_rr_both = gene & 10 * (mt - rr) < (u -
    rr), alt_common = gene & 10 * cr < u, alt_common_both = gene & 10 * cr < (u - mt + cr),
    mt_only = 10 * mt < pmax(u, 1), genes_only = gene, alt_le10 = gene & 10 * mt <= u, primary_lt10 = main &
      10 * mt < u, mad3 = low(log1p(u)) & low(log1p(ng)) & high(100 * mt/pmax(1, u)))
  stopifnot(all(mm$primary == as.logical(meta$frozen_QC)), all(mm$alt == as.logical(meta$alternative_QC)))
  key <- unname(tools::md5sum(file.path(p, "genes.tsv")))
  if (!exists(key, envir = cache, inherits = FALSE))
    assign(key, trainSingleR(ref, labels = ref$label.main, genes = "de", de.method = "classic",
      test.genes = g, BPPARAM = SerialParam()), envir = cache)
  sr <- classifySingleR(x[, nz, drop = FALSE], trained = get(key, envir = cache), prune = FALSE,
    BPPARAM = SerialParam())
  stopifnot(all(oldlabels$SingleR_label[nz] == sr$labels))
  ans <- data.frame(barcode = meta$barcode, mt_total = mt, rrna = rr, common = cr, stringsAsFactors = FALSE)
  prev <- list()
  colmap <- c(source = "provided_cell_set", primary = "frozen_QC", alt = "alternative_QC")
  for (j in names(mm)) {
    q <- mm[[j]]
    inc <- q & nz
    resp <- rep(-2L, length(u))
    resp[q & !nz] <- -1L
    if (any(inc)) {
      dup <- names(prev)[vapply(prev, function(z) identical(z, inc), logical(1))]
      if (length(dup))
        resp <- ans[[dup[1]]] else {
        sub <- sr[inc[nz], , drop = FALSE]
        pr <- pruneScores(sub)
        resp[inc] <- ifelse(pr, -1L, as.integer(sub$labels == "Neutrophils"))
        if (j %in% names(colmap)) {
          old <- oldlabels[[paste0("SingleR_pruned_", colmap[[j]])]]
          stopifnot(all(old[inc] == ifelse(pr, "unknown", sub$labels)))
        }
      }
    }
    ans[[j]] <- resp
    prev[[j]] <- inc
  }
  tmp <- paste0(out, ".part")
  o <- gzfile(tmp, "wt")
  write.table(ans, o, sep = "\t", row.names = FALSE, quote = FALSE)
  close(o)
  stopifnot(file.rename(tmp, out))
  cat(format(Sys.time()), " PASS ", id, " n=", length(u), "\n")
  flush.console()
}
ids <- list.files(file.path(benchmark_dir, "inputs"), pattern = "^(kwok|plaque|hatje)__")
ids <- c(grep("^kwok__", ids, value = TRUE), grep("^plaque__", ids, value = TRUE), grep("^hatje__",
  ids, value = TRUE))
stopifnot(length(ids) == 75)
for (id in ids[(seq_along(ids) - 1L)%%workers == worker]) {
  process_sample(id)
  gc(verbose = FALSE)
}
cat(format(Sys.time()), " FINISHED\n")
