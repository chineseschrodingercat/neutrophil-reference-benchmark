old <- normalizePath("../depth", winslash = "/")
.libPaths(c(file.path(old, "runtime", "Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(BiocParallel)
})
stopifnot(as.character(packageVersion("SingleR")) == "2.14.2")
register(SerialParam())
options(mc.cores = 1)
source("matrix.R")
ref <- readRDS(file.path(old, "reference", "BlueprintEncodeData.rds"))
traincache <- new.env()
process <- function(tag) {
  fn <- file.path("data", tag, "SingleR.tsv.gz")
  if (file.exists(fn))
    return()
  cat("START", tag, as.character(Sys.time()), "\n")
  flush.console()
  d <- loadData(tag)
  m <- d$m
  x <- d$x
  key <- unname(tools::md5sum(file.path("data", tag, "genes.txt")))
  if (!exists(key, traincache, inherits = FALSE))
    assign(key, trainSingleR(ref, labels = ref$label.main, genes = "de", de.method = "classic",
      test.genes = rownames(x), BPPARAM = SerialParam()), envir = traincache)
  model <- get(key, traincache)
  o <- data.frame(id = m$id, label = "zero_counts", neut_score = NA_real_, source = "unknown",
    primary = "QC_fail", alt = "QC_fail")
  for (s in unique(m$sample)) {
    ix <- which(m$sample == s & m$umi > 0)
    if (!length(ix))
      next
    sr <- classifySingleR(x[, ix, drop = FALSE], trained = model, prune = FALSE, BPPARAM = SerialParam())
    stopifnot(identical(rownames(sr), m$id[ix]))
    o$label[ix] <- sr$labels
    o$neut_score[ix] <- sr$scores[, "Neutrophils"]
    for (f in c("source", "primary", "alt")) {
      keep <- as.logical(m[[f]][ix])
      if (any(keep)) {
        sub <- sr[keep, , drop = FALSE]
        z <- pruneScores(sub)
        o[ix[keep], f] <- ifelse(z, "unknown", sub$labels)
      }
    }
    cat(tag, s, length(ix), " ", as.character(Sys.time()), "\n")
    flush.console()
  }
  stopifnot(!anyNA(o$label), !anyNA(o$source))
  export(o, fn)
  cat("PASS", tag, nrow(o), "\n")
  flush.console()
}
for (tag in tags()) {
  process(tag)
  gc()
}
