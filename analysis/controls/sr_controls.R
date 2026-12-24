# Run from the controls directory, using the existing SingleR 2.14.2 library.
root <- normalizePath(Sys.getenv("BENCHMARK_ROOT", unset = ".."), winslash = "/", mustWork = TRUE)
annotation_dir <- file.path(root, "annotation")
old <- file.path(root, "depth")
.libPaths(c(file.path(old, "runtime", "Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(BiocParallel)
  library(SummarizedExperiment)
})
register(SerialParam())
options(mc.cores = 1)
stopifnot(as.character(packageVersion("SingleR")) == "2.14.2")
readSparse <- function(p, g, ids) {
  getbin <- function(k) {
    f <- file.path(p, k)
    readBin(f, "integer", n = file.size(f)/4, size = 4, endian = "little")
  }
  new("dgCMatrix", i = getbin("i"), p = getbin("p"), x = as.numeric(getbin("x")), Dim = as.integer(c(length(g),
    length(ids))), Dimnames = list(g, ids))
}
bp <- readRDS(file.path(old, "reference", "BlueprintEncodeData.rds"))
hvg <- readLines(file.path(annotation_dir, "inputs", "hvgs.txt"))
tr <- file.path(annotation_dir, "data", "Training")
m <- read.delim(file.path(tr, "r.meta.tsv"), quote = "", check.names = FALSE, stringsAsFactors = FALSE)
gs <- readLines(file.path(tr, "genes.txt"))
features <- hvg[hvg %in% rownames(bp)]
stopifnot(all(features %in% gs), !anyDuplicated(features), length(features) > 500, nrow(m) == 17926)
x <- readSparse(file.path(tr, "mtx"), gs, m$id)
stopifnot(all(colSums(x) == m$umi))
xn <- x[features, ] %*% Diagonal(x = 10000/m$umi)
xn@x <- log1p(xn@x)
tag <- paste(m$sample, m$group, sep = "__")
u <- unique(tag)
weights <- sparseMatrix(i = seq_along(tag), j = match(tag, u), x = 1/as.numeric(table(tag)[tag]),
  dims = c(length(tag), length(u)))
centers <- as.matrix(xn %*% weights)
colnames(centers) <- u
rownames(centers) <- features
lab <- m$group[match(u, tag)]
write.table(data.frame(profile = u, group = lab, n = as.integer(table(tag)[u])), file = "results/Sinha_SR_profiles.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(features, "results/SR_matched_genes.txt")
cat("training", nrow(m), length(features), length(u), sum(lab == "Neutrophil"), "\n")
train <- function(x, labels, gs) trainSingleR(x, labels = labels, genes = "de", de.method = "classic",
  test.genes = gs, BPPARAM = SerialParam())
srS <- train(centers, lab, features)
srB <- train(bp[features, ], bp$label.main, features)
rm(x, xn)
gc()
run <- function(ds, depth, kind, model, features = NULL) {
  dir <- file.path("cache", ds)
  name <- paste0("SR_", kind, "_", depth, ".tsv.gz")
  file <- file.path(dir, name)
  if (file.exists(file))
    return()
  m <- read.delim(file.path(dir, "query.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
  gs <- readLines(file.path(dir, "genes.txt"))
  x <- readSparse(file.path(dir, as.character(depth)), gs, m$id)
  if (depth == 100)
    stopifnot(all(colSums(x) == m$umi))
  if (!is.null(features))
    x <- x[features, , drop = FALSE]
  pred <- data.frame(id = m$id, label = "zero_counts", pruned = "unknown", stringsAsFactors = FALSE)
  nz <- colSums(x) > 0
  for (sm in unique(m$sample)) {
    j <- which(m$sample == sm & nz)
    if (length(j)) {
      z <- classifySingleR(x[, j, drop = FALSE], trained = model, prune = FALSE, BPPARAM = SerialParam())
      stopifnot(identical(rownames(z), m$id[j]))
      rej <- pruneScores(z)
      pred$label[j] <- z$labels
      pred$pruned[j] <- ifelse(rej, "unknown", z$labels)
    }
  }
  stopifnot(!anyNA(pred$pruned), !anyNA(pred$label))
  h <- gzfile(paste0(file, ".tmp"), "wt")
  write.table(pred, h, sep = "\t", quote = FALSE, row.names = FALSE)
  close(h)
  stopifnot(file.rename(paste0(file, ".tmp"), file))
  cat(ds, name, nrow(pred), sum(pred$pruned %in% c("Neutrophil", "Neutrophils")), sum(pred$pruned ==
    "unknown"), as.character(Sys.time()), "\n")
  flush.console()
}
args <- commandArgs(trailingOnly = TRUE)
for (ds in if (length(args)) args else c("Abc", "Plaque", "Kwok")) {
  g <- readLines(file.path("cache", ds, "genes.txt"))
  stopifnot(all(features %in% g))
  bp0 <- train(bp, bp$label.main, g)
  for (depth in if (ds == "Plaque")
    100 else c(100, 50, 25)) {
    run(ds, depth, "Blueprint", bp0)
    gc()
  }
  run(ds, 100, "BlueprintMatched", srB, features)
  gc()
  run(ds, 100, "SinhaMatched", srS, features)
  gc()
}
writeLines(capture.output(sessionInfo()), "cache/SR_session.txt")
cat("PASS\n")
