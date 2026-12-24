# A post-inspection sensitivity. Test a true symbol collapse without changing the submitted
# baseline.
root <- normalizePath(Sys.getenv("BENCHMARK_ROOT", unset = ".."), winslash = "/", mustWork = TRUE)
old <- file.path(root, "depth")
.libPaths(c(file.path(old, "runtime", "Rlibrary"), .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(BiocParallel)
})
register(SerialParam())
options(mc.cores = 1)
p <- "cache/Abc"
meta <- read.delim(file.path(p, "query.tsv"), check.names = FALSE, quote = "")
g <- readLines(file.path(p, "genes.txt"))
readbin <- function(k) {
  f <- file.path(p, "100", k)
  readBin(f, "integer", n = file.size(f)/4, size = 4, endian = "little")
}
x <- new("dgCMatrix", i = readbin("i"), p = readbin("p"), x = as.numeric(readbin("x")), Dim = as.integer(c(length(g),
  nrow(meta))), Dimnames = list(g, meta$id))
mp <- read.delim("results/ABC_header_disambiguation.tsv")
stopifnot(all(g[mp$column_zero_based + 1] == mp$imported))
g[mp$column_zero_based + 1] <- mp$raw
mat <- sparseMatrix(i = match(g, unique(g)), j = seq_along(g), x = 1, dims = c(length(unique(g)),
  length(g))) %*% x
rownames(mat) <- unique(g)
colnames(mat) <- meta$id
stopifnot(nrow(mat) == 19793, all(colSums(mat) == colSums(x)))
ref <- readRDS(file.path(old, "reference/BlueprintEncodeData.rds"))
mt <- trainSingleR(ref, labels = ref$label.main, genes = "de", de.method = "classic", test.genes = rownames(mat),
  BPPARAM = SerialParam())
pred <- read.delim(gzfile("cache/Abc/SR_Blueprint_100.tsv.gz"), quote = "")
stopifnot(all(pred$id == meta$id))
pred$collapsed <- NA
pred$genes_changed <- colSums(mat > 0) != colSums(x > 0)
pred$collapsed_primary <- colSums(mat > 0) >= 200 & colSums(mat) >= 300
for (s in unique(meta$sample)) {
  sel <- which(meta$sample == s)
  a <- classifySingleR(mat[, sel, drop = FALSE], trained = mt, prune = FALSE, BPPARAM = SerialParam())
  pred$collapsed[sel] <- ifelse(pruneScores(a), "unknown", a$labels)
}
stopifnot(!anyNA(pred$collapsed))
write.table(pred, "cache/Abc/collapsed.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
nk <- grepl("^kineNK_nkBM", meta$barcode)
cat(nrow(pred), sum(pred$genes_changed), sum(!pred$collapsed_primary), sum(pred$pruned != pred$collapsed),
  sum(nk), sum(pred$collapsed[nk] == "Neutrophils"), "\n")
