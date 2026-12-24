source("libpaths.R")
source("matrix.R")
suppressPackageStartupMessages(library(HGNChelper))
source("sources/gene_sets_prepare.R")
source("sources/sctype_score_.R")
db <- gene_sets_prepare("sources/ScTypeDB_full.xlsx", "Immune system")
gs <- db$gs_positive
gs2 <- db$gs_negative
stopifnot("Neutrophils" %in% names(gs))
score <- function(x) suppressWarnings(sctype_score(x, scaled = TRUE, gs = gs, gs2 = gs2))
run <- function(tag) {
  fn <- file.path("data", tag, "ScType.tsv.gz")
  if (file.exists(fn))
    return()
  print(paste("START", tag, Sys.time()))
  f <- file.path("data", tag, "clusters.tsv.gz")
  for (i in seq_len(1200)) {
    if (file.exists(f))
      break
    Sys.sleep(2)
  }
  stopifnot(file.exists(f))
  cl <- read.delim(gzfile(f), stringsAsFactors = FALSE)
  d <- loadData(tag)
  m <- d$m
  stopifnot(identical(m$id, cl$id))
  ii <- which(cl$cluster >= 0)
  allm <- unique(c(unlist(gs), unlist(gs2)))
  x <- d$x[toupper(rownames(d$x)) %in% allm, ii, drop = FALSE]
  rm(d)
  gc()
  g <- toupper(rownames(x))
  stopifnot(!anyDuplicated(g), nrow(x) > 0)
  y <- as.matrix(x %*% Diagonal(x = 10000/pmax(m$umi[ii], 1)))
  rownames(y) <- g
  colnames(y) <- m$id[ii]
  y <- log1p(y)
  z <- ScaleData(y, features = g, verbose = FALSE, scale.max = 10)
  z[!is.finite(z)] <- 0
  rm(y, x)
  gc()
  j <- as.integer(factor(cl$cluster[ii]))
  h <- sparseMatrix(i = seq_along(j), j = j, x = 1L)
  # ScType scores are linear in marker z-scores. Check the aggregate shortcut against native
  # cell scores.
  ix <- seq_len(min(64, ncol(z)))
  ct <- score(z[, ix, drop = FALSE])
  agree <- score(as.matrix(z[, ix, drop = FALSE] %*% h[ix, , drop = FALSE]))
  err <- max(abs(ct %*% as.matrix(h[ix, , drop = FALSE]) - agree), na.rm = TRUE)
  stopifnot(err < 1e-07)
  mat <- score(as.matrix(z %*% h))
  stopifnot("Neutrophils" %in% rownames(mat))
  stopifnot(all(is.finite(mat)))
  top <- max.col(t(mat), ties.method = "first")
  labs <- rownames(mat)[top]
  sizes <- tabulate(j)
  vals <- mat[cbind(top, seq_along(top))]/sizes
  info <- data.frame(cluster = sort(unique(cl$cluster[ii])), ncells = sizes, raw_label = labs,
    top_score_per_cell = vals, neut_score_per_cell = mat["Neutrophils", ]/sizes, label = ifelse(vals <
      0.25, "unknown", labs), markers = nrow(z), max_linear_check = err)
  write.table(info, file.path("audit", paste0("sctype_", tag, ".tsv")), row.names = FALSE, quote = FALSE,
    sep = "\t")
  ans <- data.frame(id = m$id, label = "no_signal", score = NA_real_, neut_score = NA_real_,
    cluster = cl$cluster)
  ans$label[ii] <- info$label[j]
  ans$score[ii] <- vals[j]
  ans$neut_score[ii] <- info$neut_score_per_cell[j]
  ans$rejected <- ans$label %in% c("unknown", "no_signal")
  ans$call <- ans$label == "Neutrophils"
  export(ans, fn)
  cat("PASS", tag, nrow(info), sum(ans$call), sum(ans$rejected), err, as.character(Sys.time()),
    "\n")
  flush.console()
}
for (tag in tags()) {
  run(tag)
  gc()
}
print(sessionInfo())
