source("libpaths.R")
source("matrix.R")
genes <- readLines("inputs/hvgs.txt")
mk <- function(x, u) {
  stopifnot(all(u > 0), all(colSums(x) > 0))
  obj <- CreateSeuratObject(counts = x, assay = "RNA", min.cells = 0, min.features = 0, project = "Neutrophils")
  v <- x %*% Diagonal(x = 10000/u)
  v@x <- log1p(v@x)
  dimnames(v) <- dimnames(x)
  LayerData(obj, assay = "RNA", layer = "data") <- v
  VariableFeatures(obj) <- rownames(obj)
  obj
}
fit <- function() {
  d <- loadData("Training")
  x <- d$x[genes, , drop = FALSE]
  o <- mk(x, d$m$umi)
  o$annot <- as.character(d$m$group)
  o <- ScaleData(o, features = genes, verbose = FALSE)
  o <- RunPCA(o, npcs = 30, features = genes, seed.use = 241226, verbose = FALSE)
  o
}
ref <- fit()
cat("Reference", dim(ref), "PCs", ncol(Embeddings(ref, "pca")), "\n")
flush.console()
run <- function(tag) {
  f <- file.path("data", tag, "Seurat.tsv.gz")
  if (file.exists(f))
    return()
  d <- loadData(tag)
  x <- d$x[genes, , drop = FALSE]
  m <- d$m
  rm(d)
  gc()
  ans <- data.frame(id = m$id, label = "no_signal", score = NA_real_, neut_score = NA_real_,
    no_signal = colSums(x) == 0, rejected = TRUE, call = FALSE, chunk = NA_integer_)
  ids <- which(!ans$no_signal)
  chunks <- split(ids, cut(seq_along(ids), breaks = max(2, ceiling(length(ids)/16000)), labels = FALSE))
  if (length(ids) <= 16000)
    chunks <- list(ids)
  for (j in seq_along(chunks)) {
    piece <- file.path("models", sprintf("seurat_%s_part%03d.rds", tag, j))
    ix <- chunks[[j]]
    if (!file.exists(piece)) {
      cat("START", tag, j, length(ix), as.character(Sys.time()), "\n")
      flush.console()
      set.seed(241226 + j)
      query <- mk(x[, ix, drop = FALSE], m$umi[ix])
      anchors <- FindTransferAnchors(reference = ref, query = query, normalization.method = "LogNormalize",
        reduction = "pcaproject", reference.reduction = "pca", features = genes, dims = 1:30,
        npcs = 30, verbose = FALSE)
      o <- TransferData(anchorset = anchors, refdata = ref$annot, dims = 1:30, verbose = FALSE)
      stopifnot(setequal(rownames(o), m$id[ix]), !anyNA(o$predicted.id), "prediction.score.Neutrophil" %in%
        names(o))
      saveRDS(o, piece)
      rm(anchors, query)
    } else o <- readRDS(piece)
    stopifnot(setequal(rownames(o), m$id[ix]))
    o <- o[m$id[ix], , drop = FALSE]
    ans$label[ix] <- as.character(o$predicted.id)
    ans$score[ix] <- o$prediction.score.max
    ans$neut_score[ix] <- o$prediction.score.Neutrophil
    ans$rejected[ix] <- FALSE
    ans$call[ix] <- ans$label[ix] == "Neutrophil"
    ans$chunk[ix] <- j
    gc()
    cat("PASS", tag, j, as.character(Sys.time()), "\n")
    flush.console()
  }
  stopifnot(!anyNA(ans$score[!ans$no_signal]))
  export(ans, f)
}
for (t in tags()) {
  run(t)
  gc()
}
print(sessionInfo())
