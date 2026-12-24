source("libpaths.R")
print(formals(HTODemux))
for (k in 1:2) {
  dir <- file.path("inputs", paste0("kaiser", k))
  tab <- read.delim(file.path(dir, "antibodies.tsv"), stringsAsFactors = FALSE, row.names = 1,
    check.names = FALSE)
  # Library-specific mapped channels from process.R. Ignore unused antibody tags.
  ht <- t(as.matrix(tab[, paste0("HAB", seq_len(if (k == 1) 8L else 9L))]))
  o <- CreateSeuratObject(counts = as(ht, "dgCMatrix"), assay = "HTO", min.cells = 0, min.features = 0)
  o <- NormalizeData(o, assay = "HTO", normalization.method = "CLR", margin = 1, verbose = FALSE)
  o <- HTODemux(o, assay = "HTO", positive.quantile = 0.99, seed = 42, verbose = FALSE)
  d <- o[[]]
  stopifnot(identical(rownames(d), rownames(tab)))
  z <- data.frame(barcode = rownames(d), class = d$HTO_classification.global, tag = d$HTO_classification,
    maxid = d$HTO_maxID, margin = d$HTO_margin)
  print(k)
  print(table(z$class))
  print(table(z$tag[z$class == "Singlet"]))
  write.table(z, file.path(dir, "demux.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
}
print(sessionInfo())
