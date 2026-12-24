loadData <- function(tag) {
  p <- file.path("data", tag)
  stopifnot(file.exists(file.path(p, "r.meta.tsv")))
  m <- read.delim(file.path(p, "r.meta.tsv"), quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  g <- readLines(file.path(p, "genes.txt"))
  vals <- function(v) {
    fn <- file.path(p, "mtx", v)
    readBin(fn, "integer", n = file.size(fn)/4, size = 4, endian = "little")
  }
  x <- new("dgCMatrix", i = vals("i"), p = vals("p"), x = as.numeric(vals("x")), Dim = as.integer(c(length(g),
    nrow(m))), Dimnames = list(g, m$id))
  stopifnot(all(colSums(x) == m$umi), !anyDuplicated(g), !anyDuplicated(m$id))
  list(x = x, m = m)
}
tags <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  n <- list.files("data")
  unique(unlist(lapply(a, function(t) n[startsWith(n, t)])))
}
export <- function(df, fn) {
  tmp <- paste0(fn, ".tmp")
  g <- gzfile(tmp, "wt")
  write.table(df, g, sep = "\t", row.names = FALSE, quote = FALSE)
  close(g)
  stopifnot(file.rename(tmp, fn))
}
