.libPaths(c(normalizePath("runtime/Rlib", winslash = "/"), .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
options(mc.cores = 1, Seurat.object.assay.version = "v3", future.globals.maxSize = 8 * 1024^3)
set.seed(241226)
