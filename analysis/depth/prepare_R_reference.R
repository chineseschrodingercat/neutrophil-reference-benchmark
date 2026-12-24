root <- normalizePath("../depth", winslash = "/", mustWork = TRUE)
lib <- file.path(root, "runtime", "Rlibrary")
.libPaths(c(lib, .libPaths()))
options(repos = BiocManager::repositories(), timeout = 180, Ncpus = 4)
src <- available.packages(type = "source")
cat("celldex description\n")
print(src["celldex", c("Version", "Depends", "Imports", "NeedsCompilation")])
deps <- tools::package_dependencies("celldex", db = src, which = c("Depends", "Imports", "LinkingTo"),
  recursive = TRUE)[[1]]
missing <- deps[!vapply(deps, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing)) install.packages(missing, lib = lib, type = "binary")
if (!requireNamespace("celldex", quietly = TRUE)) install.packages("celldex", lib = lib, type = "source",
  dependencies = FALSE)
cat("R package versions\n")
print(sapply(c("SingleR", "celldex", "scDblFinder", "DropletUtils"), function(p) as.character(packageVersion(p))))
refdir <- file.path(root, "reference")
dir.create(refdir, showWarnings = FALSE)
options(ExperimentHub.cache = file.path(refdir, "ExperimentHub"))
ref <- celldex::BlueprintEncodeData()
saveRDS(ref, file.path(refdir, "BlueprintEncodeData.rds"))
write.table(data.frame(sample = colnames(ref), label_main = ref$label.main, label_fine = ref$label.fine),
  file.path(refdir, "reference_labels.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(refdir, "R_session.txt"))
cat("REFERENCE", dim(ref), "\n")
print(table(ref$label.main))
print(formals(DropletUtils::emptyDrops))
print(formals(DropletUtils::testEmptyDrops))
