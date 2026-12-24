# Read original RDS after repository validation, use raw assay slots only.
suppressPackageStartupMessages(library(Matrix))
src <- "sources/sepsis_final.Rds"
stopifnot(file.exists("sources/kaiser_confirm.json"), file.size(src) == 9296266876)
out <- "inputs/kaiser_author"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
filelog <- function(...) {
  cat(as.character(Sys.time()), ..., "\n")
  flush.console()
}
filelog("Loading verified object")
z <- readRDS(src)
filelog("Loaded", class(z), length(attributes(z)))
extract <- function(o, name) {
  meta <- attr(o, "meta.data")
  asm <- attr(o, "assays")
  if (is.null(meta) || is.null(asm)) {
    print(head(names(o), 24))
    return(FALSE)
  }
  f <- file.path(out, name)
  dir.create(f, recursive = TRUE, showWarnings = FALSE)
  filelog(name, nrow(meta), ncol(meta), names(asm))
  writeLines(c(paste0("field:", names(meta)), paste0("misc:", names(attr(o, "misc"))), paste0("assay:",
    names(asm))), file.path(f, "fields.txt"))
  print(names(meta))
  print(head(rownames(meta)))
  print(tail(rownames(meta)))
  cols <- grep("^orig.ident$|count|feature|^library$|^patient|^sample|donor|HTO|hashtag|^hash|^status|^condition|^tissue|^group|^percent|Neutro|blood|clinical|CBC|leuko|^batch|^treatment",
    names(meta), ignore.case = TRUE, value = TRUE)
  cols <- cols[vapply(meta[cols], function(x) is.atomic(x) && is.null(dim(x)), logical(1))]
  tab <- data.frame(archived_id = rownames(meta), meta[, cols, drop = FALSE], check.names = FALSE)
  write.table(tab, file.path(f, "metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  for (cn in intersect(cols, c("library", "orig.ident", "patient", "sample", "condition", "hash.ID",
    "HTO_classification.global", "HTO_classification", "group", "batch"))) {
    if (length(unique(meta[[cn]])) < 100) {
      cat(cn, "\n")
      print(table(meta[[cn]], useNA = "ifany"))
    }
  }
  for (a in names(asm)) {
    x <- attr(asm[[a]], "counts")
    if (is.null(x)) {
      print(c(a, names(attributes(asm[[a]]))))
      next
    }
    filelog(a, dim(x), class(x))
    if (!ncol(x) || !nrow(x))
      next
    if (!grepl("^(RNA|ADT|CITE|HTO|ABA|Antibody|GEX)", a, ignore.case = TRUE))
      next
    base <- file.path(f, a)
    writeLines(rownames(x), paste0(base, "_features.txt"))
    writeLines(colnames(x), paste0(base, "_barcodes.txt"))
    if (!is(x, "dgCMatrix"))
      x <- as(as(x, "sparseMatrix"), "dgCMatrix")
    if (any(x@x < 0) || any(x@x != floor(x@x))) {
      filelog("Non-count, no export", a)
      next
    }
    writeBin(x@p, paste0(base, ".p"), size = 4L)
    writeBin(x@i, paste0(base, ".i"), size = 4L)
    writeBin(as.integer(x@x), paste0(base, ".x"), size = 4L)
  }
  writeLines("PASS", file.path(f, "SUCCESS"))
  TRUE
}
if (!extract(z, "object") && is.list(z)) for (i in seq_along(z)) extract(z[[i]], paste0("obj",
  i))
filelog("DONE")
