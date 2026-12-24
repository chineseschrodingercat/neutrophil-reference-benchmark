# Recreate the source-key crosswalk from public NIAID metadata.
base <- "../studies/covid19"
e <- new.env()
load(file.path(base, "A1__input__covid19.metadata.paper1.RData"), envir = e)
m <- e[["covid19.samples"]]
fields <- c("subject_id", "sample_label", "visit", "batch", "days_from_symptom_onset_to_sample_drawn")
out <- m[m[["material_type"]] == "PBMC", fields, drop = FALSE]
stopifnot(nrow(out) == 78L)
file <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "sources/liu_A1_PBMC.tsv"
write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
