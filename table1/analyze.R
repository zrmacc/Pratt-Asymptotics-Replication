# Run the analysis for table1.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

source(file.path(Root, "lib", "tables.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
  stop("Usage: Rscript table1/analyze.R [WORK_DIR [FEV_CSV]]", call. = FALSE)
}
work <- AnalysisDirectory(head(args, 1L))
data_source <- if (length(args) == 2L) {
  args[[2L]]
} else {
  "https://hbiostat.org/data/repo/FEV.csv"
}
estimates <- AnalyzeSpirometry(data_source)
directory <- file.path(work, "table1")
dir.create(directory, showWarnings = FALSE)
saveRDS(estimates, file.path(directory, "estimates.rds"))
