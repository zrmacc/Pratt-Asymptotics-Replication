# Run the analysis for figure3.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

work <- AnalysisDirectory()
RunR(file.path(Root, "lib", "benchmark.R"),
     c("--output-dir", file.path(work, "figure3"), "--reps", "20000",
       "--seed", "2026101022", "--n", "5000"))
