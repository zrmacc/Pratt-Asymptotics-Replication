# Run the analysis for tableS1.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

work <- AnalysisDirectory()
RunR(file.path(Root, "lib", "calibration.R"),
     c("--output-dir", file.path(work, "tableS1"), "--reps", "0", "--quadrature", "yes"))
