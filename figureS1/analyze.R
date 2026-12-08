# Run the analysis for figureS1.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

work <- AnalysisDirectory()
output <- file.path(work, "figureS1")
if (dir.exists(output)) stop("Choose a workspace without an existing Figure S1 analysis.")
dir.create(output)
simulation <- file.path(Root, "lib", "calibration.R")
RunR(simulation, c("--output-dir", file.path(output, "baseline"), "--sizes", "100,500,2000",
                   "--seed", "2026100807", "--reps", "100000", "--quadrature", "no"))
RunR(simulation, c("--output-dir", file.path(output, "extension"), "--sizes", "5000,10000",
                   "--seed", "2026100901", "--reps", "100000", "--quadrature", "no"))
parts <- lapply(c("baseline", "extension"), function(run) {
  read.csv(file.path(output, run, "mc_summary.csv"))
})
write.csv(do.call(rbind, parts), file.path(output, "mc_summary.csv"), row.names = FALSE)
