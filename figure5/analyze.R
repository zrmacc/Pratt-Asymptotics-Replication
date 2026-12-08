# Run the analysis for figure5.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

source(file.path(Root, "lib", "density_analysis.R"))
work <- AnalysisDirectory()
derived <- file.path(work, "simulations", "manuscript", "pratt_interaction",
                     "gaussian_reference_joint_v2", "merged", "derived_v1")
AnalyzeDensities(derived, file.path(work, "figure5"))
