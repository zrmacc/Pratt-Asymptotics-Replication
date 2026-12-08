# Run the analysis for figureS2.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

Campaign("figure6.R", list(list(mode = "simulate")),
         c("--target-reps", "10000", "--batch-size", "200", "--seed", "2026092102"))
