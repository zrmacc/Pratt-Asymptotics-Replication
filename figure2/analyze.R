# Run the analysis for figure2.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

Campaign("figure2.R", list(
  list(mode = "simulate", args = c("--component", "linearization")),
  list(mode = "jackknife", args = c("--component", "jackknife"))
))
