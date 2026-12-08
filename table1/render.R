# Render table1 from saved analysis results.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

source(file.path(Root, "lib", "tables.R"))
paths <- RenderingPaths("table1", ".tex")
estimates <- readRDS(file.path(paths$input, "table1", "estimates.rds"))
RenderTable("table1", SpirometryRows(estimates), paths$file)
