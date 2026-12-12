# Render tableS2 from saved analysis results.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

source(file.path(Root, "lib", "tables.R"))
paths <- RenderingPaths("tableS2", ".tex")
estimates <- readRDS(file.path(paths$input, "tableS2", "estimates.rds"))
RenderTable("tableS2", SpirometryOrderRows(estimates), paths$file)
