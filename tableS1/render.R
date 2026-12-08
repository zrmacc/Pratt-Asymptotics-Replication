# Render tableS1 from saved analysis results.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

source(file.path(Root, "lib", "tables.R"))
paths <- RenderingPaths("tableS1", ".tex")
rows <- CalibrationRows(file.path(paths$input, "tableS1", "limiting_reference.csv"))
RenderTable("tableS1", rows, paths$file)
