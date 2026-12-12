# Run the analysis for figureS2.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

work <- AnalysisDirectory()
singular_source <- file.path(work, "simulations", "manuscript", "pratt_interaction",
                             "figure1_first_second_order", "merged", "replicates_v2", "completion.json")
if (!file.exists(singular_source)) {
  stop("Run figure1/analyze.R in this workspace first.", call. = FALSE)
}
Campaign("figure4.R", list(
  list(mode = "production", args = c("--stage", "source"), exact = TRUE),
  list(mode = "analyze", args = c("--stage", "analysis"), validate = TRUE)
))
