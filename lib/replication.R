# Shared paths and dispatch for the paired replication scripts.

Root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
WorkDefault <- file.path(Root, "work")
ResultsDefault <- file.path(Root, "output")
Frozen <- file.path(Root, "inputs", "frozen")
Legacy <- file.path(Root, "lib", "legacy")

LinkDirectory <- function(source, target) {
  source <- normalizePath(source, mustWork = TRUE)
  if (dir.exists(target)) {
    if (!identical(normalizePath(target, mustWork = TRUE), source)) {
      stop("Workspace path is already in use: ", target, call. = FALSE)
    }
  } else if (!file.symlink(source, target)) {
    stop("Cannot link ", source, " into ", target, call. = FALSE)
  }
}

PrepareWorkspace <- function(work) {
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  work <- normalizePath(work, mustWork = TRUE)
  LinkDirectory(file.path(Legacy, "scripts"), file.path(work, "scripts"))
  docs <- file.path(work, "docs")
  dir.create(docs, showWarnings = FALSE)
  record <- "figure3v8_manual_selection.md"
  if (!file.exists(file.path(docs, record))) {
    stopifnot(file.copy(file.path(Legacy, "docs", record), docs))
  }
  work
}

RunR <- function(script, args) {
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(script, args)))
  if (!identical(status, 0L)) {
    stop(basename(script), " exited with status ", status, call. = FALSE)
  }
}

RunLegacy <- function(work, driver, args) {
  previous <- Sys.getenv("PRATT_REPLICATION_WORK", unset = NA_character_)
  on.exit(if (is.na(previous)) Sys.unsetenv("PRATT_REPLICATION_WORK") else
    Sys.setenv(PRATT_REPLICATION_WORK = previous))
  Sys.setenv(PRATT_REPLICATION_WORK = work)
  RunR(file.path(Legacy, "scripts", "manuscript", "pratt_interaction", driver), args)
}

AnalysisDirectory <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) > 1L) {
    stop("Usage: Rscript analyze.R [WORK_DIR]", call. = FALSE)
  }
  work <- if (length(args)) args[[1L]] else WorkDefault
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  normalizePath(work, mustWork = TRUE)
}

Campaign <- function(driver, phases, extra = character()) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) {
    stop("Usage: Rscript analyze.R [WORK_DIR [all|validate|1..6|merge]]", call. = FALSE)
  }
  action <- if (length(args) == 2L) args[[2L]] else "all"
  if (!action %in% c("all", "validate", "merge", as.character(1:6))) {
    stop("Unknown campaign action: ", action, call. = FALSE)
  }
  if (length(phases) != 1L && action != "all") {
    stop("This analysis has dependent stages. Use the all action.", call. = FALSE)
  }
  work <- PrepareWorkspace(AnalysisDirectory(head(args, 1L)))
  for (phase in phases) {
    phase_args <- c(extra, phase$args)
    run <- function(mode, more = character()) {
      RunLegacy(work, driver, c(phase_args, "--mode", mode, more))
    }
    if (action == "validate" || (action == "all" && isTRUE(phase$validate))) {
      run("validate")
    }
    if (action %in% c("all", "validate") && isTRUE(phase$exact)) {
      run("exact")
    }
    if (action == "all" || action %in% as.character(1:6)) {
      shards <- if (action == "all") 1:6 else as.integer(action)
      for (shard in shards) run(phase$mode, c("--shard-id", as.character(shard)))
    }
    if (action %in% c("all", "merge")) run("merge")
  }
}

RenderingPaths <- function(item, extension = ".pdf") {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) {
    stop("Usage: Rscript render.R [INPUT_DIR|- [OUTPUT_DIR]]", call. = FALSE)
  }
  input <- if (length(args)) args[[1L]] else WorkDefault
  if (input == "-") {
    input <- Frozen
  }
  if (!dir.exists(input)) {
    stop(
      "Input directory does not exist: ", input, ". ",
      "Run the corresponding analyze.R script and use the same work directory for rendering.",
      call. = FALSE
    )
  }
  output <- if (length(args) == 2L) args[[2L]] else ResultsDefault
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  list(input = normalizePath(input, mustWork = TRUE),
       output = normalizePath(output, mustWork = TRUE),
       file = file.path(normalizePath(output, mustWork = TRUE), paste0(item, extension)))
}

RenderLegacy <- function(item, driver) {
  paths <- RenderingPaths(item)
  scratch <- PrepareWorkspace(tempfile("pratt-render-"))
  for (part in c("simulations", "tables")) {
    LinkDirectory(file.path(paths$input, part), file.path(scratch, part))
  }
  RunLegacy(scratch, driver, c("--mode", "plot"))
  source <- file.path(scratch, "figures", "manuscript", "pratt_interaction",
                      sub("\\.R$", ".pdf", driver))
  stopifnot(file.copy(source, paths$file, overwrite = TRUE))
  message("Wrote ", paths$file)
}

RenderFromCsv <- function(item, plot_script, original_name) {
  paths <- RenderingPaths(item)
  scratch <- tempfile("pratt-render-")
  if (item == "figureS1") {
    RunR(file.path(Root, "lib", plot_script),
         c("--input-dir", file.path(paths$input, item), "--figure", paths$file))
  } else {
    RunR(file.path(Root, "lib", plot_script), c(file.path(paths$input, item), scratch))
    stopifnot(file.copy(file.path(scratch, original_name), paths$file, overwrite = TRUE))
  }
  message("Wrote ", paths$file)
}

RenderTable <- function(item, rows, output_path) {
  template <- readLines(file.path(Root, "inputs", paste0(item, "-template.tex")))
  marker <- match("%TABLE_ROWS%", template)
  stopifnot(!is.na(marker))
  writeLines(replace(template, marker, paste(rows, collapse = "\n")), output_path)
  message("Wrote ", output_path)
}
