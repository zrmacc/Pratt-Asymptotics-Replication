# Purpose: Path resolution, package loading, and manuscript output roots.

#' Path of the calling script from commandArgs.
#'
#' @return Character path or NULL.
MsScriptPath <- function() {
  argv <- commandArgs(trailingOnly = FALSE)
  f <- argv[grepl("^--file=", argv)]
  if (length(f)) {
    return(sub("^--file=", "", f[1L]))
  }
  return(NULL)
}

#' Resolve Development/ directory.
#'
#' @param script_path Optional script path override.
#' @return Absolute path to Development/.
MsDevelopmentDir <- function(script_path = NULL) {
  if (is.null(script_path)) {
    script_path <- MsScriptPath()
  }
  if (is.null(script_path)) {
    cwd <- normalizePath(getwd(), mustWork = FALSE)
    if (basename(cwd) == "Development") {
      return(cwd)
    }
    maybe <- file.path(cwd, "Development")
    if (dir.exists(maybe)) {
      return(normalizePath(maybe, mustWork = FALSE))
    }
    return(cwd)
  }
  script_dir <- normalizePath(dirname(script_path), mustWork = FALSE)
  # scripts/manuscript/<driver>.R -> Development/
  out <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
  return(out)
}

#' Load PrattIndex from the installed R library.
#'
#' @return Invisible NULL.
MsLoadPrattIndex <- function() {
  suppressPackageStartupMessages(library(PrattIndex))
  return(invisible(NULL))
}

#' Source all manuscript lib modules.
#'
#' @param dev_dir Development directory.
#' @return Invisible NULL.
MsSourceLib <- function(dev_dir) {
  lib_dir <- file.path(dev_dir, "scripts", "manuscript", "lib")
  files <- c(
    "design_registry.R",
    "seeds.R",
    "cli.R",
    "batching.R",
    "parallel.R",
    "pooling.R",
    "stats.R",
    "davies.R",
    "distribution_validation.R",
    "theme.R",
    "progress.R",
    "analyze.R",
    "null_calibration.R",
    "saddlepoint_calibration.R",
    "pitman.R",
    "second_order.R",
    "davies_benchmark.R",
    "driver_common.R"
  )
  for (f in files) {
    path <- file.path(lib_dir, f)
    if (file.exists(path)) {
      source(path, local = FALSE)
    }
  }
  return(invisible(NULL))
}

#' Manuscript simulation root.
#'
#' @param dev_dir Development directory.
#' @param smoke_dir Optional smoke temp root (NULL for production).
#' @return Absolute path.
MsSimRoot <- function(dev_dir, smoke_dir = NULL) {
  if (!is.null(smoke_dir)) {
    return(file.path(smoke_dir, "simulations", "manuscript"))
  }
  return(file.path(dev_dir, "simulations", "manuscript"))
}

#' Manuscript figures root.
#'
#' @param dev_dir Development directory.
#' @param smoke_dir Optional smoke temp root.
#' @return Absolute path.
MsFigRoot <- function(dev_dir, smoke_dir = NULL) {
  if (!is.null(smoke_dir)) {
    return(file.path(smoke_dir, "figures", "manuscript"))
  }
  return(file.path(dev_dir, "figures", "manuscript"))
}

#' Manuscript tables root.
#'
#' @param dev_dir Development directory.
#' @param smoke_dir Optional smoke temp root.
#' @return Absolute path.
MsTableRoot <- function(dev_dir, smoke_dir = NULL) {
  if (!is.null(smoke_dir)) {
    return(file.path(smoke_dir, "tables", "manuscript"))
  }
  return(file.path(dev_dir, "tables", "manuscript"))
}

#' Campaign directory under simulations/manuscript/.
#'
#' @param sim_root Simulation root.
#' @param campaign Campaign name.
#' @return Absolute path (created if missing).
MsCampaignDir <- function(sim_root, campaign) {
  path <- file.path(sim_root, campaign)
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  return(path)
}

#' Cell directory for a design and sample size.
#'
#' @param campaign_dir Campaign directory.
#' @param design_id Design identifier.
#' @param n Sample size.
#' @return Absolute path (created if missing).
MsCellDir <- function(campaign_dir, design_id, n) {
  path <- file.path(
    campaign_dir,
    paste0("design_", design_id),
    paste0("n_", format(n, scientific = FALSE, trim = TRUE))
  )
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  return(path)
}

#' Git commit for a repository path, or NA.
#'
#' @param repo_path Path inside a git repo.
#' @return Character commit hash or NA_character_.
MsGitCommit <- function(repo_path) {
  if (!dir.exists(repo_path)) {
    return(NA_character_)
  }
  out <- tryCatch(
    {
      system2(
        "git",
        c("-C", repo_path, "rev-parse", "HEAD"),
        stdout = TRUE,
        stderr = FALSE
      )
    },
    error = function(e) {
      return(NA_character_)
    }
  )
  if (length(out) < 1L || is.na(out[1L]) || !nzchar(out[1L])) {
    return(NA_character_)
  }
  return(out[1L])
}
