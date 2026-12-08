# Purpose: Paths, CLI, and runtime metadata for Pratt-interaction campaigns.

PI_CAMPAIGN <- "figure1_first_second_order"
PI_SCHEMA_VERSION <- "1.0.0"
PI_DESIGN_VERSION <- "2026-09-21-01"
PI_ANALYSIS_VERSION <- "2"

#' Stop with an actionable message.
#'
#' @param message Character message.
#' @return No return. Stops execution.
PiStop <- function(message) {
  stop(message, call. = FALSE)
}

#' Development directory that contains this campaign.
#'
#' @return Absolute path.
PiDevelopmentRoot <- function() {
  work <- Sys.getenv("PRATT_REPLICATION_WORK")
  if (nzchar(work)) {
    return(normalizePath(work, mustWork = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grep("^--file=", args)]
  if (length(file_arg) < 1L) {
    PiStop(
      paste(
        "Cannot locate the driver path.",
        "Run this script with Rscript."
      )
    )
  }
  script <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
  root <- normalizePath(
    file.path(dirname(script), "..", "..", ".."),
    mustWork = TRUE
  )
  return(root)
}

#' Campaign input and output paths.
#'
#' @param dev_root Development directory.
#' @return Named list of absolute paths.
PiPaths <- function(dev_root) {
  out <- list(
    dev_root = dev_root,
    sim = file.path(
      dev_root,
      "simulations",
      "manuscript",
      "pratt_interaction",
      "figure1_first_second_order"
    ),
    smoke_sim = file.path(
      dev_root,
      "simulations",
      "manuscript",
      "pratt_interaction",
      "figure1_first_second_order_smoke"
    ),
    log = file.path(
      dev_root,
      "logs",
      "manuscript",
      "pratt_interaction",
      "figure1_first_second_order"
    ),
    smoke_log = file.path(
      dev_root,
      "logs",
      "manuscript",
      "pratt_interaction",
      "figure1_first_second_order_smoke"
    ),
    tables = file.path(
      dev_root,
      "tables",
      "manuscript",
      "pratt_interaction"
    ),
    figures = file.path(
      dev_root,
      "figures",
      "manuscript",
      "pratt_interaction"
    )
  )
  return(out)
}

#' Require campaign packages and name anything missing.
#'
#' @return Invisible NULL.
PiAssertPackages <- function() {
  required <- c("arrow", "jsonlite", "digest", "ggplot2")
  present <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
  missing <- required[!present]
  has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
  has_cowplot <- requireNamespace("cowplot", quietly = TRUE)
  if (!has_patchwork && !has_cowplot) {
    missing <- c(missing, "patchwork or cowplot")
  }
  if (!requireNamespace("parallel", quietly = TRUE)) {
    missing <- c(missing, "parallel")
  }
  if (length(missing) > 0L) {
    PiStop(paste0(
      "Missing required packages: ",
      paste(missing, collapse = ", "),
      ". Install them before launching. ",
      "Workers must not install packages during a run."
    ))
  }
  return(invisible(NULL))
}

#' Assembler used for the two-panel figure.
#'
#' @return Either "patchwork" or "cowplot".
PiPlotAssembler <- function() {
  return("cowplot")
}

#' Parse driver command-line arguments.
#'
#' @param argv Character vector from commandArgs(trailingOnly = TRUE).
#' @return Named list of validated arguments.
PiParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 100000L,
    batch_size = 250L,
    seed = 2026092101L,
    cores = 1L
  )
  integer_names <- c(
    "shard_id",
    "shard_count",
    "target_reps",
    "batch_size",
    "seed",
    "cores"
  )
  if (length(argv) < 1L) {
    PiStop(PiUsage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", PiUsage()))
    }
    name <- gsub("-", "_", sub("^--", "", token))
    if (!name %in% names(spec)) {
      PiStop(paste0("Unknown option: --", sub("^--", "", token)))
    }
    if (i == length(argv)) {
      PiStop(paste0("Missing value for --", sub("^--", "", token)))
    }
    raw <- argv[[i + 1L]]
    if (name %in% integer_names) {
      parsed <- suppressWarnings(as.integer(raw))
      if (is.na(parsed) || !grepl("^[0-9]+$", raw)) {
        PiStop(paste0("--", gsub("_", "-", name), " must be a positive integer."))
      }
      spec[[name]] <- parsed
    } else {
      spec[[name]] <- raw
    }
    i <- i + 2L
  }
  return(PiValidateArgs(spec))
}

#' Usage text for the driver.
#'
#' @return Character string.
PiUsage <- function() {
  paste(
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure1.R",
    "--mode simulate|merge|plot|status|smoke",
    "[--shard-id 1..6] [--shard-count 6]",
    "[--target-reps 100000] [--batch-size 250]",
    "[--seed 2026092101] [--cores 1]"
  )
}

#' Validate a parsed argument list.
#'
#' @param spec Named list from PiParseArgs.
#' @return Validated list.
PiValidateArgs <- function(spec) {
  modes <- c("simulate", "merge", "plot", "status", "smoke")
  if (!spec$mode %in% modes) {
    PiStop(paste0("--mode must be one of: ", paste(modes, collapse = ", "), "."))
  }
  if (spec$shard_count != 6L) {
    PiStop("--shard-count must be 6.")
  }
  if (spec$cores != 1L) {
    PiStop("--cores must be 1. Each shard is a separate process.")
  }
  if (spec$target_reps < 1L) {
    PiStop("--target-reps must be at least 1.")
  }
  if (spec$batch_size < 1L) {
    PiStop("--batch-size must be at least 1.")
  }
  needs_shard <- spec$mode %in% c("simulate", "smoke")
  if (needs_shard && is.na(spec$shard_id)) {
    PiStop("--shard-id is required for simulate and smoke.")
  }
  if (!is.na(spec$shard_id) && (spec$shard_id < 1L || spec$shard_id > 6L)) {
    PiStop("--shard-id must be an integer from 1 to 6.")
  }
  return(spec)
}

#' UTC timestamp string.
#'
#' @param time A POSIXct value. Defaults to now.
#' @return Character timestamp.
PiTimestamp <- function(time = Sys.time()) {
  stamp <- format(time, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  return(stamp)
}

#' Convert points to ggplot2 linewidth units (millimetres).
#'
#' @param pt Line width in points.
#' @return Numeric width in millimetres.
PiPt <- function(pt) {
  width <- pt * 25.4 / 72
  return(width)
}

#' Versions and commits recorded in manifests.
#'
#' @param dev_root Development directory.
#' @return Named list.
PiRuntimeInfo <- function(dev_root) {
  source_dir <- normalizePath(file.path(dev_root, "scripts"), mustWork = FALSE)
  campaign_commit <- tryCatch({
    commit <- suppressWarnings(system2(
      "git", c("-C", shQuote(source_dir), "rev-parse", "HEAD"),
      stdout = TRUE, stderr = FALSE
    ))
    if (length(commit) == 1L && is.null(attr(commit, "status"))) commit else NA_character_
  }, error = function(e) NA_character_)
  prattindex_commit <- NA_character_
  if (requireNamespace("PrattIndex", quietly = TRUE)) {
    description <- utils::packageDescription("PrattIndex")
    if (!is.null(description[["Config/Replication/SourceCommit"]])) {
      prattindex_commit <- description[["Config/Replication/SourceCommit"]]
    }
  }
  pkg_names <- c(
    "arrow",
    "jsonlite",
    "digest",
    "ggplot2",
    "cowplot",
    "patchwork",
    "parallel"
  )
  versions <- lapply(pkg_names, function(name) {
    if (!requireNamespace(name, quietly = TRUE)) {
      return(NA_character_)
    }
    return(as.character(utils::packageVersion(name)))
  })
  names(versions) <- pkg_names
  info <- list(
    r_version = R.version.string,
    prattindex_git_commit = prattindex_commit,
    campaign_scripts_git = campaign_commit,
    packages = versions,
    rng = c(
      "L'Ecuyer-CMRG",
      "Inversion",
      "Rejection"
    )
  )
  return(info)
}

#' Refuse production while smoke directories remain.
#'
#' @param paths Path list from PiPaths.
#' @return Invisible NULL.
PiAssertSmokeCleared <- function(paths) {
  candidates <- c(paths$smoke_sim, paths$smoke_log)
  present <- candidates[file.exists(candidates) | dir.exists(candidates)]
  if (length(present) > 0L) {
    PiStop(paste0(
      "Smoke outputs are still present. Remove them before production:\n",
      paste(present, collapse = "\n")
    ))
  }
  return(invisible(NULL))
}
