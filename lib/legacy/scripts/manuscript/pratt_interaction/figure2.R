# Figure 2. Influence-function linearization and leave-one-out jackknife.
# Plot mode combines both sets of summaries.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- args_all[grep("^--file=", args_all)]
if (length(file_arg) < 1L) {
  stop("Run this script with Rscript.", call. = FALSE)
}
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
lib_dir <- file.path(dirname(script_path), "lib")
source(file.path(lib_dir, "runtime.R"))
source(file.path(lib_dir, "design.R"))
source(file.path(lib_dir, "estimate.R"))
source(file.path(lib_dir, "store.R"))
source(file.path(lib_dir, "status.R"))
source(file.path(lib_dir, "merge.R"))
source(file.path(lib_dir, "plot.R"))
source(file.path(lib_dir, "figure2_if_run.R"))
source(file.path(lib_dir, "figure2_if_output.R"))
source(file.path(lib_dir, "figure2_if_jackknife_run.R"))
source(file.path(lib_dir, "figure2_if_jackknife_output.R"))

options(warn = 1)

argv <- commandArgs(trailingOnly = TRUE)
component <- NA_character_
kept <- character()
i <- 1L
while (i <= length(argv)) {
  if (identical(argv[[i]], "--component")) {
    if (i == length(argv)) {
      PiStop("--component needs linearization or jackknife.")
    }
    component <- argv[[i + 1L]]
    i <- i + 2L
  } else {
    kept <- c(kept, argv[[i]])
    i <- i + 1L
  }
}

if (is.na(component)) {
  F2JkAssertPackages()
  args <- F2JkParseArgs(kept)
  if (!identical(args$mode, "plot")) {
    PiStop(
      paste(
        "Pass --component linearization or --component jackknife.",
        "Omit --component only with --mode plot."
      )
    )
  }
  dev_root <- PiDevelopmentRoot()
  paths <- F2JkPaths(dev_root, smoke = FALSE)
  F2JkPlot(paths)
  quit(save = "no", status = 0)
}

if (identical(component, "linearization")) {
  F2IfAssertPackages()
  args <- F2IfParseArgs(kept)
  dev_root <- PiDevelopmentRoot()
  paths <- F2IfPaths(dev_root, smoke = F2IfIsSmoke(args))
  F2IfPrintBanner(args, paths)
  if (identical(args$mode, "plot")) {
    PiStop("The manuscript figure is drawn with --mode plot and no --component.")
  } else if (identical(args$mode, "validate")) {
    F2IfValidate(args, paths, lib_dir)
  } else if (identical(args$mode, "smoke") && is.na(args$shard_id)) {
    F2IfSmokeProtocol(paths)
  } else if (args$mode %in% c("smoke", "simulate")) {
    F2IfRunShard(args, paths)
  } else if (identical(args$mode, "status")) {
    ready <- F2IfReportStatus(args, paths)
    cat(sprintf("READY_TO_MERGE: %s\n", if (isTRUE(ready)) "yes" else "no"))
    if (!isTRUE(ready) && identical(Sys.getenv("PI_F2IF_REQUIRE_READY"), "1")) {
      quit(save = "no", status = 1)
    }
  } else if (identical(args$mode, "merge")) {
    F2IfMerge(args, paths)
  }
  quit(save = "no", status = 0)
}

if (!identical(component, "jackknife")) {
  PiStop("--component must be linearization or jackknife.")
}

F2JkAssertPackages()
args <- F2JkParseArgs(kept)
dev_root <- PiDevelopmentRoot()
paths <- F2JkPaths(dev_root, smoke = F2JkIsSmoke(args))
F2JkPrintBanner(args, paths)
if (identical(args$mode, "validate")) {
  F2JkValidate(args, paths, lib_dir)
} else if (identical(args$mode, "smoke") && is.na(args$shard_id)) {
  F2JkSmokeProtocol(paths)
} else if (args$mode %in% c("smoke", "jackknife")) {
  F2JkRunShard(args, paths)
} else if (identical(args$mode, "status")) {
  ready <- F2JkReportStatus(args, paths)
  cat(sprintf("READY_TO_MERGE: %s\n", if (isTRUE(ready)) "yes" else "no"))
  if (!isTRUE(ready) && identical(Sys.getenv("PI_F2JK_REQUIRE_READY"), "1")) {
    quit(save = "no", status = 1)
  }
} else if (identical(args$mode, "merge")) {
  F2JkMerge(args, paths)
} else if (identical(args$mode, "plot")) {
  F2JkPlot(paths)
}

quit(save = "no", status = 0)
