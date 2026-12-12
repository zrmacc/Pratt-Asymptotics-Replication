# Figure S2. Quantile comparison with the Gaussian quadratic-plus-linear reference.
# The source stage simulates three regular nulls. The analysis stage standardizes
# these replicates and the singular-null replicates from Figure 1.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- args_all[grep("^--file=", args_all)]
if (length(file_arg) < 1L) {
  stop("Run this script with Rscript.", call. = FALSE)
}
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
lib_dir <- file.path(dirname(script_path), "lib")
ms_lib <- file.path(dirname(dirname(script_path)), "lib")
source(file.path(lib_dir, "runtime.R"))
source(file.path(lib_dir, "design.R"))
source(file.path(lib_dir, "estimate.R"))
source(file.path(lib_dir, "store.R"))
source(file.path(lib_dir, "status.R"))
source(file.path(lib_dir, "merge.R"))
source(file.path(lib_dir, "plot.R"))
source(file.path(ms_lib, "davies.R"))
source(file.path(ms_lib, "distribution_validation.R"))
source(file.path(lib_dir, "figure3v4_run.R"))
source(file.path(lib_dir, "figure3v4_output.R"))
source(file.path(lib_dir, "figure4_run.R"))
source(file.path(lib_dir, "figure4_output.R"))

options(warn = 1)

argv <- commandArgs(trailingOnly = TRUE)
stage <- "analysis"
kept <- character()
i <- 1L
while (i <= length(argv)) {
  if (identical(argv[[i]], "--stage")) {
    if (i == length(argv)) {
      PiStop("--stage needs source or analysis.")
    }
    stage <- argv[[i + 1L]]
    i <- i + 2L
  } else {
    kept <- c(kept, argv[[i]])
    i <- i + 1L
  }
}

if (identical(stage, "source")) {
  F3v4AssertPackages()
  args <- F3v4ParseArgs(kept)
  if (identical(args$mode, "plot")) {
    PiStop("Figure S2 is drawn with --stage analysis --mode plot.")
  }
  dev_root <- PiDevelopmentRoot()
  F3v4LoadPackage(dev_root)
  paths <- F3v4Paths(dev_root, smoke = F3v4IsSmoke(args))
  if (identical(args$mode, "validate")) {
    F3v4Validate(args, paths, lib_dir)
  } else if (identical(args$mode, "exact")) {
    F3v4Exact(paths)
  } else if (identical(args$mode, "smoke") && is.na(args$shard_id)) {
    F3v4SmokeProtocol(paths)
  } else if (args$mode %in% c("smoke", "production")) {
    F3v4RunShard(args, paths)
  } else if (identical(args$mode, "status")) {
    failed <- F3v4ReportStatus(args, paths)
    if (isTRUE(failed)) {
      quit(save = "no", status = 1)
    }
  } else if (identical(args$mode, "merge")) {
    F3v4Merge(args, paths)
  }
  quit(save = "no", status = 0)
}

if (!identical(stage, "analysis")) {
  PiStop("--stage must be source or analysis.")
}

GrAssertPackages()
args <- GrParseArgs(kept)
dev_root <- PiDevelopmentRoot()
paths <- GrPaths(dev_root, smoke = GrIsSmoke(args))
GrPrintBanner(args, paths)

if (identical(args$mode, "validate")) {
  GrValidate(args, paths, lib_dir)
} else if (identical(args$mode, "smoke") && is.na(args$shard_id)) {
  GrSmokeProtocol(paths)
} else if (args$mode %in% c("smoke", "analyze")) {
  GrRunShard(args, paths)
} else if (identical(args$mode, "status")) {
  ready <- GrReportStatus(args, paths)
  cat(sprintf("READY_TO_MERGE: %s\n", if (isTRUE(ready)) "yes" else "no"))
  if (!isTRUE(ready) && identical(Sys.getenv("PI_GR_REQUIRE_READY"), "1")) {
    quit(save = "no", status = 1)
  }
} else if (identical(args$mode, "merge")) {
  GrMerge(args, paths)
} else if (identical(args$mode, "plot")) {
  GrPlot(paths)
}

quit(save = "no", status = 0)
