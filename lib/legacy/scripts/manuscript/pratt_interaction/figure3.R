# Figure 4. Strict-global-null distribution of the scaled interaction Pratt index.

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
source(file.path(lib_dir, "figure3_run.R"))
source(file.path(lib_dir, "figure3_output.R"))

options(warn = 1)
GnAssertPackages()
args <- GnParseArgs(commandArgs(trailingOnly = TRUE))
dev_root <- PiDevelopmentRoot()
paths <- GnPaths(dev_root, smoke = GnIsSmoke(args))
GnPrintBanner(args, paths)

if (identical(args$mode, "validate")) {
  GnValidate(args, paths, lib_dir)
} else if (identical(args$mode, "smoke") && is.na(args$shard_id)) {
  GnSmokeProtocol(paths)
} else if (args$mode %in% c("smoke", "simulate")) {
  GnRunShard(args, paths)
} else if (identical(args$mode, "status")) {
  ready <- GnReportStatus(args, paths)
  cat(sprintf("READY_TO_MERGE: %s\n", if (isTRUE(ready)) "yes" else "no"))
  if (!isTRUE(ready) && identical(Sys.getenv("PI_GN_REQUIRE_READY"), "1")) {
    quit(save = "no", status = 1)
  }
} else if (identical(args$mode, "merge")) {
  GnMerge(args, paths)
} else if (identical(args$mode, "plot")) {
  GnPlot(paths)
}

quit(save = "no", status = 0)
