# Figure 6. Saddlepoint calibration under the asymmetric regular null.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- args_all[grep("^--file=", args_all)]
if (length(file_arg) < 1L) {
  stop("Run this script with Rscript.", call. = FALSE)
}
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
lib_dir <- file.path(dirname(script_path), "lib")
ms_dir <- file.path(dirname(dirname(script_path)), "lib")
source(file.path(lib_dir, "runtime.R"))
source(file.path(lib_dir, "design.R"))
source(file.path(lib_dir, "estimate.R"))
source(file.path(lib_dir, "store.R"))
source(file.path(lib_dir, "status.R"))
source(file.path(lib_dir, "merge.R"))
source(file.path(lib_dir, "plot.R"))
source(file.path(ms_dir, "davies.R"))
source(file.path(lib_dir, "figure3v4_run.R"))
source(file.path(lib_dir, "figure3v4_output.R"))
source(file.path(lib_dir, "figure3v6_run.R"))
source(file.path(lib_dir, "figure3v7_run.R"))
source(file.path(lib_dir, "figure3v8_run.R"))
source(file.path(lib_dir, "figure3v8_output.R"))

options(warn = 1)
F3v4AssertPackages()
args <- F3v8ParseArgs(commandArgs(trailingOnly = TRUE))
dev_root <- PiDevelopmentRoot()
selection <- F3v8ReadSelection(dev_root)
F3v8SetSelection(selection)
F3v8AssertArgsMatchSelection(args, selection)
if (!identical(args$mode, "plot")) {
  F3v4LoadPackage(dev_root)
}
paths <- F3v8Paths(dev_root, smoke = F3v8IsSmoke(args))
F3v8PrintBanner(args, paths)

if (identical(args$mode, "validate")) {
  F3v8Validate(args, paths, lib_dir)
} else if (identical(args$mode, "exact")) {
  F3v8Exact(paths)
} else if (identical(args$mode, "smoke") && is.na(args$shard_id)) {
  F3v8SmokeProtocol(paths)
} else if (args$mode %in% c("smoke", "production")) {
  F3v8RunShard(args, paths)
} else if (identical(args$mode, "status")) {
  failed <- F3v8ReportStatus(args, paths)
  if (isTRUE(failed)) {
    quit(save = "no", status = 1)
  }
} else if (identical(args$mode, "merge")) {
  F3v8Merge(args, paths)
} else if (identical(args$mode, "plot")) {
  F3v8Plot(paths)
}

quit(save = "no", status = 0)
