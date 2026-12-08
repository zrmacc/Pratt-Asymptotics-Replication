# Figure 1. Signed Pratt-Wald statistic under the regular and singular nulls.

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
source(file.path(lib_dir, "simulate.R"))
source(file.path(lib_dir, "status.R"))
source(file.path(lib_dir, "merge.R"))
source(file.path(lib_dir, "plot.R"))

options(warn = 1)
PiAssertPackages()
args <- PiParseArgs(commandArgs(trailingOnly = TRUE))
paths <- PiPaths(PiDevelopmentRoot())

if (identical(args$mode, "simulate")) {
  PiRunShard(args, paths, smoke = FALSE)
} else if (identical(args$mode, "smoke")) {
  PiRunShard(args, paths, smoke = TRUE)
} else if (identical(args$mode, "status")) {
  failed <- PiReportStatus(args, paths)
  if (isTRUE(failed)) {
    quit(save = "no", status = 1)
  }
} else if (identical(args$mode, "merge")) {
  PiMerge(args, paths)
} else if (identical(args$mode, "plot")) {
  PiPlot(paths)
}

quit(save = "no", status = 0)
