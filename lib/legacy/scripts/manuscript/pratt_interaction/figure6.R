# Figure 7. Paired differences in Wald statistics under local alternatives.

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
source(file.path(lib_dir, "figure6.R"))

options(warn = 1)
F2AssertPackages()
args <- PiParseArgs(commandArgs(trailingOnly = TRUE))
paths <- F2Paths(PiDevelopmentRoot())

if (identical(args$mode, "simulate")) {
  if (!identical(as.integer(args$target_reps), 10000L) ||
    !identical(as.integer(args$batch_size), 200L) ||
    !identical(as.integer(args$seed), 2026092102L)) {
    PiStop(
      "Production Figure 7 must use --target-reps 10000 --batch-size 200 --seed 2026092102."
    )
  }
  F2RunShard(args, paths, smoke = FALSE)
} else if (identical(args$mode, "smoke")) {
  F2RunShard(args, paths, smoke = TRUE)
} else if (identical(args$mode, "status")) {
  failed <- F2ReportStatus(args, paths)
  if (isTRUE(failed)) {
    quit(save = "no", status = 1)
  }
} else if (identical(args$mode, "merge")) {
  F2Merge(args, paths)
} else if (identical(args$mode, "plot")) {
  F2Plot(paths)
}

quit(save = "no", status = 0)
