# Render figure5 from saved analysis results.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = TRUE)
source(file.path(dirname(script_path), "..", "lib", "replication.R"))

source(file.path(Root, "lib", "plot_densities.R"))
paths <- RenderingPaths("figure5")
curves <- GaussianTransitionFacets(read.csv(file.path(paths$input, "figure5", "density_curves.csv")))
ggplot2::ggsave(paths$file, GaussianTransitionPlot(curves),
                width = 9, height = 5.6, device = grDevices::pdf)
