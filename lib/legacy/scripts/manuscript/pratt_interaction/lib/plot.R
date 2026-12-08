# Purpose: Figure 1 from the frozen plot-data object.

#' Shared theme for both Figure 1 panels.
#'
#' @return A ggplot2 theme.
PiFigureTheme <- function() {
  theme <- ggplot2::theme_classic(base_family = "sans", base_size = 8)
  theme <- theme + ggplot2::theme(
    axis.line = ggplot2::element_line(
      colour = "black",
      linewidth = PiPt(0.4)
    ),
    axis.ticks = ggplot2::element_line(
      colour = "black",
      linewidth = PiPt(0.4)
    ),
    axis.text = ggplot2::element_text(size = 7),
    axis.title = ggplot2::element_text(size = 8),
    legend.text = ggplot2::element_text(size = 7),
    legend.title = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 7),
    strip.background = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    legend.position = "top"
  )
  return(theme)
}

#' Color and linetype scales shared by both panels.
#'
#' @return List of two ggplot2 scales.
PiFigureScales <- function() {
  values <- c(first_order = "#0072B2", second_order = "#D55E00")
  lines <- c(first_order = "solid", second_order = "longdash")
  labels <- c(
    first_order = "Regular null",
    second_order = "Singular null"
  )
  breaks <- c("first_order", "second_order")
  scales <- list(
    ggplot2::scale_color_manual(
      values = values,
      breaks = breaks,
      labels = labels,
      name = "Regime"
    ),
    ggplot2::scale_linetype_manual(
      values = lines,
      breaks = breaks,
      labels = labels,
      name = "Regime"
    )
  )
  return(scales)
}

#' Prepare a plot-data frame for faceting.
#'
#' @param frame Data frame containing design_id and n.
#' @return Data frame with factor columns.
PiPrepareFacet <- function(frame) {
  frame$design_id <- factor(
    frame$design_id,
    levels = c("first_order", "second_order")
  )
  frame$n <- factor(
    as.character(frame$n),
    levels = c("100", "500", "2000", "5000")
  )
  return(frame)
}

#' Normal quantile panel.
#'
#' @param qq Quantile data frame.
#' @return A ggplot object.
PiPanelQuantiles <- function(qq) {
  qq <- PiPrepareFacet(qq)
  scales <- PiFigureScales()
  panel <- ggplot2::ggplot(
    qq,
    ggplot2::aes(
      x = normal,
      y = empirical,
      color = design_id,
      linetype = design_id,
      group = design_id
    )
  )
  panel <- panel + ggplot2::geom_line(linewidth = PiPt(0.7))
  panel <- panel + ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linewidth = PiPt(0.4),
    linetype = "dashed",
    colour = "black"
  )
  panel <- panel + scales[[1L]]
  panel <- panel + scales[[2L]]
  panel <- panel + ggplot2::facet_wrap(
    ~n,
    nrow = 1,
    labeller = ggplot2::labeller(
      n = function(value) paste0("N = ", value)
    )
  )
  panel <- panel + ggplot2::labs(
    x = "Standard normal quantile",
    y = "Empirical quantile"
  )
  panel <- panel + PiFigureTheme()
  return(panel)
}

#' Density panel.
#'
#' @param density Density data frame.
#' @param xlim Common display limits.
#' @return A ggplot object.
PiPanelDensities <- function(density, xlim) {
  reference <- density[density$design_id == "first_order", , drop = FALSE]
  reference$n <- factor(
    as.character(reference$n),
    levels = c("100", "500", "2000", "5000")
  )
  density <- PiPrepareFacet(density)
  scales <- PiFigureScales()
  panel <- ggplot2::ggplot(
    density,
    ggplot2::aes(
      x = x,
      y = density,
      color = design_id,
      linetype = design_id,
      group = design_id
    )
  )
  panel <- panel + ggplot2::geom_line(linewidth = PiPt(0.7))
  panel <- panel + ggplot2::geom_line(
    data = reference,
    ggplot2::aes(x = x, y = normal_density, group = n),
    colour = "black",
    linetype = "dashed",
    linewidth = PiPt(0.4),
    inherit.aes = FALSE
  )
  panel <- panel + scales[[1L]]
  panel <- panel + scales[[2L]]
  panel <- panel + ggplot2::facet_wrap(
    ~n,
    nrow = 1,
    labeller = ggplot2::labeller(
      n = function(value) paste0("N = ", value)
    )
  )
  panel <- panel + ggplot2::coord_cartesian(xlim = xlim)
  panel <- panel + ggplot2::labs(x = "Signed Pratt-Wald statistic", y = "Density")
  panel <- panel + PiFigureTheme()
  return(panel)
}

#' Stack the two panels under one legend.
#'
#' @param panel_a Quantile panel.
#' @param panel_b Density panel.
#' @return A ggplot or gtable object that ggsave can write.
PiAssembleFigure <- function(panel_a, panel_b) {
  if (identical(PiPlotAssembler(), "patchwork")) {
    panel_a <- panel_a + ggplot2::theme(legend.position = "top")
    panel_b <- panel_b + ggplot2::theme(legend.position = "none")
    figure <- panel_a / panel_b
    figure <- figure + patchwork::plot_layout(guides = "collect")
    figure <- figure + patchwork::plot_annotation(tag_levels = "A")
    figure <- figure & ggplot2::theme(
      plot.tag = ggplot2::element_text(face = "bold", size = 9),
      legend.position = "top"
    )
    return(figure)
  }
  legend <- cowplot::get_legend(panel_a)
  panel_a <- panel_a + ggplot2::theme(legend.position = "none")
  panel_b <- panel_b + ggplot2::theme(legend.position = "none")
  panels <- cowplot::plot_grid(
    panel_a,
    panel_b,
    ncol = 1,
    labels = c("A", "B"),
    label_fontface = "bold",
    label_size = 9
  )
  figure <- cowplot::plot_grid(
    legend,
    panels,
    ncol = 1,
    rel_heights = c(0.1, 1)
  )
  return(figure)
}

#' Caption text for the eight-cell Figure 1.
#'
#' @return Character vector of lines.
PiCaptionLines <- function() {
  lines <- c(
    "# Figure 1",
    "",
    "Finite-sample signed Pratt-Wald statistics for the interaction.",
    "Both cases set the interaction coefficient to zero. The",
    "regular null has c_0 = 1, from main-effect coefficients 0.5 and 0.5.",
    "The singular null has c_0 = 0, from main-effect coefficients 0.5 and",
    "-0.5. Each case is simulated at sample sizes 100, 500, 2000, and 5000,",
    "with 100,000 replicates. Panel A compares empirical quantiles with",
    "standard normal quantiles. Panel B compares kernel density estimates with",
    "the standard normal density. Blue solid curves are the regular null",
    "and orange long-dashed curves are the singular null. Thin black",
    "dashed lines are the standard-normal references. The figure is meant to",
    "show ordinary normal convergence under the regular null and its",
    "failure under the singular null.",
    ""
  )
  return(lines)
}

#' Write the Figure 1 caption.
#'
#' @param path Caption path.
#' @return Invisible NULL.
PiWriteCaption <- function(path) {
  writeLines(PiCaptionLines(), path)
  return(invisible(NULL))
}

#' Read frozen plot data and check its inventory checksum.
#'
#' @param paths Path list.
#' @return Plot-data list.
PiReadPlotData <- function(paths) {
  rds_path <- file.path(paths$tables, "figure1_plotdata.rds")
  completion_path <- file.path(
    paths$sim,
    "merged",
    "replicates_v2",
    "completion.json"
  )
  if (!file.exists(rds_path)) {
    PiStop("figure1_plotdata.rds is missing. Run --mode merge before --mode plot.")
  }
  if (!file.exists(completion_path)) {
    PiStop("completion.json is missing, so the plot-data checksum cannot be checked.")
  }
  plotdata <- readRDS(rds_path)
  if (is.null(plotdata$meta$inventory_checksum) || !nzchar(plotdata$meta$inventory_checksum)) {
    PiStop("figure1_plotdata.rds has no inventory checksum.")
  }
  completion <- PiReadJson(completion_path)
  if (!identical(
    as.character(plotdata$meta$inventory_checksum),
    as.character(completion$inventory_checksum)
  )) {
    PiStop("figure1_plotdata.rds does not match the merged inventory checksum.")
  }
  return(plotdata)
}

#' PDF device used to create the manuscript plots.
#'
#' @return A graphics device function.
PiPdfDevice <- function() {
  return(grDevices::pdf)
}

#' Draw Figure 1 and write the PDF.
#'
#' @param paths Path list.
#' @return Invisible NULL.
PiPlot <- function(paths) {
  plotdata <- PiReadPlotData(paths)
  panel_a <- PiPanelQuantiles(plotdata$qq)
  panel_b <- PiPanelDensities(plotdata$density, plotdata$meta$display_xlim)
  figure <- PiAssembleFigure(panel_a, panel_b)
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure1.pdf")
  device <- PiPdfDevice()
  device_name <- "grDevices::pdf"
  if (identical(device, grDevices::cairo_pdf)) {
    device_name <- "grDevices::cairo_pdf"
  }
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    device = device,
    width = 183,
    height = 125,
    units = "mm",
    bg = "white"
  )
  caption_path <- file.path(
    paths$figures,
    "figure1_first_second_order_caption.md"
  )
  PiWriteCaption(caption_path)
  PiAppendProgress(
    paths$log,
    paste0(
      "COMPLETE rows=",
      sum(plotdata$summary$n_reps),
      " inventory_sha256=",
      plotdata$meta$inventory_checksum,
      " device=",
      device_name,
      " pdf=",
      pdf_path,
      " caption=",
      caption_path
    )
  )
  message("Wrote ", pdf_path, " with ", device_name)
  return(invisible(NULL))
}
