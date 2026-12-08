GaussianTransitionFacets <- function(curves) {
  stopifnot(all(c("x", "density", "q") %in% names(curves)))
  singular <- "Singular null (linear term absent)"
  regular <- setdiff(unique(curves$q), singular)
  ratio <- as.numeric(regular)
  stopifnot(length(regular) == 7L, all(is.finite(ratio)), singular %in% curves$q)
  regular <- regular[order(ratio)]
  curves$panel <- factor(
    curves$q,
    levels = c(regular, singular),
    labels = c(paste0("q[N] == ", regular), "'Singular null'")
  )
  curves
}

GaussianTransitionPlot <- function(curves) {
  normal <- data.frame(x = sort(unique(curves$x)))
  normal$density <- stats::dnorm(normal$x)
  colours <- c("#0072B2", "#009E73", "#CC79A7", "#56B4E9",
               "#E69F00", "#882255", "#44AA99", "#D55E00")

  ggplot2::ggplot(curves, ggplot2::aes(x, density, fill = panel, color = panel)) +
    ggplot2::geom_area(alpha = 0.2, linewidth = 0) +
    ggplot2::geom_line(linewidth = 0.55) +
    ggplot2::geom_line(
      data = normal, ggplot2::aes(x, density), inherit.aes = FALSE,
      color = "gray30", linetype = "dashed", linewidth = 0.45
    ) +
    ggplot2::facet_wrap(~panel, ncol = 4, labeller = ggplot2::label_parsed) +
    ggplot2::scale_color_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::scale_x_continuous(breaks = c(-2, 0, 2, 4)) +
    ggplot2::labs(x = expression((hat(kappa)[AB] - E(T[N])) / SD(T[N])), y = "Density") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "none", strip.background = ggplot2::element_blank())
}
