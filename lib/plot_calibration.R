# Regenerate the supplemental calibration figure from simulation summaries.
# Rscript lib/plot_calibration.R --input-dir <study-output> --figure <pdf>
argv <- commandArgs(trailingOnly = TRUE)
Option <- function(key) {
  pos <- match(key, argv)
  if (is.na(pos) || pos == length(argv)) stop("Missing option ", key)
  argv[[pos + 1L]]
}
input <- Option("--input-dir")
figure <- Option("--figure")
summary <- read.csv(file.path(input, "mc_summary.csv"))
sizes <- sort(unique(summary$n))
stopifnot(nrow(summary) == length(sizes) * 12L, all(summary$failures == 0L),
          all(summary$valid == summary$attempted), !anyDuplicated(summary[c("n", "alpha", "method")]))
method_levels <- c("Population exact", "Population saddlepoint", "Plug-in saddlepoint", "Pratt-Wald")
summary$method <- factor(summary$method, levels = method_levels)
summary$n <- factor(summary$n, levels = sizes)
summary$panel <- factor(summary$alpha, levels = c(.05, .01, .001),
                        labels = c("alpha == 0.05", "alpha == 0.01", "alpha == 0.001"))
nominal <- unique(summary[c("panel", "alpha")])
labels <- c("Population: numerical", "Population: saddlepoint", "Plug-in saddlepoint", "Pratt-Wald")
Format <- function(x) vapply(x, function(v) format(signif(v, 3), scientific = FALSE, trim = TRUE), character(1L))
dodge <- ggplot2::position_dodge(width = .30)
plot <- ggplot2::ggplot(summary, ggplot2::aes(x = n, y = rate, color = method,
                                            shape = method, group = method)) +
  ggplot2::geom_hline(data = nominal, ggplot2::aes(yintercept = alpha),
                     inherit.aes = FALSE, linetype = "dashed", linewidth = .35, color = "grey40") +
  ggplot2::geom_line(position = dodge, linewidth = .45) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
                        position = dodge, width = .07, linewidth = .4) +
  ggplot2::geom_point(position = dodge, size = 2) +
  ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_y", labeller = ggplot2::label_parsed) +
  ggplot2::scale_color_manual(values = c("#0072B2", "#009E73", "#D55E00", "#CC79A7"),
                              labels = labels, drop = FALSE) +
  ggplot2::scale_shape_manual(values = c(16, 17, 15, 18), labels = labels, drop = FALSE) +
  ggplot2::scale_y_continuous(labels = Format, limits = c(0, NA),
                              expand = ggplot2::expansion(mult = c(.02, .08))) +
  ggplot2::labs(x = "Sample size N", y = "Rejection probability", color = NULL, shape = NULL) +
  ggplot2::theme_classic(base_family = "sans", base_size = 10) +
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 9),
                 strip.background = ggplot2::element_blank(),
                 strip.text = ggplot2::element_text(size = 11),
                 panel.spacing = grid::unit(1.1, "lines")) +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
                  shape = ggplot2::guide_legend(nrow = 2, byrow = TRUE))
dir.create(dirname(figure), recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(figure, plot, width = 7.2, height = 3.7, units = "in", device = grDevices::pdf, useDingbats = FALSE)
stopifnot(file.exists(figure), file.info(figure)$size > 0)
message("Generated supplemental calibration figure from simulation summaries.")
