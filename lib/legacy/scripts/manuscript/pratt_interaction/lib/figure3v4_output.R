# Summarize the regular-null simulations used in Figure S2.

#' Calibration table for every cell, method, and nominal level.
#'
#' @param frame Replicate data frame.
#' @param cells Design cells.
#' @return Data frame.
F3v4CalibrationTable <- function(frame, cells) {
  rows <- list()
  methods <- data.frame(
    method = F3V4_METHOD_LEVELS,
    column = c("p_wald", "p_saddle"),
    stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    denom <- nrow(sub)
    for (m in seq_len(nrow(methods))) {
      pval <- sub[[methods$column[[m]]]]
      for (alpha in F3V4_ALPHAS) {
        reject <- !is.na(pval) & pval <= alpha
        k <- sum(reject)
        interval <- PiWilsonInterval(k, denom)
        complete <- sum(is.finite(pval))
        rows[[length(rows) + 1L]] <- data.frame(
          design_id = cell$design_id,
          role = cell$role,
          c0 = cell$c0,
          q_n = cell$q_n,
          n = cell$n,
          method = methods$method[[m]],
          alpha = alpha,
          rejections = k,
          denominator = denom,
          complete_case_n = complete,
          rate = k / denom,
          rate_lcl = interval[["lcl"]],
          rate_ucl = interval[["ucl"]],
          ratio = (k / denom) / alpha,
          ratio_lcl = interval[["lcl"]] / alpha,
          ratio_ucl = interval[["ucl"]] / alpha,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Paired saddlepoint-minus-Wald rejection differences.
#'
#' @param frame Replicate data frame.
#' @param cells Design cells.
#' @return Data frame.
F3v4PairedTable <- function(frame, cells) {
  rows <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    denom <- nrow(sub)
    for (alpha in F3V4_ALPHAS) {
      wald <- !is.na(sub$p_wald) & sub$p_wald <= alpha
      saddle <- !is.na(sub$p_saddle) & sub$p_saddle <= alpha
      diff <- as.numeric(saddle) - as.numeric(wald)
      se <- stats::sd(diff) / sqrt(denom)
      z <- stats::qnorm(0.975)
      rows[[length(rows) + 1L]] <- data.frame(
        design_id = cell$design_id,
        role = cell$role,
        c0 = cell$c0,
        q_n = cell$q_n,
        alpha = alpha,
        mean_diff = mean(diff),
        se = se,
        lcl = mean(diff) - z * se,
        ucl = mean(diff) + z * se,
        n = denom,
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Diagnostic summaries.
#'
#' @param frame Replicate data frame.
#' @param cells Design cells.
#' @return Data frame.
F3v4DiagnosticsTable <- function(frame, cells) {
  rows <- lapply(seq_len(nrow(cells)), function(i) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    sqrt_n_c0 <- sqrt(cell$n) * sub$c0_hat
    q_n_hat <- sub$q_n_hat
    row <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      n = nrow(sub),
      estimator_failures = sum(!as.logical(sub$finite_ok) | is.na(sub$kappa_ab)),
      saddle_failures = sum(as.logical(sub$saddle_failure)),
      gaussian_fallback = sum(sub$saddle_method == "Gaussian fallback", na.rm = TRUE),
      median_sqrtn_c0 = stats::median(sqrt_n_c0, na.rm = TRUE),
      p01_sqrtn_c0 = stats::quantile(sqrt_n_c0, 0.01, na.rm = TRUE, names = FALSE),
      p99_sqrtn_c0 = stats::quantile(sqrt_n_c0, 0.99, na.rm = TRUE, names = FALSE),
      median_q_n = stats::median(q_n_hat, na.rm = TRUE),
      p01_q_n = stats::quantile(q_n_hat, 0.01, na.rm = TRUE, names = FALSE),
      p99_q_n = stats::quantile(q_n_hat, 0.99, na.rm = TRUE, names = FALSE),
      stringsAsFactors = FALSE
    )
    return(row)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Load exact diagnostic CSVs.
#'
#' @param exact_dir Exact directory.
#' @return Data frame.
F3v4LoadExact <- function(exact_dir) {
  files <- list.files(exact_dir, pattern = "^f3_sp_.*\\.csv$", full.names = TRUE)
  if (length(files) < 1L) {
    PiStop("Exact diagnostic CSVs are missing.")
  }
  frames <- lapply(files, function(path) {
    utils::read.csv(path, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  return(out)
}

#' Merge shards, write tables, and freeze plot data.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F3v4Merge <- function(args, paths) {
  cells <- F3v4WriteDesigns(paths)
  staging <- paste0(paths$merged, ".staging")
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  frames <- list()
  inventory <- list()
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    records <- PiScanShard(
      shard_dir,
      read_ids = TRUE,
      schema_version = F3V4_SCHEMA_VERSION,
      design_version = F3V4_DESIGN_VERSION
    )
    if (length(records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified batches."))
    }
    for (record in records) {
      inventory[[length(inventory) + 1L]] <- list(
        shard_id = shard_id,
        design_id = record$design_id,
        batch_id = record$batch_id,
        path = record$path,
        sha256 = record$manifest$sha256,
        rows = length(record$replicate_ids)
      )
      frames[[length(frames) + 1L]] <- arrow::read_parquet(record$path)
    }
  }
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  if (any(frame$campaign != F3V4_CAMPAIGN)) {
    PiStop("Merged data contain a foreign campaign label.")
  }
  if ("run_label" %in% names(frame) &&
    any(frame$run_label == "smoke") &&
    !isTRUE(paths$smoke)) {
    PiStop("Production merge contains smoke rows.")
  }
  for (i in seq_len(nrow(cells))) {
    sub <- frame[frame$design_id == cells$design_id[[i]], , drop = FALSE]
    if (length(unique(sub$replicate_id)) != args$target_reps) {
      PiStop(paste0(
        cells$design_id[[i]],
        " has ",
        length(unique(sub$replicate_id)),
        " unique IDs; expected ",
        args$target_reps
      ))
    }
    if (anyDuplicated(sub$replicate_id) > 0L) {
      PiStop(paste0("Duplicate replicate IDs in ", cells$design_id[[i]]))
    }
  }
  exact <- F3v4LoadExact(paths$exact)
  calibration <- F3v4CalibrationTable(frame, cells)
  paired <- F3v4PairedTable(frame, cells)
  diagnostics <- F3v4DiagnosticsTable(frame, cells)
  designs <- cells
  plotdata <- list(
    calibration = calibration,
    paired = paired,
    diagnostics = diagnostics,
    designs = designs,
    exact = exact,
    meta = list(
      campaign = F3V4_CAMPAIGN,
      schema_version = F3V4_SCHEMA_VERSION,
      design_version = F3V4_DESIGN_VERSION,
      target_reps = as.integer(args$target_reps),
      smoke = isTRUE(paths$smoke),
      created_at = PiTimestamp()
    )
  )
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  WriteCsv <- function(data, name) {
    PiReplaceText(file.path(paths$tables, name), function(path) {
      utils::write.csv(data, path, row.names = FALSE)
    })
    return(invisible(NULL))
  }
  WriteCsv(designs, "figure3v4_designs.csv")
  WriteCsv(exact, "figure3v4_exact_reference.csv")
  WriteCsv(calibration, "figure3v4_calibration.csv")
  WriteCsv(paired, "figure3v4_paired_differences.csv")
  WriteCsv(diagnostics, "figure3v4_diagnostics.csv")
  PiReplaceText(file.path(paths$tables, "figure3v4_batches.md"), function(path) {
    lines <- c(
      "# Figure 3 v4 batches",
      "",
      sprintf("Rows: %d", nrow(frame)),
      sprintf("Shards: %d", args$shard_count),
      sprintf("Target reps per cell: %d", args$target_reps),
      ""
    )
    writeLines(lines, path)
  })
  rds_path <- file.path(paths$tables, "figure3v4_plotdata.rds")
  tmp <- paste0(rds_path, ".tmp")
  saveRDS(plotdata, tmp)
  if (file.exists(rds_path)) {
    file.remove(rds_path)
  }
  file.rename(tmp, rds_path)
  parquet_path <- file.path(staging, "replicates.parquet")
  arrow::write_parquet(frame, parquet_path)
  if (dir.exists(paths$merged)) {
    unlink(paths$merged, recursive = TRUE)
  }
  dir.create(dirname(paths$merged), recursive = TRUE, showWarnings = FALSE)
  if (!file.rename(staging, paths$merged)) {
    PiStop("Could not promote the merged replicate directory.")
  }
  PiWriteJsonAtomic(
    list(
      campaign = F3V4_CAMPAIGN,
      schema_version = F3V4_SCHEMA_VERSION,
      design_version = F3V4_DESIGN_VERSION,
      rows = nrow(frame),
      target_reps = as.integer(args$target_reps),
      cells = as.list(table(frame$design_id)),
      merged_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke)
    ),
    paths$completion,
    pretty = TRUE
  )
  message("Merged ", nrow(frame), " rows.")
  return(invisible(NULL))
}

#' Shared theme for saddlepoint calibration plots.
#'
#' @return ggplot2 theme.
F3v4Theme <- function() {
  theme <- ggplot2::theme_classic(base_family = "sans", base_size = 8) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
      axis.text = ggplot2::element_text(size = 7, colour = "black"),
      axis.title = ggplot2::element_text(size = 8),
      legend.text = ggplot2::element_text(size = 7),
      legend.title = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 7),
      strip.background = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top"
    )
  return(theme)
}

#' Method scales.
#'
#' @param labels Display labels in method order.
#' @return List of ggplot2 scales.
F3v4MethodScales <- function(labels = F3V4_METHOD_LABELS) {
  scales <- list(
    ggplot2::scale_colour_manual(
      values = F3V4_METHOD_COLORS,
      breaks = F3V4_METHOD_LEVELS,
      labels = labels
    ),
    ggplot2::scale_shape_manual(
      values = F3V4_METHOD_SHAPES,
      breaks = F3V4_METHOD_LEVELS,
      labels = labels
    ),
    ggplot2::scale_linetype_manual(
      values = F3V4_METHOD_LINES,
      breaks = F3V4_METHOD_LEVELS,
      labels = labels
    )
  )
  return(scales)
}

#' Panel A: primary-cell calibration curve.
#'
#' @param calibration Calibration table.
#' @return ggplot object.
F3v4PanelA <- function(calibration) {
  panel <- calibration[
    calibration$design_id == "f3_sp_primary_c040",
    ,
    drop = FALSE
  ]
  panel$method <- factor(panel$method, levels = F3V4_METHOD_LEVELS)
  plot <- ggplot2::ggplot(
    panel,
    ggplot2::aes(
      x = alpha,
      y = rate,
      colour = method,
      shape = method,
      linetype = method
    )
  ) +
    ggplot2::geom_abline(
      intercept = 0,
      slope = 1,
      colour = "grey40",
      linewidth = PiPt(0.4)
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = rate_lcl, ymax = rate_ucl),
      width = 0.05,
      linewidth = PiPt(0.4)
    ) +
    ggplot2::geom_line(linewidth = PiPt(0.7)) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::scale_x_log10(
      breaks = F3V4_ALPHAS,
      labels = format(F3V4_ALPHAS, scientific = FALSE, trim = TRUE)
    ) +
    ggplot2::scale_y_log10() +
    F3v4MethodScales() +
    ggplot2::coord_cartesian(xlim = c(0.001, 0.10), ylim = c(0.001, 0.10)) +
    ggplot2::labs(
      x = "Nominal significance level",
      y = "Empirical rejection probability"
    ) +
    F3v4Theme()
  return(plot)
}

#' Panel B: calibration ratios across curvature regimes.
#'
#' @param calibration Calibration table.
#' @return ggplot object.
F3v4PanelB <- function(calibration) {
  panel <- calibration[calibration$alpha %in% F3V4_PANEL_B_ALPHAS, , drop = FALSE]
  panel$method <- factor(panel$method, levels = F3V4_METHOD_LEVELS)
  order_ids <- c("f3_sp_strong_c020", "f3_sp_primary_c040", "f3_sp_weak_c080")
  labels <- c(
    "Quadratic-\ninfluenced",
    "Mixed linear-\nquadratic",
    "Linear-\ndominant"
  )
  panel$x <- factor(
    labels[match(panel$design_id, order_ids)],
    levels = labels
  )
  panel$facet <- factor(
    paste0("Nominal level ", format(panel$alpha, scientific = FALSE, trim = TRUE)),
    levels = paste0("Nominal level ", format(F3V4_PANEL_B_ALPHAS, scientific = FALSE, trim = TRUE))
  )
  dodge <- ggplot2::position_dodge(width = 0.4)
  plot <- ggplot2::ggplot(
    panel,
    ggplot2::aes(
      x = x,
      y = ratio,
      colour = method,
      shape = method,
      linetype = method,
      group = method
    )
  ) +
    ggplot2::annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = 0.9,
      ymax = 1.1,
      fill = "grey90"
    ) +
    ggplot2::geom_hline(yintercept = 1, colour = "black", linewidth = PiPt(0.4)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = ratio_lcl, ymax = ratio_ucl),
      position = dodge,
      width = 0.2,
      linewidth = PiPt(0.5)
    ) +
    ggplot2::geom_point(position = dodge, size = 1.5) +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    F3v4MethodScales() +
    ggplot2::labs(
      x = "Term-balance regime",
      y = "Empirical rejection rate / nominal"
    ) +
    F3v4Theme()
  return(plot)
}

#' Caption for the regular-null calibration plot.
#'
#' @param plotdata Plot-data list.
#' @return Character vector.
F3v4CaptionLines <- function(plotdata) {
  reps <- format(plotdata$meta$target_reps, big.mark = ",", scientific = FALSE)
  designs <- plotdata$designs
  regime_names <- c(
    f3_sp_strong_c020 = "quadratic-influenced",
    f3_sp_primary_c040 = "mixed linear-quadratic",
    f3_sp_weak_c080 = "linear-dominant"
  )
  q_lab <- paste(
    sprintf(
      "%s (c0=%.2f, q_N=%.3f)",
      unname(regime_names[designs$design_id]),
      designs$c0,
      designs$q_n
    ),
    collapse = "; "
  )
  lines <- c(
    "# Figure 3. Saddlepoint calibration",
    "",
    "Paired Pratt-Wald and Pratt-saddlepoint p-values for the interaction Pratt",
    "component under a regular null with beta_AB = 0. Independent draws",
    "A ~ N(1,1), B ~ N(1,1), and epsilon ~ N(0,1) generate",
    "Y = beta_A A + beta_B B + epsilon at N = 1000, with the fitted model",
    "including an intercept and the columns A, B, and AB. Main effects follow",
    "the fixed-contrast path beta_A = 0.5 + c0/2 and beta_B = -0.5 + c0/2.",
    paste0(
      "The three prespecified regular-null regimes are ",
      q_lab,
      ". Cells were chosen from the population quadratic-to-linear ratio q_N,",
      " not by screening their rejection rates."
    ),
    paste0(
      "Each cell uses ",
      reps,
      " paired replicates. Both procedures use the same Pratt estimate and the",
      " same influence-function standard error. The saddlepoint p-value is the",
      " equal-tail Lugannani-Rice calculation from the plug-in joint Gaussian",
      " quadratic-plus-linear reference, with c0 and Xi estimated under the",
      " reduced model beta_AB = 0."
    ),
    "Panel A shows nominal versus empirical rejection probability in the",
    "primary cell (c0 = 0.40) on logarithmic axes over 0.001-0.10.",
    "Panel B shows calibration ratios at 0.05, 0.01, and 0.001 across the",
    "three c0 regimes. Intervals are 95% Wilson score intervals. The figure",
    "does not claim uniform saddlepoint superiority near singularity.",
    ""
  )
  return(lines)
}

#' Draw the figure from stored plot data.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F3v4Plot <- function(paths) {
  rds_path <- file.path(paths$tables, "figure3v4_plotdata.rds")
  if (!file.exists(rds_path)) {
    PiStop("figure3v4_plotdata.rds is missing. Run --mode merge first.")
  }
  plotdata <- readRDS(rds_path)
  panel_a <- F3v4PanelA(plotdata$calibration)
  panel_b <- F3v4PanelB(plotdata$calibration)
  assembler <- PiPlotAssembler()
  if (identical(assembler, "patchwork")) {
    figure <- panel_a / panel_b +
      patchwork::plot_annotation(tag_levels = "A")
  } else {
    figure <- cowplot::plot_grid(
      panel_a,
      panel_b,
      ncol = 1,
      labels = c("A", "B"),
      label_size = 9
    )
  }
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure3_saddlepoint_calibration.pdf")
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    width = 7.2,
    height = 6.4,
    units = "in",
    device = grDevices::pdf
  )
  caption_path <- file.path(paths$figures, "figure3_saddlepoint_calibration_caption.md")
  if (!file.exists(caption_path)) {
    writeLines(F3v4CaptionLines(plotdata), caption_path)
  }
  message("Wrote ", pdf_path)
  return(invisible(NULL))
}
