# Summarize the asymmetric regular-null simulations and plot Figure 6.

F3V8_METHOD_LABELS <- c("Pratt-Wald", "Plug-in saddlepoint")

# The manuscript calibration figure specifies stroke widths in TeX points.
F3v8LineWidth <- function(points) {
  points * 25.4 / 72.27
}

#' Transparent facet labels for the selected production settings.
#'
#' @return Named character vector keyed by design_id.
F3v8SettingLabels <- function() {
  labels <- c(
    f3_sp_beta_b_015_n005k = paste(
      "Greater quadratic influence",
      "beta_B = 0.15; c0 = 0.075; q_N = 0.287",
      sep = "\n"
    ),
    f3_sp_beta_b_030_n005k = paste(
      "Reference setting",
      "beta_B = 0.30; c0 = 0.150; q_N = 0.150",
      sep = "\n"
    ),
    f3_sp_beta_b_060_n005k = paste(
      "Greater linear influence",
      "beta_B = 0.60; c0 = 0.300; q_N = 0.086",
      sep = "\n"
    )
  )
  return(labels)
}

#' Ordered design IDs from greater quadratic to greater linear influence.
#'
#' @return Character vector.
F3v8SettingOrder <- function() {
  return(c(
    "f3_sp_beta_b_015_n005k",
    "f3_sp_beta_b_030_n005k",
    "f3_sp_beta_b_060_n005k"
  ))
}

#' Diagnostic summaries by simulation setting.
#'
#' @param frame Replicate data frame.
#' @param cells Design cells.
#' @return Data frame.
F3v8DiagnosticsTable <- function(frame, cells) {
  rows <- lapply(seq_len(nrow(cells)), function(i) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    fallback <- sub[sub$saddle_method == "Gaussian fallback", , drop = FALSE]
    fallback_rej <- 0L
    if (nrow(fallback) > 0L) {
      fallback_rej <- sum(vapply(F3V8_ALPHAS, function(alpha) {
        return(sum(!is.na(fallback$p_saddle) & fallback$p_saddle <= alpha))
      }, integer(1)))
    }
    row <- data.frame(
      design_id = cell$design_id,
      n = as.integer(cell$n),
      beta_b = cell$beta_b,
      replicates = nrow(sub),
      estimator_failures = sum(!as.logical(sub$finite_ok) | is.na(sub$kappa_ab)),
      saddle_failures = sum(as.logical(sub$saddle_failure)),
      gaussian_fallback = sum(sub$saddle_method == "Gaussian fallback", na.rm = TRUE),
      gaussian_fallback_rate = mean(sub$saddle_method == "Gaussian fallback", na.rm = TRUE),
      fallback_rejections_any_alpha = fallback_rej,
      sec_generate = sum(sub$sec_generate, na.rm = TRUE),
      sec_estimate = sum(sub$sec_estimate, na.rm = TRUE),
      sec_saddle = sum(sub$sec_saddle, na.rm = TRUE),
      median_c0 = stats::median(sub$c0_hat, na.rm = TRUE),
      p01_c0 = stats::quantile(sub$c0_hat, 0.01, na.rm = TRUE, names = FALSE),
      p99_c0 = stats::quantile(sub$c0_hat, 0.99, na.rm = TRUE, names = FALSE),
      median_q_n = stats::median(sub$q_n_hat, na.rm = TRUE),
      p01_q_n = stats::quantile(sub$q_n_hat, 0.01, na.rm = TRUE, names = FALSE),
      p99_q_n = stats::quantile(sub$q_n_hat, 0.99, na.rm = TRUE, names = FALSE),
      median_eig_ratio = stats::median(sub$eig_ratio_hat, na.rm = TRUE),
      p01_eig_ratio = stats::quantile(sub$eig_ratio_hat, 0.01, na.rm = TRUE, names = FALSE),
      p99_eig_ratio = stats::quantile(sub$eig_ratio_hat, 0.99, na.rm = TRUE, names = FALSE),
      median_skew = stats::median(sub$skew_hat, na.rm = TRUE),
      p01_skew = stats::quantile(sub$skew_hat, 0.01, na.rm = TRUE, names = FALSE),
      p99_skew = stats::quantile(sub$skew_hat, 0.99, na.rm = TRUE, names = FALSE),
      stringsAsFactors = FALSE
    )
    return(row)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Whether any Gaussian fallback rejected at any nominal level.
#'
#' @param frame Replicate data frame.
#' @return Data frame.
F3v8FallbackRejections <- function(frame) {
  sub <- frame[frame$saddle_method == "Gaussian fallback", , drop = FALSE]
  rows <- lapply(F3V8_ALPHAS, function(alpha) {
    k <- if (nrow(sub) < 1L) {
      0L
    } else {
      sum(!is.na(sub$p_saddle) & sub$p_saddle <= alpha)
    }
    out <- data.frame(
      alpha = alpha,
      fallback_n = nrow(sub),
      fallback_rejections = k,
      stringsAsFactors = FALSE
    )
    return(out)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Attach campaign, seed, and selection metadata to a summary table.
#'
#' @param data Data frame.
#' @param cells Design cells.
#' @return Data frame.
F3v8AnnotateSummary <- function(data, cells) {
  selection <- F3v8Selection()
  data$source_campaign <- F3V8_CAMPAIGN
  data$source_design_version <- F3V8_DESIGN_VERSION
  data$master_seed <- F3V8_MASTER_SEED
  data$selection_sha256 <- selection$sha256
  if (!"beta_b" %in% names(data)) {
    data$beta_b <- cells$beta_b[match(data$design_id, cells$design_id)]
  }
  return(data)
}

#' Merge simulation shards and write summary tables.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F3v8Merge <- function(args, paths) {
  cells <- F3v8WriteDesigns(paths)
  selection <- F3v8Selection()
  staging <- paste0(paths$merged, ".staging")
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  frames <- list()
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    records <- PiScanShard(
      shard_dir,
      read_ids = TRUE,
      schema_version = F3V8_SCHEMA_VERSION,
      design_version = F3V8_DESIGN_VERSION
    )
    if (length(records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified batches."))
    }
    for (record in records) {
      frames[[length(frames) + 1L]] <- arrow::read_parquet(record$path)
    }
  }
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  if (any(frame$campaign != F3V8_CAMPAIGN)) {
    PiStop("Merged data contain a foreign campaign label.")
  }
  foreign <- c(F3V4_CAMPAIGN, F3V5_CAMPAIGN, F3V6_CAMPAIGN, F3V7_CAMPAIGN)
  if (any(frame$campaign %in% foreign)) {
    PiStop("v8 merge contains v4, v5, v6, or v7 campaign rows.")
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
  diagnostics <- F3v8DiagnosticsTable(frame, cells)
  fallbacks <- F3v8FallbackRejections(frame)
  fail_n <- diagnostics$estimator_failures + diagnostics$saddle_failures
  if (any(fail_n > 0L) && !isTRUE(paths$smoke)) {
    PiStop("Nonfinite estimator or saddlepoint failures must be reviewed before plotting.")
  }
  calibration <- F3v8AnnotateSummary(calibration, cells)
  paired <- F3v8AnnotateSummary(paired, cells)
  diagnostics <- F3v8AnnotateSummary(diagnostics, cells)
  exact <- F3v8AnnotateSummary(exact, cells)
  plotdata <- list(
    calibration = calibration,
    paired = paired,
    diagnostics = diagnostics,
    designs = cells,
    exact = exact,
    fallbacks = fallbacks,
    meta = list(
      campaign = F3V8_CAMPAIGN,
      schema_version = F3V8_SCHEMA_VERSION,
      design_version = F3V8_DESIGN_VERSION,
      master_seed = F3V8_MASTER_SEED,
      target_reps = as.integer(args$target_reps),
      selection = F3v8SelectionMeta(),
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
  WriteCsv(cells, "figure3v8_designs.csv")
  WriteCsv(exact, "figure3v8_exact_reference.csv")
  WriteCsv(calibration, "figure3v8_calibration.csv")
  WriteCsv(paired, "figure3v8_paired_differences.csv")
  WriteCsv(diagnostics, "figure3v8_diagnostics.csv")
  PiReplaceText(file.path(paths$tables, "figure3v8_batches.md"), function(path) {
    lines <- c(
      "# Figure 6 simulation batches",
      "",
      sprintf("Rows: %d", nrow(frame)),
      sprintf("Shards: %d", args$shard_count),
      sprintf("Target reps per selected cell: %d", args$target_reps),
      sprintf("Selection checksum: %s", selection$sha256),
      ""
    )
    writeLines(lines, path)
  })
  rds_path <- file.path(paths$tables, "figure3v8_plotdata.rds")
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
      campaign = F3V8_CAMPAIGN,
      schema_version = F3V8_SCHEMA_VERSION,
      design_version = F3V8_DESIGN_VERSION,
      master_seed = F3V8_MASTER_SEED,
      rows = nrow(frame),
      target_reps = as.integer(args$target_reps),
      cells = as.list(table(frame$design_id)),
      selection = F3v8SelectionMeta(),
      merged_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke),
      fallback_rejections_any_alpha = as.integer(sum(diagnostics$fallback_rejections_any_alpha))
    ),
    paths$completion,
    pretty = TRUE
  )
  message("Merged ", nrow(frame), " rows.")
  return(invisible(NULL))
}

#' Design ID shown in the manuscript figure.
#'
#' @return Character scalar.
F3v8FigureDesignId <- function() {
  return("f3_sp_beta_b_030_n005k")
}

#' Restrict calibration rows to the reference setting for the final figure.
#'
#' @param calibration Calibration table.
#' @return Data frame.
F3v8PlotFrame <- function(calibration) {
  design_id <- F3v8FigureDesignId()
  panel <- calibration[calibration$design_id == design_id, , drop = FALSE]
  if (nrow(panel) < 1L) {
    PiStop("Reference-setting calibration rows are missing.")
  }
  panel$method <- factor(panel$method, levels = F3V4_METHOD_LEVELS)
  panel$pt_size <- ifelse(panel$alpha %in% c(0.005, 0.01), 2.2, 1.5)
  return(panel)
}

#' Panel A: log-log rejection probability versus nominal level.
#'
#' @param calibration Calibration table.
#' @return ggplot object.
F3v8PanelA <- function(calibration) {
  panel <- F3v8PlotFrame(calibration)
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
      linewidth = F3v8LineWidth(0.4)
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = rate_lcl, ymax = rate_ucl),
      width = 0.05,
      linewidth = F3v8LineWidth(0.4)
    ) +
    ggplot2::geom_line(linewidth = F3v8LineWidth(0.7)) +
    ggplot2::geom_point(ggplot2::aes(size = pt_size), show.legend = FALSE) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_log10(
      breaks = F3V8_ALPHAS,
      labels = format(F3V8_ALPHAS, scientific = FALSE, trim = TRUE)
    ) +
    ggplot2::scale_y_log10() +
    F3v4MethodScales(labels = F3V8_METHOD_LABELS) +
    ggplot2::coord_cartesian(xlim = c(0.001, 0.10), ylim = c(0.0004, 0.12)) +
    ggplot2::labs(
      x = "Nominal significance level",
      y = "Empirical rejection probability"
    ) +
    F3v4Theme()
  return(plot)
}

#' Panel B: calibration ratio versus nominal significance level.
#'
#' @param calibration Calibration table.
#' @return ggplot object.
F3v8PanelB <- function(calibration) {
  panel <- F3v8PlotFrame(calibration)
  dodge <- ggplot2::position_dodge(width = 0.08)
  y_max_observed <- max(
    c(panel$ratio, panel$ratio_lcl, panel$ratio_ucl),
    na.rm = TRUE
  )
  y_upper <- max(1L, ceiling(y_max_observed + 0.05))
  plot <- ggplot2::ggplot(
    panel,
    ggplot2::aes(
      x = alpha,
      y = ratio,
      colour = method,
      shape = method,
      linetype = method,
      group = method
    )
  ) +
    ggplot2::annotate(
      "rect",
      xmin = 0.0008,
      xmax = 0.13,
      ymin = 0.9,
      ymax = 1.1,
      fill = "grey90"
    ) +
    ggplot2::geom_hline(yintercept = 1, colour = "black", linewidth = F3v8LineWidth(0.4)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = ratio_lcl, ymax = ratio_ucl),
      position = dodge,
      width = 0.06,
      linewidth = F3v8LineWidth(0.5)
    ) +
    ggplot2::geom_line(position = dodge, linewidth = F3v8LineWidth(0.7)) +
    ggplot2::geom_point(
      ggplot2::aes(size = pt_size),
      position = dodge,
      show.legend = FALSE
    ) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_log10(
      breaks = F3V8_ALPHAS,
      labels = format(F3V8_ALPHAS, scientific = FALSE, trim = TRUE)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, y_upper),
      breaks = seq.int(0L, y_upper, by = 1L),
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    F3v4MethodScales(labels = F3V8_METHOD_LABELS) +
    ggplot2::labs(
      x = "Nominal significance level",
      y = "Empirical rejection rate / nominal"
    ) +
    F3v4Theme()
  return(plot)
}

#' Caption for Figure 6.
#'
#' @param plotdata Plot-data list.
#' @return Character vector.
F3v8CaptionLines <- function(plotdata) {
  reps <- format(plotdata$meta$target_reps, big.mark = ",", scientific = FALSE)
  lines <- c(
    "# Figure 6. Asymmetric regular-null calibration",
    "",
    paste0(
      "The figure shows the setting beta_B = 0.30 with ",
      reps,
      " paired replicates."
    ),
    "",
    "Paired Pratt-Wald and plug-in saddlepoint p-values use",
    "the same Pratt estimate and influence-function construction. Independent",
    "draws A ~ N(0.5,1), B ~ N(0,1), and epsilon ~ N(0,1) generate",
    "Y = 0.3 B + epsilon at N = 5,000, so c0 = 0.15. The fitted model includes",
    "an intercept and the columns A, B, and AB. The population",
    "quadratic-plus-linear reference has q_N = 0.150 and eigenvalue-magnitude",
    "ratio 9.59.",
    "Panel A shows empirical rejection probability against the nominal",
    "significance level on common logarithmic axes. Panel B shows the",
    "rejection ratio (empirical rate divided by the nominal level) against",
    "the same axis, with a descriptive 0.9-1.1 band. Intervals are 95% Wilson",
    "score intervals. This figure illustrates a setting in which saddlepoint",
    "calibration improves; it does not claim that saddlepoint dominates Wald",
    "in every model.",
    ""
  )
  return(lines)
}

#' Draw Figure 6 from the saved plot data.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F3v8Plot <- function(paths) {
  rds_path <- file.path(paths$tables, "figure3v8_plotdata.rds")
  if (!file.exists(rds_path)) {
    PiStop("figure3v8_plotdata.rds is missing. Run --mode merge first.")
  }
  plotdata <- readRDS(rds_path)
  panel_a <- F3v8PanelA(plotdata$calibration)
  panel_b <- F3v8PanelB(plotdata$calibration)
  figure <- cowplot::plot_grid(
    panel_a,
    panel_b,
    ncol = 1,
    labels = c("A", "B"),
    label_size = 9
  )
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure5.pdf")
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    width = 7.2,
    height = 6.6,
    units = "in",
    device = grDevices::pdf
  )
  caption_path <- file.path(
    paths$figures,
    "figure3v8_beta_b_production_caption.md"
  )
  writeLines(F3v8CaptionLines(plotdata), caption_path)
  message("Wrote ", pdf_path)
  return(invisible(NULL))
}
