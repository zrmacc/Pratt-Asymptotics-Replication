# Purpose: Figure 2 IF merge, summaries, plot, and caption.

#' Deterministic analysis-block ID.
#'
#' @param replicate_id Replicate ID.
#' @return Integer in 1..200.
F2IfBlockId <- function(replicate_id) {
  return(as.integer(1L + ((as.integer(replicate_id) - 1L) %% F2IF_N_BLOCKS)))
}

#' Analysis-bootstrap seed that must not affect generation.
#'
#' @param n Sample size.
#' @return Integer seed.
F2IfAnalysisSeed <- function(n) {
  key <- paste0("2026092404000+", as.integer(n))
  hex <- digest::digest(key, algo = "xxhash32", serialize = FALSE)
  seed <- as.integer(strtoi(substr(hex, 1L, 7L), base = 16L) %% 2147483646L + 1L)
  return(seed)
}

#' Frozen inventory checksum of verified production batches.
#'
#' @param records Flattened batch records.
#' @return SHA-256 hex string.
F2IfInventoryChecksum <- function(records) {
  if (length(records) < 1L) {
    PiStop("Cannot checksum an empty inventory.")
  }
  order <- order(vapply(records, function(record) record$path, character(1)))
  pieces <- vapply(order, function(i) {
    record <- records[[i]]
    paste(record$path, record$manifest$sha256, sep = "|")
  }, character(1))
  digest::digest(paste(pieces, collapse = "\n"), algo = "sha256", serialize = FALSE)
}

#' Point diagnostics for one sample size.
#'
#' @param sub Replicate rows for one N.
#' @return Named list.
F2IfPointDiagnostics <- function(sub) {
  attempted <- nrow(sub)
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  n_valid <- nrow(valid)
  n <- as.integer(sub$n[[1L]])
  if (n_valid < 2L) {
    PiStop(paste0("Too few valid rows for n=", n))
  }
  kappa <- valid$kappa_ab
  l_n <- valid$l_n
  k_n <- valid$k_n
  i_n <- valid$i_n
  r_term <- valid$r_n
  r_ratio <- sqrt(mean((kappa - l_n)^2)) / sqrt(mean(kappa^2))
  v_ratio <- n * stats::var(kappa) / F2IF_VAR_PHI
  oracle_var <- n * stats::var(l_n) / F2IF_VAR_PHI
  fit <- stats::lm(k_n ~ i_n)
  probs <- seq(0.01, 0.99, by = 0.01)
  q_k <- stats::quantile(k_n, probs = probs, type = 8, names = FALSE)
  q_i <- stats::quantile(i_n, probs = probs, type = 8, names = FALSE)
  out <- list(
    n = n,
    attempted = attempted,
    valid = n_valid,
    failures = attempted - n_valid,
    rank_failures = sum(!as.logical(sub$full_rank)),
    finite_failures = sum(!as.logical(sub$finite_ok)),
    mean_k = mean(k_n),
    var_k = stats::var(k_n),
    mean_i = mean(i_n),
    var_i = stats::var(i_n),
    mean_r = mean(r_term),
    var_r = stats::var(r_term),
    r_n = r_ratio,
    v_n = v_ratio,
    oracle_var_ratio = oracle_var,
    paired_cor = stats::cor(kappa, l_n),
    reg_intercept = unname(stats::coef(fit)[[1L]]),
    reg_slope = unname(stats::coef(fit)[[2L]]),
    rmse_r = sqrt(mean(r_term^2)),
    max_quantile_gap = max(abs(q_k - q_i))
  )
  return(out)
}

#' Block-bootstrap percentile intervals for r_N and v_N.
#'
#' @param sub Replicate rows for one N.
#' @return List with interval endpoints.
F2IfBootstrapIntervals <- function(sub) {
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  n <- as.integer(sub$n[[1L]])
  valid$block <- F2IfBlockId(valid$replicate_id)
  blocks <- split(valid, valid$block)
  n_blocks <- length(blocks)
  if (n_blocks < 2L) {
    PiStop(paste0("Need at least two analysis blocks for n=", n))
  }
  if (nrow(valid) >= 1000L && n_blocks != F2IF_N_BLOCKS) {
    PiStop(paste0("Expected 200 analysis blocks for n=", n))
  }
  sums <- lapply(blocks, function(block) {
    list(
      m = nrow(block),
      sum_k = sum(block$kappa_ab),
      sum_k2 = sum(block$kappa_ab^2),
      sum_l = sum(block$l_n),
      sum_l2 = sum(block$l_n^2),
      sum_r2 = sum((block$kappa_ab - block$l_n)^2)
    )
  })
  captured <- PiCaptureRng()
  on.exit(PiRestoreRng(captured$kind, captured$seed), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(F2IfAnalysisSeed(n))
  r_boot <- numeric(F2IF_N_BOOT)
  v_boot <- numeric(F2IF_N_BOOT)
  for (b in seq_len(F2IF_N_BOOT)) {
    draw <- sums[sample.int(n_blocks, n_blocks, replace = TRUE)]
    m <- sum(vapply(draw, function(item) item$m, numeric(1)))
    sum_k2 <- sum(vapply(draw, function(item) item$sum_k2, numeric(1)))
    sum_k <- sum(vapply(draw, function(item) item$sum_k, numeric(1)))
    sum_r2 <- sum(vapply(draw, function(item) item$sum_r2, numeric(1)))
    r_boot[[b]] <- sqrt(sum_r2 / m) / sqrt(sum_k2 / m)
    var_k <- (sum_k2 - (sum_k^2) / m) / (m - 1)
    v_boot[[b]] <- n * var_k / F2IF_VAR_PHI
  }
  out <- list(
    r_lcl = unname(stats::quantile(r_boot, 0.025, names = FALSE, type = 8)),
    r_ucl = unname(stats::quantile(r_boot, 0.975, names = FALSE, type = 8)),
    v_lcl = unname(stats::quantile(v_boot, 0.025, names = FALSE, type = 8)),
    v_ucl = unname(stats::quantile(v_boot, 0.975, names = FALSE, type = 8))
  )
  return(out)
}

#' Type-8 quantile grid for K_N and I_N.
#'
#' @param sub Replicate rows for one N.
#' @return Data frame.
F2IfQuantileRows <- function(sub) {
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  probs <- seq(0.001, 0.999, length.out = 1001L)
  q_k <- stats::quantile(valid$k_n, probs = probs, type = 8, names = FALSE)
  q_i <- stats::quantile(valid$i_n, probs = probs, type = 8, names = FALSE)
  out <- data.frame(
    n = as.integer(sub$n[[1L]]),
    probability = probs,
    q_k = q_k,
    q_i = q_i,
    q_diff = q_k - q_i,
    stringsAsFactors = FALSE
  )
  return(out)
}

#' Merge shards, write the frozen dataset, and derive tables.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F2IfMerge <- function(args, paths) {
  cells <- F2IfCells()
  if (file.exists(paths$completion) && file.exists(paths$inventory) && dir.exists(paths$merged)) {
    existing <- PiReadJson(paths$completion)
    current_records <- F2IfCollectRecords(args, paths)
    current_hash <- F2IfInventoryChecksum(current_records)
    if (identical(as.character(existing$inventory_checksum), current_hash)) {
      message("Existing merge matches the current inventory. Returning it unchanged.")
      return(invisible(NULL))
    }
    PiStop("An existing merge has a different inventory checksum. Create a new version rather than overwriting it.")
  }
  records <- F2IfCollectRecords(args, paths)
  frames <- lapply(records, function(record) {
    arrow::read_parquet(record$path)
  })
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  F2IfAssertMergedFrame(frame, args, paths)
  inventory_checksum <- F2IfInventoryChecksum(records)
  staging <- paste0(paths$merged, ".staging")
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  for (n in F2IF_N_GRID) {
    sub <- frame[frame$n == n, , drop = FALSE]
    arrow::write_parquet(sub, file.path(staging, sprintf("n_%04d.parquet", n)))
  }
  summary <- F2IfSummaryTable(frame)
  quantiles <- F2IfQuantileTable(frame)
  plotdata <- F2IfBuildPlotdata(summary, quantiles, inventory_checksum, paths)
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  WriteCsv <- function(data, name) {
    PiReplaceText(file.path(paths$tables, name), function(path) {
      utils::write.csv(data, path, row.names = FALSE)
    })
    return(invisible(NULL))
  }
  WriteCsv(summary, "figure2_if_summary.csv")
  WriteCsv(quantiles, "figure2_if_quantiles.csv")
  PiReplaceText(file.path(paths$tables, "figure2_if_batches.md"), function(path) {
    lines <- c(
      "# Figure 2 IF linearization batches",
      "",
      sprintf("Rows: %d", nrow(frame)),
      sprintf("Shards: %d", args$shard_count),
      sprintf("Target reps per sample size: %d", args$target_reps),
      sprintf("Inventory checksum: %s", inventory_checksum),
      ""
    )
    writeLines(lines, path)
  })
  rds_path <- file.path(paths$tables, "figure2_if_plotdata.rds")
  tmp <- paste0(rds_path, ".tmp")
  saveRDS(plotdata, tmp)
  if (file.exists(rds_path)) {
    file.remove(rds_path)
  }
  file.rename(tmp, rds_path)
  dir.create(dirname(paths$merged), recursive = TRUE, showWarnings = FALSE)
  if (dir.exists(paths$merged)) {
    unlink(paths$merged, recursive = TRUE)
  }
  if (!file.rename(staging, paths$merged)) {
    PiStop("Could not promote the merged replicate directory.")
  }
  inventory <- lapply(records, function(record) {
    list(
      path = record$path,
      sha256 = record$manifest$sha256,
      design_id = record$design_id,
      n = record$n,
      shard_id = record$shard_id,
      batch_id = record$batch_id,
      row_count = length(record$replicate_ids)
    )
  })
  PiWriteJsonAtomic(
    list(
      campaign = F2IF_CAMPAIGN,
      schema_version = F2IF_SCHEMA_VERSION,
      design_version = F2IF_DESIGN_VERSION,
      analysis_version = F2IF_ANALYSIS_VERSION,
      inventory_checksum = inventory_checksum,
      batches = inventory
    ),
    paths$inventory,
    pretty = TRUE
  )
  PiWriteJsonAtomic(
    list(
      campaign = F2IF_CAMPAIGN,
      schema_version = F2IF_SCHEMA_VERSION,
      design_version = F2IF_DESIGN_VERSION,
      analysis_version = F2IF_ANALYSIS_VERSION,
      master_seed = F2IF_MASTER_SEED,
      rows = nrow(frame),
      target_reps = as.integer(args$target_reps),
      cells = as.list(table(frame$n)),
      inventory_checksum = inventory_checksum,
      source_checksums = F2IfSourceChecksums(
        file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
      ),
      merged_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke)
    ),
    paths$completion,
    pretty = TRUE
  )
  if (!isTRUE(paths$smoke)) {
    F2IfAppendProgress(
      paths,
      "Figure 2 IF merge complete",
      c(
        sprintf("- Merged %d rows.", nrow(frame)),
        sprintf("- Inventory checksum: %s.", inventory_checksum)
      )
    )
  }
  message("Merged ", nrow(frame), " rows.")
  return(invisible(NULL))
}

#' Collect and verify all shard records.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return List of batch records.
F2IfCollectRecords <- function(args, paths) {
  records <- list()
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    shard_records <- PiScanShard(
      shard_dir,
      read_ids = TRUE,
      schema_version = F2IF_SCHEMA_VERSION,
      design_version = F2IF_DESIGN_VERSION
    )
    if (length(shard_records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified batches."))
    }
    for (record in shard_records) {
      if (!identical(as.integer(record$master_seed), F2IF_MASTER_SEED)) {
        PiStop(paste0("Wrong master seed in shard ", shard_id))
      }
      if (!identical(as.character(record$run_label), if (paths$smoke) "smoke" else "production")) {
        PiStop(paste0("Unexpected run label in shard ", shard_id))
      }
      records[[length(records) + 1L]] <- record
    }
  }
  return(records)
}

#' Assert the merged frame matches the campaign contract.
#'
#' @param frame Combined data frame.
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F2IfAssertMergedFrame <- function(frame, args, paths) {
  if (any(frame$campaign != F2IF_CAMPAIGN)) {
    PiStop("Merged data contain a foreign campaign label.")
  }
  if (any(frame$schema_version != F2IF_SCHEMA_VERSION)) {
    PiStop("Merged data contain a foreign schema version.")
  }
  if (!isTRUE(paths$smoke) && any(frame$run_label == "smoke")) {
    PiStop("Production merge contains smoke rows.")
  }
  cells <- F2IfCells()
  for (i in seq_len(nrow(cells))) {
    sub <- frame[frame$n == cells$n[[i]], , drop = FALSE]
    ids <- as.integer(sub$replicate_id)
    if (length(unique(ids)) != args$target_reps) {
      PiStop(paste0(
        "n=",
        cells$n[[i]],
        " has ",
        length(unique(ids)),
        " unique IDs; expected ",
        args$target_reps
      ))
    }
    if (anyDuplicated(ids) > 0L || !setequal(ids, seq_len(args$target_reps))) {
      PiStop(paste0("Replicate IDs for n=", cells$n[[i]], " have gaps or duplicates."))
    }
  }
  return(invisible(NULL))
}

#' Build the per-N summary table.
#'
#' @param frame Merged data frame.
#' @return Data frame.
F2IfSummaryTable <- function(frame) {
  rows <- lapply(F2IF_N_GRID, function(n) {
    sub <- frame[frame$n == n, , drop = FALSE]
    point <- F2IfPointDiagnostics(sub)
    boot <- F2IfBootstrapIntervals(sub)
    out <- data.frame(
      n = point$n,
      attempted = point$attempted,
      valid = point$valid,
      failures = point$failures,
      rank_failures = point$rank_failures,
      finite_failures = point$finite_failures,
      mean_k = point$mean_k,
      var_k = point$var_k,
      mean_i = point$mean_i,
      var_i = point$var_i,
      mean_r = point$mean_r,
      var_r = point$var_r,
      r_n = point$r_n,
      r_n_lcl = boot$r_lcl,
      r_n_ucl = boot$r_ucl,
      v_n = point$v_n,
      v_n_lcl = boot$v_lcl,
      v_n_ucl = boot$v_ucl,
      oracle_var_ratio = point$oracle_var_ratio,
      paired_cor = point$paired_cor,
      reg_intercept = point$reg_intercept,
      reg_slope = point$reg_slope,
      rmse_r = point$rmse_r,
      max_quantile_gap = point$max_quantile_gap,
      stringsAsFactors = FALSE
    )
    return(out)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Build the quantile table.
#'
#' @param frame Merged data frame.
#' @return Data frame.
F2IfQuantileTable <- function(frame) {
  rows <- lapply(F2IF_N_GRID, function(n) {
    return(F2IfQuantileRows(frame[frame$n == n, , drop = FALSE]))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Assemble the frozen plot-data list.
#'
#' @param summary Summary table.
#' @param quantiles Quantile table.
#' @param inventory_checksum Inventory hash.
#' @param paths Path list.
#' @return Named list.
F2IfBuildPlotdata <- function(summary, quantiles, inventory_checksum, paths) {
  out <- list(
    quantiles = quantiles,
    remainder = data.frame(
      n = summary$n,
      r_n = summary$r_n,
      lcl = summary$r_n_lcl,
      ucl = summary$r_n_ucl,
      target = 0,
      stringsAsFactors = FALSE
    ),
    variance = data.frame(
      n = summary$n,
      v_n = summary$v_n,
      lcl = summary$v_n_lcl,
      ucl = summary$v_n_ucl,
      target = 1,
      stringsAsFactors = FALSE
    ),
    summary = summary,
    meta = list(
      campaign = F2IF_CAMPAIGN,
      schema_version = F2IF_SCHEMA_VERSION,
      design_version = F2IF_DESIGN_VERSION,
      analysis_version = F2IF_ANALYSIS_VERSION,
      master_seed = F2IF_MASTER_SEED,
      c0 = F2IF_C0,
      s_y2 = F2IF_S_Y2,
      var_phi = F2IF_VAR_PHI,
      n_grid = F2IF_N_GRID,
      inventory_checksum = inventory_checksum,
      source_checksums = F2IfSourceChecksums(
        file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
      ),
      created_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke)
    )
  )
  return(out)
}

#' Journal theme for the three-panel figure.
#'
#' @return ggplot2 theme.
F2IfTheme <- function() {
  theme <- ggplot2::theme_classic(base_family = "sans", base_size = 8) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
      axis.text = ggplot2::element_text(size = 7),
      axis.title = ggplot2::element_text(size = 8),
      strip.text = ggplot2::element_text(size = 7),
      strip.background = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_blank(),
      legend.position = "none"
    )
  return(theme)
}

#' Panel A: quantile agreement of K_N and I_N.
#'
#' @param quantiles Quantile table.
#' @return ggplot object.
F2IfPanelA <- function(quantiles) {
  panel <- quantiles
  panel$facet <- factor(
    paste0("N = ", format(panel$n, big.mark = ",", scientific = FALSE)),
    levels = paste0("N = ", format(F2IF_N_GRID, big.mark = ",", scientific = FALSE))
  )
  lim <- max(abs(c(panel$q_k, panel$q_i))) * 1.05
  plot <- ggplot2::ggplot(
    panel,
    ggplot2::aes(x = q_i, y = q_k)
  ) +
    ggplot2::geom_abline(
      intercept = 0,
      slope = 1,
      colour = "black",
      linetype = "dashed",
      linewidth = PiPt(0.35)
    ) +
    ggplot2::geom_line(colour = F2IF_COLOR, linewidth = PiPt(0.65)) +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    ggplot2::labs(
      x = "Empirical quantile of influence-function approximation",
      y = "Empirical quantile of Pratt estimator"
    ) +
    F2IfTheme()
  return(plot)
}

#' Panel B: relative linearization remainder.
#'
#' @param remainder Remainder table.
#' @return ggplot object.
F2IfPanelB <- function(remainder) {
  ymax <- max(remainder$ucl, remainder$r_n, 0.002)
  plot <- ggplot2::ggplot(
    remainder,
    ggplot2::aes(x = n, y = r_n)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "black", linewidth = PiPt(0.35)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lcl, ymax = ucl),
      width = 0.08,
      colour = "black",
      linewidth = PiPt(0.4)
    ) +
    ggplot2::geom_line(colour = F2IF_COLOR, linewidth = PiPt(0.65)) +
    ggplot2::geom_point(colour = F2IF_COLOR, size = 1.4) +
    ggplot2::scale_x_log10(
      breaks = F2IF_N_GRID,
      labels = format(F2IF_N_GRID, scientific = FALSE, trim = TRUE)
    ) +
    ggplot2::coord_cartesian(ylim = c(-0.002, ymax * 1.08)) +
    ggplot2::labs(
      x = "Sample size",
      y = "Relative linearization remainder"
    ) +
    F2IfTheme()
  return(plot)
}

#' Panel C: variance agreement.
#'
#' @param variance Variance table.
#' @return ggplot object.
F2IfPanelC <- function(variance) {
  ymin <- min(variance$lcl, variance$v_n, 1)
  ymax <- max(variance$ucl, variance$v_n, 1)
  pad <- 0.08 * (ymax - ymin)
  plot <- ggplot2::ggplot(
    variance,
    ggplot2::aes(x = n, y = v_n)
  ) +
    ggplot2::geom_hline(yintercept = 1, colour = "black", linewidth = PiPt(0.35)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lcl, ymax = ucl),
      width = 0.08,
      colour = "black",
      linewidth = PiPt(0.4)
    ) +
    ggplot2::geom_line(colour = F2IF_COLOR, linewidth = PiPt(0.65)) +
    ggplot2::geom_point(colour = F2IF_COLOR, size = 1.4) +
    ggplot2::scale_x_log10(
      breaks = F2IF_N_GRID,
      labels = format(F2IF_N_GRID, scientific = FALSE, trim = TRUE)
    ) +
    ggplot2::coord_cartesian(ylim = c(ymin - pad, ymax + pad)) +
    ggplot2::labs(
      x = "Sample size",
      y = "Variance ratio versus 4/9"
    ) +
    F2IfTheme()
  return(plot)
}

#' Caption for the linearization plots.
#'
#' @param plotdata Plot-data list.
#' @return Character vector.
F2IfCaptionLines <- function(plotdata) {
  summary <- plotdata$summary
  reps <- format(summary$valid[[1L]], big.mark = ",", scientific = FALSE)
  lines <- c(
    "# Figure 2 influence-function linearization",
    "",
    "Independent draws A ~ N(1,1), B ~ N(1,1), and epsilon ~ N(0,1) generate",
    "Y = 0.5 A + 0.5 B + epsilon. The fitted model includes an intercept and",
    "the columns A, B, and AB, so (beta_A, beta_B, beta_AB) = (0.5, 0.5, 0)",
    "and c0 = Cov(Y, AB) = 1. Each sample size N in {100, 500, 2000, 5000}",
    paste0("uses ", reps, " paired replicates."),
    "",
    "For the same dataset the figure compares the empirical Pratt estimator",
    "kappa_AB with the oracle population influence-function average",
    "L_N = (2/(3N)) sum (A_i-1)(B_i-1) epsilon_i, which uses generated",
    "residuals and population moments rather than plug-in estimates.",
    "Panel A plots empirical quantiles of sqrt(N) kappa_AB against those of",
    "sqrt(N) L_N. Panel B shows the relative remainder r_N, and Panel C shows",
    "the variance ratio v_N = N Var(kappa_AB) / (4/9). Interval bars in",
    "Panels B and C are 95% block-bootstrap Monte Carlo intervals from 200",
    "deterministic replicate blocks. The influence-function approximation",
    "captures the estimator increasingly well as N grows.",
    ""
  )
  return(lines)
}

#' Draw the figure from frozen plot data only.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F2IfPlot <- function(paths) {
  rds_path <- file.path(paths$tables, "figure2_if_plotdata.rds")
  if (!file.exists(rds_path)) {
    PiStop("figure2_if_plotdata.rds is missing. Run --mode merge first.")
  }
  if (file.exists(paths$completion)) {
    completion <- PiReadJson(paths$completion)
    plotdata <- readRDS(rds_path)
    if (!identical(
      as.character(plotdata$meta$inventory_checksum),
      as.character(completion$inventory_checksum)
    )) {
      PiStop("Plot-data inventory checksum disagrees with the frozen merge.")
    }
  } else {
    plotdata <- readRDS(rds_path)
  }
  panel_a <- F2IfPanelA(plotdata$quantiles)
  panel_b <- F2IfPanelB(plotdata$remainder)
  panel_c <- F2IfPanelC(plotdata$variance)
  assembler <- PiPlotAssembler()
  if (identical(assembler, "patchwork")) {
    figure <- panel_a / (panel_b | panel_c) +
      patchwork::plot_annotation(tag_levels = "A") &
      ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 9))
  } else {
    bottom <- cowplot::plot_grid(
      panel_b,
      panel_c,
      ncol = 2,
      labels = c("B", "C"),
      label_size = 9,
      label_fontface = "bold"
    )
    figure <- cowplot::plot_grid(
      panel_a,
      bottom,
      ncol = 1,
      labels = c("A", ""),
      label_size = 9,
      label_fontface = "bold",
      rel_heights = c(1.15, 1)
    )
  }
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure2_if_linearization.pdf")
  device_name <- "pdf"
  device <- grDevices::pdf
  cairo_ok <- isTRUE(capabilities("cairo")) &&
    isTRUE(tryCatch(
      {
        tmp_pdf <- tempfile(fileext = ".pdf")
        grDevices::cairo_pdf(tmp_pdf, width = 1, height = 1)
        grDevices::dev.off()
        unlink(tmp_pdf)
        TRUE
      },
      error = function(err) {
        return(FALSE)
      },
      warning = function(wrn) {
        return(FALSE)
      }
    ))
  if (isTRUE(cairo_ok)) {
    device <- grDevices::cairo_pdf
    device_name <- "cairo_pdf"
  }
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    width = 183 / 25.4,
    height = 145 / 25.4,
    units = "in",
    device = device
  )
  caption_path <- file.path(paths$figures, "figure2_if_linearization_caption.md")
  writeLines(F2IfCaptionLines(plotdata), caption_path)
  if (!isTRUE(paths$smoke)) {
    F2IfAppendProgress(
      paths,
      "Figure 2 IF plot written",
      c(
        paste0("- PDF: ", pdf_path),
        paste0("- Device: ", device_name),
        paste0("- Inventory checksum: ", plotdata$meta$inventory_checksum)
      )
    )
  }
  message("Wrote ", pdf_path)
  return(invisible(NULL))
}
