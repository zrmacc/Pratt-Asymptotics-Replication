# Purpose: Figure 2 IF jackknife merge, summaries, plot, and caption.

#' Inventory checksum of verified dataset files.
#'
#' @param records Flattened batch records.
#' @return SHA-256 hex string.
F2JkInventoryChecksum <- function(records) {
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

#' Collect and verify all shard records.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return List of batch records.
F2JkCollectRecords <- function(args, paths) {
  cells <- F2JkCells(args$target_pairs)
  records <- list()
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    shard_records <- PiScanShard(
      shard_dir,
      read_ids = TRUE,
      schema_version = F2JK_SCHEMA_VERSION,
      design_version = F2JK_DESIGN_VERSION
    )
    if (length(shard_records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified datasets."))
    }
    for (record in shard_records) {
      if (!identical(as.integer(record$master_seed), F2JK_MASTER_SEED)) {
        PiStop(paste0("Wrong master seed in shard ", shard_id))
      }
      expected_label <- if (paths$smoke) "smoke" else "production"
      if (!identical(as.character(record$run_label), expected_label)) {
        PiStop(paste0("Unexpected run label in shard ", shard_id))
      }
      owned <- F2JkOwnedDatasetIds(
        cells$n_datasets[cells$n == record$n][[1L]],
        shard_id,
        args$shard_count
      )
      if (!record$batch_id %in% owned) {
        PiStop(paste0("Dataset ", record$batch_id, " assigned to the wrong shard."))
      }
      if (!identical(as.integer(record$manifest$expected_rows), as.integer(record$n))) {
        PiStop(paste0("Unexpected row count for dataset ", record$batch_id))
      }
      records[[length(records) + 1L]] <- record
    }
  }
  for (i in seq_len(nrow(cells))) {
    ids <- F2JkCompletedDatasetIds(records, cells$design_id[[i]], cells$n[[i]])
    expect <- seq_len(cells$n_datasets[[i]])
    if (!identical(sort(ids), expect)) {
      PiStop(paste0("Missing or duplicate datasets for ", cells$design_id[[i]]))
    }
  }
  return(records)
}

#' Pooled jackknife diagnostics for one sample size.
#'
#' @param sub Observation rows.
#' @return Named list.
F2JkPooledMetrics <- function(sub) {
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  an <- valid$phi_an_c
  jk <- valid$phi_jk_c
  fit <- stats::lm(jk ~ an)
  d_n <- sqrt(sum((jk - an)^2)) / sqrt(sum(an^2))
  out <- list(
    n = as.integer(sub$n[[1L]]),
    n_datasets = length(unique(sub$dataset_id)),
    n_obs = nrow(sub),
    n_valid = nrow(valid),
    failures = nrow(sub) - nrow(valid),
    intercept = unname(stats::coef(fit)[[1L]]),
    slope = unname(stats::coef(fit)[[2L]]),
    pearson = stats::cor(an, jk),
    spearman = stats::cor(an, jk, method = "spearman"),
    d_n = d_n,
    var_ratio = stats::var(jk) / stats::var(an),
    q99_abs = unname(stats::quantile(abs(jk - an), 0.99, names = FALSE, type = 8)),
    max_abs = max(abs(jk - an))
  )
  return(out)
}

#' Dataset-bootstrap intervals for pooled slope, correlation, and d_N.
#'
#' @param sub Observation rows for one N.
#' @return List of interval endpoints.
F2JkDatasetBootstrap <- function(sub) {
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  n <- as.integer(sub$n[[1L]])
  pieces <- split(valid, valid$dataset_id)
  n_ds <- length(pieces)
  if (n_ds < 2L) {
    PiStop(paste0("Need at least two datasets for n=", n))
  }
  sums <- lapply(pieces, function(block) {
    list(
      m = nrow(block),
      sum_an = sum(block$phi_an_c),
      sum_jk = sum(block$phi_jk_c),
      sum_an2 = sum(block$phi_an_c^2),
      sum_jk2 = sum(block$phi_jk_c^2),
      sum_an_jk = sum(block$phi_an_c * block$phi_jk_c),
      sum_diff2 = sum((block$phi_jk_c - block$phi_an_c)^2)
    )
  })
  captured <- PiCaptureRng()
  on.exit(PiRestoreRng(captured$kind, captured$seed), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(F2JkAnalysisSeed(n))
  slope <- numeric(F2JK_N_BOOT)
  pearson <- numeric(F2JK_N_BOOT)
  d_n <- numeric(F2JK_N_BOOT)
  for (b in seq_len(F2JK_N_BOOT)) {
    draw <- sums[sample.int(n_ds, n_ds, replace = TRUE)]
    m <- sum(vapply(draw, function(item) item$m, numeric(1)))
    sum_an <- sum(vapply(draw, function(item) item$sum_an, numeric(1)))
    sum_jk <- sum(vapply(draw, function(item) item$sum_jk, numeric(1)))
    sum_an2 <- sum(vapply(draw, function(item) item$sum_an2, numeric(1)))
    sum_jk2 <- sum(vapply(draw, function(item) item$sum_jk2, numeric(1)))
    sum_an_jk <- sum(vapply(draw, function(item) item$sum_an_jk, numeric(1)))
    sum_diff2 <- sum(vapply(draw, function(item) item$sum_diff2, numeric(1)))
    cov_aj <- (sum_an_jk - sum_an * sum_jk / m) / (m - 1)
    var_an <- (sum_an2 - sum_an^2 / m) / (m - 1)
    var_jk <- (sum_jk2 - sum_jk^2 / m) / (m - 1)
    slope[[b]] <- cov_aj / var_an
    pearson[[b]] <- cov_aj / sqrt(var_an * var_jk)
    d_n[[b]] <- sqrt(sum_diff2 / sum_an2)
  }
  qfun <- function(x) {
    return(unname(stats::quantile(x, c(0.025, 0.975), names = FALSE, type = 8)))
  }
  qs <- qfun(slope)
  qp <- qfun(pearson)
  qd <- qfun(d_n)
  out <- list(
    slope_lcl = qs[[1L]],
    slope_ucl = qs[[2L]],
    pearson_lcl = qp[[1L]],
    pearson_ucl = qp[[2L]],
    d_lcl = qd[[1L]],
    d_ucl = qd[[2L]]
  )
  return(out)
}

#' Equal-width binned means of jackknife given analytic influence.
#'
#' @param sub Observation rows.
#' @param lim Common symmetric plotting limit.
#' @param n_bins Number of equal-width buckets on [-lim, lim].
#' @param min_count Minimum observations required to plot a bin.
#' @return Data frame with one row per retained bin.
F2JkBinnedMeans <- function(
    sub,
    lim,
    n_bins = F2JK_MEAN_BINS,
    min_count = 25L
) {
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  x <- valid$phi_an_c
  y <- valid$phi_jk_c
  keep <- is.finite(x) & is.finite(y) & x >= -lim & x <= lim
  x <- x[keep]
  y <- y[keep]
  breaks <- seq(-lim, lim, length.out = as.integer(n_bins) + 1L)
  grp <- cut(x, breaks = breaks, include.lowest = TRUE)
  split_x <- split(x, grp)
  split_y <- split(y, grp)
  rows <- lapply(names(split_x), function(level) {
    xx <- split_x[[level]]
    yy <- split_y[[level]]
    m <- length(xx)
    if (m < min_count) {
      return(NULL)
    }
    se <- if (m > 1L) stats::sd(yy) / sqrt(m) else 0
    out <- data.frame(
      n = as.integer(sub$n[[1L]]),
      bin = level,
      count = as.integer(m),
      mean_an = mean(xx),
      mean_jk = mean(yy),
      se_jk = se,
      lcl = mean(yy) - 2 * se,
      ucl = mean(yy) + 2 * se,
      stringsAsFactors = FALSE
    )
    return(out)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Two-dimensional count grid for Panel B.
#'
#' @param sub Observation rows.
#' @param lim Common symmetric limit.
#' @return Data frame.
F2JkCountGrid <- function(sub, lim) {
  valid <- sub[as.logical(sub$finite_ok) & as.logical(sub$full_rank), , drop = FALSE]
  breaks <- seq(-lim, lim, length.out = F2JK_GRID_BINS + 1L)
  x <- pmin(pmax(valid$phi_an_c, -lim + 1e-12), lim - 1e-12)
  y <- pmin(pmax(valid$phi_jk_c, -lim + 1e-12), lim - 1e-12)
  tab <- table(
    cut(x, breaks = breaks, include.lowest = TRUE),
    cut(y, breaks = breaks, include.lowest = TRUE)
  )
  mids <- (breaks[-length(breaks)] + breaks[-1L]) / 2
  grid <- expand.grid(x = mids, y = mids, KEEP.OUT.ATTRS = FALSE)
  grid$count <- as.integer(as.vector(tab))
  grid$n <- as.integer(sub$n[[1L]])
  grid$log1p <- log1p(grid$count)
  n_out <- sum(valid$phi_an_c < -lim | valid$phi_an_c > lim |
    valid$phi_jk_c < -lim | valid$phi_jk_c > lim)
  attr(grid, "n_outside") <- as.integer(n_out)
  return(grid)
}

#' Type-8 quantiles for the scaled linearization remainder.
#'
#' @param r_n Remainder vector.
#' @param n Sample size.
#' @return One-row data frame.
F2JkRemainderBox <- function(r_n, n) {
  probs <- c(0.025, 0.25, 0.50, 0.75, 0.975)
  qs <- stats::quantile(r_n, probs = probs, type = 8, names = FALSE)
  out <- data.frame(
    n = as.integer(n),
    q025 = qs[[1L]],
    q25 = qs[[2L]],
    q50 = qs[[3L]],
    q75 = qs[[4L]],
    q975 = qs[[5L]],
    mean = mean(r_n),
    sd = stats::sd(r_n),
    n_rows = length(r_n),
    stringsAsFactors = FALSE
  )
  return(out)
}

#' Merge shards, write summaries, and assemble plot data.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F2JkMerge <- function(args, paths) {
  dir.create(paths$merged, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(paths$completion) && file.exists(paths$inventory) && file.exists(paths$plotdata_v2)) {
    existing <- PiReadJson(paths$completion)
    current_records <- F2JkCollectRecords(args, paths)
    current_hash <- F2JkInventoryChecksum(current_records)
    if (identical(as.character(existing$inventory_checksum), current_hash)) {
      message("Existing merge matches the current inventory. Returning it unchanged.")
      return(invisible(NULL))
    }
    PiStop("An existing merge has a different inventory checksum. Create a new version rather than overwriting it.")
  }
  records <- F2JkCollectRecords(args, paths)
  frames <- lapply(records, function(record) {
    arrow::read_parquet(record$path)
  })
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  inventory_checksum <- F2JkInventoryChecksum(records)
  summary_rows <- lapply(F2JK_N_GRID, function(n) {
    sub <- frame[frame$n == n, , drop = FALSE]
    point <- F2JkPooledMetrics(sub)
    if (point$n_datasets >= 2L) {
      boot <- F2JkDatasetBootstrap(sub)
    } else {
      boot <- list(
        slope_lcl = NA_real_,
        slope_ucl = NA_real_,
        pearson_lcl = NA_real_,
        pearson_ucl = NA_real_,
        d_lcl = NA_real_,
        d_ucl = NA_real_
      )
    }
    out <- data.frame(
      n = point$n,
      n_datasets = point$n_datasets,
      n_obs = point$n_obs,
      n_valid = point$n_valid,
      failures = point$failures,
      intercept = point$intercept,
      slope = point$slope,
      slope_lcl = boot$slope_lcl,
      slope_ucl = boot$slope_ucl,
      pearson = point$pearson,
      pearson_lcl = boot$pearson_lcl,
      pearson_ucl = boot$pearson_ucl,
      spearman = point$spearman,
      d_n = point$d_n,
      d_lcl = boot$d_lcl,
      d_ucl = boot$d_ucl,
      var_ratio = point$var_ratio,
      q99_abs = point$q99_abs,
      max_abs = point$max_abs,
      stringsAsFactors = FALSE
    )
    return(out)
  })
  summary <- do.call(rbind, summary_rows)
  rownames(summary) <- NULL
  metric_files <- vapply(records, function(record) {
    sub("\\.parquet$", ".summary.json", record$path)
  }, character(1))
  metric_rows <- lapply(metric_files, function(path) {
    if (!file.exists(path)) {
      PiStop(paste0("Missing dataset summary: ", path))
    }
    rec <- PiReadJson(path)
    out <- as.data.frame(rec, stringsAsFactors = FALSE)
    return(out)
  })
  dataset_metrics <- do.call(rbind, metric_rows)
  rownames(dataset_metrics) <- NULL
  frozen <- F2JkInspectFrozen(paths)
  if (!isTRUE(paths$smoke)) {
    if (!isTRUE(F2JkFrozenSummaryAgrees(frozen, paths))) {
      PiStop("Frozen remainders no longer agree with the original summary.")
    }
  }
  box_rows <- lapply(frozen, function(rec) {
    return(F2JkRemainderBox(rec$frame$r_n, rec$n))
  })
  boxplots <- do.call(rbind, box_rows)
  rownames(boxplots) <- NULL
  quantile_rows <- lapply(frozen, function(rec) {
    return(F2IfQuantileRows(rec$frame))
  })
  quantiles <- do.call(rbind, quantile_rows)
  rownames(quantiles) <- NULL
  if (!isTRUE(paths$smoke) && file.exists(paths$v1_plotdata)) {
    old_plot <- readRDS(paths$v1_plotdata)
    cmp <- merge(
      quantiles,
      old_plot$quantiles,
      by = c("n", "probability"),
      suffixes = c("", "_old")
    )
    if (nrow(cmp) != nrow(quantiles)) {
      PiStop("Panel A quantile grid does not match the original plot data.")
    }
    if (max(abs(cmp$q_k - cmp$q_k_old), abs(cmp$q_i - cmp$q_i_old)) > 1e-12) {
      PiStop("Panel A quantiles disagree with the approved original plot data.")
    }
  }
  supporting <- NULL
  if (file.exists(paths$v1_summary)) {
    supporting <- utils::read.csv(paths$v1_summary, stringsAsFactors = FALSE)
  }
  display <- frame[frame$n %in% c(100L, 5000L), , drop = FALSE]
  if (nrow(display) > 0L) {
    lim <- max(abs(stats::quantile(
      c(display$phi_an_c, display$phi_jk_c),
      probs = c(0.005, 0.995),
      names = FALSE,
      type = 8
    ))) * 1.05
    grids <- lapply(c(100L, 5000L), function(n) {
      sub <- display[display$n == n, , drop = FALSE]
      return(F2JkCountGrid(sub, lim))
    })
    density <- do.call(rbind, grids)
    rownames(density) <- NULL
    bins <- do.call(rbind, lapply(c(100L, 5000L), function(n) {
      sub <- display[display$n == n, , drop = FALSE]
      return(F2JkBinnedMeans(sub, lim, F2JK_MEAN_BINS, 25L))
    }))
    rownames(bins) <- NULL
    n_outside <- setNames(
      vapply(grids, function(g) as.integer(attr(g, "n_outside")), integer(1)),
      c("100", "5000")
    )
  } else {
    lim <- 1
    density <- data.frame()
    bins <- data.frame()
    n_outside <- c("100" = 0L, "5000" = 0L)
  }
  frozen_meta <- lapply(frozen, function(rec) {
    list(path = rec$path, rows = rec$rows, size = rec$size, sha256 = rec$sha256)
  })
  plotdata <- list(
    panel_a_quantiles = quantiles,
    panel_b_density = density,
    panel_b_bins = bins,
    panel_b_metrics = summary,
    panel_c_boxplots = boxplots,
    supporting_v1 = supporting,
    source_metadata = list(
      campaign = F2JK_CAMPAIGN,
      schema_version = F2JK_SCHEMA_VERSION,
      design_version = F2JK_DESIGN_VERSION,
      analysis_version = F2JK_ANALYSIS_VERSION,
      master_seed = F2JK_MASTER_SEED,
      inventory_checksum = inventory_checksum,
      source_checksums = F2JkSourceChecksums(
        file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
      ),
      frozen = frozen_meta,
      created_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke),
      axis_lim = lim,
      n_outside = as.list(n_outside),
      n_mean_bins = F2JK_MEAN_BINS,
      colors = list(
        main = F2JK_COLOR,
        light = F2JK_COLOR_LIGHT,
        dark = F2JK_COLOR_DARK,
        box = c("#C6DBEF", "#6BAED6", "#2171B5", "#08306B")
      )
    )
  )
  WriteCsv <- function(data, name) {
    PiReplaceText(file.path(paths$tables, name), function(path) {
      utils::write.csv(data, path, row.names = FALSE)
    })
    return(invisible(NULL))
  }
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  WriteCsv(summary, "figure2_if_jackknife_summary.csv")
  WriteCsv(dataset_metrics, "figure2_if_jackknife_dataset_metrics.csv")
  PiReplaceText(file.path(paths$tables, "figure2_if_jackknife_batches.md"), function(path) {
    lines <- c(
      "# Figure 2 IF jackknife batches",
      "",
      sprintf("Observation rows: %d", nrow(frame)),
      sprintf("Datasets: %d", length(records)),
      sprintf("Shards: %d", args$shard_count),
      sprintf("Inventory checksum: %s", inventory_checksum),
      ""
    )
    writeLines(lines, path)
  })
  rds_jk <- file.path(paths$tables, "figure2_if_jackknife_plotdata.rds")
  tmp_jk <- paste0(rds_jk, ".tmp")
  saveRDS(plotdata, tmp_jk)
  if (file.exists(rds_jk)) {
    file.remove(rds_jk)
  }
  file.rename(tmp_jk, rds_jk)
  tmp_v2 <- paste0(paths$plotdata_v2, ".tmp")
  saveRDS(plotdata, tmp_v2)
  if (file.exists(paths$plotdata_v2)) {
    file.remove(paths$plotdata_v2)
  }
  file.rename(tmp_v2, paths$plotdata_v2)
  if (!isTRUE(paths$smoke)) {
    dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
    WriteCsv(boxplots, "figure2_if_remainder_boxplots.csv")
    file.copy(
      file.path(paths$tables, "figure2_if_remainder_boxplots.csv"),
      file.path(paths$figures, "figure2_if_remainder_boxplots.csv"),
      overwrite = TRUE
    )
    if (!is.null(supporting)) {
      WriteCsv(supporting, "figure2_if_supporting_v1.csv")
    }
  }
  inventory <- lapply(records, function(record) {
    list(
      path = record$path,
      sha256 = record$manifest$sha256,
      design_id = record$design_id,
      n = record$n,
      shard_id = record$shard_id,
      dataset_id = record$batch_id,
      row_count = length(record$replicate_ids)
    )
  })
  PiWriteJsonAtomic(
    list(
      campaign = F2JK_CAMPAIGN,
      schema_version = F2JK_SCHEMA_VERSION,
      design_version = F2JK_DESIGN_VERSION,
      analysis_version = F2JK_ANALYSIS_VERSION,
      inventory_checksum = inventory_checksum,
      batches = inventory
    ),
    paths$inventory,
    pretty = TRUE
  )
  PiWriteJsonAtomic(
    list(
      campaign = F2JK_CAMPAIGN,
      schema_version = F2JK_SCHEMA_VERSION,
      design_version = F2JK_DESIGN_VERSION,
      analysis_version = F2JK_ANALYSIS_VERSION,
      master_seed = F2JK_MASTER_SEED,
      rows = nrow(frame),
      datasets = length(records),
      target_pairs = as.integer(args$target_pairs),
      inventory_checksum = inventory_checksum,
      source_checksums = F2JkSourceChecksums(
        file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
      ),
      merged_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke)
    ),
    paths$completion,
    pretty = TRUE
  )
  if (!isTRUE(paths$smoke)) {
    F2JkAppendProgress(
      paths,
      "Figure 2 IF jackknife merge complete",
      c(
        sprintf("- Merged %d observation rows from %d datasets.", nrow(frame), length(records)),
        sprintf("- Inventory checksum: %s.", inventory_checksum)
      )
    )
  }
  message("Merged ", nrow(frame), " observation rows from ", length(records), " datasets.")
  return(invisible(NULL))
}

#' Panel B: binned-mean analytic versus jackknife influence.
#'
#' @param plotdata Plot-data list.
#' @return ggplot object.
F2JkPanelB <- function(plotdata) {
  bins <- plotdata$panel_b_bins
  metrics <- plotdata$panel_b_metrics
  lim <- plotdata$source_metadata$axis_lim
  bins$facet <- factor(
    paste0("N = ", format(bins$n, big.mark = ",", scientific = FALSE, trim = TRUE)),
    levels = c("N = 100", "N = 5,000")
  )
  plotted <- c(bins$mean_an, bins$mean_jk, bins$lcl, bins$ucl)
  plotted <- plotted[is.finite(plotted)]
  data_lim <- max(abs(plotted), lim, na.rm = TRUE)
  lim <- data_lim * 1.12
  ann <- metrics[metrics$n %in% c(100L, 5000L), , drop = FALSE]
  ann$facet <- factor(
    paste0("N = ", format(ann$n, big.mark = ",", scientific = FALSE, trim = TRUE)),
    levels = c("N = 100", "N = 5,000")
  )
  ann$label <- sprintf("Slope = %.3f", ann$slope)
  ann$lab_x <- -0.72 * lim
  ann$lab_y <- 0.72 * lim
  plot <- ggplot2::ggplot(
    bins,
    ggplot2::aes(x = mean_an, y = mean_jk)
  ) +
    ggplot2::geom_abline(
      intercept = 0,
      slope = 1,
      colour = "black",
      linetype = "dashed",
      linewidth = PiPt(0.35)
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lcl, ymax = ucl),
      width = 0,
      colour = "black",
      linewidth = PiPt(0.35)
    ) +
    ggplot2::geom_line(colour = F2JK_COLOR, linewidth = PiPt(0.65)) +
    ggplot2::geom_point(colour = F2JK_COLOR, size = 1.05) +
    ggplot2::geom_text(
      data = ann,
      ggplot2::aes(x = lab_x, y = lab_y, label = label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 1,
      size = 7 / ggplot2::.pt,
      colour = "black"
    ) +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    ggplot2::facet_wrap(~facet, nrow = 1) +
    ggplot2::labs(
      x = "Centered analytic influence",
      y = "Centered jackknife influence"
    ) +
    F2IfTheme()
  return(plot)
}

#' Panel C: boxplots of the scaled linearization remainder.
#'
#' @param boxplots Boxplot table.
#' @return ggplot object.
F2JkPanelC <- function(boxplots) {
  panel <- boxplots
  panel$n_f <- factor(
    as.character(panel$n),
    levels = as.character(F2JK_N_GRID)
  )
  fills <- c("100" = "#C6DBEF", "500" = "#6BAED6", "2000" = "#2171B5", "5000" = "#08306B")
  ymax <- max(abs(c(panel$q025, panel$q975))) * 1.08
  plot <- ggplot2::ggplot(
    panel,
    ggplot2::aes(x = n_f)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "black", linewidth = PiPt(0.35)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = q025, ymax = q975),
      width = 0.18,
      colour = "black",
      linewidth = PiPt(0.4)
    ) +
    ggplot2::geom_boxplot(
      ggplot2::aes(
        ymin = q025,
        lower = q25,
        middle = q50,
        upper = q75,
        ymax = q975,
        fill = n_f
      ),
      stat = "identity",
      width = 0.62,
      colour = "black",
      linewidth = PiPt(0.4),
      outlier.shape = NA
    ) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_x_discrete(labels = format(F2JK_N_GRID, scientific = FALSE, trim = TRUE)) +
    ggplot2::coord_cartesian(ylim = c(-ymax, ymax)) +
    ggplot2::labs(
      x = "Sample size",
      y = "Scaled linearization remainder"
    ) +
    F2IfTheme()
  return(plot)
}

#' Caption for Figure 2.
#'
#' @param plotdata Plot-data list.
#' @return Character vector.
F2JkCaptionLines <- function(plotdata) {
  lines <- c(
    "# Figure 2 influence-function linearization",
    "",
    "Independent draws A ~ N(1,1), B ~ N(1,1), and epsilon ~ N(0,1) generate",
    "Y = 0.5 A + 0.5 B + epsilon. The fitted model includes an intercept and",
    "the columns A, B, and AB, so (beta_A, beta_B, beta_AB) = (0.5, 0.5, 0)",
    "and c0 = Cov(Y, AB) = 1.",
    "",
    "Panel A uses 100,000 paired simulation replicates at each of",
    "N in {100, 500, 2000, 5000}. It compares the empirical quantiles of",
    "K_N = sqrt(N) kappa_AB with those of I_N = sqrt(N) L_N, where L_N is the",
    "oracle population influence-function average. The comparison is between",
    "the estimator and its linearization from the same datasets; it is not a",
    "comparison with a normal reference.",
    "",
    "Panel B compares the full-sample empirical analytic influence with the",
    "exact leave-one-out jackknife (N-1)(kappa_AB - kappa_AB,(-i)). Both",
    "series are centered within dataset. The panel shows N = 100 and N = 5000,",
    "each with 100,000 attempted observation pairs. Points are",
    "equal-width binned means (40 buckets on the displayed analytic range,",
    "bins with fewer than 25 observations omitted) of jackknife influence",
    "given analytic influence; bars are two standard errors of the bin mean.",
    "",
    "Panel C uses 100,000 replicate remainders R_N at each",
    "sample size. Boxes show the interquartile range and median; whiskers are",
    "the central 95% interval.",
    "",
    "The analytic influence values agree closely with empirical leave-one-out",
    "influence, the linearized statistic reproduces the estimator's sampling",
    "distribution, and the scaled remainder concentrates toward zero as sample",
    "size increases.",
    ""
  )
  return(lines)
}

#' Draw Figure 2 from the combined plot summaries.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F2JkPlot <- function(paths) {
  if (!file.exists(paths$plotdata_v2)) {
    PiStop("figure2_if_plotdata_v2.rds is missing. Run --mode merge first.")
  }
  plotdata <- readRDS(paths$plotdata_v2)
  if (file.exists(paths$completion)) {
    completion <- PiReadJson(paths$completion)
    if (!identical(
      as.character(plotdata$source_metadata$inventory_checksum),
      as.character(completion$inventory_checksum)
    )) {
      PiStop("Plot-data inventory checksum disagrees with the frozen merge.")
    }
  }
  panel_a <- F2IfPanelA(plotdata$panel_a_quantiles)
  panel_b <- F2JkPanelB(plotdata)
  panel_c <- F2JkPanelC(plotdata$panel_c_boxplots)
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
      rel_heights = c(1.1, 1)
    )
  }
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure2.pdf")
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
    height = 155 / 25.4,
    units = "in",
    device = device
  )
  caption_path <- file.path(paths$figures, "figure2_if_linearization_caption.md")
  writeLines(F2JkCaptionLines(plotdata), caption_path)
  if (!isTRUE(paths$smoke)) {
    F2JkAppendProgress(
      paths,
      "Figure 2 IF jackknife plot written",
      c(
        paste0("- PDF: ", pdf_path),
        paste0("- Device: ", device_name),
        paste0("- Inventory checksum: ", plotdata$source_metadata$inventory_checksum)
      )
    )
  }
  message("Wrote ", pdf_path)
  return(invisible(NULL))
}
