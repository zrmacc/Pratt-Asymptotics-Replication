# Combine strict-global-null replicates and plot Figure 4.

#' Inventory checksum over verified batches.
#'
#' @param records Batch records.
#' @return SHA-256 hex.
GnInventoryChecksum <- function(records) {
  if (length(records) < 1L) {
    PiStop("Cannot checksum an empty inventory.")
  }
  order <- order(vapply(records, function(record) record$path, character(1)))
  pieces <- vapply(order, function(i) {
    record <- records[[i]]
    paste(record$path, record$manifest$sha256, sep = "|")
  }, character(1))
  out <- digest::digest(paste(pieces, collapse = "\n"), algo = "sha256", serialize = FALSE)
  return(out)
}

#' Collect and verify all shard records.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return List of batch records.
GnCollectRecords <- function(args, paths) {
  records <- list()
  expected_label <- if (isTRUE(paths$smoke)) "smoke" else "production"
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    shard_records <- tryCatch(
      {
        PiScanShard(
          shard_dir,
          read_ids = TRUE,
          schema_version = GN_SCHEMA_VERSION,
          design_version = GN_DESIGN_VERSION
        )
      },
      error = function(err) {
        PiStop(paste0("Shard ", shard_id, " failed verification: ", conditionMessage(err)))
      }
    )
    if (length(shard_records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified batches."))
    }
    for (record in shard_records) {
      if (!identical(as.integer(record$master_seed), GN_MASTER_SEED)) {
        PiStop(paste0("Wrong master seed in shard ", shard_id))
      }
      if (!identical(as.character(record$run_label), expected_label)) {
        PiStop(paste0("Unexpected run label in shard ", shard_id))
      }
      analysis <- record$manifest$analysis_version
      if (!is.null(analysis) && !identical(as.character(analysis), GN_ANALYSIS_VERSION)) {
        PiStop(paste0("Unexpected analysis version in shard ", shard_id))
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
GnAssertMergedFrame <- function(frame, args, paths) {
  if (any(frame$campaign != GN_CAMPAIGN)) {
    PiStop("Merged data contain a foreign campaign label.")
  }
  if (any(frame$schema_version != GN_SCHEMA_VERSION)) {
    PiStop("Merged data contain a foreign schema version.")
  }
  if (any(frame$design_version != GN_DESIGN_VERSION)) {
    PiStop("Merged data contain a foreign design version.")
  }
  if (!isTRUE(paths$smoke) && any(frame$run_label == "smoke")) {
    PiStop("Production merge contains smoke rows.")
  }
  cells <- GnCells()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id & frame$n == cell$n, , drop = FALSE]
    ids <- as.integer(sub$replicate_id)
    if (length(unique(ids)) != args$target_reps) {
      PiStop(paste0(
        cell$design_id,
        " n=",
        cell$n,
        " has ",
        length(unique(ids)),
        " unique IDs; expected ",
        args$target_reps
      ))
    }
    if (anyDuplicated(ids) > 0L || !setequal(ids, seq_len(args$target_reps))) {
      PiStop(paste0(
        "Replicate IDs for ",
        cell$design_id,
        " n=",
        cell$n,
        " have gaps or duplicates."
      ))
    }
    if (any(abs(sub$lambda_pos - cell$lambda_pos) > 1e-12) ||
      any(abs(sub$lambda_neg - cell$lambda_neg) > 1e-12)) {
      PiStop(paste0("Population weights drifted in ", cell$design_id))
    }
    if (any(abs(sub$c0) > 1e-12) || any(abs(sub$beta_ab) > 1e-12)) {
      PiStop(paste0("Strict-null constants drifted in ", cell$design_id))
    }
  }
  return(invisible(NULL))
}

#' Signed-mixture CDF with one tolerance retry.
#'
#' @param q Query points.
#' @param lambda_pos Positive weight.
#' @param lambda_neg Negative weight.
#' @return Data frame from MsSignedMixtureCdf.
GnSignedCdf <- function(q, lambda_pos, lambda_neg) {
  out <- tryCatch(
    MsSignedMixtureCdf(q, lambda_pos, lambda_neg, acc = 1e-6),
    error = function(err) {
      return(NULL)
    }
  )
  if (is.null(out) || any(!is.finite(out$cdf))) {
    out <- tryCatch(
      MsSignedMixtureCdf(q, lambda_pos, lambda_neg, acc = 1e-4),
      error = function(err) {
        return(NULL)
      }
    )
  }
  if (is.null(out) || any(!is.finite(out$cdf))) {
    PiStop("Reference CDF remained invalid after one less-stringent retry.")
  }
  return(out)
}

#' Thin an empirical step CDF for drawing.
#'
#' @param step Data frame with x and F_emp.
#' @param max_n Maximum retained points.
#' @return Data frame.
GnDecimateStep <- function(step, max_n = 500L) {
  n <- nrow(step)
  if (n <= max_n) {
    return(step)
  }
  idx <- unique(c(
    1L,
    as.integer(round(seq(1, n, length.out = max_n))),
    n
  ))
  idx <- sort(idx)
  return(step[idx, , drop = FALSE])
}

#' Format a Kolmogorov distance to three significant digits.
#'
#' @param d Numeric distance.
#' @return Character label.
GnFormatKsLabel <- function(d) {
  d <- as.numeric(d)
  if (!is.finite(d)) {
    return("KS = NA")
  }
  pretty <- formatC(d, format = "g", digits = 3)
  return(paste0("KS = ", pretty))
}

#' Row-strip labels.
#'
#' @param design_id Design identifier.
#' @return Character label.
GnRowLabel <- function(design_id) {
  out <- ifelse(
    design_id == "uncentered_signed",
    "atop(plain(Signed)~plain(mixture), lambda[phantom() %+-% phantom()] == (1 %+-% sqrt(3))/2)",
    "atop(plain(Rank)*'-'*plain(one)~chi[1]^2, lambda['+'] == 1*',' ~ lambda['-'] == 0)"
  )
  return(unname(out))
}

#' Column-strip labels.
#'
#' @param n Sample size.
#' @return Character label.
GnColLabel <- function(n) {
  out <- vapply(
    as.integer(n),
    function(x) {
      paste0("N = ", format(x, big.mark = ",", scientific = FALSE, trim = TRUE))
    },
    character(1)
  )
  return(out)
}

#' Display bounds for one design row.
#'
#' @param values Named list of numeric vectors by N.
#' @param lambda_pos Positive weight.
#' @param lambda_neg Negative weight.
#' @return Numeric length-2 range.
GnDisplayRange <- function(values, lambda_pos, lambda_neg) {
  emp_lo <- min(vapply(values, function(x) as.numeric(stats::quantile(x, 0.001, names = FALSE, type = 7)), numeric(1)))
  emp_hi <- max(vapply(values, function(x) as.numeric(stats::quantile(x, 0.999, names = FALSE, type = 7)), numeric(1)))
  ref_lo <- MsSignedMixtureQuantile(0.001, lambda_pos, lambda_neg)
  ref_hi <- MsSignedMixtureQuantile(0.999, lambda_pos, lambda_neg)
  rng <- MsExpandRange(min(emp_lo, ref_lo), max(emp_hi, ref_hi), pad = 0.05)
  return(rng)
}

#' Cell-level summaries, KS, and frozen plot data.
#'
#' @param frame Merged replicates.
#' @param inventory_checksum Inventory hash.
#' @param paths Path list.
#' @return Named list.
GnAnalyze <- function(frame, inventory_checksum, paths) {
  cells <- GnCells()
  by_design <- split(frame, frame$design_id)
  ranges <- list()
  for (design_id in names(by_design)) {
    sub <- by_design[[design_id]]
    cell <- cells[cells$design_id == design_id, , drop = FALSE][1L, , drop = FALSE]
    values <- split(as.numeric(sub$n_kappa), sub$n)
    ranges[[design_id]] <- GnDisplayRange(values, cell$lambda_pos, cell$lambda_neg)
  }
  summary_rows <- list()
  ks_rows <- list()
  emp_rows <- list()
  ref_rows <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id & frame$n == cell$n, , drop = FALSE]
    stat <- as.numeric(sub$n_kappa)
    finite <- is.finite(stat) & as.logical(sub$finite_ok)
    stat <- stat[finite]
    if (length(stat) < 2L) {
      PiStop(paste0("Too few finite rows for ", cell$design_id, " n=", cell$n))
    }
    f_ref <- function(q) {
      GnSignedCdf(q, cell$lambda_pos, cell$lambda_neg)$cdf
    }
    ks <- MsKolmogorovDistance(stat, f_ref)
    dkw <- MsDkwBound(ks$n)
    ref_cum <- MsWeightedChiSquareCumulants(c(cell$lambda_pos, cell$lambda_neg))
    ref_mom <- MsMomentsFromCumulants(
      ref_cum$kappa_1,
      ref_cum$kappa_2,
      ref_cum$kappa_3,
      ref_cum$kappa_4
    )
    emp_mom <- MsEmpiricalMoments(stat)
    q_probs <- c(0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 0.999)
    emp_q <- as.numeric(stats::quantile(stat, probs = q_probs, names = FALSE, type = 8))
    ref_q <- vapply(
      q_probs,
      function(p) MsSignedMixtureQuantile(p, cell$lambda_pos, cell$lambda_neg),
      numeric(1)
    )
    rng <- ranges[[cell$design_id]]
    prop_below <- mean(stat < rng[[1L]])
    prop_above <- mean(stat > rng[[2L]])
    grid <- MsCdfGrid(rng[[1L]], rng[[2L]], n_grid = 2001L)
    grid_cdf <- GnSignedCdf(grid, cell$lambda_pos, cell$lambda_neg)
    MsValidateCdfGrid(grid_cdf$cdf)
    step <- GnDecimateStep(MsEmpiricalStepCdf(stat, rng[[1L]], rng[[2L]]))
    row_lab <- GnRowLabel(cell$design_id)
    col_lab <- GnColLabel(cell$n)
    panel_tag <- if (identical(cell$design_id, "uncentered_signed")) "A" else "B"
    emp_rows[[length(emp_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      n = as.integer(cell$n),
      row_lab = row_lab,
      col_lab = col_lab,
      panel_tag = panel_tag,
      x = step$x,
      F_emp = step$F_emp,
      stringsAsFactors = FALSE
    )
    ref_rows[[length(ref_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      n = as.integer(cell$n),
      row_lab = row_lab,
      col_lab = col_lab,
      panel_tag = panel_tag,
      x = grid,
      F_ref = grid_cdf$cdf,
      dkw_lo = pmax(grid_cdf$cdf - dkw, 0),
      dkw_hi = pmin(grid_cdf$cdf + dkw, 1),
      method = grid_cdf$method,
      ifault = grid_cdf$ifault,
      stringsAsFactors = FALSE
    )
    ks_rows[[length(ks_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      n = as.integer(cell$n),
      row_lab = row_lab,
      col_lab = col_lab,
      panel_tag = panel_tag,
      n_reps = ks$n,
      d_plus = ks$d_plus,
      d_minus = ks$d_minus,
      d = ks$d,
      dkw = dkw,
      x_min = rng[[1L]],
      x_max = rng[[2L]],
      prop_below = prop_below,
      prop_above = prop_above,
      label = GnFormatKsLabel(ks$d),
      stringsAsFactors = FALSE
    )
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      n = as.integer(cell$n),
      attempted = nrow(sub),
      valid = length(stat),
      failures = nrow(sub) - length(stat),
      lambda_pos = cell$lambda_pos,
      lambda_neg = cell$lambda_neg,
      emp_mean = emp_mom$mean,
      ref_mean = ref_mom$mean,
      emp_variance = emp_mom$variance,
      ref_variance = ref_mom$variance,
      emp_skewness = emp_mom$skewness,
      ref_skewness = ref_mom$skewness,
      emp_excess_kurtosis = emp_mom$excess_kurtosis,
      ref_excess_kurtosis = ref_mom$excess_kurtosis,
      emp_q001 = emp_q[[1L]],
      emp_q01 = emp_q[[2L]],
      emp_q05 = emp_q[[3L]],
      emp_q50 = emp_q[[4L]],
      emp_q95 = emp_q[[5L]],
      emp_q99 = emp_q[[6L]],
      emp_q999 = emp_q[[7L]],
      ref_q001 = ref_q[[1L]],
      ref_q01 = ref_q[[2L]],
      ref_q05 = ref_q[[3L]],
      ref_q50 = ref_q[[4L]],
      ref_q95 = ref_q[[5L]],
      ref_q99 = ref_q[[6L]],
      ref_q999 = ref_q[[7L]],
      d = ks$d,
      dkw = dkw,
      x_min = rng[[1L]],
      x_max = rng[[2L]],
      prop_below = prop_below,
      prop_above = prop_above,
      n_davies = sum(grid_cdf$method == "davies"),
      n_chisq = sum(grid_cdf$method == "chisq"),
      n_imhof = sum(grid_cdf$method == "imhof"),
      stringsAsFactors = FALSE
    )
  }
  summary <- do.call(rbind, summary_rows)
  ks <- do.call(rbind, ks_rows)
  emp <- do.call(rbind, emp_rows)
  ref <- do.call(rbind, ref_rows)
  rownames(summary) <- NULL
  rownames(ks) <- NULL
  rownames(emp) <- NULL
  rownames(ref) <- NULL
  plotdata <- list(
    emp = emp,
    ref = ref,
    ks = ks,
    summary = summary,
    meta = list(
      campaign = GN_CAMPAIGN,
      schema_version = GN_SCHEMA_VERSION,
      design_version = GN_DESIGN_VERSION,
      analysis_version = GN_ANALYSIS_VERSION,
      inventory_checksum = inventory_checksum,
      smoke = isTRUE(paths$smoke),
      n_grid = 2001L,
      created_at = PiTimestamp()
    )
  )
  out <- list(summary = summary, ks = ks, plotdata = plotdata)
  return(out)
}

#' Merge verified shards and freeze analysis artifacts.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
GnMerge <- function(args, paths) {
  if (file.exists(paths$completion) && file.exists(paths$inventory) && dir.exists(paths$merged)) {
    existing <- PiReadJson(paths$completion)
    current_records <- GnCollectRecords(args, paths)
    current_hash <- GnInventoryChecksum(current_records)
    if (identical(as.character(existing$inventory_checksum), current_hash)) {
      message("Existing merge matches the current inventory. Returning it unchanged.")
      return(invisible(NULL))
    }
    PiStop("An existing merge has a different inventory checksum. Create a new version rather than overwriting it.")
  }
  records <- GnCollectRecords(args, paths)
  frames <- lapply(records, function(record) {
    arrow::read_parquet(record$path)
  })
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  GnAssertMergedFrame(frame, args, paths)
  inventory_checksum <- GnInventoryChecksum(records)
  analyzed <- GnAnalyze(frame, inventory_checksum, paths)
  staging <- paste0(paths$merged, ".staging")
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  cells <- GnCells()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id & frame$n == cell$n, , drop = FALSE]
    part_dir <- file.path(staging, paste0("design_id=", cell$design_id))
    dir.create(part_dir, recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(
      sub,
      file.path(part_dir, sprintf("n=%s.parquet", format(cell$n, scientific = FALSE, trim = TRUE)))
    )
  }
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  WriteCsv <- function(data, name) {
    PiReplaceText(file.path(paths$tables, name), function(path) {
      utils::write.csv(data, path, row.names = FALSE)
    })
    return(invisible(NULL))
  }
  WriteCsv(analyzed$summary, "global_null_summary.csv")
  WriteCsv(analyzed$ks, "global_null_ks.csv")
  PiReplaceText(file.path(paths$tables, "global_null_batches.md"), function(path) {
    lines <- c(
      "# Strict-global-null v2 batches",
      "",
      sprintf("Rows: %d", nrow(frame)),
      sprintf("Shards: %d", args$shard_count),
      sprintf("Target reps per cell: %d", args$target_reps),
      sprintf("Inventory checksum: %s", inventory_checksum),
      sprintf("Failures retained in denominators: %d", sum(!frame$finite_ok | !frame$full_rank)),
      ""
    )
    writeLines(lines, path)
  })
  rds_path <- paths$plotdata
  dir.create(dirname(rds_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(rds_path, ".tmp")
  saveRDS(analyzed$plotdata, tmp)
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
      campaign = GN_CAMPAIGN,
      schema_version = GN_SCHEMA_VERSION,
      design_version = GN_DESIGN_VERSION,
      analysis_version = GN_ANALYSIS_VERSION,
      inventory_checksum = inventory_checksum,
      batches = inventory
    ),
    paths$inventory,
    pretty = TRUE
  )
  PiWriteJsonAtomic(
    list(
      campaign = GN_CAMPAIGN,
      schema_version = GN_SCHEMA_VERSION,
      design_version = GN_DESIGN_VERSION,
      analysis_version = GN_ANALYSIS_VERSION,
      master_seed = GN_MASTER_SEED,
      rows = nrow(frame),
      target_reps = as.integer(args$target_reps),
      cells = as.list(table(paste(frame$design_id, frame$n, sep = "|"))),
      inventory_checksum = inventory_checksum,
      source_checksums = GnSourceChecksums(
        file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
      ),
      merged_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke)
    ),
    paths$completion,
    pretty = TRUE
  )
  if (!isTRUE(paths$smoke)) {
    GnAppendProgress(
      paths,
      "Strict-global-null v2 merge complete",
      c(
        sprintf("- Merged %d rows.", nrow(frame)),
        sprintf("- Inventory checksum: %s.", inventory_checksum)
      )
    )
  }
  message("Merged ", nrow(frame), " rows.")
  return(invisible(NULL))
}

#' Minimal plot-data object for isolation tests.
#'
#' @return Named list.
GnDummyPlotdata <- function() {
  designs <- c("uncentered_signed", "centered_rank_one")
  ns <- GN_N_GRID
  emp_rows <- list()
  ref_rows <- list()
  ks_rows <- list()
  for (design_id in designs) {
    for (n in ns) {
      x <- seq(-1, 4, length.out = 21L)
      emp_rows[[length(emp_rows) + 1L]] <- data.frame(
        design_id = design_id,
        n = n,
        row_lab = GnRowLabel(design_id),
        col_lab = GnColLabel(n),
        panel_tag = if (identical(design_id, "uncentered_signed")) "A" else "B",
        x = x,
        F_emp = seq(0, 1, length.out = 21L),
        stringsAsFactors = FALSE
      )
      ref_rows[[length(ref_rows) + 1L]] <- data.frame(
        design_id = design_id,
        n = n,
        row_lab = GnRowLabel(design_id),
        col_lab = GnColLabel(n),
        panel_tag = if (identical(design_id, "uncentered_signed")) "A" else "B",
        x = x,
        F_ref = stats::pnorm(x, mean = 1, sd = 1),
        dkw_lo = pmax(stats::pnorm(x, mean = 1, sd = 1) - 0.05, 0),
        dkw_hi = pmin(stats::pnorm(x, mean = 1, sd = 1) + 0.05, 1),
        method = "dummy",
        ifault = 0L,
        stringsAsFactors = FALSE
      )
      ks_rows[[length(ks_rows) + 1L]] <- data.frame(
        design_id = design_id,
        n = n,
        row_lab = GnRowLabel(design_id),
        col_lab = GnColLabel(n),
        panel_tag = if (identical(design_id, "uncentered_signed")) "A" else "B",
        n_reps = 12L,
        d_plus = 0.01,
        d_minus = 0.01,
        d = 0.01,
        dkw = 0.05,
        x_min = -1,
        x_max = 4,
        prop_below = 0,
        prop_above = 0,
        label = "KS = 0.0100",
        stringsAsFactors = FALSE
      )
    }
  }
  out <- list(
    emp = do.call(rbind, emp_rows),
    ref = do.call(rbind, ref_rows),
    ks = do.call(rbind, ks_rows),
    summary = do.call(rbind, ks_rows),
    meta = list(
      campaign = GN_CAMPAIGN,
      inventory_checksum = "dummy",
      smoke = TRUE
    )
  )
  return(out)
}

#' Shared figure theme.
#'
#' @return ggplot2 theme.
GnTheme <- function() {
  theme <- ggplot2::theme_classic(base_family = "sans", base_size = 8)
  theme <- theme + ggplot2::theme(
    axis.line = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
    axis.ticks = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
    axis.text = ggplot2::element_text(size = 7),
    axis.title = ggplot2::element_text(size = 8),
    legend.text = ggplot2::element_text(size = 7),
    legend.title = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 7),
    strip.text.y.left = ggplot2::element_text(size = 7, angle = 0, hjust = 1),
    strip.background = ggplot2::element_blank(),
    strip.placement = "outside",
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank(),
    plot.title = ggplot2::element_blank(),
    legend.position = "top",
    legend.box = "horizontal",
    legend.spacing.x = grid::unit(10, "pt"),
    plot.margin = ggplot2::margin(2, 6, 2, 8)
  )
  return(theme)
}

#' One design-row facet strip.
#'
#' @param plotdata Frozen plot data.
#' @param design_id Design identifier.
#' @param show_legend Logical.
#' @return ggplot object.
GnDesignRow <- function(plotdata, design_id, show_legend = FALSE) {
  emp <- plotdata$emp[plotdata$emp$design_id == design_id, , drop = FALSE]
  ref <- plotdata$ref[plotdata$ref$design_id == design_id, , drop = FALSE]
  ks <- plotdata$ks[plotdata$ks$design_id == design_id, , drop = FALSE]
  emp$row_lab <- GnRowLabel(emp$design_id)
  ref$row_lab <- GnRowLabel(ref$design_id)
  ks$row_lab <- GnRowLabel(ks$design_id)
  emp$col_lab <- GnColLabel(emp$n)
  ref$col_lab <- GnColLabel(ref$n)
  ks$col_lab <- GnColLabel(ks$n)
  n_levels <- GnColLabel(GN_N_GRID)
  emp$col_lab <- factor(emp$col_lab, levels = n_levels)
  ref$col_lab <- factor(ref$col_lab, levels = n_levels)
  ks$col_lab <- factor(ks$col_lab, levels = n_levels)
  row_levels <- unique(GnRowLabel(design_id))
  emp$row_lab <- factor(emp$row_lab, levels = row_levels)
  ref$row_lab <- factor(ref$row_lab, levels = row_levels)
  ks$row_lab <- factor(ks$row_lab, levels = row_levels)
  x_min <- min(ks$x_min)
  x_max <- max(ks$x_max)
  ks$x_lab <- Inf
  ks$y_lab <- -Inf
  series <- c("Empirical", "Reference")
  panel <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(
      data = ref,
      ggplot2::aes(x = x, ymin = dkw_lo, ymax = dkw_hi),
      fill = "grey75",
      alpha = 0.45
    ) +
    ggplot2::geom_step(
      data = emp,
      ggplot2::aes(x = x, y = F_emp, colour = "Empirical", linetype = "Empirical"),
      linewidth = 0.35,
      direction = "hv"
    ) +
    ggplot2::geom_line(
      data = ref,
      ggplot2::aes(x = x, y = F_ref, colour = "Reference", linetype = "Reference"),
      linewidth = 0.45
    ) +
    ggplot2::geom_label(
      data = ks,
      ggplot2::aes(x = x_lab, y = y_lab, label = label),
      hjust = 1.08,
      vjust = -0.25,
      size = 2.3,
      linewidth = 0,
      label.padding = ggplot2::unit(1.2, "pt"),
      fill = "white",
      colour = "grey20",
      inherit.aes = FALSE
    ) +
    ggplot2::facet_grid(
      row_lab ~ col_lab,
      switch = "y",
      labeller = ggplot2::labeller(
        row_lab = ggplot2::label_parsed,
        col_lab = ggplot2::label_value
      )
    ) +
    ggplot2::scale_colour_manual(
      name = NULL,
      values = c(Empirical = GN_COLOR, Reference = "black"),
      breaks = series
    ) +
    ggplot2::scale_linetype_manual(
      name = NULL,
      values = c(Empirical = "solid", Reference = "dashed"),
      breaks = series
    ) +
    ggplot2::scale_x_continuous(expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(
      breaks = c(0, 0.25, 0.50, 0.75, 1),
      labels = c("0", "0.25", "0.50", "0.75", "1"),
      expand = c(0.01, 0)
    ) +
    ggplot2::coord_cartesian(
      xlim = c(x_min, x_max),
      ylim = c(0, 1),
      clip = "off"
    ) +
    ggplot2::labs(
      x = expression(N * widehat(kappa)[AB]),
      y = "Cumulative probability"
    ) +
    GnTheme() +
    ggplot2::theme(
      legend.position = if (isTRUE(show_legend)) "top" else "none"
    )
  return(panel)
}

#' Caption text from frozen plot data.
#'
#' @param plotdata Frozen plot-data list.
#' @return Character vector.
GnCaptionLines <- function(plotdata) {
  ks <- plotdata$ks
  signed <- ks[ks$design_id == "uncentered_signed", , drop = FALSE]
  rank <- ks[ks$design_id == "centered_rank_one", , drop = FALSE]
  signed <- signed[order(signed$n), , drop = FALSE]
  rank <- rank[order(rank$n), , drop = FALSE]
  Describe <- function(sub, name) {
    vals <- sprintf(
      "%s at N = %s",
      formatC(sub$d, format = "g", digits = 3),
      vapply(sub$n, function(n) format(as.integer(n), big.mark = ",", scientific = FALSE, trim = TRUE), character(1))
    )
    mono <- all(diff(sub$d) <= 1e-12)
    if (isTRUE(mono)) {
      return(paste0(
        "For the ",
        name,
        ", the annotated Kolmogorov distances decrease with sample size (",
        paste(vals, collapse = "; "),
        ")."
      ))
    }
    return(paste0(
      "For the ",
      name,
      ", the annotated Kolmogorov distances are ",
      paste(vals, collapse = "; "),
      " and are not monotone in N."
    ))
  }
  lines <- c(
    "# Figure 3. Strict-global-null distribution of the interaction Pratt estimator",
    "",
    "Empirical CDFs of N kappa-hat_AB under the strict global null Y = epsilon,",
    "compared with the Corollary 1 limiting law lambda_+ Q_+ + lambda_- Q_-",
    "with independent chi-square_1 summands. The top row uses uncentered",
    "A, B ~ N(1, 1), which produces the signed weights (1 +/- sqrt(3))/2.",
    "The bottom row uses centered A, B ~ N(0, 1), which reduces to a rank-one",
    "chi-square_1 law with weights 1 and 0. Columns are N = 500, 2,000, and",
    "20,000, with 10,000 independent replicates in every cell. The black dashed",
    "curve is the population reference (Davies for the signed mixture; the",
    "analytic chi-square_1 CDF for the rank-one case). The pale gray band is a",
    "95% DKW simultaneous sampling envelope for the empirical CDF under that",
    "known reference law; it is not uncertainty in the reference itself.",
    "Each panel is annotated with the exact Kolmogorov distance computed from",
    "all replicates. Plotted x ranges show the pooled central 99.8% range of",
    "the empirical and reference distributions within each row, expanded by 5%;",
    "observations outside that interval are omitted from the drawing but not",
    "from the KS calculation.",
    "",
    Describe(signed, "signed mixture"),
    Describe(rank, "rank-one chi-square special case"),
    ""
  )
  return(lines)
}

#' Draw the 2-by-3 CDF figure from frozen plot data.
#'
#' @param paths Path list.
#' @return Invisible NULL.
GnPlot <- function(paths) {
  rds_path <- paths$plotdata
  if (!file.exists(rds_path)) {
    PiStop("global_null_plotdata.rds is missing. Run --mode merge first.")
  }
  plotdata <- readRDS(rds_path)
  if (file.exists(paths$completion)) {
    completion <- PiReadJson(paths$completion)
    if (!identical(
      as.character(plotdata$meta$inventory_checksum),
      as.character(completion$inventory_checksum)
    ) && !identical(as.character(plotdata$meta$inventory_checksum), "dummy")) {
      PiStop("Plot-data inventory checksum disagrees with the frozen merge.")
    }
  }
  row_a <- GnDesignRow(plotdata, "uncentered_signed", show_legend = TRUE)
  row_b <- GnDesignRow(plotdata, "centered_rank_one", show_legend = FALSE)
  assembler <- PiPlotAssembler()
  if (identical(assembler, "patchwork")) {
    figure <- (row_a / row_b) +
      patchwork::plot_annotation(tag_levels = "A") &
      ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 9))
  } else {
    figure <- cowplot::plot_grid(
      row_a,
      row_b,
      ncol = 1,
      labels = c("A", "B"),
      label_size = 9,
      label_fontface = "bold",
      rel_heights = c(1.08, 1)
    )
  }
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure3.pdf")
  device_name <- "pdf"
  device <- grDevices::pdf
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    width = 183 / 25.4,
    height = 135 / 25.4,
    units = "in",
    device = device
  )
  caption_path <- file.path(paths$figures, "strict_global_null_distribution_caption.md")
  writeLines(GnCaptionLines(plotdata), caption_path)
  if (!isTRUE(paths$smoke)) {
    GnAppendProgress(
      paths,
      "Strict-global-null v2 plot written",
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
