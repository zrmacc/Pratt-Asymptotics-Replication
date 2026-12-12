# Summarize the Gaussian-reference simulations and plot Figure S2.

#' Inventory checksum over verified batches.
#'
#' @param records Batch records.
#' @return SHA-256 hex.
GrInventoryChecksum <- function(records) {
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
GrCollectRecords <- function(args, paths) {
  records <- list()
  expected_label <- if (isTRUE(paths$smoke)) "smoke" else "production"
  allowed_sources <- c(GR_V4_CAMPAIGN, GR_F1_CAMPAIGN)
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    shard_records <- tryCatch(
      {
        PiScanShard(
          shard_dir,
          read_ids = TRUE,
          schema_version = GR_SCHEMA_VERSION,
          design_version = GR_DESIGN_VERSION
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
      if (!identical(as.character(record$run_label), expected_label)) {
        PiStop(paste0("Unexpected run label in shard ", shard_id))
      }
      src <- record$manifest$source_campaign
      if (!is.null(src) && !as.character(src) %in% allowed_sources) {
        PiStop(paste0("Unexpected source campaign in shard ", shard_id, ": ", src))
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
GrAssertMergedFrame <- function(frame, args, paths) {
  if (any(frame$campaign != GR_CAMPAIGN)) {
    PiStop("Merged data contain a foreign campaign label.")
  }
  if (any(frame$schema_version != GR_SCHEMA_VERSION)) {
    PiStop("Merged data contain a foreign schema version.")
  }
  if (!isTRUE(paths$smoke) && any(frame$run_label == "smoke")) {
    PiStop("Production merge contains smoke rows.")
  }
  extra <- setdiff(unique(as.character(frame$source_campaign)), c(GR_V4_CAMPAIGN, GR_F1_CAMPAIGN))
  if (length(extra) > 0L) {
    PiStop(paste0("Foreign source campaigns: ", paste(extra, collapse = ", ")))
  }
  cells <- GrCells()
  target <- if (isTRUE(paths$smoke)) 12L else GR_TARGET_REPS
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    ids <- as.integer(sub$replicate_id)
    if (length(unique(ids)) != target) {
      PiStop(paste0(cell$design_id, " has ", length(unique(ids)), " unique IDs; expected ", target))
    }
    if (anyDuplicated(ids) > 0L || !setequal(ids, seq_len(target))) {
      PiStop(paste0("Replicate IDs for ", cell$design_id, " have gaps or duplicates."))
    }
  }
  return(invisible(NULL))
}

#' Format a Kolmogorov distance to three significant digits.
#'
#' @param d Numeric distance.
#' @return Character label.
GrFormatKsLabel <- function(d) {
  d <- as.numeric(d)
  if (!is.finite(d)) {
    return("KS = NA")
  }
  return(paste0("KS = ", formatC(d, format = "g", digits = 3)))
}

#' Facet plotmath label.
#'
#' @param cell Cell row.
#' @param spec Population spectrum.
#' @return Character plotmath string.
GrFacetLabel <- function(cell, spec) {
  if (identical(cell$role, "singular")) {
    return(paste0(
      "atop(plain(Singular)~plain(null), ",
      "c[0]==0*','~N==2000*','~q[N]~plain(not)~plain(defined))"
    ))
  }
  title <- switch(
    cell$role,
    weak = "plain(Weak)~plain(quadratic)",
    moderate = "plain(Moderate)~plain(quadratic)",
    strong = "plain(Strong)~plain(quadratic)",
    "plain(Regular)"
  )
  q_lab <- formatC(cell$q_n_label, format = "f", digits = 3)
  c_lab <- formatC(cell$c0_label, format = "f", digits = 2)
  out <- sprintf(
    "atop(%s, c[0]==\"%s\"*','~N==1000*','~q[N]==\"%s\")",
    title,
    c_lab,
    q_lab
  )
  return(out)
}

#' Replace stored facet strings from the live cell registry.
#'
#' @param df Plot-data frame with design_id.
#' @return Frame with plotmath facet labels.
GrAssignFacets <- function(df) {
  cells <- GrCells()
  idx <- match(as.character(df$design_id), cells$design_id)
  if (anyNA(idx)) {
    PiStop("Plot data contain a design_id outside the Figure S2 cell registry.")
  }
  labels <- vapply(idx, function(i) {
    GrFacetLabel(cells[i, , drop = FALSE], NULL)
  }, character(1))
  df$facet <- labels
  return(df)
}

#' Thin an empirical step CDF for drawing.
#'
#' @param step Data frame with x and F_emp.
#' @param max_n Maximum retained points.
#' @return Data frame.
GrDecimateStep <- function(step, max_n = 4001L) {
  n <- nrow(step)
  if (n <= max_n) {
    return(step)
  }
  idx <- unique(c(1L, as.integer(round(seq(1, n, length.out = max_n))), n))
  return(step[sort(idx), , drop = FALSE])
}

#' Cell-level KS, moments, and frozen plot data.
#'
#' @param frame Merged derived rows.
#' @param inventory_checksum Derived inventory hash.
#' @param paths Path list.
#' @param source_inventory Frozen source checksums.
#' @return Named list.
GrAnalyze <- function(frame, inventory_checksum, paths, source_inventory) {
  cells <- GrCells()
  z_by_cell <- list()
  specs <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    spec <- GrPopulationSpec(cell, paths)
    specs[[cell$design_id]] <- spec
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    keep <- as.logical(sub$finite_ok) & is.finite(sub$z_emp)
    z_by_cell[[cell$design_id]] <- as.numeric(sub$z_emp[keep])
  }
  emp_lo <- min(vapply(z_by_cell, function(z) as.numeric(stats::quantile(z, 0.001, names = FALSE)), numeric(1)))
  emp_hi <- max(vapply(z_by_cell, function(z) as.numeric(stats::quantile(z, 0.999, names = FALSE)), numeric(1)))
  ref_lo <- min(vapply(specs, function(spec) GrRefQuantile(0.001, spec), numeric(1)))
  ref_hi <- max(vapply(specs, function(spec) GrRefQuantile(0.999, spec), numeric(1)))
  x_min <- min(emp_lo, ref_lo, -4)
  x_max <- max(emp_hi, ref_hi, 5)
  dkw_n <- if (isTRUE(paths$smoke)) 12L else GR_TARGET_REPS
  summary_rows <- list()
  ks_rows <- list()
  mom_rows <- list()
  emp_rows <- list()
  ref_rows <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    spec <- specs[[cell$design_id]]
    z <- z_by_cell[[cell$design_id]]
    if (length(z) < 2L) {
      PiStop(paste0("Too few finite rows for ", cell$design_id))
    }
    f_ref <- function(q) {
      GrRefCdf(q, spec)$cdf
    }
    ks <- MsKolmogorovDistance(z, f_ref)
    dkw <- MsDkwBound(ks$n)
    emp_mom <- MsEmpiricalMoments(z)
    ref_cum <- list(kappa_1 = 0, kappa_2 = 1, kappa_3 = NA_real_, kappa_4 = NA_real_)
    q_probs <- c(0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 0.999)
    emp_q <- as.numeric(stats::quantile(z, probs = q_probs, names = FALSE, type = 8))
    ref_q <- vapply(q_probs, function(p) GrRefQuantile(p, spec), numeric(1))
    grid <- MsCdfGrid(x_min, x_max, n_grid = 4001L)
    grid_cdf <- GrRefCdf(grid, spec)
    MsValidateCdfGrid(grid_cdf$cdf)
    step <- GrDecimateStep(MsEmpiricalStepCdf(z, x_min, x_max), 4001L)
    facet <- GrFacetLabel(cell, spec)
    emp_rows[[length(emp_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      facet_order = cell$facet_order,
      facet = facet,
      x = step$x,
      F_emp = step$F_emp,
      stringsAsFactors = FALSE
    )
    ref_rows[[length(ref_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      facet_order = cell$facet_order,
      facet = facet,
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
      role = cell$role,
      facet_order = cell$facet_order,
      facet = facet,
      n = spec$n,
      n_reps = ks$n,
      d_plus = ks$d_plus,
      d_minus = ks$d_minus,
      d = ks$d,
      dkw = dkw,
      label = GrFormatKsLabel(ks$d),
      stringsAsFactors = FALSE
    )
    mom_rows[[length(mom_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      n = spec$n,
      c0 = spec$c0,
      q_n = spec$q_n,
      mu_t = spec$mean,
      sigma_t = spec$sd,
      n_reps = emp_mom$n,
      emp_mean = emp_mom$mean,
      emp_variance = emp_mom$variance,
      emp_skewness = emp_mom$skewness,
      emp_excess_kurtosis = emp_mom$excess_kurtosis,
      emp_q001 = emp_q[[1L]],
      emp_q50 = emp_q[[4L]],
      emp_q999 = emp_q[[7L]],
      ref_q001 = ref_q[[1L]],
      ref_q50 = ref_q[[4L]],
      ref_q999 = ref_q[[7L]],
      d = ks$d,
      n_davies = sum(grid_cdf$method == "davies"),
      n_imhof = sum(grid_cdf$method == "imhof"),
      stringsAsFactors = FALSE
    )
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      source_campaign = cell$source_campaign,
      n = spec$n,
      c0 = spec$c0,
      q_n = spec$q_n,
      s_y2 = spec$s_y2,
      mu_t = spec$mean,
      var_t = spec$var,
      sigma_t = spec$sd,
      alpha1 = spec$alpha[[1L]],
      alpha2 = spec$alpha[[2L]],
      alpha3 = spec$alpha[[3L]],
      nu1 = spec$nu[[1L]],
      nu2 = spec$nu[[2L]],
      nu3 = spec$nu[[3L]],
      shift = spec$complete_square$shift,
      stringsAsFactors = FALSE
    )
  }
  designs <- do.call(rbind, summary_rows)
  ks <- do.call(rbind, ks_rows)
  moments <- do.call(rbind, mom_rows)
  emp <- do.call(rbind, emp_rows)
  ref <- do.call(rbind, ref_rows)
  rownames(designs) <- NULL
  rownames(ks) <- NULL
  rownames(moments) <- NULL
  rownames(emp) <- NULL
  rownames(ref) <- NULL
  plotdata <- list(
    emp = emp,
    ref = ref,
    ks = ks,
    designs = designs,
    moments = moments,
    x_min = x_min,
    x_max = x_max,
    meta = list(
      campaign = GR_CAMPAIGN,
      schema_version = GR_SCHEMA_VERSION,
      design_version = GR_DESIGN_VERSION,
      analysis_version = GR_ANALYSIS_VERSION,
      inventory_checksum = inventory_checksum,
      source_inventory = source_inventory,
      smoke = isTRUE(paths$smoke),
      created_at = PiTimestamp()
    )
  )
  out <- list(designs = designs, ks = ks, moments = moments, plotdata = plotdata)
  return(out)
}

#' Merge verified shards and freeze analysis artifacts.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
GrMerge <- function(args, paths) {
  source_inventory <- GrSourceInventory(paths)
  if (file.exists(paths$completion) && file.exists(paths$inventory) && dir.exists(paths$merged)) {
    existing <- PiReadJson(paths$completion)
    current_records <- GrCollectRecords(args, paths)
    current_hash <- GrInventoryChecksum(current_records)
    if (identical(as.character(existing$inventory_checksum), current_hash)) {
      message("Existing merge matches the current inventory. Returning it unchanged.")
      return(invisible(NULL))
    }
    PiStop("An existing merge has a different inventory checksum. Create a new version rather than overwriting it.")
  }
  records <- GrCollectRecords(args, paths)
  frames <- lapply(records, function(record) {
    arrow::read_parquet(record$path)
  })
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  GrAssertMergedFrame(frame, args, paths)
  inventory_checksum <- GrInventoryChecksum(records)
  analyzed <- GrAnalyze(frame, inventory_checksum, paths, source_inventory)
  staging <- paste0(paths$merged, ".staging")
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE)
  }
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  cells <- GrCells()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sub <- frame[frame$design_id == cell$design_id, , drop = FALSE]
    part_dir <- file.path(
      staging,
      paste0("source_campaign=", cell$source_campaign),
      paste0("design_id=", cell$design_id)
    )
    dir.create(part_dir, recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(sub, file.path(part_dir, "part-0.parquet"))
  }
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  WriteCsv <- function(data, name) {
    PiReplaceText(file.path(paths$tables, name), function(path) {
      utils::write.csv(data, path, row.names = FALSE)
    })
    return(invisible(NULL))
  }
  WriteCsv(analyzed$designs, "gaussian_reference_designs.csv")
  WriteCsv(analyzed$ks, "gaussian_reference_ks.csv")
  WriteCsv(analyzed$moments, "gaussian_reference_moments.csv")
  PiReplaceText(file.path(paths$tables, "gaussian_reference_batches.md"), function(path) {
    lines <- c(
      "# Gaussian-reference joint v2 batches",
      "",
      sprintf("Rows: %d", nrow(frame)),
      sprintf("Shards: %d", args$shard_count),
      sprintf("Inventory checksum: %s", inventory_checksum),
      sprintf("v4 parquet: %s", source_inventory$v4_parquet),
      sprintf("Figure 1 inventory: %s", source_inventory$f1_inventory_checksum),
      sprintf("Source failures retained: %d", sum(!frame$source_finite_ok | !frame$finite_ok)),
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
    PiStop("Could not promote the merged derived directory.")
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
      campaign = GR_CAMPAIGN,
      schema_version = GR_SCHEMA_VERSION,
      design_version = GR_DESIGN_VERSION,
      analysis_version = GR_ANALYSIS_VERSION,
      inventory_checksum = inventory_checksum,
      source_inventory = source_inventory,
      batches = inventory
    ),
    paths$inventory,
    pretty = TRUE
  )
  PiWriteJsonAtomic(
    list(
      campaign = GR_CAMPAIGN,
      schema_version = GR_SCHEMA_VERSION,
      design_version = GR_DESIGN_VERSION,
      analysis_version = GR_ANALYSIS_VERSION,
      rows = nrow(frame),
      target_reps = if (isTRUE(paths$smoke)) 12L else GR_TARGET_REPS,
      cells = as.list(table(frame$design_id)),
      inventory_checksum = inventory_checksum,
      source_inventory = source_inventory,
      source_checksums = GrCodeChecksums(
        file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
      ),
      merged_at = PiTimestamp(),
      smoke = isTRUE(paths$smoke)
    ),
    paths$completion,
    pretty = TRUE
  )
  if (!isTRUE(paths$smoke)) {
    GrAppendProgress(
      paths,
      "Gaussian-reference v2 merge complete",
      c(
        sprintf("- Merged %d derived rows.", nrow(frame)),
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
GrDummyPlotdata <- function() {
  cells <- GrCells()
  emp_rows <- list()
  ref_rows <- list()
  ks_rows <- list()
  x <- seq(-4, 5, length.out = 21L)
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    facet <- GrFacetLabel(cell, list())
    emp_rows[[i]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      facet_order = cell$facet_order,
      facet = facet,
      x = x,
      F_emp = stats::pnorm(x),
      stringsAsFactors = FALSE
    )
    ref_rows[[i]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      facet_order = cell$facet_order,
      facet = facet,
      x = x,
      F_ref = stats::pnorm(x),
      dkw_lo = pmax(stats::pnorm(x) - 0.05, 0),
      dkw_hi = pmin(stats::pnorm(x) + 0.05, 1),
      method = "dummy",
      ifault = 0L,
      stringsAsFactors = FALSE
    )
    ks_rows[[i]] <- data.frame(
      design_id = cell$design_id,
      role = cell$role,
      facet_order = cell$facet_order,
      facet = facet,
      n = cell$n,
      n_reps = 12L,
      d = 0.01,
      dkw = 0.05,
      label = "KS = 0.0100",
      stringsAsFactors = FALSE
    )
  }
  out <- list(
    emp = do.call(rbind, emp_rows),
    ref = do.call(rbind, ref_rows),
    ks = do.call(rbind, ks_rows),
    x_min = -4,
    x_max = 5,
    meta = list(campaign = GR_CAMPAIGN, inventory_checksum = "dummy", smoke = TRUE)
  )
  return(out)
}

#' Shared figure theme.
#'
#' @return ggplot2 theme.
GrTheme <- function() {
  theme <- ggplot2::theme_classic(base_family = "sans", base_size = 8)
  theme <- theme + ggplot2::theme(
    axis.line = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
    axis.ticks = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
    axis.text = ggplot2::element_text(size = 7),
    axis.title = ggplot2::element_text(size = 8),
    legend.text = ggplot2::element_text(size = 7),
    legend.title = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 7),
    strip.background = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank(),
    plot.title = ggplot2::element_blank(),
    legend.position = "top",
    legend.spacing.x = grid::unit(10, "pt")
  )
  return(theme)
}

#' Caption text from frozen plot data.
#'
#' @param plotdata Frozen plot-data list.
#' @return Character vector.
GrCaptionLines <- function(plotdata) {
  ks <- plotdata$ks
  ks <- ks[order(ks$facet_order), , drop = FALSE]
  bits <- sprintf(
    "%s %s",
    ks$role,
    formatC(ks$d, format = "g", digits = 3)
  )
  lines <- c(
    "# Figure S2. Joint Gaussian reference for the interaction Pratt estimator",
    "",
    "Quantiles of the standardized interaction Pratt estimator, plotted",
    "against standard normal quantiles and compared with the population joint",
    "Gaussian quadratic-plus-linear reference T_N from Proposition 4. Both the",
    "estimator and the reference are centered and scaled by the population",
    "mean and standard deviation of T_N; empirical moments are not substituted.",
    "The first three panels are regular-null cases with",
    "weak, moderate, and strong quadratic contributions",
    "(c0 = 0.80, 0.40, 0.20; N = 1000). The fourth panel is the Figure 1",
    "singular-null cell at N = 2000, where the linear term vanishes.",
    "Each cell uses 100,000 replicates. The dotted line is the standard",
    "normal quantile function. The black dashed curve is the Davies evaluation",
    "of the completed-square reference, inverted from its CDF. Each panel is",
    "annotated with the exact Kolmogorov distance between the empirical",
    "distribution and that reference, computed from all replicates.",
    "This figure validates the joint reference law, not the Lugannani-Rice",
    "saddlepoint approximation to that law.",
    "",
    paste0("Annotated Kolmogorov distances: ", paste(bits, collapse = "; "), "."),
    ""
  )
  return(lines)
}

#' Invert frozen CDF curves onto a common normal-quantile grid.
#'
#' @param emp Empirical step coordinates.
#' @param ref Davies reference grid.
#' @param n_prob Number of probabilities.
#' @return Data frame with normal, empirical, and reference quantiles.
GrQqCurves <- function(emp, ref, n_prob = 401L) {
  probs <- seq(0.001, 0.999, length.out = n_prob)
  normal <- stats::qnorm(probs)
  design_ids <- unique(as.character(emp$design_id))
  rows <- list()
  for (design_id in design_ids) {
    one_emp <- emp[emp$design_id == design_id, , drop = FALSE]
    one_ref <- ref[ref$design_id == design_id, , drop = FALSE]
    one_emp <- one_emp[order(one_emp$F_emp, one_emp$x), , drop = FALSE]
    one_ref <- one_ref[order(one_ref$F_ref, one_ref$x), , drop = FALSE]
    if (nrow(one_emp) < 2L || nrow(one_ref) < 2L) {
      PiStop(paste0("Quantile curves require a CDF grid for ", design_id))
    }
    empirical <- stats::approx(
      x = one_emp$F_emp,
      y = one_emp$x,
      xout = probs,
      rule = 2,
      ties = "ordered"
    )$y
    reference <- stats::approx(
      x = one_ref$F_ref,
      y = one_ref$x,
      xout = probs,
      rule = 2,
      ties = "ordered"
    )$y
    rows[[design_id]] <- data.frame(
      design_id = one_emp$design_id[[1L]],
      role = one_emp$role[[1L]],
      facet_order = one_emp$facet_order[[1L]],
      facet = one_emp$facet[[1L]],
      normal = normal,
      empirical = empirical,
      reference = reference,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

#' Draw the 2-by-2 normal-quantile figure from frozen plot data.
#'
#' @param paths Path list.
#' @return Invisible NULL.
GrPlot <- function(paths) {
  rds_path <- paths$plotdata
  if (!file.exists(rds_path)) {
    PiStop("gaussian_reference_plotdata.rds is missing. Run --mode merge first.")
  }
  plotdata <- readRDS(rds_path)
  if (file.exists(paths$completion) && !identical(as.character(plotdata$meta$inventory_checksum), "dummy")) {
    completion <- PiReadJson(paths$completion)
    if (!identical(
      as.character(plotdata$meta$inventory_checksum),
      as.character(completion$inventory_checksum)
    )) {
      PiStop("Plot-data inventory checksum disagrees with the frozen merge.")
    }
  }
  emp <- GrAssignFacets(plotdata$emp)
  ref <- GrAssignFacets(plotdata$ref)
  ks <- GrAssignFacets(plotdata$ks)
  facet_levels <- unique(emp$facet[order(emp$facet_order)])
  emp$facet <- factor(emp$facet, levels = facet_levels)
  ref$facet <- factor(ref$facet, levels = facet_levels)
  ks$facet <- factor(ks$facet, levels = facet_levels)
  qq <- GrQqCurves(emp, ref)
  qq$facet <- factor(qq$facet, levels = facet_levels)
  series <- c("Empirical", "Joint reference", "Normal")
  y_span <- range(c(qq$empirical, qq$reference, qq$normal), na.rm = TRUE)
  x_span <- range(qq$normal, na.rm = TRUE)
  pad_y <- 0.04 * diff(y_span)
  pad_x <- 0.04 * diff(x_span)
  figure <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = qq,
      ggplot2::aes(
        x = normal,
        y = normal,
        colour = "Normal",
        linetype = "Normal"
      ),
      linewidth = 0.4
    ) +
    ggplot2::geom_line(
      data = qq,
      ggplot2::aes(
        x = normal,
        y = reference,
        colour = "Joint reference",
        linetype = "Joint reference"
      ),
      linewidth = 0.45
    ) +
    ggplot2::geom_line(
      data = qq,
      ggplot2::aes(
        x = normal,
        y = empirical,
        colour = "Empirical",
        linetype = "Empirical"
      ),
      linewidth = 0.4
    ) +
    ggplot2::geom_label(
      data = ks,
      ggplot2::aes(x = -Inf, y = Inf, label = label),
      hjust = -0.08,
      vjust = 1.15,
      size = 2.3,
      linewidth = 0,
      label.padding = ggplot2::unit(1.2, "pt"),
      fill = "white",
      colour = "grey20",
      inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~facet, nrow = 2, ncol = 2, labeller = ggplot2::label_parsed) +
    ggplot2::scale_colour_manual(
      name = NULL,
      values = c(
        Empirical = GR_COLOR,
        "Joint reference" = "black",
        Normal = "grey55"
      ),
      breaks = series
    ) +
    ggplot2::scale_linetype_manual(
      name = NULL,
      values = c(
        Empirical = "solid",
        "Joint reference" = "dashed",
        Normal = "dotted"
      ),
      breaks = series
    ) +
    ggplot2::coord_cartesian(
      xlim = c(x_span[[1L]] - pad_x, x_span[[2L]] + pad_x),
      ylim = c(y_span[[1L]] - pad_y, y_span[[2L]] + pad_y)
    ) +
    ggplot2::labs(
      x = "Standard normal quantile",
      y = "Standardized Pratt quantile"
    ) +
    GrTheme()
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure4.pdf")
  device <- grDevices::pdf
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    width = 183 / 25.4,
    height = 130 / 25.4,
    units = "in",
    device = device
  )
  writeLines(
    GrCaptionLines(plotdata),
    file.path(paths$figures, "gaussian_reference_validation_caption.md")
  )
  if (!isTRUE(paths$smoke)) {
    GrAppendProgress(
      paths,
      "Gaussian-reference v2 plot written",
      c(
        paste0("- PDF: ", pdf_path),
        paste0("- Inventory checksum: ", plotdata$meta$inventory_checksum)
      )
    )
  }
  message("Wrote ", pdf_path)
  return(invisible(NULL))
}
