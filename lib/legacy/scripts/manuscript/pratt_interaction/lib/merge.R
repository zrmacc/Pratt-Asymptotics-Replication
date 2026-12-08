# Purpose: Validate shards, freeze the analysis dataset, and build plot data.

#' 95% Wilson interval for a binomial count.
#'
#' @param successes Number of rejections.
#' @param trials Number of finite tests.
#' @return Named numeric vector with lcl and ucl.
PiWilsonInterval <- function(successes, trials) {
  z <- stats::qnorm(0.975)
  phat <- successes / trials
  den <- 1 + z^2 / trials
  center <- (phat + z^2 / (2 * trials)) / den
  half <- z * sqrt(phat * (1 - phat) / trials + z^2 / (4 * trials^2)) / den
  out <- c(lcl = center - half, ucl = center + half)
  return(out)
}

#' Moments, quantiles, and rejection rates for one cell.
#'
#' @param cell_frame Rows for one design and sample size.
#' @return One-row data frame.
PiSummarizeCell <- function(cell_frame) {
  finite <- cell_frame$finite_ok & is.finite(cell_frame$z_pratt)
  z <- cell_frame$z_pratt[finite]
  n_z <- length(z)
  if (n_z < 2L) {
    PiStop("Fewer than two finite Pratt Z values in a cell.")
  }
  center <- z - mean(z)
  m2 <- mean(center^2)
  m3 <- mean(center^3)
  m4 <- mean(center^4)
  variance <- sum(center^2) / (n_z - 1)
  se_mean <- sqrt(variance / n_z)
  zcrit <- stats::qnorm(0.975)
  probs <- c(0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 0.999)
  quantiles <- stats::quantile(z, probs = probs, type = 8, names = FALSE)
  p_ols <- 2 * stats::pnorm(-abs(cell_frame$wald_ols))
  alphas <- c(0.05, 0.01, 0.001)
  pratt_bits <- lapply(alphas, function(alpha) {
    keep <- cell_frame$finite_ok & is.finite(cell_frame$p_pratt)
    k <- sum(cell_frame$p_pratt[keep] <= alpha)
    interval <- PiWilsonInterval(k, sum(keep))
    bit <- c(k / sum(keep), interval[["lcl"]], interval[["ucl"]])
    return(bit)
  })
  ols_bits <- lapply(alphas, function(alpha) {
    keep <- cell_frame$finite_ok & is.finite(p_ols)
    k <- sum(p_ols[keep] <= alpha)
    interval <- PiWilsonInterval(k, sum(keep))
    bit <- c(k / sum(keep), interval[["lcl"]], interval[["ucl"]])
    return(bit)
  })
  summary_row <- data.frame(
    design_id = cell_frame$design_id[[1L]],
    role = cell_frame$role[[1L]],
    n = as.integer(cell_frame$n[[1L]]),
    n_reps = nrow(cell_frame),
    n_fail = sum(!cell_frame$finite_ok | !cell_frame$converged),
    mean_z = mean(z),
    mean_z_lcl = mean(z) - zcrit * se_mean,
    mean_z_ucl = mean(z) + zcrit * se_mean,
    var_z = variance,
    skew_z = m3 / m2^1.5,
    excess_kurtosis_z = m4 / m2^2 - 3,
    q_0001 = quantiles[[1L]],
    q_0010 = quantiles[[2L]],
    q_0050 = quantiles[[3L]],
    q_0500 = quantiles[[4L]],
    q_0950 = quantiles[[5L]],
    q_0990 = quantiles[[6L]],
    q_0999 = quantiles[[7L]],
    pratt_reject_0_05 = pratt_bits[[1L]][[1L]],
    pratt_lcl_0_05 = pratt_bits[[1L]][[2L]],
    pratt_ucl_0_05 = pratt_bits[[1L]][[3L]],
    pratt_reject_0_01 = pratt_bits[[2L]][[1L]],
    pratt_lcl_0_01 = pratt_bits[[2L]][[2L]],
    pratt_ucl_0_01 = pratt_bits[[2L]][[3L]],
    pratt_reject_0_001 = pratt_bits[[3L]][[1L]],
    pratt_lcl_0_001 = pratt_bits[[3L]][[2L]],
    pratt_ucl_0_001 = pratt_bits[[3L]][[3L]],
    ols_reject_0_05 = ols_bits[[1L]][[1L]],
    ols_lcl_0_05 = ols_bits[[1L]][[2L]],
    ols_ucl_0_05 = ols_bits[[1L]][[3L]],
    ols_reject_0_01 = ols_bits[[2L]][[1L]],
    ols_lcl_0_01 = ols_bits[[2L]][[2L]],
    ols_ucl_0_01 = ols_bits[[2L]][[3L]],
    ols_reject_0_001 = ols_bits[[3L]][[1L]],
    ols_lcl_0_001 = ols_bits[[3L]][[2L]],
    ols_ucl_0_001 = ols_bits[[3L]][[3L]],
    stringsAsFactors = FALSE
  )
  return(summary_row)
}

#' Type-8 quantile curve for one cell.
#'
#' @param cell_frame Rows for one cell.
#' @return Data frame on the fixed probability grid.
PiQuantileCurve <- function(cell_frame) {
  z <- cell_frame$z_pratt[cell_frame$finite_ok & is.finite(cell_frame$z_pratt)]
  probs <- seq(0.0005, 0.9995, length.out = 2000L)
  empirical <- stats::quantile(z, probs = probs, type = 8, names = FALSE)
  curve <- data.frame(
    probability = probs,
    empirical = as.numeric(empirical),
    normal = stats::qnorm(probs),
    design_id = cell_frame$design_id[[1L]],
    n = as.integer(cell_frame$n[[1L]]),
    stringsAsFactors = FALSE
  )
  return(curve)
}

#' Kernel density on the common display grid.
#'
#' @param cell_frame Rows for one cell.
#' @param xlim Display limits.
#' @return Data frame of ordinates.
PiDensityCurve <- function(cell_frame, xlim) {
  z <- cell_frame$z_pratt[cell_frame$finite_ok & is.finite(cell_frame$z_pratt)]
  dens <- stats::density(
    z,
    bw = "nrd0",
    adjust = 1,
    cut = 0,
    n = 512L,
    from = xlim[[1L]],
    to = xlim[[2L]],
    na.rm = TRUE
  )
  curve <- data.frame(
    x = dens$x,
    density = dens$y,
    normal_density = stats::dnorm(dens$x),
    design_id = cell_frame$design_id[[1L]],
    n = as.integer(cell_frame$n[[1L]]),
    stringsAsFactors = FALSE
  )
  return(curve)
}

#' Display limits and counts outside those limits.
#'
#' @param frame All replicate rows.
#' @return List with xlim and a count data frame.
PiDisplayRange <- function(frame) {
  cells <- split(frame, list(frame$design_id, frame$n), drop = TRUE)
  quantiles <- lapply(cells, function(cell) {
    z <- cell$z_pratt[is.finite(cell$z_pratt)]
    qs <- stats::quantile(z, probs = c(0.001, 0.999), type = 8, names = FALSE)
    return(as.numeric(qs))
  })
  lows <- vapply(quantiles, function(qs) qs[[1L]], numeric(1))
  highs <- vapply(quantiles, function(qs) qs[[2L]], numeric(1))
  xlim <- c(min(c(lows, -4)), max(c(highs, 4)))
  counts <- lapply(cells, function(cell) {
    z <- cell$z_pratt[is.finite(cell$z_pratt)]
    count <- data.frame(
      design_id = cell$design_id[[1L]],
      n = as.integer(cell$n[[1L]]),
      n_below = sum(z < xlim[[1L]]),
      n_above = sum(z > xlim[[2L]]),
      stringsAsFactors = FALSE
    )
    return(count)
  })
  out <- list(
    xlim = xlim,
    outside = do.call(rbind, counts)
  )
  rownames(out$outside) <- NULL
  return(out)
}

#' Build the reduced plot-data object.
#'
#' @param frame All replicate rows.
#' @param summary_frame Cell summaries.
#' @param inventory_checksum Source inventory checksum.
#' @return Named list stored as figure1_plotdata.rds.
PiBuildPlotData <- function(
    frame,
    summary_frame,
    inventory_checksum
) {
  display <- PiDisplayRange(frame)
  pieces <- split(frame, list(frame$design_id, frame$n), drop = TRUE)
  qq <- do.call(rbind, lapply(pieces, PiQuantileCurve))
  density <- do.call(rbind, lapply(pieces, function(cell) {
    PiDensityCurve(cell, display$xlim)
  }))
  rownames(qq) <- NULL
  rownames(density) <- NULL
  meta <- list(
    display_xlim = display$xlim,
    n_outside = display$outside,
    labels = list(
      first_order = "Regular null",
      second_order = "Singular null",
      first_order_color = "#0072B2",
      second_order_color = "#D55E00"
    ),
    inventory_checksum = inventory_checksum,
    analysis_version = PI_ANALYSIS_VERSION,
    created_at = PiTimestamp()
  )
  plotdata <- list(
    qq = qq,
    density = density,
    summary = summary_frame,
    meta = meta
  )
  return(plotdata)
}

#' Path relative to the development root.
#'
#' @param path Absolute path.
#' @param root Development root.
#' @return Relative path.
PiRelativePath <- function(path, root) {
  full <- normalizePath(path, mustWork = TRUE)
  base <- normalizePath(root, mustWork = TRUE)
  rel <- substring(full, nchar(base) + 2L)
  return(rel)
}

#' Canonical checksum of the source-batch inventory.
#'
#' @param inventory Inventory list.
#' @return SHA-256 hex string.
PiInventoryChecksum <- function(inventory) {
  json <- jsonlite::toJSON(
    inventory,
    auto_unbox = TRUE,
    pretty = FALSE,
    digits = NA,
    null = "null"
  )
  hash <- digest::digest(json, algo = "sha256", serialize = FALSE)
  return(hash)
}

#' Load and validate every production batch.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return List with frame, records, and inventory.
PiLoadProduction <- function(args, paths) {
  records <- list()
  problems <- character()
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    if (!dir.exists(shard_dir)) {
      PiStop(paste0("Missing shard directory ", shard_dir))
    }
    shard_records <- PiScanShard(shard_dir, read_ids = TRUE)
    if (length(shard_records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified batches."))
    }
    for (record in shard_records) {
      if (!identical(record$run_label, "production")) {
        problems <- c(problems, paste0("Rejected ", record$path))
      }
      if (startsWith(basename(record$path), "smoke_")) {
        problems <- c(problems, paste0("Rejected smoke file ", record$path))
      }
      if (!identical(record$master_seed, as.integer(args$seed))) {
        problems <- c(problems, paste0("Seed mismatch in ", record$path))
      }
      if (!identical(record$target_reps, as.integer(args$target_reps))) {
        problems <- c(problems, paste0("Target mismatch in ", record$path))
      }
      if (!identical(record$shard_id, as.integer(shard_id))) {
        problems <- c(problems, paste0("Shard mismatch in ", record$path))
      }
    }
    records <- c(records, shard_records)
  }
  if (length(problems) > 0L) {
    PiStop(paste(problems, collapse = "\n"))
  }
  present <- sort(unique(vapply(records, function(record) record$shard_id, integer(1))))
  if (!identical(present, seq_len(args$shard_count))) {
    PiStop("Merge requires shard IDs 1 through 6.")
  }
  files <- vapply(records, function(record) record$path, character(1))
  frame <- as.data.frame(arrow::open_dataset(files, format = "parquet"))
  missing_cols <- setdiff(PiResultColumns(), names(frame))
  if (length(missing_cols) > 0L) {
    PiStop(paste0(
      "Merged rows are missing columns: ",
      paste(missing_cols, collapse = ", ")
    ))
  }
  frame$finite_ok <- as.logical(frame$finite_ok)
  frame$converged <- as.logical(frame$converged)
  frame$run_label <- as.character(frame$run_label)
  frame$seed <- as.character(frame$seed)
  frame$design_id <- as.character(frame$design_id)
  if (any(frame$run_label != "production")) {
    PiStop("Merged rows include a non-production run label.")
  }
  cells <- PiCells(PiProductionSampleSizes())
  for (i in seq_len(nrow(cells))) {
    keep <- frame$design_id == cells$design_id[[i]] &
      as.integer(frame$n) == as.integer(cells$n[[i]])
    ids <- as.integer(frame$replicate_id[keep])
    expected <- seq_len(args$target_reps)
    if (length(ids) != length(expected) || anyDuplicated(ids) > 0L || !setequal(ids, expected)) {
      PiStop(paste0(
        "Replicate IDs are not exactly 1 through ",
        args$target_reps,
        " for ",
        cells$design_id[[i]],
        " n=",
        cells$n[[i]],
        "."
      ))
    }
  }
  n_fail <- sum(!frame$finite_ok | !frame$converged)
  if (n_fail > 0L) {
    PiStop(paste0(
      n_fail,
      " replicates have a non-finite standard error or failed to converge. ",
      "Investigate them before merging."
    ))
  }
  PiAuditSeeds(frame, args$seed)
  inventory <- lapply(records, function(record) {
    item <- list(
      path = PiRelativePath(record$path, paths$dev_root),
      sha256 = as.character(record$manifest$sha256),
      shard_id = record$shard_id,
      design_id = record$design_id,
      n = record$n,
      batch_id = record$batch_id,
      row_count = length(record$replicate_ids)
    )
    return(item)
  })
  inventory <- inventory[order(vapply(inventory, function(item) item$path, character(1)))]
  out <- list(frame = frame, records = records, inventory = inventory)
  return(out)
}

#' Recompute seeds for a sample of rows from every shard.
#'
#' @param frame Merged replicates.
#' @param master_seed Master seed.
#' @return Invisible NULL. Stops on disagreement.
PiAuditSeeds <- function(frame, master_seed) {
  for (shard_id in sort(unique(as.integer(frame$shard_id)))) {
    sub <- frame[as.integer(frame$shard_id) == shard_id, , drop = FALSE]
    positions <- unique(as.integer(stats::quantile(
      seq_len(nrow(sub)),
      probs = c(0.1, 0.5, 0.9),
      type = 1,
      names = FALSE
    )))
    for (pos in positions) {
      row <- sub[pos, , drop = FALSE]
      stream <- PiReplicateStream(
        master_seed,
        PI_CAMPAIGN,
        row$design_id,
        row$n,
        row$replicate_id
      )
      label <- PiSeedLabel(stream)
      if (!identical(label, as.character(row$seed))) {
        PiStop(paste0(
          "Recomputed seed does not match shard ",
          shard_id,
          " replicate ",
          row$replicate_id,
          " design ",
          row$design_id,
          " n=",
          row$n,
          "."
        ))
      }
    }
  }
  return(invisible(NULL))
}

#' Markdown inventory of source batches.
#'
#' @param inventory Inventory list.
#' @param checksum Inventory checksum.
#' @return Character vector of lines.
PiBatchMarkdown <- function(inventory, checksum) {
  lines <- c(
    "# Figure 1 batches",
    "",
    paste0("Inventory checksum: `", checksum, "`"),
    "",
    "| Shard | Design | N | Batch | Rows | SHA-256 |",
    "|---:|---|---:|---:|---:|---|"
  )
  for (item in inventory) {
    lines <- c(lines, sprintf(
      "| %d | %s | %d | %d | %d | `%s` |",
      item$shard_id,
      item$design_id,
      item$n,
      item$batch_id,
      item$row_count,
      item$sha256
    ))
  }
  lines <- c(lines, "")
  return(lines)
}

#' Validate a staged dataset, then promote it.
#'
#' @param frame Replicate rows.
#' @param staging Staging directory.
#' @param target_reps Target replicates per cell.
#' @return Invisible NULL.
PiPromoteDataset <- function(
    frame,
    staging,
    target_reps
) {
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE, force = TRUE)
  }
  dir.create(dirname(staging), recursive = TRUE, showWarnings = FALSE)
  arrow::write_dataset(
    dataset = frame,
    path = staging,
    format = "parquet",
    partitioning = c("design_id", "n")
  )
  staged <- as.data.frame(arrow::open_dataset(staging, format = "parquet"))
  cells <- PiCells(PiProductionSampleSizes())
  if (nrow(staged) != nrow(frame)) {
    PiStop("Staged dataset row count does not match the merged frame.")
  }
  for (i in seq_len(nrow(cells))) {
    keep <- staged$design_id == cells$design_id[[i]] &
      as.integer(staged$n) == as.integer(cells$n[[i]])
    ids <- as.integer(staged$replicate_id[keep])
    if (!setequal(ids, seq_len(target_reps)) || anyDuplicated(ids) > 0L) {
      PiStop("Staged dataset failed the replicate-ID check.")
    }
  }
  return(invisible(NULL))
}

#' Move a validated staging directory onto the final path.
#'
#' @param staging Staging directory.
#' @param final Final directory.
#' @return Invisible NULL.
PiRenameStaging <- function(staging, final) {
  if (dir.exists(final)) {
    PiStop(paste0("Refusing to replace existing dataset ", final))
  }
  if (!file.rename(staging, final)) {
    PiStop(paste0("Could not promote staged dataset to ", final))
  }
  return(invisible(NULL))
}

#' Replace a file by writing a temporary copy and renaming it.
#'
#' @param path Final path.
#' @param writer Function of one path that writes the temporary file.
#' @return Invisible NULL.
PiReplaceText <- function(path, writer) {
  tmp <- paste0(path, ".tmp")
  writer(tmp)
  if (file.exists(path)) {
    file.remove(path)
  }
  if (!file.rename(tmp, path)) {
    PiStop(paste0("Could not replace ", path))
  }
  return(invisible(NULL))
}

#' Merge six shards into the frozen Figure 1 dataset.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
PiMerge <- function(args, paths) {
  loaded <- PiLoadProduction(args, paths)
  checksum <- PiInventoryChecksum(loaded$inventory)
  final_dir <- file.path(paths$sim, "merged", "replicates_v2")
  completion_path <- file.path(final_dir, "completion.json")
  if (file.exists(completion_path)) {
    existing <- PiReadJson(completion_path)
    if (identical(as.character(existing$inventory_checksum), checksum)) {
      message(
        "Existing merge matches the source inventory checksum. Leaving it unchanged."
      )
      return(invisible(NULL))
    }
    PiStop(paste0(
      "A completed merge exists with a different inventory checksum. ",
      "Write an explicit new version instead of overwriting ",
      final_dir,
      "."
    ))
  }
  pieces <- split(
    loaded$frame,
    list(loaded$frame$design_id, loaded$frame$n),
    drop = TRUE
  )
  summary_frame <- do.call(rbind, lapply(pieces, PiSummarizeCell))
  rownames(summary_frame) <- NULL
  summary_frame <- summary_frame[order(summary_frame$design_id, summary_frame$n), , drop = FALSE]
  plotdata <- PiBuildPlotData(loaded$frame, summary_frame, checksum)
  staging <- file.path(paths$sim, "merged", "replicates_v2_staging")
  PiPromoteDataset(
    loaded$frame,
    staging,
    args$target_reps
  )
  inventory_payload <- list(
    campaign = PI_CAMPAIGN,
    files = loaded$inventory
  )
  PiWriteJsonAtomic(
    inventory_payload,
    file.path(staging, "inventory.json"),
    pretty = TRUE
  )
  counts <- lapply(seq_len(nrow(summary_frame)), function(i) {
    item <- list(
      design_id = summary_frame$design_id[[i]],
      n = as.integer(summary_frame$n[[i]]),
      n_reps = as.integer(summary_frame$n_reps[[i]]),
      n_fail = as.integer(summary_frame$n_fail[[i]])
    )
    return(item)
  })
  completion <- list(
    schema_version = PI_SCHEMA_VERSION,
    design_version = PI_DESIGN_VERSION,
    analysis_version = PI_ANALYSIS_VERSION,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(args$target_reps),
    row_count = nrow(loaded$frame),
    cells = counts,
    created_at = PiTimestamp(),
    inventory_checksum = checksum
  )
  PiWriteJsonAtomic(
    completion,
    file.path(staging, "completion.json"),
    pretty = TRUE
  )
  PiRenameStaging(staging, final_dir)
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  PiReplaceText(
    file.path(paths$tables, "figure1_summary.csv"),
    function(path) {
      utils::write.csv(summary_frame, path, row.names = FALSE)
    }
  )
  PiReplaceText(
    file.path(paths$tables, "figure1_batches.md"),
    function(path) {
      writeLines(PiBatchMarkdown(loaded$inventory, checksum), path)
    }
  )
  PiReplaceText(
    file.path(paths$tables, "figure1_plotdata.rds"),
    function(path) {
      saveRDS(plotdata, path)
    }
  )
  PiAppendProgress(
    paths$log,
    paste0(
      "COMPLETE rows=",
      nrow(loaded$frame),
      " inventory_sha256=",
      checksum,
      " dataset=",
      final_dir,
      " summary=",
      file.path(paths$tables, "figure1_summary.csv"),
      " plotdata=",
      file.path(paths$tables, "figure1_plotdata.rds")
    )
  )
  message("Merge complete. Inventory checksum ", checksum)
  return(invisible(NULL))
}
