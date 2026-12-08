# Simulate, summarize, and plot noncentrality parameter differences for Figure S2.

F2_CAMPAIGN <- "figure2_pitman_ncp"
F2_SCHEMA_VERSION <- "1.0.0"
F2_DESIGN_VERSION <- "2026-09-21-02"
F2_ANALYSIS_VERSION <- "2"
F2_GRID_VERSION <- "2"
F2_ETA <- 2

#' Analysis paths for Figure S2.
#'
#' @param dev_root Development directory.
#' @return Named list of absolute paths.
F2Paths <- function(dev_root) {
  out <- list(
    dev_root = dev_root,
    sim = file.path(
      dev_root,
      "simulations",
      "manuscript",
      "pratt_interaction",
      "figure2_pitman_ncp"
    ),
    smoke_sim = file.path(
      dev_root,
      "simulations",
      "manuscript",
      "pratt_interaction",
      "figure2_pitman_ncp_smoke"
    ),
    log = file.path(
      dev_root,
      "logs",
      "manuscript",
      "pratt_interaction",
      "figure2_pitman_ncp"
    ),
    smoke_log = file.path(
      dev_root,
      "logs",
      "manuscript",
      "pratt_interaction",
      "figure2_pitman_ncp_smoke"
    ),
    tables = file.path(
      dev_root,
      "tables",
      "manuscript",
      "pratt_interaction"
    ),
    figures = file.path(
      dev_root,
      "figures",
      "manuscript",
      "pratt_interaction"
    )
  )
  return(out)
}

#' Require the Figure 2 packages.
#'
#' @return Invisible NULL.
F2AssertPackages <- function() {
  required <- c("arrow", "jsonlite", "digest", "ggplot2", "parallel")
  present <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
  missing <- required[!present]
  if (length(missing) > 0L) {
    PiStop(paste0(
      "Missing required packages: ",
      paste(missing, collapse = ", "),
      ". Install them before launching. ",
      "Workers must not install packages during a run."
    ))
  }
  return(invisible(NULL))
}

#' Sample sizes for the Figure S2 simulation.
#'
#' @return Integer vector.
F2SampleSizes <- function() {
  sizes <- c(100L, 200L, 400L, 800L, 1600L, 3200L, 6400L, 12800L, 25600L, 51200L)
  return(sizes)
}

#' Production null-covariance values.
#'
#' @return Numeric vector.
F2C0Values <- function() {
  values <- c(0.25, 0.50, 1.00)
  return(values)
}

#' Design ID for one null covariance.
#'
#' @param c0 Null covariance.
#' @return Character ID.
F2DesignId <- function(c0) {
  design_id <- paste0("c0_", format(c0, nsmall = 2, trim = TRUE))
  return(design_id)
}

#' Figure 2 cells.
#'
#' @param sample_sizes Integer sample sizes.
#' @param c0_values Null covariances.
#' @return Data frame.
F2Cells <- function(sample_sizes, c0_values) {
  pieces <- lapply(c0_values, function(c0) {
    rows <- lapply(sample_sizes, function(n_val) {
      n_val <- as.integer(n_val)
      beta_ab <- F2_ETA / sqrt(n_val)
      row <- data.frame(
        design_id = F2DesignId(c0),
        role = paste0("c0=", format(c0, nsmall = 2, trim = TRUE)),
        c0 = c0,
        n = n_val,
        eta = F2_ETA,
        beta_a = c0 / 2,
        beta_b = c0 / 2,
        beta_ab = beta_ab,
        stringsAsFactors = FALSE
      )
      return(row)
    })
    return(do.call(rbind, rows))
  })
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  return(out)
}

#' Check local coefficients, c0, and the theoretical NCP.
#'
#' @param cells Cell data frame.
#' @return Invisible NULL.
F2CheckDesign <- function(cells) {
  PiCheckPopulation()
  sigma <- PiPopulationSigma()
  inverse_ab <- solve(sigma)[3, 3]
  if (abs(inverse_ab - 1) > 1e-8) {
    PiStop("Figure 2 check failed: the AB inverse entry is not 1.")
  }
  ncp <- F2_ETA^2 / (1 * inverse_ab)
  if (abs(ncp - 4) > 1e-8) {
    PiStop("Figure 2 check failed: the theoretical NCP is not 4.")
  }
  for (i in seq_len(nrow(cells))) {
    c0_hat <- cells$beta_a[[i]] + cells$beta_b[[i]]
    local <- F2_ETA / sqrt(cells$n[[i]])
    if (abs(c0_hat - cells$c0[[i]]) > 1e-8) {
      PiStop(paste0("Figure 2 check failed: c0 mismatch for ", cells$design_id[[i]]))
    }
    if (abs(cells$beta_ab[[i]] - local) > 1e-8) {
      PiStop(paste0(
        "Figure 2 check failed: local coefficient mismatch at n=",
        cells$n[[i]]
      ))
    }
  }
  message("Figure 2 design checks ok: c0, local coefficient 2/sqrt(N), and NCP 4.")
  return(invisible(NULL))
}

#' Column names for a Figure 2 replicate.
#'
#' @return Character vector.
F2ResultColumns <- function() {
  columns <- c(
    "campaign", "design_id", "c0", "n", "eta", "beta_ab_n",
    "mu_a", "mu_b", "var_a", "var_b", "var_eps",
    "beta_a", "beta_b", "beta_ab",
    "replicate_id", "shard_id", "seed", "schema_version", "design_version",
    "run_label",
    "kappa_ab", "se_if", "w_kappa",
    "beta_ab_hat", "se_ols", "w_beta",
    "w_diff",
    "finite_ok", "converged"
  )
  return(columns)
}

#' Empty Figure 2 result frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
F2EmptyFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(F2_CAMPAIGN, n_rows),
    design_id = rep(NA_character_, n_rows),
    c0 = rep(NA_real_, n_rows),
    n = rep(NA_integer_, n_rows),
    eta = rep(F2_ETA, n_rows),
    beta_ab_n = rep(NA_real_, n_rows),
    mu_a = rep(1, n_rows),
    mu_b = rep(1, n_rows),
    var_a = rep(1, n_rows),
    var_b = rep(1, n_rows),
    var_eps = rep(1, n_rows),
    beta_a = rep(NA_real_, n_rows),
    beta_b = rep(NA_real_, n_rows),
    beta_ab = rep(NA_real_, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    seed = rep(NA_character_, n_rows),
    schema_version = rep(F2_SCHEMA_VERSION, n_rows),
    design_version = rep(F2_DESIGN_VERSION, n_rows),
    run_label = rep(NA_character_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    se_if = rep(NA_real_, n_rows),
    w_kappa = rep(NA_real_, n_rows),
    beta_ab_hat = rep(NA_real_, n_rows),
    se_ols = rep(NA_real_, n_rows),
    w_beta = rep(NA_real_, n_rows),
    w_diff = rep(NA_real_, n_rows),
    finite_ok = rep(FALSE, n_rows),
    converged = rep(FALSE, n_rows),
    stringsAsFactors = FALSE
  )
  frame <- frame[, F2ResultColumns(), drop = FALSE]
  return(frame)
}

#' Fill one Figure 2 row from a paired fit.
#'
#' @param frame Result frame.
#' @param row_index Row index.
#' @param cell One-row cell.
#' @param replicate_id Replicate ID.
#' @param shard_id Shard ID.
#' @param seed_label Seed label.
#' @param run_label Run label.
#' @param estimates Estimate list from PiSimulateOne.
#' @return Updated frame.
F2FillRow <- function(
    frame,
    row_index,
    cell,
    replicate_id,
    shard_id,
    seed_label,
    run_label,
    estimates
) {
  w_kappa <- estimates$wald_pratt
  w_beta <- estimates$wald_ols^2
  frame$design_id[[row_index]] <- cell$design_id
  frame$c0[[row_index]] <- cell$c0
  frame$n[[row_index]] <- as.integer(cell$n)
  frame$beta_ab_n[[row_index]] <- cell$beta_ab
  frame$beta_a[[row_index]] <- cell$beta_a
  frame$beta_b[[row_index]] <- cell$beta_b
  frame$beta_ab[[row_index]] <- cell$beta_ab
  frame$replicate_id[[row_index]] <- as.integer(replicate_id)
  frame$shard_id[[row_index]] <- as.integer(shard_id)
  frame$seed[[row_index]] <- seed_label
  frame$run_label[[row_index]] <- run_label
  frame$kappa_ab[[row_index]] <- estimates$kappa_ab
  frame$se_if[[row_index]] <- estimates$se_if
  frame$w_kappa[[row_index]] <- w_kappa
  frame$beta_ab_hat[[row_index]] <- estimates$beta_ab_hat
  frame$se_ols[[row_index]] <- estimates$se_ols
  frame$w_beta[[row_index]] <- w_beta
  frame$w_diff[[row_index]] <- w_kappa - w_beta
  frame$finite_ok[[row_index]] <- isTRUE(estimates$finite_ok) &&
    is.finite(w_kappa) &&
    is.finite(w_beta)
  frame$converged[[row_index]] <- isTRUE(estimates$converged)
  return(frame)
}

#' Run configuration for production or smoke.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param smoke Logical smoke run.
#' @return Named list.
F2RunConfig <- function(args, paths, smoke) {
  if (isTRUE(smoke)) {
    config <- list(
      sample_sizes = c(100L, 200L),
      c0_values = c(0.25, 1),
      target_reps = 12L,
      batch_size = 1L,
      run_label = "smoke",
      sim_root = paths$smoke_sim,
      log_root = paths$smoke_log
    )
  } else {
    config <- list(
      sample_sizes = F2SampleSizes(),
      c0_values = F2C0Values(),
      target_reps = as.integer(args$target_reps),
      batch_size = as.integer(args$batch_size),
      run_label = "production",
      sim_root = paths$sim,
      log_root = paths$log
    )
  }
  config$smoke_cap <- PiSmokeCap(smoke)
  return(config)
}

#' Whether a Figure 2 shard has every owned replicate.
#'
#' @param records Batch records.
#' @param cells Cell data frame.
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @param target_reps Target replicates per cell.
#' @return Logical.
F2ShardComplete <- function(
    records,
    cells,
    shard_id,
    shard_count,
    target_reps
) {
  for (i in seq_len(nrow(cells))) {
    done <- PiCompletedIds(records, cells$design_id[[i]], cells$n[[i]])
    owned <- PiOwnedReplicateIds(target_reps, shard_id, shard_count)
    if (!setequal(done, owned)) {
      return(FALSE)
    }
  }
  return(TRUE)
}

#' Write one Figure 2 batch and refresh the checkpoint.
#'
#' @param frame Result frame.
#' @param cell One-row cell.
#' @param batch_id Batch number.
#' @param failure_count Failures in the batch.
#' @param started_at Start timestamp.
#' @param records Existing records.
#' @param shard_dir Shard directory.
#' @param log_path Shard log.
#' @param config Run configuration.
#' @param args Parsed arguments.
#' @param runtime Runtime metadata.
#' @param cells Full cell grid.
#' @return Updated records.
F2PersistBatch <- function(
    frame,
    cell,
    batch_id,
    failure_count,
    started_at,
    records,
    shard_dir,
    log_path,
    config,
    args,
    runtime,
    cells
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, config$run_label)
  )
  manifest <- list(
    campaign = F2_CAMPAIGN,
    invocation = list(
      mode = args$mode,
      shard_id = args$shard_id,
      shard_count = args$shard_count,
      target_reps = config$target_reps,
      batch_size = config$batch_size,
      seed = args$seed,
      cores = args$cores
    ),
    started_at = started_at,
    finished_at = NA_character_,
    row_count = nrow(frame),
    replicate_id_first = min(frame$replicate_id),
    replicate_id_last = max(frame$replicate_id),
    replicate_ids = as.integer(frame$replicate_id),
    schema_version = F2_SCHEMA_VERSION,
    design_version = F2_DESIGN_VERSION,
    runtime = runtime,
    sha256 = NA_character_,
    design_id = cell$design_id,
    c0 = cell$c0,
    role = cell$role,
    n = as.integer(cell$n),
    eta = F2_ETA,
    beta_ab_n = cell$beta_ab,
    shard_id = as.integer(args$shard_id),
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    run_label = config$run_label,
    batch_id = as.integer(batch_id),
    failure_count = as.integer(failure_count)
  )
  manifest <- PiCommitBatch(frame, path, manifest)
  record <- list(
    path = path,
    manifest = manifest,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    batch_id = as.integer(batch_id),
    replicate_ids = as.integer(frame$replicate_id),
    failure_count = as.integer(failure_count),
    finished_at = as.character(manifest$finished_at),
    run_label = config$run_label,
    c0 = as.numeric(cell$c0),
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    shard_id = as.integer(args$shard_id)
  )
  records[[length(records) + 1L]] <- record
  complete <- F2ShardComplete(
    records,
    cells,
    args$shard_id,
    args$shard_count,
    config$target_reps
  )
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    cells,
    records,
    complete
  )
  payload$schema_version <- F2_SCHEMA_VERSION
  payload$design_version <- F2_DESIGN_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  done <- PiCompletedIds(records, cell$design_id, cell$n)
  owned <- PiOwnedReplicateIds(
    config$target_reps,
    args$shard_id,
    args$shard_count
  )
  line <- sprintf(
    "shard=%02d cell=%s c0=%s n=%s batch=%d rows=%d rep=%d-%d failures=%d completed=%d/%d",
    args$shard_id,
    cell$design_id,
    format(cell$c0, nsmall = 2, trim = TRUE),
    format(cell$n, scientific = FALSE, trim = TRUE),
    batch_id,
    nrow(frame),
    min(frame$replicate_id),
    max(frame$replicate_id),
    failure_count,
    length(done),
    length(owned)
  )
  PiLogStatus(log_path, line)
  PiAppendEvent(
    file.path(shard_dir, "events.jsonl"),
    list(
      event = "batch",
      time = manifest$finished_at,
      shard_id = args$shard_id,
      design_id = cell$design_id,
      c0 = cell$c0,
      n = as.integer(cell$n),
      batch_id = as.integer(batch_id),
      row_count = nrow(frame),
      replicate_id_first = min(frame$replicate_id),
      replicate_id_last = max(frame$replicate_id),
      failures = failure_count,
      parquet = path,
      sha256 = manifest$sha256
    )
  )
  return(records)
}

#' Simulate one Figure 2 shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param smoke Logical smoke run.
#' @return Invisible NULL.
F2RunShard <- function(args, paths, smoke) {
  if (!isTRUE(smoke)) {
    PiAssertSmokeCleared(paths)
  }
  config <- F2RunConfig(args, paths, smoke)
  cells <- F2Cells(config$sample_sizes, config$c0_values)
  F2CheckDesign(cells)
  PiCheckOlsAgreesWithLm()
  shard_dir <- PiShardDir(config$sim_root, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(config$log_root, sprintf("shard_%02d.log", args$shard_id))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F2_SCHEMA_VERSION,
    design_version = F2_DESIGN_VERSION
  )
  PiAssertRecordsMatchRun(records, config, args)
  runtime <- PiRuntimeInfo(paths$dev_root)
  batches_written <- 0L
  stopped_early <- FALSE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    owned <- PiOwnedReplicateIds(
      config$target_reps,
      args$shard_id,
      args$shard_count
    )
    done <- PiCompletedIds(records, cell$design_id, cell$n)
    if (length(setdiff(done, owned)) > 0L) {
      PiStop(paste0("Unexpected replicate IDs for ", cell$design_id, " n=", cell$n))
    }
    todo <- owned[!owned %in% done]
    stream <- PiStreamOrigin(args$seed, F2_CAMPAIGN, cell$design_id, cell$n)
    steps <- 0L
    while (length(todo) > 0L) {
      if (!is.na(config$smoke_cap) && batches_written >= config$smoke_cap) {
        stopped_early <- TRUE
        break
      }
      take_n <- min(config$batch_size, length(todo))
      take <- todo[seq_len(take_n)]
      todo <- todo[-seq_len(take_n)]
      frame <- F2EmptyFrame(length(take))
      failures <- 0L
      for (j in seq_along(take)) {
        replicate_id <- as.integer(take[[j]])
        stream <- PiAdvanceStream(stream, replicate_id - steps)
        steps <- replicate_id
        estimates <- PiSimulateOne(
          stream,
          as.integer(cell$n),
          cell$beta_a,
          cell$beta_b,
          cell$beta_ab
        )
        frame <- F2FillRow(
          frame,
          j,
          cell,
          replicate_id,
          args$shard_id,
          PiSeedLabel(stream),
          config$run_label,
          estimates
        )
        if (!isTRUE(frame$finite_ok[[j]]) || !isTRUE(frame$converged[[j]])) {
          failures <- failures + 1L
        }
      }
      batch_id <- PiNextBatchId(records, cell$design_id, cell$n)
      records <- F2PersistBatch(
        frame,
        cell,
        batch_id,
        failures,
        PiTimestamp(),
        records,
        shard_dir,
        log_path,
        config,
        args,
        runtime,
        cells
      )
      batches_written <- batches_written + 1L
    }
    if (stopped_early) {
      break
    }
  }
  complete <- F2ShardComplete(
    records,
    cells,
    args$shard_id,
    args$shard_count,
    config$target_reps
  )
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    cells,
    records,
    complete
  )
  payload$schema_version <- F2_SCHEMA_VERSION
  payload$design_version <- F2_DESIGN_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  if (stopped_early) {
    PiLogStatus(
      log_path,
      sprintf(
        "shard=%02d stopped_after_batches=%d smoke_cap=%d",
        args$shard_id,
        batches_written,
        config$smoke_cap
      )
    )
  } else if (complete) {
    PiLogStatus(
      log_path,
      sprintf("shard=%02d complete=yes batches_written=%d", args$shard_id, batches_written)
    )
  }
  return(invisible(NULL))
}

#' Status for the 21-cell Figure 2 grid.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when a checksum or schema error was found.
F2ReportStatus <- function(args, paths) {
  cells <- F2Cells(F2SampleSizes(), F2C0Values())
  screen_lines <- PiScreenLines()
  problems <- character()
  ready <- TRUE
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    inspected <- tryCatch(
      {
        records <- PiScanShard(
          shard_dir,
          read_ids = FALSE,
          schema_version = F2_SCHEMA_VERSION,
          design_version = F2_DESIGN_VERSION
        )
        list(ok = TRUE, records = records)
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    job <- PiJobState(shard_id, screen_lines, name_prefix = "pratt-f2-large-s")
    if (!isTRUE(inspected$ok)) {
      problems <- c(problems, inspected$message)
      ready <- FALSE
      cat(sprintf(
        "shard=%d state=%s hb_age_sec=NA completed=NA batches=NA failures=NA last_batch_time=NA cells[NA]\n",
        shard_id,
        job$state
      ))
      next
    }
    records <- inspected$records
    bits <- character(nrow(cells))
    completed <- 0L
    expected <- 0L
    failures <- 0L
    shard_ready <- identical(job$state, "completed")
    for (i in seq_len(nrow(cells))) {
      done <- PiCompletedIds(records, cells$design_id[[i]], cells$n[[i]])
      owned <- PiOwnedReplicateIds(args$target_reps, shard_id, args$shard_count)
      cell_fail <- 0L
      for (record in records) {
        same <- identical(record$design_id, cells$design_id[[i]]) &&
          identical(record$n, as.integer(cells$n[[i]]))
        if (same) {
          cell_fail <- cell_fail + record$failure_count
        }
      }
      completed <- completed + length(done)
      expected <- expected + length(owned)
      failures <- failures + cell_fail
      if (!setequal(done, owned)) {
        shard_ready <- FALSE
      }
      bits[[i]] <- sprintf(
        "c0=%s/n=%s:%d/%d",
        format(cells$c0[[i]], nsmall = 2, trim = TRUE),
        format(cells$n[[i]], scientific = FALSE, trim = TRUE),
        length(done),
        length(owned)
      )
    }
    times <- vapply(records, function(record) record$finished_at, character(1))
    last_time <- if (length(times) > 0L) max(times) else "NA"
    hb <- if (!is.na(job$hb_age_sec)) sprintf("%.0f", job$hb_age_sec) else "NA"
    cat(sprintf(
      "shard=%d state=%s hb_age_sec=%s completed=%d/%d batches=%d failures=%d last_batch_time=%s cells[%s]\n",
      shard_id,
      job$state,
      hb,
      completed,
      expected,
      length(records),
      failures,
      last_time,
      paste(bits, collapse = "; ")
    ))
    if (!shard_ready) {
      ready <- FALSE
    }
    for (record in records) {
      if (!identical(record$run_label, "production")) {
        problems <- c(problems, paste0("Non-production batch ", record$path))
      }
      if (!identical(record$master_seed, as.integer(args$seed))) {
        problems <- c(problems, paste0("Seed mismatch in ", record$path))
      }
      if (!identical(record$target_reps, as.integer(args$target_reps))) {
        problems <- c(problems, paste0("Target mismatch in ", record$path))
      }
    }
  }
  if (length(problems) > 0L) {
    ready <- FALSE
    for (problem in unique(problems)) {
      cat("ERROR: ", problem, "\n", sep = "")
    }
  }
  cat("READY_TO_MERGE: ", if (ready) "yes" else "no", "\n", sep = "")
  return(length(problems) > 0L)
}

#' Monte Carlo summaries for one Figure 2 cell.
#'
#' @param cell_frame Rows for one cell.
#' @return One-row data frame.
F2SummarizeCell <- function(cell_frame) {
  keep <- cell_frame$finite_ok &
    is.finite(cell_frame$w_kappa) &
    is.finite(cell_frame$w_beta) &
    is.finite(cell_frame$w_diff)
  w_kappa <- cell_frame$w_kappa[keep]
  w_beta <- cell_frame$w_beta[keep]
  w_diff <- cell_frame$w_diff[keep]
  n_ok <- length(w_diff)
  if (n_ok < 2L) {
    PiStop("Fewer than two finite paired differences in a Figure 2 cell.")
  }
  se_pratt <- stats::sd(w_kappa) / sqrt(n_ok)
  se_ols <- stats::sd(w_beta) / sqrt(n_ok)
  se_delta <- stats::sd(w_diff) / sqrt(n_ok)
  delta <- mean(w_diff)
  summary_row <- data.frame(
    design_id = cell_frame$design_id[[1L]],
    c0 = cell_frame$c0[[1L]],
    n = as.integer(cell_frame$n[[1L]]),
    n_reps = nrow(cell_frame),
    n_fail = sum(!keep),
    ncp_pratt = mean(w_kappa) - 1,
    se_pratt = se_pratt,
    ncp_ols = mean(w_beta) - 1,
    se_ols = se_ols,
    ncp_limit = 4,
    delta = delta,
    delta_se = se_delta,
    delta_lcl = delta - 1.96 * se_delta,
    delta_ucl = delta + 1.96 * se_delta,
    stringsAsFactors = FALSE
  )
  return(summary_row)
}

#' Load and validate the Figure S2 simulation batches.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return List with frame, records, and inventory.
F2LoadProduction <- function(args, paths) {
  records <- list()
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    if (!dir.exists(shard_dir)) {
      PiStop(paste0("Missing shard directory ", shard_dir))
    }
    shard_records <- PiScanShard(
      shard_dir,
      read_ids = TRUE,
      schema_version = F2_SCHEMA_VERSION,
      design_version = F2_DESIGN_VERSION
    )
    if (length(shard_records) < 1L) {
      PiStop(paste0("Shard ", shard_id, " has no verified batches."))
    }
    for (record in shard_records) {
      if (!identical(record$run_label, "production")) {
        PiStop(paste0("Rejected non-production batch ", record$path))
      }
      if (startsWith(basename(record$path), "smoke_")) {
        PiStop(paste0("Rejected smoke file ", record$path))
      }
      if (!identical(record$master_seed, as.integer(args$seed))) {
        PiStop(paste0("Seed mismatch in ", record$path))
      }
      if (!identical(record$target_reps, as.integer(args$target_reps))) {
        PiStop(paste0("Target mismatch in ", record$path))
      }
    }
    records <- c(records, shard_records)
  }
  files <- vapply(records, function(record) record$path, character(1))
  frame <- as.data.frame(arrow::open_dataset(files, format = "parquet"))
  frame$finite_ok <- as.logical(frame$finite_ok)
  frame$converged <- as.logical(frame$converged)
  frame$design_id <- as.character(frame$design_id)
  frame$seed <- as.character(frame$seed)
  missing_cols <- setdiff(F2ResultColumns(), names(frame))
  if (length(missing_cols) > 0L) {
    PiStop(paste0("Merged rows are missing columns: ", paste(missing_cols, collapse = ", ")))
  }
  cells <- F2Cells(F2SampleSizes(), F2C0Values())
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
    sub <- frame[keep, , drop = FALSE]
    if (any(abs(sub$c0 - cells$c0[[i]]) > 1e-8) ||
      any(abs(sub$beta_a - cells$beta_a[[i]]) > 1e-8) ||
      any(abs(sub$beta_b - cells$beta_b[[i]]) > 1e-8) ||
      any(abs(sub$beta_ab - cells$beta_ab[[i]]) > 1e-8) ||
      any(abs(sub$eta - F2_ETA) > 1e-8) ||
      any(sub$mu_a != 1) ||
      any(sub$var_eps != 1)) {
      PiStop(paste0(
        "Generating parameters do not match the design for ",
        cells$design_id[[i]],
        " n=",
        cells$n[[i]],
        "."
      ))
    }
  }
  n_fail <- sum(!frame$finite_ok | !frame$converged)
  if (n_fail > 0L) {
    PiStop(paste0(n_fail, " Figure 2 replicates were non-finite or did not converge."))
  }
  F2AuditSeeds(frame, args$seed)
  inventory <- lapply(records, function(record) {
    item <- list(
      path = PiRelativePath(record$path, paths$dev_root),
      sha256 = as.character(record$manifest$sha256),
      shard_id = record$shard_id,
      design_id = record$design_id,
      c0 = record$c0,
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

#' Recompute a sample of Figure 2 seeds.
#'
#' @param frame Merged rows.
#' @param master_seed Master seed.
#' @return Invisible NULL.
F2AuditSeeds <- function(frame, master_seed) {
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
        F2_CAMPAIGN,
        row$design_id,
        row$n,
        row$replicate_id
      )
      if (!identical(PiSeedLabel(stream), as.character(row$seed))) {
        PiStop(paste0(
          "Recomputed seed mismatch on shard ",
          shard_id,
          " replicate ",
          row$replicate_id
        ))
      }
    }
  }
  return(invisible(NULL))
}

#' Merge the Figure S2 simulation batches and summarize the paired differences.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F2Merge <- function(args, paths) {
  loaded <- F2LoadProduction(args, paths)
  if (nrow(loaded$frame) != 300000L) {
    PiStop(paste0(
      "Figure 2 merge expected 300000 rows, found ",
      nrow(loaded$frame),
      "."
    ))
  }
  checksum <- PiInventoryChecksum(loaded$inventory)
  final_dir <- file.path(paths$sim, "merged", "replicates_v2")
  completion_path <- file.path(final_dir, "completion.json")
  if (file.exists(completion_path)) {
    existing <- PiReadJson(completion_path)
    if (identical(as.character(existing$inventory_checksum), checksum)) {
      message("Existing Figure 2 v2 merge matches the inventory checksum. Leaving it unchanged.")
      return(invisible(NULL))
    }
    PiStop(paste0(
      "A completed Figure 2 v2 merge exists with a different checksum. ",
      "Write an explicit new version instead of overwriting ",
      final_dir,
      "."
    ))
  }
  pieces <- split(loaded$frame, list(loaded$frame$design_id, loaded$frame$n), drop = TRUE)
  summary_frame <- do.call(rbind, lapply(pieces, F2SummarizeCell))
  rownames(summary_frame) <- NULL
  summary_frame <- summary_frame[order(summary_frame$c0, summary_frame$n), , drop = FALSE]
  plotdata <- list(
    ncp_difference = summary_frame[, c(
      "design_id", "c0", "n", "delta", "delta_se", "delta_lcl", "delta_ucl"
    )],
    ncp_components = summary_frame[, c(
      "design_id", "c0", "n", "ncp_pratt", "se_pratt", "ncp_ols", "se_ols", "ncp_limit"
    )],
    meta = list(
      c0_levels = F2C0Values(),
      n_levels = F2SampleSizes(),
      labels = c("0.25", "0.50", "1.00"),
      inventory_checksum = checksum,
      analysis_version = F2_ANALYSIS_VERSION,
      grid_version = F2_GRID_VERSION,
      created_at = PiTimestamp()
    )
  )
  staging <- file.path(paths$sim, "merged", "replicates_v2_staging")
  if (dir.exists(staging)) {
    unlink(staging, recursive = TRUE, force = TRUE)
  }
  dir.create(dirname(staging), recursive = TRUE, showWarnings = FALSE)
  arrow::write_dataset(
    dataset = loaded$frame,
    path = staging,
    format = "parquet",
    partitioning = c("c0", "n")
  )
  staged <- as.data.frame(arrow::open_dataset(staging, format = "parquet"))
  if (nrow(staged) != nrow(loaded$frame)) {
    PiStop("Staged Figure 2 dataset row count does not match the merge.")
  }
  PiWriteJsonAtomic(
    list(campaign = F2_CAMPAIGN, files = loaded$inventory),
    file.path(staging, "inventory.json"),
    pretty = TRUE
  )
  PiWriteJsonAtomic(
    list(
      schema_version = F2_SCHEMA_VERSION,
      design_version = F2_DESIGN_VERSION,
      analysis_version = F2_ANALYSIS_VERSION,
      grid_version = F2_GRID_VERSION,
      master_seed = as.integer(args$seed),
      target_reps = as.integer(args$target_reps),
      row_count = nrow(loaded$frame),
      created_at = PiTimestamp(),
      inventory_checksum = checksum
    ),
    file.path(staging, "completion.json"),
    pretty = TRUE
  )
  PiRenameStaging(staging, final_dir)
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  PiReplaceText(
    file.path(paths$tables, "figure2_ncp_summary.csv"),
    function(path) {
      utils::write.csv(summary_frame, path, row.names = FALSE)
    }
  )
  PiReplaceText(
    file.path(paths$tables, "figure2_batches.md"),
    function(path) {
      writeLines(F2BatchMarkdown(loaded$inventory, checksum), path)
    }
  )
  PiReplaceText(
    file.path(paths$tables, "figure2_plotdata.rds"),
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
      file.path(paths$tables, "figure2_ncp_summary.csv"),
      " plotdata=",
      file.path(paths$tables, "figure2_plotdata.rds")
    )
  )
  message("Figure 2 merge complete. Inventory checksum ", checksum)
  message("v1 and v2 both present")
  return(invisible(NULL))
}

#' Read the Figure S2 plot summaries.
#'
#' @param paths Path list.
#' @return Plot-data list.
F2ReadPlotData <- function(paths) {
  rds_path <- file.path(paths$tables, "figure2_plotdata.rds")
  completion_path <- file.path(paths$sim, "merged", "replicates_v2", "completion.json")
  if (!file.exists(rds_path)) {
    PiStop("figure2_plotdata.rds is missing. Run --mode merge before --mode plot.")
  }
  if (!file.exists(completion_path)) {
    PiStop("Figure 2 v2 completion.json is missing.")
  }
  plotdata <- readRDS(rds_path)
  completion <- PiReadJson(completion_path)
  if (is.null(plotdata$meta$inventory_checksum) ||
    !identical(
      as.character(plotdata$meta$inventory_checksum),
      as.character(completion$inventory_checksum)
    )) {
    PiStop("figure2_plotdata.rds does not match the merged inventory checksum.")
  }
  return(plotdata)
}

#' Draw the paired NCP-difference figure.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F2Plot <- function(paths) {
  plotdata <- F2ReadPlotData(paths)
  diff <- plotdata$ncp_difference
  diff$c0_label <- factor(
    format(diff$c0, nsmall = 2, trim = TRUE),
    levels = c("0.25", "0.50", "1.00")
  )
  diff$log2_n <- log2(diff$n)
  dodge <- ggplot2::position_dodge(width = 0.22)
  panel <- ggplot2::ggplot(
    diff,
    ggplot2::aes(
      x = log2_n,
      y = delta,
      color = c0_label,
      shape = c0_label,
      linetype = c0_label,
      group = c0_label
    )
  )
  panel <- panel + ggplot2::geom_hline(
    yintercept = 0,
    linewidth = PiPt(0.4),
    colour = "black"
  )
  panel <- panel + ggplot2::geom_errorbar(
    ggplot2::aes(ymin = delta_lcl, ymax = delta_ucl),
    width = 0.08,
    position = dodge,
    linewidth = PiPt(0.6)
  )
  panel <- panel + ggplot2::geom_line(position = dodge, linewidth = PiPt(0.6))
  panel <- panel + ggplot2::geom_point(position = dodge, size = 1.8)
  panel <- panel + ggplot2::scale_x_continuous(
    breaks = log2(F2SampleSizes()),
    labels = F2SampleSizes()
  )
  panel <- panel + ggplot2::scale_color_manual(
    values = c("0.25" = "#0072B2", "0.50" = "#D55E00", "1.00" = "#009E73"),
    name = "c0"
  )
  panel <- panel + ggplot2::scale_shape_manual(
    values = c("0.25" = 16, "0.50" = 17, "1.00" = 15),
    name = "c0"
  )
  panel <- panel + ggplot2::scale_linetype_manual(
    values = c("0.25" = "solid", "0.50" = "longdash", "1.00" = "dotted"),
    name = "c0"
  )
  panel <- panel + ggplot2::labs(
    x = "Sample size",
    y = "Difference in noncentrality parameters\n(Pratt-Wald minus coefficient-Wald)"
  )
  panel <- panel + ggplot2::theme_classic(base_family = "sans", base_size = 8)
  panel <- panel + ggplot2::theme(
    axis.line = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
    axis.ticks = ggplot2::element_line(colour = "black", linewidth = PiPt(0.4)),
    axis.text = ggplot2::element_text(size = 7),
    axis.title = ggplot2::element_text(size = 8),
    legend.text = ggplot2::element_text(size = 7),
    legend.position = "top",
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank()
  )
  dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(paths$figures, "figure6.pdf")
  device <- PiPdfDevice()
  device_name <- "grDevices::pdf"
  if (identical(device, grDevices::cairo_pdf)) {
    device_name <- "grDevices::cairo_pdf"
  }
  ggplot2::ggsave(
    filename = pdf_path,
    plot = panel,
    device = device,
    width = 183,
    height = 82,
    units = "mm",
    bg = "white"
  )
  caption_path <- file.path(paths$figures, "figure2_pitman_ncp_caption.md")
  F2WriteCaption(caption_path)
  n_rows <- nrow(diff)
  if (n_rows != 30L) {
    PiStop(paste0("Figure 2 plot data must have 30 cells, found ", n_rows, "."))
  }
  PiAppendProgress(
    paths$log,
    paste0(
      "COMPLETE rows=300000 inventory_sha256=",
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

#' Markdown inventory of Figure 2 source batches.
#'
#' @param inventory Inventory list.
#' @param checksum Inventory checksum.
#' @return Character vector of lines.
F2BatchMarkdown <- function(inventory, checksum) {
  lines <- c(
    "# Figure 2 batches",
    "",
    paste0("Inventory checksum: `", checksum, "`"),
    "",
    "| Shard | Design | c0 | N | Batch | Rows | SHA-256 |",
    "|---:|---|---:|---:|---:|---:|---|"
  )
  for (item in inventory) {
    lines <- c(lines, sprintf(
      "| %d | %s | %s | %d | %d | %d | `%s` |",
      item$shard_id,
      item$design_id,
      format(item$c0, nsmall = 2, trim = TRUE),
      item$n,
      item$batch_id,
      item$row_count,
      item$sha256
    ))
  }
  lines <- c(lines, "")
  return(lines)
}

#' Write the caption for the Figure S2 sample-size grid.
#'
#' @param path Caption path.
#' @return Invisible NULL.
F2WriteCaption <- function(path) {
  if (file.exists(path)) {
    existing <- readLines(path, warn = FALSE)
    if (any(grepl("12800", existing, fixed = TRUE))) {
      return(invisible(NULL))
    }
  }
  writeLines(F2CaptionLines(), path)
  return(invisible(NULL))
}

#' Caption for Figure S2.
#'
#' @return Character vector.
F2CaptionLines <- function() {
  lines <- c(
    "# Figure S2",
    "",
    "Paired difference between the empirical noncentrality parameters of the",
    "Pratt-Wald and coefficient-Wald statistics, in that order.",
    "The interaction coefficient is the local alternative",
    "2/sqrt(N). The three series use null covariances 0.25, 0.50, and 1.00,",
    "with equal main-effect coefficients. Sample sizes are 100, 200, 400,",
    "800, 1600, 3200, 6400, 12800, 25600, and 51200. Each point is the mean",
    "paired difference over 10,000 shared datasets, and the bars are 95",
    "percent Monte Carlo intervals from those paired differences. The figure",
    "is meant to show that the two empirical noncentrality parameters",
    "converge to one another as the sample size increases.",
    ""
  )
  return(lines)
}
