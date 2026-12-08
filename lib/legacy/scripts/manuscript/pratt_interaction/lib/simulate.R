# Purpose: Shard execution for the Figure 1 campaign.

#' Resolved settings for a production or smoke shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param smoke Logical smoke run.
#' @return Named list.
PiRunConfig <- function(args, paths, smoke) {
  if (isTRUE(smoke)) {
    config <- list(
      sample_sizes = 100L,
      target_reps = 12L,
      batch_size = 1L,
      run_label = "smoke",
      sim_root = paths$smoke_sim,
      log_root = paths$smoke_log
    )
  } else {
    config <- list(
      sample_sizes = PiProductionSampleSizes(),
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

#' Optional smoke batch cap from PI_SMOKE_MAX_BATCHES.
#'
#' @param smoke Logical smoke run.
#' @return Integer cap, or NA when unset.
PiSmokeCap <- function(smoke) {
  raw <- Sys.getenv("PI_SMOKE_MAX_BATCHES", unset = "")
  if (!nzchar(raw)) {
    return(NA_integer_)
  }
  if (!isTRUE(smoke)) {
    PiStop("PI_SMOKE_MAX_BATCHES is set, but this is not a smoke run.")
  }
  cap <- suppressWarnings(as.integer(raw))
  if (is.na(cap) || cap < 1L) {
    PiStop("PI_SMOKE_MAX_BATCHES must be a positive integer.")
  }
  return(cap)
}

#' Whether verified batches cover every owned replicate.
#'
#' @param records Batch records.
#' @param cells Cell data frame.
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @param target_reps Target replicates per cell.
#' @return Logical.
PiShardIsComplete <- function(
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

#' Reject verified batches that do not belong to this invocation.
#'
#' @param records Batch records.
#' @param config Run configuration.
#' @param args Parsed arguments.
#' @return Invisible NULL.
PiAssertRecordsMatchRun <- function(records, config, args) {
  for (record in records) {
    if (!identical(record$run_label, config$run_label)) {
      PiStop(paste0("Unexpected run label in ", record$path))
    }
    if (!identical(record$master_seed, as.integer(args$seed))) {
      PiStop(paste0("Master seed mismatch in ", record$path))
    }
    if (!identical(record$target_reps, as.integer(config$target_reps))) {
      PiStop(paste0("Target replicate mismatch in ", record$path))
    }
    if (!identical(record$shard_id, as.integer(args$shard_id))) {
      PiStop(paste0("Shard ID mismatch in ", record$path))
    }
  }
  return(invisible(NULL))
}

#' Empty replicate frame with the campaign schema.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
PiEmptyResultFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(PI_CAMPAIGN, n_rows),
    design_id = rep(NA_character_, n_rows),
    role = rep(NA_character_, n_rows),
    n = rep(NA_integer_, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    seed = rep(NA_character_, n_rows),
    schema_version = rep(PI_SCHEMA_VERSION, n_rows),
    design_version = rep(PI_DESIGN_VERSION, n_rows),
    run_label = rep(NA_character_, n_rows),
    mu_a = rep(NA_real_, n_rows),
    mu_b = rep(NA_real_, n_rows),
    var_a = rep(NA_real_, n_rows),
    var_b = rep(NA_real_, n_rows),
    var_eps = rep(NA_real_, n_rows),
    beta_a = rep(NA_real_, n_rows),
    beta_b = rep(NA_real_, n_rows),
    beta_ab = rep(NA_real_, n_rows),
    c0 = rep(NA_real_, n_rows),
    beta_ab_hat = rep(NA_real_, n_rows),
    se_ols = rep(NA_real_, n_rows),
    wald_ols = rep(NA_real_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    se_if = rep(NA_real_, n_rows),
    z_pratt = rep(NA_real_, n_rows),
    wald_pratt = rep(NA_real_, n_rows),
    p_pratt = rep(NA_real_, n_rows),
    finite_ok = rep(FALSE, n_rows),
    converged = rep(FALSE, n_rows),
    stringsAsFactors = FALSE
  )
  frame <- frame[, PiResultColumns(), drop = FALSE]
  return(frame)
}

#' Fill one row of a result frame.
#'
#' @param frame Result frame.
#' @param row_index Row index.
#' @param cell One-row cell data frame.
#' @param replicate_id Replicate ID.
#' @param shard_id Shard ID.
#' @param seed_label Stored seed label.
#' @param run_label Run label.
#' @param estimates Estimate list.
#' @return Updated frame.
PiFillResultRow <- function(
    frame,
    row_index,
    cell,
    replicate_id,
    shard_id,
    seed_label,
    run_label,
    estimates
) {
  constants <- PiDgpConstants()
  frame$design_id[[row_index]] <- cell$design_id
  frame$role[[row_index]] <- cell$role
  frame$n[[row_index]] <- as.integer(cell$n)
  frame$replicate_id[[row_index]] <- as.integer(replicate_id)
  frame$shard_id[[row_index]] <- as.integer(shard_id)
  frame$seed[[row_index]] <- seed_label
  frame$run_label[[row_index]] <- run_label
  frame$mu_a[[row_index]] <- constants$mu_a
  frame$mu_b[[row_index]] <- constants$mu_b
  frame$var_a[[row_index]] <- constants$var_a
  frame$var_b[[row_index]] <- constants$var_b
  frame$var_eps[[row_index]] <- constants$var_eps
  frame$beta_a[[row_index]] <- cell$beta_a
  frame$beta_b[[row_index]] <- cell$beta_b
  frame$beta_ab[[row_index]] <- cell$beta_ab
  frame$c0[[row_index]] <- cell$c0
  frame$beta_ab_hat[[row_index]] <- estimates$beta_ab_hat
  frame$se_ols[[row_index]] <- estimates$se_ols
  frame$wald_ols[[row_index]] <- estimates$wald_ols
  frame$kappa_ab[[row_index]] <- estimates$kappa_ab
  frame$se_if[[row_index]] <- estimates$se_if
  frame$z_pratt[[row_index]] <- estimates$z_pratt
  frame$wald_pratt[[row_index]] <- estimates$wald_pratt
  frame$p_pratt[[row_index]] <- estimates$p_pratt
  frame$finite_ok[[row_index]] <- estimates$finite_ok
  frame$converged[[row_index]] <- estimates$converged
  return(frame)
}

#' Simulate one batch and return the frame, streams, and failure count.
#'
#' @param take Replicate IDs in this batch.
#' @param stream Current substream, before advancing.
#' @param steps Jumps already applied from the origin.
#' @param cell One-row cell data frame.
#' @param args Parsed arguments.
#' @param run_label Run label.
#' @return List with frame, stream, steps, and failure_count.
PiSimulateBatch <- function(
    take,
    stream,
    steps,
    cell,
    args,
    run_label
) {
  frame <- PiEmptyResultFrame(length(take))
  failures <- 0L
  for (i in seq_along(take)) {
    replicate_id <- as.integer(take[[i]])
    stream <- PiAdvanceStream(stream, replicate_id - steps)
    steps <- replicate_id
    estimates <- PiSimulateOne(
      stream,
      as.integer(cell$n),
      cell$beta_a,
      cell$beta_b,
      cell$beta_ab
    )
    if (!isTRUE(estimates$finite_ok) || !isTRUE(estimates$converged)) {
      failures <- failures + 1L
    }
    frame <- PiFillResultRow(
      frame,
      i,
      cell,
      replicate_id,
      args$shard_id,
      PiSeedLabel(stream),
      run_label,
      estimates
    )
  }
  out <- list(
    frame = frame,
    stream = stream,
    steps = steps,
    failure_count = failures
  )
  return(out)
}

#' Persist one batch and refresh the checkpoint.
#'
#' @param frame Result frame.
#' @param cell One-row cell data frame.
#' @param batch_id Batch number.
#' @param failure_count Failures in the batch.
#' @param started_at Timestamp.
#' @param records Existing batch records.
#' @param shard_dir Shard directory.
#' @param log_path Shard log path.
#' @param config Run configuration.
#' @param args Parsed arguments.
#' @param runtime Runtime metadata.
#' @return Updated batch records.
PiPersistBatch <- function(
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
    runtime
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(
      cell$design_id,
      cell$n,
      batch_id,
      config$run_label
    )
  )
  manifest <- list(
    campaign = PI_CAMPAIGN,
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
    schema_version = PI_SCHEMA_VERSION,
    design_version = PI_DESIGN_VERSION,
    runtime = runtime,
    sha256 = NA_character_,
    design_id = cell$design_id,
    role = cell$role,
    n = as.integer(cell$n),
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
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    shard_id = as.integer(args$shard_id)
  )
  records[[length(records) + 1L]] <- record
  cells <- PiCells(config$sample_sizes)
  complete <- PiShardIsComplete(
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
  PiWriteCheckpoint(shard_dir, payload)
  done <- PiCompletedIds(records, cell$design_id, cell$n)
  owned <- PiOwnedReplicateIds(
    config$target_reps,
    args$shard_id,
    args$shard_count
  )
  line <- sprintf(
    "shard=%02d cell=%s n=%s batch=%d rows=%d rep=%d-%d failures=%d completed=%d/%d",
    args$shard_id,
    cell$design_id,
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

#' Run one shard until its owned replicates are stored.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param smoke Logical smoke run.
#' @return Invisible NULL.
PiRunShard <- function(args, paths, smoke) {
  PiCheckPopulation()
  PiCheckOlsAgreesWithLm()
  PiCheckInfluenceFunction()
  if (!isTRUE(smoke)) {
    PiAssertSmokeCleared(paths)
  }
  config <- PiRunConfig(args, paths, smoke)
  shard_dir <- PiShardDir(config$sim_root, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(
    config$log_root,
    sprintf("shard_%02d.log", args$shard_id)
  )
  cells <- PiCells(config$sample_sizes)
  records <- PiScanShard(shard_dir, read_ids = TRUE)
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
    extra <- setdiff(done, owned)
    if (length(extra) > 0L) {
      PiStop(paste0(
        "Verified batches contain replicate IDs this shard does not own for ",
        cell$design_id,
        " n=",
        cell$n
      ))
    }
    todo <- owned[!owned %in% done]
    stream <- PiStreamOrigin(
      args$seed,
      PI_CAMPAIGN,
      cell$design_id,
      cell$n
    )
    steps <- 0L
    while (length(todo) > 0L) {
      if (!is.na(config$smoke_cap) && batches_written >= config$smoke_cap) {
        stopped_early <- TRUE
        break
      }
      take_n <- min(config$batch_size, length(todo))
      take <- todo[seq_len(take_n)]
      todo <- todo[-seq_len(take_n)]
      started_at <- PiTimestamp()
      simulated <- PiSimulateBatch(
        take,
        stream,
        steps,
        cell,
        args,
        config$run_label
      )
      stream <- simulated$stream
      steps <- simulated$steps
      batch_id <- PiNextBatchId(records, cell$design_id, cell$n)
      records <- PiPersistBatch(
        simulated$frame,
        cell,
        batch_id,
        simulated$failure_count,
        started_at,
        records,
        shard_dir,
        log_path,
        config,
        args,
        runtime
      )
      batches_written <- batches_written + 1L
    }
    if (stopped_early) {
      break
    }
  }
  complete <- PiShardIsComplete(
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
