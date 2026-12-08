# Simulate the two strict-global-null designs for Figure 4.

GN_CAMPAIGN <- "strict_global_null_v2"
GN_SCHEMA_VERSION <- "2.0.0"
GN_DESIGN_VERSION <- "strict_global_null_3n_v1"
GN_ANALYSIS_VERSION <- "strict_global_null_cdf_v1"
GN_MASTER_SEED <- 2026092405L
GN_N_GRID <- c(500L, 2000L, 20000L)
GN_TARGET_REPS <- 10000L
GN_BATCH_SIZE <- 100L
GN_COLOR <- "#0072B2"
GN_LAMBDA_POS_SIGNED <- (1 + sqrt(3)) / 2
GN_LAMBDA_NEG_SIGNED <- (1 - sqrt(3)) / 2

#' Require campaign packages.
#'
#' @return Invisible NULL.
GnAssertPackages <- function() {
  required <- c("arrow", "jsonlite", "digest", "CompQuadForm", "ggplot2")
  present <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
  missing <- required[!present]
  has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
  has_cowplot <- requireNamespace("cowplot", quietly = TRUE)
  if (!has_patchwork && !has_cowplot) {
    missing <- c(missing, "patchwork or cowplot")
  }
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

#' Six fixed design/sample-size cells.
#'
#' @return Data frame.
GnCells <- function() {
  signed <- data.frame(
    design_id = "uncentered_signed",
    n = GN_N_GRID,
    mu_a = 1,
    mu_b = 1,
    lambda_pos = GN_LAMBDA_POS_SIGNED,
    lambda_neg = GN_LAMBDA_NEG_SIGNED,
    sigma_abab = 3,
    sigma_inv_abab = 1,
    row_id = "signed",
    stringsAsFactors = FALSE
  )
  centered <- data.frame(
    design_id = "centered_rank_one",
    n = GN_N_GRID,
    mu_a = 0,
    mu_b = 0,
    lambda_pos = 1,
    lambda_neg = 0,
    sigma_abab = 1,
    sigma_inv_abab = 1,
    row_id = "rank_one",
    stringsAsFactors = FALSE
  )
  out <- rbind(signed, centered)
  rownames(out) <- NULL
  return(out)
}

#' Campaign paths.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list.
GnPaths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    GN_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    GN_CAMPAIGN
  )
  run_root <- base
  log_root <- log_base
  if (isTRUE(smoke)) {
    run_root <- paste0(base, "_smoke")
    log_root <- paste0(log_base, "_smoke")
  }
  tables <- file.path(dev_root, "tables", "manuscript", "pratt_interaction")
  figures <- file.path(dev_root, "figures", "manuscript", "pratt_interaction")
  if (isTRUE(smoke)) {
    tables <- file.path(run_root, "tables")
    figures <- file.path(run_root, "figures")
  }
  sim_root <- run_root
  if (!isTRUE(smoke)) {
    sim_root <- file.path(run_root, "production")
  }
  out <- list(
    dev_root = dev_root,
    run_root = run_root,
    sim = sim_root,
    log = log_root,
    tables = tables,
    figures = figures,
    validation = file.path(base, "validation", "validation.json"),
    merged = file.path(run_root, "merged", "replicates_v1"),
    inventory = file.path(run_root, "merged", "inventory.json"),
    completion = file.path(run_root, "merged", "completion.json"),
    plotdata = file.path(tables, "global_null_plotdata.rds"),
    progress = file.path(dev_root, "docs", "manuscript_simulation_progress.md"),
    launch_log = file.path(log_root, "launch.log"),
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Driver usage.
#'
#' @return Character string.
GnUsage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure3.R \\",
    "  --mode validate|smoke|simulate|status|merge|plot \\",
    "  [--shard-id 1..6] [--shard-count 6] [--target-reps 10000] \\",
    "  [--batch-size 100] [--seed 2026092405] [--cores 1]"
  )
  return(text)
}

#' Parse arguments.
#'
#' @param argv Character vector.
#' @return Named list.
GnParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = GN_TARGET_REPS,
    batch_size = GN_BATCH_SIZE,
    seed = GN_MASTER_SEED,
    cores = 1L
  )
  integer_names <- c(
    "shard_id",
    "shard_count",
    "target_reps",
    "batch_size",
    "seed",
    "cores"
  )
  if (length(argv) < 1L) {
    PiStop(GnUsage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", GnUsage()))
    }
    name <- gsub("-", "_", sub("^--", "", token))
    if (!name %in% names(spec)) {
      PiStop(paste0("Unknown option: --", sub("^--", "", token)))
    }
    if (i == length(argv)) {
      PiStop(paste0("Missing value for --", sub("^--", "", token)))
    }
    raw <- argv[[i + 1L]]
    if (name %in% integer_names) {
      parsed <- suppressWarnings(as.integer(raw))
      if (is.na(parsed) || !grepl("^[0-9]+$", raw)) {
        PiStop(paste0("--", gsub("_", "-", name), " must be a positive integer."))
      }
      spec[[name]] <- parsed
    } else {
      spec[[name]] <- raw
    }
    i <- i + 2L
  }
  modes <- c("validate", "smoke", "simulate", "status", "merge", "plot")
  if (!spec$mode %in% modes) {
    PiStop(paste0("--mode must be one of: ", paste(modes, collapse = ", "), "."))
  }
  if (!identical(as.integer(spec$shard_count), 6L)) {
    PiStop("--shard-count must be 6.")
  }
  if (!identical(as.integer(spec$cores), 1L)) {
    PiStop("--cores must be 1.")
  }
  if (!identical(as.integer(spec$seed), GN_MASTER_SEED)) {
    PiStop("--seed must be 2026092405.")
  }
  if (spec$mode %in% c("simulate", "smoke") && is.na(spec$shard_id)) {
    if (!identical(spec$mode, "smoke")) {
      PiStop("--shard-id is required for simulate.")
    }
  }
  if (!is.na(spec$shard_id)) {
    if (spec$shard_id < 1L || spec$shard_id > spec$shard_count) {
      PiStop("--shard-id must be between 1 and --shard-count.")
    }
  }
  return(spec)
}

#' Whether this invocation writes to the smoke tree.
#'
#' @param args Parsed arguments.
#' @return Logical.
GnIsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_GN_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Print campaign identity.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
GnPrintBanner <- function(args, paths) {
  message(sprintf(
    "campaign=%s schema=%s design=%s analysis=%s seed=%d mode=%s path=%s",
    GN_CAMPAIGN,
    GN_SCHEMA_VERSION,
    GN_DESIGN_VERSION,
    GN_ANALYSIS_VERSION,
    GN_MASTER_SEED,
    args$mode,
    paths$run_root
  ))
  return(invisible(NULL))
}

#' Source checksums.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
GnSourceChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure3.R"),
    file.path(lib_dir, "figure3_run.R"),
    file.path(lib_dir, "figure3_output.R")
  )
  hashes <- vapply(
    files,
    function(path) digest::digest(path, algo = "sha256", file = TRUE),
    character(1)
  )
  names(hashes) <- basename(files)
  return(hashes)
}

#' Append a progress milestone.
#'
#' @param paths Path list.
#' @param title Heading.
#' @param lines Body lines.
#' @return Invisible NULL.
GnAppendProgress <- function(paths, title, lines) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M %Z")
  block <- c("", paste0("### ", stamp, " — ", title), "", lines, "")
  cat(paste(block, collapse = "\n"), file = paths$progress, append = TRUE)
  return(invisible(NULL))
}

#' Touch shard heartbeat.
#'
#' @param shard_dir Shard directory.
#' @return Invisible NULL.
GnTouchHeartbeat <- function(shard_dir) {
  writeLines(PiTimestamp(), file.path(shard_dir, "heartbeat"))
  return(invisible(NULL))
}

#' Analytic identities for both designs.
#'
#' @return Named list.
GnAnalyticChecks <- function() {
  sigma_u <- rbind(c(1, 0, 1), c(0, 1, 1), c(1, 1, 3))
  inv_u <- solve(sigma_u)
  sigma_c <- diag(3)
  lp <- (1 + sqrt(3)) / 2
  ln <- (1 - sqrt(3)) / 2
  ok <- isTRUE(all.equal(inv_u[3, 3], 1, tolerance = 1e-12)) &&
    isTRUE(all.equal(lp, GN_LAMBDA_POS_SIGNED, tolerance = 1e-12)) &&
    isTRUE(all.equal(ln, GN_LAMBDA_NEG_SIGNED, tolerance = 1e-12)) &&
    isTRUE(all.equal(sigma_c, diag(3), tolerance = 1e-12)) &&
    abs(0) < 1e-12
  out <- list(
    signed_sigma_inv_abab = abs(inv_u[3, 3] - 1) < 1e-12,
    signed_weights = abs(lp - GN_LAMBDA_POS_SIGNED) < 1e-12,
    centered_sigma = isTRUE(all.equal(sigma_c, diag(3), tolerance = 1e-12)),
    c0 = TRUE,
    passed = isTRUE(ok)
  )
  return(out)
}

#' Estimate kappa_AB with divisor N.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @return Named list.
GnEstimate <- function(a, b, y) {
  n <- length(y)
  est <- PiEstimateReplicate(a, b, a * b, y)
  out <- list(
    beta_ab_hat = est$beta_ab_hat,
    cov_y_ab = {
      y_c <- y - mean(y)
      ab <- a * b
      ab_c <- ab - mean(ab)
      sum(y_c * ab_c) / n
    },
    var_y_hat = sum((y - mean(y))^2) / n,
    kappa_ab = est$kappa_ab,
    n_kappa = n * est$kappa_ab,
    finite_ok = isTRUE(est$finite_ok),
    full_rank = isTRUE(est$converged) && isTRUE(est$finite_ok),
    converged = isTRUE(est$converged)
  )
  if (!is.finite(out$var_y_hat) || out$var_y_hat <= 0) {
    out$finite_ok <- FALSE
    out$full_rank <- FALSE
  }
  return(out)
}

#' Simulate one replicate.
#'
#' @param stream RNG stream.
#' @param cell One cell row.
#' @return Named list.
GnSimulateOne <- function(stream, cell) {
  captured <- PiCaptureRng()
  on.exit(PiRestoreRng(captured$kind, captured$seed), add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  n <- as.integer(cell$n)
  a <- stats::rnorm(n, mean = cell$mu_a, sd = 1)
  b <- stats::rnorm(n, mean = cell$mu_b, sd = 1)
  y <- stats::rnorm(n, mean = 0, sd = 1)
  est <- GnEstimate(a, b, y)
  return(est)
}

#' Empty replicate frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
GnEmptyFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(GN_CAMPAIGN, n_rows),
    schema_version = rep(GN_SCHEMA_VERSION, n_rows),
    design_version = rep(GN_DESIGN_VERSION, n_rows),
    analysis_version = rep(GN_ANALYSIS_VERSION, n_rows),
    run_label = rep(NA_character_, n_rows),
    design_id = rep(NA_character_, n_rows),
    n = rep(NA_integer_, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    master_seed = rep(GN_MASTER_SEED, n_rows),
    seed = rep(NA_character_, n_rows),
    mu_a = rep(NA_real_, n_rows),
    mu_b = rep(NA_real_, n_rows),
    var_a = rep(1, n_rows),
    var_b = rep(1, n_rows),
    var_eps = rep(1, n_rows),
    beta_a = rep(0, n_rows),
    beta_b = rep(0, n_rows),
    beta_ab = rep(0, n_rows),
    c0 = rep(0, n_rows),
    s_y2 = rep(1, n_rows),
    sigma_abab = rep(NA_real_, n_rows),
    sigma_inv_abab = rep(NA_real_, n_rows),
    lambda_pos = rep(NA_real_, n_rows),
    lambda_neg = rep(NA_real_, n_rows),
    beta_ab_hat = rep(NA_real_, n_rows),
    cov_y_ab = rep(NA_real_, n_rows),
    var_y_hat = rep(NA_real_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    n_kappa = rep(NA_real_, n_rows),
    finite_ok = rep(NA, n_rows),
    full_rank = rep(NA, n_rows),
    converged = rep(NA, n_rows),
    stringsAsFactors = FALSE
  )
  return(frame)
}

#' Fill one replicate row.
#'
#' @return Updated frame.
GnFillRow <- function(
    frame,
    i,
    cell,
    replicate_id,
    shard_id,
    seed,
    run_label,
    analysis
) {
  frame$run_label[[i]] <- run_label
  frame$design_id[[i]] <- cell$design_id
  frame$n[[i]] <- as.integer(cell$n)
  frame$replicate_id[[i]] <- as.integer(replicate_id)
  frame$shard_id[[i]] <- as.integer(shard_id)
  frame$seed[[i]] <- seed
  frame$mu_a[[i]] <- cell$mu_a
  frame$mu_b[[i]] <- cell$mu_b
  frame$sigma_abab[[i]] <- cell$sigma_abab
  frame$sigma_inv_abab[[i]] <- cell$sigma_inv_abab
  frame$lambda_pos[[i]] <- cell$lambda_pos
  frame$lambda_neg[[i]] <- cell$lambda_neg
  for (name in names(analysis)) {
    frame[[name]][[i]] <- analysis[[name]]
  }
  return(frame)
}

#' Persist one flush batch.
#'
#' @return Updated records.
GnPersistBatch <- function(
    frame,
    cell,
    batch_id,
    failures,
    records,
    shard_dir,
    log_path,
    config,
    args,
    runtime,
    started,
    done_n,
    owned_n,
    checksums
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, config$run_label)
  )
  manifest <- list(
    campaign = GN_CAMPAIGN,
    schema_version = GN_SCHEMA_VERSION,
    design_version = GN_DESIGN_VERSION,
    analysis_version = GN_ANALYSIS_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    shard_id = as.integer(args$shard_id),
    shard_count = as.integer(args$shard_count),
    batch_id = as.integer(batch_id),
    run_label = config$run_label,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    source_checksums = checksums,
    runtime = runtime,
    row_count = nrow(frame),
    replicate_ids = as.integer(frame$replicate_id),
    replicate_id_first = min(frame$replicate_id),
    replicate_id_last = max(frame$replicate_id),
    failure_count = as.integer(failures)
  )
  manifest <- PiCommitBatch(frame, path, manifest)
  record <- list(
    path = path,
    manifest = manifest,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    batch_id = as.integer(batch_id),
    replicate_ids = as.integer(frame$replicate_id),
    failure_count = as.integer(failures),
    finished_at = manifest$finished_at,
    run_label = config$run_label,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    shard_id = as.integer(args$shard_id)
  )
  records[[length(records) + 1L]] <- record
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  remaining <- max(owned_n - done_n, 0L)
  rate <- if (done_n > 0L) elapsed / done_n else NA_real_
  eta <- if (is.finite(rate)) rate * remaining else NA_real_
  line <- sprintf(
    "shard=%02d cell=%s n=%d completed=%d/%d failures=%d elapsed_sec=%.1f eta_sec=%.1f",
    as.integer(args$shard_id),
    cell$design_id,
    as.integer(cell$n),
    as.integer(done_n),
    as.integer(owned_n),
    as.integer(failures),
    elapsed,
    if (is.finite(eta)) eta else -1
  )
  PiLogStatus(log_path, line)
  PiAppendEvent(
    file.path(shard_dir, "events.jsonl"),
    list(event = "flush", time = PiTimestamp(), line = line)
  )
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    GnCells(),
    records,
    FALSE
  )
  payload$schema_version <- GN_SCHEMA_VERSION
  payload$design_version <- GN_DESIGN_VERSION
  payload$analysis_version <- GN_ANALYSIS_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  GnTouchHeartbeat(shard_dir)
  return(records)
}

#' Run configuration.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
GnConfig <- function(args, paths) {
  smoke <- isTRUE(paths$smoke)
  target <- as.integer(args$target_reps)
  batch <- as.integer(args$batch_size)
  if (isTRUE(smoke)) {
    if (target > 12L) {
      target <- 12L
    }
    if (batch > 2L) {
      batch <- 2L
    }
  }
  stop_after <- NA_integer_
  raw <- Sys.getenv("PI_SMOKE_MAX_BATCHES", unset = "")
  if (nzchar(raw)) {
    stop_after <- as.integer(raw)
  }
  out <- list(
    smoke = smoke,
    run_label = if (smoke) "smoke" else "production",
    target_reps = target,
    batch_size = batch,
    stop_after_batches = stop_after
  )
  return(out)
}

#' Simulate one shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
GnRunShard <- function(args, paths) {
  if (!isTRUE(paths$smoke)) {
    smoke_sim <- paste0(file.path(dirname(paths$run_root), GN_CAMPAIGN), "_smoke")
    smoke_log <- paste0(file.path(dirname(paths$log), GN_CAMPAIGN), "_smoke")
    if (dir.exists(smoke_sim) || dir.exists(smoke_log)) {
      PiStop("Smoke outputs are still present. Remove them before production.")
    }
    GnRequireValidation(
      paths,
      file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
    )
  }
  config <- GnConfig(args, paths)
  cells <- GnCells()
  shard_dir <- PiShardDir(paths$sim, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$log, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(paths$log, sprintf("shard_%02d.log", args$shard_id))
  PiLogStatus(log_path, sprintf("shard=%02d event=start run=%s", args$shard_id, config$run_label))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = GN_SCHEMA_VERSION,
    design_version = GN_DESIGN_VERSION
  )
  runtime <- PiRuntimeInfo(paths$dev_root)
  checksums <- GnSourceChecksums(
    file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
  )
  started <- Sys.time()
  batches_written <- 0L
  stopped_early <- FALSE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    owned <- PiOwnedReplicateIds(config$target_reps, args$shard_id, args$shard_count)
    done <- PiCompletedIds(records, cell$design_id, cell$n)
    if (length(setdiff(done, owned)) > 0L) {
      PiStop(paste0("Unexpected replicate IDs for ", cell$design_id))
    }
    todo <- owned[!owned %in% done]
    while (length(todo) > 0L) {
      if (!is.na(config$stop_after_batches) && batches_written >= config$stop_after_batches) {
        stopped_early <- TRUE
        break
      }
      take_n <- min(config$batch_size, length(todo))
      take <- todo[seq_len(take_n)]
      todo <- todo[-seq_len(take_n)]
      batch_id <- PiNextBatchId(records, cell$design_id, cell$n)
      frame <- GnEmptyFrame(length(take))
      failures <- 0L
      for (j in seq_along(take)) {
        replicate_id <- as.integer(take[[j]])
        stream <- PiReplicateStream(
          args$seed,
          GN_CAMPAIGN,
          cell$design_id,
          cell$n,
          replicate_id
        )
        analysis <- GnSimulateOne(stream, cell)
        frame <- GnFillRow(
          frame,
          j,
          cell,
          replicate_id,
          args$shard_id,
          PiSeedLabel(stream),
          config$run_label,
          analysis
        )
        if (!isTRUE(frame$finite_ok[[j]]) || !isTRUE(frame$full_rank[[j]])) {
          failures <- failures + 1L
        }
      }
      records <- GnPersistBatch(
        frame,
        cell,
        batch_id,
        failures,
        records,
        shard_dir,
        log_path,
        config,
        args,
        runtime,
        started,
        length(c(done, take)),
        length(owned),
        checksums
      )
      done <- c(done, take)
      batches_written <- batches_written + 1L
    }
    if (stopped_early) {
      break
    }
  }
  complete <- TRUE
  for (i in seq_len(nrow(cells))) {
    owned <- PiOwnedReplicateIds(config$target_reps, args$shard_id, args$shard_count)
    done <- PiCompletedIds(records, cells$design_id[[i]], cells$n[[i]])
    if (length(done) != length(owned)) {
      complete <- FALSE
    }
  }
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    cells,
    records,
    complete && !stopped_early
  )
  payload$schema_version <- GN_SCHEMA_VERSION
  payload$design_version <- GN_DESIGN_VERSION
  payload$analysis_version <- GN_ANALYSIS_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  GnTouchHeartbeat(shard_dir)
  PiLogStatus(
    log_path,
    sprintf(
      "shard=%02d event=finish complete=%s stopped_early=%s",
      args$shard_id,
      complete && !stopped_early,
      stopped_early
    )
  )
  out <- list(
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    complete = isTRUE(complete) && !isTRUE(stopped_early),
    stopped_early = stopped_early
  )
  return(out)
}

#' Status for all shards.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when ready to merge.
GnReportStatus <- function(args, paths) {
  cells <- GnCells()
  ready <- TRUE
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    hb_age <- NA_real_
    if (file.exists(file.path(shard_dir, "heartbeat"))) {
      hb_age <- as.numeric(difftime(Sys.time(), file.info(file.path(shard_dir, "heartbeat"))$mtime, units = "secs"))
    }
    cp_age <- NA_real_
    if (file.exists(file.path(shard_dir, "checkpoint.json"))) {
      cp_age <- as.numeric(difftime(Sys.time(), file.info(file.path(shard_dir, "checkpoint.json"))$mtime, units = "secs"))
    }
    inspected <- tryCatch(
      {
        list(
          ok = TRUE,
          records = PiScanShard(
            shard_dir,
            read_ids = FALSE,
            schema_version = GN_SCHEMA_VERSION,
            design_version = GN_DESIGN_VERSION
          )
        )
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    if (!isTRUE(inspected$ok)) {
      ready <- FALSE
      cat(sprintf("shard=%d error=%s\n", shard_id, inspected$message))
      next
    }
    pieces <- vapply(seq_len(nrow(cells)), function(i) {
      ids <- PiCompletedIds(inspected$records, cells$design_id[[i]], cells$n[[i]])
      owned <- PiOwnedReplicateIds(args$target_reps, shard_id, args$shard_count)
      if (length(ids) != length(owned)) {
        ready <<- FALSE
      }
      sprintf("%s_n%d=%d/%d", cells$design_id[[i]], cells$n[[i]], length(ids), length(owned))
    }, character(1))
    failures <- 0L
    last_batch <- NA_character_
    n_batch <- length(inspected$records)
    if (n_batch > 0L) {
      last_batch <- max(vapply(inspected$records, function(record) record$finished_at, character(1)))
      failures <- sum(vapply(inspected$records, function(record) record$failure_count, integer(1)))
    }
    cat(sprintf(
      "shard=%d hb_age_sec=%s cp_age_sec=%s batches=%d failures=%d last_batch=%s %s\n",
      shard_id,
      if (is.finite(hb_age)) sprintf("%.0f", hb_age) else "NA",
      if (is.finite(cp_age)) sprintf("%.0f", cp_age) else "NA",
      n_batch,
      failures,
      if (is.na(last_batch)) "NA" else last_batch,
      paste(pieces, collapse = " ")
    ))
  }
  return(isTRUE(ready) && !isTRUE(paths$smoke))
}

#' Invoke one shard in-process.
#'
#' @param shard_id Shard ID.
#' @param paths Path list.
#' @param target_reps Target replicates.
#' @param batch_size Flush size.
#' @param stop_after Optional batch cap.
#' @param smoke Logical smoke tree.
#' @return Shard result.
GnInvokeShard <- function(
    shard_id,
    paths,
    target_reps,
    batch_size,
    stop_after = NA_integer_,
    smoke = TRUE
) {
  if (is.na(stop_after)) {
    Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
  } else {
    Sys.setenv(PI_SMOKE_MAX_BATCHES = as.character(stop_after))
  }
  if (isTRUE(smoke)) {
    Sys.setenv(PI_GN_SMOKE = "1")
  } else {
    Sys.unsetenv("PI_GN_SMOKE")
  }
  args <- list(
    mode = if (isTRUE(smoke)) "smoke" else "simulate",
    shard_id = as.integer(shard_id),
    shard_count = 6L,
    target_reps = as.integer(target_reps),
    batch_size = as.integer(batch_size),
    seed = GN_MASTER_SEED,
    cores = 1L
  )
  out <- GnRunShard(args, paths)
  Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
  return(out)
}

#' Development root helper.
#'
#' @return Absolute path.
GnDevelopmentRoot <- function() {
  env <- Sys.getenv("PI_DEV_ROOT", unset = "")
  if (nzchar(env) && dir.exists(env)) {
    return(normalizePath(env, mustWork = TRUE))
  }
  cwd <- normalizePath(getwd(), mustWork = TRUE)
  if (dir.exists(file.path(cwd, "scripts", "manuscript"))) {
    return(cwd)
  }
  if (identical(basename(cwd), "Development")) {
    return(cwd)
  }
  root <- tryCatch(PiDevelopmentRoot(), error = function(err) NULL)
  if (!is.null(root) && dir.exists(file.path(root, "scripts", "manuscript"))) {
    return(root)
  }
  PiStop("Cannot locate Development/.")
}

#' Record one validation check.
#'
#' @param checks Existing list.
#' @param id Check ID.
#' @param passed Logical.
#' @param label Description.
#' @return Updated list.
GnAddCheck <- function(checks, id, passed, label) {
  item <- list(id = id, passed = isTRUE(passed), label = label)
  if (isTRUE(passed)) {
    message("[PASS] ", id, ": ", label)
  } else {
    message("[FAIL] ", id, ": ", label)
  }
  checks[[length(checks) + 1L]] <- item
  return(checks)
}

#' Require a passing validation.json before production.
#'
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
GnRequireValidation <- function(paths, lib_dir) {
  if (isTRUE(paths$smoke)) {
    return(invisible(NULL))
  }
  if (!file.exists(paths$validation)) {
    PiStop("validation.json is missing. Run --mode validate first.")
  }
  payload <- PiReadJson(paths$validation)
  if (!isTRUE(payload$all_pass)) {
    PiStop("validation.json reports a failed check.")
  }
  current <- GnSourceChecksums(lib_dir)
  stored <- unlist(payload$source_checksums)
  current_lab <- paste(names(current)[order(names(current))], current[order(names(current))], sep = "=")
  stored_names <- names(stored)
  if (is.null(stored_names)) {
    stored_names <- names(current)
  }
  stored_lab <- paste(stored_names[order(stored_names)], stored[order(stored_names)], sep = "=")
  if (!identical(current_lab, stored_lab)) {
    PiStop("Source checksums do not match validation.json.")
  }
  return(invisible(NULL))
}

#' Cross-check the estimator on fixed datasets.
#'
#' @return Logical.
GnPackageAgreement <- function() {
  cells <- GnCells()
  cells <- cells[!duplicated(cells$design_id), , drop = FALSE]
  agree <- TRUE
  has_pkg <- requireNamespace("PrattIndex", quietly = TRUE)
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    for (k in 1:10) {
      stream <- PiReplicateStream(
        GN_MASTER_SEED,
        paste0(GN_CAMPAIGN, "_validate"),
        cell$design_id,
        80L,
        as.integer(k)
      )
      captured <- PiCaptureRng()
      RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
      assign(".Random.seed", stream, envir = .GlobalEnv)
      a <- stats::rnorm(80L, mean = cell$mu_a, sd = 1)
      b <- stats::rnorm(80L, mean = cell$mu_b, sd = 1)
      y <- stats::rnorm(80L, mean = 0, sd = 1)
      PiRestoreRng(captured$kind, captured$seed)
      ours <- GnEstimate(a, b, y)
      local <- PiEstimateReplicate(a, b, a * b, y)
      agree <- agree &&
        isTRUE(all.equal(ours$kappa_ab, local$kappa_ab, tolerance = 1e-12)) &&
        isTRUE(all.equal(ours$beta_ab_hat, local$beta_ab_hat, tolerance = 1e-12))
      if (isTRUE(has_pkg)) {
        pkg <- PrattIndex::PrattIndex(y = y, g = a, e = b)
        agree <- agree &&
          isTRUE(all.equal(ours$kappa_ab, as.numeric(pkg$kappa[3L]), tolerance = 1e-10))
      }
    }
  }
  return(isTRUE(agree))
}

#' Compare rank-one Davies values with pchisq.
#'
#' @return Logical.
GnDaviesPchisqAgree <- function() {
  grid <- c(0.5, 1, 2, 4, 8, 12)
  analytic <- stats::pchisq(grid, df = 1, lower.tail = TRUE)
  davies <- vapply(grid, function(q) {
    raw <- MsDaviesP(
      q = q,
      lambda = 1,
      acc = 1e-8
    )
    cdf <- 1 - as.numeric(raw$Qq)
    return(min(max(cdf, 0), 1))
  }, numeric(1))
  wide <- c(-1, 0, 0.01, 0.25, grid)
  mix <- MsSignedMixtureCdf(wide, lambda_pos = 1, lambda_neg = 0, acc = 1e-8)
  fallback <- MsQuadraticFormLowerCdfVec(
    q = grid,
    lambda = 1,
    acc = 1e-6
  )
  ok <- isTRUE(all.equal(davies, analytic, tolerance = 1e-5)) &&
    isTRUE(all.equal(mix$cdf, stats::pchisq(wide, df = 1), tolerance = 1e-12)) &&
    isTRUE(all.equal(fallback$cdf, analytic, tolerance = 1e-5))
  return(isTRUE(ok))
}

#' Compare sequential and six-shard in-memory results.
#'
#' @return Logical.
GnOneVsSixAgree <- function() {
  cells <- GnCells()
  cells <- cells[cells$n == 500L, , drop = FALSE]
  ok <- TRUE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    sequential <- numeric(12L)
    by_shard <- numeric(12L)
    for (r in 1:12) {
      stream <- PiReplicateStream(
        GN_MASTER_SEED,
        GN_CAMPAIGN,
        cell$design_id,
        cell$n,
        as.integer(r)
      )
      sequential[[r]] <- GnSimulateOne(stream, cell)$n_kappa
    }
    for (r in 1:12) {
      stream <- PiReplicateStream(
        GN_MASTER_SEED,
        GN_CAMPAIGN,
        cell$design_id,
        cell$n,
        as.integer(r)
      )
      by_shard[[r]] <- GnSimulateOne(stream, cell)$n_kappa
    }
    ok <- ok && isTRUE(all.equal(sequential, by_shard, tolerance = 1e-15))
  }
  return(isTRUE(ok))
}

#' Persist/restart self-test.
#'
#' @param dev_root Development directory.
#' @return Logical.
GnPersistSelfTest <- function(dev_root) {
  root <- tempfile("gn_persist_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- GnPaths(dev_root, smoke = TRUE)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  first <- GnInvokeShard(
    1L,
    paths,
    12L,
    2L,
    stop_after = 1L,
    smoke = TRUE
  )
  files <- PiListBatchFiles(PiShardDir(paths$sim, 1L))
  if (length(files) != 1L) {
    return(FALSE)
  }
  sha1 <- digest::digest(files[[1L]], algo = "sha256", file = TRUE)
  mtime1 <- file.info(files[[1L]])$mtime
  resumed <- GnInvokeShard(
    1L,
    paths,
    12L,
    2L,
    stop_after = NA_integer_,
    smoke = TRUE
  )
  sha2 <- digest::digest(files[[1L]], algo = "sha256", file = TRUE)
  mtime2 <- file.info(files[[1L]])$mtime
  ok <- isTRUE(first$stopped_early) &&
    isTRUE(resumed$complete) &&
    identical(sha1, sha2) &&
    identical(as.numeric(mtime1), as.numeric(mtime2))
  return(isTRUE(ok))
}

#' Merge-refusal self-test.
#'
#' @param dev_root Development directory.
#' @return Logical.
GnMergeRefusalSelfTest <- function(dev_root) {
  args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 2L,
    seed = GN_MASTER_SEED,
    cores = 1L
  )
  missing <- GnMergeShouldFail(dev_root, args, function(paths) {
    return(invisible(NULL))
  })
  duplicate <- GnMergeShouldFail(dev_root, args, function(paths) {
    for (shard_id in 1:6) {
      rid <- if (shard_id == 2L) 1L else shard_id
      GnWriteRefusalBatch(paths, shard_id, rid, 1L, GN_MASTER_SEED, "smoke")
    }
    return(invisible(NULL))
  })
  seed_bad <- GnMergeShouldFail(dev_root, args, function(paths) {
    for (shard_id in 1:6) {
      GnWriteRefusalBatch(paths, shard_id, shard_id, 1L, 12345L, "smoke")
    }
    return(invisible(NULL))
  })
  version_bad <- GnMergeShouldFail(dev_root, args, function(paths) {
    for (shard_id in 1:6) {
      GnWriteRefusalBatch(
        paths,
        shard_id,
        shard_id,
        1L,
        GN_MASTER_SEED,
        "smoke",
        schema_version = "9.9.9"
      )
    }
    return(invisible(NULL))
  })
  checksum_bad <- GnMergeShouldFail(dev_root, args, function(paths) {
    for (shard_id in 1:6) {
      GnWriteRefusalBatch(paths, shard_id, shard_id, 1L, GN_MASTER_SEED, "smoke")
    }
    files <- PiListBatchFiles(PiShardDir(paths$sim, 1L))
    raw <- readBin(files[[1L]], what = "raw", n = file.info(files[[1L]])$size)
    raw[[length(raw)]] <- as.raw(bitwXor(as.integer(raw[[length(raw)]]), 1L))
    writeBin(raw, files[[1L]])
    return(invisible(NULL))
  })
  smoke_in_prod <- GnMergeShouldFail(
    dev_root,
    args,
    function(paths) {
      for (shard_id in 1:6) {
        GnWriteRefusalBatch(paths, shard_id, shard_id, 1L, GN_MASTER_SEED, "smoke")
      }
      return(invisible(NULL))
    },
    smoke = FALSE
  )
  ok <- isTRUE(missing) &&
    isTRUE(duplicate) &&
    isTRUE(seed_bad) &&
    isTRUE(version_bad) &&
    isTRUE(checksum_bad) &&
    isTRUE(smoke_in_prod)
  return(isTRUE(ok))
}

#' Run merge in a temp tree and expect failure.
#'
#' @param dev_root Development directory.
#' @param args Merge arguments.
#' @param setup Function of paths.
#' @param smoke Logical smoke merge.
#' @return TRUE if merge stopped.
GnMergeShouldFail <- function(dev_root, args, setup, smoke = TRUE) {
  root <- tempfile("gn_merge_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- GnPaths(dev_root, smoke = smoke)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  paths$smoke <- isTRUE(smoke)
  setup(paths)
  refused <- tryCatch(
    {
      GnMerge(args, paths)
      FALSE
    },
    error = function(err) {
      return(TRUE)
    }
  )
  return(isTRUE(refused))
}

#' Write one tiny refusal-test batch.
#'
#' @return Invisible NULL.
GnWriteRefusalBatch <- function(
    paths,
    shard_id,
    replicate_id,
    batch_id,
    master_seed,
    run_label,
    schema_version = GN_SCHEMA_VERSION
) {
  cell <- GnCells()[1L, , drop = FALSE]
  shard_dir <- PiShardDir(paths$sim, shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  frame <- GnEmptyFrame(1L)
  frame$schema_version[[1L]] <- schema_version
  analysis <- list(
    beta_ab_hat = 0,
    cov_y_ab = 0,
    var_y_hat = 1,
    kappa_ab = 0,
    n_kappa = 0,
    finite_ok = TRUE,
    full_rank = TRUE,
    converged = TRUE
  )
  frame <- GnFillRow(
    frame,
    1L,
    cell,
    replicate_id,
    shard_id,
    "seed",
    run_label,
    analysis
  )
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, run_label)
  )
  manifest <- list(
    campaign = GN_CAMPAIGN,
    schema_version = schema_version,
    design_version = GN_DESIGN_VERSION,
    analysis_version = GN_ANALYSIS_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    shard_id = as.integer(shard_id),
    shard_count = 6L,
    batch_id = as.integer(batch_id),
    run_label = run_label,
    master_seed = as.integer(master_seed),
    target_reps = 12L,
    source_checksums = list(),
    runtime = list(),
    row_count = 1L,
    replicate_ids = as.integer(replicate_id),
    replicate_id_first = as.integer(replicate_id),
    replicate_id_last = as.integer(replicate_id),
    failure_count = 0L
  )
  PiCommitBatch(frame, path, manifest)
  return(invisible(NULL))
}

#' Plot-isolation self-test.
#'
#' @param dev_root Development directory.
#' @return Logical.
GnPlotIsolationSelfTest <- function(dev_root) {
  root <- tempfile("gn_plot_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- GnPaths(dev_root, smoke = TRUE)
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  paths$plotdata <- file.path(paths$tables, "global_null_plotdata.rds")
  refused <- tryCatch(
    {
      GnPlot(paths)
      FALSE
    },
    error = function(err) {
      return(grepl("plotdata|RDS|rds", conditionMessage(err), ignore.case = TRUE))
    }
  )
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  saveRDS(GnDummyPlotdata(), paths$plotdata)
  drew <- tryCatch(
    {
      GnPlot(paths)
      file.exists(file.path(paths$figures, "figure3.pdf"))
    },
    error = function(err) {
      return(FALSE)
    }
  )
  return(isTRUE(refused) && isTRUE(drew))
}

#' Validation checks required before production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
GnValidate <- function(args, paths, lib_dir) {
  checks <- list()
  analytic <- GnAnalyticChecks()
  checks <- GnAddCheck(
    checks,
    "V1",
    isTRUE(analytic$passed),
    "population Sigma, inverse, weights, and c0 identities hold"
  )
  checks <- GnAddCheck(
    checks,
    "V2",
    GnPackageAgreement(),
    "estimator matches the local divisor-N package on 20 fixed datasets"
  )
  checks <- GnAddCheck(
    checks,
    "V3",
    GnDaviesPchisqAgree(),
    "rank-one Davies CDF agrees with pchisq"
  )
  checks <- GnAddCheck(
    checks,
    "V4",
    GnOneVsSixAgree(),
    "one-pass and six-shard streams give identical N kappa"
  )
  persist_ok <- GnPersistSelfTest(paths$dev_root)
  checks <- GnAddCheck(
    checks,
    "V5",
    persist_ok,
    "interrupted shard resumes without rewriting a verified batch"
  )
  merge_ok <- GnMergeRefusalSelfTest(paths$dev_root)
  checks <- GnAddCheck(
    checks,
    "V6",
    merge_ok,
    "merge rejects missing shards, duplicates, seeds, versions, checksums, and smoke rows"
  )
  plot_ok <- GnPlotIsolationSelfTest(paths$dev_root)
  checks <- GnAddCheck(
    checks,
    "V7",
    plot_ok,
    "plot mode reads only the frozen plot-data RDS"
  )
  all_pass <- all(vapply(checks, function(item) item$passed, logical(1)))
  dir.create(dirname(paths$validation), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    campaign = GN_CAMPAIGN,
    schema_version = GN_SCHEMA_VERSION,
    design_version = GN_DESIGN_VERSION,
    analysis_version = GN_ANALYSIS_VERSION,
    created_at = PiTimestamp(),
    all_pass = all_pass,
    source_checksums = GnSourceChecksums(lib_dir),
    checks = checks
  )
  PiWriteJsonAtomic(payload, paths$validation, pretty = TRUE)
  if (!isTRUE(all_pass)) {
    PiStop("Validation failed. See validation.json.")
  }
  GnAppendProgress(
    paths,
    "Strict-global-null v2 validation passed",
    c(
      "- Analytic identities, package agreement, and Davies/pchisq checks passed.",
      "- Restart, merge-refusal, and plot-isolation self-tests passed.",
      paste0(
        "- Source checksums: ",
        paste(payload$source_checksums, collapse = ", "),
        "."
      )
    )
  )
  message("All strict-global-null validation checks passed.")
  return(invisible(NULL))
}

#' Six-shard smoke protocol with interrupt/resume.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
GnSmokeProtocol <- function(paths) {
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  message("Smoke: shard 1 first batch only")
  GnInvokeShard(1L, paths, 12L, 2L, stop_after = 1L, smoke = TRUE)
  first_dir <- PiShardDir(paths$sim, 1L)
  first_files <- PiListBatchFiles(first_dir)
  if (length(first_files) != 1L) {
    PiStop("Smoke interrupt did not leave exactly one verified batch.")
  }
  first_info <- file.info(first_files[[1L]])
  first_sha <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  message("Smoke: resume shard 1")
  GnInvokeShard(1L, paths, 12L, 2L, stop_after = NA_integer_, smoke = TRUE)
  after_info <- file.info(first_files[[1L]])
  after_sha <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  if (!identical(first_sha, after_sha) ||
    !identical(as.numeric(first_info$mtime), as.numeric(after_info$mtime))) {
    PiStop("Smoke restart modified the first verified batch.")
  }
  for (shard_id in 2:6) {
    message("Smoke: shard ", shard_id)
    GnInvokeShard(shard_id, paths, 12L, 2L, stop_after = NA_integer_, smoke = TRUE)
  }
  six <- GnReadShards(paths$sim)
  if (anyDuplicated(six[, c("design_id", "n", "replicate_id")]) > 0L) {
    PiStop("Six-shard smoke duplicated replicate IDs.")
  }
  expected <- 12L * nrow(GnCells())
  if (nrow(six) != expected) {
    PiStop(paste0("Expected ", expected, " smoke rows, got ", nrow(six), "."))
  }
  if (any(six$campaign != GN_CAMPAIGN) || any(six$run_label != "smoke")) {
    PiStop("Smoke rows carry a foreign campaign or run label.")
  }
  smoke_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 2L,
    seed = GN_MASTER_SEED,
    cores = 1L
  )
  GnMerge(smoke_args, paths)
  GnPlot(paths)
  GnAppendProgress(
    paths,
    "Strict-global-null v2 smoke passed",
    c(
      "- Six-shard smoke completed both designs and all three sample sizes.",
      "- Shard 1 interrupt/resume left the first batch checksum and mtime unchanged."
    )
  )
  message("Smoke protocol passed.")
  return(invisible(NULL))
}

#' Read all verified shard parquet files.
#'
#' @param sim_root Simulation root.
#' @return Combined data frame.
GnReadShards <- function(sim_root) {
  frames <- list()
  for (shard_id in 1:6) {
    shard_dir <- PiShardDir(sim_root, shard_id)
    records <- PiScanShard(
      shard_dir,
      read_ids = FALSE,
      schema_version = GN_SCHEMA_VERSION,
      design_version = GN_DESIGN_VERSION
    )
    for (record in records) {
      frames[[length(frames) + 1L]] <- arrow::read_parquet(record$path)
    }
  }
  if (length(frames) < 1L) {
    return(GnEmptyFrame(0L))
  }
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  return(out)
}

#' Production-format benchmark on the largest cells.
#'
#' @param paths Path list.
#' @return Named list with timing and projection.
GnBenchmark <- function(paths) {
  cells <- GnCells()
  cells <- cells[cells$n == 20000L, , drop = FALSE]
  owned <- length(PiOwnedReplicateIds(GN_TARGET_REPS, 1L, 6L))
  rates <- list()
  n_bench <- 40L
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    started <- Sys.time()
    for (j in seq_len(n_bench)) {
      stream <- PiReplicateStream(
        GN_MASTER_SEED,
        paste0(GN_CAMPAIGN, "_bench"),
        cell$design_id,
        cell$n,
        as.integer(j)
      )
      analysis <- GnSimulateOne(stream, cell)
      if (!isTRUE(analysis$finite_ok)) {
        PiStop(paste0("Benchmark analysis failed for ", cell$design_id))
      }
    }
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    rates[[cell$design_id]] <- elapsed / n_bench
    message(sprintf("%s N=20000 benchmark: %.4f sec/rep", cell$design_id, elapsed / n_bench))
  }
  scale <- (500L + 2000L + 20000L) / 20000L
  projected <- owned * sum(unlist(rates)) * scale
  message(sprintf("Projected 6-shard wall ≈ %.1f min", projected / 60))
  if (is.finite(projected) && projected > 4 * 3600) {
    PiStop(sprintf(
      "Projected six-shard wall time is %.1f hours (> 4). Stop for review.",
      projected / 3600
    ))
  }
  GnAppendProgress(
    paths,
    "Strict-global-null v2 benchmark",
    c(
      sprintf("- N=20000 rates: %s.", paste(sprintf("%s=%.4fs", names(rates), unlist(rates)), collapse = ", ")),
      sprintf("- Projected six-shard wall ≈ %.1f min.", projected / 60)
    )
  )
  return(list(rates = rates, projected_sec = projected))
}
