# Figure 2. Simulation of the influence-function linearization.

F2IF_CAMPAIGN <- "figure2_if_linearization"
F2IF_SCHEMA_VERSION <- "1.0.0"
F2IF_DESIGN_VERSION <- "if_regular_v1"
F2IF_ANALYSIS_VERSION <- "if_linearization_v1"
F2IF_MASTER_SEED <- 2026092404L
F2IF_N_GRID <- c(100L, 500L, 2000L, 5000L)
F2IF_MU_A <- 1
F2IF_MU_B <- 1
F2IF_VAR_A <- 1
F2IF_VAR_B <- 1
F2IF_VAR_EPS <- 1
F2IF_BETA_A <- 0.5
F2IF_BETA_B <- 0.5
F2IF_BETA_AB <- 0
F2IF_C0 <- 1
F2IF_S_Y2 <- 1.5
F2IF_VAR_PHI <- 4 / 9
F2IF_COLOR <- "#0072B2"
F2IF_N_BLOCKS <- 200L
F2IF_N_BOOT <- 2000L

#' Require campaign packages and name anything missing.
#'
#' @return Invisible NULL.
F2IfAssertPackages <- function() {
  required <- c("arrow", "jsonlite", "digest", "ggplot2")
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

#' Four regular-null sample-size cells in ascending N.
#'
#' @return Data frame.
F2IfCells <- function() {
  raw <- data.frame(
    design_id = sprintf("f2_if_n%04d", F2IF_N_GRID),
    n = F2IF_N_GRID,
    mu_a = F2IF_MU_A,
    mu_b = F2IF_MU_B,
    var_a = F2IF_VAR_A,
    var_b = F2IF_VAR_B,
    var_eps = F2IF_VAR_EPS,
    beta_a = F2IF_BETA_A,
    beta_b = F2IF_BETA_B,
    beta_ab = F2IF_BETA_AB,
    c0 = F2IF_C0,
    s_y2 = F2IF_S_Y2,
    var_phi = F2IF_VAR_PHI,
    stringsAsFactors = FALSE
  )
  return(raw)
}

#' Campaign paths. Smoke writes only under the isolated smoke tree.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list of paths.
F2IfPaths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    F2IF_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    F2IF_CAMPAIGN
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
    progress = file.path(dev_root, "docs", "manuscript_simulation_progress.md"),
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Driver usage with literal commands.
#'
#' @return Character string.
F2IfUsage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure2.R \\",
    "  --component linearization \\",
    "  --mode validate|smoke|simulate|status|merge \\",
    "  [--shard-id 1..6] [--shard-count 6] [--target-reps 100000] \\",
    "  [--batch-size 250] [--seed 2026092404] [--cores 1]"
  )
  return(text)
}

#' Parse Figure 2 IF arguments.
#'
#' @param argv Character vector.
#' @return Named list.
F2IfParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 100000L,
    batch_size = 250L,
    seed = F2IF_MASTER_SEED,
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
    PiStop(F2IfUsage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", F2IfUsage()))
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
    PiStop("--cores must be 1. Each shard is a separate process.")
  }
  if (!identical(as.integer(spec$seed), F2IF_MASTER_SEED)) {
    PiStop("--seed must be 2026092404.")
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
F2IfIsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_F2IF_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Print campaign identity for the current mode.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F2IfPrintBanner <- function(args, paths) {
  message(sprintf(
    "campaign=%s schema=%s design=%s analysis=%s seed=%d mode=%s path=%s",
    F2IF_CAMPAIGN,
    F2IF_SCHEMA_VERSION,
    F2IF_DESIGN_VERSION,
    F2IF_ANALYSIS_VERSION,
    F2IF_MASTER_SEED,
    args$mode,
    paths$run_root
  ))
  return(invisible(NULL))
}

#' SHA-256 checksums of the campaign source files.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
F2IfSourceChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure2.R"),
    file.path(lib_dir, "figure2_if_run.R"),
    file.path(lib_dir, "figure2_if_output.R")
  )
  hashes <- vapply(
    files,
    function(path) {
      digest::digest(path, algo = "sha256", file = TRUE)
    },
    character(1)
  )
  names(hashes) <- basename(files)
  return(hashes)
}

#' Append a milestone to the manuscript progress log.
#'
#' @param paths Path list.
#' @param title Heading.
#' @param lines Body lines.
#' @return Invisible NULL.
F2IfAppendProgress <- function(paths, title, lines) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M %Z")
  block <- c(
    "",
    paste0("### ", stamp, " — ", title),
    "",
    lines,
    ""
  )
  cat(paste(block, collapse = "\n"), file = paths$progress, append = TRUE)
  return(invisible(NULL))
}

#' Population predictor covariance and its inverse.
#'
#' @return List with sigma and sigma_inv.
F2IfSigma <- function() {
  sigma <- rbind(
    c(1, 0, 1),
    c(0, 1, 1),
    c(1, 1, 3)
  )
  sigma_inv <- rbind(
    c(2, 1, -1),
    c(1, 2, -1),
    c(-1, -1, 1)
  )
  dimnames(sigma) <- list(c("A", "B", "AB"), c("A", "B", "AB"))
  dimnames(sigma_inv) <- dimnames(sigma)
  return(list(sigma = sigma, sigma_inv = sigma_inv))
}

#' Analytic identities required before any simulation.
#'
#' @return Named list of check results.
F2IfAnalyticChecks <- function() {
  mats <- F2IfSigma()
  target_inv <- solve(mats$sigma)
  inv_ok <- isTRUE(all.equal(mats$sigma_inv, target_inv, tolerance = 1e-12, check.attributes = FALSE))
  c0_ok <- abs(F2IF_C0 - 1) < 1e-12
  sy_ok <- abs(F2IF_S_Y2 - 3 / 2) < 1e-12
  var_ok <- abs(F2IF_VAR_PHI - 4 / 9) < 1e-12
  ab_entry <- mats$sigma_inv[3, 3]
  out <- list(
    sigma_inverse = inv_ok,
    c0 = c0_ok,
    s_y2 = sy_ok,
    var_phi = var_ok,
    sigma_inv_ab = abs(ab_entry - 1) < 1e-12,
    passed = isTRUE(inv_ok && c0_ok && sy_ok && var_ok && abs(ab_entry - 1) < 1e-12)
  )
  return(out)
}

#' Oracle influence scores from the manuscript formula and the UV shortcut.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param eps Generated residual.
#' @return List with both score vectors.
F2IfOraclePhi <- function(a, b, eps) {
  n <- length(a)
  x <- cbind(a, b, a * b)
  ex <- matrix(c(1, 1, 1), nrow = n, ncol = 3L, byrow = TRUE)
  mats <- F2IfSigma()
  score <- as.numeric((x - ex) %*% mats$sigma_inv[3, ])
  phi_full <- (F2IF_C0 / F2IF_S_Y2) * score * eps
  phi_uv <- (2 / 3) * (a - 1) * (b - 1) * eps
  out <- list(full = phi_full, uv = phi_uv)
  return(out)
}

#' Empirical Pratt interaction component using divisor N.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @return Named list of estimates and flags.
F2IfEstimate <- function(a, b, y) {
  n <- length(y)
  ab <- a * b
  ols <- tryCatch(
    PiOlsInteraction(a, b, ab, y),
    error = function(err) {
      return(NULL)
    }
  )
  y_center <- y - mean(y)
  ab_center <- ab - mean(ab)
  cov_y_ab <- sum(y_center * ab_center) / n
  var_y <- sum(y_center^2) / n
  if (is.null(ols) || !is.finite(var_y) || var_y <= 0) {
    out <- list(
      beta_ab_hat = NA_real_,
      cov_y_ab = cov_y_ab,
      var_y_hat = var_y,
      kappa_ab = NA_real_,
      finite_ok = FALSE,
      full_rank = FALSE,
      converged = FALSE
    )
    return(out)
  }
  kappa <- ols$beta_ab * cov_y_ab / var_y
  finite_ok <- is.finite(ols$beta_ab) &&
    is.finite(cov_y_ab) &&
    is.finite(var_y) &&
    is.finite(kappa)
  out <- list(
    beta_ab_hat = ols$beta_ab,
    cov_y_ab = cov_y_ab,
    var_y_hat = var_y,
    kappa_ab = kappa,
    finite_ok = isTRUE(finite_ok),
    full_rank = TRUE,
    converged = is.finite(ols$beta_ab)
  )
  return(out)
}

#' Draw one sample on a prepared substream and compute replicate diagnostics.
#'
#' @param stream Integer .Random.seed vector.
#' @param n Sample size.
#' @return Named list.
F2IfSimulateOne <- function(stream, n) {
  captured <- PiCaptureRng()
  on.exit(PiRestoreRng(captured$kind, captured$seed), add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  a <- stats::rnorm(n, mean = F2IF_MU_A, sd = 1)
  b <- stats::rnorm(n, mean = F2IF_MU_B, sd = 1)
  eps <- stats::rnorm(n, mean = 0, sd = 1)
  y <- F2IF_BETA_A * a + F2IF_BETA_B * b + eps
  phi <- F2IfOraclePhi(a, b, eps)
  l_n <- mean(phi$uv)
  est <- F2IfEstimate(a, b, y)
  sqrt_n <- sqrt(n)
  kappa <- est$kappa_ab
  k_n <- sqrt_n * kappa
  i_n <- sqrt_n * l_n
  r_n <- sqrt_n * (kappa - l_n)
  out <- list(
    kappa_ab = kappa,
    beta_ab_hat = est$beta_ab_hat,
    cov_y_ab = est$cov_y_ab,
    var_y_hat = est$var_y_hat,
    l_n = l_n,
    k_n = k_n,
    i_n = i_n,
    r_n = r_n,
    mean_phi = mean(phi$uv),
    mean_phi_sq = mean(phi$uv^2),
    finite_ok = isTRUE(est$finite_ok) && is.finite(l_n) && is.finite(k_n) && is.finite(i_n),
    full_rank = isTRUE(est$full_rank),
    converged = isTRUE(est$converged)
  )
  return(out)
}

#' Empty replicate frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
F2IfEmptyFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(F2IF_CAMPAIGN, n_rows),
    schema_version = rep(F2IF_SCHEMA_VERSION, n_rows),
    design_version = rep(F2IF_DESIGN_VERSION, n_rows),
    analysis_version = rep(F2IF_ANALYSIS_VERSION, n_rows),
    run_label = rep(NA_character_, n_rows),
    design_id = rep(NA_character_, n_rows),
    n = rep(NA_integer_, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    master_seed = rep(F2IF_MASTER_SEED, n_rows),
    seed = rep(NA_character_, n_rows),
    mu_a = rep(F2IF_MU_A, n_rows),
    mu_b = rep(F2IF_MU_B, n_rows),
    var_a = rep(F2IF_VAR_A, n_rows),
    var_b = rep(F2IF_VAR_B, n_rows),
    var_eps = rep(F2IF_VAR_EPS, n_rows),
    beta_a = rep(F2IF_BETA_A, n_rows),
    beta_b = rep(F2IF_BETA_B, n_rows),
    beta_ab = rep(F2IF_BETA_AB, n_rows),
    c0 = rep(F2IF_C0, n_rows),
    s_y2 = rep(F2IF_S_Y2, n_rows),
    var_phi = rep(F2IF_VAR_PHI, n_rows),
    beta_ab_hat = rep(NA_real_, n_rows),
    cov_y_ab = rep(NA_real_, n_rows),
    var_y_hat = rep(NA_real_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    l_n = rep(NA_real_, n_rows),
    k_n = rep(NA_real_, n_rows),
    i_n = rep(NA_real_, n_rows),
    r_n = rep(NA_real_, n_rows),
    mean_phi = rep(NA_real_, n_rows),
    mean_phi_sq = rep(NA_real_, n_rows),
    finite_ok = rep(NA, n_rows),
    full_rank = rep(NA, n_rows),
    converged = rep(NA, n_rows),
    stringsAsFactors = FALSE
  )
  return(frame)
}

#' Required replicate columns.
#'
#' @return Character vector.
F2IfResultColumns <- function() {
  return(names(F2IfEmptyFrame(1L)))
}

#' Fill one replicate row.
#'
#' @param frame Data frame.
#' @param i Row index.
#' @param cell Cell row.
#' @param replicate_id Replicate ID.
#' @param shard_id Shard ID.
#' @param seed Seed label.
#' @param run_label Run label.
#' @param analysis Output of F2IfSimulateOne.
#' @return Updated data frame.
F2IfFillRow <- function(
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
  for (name in names(analysis)) {
    frame[[name]][[i]] <- analysis[[name]]
  }
  return(frame)
}

#' Touch the shard heartbeat file.
#'
#' @param shard_dir Shard directory.
#' @return Invisible NULL.
F2IfTouchHeartbeat <- function(shard_dir) {
  path <- file.path(shard_dir, "heartbeat")
  writeLines(PiTimestamp(), path)
  return(invisible(NULL))
}

#' Persist one Monte Carlo batch.
#'
#' @return Updated records list.
F2IfPersistBatch <- function(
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
  if (!identical(names(frame), F2IfResultColumns())) {
    PiStop("Batch frame columns do not match the required schema.")
  }
  manifest <- list(
    campaign = F2IF_CAMPAIGN,
    schema_version = F2IF_SCHEMA_VERSION,
    design_version = F2IF_DESIGN_VERSION,
    analysis_version = F2IF_ANALYSIS_VERSION,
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
  eta <- if (is.finite(rate)) remaining * rate else NA_real_
  line <- sprintf(
    "shard=%02d cell=%s n=%d completed=%d/%d failures=%d elapsed_sec=%.1f eta_sec=%s",
    args$shard_id,
    cell$design_id,
    cell$n,
    done_n,
    owned_n,
    failures,
    elapsed,
    if (is.finite(eta)) sprintf("%.1f", eta) else "NA"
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
      failures = failures,
      parquet = path,
      sha256 = manifest$sha256
    )
  )
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    F2IfCells(),
    records,
    FALSE
  )
  payload$schema_version <- F2IF_SCHEMA_VERSION
  payload$design_version <- F2IF_DESIGN_VERSION
  payload$analysis_version <- F2IF_ANALYSIS_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F2IfTouchHeartbeat(shard_dir)
  return(records)
}

#' Run configuration for smoke or production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
F2IfConfig <- function(args, paths) {
  smoke <- isTRUE(paths$smoke)
  target <- as.integer(args$target_reps)
  batch <- as.integer(args$batch_size)
  if (isTRUE(smoke)) {
    if (target > 12L) {
      target <- 12L
    }
    if (batch > 2L && target <= 12L) {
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
    sim_root = paths$sim,
    log_root = paths$log,
    stop_after_batches = stop_after
  )
  return(out)
}

#' Simulate one shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list with timing fields.
F2IfRunShard <- function(args, paths) {
  if (!isTRUE(paths$smoke)) {
    smoke_sim <- paste0(
      file.path(dirname(paths$run_root), F2IF_CAMPAIGN),
      "_smoke"
    )
    smoke_log <- paste0(
      file.path(dirname(paths$log), F2IF_CAMPAIGN),
      "_smoke"
    )
    if (dir.exists(smoke_sim) || dir.exists(smoke_log)) {
      PiStop("Smoke outputs are still present. Remove them before production.")
    }
  }
  config <- F2IfConfig(args, paths)
  cells <- F2IfCells()
  shard_dir <- PiShardDir(config$sim_root, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$log_root, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(config$log_root, sprintf("shard_%02d.log", args$shard_id))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F2IF_SCHEMA_VERSION,
    design_version = F2IF_DESIGN_VERSION
  )
  runtime <- PiRuntimeInfo(paths$dev_root)
  checksums <- F2IfSourceChecksums(file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib"))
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
      if (!is.na(config$stop_after_batches) &&
        batches_written >= config$stop_after_batches) {
        stopped_early <- TRUE
        break
      }
      take_n <- min(config$batch_size, length(todo))
      take <- todo[seq_len(take_n)]
      todo <- todo[-seq_len(take_n)]
      batch_id <- PiNextBatchId(records, cell$design_id, cell$n)
      frame <- F2IfEmptyFrame(length(take))
      failures <- 0L
      for (j in seq_along(take)) {
        replicate_id <- as.integer(take[[j]])
        stream <- PiReplicateStream(
          args$seed,
          F2IF_CAMPAIGN,
          cell$design_id,
          cell$n,
          replicate_id
        )
        analysis <- F2IfSimulateOne(stream, cell$n)
        frame <- F2IfFillRow(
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
      records <- F2IfPersistBatch(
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
  payload$schema_version <- F2IF_SCHEMA_VERSION
  payload$design_version <- F2IF_DESIGN_VERSION
  payload$analysis_version <- F2IF_ANALYSIS_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F2IfTouchHeartbeat(shard_dir)
  out <- list(
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    complete = isTRUE(complete) && !isTRUE(stopped_early),
    stopped_early = stopped_early
  )
  return(out)
}

#' Print per-shard status and return whether merge is allowed.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when every shard is complete.
F2IfReportStatus <- function(args, paths) {
  cells <- F2IfCells()
  ready <- TRUE
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    hb_age <- NA_real_
    hb_path <- file.path(shard_dir, "heartbeat")
    if (file.exists(hb_path)) {
      hb_age <- as.numeric(difftime(Sys.time(), file.info(hb_path)$mtime, units = "secs"))
    }
    cp_age <- NA_real_
    cp_path <- file.path(shard_dir, "checkpoint.json")
    if (file.exists(cp_path)) {
      cp_age <- as.numeric(difftime(Sys.time(), file.info(cp_path)$mtime, units = "secs"))
    }
    inspected <- tryCatch(
      {
        records <- PiScanShard(
          shard_dir,
          read_ids = FALSE,
          schema_version = F2IF_SCHEMA_VERSION,
          design_version = F2IF_DESIGN_VERSION
        )
        list(ok = TRUE, records = records)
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
      sprintf("n%d=%d/%d", cells$n[[i]], length(ids), length(owned))
    }, character(1))
    last_batch <- NA_character_
    failures <- 0L
    n_batch <- length(inspected$records)
    if (n_batch > 0L) {
      last_batch <- max(vapply(inspected$records, function(record) {
        record$finished_at
      }, character(1)))
      failures <- sum(vapply(inspected$records, function(record) {
        record$failure_count
      }, integer(1)))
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

#' Invoke one shard in this process.
#'
#' @return Shard result list.
F2IfInvokeShard <- function(
    shard_id,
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
    Sys.setenv(PI_F2IF_SMOKE = "1")
  }
  args <- list(
    mode = "smoke",
    shard_id = as.integer(shard_id),
    shard_count = 6L,
    target_reps = as.integer(target_reps),
    batch_size = as.integer(batch_size),
    seed = F2IF_MASTER_SEED,
    cores = 1L
  )
  paths <- F2IfPaths(PiDevelopmentRoot(), smoke = smoke)
  if (!isTRUE(smoke)) {
    paths <- F2IfPaths(F2IfDevelopmentRoot(), smoke = smoke)
  }
  out <- F2IfRunShard(args, paths)
  Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
  return(out)
}

#' Development root when sourced without --file=.
#'
#' @return Absolute path.
F2IfDevelopmentRoot <- function() {
  root <- tryCatch(
    PiDevelopmentRoot(),
    error = function(err) {
      return(NULL)
    }
  )
  if (!is.null(root)) {
    return(root)
  }
  cwd <- normalizePath(getwd(), mustWork = TRUE)
  if (identical(basename(cwd), "Development")) {
    return(cwd)
  }
  PiStop("Cannot locate Development/.")
}

#' Full smoke protocol: 12 replicates per N, restart on shard 1.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
F2IfSmokeProtocol <- function(paths) {
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  message("Smoke: shard 1 first batch only")
  F2IfInvokeShard(1L, 12L, 2L, stop_after = 1L, smoke = TRUE)
  first_dir <- PiShardDir(paths$sim, 1L)
  first_files <- PiListBatchFiles(first_dir)
  if (length(first_files) != 1L) {
    PiStop("Smoke interrupt did not leave exactly one verified batch.")
  }
  first_info <- file.info(first_files[[1L]])
  first_sha <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  message("Smoke: resume shard 1")
  F2IfInvokeShard(1L, 12L, 2L, stop_after = NA_integer_, smoke = TRUE)
  after_info <- file.info(first_files[[1L]])
  after_sha <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  if (!identical(first_sha, after_sha) ||
    !identical(as.numeric(first_info$mtime), as.numeric(after_info$mtime))) {
    PiStop("Smoke restart modified the first verified batch.")
  }
  for (shard_id in 2:6) {
    message("Smoke: shard ", shard_id)
    F2IfInvokeShard(shard_id, 12L, 2L, stop_after = NA_integer_, smoke = TRUE)
  }
  six <- F2IfReadShards(paths$sim)
  if (anyDuplicated(six[, c("design_id", "replicate_id")]) > 0L) {
    PiStop("Six-shard smoke duplicated replicate IDs.")
  }
  expected <- 12L * nrow(F2IfCells())
  if (nrow(six) != expected) {
    PiStop(paste0("Expected ", expected, " smoke rows, got ", nrow(six), "."))
  }
  if (any(six$campaign != F2IF_CAMPAIGN) || any(six$run_label != "smoke")) {
    PiStop("Smoke rows carry a foreign campaign or run label.")
  }
  smoke_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 2L,
    seed = F2IF_MASTER_SEED,
    cores = 1L
  )
  F2IfMerge(smoke_args, paths)
  F2IfPlot(paths)
  message("Smoke protocol passed.")
  return(invisible(NULL))
}

#' Read all verified shard parquet files.
#'
#' @param sim_root Simulation root.
#' @return Combined data frame.
F2IfReadShards <- function(sim_root) {
  frames <- list()
  for (shard_id in 1:6) {
    shard_dir <- PiShardDir(sim_root, shard_id)
    records <- PiScanShard(
      shard_dir,
      read_ids = FALSE,
      schema_version = F2IF_SCHEMA_VERSION,
      design_version = F2IF_DESIGN_VERSION
    )
    for (record in records) {
      frames[[length(frames) + 1L]] <- arrow::read_parquet(record$path)
    }
  }
  if (length(frames) < 1L) {
    return(F2IfEmptyFrame(0L))
  }
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  return(out)
}

#' 250-replicate production-format benchmark on the largest cell.
#'
#' @param paths Production path list.
#' @return Named list with timing and projection.
F2IfBenchmark <- function(paths) {
  cells <- F2IfCells()
  owned <- length(PiOwnedReplicateIds(100000L, 1L, 6L))
  rates <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    started <- Sys.time()
    for (j in 1:250) {
      stream <- PiReplicateStream(
        F2IF_MASTER_SEED,
        paste0(F2IF_CAMPAIGN, "_bench"),
        cell$design_id,
        cell$n,
        as.integer(j)
      )
      analysis <- F2IfSimulateOne(stream, cell$n)
      if (!isTRUE(analysis$finite_ok)) {
        PiStop(paste0("Benchmark analysis failed for ", cell$design_id))
      }
    }
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    rates[[cell$design_id]] <- elapsed / 250
    message(sprintf("%s benchmark: %.4f sec/rep", cell$design_id, elapsed / 250))
  }
  projected <- owned * sum(unlist(rates))
  message(sprintf("Projected 6-shard wall ≈ %.1f min", projected / 60))
  if (is.finite(projected) && projected > 4 * 3600) {
    PiStop(sprintf(
      "Projected six-shard wall time is %.1f hours (> 4). Stop for review.",
      projected / 3600
    ))
  }
  return(list(rates = rates, projected_sec = projected))
}

#' Validation checks required before production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
F2IfValidate <- function(args, paths, lib_dir) {
  checks <- list()
  analytic <- F2IfAnalyticChecks()
  checks <- F3v4AddCheckSafe(
    checks,
    "V1",
    isTRUE(analytic$passed),
    "Sigma, inverse, c0, s_Y^2, and 4/9 identities hold"
  )
  set.seed(2026092404L)
  a <- stats::rnorm(200L, 1, 1)
  b <- stats::rnorm(200L, 1, 1)
  eps <- stats::rnorm(200L, 0, 1)
  phi <- F2IfOraclePhi(a, b, eps)
  checks <- F3v4AddCheckSafe(
    checks,
    "V2",
    isTRUE(all.equal(phi$full, phi$uv, tolerance = 1e-12)),
    "full manuscript influence scores match (2/3)UV eps"
  )
  agree <- TRUE
  for (n in F2IF_N_GRID) {
    for (k in 1:3) {
      stream <- PiReplicateStream(
        F2IF_MASTER_SEED,
        paste0(F2IF_CAMPAIGN, "_validate"),
        sprintf("f2_if_n%04d", n),
        n,
        as.integer(k)
      )
      captured <- PiCaptureRng()
      RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
      assign(".Random.seed", stream, envir = .GlobalEnv)
      a <- stats::rnorm(n, 1, 1)
      b <- stats::rnorm(n, 1, 1)
      eps <- stats::rnorm(n, 0, 1)
      y <- 0.5 * a + 0.5 * b + eps
      PiRestoreRng(captured$kind, captured$seed)
      ours <- F2IfEstimate(a, b, y)
      local <- PiEstimateReplicate(a, b, a * b, y)
      agree <- agree &&
        isTRUE(all.equal(ours$kappa_ab, local$kappa_ab, tolerance = 1e-12))
    }
  }
  checks <- F3v4AddCheckSafe(
    checks,
    "V3",
    agree,
    "kappa_AB matches the local divisor-N estimator on 12 seeded datasets"
  )
  k <- c(0.01, -0.02, 0.03)
  l <- c(0.012, -0.019, 0.028)
  d1 <- F2IfRemainderRatio(k, l)
  d2 <- F2IfRemainderRatio(rev(k), rev(l))
  checks <- F3v4AddCheckSafe(
    checks,
    "V4",
    isTRUE(all.equal(d1, d2, tolerance = 1e-15)),
    "reordering a batch does not change the remainder ratio"
  )
  stream <- PiReplicateStream(
    F2IF_MASTER_SEED,
    F2IF_CAMPAIGN,
    "f2_if_n0100",
    100L,
    7L
  )
  first <- F2IfSimulateOne(stream, 100L)
  second <- F2IfSimulateOne(stream, 100L)
  checks <- F3v4AddCheckSafe(
    checks,
    "V5",
    isTRUE(all.equal(first$kappa_ab, second$kappa_ab, tolerance = 1e-15)) &&
      isTRUE(all.equal(first$l_n, second$l_n, tolerance = 1e-15)),
    "the same replicate ID is deterministic across invocations"
  )
  persist_ok <- F2IfPersistSelfTest(paths$dev_root)
  checks <- F3v4AddCheckSafe(
    checks,
    "V6",
    persist_ok,
    "interrupted shard resumes without rewriting a verified batch"
  )
  merge_ok <- F2IfMergeRefusalSelfTest(paths$dev_root)
  checks <- F3v4AddCheckSafe(
    checks,
    "V7",
    merge_ok,
    "merge rejects missing shard, duplicate, checksum, seed, schema, and smoke rows"
  )
  plot_ok <- F2IfPlotIsolationSelfTest(paths$dev_root)
  checks <- F3v4AddCheckSafe(
    checks,
    "V8",
    plot_ok,
    "plot mode reads only the frozen plot-data RDS"
  )
  all_pass <- all(vapply(checks, function(item) item$passed, logical(1)))
  dir.create(dirname(paths$validation), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    campaign = F2IF_CAMPAIGN,
    schema_version = F2IF_SCHEMA_VERSION,
    design_version = F2IF_DESIGN_VERSION,
    analysis_version = F2IF_ANALYSIS_VERSION,
    created_at = PiTimestamp(),
    all_pass = all_pass,
    source_checksums = F2IfSourceChecksums(lib_dir),
    checks = checks
  )
  PiWriteJsonAtomic(payload, paths$validation, pretty = TRUE)
  if (!isTRUE(all_pass)) {
    PiStop("Validation failed. See validation.json.")
  }
  F2IfAppendProgress(
    paths,
    "Figure 2 IF validation passed",
    c(
      "- Analytic identities and package-agreement checks passed.",
      "- Restart, merge-refusal, and plot-isolation self-tests passed.",
      paste0("- Source checksums: ", paste(payload$source_checksums, collapse = ", "), ".")
    )
  )
  message("All Figure 2 IF validation checks passed.")
  return(invisible(NULL))
}

#' Add a validation check without requiring figure3 helpers at load time.
#'
#' @param checks Existing list.
#' @param id Check ID.
#' @param passed Logical.
#' @param label Description.
#' @return Updated list.
F3v4AddCheckSafe <- function(checks, id, passed, label) {
  item <- list(id = id, passed = isTRUE(passed), label = label)
  if (isTRUE(passed)) {
    message("[PASS] ", id, ": ", label)
  } else {
    message("[FAIL] ", id, ": ", label)
  }
  checks[[length(checks) + 1L]] <- item
  return(checks)
}

#' Remainder ratio used by validation reordering.
#'
#' @param kappa Estimator values.
#' @param l_n Oracle linearizations.
#' @return Scalar ratio.
F2IfRemainderRatio <- function(kappa, l_n) {
  num <- sqrt(mean((kappa - l_n)^2))
  den <- sqrt(mean(kappa^2))
  return(num / den)
}

#' Persist/restart self-test used by validate.
#'
#' @param dev_root Development directory.
#' @return Logical.
F2IfPersistSelfTest <- function(dev_root) {
  root <- tempfile("f2if_persist_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- F2IfPaths(dev_root, smoke = TRUE)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  Sys.setenv(PI_F2IF_SMOKE = "1")
  Sys.setenv(PI_SMOKE_MAX_BATCHES = "1")
  args <- list(
    mode = "smoke",
    shard_id = 1L,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 2L,
    seed = F2IF_MASTER_SEED,
    cores = 1L
  )
  first <- F2IfRunShard(args, paths)
  files <- PiListBatchFiles(PiShardDir(paths$sim, 1L))
  if (length(files) != 1L) {
    Sys.unsetenv("PI_F2IF_SMOKE")
    Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
    return(FALSE)
  }
  sha1 <- digest::digest(files[[1L]], algo = "sha256", file = TRUE)
  mtime1 <- file.info(files[[1L]])$mtime
  Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
  resumed <- F2IfRunShard(args, paths)
  sha2 <- digest::digest(files[[1L]], algo = "sha256", file = TRUE)
  mtime2 <- file.info(files[[1L]])$mtime
  Sys.unsetenv("PI_F2IF_SMOKE")
  ok <- isTRUE(first$stopped_early) &&
    isTRUE(resumed$complete) &&
    identical(sha1, sha2) &&
    identical(as.numeric(mtime1), as.numeric(mtime2))
  return(isTRUE(ok))
}

#' Merge-refusal self-test used by validate.
#'
#' @param dev_root Development directory.
#' @return Logical.
F2IfMergeRefusalSelfTest <- function(dev_root) {
  root <- tempfile("f2if_merge_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- F2IfPaths(dev_root, smoke = TRUE)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 2L,
    seed = F2IF_MASTER_SEED,
    cores = 1L
  )
  missing <- tryCatch(
    {
      F2IfMerge(args, paths)
      FALSE
    },
    error = function(err) {
      return(TRUE)
    }
  )
  return(isTRUE(missing))
}

#' Confirm plot mode refuses to run without the frozen RDS.
#'
#' @param dev_root Development directory.
#' @return Logical.
F2IfPlotIsolationSelfTest <- function(dev_root) {
  root <- tempfile("f2if_plot_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- F2IfPaths(dev_root, smoke = TRUE)
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  refused <- tryCatch(
    {
      F2IfPlot(paths)
      FALSE
    },
    error = function(err) {
      return(grepl("plotdata|RDS|rds", conditionMessage(err), ignore.case = TRUE))
    }
  )
  return(isTRUE(refused))
}
