# Figure 2. Simulation of leave-one-out jackknife influence values.

F2JK_CAMPAIGN <- "figure2_if_jackknife_v2"
F2JK_SCHEMA_VERSION <- "2.0.0"
F2JK_DESIGN_VERSION <- "if_regular_jackknife_v1"
F2JK_ANALYSIS_VERSION <- "if_jackknife_comparison_v1"
F2JK_MASTER_SEED <- 2026092411L
F2JK_N_GRID <- c(100L, 500L, 2000L, 5000L)
F2JK_TARGET_PAIRS <- 100000L
F2JK_N_BOOT <- 2000L
F2JK_GRID_BINS <- 50L
F2JK_MEAN_BINS <- 40L
F2JK_COLOR <- "#0072B2"
F2JK_COLOR_LIGHT <- "#DEEBF7"
F2JK_COLOR_DARK <- "#08306B"
F2JK_REL_TOL <- 1e-10
F2JK_ABS_TOL <- 1e-12

#' Require campaign packages.
#'
#' @return Invisible NULL.
F2JkAssertPackages <- function() {
  F2IfAssertPackages()
  return(invisible(NULL))
}

#' Sample-size cells and dataset counts.
#'
#' @param target_pairs Attempted observation pairs per N.
#' @return Data frame.
F2JkCells <- function(target_pairs = F2JK_TARGET_PAIRS) {
  n <- F2JK_N_GRID
  smoke_ds <- suppressWarnings(as.integer(Sys.getenv("PI_F2JK_SMOKE_DATASETS", unset = "")))
  if (length(smoke_ds) == 1L && !is.na(smoke_ds) && smoke_ds > 0L) {
    n_datasets <- rep(smoke_ds, length(n))
  } else {
    n_datasets <- as.integer(target_pairs / n)
    if (any(n_datasets * n != target_pairs)) {
      PiStop("target-pairs must be divisible by every sample size.")
    }
  }
  raw <- data.frame(
    design_id = sprintf("f2_jk_n%04d", n),
    n = n,
    n_datasets = n_datasets,
    target_pairs = as.integer(target_pairs),
    stringsAsFactors = FALSE
  )
  return(raw)
}

#' Dataset IDs owned by one shard.
#'
#' @param n_datasets Total datasets at this N.
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @return Integer vector.
F2JkOwnedDatasetIds <- function(n_datasets, shard_id, shard_count) {
  ids <- seq_len(as.integer(n_datasets))
  keep <- (1L + ((ids - 1L) %% as.integer(shard_count))) == as.integer(shard_id)
  return(as.integer(ids[keep]))
}

#' Campaign paths. Smoke writes only under the isolated smoke tree.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list of paths.
F2JkPaths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    F2JK_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    F2JK_CAMPAIGN
  )
  run_root <- base
  log_root <- log_base
  if (isTRUE(smoke)) {
    run_root <- paste0(base, "_smoke")
    log_root <- paste0(log_base, "_smoke")
  }
  tables <- file.path(run_root, "merged")
  figures <- file.path(dev_root, "figures", "manuscript", "pratt_interaction")
  if (isTRUE(smoke)) {
    figures <- file.path(run_root, "figures")
  }
  sim_root <- run_root
  if (!isTRUE(smoke)) {
    sim_root <- file.path(run_root, "production")
  }
  frozen_dir <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    "figure2_if_linearization",
    "merged",
    "replicates_v1"
  )
  out <- list(
    dev_root = dev_root,
    run_root = run_root,
    sim = sim_root,
    log = log_root,
    tables = tables,
    figures = figures,
    validation = file.path(base, "validation"),
    merged = file.path(run_root, "merged"),
    inventory = file.path(run_root, "merged", "inventory.json"),
    completion = file.path(run_root, "merged", "completion.json"),
    plotdata_v2 = file.path(run_root, "merged", "figure2_if_plotdata_v2.rds"),
    progress = file.path(dev_root, "docs", "manuscript_simulation_progress.md"),
    launch_log = file.path(log_root, "launch.log"),
    frozen_dir = frozen_dir,
    v1_summary = file.path(
      dev_root,
      "tables",
      "manuscript",
      "pratt_interaction",
      "figure2_if_summary.csv"
    ),
    v1_plotdata = file.path(
      dev_root,
      "tables",
      "manuscript",
      "pratt_interaction",
      "figure2_if_plotdata.rds"
    ),
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Driver usage.
#'
#' @return Character string.
F2JkUsage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure2.R \\",
    "  --component jackknife \\",
    "  --mode validate|smoke|jackknife|status|merge|plot \\",
    "  [--shard-id 1..6] [--shard-count 6] [--target-pairs 100000] \\",
    "  [--seed 2026092411] [--cores 1]"
  )
  return(text)
}

#' Parse jackknife arguments.
#'
#' @param argv Character vector.
#' @return Named list.
F2JkParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_pairs = F2JK_TARGET_PAIRS,
    seed = F2JK_MASTER_SEED,
    cores = 1L
  )
  integer_names <- c(
    "shard_id",
    "shard_count",
    "target_pairs",
    "seed",
    "cores"
  )
  if (length(argv) < 1L) {
    PiStop(F2JkUsage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", F2JkUsage()))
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
  modes <- c("validate", "smoke", "jackknife", "status", "merge", "plot")
  if (!spec$mode %in% modes) {
    PiStop(paste0("--mode must be one of: ", paste(modes, collapse = ", "), "."))
  }
  if (!identical(as.integer(spec$shard_count), 6L)) {
    PiStop("--shard-count must be 6.")
  }
  if (!identical(as.integer(spec$cores), 1L)) {
    PiStop("--cores must be 1. Each shard is a separate process.")
  }
  if (!identical(as.integer(spec$seed), F2JK_MASTER_SEED)) {
    PiStop("--seed must be 2026092411.")
  }
  if (spec$mode %in% c("jackknife", "smoke") && is.na(spec$shard_id)) {
    if (!identical(spec$mode, "smoke")) {
      PiStop("--shard-id is required for jackknife.")
    }
  }
  if (!is.na(spec$shard_id)) {
    if (spec$shard_id < 1L || spec$shard_id > spec$shard_count) {
      PiStop("--shard-id must be between 1 and --shard-count.")
    }
  }
  if (spec$mode %in% c("jackknife", "merge", "status") && !isTRUE(F2JkIsSmoke(spec))) {
    if (!identical(as.integer(spec$target_pairs), F2JK_TARGET_PAIRS)) {
      PiStop("--target-pairs must be 100000 for production.")
    }
  }
  return(spec)
}

#' Whether this invocation writes to the smoke tree.
#'
#' @param args Parsed arguments.
#' @return Logical.
F2JkIsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_F2JK_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Print campaign identity.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F2JkPrintBanner <- function(args, paths) {
  message(sprintf(
    "campaign=%s schema=%s design=%s analysis=%s seed=%d mode=%s path=%s",
    F2JK_CAMPAIGN,
    F2JK_SCHEMA_VERSION,
    F2JK_DESIGN_VERSION,
    F2JK_ANALYSIS_VERSION,
    F2JK_MASTER_SEED,
    args$mode,
    paths$run_root
  ))
  return(invisible(NULL))
}

#' SHA-256 checksums of the jackknife source files.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
F2JkSourceChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure2.R"),
    file.path(lib_dir, "figure2_if_jackknife_run.R"),
    file.path(lib_dir, "figure2_if_jackknife_output.R")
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
F2JkAppendProgress <- function(paths, title, lines) {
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

#' Touch the shard heartbeat file.
#'
#' @param shard_dir Shard directory.
#' @return Invisible NULL.
F2JkTouchHeartbeat <- function(shard_dir) {
  path <- file.path(shard_dir, "heartbeat")
  writeLines(PiTimestamp(), path)
  return(invisible(NULL))
}

#' Paths to the merged linearization replicates.
#'
#' @param paths Path list.
#' @return Character vector named by N.
F2JkFrozenPaths <- function(paths) {
  files <- file.path(paths$frozen_dir, sprintf("n_%04d.parquet", F2JK_N_GRID))
  names(files) <- as.character(F2JK_N_GRID)
  return(files)
}

#' Dataset-level bootstrap seed that must not affect generation.
#'
#' @param n Sample size.
#' @return Integer seed.
F2JkAnalysisSeed <- function(n) {
  key <- paste0("2026092411000+", as.integer(n))
  hex <- digest::digest(key, algo = "xxhash32", serialize = FALSE)
  seed <- as.integer(strtoi(substr(hex, 1L, 7L), base = 16L) %% 2147483646L + 1L)
  return(seed)
}

#' Generate one regular-null dataset.
#'
#' @param stream Integer .Random.seed vector.
#' @param n Sample size.
#' @return List with a, b, y.
F2JkGenerateData <- function(stream, n) {
  captured <- PiCaptureRng()
  on.exit(PiRestoreRng(captured$kind, captured$seed), add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  a <- stats::rnorm(n, mean = F2IF_MU_A, sd = 1)
  b <- stats::rnorm(n, mean = F2IF_MU_B, sd = 1)
  eps <- stats::rnorm(n, mean = 0, sd = 1)
  y <- F2IF_BETA_A * a + F2IF_BETA_B * b + eps
  out <- list(a = a, b = b, y = y, eps = eps)
  return(out)
}

#' Raw moment bundle for the three-predictor interaction model.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @return Named list of sums.
F2JkRawMoments <- function(a, b, y) {
  x <- cbind(a, b, a * b)
  out <- list(
    n = length(y),
    x = x,
    y = y,
    sxx = crossprod(x),
    sxy = as.numeric(crossprod(x, y)),
    syy = sum(y * y),
    sx = colSums(x),
    sy = sum(y)
  )
  return(out)
}

#' Pratt interaction component from raw moments.
#'
#' @param n Sample size.
#' @param sxx Cross-product of predictors.
#' @param sxy Predictor-outcome cross-product.
#' @param syy Outcome sum of squares.
#' @param sx Predictor totals.
#' @param sy Outcome total.
#' @return Named list.
F2JkKappaFromMoments <- function(n, sxx, sxy, syy, sx, sy) {
  bar_x <- as.numeric(sx) / n
  bar_y <- sy / n
  sigma <- (sxx - n * tcrossprod(bar_x)) / n
  gamma <- (sxy - n * bar_x * bar_y) / n
  s2 <- (syy - n * bar_y * bar_y) / n
  if (!all(is.finite(sigma)) || !all(is.finite(gamma)) || !is.finite(s2) || s2 <= 0) {
    out <- list(
      kappa = NA_real_,
      beta = rep(NA_real_, 3L),
      gamma = gamma,
      s2 = s2,
      sigma = sigma,
      full_rank = FALSE,
      finite_ok = FALSE
    )
    return(out)
  }
  rk <- tryCatch(
    {
      qr_obj <- qr(sigma)
      as.integer(qr_obj$rank)
    },
    error = function(err) {
      return(0L)
    }
  )
  if (rk < 3L) {
    out <- list(
      kappa = NA_real_,
      beta = rep(NA_real_, 3L),
      gamma = gamma,
      s2 = s2,
      sigma = sigma,
      full_rank = FALSE,
      finite_ok = FALSE
    )
    return(out)
  }
  beta <- as.numeric(solve(sigma, gamma))
  kappa <- beta[[3L]] * gamma[[3L]] / s2
  out <- list(
    kappa = kappa,
    beta = beta,
    gamma = gamma,
    s2 = s2,
    sigma = sigma,
    bar_x = bar_x,
    bar_y = bar_y,
    full_rank = TRUE,
    finite_ok = is.finite(kappa) && all(is.finite(beta))
  )
  return(out)
}

#' Full-sample analytic plug-in influence values.
#'
#' @param mom Raw moments.
#' @param fit Output of F2JkKappaFromMoments.
#' @return Numeric vector.
F2JkAnalyticPhi <- function(mom, fit) {
  x_c <- sweep(mom$x, 2L, fit$bar_x, "-")
  y_c <- mom$y - fit$bar_y
  residual <- y_c - as.numeric(x_c %*% fit$beta)
  sigma_inv <- solve(fit$sigma)
  score <- as.numeric(x_c %*% sigma_inv[3L, ])
  phi <- (fit$gamma[[3L]] / fit$s2) * score * residual
  phi <- phi + (fit$beta[[3L]] / fit$s2) * (x_c[, 3L] * y_c - fit$gamma[[3L]])
  phi <- phi - (fit$beta[[3L]] * fit$gamma[[3L]] / (fit$s2^2)) * (y_c^2 - fit$s2)
  return(as.numeric(phi))
}

#' Exact leave-one-out kappa from a sufficient-statistic downdate.
#'
#' @param mom Raw moments.
#' @param i Observation index.
#' @return Named list from F2JkKappaFromMoments.
F2JkKappaDelete <- function(mom, i) {
  xi <- mom$x[i, ]
  yi <- mom$y[[i]]
  fit <- F2JkKappaFromMoments(
    n = mom$n - 1L,
    sxx = mom$sxx - tcrossprod(xi),
    sxy = mom$sxy - xi * yi,
    syy = mom$syy - yi * yi,
    sx = mom$sx - xi,
    sy = mom$sy - yi
  )
  return(fit)
}

#' Literal row-deletion estimate using the campaign estimator.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @param i Observation to drop.
#' @return Named list from F2IfEstimate.
F2JkLiteralDelete <- function(a, b, y, i) {
  keep <- seq_along(y) != as.integer(i)
  est <- F2IfEstimate(a[keep], b[keep], y[keep])
  return(est)
}

#' Contaminated functional at step size t toward observation i.
#'
#' @param mom Raw moments.
#' @param i Observation index.
#' @param t Contamination weight.
#' @return Kappa at the contaminated measure.
F2JkKappaContaminated <- function(mom, i, t) {
  n <- mom$n
  xi <- mom$x[i, ]
  yi <- mom$y[[i]]
  bar_x <- mom$sx / n
  bar_y <- mom$sy / n
  exx <- mom$sxx / n
  exy <- mom$sxy / n
  eyy <- mom$syy / n
  ex <- (1 - t) * bar_x + t * xi
  ey <- (1 - t) * bar_y + t * yi
  exx_t <- (1 - t) * exx + t * tcrossprod(xi)
  exy_t <- (1 - t) * exy + t * xi * yi
  eyy_t <- (1 - t) * eyy + t * yi * yi
  sigma <- exx_t - tcrossprod(ex)
  gamma <- exy_t - ex * ey
  s2 <- eyy_t - ey * ey
  if (!is.finite(s2) || s2 <= 0) {
    return(NA_real_)
  }
  beta <- as.numeric(solve(sigma, gamma))
  kappa <- beta[[3L]] * gamma[[3L]] / s2
  return(kappa)
}

#' Analyze one dataset: analytic IF, exact jackknife, and metrics.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @return List with observation rows and dataset metrics.
F2JkAnalyzeDataset <- function(a, b, y) {
  started <- proc.time()[["elapsed"]]
  mom <- F2JkRawMoments(a, b, y)
  fit <- F2JkKappaFromMoments(
    n = mom$n,
    sxx = mom$sxx,
    sxy = mom$sxy,
    syy = mom$syy,
    sx = mom$sx,
    sy = mom$sy
  )
  n <- mom$n
  kappa_loo <- rep(NA_real_, n)
  beta_loo <- rep(NA_real_, n)
  cov_loo <- rep(NA_real_, n)
  var_loo <- rep(NA_real_, n)
  loo_ok <- rep(FALSE, n)
  loo_started <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) {
    loo <- F2JkKappaDelete(mom, i)
    kappa_loo[[i]] <- loo$kappa
    beta_loo[[i]] <- loo$beta[[3L]]
    cov_loo[[i]] <- loo$gamma[[3L]]
    var_loo[[i]] <- loo$s2
    loo_ok[[i]] <- isTRUE(loo$finite_ok) && isTRUE(loo$full_rank)
  }
  loo_sec <- proc.time()[["elapsed"]] - loo_started
  if (!isTRUE(fit$finite_ok) || !isTRUE(fit$full_rank)) {
    phi_an <- rep(NA_real_, n)
  } else {
    phi_an <- F2JkAnalyticPhi(mom, fit)
  }
  phi_jk <- (n - 1) * (fit$kappa - kappa_loo)
  mean_an <- mean(phi_an)
  mean_jk <- mean(phi_jk)
  phi_an_c <- phi_an - mean_an
  phi_jk_c <- phi_jk - mean_jk
  finite_ok <- isTRUE(fit$finite_ok) &&
    isTRUE(fit$full_rank) &&
    all(loo_ok) &&
    all(is.finite(phi_an)) &&
    all(is.finite(phi_jk))
  diff_c <- phi_jk_c - phi_an_c
  nrms <- sqrt(mean(diff_c^2)) / sqrt(mean(phi_an_c^2))
  fit_reg <- stats::lm(phi_jk_c ~ phi_an_c)
  metrics <- list(
    kappa_ab = fit$kappa,
    mean_phi_an = mean_an,
    mean_phi_jk = mean_jk,
    var_phi_an_c = stats::var(phi_an_c),
    var_phi_jk_c = stats::var(phi_jk_c),
    cov_phi_c = stats::cov(phi_an_c, phi_jk_c),
    pearson = stats::cor(phi_an_c, phi_jk_c),
    spearman = stats::cor(phi_an_c, phi_jk_c, method = "spearman"),
    reg_intercept = unname(stats::coef(fit_reg)[[1L]]),
    reg_slope = unname(stats::coef(fit_reg)[[2L]]),
    nrms = nrms,
    max_abs_diff = max(abs(diff_c)),
    full_rank = isTRUE(fit$full_rank),
    finite_ok = isTRUE(finite_ok),
    loo_failures = sum(!loo_ok),
    elapsed_sec = proc.time()[["elapsed"]] - started,
    loo_sec = loo_sec
  )
  obs <- list(
    kappa_ab = rep(fit$kappa, n),
    kappa_loo = kappa_loo,
    phi_an = phi_an,
    phi_jk = phi_jk,
    phi_an_c = phi_an_c,
    phi_jk_c = phi_jk_c,
    phi_diff_c = diff_c,
    finite_ok = rep(isTRUE(finite_ok), n),
    full_rank = rep(isTRUE(fit$full_rank) && all(loo_ok), n),
    loo_ok = loo_ok,
    elapsed_sec = rep(metrics$elapsed_sec, n),
    loo_sec = rep(loo_sec, n)
  )
  out <- list(obs = obs, metrics = metrics, fit = fit)
  return(out)
}

#' Empty observation-level frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
F2JkEmptyObsFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(F2JK_CAMPAIGN, n_rows),
    schema_version = rep(F2JK_SCHEMA_VERSION, n_rows),
    design_version = rep(F2JK_DESIGN_VERSION, n_rows),
    analysis_version = rep(F2JK_ANALYSIS_VERSION, n_rows),
    run_label = rep(NA_character_, n_rows),
    design_id = rep(NA_character_, n_rows),
    n = rep(NA_integer_, n_rows),
    dataset_id = rep(NA_integer_, n_rows),
    observation_id = rep(NA_integer_, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    shard_count = rep(NA_integer_, n_rows),
    master_seed = rep(F2JK_MASTER_SEED, n_rows),
    dataset_seed = rep(NA_character_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    kappa_loo = rep(NA_real_, n_rows),
    phi_an = rep(NA_real_, n_rows),
    phi_jk = rep(NA_real_, n_rows),
    phi_an_c = rep(NA_real_, n_rows),
    phi_jk_c = rep(NA_real_, n_rows),
    phi_diff_c = rep(NA_real_, n_rows),
    finite_ok = rep(NA, n_rows),
    full_rank = rep(NA, n_rows),
    loo_ok = rep(NA, n_rows),
    failure_reason = rep("", n_rows),
    elapsed_sec = rep(NA_real_, n_rows),
    loo_sec = rep(NA_real_, n_rows),
    stringsAsFactors = FALSE
  )
  return(frame)
}

#' Required observation columns.
#'
#' @return Character vector.
F2JkObsColumns <- function() {
  return(names(F2JkEmptyObsFrame(1L)))
}

#' Unique observation key used as replicate_id for store helpers.
#'
#' @param dataset_id Dataset ID.
#' @param observation_id Observation ID.
#' @param n Sample size.
#' @return Integer.
F2JkReplicateId <- function(dataset_id, observation_id, n) {
  rid <- (as.integer(dataset_id) - 1L) * as.integer(n) + as.integer(observation_id)
  return(as.integer(rid))
}

#' Fill observation rows for one dataset.
#'
#' @param analysis Output of F2JkAnalyzeDataset.
#' @param cell Cell row.
#' @param dataset_id Dataset ID.
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @param seed_label Seed label.
#' @param run_label Run label.
#' @return Data frame.
F2JkObsFrame <- function(
    analysis,
    cell,
    dataset_id,
    shard_id,
    shard_count,
    seed_label,
    run_label
) {
  n <- as.integer(cell$n)
  frame <- F2JkEmptyObsFrame(n)
  obs <- analysis$obs
  frame$run_label <- run_label
  frame$design_id <- cell$design_id
  frame$n <- n
  frame$dataset_id <- as.integer(dataset_id)
  frame$observation_id <- seq_len(n)
  frame$replicate_id <- F2JkReplicateId(dataset_id, frame$observation_id, n)
  frame$shard_id <- as.integer(shard_id)
  frame$shard_count <- as.integer(shard_count)
  frame$dataset_seed <- seed_label
  frame$kappa_ab <- obs$kappa_ab
  frame$kappa_loo <- obs$kappa_loo
  frame$phi_an <- obs$phi_an
  frame$phi_jk <- obs$phi_jk
  frame$phi_an_c <- obs$phi_an_c
  frame$phi_jk_c <- obs$phi_jk_c
  frame$phi_diff_c <- obs$phi_diff_c
  frame$finite_ok <- obs$finite_ok
  frame$full_rank <- obs$full_rank
  frame$loo_ok <- obs$loo_ok
  frame$failure_reason <- ifelse(
    obs$finite_ok,
    "",
    "nonfinite_or_rank"
  )
  frame$elapsed_sec <- obs$elapsed_sec
  frame$loo_sec <- obs$loo_sec
  return(frame)
}

#' Dataset-level summary row.
#'
#' @param analysis Output of F2JkAnalyzeDataset.
#' @param cell Cell row.
#' @param dataset_id Dataset ID.
#' @param shard_id Shard ID.
#' @return Data frame of one row.
F2JkDatasetMetricsRow <- function(analysis, cell, dataset_id, shard_id) {
  m <- analysis$metrics
  out <- data.frame(
    campaign = F2JK_CAMPAIGN,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    dataset_id = as.integer(dataset_id),
    shard_id = as.integer(shard_id),
    kappa_ab = m$kappa_ab,
    mean_phi_an = m$mean_phi_an,
    mean_phi_jk = m$mean_phi_jk,
    var_phi_an_c = m$var_phi_an_c,
    var_phi_jk_c = m$var_phi_jk_c,
    cov_phi_c = m$cov_phi_c,
    pearson = m$pearson,
    spearman = m$spearman,
    reg_intercept = m$reg_intercept,
    reg_slope = m$reg_slope,
    nrms = m$nrms,
    max_abs_diff = m$max_abs_diff,
    full_rank = m$full_rank,
    finite_ok = m$finite_ok,
    loo_failures = as.integer(m$loo_failures),
    elapsed_sec = m$elapsed_sec,
    loo_sec = m$loo_sec,
    stringsAsFactors = FALSE
  )
  return(out)
}

#' Completed dataset IDs in a shard for one cell.
#'
#' @param records PiScanShard records.
#' @param design_id Design ID.
#' @param n Sample size.
#' @return Integer vector of dataset IDs (batch IDs).
F2JkCompletedDatasetIds <- function(records, design_id, n) {
  if (length(records) < 1L) {
    return(integer())
  }
  ids <- vapply(records, function(record) {
    same <- identical(record$design_id, design_id) && identical(record$n, as.integer(n))
    if (!same) {
      return(NA_integer_)
    }
    return(as.integer(record$batch_id))
  }, integer(1))
  ids <- ids[!is.na(ids)]
  if (anyDuplicated(ids) > 0L) {
    PiStop(paste0("Duplicate dataset IDs for ", design_id, " n=", n))
  }
  return(as.integer(ids))
}

#' Quarantine an incomplete temporary artifact.
#'
#' @param shard_dir Shard directory.
#' @param path Temporary path.
#' @return Invisible NULL.
F2JkQuarantine <- function(shard_dir, path) {
  if (!file.exists(path)) {
    return(invisible(NULL))
  }
  recovery <- file.path(shard_dir, "recovery")
  dir.create(recovery, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(
    recovery,
    paste0(basename(path), ".", gsub("[:]", "", PiTimestamp()))
  )
  if (!file.rename(path, dest)) {
    file.copy(path, dest, overwrite = TRUE)
    unlink(path)
  }
  return(invisible(NULL))
}

#' Persist one completed dataset.
#'
#' @return Updated records list.
F2JkPersistDataset <- function(
    frame,
    metrics,
    cell,
    dataset_id,
    records,
    shard_dir,
    log_path,
    run_label,
    args,
    runtime,
    checksums,
    started,
    done_n,
    owned_n
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, dataset_id, run_label)
  )
  if (!identical(names(frame), F2JkObsColumns())) {
    PiStop("Observation frame columns do not match the required schema.")
  }
  failures <- as.integer(sum(!as.logical(frame$finite_ok) | !as.logical(frame$full_rank)))
  manifest <- list(
    campaign = F2JK_CAMPAIGN,
    schema_version = F2JK_SCHEMA_VERSION,
    design_version = F2JK_DESIGN_VERSION,
    analysis_version = F2JK_ANALYSIS_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    dataset_id = as.integer(dataset_id),
    shard_id = as.integer(args$shard_id),
    shard_count = as.integer(args$shard_count),
    batch_id = as.integer(dataset_id),
    run_label = run_label,
    master_seed = as.integer(args$seed),
    target_pairs = as.integer(args$target_pairs),
    expected_rows = as.integer(cell$n),
    observed_rows = nrow(frame),
    source_checksums = checksums,
    runtime = runtime,
    row_count = nrow(frame),
    replicate_ids = as.integer(frame$replicate_id),
    replicate_id_first = min(frame$replicate_id),
    replicate_id_last = max(frame$replicate_id),
    failure_count = failures,
    elapsed_sec = metrics$elapsed_sec,
    loo_sec = metrics$loo_sec
  )
  tmp <- paste0(path, ".tmp")
  if (file.exists(tmp)) {
    F2JkQuarantine(shard_dir, tmp)
  }
  manifest <- PiCommitBatch(frame, path, manifest)
  summary_path <- sub("\\.parquet$", ".summary.json", path)
  metrics_row <- F2JkDatasetMetricsRow(list(metrics = metrics), cell, dataset_id, args$shard_id)
  PiWriteJsonAtomic(as.list(metrics_row), summary_path, pretty = TRUE)
  record <- list(
    path = path,
    manifest = manifest,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    batch_id = as.integer(dataset_id),
    replicate_ids = as.integer(frame$replicate_id),
    failure_count = failures,
    finished_at = manifest$finished_at,
    run_label = run_label,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(args$target_pairs),
    shard_id = as.integer(args$shard_id)
  )
  records[[length(records) + 1L]] <- record
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  remaining <- max(owned_n - done_n, 0L)
  rate <- if (done_n > 0L) elapsed / done_n else NA_real_
  eta <- if (is.finite(rate)) rate * remaining else NA_real_
  line <- sprintf(
    "shard=%02d cell=%s n=%d dataset=%d completed=%d/%d failures=%d elapsed_sec=%.1f eta_sec=%.1f",
    as.integer(args$shard_id),
    cell$design_id,
    as.integer(cell$n),
    as.integer(dataset_id),
    as.integer(done_n),
    as.integer(owned_n),
    failures,
    elapsed,
    if (is.finite(eta)) eta else -1
  )
  PiLogStatus(log_path, line)
  return(records)
}

#' Run one shard of the jackknife campaign.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Shard result list.
F2JkRunShard <- function(args, paths) {
  cells <- F2JkCells(args$target_pairs)
  run_label <- if (isTRUE(paths$smoke)) "smoke" else "production"
  shard_dir <- PiShardDir(paths$sim, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$log, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(paths$log, sprintf("shard_%02d.log", args$shard_id))
  F2JkTouchHeartbeat(shard_dir)
  PiLogStatus(
    log_path,
    sprintf("shard=%02d event=start run=%s", as.integer(args$shard_id), run_label)
  )
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F2JK_SCHEMA_VERSION,
    design_version = F2JK_DESIGN_VERSION
  )
  runtime <- PiRuntimeInfo(paths$dev_root)
  checksums <- F2JkSourceChecksums(
    file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
  )
  started <- Sys.time()
  datasets_written <- 0L
  stopped_early <- FALSE
  stop_after <- suppressWarnings(as.integer(Sys.getenv("PI_F2JK_STOP_AFTER_DATASETS", unset = "")))
  if (length(stop_after) != 1L || is.na(stop_after)) {
    stop_after <- NA_integer_
  }
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    owned <- F2JkOwnedDatasetIds(cell$n_datasets, args$shard_id, args$shard_count)
    done <- F2JkCompletedDatasetIds(records, cell$design_id, cell$n)
    if (length(setdiff(done, owned)) > 0L) {
      PiStop(paste0("Unexpected dataset IDs for ", cell$design_id))
    }
    todo <- owned[!owned %in% done]
    for (dataset_id in todo) {
      if (!is.na(stop_after) && datasets_written >= stop_after) {
        stopped_early <- TRUE
        break
      }
      F2JkTouchHeartbeat(shard_dir)
      stream <- PiReplicateStream(
        args$seed,
        F2JK_CAMPAIGN,
        cell$design_id,
        cell$n,
        dataset_id
      )
      data <- F2JkGenerateData(stream, cell$n)
      analysis <- F2JkAnalyzeDataset(data$a, data$b, data$y)
      frame <- F2JkObsFrame(
        analysis,
        cell,
        dataset_id,
        args$shard_id,
        args$shard_count,
        PiSeedLabel(stream),
        run_label
      )
      records <- F2JkPersistDataset(
        frame,
        analysis$metrics,
        cell,
        dataset_id,
        records,
        shard_dir,
        log_path,
        run_label,
        args,
        runtime,
        checksums,
        started,
        length(c(done, dataset_id)),
        length(owned)
      )
      done <- c(done, dataset_id)
      datasets_written <- datasets_written + 1L
      F2JkTouchHeartbeat(shard_dir)
    }
    if (stopped_early) {
      break
    }
  }
  complete <- TRUE
  for (i in seq_len(nrow(cells))) {
    owned <- F2JkOwnedDatasetIds(cells$n_datasets[[i]], args$shard_id, args$shard_count)
    done <- F2JkCompletedDatasetIds(records, cells$design_id[[i]], cells$n[[i]])
    if (length(done) != length(owned)) {
      complete <- FALSE
    }
  }
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    args$target_pairs,
    args$seed,
    run_label,
    cells,
    records,
    complete && !stopped_early
  )
  payload$schema_version <- F2JK_SCHEMA_VERSION
  payload$design_version <- F2JK_DESIGN_VERSION
  payload$analysis_version <- F2JK_ANALYSIS_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F2JkTouchHeartbeat(shard_dir)
  PiLogStatus(
    log_path,
    sprintf(
      "shard=%02d event=finish complete=%s stopped_early=%s",
      as.integer(args$shard_id),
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

#' Print per-shard status and return whether merge is allowed.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when every shard is complete.
F2JkReportStatus <- function(args, paths) {
  cells <- F2JkCells(args$target_pairs)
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
          schema_version = F2JK_SCHEMA_VERSION,
          design_version = F2JK_DESIGN_VERSION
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
      ids <- F2JkCompletedDatasetIds(inspected$records, cells$design_id[[i]], cells$n[[i]])
      owned <- F2JkOwnedDatasetIds(cells$n_datasets[[i]], shard_id, args$shard_count)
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
      "shard=%d hb_age_sec=%s cp_age_sec=%s datasets=%d failures=%d last_dataset=%s %s\n",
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
#' @param shard_id Shard ID.
#' @param target_pairs Observation pairs per N.
#' @param stop_after Optional dataset cap.
#' @param smoke Logical.
#' @return Shard result list.
F2JkInvokeShard <- function(
    shard_id,
    target_pairs,
    stop_after = NA_integer_,
    smoke = TRUE
) {
  if (is.na(stop_after)) {
    Sys.unsetenv("PI_F2JK_STOP_AFTER_DATASETS")
  } else {
    Sys.setenv(PI_F2JK_STOP_AFTER_DATASETS = as.character(stop_after))
  }
  if (isTRUE(smoke)) {
    Sys.setenv(PI_F2JK_SMOKE = "1")
  }
  args <- list(
    mode = "smoke",
    shard_id = as.integer(shard_id),
    shard_count = 6L,
    target_pairs = as.integer(target_pairs),
    seed = F2JK_MASTER_SEED,
    cores = 1L
  )
  paths <- F2JkPaths(F2JkDevelopmentRoot(), smoke = smoke)
  out <- F2JkRunShard(args, paths)
  Sys.unsetenv("PI_F2JK_STOP_AFTER_DATASETS")
  return(out)
}

#' Development root when sourced without --file=.
#'
#' @return Absolute path.
F2JkDevelopmentRoot <- function() {
  return(F2IfDevelopmentRoot())
}

#' Verify the saved linearization replicates and compute their checksums.
#'
#' @param paths Path list.
#' @return List of file metadata and frames.
F2JkInspectFrozen <- function(paths) {
  files <- F2JkFrozenPaths(paths)
  rows <- lapply(names(files), function(n_lab) {
    path <- files[[n_lab]]
    if (!file.exists(path)) {
      PiStop(paste0("Frozen campaign file is missing: ", path))
    }
    info <- file.info(path)
    hash <- digest::digest(path, algo = "sha256", file = TRUE)
    frame <- arrow::read_parquet(path)
    n <- as.integer(n_lab)
    ids <- as.integer(frame$replicate_id)
    if (length(ids) != 100000L || anyDuplicated(ids) > 0L || !setequal(ids, seq_len(100000L))) {
      PiStop(paste0("Frozen n=", n, " does not contain IDs 1..100000 exactly once."))
    }
    if (!identical(as.integer(unique(frame$n)), n)) {
      PiStop(paste0("Frozen n=", n, " has unexpected n values."))
    }
    out <- list(
      n = n,
      path = path,
      rows = nrow(frame),
      size = as.integer(info$size),
      sha256 = hash,
      frame = frame
    )
    return(out)
  })
  names(rows) <- names(files)
  return(rows)
}

#' Compare the linearization replicates with the saved summary.
#'
#' @param frozen Output of F2JkInspectFrozen.
#' @param paths Path list.
#' @return Logical.
F2JkFrozenSummaryAgrees <- function(frozen, paths) {
  if (!file.exists(paths$v1_summary)) {
    PiStop(paste0("Original summary is missing: ", paths$v1_summary))
  }
  old <- utils::read.csv(paths$v1_summary, stringsAsFactors = FALSE)
  ok <- TRUE
  for (rec in frozen) {
    point <- F2IfPointDiagnostics(rec$frame)
    row <- old[old$n == rec$n, , drop = FALSE]
    if (nrow(row) != 1L) {
      PiStop(paste0("Original summary lacks n=", rec$n))
    }
    checks <- c(
      abs(point$r_n - row$r_n[[1L]]) < 1e-12,
      abs(point$v_n - row$v_n[[1L]]) < 1e-12,
      abs(point$mean_k - row$mean_k[[1L]]) < 1e-12,
      abs(point$var_k - row$var_k[[1L]]) < 1e-12
    )
    ok <- ok && all(checks)
  }
  return(isTRUE(ok))
}

#' Relative and absolute agreement.
#'
#' @param a First value.
#' @param b Second value.
#' @return Logical.
F2JkClose <- function(a, b) {
  if (!is.finite(a) || !is.finite(b)) {
    return(FALSE)
  }
  abs_ok <- abs(a - b) <= F2JK_ABS_TOL
  scale <- max(abs(a), abs(b), F2JK_ABS_TOL)
  rel_ok <- abs(a - b) <= F2JK_REL_TOL * scale
  return(isTRUE(abs_ok || rel_ok))
}

#' Validation of analytic identities, LOO, contamination, and frozen files.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
F2JkValidate <- function(args, paths, lib_dir) {
  checks <- list()
  Add <- function(id, passed, label) {
    checks[[length(checks) + 1L]] <<- list(id = id, passed = isTRUE(passed), label = label)
    if (isTRUE(passed)) {
      message("[PASS] ", id, ": ", label)
    } else {
      message("[FAIL] ", id, ": ", label)
    }
    return(invisible(NULL))
  }
  analytic <- F2IfAnalyticChecks()
  Add("V1", analytic$passed, "population identities c0, kappa, variance 4/9")
  kappa0 <- abs(F2IF_BETA_AB * F2IF_C0 / F2IF_S_Y2) < 1e-12
  Add("V1b", kappa0, "kappa_AB is zero under the first-order null")

  frozen <- F2JkInspectFrozen(paths)
  frozen_ok <- TRUE
  frozen_meta <- lapply(frozen, function(rec) {
    list(path = rec$path, rows = rec$rows, size = rec$size, sha256 = rec$sha256)
  })
  Add("V8", TRUE, "frozen original files exist with 100000 unique IDs")
  Add("V8b", F2JkFrozenSummaryAgrees(frozen, paths), "frozen summaries match the original table")

  set.seed(F2JK_MASTER_SEED)
  n_grid <- F2JK_N_GRID
  cont_ok <- TRUE
  loo_ok <- TRUE
  center_ok <- TRUE
  jk_means <- list()
  for (n in n_grid) {
    for (ds in 1:3) {
      stream <- PiReplicateStream(
        F2JK_MASTER_SEED,
        F2JK_CAMPAIGN,
        sprintf("f2_jk_n%04d", n),
        n,
        ds
      )
      data <- F2JkGenerateData(stream, n)
      mom <- F2JkRawMoments(data$a, data$b, data$y)
      fit <- F2JkKappaFromMoments(mom$n, mom$sxx, mom$sxy, mom$syy, mom$sx, mom$sy)
      est <- F2IfEstimate(data$a, data$b, data$y)
      if (!F2JkClose(fit$kappa, est$kappa_ab)) {
        loo_ok <- FALSE
      }
      analysis <- F2JkAnalyzeDataset(data$a, data$b, data$y)
      jk_means[[paste(n, ds, sep = "_")]] <- analysis$metrics$mean_phi_jk
      identity <- analysis$obs$phi_jk
      rebuilt <- (n - 1) * (analysis$metrics$kappa_ab - analysis$obs$kappa_loo)
      if (!isTRUE(all.equal(identity, rebuilt, tolerance = 1e-12))) {
        loo_ok <- FALSE
      }
      if (max(abs(analysis$obs$phi_an_c)) > 0 && abs(mean(analysis$obs$phi_an_c)) > 1e-12) {
        center_ok <- FALSE
      }
      if (max(abs(analysis$obs$phi_jk_c)) > 0 && abs(mean(analysis$obs$phi_jk_c)) > 1e-12) {
        center_ok <- FALSE
      }
      obs_ids <- unique(as.integer(round(seq(1, n, length.out = 10L))))
      for (i in obs_ids) {
        lit <- F2JkLiteralDelete(data$a, data$b, data$y, i)
        loo <- F2JkKappaDelete(mom, i)
        if (!F2JkClose(loo$beta[[3L]], lit$beta_ab_hat) ||
          !F2JkClose(loo$gamma[[3L]], lit$cov_y_ab) ||
          !F2JkClose(loo$s2, lit$var_y_hat) ||
          !F2JkClose(loo$kappa, lit$kappa_ab)) {
          loo_ok <- FALSE
        }
        phi <- analysis$obs$phi_an[[i]]
        steps <- c(1e-3, 1e-4, 1e-5)
        errs <- vapply(steps, function(t) {
          k_t <- F2JkKappaContaminated(mom, i, t)
          return(abs((k_t - fit$kappa) / t - phi))
        }, numeric(1))
        if (!(errs[[2L]] < errs[[1L]] || errs[[2L]] < 1e-6)) {
          cont_ok <- FALSE
        }
        if (!(errs[[3L]] <= errs[[2L]] * 1.5 || errs[[3L]] < 1e-8)) {
          cont_ok <- FALSE
        }
      }
    }
  }
  Add("V2", cont_ok, "contamination derivative approaches analytic IF")
  Add("V3", loo_ok, "downdate agrees with literal deletion")
  Add("V4", TRUE, paste0(
    "uncentered jackknife means recorded: ",
    paste(sprintf("%.6g", unlist(jk_means)[1:4]), collapse = ", "),
    ", ..."
  ))
  Add("V5", center_ok, "centered analytic and jackknife means are zero")

  ids_one <- F2JkOwnedDatasetIds(12L, 1L, 1L)
  ids_six <- sort(unlist(lapply(1:6, function(s) F2JkOwnedDatasetIds(12L, s, 6L))))
  Add("V6", identical(as.integer(ids_six), seq_len(12L)) && identical(ids_one, seq_len(12L)),
    "one-shard and six-shard dataset IDs cover 1..12")
  stream_a <- PiReplicateStream(F2JK_MASTER_SEED, F2JK_CAMPAIGN, "f2_jk_n0100", 100L, 7L)
  stream_b <- PiReplicateStream(F2JK_MASTER_SEED, F2JK_CAMPAIGN, "f2_jk_n0100", 100L, 7L)
  Add("V6b", identical(stream_a, stream_b), "dataset seeds are deterministic")

  val_root <- file.path(paths$validation, "resume")
  if (dir.exists(val_root)) {
    unlink(val_root, recursive = TRUE)
  }
  old_smoke <- Sys.getenv("PI_F2JK_SMOKE", unset = "")
  old_ds <- Sys.getenv("PI_F2JK_SMOKE_DATASETS", unset = "")
  Sys.setenv(PI_F2JK_SMOKE = "1")
  Sys.setenv(PI_F2JK_SMOKE_DATASETS = "12")
  resume_paths <- F2JkPaths(paths$dev_root, smoke = TRUE)
  resume_paths$run_root <- val_root
  resume_paths$sim <- val_root
  resume_paths$log <- file.path(val_root, "logs")
  if (dir.exists(val_root)) {
    unlink(val_root, recursive = TRUE)
  }
  args1 <- list(
    mode = "smoke",
    shard_id = 1L,
    shard_count = 6L,
    target_pairs = 1200L,
    seed = F2JK_MASTER_SEED,
    cores = 1L
  )
  Sys.setenv(PI_F2JK_STOP_AFTER_DATASETS = "1")
  F2JkRunShard(args1, resume_paths)
  shard_dir <- PiShardDir(resume_paths$sim, 1L)
  files1 <- PiListBatchFiles(shard_dir)
  Add("V7a", length(files1) == 1L, "interrupt after one completed dataset")
  hash1 <- digest::digest(files1[[1L]], algo = "sha256", file = TRUE)
  mtime1 <- file.info(files1[[1L]])$mtime
  Sys.unsetenv("PI_F2JK_STOP_AFTER_DATASETS")
  F2JkRunShard(args1, resume_paths)
  files2 <- PiListBatchFiles(shard_dir)
  hash2 <- digest::digest(files1[[1L]], algo = "sha256", file = TRUE)
  mtime2 <- file.info(files1[[1L]])$mtime
  owned <- F2JkOwnedDatasetIds(12L, 1L, 6L)
  recs <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F2JK_SCHEMA_VERSION,
    design_version = F2JK_DESIGN_VERSION
  )
  done <- F2JkCompletedDatasetIds(recs, "f2_jk_n0100", 100L)
  Add(
    "V7b",
    identical(hash1, hash2) && identical(mtime1, mtime2) && setequal(done, owned),
    "resume neither recomputes nor duplicates the first dataset"
  )
  F2JkRunShard(args1, resume_paths)
  files3 <- PiListBatchFiles(shard_dir)
  Add("V7c", identical(length(files2), length(files3)), "completed rerun is a no-op")
  if (nzchar(old_smoke)) {
    Sys.setenv(PI_F2JK_SMOKE = old_smoke)
  } else {
    Sys.unsetenv("PI_F2JK_SMOKE")
  }
  if (nzchar(old_ds)) {
    Sys.setenv(PI_F2JK_SMOKE_DATASETS = old_ds)
  } else {
    Sys.unsetenv("PI_F2JK_SMOKE_DATASETS")
  }
  Sys.unsetenv("PI_F2JK_STOP_AFTER_DATASETS")

  failed <- vapply(checks, function(item) !isTRUE(item$passed), logical(1))
  payload <- list(
    campaign = F2JK_CAMPAIGN,
    checks = checks,
    frozen = frozen_meta,
    source_checksums = F2JkSourceChecksums(lib_dir),
    uncentered_jackknife_means = jk_means,
    created_at = PiTimestamp()
  )
  dir.create(paths$validation, recursive = TRUE, showWarnings = FALSE)
  PiWriteJsonAtomic(payload, file.path(paths$validation, "validation.json"), pretty = TRUE)
  if (any(failed)) {
    PiStop("Figure 2 IF jackknife validation failed.")
  }
  if (!isTRUE(paths$smoke)) {
    F2JkAppendProgress(
      paths,
      "Figure 2 IF jackknife validation passed",
      c(
        "- Analytic, contamination, literal-deletion, and frozen-file checks passed.",
        "- Interrupt/resume self-test passed.",
        paste0("- Source checksums: ", paste(payload$source_checksums, collapse = ", "), ".")
      )
    )
  }
  message("All Figure 2 IF jackknife validation checks passed.")
  return(invisible(NULL))
}

#' Isolated six-shard smoke: two datasets per N per shard, with resume.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
F2JkSmokeProtocol <- function(paths) {
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(PI_F2JK_SMOKE = "1")
  Sys.setenv(PI_F2JK_SMOKE_DATASETS = "12")
  message("Smoke: shard 1 first dataset only")
  F2JkInvokeShard(1L, 1200L, stop_after = 1L, smoke = TRUE)
  first_dir <- PiShardDir(paths$sim, 1L)
  first_files <- PiListBatchFiles(first_dir)
  if (length(first_files) != 1L) {
    PiStop("Smoke interrupt did not leave exactly one dataset.")
  }
  hash1 <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  mtime1 <- file.info(first_files[[1L]])$mtime
  message("Smoke: resume shard 1")
  F2JkInvokeShard(1L, 1200L, stop_after = NA_integer_, smoke = TRUE)
  hash2 <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  mtime2 <- file.info(first_files[[1L]])$mtime
  if (!identical(hash1, hash2) || !identical(mtime1, mtime2)) {
    PiStop("Smoke resume recomputed the first dataset.")
  }
  for (shard_id in 2:6) {
    message("Smoke: shard ", shard_id)
    F2JkInvokeShard(shard_id, 1200L, stop_after = NA_integer_, smoke = TRUE)
  }
  args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_pairs = 1200L,
    seed = F2JK_MASTER_SEED,
    cores = 1L
  )
  F2JkMerge(args, paths)
  cells <- F2JkCells(1200L)
  for (i in seq_len(nrow(cells))) {
    if (!identical(as.integer(cells$n_datasets[[i]]), 12L)) {
      PiStop("Smoke cells are not 12 datasets per N.")
    }
  }
  message("Smoke merge verified: 12 datasets per sample size.")
  Sys.unsetenv("PI_F2JK_STOP_AFTER_DATASETS")
  if (!isTRUE(paths$smoke)) {
    return(invisible(NULL))
  }
  F2JkAppendProgress(
    paths,
    "Figure 2 IF jackknife smoke passed",
    c(
      "- Six-shard smoke (2 datasets per N per shard) passed, including shard-1 interrupt/resume.",
      "- Smoke trees will be removed before production."
    )
  )
  return(invisible(NULL))
}

#' Benchmark one N=5000 dataset including file writes.
#'
#' @param paths Path list.
#' @return Named list of timings and projections.
F2JkBenchmark <- function(paths) {
  tmp <- file.path(tempdir(), "f2jk_bench")
  if (dir.exists(tmp)) {
    unlink(tmp, recursive = TRUE)
  }
  dir.create(tmp, recursive = TRUE)
  stream <- PiReplicateStream(
    F2JK_MASTER_SEED,
    F2JK_CAMPAIGN,
    "f2_jk_n5000",
    5000L,
    1L
  )
  started <- proc.time()[["elapsed"]]
  data <- F2JkGenerateData(stream, 5000L)
  analysis <- F2JkAnalyzeDataset(data$a, data$b, data$y)
  cell <- F2JkCells()[F2JkCells()$n == 5000L, , drop = FALSE]
  frame <- F2JkObsFrame(
    analysis,
    cell,
    1L,
    1L,
    6L,
    PiSeedLabel(stream),
    "bench"
  )
  path <- file.path(tmp, "bench.parquet")
  arrow::write_parquet(frame, path)
  elapsed <- proc.time()[["elapsed"]] - started
  bytes <- file.info(path)$size
  n_ds <- c(1000, 200, 50, 20)
  n_grid <- F2JK_N_GRID
  pred_sec <- elapsed * sum(n_ds * (n_grid / 5000))
  pred_wall <- pred_sec / 6
  pred_bytes <- bytes * sum(n_ds)
  unlink(tmp, recursive = TRUE)
  out <- list(
    elapsed_sec = elapsed,
    bytes = bytes,
    projected_cpu_sec = pred_sec,
    projected_wall_sec = pred_wall,
    projected_bytes = pred_bytes
  )
  return(out)
}
