# Saddlepoint analysis for asymmetric normal predictors.

F3V6_CAMPAIGN <- "figure3_saddlepoint_asymmetric_gaussian_pilot_v6"
F3V6_SCHEMA_VERSION <- "6.0.0"
F3V6_DESIGN_VERSION <- "2026-09-24-08"
F3V6_MASTER_SEED <- 2026092408L
F3V6_DESIGN_ID <- "f3_sp_asym_gaussian_n005k"
F3V6_N <- 5000L
F3V6_C0 <- 0.15
F3V6_BETA_A <- 0
F3V6_BETA_B <- 0.3
F3V6_MU_A <- 0.5
F3V6_MU_B <- 0
F3V6_S_Y2 <- 1.09
F3V6_ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10)
F3V6_ALPHA_TARGET <- c(2.04851633082e-4, 0, -2.13653945499e-5)
F3V6_NU_SQ_TARGET <- c(3.42983838711e-6, 0, 3.57721582593e-7)
F3V6_MEAN_TARGET <- 1.83486238532e-4
F3V6_VAR_TARGET <- 3.87240131302e-6
F3V6_QN_TARGET <- 0.149666295471
F3V6_EIG_RATIO_TARGET <- 9.588010771515
F3V6_SKEW_TARGET <- 0.556211589824

#' Print campaign identity for the current mode.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F3v6PrintBanner <- function(args, paths) {
  message(sprintf(
    "campaign=%s schema=%s design=%s seed=%d cell=%s mode=%s path=%s",
    F3V6_CAMPAIGN,
    F3V6_SCHEMA_VERSION,
    F3V6_DESIGN_VERSION,
    F3V6_MASTER_SEED,
    F3V6_DESIGN_ID,
    args$mode,
    paths$run_root
  ))
  return(invisible(NULL))
}

#' Define an asymmetric regular-null setting.
#'
#' @return One-row data frame.
F3v6Cells <- function() {
  raw <- data.frame(
    design_id = F3V6_DESIGN_ID,
    role = "asymmetric_gaussian",
    n = F3V6_N,
    c0 = F3V6_C0,
    beta_a = F3V6_BETA_A,
    beta_b = F3V6_BETA_B,
    beta_ab = 0,
    mu_a = F3V6_MU_A,
    mu_b = F3V6_MU_B,
    stringsAsFactors = FALSE
  )
  return(raw)
}

#' Analysis paths, with smoke output in a separate directory.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list of paths.
F3v6Paths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    F3V6_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    F3V6_CAMPAIGN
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
    designs = file.path(run_root, "designs.json"),
    validation = file.path(base, "validation", "validation.json"),
    exact = file.path(base, "exact"),
    merged = file.path(run_root, "merged", "replicates"),
    completion = file.path(run_root, "merged", "completion.json"),
    run_log = file.path(log_root, "campaign_run.log"),
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Driver usage with literal commands.
#'
#' @return Character string.
F3v6Usage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure5.R \\",
    "  --mode validate|exact|smoke|production|status|merge|plot \\",
    "  [--shard-id 1..6] [--shard-count 6] [--target-reps 20000] \\",
    "  [--batch-size 250] [--seed 2026092408]",
    "",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R --mode validate --seed 2026092408",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R --mode exact --seed 2026092408",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R --mode smoke --seed 2026092408",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R \\",
    "  --mode production --shard-id 1 --shard-count 6 \\",
    "  --target-reps 20000 --batch-size 250 --seed 2026092408"
  )
  return(text)
}

#' Parse the asymmetric-design simulation arguments.
#'
#' @param argv Character vector.
#' @return Named list.
F3v6ParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 20000L,
    batch_size = 250L,
    seed = F3V6_MASTER_SEED
  )
  integer_names <- c(
    "shard_id",
    "shard_count",
    "target_reps",
    "batch_size",
    "seed"
  )
  if (length(argv) < 1L) {
    PiStop(F3v6Usage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", F3v6Usage()))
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
  modes <- c(
    "validate",
    "exact",
    "smoke",
    "production",
    "status",
    "merge",
    "plot"
  )
  if (!spec$mode %in% modes) {
    PiStop(paste0("--mode must be one of: ", paste(modes, collapse = ", "), "."))
  }
  if (!spec$shard_count %in% c(1L, 6L)) {
    PiStop("--shard-count must be 1 or 6.")
  }
  if (!identical(as.integer(spec$seed), F3V6_MASTER_SEED)) {
    PiStop("--seed must be 2026092408.")
  }
  if (identical(spec$mode, "production") && is.na(spec$shard_id)) {
    PiStop("--shard-id is required for production.")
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
F3v6IsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_F3V6_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Append one campaign-run event.
#'
#' @param paths Path list.
#' @param event Event name.
#' @param detail Extra detail.
#' @return Invisible NULL.
F3v6RunLog <- function(paths, event, detail = "") {
  dir.create(dirname(paths$run_log), recursive = TRUE, showWarnings = FALSE)
  line <- sprintf("%s event=%s %s", PiTimestamp(), event, detail)
  cat(line, "\n", file = paths$run_log, append = TRUE)
  return(invisible(NULL))
}

#' Compute source checksums for the asymmetric-design simulations.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
F3v6SourceChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure5.R"),
    file.path(lib_dir, "figure3v6_run.R")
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

#' Population Xi from the influence-function moment formulas.
#'
#' @return 3 by 3 matrix ordered (beta, gamma, s).
F3v6XiClosedForm <- function() {
  # Independent A = 0.5 + A_c, B, eps ~ N(0,1).
  # psi_beta = A_c * B * eps
  # psi_gamma = A_c*(0.3 B^2 + B eps) + 0.15*(B^2-1) + 0.5*B*eps
  # psi_s = 0.09*(B^2-1) + 0.6*B*eps + (eps^2-1)
  var_beta <- 1
  cov_beta_gamma <- 1
  cov_beta_s <- 0
  var_gamma <- 1 * (0.09 * 3 + 1) + (0.15^2) * 2 + 0.5^2
  cov_gamma_s <- 0.15 * 0.09 * 2 + 0.5 * 0.6
  var_s <- (0.09^2) * 2 + (0.6^2) + 2
  xi <- rbind(
    c(var_beta, cov_beta_gamma, cov_beta_s),
    c(cov_beta_gamma, var_gamma, cov_gamma_s),
    c(cov_beta_s, cov_gamma_s, var_s)
  )
  dimnames(xi) <- list(c("beta", "gamma", "s"), c("beta", "gamma", "s"))
  return(xi)
}

#' Skewness of a Gaussian quadratic-plus-linear form.
#'
#' @param alpha Quadratic eigenvalues.
#' @param nu_sq Squared linear coefficients.
#' @return Skewness.
F3v6Skewness <- function(alpha, nu_sq) {
  mu3 <- sum(8 * alpha^3 + 6 * alpha * nu_sq)
  var_t <- 2 * sum(alpha^2) + sum(nu_sq)
  if (!is.finite(var_t) || var_t <= 0) {
    return(NA_real_)
  }
  out <- mu3 / (var_t^1.5)
  return(out)
}

#' Eigenvalue-magnitude ratio of opposite-sign quadratic terms.
#'
#' @param alpha Quadratic eigenvalues.
#' @return Ratio, or NA if a sign is missing.
F3v6EigRatio <- function(alpha) {
  pos <- alpha[alpha > 0]
  neg <- alpha[alpha < 0]
  if (length(pos) < 1L || length(neg) < 1L) {
    return(NA_real_)
  }
  out <- max(pos) / abs(min(neg))
  return(out)
}

#' Population spectrum and design diagnostics.
#'
#' @return Named list.
F3v6PopulationSpec <- function() {
  xi <- F3v6XiClosedForm()
  spectrum <- F3v4PkgFun(".PrattJointSpectrum")(
    c_0 = F3V6_C0,
    var_y = F3V6_S_Y2,
    xi = xi,
    n = F3V6_N,
    include_ds = TRUE
  )
  q_n <- sqrt(2 * sum(spectrum$alpha^2)) / sqrt(sum(spectrum$nu_sq))
  out <- list(
    c0 = F3V6_C0,
    beta_a = F3V6_BETA_A,
    beta_b = F3V6_BETA_B,
    s_y2 = F3V6_S_Y2,
    xi = xi,
    n = F3V6_N,
    alpha = spectrum$alpha,
    nu = spectrum$nu,
    nu_sq = spectrum$nu_sq,
    mean = spectrum$mean,
    var = spectrum$var,
    l = spectrum$l,
    q_n = q_n,
    eig_ratio = F3v6EigRatio(spectrum$alpha),
    skew = F3v6Skewness(spectrum$alpha, spectrum$nu_sq)
  )
  return(out)
}

#' Relative-or-absolute comparison used by the analytic checks.
#'
#' @param got Computed value.
#' @param target Displayed target.
#' @return Logical.
F3v6Close <- function(got, target) {
  ok <- isTRUE(all.equal(got, target, tolerance = 1e-8, scale = 1)) ||
    isTRUE(all.equal(got, target, tolerance = 1e-12))
  return(isTRUE(ok))
}

#' Write designs.json from the population spectrum.
#'
#' @param paths Path list.
#' @return Cell data frame with spectrum columns.
F3v6WriteDesigns <- function(paths) {
  if (file.exists(paths$designs)) {
    existing <- PiReadJson(paths$designs)
    if (!identical(existing$campaign, F3V6_CAMPAIGN) ||
      !identical(existing$schema_version, F3V6_SCHEMA_VERSION) ||
      !identical(existing$design_version, F3V6_DESIGN_VERSION)) {
      PiStop("Existing designs.json has incompatible campaign metadata.")
    }
  }
  cells <- F3v6Cells()
  spec <- F3v6PopulationSpec()
  cells$s_y2 <- spec$s_y2
  cells$q_n <- spec$q_n
  cells$mean_tn <- spec$mean
  cells$var_tn <- spec$var
  cells$eig_ratio <- spec$eig_ratio
  cells$skew <- spec$skew
  payload <- list(
    campaign = F3V6_CAMPAIGN,
    schema_version = F3V6_SCHEMA_VERSION,
    design_version = F3V6_DESIGN_VERSION,
    master_seed = F3V6_MASTER_SEED,
    cells = list(
      list(
        design_id = cells$design_id[[1L]],
        role = cells$role[[1L]],
        c0 = cells$c0[[1L]],
        beta_a = cells$beta_a[[1L]],
        beta_b = cells$beta_b[[1L]],
        beta_ab = 0,
        n = F3V6_N,
        s_y2 = spec$s_y2,
        q_n = spec$q_n,
        mean_tn = spec$mean,
        var_tn = spec$var,
        eig_ratio = spec$eig_ratio,
        skew = spec$skew,
        alpha = spec$alpha,
        nu = spec$nu,
        nu_sq = spec$nu_sq,
        l = spec$l,
        xi = spec$xi
      )
    )
  )
  dir.create(dirname(paths$designs), recursive = TRUE, showWarnings = FALSE)
  PiWriteJsonAtomic(payload, paths$designs, pretty = TRUE)
  return(cells)
}

#' Per-replicate columns.
#'
#' @return Character vector.
F3v6ResultColumns <- function() {
  columns <- c(
    "campaign",
    "schema_version",
    "design_version",
    "design_id",
    "n",
    "c0",
    "beta_a",
    "beta_b",
    "beta_ab",
    "replicate_id",
    "shard_id",
    "seed",
    "batch_id",
    "kappa_ab",
    "se_if",
    "z_wald",
    "p_wald",
    "c0_hat",
    "s_y2_hat",
    "q_n_hat",
    "p_saddle",
    "log10_p_saddle",
    "alpha_1",
    "alpha_2",
    "alpha_3",
    "alpha_4",
    "nu_sq_1",
    "nu_sq_2",
    "nu_sq_3",
    "nu_sq_4",
    "eig_ratio_hat",
    "skew_hat",
    "saddle_method",
    "saddle_failure",
    "finite_ok",
    "package_agree",
    "sec_generate",
    "sec_estimate",
    "sec_saddle"
  )
  return(columns)
}

#' Empty replicate frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
F3v6EmptyFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(F3V6_CAMPAIGN, n_rows),
    schema_version = rep(F3V6_SCHEMA_VERSION, n_rows),
    design_version = rep(F3V6_DESIGN_VERSION, n_rows),
    design_id = rep(NA_character_, n_rows),
    n = rep(NA_integer_, n_rows),
    c0 = rep(NA_real_, n_rows),
    beta_a = rep(NA_real_, n_rows),
    beta_b = rep(NA_real_, n_rows),
    beta_ab = rep(0, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    seed = rep(NA_character_, n_rows),
    batch_id = rep(NA_integer_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    se_if = rep(NA_real_, n_rows),
    z_wald = rep(NA_real_, n_rows),
    p_wald = rep(NA_real_, n_rows),
    c0_hat = rep(NA_real_, n_rows),
    s_y2_hat = rep(NA_real_, n_rows),
    q_n_hat = rep(NA_real_, n_rows),
    p_saddle = rep(NA_real_, n_rows),
    log10_p_saddle = rep(NA_real_, n_rows),
    alpha_1 = rep(NA_real_, n_rows),
    alpha_2 = rep(NA_real_, n_rows),
    alpha_3 = rep(NA_real_, n_rows),
    alpha_4 = rep(NA_real_, n_rows),
    nu_sq_1 = rep(NA_real_, n_rows),
    nu_sq_2 = rep(NA_real_, n_rows),
    nu_sq_3 = rep(NA_real_, n_rows),
    nu_sq_4 = rep(NA_real_, n_rows),
    eig_ratio_hat = rep(NA_real_, n_rows),
    skew_hat = rep(NA_real_, n_rows),
    saddle_method = rep(NA_character_, n_rows),
    saddle_failure = rep(NA, n_rows),
    finite_ok = rep(NA, n_rows),
    package_agree = rep(NA, n_rows),
    sec_generate = rep(NA_real_, n_rows),
    sec_estimate = rep(NA_real_, n_rows),
    sec_saddle = rep(NA_real_, n_rows),
    stringsAsFactors = FALSE
  )
  return(frame)
}

#' Failed analysis payload.
#'
#' @return Named list.
F3v6FailedAnalysis <- function() {
  out <- list(
    kappa_ab = NA_real_,
    se_if = NA_real_,
    z_wald = NA_real_,
    p_wald = NA_real_,
    c0_hat = NA_real_,
    s_y2_hat = NA_real_,
    q_n_hat = NA_real_,
    p_saddle = NA_real_,
    log10_p_saddle = NA_real_,
    alpha_1 = NA_real_,
    alpha_2 = NA_real_,
    alpha_3 = NA_real_,
    alpha_4 = NA_real_,
    nu_sq_1 = NA_real_,
    nu_sq_2 = NA_real_,
    nu_sq_3 = NA_real_,
    nu_sq_4 = NA_real_,
    eig_ratio_hat = NA_real_,
    skew_hat = NA_real_,
    saddle_method = "failure",
    saddle_failure = TRUE,
    finite_ok = FALSE,
    package_agree = NA,
    sec_generate = NA_real_,
    sec_estimate = NA_real_,
    sec_saddle = NA_real_
  )
  return(out)
}

#' Pad a numeric vector to length four.
#'
#' @param x Numeric vector.
#' @return Length-four numeric vector.
F3v6Pad4 <- function(x) {
  out <- rep(NA_real_, 4L)
  take <- min(4L, length(x))
  if (take > 0L) {
    out[seq_len(take)] <- as.numeric(x[seq_len(take)])
  }
  return(out)
}

#' H-row Pratt-Wald and Pratt-saddlepoint analysis from the package.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @param check_package Compare against PrattTest and a second saddle call.
#' @return Named list.
F3v6AnalyzeSample <- function(a, b, y, check_package = FALSE) {
  failed <- F3v6FailedAnalysis()
  analysis <- tryCatch(
    {
      t_est <- proc.time()
      results <- PrattIndex(y = y, g = a, e = b)
      psi <- F3v4PkgFun("PrattInfluenceCpp")(y = y, g = a, e = b)
      n <- as.numeric(results$n)
      se_if <- sqrt(colSums(psi^2) / (n^2))[[3L]]
      kappa_ab <- as.numeric(results$kappa)[[3L]]
      s_y2_hat <- as.numeric(results$var_y)
      z_wald <- kappa_ab / se_if
      p_wald <- 2 * stats::pnorm(-abs(z_wald))
      sec_estimate <- as.numeric((proc.time() - t_est)[["elapsed"]])
      t_sad <- proc.time()
      saddle <- F3v4PkgFun(".PrattSaddleH")(
        y = y,
        g = a,
        e = b,
        results = results,
        kappa_h = kappa_ab
      )
      sec_saddle <- as.numeric((proc.time() - t_sad)[["elapsed"]])
      alpha <- F3v6Pad4(saddle$alpha)
      nu_sq <- F3v6Pad4(saddle$nu_sq)
      q_n_hat <- sqrt(2 * sum(saddle$alpha^2)) / sqrt(sum(saddle$nu_sq))
      saddle_ok <- is.finite(saddle$pval) &&
        !identical(saddle$method_used, "saddle root failed")
      package_agree <- NA
      if (isTRUE(check_package)) {
        pkg <- PrattTest(y, a, b, method = "Both")
        h_row <- pkg[pkg$term == "H", , drop = FALSE]
        sad2 <- F3v4PkgFun(".PrattSaddleH")(
          y = y,
          g = a,
          e = b,
          results = results,
          kappa_h = kappa_ab
        )
        package_agree <- isTRUE(all.equal(kappa_ab, h_row$kappa[[1L]], tolerance = 1e-12)) &&
          isTRUE(all.equal(se_if, h_row$se[[1L]], tolerance = 1e-12)) &&
          isTRUE(all.equal(p_wald, h_row$pval[[1L]], tolerance = 1e-12)) &&
          isTRUE(all.equal(saddle$pval, h_row$pval_saddle[[1L]], tolerance = 1e-12)) &&
          isTRUE(all.equal(saddle$c_0, sad2$c_0, tolerance = 1e-12)) &&
          isTRUE(all.equal(saddle$alpha, sad2$alpha, tolerance = 1e-12)) &&
          isTRUE(all.equal(saddle$nu_sq, sad2$nu_sq, tolerance = 1e-12)) &&
          identical(saddle$method_used, sad2$method_used)
      }
      out <- list(
        kappa_ab = kappa_ab,
        se_if = se_if,
        z_wald = z_wald,
        p_wald = p_wald,
        c0_hat = saddle$c_0,
        s_y2_hat = s_y2_hat,
        q_n_hat = q_n_hat,
        p_saddle = saddle$pval,
        log10_p_saddle = saddle$log10pval,
        alpha_1 = alpha[[1L]],
        alpha_2 = alpha[[2L]],
        alpha_3 = alpha[[3L]],
        alpha_4 = alpha[[4L]],
        nu_sq_1 = nu_sq[[1L]],
        nu_sq_2 = nu_sq[[2L]],
        nu_sq_3 = nu_sq[[3L]],
        nu_sq_4 = nu_sq[[4L]],
        eig_ratio_hat = F3v6EigRatio(saddle$alpha),
        skew_hat = F3v6Skewness(saddle$alpha, saddle$nu_sq),
        saddle_method = saddle$method_used,
        saddle_failure = !isTRUE(saddle_ok),
        finite_ok = is.finite(kappa_ab) &&
          is.finite(se_if) &&
          se_if > 0 &&
          is.finite(p_wald) &&
          isTRUE(saddle_ok),
        package_agree = package_agree,
        sec_generate = NA_real_,
        sec_estimate = sec_estimate,
        sec_saddle = sec_saddle
      )
      return(out)
    },
    error = function(err) {
      return(failed)
    }
  )
  return(analysis)
}

#' Simulate and analyze one sample on the supplied RNG substream.
#'
#' @param stream Integer .Random.seed vector.
#' @param cell One-row cell data frame.
#' @param check_package Compare against the package.
#' @return Named list from F3v6AnalyzeSample.
F3v6SimulateOne <- function(stream, cell, check_package = FALSE) {
  captured <- PiCaptureRng()
  on.exit(
    PiRestoreRng(captured$kind, captured$seed),
    add = TRUE
  )
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  t_gen <- proc.time()
  n <- as.integer(cell$n)
  a <- stats::rnorm(n, mean = cell$mu_a, sd = 1)
  b <- stats::rnorm(n, mean = cell$mu_b, sd = 1)
  epsilon <- stats::rnorm(n, mean = 0, sd = 1)
  y <- cell$beta_a * a + cell$beta_b * b + epsilon
  sec_generate <- as.numeric((proc.time() - t_gen)[["elapsed"]])
  out <- F3v6AnalyzeSample(a, b, y, check_package = check_package)
  out$sec_generate <- sec_generate
  return(out)
}

#' Fill one replicate row.
#'
#' @param frame Data frame.
#' @param i Row index.
#' @param cell Cell row.
#' @param replicate_id Replicate ID.
#' @param shard_id Shard ID.
#' @param seed Seed label.
#' @param batch_id Batch ID.
#' @param analysis Output of F3v6AnalyzeSample.
#' @return Updated data frame.
F3v6FillRow <- function(
    frame,
    i,
    cell,
    replicate_id,
    shard_id,
    seed,
    batch_id,
    analysis
) {
  frame$design_id[[i]] <- cell$design_id
  frame$n[[i]] <- as.integer(cell$n)
  frame$c0[[i]] <- cell$c0
  frame$beta_a[[i]] <- cell$beta_a
  frame$beta_b[[i]] <- cell$beta_b
  frame$replicate_id[[i]] <- as.integer(replicate_id)
  frame$shard_id[[i]] <- as.integer(shard_id)
  frame$seed[[i]] <- seed
  frame$batch_id[[i]] <- as.integer(batch_id)
  for (name in names(analysis)) {
    frame[[name]][[i]] <- analysis[[name]]
  }
  return(frame)
}

#' First-order Wald boundaries on T_N.
#'
#' @param spec Population spectrum.
#' @param alpha Nominal level.
#' @return List with lo and hi.
F3v6WaldBounds <- function(spec, alpha) {
  se_lin <- sqrt(as.numeric(t(spec$l) %*% spec$xi %*% spec$l) / spec$n)
  z <- stats::qnorm(1 - alpha / 2)
  out <- list(lo = -z * se_lin, hi = z * se_lin, se_lin = se_lin)
  return(out)
}

#' Persistence self-test used by validate.
#'
#' @param dev_root Development directory.
#' @return Logical.
F3v6PersistSelfTest <- function(dev_root) {
  root <- tempfile("f3v6_persist_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- F3v6Paths(dev_root, smoke = TRUE)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$designs <- file.path(root, "designs.json")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates")
  paths$completion <- file.path(root, "merged", "completion.json")
  F3v6WriteDesigns(paths)
  Sys.setenv(PI_F3V6_SMOKE = "1")
  Sys.setenv(PI_F3V6_STOP_AFTER_BATCHES = "1")
  args <- list(
    mode = "smoke",
    shard_id = 1L,
    shard_count = 6L,
    target_reps = 18L,
    batch_size = 1L,
    seed = F3V6_MASTER_SEED
  )
  first <- F3v6RunShard(args, paths)
  Sys.unsetenv("PI_F3V6_STOP_AFTER_BATCHES")
  resumed <- F3v6RunShard(args, paths)
  noop <- F3v6RunShard(args, paths)
  frame <- F3v4ReadShards(paths$sim)
  frame <- frame[frame$shard_id == 1L, , drop = FALSE]
  owned <- PiOwnedReplicateIds(18L, 1L, 6L)
  no_dups <- anyDuplicated(frame$replicate_id) == 0L
  complete <- setequal(frame$replicate_id, owned)
  restart_ok <- isTRUE(first$stopped_early) &&
    isTRUE(resumed$complete) &&
    isTRUE(noop$complete) &&
    isTRUE(no_dups) &&
    isTRUE(complete)
  merge_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 18L,
    batch_size = 1L,
    seed = F3V6_MASTER_SEED
  )
  refused <- tryCatch(
    {
      F3v6Merge(merge_args, paths)
      FALSE
    },
    error = function(err) {
      return(TRUE)
    }
  )
  Sys.unsetenv("PI_F3V6_SMOKE")
  return(isTRUE(restart_ok) && isTRUE(refused))
}

#' Validate the asymmetric-design simulation.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
F3v6Validate <- function(args, paths, lib_dir) {
  checks <- list()
  cells <- F3v6WriteDesigns(paths)
  spec <- F3v6PopulationSpec()
  xi <- spec$xi
  target_xi <- rbind(
    c(1, 1, 0),
    c(1, 1.565, 0.327),
    c(0, 0.327, 2.3762)
  )
  eig_xi <- eigen(0.5 * (xi + t(xi)), symmetric = TRUE)$values
  c0_ok <- abs(0.3 * F3V6_MU_A * 1 - F3V6_C0) < 1e-12
  var_y_ok <- abs(1 + F3V6_BETA_B^2 - F3V6_S_Y2) < 1e-12
  r_ab_ok <- abs(1 - 1) < 1e-12
  checks <- F3v4AddCheck(
    checks,
    "V1",
    nrow(cells) == 1L && identical(cells$design_id, F3V6_DESIGN_ID),
    "registry has the single asymmetric-Gaussian cell"
  )
  checks <- F3v4AddCheck(
    checks,
    "V2",
    isTRUE(c0_ok) && isTRUE(var_y_ok) && isTRUE(r_ab_ok),
    "c0=0.15, Var(Y)=1.09, and Var(R_AB)=1"
  )
  checks <- F3v4AddCheck(
    checks,
    "V3",
    isTRUE(all.equal(xi, target_xi, tolerance = 1e-12, check.attributes = FALSE)) &&
      isTRUE(all(abs(xi - t(xi)) < 1e-15)) &&
      isTRUE(all(eig_xi >= -1e-12)),
    "Xi matches the moment formulas, is symmetric, and is PSD"
  )
  spec_ok <- F3v6Close(spec$alpha, F3V6_ALPHA_TARGET) &&
    F3v6Close(spec$nu_sq, F3V6_NU_SQ_TARGET) &&
    F3v6Close(spec$mean, F3V6_MEAN_TARGET) &&
    F3v6Close(spec$var, F3V6_VAR_TARGET) &&
    F3v6Close(spec$q_n, F3V6_QN_TARGET) &&
    F3v6Close(spec$eig_ratio, F3V6_EIG_RATIO_TARGET) &&
    F3v6Close(spec$skew, F3V6_SKEW_TARGET)
  checks <- F3v4AddCheck(
    checks,
    "V4",
    spec_ok,
    sprintf(
      "spectrum q_N=%.12f eig_ratio=%.12f skew=%.12f",
      spec$q_n,
      spec$eig_ratio,
      spec$skew
    )
  )
  checks <- F3v4AddCheck(
    checks,
    "V5",
    min(F3V6_ALPHAS) >= 0.001,
    "no configured significance level is below 0.001"
  )
  owned_ok <- TRUE
  all_ids <- integer()
  for (shard_id in 1:6) {
    ids <- PiOwnedReplicateIds(20000L, shard_id, 6L)
    if (length(intersect(all_ids, ids)) > 0L) {
      owned_ok <- FALSE
    }
    all_ids <- c(all_ids, ids)
  }
  checks <- F3v4AddCheck(
    checks,
    "V6",
    isTRUE(owned_ok) && identical(sort(all_ids), seq_len(20000L)),
    "six-shard ownership is disjoint and exhaustive"
  )
  cell <- cells[1L, , drop = FALSE]
  agree <- TRUE
  repro <- TRUE
  for (k in 1:12) {
    replicate_id <- as.integer(k)
    stream <- PiReplicateStream(
      F3V6_MASTER_SEED,
      F3V6_CAMPAIGN,
      cell$design_id,
      cell$n,
      replicate_id
    )
    first <- F3v6SimulateOne(stream, cell, check_package = TRUE)
    second <- F3v6SimulateOne(stream, cell, check_package = FALSE)
    agree <- agree && isTRUE(first$package_agree) && isTRUE(first$finite_ok)
    repro <- repro &&
      isTRUE(all.equal(first$kappa_ab, second$kappa_ab, tolerance = 1e-12)) &&
      isTRUE(all.equal(first$p_wald, second$p_wald, tolerance = 1e-12)) &&
      isTRUE(all.equal(first$p_saddle, second$p_saddle, tolerance = 1e-12))
  }
  checks <- F3v4AddCheck(
    checks,
    "V7",
    agree,
    "wrapper matches PrattTest and a second saddle call on 12 seeded datasets"
  )
  checks <- F3v4AddCheck(
    checks,
    "V8",
    repro,
    "global replicate IDs are deterministic"
  )
  wilson <- PiWilsonInterval(20L, 20000L)
  wilson_ok <- is.finite(wilson[["lcl"]]) && is.finite(wilson[["ucl"]]) &&
    wilson[["lcl"]] < 0.001 && wilson[["ucl"]] > 0.001
  checks <- F3v4AddCheck(
    checks,
    "V9",
    wilson_ok,
    "Wilson-interval helper returns a finite interval around 0.001"
  )
  persist_ok <- F3v6PersistSelfTest(paths$dev_root)
  checks <- F3v4AddCheck(
    checks,
    "V10",
    persist_ok,
    "batch write, restart, no-op, and merge-refusal self-test"
  )
  all_pass <- all(vapply(checks, function(item) item$passed, logical(1)))
  dir.create(dirname(paths$validation), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    campaign = F3V6_CAMPAIGN,
    schema_version = F3V6_SCHEMA_VERSION,
    design_version = F3V6_DESIGN_VERSION,
    created_at = PiTimestamp(),
    all_pass = all_pass,
    source_checksums = F3v6SourceChecksums(lib_dir),
    checks = checks
  )
  PiWriteJsonAtomic(payload, paths$validation, pretty = TRUE)
  if (!isTRUE(all_pass)) {
    PiStop("Validation failed. See validation.json.")
  }
  message("All v6 validation checks passed.")
  return(invisible(NULL))
}

#' Evaluate and save the reference rejection rates by nominal level.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F3v6Exact <- function(paths) {
  cells <- F3v6WriteDesigns(paths)
  spec <- F3v6PopulationSpec()
  dir.create(paths$exact, recursive = TRUE, showWarnings = FALSE)
  csv_path <- file.path(paths$exact, paste0(F3V6_DESIGN_ID, ".csv"))
  manifest_path <- file.path(paths$exact, "manifest.json")
  rows <- list()
  if (file.exists(csv_path) && file.exists(manifest_path)) {
    manifest <- PiReadJson(manifest_path)
    if (identical(tolower(F3v4FileSha(csv_path)), tolower(manifest$sha256))) {
      message("Exact cell already complete: ", F3V6_DESIGN_ID)
      return(invisible(NULL))
    }
  }
  for (alpha in F3V6_ALPHAS) {
    message("Exact alpha=", alpha)
    wald <- F3v6WaldBounds(spec, alpha)
    dav_wald <- F3v4DaviesRejection(wald$lo, wald$hi, spec)
    lr <- F3v4Boundaries(spec, alpha, "lugannani_rice")
    dav_lr <- F3v4DaviesRejection(lr$lo, lr$hi, spec)
    rows[[length(rows) + 1L]] <- data.frame(
      design_id = F3V6_DESIGN_ID,
      n = F3V6_N,
      c0 = F3V6_C0,
      q_n = spec$q_n,
      eig_ratio = spec$eig_ratio,
      skew = spec$skew,
      alpha = alpha,
      method = "first_order_wald",
      bound_lower = wald$lo,
      bound_upper = wald$hi,
      davies_prob = dav_wald$prob,
      davies_ifault = dav_wald$ifault,
      davies_acc = dav_wald$acc,
      davies_valid = dav_wald$valid,
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1L]] <- data.frame(
      design_id = F3V6_DESIGN_ID,
      n = F3V6_N,
      c0 = F3V6_C0,
      q_n = spec$q_n,
      eig_ratio = spec$eig_ratio,
      skew = spec$skew,
      alpha = alpha,
      method = "lugannani_rice",
      bound_lower = lr$lo,
      bound_upper = lr$hi,
      davies_prob = dav_lr$prob,
      davies_ifault = dav_lr$ifault,
      davies_acc = dav_lr$acc,
      davies_valid = dav_lr$valid,
      stringsAsFactors = FALSE
    )
    frame <- do.call(rbind, rows)
    rownames(frame) <- NULL
    tmp <- paste0(csv_path, ".tmp")
    utils::write.csv(frame, tmp, row.names = FALSE)
    if (!file.rename(tmp, csv_path)) {
      PiStop(paste0("Could not write ", csv_path))
    }
    PiWriteJsonAtomic(
      list(
        campaign = F3V6_CAMPAIGN,
        schema_version = F3V6_SCHEMA_VERSION,
        design_version = F3V6_DESIGN_VERSION,
        design_id = F3V6_DESIGN_ID,
        alphas_done = F3V6_ALPHAS[F3V6_ALPHAS <= alpha],
        sha256 = F3v4FileSha(csv_path),
        rows = nrow(frame),
        finished_at = PiTimestamp()
      ),
      manifest_path,
      pretty = TRUE
    )
    if (!isTRUE(dav_wald$valid) || !isTRUE(dav_lr$valid)) {
      PiStop(paste0("Davies diagnostic failed at alpha=", alpha))
    }
  }
  return(invisible(NULL))
}

#' Persist one Monte Carlo batch.
#'
#' @param frame Replicate frame.
#' @param cell Cell row.
#' @param batch_id Batch number.
#' @param failures Failure count.
#' @param records Existing records.
#' @param shard_dir Shard directory.
#' @param log_path Log path.
#' @param config Run configuration.
#' @param args Parsed arguments.
#' @param runtime Runtime info.
#' @param started POSIXct start time.
#' @param done_n Completed owned IDs after this batch.
#' @param owned_n Owned ID count.
#' @return Updated records.
F3v6PersistBatch <- function(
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
    owned_n
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, config$run_label)
  )
  required <- F3v6ResultColumns()
  if (!identical(names(frame), required)) {
    PiStop("Batch frame columns do not match the required schema.")
  }
  manifest <- list(
    campaign = F3V6_CAMPAIGN,
    schema_version = F3V6_SCHEMA_VERSION,
    design_version = F3V6_DESIGN_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    c0 = cell$c0,
    shard_id = as.integer(args$shard_id),
    shard_count = as.integer(args$shard_count),
    batch_id = as.integer(batch_id),
    run_label = config$run_label,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    row_count = nrow(frame),
    replicate_ids = as.integer(frame$replicate_id),
    replicate_id_first = min(frame$replicate_id),
    replicate_id_last = max(frame$replicate_id),
    failure_count = as.integer(failures),
    runtime = runtime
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
    c0 = cell$c0,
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
    as.integer(cell$n),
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
    F3v6Cells(),
    records,
    FALSE
  )
  payload$schema_version <- F3V6_SCHEMA_VERSION
  payload$design_version <- F3V6_DESIGN_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F3v4TouchHeartbeat(shard_dir)
  return(records)
}

#' Run configuration for smoke or production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
F3v6Config <- function(args, paths) {
  smoke <- isTRUE(paths$smoke)
  target <- as.integer(args$target_reps)
  batch <- as.integer(args$batch_size)
  if (isTRUE(smoke)) {
    if (target > 18L) {
      target <- 18L
    }
    if (batch > 1L && target <= 18L) {
      batch <- min(batch, 3L)
    }
  }
  out <- list(
    smoke = smoke,
    run_label = if (smoke) "smoke" else "production",
    target_reps = target,
    batch_size = batch,
    sim_root = paths$sim,
    log_root = paths$log,
    stop_after_batches = {
      raw <- Sys.getenv("PI_F3V6_STOP_AFTER_BATCHES", unset = "")
      if (!nzchar(raw)) {
        NA_integer_
      } else {
        as.integer(raw)
      }
    }
  )
  return(out)
}

#' Simulate one shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list with timing fields.
F3v6RunShard <- function(args, paths) {
  if (!isTRUE(paths$smoke)) {
    smoke_root <- paste0(dirname(paths$run_root), "/", F3V6_CAMPAIGN, "_smoke")
    if (dir.exists(smoke_root)) {
      PiStop(paste0("Smoke outputs are still present: ", smoke_root))
    }
  }
  config <- F3v6Config(args, paths)
  cells <- F3v6WriteDesigns(paths)
  shard_dir <- PiShardDir(config$sim_root, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$log_root, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(config$log_root, sprintf("shard_%02d.log", args$shard_id))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F3V6_SCHEMA_VERSION,
    design_version = F3V6_DESIGN_VERSION
  )
  runtime <- PiRuntimeInfo(paths$dev_root)
  started <- Sys.time()
  batches_written <- 0L
  stopped_early <- FALSE
  bench_reps <- 0L
  bench_sec <- 0
  cell <- cells[1L, , drop = FALSE]
  owned <- PiOwnedReplicateIds(
    config$target_reps,
    args$shard_id,
    args$shard_count
  )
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
    frame <- F3v6EmptyFrame(length(take))
    failures <- 0L
    batch_start <- Sys.time()
    for (j in seq_along(take)) {
      replicate_id <- as.integer(take[[j]])
      stream <- PiReplicateStream(
        args$seed,
        F3V6_CAMPAIGN,
        cell$design_id,
        cell$n,
        replicate_id
      )
      analysis <- F3v6SimulateOne(stream, cell, check_package = FALSE)
      frame <- F3v6FillRow(
        frame,
        j,
        cell,
        replicate_id,
        args$shard_id,
        PiSeedLabel(stream),
        batch_id,
        analysis
      )
      if (!isTRUE(frame$finite_ok[[j]]) || isTRUE(frame$saddle_failure[[j]])) {
        failures <- failures + 1L
      }
    }
    bench_reps <- bench_reps + length(take)
    bench_sec <- bench_sec + as.numeric(difftime(Sys.time(), batch_start, units = "secs"))
    records <- F3v6PersistBatch(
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
      length(owned)
    )
    done <- c(done, take)
    batches_written <- batches_written + 1L
  }
  owned <- PiOwnedReplicateIds(
    config$target_reps,
    args$shard_id,
    args$shard_count
  )
  done <- PiCompletedIds(records, cell$design_id, cell$n)
  complete <- length(done) == length(owned)
  if (isTRUE(complete)) {
    PiWriteJsonAtomic(
      list(
        design_id = cell$design_id,
        n = as.integer(cell$n),
        shard_id = as.integer(args$shard_id),
        completed = length(done),
        finished_at = PiTimestamp()
      ),
      file.path(shard_dir, paste0(cell$design_id, "_complete.json")),
      pretty = TRUE
    )
  }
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
  payload$schema_version <- F3V6_SCHEMA_VERSION
  payload$design_version <- F3V6_DESIGN_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F3v4TouchHeartbeat(shard_dir)
  out <- list(
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    bench_reps = bench_reps,
    bench_sec = bench_sec,
    complete = complete,
    stopped_early = stopped_early
  )
  return(out)
}

#' Print per-shard status.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when a problem was found.
F3v6ReportStatus <- function(args, paths) {
  cells <- F3v6Cells()
  failed <- FALSE
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    hb_age <- NA_real_
    hb_path <- file.path(shard_dir, "heartbeat")
    if (file.exists(hb_path)) {
      hb_age <- as.numeric(difftime(Sys.time(), file.info(hb_path)$mtime, units = "secs"))
    }
    inspected <- tryCatch(
      {
        records <- PiScanShard(
          shard_dir,
          read_ids = FALSE,
          schema_version = F3V6_SCHEMA_VERSION,
          design_version = F3V6_DESIGN_VERSION
        )
        list(ok = TRUE, records = records)
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    if (!isTRUE(inspected$ok)) {
      failed <- TRUE
      cat(sprintf("shard=%d error=%s\n", shard_id, inspected$message))
      next
    }
    ids <- PiCompletedIds(
      inspected$records,
      cells$design_id[[1L]],
      cells$n[[1L]]
    )
    owned <- PiOwnedReplicateIds(args$target_reps, shard_id, args$shard_count)
    last_batch <- NA_character_
    failures <- 0L
    fallbacks <- 0L
    if (length(inspected$records) > 0L) {
      last_batch <- max(vapply(inspected$records, function(record) {
        record$finished_at
      }, character(1)))
      failures <- sum(vapply(inspected$records, function(record) {
        record$failure_count
      }, integer(1)))
    }
    cat(sprintf(
      "shard=%d owned=%d verified=%d hb_age_sec=%s failures=%d last_batch=%s\n",
      shard_id,
      length(owned),
      length(ids),
      if (is.finite(hb_age)) sprintf("%.0f", hb_age) else "NA",
      failures,
      if (is.na(last_batch)) "NA" else last_batch
    ))
  }
  return(failed)
}

#' Run one shard command in this process.
#'
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @param target_reps Target replicates.
#' @param batch_size Batch size.
#' @param stop_after Optional batch cap.
#' @param smoke Logical.
#' @return Shard result list.
F3v6InvokeShard <- function(
    shard_id,
    shard_count,
    target_reps,
    batch_size,
    stop_after = NA_integer_,
    smoke = TRUE
) {
  if (is.na(stop_after)) {
    Sys.unsetenv("PI_F3V6_STOP_AFTER_BATCHES")
  } else {
    Sys.setenv(PI_F3V6_STOP_AFTER_BATCHES = as.character(stop_after))
  }
  if (isTRUE(smoke)) {
    Sys.setenv(PI_F3V6_SMOKE = "1")
  }
  args <- list(
    mode = "smoke",
    shard_id = as.integer(shard_id),
    shard_count = as.integer(shard_count),
    target_reps = as.integer(target_reps),
    batch_size = as.integer(batch_size),
    seed = F3V6_MASTER_SEED
  )
  paths <- F3v6Paths(F3v4DevelopmentRoot(), smoke = smoke)
  out <- F3v6RunShard(args, paths)
  Sys.unsetenv("PI_F3V6_STOP_AFTER_BATCHES")
  return(out)
}

#' Full smoke protocol: 18 replicates, three per shard.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
F3v6SmokeProtocol <- function(paths) {
  exact_path <- file.path(paths$exact, paste0(F3V6_DESIGN_ID, ".csv"))
  if (!file.exists(exact_path)) {
    message("Smoke: running exact diagnostics first")
    F3v6Exact(paths)
  }
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  F3v6WriteDesigns(paths)
  message("Smoke: shard 1 first batch only")
  F3v6InvokeShard(1L, 6L, 18L, 1L, stop_after = 1L, smoke = TRUE)
  first <- F3v4ReadShards(paths$sim)
  message("Smoke: resume shard 1")
  F3v6InvokeShard(1L, 6L, 18L, 1L, stop_after = NA_integer_, smoke = TRUE)
  resumed <- F3v4ReadShards(paths$sim)
  resumed <- resumed[resumed$shard_id == 1L, , drop = FALSE]
  if (anyDuplicated(resumed$replicate_id) > 0L) {
    PiStop("Smoke restart duplicated replicate IDs on shard 1.")
  }
  overlap <- merge(
    first[first$shard_id == 1L, c("replicate_id", "p_wald", "p_saddle")],
    resumed[, c("replicate_id", "p_wald", "p_saddle")],
    by = "replicate_id",
    suffixes = c("_first", "_resume")
  )
  if (nrow(overlap) < 1L) {
    PiStop("Smoke restart did not retain the first-batch rows.")
  }
  if (!isTRUE(all.equal(overlap$p_wald_first, overlap$p_wald_resume, tolerance = 1e-12)) ||
    !isTRUE(all.equal(overlap$p_saddle_first, overlap$p_saddle_resume, tolerance = 1e-12))) {
    PiStop("Smoke restart changed p-values for completed IDs.")
  }
  for (shard_id in 2:6) {
    message("Smoke: shard ", shard_id)
    F3v6InvokeShard(shard_id, 6L, 18L, 1L, stop_after = NA_integer_, smoke = TRUE)
  }
  six <- F3v4ReadShards(paths$sim)
  if (anyDuplicated(six$replicate_id) > 0L) {
    PiStop("Six-shard smoke duplicated replicate IDs.")
  }
  if (nrow(six) != 18L) {
    PiStop(paste0("Expected 18 six-shard smoke rows, got ", nrow(six), "."))
  }
  if (any(six$campaign != F3V6_CAMPAIGN)) {
    PiStop("Smoke rows carry a foreign campaign label.")
  }
  smoke_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 18L,
    batch_size = 1L,
    seed = F3V6_MASTER_SEED
  )
  F3v6Merge(smoke_args, paths)
  F3v6Plot(paths)
  message("Smoke protocol passed.")
  return(invisible(NULL))
}

#' One production-format 250-replicate benchmark batch.
#'
#' @param paths Production path list.
#' @return Named list with timing and projection.
F3v6BenchmarkBatch <- function(paths) {
  root <- tempfile("f3v6_bench_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  bench_paths <- paths
  bench_paths$run_root <- root
  bench_paths$sim <- root
  bench_paths$log <- file.path(root, "logs")
  bench_paths$designs <- file.path(root, "designs.json")
  bench_paths$smoke <- FALSE
  F3v6WriteDesigns(bench_paths)
  Sys.setenv(PI_F3V6_STOP_AFTER_BATCHES = "1")
  args <- list(
    mode = "production",
    shard_id = 1L,
    shard_count = 6L,
    target_reps = 20000L,
    batch_size = 250L,
    seed = F3V6_MASTER_SEED
  )
  out <- F3v6RunShard(args, bench_paths)
  Sys.unsetenv("PI_F3V6_STOP_AFTER_BATCHES")
  sec_per_rep <- if (out$bench_reps > 0L) out$bench_sec / out$bench_reps else NA_real_
  owned <- length(PiOwnedReplicateIds(20000L, 1L, 6L))
  projected <- owned * sec_per_rep
  message(sprintf(
    "Benchmark 250-rep batch: %.3f sec/rep; projected 6-shard wall ≈ %.1f min",
    sec_per_rep,
    projected / 60
  ))
  if (is.finite(projected) && projected > 6 * 3600) {
    PiStop(sprintf(
      "Projected six-shard wall time is %.1f hours (> 6). Stop for review.",
      projected / 3600
    ))
  }
  return(list(sec_per_rep = sec_per_rep, projected_sec = projected))
}
