# Regular-null simulations for Figure S3 and saddlepoint utilities.

F3V4_CAMPAIGN <- "figure3_saddlepoint_focused_v4"
F3V4_SCHEMA_VERSION <- "4.0.0"
F3V4_DESIGN_VERSION <- "2026-09-24-03"
F3V4_MASTER_SEED <- 2026092403L
F3V4_N <- 1000L
F3V4_ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10)
F3V4_PANEL_B_ALPHAS <- c(0.05, 0.01, 0.001)
F3V4_QN_TABLE <- c(
  f3_sp_strong_c020 = 0.40497,
  f3_sp_primary_c040 = 0.20524,
  f3_sp_weak_c080 = 0.10796
)
F3V4_METHOD_LEVELS <- c("Pratt--Wald", "Pratt--saddlepoint")
F3V4_METHOD_LABELS <- c("Pratt-Wald", "Pratt-saddlepoint")
F3V4_METHOD_COLORS <- c(
  "Pratt--Wald" = "#0072B2",
  "Pratt--saddlepoint" = "#D55E00"
)
F3V4_METHOD_SHAPES <- c("Pratt--Wald" = 16, "Pratt--saddlepoint" = 17)
F3V4_METHOD_LINES <- c(
  "Pratt--Wald" = "solid",
  "Pratt--saddlepoint" = "longdash"
)

#' Development root when the driver is sourced or run with Rscript.
#'
#' @return Absolute path.
F3v4DevelopmentRoot <- function() {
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
  maybe <- file.path(cwd, "Development")
  if (dir.exists(maybe)) {
    return(normalizePath(maybe, mustWork = TRUE))
  }
  PiStop("Cannot locate Development/.")
}

#' Load the local PrattIndex package and cache internal helpers.
#'
#' @param dev_root Development directory.
#' @return Invisible NULL.
F3v4LoadPackage <- function(dev_root) {
  if (!exists("MsLoadPrattIndex", mode = "function")) {
    source(file.path(dev_root, "scripts", "manuscript", "lib", "paths.R"))
  }
  MsLoadPrattIndex()
  return(invisible(NULL))
}

#' Package internal used by the H-row joint saddlepoint.
#'
#' @param name Internal name without the namespace.
#' @return Function.
F3v4PkgFun <- function(name) {
  fun <- getFromNamespace(name, ns = "PrattIndex")
  return(fun)
}

#' Campaign paths. Smoke writes only under the isolated smoke tree.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list of paths.
F3v4Paths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    F3V4_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    F3V4_CAMPAIGN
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
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Require campaign packages.
#'
#' @return Invisible NULL.
F3v4AssertPackages <- function() {
  required <- c(
    "arrow",
    "jsonlite",
    "digest",
    "ggplot2",
    "CompQuadForm"
  )
  present <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
  missing <- required[!present]
  if (length(missing) > 0L) {
    PiStop(paste0("Missing required packages: ", paste(missing, collapse = ", ")))
  }
  return(invisible(NULL))
}

#' Driver usage with literal commands.
#'
#' @return Character string.
F3v4Usage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source \\",
    "  --mode validate|exact|smoke|production|status|merge \\",
    "  [--shard-id 1..6] [--shard-count 6] [--target-reps 100000] \\",
    "  [--batch-size 5000] [--seed 2026092403]",
    "",
    "Examples (from Development/):",
    "Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source --mode validate --seed 2026092403",
    "Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source --mode exact --seed 2026092403",
    "Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source --mode smoke --seed 2026092403",
    "Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source \\",
    "  --mode production --shard-id 1 --shard-count 6 \\",
    "  --target-reps 100000 --batch-size 5000 --seed 2026092403",
    "Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source --mode status --shard-count 6 --target-reps 100000",
    "Rscript scripts/manuscript/pratt_interaction/figure4.R --stage source --mode merge --seed 2026092403"
  )
  return(text)
}

#' Parse the regular-null simulation arguments.
#'
#' @param argv Character vector.
#' @return Named list.
F3v4ParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 100000L,
    batch_size = 5000L,
    seed = F3V4_MASTER_SEED
  )
  integer_names <- c(
    "shard_id",
    "shard_count",
    "target_reps",
    "batch_size",
    "seed"
  )
  if (length(argv) < 1L) {
    PiStop(F3v4Usage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", F3v4Usage()))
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
  if (spec$target_reps < 1L) {
    PiStop("--target-reps must be at least 1.")
  }
  if (spec$batch_size < 1L) {
    PiStop("--batch-size must be at least 1.")
  }
  if (!identical(as.integer(spec$seed), F3V4_MASTER_SEED)) {
    PiStop("--seed must be 2026092403.")
  }
  needs_shard <- spec$mode %in% c("production") ||
    (identical(spec$mode, "smoke") && !is.na(spec$shard_id))
  if (identical(spec$mode, "production") && is.na(spec$shard_id)) {
    PiStop("--shard-id is required for production.")
  }
  if (!is.na(spec$shard_id)) {
    if (spec$shard_id < 1L || spec$shard_id > spec$shard_count) {
      PiStop("--shard-id must be between 1 and --shard-count.")
    }
  }
  spec$needs_shard <- isTRUE(needs_shard)
  return(spec)
}

#' Whether this invocation writes to the smoke tree.
#'
#' @param args Parsed arguments.
#' @return Logical.
F3v4IsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_F3V4_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Closed-form population Xi for the fixed-contrast Study 3 design.
#'
#' @param beta_a Main effect of A.
#' @param beta_b Main effect of B.
#' @return 3 by 3 matrix ordered (beta, gamma, s).
F3v4XiClosedForm <- function(beta_a, beta_b) {
  c0 <- beta_a + beta_b
  s_y2 <- 1 + beta_a^2 + beta_b^2
  b_val <- 3 + 2.5 * (beta_a - beta_b)^2 + 3.5 * c0^2
  xi <- rbind(
    c(1, 1, 0),
    c(1, b_val, 2 * c0 * s_y2),
    c(0, 2 * c0 * s_y2, 2 * s_y2^2)
  )
  dimnames(xi) <- list(c("beta", "gamma", "s"), c("beta", "gamma", "s"))
  return(xi)
}

#' Population spectrum and q_N from the package joint-reference helper.
#'
#' @param c0 Null covariance.
#' @param beta_a Main effect of A.
#' @param beta_b Main effect of B.
#' @param n Sample size.
#' @return Named list.
F3v4PopulationSpec <- function(c0, beta_a, beta_b, n) {
  s_y2 <- 1 + beta_a^2 + beta_b^2
  xi <- F3v4XiClosedForm(beta_a, beta_b)
  spectrum <- F3v4PkgFun(".PrattJointSpectrum")(
    c_0 = c0,
    var_y = s_y2,
    xi = xi,
    n = n,
    include_ds = TRUE
  )
  q_n <- sqrt(2 * sum(spectrum$alpha^2)) / sqrt(sum(spectrum$nu_sq))
  out <- list(
    c0 = c0,
    beta_a = beta_a,
    beta_b = beta_b,
    s_y2 = s_y2,
    xi = xi,
    n = as.integer(n),
    alpha = spectrum$alpha,
    nu = spectrum$nu,
    nu_sq = spectrum$nu_sq,
    mean = spectrum$mean,
    var = spectrum$var,
    q_n = q_n
  )
  return(out)
}

#' The three regular-null settings used in Figure S3.
#'
#' @return Data frame.
F3v4Cells <- function() {
  raw <- data.frame(
    design_id = c(
      "f3_sp_primary_c040",
      "f3_sp_strong_c020",
      "f3_sp_weak_c080"
    ),
    role = c("primary", "strong", "weak"),
    c0 = c(0.40, 0.20, 0.80),
    stringsAsFactors = FALSE
  )
  raw$beta_a <- 0.5 + raw$c0 / 2
  raw$beta_b <- -0.5 + raw$c0 / 2
  raw$beta_ab <- 0
  raw$n <- F3V4_N
  return(raw)
}

#' Compute source checksums for the regular-null simulations.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
F3v4SourceChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure4.R"),
    file.path(lib_dir, "figure3v4_run.R"),
    file.path(lib_dir, "figure3v4_output.R")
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

#' Write designs.json from the population spectrum.
#'
#' @param paths Path list.
#' @return Cell data frame with spectrum columns.
F3v4WriteDesigns <- function(paths) {
  cells <- F3v4Cells()
  specs <- lapply(seq_len(nrow(cells)), function(i) {
    spec <- F3v4PopulationSpec(
      cells$c0[[i]],
      cells$beta_a[[i]],
      cells$beta_b[[i]],
      cells$n[[i]]
    )
    return(spec)
  })
  cells$s_y2 <- vapply(specs, function(spec) spec$s_y2, numeric(1))
  cells$q_n <- vapply(specs, function(spec) spec$q_n, numeric(1))
  cells$mean_tn <- vapply(specs, function(spec) spec$mean, numeric(1))
  cells$var_tn <- vapply(specs, function(spec) spec$var, numeric(1))
  payload <- list(
    campaign = F3V4_CAMPAIGN,
    schema_version = F3V4_SCHEMA_VERSION,
    design_version = F3V4_DESIGN_VERSION,
    master_seed = F3V4_MASTER_SEED,
    n = F3V4_N,
    alphas = F3V4_ALPHAS,
    cells = lapply(seq_len(nrow(cells)), function(i) {
      spec <- specs[[i]]
      item <- list(
        design_id = cells$design_id[[i]],
        role = cells$role[[i]],
        c0 = cells$c0[[i]],
        beta_a = cells$beta_a[[i]],
        beta_b = cells$beta_b[[i]],
        beta_ab = 0,
        n = F3V4_N,
        s_y2 = spec$s_y2,
        q_n = spec$q_n,
        mean_tn = spec$mean,
        var_tn = spec$var,
        alpha = spec$alpha,
        nu = spec$nu,
        nu_sq = spec$nu_sq,
        xi = spec$xi
      )
      return(item)
    })
  )
  dir.create(dirname(paths$designs), recursive = TRUE, showWarnings = FALSE)
  PiWriteJsonAtomic(payload, paths$designs, pretty = TRUE)
  return(cells)
}

#' H-row Pratt-Wald and Pratt-saddlepoint analysis from the package.
#'
#' @param a Predictor A.
#' @param b Predictor B.
#' @param y Outcome.
#' @return Named list.
F3v4AnalyzeSample <- function(a, b, y) {
  failed <- list(
    kappa_ab = NA_real_,
    beta_ab_hat = NA_real_,
    gamma_ab_hat = NA_real_,
    s_y2_hat = NA_real_,
    se_if = NA_real_,
    z_wald = NA_real_,
    p_wald = NA_real_,
    c0_hat = NA_real_,
    q_n_hat = NA_real_,
    p_saddle = NA_real_,
    log10_p_saddle = NA_real_,
    saddle_method = "failure",
    saddle_failure = TRUE,
    finite_ok = FALSE
  )
  analysis <- tryCatch(
    {
      results <- PrattIndex(y = y, g = a, e = b)
      psi <- F3v4PkgFun("PrattInfluenceCpp")(y = y, g = a, e = b)
      n <- as.numeric(results$n)
      se_if <- sqrt(colSums(psi^2) / (n^2))[[3L]]
      kappa_ab <- as.numeric(results$kappa)[[3L]]
      beta_ab_hat <- as.numeric(results$beta)[[3L]]
      gamma_ab_hat <- as.numeric(results$cov_xx %*% results$beta)[[3L]]
      s_y2_hat <- as.numeric(results$var_y)
      z_wald <- kappa_ab / se_if
      p_wald <- 2 * stats::pnorm(-abs(z_wald))
      saddle <- F3v4PkgFun(".PrattSaddleH")(
        y = y,
        g = a,
        e = b,
        results = results,
        kappa_h = kappa_ab
      )
      q_n_hat <- sqrt(2 * sum(saddle$alpha^2)) / sqrt(sum(saddle$nu_sq))
      saddle_ok <- is.finite(saddle$pval) &&
        !identical(saddle$method_used, "saddle root failed")
      out <- list(
        kappa_ab = kappa_ab,
        beta_ab_hat = beta_ab_hat,
        gamma_ab_hat = gamma_ab_hat,
        s_y2_hat = s_y2_hat,
        se_if = se_if,
        z_wald = z_wald,
        p_wald = p_wald,
        c0_hat = saddle$c_0,
        q_n_hat = q_n_hat,
        p_saddle = saddle$pval,
        log10_p_saddle = saddle$log10pval,
        saddle_method = saddle$method_used,
        saddle_failure = !isTRUE(saddle_ok),
        finite_ok = is.finite(kappa_ab) &&
          is.finite(se_if) &&
          se_if > 0 &&
          is.finite(p_wald) &&
          isTRUE(saddle_ok)
      )
      return(out)
    },
    error = function(err) {
      return(failed)
    }
  )
  return(analysis)
}

#' Draw one sample and analyse it on a prepared substream.
#'
#' @param stream Integer .Random.seed vector.
#' @param cell One-row cell data frame.
#' @return Named list from F3v4AnalyzeSample.
F3v4SimulateOne <- function(stream, cell) {
  captured <- PiCaptureRng()
  on.exit(
    PiRestoreRng(captured$kind, captured$seed),
    add = TRUE
  )
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  n <- as.integer(cell$n)
  a <- stats::rnorm(n, mean = 1, sd = 1)
  b <- stats::rnorm(n, mean = 1, sd = 1)
  epsilon <- stats::rnorm(n, mean = 0, sd = 1)
  y <- cell$beta_a * a + cell$beta_b * b + epsilon
  out <- F3v4AnalyzeSample(a, b, y)
  return(out)
}

#' Per-replicate columns.
#'
#' @return Character vector.
F3v4ResultColumns <- function() {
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
    "beta_ab_hat",
    "gamma_ab_hat",
    "s_y2_hat",
    "se_if",
    "z_wald",
    "p_wald",
    "c0_hat",
    "q_n_hat",
    "p_saddle",
    "log10_p_saddle",
    "saddle_method",
    "saddle_failure",
    "finite_ok"
  )
  return(columns)
}

#' Empty replicate frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
F3v4EmptyFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(F3V4_CAMPAIGN, n_rows),
    schema_version = rep(F3V4_SCHEMA_VERSION, n_rows),
    design_version = rep(F3V4_DESIGN_VERSION, n_rows),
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
    beta_ab_hat = rep(NA_real_, n_rows),
    gamma_ab_hat = rep(NA_real_, n_rows),
    s_y2_hat = rep(NA_real_, n_rows),
    se_if = rep(NA_real_, n_rows),
    z_wald = rep(NA_real_, n_rows),
    p_wald = rep(NA_real_, n_rows),
    c0_hat = rep(NA_real_, n_rows),
    q_n_hat = rep(NA_real_, n_rows),
    p_saddle = rep(NA_real_, n_rows),
    log10_p_saddle = rep(NA_real_, n_rows),
    saddle_method = rep(NA_character_, n_rows),
    saddle_failure = rep(NA, n_rows),
    finite_ok = rep(NA, n_rows),
    stringsAsFactors = FALSE
  )
  return(frame)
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
#' @param analysis Output of F3v4AnalyzeSample.
#' @return Updated data frame.
F3v4FillRow <- function(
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

#' Touch the shard heartbeat file.
#'
#' @param shard_dir Shard directory.
#' @return Invisible NULL.
F3v4TouchHeartbeat <- function(shard_dir) {
  path <- file.path(shard_dir, "heartbeat")
  writeLines(PiTimestamp(), path)
  return(invisible(NULL))
}

#' Chi-square(1) Lugannani--Rice sign regression.
#'
#' @return Upper-tail probability at 3.84.
F3v4ChiSquareLrUpper <- function() {
  tail <- F3v4PkgFun(".PrattSaddleTail")(
    x = 3.84,
    alpha = 1,
    nu_sq = 0
  )
  return(tail$p_upper)
}

#' Davies tail of T_N after completing the square.
#'
#' @param x Threshold.
#' @param spec Population spectrum.
#' @param upper Logical upper tail.
#' @param acc Absolute accuracy.
#' @return List with prob, ifault, and acc.
F3v4DaviesTail <- function(x, spec, upper, acc = 1e-8) {
  cs <- MsCompleteSquare(spec$alpha, spec$nu)
  q_val <- x - cs$shift
  res <- suppressWarnings(
    CompQuadForm::davies(
      q = q_val,
      lambda = cs$lambda,
      h = rep(1, length(cs$lambda)),
      delta = cs$delta,
      sigma = cs$sigma,
      acc = acc,
      lim = 100000L
    )
  )
  p_upper <- as.numeric(res$Qq)
  if (isTRUE(upper)) {
    prob <- p_upper
  } else {
    prob <- 1 - p_upper
  }
  out <- list(
    prob = prob,
    ifault = as.integer(res$ifault),
    acc = acc
  )
  return(out)
}

#' Davies rejection probability on a two-sided interval, with one retry.
#'
#' @param lo Lower boundary.
#' @param hi Upper boundary.
#' @param spec Population spectrum.
#' @return List with prob, ifault, acc, and valid.
F3v4DaviesRejection <- function(lo, hi, spec) {
  Evaluate <- function(acc) {
    lower <- F3v4DaviesTail(lo, spec, upper = FALSE, acc = acc)
    upper <- F3v4DaviesTail(hi, spec, upper = TRUE, acc = acc)
    prob <- lower$prob + upper$prob
    ifault <- max(lower$ifault, upper$ifault)
    ok <- is.finite(prob) && prob >= 0 && prob <= 1
    warned <- ifault != 0L
    out <- list(
      prob = prob,
      ifault = ifault,
      acc = acc,
      valid = isTRUE(ok),
      warned = isTRUE(warned)
    )
    return(out)
  }
  first <- Evaluate(1e-8)
  if (isTRUE(first$valid) && !isTRUE(first$warned)) {
    return(first)
  }
  second <- Evaluate(1e-6)
  return(second)
}

#' Lugannani--Rice two-sided p-value under the population spectrum.
#'
#' @param x Threshold.
#' @param spec Population spectrum.
#' @return Two-sided p-value.
F3v4LrPvalue <- function(x, spec) {
  tail <- F3v4PkgFun(".PrattSaddleTail")(
    x = x,
    alpha = spec$alpha,
    nu_sq = spec$nu_sq
  )
  return(tail$pval)
}

#' Two-sided boundaries for a reference p-value of alpha.
#'
#' @param spec Population spectrum.
#' @param alpha Nominal level.
#' @param method Either "matched_normal" or "lugannani_rice".
#' @return List with lo and hi.
F3v4Boundaries <- function(spec, alpha, method) {
  sd_t <- sqrt(spec$var)
  if (identical(method, "matched_normal")) {
    z <- stats::qnorm(1 - alpha / 2)
    out <- list(lo = spec$mean - z * sd_t, hi = spec$mean + z * sd_t)
    return(out)
  }
  Target <- function(x) {
    return(F3v4LrPvalue(x, spec) - alpha)
  }
  Search <- function(start, direction) {
    x0 <- spec$mean + direction * 1e-4 * sd_t
    x1 <- spec$mean + direction * 8 * sd_t
    for (k in seq_len(12L)) {
      f0 <- Target(x0)
      f1 <- Target(x1)
      if (is.finite(f0) && is.finite(f1) && f0 * f1 <= 0) {
        root <- stats::uniroot(
          f = Target,
          interval = sort(c(x0, x1)),
          tol = 1e-10
        )
        return(root$root)
      }
      x1 <- spec$mean + direction * (8 * 2^k) * sd_t
    }
    PiStop(paste0("Could not bracket a Lugannani-Rice boundary at alpha=", alpha))
  }
  out <- list(
    lo = Search(spec$mean, -1),
    hi = Search(spec$mean, 1)
  )
  return(out)
}

#' Exact diagnostic rows for one cell.
#'
#' @param cell One-row cell data frame.
#' @return Data frame.
F3v4ExactCell <- function(cell) {
  spec <- F3v4PopulationSpec(
    cell$c0,
    cell$beta_a,
    cell$beta_b,
    cell$n
  )
  methods <- c("matched_normal", "lugannani_rice")
  rows <- list()
  for (alpha in F3V4_ALPHAS) {
    for (method in methods) {
      bounds <- F3v4Boundaries(spec, alpha, method)
      dav <- F3v4DaviesRejection(bounds$lo, bounds$hi, spec)
      rows[[length(rows) + 1L]] <- data.frame(
        design_id = cell$design_id,
        role = cell$role,
        c0 = cell$c0,
        q_n = spec$q_n,
        n = as.integer(cell$n),
        alpha = alpha,
        method = method,
        bound_lower = bounds$lo,
        bound_upper = bounds$hi,
        davies_prob = dav$prob,
        davies_ifault = dav$ifault,
        davies_acc = dav$acc,
        davies_valid = dav$valid,
        stringsAsFactors = FALSE
      )
    }
  }
  frame <- do.call(rbind, rows)
  rownames(frame) <- NULL
  return(frame)
}

#' File SHA-256.
#'
#' @param path File path.
#' @return Hex digest.
F3v4FileSha <- function(path) {
  hash <- digest::digest(path, algo = "sha256", file = TRUE)
  return(hash)
}

#' Run the three-cell Davies diagnostic, writing each cell immediately.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F3v4Exact <- function(paths) {
  cells <- F3v4WriteDesigns(paths)
  dir.create(paths$exact, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(paths$exact, "manifest.json")
  manifest <- list(
    campaign = F3V4_CAMPAIGN,
    schema_version = F3V4_SCHEMA_VERSION,
    design_version = F3V4_DESIGN_VERSION,
    cells = list()
  )
  if (file.exists(manifest_path)) {
    manifest <- PiReadJson(manifest_path)
  }
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    csv_path <- file.path(paths$exact, paste0(cell$design_id, ".csv"))
    if (file.exists(csv_path)) {
      hash <- F3v4FileSha(csv_path)
      recorded <- NA_character_
      if (!is.null(manifest$cells[[cell$design_id]])) {
        recorded <- as.character(manifest$cells[[cell$design_id]]$sha256)
      }
      if (identical(tolower(hash), tolower(recorded))) {
        message("Exact cell already complete: ", cell$design_id)
        next
      }
    }
    message("Exact cell ", cell$design_id)
    frame <- F3v4ExactCell(cell)
    bad <- !isTRUE(all(frame$davies_valid))
    tmp <- paste0(csv_path, ".tmp")
    utils::write.csv(frame, tmp, row.names = FALSE)
    if (!file.rename(tmp, csv_path)) {
      PiStop(paste0("Could not write ", csv_path))
    }
    manifest$cells[[cell$design_id]] <- list(
      design_id = cell$design_id,
      path = basename(csv_path),
      sha256 = F3v4FileSha(csv_path),
      rows = nrow(frame),
      finished_at = PiTimestamp(),
      valid = !isTRUE(bad)
    )
    PiWriteJsonAtomic(manifest, manifest_path, pretty = TRUE)
    if (isTRUE(bad)) {
      PiStop(paste0(
        "Davies diagnostic failed for ",
        cell$design_id,
        ". The cell was written; stopping for review."
      ))
    }
  }
  return(invisible(NULL))
}

#' Record one validation check.
#'
#' @param checks Accumulator list.
#' @param id Check id.
#' @param passed Logical.
#' @param detail Character detail.
#' @return Updated list.
F3v4AddCheck <- function(checks, id, passed, detail) {
  checks[[length(checks) + 1L]] <- list(
    id = id,
    passed = isTRUE(passed),
    detail = detail
  )
  label <- if (isTRUE(passed)) "[PASS]" else "[FAIL]"
  message(label, " ", id, ": ", detail)
  return(checks)
}

#' Validation checks required before production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
F3v4Validate <- function(args, paths, lib_dir) {
  checks <- list()
  cells <- F3v4WriteDesigns(paths)
  checks <- F3v4AddCheck(
    checks,
    "V1",
    nrow(cells) == 3L &&
      setequal(
        cells$design_id,
        c("f3_sp_strong_c020", "f3_sp_primary_c040", "f3_sp_weak_c080")
      ),
    "registry has exactly the three prespecified cells"
  )
  checks <- F3v4AddCheck(
    checks,
    "V2",
    min(F3V4_ALPHAS) >= 0.001 && !any(F3V4_ALPHAS < 0.001),
    "no configured significance level is below 0.001"
  )
  c0_ok <- TRUE
  qn_ok <- TRUE
  spec_ok <- TRUE
  details <- character()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    spec <- F3v4PopulationSpec(cell$c0, cell$beta_a, cell$beta_b, cell$n)
    c0_ok <- c0_ok && abs(cell$beta_a + cell$beta_b - cell$c0) < 1e-12
    table_qn <- unname(F3V4_QN_TABLE[[cell$design_id]])
    qn_ok <- qn_ok && abs(spec$q_n - table_qn) < 1e-4
    alpha <- spec$alpha
    n_zero <- sum(abs(alpha) <= 1e-10 * max(abs(alpha)))
    n_pos <- sum(alpha > 1e-10 * max(abs(alpha)))
    n_neg <- sum(alpha < -1e-10 * max(abs(alpha)))
    spec_ok <- spec_ok && n_zero == 1L && n_pos == 1L && n_neg == 1L
    details <- c(
      details,
      sprintf("%s q_N=%.6f", cell$design_id, spec$q_n)
    )
  }
  checks <- F3v4AddCheck(
    checks,
    "V3",
    c0_ok,
    "c0 equals beta_A + beta_B in every cell"
  )
  checks <- F3v4AddCheck(
    checks,
    "V4",
    qn_ok,
    paste("population q_N matches the design table within 1e-4;", paste(details, collapse = "; "))
  )
  checks <- F3v4AddCheck(
    checks,
    "V5",
    spec_ok,
    "joint spectrum has one zero, one positive, and one negative eigenvalue"
  )
  lr_upper <- F3v4ChiSquareLrUpper()
  checks <- F3v4AddCheck(
    checks,
    "V6",
    is.finite(lr_upper) && abs(lr_upper - 0.05) < 0.01,
    sprintf("chi^2_1 Lugannani-Rice upper tail at 3.84 is %.5f", lr_upper)
  )
  agree <- TRUE
  seeds <- 101L:110L
  design_cycle <- cells$design_id
  for (k in seq_along(seeds)) {
    cell <- cells[cells$design_id == design_cycle[[1L + ((k - 1L) %% 3L)]], , drop = FALSE]
    set.seed(seeds[[k]])
    n <- as.integer(cell$n)
    a <- stats::rnorm(n, mean = 1, sd = 1)
    b <- stats::rnorm(n, mean = 1, sd = 1)
    y <- cell$beta_a * a + cell$beta_b * b + stats::rnorm(n)
    ours <- F3v4AnalyzeSample(a, b, y)
    pkg <- PrattTest(y, a, b, method = "Both")
    h_row <- pkg[pkg$term == "H", , drop = FALSE]
    ok <- isTRUE(all.equal(ours$kappa_ab, h_row$kappa[[1L]], tolerance = 1e-12)) &&
      isTRUE(all.equal(ours$se_if, h_row$se[[1L]], tolerance = 1e-12)) &&
      isTRUE(all.equal(ours$p_wald, h_row$pval[[1L]], tolerance = 1e-12)) &&
      isTRUE(all.equal(ours$p_saddle, h_row$pval_saddle[[1L]], tolerance = 1e-12))
    agree <- agree && isTRUE(ok) && isTRUE(ours$finite_ok)
  }
  checks <- F3v4AddCheck(
    checks,
    "V7",
    agree,
    "F3v4AnalyzeSample matches PrattTest H-row on 10 seeded datasets"
  )
  all_pass <- all(vapply(checks, function(item) item$passed, logical(1)))
  dir.create(dirname(paths$validation), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    campaign = F3V4_CAMPAIGN,
    schema_version = F3V4_SCHEMA_VERSION,
    design_version = F3V4_DESIGN_VERSION,
    created_at = PiTimestamp(),
    all_pass = all_pass,
    source_checksums = F3v4SourceChecksums(lib_dir),
    checks = checks
  )
  PiWriteJsonAtomic(payload, paths$validation, pretty = TRUE)
  if (!isTRUE(all_pass)) {
    PiStop("Validation failed. See validation.json.")
  }
  message("All validation checks passed.")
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
F3v4PersistBatch <- function(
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
  required <- F3v4ResultColumns()
  if (!identical(names(frame), required)) {
    PiStop("Batch frame columns do not match the required schema.")
  }
  if (nrow(frame) < 1L) {
    PiStop("Refusing to write an empty batch.")
  }
  manifest <- list(
    campaign = F3V4_CAMPAIGN,
    schema_version = F3V4_SCHEMA_VERSION,
    design_version = F3V4_DESIGN_VERSION,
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
    "shard=%02d cell=%s completed=%d/%d failures=%d elapsed_sec=%.1f eta_sec=%s",
    args$shard_id,
    cell$design_id,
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
    F3v4Cells(),
    records,
    FALSE
  )
  payload$schema_version <- F3V4_SCHEMA_VERSION
  payload$design_version <- F3V4_DESIGN_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F3v4TouchHeartbeat(shard_dir)
  return(records)
}

#' Run configuration for smoke or production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
F3v4Config <- function(args, paths) {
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
  out <- list(
    smoke = smoke,
    run_label = if (smoke) "smoke" else "production",
    target_reps = target,
    batch_size = batch,
    sim_root = paths$sim,
    log_root = paths$log,
    stop_after_batches = {
      raw <- Sys.getenv("PI_F3V4_STOP_AFTER_BATCHES", unset = "")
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
#' @return Invisible list with elapsed seconds and primary-cell replicates.
F3v4RunShard <- function(args, paths) {
  if (!isTRUE(paths$smoke)) {
    if (dir.exists(paste0(dirname(paths$run_root), "/", F3V4_CAMPAIGN, "_smoke")) ||
      dir.exists(paste0(paths$run_root, "_smoke"))) {
      smoke_root <- paste0(
        file.path(
          dirname(paths$run_root),
          paste0(F3V4_CAMPAIGN, "_smoke")
        )
      )
      if (dir.exists(smoke_root)) {
        PiStop(paste0("Smoke outputs are still present: ", smoke_root))
      }
    }
  }
  config <- F3v4Config(args, paths)
  cells <- F3v4WriteDesigns(paths)
  shard_dir <- PiShardDir(config$sim_root, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$log_root, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(config$log_root, sprintf("shard_%02d.log", args$shard_id))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F3V4_SCHEMA_VERSION,
    design_version = F3V4_DESIGN_VERSION
  )
  runtime <- PiRuntimeInfo(paths$dev_root)
  started <- Sys.time()
  batches_written <- 0L
  stopped_early <- FALSE
  primary_reps <- 0L
  primary_sec <- 0
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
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
      frame <- F3v4EmptyFrame(length(take))
      failures <- 0L
      cell_start <- Sys.time()
      for (j in seq_along(take)) {
        replicate_id <- as.integer(take[[j]])
        stream <- PiReplicateStream(
          args$seed,
          F3V4_CAMPAIGN,
          cell$design_id,
          cell$n,
          replicate_id
        )
        analysis <- F3v4SimulateOne(stream, cell)
        frame <- F3v4FillRow(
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
      if (identical(cell$design_id, "f3_sp_primary_c040")) {
        primary_reps <- primary_reps + length(take)
        primary_sec <- primary_sec + as.numeric(difftime(Sys.time(), cell_start, units = "secs"))
      }
      records <- F3v4PersistBatch(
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
        length(PiCompletedIds(records, cell$design_id, cell$n)) + nrow(frame),
        length(owned)
      )
      batches_written <- batches_written + 1L
    }
    if (stopped_early) {
      break
    }
  }
  complete <- TRUE
  for (i in seq_len(nrow(cells))) {
    owned <- PiOwnedReplicateIds(
      config$target_reps,
      args$shard_id,
      args$shard_count
    )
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
    complete
  )
  payload$schema_version <- F3V4_SCHEMA_VERSION
  payload$design_version <- F3V4_DESIGN_VERSION
  PiWriteCheckpoint(shard_dir, payload)
  F3v4TouchHeartbeat(shard_dir)
  out <- list(
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    primary_reps = primary_reps,
    primary_sec = primary_sec,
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
F3v4ReportStatus <- function(args, paths) {
  cells <- F3v4Cells()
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
          schema_version = F3V4_SCHEMA_VERSION,
          design_version = F3V4_DESIGN_VERSION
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
    pieces <- vapply(seq_len(nrow(cells)), function(i) {
      ids <- PiCompletedIds(
        inspected$records,
        cells$design_id[[i]],
        cells$n[[i]]
      )
      owned <- PiOwnedReplicateIds(args$target_reps, shard_id, args$shard_count)
      sprintf("%s=%d/%d", cells$design_id[[i]], length(ids), length(owned))
    }, character(1))
    last_batch <- NA_character_
    failures <- 0L
    if (length(inspected$records) > 0L) {
      last_batch <- max(vapply(inspected$records, function(record) {
        record$finished_at
      }, character(1)))
      failures <- sum(vapply(inspected$records, function(record) {
        record$failure_count
      }, integer(1)))
    }
    cat(sprintf(
      "shard=%d hb_age_sec=%s failures=%d last_batch=%s %s\n",
      shard_id,
      if (is.finite(hb_age)) sprintf("%.0f", hb_age) else "NA",
      failures,
      if (is.na(last_batch)) "NA" else last_batch,
      paste(pieces, collapse = " ")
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
F3v4InvokeShard <- function(
    shard_id,
    shard_count,
    target_reps,
    batch_size,
    stop_after = NA_integer_,
    smoke = TRUE
) {
  if (is.na(stop_after)) {
    Sys.unsetenv("PI_F3V4_STOP_AFTER_BATCHES")
  } else {
    Sys.setenv(PI_F3V4_STOP_AFTER_BATCHES = as.character(stop_after))
  }
  if (isTRUE(smoke)) {
    Sys.setenv(PI_F3V4_SMOKE = "1")
  }
  args <- list(
    mode = "smoke",
    shard_id = as.integer(shard_id),
    shard_count = as.integer(shard_count),
    target_reps = as.integer(target_reps),
    batch_size = as.integer(batch_size),
    seed = F3V4_MASTER_SEED
  )
  paths <- F3v4Paths(F3v4DevelopmentRoot(), smoke = smoke)
  out <- F3v4RunShard(args, paths)
  Sys.unsetenv("PI_F3V4_STOP_AFTER_BATCHES")
  return(out)
}

#' Read all smoke or production replicate rows.
#'
#' @param sim_root Simulation root with shard_* directories.
#' @return Data frame.
F3v4ReadShards <- function(sim_root) {
  dirs <- list.files(sim_root, pattern = "^shard_[0-9]+$", full.names = TRUE)
  frames <- lapply(dirs, function(shard_dir) {
    files <- PiListBatchFiles(shard_dir)
    if (length(files) < 1L) {
      return(NULL)
    }
    pieces <- lapply(files, function(path) {
      arrow::read_parquet(path)
    })
    return(do.call(rbind, pieces))
  })
  frames <- Filter(Negate(is.null), frames)
  if (length(frames) < 1L) {
    PiStop(paste0("No replicate rows under ", sim_root))
  }
  frame <- do.call(rbind, frames)
  rownames(frame) <- NULL
  return(frame)
}

#' Full smoke protocol: restart, 1-vs-6 identity, merge, plot, timing.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
F3v4SmokeProtocol <- function(paths) {
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  F3v4WriteDesigns(paths)
  message("Smoke: shard 1 first batch only")
  F3v4InvokeShard(1L, 6L, 12L, 2L, stop_after = 1L, smoke = TRUE)
  first <- F3v4ReadShards(paths$sim)
  first_ids <- first$replicate_id
  message("Smoke: resume shard 1")
  F3v4InvokeShard(1L, 6L, 12L, 2L, stop_after = NA_integer_, smoke = TRUE)
  resumed <- F3v4ReadShards(paths$sim)
  resumed <- resumed[resumed$shard_id == 1L, , drop = FALSE]
  if (anyDuplicated(resumed[, c("design_id", "replicate_id")]) > 0L) {
    PiStop("Smoke restart duplicated replicate IDs on shard 1.")
  }
  overlap <- merge(
    first[first$shard_id == 1L, c("design_id", "replicate_id", "seed", "kappa_ab")],
    resumed[, c("design_id", "replicate_id", "seed", "kappa_ab")],
    by = c("design_id", "replicate_id"),
    suffixes = c("_a", "_b")
  )
  if (nrow(overlap) < 1L) {
    PiStop("Smoke restart did not retain the first-batch rows.")
  }
  if (!isTRUE(all(overlap$seed_a == overlap$seed_b)) ||
    !isTRUE(all.equal(overlap$kappa_ab_a, overlap$kappa_ab_b))) {
    PiStop("Smoke restart changed stored rows.")
  }
  message("Smoke: shards 2-6")
  timings <- list()
  timings[[1L]] <- list(primary_reps = NA_integer_, primary_sec = NA_real_)
  for (shard_id in 2:6) {
    timings[[shard_id]] <- F3v4InvokeShard(
      shard_id,
      6L,
      12L,
      2L,
      stop_after = NA_integer_,
      smoke = TRUE
    )
  }
  six <- F3v4ReadShards(paths$sim)
  if (anyDuplicated(six[, c("design_id", "replicate_id")]) > 0L) {
    PiStop("Six-shard smoke has duplicate (design, replicate) rows.")
  }
  oneshard_root <- paste0(paths$run_root, "_oneshard")
  if (dir.exists(oneshard_root)) {
    unlink(oneshard_root, recursive = TRUE)
  }
  message("Smoke: one-shard identity run")
  Sys.setenv(PI_F3V4_SMOKE = "1")
  one_paths <- paths
  one_paths$run_root <- oneshard_root
  one_paths$sim <- oneshard_root
  one_paths$log <- paste0(paths$log, "_oneshard")
  one_paths$designs <- file.path(oneshard_root, "designs.json")
  dir.create(oneshard_root, recursive = TRUE, showWarnings = FALSE)
  F3v4WriteDesigns(one_paths)
  one_args <- list(
    mode = "smoke",
    shard_id = 1L,
    shard_count = 1L,
    target_reps = 12L,
    batch_size = 2L,
    seed = F3V4_MASTER_SEED
  )
  F3v4RunShard(one_args, one_paths)
  one <- F3v4ReadShards(oneshard_root)
  key <- c("design_id", "replicate_id")
  compared <- merge(
    six[, c(key, "seed", "kappa_ab", "p_wald", "p_saddle")],
    one[, c(key, "seed", "kappa_ab", "p_wald", "p_saddle")],
    by = key,
    suffixes = c("_six", "_one")
  )
  if (nrow(compared) != nrow(six) || nrow(compared) != nrow(one)) {
    PiStop("One-shard and six-shard smoke row counts do not match.")
  }
  same <- isTRUE(all(compared$seed_six == compared$seed_one)) &&
    isTRUE(all.equal(compared$kappa_ab_six, compared$kappa_ab_one)) &&
    isTRUE(all.equal(compared$p_wald_six, compared$p_wald_one)) &&
    isTRUE(all.equal(compared$p_saddle_six, compared$p_saddle_one))
  if (!isTRUE(same)) {
    PiStop("One-shard and six-shard smoke rows disagree.")
  }
  unlink(oneshard_root, recursive = TRUE)
  unlink(paste0(paths$log, "_oneshard"), recursive = TRUE)
  message("Smoke: merge and plot")
  merge_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 2L,
    seed = F3V4_MASTER_SEED
  )
  F3v4Merge(merge_args, paths)
  F3v4Plot(paths)
  primary_reps <- sum(vapply(timings, function(item) {
    if (is.null(item$primary_reps) || is.na(item$primary_reps)) {
      return(0)
    }
    return(item$primary_reps)
  }, numeric(1)))
  primary_sec <- sum(vapply(timings, function(item) {
    if (is.null(item$primary_sec) || is.na(item$primary_sec)) {
      return(0)
    }
    return(item$primary_sec)
  }, numeric(1)))
  six_frame <- F3v4ReadShards(paths$sim)
  primary <- six_frame[six_frame$design_id == "f3_sp_primary_c040", , drop = FALSE]
  if (primary_reps < 1L) {
    primary_reps <- nrow(primary)
    primary_sec <- NA_real_
  }
  sec_per_rep <- if (is.finite(primary_sec) && primary_reps > 0) {
    primary_sec / primary_reps
  } else {
    NA_real_
  }
  # Six shards in parallel; each owns 100000/6 replicates in each of 3 cells.
  owned_prod <- 100000 / 6 * 3
  wall_sec <- owned_prod * sec_per_rep
  wall_hours <- wall_sec / 3600
  cat(sprintf(
    "Projected six-shard production wall time: %.2f hours (%.3f sec/rep from %d primary-cell smoke replicates).\n",
    wall_hours,
    sec_per_rep,
    as.integer(primary_reps)
  ))
  if (is.finite(wall_hours) && wall_hours > 4) {
    PiStop("Projected six-shard wall time exceeds four hours. Stopping for review.")
  }
  message("Smoke protocol passed.")
  return(invisible(NULL))
}
