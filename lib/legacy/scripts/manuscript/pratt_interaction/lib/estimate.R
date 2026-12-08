# Purpose: One-replicate OLS Wald and influence-function Pratt statistics.

#' Column names written for every replicate.
#'
#' @return Character vector.
PiResultColumns <- function() {
  columns <- c(
    "campaign",
    "design_id",
    "role",
    "n",
    "replicate_id",
    "shard_id",
    "seed",
    "schema_version",
    "design_version",
    "run_label",
    "mu_a",
    "mu_b",
    "var_a",
    "var_b",
    "var_eps",
    "beta_a",
    "beta_b",
    "beta_ab",
    "c0",
    "beta_ab_hat",
    "se_ols",
    "wald_ols",
    "kappa_ab",
    "se_if",
    "z_pratt",
    "wald_pratt",
    "p_pratt",
    "finite_ok",
    "converged"
  )
  return(columns)
}

#' Empty numeric result used when a replicate fails.
#'
#' @return Named list of estimates.
PiFailedEstimates <- function() {
  estimates <- list(
    beta_ab_hat = NA_real_,
    se_ols = NA_real_,
    wald_ols = NA_real_,
    kappa_ab = NA_real_,
    se_if = NA_real_,
    z_pratt = NA_real_,
    wald_pratt = NA_real_,
    p_pratt = NA_real_,
    finite_ok = FALSE,
    converged = FALSE
  )
  return(estimates)
}

#' Homoskedastic OLS fit of the interaction model.
#'
#' @param a Numeric vector.
#' @param b Numeric vector.
#' @param ab Numeric vector.
#' @param y Numeric vector.
#' @return List with slopes, AB coefficient, and AB standard error.
PiOlsInteraction <- function(
    a,
    b,
    ab,
    y
) {
  x <- cbind(1, a, b, ab)
  fit <- .lm.fit(x, y)
  p <- ncol(x)
  if (is.null(fit$rank) || fit$rank < p) {
    PiStop("Rank-deficient interaction design.")
  }
  n <- length(y)
  df <- n - p
  if (df < 1L) {
    PiStop("Residual degrees of freedom are below 1.")
  }
  sigma2 <- sum(fit$residuals^2) / df
  qr_obj <- list(
    qr = fit$qr,
    rank = fit$rank,
    qraux = fit$qraux,
    pivot = fit$pivot
  )
  class(qr_obj) <- "qr"
  r_mat <- qr.R(qr_obj)
  r_mat <- r_mat[seq_len(p), seq_len(p), drop = FALSE]
  xtx_inv <- chol2inv(r_mat)
  se_pivoted <- sqrt(sigma2 * diag(xtx_inv))
  se <- rep(NA_real_, p)
  se[fit$pivot] <- se_pivoted
  out <- list(
    beta_ab = fit$coefficients[[4L]],
    se_ab = se[[4L]],
    slopes = fit$coefficients[2:4]
  )
  return(out)
}

#' Plug-in interaction Pratt estimate and influence-function Z.
#'
#' Moments use divisor n. The influence-function variance is the mean of the
#' squared plug-in scores. The ordinary interaction statistic is the signed
#' homoskedastic OLS Wald statistic.
#'
#' @param a Numeric vector.
#' @param b Numeric vector.
#' @param ab Numeric vector.
#' @param y Numeric vector.
#' @return Named list of estimates and flags.
PiEstimateReplicate <- function(
    a,
    b,
    ab,
    y
) {
  estimates <- tryCatch(
    PiEstimateReplicateUnsafe(
      a,
      b,
      ab,
      y
    ),
    error = function(err) {
      PiFailedEstimates()
    }
  )
  return(estimates)
}

#' Estimate one replicate without catching errors.
#'
#' @param a Numeric vector.
#' @param b Numeric vector.
#' @param ab Numeric vector.
#' @param y Numeric vector.
#' @return Named list of estimates and flags.
PiEstimateReplicateUnsafe <- function(
    a,
    b,
    ab,
    y
) {
  n <- length(y)
  ols <- PiOlsInteraction(
    a,
    b,
    ab,
    y
  )
  x <- cbind(a, b, ab)
  x_center <- sweep(x, 2L, colMeans(x), "-")
  y_center <- y - mean(y)
  sigma <- crossprod(x_center) / n
  gamma <- drop(crossprod(x_center, y_center) / n)
  s2 <- sum(y_center^2) / n
  if (!is.finite(s2) || s2 <= 0) {
    return(PiFailedEstimates())
  }
  j <- 3L
  sigma_inv <- solve(sigma)
  beta <- ols$slopes
  residual <- y_center - drop(x_center %*% beta)
  score <- drop(x_center %*% sigma_inv[j, ])
  phi <- (gamma[[j]] / s2) * score * residual
  phi <- phi + (beta[[j]] / s2) * (x_center[, j] * y_center - gamma[[j]])
  phi <- phi - (beta[[j]] * gamma[[j]] / (s2^2)) * (y_center^2 - s2)
  s2_if <- mean(phi^2)
  se_if <- sqrt(s2_if / n)
  kappa <- beta[[j]] * gamma[[j]] / s2
  z_pratt <- kappa / se_if
  wald_ols <- ols$beta_ab / ols$se_ab
  p_pratt <- 2 * stats::pnorm(-abs(z_pratt))
  finite_ok <- is.finite(ols$beta_ab) &&
    is.finite(ols$se_ab) &&
    ols$se_ab > 0 &&
    is.finite(kappa) &&
    is.finite(se_if) &&
    se_if > 0 &&
    is.finite(z_pratt) &&
    is.finite(wald_ols) &&
    is.finite(p_pratt)
  converged <- is.finite(ols$beta_ab) && is.finite(ols$se_ab)
  estimates <- list(
    beta_ab_hat = ols$beta_ab,
    se_ols = ols$se_ab,
    wald_ols = wald_ols,
    kappa_ab = kappa,
    se_if = se_if,
    z_pratt = z_pratt,
    wald_pratt = z_pratt^2,
    p_pratt = p_pratt,
    finite_ok = isTRUE(finite_ok),
    converged = isTRUE(converged)
  )
  return(estimates)
}

#' Draw one sample and estimate on a prepared substream.
#'
#' @param stream Integer .Random.seed vector.
#' @param n Sample size.
#' @param beta_a Main-effect coefficient for A.
#' @param beta_b Main-effect coefficient for B.
#' @param beta_ab Interaction coefficient.
#' @return Named list of estimates. The global RNG is restored.
PiSimulateOne <- function(
    stream,
    n,
    beta_a,
    beta_b,
    beta_ab
) {
  captured <- PiCaptureRng()
  on.exit(
    PiRestoreRng(captured$kind, captured$seed),
    add = TRUE
  )
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", stream, envir = .GlobalEnv)
  a <- stats::rnorm(n, mean = 1, sd = 1)
  b <- stats::rnorm(n, mean = 1, sd = 1)
  epsilon <- stats::rnorm(n, mean = 0, sd = 1)
  ab <- a * b
  y <- beta_a * a + beta_b * b + beta_ab * ab + epsilon
  estimates <- PiEstimateReplicate(a, b, ab, y)
  return(estimates)
}

#' Compare the homoskedastic standard error with stats::lm.
#'
#' @return Invisible NULL. Stops on disagreement.
PiCheckOlsAgreesWithLm <- function() {
  captured <- PiCaptureRng()
  on.exit(
    PiRestoreRng(captured$kind, captured$seed),
    add = TRUE
  )
  set.seed(1L)
  n <- 80L
  a <- stats::rnorm(n, mean = 1, sd = 1)
  b <- stats::rnorm(n, mean = 1, sd = 1)
  ab <- a * b
  y <- 0.5 * a - 0.5 * b + stats::rnorm(n)
  fit <- stats::lm(y ~ a + b + ab)
  se_lm <- summary(fit)$coefficients["ab", "Std. Error"]
  beta_lm <- coef(fit)[["ab"]]
  ours <- PiOlsInteraction(a, b, ab, y)
  if (abs(ours$beta_ab - beta_lm) > 1e-8 || abs(ours$se_ab - se_lm) > 1e-8) {
    PiStop("OLS Wald standard error does not match stats::lm.")
  }
  return(invisible(NULL))
}

#' Check the population influence function against one Pratt estimate.
#'
#' @return Invisible NULL. Stops when the expansion is far off.
PiCheckInfluenceFunction <- function() {
  beta <- c(0.5, 0.5, 0.2)
  sigma <- PiPopulationSigma()
  gamma <- as.numeric(sigma %*% beta)
  mu_x <- c(1, 1, 1)
  mu_y <- sum(mu_x * beta)
  s2 <- as.numeric(drop(t(beta) %*% sigma %*% beta) + 1)
  kappa <- beta[[3L]] * gamma[[3L]] / s2
  captured <- PiCaptureRng()
  on.exit(
    PiRestoreRng(captured$kind, captured$seed),
    add = TRUE
  )
  set.seed(21L)
  n <- 20000L
  a <- stats::rnorm(n, mean = 1, sd = 1)
  b <- stats::rnorm(n, mean = 1, sd = 1)
  ab <- a * b
  y <- beta[[1L]] * a + beta[[2L]] * b + beta[[3L]] * ab + stats::rnorm(n)
  x <- cbind(a, b, ab)
  x_center <- sweep(x, 2L, mu_x, "-")
  y_center <- y - mu_y
  residual <- y_center - drop(x_center %*% beta)
  score <- drop(x_center %*% solve(sigma)[3L, ])
  phi <- (gamma[[3L]] / s2) * score * residual
  phi <- phi + (beta[[3L]] / s2) * (x_center[, 3L] * y_center - gamma[[3L]])
  phi <- phi - (beta[[3L]] * gamma[[3L]] / (s2^2)) * (y_center^2 - s2)
  x_hat <- sweep(x, 2L, colMeans(x), "-")
  y_hat <- y - mean(y)
  gamma_hat <- drop(crossprod(x_hat, y_hat) / n)
  s2_hat <- sum(y_hat^2) / n
  ols <- PiOlsInteraction(
    a,
    b,
    ab,
    y
  )
  kappa_hat <- ols$slopes[[3L]] * gamma_hat[[3L]] / s2_hat
  gap <- abs(mean(phi) - (kappa_hat - kappa))
  scale <- stats::sd(phi) / sqrt(n)
  if (!is.finite(gap) || !is.finite(scale) || scale <= 0 || gap > 0.2 * scale) {
    PiStop(paste0(
      "Influence-function check failed. ",
      "The population score mean is far from kappa_hat - kappa."
    ))
  }
  return(invisible(NULL))
}
