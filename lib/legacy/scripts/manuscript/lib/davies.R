# Purpose: Davies reference probabilities and Lugannani-Rice comparisons.

#' Call CompQuadForm::davies with fault checks and lim retries.
#'
#' @param q Query point.
#' @param lambda Eigenvalue / weight vector.
#' @param h Multiplicities (default 1).
#' @param delta Noncentrality parameters (default 0).
#' @param sigma Gaussian-component SD (default 0).
#' @param acc Requested accuracy.
#' @param lim Initial integration limit.
#' @param lim_max Maximum integration limit.
#' @return List with Qq, ifault, lim_used.
MsDaviesP <- function(
    q,
    lambda,
    h = NULL,
    delta = NULL,
    sigma = 0,
    acc = 1e-8,
    lim = 10000L,
    lim_max = 1e6L
) {
  lambda <- as.numeric(lambda)
  keep <- is.finite(lambda) & (abs(lambda) > 1e-15 | (abs(sigma) > 0))
  # Keep zero-lambda slots only if needed for alignment with delta; drop empties.
  if (length(lambda) < 1L && !(is.finite(sigma) && abs(sigma) > 0)) {
    stop("Davies requires at least one lambda or a Gaussian component.")
  }
  if (is.null(h)) {
    h <- rep(1, length(lambda))
  }
  if (is.null(delta)) {
    delta <- rep(0, length(lambda))
  }
  cur_lim <- as.integer(lim)
  last <- NULL
  while (cur_lim <= lim_max) {
    last <- suppressWarnings(
      CompQuadForm::davies(
        q = q,
        lambda = lambda,
        h = h,
        delta = delta,
        sigma = sigma,
        lim = cur_lim,
        acc = acc
      )
    )
    if (isTRUE(last$ifault == 0) && is.finite(last$Qq)) {
      out <- list(Qq = last$Qq, ifault = last$ifault, lim_used = cur_lim)
      return(out)
    }
    cur_lim <- as.integer(min(lim_max, cur_lim * 5L))
    if (cur_lim >= lim_max && !isTRUE(last$ifault == 0)) {
      break
    }
  }
  stop(
    "Davies failed to return a reliable result (ifault=",
    if (is.null(last)) NA else last$ifault,
    ")."
  )
}

#' Invert a quadratic-form CDF to a quantile at probability p (lower tail).
#'
#' @param p Lower-tail probability in (0,1).
#' @param lambda Weights.
#' @param h Multiplicities.
#' @param delta Noncentralities.
#' @param sigma Gaussian SD.
#' @param lower Search lower bound.
#' @param upper Search upper bound.
#' @param acc Requested CDF accuracy.
#' @return Quantile.
MsDaviesQuantile <- function(
    p,
    lambda,
    h = NULL,
    delta = NULL,
    sigma = 0,
    lower = NULL,
    upper = NULL,
    acc = 1e-8
) {
  if (!is.finite(p) || p <= 0 || p >= 1) {
    stop("p must be in (0,1)")
  }
  # Heuristic bounds from mean/variance of the mixture.
  lam <- as.numeric(lambda)
  if (is.null(delta)) {
    delta <- rep(0, length(lam))
  }
  if (is.null(h)) {
    h <- rep(1, length(lam))
  }
  mean_q <- sum(h * lam * (1 + delta)) + 0
  var_q <- sum(h * 2 * lam^2 * (1 + 2 * delta)) + sigma^2
  sd_q <- sqrt(max(var_q, 1e-12))
  if (is.null(lower)) {
    lower <- mean_q - 20 * sd_q
  }
  if (is.null(upper)) {
    upper <- mean_q + 20 * sd_q
  }
  cdf_at <- function(q) {
    one <- MsQuadraticFormLowerCdf(
      q = q,
      lambda = lam,
      h = h,
      delta = delta,
      sigma = sigma,
      acc = acc
    )
    return(one$cdf)
  }
  # Expand until bracketed.
  for (i in 1:8) {
    cdf_l <- cdf_at(lower)
    cdf_u <- cdf_at(upper)
    if (cdf_l <= p && cdf_u >= p) {
      break
    }
    lower <- lower - 10 * sd_q
    upper <- upper + 10 * sd_q
  }
  uniroot_out <- stats::uniroot(
    f = function(q) {
      return(cdf_at(q) - p)
    },
    interval = c(lower, upper),
    tol = max(acc, 1e-8)
  )
  return(uniroot_out$root)
}

#' Complete-the-square representation of sum_j (alpha_j W_j^2 + nu_j W_j).
#'
#' Each nonzero alpha becomes lambda * noncentral chi-square_1 with
#' ncp = (nu/(2 alpha))^2 * sign handling via lambda = alpha and
#' completing square: alpha (W + nu/(2 alpha))^2 - nu^2/(4 alpha).
#' A zero-alpha term with nonzero nu becomes a Gaussian component.
#'
#' @param alpha Numeric vector of quadratic coefficients.
#' @param nu Numeric vector of linear coefficients (same length).
#' @return List with lambda, delta, sigma, shift.
MsCompleteSquare <- function(alpha, nu) {
  alpha <- as.numeric(alpha)
  nu <- as.numeric(nu)
  if (length(alpha) != length(nu)) {
    stop("alpha and nu must have the same length")
  }
  lambda <- c()
  delta <- c()
  shift <- 0
  sigma2 <- 0
  for (i in seq_along(alpha)) {
    a <- alpha[i]
    v <- nu[i]
    if (abs(a) <= 1e-15) {
      if (abs(v) > 1e-15) {
        sigma2 <- sigma2 + v^2
      }
      next
    }
    # alpha (W + v/(2a))^2 - v^2/(4a)
    ncp <- (v / (2 * a))^2
    lambda <- c(lambda, a)
    delta <- c(delta, ncp)
    shift <- shift - (v^2) / (4 * a)
  }
  out <- list(
    lambda = lambda,
    delta = delta,
    sigma = sqrt(sigma2),
    shift = shift
  )
  return(out)
}

#' Lugannani-Rice upper-tail probability for sum (alpha W^2 + nu W).
#'
#' The upper tail is
#' 1 - Phi(w) - phi(w) * (1/w - 1/u); the lower tail is its complement.
#' The CGF domain is taken from the signs of alpha, so the two weights may
#' appear in either order.
#'
#' @param x Observed value of the quadratic-plus-linear form.
#' @param alpha Length-2 alpha coefficients.
#' @param nu_sq Length-2 nu^2 coefficients.
#' @return List with p_upper, p_lower, p_two_sided, method_used, t_hat.
MsLugannaniRiceQP <- function(x, alpha, nu_sq) {
  alpha <- as.numeric(alpha)
  nu_sq <- as.numeric(nu_sq)
  if (length(alpha) != 2L || length(nu_sq) != 2L) {
    stop("alpha and nu_sq must have length 2")
  }
  alpha_tol <- 1e-14
  eps_t <- 1e-6
  w_floor <- 1e-4
  neg_alpha <- alpha < -alpha_tol
  pos_alpha <- alpha > alpha_tol
  t_lo <- if (any(neg_alpha)) {
    max(1 / (2 * alpha[neg_alpha]))
  } else {
    -1e6
  }
  t_hi <- if (any(pos_alpha)) {
    min(1 / (2 * alpha[pos_alpha]))
  } else {
    1e6
  }
  t_lo <- t_lo + abs(t_lo) * eps_t + eps_t
  t_hi <- t_hi - abs(t_hi) * eps_t - eps_t
  K <- function(t) {
    -0.5 * sum(log(1 - 2 * t * alpha)) +
      0.5 * t^2 * sum(nu_sq / (1 - 2 * t * alpha))
  }
  Kp <- function(t) {
    sum(alpha / (1 - 2 * t * alpha)) +
      t * sum(nu_sq / (1 - 2 * t * alpha)) +
      t^2 * sum(nu_sq * alpha / (1 - 2 * t * alpha)^2)
  }
  Kpp <- function(t) {
    sum(2 * alpha^2 / (1 - 2 * t * alpha)^2) +
      sum(nu_sq / (1 - 2 * t * alpha)) +
      4 * t * sum(nu_sq * alpha / (1 - 2 * t * alpha)^2) +
      4 * t^2 * sum(nu_sq * alpha^2 / (1 - 2 * t * alpha)^3)
  }
  k_p_0 <- sum(alpha)
  k_pp_0 <- 2 * sum(alpha^2) + sum(nu_sq)
  root <- tryCatch(
    {
      stats::uniroot(
        f = function(t) {
          Kp(t) - x
        },
        interval = c(t_lo, t_hi),
        tol = 1e-10
      )
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (is.null(root)) {
    # Centered Gaussian fallback on root failure.
    z <- (x - k_p_0) / sqrt(max(k_pp_0, 1e-16))
    p_upper <- stats::pnorm(z, lower.tail = FALSE)
    out <- list(
      p_upper = p_upper,
      p_lower = 1 - p_upper,
      p_two_sided = 2 * min(p_upper, 1 - p_upper),
      method_used = "Gaussian fallback",
      t_hat = NA_real_
    )
    return(out)
  }
  t_hat <- root$root
  k_t <- K(t_hat)
  kpp_t <- Kpp(t_hat)
  w <- sign(t_hat) * sqrt(max(0, 2 * (t_hat * x - k_t)))
  u <- t_hat * sqrt(max(kpp_t, 1e-16))
  if (!is.finite(w) || !is.finite(u) || abs(w) < w_floor) {
    z <- (x - k_p_0) / sqrt(max(k_pp_0, 1e-16))
    p_upper <- stats::pnorm(z, lower.tail = FALSE)
    method_used <- "Gaussian fallback"
  } else {
    p_upper <- stats::pnorm(w, lower.tail = FALSE) -
      stats::dnorm(w) * (1 / w - 1 / u)
    p_upper <- min(max(p_upper, 0), 1)
    method_used <- "Lugannani-Rice"
  }
  p_lower <- 1 - p_upper
  out <- list(
    p_upper = p_upper,
    p_lower = p_lower,
    p_two_sided = 2 * min(p_upper, p_lower),
    method_used = method_used,
    t_hat = t_hat
  )
  return(out)
}

#' Analytic chi-square CDF cross-check for rank-one scaled chi-square.
#'
#' @param q Query.
#' @param lambda Scale (weight).
#' @param lower_tail Logical.
#' @return Probability.
MsScaledChiSqP <- function(q, lambda, lower_tail = TRUE) {
  if (!is.finite(lambda) || abs(lambda) < 1e-15) {
    stop("lambda must be nonzero")
  }
  # P(lambda * Chi1^2 <= q) = P(Chi1^2 <= q/lambda) when lambda > 0.
  if (lambda > 0) {
    return(stats::pchisq(q / lambda, df = 1, lower.tail = lower_tail))
  }
  # Negative scale: lambda * Chi1^2 is non-positive.
  return(stats::pchisq(q / lambda, df = 1, lower.tail = !lower_tail))
}

#' Population second-order mixture weights (Corollary 1 general form).
#'
#' @param sigma_eps Residual SD (or variance?); here residual variance.
#' @param sigma_y2 Phenotype variance.
#' @param sig_hh Var(H).
#' @param sig_h_given Population (Sigma^{-1})_{HH}^{-1} i.e. residual var of H.
#' @param tau_h2 Var(H_tilde * Y_tilde) under the null; for second-order
#'   null with beta_H=0 this equals sigma_eps^2 * sig_hh when main effects
#'   also vanish; caller supplies the correct value.
#' @return Named list lambda_pos, lambda_neg.
MsGeneralMixtureWeights <- function(
    sigma_eps2,
    sigma_y2,
    inv_hh,
    tau_h2
) {
  disc <- sigma_eps2 * inv_hh * tau_h2
  root <- sqrt(max(disc, 0))
  lambda_pos <- (sigma_eps2 + root) / (2 * sigma_y2)
  lambda_neg <- (sigma_eps2 - root) / (2 * sigma_y2)
  out <- list(lambda_pos = lambda_pos, lambda_neg = lambda_neg)
  return(out)
}

#' Strict-global-null mixture weights.
#'
#' @param sig_hh Var(H).
#' @param inv_hh (Sigma^{-1})_{HH}.
#' @return Named list lambda_pos, lambda_neg.
MsStrictGlobalWeights <- function(sig_hh, inv_hh) {
  r <- sqrt(max(sig_hh * inv_hh, 0))
  out <- list(
    lambda_pos = 0.5 * (1 + r),
    lambda_neg = 0.5 * (1 - r)
  )
  return(out)
}
