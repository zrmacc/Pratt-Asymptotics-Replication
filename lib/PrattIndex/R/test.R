#' Pratt Index
#' 
#' @param y Phenotype.
#' @param g Genotype.
#' @param e Environment.
#' @return List of results.
#' @export 
PrattIndex <- function(y, g, e) {

  inputs <- list(y = y, g = g, e = e)
  is_numeric_vector <- vapply(
    inputs,
    function(x) is.numeric(x) && is.atomic(x) && is.null(dim(x)),
    logical(1)
  )
  if (!all(is_numeric_vector)) {
    stop("y, g, and e must be numeric vectors.", call. = FALSE)
  }
  input_lengths <- vapply(inputs, length, integer(1))
  if (length(unique(input_lengths)) != 1L) {
    stop("y, g, and e must have the same length.", call. = FALSE)
  }
  if (input_lengths[[1L]] <= 4L) {
    stop("At least five observations are required for the joint model.", call. = FALSE)
  }
  if (any(!vapply(inputs, function(x) all(is.finite(x)), logical(1)))) {
    stop("y, g, and e must contain only finite, non-missing values.", call. = FALSE)
  }
  if (stats::var(y) <= 0) {
    stop("y must have positive sample variance.", call. = FALSE)
  }
  
  # Calculate in C++.
  results <- PrattIndexCpp(y = y, g = g, e = e)
  
  # Add labeling.
  rownames(results$beta) <- c("G", "E", "H")
  rownames(results$beta_null) <- c("G", "E")
  
  dimnames(results$cov_xx) <- list(c("G", "E", "H"), c("G", "E", "H"))

  dimnames(results$var_beta) <- list(c("bG", "bE", "bH"), c("bG", "bE", "bH"))
  dimnames(results$var_beta_null) <- list(c("bG", "bE"), c("bG", "bE"))
  
  rownames(results$kappa) <- c("G", "E", "H")
  dimnames(results$grad_kappa) <- list(c("G", "E", "H"), c("dkG", "dkE", "dkH"))
  rownames(results$var_kappa) <- c("kG", "kE", "kH")
  
  # Output.
  return(results)
}


#' Pratt Test
#'
#' Performs tests for the Pratt indices of \eqn{G}, \eqn{E}, and \eqn{H = G\cdot E}.
#' With \code{method = "Wald"}, all rows use influence-function Wald
#' chi-square tests. With \code{method = "Saddle"}, all rows keep the same
#' \code{kappa}, \code{se}, and \code{chisq} columns, but replace \code{pval}
#' with row-specific Lugannani--Rice saddlepoint \eqn{p}-values.
#'
#' @param y Phenotype (length \eqn{n} numeric vector).
#' @param g Genotype (length \eqn{n} numeric vector).
#' @param e Environment (length \eqn{n} numeric vector).
#' @param method Either \dQuote{Wald} (default IF chi-square tests for all rows),
#'   \dQuote{Saddle} (saddlepoint \eqn{p}-values), or \dQuote{Both} (Wald in
#'   \code{pval} plus \code{pval_saddle} / \code{log10pval_saddle}).
#' @return Data frame with columns \code{term}, \code{method}, \code{kappa},
#'   \code{se}, \code{chisq}, \code{pval}, and \code{log10pval}. With
#'   \code{method = "Both"}, the result also contains \code{pval_saddle} and
#'   \code{log10pval_saddle}; \code{pval} remains the Wald p-value.
#' @export
PrattTest <- function(y, g, e, method = c("Wald", "Saddle", "Both")) {
  method <- match.arg(method)
  return(PrattIFTest(y = y, g = g, e = e, method = method))
}


# ------------------------------------------------------------------------------


#' Second Order Pratt Test
#' 
#' Performs the Pratt test for the interaction between G and E.
#' 
#' @param y Phenotype.
#' @param g Genotype.
#' @param e Environment.
#' @return Data.frame of results.
#' @export 
SecPrattTest <- function(y, g, e) {
  
  # Pratt components.
  results <- PrattIndex(y = y, g = g, e = e)

  # Test statistic.
  n <- length(y)
  kappa_h <- results$kappa[3]
  test_stat <- n * kappa_h
  
  # Calculate eigenvalues.
  cov_xx <- results$cov_xx
  cov_xx_inv <- results$cov_xx_inv
  lambda1 <- 0.5 * (1 + sqrt(cov_xx[3, 3] * cov_xx_inv[3, 3]))
  lambda2 <- 0.5 * (1 - sqrt(cov_xx[3, 3] * cov_xx_inv[3, 3]))
  
  # Calculate p-value.
  pval <- CompQuadForm::davies(
    q = test_stat,
    lambda = c(lambda1, lambda2)
  )$Qq
  
  # Output.
  out <- data.frame(
    term = "H",
    method = "MixChi2",
    kappa = kappa_h,
    test_stat = test_stat,
    lambda1 = lambda1,
    lambda2 = lambda2,
    pval = pval
  )
  return(out)
}


# ------------------------------------------------------------------------------


#' Plug-in inputs for the joint Gaussian saddlepoint reference
#'
#' Collects every plug-in choice used by the joint Gaussian Taylor reference in
#' one place, so that a change to the estimator of \eqn{\Xi} or to the terms
#' retained in \eqn{T_N} is local to this helper. For row \eqn{j} of
#' \eqn{X = (G, E, H)} and the row-specific null \eqn{\beta_j = 0}:
#' \itemize{
#'   \item \eqn{c_0 = \widehat{\Sigma}_{j,\cdot}\widehat{\beta}_{\mathrm{red}}},
#'     where \eqn{\widehat{\beta}_{\mathrm{red}}} is the reduced-model OLS
#'     coefficient vector omitting \eqn{X_j} (\code{.PrattRowNullBeta()}).
#'   \item \eqn{\widehat{\Xi}} is the empirical covariance (divisor \eqn{N},
#'     centered at sample means) of the per-observation reduced-model scores
#'     \deqn{\varphi_{\beta,i} = e_j^{\top}\widehat{\Sigma}^{-1}\tilde{x}_i\,
#'       \hat{\varepsilon}_{\mathrm{red},i},\quad
#'       \varphi_{\gamma,i} = \tilde{x}_{ij}\tilde{y}_i,\quad
#'       \varphi_{s,i} = \tilde{y}_i^{2},}
#'     the influence functions of \eqn{(\hat{\beta}_j,
#'     \hat{\gamma}_j = \widehat{\mathrm{Cov}}(Y, X_j), \hat{s}_Y^{2})}. This is
#'     sandwich-type and does not assume homoskedasticity.
#'   \item \eqn{s_Y^{2}} is the observed outcome variance
#'     (\code{results$var_y}), the same denominator used by \eqn{\hat{\kappa}_j}.
#'   \item The \eqn{-c_0 D_{\beta} D_{s} / s_Y^{4}} term of \eqn{T_N} is
#'     retained (\code{include_ds = TRUE}).
#' }
#'
#' @param y Phenotype (length \eqn{n} numeric vector).
#' @param g Genotype (length \eqn{n} numeric vector).
#' @param e Environment (length \eqn{n} numeric vector).
#' @param results Output of \code{PrattIndex(y, g, e)} for the same data.
#' @param row_index Row of \eqn{(G, E, H)} to test.
#' @return Named list with \code{c_0}, \code{var_y}, \code{xi} (3 x 3, ordered
#'   \eqn{(\beta, \gamma, s)}), \code{n}, and \code{include_ds}.
#' @keywords internal
.PrattJointPlugin <- function(y, g, e, results, row_index) {
  n <- length(y)
  if (n != as.numeric(results$n)) {
    stop("results must be computed from the supplied y, g, and e.", call. = FALSE)
  }
  beta_vec <- as.numeric(results$beta)
  cov_xx <- results$cov_xx
  cov_xx_inv <- results$cov_xx_inv
  var_y <- as.numeric(results$var_y)

  # Reduced-model coefficients and c_0 under beta_j = 0. The in-sample
  # omitted-variable identity makes beta_null the reduced-model OLS slope.
  beta_null <- .PrattRowNullBeta(
    beta_vec = beta_vec,
    cov_xx = cov_xx,
    row_index = row_index
  )
  c_0 <- as.numeric(cov_xx[row_index, , drop = FALSE] %*% beta_null)

  # Centered data and reduced-model residuals.
  x_mat <- cbind(g, e, g * e)
  x_c <- sweep(x_mat, 2L, colMeans(x_mat))
  y_c <- y - mean(y)
  resid_null <- as.numeric(y_c - x_c %*% beta_null)

  # Per-observation influence scores for (beta_j, gamma_j, s_Y^2).
  phi_beta <- as.numeric(x_c %*% cov_xx_inv[, row_index]) * resid_null
  phi_gamma <- x_c[, row_index] * y_c
  phi_s <- y_c^2
  scores <- cbind(phi_beta, phi_gamma, phi_s)
  scores_c <- sweep(scores, 2L, colMeans(scores))
  xi <- crossprod(scores_c) / n
  dimnames(xi) <- list(c("beta", "gamma", "s"), c("beta", "gamma", "s"))

  out <- list(
    c_0 = c_0,
    var_y = var_y,
    xi = xi,
    n = n,
    include_ds = TRUE
  )
  return(out)
}


#' Spectral form of the joint Gaussian Taylor reference
#'
#' For \eqn{D = (D_{\beta}, D_{\gamma}, D_{s})^{\top} \sim N(0, \Xi/N)}, the
#' second-order Taylor reference for a Pratt row under \eqn{\beta_j = 0} is
#' \deqn{T_N = \frac{c_0}{s_Y^{2}} D_{\beta} + \frac{1}{s_Y^{2}} D_{\beta}
#'   D_{\gamma} - \frac{c_0}{s_Y^{4}} D_{\beta} D_{s}
#'   = l^{\top} D + D^{\top} B D.}
#' With the symmetric square root \eqn{\Xi^{1/2}}, the eigendecomposition
#' \eqn{\Xi^{1/2} B \Xi^{1/2} / N = Q\,\mathrm{diag}(\alpha)\,Q^{\top}} and
#' \eqn{\nu = Q^{\top}\Xi^{1/2} l / \sqrt{N}} give
#' \eqn{T_N = \sum_k (\alpha_k W_k^{2} + \nu_k W_k)} with independent standard
#' normal \eqn{W_k}. \eqn{B} has rank two, so one eigenvalue is zero; its
#' \eqn{\nu} coordinate is zero whenever \eqn{\Xi} is nonsingular.
#'
#' @param c_0 Null covariance \eqn{\mathrm{Cov}(Y, X_j)} under \eqn{\beta_j = 0}.
#' @param var_y Outcome variance \eqn{s_Y^{2}}.
#' @param xi Joint influence-function covariance \eqn{\Xi} (3 x 3).
#' @param n Sample size \eqn{N}.
#' @param include_ds Logical; retain the \eqn{-c_0 D_{\beta} D_{s} / s_Y^{4}}
#'   term. \code{FALSE} gives the bivariate reference that freezes the
#'   denominator.
#' @return Named list with \code{alpha}, \code{nu}, \code{nu_sq} (length three,
#'   ordered by decreasing \code{alpha}), \code{mean}, \code{var}, \code{l},
#'   and \code{b_mat}.
#' @keywords internal
.PrattJointSpectrum <- function(
    c_0,
    var_y,
    xi,
    n,
    include_ds = TRUE
) {
  l_vec <- c(c_0 / var_y, 0, 0)
  b_mat <- matrix(0, 3L, 3L)
  b_mat[1L, 2L] <- 1 / (2 * var_y)
  b_mat[2L, 1L] <- b_mat[1L, 2L]
  if (include_ds) {
    b_mat[1L, 3L] <- -c_0 / (2 * var_y^2)
    b_mat[3L, 1L] <- b_mat[1L, 3L]
  }

  # Symmetric square root of Xi; clip round-off negative eigenvalues.
  xi <- 0.5 * (xi + t(xi))
  eig_xi <- eigen(xi, symmetric = TRUE)
  xi_sqrt <- eig_xi$vectors %*%
    diag(sqrt(pmax(eig_xi$values, 0)), 3L) %*%
    t(eig_xi$vectors)

  c_mat <- xi_sqrt %*% b_mat %*% xi_sqrt / n
  c_mat <- 0.5 * (c_mat + t(c_mat))
  eig_c <- eigen(c_mat, symmetric = TRUE)
  alpha <- as.numeric(eig_c$values)
  alpha[abs(alpha) <= 1e-10 * max(abs(alpha))] <- 0
  nu <- as.numeric(t(eig_c$vectors) %*% xi_sqrt %*% l_vec) / sqrt(n)
  nu_sq <- nu^2

  mean_t <- sum(alpha)
  var_t <- 2 * sum(alpha^2) + sum(nu_sq)

  out <- list(
    alpha = alpha,
    nu = nu,
    nu_sq = nu_sq,
    mean = mean_t,
    var = var_t,
    l = l_vec,
    b_mat = b_mat
  )
  return(out)
}


#' Lugannani--Rice tails for a Gaussian quadratic-plus-linear form
#'
#' Evaluates the equal-tail two-sided saddlepoint \eqn{p}-value for
#' \eqn{T = \sum_k (\alpha_k W_k^{2} + \nu_k W_k)} with independent standard
#' normal \eqn{W_k}. The CGF
#' \deqn{K(t) = -\tfrac{1}{2}\sum_k \log(1 - 2 t \alpha_k)
#'   + \tfrac{t^{2}}{2}\sum_k \nu_k^{2}/(1 - 2 t \alpha_k)}
#' is closed-form on \eqn{(\max_{\alpha_k < 0} 1/(2\alpha_k),
#' \min_{\alpha_k > 0} 1/(2\alpha_k))}; the saddle \eqn{\hat{t}} solves
#' \eqn{K'(\hat{t}) = x}. With \eqn{w = \mathrm{sgn}(\hat{t})
#' \sqrt{2\{\hat{t} x - K(\hat{t})\}}} and \eqn{u = \hat{t}
#' \sqrt{K''(\hat{t})}}, the fitted tails are
#' \eqn{F^{+} = 1 - \Phi(w) - \phi(w)(1/w - 1/u)} and
#' \eqn{F^{-} = \Phi(w) + \phi(w)(1/w - 1/u)}, each clamped to \eqn{[0, 1]}.
#' The two-sided \eqn{p}-value is \eqn{\min\{1, 2\min(F^{-}, F^{+})\}}.
#'
#' @param x Observed statistic.
#' @param alpha Quadratic eigenvalue coefficients.
#' @param nu_sq Squared linear coefficients, aligned with \code{alpha}.
#' @param eps_t Fractional contraction of finite saddle-search endpoints to
#'   keep them strictly inside the CGF's convergence radius.
#' @param w_floor Threshold on \eqn{|w|} and \eqn{|u|} below which the
#'   Lugannani--Rice formula is replaced by a centered Gaussian-tail fallback
#'   (avoids \eqn{0/0} in \eqn{1/w - 1/u}).
#' @return Named list with \code{pval}, \code{log10pval}, \code{p_upper},
#'   \code{p_lower}, \code{t_hat}, \code{K_t_hat}, \code{Kpp_t_hat}, and
#'   \code{method_used} (\dQuote{Lugannani-Rice}, \dQuote{Gaussian fallback},
#'   or \dQuote{saddle root failed}).
#' @keywords internal
.PrattSaddleTail <- function(
    x,
    alpha,
    nu_sq,
    eps_t = 1e-6,
    w_floor = 1e-2
) {

  # The closed forms for K, K', and K'' are sums
  # over the eigenvalue indices of the whitened quadratic form.
  K_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- -0.5 * sum(log(1 - 2 * t * alpha)) + 0.5 * t^2 * sum(nu_sq * rho)
    return(out)
  }

  Kp_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- sum(alpha * rho) + t * sum(nu_sq * rho * (1 - t * alpha) * rho)
    return(out)
  }

  Kpp_fn <- function(t) {
    rho <- 1 / (1 - 2 * t * alpha)
    out <- sum(2 * alpha^2 * rho^2) +
      sum(nu_sq * rho^2 * (1 + 2 * t * alpha * rho))
    return(out)
  }

  # CGF convergence interval. At the rank-one boundary, no eigenvalue is
  # negative and the lower endpoint is -Inf rather than 1 / (2 * alpha_neg).
  alpha_tol <- 1e-14
  neg_alpha <- alpha < -alpha_tol
  pos_alpha <- alpha > alpha_tol
  t_lo <- if (any(neg_alpha)) {
    max(1 / (2 * alpha[neg_alpha]))
  } else {
    -Inf
  }
  t_hi <- if (any(pos_alpha)) {
    min(1 / (2 * alpha[pos_alpha]))
  } else {
    Inf
  }
  t_lo_safe <- if (is.finite(t_lo)) {
    t_lo * (1 - eps_t)
  } else {
    t_lo
  }
  t_hi_safe <- if (is.finite(t_hi)) {
    t_hi * (1 - eps_t)
  } else {
    t_hi
  }

  # Mean and variance of T under H_0 (saddle = 0 limit).
  k_p_0 <- sum(alpha)
  k_pp_0 <- 2 * sum(alpha^2) + sum(nu_sq)

  # Solve K'(t_hat) = x on the contracted interval. Replace an infinite
  # rank-one endpoint by a finite bracket found by expansion.
  lower_bound <- t_lo_safe
  if (!is.finite(lower_bound)) {
    lower_bound <- -1
    while ((Kp_fn(lower_bound) - x) > 0) {
      lower_bound <- 2 * lower_bound
      if (lower_bound < -1e12) {
        break
      }
    }
  }

  upper_bound <- t_hi_safe
  if (!is.finite(upper_bound)) {
    upper_bound <- 1
    while ((Kp_fn(upper_bound) - x) < 0) {
      upper_bound <- 2 * upper_bound
      if (upper_bound > 1e12) {
        break
      }
    }
  }

  saddle <- tryCatch(
    {
      stats::uniroot(
        f = function(t) {
          return(Kp_fn(t) - x)
        },
        interval = c(lower_bound, upper_bound),
        tol = 1e-10,
        extendInt = "no"
      )
    },
    error = function(err) {
      return(NULL)
    }
  )

  if (is.null(saddle)) {
    out_fail <- list(
      pval = NA_real_,
      log10pval = NA_real_,
      p_upper = NA_real_,
      p_lower = NA_real_,
      t_hat = NA_real_,
      K_t_hat = NA_real_,
      Kpp_t_hat = NA_real_,
      method_used = "saddle root failed"
    )
    return(out_fail)
  }

  t_hat <- saddle$root
  k_t_hat <- K_fn(t_hat)
  kpp_t_hat <- Kpp_fn(t_hat)

  # Lugannani-Rice tail approximation.
  w_arg <- 2 * (t_hat * x - k_t_hat)
  if (w_arg <= 0) {
    w_val <- 0
  } else {
    w_val <- sign(t_hat) * sqrt(w_arg)
  }
  u_val <- t_hat * sqrt(max(0, kpp_t_hat))

  if (abs(w_val) < w_floor || abs(u_val) < w_floor) {
    # Gaussian fallback near the saddle root = 0 (x ~ E[T]).
    z_val <- (x - k_p_0) / sqrt(k_pp_0)
    p_upper <- stats::pnorm(q = z_val, lower.tail = FALSE)
    p_lower <- stats::pnorm(q = z_val, lower.tail = TRUE)
    log_p_upper <- stats::pnorm(q = z_val, lower.tail = FALSE, log.p = TRUE)
    log_p_lower <- stats::pnorm(q = z_val, lower.tail = TRUE, log.p = TRUE)
    method_used <- "Gaussian fallback"
  } else {
    correction <- stats::dnorm(x = w_val) * (1 / w_val - 1 / u_val)
    p_upper <- stats::pnorm(q = w_val, lower.tail = FALSE) - correction
    p_lower <- stats::pnorm(q = w_val, lower.tail = TRUE) + correction
    p_upper <- max(0, min(1, p_upper))
    p_lower <- max(0, min(1, p_lower))

    # Prefer log-space tails to support GWAS-scale p-values; the leading
    # normal term is used only when the corrected tail underflows to zero.
    log_p_upper <- if (p_upper > 0) {
      log(p_upper)
    } else {
      stats::pnorm(q = w_val, lower.tail = FALSE, log.p = TRUE)
    }
    log_p_lower <- if (p_lower > 0) {
      log(p_lower)
    } else {
      stats::pnorm(q = w_val, lower.tail = TRUE, log.p = TRUE)
    }
    method_used <- "Lugannani-Rice"
  }

  # Equal-tail two-sided p-value: twice the smaller fitted tail, capped at one.
  log_p_min <- min(log_p_upper, log_p_lower)
  log_pval <- min(0, log(2) + log_p_min)
  pval <- exp(log_pval)
  log10pval <- log_pval / log(10)

  out <- list(
    pval = pval,
    log10pval = log10pval,
    p_upper = p_upper,
    p_lower = p_lower,
    t_hat = t_hat,
    K_t_hat = k_t_hat,
    Kpp_t_hat = kpp_t_hat,
    method_used = method_used
  )
  return(out)
}


#' Joint Gaussian saddlepoint p-value for a Pratt index row
#'
#' Lugannani--Rice saddlepoint approximation to the null distribution of
#' \eqn{\hat{\kappa}_j = \hat{\beta}_j \hat{\gamma}_j / \hat{s}_Y^{2}} under
#' the row-specific coefficient null \eqn{\beta_j = 0}, with the remaining
#' coefficients unrestricted. The reference is the joint Gaussian Taylor
#' expansion
#' \deqn{T_N = \frac{c_0}{s_Y^{2}} D_{\beta} + \frac{1}{s_Y^{2}} D_{\beta}
#'   D_{\gamma} - \frac{c_0}{s_Y^{4}} D_{\beta} D_{s},\qquad
#'   D \sim N(0, \Xi/N),}
#' where \eqn{\Xi} is the joint influence-function covariance of
#' \eqn{(\hat{\beta}_j, \hat{\gamma}_j = \widehat{\mathrm{Cov}}(Y, X_j),
#' \hat{s}_Y^{2})}. Unlike the frozen-\eqn{\Sigma}, coefficient-only reference
#' (\code{.PrattSaddleQuadratic()}), it retains the variability of
#' \eqn{\hat{\gamma}_j} driven by nonzero main effects and therefore
#' reproduces the correct singular limit at \eqn{c_0 = 0}. Plug-in choices
#' are isolated in \code{.PrattJointPlugin()}; the spectral form is computed
#' by \code{.PrattJointSpectrum()} and the tails by \code{.PrattSaddleTail()}.
#' The reference is not recentered to remove its order-\eqn{N^{-1}} null mean.
#'
#' @param y Phenotype (length \eqn{n} numeric vector).
#' @param g Genotype (length \eqn{n} numeric vector).
#' @param e Environment (length \eqn{n} numeric vector).
#' @param row_index Row of \eqn{(G, E, H)} to test.
#' @param results Optional output of \code{PrattIndex(y, g, e)}; computed when
#'   \code{NULL}.
#' @param kappa Optional override for the observed statistic; defaults to
#'   \code{results$kappa[row_index]}.
#' @param eps_t Fractional contraction of finite saddle-search endpoints.
#' @param w_floor Threshold on \eqn{|w|} and \eqn{|u|} below which a centered
#'   Gaussian fallback is used.
#' @return Named list with \code{pval} (equal-tail two-sided),
#'   \code{log10pval}, \code{p_upper}, \code{p_lower}, saddle diagnostics
#'   (\code{t_hat}, \code{K_t_hat}, \code{Kpp_t_hat}), the spectral
#'   coefficients \code{alpha} and \code{nu_sq}, the reference \code{mean} and
#'   \code{var}, the plug-in \code{c_0}, \code{var_y}, and \code{xi}, and
#'   \code{method_used}.
#' @keywords internal
.PrattSaddleJoint <- function(
    y,
    g,
    e,
    row_index,
    results = NULL,
    kappa = NULL,
    eps_t = 1e-6,
    w_floor = 1e-2
) {
  if (is.null(results)) {
    results <- PrattIndex(y = y, g = g, e = e)
  }
  if (is.null(kappa)) {
    kappa <- as.numeric(results$kappa[row_index])
  }

  plugin <- .PrattJointPlugin(
    y = y,
    g = g,
    e = e,
    results = results,
    row_index = row_index
  )
  spectrum <- .PrattJointSpectrum(
    c_0 = plugin$c_0,
    var_y = plugin$var_y,
    xi = plugin$xi,
    n = plugin$n,
    include_ds = plugin$include_ds
  )
  tail <- .PrattSaddleTail(
    x = kappa,
    alpha = spectrum$alpha,
    nu_sq = spectrum$nu_sq,
    eps_t = eps_t,
    w_floor = w_floor
  )

  out <- c(
    tail[c("pval", "log10pval", "p_upper", "p_lower", "t_hat", "K_t_hat", "Kpp_t_hat")],
    list(
      alpha = spectrum$alpha,
      nu_sq = spectrum$nu_sq,
      mean = spectrum$mean,
      var = spectrum$var,
      c_0 = plugin$c_0,
      var_y = plugin$var_y,
      xi = plugin$xi,
      method_used = tail$method_used
    )
  )
  return(out)
}


#' Saddlepoint p-value for the Pratt index of \eqn{H = G \cdot E}
#'
#' H-row wrapper for \code{.PrattSaddleJoint()}: Lugannani--Rice saddlepoint
#' approximation to the null distribution of \eqn{\hat{\kappa}_{H}} under
#' \eqn{H_{0}: \beta_{H} = 0} with \eqn{(\beta_{G}, \beta_{E})} unrestricted,
#' using the joint Gaussian Taylor reference in
#' \eqn{(\hat{\beta}_H, \widehat{\mathrm{Cov}}(Y, H), \hat{s}_Y^{2})}.
#'
#' @param y Phenotype (length \eqn{n} numeric vector).
#' @param g Genotype (length \eqn{n} numeric vector).
#' @param e Environment (length \eqn{n} numeric vector).
#' @param results Optional output of \code{PrattIndex(y, g, e)}.
#' @param kappa_h Optional override for the observed test statistic;
#'   defaults to \code{as.numeric(results$kappa[3])}.
#' @param eps_t Fractional contraction of the saddle-search interval to
#'   keep it strictly inside the CGF's convergence radius.
#' @param w_floor Threshold on \eqn{|w|} below which the Lugannani--Rice
#'   formula is replaced by a Gaussian-tail fallback (avoids \eqn{0/0} in
#'   \eqn{1/w - 1/u}).
#' @return Named list as returned by \code{.PrattSaddleJoint()}.
#' @keywords internal
.PrattSaddleH <- function(
    y,
    g,
    e,
    results = NULL,
    kappa_h = NULL,
    eps_t = 1e-6,
    w_floor = 1e-2
) {
  if (missing(y) || missing(g) || missing(e) || is.list(y)) {
    stop(
      paste(
        "The joint saddlepoint reference requires individual-level y, g, and e.",
        "Use .PrattSaddleQuadratic(results, row_index = 3L) for the legacy",
        "frozen-Sigma reference."
      ),
      call. = FALSE
    )
  }
  out <- .PrattSaddleJoint(
    y = y,
    g = g,
    e = e,
    row_index = 3L,
    results = results,
    kappa = kappa_h,
    eps_t = eps_t,
    w_floor = w_floor
  )
  return(out)
}


#' Null coefficients for one omitted Pratt-test row
#'
#' Projects the full joint-model coefficient of one predictor onto the
#' remaining predictors, producing the population reduced-model coefficients
#' under \eqn{H_0: \beta_j = 0}.
#'
#' @param beta_vec Length-three joint-model coefficient vector.
#' @param cov_xx Covariance matrix of \eqn{(G,E,H)}.
#' @param row_index Index of the omitted row.
#' @return Length-three coefficient vector with \code{row_index} set to zero.
#' @keywords internal
.PrattRowNullBeta <- function(beta_vec, cov_xx, row_index) {
  keep <- setdiff(seq_along(beta_vec), row_index)
  beta_null <- beta_vec
  beta_null[row_index] <- 0
  projection <- solve(
    cov_xx[keep, keep, drop = FALSE],
    cov_xx[keep, row_index]
  )
  beta_null[keep] <- beta_vec[keep] + as.numeric(projection * beta_vec[row_index])
  return(beta_null)
}


#' Frozen-\eqn{\Sigma} saddlepoint p-value for a Pratt index row
#'
#' Under the row-specific null, \eqn{\hat{\kappa}_j} is represented as a
#' linear-plus-quadratic form in the asymptotic Gaussian joint-model
#' coefficient error, with the predictor covariance and outcome variance held
#' fixed at their plug-in values. This coefficient-only reference omits the
#' \eqn{O_p(N^{-1/2})} variability of \eqn{\widehat{\mathrm{Cov}}(Y, X_j)}
#' driven by nonzero main effects, so it matches the correct singular limit
#' at \eqn{c_0 = 0} only at the global null. For the H row the weights and
#' noncentrality parameters are
#' \deqn{\alpha_{\pm} = \frac{\hat{\sigma}^{2}_{\mathrm{resid}}}{2 N \hat{\sigma}^{2}_{Y}}\bigl(1 \pm r\bigr),
#'       \quad \nu_{\pm}^{2} = \frac{c_{0}^{2}\,\hat{\sigma}^{2}_{\mathrm{resid}}}{2 N \hat{\sigma}^{4}_{Y}\,\hat{\sigma}_{H \mid GE}}\bigl(1 \pm 1/r\bigr),
#'       \quad r = \sqrt{\hat{\sigma}_{HH}/\hat{\sigma}_{H \mid GE}}.}
#' The summary-statistic test (\code{PrattTestSS()}) uses this reference
#' because it lacks the fourth moments needed to estimate the joint
#' influence-function covariance. Individual-level tests use
#' \code{.PrattSaddleJoint()}. The CGF is evaluated after whitening and
#' spectral decomposition by \code{.PrattSaddleTail()}.
#'
#' @param results Output of \code{PrattIndex(y, g, e)} or a summary-statistic
#'   stand-in with \code{beta}, \code{kappa}, \code{cov_xx},
#'   \code{cov_xx_inv}, \code{var_resid}, \code{var_y}, and \code{n}.
#' @param row_index Row of \eqn{(G,E,H)} to test.
#' @param kappa Optional observed \eqn{\hat{\kappa}_j}; defaults to
#'   \code{results$kappa[row_index]}.
#' @param eps_t Fractional contraction of finite saddle-search endpoints.
#' @param w_floor Threshold on \eqn{|w|} and \eqn{|u|} below which a Gaussian
#'   fallback is used.
#' @return Named list with \code{pval}, \code{p_upper}, \code{p_lower}, saddle
#'   diagnostics, eigenvalue coefficients, the row-specific \code{c_0}, and
#'   \code{method_used}.
#' @keywords internal
.PrattSaddleQuadratic <- function(
    results,
    row_index,
    kappa = NULL,
    eps_t = 1e-6,
    w_floor = 1e-2
) {
  if (is.null(kappa)) {
    kappa <- as.numeric(results$kappa[row_index])
  }

  beta_vec <- as.numeric(results$beta)
  cov_xx <- results$cov_xx
  cov_xx_inv <- results$cov_xx_inv
  var_resid <- as.numeric(results$var_resid)
  var_y <- as.numeric(results$var_y)
  n <- as.numeric(results$n)

  # Estimate c_0 using the model that omits X_j.
  beta_null <- .PrattRowNullBeta(
    beta_vec = beta_vec,
    cov_xx = cov_xx,
    row_index = row_index
  )
  c_0 <- as.numeric(cov_xx[row_index, , drop = FALSE] %*% beta_null)

  omega <- (var_resid / n) * cov_xx_inv
  chol_omega <- chol(omega)
  omega_sqrt <- t(chol_omega)

  # Eigenvalue scalings alpha and squared linear projections nu^2.
  unit_row <- rep(0, length(beta_vec))
  unit_row[row_index] <- 1
  linear_coef <- (c_0 / var_y) * unit_row
  quad_coef <- (
    outer(unit_row, cov_xx[row_index, ]) +
      outer(cov_xx[row_index, ], unit_row)
  ) / (2 * var_y)

  quad_white <- t(omega_sqrt) %*% quad_coef %*% omega_sqrt
  eig <- eigen(quad_white, symmetric = TRUE)
  alpha <- as.numeric(eig$values)
  nu <- as.numeric(t(eig$vectors) %*% t(omega_sqrt) %*% linear_coef)

  # Numerical floor for nu^2 (rank-one limit makes a projection vanish, but
  # plug-in noise can produce a tiny negative).
  nu_sq <- pmax(0, nu^2)

  tail <- .PrattSaddleTail(
    x = kappa,
    alpha = alpha,
    nu_sq = nu_sq,
    eps_t = eps_t,
    w_floor = w_floor
  )

  out <- c(
    tail[c("pval", "log10pval", "p_upper", "p_lower", "t_hat", "K_t_hat", "Kpp_t_hat")],
    list(
      alpha = alpha,
      nu_sq = nu_sq,
      c_0 = c_0,
      method_used = tail$method_used
    )
  )
  return(out)
}


# ------------------------------------------------------------------------------


#' Pratt Influence Function Test
#'
#' Computes per-row inference as in \code{\link{PrattTest}}.
#' When \code{method = "Saddle"},
#' all rows use row-specific Lugannani--Rice saddlepoint \eqn{p}-values from
#' the joint Gaussian Taylor reference in
#' \eqn{(\hat{\beta}_j, \widehat{\mathrm{Cov}}(Y, X_j), \hat{s}_Y^{2})}, with
#' \eqn{c_0} and the joint influence-function covariance estimated under the
#' reduced model \eqn{\beta_j = 0} and the observed outcome variance (see
#' \code{.PrattSaddleJoint()}). No independence of \eqn{G} and \eqn{E} is
#' assumed. The two-sided \eqn{p}-value is twice the smaller fitted tail.
#' The effect estimate, influence-function standard error, and Wald statistic
#' are the same for all inference methods.
#'
#' @param y (n x 1) numeric vector. Phenotype.
#' @param g (n x 1) numeric vector. Genotype.
#' @param e (n x 1) numeric vector. Environment.
#' @param method Either \dQuote{Wald} (default; chi-square Wald via the
#'   IF SE), \dQuote{Saddle} (Lugannani--Rice saddlepoint applied to all rows),
#'   or \dQuote{Both} (Wald in \code{pval}; saddlepoint in \code{pval_saddle}).
#' @return Data.frame of results with columns \code{term}, \code{method},
#'   \code{kappa}, \code{se}, \code{chisq}, \code{pval}, \code{log10pval}, and
#'   (when \code{method = "Both"}) \code{pval_saddle}, \code{log10pval_saddle}.
#' @export
PrattIFTest <- function(y, g, e, method = c("Wald", "Saddle", "Both")) {
  method <- match.arg(method)

  # Pratt components.
  results <- PrattIndex(y = y, g = g, e = e)

  # Influence function (always retained as the reported standard error).
  psi <- PrattInfluenceCpp(y = y, g = g, e = e)

  n <- nrow(psi)
  var_kappa_if <- colSums(psi^2) / (n^2)
  se <- sqrt(var_kappa_if)

  out <- data.frame(
    term = c("G", "E", "H"),
    method = c("Wald", "Wald", "Wald"),
    kappa = as.numeric(results$kappa),
    se = as.numeric(se),
    stringsAsFactors = FALSE
  )

  out$chisq <- (out$kappa / out$se)^2
  out$pval <- stats::pchisq(q = out$chisq, df = 1, lower.tail = FALSE)
  out$log10pval <- log(out$pval) / log(10)

  # Degenerate variance: if se is 0 or non-finite, p-value is undefined.
  bad <- (!is.finite(out$se)) | (out$se == 0)
  out$chisq[bad] <- NA_real_
  out$pval[bad] <- NA_real_
  out$log10pval[bad] <- NA_real_

  if (method == "Both") {
    out$pval_saddle <- NA_real_
    out$log10pval_saddle <- NA_real_
  }

  if (method %in% c("Saddle", "Both")) {
    for (row_index in seq_len(nrow(out))) {
      saddle <- .PrattSaddleJoint(
        y = y,
        g = g,
        e = e,
        row_index = row_index,
        results = results
      )
      if (method == "Saddle") {
        out$method[row_index] <- "Saddle"
        out$pval[row_index] <- saddle$pval
        out$log10pval[row_index] <- saddle$log10pval
      } else {
        out$pval_saddle[row_index] <- saddle$pval
        out$log10pval_saddle[row_index] <- saddle$log10pval
      }
    }
    # chisq column is preserved as the IF Wald reference; pval comes from
    # the saddlepoint when method = "Saddle". Decoupling kappa/SE from pval
    # is intentional.
  }

  return(out)
}


# ------------------------------------------------------------------------------


#' Resolve genotype moments from summary-stat inputs
#'
#' Helper used by summary-statistic functions to resolve \code{mu_g} and
#' \code{var_g} either from \code{maf} (assuming additive coding 0, 1, 2) or
#' directly from user-provided moments.
#'
#' @param maf Minor allele frequency of G (additive coding 0, 1, 2 assumed).
#' @param mu_g Marginal mean of G under additive coding (0, 1, 2 assumed).
#' @param var_g Marginal variance of G under additive coding (0, 1, 2 assumed).
#' @return List with \code{mu_g} and \code{var_g}.
#' @keywords internal
.ResolveGMoments <- function(maf = NULL, mu_g = NULL, var_g = NULL) {
  if (!is.null(maf)) {
    if (!is.null(mu_g) || !is.null(var_g)) {
      stop("Provide either maf, or mu_g and var_g (not both).")
    }
    if (length(maf) != 1L || !is.numeric(maf) || !is.finite(maf) ||
        maf <= 0 || maf >= 1) {
      stop("maf must be one finite number strictly between 0 and 1.")
    }
    mu_g_out <- 2 * maf
    var_g_out <- 2 * maf * (1 - maf)
    return(list(mu_g = mu_g_out, var_g = var_g_out))
  }

  if (is.null(mu_g) || is.null(var_g)) {
    stop("Must provide either maf, or both mu_g and var_g.")
  }

  if (length(mu_g) != 1L || !is.numeric(mu_g) || !is.finite(mu_g)) {
    stop("mu_g must be one finite number.")
  }
  if (length(var_g) != 1L || !is.numeric(var_g) || !is.finite(var_g) ||
      var_g <= 0) {
    stop("var_g must be one finite positive number.")
  }

  return(list(mu_g = mu_g, var_g = var_g))
}


#' Moments and deltas for Pratt tests under \eqn{G \perp E}
#'
#' Reconstructs the third-order covariance of \eqn{(G,E,H)}, joint-model
#' Pratt indices \eqn{(\kappa_G,\kappa_E,\kappa_H)}, and delta-method SEs using
#' the same population-moment approximation as \code{PrattTestSS}. Plug-in
#' moments and \eqn{N} are threaded into the saddlepoint helpers via a minimal
#' stand-in object when \code{method = "Saddle"} from summary statistics.
#'
#' @param n Sample size.
#' @param bg,be,bh Joint OLS slopes for centered \eqn{G}, \eqn{E}, \eqn{H=G\cdot E}.
#' @param var_y Marginal phenotype variance \eqn{\sigma_Y^2}.
#' @param mu_g Mean of \eqn{G} under additive coding.
#' @param sigma_gg Variance of \eqn{G} under additive coding.
#' @param mean_e,var_e Mean and variance of \eqn{E}.
#' @return Named list suitable for assembling \code{.PrattSaddleQuadratic} inputs and
#'   Wald variances (\code{kappa}, \code{sigma_xx}, etc.).
#' @keywords internal
.PrattSSMomentsIndep <- function(n, bg, be, bh, var_y, mu_g, sigma_gg, mean_e, var_e) {

  scalar_input_list <- list(
    n = n, bg = bg, be = be, bh = bh, var_y = var_y,
    mu_g = mu_g, sigma_gg = sigma_gg, mean_e = mean_e, var_e = var_e
  )
  valid_scalars <- vapply(
    scalar_input_list,
    function(x) is.numeric(x) && length(x) == 1L,
    logical(1)
  )
  if (!all(valid_scalars)) {
    stop("All summary-statistic inputs must be numeric scalars.", call. = FALSE)
  }
  scalar_inputs <- unlist(scalar_input_list, use.names = TRUE)
  if (any(!is.finite(scalar_inputs))) {
    stop("All summary-statistic inputs must be finite.", call. = FALSE)
  }
  if (length(n) != 1L || n <= 4 || n != floor(n)) {
    stop("n must be an integer greater than 4.", call. = FALSE)
  }
  if (var_y <= 0 || sigma_gg <= 0 || var_e <= 0) {
    stop("var_y, the genotype variance, and var_e must be positive.", call. = FALSE)
  }

  sigma_ge <- 0
  sigma_ee <- var_e
  mu_e_val <- mean_e
  sigma_gh <- sigma_gg * mu_e_val
  sigma_eh <- sigma_ee * mu_g
  sigma_hh <- sigma_gg * sigma_ee + sigma_ee * (mu_g^2) + sigma_gg * (mu_e_val^2)

  sigma_xx <- matrix(c(
    sigma_gg, sigma_ge, sigma_gh,
    sigma_ge, sigma_ee, sigma_eh,
    sigma_gh, sigma_eh, sigma_hh
  ), 3L, 3L)

  beta_vec <- c(bg, be, bh)
  cov_yx <- as.numeric(sigma_xx %*% beta_vec)

  # Pratt indices κ_j = β_j * cov(Y,X_j) / var(Y)
  kappa_vals <- (beta_vec * cov_yx) / var_y

  explained_var <- as.numeric(t(beta_vec) %*% sigma_xx %*% beta_vec)
  var_resid <- var_y - explained_var
  variance_tol <- sqrt(.Machine$double.eps) * max(1, var_y, explained_var)
  if (var_resid <= variance_tol) {
    stop(
      "The supplied coefficients and predictor moments imply non-positive residual variance.",
      call. = FALSE
    )
  }

  sigma_xx_inv <- solve(sigma_xx)
  var_beta_mat <- (var_resid / n) * sigma_xx_inv

  grad_kappa <- matrix(0, 3L, 3L)
  for (j in 1:3) {
    term <- rep(0, 3)
    term[j] <- cov_yx[j]
    term <- term + beta_vec[j] * sigma_xx[j, ]
    grad_kappa[, j] <- term / var_y
  }

  var_kappa <- numeric(3L)
  for (j in 1:3) {
    var_kappa[j] <- as.numeric(t(grad_kappa[, j]) %*% var_beta_mat %*% grad_kappa[, j])
  }

  bg_null <- bg + mu_e_val * bh
  be_null <- be + mu_g * bh

  saddle_stub <- list(
    beta = beta_vec,
    cov_xx = sigma_xx,
    cov_xx_inv = sigma_xx_inv,
    var_resid = var_resid,
    var_y = var_y,
    beta_null = c(bg_null, be_null),
    n = as.numeric(n),
    kappa = kappa_vals
  )

  return(list(saddle_stub = saddle_stub, var_kappa = var_kappa, kappa_vals = kappa_vals))
}


#' Pratt test from summary statistics
#'
#' Assuming \eqn{G \perp E}, rebuilds covariance among \eqn{(G,E,H)},
#' joint Pratt indices \eqn{(\kappa_G,\kappa_E,\kappa_H)}, and delta-method Wald
#' standard errors analogous to influence-function summaries from individual-level data.
#'
#' With \code{method = "Wald"}, all rows use delta-method Wald chi-square
#' \eqn{p}-values. With \code{method = "Saddle"}, all rows keep the same
#' \code{kappa}, \code{se}, and \code{chisq} columns, but replace \code{pval}
#' with row-specific Lugannani--Rice saddlepoint \eqn{p}-values computed from
#' the same summary-statistic moment reconstruction.
#'
#' The summary-statistic saddlepoint uses the frozen-\eqn{\Sigma},
#' coefficient-only reference (\code{.PrattSaddleQuadratic()}), because the
#' joint influence-function covariance used by \code{PrattTest()} requires
#' fourth moments that summary statistics do not provide. This reference
#' omits the variability of \eqn{\widehat{\mathrm{Cov}}(Y, X_j)} driven by
#' nonzero main effects, so it can be miscalibrated near \eqn{c_0 = 0} when
#' main effects are present.
#'
#' @param n Sample size.
#' @param bg Coefficient of G from the joint model Y ~ G + E + H.
#' @param be Coefficient of E from the joint model Y ~ G + E + H.
#' @param bh Coefficient of H (interaction) from the joint model Y ~ G + E + H.
#' @param var_y Marginal variance of the phenotype Y.
#' @param maf Minor allele frequency of G (additive coding 0, 1, 2 assumed).
#'   Provide either \code{maf} or \code{mu_g} and \code{var_g}.
#' @param mu_g Marginal mean of G under additive coding (0, 1, 2 assumed).
#'   Provide either \code{maf} or \code{mu_g} and \code{var_g}.
#' @param var_g Marginal variance of G under additive coding (0, 1, 2 assumed).
#'   Provide either \code{maf} or \code{mu_g} and \code{var_g}.
#' @param mean_e Marginal mean of E.
#' @param var_e Marginal variance of E.
#' @param method Either \dQuote{Wald}, \dQuote{Saddle}, or \dQuote{Both}
#'   (Wald in \code{pval}; saddlepoint in \code{pval_saddle} when \code{Both}).
#'
#' @return Data.frame with \code{term} (G, E, H), \code{method}, \code{kappa}, \code{se},
#'   \code{chisq}, \code{pval}, and \code{log10pval}. With
#'   \code{method = "Both"}, the result also contains \code{pval_saddle} and
#'   \code{log10pval_saddle}; \code{pval} remains the Wald p-value.
#' @export
PrattTestSS <- function(
    n,
    bg,
    be,
    bh,
    var_y,
    maf = NULL,
    mu_g = NULL,
    var_g = NULL,
    mean_e,
    var_e,
    method = c("Wald", "Saddle", "Both")
) {

  # 1. Inference mode: Wald chi-square everywhere vs row-specific saddlepoint p-values.
  method <- match.arg(method)

  # 2. Genotype summaries: μ_G and σ²_G from MAF or direct inputs (additive 0/1/2).
  gm <- .ResolveGMoments(maf = maf, mu_g = mu_g, var_g = var_g)

  # 3. Under G ⊥ E, build Σ_xx for (G,E,H), fitted κ, δ-method Var(κ), and a list
  # that mirrors PrattIndex(...) fields so .PrattSaddleQuadratic can evaluate the
  # frozen-Sigma CGF (the joint reference needs individual-level data).
  ss <- .PrattSSMomentsIndep(
    n = n,
    bg = bg,
    be = be,
    bh = bh,
    var_y = var_y,
    mu_g = gm$mu_g,
    sigma_gg = gm$var_g,
    mean_e = mean_e,
    var_e = var_e
  )

  # 4. Delta-method SEs → standard Wald statistic (κ/SE)² and two-sided χ²₁ p-values.
  se <- sqrt(ss$var_kappa)

  out <- data.frame(
    term = c("G", "E", "H"),
    method = rep("Wald", 3L),
    kappa = as.numeric(ss$kappa_vals),
    se = se,
    stringsAsFactors = FALSE
  )
  out$chisq <- (out$kappa / out$se)^2
  out$pval <- stats::pchisq(q = out$chisq, df = 1L, lower.tail = FALSE)
  out$log10pval <- log(out$pval) / log(10)

  # 5. If Var(κ) is zero or unstable, Wald ratio and p-value are undefined.
  bad <- (!is.finite(out$se)) | (out$se == 0)
  out$chisq[bad] <- NA_real_
  out$pval[bad] <- NA_real_
  out$log10pval[bad] <- NA_real_

  if (method == "Both") {
    out$pval_saddle <- NA_real_
    out$log10pval_saddle <- NA_real_
  }

  # 6. Optional all-row saddlepoint p-values (kappa, SE, and chisq unchanged).
  if (method %in% c("Saddle", "Both")) {
    for (row_index in seq_len(nrow(out))) {
      sad <- .PrattSaddleQuadratic(
        results = ss$saddle_stub,
        row_index = row_index
      )
      if (method == "Saddle") {
        out$method[row_index] <- "Saddle"
        out$pval[row_index] <- sad$pval
        out$log10pval[row_index] <- sad$log10pval
      } else {
        out$pval_saddle[row_index] <- sad$pval
        out$log10pval_saddle[row_index] <- sad$log10pval
      }
    }
  }

  return(out)
}
