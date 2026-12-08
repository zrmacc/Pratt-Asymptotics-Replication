# Shared distribution and reference-law calculations.

#' 95% Dvoretzky-Kiefer-Wolfowitz simultaneous CDF band half-width.
#'
#' @param n Number of complete-data replicates.
#' @param alpha Band error probability (default 0.05).
#' @return Numeric bound.
MsDkwBound <- function(n, alpha = 0.05) {
  n <- as.numeric(n)
  alpha <- as.numeric(alpha)
  if (!is.finite(n) || n <= 0) {
    stop("n must be a positive finite number")
  }
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must lie in (0, 1)")
  }
  out <- sqrt(log(2 / alpha) / (2 * n))
  return(out)
}

#' One-sample Kolmogorov distance using both sides of each ECDF jump.
#'
#' @param x Observed statistics.
#' @param f_ref Function returning F_ref at numeric points, or a numeric
#'   vector of F_ref values already aligned with sorted(x).
#' @return List with d_plus, d_minus, d, n.
MsKolmogorovDistance <- function(x, f_ref) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 1L) {
    stop("Kolmogorov distance requires at least one finite observation.")
  }
  ord <- order(x)
  x_sorted <- x[ord]
  if (is.function(f_ref)) {
    f_vals <- as.numeric(f_ref(x_sorted))
  } else {
    f_vals <- as.numeric(f_ref)
    if (length(f_vals) != n) {
      stop("f_ref vector must match the number of finite observations.")
    }
    f_vals <- f_vals[ord]
  }
  if (any(!is.finite(f_vals))) {
    stop("Reference CDF contains non-finite values.")
  }
  i <- seq_len(n)
  d_plus <- max(i / n - f_vals)
  d_minus <- max(f_vals - (i - 1) / n)
  out <- list(
    d_plus = as.numeric(d_plus),
    d_minus = as.numeric(d_minus),
    d = as.numeric(max(d_plus, d_minus)),
    n = as.integer(n)
  )
  return(out)
}

#' Analytic cumulants of a weighted sum of independent central chi-square_1.
#'
#' @param lambda Numeric weights.
#' @return List with kappa_1 through kappa_4.
MsWeightedChiSquareCumulants <- function(lambda) {
  lambda <- as.numeric(lambda)
  lambda <- lambda[is.finite(lambda)]
  out <- list(
    kappa_1 = sum(lambda),
    kappa_2 = 2 * sum(lambda^2),
    kappa_3 = 8 * sum(lambda^3),
    kappa_4 = 48 * sum(lambda^4)
  )
  return(out)
}

#' Skewness and excess kurtosis from the first four cumulants.
#'
#' @param kappa_1 Mean.
#' @param kappa_2 Variance.
#' @param kappa_3 Third cumulant.
#' @param kappa_4 Fourth cumulant.
#' @return List with mean, variance, skewness, excess_kurtosis.
MsMomentsFromCumulants <- function(
    kappa_1,
    kappa_2,
    kappa_3,
    kappa_4
) {
  var <- as.numeric(kappa_2)
  out <- list(
    mean = as.numeric(kappa_1),
    variance = var,
    skewness = if (is.finite(var) && var > 0) {
      as.numeric(kappa_3) / (var^1.5)
    } else {
      NA_real_
    },
    excess_kurtosis = if (is.finite(var) && var > 0) {
      as.numeric(kappa_4) / (var^2)
    } else {
      NA_real_
    }
  )
  return(out)
}

#' Empirical mean, variance, skewness, and excess kurtosis.
#'
#' Central moments use the divisor n (population-style), matching the
#' theoretical comparison rather than unbiased sample moments.
#'
#' @param x Numeric sample.
#' @return List with n, mean, variance, skewness, excess_kurtosis.
MsEmpiricalMoments <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 1L) {
    stop("Empirical moments require at least one finite observation.")
  }
  mu <- mean(x)
  c2 <- mean((x - mu)^2)
  c3 <- mean((x - mu)^3)
  c4 <- mean((x - mu)^4)
  out <- list(
    n = as.integer(n),
    mean = mu,
    variance = c2,
    skewness = if (c2 > 0) c3 / (c2^1.5) else NA_real_,
    excess_kurtosis = if (c2 > 0) c4 / (c2^2) - 3 else NA_real_
  )
  return(out)
}

#' Cumulants of T_N from the Proposition 3 cumulant-generating function.
#'
#' @param alpha Length-2 quadratic coefficients.
#' @param nu_sq Length-2 squared linear coefficients.
#' @return List with kappa_1 through kappa_4.
MsTnCumulantsFromCgf <- function(alpha, nu_sq) {
  alpha <- as.numeric(alpha)
  nu_sq <- as.numeric(nu_sq)
  if (length(alpha) != 2L || length(nu_sq) != 2L) {
    stop("alpha and nu_sq must have length 2")
  }
  kappa_1 <- sum(alpha)
  kappa_2 <- 2 * sum(alpha^2) + sum(nu_sq)
  kappa_3 <- 0
  kappa_4 <- 0
  for (i in seq_along(alpha)) {
    a <- alpha[[i]]
    v <- nu_sq[[i]]
    if (abs(a) <= 1e-15) {
      next
    }
    delta <- v / (4 * a^2)
    kappa_3 <- kappa_3 + 8 * a^3 * (1 + 3 * delta)
    kappa_4 <- kappa_4 + 48 * a^4 * (1 + 4 * delta)
  }
  out <- list(
    kappa_1 = kappa_1,
    kappa_2 = kappa_2,
    kappa_3 = kappa_3,
    kappa_4 = kappa_4
  )
  return(out)
}

#' Cumulants of T_N from the completed-square noncentral chi-square form.
#'
#' @param alpha Length-2 quadratic coefficients.
#' @param nu Length-2 linear coefficients.
#' @return List with kappa_1 through kappa_4.
MsTnCumulantsFromCompleteSquare <- function(alpha, nu) {
  alpha <- as.numeric(alpha)
  nu <- as.numeric(nu)
  if (length(alpha) != length(nu)) {
    stop("alpha and nu must have the same length")
  }
  cs <- MsCompleteSquare(alpha = alpha, nu = nu)
  kappa_1 <- cs$shift
  kappa_2 <- cs$sigma^2
  kappa_3 <- 0
  kappa_4 <- 0
  if (length(cs$lambda) > 0L) {
    for (j in seq_along(cs$lambda)) {
      lam <- cs$lambda[[j]]
      delta <- cs$delta[[j]]
      kappa_1 <- kappa_1 + lam * (1 + delta)
      kappa_2 <- kappa_2 + 2 * lam^2 * (1 + 2 * delta)
      kappa_3 <- kappa_3 + 8 * lam^3 * (1 + 3 * delta)
      kappa_4 <- kappa_4 + 48 * lam^4 * (1 + 4 * delta)
    }
  }
  out <- list(
    kappa_1 = kappa_1,
    kappa_2 = kappa_2,
    kappa_3 = kappa_3,
    kappa_4 = kappa_4
  )
  return(out)
}

#' Affine display standardization using population T_N moments.
#'
#' @param x Numeric values on the original scale.
#' @param mean_tn Population mean of T_N.
#' @param sd_tn Population SD of T_N.
#' @return Numeric standardized values.
MsStandardizeTn <- function(x, mean_tn, sd_tn) {
  sd_tn <- as.numeric(sd_tn)
  if (!is.finite(sd_tn) || sd_tn <= 0) {
    stop("sd_tn must be a positive finite number")
  }
  out <- (as.numeric(x) - as.numeric(mean_tn)) / sd_tn
  return(out)
}

#' Try Davies, then Imhof, for one lower-tail quadratic-form CDF value.
#'
#' @param q Query point.
#' @param lambda Weights.
#' @param h Multiplicities.
#' @param delta Noncentralities.
#' @param sigma Gaussian-component SD.
#' @param acc Requested accuracy.
#' @param lim Initial Davies integration limit.
#' @param lim_max Maximum Davies integration limit.
#' @return List with cdf, method, ifault, lim_used, acc.
MsQuadraticFormLowerCdf <- function(
    q,
    lambda,
    h = NULL,
    delta = NULL,
    sigma = 0,
    acc = 1e-6,
    lim = 10000L,
    lim_max = 1e6L
) {
  dav <- tryCatch(
    {
      MsDaviesP(
        q = q,
        lambda = lambda,
        h = h,
        delta = delta,
        sigma = sigma,
        acc = acc,
        lim = lim,
        lim_max = lim_max
      )
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (!is.null(dav) && is.finite(dav$Qq)) {
    cdf <- 1 - as.numeric(dav$Qq)
    cdf <- min(max(cdf, 0), 1)
    out <- list(
      cdf = cdf,
      method = "davies",
      ifault = dav$ifault,
      lim_used = dav$lim_used,
      acc = acc
    )
    return(out)
  }
  sigma <- as.numeric(sigma)
  if (is.finite(sigma) && abs(sigma) > 1e-15) {
    stop(
      "Davies failed at q=",
      q,
      " and Imhof cannot be used with a Gaussian component."
    )
  }
  lambda <- as.numeric(lambda)
  if (is.null(h)) {
    h <- rep(1, length(lambda))
  }
  if (is.null(delta)) {
    delta <- rep(0, length(lambda))
  }
  keep <- is.finite(lambda) & abs(lambda) > 1e-15
  ih <- tryCatch(
    {
      suppressWarnings(
        CompQuadForm::imhof(
          q = q,
          lambda = lambda[keep],
          h = h[keep],
          delta = delta[keep],
          epsabs = acc,
          epsrel = acc
        )
      )
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (is.null(ih) || !is.finite(ih$Qq)) {
    stop("Davies and Imhof both failed at q=", q, ".")
  }
  cdf <- 1 - as.numeric(ih$Qq)
  cdf <- min(max(cdf, 0), 1)
  out <- list(
    cdf = cdf,
    method = "imhof",
    ifault = NA_integer_,
    lim_used = NA_integer_,
    acc = acc
  )
  return(out)
}

#' Vectorized lower-tail quadratic-form CDF with fallback diagnostics.
#'
#' @inheritParams MsQuadraticFormLowerCdf
#' @param q Numeric query points.
#' @return Data frame with q, cdf, method, ifault, lim_used, acc.
MsQuadraticFormLowerCdfVec <- function(
    q,
    lambda,
    h = NULL,
    delta = NULL,
    sigma = 0,
    acc = 1e-6,
    lim = 10000L,
    lim_max = 1e6L
) {
  q <- as.numeric(q)
  n <- length(q)
  cdf <- rep(NA_real_, n)
  method <- rep(NA_character_, n)
  ifault <- rep(NA_integer_, n)
  lim_used <- rep(NA_integer_, n)
  for (i in seq_len(n)) {
    one <- MsQuadraticFormLowerCdf(
      q = q[[i]],
      lambda = lambda,
      h = h,
      delta = delta,
      sigma = sigma,
      acc = acc,
      lim = lim,
      lim_max = lim_max
    )
    cdf[[i]] <- one$cdf
    method[[i]] <- one$method
    ifault[[i]] <- as.integer(one$ifault)
    lim_used[[i]] <- as.integer(one$lim_used)
  }
  out <- data.frame(
    q = q,
    cdf = cdf,
    method = method,
    ifault = ifault,
    lim_used = lim_used,
    acc = acc,
    stringsAsFactors = FALSE
  )
  return(out)
}

#' Lower-tail CDF of a signed two-weight central chi-square mixture.
#'
#' The rank-one special case uses the analytic chi-square_1 CDF.
#'
#' @param q Query points.
#' @param lambda_pos Positive weight.
#' @param lambda_neg Negative weight.
#' @param acc Davies/Imhof accuracy for the two-weight case.
#' @return Data frame from MsQuadraticFormLowerCdfVec, or analytic equivalent.
MsSignedMixtureCdf <- function(
    q,
    lambda_pos,
    lambda_neg,
    acc = 1e-6
) {
  lambda_pos <- as.numeric(lambda_pos)[[1]]
  lambda_neg <- as.numeric(lambda_neg)[[1]]
  q <- as.numeric(q)
  if (abs(lambda_neg) <= 1e-12 && abs(lambda_pos - 1) <= 1e-10) {
    cdf <- stats::pchisq(q, df = 1, lower.tail = TRUE)
    cdf[!is.finite(q)] <- NA_real_
    out <- data.frame(
      q = q,
      cdf = pmin(pmax(cdf, 0), 1),
      method = "chisq",
      ifault = 0L,
      lim_used = NA_integer_,
      acc = acc,
      stringsAsFactors = FALSE
    )
    return(out)
  }
  out <- MsQuadraticFormLowerCdfVec(
    q = q,
    lambda = c(lambda_pos, lambda_neg),
    delta = c(0, 0),
    sigma = 0,
    acc = acc
  )
  return(out)
}

#' Quantile of a signed two-weight central chi-square mixture.
#'
#' @param p Lower-tail probability.
#' @param lambda_pos Positive weight.
#' @param lambda_neg Negative weight.
#' @return Numeric quantile.
MsSignedMixtureQuantile <- function(p, lambda_pos, lambda_neg) {
  lambda_pos <- as.numeric(lambda_pos)[[1]]
  lambda_neg <- as.numeric(lambda_neg)[[1]]
  if (abs(lambda_neg) <= 1e-12 && abs(lambda_pos - 1) <= 1e-10) {
    return(stats::qchisq(p, df = 1, lower.tail = TRUE))
  }
  out <- MsDaviesQuantile(
    p = p,
    lambda = c(lambda_pos, lambda_neg),
    delta = c(0, 0),
    sigma = 0
  )
  return(out)
}

#' Deterministic CDF evaluation grid.
#'
#' @param lower Lower endpoint.
#' @param upper Upper endpoint.
#' @param n_grid Number of points.
#' @return Numeric grid.
MsCdfGrid <- function(lower, upper, n_grid = 801L) {
  lower <- as.numeric(lower)
  upper <- as.numeric(upper)
  n_grid <- as.integer(n_grid)
  if (!is.finite(lower) || !is.finite(upper) || upper <= lower) {
    stop("CDF grid requires finite lower < upper")
  }
  if (n_grid < 11L) {
    stop("CDF grid requires at least 11 points")
  }
  out <- seq(lower, upper, length.out = n_grid)
  return(out)
}

#' Expand a quantile range by a fixed relative padding.
#'
#' @param lower Lower quantile.
#' @param upper Upper quantile.
#' @param pad Relative padding (default 0.05).
#' @return Numeric length-2 c(lower, upper).
MsExpandRange <- function(lower, upper, pad = 0.05) {
  lower <- as.numeric(lower)
  upper <- as.numeric(upper)
  width <- upper - lower
  if (!is.finite(width) || width <= 0) {
    width <- max(abs(c(lower, upper, 1)))
  }
  out <- c(lower - pad * width, upper + pad * width)
  return(out)
}

#' Check that a CDF vector is in [0,1], finite, and nondecreasing.
#'
#' @param cdf Numeric CDF values in grid order.
#' @param tol Nondecreasing tolerance.
#' @return Invisible TRUE, or stop.
MsValidateCdfGrid <- function(cdf, tol = 1e-10) {
  cdf <- as.numeric(cdf)
  if (any(!is.finite(cdf))) {
    stop("CDF grid contains missing or non-finite values.")
  }
  if (any(cdf < -tol | cdf > 1 + tol)) {
    stop("CDF grid values lie outside [0, 1].")
  }
  diffs <- diff(cdf)
  if (any(diffs < -tol)) {
    stop("CDF grid is not nondecreasing.")
  }
  return(invisible(TRUE))
}

#' Empirical step-function CDF restricted to a display interval.
#'
#' @param x Observations.
#' @param lower Display lower bound.
#' @param upper Display upper bound.
#' @return Data frame with x and F_emp.
MsEmpiricalStepCdf <- function(x, lower, upper) {
  x <- sort(as.numeric(x[is.finite(x)]))
  n <- length(x)
  if (n < 1L) {
    stop("Empirical CDF requires at least one finite observation.")
  }
  f <- seq_len(n) / n
  keep <- x >= lower & x <= upper
  if (!any(keep)) {
    keep <- c(1L, n)
    x_out <- x[keep]
    f_out <- f[keep]
  } else {
    x_out <- x[keep]
    f_out <- f[keep]
  }
  out <- data.frame(
    x = x_out,
    F_emp = f_out,
    stringsAsFactors = FALSE
  )
  return(out)
}

#' Population Corollary 1 weights for a strict-global-null design row.
#'
#' @param cell One-row design data frame.
#' @return List from MsPopulationMoments plus lambda_pos/lambda_neg aliases.
MsFigure4Population <- function(cell) {
  pop <- MsPopulationMoments(
    maf = cell$maf[[1]],
    mu_e = cell$mu_e[[1]],
    var_e = 1,
    standardize_g = as.logical(cell$standardize_g[[1]]),
    beta_g = cell$beta_g[[1]],
    beta_e = cell$beta_e[[1]],
    beta_h = cell$beta_h[[1]],
    var_resid = cell$var_resid[[1]]
  )
  lam <- MsStrictGlobalWeights(
    sig_hh = pop$var_h,
    inv_hh = pop$inv_hh
  )
  if (abs(lam$lambda_pos + lam$lambda_neg - 1) > 1e-10) {
    stop("Corollary 1 weights do not sum to 1.")
  }
  pop$lambda_pos <- lam$lambda_pos
  pop$lambda_neg <- lam$lambda_neg
  return(pop)
}

#' Population T_N coefficients for a Figure 5 saddlepoint-calibration cell.
#'
#' @param beta_e Environmental main effect.
#' @param n Sample size.
#' @return Named list of population parameters and T_N coefficients.
MsFigure5Population <- function(beta_e, n = 50000) {
  dgp <- MsSaddlepointCalibrationPopulation(
    beta_e = beta_e,
    n = n
  )
  pop <- MsPopulationMoments(
    maf = 0.1,
    mu_e = 0,
    var_e = 1,
    standardize_g = FALSE,
    beta_g = 0,
    beta_e = beta_e,
    beta_h = 0,
    var_resid = 1
  )
  coefs <- MsPopulationSaddleCoefs(pop, n = n)
  cgf <- MsTnCumulantsFromCgf(coefs$alpha, coefs$nu_sq)
  cs_cum <- MsTnCumulantsFromCompleteSquare(coefs$alpha, coefs$nu)
  mom <- MsMomentsFromCumulants(
    kappa_1 = cgf$kappa_1,
    kappa_2 = cgf$kappa_2,
    kappa_3 = cgf$kappa_3,
    kappa_4 = cgf$kappa_4
  )
  cs <- MsCompleteSquare(alpha = coefs$alpha, nu = coefs$nu)
  out <- list(
    beta_e = as.numeric(beta_e),
    n = as.numeric(n),
    maf = 0.1,
    mu_e = 0,
    var_e = 1,
    var_resid = 1,
    mu_g = pop$mu_g,
    var_g = pop$var_g,
    var_h = pop$var_h,
    sigma_y2 = pop$sigma_y2,
    sigma_eps2 = pop$var_resid,
    c_0 = pop$c0,
    r = coefs$r,
    q = dgp$q,
    sigma_h_given_ge = 1 / pop$inv_hh,
    sigma_hx = pop$Sigma[, 3],
    Sigma = pop$Sigma,
    alpha_pos = coefs$alpha[[1]],
    alpha_neg = coefs$alpha[[2]],
    nu_pos = coefs$nu[[1]],
    nu_neg = coefs$nu[[2]],
    nu_sq_pos = coefs$nu_sq[[1]],
    nu_sq_neg = coefs$nu_sq[[2]],
    mean_tn = mom$mean,
    var_tn = mom$variance,
    sd_tn = sqrt(mom$variance),
    skewness_tn = mom$skewness,
    excess_kurtosis_tn = mom$excess_kurtosis,
    cgf = cgf,
    complete_square_cumulants = cs_cum,
    complete_square = cs
  )
  return(out)
}

#' Lower-tail CDF of T_N using the completed-square Davies representation.
#'
#' @param q Query points on the T_N scale.
#' @param pop Output of MsFigure5Population.
#' @param acc Requested accuracy.
#' @return Data frame from MsQuadraticFormLowerCdfVec, shifted back to T_N.
MsTnCdf <- function(q, pop, acc = 1e-6) {
  q <- as.numeric(q)
  cs <- pop$complete_square
  raw <- MsQuadraticFormLowerCdfVec(
    q = q - cs$shift,
    lambda = cs$lambda,
    delta = cs$delta,
    sigma = cs$sigma,
    acc = acc
  )
  raw$q <- q
  return(raw)
}

#' Quantile of T_N from the completed-square Davies representation.
#'
#' @param p Lower-tail probability.
#' @param pop Output of MsFigure5Population.
#' @param acc Requested CDF accuracy.
#' @return Numeric quantile on the T_N scale.
MsTnQuantile <- function(p, pop, acc = 1e-6) {
  cs <- pop$complete_square
  q_cs <- MsDaviesQuantile(
    p = p,
    lambda = cs$lambda,
    delta = cs$delta,
    sigma = cs$sigma,
    acc = acc
  )
  return(q_cs + cs$shift)
}

#' Validate an optional --n filter against an allowed set.
#'
#' @param n Optional sample size (NULL skips).
#' @param allowed Allowed values.
#' @param context Error-message prefix.
#' @return Invisible NULL.
MsValidateAllowedN <- function(n, allowed, context) {
  if (is.null(n)) {
    return(invisible(NULL))
  }
  ok <- any(abs(as.numeric(n) - as.numeric(allowed)) < 1e-8)
  if (!isTRUE(ok)) {
    stop(
      context,
      " --n must be one of ",
      paste(format(allowed, scientific = FALSE, trim = TRUE), collapse = ", "),
      "; got ",
      n,
      "."
    )
  }
  return(invisible(NULL))
}

#' Restrict pooled rows to an exact allowed design set.
#'
#' @param data Pooled data frame.
#' @param allowed_ids Character vector of allowed design_id values.
#' @param drop_ids Optional IDs to drop silently (known excluded designs).
#' @param context Error-message prefix.
#' @return Filtered data frame.
MsRequireDesignIds <- function(
    data,
    allowed_ids,
    drop_ids = character(),
    context = "Campaign"
) {
  if ("design_id" %in% names(data) && length(drop_ids) > 0L) {
    data <- data[!data$design_id %in% drop_ids, , drop = FALSE]
  }
  found <- unique(as.character(data$design_id))
  extra <- setdiff(found, allowed_ids)
  if (length(extra) > 0L) {
    stop(
      context,
      " contains unexpected design_id values: ",
      paste(extra, collapse = ", ")
    )
  }
  missing <- setdiff(allowed_ids, found)
  if (length(found) < 1L) {
    stop(context, " has no rows after applying the design filter.")
  }
  attr(data, "missing_design_ids") <- missing
  return(data)
}

#' Require a minimum replicate count in every remaining cell.
#'
#' @param data Data frame with design_id and n.
#' @param target Minimum replicates per cell.
#' @param context Error-message prefix.
#' @return Invisible counts table.
MsRequireTargetReps <- function(data, target, context) {
  tab <- as.data.frame(
    table(design_id = data$design_id, n = data$n),
    stringsAsFactors = FALSE
  )
  names(tab)[names(tab) == "Freq"] <- "n_reps"
  tab <- tab[tab$n_reps > 0, , drop = FALSE]
  short <- tab[tab$n_reps < as.integer(target), , drop = FALSE]
  if (nrow(short) > 0L) {
    stop(
      context,
      " is below the required ",
      target,
      " replicates in: ",
      paste(
        sprintf("%s n=%s (%s)", short$design_id, short$n, short$n_reps),
        collapse = "; "
      )
    )
  }
  return(invisible(tab))
}

#' Descriptive facet labels for Figure 4 designs.
#'
#' @param design_id Character design identifiers.
#' @return Character labels.
MsFigure4FacetLabel <- function(design_id) {
  map <- c(
    strict_global_gwas = "GWAS-style signed mixture",
    strict_global_orthogonal = "Orthogonal chi-square special case"
  )
  x <- as.character(design_id)
  out <- unname(ifelse(x %in% names(map), map[x], gsub("_", " ", x)))
  return(out)
}

#' Facet labels for Figure 5 environmental main-effect values.
#'
#' @param beta_e Numeric environmental coefficients.
#' @param primary_beta_e Primary design value.
#' @return Character labels.
MsFigure5FacetLabel <- function(beta_e, primary_beta_e = 0.10) {
  beta_e <- as.numeric(beta_e)
  lab <- sprintf("Environmental main effect = %.2f", beta_e)
  lab[abs(beta_e - primary_beta_e) < 1e-12] <- sprintf(
    "Environmental main effect = %.2f (primary)",
    primary_beta_e
  )
  return(lab)
}

#' Format a Kolmogorov distance for on-plot annotation.
#'
#' Two significant digits, with no scientific notation.
#'
#' @param d Numeric Kolmogorov distances.
#' @return Character labels of the form "KS = 0.0041".
MsFormatKsLabel <- function(d) {
  d <- as.numeric(d)
  out <- vapply(
    d,
    function(x) {
      if (!is.finite(x)) {
        return("KS = NA")
      }
      pretty <- formatC(x, format = "g", digits = 2)
      return(paste0("KS = ", pretty))
    },
    character(1)
  )
  return(out)
}
