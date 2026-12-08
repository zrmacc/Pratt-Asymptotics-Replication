WaldIntervals <- function(estimate, influence) {
  half_width <- qnorm(0.975) * sqrt(colSums(influence^2)) / nrow(influence)
  cbind(estimate = estimate, lower = estimate - half_width, upper = estimate + half_width)
}

AnalyzeSpirometry <- function(path) {
  fev <- read.csv(path)
  stopifnot(nrow(fev) == 654L, all(c("id", "age", "fev", "sex") %in% names(fev)),
            !anyNA(fev[c("id", "age", "fev", "sex")]), !anyDuplicated(fev$id),
            setequal(fev$sex, c("female", "male")))
  n <- nrow(fev)
  fev$age_centered <- fev$age - mean(fev$age)
  fev$male <- as.integer(fev$sex == "male")
  fit <- lm(fev ~ age_centered * male, data = fev)
  predictors <- scale(model.matrix(fit)[, -1L], scale = FALSE)
  outcome <- fev$fev - mean(fev$fev)
  beta <- coef(fit)[-1L]
  sigma <- crossprod(predictors) / n
  gamma <- drop(crossprod(predictors, outcome)) / n
  variance <- mean(outcome^2)
  pratt <- beta * gamma / variance
  r_squared <- sum(pratt)
  stopifnot(isTRUE(all.equal(r_squared, summary(fit)$r.squared)))

  beta_fixed <- (predictors %*% solve(sigma)) * residuals(fit)
  gamma_if <- sweep(predictors * outcome, 2L, gamma, "-")
  pratt_fixed <- sweep(beta_fixed, 2L, gamma / variance, "*") +
    sweep(gamma_if, 2L, beta / variance, "*") -
    outer(outcome^2 - variance, pratt / variance)

  # Moving the age origin changes the sex coefficient and the marginal
  # covariance of the interaction. The two Pratt derivatives sum to zero.
  beta_centering <- outer(fev$age_centered, c(0, beta[3L], 0))
  pratt_centering <- outer(
    fev$age_centered,
    c(0, 1, -1) * beta[3L] * gamma[2L] / variance
  )
  beta_if <- beta_fixed + beta_centering

  # The Pratt intervals use denominator n - 1 for
  # fixed-origin scores. The normalized intervals differentiate empirical
  # moments with denominator n, including the same centering correction.
  pratt_if <- ((n - 1L) / n) * pratt_fixed + pratt_centering
  empirical_if <- pratt_fixed + pratt_centering
  share <- pratt / r_squared
  share_if <- (empirical_if - outer(rowSums(empirical_if), share)) / r_squared
  stopifnot(max(abs(rowSums(share_if))) < 1e-12)

  list(coefficient = WaldIntervals(beta, beta_if),
       pratt = WaldIntervals(pratt, pratt_if),
       normalized = WaldIntervals(share, share_if),
       r_squared = r_squared, mean_age = mean(fev$age), n = n)
}

SpirometryRows <- function(results) {
  format_cell <- function(interval) {
    sprintf("$%.3f$ $(%.3f, %.3f)$", interval[, 1L], interval[, 2L], interval[, 3L])
  }
  rows <- paste(
    c("Age", "Sex", "Age $\\times$ Sex"),
    format_cell(results$coefficient),
    format_cell(results$pratt),
    format_cell(results$normalized),
    sep = " & "
  )
  paste(rows, "\\\\")
}

CalibrationRows <- function(path) {
  quadrature <- read.csv(path)
  columns <- c("alpha", "population_exact", "population_saddle",
               "plugin_exact", "plugin_saddle")
  stopifnot(all(c("nodes", columns) %in% names(quadrature)))
  results <- quadrature[quadrature$nodes == 64L, columns]
  results <- results[order(results$alpha, decreasing = TRUE), ]
  stopifnot(identical(results$alpha, c(0.05, 0.01, 0.001)),
            all(is.finite(as.matrix(results))))
  # Use the display precision of the supplement, with no trailing zeros.
  format_rate <- function(x) format(signif(x, 3), scientific = FALSE, trim = TRUE)
  rows <- apply(results, 1L, function(row) {
    paste(vapply(row, format_rate, character(1)), collapse = " & ")
  })
  paste(rows, "\\\\")
}
