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
  pratt_centering <- outer(
    fev$age_centered,
    c(0, 1, -1) * beta[3L] * gamma[2L] / variance
  )

  # Use the same OLS standard errors and normal reference as the coefficient-Wald test.
  beta_se <- sqrt(diag(vcov(fit)))[-1L]
  half_width <- qnorm(0.975) * beta_se
  beta_ci <- cbind(estimate = beta, lower = beta - half_width, upper = beta + half_width)

  # The fixed-origin Pratt scores use covariance estimates with divisor n - 1.
  pratt_if <- ((n - 1L) / n) * pratt_fixed + pratt_centering
  se <- c("coefficient-Wald" = beta_se[[3L]],
          "Pratt-Wald" = sqrt(sum(pratt_if[, 3L]^2)) / n)
  statistic <- (c(beta[[3L]], pratt[[3L]]) / se)^2
  tests <- data.frame(se, statistic, p = pchisq(statistic, 1L, lower.tail = FALSE))

  models <- list(age = lm(fev ~ age_centered, data = fev),
                 sex = lm(fev ~ male, data = fev),
                 additive = lm(fev ~ age_centered + male, data = fev),
                 full = fit)
  model_r2 <- vapply(models, function(m) summary(m)$r.squared, numeric(1))
  # Each successive reduction in squared residuals uses the same participants.
  # Differentiating the ratio also accounts for estimating the total variance.
  increments <- function(first) {
    order <- c(first, "additive", "full")
    errors <- cbind(outcome^2, vapply(models[order], function(m) residuals(m)^2, numeric(n)))
    gain <- errors[, 1:3] - errors[, 2:4]
    delta <- diff(c(0, model_r2[order]))
    scores <- (gain - outer(outcome^2, delta)) / variance
    stopifnot(max(abs(colMeans(scores))) < 1e-10,
              abs(sum(delta) - r_squared) < 1e-10)
    out <- WaldIntervals(delta, scores)
    if (first == "sex") out <- out[c(2, 1, 3), ]
    rownames(out) <- names(beta)
    out
  }
  list(coefficient = beta_ci,
       pratt = WaldIntervals(pratt, pratt_if),
       normalized = pratt / r_squared, tests = tests, model_r2 = model_r2,
       age_first = increments("age"), sex_first = increments("sex"),
       r_squared = r_squared, mean_age = mean(fev$age), n = n)
}

RunSpirometry <- function(item) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) {
    stop("Usage: Rscript ", item, "/analyze.R [WORK_DIR [FEV_CSV]]", call. = FALSE)
  }
  work <- AnalysisDirectory(head(args, 1L))
  path <- if (length(args) == 2L) args[[2L]] else "https://hbiostat.org/data/repo/FEV.csv"
  estimates <- AnalyzeSpirometry(path)
  directory <- file.path(work, item)
  dir.create(directory, showWarnings = FALSE)
  saveRDS(estimates, file.path(directory, "estimates.rds"))
  invisible(estimates)
}

SpirometryOrderRows <- function(results) {
  entries <- cbind(results$age_first[, 1L], results$sex_first[, 1L], results$pratt[, 1L])
  entries <- rbind(entries, colSums(entries))
  labels <- c("Age", "Sex", "Age $\\times$ Sex", "\\midrule\nTotal")
  paste(labels, sprintf("$%.3f$", entries[, 1L]), sprintf("$%.3f$", entries[, 2L]),
        sprintf("$%.3f$ \\\\", entries[, 3L]), sep = " & ")
}

SpirometryRows <- function(results) {
  format_cell <- function(interval) {
    sprintf("$%.3f$ $(%.3f, %.3f)$", interval[, 1L], interval[, 2L], interval[, 3L])
  }
  rows <- paste(
    c("Age", "Sex", "Age $\\times$ Sex"),
    format_cell(results$coefficient),
    format_cell(results$pratt),
    format_cell(results$age_first),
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
