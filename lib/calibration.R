# Reproducible strict-global-null calibration study; one worker and BLAS thread.
# Rscript lib/calibration.R --output-dir <directory> --reps 100000
argv <- commandArgs(trailingOnly = TRUE)
option <- function(key, default) {
  pos <- match(key, argv)
  if (is.na(pos)) return(default)
  if (pos == length(argv)) stop("Missing value for ", key)
  argv[[pos + 1L]]
}
out <- option("--output-dir", "")
reps <- as.integer(option("--reps", "100000"))
sizes <- as.integer(strsplit(option("--sizes", "100,500,2000"), ",")[[1L]])
seed <- as.integer(option("--seed", "2026100807"))
quadrature <- identical(option("--quadrature", "yes"), "yes")
stopifnot(nzchar(out), reps >= 0L, all(sizes > 4L), reps > 0L || quadrature)
if (dir.exists(out)) stop("Output directory already exists; use a new directory.")
dir.create(out, recursive = TRUE)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1,
           MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
suppressPackageStartupMessages(library(PrattIndex))
influence <- getFromNamespace("PrattInfluenceCpp", "PrattIndex")
plugin_tail <- getFromNamespace(".PrattSaddleH", "PrattIndex")
spectrum <- getFromNamespace(".PrattJointSpectrum", "PrattIndex")
tail <- getFromNamespace(".PrattSaddleTail", "PrattIndex")
levels <- c(0.05, 0.01, 0.001)
xi <- rbind(c(1, 1, 0), c(1, 3, 0), c(0, 0, 2))
population <- spectrum(c_0 = 0, var_y = 1, xi = xi, n = 1, include_ds = TRUE)
ReferenceCdf <- function(x, w) {
  f <- function(u) {
    ans <- numeric(length(u)); use <- u > 0
    v <- u[use]
    ans[use] <- dnorm(v) * (pnorm((x / v - w - v) / sqrt(2)) +
                            pnorm((x / v + w - v) / sqrt(2)))
    ans
  }
  integrate(f, 0, Inf, rel.tol = 1e-9, abs.tol = 1e-10,
            subdivisions = 300L)$value
}
Quantile <- function(p, cdf) {
  lo <- -32; hi <- 32
  while (cdf(lo) > p) lo <- 2 * lo
  while (cdf(hi) < p) hi <- 2 * hi
  uniroot(function(x) cdf(x) - p, c(lo, hi), tol = 1e-9)$root
}
ActualCdf <- function(x, w) {
  d <- x + w^2 / 4
  if (d <= 0) return(0)
  pnorm(sqrt(d) - w / 2) - pnorm(-sqrt(d) - w / 2)
}
population_bounds <- vapply(levels, function(alpha) {
  c(Quantile(alpha / 2, function(x) ReferenceCdf(x, 0)),
    Quantile(1 - alpha / 2, function(x) ReferenceCdf(x, 0)))
}, numeric(2L))
write.csv(data.frame(alpha = levels, lower = population_bounds[1, ],
                     upper = population_bounds[2, ]),
          file.path(out, "population_quantiles.csv"), row.names = FALSE)
Wilson <- function(k, n) {
  z <- qnorm(0.975); p <- k / n; denom <- 1 + z^2 / n
  c((p + z^2 / (2*n) - z * sqrt(p*(1-p)/n + z^2/(4*n^2))) / denom,
    (p + z^2 / (2*n) + z * sqrt(p*(1-p)/n + z^2/(4*n^2))) / denom)
}
Summarize <- function(raw) {
  methods <- c("Pratt-Wald", "Population exact", "Population saddlepoint", "Plug-in saddlepoint")
  rows <- list()
  for (n in sizes) for (j in seq_along(levels)) for (method in methods) {
    dat <- raw[raw$n == n, ]; m <- nrow(dat)
    if (!m) next
    rejection <- switch(method,
      "Pratt-Wald" = dat$p_wald <= levels[j],
      "Population saddlepoint" = dat$p_population_saddle <= levels[j],
      "Plug-in saddlepoint" = dat$p_plugin <= levels[j],
      "Population exact" = dat$n_kappa <= population_bounds[1,j] |
                           dat$n_kappa >= population_bounds[2,j])
    failures <- sum(is.na(rejection)); k <- sum(rejection, na.rm = TRUE)
    valid <- m - failures
    interval <- if (valid) Wilson(k, valid) else c(NA_real_, NA_real_)
    rows[[length(rows) + 1L]] <- data.frame(n = n, alpha = levels[j], method = method,
       attempted = m, valid = valid, failures = failures, rejections = k,
       rate = k/valid, mc_se = sqrt((k/valid)*(1-k/valid)/valid),
       ci_lower = interval[1], ci_upper = interval[2])
  }
  do.call(rbind, rows)
}
if (reps > 0L) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  config <- data.frame(n = sizes, replicates = reps, seed = seed + sizes,
                       mu_a = 1, mu_b = 1, beta_a = 0, beta_b = 0, beta_ab = 0,
                       var_a = 1, var_b = 1, var_y = 1, worker_count = 1,
                       rng = "L'Ecuyer-CMRG/Inversion/Rejection")
  write.csv(config, file.path(out, "run_config.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
  raw_list <- list(); failures <- list()
  for (n in sizes) {
    set.seed(seed + n)
    result <- matrix(NA_real_, reps, 8L)
    colnames(result) <- c("n", "replicate", "n_kappa", "p_wald", "p_population_saddle",
                         "p_plugin", "c0_hat", "gaussian_fallback")
    start <- proc.time()[[3L]]
    for (i in seq_len(reps)) {
      a <- rnorm(n, 1); b <- rnorm(n, 1); y <- rnorm(n)
      row <- tryCatch({
        fit <- PrattIndex::PrattIndex(y = y, g = a, e = b)
        kappa <- as.numeric(fit$kappa[3L])
        psi <- influence(y = y, g = a, e = b)
        se <- sqrt(sum(psi[,3L]^2) / n^2)
        plug <- plugin_tail(y = y, g = a, e = b, results = fit)
        pop <- tail(x = n*kappa, alpha = population$alpha, nu_sq = population$nu_sq)
        if (i <= 3L) {
          public <- PrattIndex::PrattTest(y = y, g = a, e = b, method = "Both")
          stopifnot(isTRUE(all.equal(as.numeric(public$pval_saddle[3L]), plug$pval,
                                    tolerance = 1e-12)))
          stopifnot(isTRUE(all.equal(as.numeric(public$pval[3L]), 2*pnorm(-abs(kappa/se)),
                                    tolerance = 1e-12)))
        }
        values <- c(n, i, n*kappa, 2*pnorm(-abs(kappa/se)), pop$pval, plug$pval,
                    plug$c_0, as.numeric(plug$method_used == "Gaussian fallback"))
        stopifnot(all(is.finite(values)), all(values[4:6] >= 0 & values[4:6] <= 1))
        values
      }, error = function(e) {
        failures[[length(failures)+1L]] <<- data.frame(n=n, replicate=i, error=conditionMessage(e))
        c(n, i, rep(NA_real_, 6L))
      })
      result[i, ] <- row
      if (i %% 10000L == 0L || i == reps) {
        message(sprintf("N=%d completed=%d/%d elapsed=%.1fs failures=%d", n, i, reps,
                        proc.time()[[3L]] - start, length(failures)))
      }
      if (i <= 3L && length(failures)) stop(failures[[1L]]$error)
    }
    raw_list[[as.character(n)]] <- as.data.frame(result)
    raw <- do.call(rbind, raw_list)
    write.csv(raw, file.path(out, "raw_results.csv"), row.names = FALSE)
    write.csv(Summarize(raw), file.path(out, "mc_summary.csv"), row.names = FALSE)
  }
  if (length(failures)) write.csv(do.call(rbind, failures), file.path(out, "failures.csv"), row.names=FALSE)
  summary <- Summarize(do.call(rbind, raw_list))
  stopifnot(all(summary$failures == 0L), all(summary$valid == reps))
  print(summary, row.names=FALSE)
  message("Completed strict-global-null calibration study without failures.")
}
if (quadrature) {
  GaussHermite <- function(n) {
    m <- matrix(0, n, n); v <- sqrt(seq_len(n-1L)/2)
    m[cbind(seq_len(n-1L), 2:n)] <- v; m[cbind(2:n, seq_len(n-1L))] <- v
    eig <- eigen(m, symmetric = TRUE); order <- order(eig$values)
    list(nodes=eig$values[order], weights=eig$vectors[1L,order]^2)
  }
  limiting_rows <- list()
  for (j in seq_along(levels)) {
    alpha <- levels[j]
    pop_cdf <- function(x) tail(x=x, alpha=population$alpha, nu_sq=population$nu_sq)$p_lower
    bounds <- c(Quantile(alpha/2, pop_cdf), Quantile(1-alpha/2, pop_cdf))
    pop_rate <- ReferenceCdf(bounds[1], 0) + 1-ReferenceCdf(bounds[2], 0)
    for (nodes in c(32L, 64L)) {
      rule <- GaussHermite(nodes)
      vals <- vapply(2*rule$nodes, function(w) {
        exact_bounds <- c(Quantile(alpha/2, function(x) ReferenceCdf(x,w)),
                          Quantile(1-alpha/2, function(x) ReferenceCdf(x,w)))
        spec <- spectrum(c_0=w, var_y=1, xi=xi, n=1, include_ds=FALSE)
        approx_cdf <- function(x) tail(x=x, alpha=spec$alpha, nu_sq=spec$nu_sq)$p_lower
        saddle_bounds <- c(Quantile(alpha/2, approx_cdf), Quantile(1-alpha/2, approx_cdf))
        c(ActualCdf(exact_bounds[1],w) + 1-ActualCdf(exact_bounds[2],w),
          ActualCdf(saddle_bounds[1],w) + 1-ActualCdf(saddle_bounds[2],w))
      }, numeric(2L))
      limiting_rows[[length(limiting_rows)+1L]] <- data.frame(alpha=alpha, nodes=nodes,
         population_exact=alpha, population_saddle=pop_rate,
         plugin_exact=sum(rule$weights*vals[1,]), plugin_saddle=sum(rule$weights*vals[2,]))
      message(sprintf("alpha=%g GH=%d plugin exact=%.9f saddle=%.9f", alpha, nodes,
                      limiting_rows[[length(limiting_rows)]]$plugin_exact,
                      limiting_rows[[length(limiting_rows)]]$plugin_saddle))
    }
  }
  write.csv(do.call(rbind, limiting_rows), file.path(out,"limiting_reference.csv"), row.names=FALSE)
}
