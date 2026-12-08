# Compute Figure 5's common-bandwidth densities from the Study 5 estimates.

AnalyzeDensities <- function(source_dir, output_dir, reps = 100000L) {
  stopifnot(length(reps) == 1L, reps > 0L, reps == as.integer(reps))
  source_files <- sort(list.files(source_dir, pattern = "[.]parquet$",
                                  recursive = TRUE, full.names = TRUE))
  if (length(source_files) != 4L) {
    stop("Run figureS3/analyze.R in this workspace first.", call. = FALSE)
  }
  if (file.exists(output_dir)) {
    stop("Choose a workspace without an existing figure5 analysis.", call. = FALSE)
  }
  dir.create(output_dir, recursive = TRUE)
  source <- do.call(rbind, lapply(source_files, function(path) {
    arrow::read_parquet(path, col_select = c("design_id", "replicate_id", "z_emp", "finite_ok"))
  }))
  designs <- c("f3_sp_weak_c080", "f3_sp_primary_c040", "f3_sp_strong_c020", "second_order")
  labels <- c("0.108", "0.205", "0.405", "Singular null (linear term absent)")
  stopifnot(setequal(source$design_id, designs), all(source$finite_ok),
            all(is.finite(source$z_emp)))
  standardized <- lapply(designs, function(id) {
    rows <- source[source$design_id == id, ]
    stopifnot(nrow(rows) == 100000L, setequal(rows$replicate_id, seq_len(100000L)))
    rows$z_emp
  })

  bandwidth <- bw.nrd0(source$z_emp)
  limits <- c(
    min(-4, vapply(standardized, quantile, numeric(1), probs = 0.001, names = FALSE)),
    max(5, vapply(standardized, quantile, numeric(1), probs = 0.999, names = FALSE))
  )
  curve <- function(z, label) {
    fit <- density(z, bw = bandwidth, from = limits[1L], to = limits[2L], n = 2048L)
    data.frame(x = fit$x, density = fit$y, q = label)
  }
  initial_curves <- Map(curve, standardized, labels)

  sample_size <- 1000L
  c_values <- c(0.1, 0.05, 0.025, 0.0125)
  seeds <- 2026100851:2026100854
  spectrum <- getFromNamespace(".PrattJointSpectrum", "PrattIndex")
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  additional_curves <- lapply(seq_along(c_values), function(j) {
    c0 <- c_values[[j]]
    beta_a <- 0.5 + c0 / 2
    beta_b <- -0.5 + c0 / 2
    variance <- 1 + beta_a^2 + beta_b^2
    xi <- rbind(
      c(1, 1, 0),
      c(1, 3 + 2.5 * (beta_a - beta_b)^2 + 3.5 * c0^2, 2 * c0 * variance),
      c(0, 2 * c0 * variance, 2 * variance^2)
    )
    reference <- spectrum(c_0 = c0, var_y = variance, xi = xi, n = sample_size,
                          include_ds = TRUE)
    ratio <- sqrt(2 * sum(reference$alpha^2)) / sqrt(sum(reference$nu_sq))
    set.seed(seeds[[j]])
    estimates <- replicate(reps, {
      a <- rnorm(sample_size, 1)
      b <- rnorm(sample_size, 1)
      y <- beta_a * a + beta_b * b + rnorm(sample_size)
      PrattIndex::PrattIndex(y = y, g = a, e = b)$kappa[3L]
    })
    stopifnot(all(is.finite(estimates)))
    message("Completed Figure 5 setting c0 = ", c0)
    curve((estimates - reference$mean) / sqrt(reference$var), sprintf("%.3g", ratio))
  })
  curves <- do.call(rbind, c(initial_curves, additional_curves))
  write.csv(curves, file.path(output_dir, "density_curves.csv"), row.names = FALSE)
  write.csv(data.frame(c0 = c_values, seed = seeds, n = sample_size, replicates = reps),
            file.path(output_dir, "additional_settings.csv"), row.names = FALSE)
}
