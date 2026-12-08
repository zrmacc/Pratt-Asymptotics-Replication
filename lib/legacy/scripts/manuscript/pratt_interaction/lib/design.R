# Purpose: Design grid, population checks, and replicate streams.

#' Fixed design cells for Figure 1.
#'
#' @return Data frame with one row per regime.
PiDesigns <- function() {
  designs <- data.frame(
    design_id = c("first_order", "second_order"),
    role = c("First-order null", "Second-order null"),
    beta_a = c(0.5, 0.5),
    beta_b = c(0.5, -0.5),
    beta_ab = c(0, 0),
    c0 = c(1, 0),
    stringsAsFactors = FALSE
  )
  return(designs)
}

#' Data-generating constants shared by every cell.
#'
#' @return Named list.
PiDgpConstants <- function() {
  constants <- list(
    mu_a = 1,
    mu_b = 1,
    var_a = 1,
    var_b = 1,
    var_eps = 1
  )
  return(constants)
}

#' Population covariance of (A, B, AB) at the simulation means.
#'
#' @return 3 by 3 numeric matrix.
PiPopulationSigma <- function() {
  sigma <- rbind(
    c(1, 0, 1),
    c(0, 1, 1),
    c(1, 1, 3)
  )
  rownames(sigma) <- c("A", "B", "AB")
  colnames(sigma) <- c("A", "B", "AB")
  return(sigma)
}

#' Production sample sizes for the eight-cell Figure 1 grid.
#'
#' @return Integer vector.
PiProductionSampleSizes <- function() {
  sizes <- c(100L, 500L, 2000L, 5000L)
  return(sizes)
}

#' Expand regimes across sample sizes.
#'
#' @param sample_sizes Integer sample sizes.
#' @return Data frame with one row per cell.
PiCells <- function(sample_sizes) {
  designs <- PiDesigns()
  pieces <- lapply(sample_sizes, function(n_val) {
    cell <- designs
    cell$n <- as.integer(n_val)
    return(cell)
  })
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  return(out)
}

#' Key used for one design-by-sample-size cell.
#'
#' @param design_id Design ID.
#' @param n Sample size.
#' @return Character key.
PiCellKey <- function(design_id, n) {
  key <- paste0(
    design_id,
    "__n",
    format(n, scientific = FALSE, trim = TRUE)
  )
  return(key)
}

#' Check the population moment identities before simulation.
#'
#' @return Invisible NULL. Stops if an identity fails.
PiCheckPopulation <- function() {
  sigma <- PiPopulationSigma()
  inverse <- solve(sigma)
  ab_block <- sigma[1:2, 1:2, drop = FALSE]
  ab_cov <- sigma[3, 1:2]
  residual <- sigma[3, 3] - drop(ab_cov %*% solve(ab_block, ab_cov))
  if (abs(inverse[3, 3] - 1) > 1e-8) {
    PiStop("Population check failed: (Sigma^{-1})[AB, AB] is not 1.")
  }
  if (abs(residual - 1) > 1e-8) {
    PiStop("Population check failed: v_AB.(A,B) is not 1.")
  }
  designs <- PiDesigns()
  for (i in seq_len(nrow(designs))) {
    c0_hat <- designs$beta_a[i] * sigma[1, 3] + designs$beta_b[i] * sigma[2, 3]
    if (abs(c0_hat - designs$c0[i]) > 1e-8) {
      PiStop(paste0(
        "Population check failed for ",
        designs$design_id[i],
        ": c0 is not beta_A + beta_B."
      ))
    }
  }
  message(
    "Population identities ok: Sigma inverse AB entry = 1, ",
    "residual variance = 1, c0 = beta_A + beta_B."
  )
  return(invisible(NULL))
}

#' Replicate IDs owned by one shard.
#'
#' @param target_reps Total replicates in the cell.
#' @param shard_id Shard ID from 1 to shard_count.
#' @param shard_count Number of shards.
#' @return Integer vector.
PiOwnedReplicateIds <- function(
    target_reps,
    shard_id,
    shard_count
) {
  ids <- seq_len(target_reps)
  keep <- 1L + ((ids - 1L) %% shard_count) == shard_id
  owned <- ids[keep]
  return(as.integer(owned))
}

#' Integer seed that selects a cell's L'Ecuyer origin.
#'
#' @param master_seed Master seed.
#' @param campaign Campaign ID.
#' @param design_id Design ID.
#' @param n Sample size.
#' @return Integer in 1..2147483646.
PiOriginSeed <- function(
    master_seed,
    campaign,
    design_id,
    n
) {
  key <- paste(master_seed, campaign, design_id, n, sep = "|")
  hex <- digest::digest(key, algo = "xxhash64", serialize = FALSE)
  unsigned <- strtoi(substr(hex, 1L, 7L), base = 16L)
  origin <- as.integer(unsigned %% 2147483646L + 1L)
  return(origin)
}

#' Restore RNG kind and seed after a temporary change.
#'
#' @param old_kind Value previously returned by RNGkind.
#' @param old_seed Previous .Random.seed, or NULL.
#' @return Invisible NULL.
PiRestoreRng <- function(old_kind, old_seed) {
  do.call(RNGkind, as.list(old_kind))
  if (is.null(old_seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  } else {
    assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }
  return(invisible(NULL))
}

#' Capture the current RNG kind and seed.
#'
#' @return List with kind and seed.
PiCaptureRng <- function() {
  kind <- RNGkind()
  seed <- NULL
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  out <- list(kind = kind, seed = seed)
  return(out)
}

#' L'Ecuyer-CMRG origin for one cell.
#'
#' The origin depends on the master seed, campaign, design, and sample size.
#' It does not depend on the replicate ID.
#'
#' @param master_seed Master seed.
#' @param campaign Campaign ID.
#' @param design_id Design ID.
#' @param n Sample size.
#' @return Integer .Random.seed vector.
PiStreamOrigin <- function(
    master_seed,
    campaign,
    design_id,
    n
) {
  captured <- PiCaptureRng()
  on.exit(
    PiRestoreRng(captured$kind, captured$seed),
    add = TRUE
  )
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(PiOriginSeed(master_seed, campaign, design_id, n))
  origin <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  return(origin)
}

#' Advance an L'Ecuyer-CMRG seed by a number of substreams.
#'
#' @param stream Integer .Random.seed vector.
#' @param steps Number of substream jumps. Zero returns the input.
#' @return Updated integer seed.
PiAdvanceStream <- function(stream, steps) {
  steps <- as.integer(steps)
  if (steps < 0L) {
    PiStop("Cannot advance a stream by a negative number of steps.")
  }
  if (steps == 0L) {
    return(stream)
  }
  state <- stream
  for (i in seq_len(steps)) {
    state <- parallel::nextRNGStream(state)
  }
  return(state)
}

#' Stable label for a stored substream seed.
#'
#' @param stream Integer .Random.seed vector.
#' @return Character label.
PiSeedLabel <- function(stream) {
  label <- paste(as.integer(stream), collapse = "-")
  return(label)
}

#' Substream for one replicate.
#'
#' Replicate r uses r jumps from the cell origin. The result does not depend
#' on batch number, execution order, or core count.
#'
#' @param master_seed Master seed.
#' @param campaign Campaign ID.
#' @param design_id Design ID.
#' @param n Sample size.
#' @param replicate_id Replicate ID.
#' @return Integer .Random.seed vector.
PiReplicateStream <- function(
    master_seed,
    campaign,
    design_id,
    n,
    replicate_id
) {
  origin <- PiStreamOrigin(master_seed, campaign, design_id, n)
  stream <- PiAdvanceStream(origin, replicate_id)
  return(stream)
}
