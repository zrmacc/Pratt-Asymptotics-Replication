# Standardize the Gaussian-reference replicates for Figure S3.

GR_CAMPAIGN <- "gaussian_reference_joint_v2"
GR_SCHEMA_VERSION <- "2.0.0"
GR_DESIGN_VERSION <- "focused3_plus_singular_v1"
GR_ANALYSIS_VERSION <- "joint_reference_cdf_v1"
GR_COLOR <- "#0072B2"
GR_TARGET_REPS <- 100000L
GR_CHUNK_SIZE <- 5000L
GR_V4_CAMPAIGN <- "figure3_saddlepoint_focused_v4"
GR_F1_CAMPAIGN <- "figure1_first_second_order"

#' Require campaign packages.
#'
#' @return Invisible NULL.
GrAssertPackages <- function() {
  required <- c("arrow", "jsonlite", "digest", "CompQuadForm", "ggplot2")
  present <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
  missing <- required[!present]
  has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
  has_cowplot <- requireNamespace("cowplot", quietly = TRUE)
  if (!has_patchwork && !has_cowplot) {
    missing <- c(missing, "patchwork or cowplot")
  }
  if (!requireNamespace("PrattIndex", quietly = TRUE)) {
    missing <- c(missing, "PrattIndex")
  }
  if (length(missing) > 0L) {
    PiStop(paste0(
      "Missing required packages: ",
      paste(missing, collapse = ", "),
      ". Install them before launching. ",
      "Workers must not install packages during a run."
    ))
  }
  return(invisible(NULL))
}

#' Package helper.
#'
#' @param name Internal name.
#' @return Function.
GrPkgFun <- function(name) {
  return(getFromNamespace(name, ns = "PrattIndex"))
}

#' Four analysis cells in processing order.
#'
#' @return Data frame.
GrCells <- function() {
  out <- data.frame(
    design_id = c(
      "f3_sp_weak_c080",
      "f3_sp_primary_c040",
      "f3_sp_strong_c020",
      "second_order"
    ),
    role = c("weak", "moderate", "strong", "singular"),
    source_campaign = c(
      GR_V4_CAMPAIGN,
      GR_V4_CAMPAIGN,
      GR_V4_CAMPAIGN,
      GR_F1_CAMPAIGN
    ),
    n = c(1000L, 1000L, 1000L, 2000L),
    c0_label = c(0.80, 0.40, 0.20, 0),
    q_n_label = c(0.108, 0.205, 0.405, NA_real_),
    facet_order = 1:4,
    stringsAsFactors = FALSE
  )
  return(out)
}

#' Campaign paths.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list.
GrPaths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    GR_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    GR_CAMPAIGN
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
    validation = file.path(base, "validation", "validation.json"),
    merged = file.path(run_root, "merged", "derived_v1"),
    inventory = file.path(run_root, "merged", "inventory.json"),
    completion = file.path(run_root, "merged", "completion.json"),
    plotdata = file.path(tables, "gaussian_reference_plotdata.rds"),
    progress = file.path(dev_root, "docs", "manuscript_simulation_progress.md"),
    fixture = file.path(run_root, "source_fixture"),
    v4_root = file.path(
      dev_root,
      "simulations",
      "manuscript",
      "pratt_interaction",
      GR_V4_CAMPAIGN
    ),
    f1_root = file.path(
      dev_root,
      "simulations",
      "manuscript",
      "pratt_interaction",
      GR_F1_CAMPAIGN
    ),
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Driver usage.
#'
#' @return Character string.
GrUsage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure4.R \\",
    "  --mode validate|smoke|analyze|status|merge|plot \\",
    "  [--shard-id 1..6] [--shard-count 6] [--chunk-size 5000] [--cores 1]"
  )
  return(text)
}

#' Parse arguments.
#'
#' @param argv Character vector.
#' @return Named list.
GrParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    chunk_size = GR_CHUNK_SIZE,
    cores = 1L
  )
  integer_names <- c("shard_id", "shard_count", "chunk_size", "cores")
  if (length(argv) < 1L) {
    PiStop(GrUsage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", GrUsage()))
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
  modes <- c("validate", "smoke", "analyze", "status", "merge", "plot")
  if (!spec$mode %in% modes) {
    PiStop(paste0("--mode must be one of: ", paste(modes, collapse = ", "), "."))
  }
  if (!identical(as.integer(spec$shard_count), 6L)) {
    PiStop("--shard-count must be 6.")
  }
  if (!identical(as.integer(spec$cores), 1L)) {
    PiStop("--cores must be 1.")
  }
  if (spec$mode %in% c("analyze", "smoke") && is.na(spec$shard_id)) {
    if (!identical(spec$mode, "smoke")) {
      PiStop("--shard-id is required for analyze.")
    }
  }
  if (!is.na(spec$shard_id)) {
    if (spec$shard_id < 1L || spec$shard_id > spec$shard_count) {
      PiStop("--shard-id must be between 1 and --shard-count.")
    }
  }
  return(spec)
}

#' Whether this invocation writes to the smoke tree.
#'
#' @param args Parsed arguments.
#' @return Logical.
GrIsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_GR_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Print campaign identity.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
GrPrintBanner <- function(args, paths) {
  message(sprintf(
    "campaign=%s schema=%s design=%s analysis=%s mode=%s path=%s",
    GR_CAMPAIGN,
    GR_SCHEMA_VERSION,
    GR_DESIGN_VERSION,
    GR_ANALYSIS_VERSION,
    args$mode,
    paths$run_root
  ))
  return(invisible(NULL))
}

#' Source checksums of this campaign's code.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
GrCodeChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure4.R"),
    file.path(lib_dir, "figure4_run.R"),
    file.path(lib_dir, "figure4_output.R")
  )
  hashes <- vapply(
    files,
    function(path) digest::digest(path, algo = "sha256", file = TRUE),
    character(1)
  )
  names(hashes) <- basename(files)
  return(hashes)
}

#' Append a progress milestone.
#'
#' @param paths Path list.
#' @param title Heading.
#' @param lines Body lines.
#' @return Invisible NULL.
GrAppendProgress <- function(paths, title, lines) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M %Z")
  block <- c("", paste0("### ", stamp, " — ", title), "", lines, "")
  cat(paste(block, collapse = "\n"), file = paths$progress, append = TRUE)
  return(invisible(NULL))
}

#' Touch shard heartbeat.
#'
#' @param shard_dir Shard directory.
#' @return Invisible NULL.
GrTouchHeartbeat <- function(shard_dir) {
  writeLines(PiTimestamp(), file.path(shard_dir, "heartbeat"))
  return(invisible(NULL))
}

#' Frozen source file checksums.
#'
#' @param paths Path list.
#' @return Named list.
GrSourceInventory <- function(paths) {
  v4_parquet <- file.path(paths$v4_root, "merged", "replicates", "replicates.parquet")
  v4_designs <- file.path(paths$v4_root, "designs.json")
  v4_completion <- file.path(paths$v4_root, "merged", "completion.json")
  v4_exact <- file.path(paths$v4_root, "exact", "manifest.json")
  f1_completion <- file.path(paths$f1_root, "merged", "replicates_v2", "completion.json")
  f1_inventory <- file.path(paths$f1_root, "merged", "replicates_v2", "inventory.json")
  f1_parquet <- file.path(
    paths$f1_root,
    "merged",
    "replicates_v2",
    "design_id=second_order",
    "n=2000",
    "part-0.parquet"
  )
  required <- c(v4_parquet, v4_designs, v4_completion, v4_exact, f1_completion, f1_inventory, f1_parquet)
  missing <- required[!file.exists(required)]
  if (length(missing) > 0L) {
    PiStop(paste0("Missing source files: ", paste(missing, collapse = ", ")))
  }
  f1_comp <- PiReadJson(f1_completion)
  out <- list(
    v4_parquet = digest::digest(v4_parquet, algo = "sha256", file = TRUE),
    v4_designs = digest::digest(v4_designs, algo = "sha256", file = TRUE),
    v4_completion = digest::digest(v4_completion, algo = "sha256", file = TRUE),
    v4_exact = digest::digest(v4_exact, algo = "sha256", file = TRUE),
    f1_inventory_checksum = as.character(f1_comp$inventory_checksum),
    f1_parquet = digest::digest(f1_parquet, algo = "sha256", file = TRUE)
  )
  return(out)
}

#' Load the regular-null design registry.
#'
#' @param paths Path list.
#' @return Parsed list.
GrLoadV4Registry <- function(paths) {
  path <- file.path(paths$v4_root, "designs.json")
  return(PiReadJson(path))
}

#' Return one regular-null design as a list.
#'
#' @param registry Parsed designs.json.
#' @param design_id Design identifier.
#' @return Named list.
GrV4RegistryRow <- function(registry, design_id) {
  cells <- registry$cells
  if (is.data.frame(cells)) {
    hit <- cells[cells$design_id == design_id, , drop = FALSE]
    if (nrow(hit) != 1L) {
      PiStop(paste0("v4 registry is missing ", design_id))
    }
    rec <- as.list(hit[1L, ])
    rec$alpha <- as.numeric(hit$alpha[[1L]])
    rec$nu <- as.numeric(hit$nu[[1L]])
    rec$nu_sq <- as.numeric(hit$nu_sq[[1L]])
    return(rec)
  }
  for (item in cells) {
    if (identical(item$design_id, design_id)) {
      return(item)
    }
  }
  PiStop(paste0("v4 registry is missing ", design_id))
}

#' Closed-form Xi for the fixed-contrast design.
#'
#' @param beta_a Main effect of A.
#' @param beta_b Main effect of B.
#' @return 3 by 3 matrix.
GrXiClosedForm <- function(beta_a, beta_b) {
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

#' Population joint-reference spectrum for one cell.
#'
#' @param cell One cell row.
#' @param paths Path list.
#' @return Named list.
GrPopulationSpec <- function(cell, paths) {
  if (identical(cell$source_campaign, GR_V4_CAMPAIGN)) {
    registry <- GrLoadV4Registry(paths)
    rec <- GrV4RegistryRow(registry, cell$design_id)
    c0 <- as.numeric(rec$c0)
    beta_a <- as.numeric(rec$beta_a)
    beta_b <- as.numeric(rec$beta_b)
    n <- as.integer(rec$n)
    s_y2 <- as.numeric(rec$s_y2)
  } else {
    c0 <- 0
    beta_a <- 0.5
    beta_b <- -0.5
    n <- 2000L
    s_y2 <- 1.5
  }
  xi <- GrXiClosedForm(beta_a, beta_b)
  spectrum <- GrPkgFun(".PrattJointSpectrum")(
    c_0 = c0,
    var_y = s_y2,
    xi = xi,
    n = n,
    include_ds = TRUE
  )
  q_n <- if (sum(spectrum$nu_sq) <= 1e-18) {
    NA_real_
  } else {
    sqrt(2 * sum(spectrum$alpha^2)) / sqrt(sum(spectrum$nu_sq))
  }
  cs <- MsCompleteSquare(spectrum$alpha, spectrum$nu)
  out <- list(
    design_id = cell$design_id,
    role = cell$role,
    source_campaign = cell$source_campaign,
    n = n,
    c0 = c0,
    beta_a = beta_a,
    beta_b = beta_b,
    s_y2 = s_y2,
    xi = xi,
    alpha = spectrum$alpha,
    nu = spectrum$nu,
    nu_sq = spectrum$nu_sq,
    mean = spectrum$mean,
    var = spectrum$var,
    sd = sqrt(spectrum$var),
    q_n = q_n,
    complete_square = cs
  )
  return(out)
}

#' Singular-cell identities.
#'
#' @return Named list of checks.
GrSingularIdentities <- function() {
  xi <- GrXiClosedForm(0.5, -0.5)
  target <- rbind(c(1, 1, 0), c(1, 5.5, 0), c(0, 0, 4.5))
  s_y2 <- 1 + 0.5^2 + (-0.5)^2
  c0 <- 0.5 + (-0.5)
  out <- list(
    s_y2 = isTRUE(all.equal(s_y2, 1.5, tolerance = 1e-12)),
    xi = isTRUE(all.equal(xi, target, tolerance = 1e-12, check.attributes = FALSE)),
    c0 = abs(c0) < 1e-12,
    passed = FALSE
  )
  out$passed <- isTRUE(out$s_y2) && isTRUE(out$xi) && isTRUE(out$c0)
  return(out)
}

#' Standardized reference CDF.
#'
#' @param z Query points on the Z scale.
#' @param spec Population spectrum.
#' @return Data frame from MsQuadraticFormLowerCdfVec, with z.
GrRefCdf <- function(z, spec) {
  z <- as.numeric(z)
  t <- spec$mean + spec$sd * z
  cs <- spec$complete_square
  raw <- tryCatch(
    MsQuadraticFormLowerCdfVec(
      q = t - cs$shift,
      lambda = cs$lambda,
      delta = cs$delta,
      sigma = cs$sigma,
      acc = 1e-6
    ),
    error = function(err) {
      return(NULL)
    }
  )
  if (is.null(raw) || any(!is.finite(raw$cdf))) {
    raw <- tryCatch(
      MsQuadraticFormLowerCdfVec(
        q = t - cs$shift,
        lambda = cs$lambda,
        delta = cs$delta,
        sigma = cs$sigma,
        acc = 1e-4
      ),
      error = function(err) {
        return(NULL)
      }
    )
  }
  if (is.null(raw) || any(!is.finite(raw$cdf))) {
    PiStop("Reference CDF remained invalid after one less-stringent retry.")
  }
  raw$z <- z
  return(raw)
}

#' Reference quantile on the standardized scale.
#'
#' @param p Probability.
#' @param spec Population spectrum.
#' @return Numeric quantile.
GrRefQuantile <- function(p, spec) {
  cs <- spec$complete_square
  t <- MsDaviesQuantile(
    p = p,
    lambda = cs$lambda,
    delta = cs$delta,
    sigma = cs$sigma
  ) + cs$shift
  return((t - spec$mean) / spec$sd)
}

#' Read one source cell, optionally restricted to a shard and ID set.
#'
#' @param cell Cell row.
#' @param paths Path list.
#' @param shard_id Optional shard filter.
#' @param replicate_ids Optional ID filter.
#' @return Data frame.
GrReadSourceCell <- function(cell, paths, shard_id = NA_integer_, replicate_ids = NULL) {
  if (isTRUE(paths$smoke) && dir.exists(paths$fixture)) {
    path <- file.path(paths$fixture, paste0(cell$design_id, ".parquet"))
    frame <- as.data.frame(arrow::read_parquet(path))
  } else if (identical(cell$source_campaign, GR_V4_CAMPAIGN)) {
    path <- file.path(paths$v4_root, "merged", "replicates", "replicates.parquet")
    frame <- as.data.frame(arrow::read_parquet(path))
    frame <- frame[frame$design_id == cell$design_id, , drop = FALSE]
  } else {
    path <- file.path(
      paths$f1_root,
      "merged",
      "replicates_v2",
      "design_id=second_order",
      "n=2000",
      "part-0.parquet"
    )
    frame <- as.data.frame(arrow::read_parquet(path))
    if (!"design_id" %in% names(frame)) {
      frame$design_id <- "second_order"
    }
    if (!"n" %in% names(frame)) {
      frame$n <- 2000L
    }
  }
  required <- c("kappa_ab", "design_id", "n", "replicate_id", "shard_id")
  missing <- setdiff(required, names(frame))
  if (length(missing) > 0L) {
    PiStop(paste0("Source schema lacks: ", paste(missing, collapse = ", ")))
  }
  if (!is.na(shard_id)) {
    frame <- frame[as.integer(frame$shard_id) == as.integer(shard_id), , drop = FALSE]
  }
  if (!is.null(replicate_ids)) {
    frame <- frame[as.integer(frame$replicate_id) %in% as.integer(replicate_ids), , drop = FALSE]
  }
  frame <- frame[order(as.integer(frame$replicate_id)), , drop = FALSE]
  rownames(frame) <- NULL
  return(frame)
}

#' Confirm shard ownership of source IDs.
#'
#' @param frame Source rows.
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @return Invisible NULL.
GrAssertOwnership <- function(frame, shard_id, shard_count) {
  expected <- 1L + ((as.integer(frame$replicate_id) - 1L) %% shard_count)
  if (any(expected != as.integer(shard_id)) || any(as.integer(frame$shard_id) != as.integer(shard_id))) {
    PiStop(paste0("Source shard ownership disagrees for shard ", shard_id))
  }
  return(invisible(NULL))
}

#' Empty derived frame.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
GrEmptyFrame <- function(n_rows) {
  frame <- data.frame(
    campaign = rep(GR_CAMPAIGN, n_rows),
    schema_version = rep(GR_SCHEMA_VERSION, n_rows),
    design_version = rep(GR_DESIGN_VERSION, n_rows),
    analysis_version = rep(GR_ANALYSIS_VERSION, n_rows),
    run_label = rep(NA_character_, n_rows),
    source_campaign = rep(NA_character_, n_rows),
    design_id = rep(NA_character_, n_rows),
    role = rep(NA_character_, n_rows),
    n = rep(NA_integer_, n_rows),
    replicate_id = rep(NA_integer_, n_rows),
    shard_id = rep(NA_integer_, n_rows),
    kappa_ab = rep(NA_real_, n_rows),
    mu_t = rep(NA_real_, n_rows),
    sigma_t = rep(NA_real_, n_rows),
    z_emp = rep(NA_real_, n_rows),
    c0 = rep(NA_real_, n_rows),
    q_n = rep(NA_real_, n_rows),
    source_finite_ok = rep(NA, n_rows),
    finite_ok = rep(NA, n_rows),
    stringsAsFactors = FALSE
  )
  return(frame)
}

#' Standardize one source chunk.
#'
#' @param source_frame Source rows.
#' @param spec Population spectrum.
#' @param cell Cell row.
#' @param shard_id Shard ID.
#' @param run_label Run label.
#' @return Derived data frame.
GrStandardizeChunk <- function(source_frame, spec, cell, shard_id, run_label) {
  n <- nrow(source_frame)
  frame <- GrEmptyFrame(n)
  frame$run_label <- run_label
  frame$source_campaign <- cell$source_campaign
  frame$design_id <- cell$design_id
  frame$role <- cell$role
  frame$n <- as.integer(source_frame$n)
  frame$replicate_id <- as.integer(source_frame$replicate_id)
  frame$shard_id <- as.integer(shard_id)
  frame$kappa_ab <- as.numeric(source_frame$kappa_ab)
  frame$mu_t <- spec$mean
  frame$sigma_t <- spec$sd
  frame$z_emp <- (frame$kappa_ab - spec$mean) / spec$sd
  frame$c0 <- spec$c0
  frame$q_n <- spec$q_n
  if ("finite_ok" %in% names(source_frame)) {
    frame$source_finite_ok <- as.logical(source_frame$finite_ok)
  } else {
    frame$source_finite_ok <- is.finite(frame$kappa_ab)
  }
  spec_ok <- is.finite(spec$sd) && spec$sd > 0
  frame$finite_ok <- spec_ok &
    is.finite(frame$kappa_ab) &
    is.finite(frame$z_emp) &
    as.logical(frame$source_finite_ok)
  return(frame)
}

#' Persist one derived chunk.
#'
#' @return Updated records.
GrPersistBatch <- function(
    frame,
    cell,
    batch_id,
    records,
    shard_dir,
    log_path,
    config,
    args,
    checksums,
    source_inventory,
    started,
    done_n,
    owned_n
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, config$run_label)
  )
  manifest <- list(
    campaign = GR_CAMPAIGN,
    schema_version = GR_SCHEMA_VERSION,
    design_version = GR_DESIGN_VERSION,
    analysis_version = GR_ANALYSIS_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    shard_id = as.integer(args$shard_id),
    shard_count = as.integer(args$shard_count),
    batch_id = as.integer(batch_id),
    run_label = config$run_label,
    source_campaign = cell$source_campaign,
    source_inventory = source_inventory,
    source_checksums = checksums,
    row_count = nrow(frame),
    replicate_ids = as.integer(frame$replicate_id),
    replicate_id_first = min(frame$replicate_id),
    replicate_id_last = max(frame$replicate_id),
    failure_count = as.integer(sum(!frame$finite_ok)),
    master_seed = NA_integer_,
    target_reps = as.integer(config$target_reps)
  )
  manifest <- PiCommitBatch(frame, path, manifest)
  record <- list(
    path = path,
    manifest = manifest,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    batch_id = as.integer(batch_id),
    replicate_ids = as.integer(frame$replicate_id),
    failure_count = as.integer(manifest$failure_count),
    finished_at = manifest$finished_at,
    run_label = config$run_label,
    master_seed = NA_integer_,
    target_reps = as.integer(config$target_reps),
    shard_id = as.integer(args$shard_id)
  )
  records[[length(records) + 1L]] <- record
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  remaining <- max(owned_n - done_n, 0L)
  rate <- if (done_n > 0L) elapsed / done_n else NA_real_
  eta <- if (is.finite(rate)) rate * remaining else NA_real_
  line <- sprintf(
    "shard=%02d cell=%s n=%d completed=%d/%d failures=%d elapsed_sec=%.1f eta_sec=%.1f",
    as.integer(args$shard_id),
    cell$design_id,
    as.integer(cell$n),
    as.integer(done_n),
    as.integer(owned_n),
    as.integer(sum(!frame$finite_ok)),
    elapsed,
    if (is.finite(eta)) eta else -1
  )
  PiLogStatus(log_path, line)
  PiAppendEvent(
    file.path(shard_dir, "events.jsonl"),
    list(event = "flush", time = PiTimestamp(), line = line)
  )
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    NA_integer_,
    config$run_label,
    GrCells(),
    records,
    FALSE
  )
  payload$schema_version <- GR_SCHEMA_VERSION
  payload$design_version <- GR_DESIGN_VERSION
  payload$analysis_version <- GR_ANALYSIS_VERSION
  payload$source_inventory <- source_inventory
  PiWriteCheckpoint(shard_dir, payload)
  GrTouchHeartbeat(shard_dir)
  return(records)
}

#' Run configuration.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
GrConfig <- function(args, paths) {
  smoke <- isTRUE(paths$smoke)
  target <- GR_TARGET_REPS
  chunk <- as.integer(args$chunk_size)
  if (isTRUE(smoke)) {
    target <- 12L
    if (chunk > 2L) {
      chunk <- 2L
    }
  }
  stop_after <- NA_integer_
  raw <- Sys.getenv("PI_SMOKE_MAX_BATCHES", unset = "")
  if (nzchar(raw)) {
    stop_after <- as.integer(raw)
  }
  out <- list(
    smoke = smoke,
    run_label = if (smoke) "smoke" else "production",
    target_reps = target,
    chunk_size = chunk,
    stop_after_batches = stop_after
  )
  return(out)
}

#' Require a passing validation.json before production.
#'
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
GrRequireValidation <- function(paths, lib_dir) {
  if (isTRUE(paths$smoke)) {
    return(invisible(NULL))
  }
  if (!file.exists(paths$validation)) {
    PiStop("validation.json is missing. Run --mode validate first.")
  }
  payload <- PiReadJson(paths$validation)
  if (!isTRUE(payload$all_pass)) {
    PiStop("validation.json reports a failed check.")
  }
  current_code <- sort(unname(as.character(GrCodeChecksums(lib_dir))))
  stored_code <- sort(unname(as.character(unlist(payload$source_checksums))))
  current_src <- unlist(GrSourceInventory(paths))
  stored_src <- unlist(payload$frozen_sources)
  AlignNamed <- function(current, stored) {
    nms <- sort(intersect(names(current), names(stored)))
    if (length(nms) < 1L) {
      return(identical(sort(unname(as.character(current))), sort(unname(as.character(stored)))))
    }
    identical(as.character(current[nms]), as.character(stored[nms]))
  }
  if (!identical(current_code, stored_code)) {
    PiStop("Code checksums do not match validation.json.")
  }
  if (!isTRUE(AlignNamed(current_src, stored_src))) {
    PiStop("Frozen source checksums do not match validation.json.")
  }
  return(invisible(NULL))
}

#' Analyze one shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
GrRunShard <- function(args, paths) {
  if (!isTRUE(paths$smoke)) {
    smoke_sim <- paste0(file.path(dirname(paths$run_root), GR_CAMPAIGN), "_smoke")
    smoke_log <- paste0(file.path(dirname(paths$log), GR_CAMPAIGN), "_smoke")
    if (dir.exists(smoke_sim) || dir.exists(smoke_log)) {
      PiStop("Smoke outputs are still present. Remove them before production.")
    }
    GrRequireValidation(
      paths,
      file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
    )
  }
  config <- GrConfig(args, paths)
  cells <- GrCells()
  shard_dir <- PiShardDir(paths$sim, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$log, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(paths$log, sprintf("shard_%02d.log", args$shard_id))
  PiLogStatus(log_path, sprintf("shard=%02d event=start run=%s", args$shard_id, config$run_label))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = GR_SCHEMA_VERSION,
    design_version = GR_DESIGN_VERSION
  )
  checksums <- GrCodeChecksums(
    file.path(paths$dev_root, "scripts", "manuscript", "pratt_interaction", "lib")
  )
  source_inventory <- GrSourceInventory(paths)
  started <- Sys.time()
  batches_written <- 0L
  stopped_early <- FALSE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    spec <- GrPopulationSpec(cell, paths)
    source_frame <- GrReadSourceCell(cell, paths, shard_id = args$shard_id)
    if (isTRUE(config$smoke)) {
      keep <- as.integer(source_frame$replicate_id) <= 12L
      source_frame <- source_frame[keep, , drop = FALSE]
    }
    GrAssertOwnership(source_frame, args$shard_id, args$shard_count)
    owned <- as.integer(source_frame$replicate_id)
    done <- PiCompletedIds(records, cell$design_id, cell$n)
    if (length(setdiff(done, owned)) > 0L) {
      PiStop(paste0("Unexpected derived IDs for ", cell$design_id))
    }
    todo <- owned[!owned %in% done]
    while (length(todo) > 0L) {
      if (!is.na(config$stop_after_batches) && batches_written >= config$stop_after_batches) {
        stopped_early <- TRUE
        break
      }
      take_n <- min(config$chunk_size, length(todo))
      take <- todo[seq_len(take_n)]
      todo <- todo[-seq_len(take_n)]
      batch_id <- PiNextBatchId(records, cell$design_id, cell$n)
      chunk <- source_frame[as.integer(source_frame$replicate_id) %in% take, , drop = FALSE]
      frame <- GrStandardizeChunk(chunk, spec, cell, args$shard_id, config$run_label)
      records <- GrPersistBatch(
        frame,
        cell,
        batch_id,
        records,
        shard_dir,
        log_path,
        config,
        args,
        checksums,
        source_inventory,
        started,
        length(c(done, take)),
        length(owned)
      )
      done <- c(done, take)
      batches_written <- batches_written + 1L
    }
    if (stopped_early) {
      break
    }
  }
  complete <- TRUE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    source_frame <- GrReadSourceCell(cell, paths, shard_id = args$shard_id)
    if (isTRUE(config$smoke)) {
      source_frame <- source_frame[as.integer(source_frame$replicate_id) <= 12L, , drop = FALSE]
    }
    owned <- as.integer(source_frame$replicate_id)
    done <- PiCompletedIds(records, cell$design_id, cell$n)
    if (length(done) != length(owned)) {
      complete <- FALSE
    }
  }
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    NA_integer_,
    config$run_label,
    cells,
    records,
    complete && !stopped_early
  )
  payload$schema_version <- GR_SCHEMA_VERSION
  payload$design_version <- GR_DESIGN_VERSION
  payload$analysis_version <- GR_ANALYSIS_VERSION
  payload$source_inventory <- source_inventory
  PiWriteCheckpoint(shard_dir, payload)
  GrTouchHeartbeat(shard_dir)
  PiLogStatus(
    log_path,
    sprintf(
      "shard=%02d event=finish complete=%s stopped_early=%s",
      args$shard_id,
      complete && !stopped_early,
      stopped_early
    )
  )
  out <- list(
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    complete = isTRUE(complete) && !isTRUE(stopped_early),
    stopped_early = stopped_early
  )
  return(out)
}

#' Status for all shards.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when ready to merge.
GrReportStatus <- function(args, paths) {
  cells <- GrCells()
  ready <- TRUE
  source_inventory <- tryCatch(GrSourceInventory(paths), error = function(err) NULL)
  if (is.null(source_inventory)) {
    cat("source_checksums=error\n")
    ready <- FALSE
  } else {
    cat(sprintf("source_v4=%s source_f1=%s\n", source_inventory$v4_parquet, source_inventory$f1_inventory_checksum))
  }
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    hb_age <- NA_real_
    if (file.exists(file.path(shard_dir, "heartbeat"))) {
      hb_age <- as.numeric(difftime(Sys.time(), file.info(file.path(shard_dir, "heartbeat"))$mtime, units = "secs"))
    }
    inspected <- tryCatch(
      {
        list(
          ok = TRUE,
          records = PiScanShard(
            shard_dir,
            read_ids = FALSE,
            schema_version = GR_SCHEMA_VERSION,
            design_version = GR_DESIGN_VERSION
          )
        )
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    if (!isTRUE(inspected$ok)) {
      ready <- FALSE
      cat(sprintf("shard=%d error=%s\n", shard_id, inspected$message))
      next
    }
    pieces <- vapply(seq_len(nrow(cells)), function(i) {
      ids <- PiCompletedIds(inspected$records, cells$design_id[[i]], cells$n[[i]])
      expected <- if (isTRUE(paths$smoke)) {
        length(PiOwnedReplicateIds(12L, shard_id, args$shard_count))
      } else {
        length(PiOwnedReplicateIds(GR_TARGET_REPS, shard_id, args$shard_count))
      }
      if (length(ids) != expected) {
        ready <<- FALSE
      }
      sprintf("%s=%d/%d", cells$design_id[[i]], length(ids), expected)
    }, character(1))
    n_batch <- length(inspected$records)
    failures <- 0L
    last_batch <- NA_character_
    if (n_batch > 0L) {
      last_batch <- max(vapply(inspected$records, function(record) record$finished_at, character(1)))
      failures <- sum(vapply(inspected$records, function(record) record$failure_count, integer(1)))
    }
    cat(sprintf(
      "shard=%d hb_age_sec=%s batches=%d failures=%d last_batch=%s %s\n",
      shard_id,
      if (is.finite(hb_age)) sprintf("%.0f", hb_age) else "NA",
      n_batch,
      failures,
      if (is.na(last_batch)) "NA" else last_batch,
      paste(pieces, collapse = " ")
    ))
  }
  return(isTRUE(ready) && !isTRUE(paths$smoke))
}

#' Invoke one shard in-process.
#'
#' @return Shard result.
GrInvokeShard <- function(shard_id, paths, chunk_size, stop_after = NA_integer_, smoke = TRUE) {
  if (is.na(stop_after)) {
    Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
  } else {
    Sys.setenv(PI_SMOKE_MAX_BATCHES = as.character(stop_after))
  }
  if (isTRUE(smoke)) {
    Sys.setenv(PI_GR_SMOKE = "1")
  } else {
    Sys.unsetenv("PI_GR_SMOKE")
  }
  args <- list(
    mode = if (isTRUE(smoke)) "smoke" else "analyze",
    shard_id = as.integer(shard_id),
    shard_count = 6L,
    chunk_size = as.integer(chunk_size),
    cores = 1L
  )
  out <- GrRunShard(args, paths)
  Sys.unsetenv("PI_SMOKE_MAX_BATCHES")
  return(out)
}

#' Development root helper.
#'
#' @return Absolute path.
GrDevelopmentRoot <- function() {
  env <- Sys.getenv("PI_DEV_ROOT", unset = "")
  if (nzchar(env) && dir.exists(env)) {
    return(normalizePath(env, mustWork = TRUE))
  }
  cwd <- normalizePath(getwd(), mustWork = TRUE)
  if (dir.exists(file.path(cwd, "scripts", "manuscript"))) {
    return(cwd)
  }
  root <- tryCatch(PiDevelopmentRoot(), error = function(err) NULL)
  if (!is.null(root) && dir.exists(file.path(root, "scripts", "manuscript"))) {
    return(root)
  }
  PiStop("Cannot locate Development/.")
}

#' Record one validation check.
#'
#' @return Updated list.
GrAddCheck <- function(checks, id, passed, label) {
  item <- list(id = id, passed = isTRUE(passed), label = label)
  if (isTRUE(passed)) {
    message("[PASS] ", id, ": ", label)
  } else {
    message("[FAIL] ", id, ": ", label)
  }
  checks[[length(checks) + 1L]] <- item
  return(checks)
}

#' Verify frozen sources, cells, counts, and shard ownership.
#'
#' @param paths Path list.
#' @return Logical.
GrSourceContract <- function(paths) {
  v4 <- PiReadJson(file.path(paths$v4_root, "merged", "completion.json"))
  if (!identical(v4$campaign, GR_V4_CAMPAIGN) || as.integer(v4$target_reps) != 100000L) {
    return(FALSE)
  }
  for (id in c("f3_sp_weak_c080", "f3_sp_primary_c040", "f3_sp_strong_c020")) {
    if (as.integer(v4$cells[[id]]) != 100000L) {
      return(FALSE)
    }
  }
  f1 <- PiReadJson(file.path(paths$f1_root, "merged", "replicates_v2", "completion.json"))
  f1_cells <- f1$cells
  if (is.data.frame(f1_cells)) {
    so <- any(
      f1_cells$design_id == "second_order" &
        as.integer(f1_cells$n) == 2000L &
        as.integer(f1_cells$n_reps) == 100000L
    )
  } else {
    so <- FALSE
    for (cell in f1_cells) {
      if (identical(cell$design_id, "second_order") && as.integer(cell$n) == 2000L) {
        so <- as.integer(cell$n_reps) == 100000L
      }
    }
  }
  if (!isTRUE(so)) {
    return(FALSE)
  }
  registry <- GrLoadV4Registry(paths)
  n_reg <- if (is.data.frame(registry$cells)) {
    nrow(registry$cells)
  } else {
    length(registry$cells)
  }
  if (n_reg != 3L) {
    return(FALSE)
  }
  ok <- TRUE
  cells <- GrCells()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    frame <- GrReadSourceCell(cell, paths)
    ids <- as.integer(frame$replicate_id)
    if (length(unique(ids)) != 100000L || anyDuplicated(ids) > 0L) {
      ok <- FALSE
    }
    expected <- 1L + ((ids - 1L) %% 6L)
    if (any(expected != as.integer(frame$shard_id))) {
      ok <- FALSE
    }
  }
  return(isTRUE(ok))
}

#' Compare recalculated regular-null spectra with the saved designs.
#'
#' @param paths Path list.
#' @return Logical.
GrV4SpectraAgree <- function(paths) {
  registry <- GrLoadV4Registry(paths)
  ok <- TRUE
  cells <- GrCells()
  cells <- cells[cells$source_campaign == GR_V4_CAMPAIGN, , drop = FALSE]
  for (i in seq_len(nrow(cells))) {
    spec <- GrPopulationSpec(cells[i, , drop = FALSE], paths)
    rec <- GrV4RegistryRow(registry, cells$design_id[[i]])
    ok <- ok &&
      isTRUE(all.equal(spec$alpha, as.numeric(rec$alpha), tolerance = 1e-12)) &&
      isTRUE(all.equal(spec$nu, as.numeric(rec$nu), tolerance = 1e-10)) &&
      isTRUE(all.equal(spec$mean, as.numeric(rec$mean_tn), tolerance = 1e-12)) &&
      isTRUE(all.equal(spec$var, as.numeric(rec$var_tn), tolerance = 1e-12)) &&
      isTRUE(all.equal(spec$q_n, as.numeric(rec$q_n), tolerance = 1e-12))
  }
  return(isTRUE(ok))
}

#' Davies versus Gaussian Monte Carlo on a tiny grid.
#'
#' @param paths Path list.
#' @return Logical.
GrDaviesMcAgree <- function(paths) {
  set.seed(2026092406L)
  cells <- GrCells()
  ok <- TRUE
  grid <- c(-2, -1, 0, 1, 2)
  for (i in seq_len(nrow(cells))) {
    spec <- GrPopulationSpec(cells[i, , drop = FALSE], paths)
    n_draw <- 8000L
    w <- matrix(stats::rnorm(n_draw * length(spec$alpha)), n_draw, length(spec$alpha))
    t <- as.numeric(w^2 %*% spec$alpha + w %*% spec$nu)
    z <- (t - spec$mean) / spec$sd
    dav <- GrRefCdf(grid, spec)
    emp <- vapply(grid, function(q) mean(z <= q), numeric(1))
    ok <- ok && all(abs(dav$cdf - emp) < 0.03)
  }
  return(isTRUE(ok))
}

#' Rank-deficient handling: zero alpha has numerically zero linear coordinate.
#'
#' @param paths Path list.
#' @return Logical.
GrZeroEigenCheck <- function(paths) {
  cells <- GrCells()
  ok <- TRUE
  for (i in seq_len(nrow(cells))) {
    spec <- GrPopulationSpec(cells[i, , drop = FALSE], paths)
    zero <- abs(spec$alpha) <= 1e-12
    if (any(zero) && any(abs(spec$nu[zero]) > 1e-10)) {
      ok <- FALSE
    }
    cs <- spec$complete_square
    if (any(abs(cs$lambda) <= 1e-15)) {
      ok <- FALSE
    }
    if (!is.finite(cs$shift)) {
      ok <- FALSE
    }
  }
  return(isTRUE(ok))
}

#' One-pass versus six-shard standardization of fixed IDs.
#'
#' @param paths Path list.
#' @return Logical.
GrOneVsSixAgree <- function(paths) {
  cells <- GrCells()
  ok <- TRUE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    spec <- GrPopulationSpec(cell, paths)
    src <- GrReadSourceCell(cell, paths, replicate_ids = 1:12)
    sequential <- GrStandardizeChunk(src, spec, cell, src$shard_id, "check")
    by_shard <- list()
    for (s in 1:6) {
      part <- src[as.integer(src$shard_id) == s, , drop = FALSE]
      if (nrow(part) < 1L) {
        next
      }
      by_shard[[length(by_shard) + 1L]] <- GrStandardizeChunk(part, spec, cell, s, "check")
    }
    six <- do.call(rbind, by_shard)
    six <- six[order(six$replicate_id), , drop = FALSE]
    sequential <- sequential[order(sequential$replicate_id), , drop = FALSE]
    ok <- ok && isTRUE(all.equal(sequential$z_emp, six$z_emp, tolerance = 1e-15))
  }
  return(isTRUE(ok))
}

#' Copy 12 source rows per cell into an isolated fixture.
#'
#' @param paths Path list.
#' @return Invisible NULL.
GrWriteSmokeFixture <- function(paths) {
  dir.create(paths$fixture, recursive = TRUE, showWarnings = FALSE)
  cells <- GrCells()
  prod_paths <- paths
  prod_paths$smoke <- FALSE
  prod_paths$fixture <- ""
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    src <- GrReadSourceCell(cell, prod_paths, replicate_ids = 1:12)
    arrow::write_parquet(src, file.path(paths$fixture, paste0(cell$design_id, ".parquet")))
  }
  return(invisible(NULL))
}

#' Persist/restart self-test.
#'
#' @param dev_root Development directory.
#' @return Logical.
GrPersistSelfTest <- function(dev_root) {
  root <- tempfile("gr_persist_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- GrPaths(dev_root, smoke = TRUE)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$fixture <- file.path(root, "source_fixture")
  paths$merged <- file.path(root, "merged", "derived_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  GrWriteSmokeFixture(paths)
  first <- GrInvokeShard(1L, paths, 2L, stop_after = 1L, smoke = TRUE)
  files <- PiListBatchFiles(PiShardDir(paths$sim, 1L))
  if (length(files) != 1L) {
    return(FALSE)
  }
  sha1 <- digest::digest(files[[1L]], algo = "sha256", file = TRUE)
  mtime1 <- file.info(files[[1L]])$mtime
  resumed <- GrInvokeShard(1L, paths, 2L, stop_after = NA_integer_, smoke = TRUE)
  sha2 <- digest::digest(files[[1L]], algo = "sha256", file = TRUE)
  mtime2 <- file.info(files[[1L]])$mtime
  ok <- isTRUE(first$stopped_early) &&
    isTRUE(resumed$complete) &&
    identical(sha1, sha2) &&
    identical(as.numeric(mtime1), as.numeric(mtime2))
  return(isTRUE(ok))
}

#' Write one tiny refusal-test batch.
#'
#' @return Invisible NULL.
GrWriteRefusalBatch <- function(
    paths,
    shard_id,
    replicate_id,
    batch_id,
    run_label,
    schema_version = GR_SCHEMA_VERSION,
    source_campaign = GR_V4_CAMPAIGN
) {
  cell <- GrCells()[1L, , drop = FALSE]
  shard_dir <- PiShardDir(paths$sim, shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  frame <- GrEmptyFrame(1L)
  frame$schema_version[[1L]] <- schema_version
  frame$run_label[[1L]] <- run_label
  frame$source_campaign[[1L]] <- source_campaign
  frame$design_id[[1L]] <- cell$design_id
  frame$n[[1L]] <- cell$n
  frame$replicate_id[[1L]] <- as.integer(replicate_id)
  frame$shard_id[[1L]] <- as.integer(shard_id)
  frame$kappa_ab[[1L]] <- 0
  frame$mu_t[[1L]] <- 0
  frame$sigma_t[[1L]] <- 1
  frame$z_emp[[1L]] <- 0
  frame$finite_ok[[1L]] <- TRUE
  frame$source_finite_ok[[1L]] <- TRUE
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, run_label)
  )
  manifest <- list(
    campaign = GR_CAMPAIGN,
    schema_version = schema_version,
    design_version = GR_DESIGN_VERSION,
    analysis_version = GR_ANALYSIS_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    shard_id = as.integer(shard_id),
    shard_count = 6L,
    batch_id = as.integer(batch_id),
    run_label = run_label,
    source_campaign = source_campaign,
    master_seed = NA_integer_,
    target_reps = 12L,
    row_count = 1L,
    replicate_ids = as.integer(replicate_id),
    replicate_id_first = as.integer(replicate_id),
    replicate_id_last = as.integer(replicate_id),
    failure_count = 0L
  )
  PiCommitBatch(frame, path, manifest)
  return(invisible(NULL))
}

#' Run merge in a temp tree and expect failure.
#'
#' @return TRUE if merge stopped.
GrMergeShouldFail <- function(dev_root, setup, smoke = TRUE) {
  root <- tempfile("gr_merge_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- GrPaths(dev_root, smoke = smoke)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "derived_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  paths$smoke <- isTRUE(smoke)
  setup(paths)
  args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    chunk_size = 2L,
    cores = 1L
  )
  refused <- tryCatch(
    {
      GrMerge(args, paths)
      FALSE
    },
    error = function(err) {
      return(TRUE)
    }
  )
  return(isTRUE(refused))
}

#' Merge-refusal self-test.
#'
#' @param dev_root Development directory.
#' @return Logical.
GrMergeRefusalSelfTest <- function(dev_root) {
  missing <- GrMergeShouldFail(dev_root, function(paths) invisible(NULL))
  duplicate <- GrMergeShouldFail(dev_root, function(paths) {
    for (shard_id in 1:6) {
      rid <- if (shard_id == 2L) 1L else shard_id
      GrWriteRefusalBatch(paths, shard_id, rid, 1L, "smoke")
    }
    return(invisible(NULL))
  })
  checksum_bad <- GrMergeShouldFail(dev_root, function(paths) {
    for (shard_id in 1:6) {
      GrWriteRefusalBatch(paths, shard_id, shard_id, 1L, "smoke")
    }
    files <- PiListBatchFiles(PiShardDir(paths$sim, 1L))
    raw <- readBin(files[[1L]], what = "raw", n = file.info(files[[1L]])$size)
    raw[[length(raw)]] <- as.raw(bitwXor(as.integer(raw[[length(raw)]]), 1L))
    writeBin(raw, files[[1L]])
    return(invisible(NULL))
  })
  smoke_in_prod <- GrMergeShouldFail(
    dev_root,
    function(paths) {
      for (shard_id in 1:6) {
        GrWriteRefusalBatch(paths, shard_id, shard_id, 1L, "smoke")
      }
      return(invisible(NULL))
    },
    smoke = FALSE
  )
  wrong_source <- GrMergeShouldFail(dev_root, function(paths) {
    for (shard_id in 1:6) {
      GrWriteRefusalBatch(
        paths,
        shard_id,
        shard_id,
        1L,
        "smoke",
        source_campaign = "figure3_saddlepoint_v2"
      )
    }
    return(invisible(NULL))
  })
  ok <- isTRUE(missing) &&
    isTRUE(duplicate) &&
    isTRUE(checksum_bad) &&
    isTRUE(smoke_in_prod) &&
    isTRUE(wrong_source)
  return(isTRUE(ok))
}

#' Plot-isolation self-test.
#'
#' @param dev_root Development directory.
#' @return Logical.
GrPlotIsolationSelfTest <- function(dev_root) {
  root <- tempfile("gr_plot_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- GrPaths(dev_root, smoke = TRUE)
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "derived_v1")
  paths$inventory <- file.path(root, "merged", "inventory.json")
  paths$completion <- file.path(root, "merged", "completion.json")
  paths$plotdata <- file.path(paths$tables, "gaussian_reference_plotdata.rds")
  refused <- tryCatch(
    {
      GrPlot(paths)
      FALSE
    },
    error = function(err) {
      return(grepl("plotdata|RDS|rds", conditionMessage(err), ignore.case = TRUE))
    }
  )
  dir.create(paths$tables, recursive = TRUE, showWarnings = FALSE)
  saveRDS(GrDummyPlotdata(), paths$plotdata)
  drew <- tryCatch(
    {
      GrPlot(paths)
      file.exists(file.path(paths$figures, "figure4.pdf"))
    },
    error = function(err) {
      return(FALSE)
    }
  )
  return(isTRUE(refused) && isTRUE(drew))
}

#' Validation checks required before production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
GrValidate <- function(args, paths, lib_dir) {
  checks <- list()
  checks <- GrAddCheck(
    checks,
    "V1",
    GrSourceContract(paths),
    "frozen sources, cells, 100000 IDs, and shard ownership validate"
  )
  checks <- GrAddCheck(
    checks,
    "V2",
    GrV4SpectraAgree(paths),
    "v4 population spectra match the frozen registry"
  )
  checks <- GrAddCheck(
    checks,
    "V3",
    GrSingularIdentities()$passed,
    "singular s_Y^2 and Xi identities hold"
  )
  checks <- GrAddCheck(
    checks,
    "V4",
    GrZeroEigenCheck(paths),
    "zero eigenvalues have vanishing linear coordinates and a finite shift"
  )
  checks <- GrAddCheck(
    checks,
    "V5",
    GrDaviesMcAgree(paths),
    "Davies CDF agrees with a small Gaussian Monte Carlo grid"
  )
  checks <- GrAddCheck(
    checks,
    "V6",
    GrOneVsSixAgree(paths),
    "one-pass and six-shard standardization agree on fixed IDs"
  )
  checks <- GrAddCheck(
    checks,
    "V7",
    GrPersistSelfTest(paths$dev_root),
    "interrupted shard resumes without rewriting a verified batch"
  )
  checks <- GrAddCheck(
    checks,
    "V8",
    GrMergeRefusalSelfTest(paths$dev_root),
    "merge rejects missing shards, duplicates, checksums, smoke, and wrong sources"
  )
  checks <- GrAddCheck(
    checks,
    "V9",
    GrPlotIsolationSelfTest(paths$dev_root),
    "plot mode reads only the frozen plot-data RDS"
  )
  all_pass <- all(vapply(checks, function(item) item$passed, logical(1)))
  dir.create(dirname(paths$validation), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    campaign = GR_CAMPAIGN,
    schema_version = GR_SCHEMA_VERSION,
    design_version = GR_DESIGN_VERSION,
    analysis_version = GR_ANALYSIS_VERSION,
    created_at = PiTimestamp(),
    all_pass = all_pass,
    source_checksums = as.list(GrCodeChecksums(lib_dir)),
    frozen_sources = GrSourceInventory(paths),
    checks = checks
  )
  PiWriteJsonAtomic(payload, paths$validation, pretty = TRUE)
  if (!isTRUE(all_pass)) {
    PiStop("Validation failed. See validation.json.")
  }
  GrAppendProgress(
    paths,
    "Gaussian-reference v2 validation passed",
    c(
      "- Frozen v4 and Figure 1 sources, spectra, and Davies checks passed.",
      "- Restart, merge-refusal, and plot-isolation self-tests passed.",
      paste0("- v4 parquet: ", payload$frozen_sources$v4_parquet, "."),
      paste0("- Figure 1 inventory: ", payload$frozen_sources$f1_inventory_checksum, ".")
    )
  )
  message("All Gaussian-reference validation checks passed.")
  return(invisible(NULL))
}

#' Six-shard smoke protocol with interrupt/resume.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
GrSmokeProtocol <- function(paths) {
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  GrWriteSmokeFixture(paths)
  message("Smoke: shard 1 first batch only")
  GrInvokeShard(1L, paths, 2L, stop_after = 1L, smoke = TRUE)
  first_dir <- PiShardDir(paths$sim, 1L)
  first_files <- PiListBatchFiles(first_dir)
  if (length(first_files) != 1L) {
    PiStop("Smoke interrupt did not leave exactly one verified batch.")
  }
  first_info <- file.info(first_files[[1L]])
  first_sha <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  message("Smoke: resume shard 1")
  GrInvokeShard(1L, paths, 2L, stop_after = NA_integer_, smoke = TRUE)
  after_sha <- digest::digest(first_files[[1L]], algo = "sha256", file = TRUE)
  if (!identical(first_sha, after_sha) ||
    !identical(as.numeric(first_info$mtime), as.numeric(file.info(first_files[[1L]])$mtime))) {
    PiStop("Smoke restart modified the first verified batch.")
  }
  for (shard_id in 2:6) {
    message("Smoke: shard ", shard_id)
    GrInvokeShard(shard_id, paths, 2L, stop_after = NA_integer_, smoke = TRUE)
  }
  smoke_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    chunk_size = 2L,
    cores = 1L
  )
  GrMerge(smoke_args, paths)
  GrPlot(paths)
  GrAppendProgress(
    paths,
    "Gaussian-reference v2 smoke passed",
    c(
      "- Six-shard smoke processed 12 source rows in each of four cells.",
      "- Shard 1 interrupt/resume left the first batch checksum and mtime unchanged."
    )
  )
  message("Smoke protocol passed.")
  return(invisible(NULL))
}

#' Read all verified derived shard parquet files.
#'
#' @param sim_root Simulation root.
#' @return Combined data frame.
GrReadShards <- function(sim_root) {
  frames <- list()
  for (shard_id in 1:6) {
    shard_dir <- PiShardDir(sim_root, shard_id)
    records <- PiScanShard(
      shard_dir,
      read_ids = FALSE,
      schema_version = GR_SCHEMA_VERSION,
      design_version = GR_DESIGN_VERSION
    )
    for (record in records) {
      frames[[length(frames) + 1L]] <- arrow::read_parquet(record$path)
    }
  }
  if (length(frames) < 1L) {
    return(GrEmptyFrame(0L))
  }
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  return(out)
}

#' Analysis-only benchmark from smoke timing.
#'
#' @param elapsed_sec Observed smoke seconds for six shards of 12 rows/cell.
#' @param paths Path list.
#' @return Named list.
GrBenchmark <- function(elapsed_sec, paths) {
  n_smoke <- 12L * 4L
  n_prod_shard <- (GR_TARGET_REPS / 6L) * 4L
  projected <- (as.numeric(elapsed_sec) / n_smoke) * n_prod_shard
  message(sprintf("Projected 6-shard wall ≈ %.1f min", projected / 60))
  if (is.finite(projected) && projected > 2 * 3600) {
    PiStop(sprintf(
      "Projected six-shard wall time is %.1f hours (> 2). Stop for review.",
      projected / 3600
    ))
  }
  GrAppendProgress(
    paths,
    "Gaussian-reference v2 benchmark",
    c(sprintf("- Projected six-shard wall ≈ %.1f min.", projected / 60))
  )
  return(list(projected_sec = projected))
}
