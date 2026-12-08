# Figure 6. Asymmetric regular-null calibration.

F3V8_CAMPAIGN <- "figure3_saddlepoint_beta_b_production_v8"
F3V8_SCHEMA_VERSION <- "8.0.0"
F3V8_DESIGN_VERSION <- "2026-09-24-10"
F3V8_MASTER_SEED <- 2026092410L
F3V8_N <- 5000L
F3V8_MU_A <- 0.5
F3V8_ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10)
F3V8_ALLOWED_BETA_B <- c(0.15, 0.30, 0.60)
F3V8_TARGETS <- list(
  f3_sp_beta_b_015_n005k = list(
    beta_b = 0.15,
    alpha_pos = 2.100561396895e-4,
    alpha_neg = -1.445711768459e-5,
    q_n = 0.287054001888,
    eig_ratio = 14.5296001784,
    skew = 1.06364010249,
    wald_p01 = 0.029384
  ),
  f3_sp_beta_b_030_n005k = list(
    beta_b = 0.30,
    alpha_pos = 2.04851633082e-4,
    alpha_neg = -2.13653945499e-5,
    q_n = 0.149666295471,
    eig_ratio = 9.588010771515,
    skew = 0.556211589824,
    wald_p01 = 0.016493
  ),
  f3_sp_beta_b_060_n005k = list(
    beta_b = 0.60,
    alpha_pos = 1.857671876652e-4,
    alpha_neg = -3.870836413584e-5,
    q_n = 0.086023252670,
    eig_ratio = 4.79914849962,
    skew = 0.281387549322,
    wald_p01 = 0.011941
  )
)

.F3v8SelectionCache <- NULL

#' Path to the Figure 6 simulation settings.
#'
#' @param dev_root Development directory.
#' @return Character path.
F3v8SelectionPath <- function(dev_root) {
  return(file.path(dev_root, "docs", "figure3v8_manual_selection.md"))
}

#' Map a numeric beta_B to one of the three allowed values.
#'
#' @param value Candidate coefficient.
#' @return Matched allowed value.
F3v8MatchBeta <- function(value) {
  idx <- which(abs(F3V8_ALLOWED_BETA_B - as.numeric(value)) < 1e-10)
  if (length(idx) != 1L) {
    PiStop(paste0("beta_B=", value, " is not in {0.15, 0.30, 0.60}."))
  }
  return(F3V8_ALLOWED_BETA_B[[idx]])
}

#' Read and validate the Figure 6 simulation settings.
#'
#' @param dev_root Development directory.
#' @return Named list.
F3v8ReadSelection <- function(dev_root) {
  path <- F3v8SelectionPath(dev_root)
  if (!file.exists(path)) {
    PiStop(paste0(
      "docs/figure3v8_manual_selection.md is missing. ",
      "Stage 2 is blocked until the author records a selection."
    ))
  }
  text <- paste(readLines(path, warn = FALSE), collapse = "\n")
  match <- regexec("```json[[:space:]]*\n([\\s\\S]*?)\n```", text, perl = TRUE)
  captured <- regmatches(text, match)[[1]]
  if (length(captured) < 2L) {
    PiStop("The selection file must contain a fenced JSON decision block.")
  }
  parsed <- jsonlite::fromJSON(captured[[2]])
  required <- c(
    "review_date",
    "authorization",
    "target_reps",
    "selected_beta_b",
    "rationale"
  )
  missing <- setdiff(required, names(parsed))
  if (length(missing) > 0L) {
    PiStop(paste0(
      "Selection JSON is missing: ",
      paste(missing, collapse = ", "),
      "."
    ))
  }
  if (!identical(as.character(parsed$authorization), "launch_v8")) {
    PiStop("Selection authorization must be exactly launch_v8.")
  }
  if (!nzchar(as.character(parsed$review_date))) {
    PiStop("Selection review_date is empty.")
  }
  if (!nzchar(as.character(parsed$rationale))) {
    PiStop("Selection rationale is empty.")
  }
  raw_beta <- as.numeric(parsed$selected_beta_b)
  if (length(raw_beta) < 1L) {
    PiStop("selected_beta_b is empty. Stage 2 is blocked.")
  }
  selected <- sort(unique(vapply(raw_beta, F3v8MatchBeta, numeric(1))))
  target_reps <- as.integer(parsed$target_reps)
  if (is.na(target_reps) || target_reps < 1L) {
    PiStop("target_reps must be a positive integer.")
  }
  sha <- digest::digest(path, algo = "sha256", file = TRUE)
  out <- list(
    path = path,
    review_date = as.character(parsed$review_date),
    authorization = as.character(parsed$authorization),
    rationale = as.character(parsed$rationale),
    selected_beta_b = selected,
    target_reps = target_reps,
    sha256 = sha
  )
  return(out)
}

#' Store the loaded selection for later cell lookup.
#'
#' @param selection Selection list.
#' @return Invisible NULL.
F3v8SetSelection <- function(selection) {
  .F3v8SelectionCache <<- selection
  return(invisible(NULL))
}

#' Return the loaded selection.
#'
#' @return Named list.
F3v8Selection <- function() {
  if (is.null(.F3v8SelectionCache)) {
    PiStop("The v8 selection has not been loaded.")
  }
  return(.F3v8SelectionCache)
}

#' Confirm CLI arguments match the written selection.
#'
#' @param args Parsed arguments.
#' @param selection Selection list.
#' @return Invisible NULL.
F3v8AssertArgsMatchSelection <- function(args, selection) {
  smoke <- identical(args$mode, "smoke")
  if (!isTRUE(smoke) && args$mode %in% c("production", "merge", "status")) {
    if (!identical(as.integer(args$target_reps), as.integer(selection$target_reps))) {
      PiStop(sprintf(
        "--target-reps must equal the selected count %d.",
        selection$target_reps
      ))
    }
  }
  return(invisible(NULL))
}

#' Define the three asymmetric regular-null settings.
#'
#' @return Data frame.
F3v8Catalog <- function() {
  raw <- data.frame(
    design_id = c(
      "f3_sp_beta_b_015_n005k",
      "f3_sp_beta_b_030_n005k",
      "f3_sp_beta_b_060_n005k"
    ),
    role = c("greater_quadratic", "reference", "greater_linear"),
    n = F3V8_N,
    beta_a = 0,
    beta_b = F3V8_ALLOWED_BETA_B,
    beta_ab = 0,
    mu_a = F3V8_MU_A,
    mu_b = 0,
    stringsAsFactors = FALSE
  )
  raw$c0 <- 0.5 * raw$beta_b
  return(raw)
}

#' Return the configured settings in ascending beta_B order.
#'
#' @return Data frame.
F3v8Cells <- function() {
  catalog <- F3v8Catalog()
  selected <- F3v8Selection()$selected_beta_b
  keep <- vapply(catalog$beta_b, function(beta_b) {
    return(any(abs(selected - beta_b) < 1e-10))
  }, logical(1))
  out <- catalog[keep, , drop = FALSE]
  rownames(out) <- NULL
  if (nrow(out) < 1L) {
    PiStop("No production cells match the written selection.")
  }
  return(out)
}

#' Print campaign identity for the current mode.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Invisible NULL.
F3v8PrintBanner <- function(args, paths) {
  selection <- F3v8Selection()
  message(sprintf(
    "campaign=%s schema=%s design=%s seed=%d cells=%s mode=%s path=%s selection=%s",
    F3V8_CAMPAIGN,
    F3V8_SCHEMA_VERSION,
    F3V8_DESIGN_VERSION,
    F3V8_MASTER_SEED,
    paste(F3v8Cells()$design_id, collapse = ","),
    args$mode,
    paths$run_root,
    selection$sha256
  ))
  return(invisible(NULL))
}

#' Analysis paths, with smoke output in a separate directory.
#'
#' @param dev_root Development directory.
#' @param smoke Logical smoke run.
#' @return Named list of paths.
F3v8Paths <- function(dev_root, smoke = FALSE) {
  base <- file.path(
    dev_root,
    "simulations",
    "manuscript",
    "pratt_interaction",
    F3V8_CAMPAIGN
  )
  log_base <- file.path(
    dev_root,
    "logs",
    "manuscript",
    "pratt_interaction",
    F3V8_CAMPAIGN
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
    designs = file.path(run_root, "designs.json"),
    validation = file.path(base, "validation", "validation.json"),
    exact = file.path(base, "exact"),
    merged = file.path(run_root, "merged", "replicates"),
    completion = file.path(run_root, "merged", "completion.json"),
    selection = F3v8SelectionPath(dev_root),
    smoke = isTRUE(smoke)
  )
  return(out)
}

#' Driver usage with literal commands.
#'
#' @return Character string.
F3v8Usage <- function() {
  text <- paste(
    sep = "\n",
    "Usage: Rscript scripts/manuscript/pratt_interaction/figure5.R \\",
    "  --mode validate|exact|smoke|production|status|merge|plot \\",
    "  [--shard-id 1..6] [--shard-count 6] [--target-reps 100000] \\",
    "  [--batch-size 250] [--seed 2026092410]",
    "",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R --mode validate --seed 2026092410",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R --mode exact --seed 2026092410",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R --mode smoke --seed 2026092410",
    "Rscript scripts/manuscript/pratt_interaction/figure5.R \\",
    "  --mode production --shard-id 1 --shard-count 6 \\",
    "  --target-reps 100000 --batch-size 250 --seed 2026092410"
  )
  return(text)
}

#' Parse the Figure 6 simulation arguments.
#'
#' @param argv Character vector.
#' @return Named list.
F3v8ParseArgs <- function(argv) {
  spec <- list(
    mode = NA_character_,
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 100000L,
    batch_size = 250L,
    seed = F3V8_MASTER_SEED
  )
  integer_names <- c(
    "shard_id",
    "shard_count",
    "target_reps",
    "batch_size",
    "seed"
  )
  if (length(argv) < 1L) {
    PiStop(F3v8Usage())
  }
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[[i]]
    if (!startsWith(token, "--")) {
      PiStop(paste0("Unexpected argument: ", token, "\n", F3v8Usage()))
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
  modes <- c(
    "validate",
    "exact",
    "smoke",
    "production",
    "status",
    "merge",
    "plot"
  )
  if (!spec$mode %in% modes) {
    PiStop(paste0("--mode must be one of: ", paste(modes, collapse = ", "), "."))
  }
  if (!spec$shard_count %in% c(1L, 6L)) {
    PiStop("--shard-count must be 1 or 6.")
  }
  if (!identical(as.integer(spec$seed), F3V8_MASTER_SEED)) {
    PiStop("--seed must be 2026092410.")
  }
  if (identical(spec$mode, "production") && is.na(spec$shard_id)) {
    PiStop("--shard-id is required for production.")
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
F3v8IsSmoke <- function(args) {
  smoke <- identical(args$mode, "smoke") ||
    identical(Sys.getenv("PI_F3V8_SMOKE", unset = ""), "1")
  return(isTRUE(smoke))
}

#' Compute checksums for the Figure 6 code and simulation settings.
#'
#' @param lib_dir Library directory.
#' @return Named character vector.
F3v8SourceChecksums <- function(lib_dir) {
  files <- c(
    file.path(dirname(lib_dir), "figure5.R"),
    file.path(lib_dir, "figure3v8_run.R"),
    file.path(lib_dir, "figure3v8_output.R"),
    F3v8SelectionPath(normalizePath(file.path(lib_dir, "..", "..", "..", ".."), mustWork = TRUE))
  )
  hashes <- vapply(
    files,
    function(path) {
      digest::digest(path, algo = "sha256", file = TRUE)
    },
    character(1)
  )
  names(hashes) <- basename(files)
  return(hashes)
}

#' Allocate the replicate results.
#'
#' @param n_rows Number of rows.
#' @return Data frame.
F3v8EmptyFrame <- function(n_rows) {
  frame <- F3v6EmptyFrame(n_rows)
  frame$campaign <- F3V8_CAMPAIGN
  frame$schema_version <- F3V8_SCHEMA_VERSION
  frame$design_version <- F3V8_DESIGN_VERSION
  return(frame)
}

#' Metadata copied into designs and summaries.
#'
#' @return Named list.
F3v8SelectionMeta <- function() {
  selection <- F3v8Selection()
  out <- list(
    review_date = selection$review_date,
    authorization = selection$authorization,
    selected_beta_b = selection$selected_beta_b,
    target_reps = as.integer(selection$target_reps),
    sha256 = selection$sha256
  )
  return(out)
}

#' Write designs.json from the selected population spectra.
#'
#' @param paths Path list.
#' @return Cell data frame with spectrum columns.
F3v8WriteDesigns <- function(paths) {
  selection <- F3v8Selection()
  if (file.exists(paths$designs)) {
    existing <- PiReadJson(paths$designs)
    if (!identical(existing$campaign, F3V8_CAMPAIGN) ||
      !identical(existing$schema_version, F3V8_SCHEMA_VERSION) ||
      !identical(existing$design_version, F3V8_DESIGN_VERSION)) {
      PiStop("Existing designs.json has incompatible campaign metadata.")
    }
    if (!identical(as.character(existing$selection$sha256), selection$sha256)) {
      PiStop("Existing designs.json does not match the current selection checksum.")
    }
  }
  cells <- F3v8Cells()
  specs <- lapply(seq_len(nrow(cells)), function(i) {
    return(F3v7PopulationSpec(cells$beta_b[[i]], cells$n[[i]]))
  })
  cells$s_y2 <- vapply(specs, function(spec) spec$s_y2, numeric(1))
  cells$q_n <- vapply(specs, function(spec) spec$q_n, numeric(1))
  cells$mean_tn <- vapply(specs, function(spec) spec$mean, numeric(1))
  cells$var_tn <- vapply(specs, function(spec) spec$var, numeric(1))
  cells$eig_ratio <- vapply(specs, function(spec) spec$eig_ratio, numeric(1))
  cells$skew <- vapply(specs, function(spec) spec$skew, numeric(1))
  payload <- list(
    campaign = F3V8_CAMPAIGN,
    schema_version = F3V8_SCHEMA_VERSION,
    design_version = F3V8_DESIGN_VERSION,
    master_seed = F3V8_MASTER_SEED,
    selection = F3v8SelectionMeta(),
    cells = lapply(seq_len(nrow(cells)), function(i) {
      spec <- specs[[i]]
      item <- list(
        design_id = cells$design_id[[i]],
        role = cells$role[[i]],
        c0 = cells$c0[[i]],
        beta_a = 0,
        beta_b = cells$beta_b[[i]],
        beta_ab = 0,
        n = as.integer(cells$n[[i]]),
        s_y2 = spec$s_y2,
        q_n = spec$q_n,
        mean_tn = spec$mean,
        var_tn = spec$var,
        eig_ratio = spec$eig_ratio,
        skew = spec$skew,
        alpha = spec$alpha,
        nu = spec$nu,
        nu_sq = spec$nu_sq,
        l = spec$l,
        xi = spec$xi
      )
      return(item)
    })
  )
  dir.create(dirname(paths$designs), recursive = TRUE, showWarnings = FALSE)
  PiWriteJsonAtomic(payload, paths$designs, pretty = TRUE)
  return(cells)
}

#' Persistence self-test used by validate.
#'
#' @param dev_root Development directory.
#' @return Logical.
F3v8PersistSelfTest <- function(dev_root) {
  root <- tempfile("f3v8_persist_")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  paths <- F3v8Paths(dev_root, smoke = TRUE)
  paths$run_root <- root
  paths$sim <- root
  paths$log <- file.path(root, "logs")
  paths$designs <- file.path(root, "designs.json")
  paths$tables <- file.path(root, "tables")
  paths$figures <- file.path(root, "figures")
  paths$merged <- file.path(root, "merged", "replicates")
  paths$completion <- file.path(root, "merged", "completion.json")
  F3v8WriteDesigns(paths)
  Sys.setenv(PI_F3V8_SMOKE = "1")
  Sys.setenv(PI_F3V8_STOP_AFTER_BATCHES = "1")
  args <- list(
    mode = "smoke",
    shard_id = 1L,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 1L,
    seed = F3V8_MASTER_SEED
  )
  first <- F3v8RunShard(args, paths)
  Sys.unsetenv("PI_F3V8_STOP_AFTER_BATCHES")
  resumed <- F3v8RunShard(args, paths)
  noop <- F3v8RunShard(args, paths)
  frame <- F3v4ReadShards(paths$sim)
  frame <- frame[frame$shard_id == 1L, , drop = FALSE]
  owned <- PiOwnedReplicateIds(12L, 1L, 6L)
  no_dups <- anyDuplicated(frame[, c("design_id", "replicate_id")]) == 0L
  complete <- TRUE
  for (design_id in F3v8Cells()$design_id) {
    ids <- frame$replicate_id[frame$design_id == design_id]
    if (!setequal(ids, owned)) {
      complete <- FALSE
    }
  }
  restart_ok <- isTRUE(first$stopped_early) &&
    isTRUE(resumed$complete) &&
    isTRUE(noop$complete) &&
    isTRUE(no_dups) &&
    isTRUE(complete)
  merge_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 1L,
    seed = F3V8_MASTER_SEED
  )
  refused <- tryCatch(
    {
      F3v8Merge(merge_args, paths)
      FALSE
    },
    error = function(err) {
      return(TRUE)
    }
  )
  Sys.unsetenv("PI_F3V8_SMOKE")
  return(isTRUE(restart_ok) && isTRUE(refused))
}

#' Validate the Figure 6 simulation.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @param lib_dir Library directory.
#' @return Invisible NULL.
F3v8Validate <- function(args, paths, lib_dir) {
  checks <- list()
  selection <- F3v8Selection()
  cells <- F3v8WriteDesigns(paths)
  expected_ids <- F3v8Catalog()$design_id[
    F3v8Catalog()$beta_b %in% selection$selected_beta_b
  ]
  checks <- F3v4AddCheck(
    checks,
    "V1",
    identical(cells$design_id, expected_ids) &&
      isTRUE(all(diff(cells$beta_b) > 0)),
    "registry has the selected cells in ascending beta_B order"
  )
  checks <- F3v4AddCheck(
    checks,
    "V2",
    identical(as.integer(selection$target_reps), 100000L) ||
      identical(as.integer(selection$target_reps), as.integer(args$target_reps)),
    "selection target count is recorded"
  )
  spec_ok <- TRUE
  details <- character()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    spec <- F3v7PopulationSpec(cell$beta_b, cell$n)
    tgt <- F3V8_TARGETS[[cell$design_id]]
    c0_ok <- abs(0.5 * cell$beta_b - cell$c0) < 1e-12
    var_ok <- abs(1 + cell$beta_b^2 - spec$s_y2) < 1e-12
    xi <- spec$xi
    eig_xi <- eigen(0.5 * (xi + t(xi)), symmetric = TRUE)$values
    pos <- max(spec$alpha)
    neg <- min(spec$alpha)
    cell_ok <- isTRUE(c0_ok) &&
      isTRUE(var_ok) &&
      isTRUE(all(abs(xi - t(xi)) < 1e-15)) &&
      isTRUE(all(eig_xi >= -1e-12)) &&
      F3v6Close(pos, tgt$alpha_pos) &&
      F3v6Close(neg, tgt$alpha_neg) &&
      F3v6Close(spec$q_n, tgt$q_n) &&
      F3v6Close(spec$eig_ratio, tgt$eig_ratio) &&
      F3v6Close(spec$skew, tgt$skew)
    spec_ok <- spec_ok && cell_ok
    details <- c(details, sprintf("%s q_N=%.12f", cell$design_id, spec$q_n))
  }
  checks <- F3v4AddCheck(
    checks,
    "V3",
    spec_ok,
    paste("population spectra match the table;", paste(details, collapse = "; "))
  )
  checks <- F3v4AddCheck(
    checks,
    "V4",
    min(F3V8_ALPHAS) >= 0.001,
    "no configured significance level is below 0.001"
  )
  owned_ok <- TRUE
  all_ids <- integer()
  target <- as.integer(selection$target_reps)
  for (shard_id in 1:6) {
    ids <- PiOwnedReplicateIds(target, shard_id, 6L)
    if (length(intersect(all_ids, ids)) > 0L) {
      owned_ok <- FALSE
    }
    all_ids <- c(all_ids, ids)
  }
  checks <- F3v4AddCheck(
    checks,
    "V5",
    isTRUE(owned_ok) && identical(sort(all_ids), seq_len(target)),
    "six-shard ownership is disjoint and exhaustive"
  )
  agree <- TRUE
  repro <- TRUE
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    for (k in 1:12) {
      stream <- PiReplicateStream(
        F3V8_MASTER_SEED,
        F3V8_CAMPAIGN,
        cell$design_id,
        cell$n,
        as.integer(k)
      )
      first <- F3v6SimulateOne(stream, cell, check_package = TRUE)
      second <- F3v6SimulateOne(stream, cell, check_package = FALSE)
      agree <- agree && isTRUE(first$package_agree) && isTRUE(first$finite_ok)
      repro <- repro &&
        isTRUE(all.equal(first$kappa_ab, second$kappa_ab, tolerance = 1e-12)) &&
        isTRUE(all.equal(first$p_saddle, second$p_saddle, tolerance = 1e-12))
    }
  }
  checks <- F3v4AddCheck(
    checks,
    "V6",
    agree,
    "wrapper matches PrattTest on 12 seeded datasets in each selected cell"
  )
  checks <- F3v4AddCheck(checks, "V7", repro, "global replicate IDs are deterministic")
  wilson <- PiWilsonInterval(100L, target)
  checks <- F3v4AddCheck(
    checks,
    "V8",
    is.finite(wilson[["lcl"]]) && wilson[["lcl"]] < 0.001 && wilson[["ucl"]] > 0.001,
    "Wilson-interval helper returns a finite interval around 0.001"
  )
  persist_ok <- F3v8PersistSelfTest(paths$dev_root)
  checks <- F3v4AddCheck(
    checks,
    "V9",
    persist_ok,
    "batch write, restart, no-op, and merge-refusal self-test"
  )
  all_pass <- all(vapply(checks, function(item) item$passed, logical(1)))
  dir.create(dirname(paths$validation), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    campaign = F3V8_CAMPAIGN,
    schema_version = F3V8_SCHEMA_VERSION,
    design_version = F3V8_DESIGN_VERSION,
    created_at = PiTimestamp(),
    all_pass = all_pass,
    selection = F3v8SelectionMeta(),
    source_checksums = F3v8SourceChecksums(lib_dir),
    checks = checks
  )
  PiWriteJsonAtomic(payload, paths$validation, pretty = TRUE)
  if (!isTRUE(all_pass)) {
    PiStop("Validation failed. See validation.json.")
  }
  message("All v8 validation checks passed.")
  return(invisible(NULL))
}

#' Exact diagnostics for every selected cell.
#'
#' @param paths Path list.
#' @return Invisible NULL.
F3v8Exact <- function(paths) {
  cells <- F3v8WriteDesigns(paths)
  dir.create(paths$exact, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(paths$exact, "manifest.json")
  manifest <- list(
    campaign = F3V8_CAMPAIGN,
    schema_version = F3V8_SCHEMA_VERSION,
    design_version = F3V8_DESIGN_VERSION,
    selection = F3v8SelectionMeta(),
    cells = list()
  )
  if (file.exists(manifest_path)) {
    manifest <- PiReadJson(manifest_path)
  }
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    csv_path <- file.path(paths$exact, paste0(cell$design_id, ".csv"))
    if (file.exists(csv_path) && !is.null(manifest$cells[[cell$design_id]])) {
      recorded <- as.character(manifest$cells[[cell$design_id]]$sha256)
      if (identical(tolower(F3v4FileSha(csv_path)), tolower(recorded))) {
        message("Exact cell already complete: ", cell$design_id)
        next
      }
    }
    spec <- F3v7PopulationSpec(cell$beta_b, cell$n)
    rows <- list()
    for (alpha in F3V8_ALPHAS) {
      message("Exact ", cell$design_id, " alpha=", alpha)
      wald <- F3v6WaldBounds(spec, alpha)
      dav_wald <- F3v4DaviesRejection(wald$lo, wald$hi, spec)
      lr <- F3v4Boundaries(spec, alpha, "lugannani_rice")
      dav_lr <- F3v4DaviesRejection(lr$lo, lr$hi, spec)
      rows[[length(rows) + 1L]] <- data.frame(
        design_id = cell$design_id,
        role = cell$role,
        n = as.integer(cell$n),
        beta_b = cell$beta_b,
        c0 = cell$c0,
        q_n = spec$q_n,
        eig_ratio = spec$eig_ratio,
        skew = spec$skew,
        alpha = alpha,
        method = "first_order_wald",
        bound_lower = wald$lo,
        bound_upper = wald$hi,
        davies_prob = dav_wald$prob,
        davies_ifault = dav_wald$ifault,
        davies_acc = dav_wald$acc,
        davies_valid = dav_wald$valid,
        stringsAsFactors = FALSE
      )
      rows[[length(rows) + 1L]] <- data.frame(
        design_id = cell$design_id,
        role = cell$role,
        n = as.integer(cell$n),
        beta_b = cell$beta_b,
        c0 = cell$c0,
        q_n = spec$q_n,
        eig_ratio = spec$eig_ratio,
        skew = spec$skew,
        alpha = alpha,
        method = "lugannani_rice",
        bound_lower = lr$lo,
        bound_upper = lr$hi,
        davies_prob = dav_lr$prob,
        davies_ifault = dav_lr$ifault,
        davies_acc = dav_lr$acc,
        davies_valid = dav_lr$valid,
        stringsAsFactors = FALSE
      )
      frame <- do.call(rbind, rows)
      rownames(frame) <- NULL
      tmp <- paste0(csv_path, ".tmp")
      utils::write.csv(frame, tmp, row.names = FALSE)
      if (!file.rename(tmp, csv_path)) {
        PiStop(paste0("Could not write ", csv_path))
      }
      if (!isTRUE(dav_wald$valid) || !isTRUE(dav_lr$valid)) {
        PiStop(paste0("Davies diagnostic failed for ", cell$design_id, " at alpha=", alpha))
      }
    }
    tgt <- F3V8_TARGETS[[cell$design_id]]
    wald01 <- frame$davies_prob[frame$alpha == 0.01 & frame$method == "first_order_wald"]
    if (abs(wald01 - tgt$wald_p01) > 5e-4) {
      PiStop(sprintf(
        "Wald p01 orientation missed for %s: got %.6f target %.6f",
        cell$design_id,
        wald01,
        tgt$wald_p01
      ))
    }
    manifest$cells[[cell$design_id]] <- list(
      design_id = cell$design_id,
      path = basename(csv_path),
      sha256 = F3v4FileSha(csv_path),
      rows = nrow(frame),
      finished_at = PiTimestamp(),
      gauss_p01 = wald01
    )
    PiWriteJsonAtomic(manifest, manifest_path, pretty = TRUE)
  }
  return(invisible(NULL))
}

#' Persist one Monte Carlo batch.
#'
#' @param frame Replicate frame.
#' @param cell Cell row.
#' @param batch_id Batch number.
#' @param failures Failure count.
#' @param records Existing records.
#' @param shard_dir Shard directory.
#' @param log_path Log path.
#' @param config Run configuration.
#' @param args Parsed arguments.
#' @param runtime Runtime info.
#' @param started POSIXct start time.
#' @param done_n Completed owned IDs after this batch.
#' @param owned_n Owned ID count.
#' @return Updated records.
F3v8PersistBatch <- function(
    frame,
    cell,
    batch_id,
    failures,
    records,
    shard_dir,
    log_path,
    config,
    args,
    runtime,
    started,
    done_n,
    owned_n
) {
  path <- file.path(
    shard_dir,
    PiBatchBasename(cell$design_id, cell$n, batch_id, config$run_label)
  )
  if (!identical(names(frame), F3v6ResultColumns())) {
    PiStop("Batch frame columns do not match the required schema.")
  }
  manifest <- list(
    campaign = F3V8_CAMPAIGN,
    schema_version = F3V8_SCHEMA_VERSION,
    design_version = F3V8_DESIGN_VERSION,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    c0 = cell$c0,
    beta_b = cell$beta_b,
    shard_id = as.integer(args$shard_id),
    shard_count = as.integer(args$shard_count),
    batch_id = as.integer(batch_id),
    run_label = config$run_label,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    selection = F3v8SelectionMeta(),
    row_count = nrow(frame),
    replicate_ids = as.integer(frame$replicate_id),
    replicate_id_first = min(frame$replicate_id),
    replicate_id_last = max(frame$replicate_id),
    failure_count = as.integer(failures),
    runtime = runtime
  )
  manifest <- PiCommitBatch(frame, path, manifest)
  record <- list(
    path = path,
    manifest = manifest,
    design_id = cell$design_id,
    n = as.integer(cell$n),
    batch_id = as.integer(batch_id),
    replicate_ids = as.integer(frame$replicate_id),
    failure_count = as.integer(failures),
    finished_at = manifest$finished_at,
    run_label = config$run_label,
    c0 = cell$c0,
    master_seed = as.integer(args$seed),
    target_reps = as.integer(config$target_reps),
    shard_id = as.integer(args$shard_id)
  )
  records[[length(records) + 1L]] <- record
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  remaining <- max(owned_n - done_n, 0L)
  rate <- if (done_n > 0L) elapsed / done_n else NA_real_
  eta <- if (is.finite(rate)) remaining * rate else NA_real_
  line <- sprintf(
    "shard=%02d cell=%s beta_b=%.2f completed=%d/%d failures=%d elapsed_sec=%.1f eta_sec=%s",
    args$shard_id,
    cell$design_id,
    cell$beta_b,
    done_n,
    owned_n,
    failures,
    elapsed,
    if (is.finite(eta)) sprintf("%.1f", eta) else "NA"
  )
  PiLogStatus(log_path, line)
  PiAppendEvent(
    file.path(shard_dir, "events.jsonl"),
    list(
      event = "batch",
      time = manifest$finished_at,
      shard_id = args$shard_id,
      design_id = cell$design_id,
      n = as.integer(cell$n),
      batch_id = as.integer(batch_id),
      row_count = nrow(frame),
      failures = failures,
      parquet = path,
      sha256 = manifest$sha256
    )
  )
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    F3v8Cells(),
    records,
    FALSE
  )
  payload$schema_version <- F3V8_SCHEMA_VERSION
  payload$design_version <- F3V8_DESIGN_VERSION
  payload$selection <- F3v8SelectionMeta()
  PiWriteCheckpoint(shard_dir, payload)
  F3v4TouchHeartbeat(shard_dir)
  return(records)
}

#' Run configuration for smoke or production.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list.
F3v8Config <- function(args, paths) {
  smoke <- isTRUE(paths$smoke)
  target <- as.integer(args$target_reps)
  batch <- as.integer(args$batch_size)
  if (isTRUE(smoke)) {
    if (target > 12L) {
      target <- 12L
    }
    if (batch > 1L && target <= 12L) {
      batch <- 1L
    }
  }
  out <- list(
    smoke = smoke,
    run_label = if (smoke) "smoke" else "production",
    target_reps = target,
    batch_size = batch,
    sim_root = paths$sim,
    log_root = paths$log,
    stop_after_batches = {
      raw <- Sys.getenv("PI_F3V8_STOP_AFTER_BATCHES", unset = "")
      if (!nzchar(raw)) {
        NA_integer_
      } else {
        as.integer(raw)
      }
    }
  )
  return(out)
}

#' Simulate one shard.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return Named list with timing fields.
F3v8RunShard <- function(args, paths) {
  if (!isTRUE(paths$smoke)) {
    smoke_root <- file.path(dirname(paths$run_root), paste0(F3V8_CAMPAIGN, "_smoke"))
    if (dir.exists(smoke_root)) {
      PiStop(paste0("Smoke outputs are still present: ", smoke_root))
    }
  }
  config <- F3v8Config(args, paths)
  cells <- F3v8WriteDesigns(paths)
  shard_dir <- PiShardDir(config$sim_root, args$shard_id)
  dir.create(shard_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$log_root, recursive = TRUE, showWarnings = FALSE)
  log_path <- file.path(config$log_root, sprintf("shard_%02d.log", args$shard_id))
  records <- PiScanShard(
    shard_dir,
    read_ids = TRUE,
    schema_version = F3V8_SCHEMA_VERSION,
    design_version = F3V8_DESIGN_VERSION
  )
  runtime <- PiRuntimeInfo(paths$dev_root)
  started <- Sys.time()
  batches_written <- 0L
  stopped_early <- FALSE
  bench <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    owned <- PiOwnedReplicateIds(
      config$target_reps,
      args$shard_id,
      args$shard_count
    )
    done <- PiCompletedIds(records, cell$design_id, cell$n)
    if (length(setdiff(done, owned)) > 0L) {
      PiStop(paste0("Unexpected replicate IDs for ", cell$design_id))
    }
    todo <- owned[!owned %in% done]
    cell_reps <- 0L
    cell_sec <- 0
    while (length(todo) > 0L) {
      if (!is.na(config$stop_after_batches) &&
        batches_written >= config$stop_after_batches) {
        stopped_early <- TRUE
        break
      }
      take_n <- min(config$batch_size, length(todo))
      take <- todo[seq_len(take_n)]
      todo <- todo[-seq_len(take_n)]
      batch_id <- PiNextBatchId(records, cell$design_id, cell$n)
      frame <- F3v8EmptyFrame(length(take))
      failures <- 0L
      batch_start <- Sys.time()
      for (j in seq_along(take)) {
        replicate_id <- as.integer(take[[j]])
        stream <- PiReplicateStream(
          args$seed,
          F3V8_CAMPAIGN,
          cell$design_id,
          cell$n,
          replicate_id
        )
        analysis <- F3v6SimulateOne(stream, cell, check_package = FALSE)
        frame <- F3v6FillRow(
          frame,
          j,
          cell,
          replicate_id,
          args$shard_id,
          PiSeedLabel(stream),
          batch_id,
          analysis
        )
        if (!isTRUE(frame$finite_ok[[j]]) || isTRUE(frame$saddle_failure[[j]])) {
          failures <- failures + 1L
        }
      }
      cell_reps <- cell_reps + length(take)
      cell_sec <- cell_sec + as.numeric(difftime(Sys.time(), batch_start, units = "secs"))
      records <- F3v8PersistBatch(
        frame,
        cell,
        batch_id,
        failures,
        records,
        shard_dir,
        log_path,
        config,
        args,
        runtime,
        started,
        length(c(done, take)),
        length(owned)
      )
      done <- c(done, take)
      batches_written <- batches_written + 1L
    }
    bench[[cell$design_id]] <- list(reps = cell_reps, sec = cell_sec)
    if (stopped_early) {
      break
    }
    owned <- PiOwnedReplicateIds(
      config$target_reps,
      args$shard_id,
      args$shard_count
    )
    done <- PiCompletedIds(records, cell$design_id, cell$n)
    if (length(done) == length(owned)) {
      PiWriteJsonAtomic(
        list(
          design_id = cell$design_id,
          n = as.integer(cell$n),
          shard_id = as.integer(args$shard_id),
          completed = length(done),
          finished_at = PiTimestamp()
        ),
        file.path(shard_dir, paste0(cell$design_id, "_complete.json")),
        pretty = TRUE
      )
    }
  }
  complete <- TRUE
  for (i in seq_len(nrow(cells))) {
    owned <- PiOwnedReplicateIds(
      config$target_reps,
      args$shard_id,
      args$shard_count
    )
    done <- PiCompletedIds(records, cells$design_id[[i]], cells$n[[i]])
    if (length(done) != length(owned)) {
      complete <- FALSE
    }
  }
  payload <- PiCheckpointPayload(
    args$shard_id,
    args$shard_count,
    config$target_reps,
    args$seed,
    config$run_label,
    cells,
    records,
    complete && !stopped_early
  )
  payload$schema_version <- F3V8_SCHEMA_VERSION
  payload$design_version <- F3V8_DESIGN_VERSION
  payload$selection <- F3v8SelectionMeta()
  PiWriteCheckpoint(shard_dir, payload)
  F3v4TouchHeartbeat(shard_dir)
  out <- list(
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    bench = bench,
    complete = isTRUE(complete) && !isTRUE(stopped_early),
    stopped_early = stopped_early
  )
  return(out)
}

#' Print per-shard status.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when a problem was found.
F3v8ReportStatus <- function(args, paths) {
  cells <- F3v8Cells()
  failed <- FALSE
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    hb_age <- NA_real_
    hb_path <- file.path(shard_dir, "heartbeat")
    if (file.exists(hb_path)) {
      hb_age <- as.numeric(difftime(Sys.time(), file.info(hb_path)$mtime, units = "secs"))
    }
    inspected <- tryCatch(
      {
        records <- PiScanShard(
          shard_dir,
          read_ids = FALSE,
          schema_version = F3V8_SCHEMA_VERSION,
          design_version = F3V8_DESIGN_VERSION
        )
        list(ok = TRUE, records = records)
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    if (!isTRUE(inspected$ok)) {
      failed <- TRUE
      cat(sprintf("shard=%d error=%s\n", shard_id, inspected$message))
      next
    }
    pieces <- vapply(seq_len(nrow(cells)), function(i) {
      ids <- PiCompletedIds(
        inspected$records,
        cells$design_id[[i]],
        cells$n[[i]]
      )
      owned <- PiOwnedReplicateIds(args$target_reps, shard_id, args$shard_count)
      sprintf("b%.2f=%d/%d", cells$beta_b[[i]], length(ids), length(owned))
    }, character(1))
    last_batch <- NA_character_
    failures <- 0L
    if (length(inspected$records) > 0L) {
      last_batch <- max(vapply(inspected$records, function(record) {
        record$finished_at
      }, character(1)))
      failures <- sum(vapply(inspected$records, function(record) {
        record$failure_count
      }, integer(1)))
    }
    cat(sprintf(
      "shard=%d hb_age_sec=%s failures=%d last_batch=%s %s\n",
      shard_id,
      if (is.finite(hb_age)) sprintf("%.0f", hb_age) else "NA",
      failures,
      if (is.na(last_batch)) "NA" else last_batch,
      paste(pieces, collapse = " ")
    ))
  }
  return(failed)
}

#' Run one shard command in this process.
#'
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @param target_reps Target replicates.
#' @param batch_size Batch size.
#' @param stop_after Optional batch cap.
#' @param smoke Logical.
#' @return Shard result list.
F3v8InvokeShard <- function(
    shard_id,
    shard_count,
    target_reps,
    batch_size,
    stop_after = NA_integer_,
    smoke = TRUE
) {
  if (is.na(stop_after)) {
    Sys.unsetenv("PI_F3V8_STOP_AFTER_BATCHES")
  } else {
    Sys.setenv(PI_F3V8_STOP_AFTER_BATCHES = as.character(stop_after))
  }
  if (isTRUE(smoke)) {
    Sys.setenv(PI_F3V8_SMOKE = "1")
  }
  args <- list(
    mode = "smoke",
    shard_id = as.integer(shard_id),
    shard_count = as.integer(shard_count),
    target_reps = as.integer(target_reps),
    batch_size = as.integer(batch_size),
    seed = F3V8_MASTER_SEED
  )
  paths <- F3v8Paths(F3v4DevelopmentRoot(), smoke = smoke)
  out <- F3v8RunShard(args, paths)
  Sys.unsetenv("PI_F3V8_STOP_AFTER_BATCHES")
  return(out)
}

#' Full smoke protocol: two replicates per selected cell per shard.
#'
#' @param paths Smoke path list.
#' @return Invisible NULL.
F3v8SmokeProtocol <- function(paths) {
  exact_files <- file.path(paths$exact, paste0(F3v8Cells()$design_id, ".csv"))
  if (!all(file.exists(exact_files))) {
    message("Smoke: running exact diagnostics first")
    F3v8Exact(paths)
  }
  if (dir.exists(paths$run_root)) {
    unlink(paths$run_root, recursive = TRUE)
  }
  if (dir.exists(paths$log)) {
    unlink(paths$log, recursive = TRUE)
  }
  dir.create(paths$run_root, recursive = TRUE, showWarnings = FALSE)
  F3v8WriteDesigns(paths)
  message("Smoke: shard 1 first batch only")
  F3v8InvokeShard(1L, 6L, 12L, 1L, stop_after = 1L, smoke = TRUE)
  first <- F3v4ReadShards(paths$sim)
  message("Smoke: resume shard 1")
  F3v8InvokeShard(1L, 6L, 12L, 1L, stop_after = NA_integer_, smoke = TRUE)
  resumed <- F3v4ReadShards(paths$sim)
  resumed <- resumed[resumed$shard_id == 1L, , drop = FALSE]
  if (anyDuplicated(resumed[, c("design_id", "replicate_id")]) > 0L) {
    PiStop("Smoke restart duplicated replicate IDs on shard 1.")
  }
  overlap <- merge(
    first[first$shard_id == 1L, c("design_id", "replicate_id", "p_wald", "p_saddle")],
    resumed[, c("design_id", "replicate_id", "p_wald", "p_saddle")],
    by = c("design_id", "replicate_id"),
    suffixes = c("_first", "_resume")
  )
  if (nrow(overlap) < 1L) {
    PiStop("Smoke restart did not retain the first-batch rows.")
  }
  for (shard_id in 2:6) {
    message("Smoke: shard ", shard_id)
    F3v8InvokeShard(shard_id, 6L, 12L, 1L, stop_after = NA_integer_, smoke = TRUE)
  }
  six <- F3v4ReadShards(paths$sim)
  if (anyDuplicated(six[, c("design_id", "replicate_id")]) > 0L) {
    PiStop("Six-shard smoke duplicated replicate IDs.")
  }
  expected <- 2L * nrow(F3v8Cells()) * 6L
  if (nrow(six) != expected) {
    PiStop(paste0("Expected ", expected, " six-shard smoke rows, got ", nrow(six), "."))
  }
  if (any(six$campaign != F3V8_CAMPAIGN)) {
    PiStop("Smoke rows carry a foreign campaign label.")
  }
  smoke_args <- list(
    mode = "merge",
    shard_id = NA_integer_,
    shard_count = 6L,
    target_reps = 12L,
    batch_size = 1L,
    seed = F3V8_MASTER_SEED
  )
  F3v8Merge(smoke_args, paths)
  F3v8Plot(paths)
  message("Smoke protocol passed.")
  return(invisible(NULL))
}

#' Production-format 250-replicate benchmark for selected cells.
#'
#' @param paths Production path list.
#' @return Named list with timing and projection.
F3v8BenchmarkBatch <- function(paths) {
  cells <- F3v8WriteDesigns(paths)
  selection <- F3v8Selection()
  owned <- length(PiOwnedReplicateIds(selection$target_reps, 1L, 6L))
  rates <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, , drop = FALSE]
    started <- Sys.time()
    for (j in 1:250) {
      stream <- PiReplicateStream(
        F3V8_MASTER_SEED,
        paste0(F3V8_CAMPAIGN, "_bench"),
        cell$design_id,
        cell$n,
        as.integer(j)
      )
      analysis <- F3v6SimulateOne(stream, cell, check_package = FALSE)
      if (!isTRUE(analysis$finite_ok)) {
        PiStop(paste0("Benchmark analysis failed for ", cell$design_id))
      }
    }
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    sec_per_rep <- elapsed / 250
    rates[[cell$design_id]] <- sec_per_rep
    message(sprintf("%s benchmark: %.4f sec/rep (250 reps)", cell$design_id, sec_per_rep))
  }
  projected <- owned * sum(unlist(rates))
  message(sprintf("Projected 6-shard wall ≈ %.1f min", projected / 60))
  if (is.finite(projected) && projected > 6 * 3600) {
    PiStop(sprintf(
      "Projected six-shard wall time is %.1f hours (> 6). Stop for review.",
      projected / 3600
    ))
  }
  return(list(rates = rates, projected_sec = projected))
}
