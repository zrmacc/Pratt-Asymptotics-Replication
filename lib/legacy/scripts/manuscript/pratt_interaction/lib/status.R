# Purpose: Shard status without loading full result tables.

#' Durable-job state for one Figure 1 shard.
#'
#' @param shard_id Shard ID.
#' @param screen_lines Output of screen -list.
#' @param name_prefix Durable-job name prefix, including the trailing separator.
#' @return List with state and heartbeat age in seconds.
PiJobState <- function(
    shard_id,
    screen_lines,
    name_prefix = "pratt-f1-n5000-s"
) {
  name <- sprintf("%s%02d", name_prefix, shard_id)
  reg <- file.path(
    Sys.getenv("HOME"),
    ".cursor",
    "long-jobs",
    "registry",
    name
  )
  if (!dir.exists(reg)) {
    return(list(state = "not_registered", hb_age_sec = NA_real_))
  }
  job_status <- "running"
  status_path <- file.path(reg, "status")
  if (file.exists(status_path)) {
    lines <- readLines(status_path, warn = FALSE)
    if (length(lines) > 0L) {
      job_status <- trimws(lines[[1L]])
    }
  }
  hb_age <- NA_real_
  hb_path <- file.path(reg, "heartbeat")
  if (file.exists(hb_path)) {
    hb_age <- as.numeric(difftime(
      Sys.time(),
      file.info(hb_path)$mtime,
      units = "secs"
    ))
  }
  session <- paste0("lj-", name)
  alive <- any(grepl(session, screen_lines, fixed = TRUE))
  state <- "dead"
  if (alive) {
    state <- "alive"
    if (!is.na(hb_age) && hb_age > 20 * 60) {
      state <- "stale"
    }
  } else if (identical(job_status, "completed")) {
    state <- "completed"
  } else if (identical(job_status, "failed")) {
    state <- "failed"
  }
  out <- list(state = state, hb_age_sec = hb_age)
  return(out)
}

#' Current screen sessions.
#'
#' @return Character vector of screen -list lines.
PiScreenLines <- function() {
  screen_dir <- file.path(Sys.getenv("HOME"), ".screen")
  if (dir.exists(screen_dir)) {
    Sys.setenv(SCREENDIR = screen_dir)
  }
  lines <- suppressWarnings(system2(
    "screen",
    "-list",
    stdout = TRUE,
    stderr = TRUE
  ))
  if (is.null(lines)) {
    return(character())
  }
  return(as.character(lines))
}

#' Inspect one shard from manifests and checksums.
#'
#' @param shard_dir Shard directory.
#' @param shard_id Expected shard ID.
#' @param target_reps Expected target.
#' @param master_seed Expected master seed.
#' @return List of records, problems, and counts.
PiInspectShard <- function(
    shard_dir,
    shard_id,
    target_reps,
    master_seed
) {
  problems <- character()
  records <- list()
  files <- PiListBatchFiles(shard_dir)
  for (path in files) {
    base <- basename(path)
    if (startsWith(base, "smoke_") || grepl("tmp|test", base, ignore.case = TRUE)) {
      problems <- c(problems, paste0("Rejected non-production batch ", path))
      next
    }
    inspected <- tryCatch(
      {
        manifest <- PiVerifiedManifest(path)
        list(ok = TRUE, manifest = manifest)
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    if (!isTRUE(inspected$ok)) {
      problems <- c(problems, inspected$message)
      next
    }
    manifest <- inspected$manifest
    if (!identical(as.character(manifest$run_label), "production")) {
      problems <- c(problems, paste0("Non-production batch ", path))
      next
    }
    if (!identical(as.integer(manifest$shard_id), as.integer(shard_id))) {
      problems <- c(problems, paste0("Shard ID mismatch in ", path))
    }
    if (!identical(as.integer(manifest$master_seed), as.integer(master_seed))) {
      problems <- c(problems, paste0("Master seed mismatch in ", path))
    }
    if (!identical(as.integer(manifest$target_reps), as.integer(target_reps))) {
      problems <- c(problems, paste0("Target replicate mismatch in ", path))
    }
    record <- list(
      path = path,
      design_id = as.character(manifest$design_id),
      n = as.integer(manifest$n),
      batch_id = PiParseBatchId(path),
      replicate_ids = as.integer(manifest$replicate_ids),
      failure_count = as.integer(manifest$failure_count),
      finished_at = as.character(manifest$finished_at),
      row_count = as.integer(manifest$row_count)
    )
    if (length(record$replicate_ids) != record$row_count) {
      problems <- c(problems, paste0("Row count mismatch in ", path))
    }
    records[[length(records) + 1L]] <- record
  }
  out <- list(records = records, problems = problems)
  return(out)
}

#' Format one status row.
#'
#' @param shard_id Shard ID.
#' @param job Job-state list.
#' @param inspection Inspection list.
#' @param checkpoint Checkpoint list or NULL.
#' @param target_reps Target replicates per cell.
#' @param shard_count Shard count.
#' @return Character line.
PiFormatStatusRow <- function(
    shard_id,
    job,
    inspection,
    checkpoint,
    target_reps,
    shard_count
) {
  cells <- PiCells(PiProductionSampleSizes())
  cell_bits <- character(nrow(cells))
  completed <- 0L
  expected <- 0L
  failures <- 0L
  for (i in seq_len(nrow(cells))) {
    owned <- PiOwnedReplicateIds(target_reps, shard_id, shard_count)
    done <- PiCompletedIds(
      inspection$records,
      cells$design_id[[i]],
      cells$n[[i]]
    )
    cell_fail <- 0L
    for (record in inspection$records) {
      same <- identical(record$design_id, cells$design_id[[i]]) &&
        identical(record$n, as.integer(cells$n[[i]]))
      if (same) {
        cell_fail <- cell_fail + record$failure_count
      }
    }
    completed <- completed + length(done)
    expected <- expected + length(owned)
    failures <- failures + cell_fail
    cell_bits[[i]] <- sprintf(
      "%s/n=%s:%d/%d",
      cells$design_id[[i]],
      format(cells$n[[i]], scientific = FALSE, trim = TRUE),
      length(done),
      length(owned)
    )
  }
  times <- vapply(inspection$records, function(record) {
    record$finished_at
  }, character(1))
  last_time <- "NA"
  if (length(times) > 0L) {
    last_time <- max(times)
  }
  hb <- "NA"
  if (!is.na(job$hb_age_sec)) {
    hb <- sprintf("%.0f", job$hb_age_sec)
  }
  line <- sprintf(
    paste0(
      "shard=%d state=%s hb_age_sec=%s completed=%d/%d batches=%d ",
      "failures=%d last_batch_time=%s cells[%s]"
    ),
    shard_id,
    job$state,
    hb,
    completed,
    expected,
    length(inspection$records),
    failures,
    last_time,
    paste(cell_bits, collapse = "; ")
  )
  if (!is.null(checkpoint) && !isTRUE(checkpoint$complete) && completed == expected && expected > 0L) {
    line <- paste(line, "checkpoint=incomplete")
  }
  return(line)
}

#' Print campaign status and return whether checksum or schema errors exist.
#'
#' @param args Parsed arguments.
#' @param paths Path list.
#' @return TRUE when a checksum or schema error was found.
PiReportStatus <- function(args, paths) {
  cells <- PiCells(PiProductionSampleSizes())
  screen_lines <- PiScreenLines()
  problems <- character()
  ready <- TRUE
  for (shard_id in seq_len(args$shard_count)) {
    shard_dir <- PiShardDir(paths$sim, shard_id)
    inspected <- tryCatch(
      {
        inspection <- PiInspectShard(
          shard_dir,
          shard_id,
          args$target_reps,
          args$seed
        )
        job <- PiJobState(shard_id, screen_lines)
        checkpoint <- PiReadCheckpoint(shard_dir)
        line <- PiFormatStatusRow(
          shard_id,
          job,
          inspection,
          checkpoint,
          args$target_reps,
          args$shard_count
        )
        list(
          ok = TRUE,
          line = line,
          inspection = inspection,
          job = job,
          checkpoint = checkpoint
        )
      },
      error = function(err) {
        list(ok = FALSE, message = conditionMessage(err))
      }
    )
    if (!isTRUE(inspected$ok)) {
      problems <- c(problems, inspected$message)
      cat(
        sprintf("shard=%d state=error hb_age_sec=NA completed=NA batches=NA failures=NA last_batch_time=NA cells[NA]", shard_id),
        "\n",
        sep = ""
      )
      ready <- FALSE
      next
    }
    inspection <- inspected$inspection
    job <- inspected$job
    checkpoint <- inspected$checkpoint
    problems <- c(problems, inspection$problems)
    cat(inspected$line, "\n", sep = "")
    shard_ready <- identical(job$state, "completed") &&
      !is.null(checkpoint) &&
      isTRUE(checkpoint$complete) &&
      length(inspection$problems) == 0L
    if (!shard_ready) {
      ready <- FALSE
    }
    for (i in seq_len(nrow(cells))) {
      done <- PiCompletedIds(
        inspection$records,
        cells$design_id[[i]],
        cells$n[[i]]
      )
      owned <- PiOwnedReplicateIds(
        args$target_reps,
        shard_id,
        args$shard_count
      )
      if (!setequal(done, owned)) {
        ready <- FALSE
      }
    }
  }
  if (length(problems) > 0L) {
    ready <- FALSE
    for (problem in problems) {
      cat("ERROR: ", problem, "\n", sep = "")
    }
  }
  cat("READY_TO_MERGE: ", if (ready) "yes" else "no", "\n", sep = "")
  return(length(problems) > 0L)
}
