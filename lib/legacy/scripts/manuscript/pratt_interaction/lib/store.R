# Purpose: Append-only batches, manifests, checkpoints, and shard logs.

#' Directory for one shard.
#'
#' @param sim_root Simulation root.
#' @param shard_id Shard ID.
#' @return Absolute directory path.
PiShardDir <- function(sim_root, shard_id) {
  path <- file.path(sim_root, sprintf("shard_%02d", shard_id))
  return(path)
}

#' Basename of one batch Parquet file.
#'
#' @param design_id Design ID.
#' @param n Sample size.
#' @param batch_id Batch number.
#' @param run_label Either "production" or "smoke".
#' @return Character filename.
PiBatchBasename <- function(
    design_id,
    n,
    batch_id,
    run_label
) {
  prefix <- "sim"
  if (identical(run_label, "smoke")) {
    prefix <- "smoke_sim"
  }
  name <- paste0(
    prefix,
    "_design_",
    design_id,
    "_n_",
    format(n, scientific = FALSE, trim = TRUE),
    "_batch_",
    sprintf("%06d", batch_id),
    ".parquet"
  )
  return(name)
}

#' Manifest path beside a Parquet batch.
#'
#' @param parquet_path Parquet path.
#' @return Manifest path.
PiManifestPath <- function(parquet_path) {
  path <- sub("\\.parquet$", ".manifest.json", parquet_path)
  return(path)
}

#' Write JSON atomically.
#'
#' @param payload List to serialize.
#' @param path Final path.
#' @param pretty Logical pretty printing.
#' @return Invisible NULL.
PiWriteJsonAtomic <- function(payload, path, pretty = TRUE) {
  tmp <- paste0(path, ".tmp")
  json <- jsonlite::toJSON(
    payload,
    auto_unbox = TRUE,
    pretty = pretty,
    digits = NA,
    null = "null"
  )
  writeLines(json, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) {
    PiStop(paste0("Could not replace ", path))
  }
  return(invisible(NULL))
}

#' Read a JSON file.
#'
#' @param path JSON path.
#' @return Parsed object.
PiReadJson <- function(path) {
  payload <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  return(payload)
}

#' Append one JSON event.
#'
#' @param path JSONL path.
#' @param event Named list.
#' @return Invisible NULL.
PiAppendEvent <- function(path, event) {
  line <- jsonlite::toJSON(
    event,
    auto_unbox = TRUE,
    pretty = FALSE,
    digits = NA,
    null = "null"
  )
  cat(line, "\n", file = path, sep = "", append = TRUE)
  return(invisible(NULL))
}

#' Append a status line to the shard log and stdout.
#'
#' @param log_path Shard log path.
#' @param line Status line without a trailing newline.
#' @return Invisible NULL.
PiLogStatus <- function(log_path, line) {
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_path, sep = "", append = TRUE)
  cat(line, "\n", sep = "")
  flush.console()
  return(invisible(NULL))
}

#' Append a line to the campaign progress log.
#'
#' @param log_root Log directory.
#' @param line Status line.
#' @return Invisible NULL.
PiAppendProgress <- function(log_root, line) {
  dir.create(log_root, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(log_root, "progress.log")
  cat(line, "\n", file = path, sep = "", append = TRUE)
  return(invisible(NULL))
}

#' List completed Parquet batches in a shard directory.
#'
#' Temporary files are ignored.
#'
#' @param shard_dir Shard directory.
#' @return Character vector of Parquet paths.
PiListBatchFiles <- function(shard_dir) {
  if (!dir.exists(shard_dir)) {
    return(character())
  }
  files <- list.files(shard_dir, pattern = "\\.parquet$", full.names = TRUE)
  if (length(files) < 1L) {
    return(character())
  }
  base <- basename(files)
  keep <- !grepl("\\.tmp$", base) & !startsWith(base, ".")
  files <- files[keep]
  files <- sort(files)
  return(files)
}

#' Finish a manifest rename when the Parquet file is already in place.
#'
#' @param parquet_path Final Parquet path.
#' @return Invisible NULL. Stops if the batch cannot be verified.
PiRecoverManifest <- function(parquet_path) {
  manifest_path <- PiManifestPath(parquet_path)
  if (file.exists(manifest_path)) {
    return(invisible(NULL))
  }
  tmp <- paste0(manifest_path, ".tmp")
  if (!file.exists(tmp)) {
    PiStop(paste0(
      "Parquet batch has no manifest. Inspect and do not delete it: ",
      parquet_path
    ))
  }
  manifest <- PiReadJson(tmp)
  hash <- digest::digest(parquet_path, algo = "sha256", file = TRUE)
  if (!identical(tolower(as.character(manifest$sha256)), tolower(hash))) {
    PiStop(paste0(
      "Staged manifest checksum does not match ",
      parquet_path
    ))
  }
  if (!file.rename(tmp, manifest_path)) {
    PiStop(paste0("Could not finish manifest for ", parquet_path))
  }
  return(invisible(NULL))
}

#' Verify a batch manifest and return it.
#'
#' @param parquet_path Parquet path.
#' @param schema_version Required schema version.
#' @param design_version Required design version.
#' @return Manifest list.
PiVerifiedManifest <- function(
    parquet_path,
    schema_version = PI_SCHEMA_VERSION,
    design_version = PI_DESIGN_VERSION
) {
  PiRecoverManifest(parquet_path)
  manifest_path <- PiManifestPath(parquet_path)
  manifest <- PiReadJson(manifest_path)
  hash <- digest::digest(parquet_path, algo = "sha256", file = TRUE)
  recorded <- tolower(as.character(manifest$sha256))
  if (!identical(recorded, tolower(hash))) {
    PiStop(paste0("Checksum mismatch for ", parquet_path))
  }
  if (!identical(as.character(manifest$schema_version), schema_version)) {
    PiStop(paste0("Schema version mismatch for ", parquet_path))
  }
  if (!identical(as.character(manifest$design_version), design_version)) {
    PiStop(paste0("Design version mismatch for ", parquet_path))
  }
  return(manifest)
}

#' Replicate IDs stored in one verified batch.
#'
#' @param parquet_path Parquet path.
#' @param manifest Verified manifest.
#' @return Integer vector.
PiBatchReplicateIds <- function(parquet_path, manifest) {
  ids <- as.integer(manifest$replicate_ids)
  column <- arrow::read_parquet(parquet_path, col_select = "replicate_id")
  stored <- as.integer(column$replicate_id)
  if (!setequal(ids, stored) || length(ids) != length(stored)) {
    PiStop(paste0(
      "Manifest replicate IDs do not match ",
      parquet_path
    ))
  }
  return(stored)
}

#' Parse the batch number from a filename.
#'
#' @param path File path.
#' @return Integer batch ID.
PiParseBatchId <- function(path) {
  match <- regexec("_batch_([0-9]+)\\.parquet$", basename(path))
  found <- regmatches(basename(path), match)[[1L]]
  if (length(found) < 2L) {
    PiStop(paste0("Cannot parse batch id from ", path))
  }
  batch_id <- as.integer(found[[2L]])
  return(batch_id)
}

#' Verified batches for one shard.
#'
#' @param shard_dir Shard directory.
#' @param read_ids Compare manifest IDs with the Parquet column.
#' @param schema_version Required schema version.
#' @param design_version Required design version.
#' @return List of batch records.
PiScanShard <- function(
    shard_dir,
    read_ids = TRUE,
    schema_version = PI_SCHEMA_VERSION,
    design_version = PI_DESIGN_VERSION
) {
  files <- PiListBatchFiles(shard_dir)
  records <- lapply(files, function(path) {
    manifest <- PiVerifiedManifest(
      path,
      schema_version = schema_version,
      design_version = design_version
    )
    if (isTRUE(read_ids)) {
      ids <- PiBatchReplicateIds(path, manifest)
    } else {
      ids <- as.integer(manifest$replicate_ids)
    }
    record <- list(
      path = path,
      manifest = manifest,
      design_id = as.character(manifest$design_id),
      n = as.integer(manifest$n),
      batch_id = PiParseBatchId(path),
      replicate_ids = ids,
      failure_count = as.integer(manifest$failure_count),
      finished_at = as.character(manifest$finished_at),
      run_label = as.character(manifest$run_label),
      c0 = if (is.null(manifest$c0)) NA_real_ else as.numeric(manifest$c0),
      master_seed = as.integer(manifest$master_seed),
      target_reps = as.integer(manifest$target_reps),
      shard_id = as.integer(manifest$shard_id)
    )
    return(record)
  })
  return(records)
}

#' Next unused batch number for one cell.
#'
#' @param records Batch records from PiScanShard.
#' @param design_id Design ID.
#' @param n Sample size.
#' @return Integer batch ID.
PiNextBatchId <- function(records, design_id, n) {
  if (length(records) < 1L) {
    return(1L)
  }
  ids <- vapply(records, function(record) {
    same <- identical(record$design_id, design_id) && identical(record$n, as.integer(n))
    if (!same) {
      return(NA_integer_)
    }
    return(record$batch_id)
  }, integer(1))
  ids <- ids[!is.na(ids)]
  if (length(ids) < 1L) {
    return(1L)
  }
  if (anyDuplicated(ids) > 0L) {
    PiStop(paste0("Duplicate batch numbers for ", design_id, " n=", n))
  }
  next_id <- max(ids) + 1L
  return(as.integer(next_id))
}

#' Replicate IDs already stored for one cell.
#'
#' @param records Batch records.
#' @param design_id Design ID.
#' @param n Sample size.
#' @return Integer vector.
PiCompletedIds <- function(records, design_id, n) {
  if (length(records) < 1L) {
    return(integer())
  }
  pieces <- lapply(records, function(record) {
    same <- identical(record$design_id, design_id) && identical(record$n, as.integer(n))
    if (!same) {
      return(integer())
    }
    return(record$replicate_ids)
  })
  ids <- as.integer(unlist(pieces, use.names = FALSE))
  if (anyDuplicated(ids) > 0L) {
    PiStop(paste0(
      "Duplicate replicate IDs in verified batches for ",
      design_id,
      " n=",
      n
    ))
  }
  return(ids)
}

#' Write one Parquet batch and its manifest without replacing older batches.
#'
#' @param frame Data frame of replicate rows.
#' @param path Final Parquet path.
#' @param manifest Manifest list without the checksum filled in.
#' @return Manifest including the checksum.
PiCommitBatch <- function(frame, path, manifest) {
  parquet_tmp <- paste0(path, ".tmp")
  manifest_path <- PiManifestPath(path)
  manifest_tmp <- paste0(manifest_path, ".tmp")
  if (file.exists(path) || file.exists(manifest_path)) {
    PiStop(paste0("Refusing to overwrite completed batch ", path))
  }
  arrow::write_parquet(frame, parquet_tmp)
  hash <- digest::digest(parquet_tmp, algo = "sha256", file = TRUE)
  manifest$sha256 <- hash
  manifest$finished_at <- PiTimestamp()
  json <- jsonlite::toJSON(
    manifest,
    auto_unbox = TRUE,
    pretty = TRUE,
    digits = NA,
    null = "null"
  )
  writeLines(json, manifest_tmp, useBytes = TRUE)
  if (!file.rename(parquet_tmp, path)) {
    PiStop(paste0("Could not commit ", path))
  }
  if (!file.rename(manifest_tmp, manifest_path)) {
    PiStop(paste0(
      "Parquet was committed but the manifest rename failed for ",
      path,
      ". Restart will try to finish the manifest."
    ))
  }
  return(manifest)
}

#' Build a checkpoint from verified batches.
#'
#' @param shard_id Shard ID.
#' @param shard_count Shard count.
#' @param target_reps Target replicates per cell.
#' @param master_seed Master seed.
#' @param run_label Run label.
#' @param cells Cell data frame.
#' @param records Verified batch records.
#' @param complete Logical completion flag.
#' @return Checkpoint list.
PiCheckpointPayload <- function(
    shard_id,
    shard_count,
    target_reps,
    master_seed,
    run_label,
    cells,
    records,
    complete
) {
  cell_payload <- lapply(seq_len(nrow(cells)), function(i) {
    design_id <- cells$design_id[[i]]
    n_val <- as.integer(cells$n[[i]])
    ids <- PiCompletedIds(records, design_id, n_val)
    owned <- PiOwnedReplicateIds(target_reps, shard_id, shard_count)
    cell_records <- Filter(function(record) {
      same_design <- identical(record$design_id, design_id)
      same_n <- identical(record$n, n_val)
      return(same_design && same_n)
    }, records)
    last_batch <- 0L
    last_time <- NA_character_
    failures <- 0L
    if (length(cell_records) > 0L) {
      batch_ids <- vapply(cell_records, function(record) record$batch_id, integer(1))
      last_batch <- max(batch_ids)
      times <- vapply(cell_records, function(record) record$finished_at, character(1))
      last_time <- max(times)
      failures <- sum(vapply(cell_records, function(record) {
        record$failure_count
      }, integer(1)))
    }
    item <- list(
      design_id = design_id,
      n = n_val,
      completed = length(ids),
      expected = length(owned),
      failures = as.integer(failures),
      last_batch = as.integer(last_batch),
      last_batch_time = last_time
    )
    return(item)
  })
  names(cell_payload) <- vapply(seq_len(nrow(cells)), function(i) {
    PiCellKey(cells$design_id[[i]], cells$n[[i]])
  }, character(1))
  payload <- list(
    shard_id = shard_id,
    shard_count = shard_count,
    target_reps = target_reps,
    master_seed = master_seed,
    schema_version = PI_SCHEMA_VERSION,
    design_version = PI_DESIGN_VERSION,
    run_label = run_label,
    updated_at = PiTimestamp(),
    complete = isTRUE(complete),
    cells = cell_payload
  )
  return(payload)
}

#' Write checkpoint.json for a shard.
#'
#' @param shard_dir Shard directory.
#' @param payload Checkpoint list.
#' @return Invisible NULL.
PiWriteCheckpoint <- function(shard_dir, payload) {
  path <- file.path(shard_dir, "checkpoint.json")
  tmp <- paste0(path, ".tmp")
  json <- jsonlite::toJSON(
    payload,
    auto_unbox = TRUE,
    pretty = TRUE,
    digits = NA,
    null = "null"
  )
  writeLines(json, tmp, useBytes = TRUE)
  if (file.exists(path)) {
    file.remove(path)
  }
  if (!file.rename(tmp, path)) {
    PiStop(paste0("Could not replace checkpoint at ", path))
  }
  return(invisible(NULL))
}

#' Read a shard checkpoint if it exists.
#'
#' @param shard_dir Shard directory.
#' @return Checkpoint list, or NULL.
PiReadCheckpoint <- function(shard_dir) {
  path <- file.path(shard_dir, "checkpoint.json")
  if (!file.exists(path)) {
    return(NULL)
  }
  payload <- PiReadJson(path)
  return(payload)
}
