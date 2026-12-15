#' Start an elapsed-time and CPU-time measurement
#' @return List containing the UTC start time and the current proc.time clock.
#' @details Elapsed times use R's monotonic process clock. CPU measurements
#'   cover the current R process, excluding child processes.
cache_timing_start <- function() {
  list(started_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC"),
       clock = proc.time())
}

#' Measure elapsed and CPU time since a timing start
#' @param start Measurement returned by cache_timing_start().
#' @return List containing finished_at_utc, elapsed_seconds,
#'   cpu_user_seconds and cpu_system_seconds.
cache_timing_mark <- function(start) {
  if (!is.list(start) || !is.character(start$started_at_utc) ||
      length(start$started_at_utc) != 1L || is.na(start$started_at_utc) ||
      !is.numeric(start$clock) ||
      !all(c("elapsed", "user.self", "sys.self") %in% names(start$clock)))
    stop("start must be returned by cache_timing_start().")
  delta <- proc.time() - start$clock
  values <- unname(delta[c("elapsed", "user.self", "sys.self")])
  if (any(!is.finite(values)) || any(values < 0))
    stop("Timing clocks must be finite and nondecreasing.")
  list(finished_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC"),
       elapsed_seconds = values[1L], cpu_user_seconds = values[2L],
       cpu_system_seconds = values[3L])
}

#' Add generation or incremental-update timings to a cached result
#' @param object Cached result stored as a list.
#' @param started Measurement returned by cache_timing_start(); required for a
#'   full generation or incremental update.
#' @param numerical Measurement returned by cache_timing_mark(started) after
#'   numerical calculations and before plotting; required for a full generation
#'   or incremental update.
#' @param mode Operation: full generation, incremental calculation, or redraw of
#'   existing results.
#' @return object with a timing list containing generation and
#'   incremental_updates. Redraws preserve an existing timing list unchanged.
#' @details Numerical elapsed time covers the interval from the supplied start
#'   through the supplied numerical checkpoint, including input reading and
#'   validation. Elapsed time before saving also includes subsequent preparation
#'   and plotting, but excludes the final saveRDS call and file promotion.
#'   Incremental updates preserve the original generation record and append a
#'   measured record.
cache_timing_record <- function(object, started = NULL, numerical = NULL,
                                mode = c("full", "add_random", "add_age",
                                         "redraw")) {
  mode <- match.arg(mode)
  if (!is.list(object)) stop("object must be a list.")
  if (mode != "full")
    stopifnot(is.list(object$timing$generation), is.list(object$timing$incremental_updates))
  if (mode == "redraw") return(object)
  if (is.null(started)) stop("A timing start is required for measured operations.")
  prepared <- cache_timing_mark(started)
  if (!is.list(numerical) || !is.character(numerical$finished_at_utc) ||
      length(numerical$finished_at_utc) != 1L || is.na(numerical$finished_at_utc) ||
      !is.numeric(numerical$elapsed_seconds) ||
      length(numerical$elapsed_seconds) != 1L ||
      !is.finite(numerical$elapsed_seconds) || numerical$elapsed_seconds < 0 ||
      numerical$elapsed_seconds > prepared$elapsed_seconds + 1e-6)
    stop("The numerical checkpoint must precede preparation and use the same start.")
  record <- list(mode = mode,
    started_at_utc = started$started_at_utc,
    numerical_finished_at_utc = numerical$finished_at_utc,
    prepared_at_utc = prepared$finished_at_utc,
    numerical_elapsed_seconds = numerical$elapsed_seconds,
    elapsed_before_save_seconds = prepared$elapsed_seconds,
    cpu_user_seconds = prepared$cpu_user_seconds,
    cpu_system_seconds = prepared$cpu_system_seconds,
    R_version = R.version.string, platform = R.version$platform)
  if (mode == "full") {
    object$timing <- list(generation = record,
                         incremental_updates = list())
  } else {
    object$timing$incremental_updates[[length(object$timing$incremental_updates) + 1L]] <- record
  }
  object
}

#' Locate the completed timing receipt for a diagnostic cache
#' @param cache_path One cache path ending in -plot-data.rds or -search-data.rds.
#' @return Cache path with the final data suffix replaced by -timing.rds.
cache_timing_receipt_path <- function(cache_path) {
  if (!is.character(cache_path) || length(cache_path) != 1L ||
      is.na(cache_path) || !nzchar(cache_path) ||
      !grepl("-(plot|search)-data[.]rds$", cache_path))
    stop("cache_path must end in -plot-data.rds or -search-data.rds.")
  sub("-(plot|search)-data[.]rds$", "-timing.rds", cache_path)
}

#' Record completed output-generation timings after saving all outputs
#' @param object Cached result containing pre-save generation and update timings.
#' @param started Measurement returned by cache_timing_start() for this run.
#' @param cache_path Path of the saved diagnostic cache.
#' @param mode Operation: full generation, incremental calculation, or redraw of
#'   existing results.
#' @return Completed timing receipt invisibly, or invisible NULL for a redraw.
#' @details Call after cache serialization and final output moves or copies.
#'   Writing time spans the pre-save checkpoint through this call; total time
#'   spans the complete measured run. A separate small receipt
#'   stores the final checkpoint atomically, without serializing the data cache
#'   again. Timing stops before writing the receipt. Incremental runs retain
#'   completed preceding records; redraws leave the receipt unchanged.
cache_timing_complete <- function(object, started, cache_path,
                                  mode = c("full", "add_random", "add_age",
                                           "redraw")) {
  mode <- match.arg(mode)
  if (mode == "redraw") return(invisible(NULL))
  finished <- cache_timing_mark(started)
  receipt_path <- cache_timing_receipt_path(cache_path)
  if (!file.exists(cache_path)) stop("Saved cache does not exist: ", cache_path)
  timing <- object$timing
  if (!is.list(timing$generation) || !is.list(timing$incremental_updates))
    stop("The cached result must contain generation and incremental-update timings.")
  updates <- length(timing$incremental_updates)
  if (mode == "full") {
    if (updates != 0L) stop("A full generation must not contain incremental updates.")
    record <- timing$generation
  } else {
    if (updates == 0L) stop("An incremental run must contain its new timing record.")
    record <- timing$incremental_updates[[updates]]
  }
  if (!is.list(record) || !identical(record$mode, mode) ||
      !identical(record$started_at_utc, started$started_at_utc))
    stop("The timing record must match this operation and measurement start.")
  numerical <- record$numerical_elapsed_seconds
  prepared <- record$elapsed_before_save_seconds
  if (!is.numeric(numerical) || length(numerical) != 1L ||
      !is.finite(numerical) || numerical < 0 ||
      !is.numeric(prepared) || length(prepared) != 1L ||
      !is.finite(prepared) || prepared < numerical ||
      prepared > finished$elapsed_seconds)
    stop("Recorded numerical, pre-save and total durations must be finite and nondecreasing.")
  record$finished_at_utc <- finished$finished_at_utc
  record$writing_elapsed_seconds <- finished$elapsed_seconds - prepared
  record$total_elapsed_seconds <- finished$elapsed_seconds
  record$cpu_user_total_seconds <- finished$cpu_user_seconds
  record$cpu_system_total_seconds <- finished$cpu_system_seconds
  if (mode == "full") {
    receipt <- list(generation = record, incremental_updates = list())
  } else {
    if (!file.exists(receipt_path))
      stop("The completed timing receipt is required for an incremental run: ", receipt_path)
    receipt <- readRDS(receipt_path)
    if (!is.list(receipt$generation) || !is.list(receipt$incremental_updates) ||
        !identical(receipt$generation$started_at_utc,
                   timing$generation$started_at_utc) ||
        length(receipt$incremental_updates) != updates - 1L ||
        !identical(receipt$generation[names(timing$generation)], timing$generation))
      stop("The completed timing receipt does not match preceding cached runs.")
    if (updates > 1L) for (i in seq_len(updates - 1L)) {
      previous <- timing$incremental_updates[[i]]
      if (!identical(receipt$incremental_updates[[i]][names(previous)], previous))
        stop("The completed timing receipt does not match a preceding update.")
    }
    receipt$incremental_updates[[updates]] <- record
  }
  staged <- tempfile(paste0(".", basename(receipt_path), "-"),
                     tmpdir = dirname(receipt_path))
  on.exit(unlink(staged), add = TRUE)
  saveRDS(receipt, staged)
  if (!file.rename(staged, receipt_path))
    stop("Could not save completed timing receipt: ", receipt_path)
  invisible(receipt)
}
