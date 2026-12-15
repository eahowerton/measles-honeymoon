
#' Run the honeymoon-sensitivity calculation and write its diagnostic outputs
#'
#' @return Calculation result invisibly, or invisible NULL for the help option.
honeymoon_main <- function() {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  script_dir <- dirname(normalizePath(script))
  root <- dirname(dirname(script_dir))
  threshold_helper <- file.path(root, "R/CODEX/Honeymoon-threshold-helpers_CODEX.R")
  sys.source(threshold_helper, envir = environment())
  args <- commandArgs(trailingOnly = TRUE)
  opts <- honeymoon_options(args)
  if (opts$help) {
    cat("Rscript R/CODEX/Honeymoon-immunity-sensitivity_CODEX.R [--force] [--plots-only]\n")
    return(invisible(NULL))
  }
  cache_timing <- new.env(parent = baseenv())
  sys.source(file.path(root, "R", "CODEX", "cache-timing_CODEX.R"), envir = cache_timing)
  run_started <- cache_timing$cache_timing_start()
  driver <- file.path(root, "R/CODEX/Honeymoon-immunity-sensitivity_CODEX.R")
  plotter <- file.path(root, "R/CODEX/Honeymoon-immunity-sensitivity-plots_CODEX.R")
  mass_bounds <- file.path(root, "R/CODEX/Honeymoon-immunity-sensitivity-mass-bounds_CODEX.R")
  input <- file.path(root, "diagnostics/FigureS1-further-analysis-plot-data.rds")
  if (!file.exists(input)) stop("First build the Figure S1 analysis cache: ", input)
  base <- file.path(root, "diagnostics/Honeymoon-immunity-sensitivity")
  outputs <- paste0(base, c(".pdf", "-times.csv", "-curves.csv", "-checks.csv", "-plot-data.rds"))
  if (any(file.exists(outputs)) && !opts$force) stop("Diagnostic outputs already exist; use --force to replace this analysis's outputs.")
  saved <- readRDS(input)
  if (!identical(saved$version, 1L)) stop("Unsupported Figure S1 cache version.")
  current <- tools::md5sum(names(saved$hashes))
  if (anyNA(current) || !identical(current, saved$hashes)) stop("Figure S1 analysis source hashes have changed; rebuild that cache first.")
  hashes <- tools::md5sum(c(driver, threshold_helper, mass_bounds, input, names(saved$hashes)))
  if (opts$plots_only) {
    if (!file.exists(outputs[5])) stop("No saved honeymoon calculation to redraw.")
    result <- readRDS(outputs[5])
    if (!identical(result$version, 2L) || !identical(result$hashes, hashes))
      stop("Honeymoon numerical cache provenance has changed; recalculate.")
  } else {
    if (!requireNamespace("expm", quietly = TRUE)) stop("The expm package is required.")
    helper <- new.env(parent = globalenv())
    sys.source(file.path(root, "R/0_helper-functions.R"), envir = helper)
    result <- honeymoon_calculate(saved, opts, helper)
    bound_functions <- new.env(parent = environment())
    sys.source(mass_bounds, envir = bound_functions)
    result <- bound_functions$honeymoon_tighten_bounds(result)
    result$hashes <- hashes
  }
  numerical_timing <- cache_timing$cache_timing_mark(run_started)
  plots <- new.env(parent = globalenv())
  sys.source(plotter, envir = plots)
  staging <- tempfile("honeymoon-staging-", tmpdir = tempdir())
  dir.create(staging)
  staged <- file.path(staging, basename(outputs))
  plots$honeymoon_plot_pdf(result, staged[1])
  write.csv(result$times, staged[2], row.names = FALSE, na = "NA")
  write.csv(result$curves, staged[3], row.names = FALSE, na = "NA")
  write.csv(result$checks, staged[4], row.names = FALSE, na = "NA")
  result <- cache_timing$cache_timing_record(result, run_started, numerical_timing,
    if (opts$plots_only) "redraw" else "full")
  saveRDS(result, staged[5])
  if (!all(file.copy(staged, outputs, overwrite = opts$force))) stop("Could not save all diagnostic outputs.")
  unlink(staging, recursive = TRUE)
  cache_timing$cache_timing_complete(result, run_started, outputs[5],
    if (opts$plots_only) "redraw" else "full")
  print(result$times[, c("matrix", "label", "continuous_years", "weekly_years",
                        "continuous_shift_days", "continuous_shift_percent", "weekly_shift_percent")], row.names = FALSE)
  cat("\nAll ", nrow(result$checks), " numerical checks passed.\nPDF: ", outputs[1], "\n", sep = "")
  invisible(result)
}

if (sys.nframe() == 0L) honeymoon_main()
