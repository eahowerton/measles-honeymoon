#' Parse options for the four-page reconstruction diagnostic
#' @param args Character vector of command-line arguments.
#' @return List of output settings, time horizons and solver tolerances. Times
#'   and output spacings are in years.
s1_reconstruction_options <- function(args) {
  opts <- list(output = NULL, force = FALSE, plots_only = FALSE, help = FALSE,
    years = 10, long_years = 50, window = 10, dt = 1/364,
    long_dt = 1/52, long_hmax = 1/52, late_years = 10,
    rtol = 1e-10, atol = 1e-12)
  for (arg in args) {
    if (arg == "--force") opts$force <- TRUE
    else if (arg == "--plots-only") opts$plots_only <- TRUE
    else if (arg == "--help") opts$help <- TRUE
    else if (grepl("^--output=", arg)) opts$output <- sub("^--output=", "", arg)
    else {
      key <- sub("^--([^=]+)=.*$", "\\1", arg)
      name <- gsub("-", "_", key, fixed = TRUE)
      if (!grepl("^--[^=]+=", arg) || !name %in% c("dt", "long_dt", "long_hmax", "rtol", "atol"))
        stop("Unknown option: ", arg)
      opts[[name]] <- as.numeric(sub("^[^=]+=", "", arg))
    }
  }
  values <- unlist(opts[c("dt", "long_dt", "long_hmax", "rtol", "atol")])
  if (any(!is.finite(values) | values <= 0)) stop("Numerical options must be positive and finite.")
  if (opts$dt >= opts$years || opts$long_dt > opts$window/2)
    stop("Output spacings are too large for these time windows.")
  opts
}

#' Tilt initial susceptibility across ages while preserving compartment totals
#' @param m Model list containing reference states and age-bin midpoints.
#' @param eps Maximum relative change in each susceptible age weight.
#' @param direction Character string, "younger" or "older".
#' @param tilt Function accepting weights, eps and an age profile and returning
#'   normalized perturbed weights.
#' @return Initial-state list with susceptible and recovered population
#'   proportions, infectious age weights and log total infectious proportion.
s1_reconstruction_initial <- function(m, eps, direction, tilt) {
  initial <- m$reference
  profile <- if (direction == "younger") -m$midages else m$midages
  initial$S <- sum(m$reference$S)*tilt(m$reference$S, eps, profile)
  initial$R <- m$reference$R + m$reference$S - initial$S
  before <- m$reference$S + m$reference$R + exp(m$reference$logI)*m$reference$p
  after <- initial$S + initial$R + exp(initial$logI)*initial$p
  if (max(abs(after - before)) > 1e-12 || min(initial$R) < 0 ||
      abs(sum(initial$S) - sum(m$reference$S)) > 1e-12 ||
      abs(sum(initial$R) - sum(m$reference$R)) > 1e-12 ||
      !identical(initial$p, m$reference$p) || !identical(initial$logI, m$reference$logI) ||
      max(abs(initial$S/m$reference$S - 1)) > eps + 1e-12)
    stop("Immunity perturbation failed its initial-state checks.")
  initial
}

#' Compare recent incidence burdens over a rolling time window
#' @param time Increasing observation times in years, beginning at zero.
#' @param rec Cumulative incidence along the reconstructed trajectory.
#' @param ref Cumulative incidence along the reference trajectory, in the same
#'   units as rec.
#' @param window Window length in years; early windows begin at time zero.
#' @return List with percentage deviations, reference and reconstruction window
#'   burdens, and window start times. Zero reference burdens give NA deviations.
s1_reconstruction_rolling_error <- function(time, rec, ref, window = 10) {
  if (length(time) != length(rec) || length(time) != length(ref) ||
      any(!is.finite(c(time, rec, ref))) || any(diff(time) <= 0) ||
      abs(time[1]) > 1e-12 || !is.finite(window) || window <= 0)
    stop("Invalid rolling-incidence inputs.")
  start <- pmax(0, time - window)
  past_ref <- approx(time, ref, xout = start, rule = 1)$y
  past_rec <- approx(time, rec, xout = start, rule = 1)$y
  ref_burden <- ref - past_ref
  rec_burden <- rec - past_rec
  if (min(c(ref_burden, rec_burden)) < -1e-10)
    stop("Negative rolling incidence.")
  error <- rep(NA_real_, length(time))
  defined <- ref_burden > 0
  error[defined] <- 100*(rec_burden[defined] - ref_burden[defined])/ref_burden[defined]
  list(error_percent = error, reference_window_incidence = ref_burden,
       reconstruction_window_incidence = rec_burden, window_start = start)
}

#' Summarize rolling-incidence deviations for every reconstruction
#' @param saved Figure S1 analysis data containing options, model and solutions.
#' @return Data frame of final and maximum absolute percentage deviations,
#'   window burdens and window boundaries for each method and contact matrix.
s1_reconstruction_summary <- function(saved) {
  m <- saved$model
  rows <- list()
  #' Append one reconstruction's rolling-incidence summary
  #' @param page Character label for the baseline, short or long comparison.
  #' @param key Reconstruction method or immunity-perturbation identifier.
  #' @param id Contact-matrix index in the model.
  #' @param ref Reference solution with time and cumulative_incidence vectors.
  #' @param rec Reconstructed cumulative incidence on the reference time grid.
  #' @return Appended summary data frame, invisibly; also updates rows.
  add <- function(page, key, id, ref, rec) {
    roll <- s1_reconstruction_rolling_error(ref$time, rec, ref$cumulative_incidence, saved$options$window)
    rows[[length(rows) + 1L]] <<- data.frame(page = page, variant = key, WAIFW = m$labels[id],
      horizon_years = tail(ref$time, 1),
      end_rolling_error_percent = tail(roll$error_percent, 1),
      max_abs_rolling_error_percent = max(abs(roll$error_percent), na.rm = TRUE),
      reference_window_incidence = tail(roll$reference_window_incidence, 1),
      reconstruction_window_incidence = tail(roll$reconstruction_window_incidence, 1),
      window_start_year = tail(roll$window_start, 1), window_years = saved$options$window)
  }
  for (id in seq_along(m$matrices)) {
    ref <- saved$references[[id]]
    add("baseline", "interval", id, ref, saved$intervals[[id]]$reconstruction_incidence)
    add("baseline", "instantaneous", id, ref, ref$reconstruction_incidence)
    for (variant in saved$variants) {
      add("short", variant$key, id, ref, saved$donors[[variant$key]][[id]]$reconstruction_incidence)
      long_ref <- saved$long_references[[id]]
      add("long", variant$key, id, long_ref,
          saved$long_donors[[variant$key]][[id]]$reconstruction_incidence)
    }
  }
  do.call(rbind, rows)
}

#' Assemble plotted trajectories and rolling-incidence quantities
#' @param saved Figure S1 analysis data containing model, options and solutions.
#' @return Long-format data frame with times, transmission coefficients,
#'   prevalence, cumulative incidence, window burdens and percentage deviations.
s1_reconstruction_curves <- function(saved) {
  rows <- list()
  #' Append the plotted series for one source and reference pair
  #' @param page Character label for the baseline, short or long comparison.
  #' @param key Reconstruction method or immunity-perturbation identifier.
  #' @param id Contact-matrix index in the model.
  #' @param ref Reference solution defining the time grid and comparison burden.
  #' @param source Coefficient-source solution and its homogeneous reconstruction.
  #' @return Appended curve data frame, invisibly; also updates rows.
  add <- function(page, key, id, ref, source) {
    roll <- s1_reconstruction_rolling_error(ref$time, source$reconstruction_incidence,
                                  ref$cumulative_incidence, saved$options$window)
    b <- if (length(source$bh) == length(ref$time)) source$bh else c(NA_real_, source$bh)
    rows[[length(rows) + 1L]] <<- data.frame(page = page, variant = key,
      WAIFW = saved$model$labels[id], time_years = ref$time, beta_hat_over_gamma = b/saved$model$gamma,
      infected_proportion = exp(source$reconstruction_logI),
      reference_infected_proportion = exp(ref$logI),
      cumulative_incidence = source$reconstruction_incidence,
      reference_cumulative_incidence = ref$cumulative_incidence,
      window_start_year = roll$window_start, window_length_years = ref$time - roll$window_start,
      window_incidence = roll$reconstruction_window_incidence,
      reference_window_incidence = roll$reference_window_incidence,
      rolling_error_percent = roll$error_percent)
  }
  for (id in seq_along(saved$model$matrices)) {
    ref <- saved$references[[id]]
    add("baseline", "interval", id, ref, saved$intervals[[id]])
    add("baseline", "instantaneous", id, ref, ref)
    for (v in saved$variants) {
      add("short", v$key, id, ref, saved$donors[[v$key]][[id]])
      add("long", v$key, id, saved$long_references[[id]], saved$long_donors[[v$key]][[id]])
    }
  }
  do.call(rbind, rows)
}

#' Check rolling-window calculations and instantaneous reconstruction accuracy
#' @param saved Figure S1 analysis data with short and extended source solutions.
#' @return List of maximum prevalence error, rolling-incidence error and
#'   population/composition drift. Errors are percentages; drift is absolute.
#' @details Synthetic incidence series test proportional bias, equal burdens,
#'   zero denominators and the removal of old incidence from a rolling window.
s1_reconstruction_validate <- function(saved) {
  opts <- saved$options
  tests <- list(list(time = 0:30, ref = 0:30, rec = 1.2*(0:30), expected = 20),
                list(time = 0:30, ref = 0:30, rec = 0:30, expected = 0))
  for (test in tests) {
    roll <- s1_reconstruction_rolling_error(test$time, test$rec, test$ref, opts$window)
    if (!is.na(roll$error_percent[1]) ||
        max(abs(roll$error_percent[-1] - test$expected)) > 1e-10)
      stop("Rolling error fails its constant-incidence unit test.")
  }
  zero <- s1_reconstruction_rolling_error(0:30, rep(0, 31), rep(0, 31), opts$window)
  if (any(!is.na(zero$error_percent))) stop("Zero-incidence ratio must be undefined.")
  pulse <- s1_reconstruction_rolling_error(0:30, (0:30) + pmin(0:30, 1), 0:30, opts$window)
  if (max(abs(pulse$error_percent[which((0:30) > opts$window + 1)])) > 1e-10)
    stop("Early cumulative differences did not leave the rolling window.")
  all_sources <- c(saved$references, saved$long_references,
                  unlist(saved$donors, recursive = FALSE),
                  unlist(saved$long_donors, recursive = FALSE))
  infectious_error <- burden_error <- drift <- 0
  for (x in all_sources) {
    infectious_error <- max(infectious_error, 100*max(abs(expm1(x$reconstruction_logI - x$logI))))
    own <- s1_reconstruction_rolling_error(x$time, x$reconstruction_incidence, x$cumulative_incidence, opts$window)
    burden_error <- max(burden_error, max(abs(own$error_percent), na.rm = TRUE))
    drift <- max(drift, x$drift)
  }
  if (infectious_error > 1e-4 || burden_error > 1e-4 || drift > 1e-7)
    stop("Instantaneous aggregate reconstruction failed verification.")
  list(max_source_reconstruction_infected_error_percent = infectious_error,
       max_source_reconstruction_window_error_percent = burden_error,
       max_population_or_infected_composition_drift = drift)
}

#' Generate the Figure S1 aggregate-reconstruction analysis
#' @return Validated diagnostic data invisibly, or invisible NULL after help.
#' @details Reads command-line options, calculates or loads trajectories, and
#'   writes the four-page PDF, summary and curve tables, initial states and cache.
s1_reconstruction_main <- function() {
  opts <- s1_reconstruction_options(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    cat("Rscript R/CODEX/FigureS1-further-analysis_CODEX.R [--force] [--plots-only] [--output=diagnostics/FigureS1-further-analysis-NAME.pdf]\n",
      "Default output: diagnostics/FigureS1-further-analysis.pdf.\n",
      "Creates four pages: note, baseline 0-10, immunity sensitivity 0-10 and 0-50.\n",
      "Rolling incidence window is fixed at 10 years. Optional dt, long-dt, long-hmax, rtol, atol.\n", sep = "")
    return(invisible(NULL))
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  script_dir <- dirname(normalizePath(script, mustWork = TRUE))
  repo <- dirname(dirname(script_dir))
  cache_timing <- new.env(parent = baseenv())
  sys.source(file.path(repo, "R", "CODEX", "cache-timing_CODEX.R"), envir = cache_timing)
  run_started <- cache_timing$cache_timing_start()
  e <- new.env(parent = globalenv())
  sys.source(file.path(repo, "R", "CODEX", "S1-model-helpers_CODEX.R"), envir = e)
  sys.source(file.path(repo, "R", "CODEX", "FigureS1-further-analysis-helpers_CODEX.R"), envir = e)
  output <- if (is.null(opts$output)) file.path(repo, "diagnostics", "FigureS1-further-analysis.pdf") else opts$output
  if (!grepl("^FigureS1-further-analysis(-[[:alnum:]_-]+)?[.]pdf$", basename(output), ignore.case = TRUE))
    stop("Output basename must be FigureS1-further-analysis.pdf or FigureS1-further-analysis-NAME.pdf.")
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  output <- file.path(normalizePath(dirname(output), mustWork = TRUE), basename(output))
  diagnostic_dir <- normalizePath(file.path(repo, "diagnostics"), mustWork = TRUE)
  if (dirname(output) != diagnostic_dir) stop("Figure S1 analysis outputs must be in this repository's diagnostics directory.")
  paths <- c(pdf = output, summary = sub("[.]pdf$", "-summary.csv", output, ignore.case = TRUE),
    initial = sub("[.]pdf$", "-initial-states.csv", output, ignore.case = TRUE),
    curves = sub("[.]pdf$", "-curves.csv", output, ignore.case = TRUE),
    data = sub("[.]pdf$", "-plot-data.rds", output, ignore.case = TRUE))
  if (any(file.exists(paths)) && !opts$force) stop("Figure S1 analysis output exists; use --force to replace only this diagnostic.")
  provenance_paths <- file.path(repo, c("R/CODEX/FigureS1-further-analysis_CODEX.R", "R/CODEX/FigureS1-further-analysis-helpers_CODEX.R",
    "R/CODEX/S1-model-helpers_CODEX.R", "R/0_helper-functions.R", "R/0_SIR-age-functions.R", "data/polymodRaw.csv", "R/CODEX/cache-timing_CODEX.R"))
  hashes <- tools::md5sum(provenance_paths)
  config <- opts[setdiff(names(opts), c("output", "force", "plots_only", "help"))]
  if (opts$plots_only) {
    if (!file.exists(paths[["data"]])) stop("Figure S1 plot data are missing.")
    saved <- readRDS(paths[["data"]])
    if (!identical(saved$version, 1L) || !identical(saved$options, config) ||
        !identical(saved$hashes, hashes)) stop("Saved data do not match current model sources or numerical options.")
  } else {
    for (pkg in c("deSolve", "KernSmooth", "nleqslv"))
      if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)
    m <- e$diag_model(repo)
    e$diag_verify_rhs(m)
    times <- seq(0, opts$years, by = opts$dt)
    if (tail(times, 1) < opts$years - 1e-12) times <- c(times, opts$years)
    #' Solve a reference source and its instantaneous aggregate reconstruction
    #' @param id Contact-matrix index in the model.
    #' @return Source and reconstructed trajectories on the short time grid.
    references <- lapply(seq_along(m$matrices), function(id) {
      message("Reference: ", m$labels[id])
      e$diag_solve(m$reference, id, m, times, opts, retain_age = TRUE)
    })
    intervals <- lapply(references, e$diag_interval_reconstruction, m = m, opts = opts)
    long_refs <- lapply(references, e$diag_extend, m = m, opts = opts)
    variants <- list()
    for (eps in c(0.01, 0.05)) for (direction in c("younger", "older")) {
      key <- paste0(direction, "_", round(100*eps))
      variants[[key]] <- list(key = key, label = paste0(100*eps, "% ", direction),
        eps = eps, direction = direction,
        initial = s1_reconstruction_initial(m, eps, direction, e$diag_tilt))
    }
    donors <- long_donors <- list()
    max_age_population_difference <- 0
    for (v in variants) {
      e$diag_verify_rhs(m, v$initial)
      #' Solve the current immunity perturbation for one contact matrix
      #' @param id Contact-matrix index in the model.
      #' @return Perturbed source and reconstruction, including age-specific states.
      donors[[v$key]] <- lapply(seq_along(m$matrices), function(id) {
        message("Immunity perturbation ", v$label, ": ", m$labels[id])
        e$diag_solve(v$initial, id, m, times, opts, retain_age = TRUE)
      })
      long_donors[[v$key]] <- lapply(donors[[v$key]], e$diag_extend, m = m, opts = opts)
      for (id in seq_along(m$matrices)) {
        x <- long_donors[[v$key]][[id]]; ref <- long_refs[[id]]
        delta <- (x$age_S + x$age_I + x$age_R) - (ref$age_S + ref$age_I + ref$age_R)
        max_age_population_difference <- max(max_age_population_difference, max(abs(delta)))
      }
    }
    if (max_age_population_difference > 1e-7) stop("Population age trajectories differ between initial immunity profiles.")
    #' Drop age-resolved state arrays from a solution after validation
    #' @param x Solution list containing aggregate and age-specific trajectories.
    #' @return Solution list with aggregate trajectories and diagnostics retained.
    discard_age <- function(x) { x[c("age_S", "age_I", "age_R")] <- NULL; x }
    references <- lapply(references, discard_age)
    long_refs <- lapply(long_refs, discard_age)
    #' Retain aggregate solution fields for one immunity perturbation
    #' @param x List of solutions indexed by contact matrix.
    #' @return List of aggregate-only solution records.
    donors <- lapply(donors, function(x) lapply(x, discard_age))
    #' Retain aggregate fields from extended solutions for one immunity perturbation
    #' @param x List of extended solutions indexed by contact matrix.
    #' @return List of aggregate-only extended solution records.
    long_donors <- lapply(long_donors, function(x) lapply(x, discard_age))
    m$helper <- NULL
    saved <- list(version = 1L, options = config, hashes = hashes, model = m,
      variants = variants, references = references, intervals = intervals,
      long_references = long_refs, donors = donors, long_donors = long_donors,
      max_age_population_difference = max_age_population_difference)
  }
  saved$checks <- s1_reconstruction_validate(saved)
  saved$summary <- s1_reconstruction_summary(saved)
  saved$initial_states <- do.call(rbind, lapply(c(list(reference = list(initial = saved$model$reference)), saved$variants),
    #' Tabulate the initial age-specific disease-state allocation
    #' @param v Reference or perturbation record containing an initial state.
    #' @return Data frame of age-bin populations, S/I/R proportions and relative
    #'   susceptible changes.
    function(v) {
      initial <- v$initial
      I <- exp(initial$logI)*initial$p
      data.frame(case = if (is.null(v$key)) "reference" else v$key,
        lower_age = c(0, head(saved$model$ages, -1)), upper_age = saved$model$ages,
        S = initial$S, I = I, R = initial$R, population = initial$S + I + initial$R,
        susceptible_relative_change = initial$S/saved$model$reference$S - 1)
    }))
  curves <- s1_reconstruction_curves(saved)
  numerical_timing <- cache_timing$cache_timing_mark(run_started)
  sys.source(file.path(repo, "R", "CODEX", "FigureS1-further-analysis-plots_CODEX.R"), envir = environment())
  build_dir <- tempfile("S1-aggregate-reconstruction-build-", tmpdir = diagnostic_dir)
  dir.create(build_dir)
  on.exit(unlink(build_dir, recursive = TRUE), add = TRUE)
  staged <- file.path(build_dir, basename(paths))
  names(staged) <- names(paths)
  s1_reconstruction_draw(saved, staged[["pdf"]])
  write.csv(saved$summary, staged[["summary"]], row.names = FALSE)
  write.csv(saved$initial_states, staged[["initial"]], row.names = FALSE)
  write.csv(curves, staged[["curves"]], row.names = FALSE)
  saved <- cache_timing$cache_timing_record(saved, run_started, numerical_timing,
    if (opts$plots_only) "redraw" else "full")
  saveRDS(saved, staged[["data"]])
  if (!all(file.exists(staged))) stop("Incomplete staged diagnostic outputs.")
  for (key in names(paths)) if (!file.rename(staged[[key]], paths[[key]]))
    stop("Could not save separate diagnostic output: ", paths[[key]])
  cache_timing$cache_timing_complete(saved, run_started, paths[["data"]],
    if (opts$plots_only) "redraw" else "full")
  message("Wrote four letter-sized pages: ", output)
  message("Maximum per-age population difference: ", format(saved$max_age_population_difference, digits = 4))
  message("Maximum instantaneous source/reconstruction rolling error: ",
          format(saved$checks$max_source_reconstruction_window_error_percent, digits = 4), "%")
  print(saved$summary[c("page", "variant", "WAIFW", "end_rolling_error_percent")], row.names = FALSE)
  invisible(saved)
}

if (sys.nframe() == 0) s1_reconstruction_main()
