#' Average a raised-cosine cohort shape over the model's age bins
#' @param ages Increasing upper boundaries of the model age bins, in years.
#' @param center Center age of the cohort shape, in years.
#' @param halfwidth Half-width of its support, in years.
#' @return Numeric vector of age-bin averages. The open-ended terminal bin is zero.
cohort_shape <- function(ages, center, halfwidth) {
  if (any(!is.finite(ages)) || any(diff(c(0, ages)) <= 0) ||
      !is.finite(center) || !is.finite(halfwidth) || halfwidth <= 0)
    stop("Invalid age bins or cohort-shape parameters.")
  lower <- c(0, head(ages, -1))
  left <- pmax(lower, center-halfwidth)
  right <- pmin(ages, center+halfwidth)
  inside <- right > left
  integral <- numeric(length(ages))
  integral[inside] <- (right[inside]-left[inside])/2 + halfwidth/(2*pi)*
    (sin(pi*(right[inside]-center)/halfwidth)-
       sin(pi*(left[inside]-center)/halfwidth))
  average <- integral/(ages-lower)
  average[length(ages)] <- 0
  pmax(0, pmin(1, average))
}

#' Construct localized immunity perturbations with fixed susceptible totals
#' @param model Model inputs containing age bins and the reference S, I, R state.
#' @return List with an infection-free reference model, sixteen perturbation
#'   records, age-profile table, cohort definitions, and numerical checks.
#' @details Each bin-averaged raised cosine is centered using susceptible weights
#'   and scaled to maximum absolute value one. Multiplying by either sign and by
#'   0.01 or 0.05 gives relative changes in susceptible numbers. Recovered changes
#'   compensate within each age bin, preserving population and total susceptibility.
cohort_initial_profiles <- function(model) {
  definitions <- data.frame(cohort = c("child", "young_adult", "middle", "older"),
    cohort_label = c("Children: 0-15", "Young adults: 15-35",
                     "Middle ages: 30-60", "Older adults: 55-85"),
    center_years = c(7.5, 25, 45, 70), halfwidth_years = c(7.5, 10, 15, 15))
  m <- model
  population <- m$reference$S + m$reference$R +
    exp(m$reference$logI)*m$reference$p
  m$reference$R <- population-m$reference$S
  m$reference$logI <- -Inf
  m$reference$p <- rep(0, m$a)
  weights <- m$reference$S/sum(m$reference$S)
  variants <- profile_rows <- check_rows <- list()
  #' Validate and record an initial-profile discrepancy
  #' @param name Descriptive check identifier.
  #' @param value Nonnegative discrepancy.
  #' @param tolerance Largest permitted discrepancy.
  #' @return Appended check data frame invisibly.
  check <- function(name, value, tolerance = 1e-12) {
    if (!is.finite(value) || value > tolerance)
      stop("Cohort-profile check failed: ", name, " (", value, ")")
    check_rows[[length(check_rows)+1L]] <<- data.frame(check = name, value = value,
      tolerance = tolerance, units = "absolute")
  }
  lower <- c(0, head(m$ages, -1))
  for (j in seq_len(nrow(definitions))) {
    d <- definitions[j, ]
    shape <- cohort_shape(m$ages, d$center_years, d$halfwidth_years)
    centered <- shape-sum(weights*shape)
    profile <- centered/max(abs(centered))
    check(paste0(d$cohort, "_weighted_center"), abs(sum(weights*profile)))
    check(paste0(d$cohort, "_unit_scale"), abs(max(abs(profile))-1))
    for (epsilon in c(0.01, 0.05)) for (sign in c(1, -1)) {
      direction <- if (sign == 1) "more_susceptible" else "less_susceptible"
      key <- paste(d$cohort, direction, round(100*epsilon), sep = "_")
      initial <- m$reference
      initial$S <- m$reference$S*(1+sign*epsilon*profile)
      initial$R <- population-initial$S
      check(paste0(key, "_total_S"), abs(sum(initial$S)-sum(m$reference$S)))
      check(paste0(key, "_age_population"), max(abs(initial$S+initial$R-population)))
      check(paste0(key, "_nonnegative"), max(0, -min(c(initial$S, initial$R))))
      check(paste0(key, "_relative_limit"),
        max(0, max(abs(initial$S/m$reference$S-1))-epsilon))
      variants[[key]] <- list(key = key, cohort = d$cohort,
        cohort_label = d$cohort_label, label = paste0(d$cohort_label,
          if (sign == 1) ": more susceptible" else ": less susceptible"),
        eps = epsilon, direction = direction, sign = sign, initial = initial,
        shape = shape, centered_profile = profile)
      profile_rows[[length(profile_rows)+1L]] <- data.frame(variant = key,
        cohort = d$cohort, cohort_label = d$cohort_label, epsilon = epsilon,
        direction = direction, sign = sign, lower_age = lower,
        upper_age = c(head(m$ages, -1), Inf), midpoint_age = m$midages,
        population = population, reference_S = m$reference$S,
        reference_R = m$reference$R, S = initial$S, I = 0, R = initial$R,
        relative_S_change = initial$S/m$reference$S-1,
        immunity_change_percentage_points = 100*(initial$R-m$reference$R)/population,
        bin_averaged_shape = shape, centered_shape = profile)
    }
  }
  list(model = m, variants = variants, profiles = do.call(rbind, profile_rows),
    cohort_definitions = definitions, checks = do.call(rbind, check_rows))
}

#' Compare contact-matrix honeymoon times under identical immunity perturbations
#' @param times Crossing-time table from honeymoon_calculate().
#' @param model Model containing labels and the display order of contact matrices.
#' @param tolerance_years Tolerance for classifying equal continuous times.
#' @return Data frame with reference and perturbed pairwise differences, their
#'   change in days, tie indicators, and strict ordering reversals for each method.
cohort_matrix_comparisons <- function(times, model, tolerance_years = 1e-7) {
  pairs <- combn(model$order, 2)
  rows <- list()
  for (variant in unique(times$variant)) {
    values <- times[times$variant == variant, , drop = FALSE]
    if (nrow(values) != length(model$matrices) || anyDuplicated(values$WAIFW))
      stop("Each cohort profile must be evaluated under every contact matrix.")
    for (method in c("continuous", "weekly")) for (j in seq_len(ncol(pairs))) {
      first <- values[values$WAIFW == pairs[1, j], , drop = FALSE]
      second <- values[values$WAIFW == pairs[2, j], , drop = FALSE]
      baseline <- first[[paste0("reference_", method, "_years")]]-
        second[[paste0("reference_", method, "_years")]]
      perturbed <- first[[paste0(method, "_years")]]-
        second[[paste0(method, "_years")]]
      tolerance <- if (method == "continuous") tolerance_years else 1e-12
      reference_tie <- abs(baseline) <= tolerance
      perturbed_tie <- abs(perturbed) <= tolerance
      rows[[length(rows)+1L]] <- data.frame(variant = variant,
        cohort = first$cohort, cohort_label = first$cohort_label,
        epsilon = first$epsilon, direction = first$direction,
        sign = first$sign, method = method, first_WAIFW = first$WAIFW,
        second_WAIFW = second$WAIFW, first_matrix = first$matrix,
        second_matrix = second$matrix, reference_gap_days = 365*baseline,
        perturbed_gap_days = 365*perturbed, gap_change_days = 365*(perturbed-baseline),
        reference_tie = reference_tie, perturbed_tie = perturbed_tie,
        strict_order_reversal = !reference_tie && !perturbed_tie &&
          sign(baseline) != sign(perturbed))
    }
  }
  do.call(rbind, rows)
}

#' Generate cohort-shaped honeymoon sensitivity calculations and plots
#' @return Validated results invisibly, or invisible NULL after printing help.
#' @details Writes only Honeymoon-cohort-shaped-immunity outputs in diagnostics/.
#'   The same sixteen age-specific susceptibility perturbations are applied to
#'   each contact matrix, and continuous and weekly threshold times are retained.
cohort_main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(!args %in% c("--force", "--plots-only", "--help")))
    stop("Unknown option: ", paste(setdiff(args, c("--force", "--plots-only", "--help")), collapse = ", "))
  if ("--help" %in% args) {
    cat("Rscript R/CODEX/Honeymoon-cohort-shaped-immunity_CODEX.R [--force] [--plots-only]\n",
        "Output: diagnostics/Honeymoon-cohort-shaped-immunity.pdf and companion tables.\n", sep = "")
    return(invisible(NULL))
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  script_dir <- dirname(normalizePath(script, mustWork = TRUE))
  root <- dirname(dirname(script_dir))
  timing <- new.env(parent = baseenv())
  sys.source(file.path(root, "R/CODEX/cache-timing_CODEX.R"), envir = timing)
  started <- timing$cache_timing_start()
  functions <- new.env(parent = globalenv())
  sys.source(file.path(root, "R/CODEX/S1-model-helpers_CODEX.R"), envir = functions)
  sys.source(file.path(root, "R/CODEX/Honeymoon-threshold-helpers_CODEX.R"), envir = functions)
  opts <- functions$honeymoon_options(args)
  output_dir <- file.path(root, "diagnostics")
  dir.create(output_dir, showWarnings = FALSE)
  base <- file.path(output_dir, "Honeymoon-cohort-shaped-immunity")
  paths <- setNames(paste0(base, c(".pdf", "-times.csv", "-profiles.csv",
    "-comparisons.csv", "-checks.csv", "-curves.csv", "-plot-data.rds")),
    c("pdf", "times", "profiles", "comparisons", "checks", "curves", "data"))
  if (any(file.exists(paths)) && !opts$force)
    stop("Cohort-shaped outputs already exist; use --force to replace this analysis.")
  source_paths <- file.path(root, c("R/CODEX/Honeymoon-cohort-shaped-immunity_CODEX.R",
    "R/CODEX/Honeymoon-threshold-helpers_CODEX.R", "R/CODEX/S1-model-helpers_CODEX.R",
    "R/CODEX/cache-timing_CODEX.R", "R/0_helper-functions.R", "R/0_SIR-age-functions.R",
    "data/polymodRaw.csv"))
  hashes <- tools::md5sum(source_paths)
  if (anyNA(hashes)) stop("A cohort-analysis source file is missing.")
  if (opts$plots_only) {
    if (!file.exists(paths[["data"]])) stop("Cohort-shaped numerical cache is missing.")
    result <- readRDS(paths[["data"]])
    if (!identical(result$version, 1L) || !identical(result$hashes, hashes))
      stop("Cohort-shaped data do not match current numerical sources.")
  } else {
    for (package in c("expm", "KernSmooth"))
      if (!requireNamespace(package, quietly = TRUE)) stop("Missing package: ", package)
    model <- functions$diag_model_inputs(root)
    saved <- cohort_initial_profiles(model)
    message("Calculating sixteen cohort-shaped profiles under five contact matrices.")
    result <- functions$honeymoon_calculate(saved, opts, model$helper)
    result$version <- 1L
    result$model$helper <- NULL
    result$profiles <- saved$profiles
    result$cohort_definitions <- saved$cohort_definitions
    result$checks <- rbind(saved$checks, result$checks)
    for (column in c("cohort", "cohort_label", "sign")) {
      #' Extract one cohort's metadata field
      #' @param key Variant identifier in the crossing-time table.
      #' @return Scalar metadata value for this variant.
      result$times[[column]] <- unlist(lapply(result$times$variant,
        function(key) saved$variants[[key]][[column]]), use.names = FALSE)
    }
    for (method in c("continuous", "weekly")) {
      result$times[[paste0(method, "_shift_percent")]] <- 100*
        (result$times[[paste0(method, "_years")]]/
          result$times[[paste0("reference_", method, "_years")]]-1)
    }
    result$comparisons <- cohort_matrix_comparisons(result$times, result$model)
    result$hashes <- hashes
  }
  numerical <- timing$cache_timing_mark(started)
  plotter <- new.env(parent = globalenv())
  sys.source(file.path(root, "R/CODEX/Honeymoon-cohort-shaped-immunity-plots_CODEX.R"), envir = plotter)
  staging <- tempfile("cohort-shaped-build-", tmpdir = output_dir)
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  staged <- file.path(staging, basename(paths))
  names(staged) <- names(paths)
  plotter$cohort_plot_pdf(result, staged[["pdf"]])
  for (name in c("times", "profiles", "comparisons", "checks", "curves"))
    write.csv(result[[name]], staged[[name]], row.names = FALSE, na = "NA")
  result <- timing$cache_timing_record(result, started, numerical,
    if (opts$plots_only) "redraw" else "full")
  saveRDS(result, staged[["data"]])
  for (name in names(paths)) if (!file.rename(staged[[name]], paths[[name]]))
    stop("Could not save cohort-shaped output: ", paths[[name]])
  timing$cache_timing_complete(result, started, paths[["data"]],
    if (opts$plots_only) "redraw" else "full")
  print(aggregate(continuous_shift_percent ~ matrix + epsilon, result$times, range), row.names = FALSE)
  message("All ", nrow(result$checks), " numerical checks passed.\nPDF: ", paths[["pdf"]])
  invisible(result)
}

if (sys.nframe() == 0L) cohort_main()
