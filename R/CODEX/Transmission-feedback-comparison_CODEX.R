#' Compare aggregate transmission along original and feedback trajectories
#'
#' @details Run Rscript R/CODEX/Transmission-feedback-comparison_CODEX.R --force.
#'   Use --plots-only --force to redraw saved calculations.
#' @return Writes PDF, PNG, numerical tables, data cache and timing receipt.

#' Calculate incoming minus outgoing flows between successive age bins
#' @param state Age-specific compartment sizes or infectious age weights.
#' @param aging Aging-out rates, zero for the terminal bin.
#' @return Vector of net age-bin flows.
feedback_aging <- function(state, aging) {
  outgoing <- state*aging
  c(0, head(outgoing, -1)) - outgoing
}

#' Evaluate a structured trajectory with optional transmission feedback
#' @param t Time in years.
#' @param y State containing age-specific S, R, infectious weights p and log total I.
#' @param parms List containing model, contact-matrix id and feedback flag.
#' @return deSolve list of derivatives and instantaneous beta_hat, k, population
#'   and infectious-weight sum.
#' @details All compartments are population proportions. The coefficient is
#'   evaluated before feedback. Log prevalence resolves very small infected totals.
feedback_rhs <- function(t, y, parms) {
  m <- parms$model
  a <- m$a
  S <- y[seq_len(a)]
  R <- y[a + seq_len(a)]
  p <- y[2*a + seq_len(a)]
  I <- unname(exp(y[3*a + 1]))
  n <- sum(S) + sum(R) + I
  contact <- as.vector(m$matrices[[parms$id]] %*% p)
  b <- m$beta[parms$id] * if (parms$feedback) m$flat_scalar else 1
  bh <- b*sum(S*contact)/sum(S)
  k <- m$beta_ref/bh
  q <- b*S*contact/n
  if (parms$feedback) q <- k*q
  Q <- sum(q)
  dS <- -I*q - m$mu*S + feedback_aging(S, m$aging)
  dR <- m$gamma*I*p - m$mu*R + feedback_aging(R, m$aging)
  dS[1] <- dS[1] + m$mu*n*(1 - m$v)
  dR[1] <- dR[1] + m$mu*n*m$v
  dp <- feedback_aging(p, m$aging) + q - p*Q
  list(c(dS, dR, dp, Q - (m$gamma + m$mu)),
       beta_hat = bh, k = k, population = n, sum_p = sum(p))
}

#' Integrate a structured trajectory on a daily output grid
#' @param m Calibrated model inputs.
#' @param id Contact-matrix index.
#' @param feedback Whether to impose homogeneous aggregate incidence.
#' @param opts Numerical settings with times, dt, rtol and atol.
#' @return Matrix of states and instantaneous coefficient diagnostics.
feedback_solve <- function(m, id, feedback, opts) {
  ref <- m$reference
  y <- c(ref$S, ref$R, ref$p, ref$logI)
  names(y) <- c(paste0("S", seq_len(m$a)), paste0("R", seq_len(m$a)),
                paste0("p", seq_len(m$a)), "logI")
  deSolve::ode(y, times = opts$times, func = feedback_rhs,
    parms = list(model = m, id = id, feedback = feedback),
    rtol = opts$rtol, atol = opts$atol, hmax = opts$dt, maxsteps = 100000)
}

#' Evaluate homogeneous SIR with the constant reference transmission coefficient
#' @param t Time in years.
#' @param y Aggregate susceptible, recovered and log infectious proportions.
#' @param m Calibrated model inputs.
#' @return deSolve derivative list.
feedback_homogeneous_rhs <- function(t, y, m) {
  S <- y[1]
  R <- y[2]
  I <- exp(y[3])
  n <- S + R + I
  infections <- m$beta_ref*S*I/n
  list(c(m$mu*n*(1 - m$v) - infections - m$mu*S,
         m$mu*n*m$v + m$gamma*I - m$mu*R,
         m$beta_ref*S/n - (m$gamma + m$mu)))
}

#' Check transformed derivatives against the original age-structured model
#' @param y State in S, R, p, logI coordinates.
#' @param t Time of the sampled state.
#' @param id Contact-matrix index.
#' @param feedback Whether transmission feedback is enabled.
#' @param m Calibrated model inputs with original helper functions.
#' @return Named residuals for derivatives and the instantaneous coefficient.
feedback_reference_residual <- function(y, t, id, feedback, m) {
  a <- m$a
  I <- exp(y[3*a + 1])
  p <- y[2*a + seq_len(a)]
  counts <- c(t(cbind(y[seq_len(a)], I*p, y[a + seq_len(a)])))*m$pop
  own <- feedback_rhs(t, y, list(model = m, id = id, feedback = feedback))
  d <- own[[1]]
  dI <- I*(d[2*a + seq_len(a)] + p*d[3*a + 1])
  derived <- c(t(cbind(d[seq_len(a)], dI, d[a + seq_len(a)])))*m$pop
  scalar <- m$beta[id]/((m$gamma + m$mu)*17)
  beta0 <- if (feedback) m$beta_ref else m$beta[id]
  waifw <- m$matrices[[id]] * if (feedback) scalar else 1
  original <- m$helper$sir_age_structured(t, c(counts, new_inf = 0, BH = 0),
    c(beta0 = beta0, beta1 = 0, p = 0, gamma = m$gamma, delta = 0),
    compartments = c("S", "I", "R"), age_classes = m$ages,
    mort = rep(m$mu, a),
    Fmat = m$helper$buildFMatrix(m$ages, rep(m$mu, a), 3),
    vax_rates = m$v, waifw = waifw, adjust_beta_flag = feedback)[[1]]
  c(rhs = max(abs(derived - head(original, 3*a))/
                pmax(1, abs(head(original, 3*a)))),
    coefficient = abs(own$beta_hat - tail(original, 1))/
      max(1, abs(own$beta_hat)))
}

#' Calculate the two coefficient trajectories and numerical validation tables
#' @param m Calibrated model inputs.
#' @param opts Numerical integration settings.
#' @return List of curves, summary and validation tables.
feedback_calculate <- function(m, opts) {
  curves <- summaries <- checks <- list()
  #' Record a validation residual and stop if it exceeds its tolerance
  #' @param matrix Contact-matrix name.
  #' @param mode Trajectory or comparison label.
  #' @param check Validation identifier.
  #' @param value Nonnegative discrepancy.
  #' @param tolerance Maximum permitted discrepancy.
  #' @return Updated check collection invisibly.
  record <- function(matrix, mode, check, value, tolerance) {
    checks[[length(checks) + 1L]] <<- data.frame(matrix = matrix, mode = mode,
      check = check, value = unname(value), tolerance = tolerance)
    if (!is.finite(value) || value > tolerance)
      stop("Validation failed: ", matrix, " / ", mode, " / ", check,
           " = ", format(value, digits = 8))
    invisible(NULL)
  }
  homogeneous <- deSolve::ode(c(S = sum(m$reference$S), R = sum(m$reference$R),
    logI = m$reference$logI), times = opts$times,
    func = feedback_homogeneous_rhs, parms = m,
    rtol = opts$rtol, atol = opts$atol, hmax = opts$dt, maxsteps = 100000)
  for (id in seq_along(m$matrices)) {
    message("Calculating ", m$labels[id], ": original and feedback trajectories")
    original <- feedback_solve(m, id, FALSE, opts)
    adjusted <- feedback_solve(m, id, TRUE, opts)
    for (mode in c("original", "feedback")) {
      fit <- if (mode == "original") original else adjusted
      is_feedback <- mode == "feedback"
      states <- fit[, seq_len(3*m$a + 1) + 1, drop = FALSE]
      record(m$labels[id], mode, "population_conservation",
             max(abs(fit[, "population"] - 1)), 1e-8)
      record(m$labels[id], mode, "infectious_weight_sum",
             max(abs(fit[, "sum_p"] - 1)), 1e-8)
      record(m$labels[id], mode, "negative_state",
             max(0, -min(states[, seq_len(3*m$a)])), 1e-9)
      record(m$labels[id], mode, "reciprocal_identity",
             max(abs(fit[, "beta_hat"]/m$beta_ref*fit[, "k"] - 1)), 1e-12)
      sampled <- unique(round(seq(1, nrow(fit), length.out = 5)))
      residuals <- matrix(NA_real_, length(sampled), 2)
      for (j in seq_along(sampled)) {
        i <- sampled[j]
        residuals[j, ] <- feedback_reference_residual(
          states[i, ], fit[i, "time"], id, is_feedback, m)
      }
      record(m$labels[id], mode, "original_rhs_relative_residual",
             max(residuals[, 1]), 1e-9)
      record(m$labels[id], mode, "original_coefficient_relative_residual",
             max(residuals[, 2]), 1e-11)
      if (id %in% c(3, 5)) {
        tighter <- opts
        tighter$rtol <- opts$rtol/50
        tighter$atol <- opts$atol/50
        tighter$dt <- opts$dt/2
        refined <- feedback_solve(m, id, is_feedback, tighter)
        record(m$labels[id], mode, "refined_coefficient_relative_difference",
          max(abs(refined[, "beta_hat"]/fit[, "beta_hat"] - 1)), 1e-5)
      }
    }
    S_original <- rowSums(original[, paste0("S", seq_len(m$a)), drop = FALSE])
    R_original <- rowSums(original[, paste0("R", seq_len(m$a)), drop = FALSE])
    S_feedback <- rowSums(adjusted[, paste0("S", seq_len(m$a)), drop = FALSE])
    R_feedback <- rowSums(adjusted[, paste0("R", seq_len(m$a)), drop = FALSE])
    record(m$labels[id], "feedback", "homogeneous_S_absolute_difference",
           max(abs(S_feedback - homogeneous[, "S"])), 1e-7)
    record(m$labels[id], "feedback", "homogeneous_R_absolute_difference",
           max(abs(R_feedback - homogeneous[, "R"])), 1e-7)
    record(m$labels[id], "feedback", "homogeneous_I_relative_difference",
           max(abs(expm1(adjusted[, "logI"] - homogeneous[, "logI"]))), 1e-5)
    u <- original[, "beta_hat"]/m$beta_ref
    v <- adjusted[, "beta_hat"]/m$beta_ref
    if (id == 1) {
      record(m$labels[id], "original", "flat_reference_ratio",
             max(abs(u - 1)), 1e-10)
      record(m$labels[id], "feedback", "flat_calibration_ratio",
             max(abs(v - m$flat_scalar)), 1e-10)
    }
    curves[[id]] <- data.frame(matrix = m$labels[id], time_years = opts$times,
      original_ratio = u, feedback_inverse_k = v, feedback_k = adjusted[, "k"],
      original_betahat = original[, "beta_hat"],
      feedback_unscaled_betahat = adjusted[, "beta_hat"],
      S_original = S_original, I_original = exp(original[, "logI"]),
      R_original = R_original, S_feedback = S_feedback,
      I_feedback = exp(adjusted[, "logI"]), R_feedback = R_feedback)
    fold <- pmax(v/u, u/v)
    maximum <- which.max(fold)
    comparison_tolerance <- 1e-6
    opposite <- (u > 1 + comparison_tolerance & v < 1 - comparison_tolerance) |
      (u < 1 - comparison_tolerance & v > 1 + comparison_tolerance)
    summaries[[id]] <- data.frame(matrix = m$labels[id],
      original_minimum = min(u), original_maximum = max(u),
      feedback_minimum = min(v), feedback_maximum = max(v),
      maximum_pointwise_fold_difference = fold[maximum],
      maximum_fold_time_years = opts$times[maximum],
      maximum_absolute_ratio_difference = max(abs(v - u)),
      unity_comparison_tolerance = comparison_tolerance,
      grid_fraction_on_opposite_sides_of_one = mean(opposite))
  }
  list(curves = do.call(rbind, curves), summary = do.call(rbind, summaries),
       checks = do.call(rbind, checks))
}

#' Write numerical tables for a calculated or cached comparison
#' @param saved Results containing curves, summary, checks and source hashes.
#' @param prefix Output basename including its directory.
#' @return NULL invisibly after writing four CSV files.
feedback_write_tables <- function(saved, prefix) {
  write.csv(saved$curves, paste0(prefix, "-curves.csv"), row.names = FALSE)
  write.csv(saved$summary, paste0(prefix, "-summary.csv"), row.names = FALSE)
  write.csv(saved$checks, paste0(prefix, "-checks.csv"), row.names = FALSE)
  write.csv(data.frame(file = names(saved$hashes), md5 = unname(saved$hashes)),
            paste0(prefix, "-inputs.csv"), row.names = FALSE)
  invisible(NULL)
}

#' Run, save or redraw the transmission-feedback comparison
#' @return NULL invisibly after writing the diagnostic outputs.
feedback_main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(!args %in% c("--force", "--plots-only")))
    stop("Options are --force and --plots-only.")
  force <- "--force" %in% args
  redraw <- "--plots-only" %in% args
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  script_dir <- dirname(normalizePath(script))
  repo <- dirname(dirname(script_dir))
  previous <- setwd(repo)
  on.exit(setwd(previous), add = TRUE)
  source("R/CODEX/cache-timing_CODEX.R", local = TRUE)
  source("R/CODEX/S1-model-helpers_CODEX.R", local = TRUE)
  source("R/CODEX/Transmission-feedback-comparison-plots_CODEX.R", local = TRUE)
  prefix <- "diagnostics/Transmission-feedback-comparison"
  dir.create("diagnostics", showWarnings = FALSE)
  cache <- paste0(prefix, "-plot-data.rds")
  numerical_sources <- c("R/CODEX/Transmission-feedback-comparison_CODEX.R",
    "R/CODEX/S1-model-helpers_CODEX.R", "R/CODEX/cache-timing_CODEX.R",
    "R/0_helper-functions.R", "R/0_SIR-age-functions.R", "data/polymodRaw.csv",
    "R/2.3_plot-example-rebounds.R", "R/2.4_demonstrate-beta-hat.R")
  hashes <- tools::md5sum(numerical_sources)
  untouched <- c("R/0_helper-functions.R", "R/0_SIR-age-functions.R",
    "R/2.3_plot-example-rebounds.R", "R/2.4_demonstrate-beta-hat.R",
    "figures/beta_hat_illustration.pdf", "figures/beta_hat_illustration_toSIR.pdf",
    "figures/release_examples_age.pdf", "ms/measles_honeymoon_main.tex",
    "ms/measles_honeymoon.pdf", "supp/supplementary_material.tex",
    "supp/supplementary_material.pdf")
  untouched_hashes <- tools::md5sum(untouched)
  if (!force && any(file.exists(paste0(prefix, c(".pdf", ".png", "-plot-data.rds")))))
    stop("Outputs exist; use --force to replace this analysis's outputs.")
  if (redraw) {
    if (!file.exists(cache)) stop("Run the calculation before requesting --plots-only.")
    saved <- readRDS(cache)
    if (!identical(saved$hashes, hashes))
      stop("Numerical sources changed; regenerate without --plots-only.")
    feedback_plot_outputs(saved, prefix)
    feedback_write_tables(saved, prefix)
  } else {
    started <- cache_timing_start()
    message("Preparing the calibrated model")
    m <- diag_model_inputs(repo)
    m$beta_ref <- m$beta[1]
    m$flat_scalar <- m$beta[1]/((m$gamma + m$mu)*17)
    opts <- list(times = seq(0, 10, by = 1/(52*7)), dt = 1/(52*7),
                 rtol = 1e-10, atol = 1e-12)
    saved <- feedback_calculate(m, opts)
    saved$hashes <- hashes
    saved$options <- opts
    saved$labels <- m$labels
    saved$order <- m$order
    saved$calibration <- data.frame(matrix = m$labels, beta = m$beta,
      beta_ref = m$beta_ref, flat_scalar = m$flat_scalar)
    saved$model <- m
    saved$model$helper <- NULL
    saved$original_file_hashes <- untouched_hashes
    numerical <- cache_timing_mark(started)
    feedback_plot_outputs(saved, prefix)
    feedback_write_tables(saved, prefix)
    saved <- cache_timing_record(saved, started, numerical, mode = "full")
    saveRDS(saved, cache)
    receipt <- cache_timing_complete(saved, started, cache, mode = "full")
    message(sprintf("Completed in %.2f s, including calculations and output writing.",
                    receipt$generation$total_elapsed_seconds))
  }
  stopifnot(identical(untouched_hashes, tools::md5sum(untouched)))
  print(saved$summary, row.names = FALSE, digits = 5)
  message("Original source and figure fingerprints are unchanged.")
  invisible(NULL)
}

if (sys.nframe() == 0L) feedback_main()
