#' Parse extremal-immunity search options
#' @param args Character vector of command-line arguments.
#' @return List of output flags, optimizer settings, random seed, and crossing
#'   tolerances in years.
extremal_options <- function(args) {
  opts <- list(force = FALSE, plots_only = FALSE, help = FALSE,
    random_starts = 12L, maxeval = 800L, seed = 20261012L,
    root_tol = 1e-11, first_event_resolution = 1e-7)
  for (arg in args) {
    if (arg == "--force") opts$force <- TRUE
    else if (arg == "--plots-only") opts$plots_only <- TRUE
    else if (arg == "--help") opts$help <- TRUE
    else if (grepl("^--(random-starts|maxeval|seed)=[0-9]+$", arg)) {
      key <- gsub("-", "_", sub("^--([^=]+)=.*", "\\1", arg))
      opts[[key]] <- as.integer(sub("^[^=]+=", "", arg))
    } else stop("Unknown option: ", arg)
  }
  if (opts$random_starts < 1L || opts$maxeval < 50L) stop("Search settings are too small.")
  opts
}

#' Optimize a linear objective over a weighted zero-sum box
#' @param c Numeric vector of coefficients in sum(weights * c * h).
#' @param weights Positive weights defining sum(weights * h) = 0.
#' @param maximize Logical; maximize the objective when TRUE, minimize otherwise.
#' @return Feasible vector h with entries between minus one and one, attaining
#'   the linear optimum through a weighted-median threshold.
extremal_vertex <- function(c, weights, maximize = TRUE) {
  order <- order(c)
  median <- c[order][which(cumsum(weights[order]) >= sum(weights)/2)[1]]
  h <- sign(c-median)
  ties <- which(c == median)
  h[ties] <- -sum(weights*h)/sum(weights[ties])
  if (!maximize) h <- -h
  if (max(abs(h)) > 1+1e-12 || abs(sum(weights*h)) > 1e-12)
    stop("Linear extremal profile is infeasible.")
  pmax(-1, pmin(1, h))
}

#' Shift and clip a vector into the weighted zero-sum box
#' @param q Numeric vector to balance.
#' @param weights Positive weights defining the zero-sum constraint.
#' @return Numeric vector h in [-1, 1] satisfying sum(weights * h) = 0.
extremal_balance <- function(q, weights) {
  #' Evaluate weighted imbalance after shifting and clipping
  #' @param lambda Common shift applied before clipping to [-1, 1].
  #' @return Weighted sum of the shifted, clipped vector.
  f <- function(lambda) sum(weights*pmax(-1, pmin(1, q-lambda)))
  lambda <- uniroot(f, c(min(q)-2, max(q)+2), tol = 1e-13)$root
  pmax(-1, pmin(1, q-lambda))
}

#' Search for immunity profiles giving extremal honeymoon times
#'
#' Uses multistart constrained optimization for POLYMOD and Diagonal contact
#' matrices at 1% and 5% relative susceptibility limits. Each profile preserves
#' total susceptibility and every age-class population. Candidate crossings are
#' checked against analytical bounds and earlier threshold excursions.
#'
#' @param saved Honeymoon diagnostic cache with model, initial states, and bounds.
#' @param opts Search and numerical settings returned by extremal_options().
#' @param helper Environment containing the model's get_Rt() function.
#' @return List of best-found times, age profiles, multistart optimization records,
#'   reproduction-number curves, candidate states, and numerical checks.
extremal_calculate <- function(saved, opts, helper) {
  m <- saved$model
  a <- m$a
  s0 <- saved$initial_S[, "reference"]
  weights <- s0/sum(s0)
  n0 <- m$reference$S+m$reference$R+exp(m$reference$logI)*m$reference$p
  L <- diag(-m$mu-m$aging)
  L[cbind(2:a, 1:(a-1))] <- m$aging[1:(a-1)]
  b <- c(m$mu*(1-m$v), rep(0, a-1))
  steady <- -solve(L, b)
  #' Construct a next-generation factor for one contact matrix
  #' @param k Index of the contact matrix.
  #' @return Transmission matrix multiplied by infectious residence times.
  B <- lapply(seq_along(m$matrices), function(k)
    (m$beta[k]*m$matrices[[k]]) %*% solve(m$gamma*diag(a)-L))
  checks <- list()
  #' Validate and append an extremal-search numerical check
  #' @param name Check identifier.
  #' @param value Nonnegative numerical discrepancy.
  #' @param tolerance Largest permitted discrepancy.
  #' @param units Label for the discrepancy's units.
  #' @return Appended check data frame invisibly; also updates checks.
  record <- function(name, value, tolerance, units = "absolute") {
    if (!is.finite(value) || value > tolerance)
      stop("Extremal search check failed: ", name, " (", value, ")")
    checks[[length(checks)+1L]] <<- data.frame(check = name, value = value,
      tolerance = tolerance, units = units)
  }
  P_cache <- new.env(parent = emptyenv())
  P_count <- 0L
  #' Cache the susceptible-state matrix propagator
  #' @param t Elapsed time, in years.
  #' @return Matrix exp(L t), with a bounded cache size.
  P <- function(t) {
    key <- sprintf("%.17g", t)
    if (!exists(key, P_cache, inherits = FALSE)) {
      if (P_count >= 4096L) {
        rm(list = ls(P_cache), envir = P_cache)
        P_count <<- 0L
      }
      assign(key, expm::expm(L*t), P_cache)
      P_count <<- P_count+1L
    }
    get(key, P_cache, inherits = FALSE)
  }
  #' Evaluate a perturbed susceptibility trajectory and its spectral radius
  #' @param t Time since the coverage change, in years.
  #' @param h Relative perturbation shape with entries in [-1, 1].
  #' @param epsilon Maximum relative initial susceptibility change.
  #' @param k Index of the contact matrix.
  #' @param gradient Logical; also calculate spectral derivatives when TRUE.
  #' @return List containing the spectral radius and susceptible shares; optionally
  #'   includes derivatives with respect to h, time, and shares, and Perron vectors.
  evaluate <- function(t, h, epsilon, k, gradient = FALSE) {
    propagator <- P(t)
    initial <- s0*(1+epsilon*h)
    s <- as.vector(steady+propagator %*% (initial-steady))
    K <- s*B[[k]]
    er <- eigen(K, only.values = !gradient)
    index <- which.max(Re(er$values))
    rho <- Re(er$values[index])
    value <- list(rho = rho, s = s)
    if (gradient) {
      v <- Re(er$vectors[, index])
      if (sum(v) < 0) v <- -v
      el <- eigen(t(K))
      u <- Re(el$vectors[, which.max(Re(el$values))])
      if (sum(u) < 0) u <- -u
      if (sum(u*v) <= 0 || min(u) < -1e-10 || min(v) < -1e-10)
        stop("Perron eigenvectors are unsuitable for gradient calculation.")
      gs <- u*as.vector(B[[k]] %*% v)/sum(u*v)
      value$dh <- epsilon*s0*as.vector(crossprod(propagator, gs))
      value$dt <- sum(gs*as.vector(L %*% s+b))
      value$gs <- gs
      value$left <- u
      value$right <- v
    }
    value
  }
  #' Locate an effective-reproduction-number threshold root
  #' @param h Relative initial susceptibility perturbation shape.
  #' @param epsilon Maximum relative initial susceptibility change.
  #' @param k Index of the contact matrix.
  #' @param bracket Numeric pair bracketing the threshold time, in years.
  #' @return Continuous time in years at which the spectral radius equals one.
  crossing <- function(h, epsilon, k, bracket) {
    #' Evaluate the threshold residual for root finding
    #' @param t Time since the coverage change, in years.
    #' @return Effective reproduction number minus one.
    uniroot(function(t) evaluate(t, h, epsilon, k)$rho-1,
      bracket, tol = opts$root_tol)$root
  }
  #' Check analytical spectral derivatives against central differences
  #' @param epsilon Maximum relative initial susceptibility change.
  #' @param k Index of the contact matrix.
  #' @param t Comparison time, in years.
  #' @return Final derivative-check data frame invisibly; also appends checks.
  check_gradient <- function(epsilon, k, t) {
    h <- rep(0, a)
    e <- evaluate(t, h, epsilon, k, TRUE)
    for (j in unique(c(1L, a, which.max(abs(e$dh))))) {
      plus <- minus <- h
      plus[j] <- 1e-5
      minus[j] <- -1e-5
      fd <- (evaluate(t, plus, epsilon, k)$rho-evaluate(t, minus, epsilon, k)$rho)/2e-5
      record(paste0("spectral_h_gradient_", k, "_", epsilon, "_", j), abs(fd-e$dh[j]), 1e-7)
    }
    fd <- (evaluate(t+1e-5, h, epsilon, k)$rho-evaluate(t-1e-5, h, epsilon, k)$rho)/2e-5
    record(paste0("spectral_time_gradient_", k, "_", epsilon), abs(fd-e$dt), 1e-7)
  }
  set.seed(opts$seed)
  start_rows <- list()
  time_rows <- list()
  profile_rows <- list()
  curve_rows <- list()
  candidate_states <- list()
  warm <- list()
  H_cache <- new.env(parent = emptyenv())
  #' Cache the integrated susceptible-state propagator
  #' @param h Interval length, in years.
  #' @return Matrix integral of exp(L t) from zero to h, with negative roundoff clipped.
  H <- function(h) {
    key <- sprintf("%.17g", h)
    if (!exists(key, H_cache, inherits = FALSE)) {
      value <- solve(L, expm::expm(L*h)-diag(a))
      if (min(value) < -100*.Machine$double.eps) stop("Negative propagator integral.")
      value[value < 0] <- 0
      assign(key, value, H_cache)
    }
    get(key, H_cache, inherits = FALSE)
  }
  for (k in c(5L, 4L)) for (epsilon in c(0.01, 0.05)) {
    row <- saved$times[saved$times$WAIFW == k & saved$times$epsilon == epsilon, ][1, ]
    bracket <- c(row$generic_continuous_lower_years-1e-6,
                 row$generic_continuous_upper_years+1e-6)
    center <- row$reference_continuous_years
    scale <- diff(bracket)/2
    check_gradient(epsilon, k, center)
    baseline <- evaluate(center, rep(0, a), epsilon, k, TRUE)
    starts <- list(reference = rep(0, a))
    names_saved <- if (epsilon == 0.01) c("younger_1", "older_1") else c("younger_5", "older_5")
    for (key in names_saved) starts[[key]] <- (saved$initial_S[, key]/s0-1)/epsilon
    linear <- as.vector(crossprod(P(center), baseline$gs))
    starts$linear_spectral_max <- extremal_vertex(linear, weights)
    starts$linear_spectral_min <- extremal_vertex(linear, weights, FALSE)
    for (side in c("lower", "upper")) {
      t <- row[[paste0("continuous_", side, "_root_years")]]
      e <- evaluate(t, rep(0, a), epsilon, k, TRUE)
      C <- sweep(t(P(t)) %*% sweep(B[[k]], 1, e$left, "*"), 2, e$left, "/")
      #' Evaluate a column's maximal zero-sum susceptibility perturbation
      #' @param c Linear coefficients for one spectral test-vector column.
      #' @return Maximum value of sum(c * s0 * h) over the feasible perturbation box.
      costs <- apply(C, 2, function(c) {
        vertex <- extremal_vertex(c, weights)
        sum(c*s0*vertex)
      })
      c <- C[, which.max(costs)]
      starts[[paste0("bound_support_", side)]] <- extremal_vertex(c, weights, side == "lower")
    }
    for (cut in c(5, 15, 40, 65))
      starts[[paste0("age_block_", cut)]] <- extremal_balance(ifelse(m$midages <= cut, 1, -1), weights)
    if (length(warm[[as.character(k)]]))
      for (direction in names(warm[[as.character(k)]]))
        starts[[paste0("warm_", direction)]] <- warm[[as.character(k)]][[direction]]
    for (i in seq_len(opts$random_starts))
      starts[[paste0("random_", i)]] <- extremal_balance(rnorm(a, sd = if (i %% 2) 0.7 else 3), weights)
    starts <- lapply(starts, extremal_balance, weights = weights)
    for (direction in c("earliest", "latest")) {
      sign <- if (direction == "earliest") 1 else -1
      message("Searching ", m$labels[k], " ", 100*epsilon, "% ", direction,
              " from ", length(starts), " starts.")
      candidates <- list()
      for (name in names(starts)) {
        h0 <- starts[[name]]
        t0 <- crossing(h0, epsilon, k, bracket)
        last_x <- NULL
        last_e <- NULL
        #' Cache spectral data at the optimizer's current state and time
        #' @param x Vector of age-profile coordinates followed by scaled time.
        #' @return Spectral evaluation including derivatives at the optimizer state.
        at <- function(x) {
          if (!identical(x, last_x)) {
            last_e <<- evaluate(center+scale*x[a+1], x[seq_len(a)], epsilon, k, TRUE)
            last_x <<- x
          }
          last_e
        }
        #' Evaluate the signed crossing-time optimization objective
        #' @param x Age-profile coordinates followed by scaled time.
        #' @return List containing signed scaled time and its gradient.
        objective <- function(x) list(objective = sign*x[a+1],
          gradient = c(rep(0, a), sign))
        #' Evaluate total-susceptibility and spectral-threshold constraints
        #' @param x Age-profile coordinates followed by scaled time.
        #' @return List of equality residuals and their Jacobian matrix.
        constraints <- function(x) {
          e <- at(x)
          list(constraints = c(sum(weights*x[seq_len(a)]), (e$rho-1)/epsilon),
               jacobian = rbind(c(weights, 0), c(e$dh, e$dt*scale)/epsilon))
        }
        optimization <- tryCatch(nloptr::nloptr(
          x0 = c(h0, (t0-center)/scale), eval_f = objective,
          lb = c(rep(-1, a), (bracket[1]-center)/scale),
          ub = c(rep(1, a), (bracket[2]-center)/scale),
          eval_g_eq = constraints,
          opts = list(algorithm = "NLOPT_LD_SLSQP", xtol_rel = 1e-10,
            ftol_abs = 1e-11, maxeval = opts$maxeval,
            tol_constraints_eq = c(1e-10, 1e-10))),
          #' Retain an optimizer error as a candidate status record
          #' @param e Error condition raised during optimization.
          #' @return The supplied error condition.
          error = function(e) e)
        status <- if (inherits(optimization, "error")) NA_integer_ else optimization$status
        message_text <- if (inherits(optimization, "error")) conditionMessage(optimization) else optimization$message
        raw_h <- if (inherits(optimization, "error")) h0 else optimization$solution[seq_len(a)]
        h <- extremal_balance(raw_h, weights)
        t <- crossing(h, epsilon, k, bracket)
        e <- evaluate(t, h, epsilon, k, TRUE)
        if (e$dt <= 0) stop("Candidate threshold root is not increasing.")
        gradient <- sign*(-e$dh/e$dt)
        vertex <- extremal_vertex(gradient/weights, weights, FALSE)
        fw_gap <- max(0, sum(gradient*(h-vertex)))
        candidates[[name]] <- list(h = h, time = t, status = status,
          start = name, fw_gap = fw_gap, message = message_text)
        start_rows[[length(start_rows)+1L]] <- data.frame(WAIFW = k, matrix = m$labels[k],
          epsilon = epsilon, direction = direction, start = name, start_time_years = t0,
          final_time_years = t, optimizer_status = status, optimizer_message = message_text,
          balance_adjustment = max(abs(raw_h-h)), constraint_mass_residual = abs(sum(weights*h)),
          max_abs_h = max(abs(h)), stationary_gap_days = 365*fw_gap)
      }
      #' Extract a candidate's crossing time
      #' @param v Candidate optimization record.
      #' @return Continuous crossing time, in years.
      values <- vapply(candidates, function(v) v$time, numeric(1))
      best <- candidates[[if (direction == "earliest") which.min(values) else which.max(values)]]
      h <- best$h
      for (iteration in seq_len(12L)) {
        t <- crossing(h, epsilon, k, bracket)
        e <- evaluate(t, h, epsilon, k, TRUE)
        gradient <- sign*(-e$dh/e$dt)
        vertex <- extremal_vertex(gradient/weights, weights, FALSE)
        gap <- max(0, sum(gradient*(h-vertex)))
        if (gap <= 1e-9) break
        #' Evaluate signed crossing time along a feasible profile segment
        #' @param alpha Fraction of the step from the current profile to its linear optimum.
        #' @return Signed continuous crossing time, in years.
        line <- optimize(function(alpha) sign*crossing(h+alpha*(vertex-h), epsilon, k, bracket),
                         c(0, 1), tol = 1e-8)
        if (line$objective >= sign*t-1e-11) break
        h <- extremal_balance(h+line$minimum*(vertex-h), weights)
      }
      t <- crossing(h, epsilon, k, bracket)
      e <- evaluate(t, h, epsilon, k, TRUE)
      gradient <- sign*(-e$dh/e$dt)
      gap <- max(0, sum(gradient*(h-extremal_vertex(gradient/weights, weights, FALSE))))
      case_id <- paste0(m$labels[k], "_", 100*epsilon, "_", direction)
      initial_S <- s0*(1+epsilon*h)
      initial_R <- n0-initial_S
      record(paste0(case_id, "_total_S"), abs(sum(initial_S)-sum(s0)), 1e-12)
      record(paste0(case_id, "_age_population"), max(abs(initial_S+initial_R-n0)), 1e-12)
      record(paste0(case_id, "_box"), max(0, max(abs(h))-1), 1e-12)
      record(paste0(case_id, "_positivity"), max(0, -min(initial_S, initial_R)), 1e-12)
      record(paste0(case_id, "_root"), abs(e$rho-1), 1e-9)
      record(paste0(case_id, "_original_NGM"),
        abs(helper$get_Rt(m$matrices[[k]], e$s, m$beta[k], m$gamma, m$mu, m$ages, 1)-1), 1e-9)
      d <- opts$first_event_resolution
      if (!(evaluate(t-d, h, epsilon, k)$rho < 1 && evaluate(t+d, h, epsilon, k)$rho > 1))
        stop("Selected profile does not have an upward crossing.")
      visits <- 0L
      #' Recursively certify absence of an earlier candidate threshold crossing
      #' @param left Interval start, in years.
      #' @param right Interval end, in years.
      #' @param sleft Candidate susceptible shares at the interval start.
      #' @return Invisible NULL after certification or successful recursive subdivision.
      certify <- function(left, right, sleft) {
        visits <<- visits+1L
        upper <- sleft+as.vector(H(right-left) %*% pmax(L %*% sleft+b, 0))
        if (max(Re(eigen(upper*B[[k]], only.values = TRUE)$values)) < 1-1e-12)
          return(invisible(NULL))
        if (right-left < 1e-9) stop("Cannot exclude an earlier candidate crossing.")
        mid <- (left+right)/2
        certify(left, mid, sleft)
        certify(mid, right, evaluate(mid, h, epsilon, k)$s)
      }
      monotone <- min(L %*% initial_S+b) >= 0
      if (!monotone) {
        breaks <- sort(unique(c(seq(0, t-d, by = 1/52), t-d)))
        for (i in seq_len(length(breaks)-1L))
          certify(breaks[i], breaks[i+1L], evaluate(breaks[i], h, epsilon, k)$s)
      }
      weekly_grid <- seq(0, 20, by = 1/52)
      #' Evaluate the candidate reproduction number on the weekly grid
      #' @param q Time since the coverage change, in years.
      #' @return Candidate effective reproduction number.
      weekly_rho <- vapply(weekly_grid, function(q) evaluate(q, h, epsilon, k)$rho, numeric(1))
      wi <- which(weekly_rho > 1)[1]
      weekly <- weekly_grid[wi]
      record(paste0(case_id, "_weekly_lag"), max(0, t-weekly, weekly-t-1/52), 1e-8, "years")
      if (any(weekly_rho[wi:length(weekly_rho)] <= 1)) stop("Candidate crossing does not persist on weekly grid.")
      record(paste0(case_id, "_continuous_bounds"),
        max(0, row$continuous_lower_years-t, t-row$continuous_upper_years), 1e-8, "years")
      record(paste0(case_id, "_weekly_bounds"),
        max(0, row$weekly_lower_years-weekly, weekly-row$weekly_upper_years), 1e-12, "years")
      optimality_gap <- if (direction == "earliest") t-row$continuous_lower_years else row$continuous_upper_years-t
      time_rows[[length(time_rows)+1L]] <- data.frame(WAIFW = k, matrix = m$labels[k], epsilon = epsilon,
        direction = direction, case_id = case_id, continuous_years = t, weekly_years = weekly,
        reference_continuous_years = center, reference_weekly_years = row$reference_weekly_years,
        continuous_lower_years = row$continuous_lower_years, continuous_upper_years = row$continuous_upper_years,
        weekly_lower_years = row$weekly_lower_years, weekly_upper_years = row$weekly_upper_years,
        continuous_shift_percent = 100*(t-center)/center,
        weekly_shift_percent = 100*(weekly-row$reference_weekly_years)/row$reference_weekly_years,
        continuous_shift_days = 365*(t-center), optimality_gap_days = 365*max(0, optimality_gap),
        optimality_gap_percent = 100*max(0, optimality_gap)/center,
        stationary_gap_days = 365*gap, winning_start = best$start,
        optimizer_status = best$status, search_starts = length(starts),
        active_box_bins = sum(abs(h) >= 1-1e-7), first_event_resolution = d,
        componentwise_monotonicity = monotone, prefix_intervals_checked = visits)
      profile_rows[[length(profile_rows)+1L]] <- data.frame(WAIFW = k, matrix = m$labels[k],
        epsilon = epsilon, direction = direction, case_id = case_id,
        age_lower = c(0, head(m$ages, -1)), age_upper = c(head(m$ages, -1), Inf),
        midage = m$midages, age_label = c(sprintf("%.3f-%.3f", c(0, head(m$ages, -2)), head(m$ages, -1)), "95+"),
        n0 = n0, S0 = initial_S, R0 = initial_R, reference_S0 = s0,
        susceptible_fraction_in_age_bin = initial_S/n0, immune_fraction_in_age_bin = initial_R/n0,
        relative_S_change_percent = 100*epsilon*h, h = h)
      curve_grid <- seq(0, ceiling((row$continuous_upper_years+0.1)*364)/364, by = 1/364)
      curve_rows[[length(curve_rows)+1L]] <- data.frame(case_id = case_id, WAIFW = k,
        matrix = m$labels[k], epsilon = epsilon, direction = direction, time_years = curve_grid,
        #' Evaluate the optimized profile's reproduction-number curve
        #' @param q Time since the coverage change, in years.
        #' @return Candidate effective reproduction number.
        R_eff = vapply(curve_grid, function(q) evaluate(q, h, epsilon, k)$rho, numeric(1)),
        #' Evaluate the unperturbed reproduction-number curve
        #' @param q Time since the coverage change, in years.
        #' @return Reference effective reproduction number.
        R_reference = vapply(curve_grid, function(q) evaluate(q, rep(0, a), epsilon, k)$rho, numeric(1)))
      candidate_states[[case_id]] <- list(h = h, S0 = initial_S, R0 = initial_R)
      warm[[as.character(k)]][[direction]] <- h
      message("Found ", case_id, ": ", format(t, digits = 10), " years; outer-bound gap ",
              format(365*max(0, optimality_gap), digits = 5), " days.")
    }
  }
  list(version = 1L, model = m, options = opts, times = do.call(rbind, time_rows),
       profiles = do.call(rbind, profile_rows), starts = do.call(rbind, start_rows),
       curves = do.call(rbind, curve_rows), states = candidate_states,
       checks = do.call(rbind, checks))
}

#' Run the extremal-immunity search and write its diagnostic outputs
#' @return Search result invisibly, or invisible NULL for the help option.
extremal_main <- function() {
  opts <- extremal_options(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    cat("Rscript R/CODEX/Honeymoon-extremal-immunity-search_CODEX.R [--force] [--plots-only]\n",
        "  [--random-starts=12] [--maxeval=800] [--seed=20261012]\n", sep = "")
    return(invisible(NULL))
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  script_dir <- dirname(normalizePath(script))
  root <- dirname(dirname(script_dir))
  cache_timing <- new.env(parent = baseenv())
  sys.source(file.path(root, "R", "CODEX", "cache-timing_CODEX.R"), envir = cache_timing)
  run_started <- cache_timing$cache_timing_start()
  driver <- file.path(root, "R/CODEX/Honeymoon-extremal-immunity-search_CODEX.R")
  plotter <- file.path(root, "R/CODEX/Honeymoon-extremal-immunity-search-plots_CODEX.R")
  input <- file.path(root, "diagnostics/Honeymoon-immunity-sensitivity-plot-data.rds")
  if (!file.exists(input)) stop("First build the existing honeymoon sensitivity calculation.")
  saved <- readRDS(input)
  if (!identical(saved$version, 2L) || !identical(saved$hashes, tools::md5sum(names(saved$hashes))))
    stop("Existing honeymoon cache provenance does not match its sources.")
  base <- file.path(root, "diagnostics/Honeymoon-extremal-immunity-search")
  outputs <- paste0(base, c(".pdf", "-times.csv", "-profiles.csv", "-starts.csv",
                           "-checks.csv", "-curves.csv", "-search-data.rds"))
  if (any(file.exists(outputs)) && !opts$force) stop("Search outputs already exist; use --force to replace only these files.")
  hashes <- tools::md5sum(c(driver, input, names(saved$hashes)))
  if (opts$plots_only) {
    result <- readRDS(outputs[7])
    if (!identical(result$version, 1L) || !identical(result$hashes, hashes)) stop("Search cache has changed; rerun optimization.")
  } else {
    for (package in c("expm", "nloptr"))
      if (!requireNamespace(package, quietly = TRUE)) stop("Required package is missing: ", package)
    helper <- new.env(parent = globalenv())
    sys.source(file.path(root, "R/0_helper-functions.R"), helper)
    result <- extremal_calculate(saved, opts, helper)
    result$hashes <- hashes
    result$package_versions <- c(expm = as.character(utils::packageVersion("expm")),
                                 nloptr = as.character(utils::packageVersion("nloptr")))
  }
  numerical_timing <- cache_timing$cache_timing_mark(run_started)
  plots <- new.env(parent = globalenv())
  sys.source(plotter, plots)
  staging <- tempfile("extremal-staging-", tmpdir = tempdir())
  dir.create(staging)
  staged <- file.path(staging, basename(outputs))
  plots$extremal_plot_pdf(result, staged[1])
  for (i in 2:6) write.csv(result[[c("times", "profiles", "starts", "checks", "curves")[i-1]]],
                         staged[i], row.names = FALSE, na = "NA")
  result <- cache_timing$cache_timing_record(result, run_started, numerical_timing,
    if (opts$plots_only) "redraw" else "full")
  saveRDS(result, staged[7])
  if (!all(file.copy(staged, outputs, overwrite = opts$force))) stop("Could not save all search outputs.")
  unlink(staging, recursive = TRUE)
  cache_timing$cache_timing_complete(result, run_started, outputs[7],
    if (opts$plots_only) "redraw" else "full")
  print(result$times[, c("matrix", "epsilon", "direction", "continuous_years",
                        "continuous_shift_percent", "optimality_gap_days", "stationary_gap_days")], row.names = FALSE)
  cat("\n", nrow(result$checks), " checks passed. PDF: ", outputs[1], "\n", sep = "")
  invisible(result)
}

if (sys.nframe() == 0L) extremal_main()
