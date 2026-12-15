#' Parse honeymoon-sensitivity command-line options
#'
#' @param args Character vector of command-line arguments.
#' @return List of output flags, time steps and horizon in years, and numerical
#'   tolerances for threshold detection and validation.
honeymoon_options <- function(args) {
  allowed <- c("--force", "--plots-only", "--help")
  if (any(!args %in% allowed)) stop("Unknown option: ", paste(setdiff(args, allowed), collapse = ", "))
  list(force = "--force" %in% args, plots_only = "--plots-only" %in% args,
       help = "--help" %in% args, horizon = 20, dt = 1/52,
       curve_dt = 1/364, root_tol = 1e-10, first_event_resolution = 1e-7,
       exclusion_guard = 1e-12)
}

#' Calculate the effective reproduction number from susceptibility
#'
#' @param s Numeric vector of susceptible population shares by age class.
#' @param B Nonnegative transmission-times-infectious-residence matrix.
#' @return Dominant real eigenvalue of diag(s) B; tiny negative shares are clipped.
honeymoon_radius <- function(s, B) {
  if (min(s) < -1e-12) stop("Negative susceptible state.")
  max(Re(eigen(pmax(s, 0)*B, only.values = TRUE)$values))
}

#' Calculate honeymoon crossings and componentwise perturbation bounds
#'
#' Susceptible shares evolve under births, mortality, and aging with infection
#' absent. Crossings locate the first upward passage of the effective
#' reproduction number through one, both continuously and on a 1/52-year grid.
#'
#' @param saved Figure S1 analysis cache containing the model and immunity variants.
#' @param opts Numerical settings returned by honeymoon_options().
#' @param helper Environment containing the model's get_Rt() function.
#' @return List containing the model, initial states, crossing-time table in years,
#'   reproduction-number curves, threshold events, and numerical check results.
honeymoon_calculate <- function(saved, opts, helper) {
  m <- saved$model
  a <- m$a
  initial <- cbind(reference = m$reference$S,
                   #' Extract an immunity variant's initial susceptible shares
                   #' @param v Immunity-variant record.
                   #' @return Numeric vector of age-specific susceptible shares.
                   sapply(saved$variants, function(v) v$initial$S))
  #' Extract an immunity variant's relative perturbation limit
  #' @param v Immunity-variant record.
  #' @return Relative perturbation limit as a fraction.
  eps <- c(reference = 0, sapply(saved$variants, function(v) v$eps))
  L <- diag(-m$mu-m$aging)
  L[cbind(2:a, 1:(a-1))] <- m$aging[1:(a-1)]
  b <- c(m$mu*(1-m$v), rep(0, a-1))
  steady <- -solve(L, b)
  V <- m$gamma*diag(a)-L
  #' Construct an age-specific next-generation factor
  #' @param k Index of the contact matrix.
  #' @return Transmission matrix multiplied by the infectious residence matrix.
  B <- lapply(seq_along(m$matrices), function(k)
    (m$beta[k]*m$matrices[[k]]) %*% solve(V))
  if (min(unlist(B)) < -1e-13) stop("Next-generation operator is not nonnegative.")
  #' Evaluate the infection-free susceptible trajectory
  #' @param t Time since the coverage change, in years.
  #' @param j Column index of the initial susceptible state.
  #' @return Numeric vector of susceptible population shares by age class.
  state <- function(t, j) as.vector(steady + expm::expm(L*t) %*% (initial[, j]-steady))
  #' Evaluate the effective reproduction number at a specified time
  #' @param t Time since the coverage change, in years.
  #' @param j Index of the initial susceptible state.
  #' @param k Index of the contact matrix.
  #' @return Effective reproduction number.
  R_at <- function(t, j, k) honeymoon_radius(state(t, j), B[[k]])
  g0 <- L %*% initial+b
  monotone <- apply(g0, 2, min) >= 0
  check_rows <- list()
  #' Validate a numerical discrepancy and append its check record
  #' @param name Check identifier.
  #' @param value Nonnegative discrepancy to validate.
  #' @param limit Largest permitted discrepancy.
  #' @param units Label for the discrepancy's units.
  #' @return Appended check data frame invisibly; also updates check_rows.
  record <- function(name, value, limit, units = "absolute") {
    if (!is.finite(value) || value > limit) stop("Check failed: ", name, " (", value, ")")
    check_rows[[length(check_rows)+1L]] <<- data.frame(check = name, value = value,
      tolerance = limit, units = units)
  }
  reference_n <- m$reference$S+m$reference$R+exp(m$reference$logI)*m$reference$p
  for (v in saved$variants) {
    n <- v$initial$S+v$initial$R+exp(v$initial$logI)*v$initial$p
    restored_R <- n-v$initial$S
    record(paste0(v$key, "_population_preserved"), max(abs(n-reference_n)), 1e-12)
    record(paste0(v$key, "_total_S_preserved"), abs(sum(v$initial$S)-sum(initial[, 1])), 1e-12)
    record(paste0(v$key, "_componentwise_initial_bound"),
      max(0, max(abs(v$initial$S/initial[, 1]-1))-v$eps), 1e-12)
    record(paste0(v$key, "_infection_free_state_nonnegative"),
      max(0, -min(c(v$initial$S, restored_R))), 1e-12)
  }
  grid <- seq(0, opts$horizon, by = opts$dt)
  step <- expm::expm(L*opts$dt)
  states <- array(0, dim = c(a, ncol(initial), length(grid)))
  radii <- array(0, dim = c(length(grid), ncol(initial), length(B)))
  s <- initial
  for (i in seq_along(grid)) {
    states[, , i] <- s
    for (k in seq_along(B))
      radii[i, , k] <- apply(s, 2, honeymoon_radius, B = B[[k]])
    s <- steady + step %*% (s-steady)
  }
  totals <- apply(states, c(2, 3), sum)
  scalar_S <- 1-m$v+(sum(initial[, 1])-(1-m$v))*exp(-m$mu*grid)
  record("scalar_S_solution", max(abs(sweep(totals, 2, scalar_S))), 1e-11)
  record("all_S_nonnegative", max(0, -min(states)), 1e-12)
  #' Compare repeated weekly propagation with a direct matrix exponential
  #' @param t Grid-aligned comparison time, in years.
  #' @return Largest absolute susceptible-share discrepancy across initial states.
  direct_error <- max(vapply(c(0, 1, 5, 10, 20), function(t) {
    i <- which.min(abs(grid-t))
    #' Evaluate the exact susceptible state for one initial condition
    #' @param j Column index of the initial state.
    #' @return Age-specific susceptible shares at the comparison time.
    max(abs(states[, , i]-sapply(seq_len(ncol(initial)), function(j) state(t, j))))
  }, numeric(1)))
  record("weekly_propagation_vs_direct_exponential", direct_error, 1e-11)
  for (j in 2:ncol(initial)) {
    ratio <- sweep(states[, j, ], 1, initial[, 1], "/")
    ref <- states[, 1, ]
    record(paste0(colnames(initial)[j], "_susceptibility_envelope"),
      max(0, abs(states[, j, ]-ref)-eps[j]*ref), 1e-11)
    for (k in seq_along(B)) record(paste0(colnames(initial)[j], "_R_envelope_", k),
      max(0, abs(radii[, j, k]-radii[, 1, k])-eps[j]*radii[, 1, k]), 1e-10)
  }
  for (k in seq_along(B)) for (j in seq_len(ncol(initial))) {
    original <- helper$get_Rt(m$matrices[[k]], initial[, j], m$beta[k],
                              m$gamma, m$mu, m$ages, 1)
    record(paste0("NGM_matches_get_Rt_", k, "_", j), abs(original-radii[1, j, k]), 1e-11)
  }
  H_cache <- new.env(parent = emptyenv())
  #' Cache the time integral of the susceptible-state propagator
  #' @param h Interval length, in years.
  #' @return Matrix integral of exp(L t) from zero to h, with negative roundoff clipped.
  H <- function(h) {
    key <- sprintf("%.17g", h)
    if (!exists(key, H_cache, inherits = FALSE)) {
      value <- solve(L, expm::expm(L*h)-diag(a))
      roundoff <- 100*.Machine$double.eps*max(1, max(abs(value)))
      if (min(value) < -roundoff) stop("Negative matrix-exponential integral outside roundoff.")
      value[value < 0] <- 0
      assign(key, value, H_cache)
    }
    get(key, H_cache, inherits = FALSE)
  }
  #' Certify that an earlier threshold exceedance is absent
  #' @param j Index of the initial susceptible state.
  #' @param k Index of the contact matrix.
  #' @param q Effective-reproduction-number threshold.
  #' @param cutoff End of the interval to certify, in years.
  #' @return Number of recursively checked time intervals.
  exclude_before <- function(j, k, q, cutoff) {
    visits <- 0L
    #' Bound the reproduction number throughout a time interval
    #' @param left Interval start, in years.
    #' @param right Interval end, in years.
    #' @param sleft Susceptible shares at the interval start.
    #' @return Invisible NULL when certified; otherwise recursively certifies halves.
    certify <- function(left, right, sleft) {
      visits <<- visits+1L
      width <- right-left
      upper <- sleft + as.vector(H(width) %*% pmax(L %*% sleft+b, 0))
      if (honeymoon_radius(upper, B[[k]]) < q-opts$exclusion_guard) return(invisible(NULL))
      if (width < 1e-9) stop("Unable to exclude an earlier excursion for ", j, "/", k, ".")
      mid <- (left+right)/2
      certify(left, mid, sleft)
      certify(mid, right, state(mid, j))
    }
    if (cutoff > 0) {
      starts <- grid[grid < cutoff]
      for (i in seq_along(starts)) certify(starts[i], min(starts[i]+opts$dt, cutoff),
                                          states[, j, i])
    }
    visits
  }
  #' Locate and validate a first upward threshold crossing
  #' @param j Index of the initial susceptible state.
  #' @param k Index of the contact matrix.
  #' @param q Effective-reproduction-number threshold.
  #' @return List of continuous and first strict weekly-exceedance times in years,
  #'   threshold, prefix-check count, and componentwise monotonicity certificate.
  event <- function(j, k, q) {
    index <- which(radii[, j, k] > q)[1]
    if (is.na(index)) stop("No sampled threshold exceedance within ", opts$horizon, " years.")
    if (index == 1L) return(list(continuous = 0, weekly = 0, q = q, prefix_checks = 0,
                                monotone = monotone[j]))
    neighbors <- radii[c(index-1L, index), j, k]-q
    if (min(abs(neighbors)) < 1e-10) stop("Weekly sample too close to equality for strict > convention.")
    interval <- grid[c(index-1L, index)]
    #' Evaluate the threshold residual for root finding
    #' @param t Time in years.
    #' @return Effective reproduction number minus q.
    root <- uniroot(function(t) R_at(t, j, k)-q, interval, tol = opts$root_tol)$root
    #' Evaluate the threshold residual at the tighter root tolerance
    #' @param t Time in years.
    #' @return Effective reproduction number minus q.
    refined <- uniroot(function(t) R_at(t, j, k)-q, interval, tol = opts$root_tol/100)$root
    record(paste0("root_refinement_", j, "_", k, "_", format(q, digits = 8)),
           abs(root-refined), opts$first_event_resolution/10, "years")
    record(paste0("root_residual_", j, "_", k, "_", format(q, digits = 8)),
           abs(R_at(root, j, k)-q), 1e-9)
    d <- opts$first_event_resolution
    if (!(R_at(max(0, root-d), j, k) < q && R_at(root+d, j, k) > q))
      stop("Threshold root does not have a verified upward sign change.")
    visits <- if (monotone[j]) 0L else exclude_before(j, k, q, max(0, root-d))
    if (any(radii[index:length(grid), j, k] <= q))
      stop("Threshold exceedance does not persist on the subsequent weekly grid.")
    record(paste0("weekly_lag_", j, "_", k, "_", format(q, digits = 8)),
           max(0, grid[index]-root-opts$dt, root-grid[index]), 1e-9, "years")
    list(continuous = root, weekly = grid[index], q = q, prefix_checks = visits,
         monotone = monotone[j])
  }
  message("Locating and checking continuous first crossings.")
  events <- list()
  rows <- list()
  for (k in seq_along(B)) {
    baseline <- event(1, k, 1)
    events[[paste0(k, "_reference")]] <- baseline
    for (epsilon in c(0.01, 0.05)) {
      lower <- event(1, k, 1/(1+epsilon))
      upper <- event(1, k, 1/(1-epsilon))
      events[[paste0(k, "_lower_", epsilon)]] <- lower
      events[[paste0(k, "_upper_", epsilon)]] <- upper
      for (j in which(eps == epsilon)) {
        actual <- event(j, k, 1)
        key <- colnames(initial)[j]
        v <- saved$variants[[key]]
        events[[paste0(k, "_", key)]] <- actual
        rows[[length(rows)+1L]] <- data.frame(WAIFW = k, matrix = m$labels[k],
          variant = key, label = v$label, epsilon = epsilon, direction = v$direction,
          continuous_years = actual$continuous, weekly_years = actual$weekly,
          reference_continuous_years = baseline$continuous,
          reference_weekly_years = baseline$weekly,
          continuous_lower_years = lower$continuous, continuous_upper_years = upper$continuous,
          weekly_lower_years = lower$weekly, weekly_upper_years = upper$weekly,
          continuous_shift_days = 365*(actual$continuous-baseline$continuous),
          weekly_shift_days = 365*(actual$weekly-baseline$weekly),
          weekly_lag_days = 365*(actual$weekly-actual$continuous),
          componentwise_monotonicity_certificate = actual$monotone,
          earlier_exclusion_intervals = actual$prefix_checks)
        record(paste0(key, "_continuous_time_bounds_", k),
          max(0, lower$continuous-actual$continuous, actual$continuous-upper$continuous), 1e-8, "years")
        record(paste0(key, "_weekly_time_bounds_", k),
          max(0, lower$weekly-actual$weekly, actual$weekly-upper$weekly), 1e-12, "years")
      }
    }
  }
  times <- do.call(rbind, rows)
  times <- times[order(match(times$WAIFW, m$order),
                       match(times$variant, names(saved$variants))), ]
  flat <- times[times$WAIFW == 1, ]
  record("Flat_continuous_invariance", max(abs(flat$continuous_shift_days))/365, 1e-9, "years")
  record("Flat_weekly_invariance", max(abs(flat$weekly_shift_days)), 1e-12, "days")
  beta_flat <- m$beta[1]*m$matrices[[1]][1, 1]
  record("Flat_matrix_constant", max(abs(m$matrices[[1]]-m$matrices[[1]][1, 1])), 1e-12)
  target_S <- (m$gamma+m$mu)/beta_flat
  exact_flat_time <- log((1-m$v-sum(initial[, 1]))/(1-m$v-target_S))/m$mu
  record("Flat_homogeneous_closed_form", max(abs(flat$continuous_years-exact_flat_time)), 1e-9, "years")
  curve_end <- ceiling((max(times$continuous_upper_years)+0.25)*52)/52
  curve_grid <- seq(0, curve_end, by = opts$curve_dt)
  curve_step <- expm::expm(L*opts$curve_dt)
  curve_R <- array(0, dim = c(length(curve_grid), ncol(initial), length(B)))
  s <- initial
  for (i in seq_along(curve_grid)) {
    for (k in seq_along(B)) curve_R[i, , k] <- apply(s, 2, honeymoon_radius, B = B[[k]])
    s <- steady+curve_step %*% (s-steady)
  }
  nested <- seq(1, length(curve_grid), by = 7)
  record("daily_vs_weekly_R", max(abs(curve_R[nested, , ]-
    radii[seq_along(nested), , ])), 1e-10)
  #' Assemble reproduction-number curves for one contact matrix
  #' @param k Index of the contact matrix.
  #' @return Data frame of curves for all initial susceptible states.
  curves <- do.call(rbind, lapply(seq_along(B), function(k)
    #' Assemble one initial state's reproduction-number curve
    #' @param j Column index of the initial susceptible state.
    #' @return Data frame with time in years and effective reproduction number.
    do.call(rbind, lapply(seq_len(ncol(initial)), function(j)
      data.frame(WAIFW = k, matrix = m$labels[k], variant = colnames(initial)[j],
                 time_years = curve_grid, R_eff = curve_R[, j, k])))))
  list(version = 1L, model = m, variants = saved$variants, options = opts,
       initial_S = initial, times = times, curves = curves,
       events = events, checks = do.call(rbind, check_rows))
}
