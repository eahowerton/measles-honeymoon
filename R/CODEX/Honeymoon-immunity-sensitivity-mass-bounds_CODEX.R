#' Evaluate the support of a weighted, zero-sum perturbation box
#'
#' Maximizes sum(c * delta) over abs(delta) <= weights and sum(delta) = 0
#' using the weighted-median representation of this support function.
#'
#' @param c Numeric vector of linear objective coefficients.
#' @param weights Nonnegative componentwise perturbation limits.
#' @return Maximum linear objective, equal to a weighted absolute deviation.
honeymoon_support <- function(c, weights) {
  order <- order(c)
  values <- c[order]
  w <- weights[order]
  median <- values[which(cumsum(w) >= sum(w)/2)[1]]
  sum(w*abs(values-median))
}

#' Tighten honeymoon-time bounds while preserving total susceptibility
#'
#' Propagates zero-sum initial susceptibility perturbations, bounds their
#' effect on the next-generation spectral radius, and locates the bounding
#' threshold crossings continuously and on the weekly sampling grid.
#'
#' @param result Honeymoon calculation with model, initial susceptible states,
#'   options, crossing times, and validation checks.
#' @return Updated result with total-preserving analytical bounds, day and percent
#'   timing deviations, spectral certificates, and additional validation checks.
honeymoon_tighten_bounds <- function(result) {
  m <- result$model
  opts <- result$options
  a <- m$a
  initial <- result$initial_S
  s0 <- initial[, 1]
  L <- diag(-m$mu-m$aging)
  L[cbind(2:a, 1:(a-1))] <- m$aging[1:(a-1)]
  b <- c(m$mu*(1-m$v), rep(0, a-1))
  steady <- -solve(L, b)
  #' Construct a next-generation factor for one contact matrix
  #' @param k Index of the contact matrix.
  #' @return Transmission matrix multiplied by infectious residence times.
  B <- lapply(seq_along(m$matrices), function(k)
    (m$beta[k]*m$matrices[[k]]) %*% solve(m$gamma*diag(a)-L))
  propagators <- new.env(parent = emptyenv())
  points <- new.env(parent = emptyenv())
  integrals <- new.env(parent = emptyenv())
  added_checks <- list()
  #' Validate and append a constrained-bound numerical check
  #' @param name Check identifier.
  #' @param value Nonnegative numerical discrepancy.
  #' @param limit Largest permitted discrepancy.
  #' @param units Label for the discrepancy's units.
  #' @return Appended check data frame invisibly; also updates added_checks.
  record <- function(name, value, limit, units = "absolute") {
    if (!is.finite(value) || value > limit) stop("Constrained-bound check failed: ", name)
    added_checks[[length(added_checks)+1L]] <<- data.frame(check = name, value = value,
      tolerance = limit, units = units)
  }
  record("zero_sum_support_constant", honeymoon_support(rep(4, a), s0), 1e-14)
  record("zero_sum_support_known_example",
    abs(honeymoon_support(c(1, 2, 3), c(0.2, 0.3, 0.5))-0.7), 1e-14)
  record("constrained_reference_monotonicity",
         max(0, -min(L %*% s0+b)), 0)
  #' Cache the susceptible-state matrix propagator
  #' @param t Elapsed time, in years.
  #' @return Matrix exp(L t), with negative numerical roundoff clipped.
  propagate <- function(t) {
    key <- sprintf("%.17g", t)
    if (!exists(key, propagators, inherits = FALSE)) {
      P <- expm::expm(L*t)
      if (min(P) < -1e-12) stop("Negative susceptible propagator.")
      P[P < 0] <- 0
      assign(key, P, propagators)
    }
    get(key, propagators, inherits = FALSE)
  }
  #' Cache the integrated susceptible-state propagator
  #' @param h Interval length, in years.
  #' @return Matrix integral of exp(L t) over zero to h.
  H <- function(h) {
    key <- sprintf("%.17g", h)
    if (!exists(key, integrals, inherits = FALSE)) {
      value <- solve(L, expm::expm(L*h)-diag(a))
      roundoff <- 100*.Machine$double.eps*max(1, max(abs(value)))
      if (min(value) < -roundoff) stop("Negative propagator integral outside roundoff.")
      value[value < 0] <- 0
      assign(key, value, integrals)
    }
    get(key, integrals, inherits = FALSE)
  }
  #' Evaluate the reference infection-free susceptibility trajectory
  #' @param t Time since the coverage change, in years.
  #' @return Numeric vector of age-specific susceptible population shares.
  reference <- function(t) as.vector(steady+propagate(t) %*% (s0-steady))
  fallback_count <- 0L
  #' Cache reference spectral data and zero-sum sensitivity supports
  #' @param t Time since the coverage change, in years.
  #' @param k Index of the contact matrix.
  #' @return List with propagator, reference susceptibility, spectral radius,
  #'   positive test vector, column ratios, perturbation supports, and fallback flag.
  point <- function(t, k) {
    key <- paste(k, sprintf("%.17g", t), sep = ":")
    if (!exists(key, points, inherits = FALSE)) {
      P <- propagate(t)
      s <- reference(t)
      K <- s*B[[k]]
      eigen_result <- eigen(t(K))
      index <- which.max(Re(eigen_result$values))
      rho <- Re(eigen_result$values[index])
      u <- Re(eigen_result$vectors[, index])
      if (sum(u) < 0) u <- -u
      fallback <- min(u) <= 1e-12*max(abs(u)) ||
        max(abs(Im(eigen_result$vectors[, index]))) > 1e-10
      if (fallback) {
        u <- rep(1, a)
        fallback_count <<- fallback_count+1L
      }
      r <- as.vector(crossprod(u, K))/u
      C <- sweep(t(P) %*% sweep(B[[k]], 1, u, "*"), 2, u, "/")
      support <- apply(C, 2, honeymoon_support, weights = s0)
      value <- list(P = P, s = s, rho = rho, u = u, r = r,
                    support = support, fallback = fallback)
      assign(key, value, points)
    }
    get(key, points, inherits = FALSE)
  }
  #' Bound the effective reproduction number over feasible immunity profiles
  #' @param t Time since the coverage change, in years.
  #' @param k Index of the contact matrix.
  #' @param epsilon Maximum relative change in each initial susceptible share.
  #' @return Named lower and upper spectral bounds; the Flat case has equal bounds.
  envelope <- function(t, k, epsilon) {
    p <- point(t, k)
    if (k == 1L) return(c(lower = p$rho, upper = p$rho))
    c(lower = max(0, (1-epsilon)*p$rho, min(p$r-epsilon*p$support)),
      upper = min((1+epsilon)*p$rho, max(p$r+epsilon*p$support)))
  }
  #' Bound reproduction numbers over a time interval and all feasible profiles
  #' @param left Interval start, in years.
  #' @param right Interval end, in years.
  #' @param k Index of the contact matrix.
  #' @param epsilon Maximum relative initial susceptibility change.
  #' @return Upper bound on the effective reproduction number throughout the interval.
  interval_upper <- function(left, right, k, epsilon) {
    p <- point(left, k)
    derivative_support <- apply(L %*% p$P, 1, honeymoon_support, weights = s0)
    max_derivative <- as.vector(L %*% p$s+b)+epsilon*derivative_support
    increment <- as.vector(H(right-left) %*% pmax(max_derivative, 0))
    weighted_increment <- as.vector(crossprod(p$u, increment*B[[k]]))/p$u
    constrained <- max(p$r+epsilon*p$support+weighted_increment)
    generic <- (1+epsilon)*honeymoon_radius(reference(right), B[[k]])
    min(constrained, generic)
  }
  #' Exclude earlier threshold exceedances for every feasible immunity profile
  #' @param start Start of the interval to certify, in years.
  #' @param end End of the interval to certify, in years.
  #' @param k Index of the contact matrix.
  #' @param epsilon Maximum relative initial susceptibility change.
  #' @return Number of recursively checked time intervals.
  exclude_earlier <- function(start, end, k, epsilon) {
    visits <- 0L
    #' Recursively certify a subcritical time interval
    #' @param left Interval start, in years.
    #' @param right Interval end, in years.
    #' @return Invisible NULL after certification or successful recursive subdivision.
    certify <- function(left, right) {
      visits <<- visits+1L
      if (interval_upper(left, right, k, epsilon) < 1-opts$exclusion_guard)
        return(invisible(NULL))
      if (right-left < 1e-9) stop("Cannot exclude an earlier constrained crossing.")
      middle <- (left+right)/2
      certify(left, middle)
      certify(middle, right)
    }
    if (end > start) {
      breaks <- sort(unique(c(start, seq(0, opts$horizon, by = opts$dt), end)))
      breaks <- breaks[breaks >= start & breaks <= end]
      for (i in seq_len(length(breaks)-1L)) certify(breaks[i], breaks[i+1L])
    }
    visits
  }
  fields <- c("continuous_lower_years", "continuous_upper_years",
              "weekly_lower_years", "weekly_upper_years")
  times <- result$times
  times$continuous_lower_root_years <- NA_real_
  times$continuous_upper_root_years <- NA_real_
  times$continuous_bound_padding_years <- NA_real_
  for (field in fields) times[[paste0("generic_", field)]] <- times[[field]]
  bounds <- list()
  for (k in seq_along(B)) for (epsilon in c(0.01, 0.05)) {
    indices <- which(times$WAIFW == k & times$epsilon == epsilon)
    row <- times[indices[1], ]
    before <- as.numeric(row[, fields])
    if (k == 1L) {
      after <- c(rep(row$reference_continuous_years, 2), rep(row$reference_weekly_years, 2))
      lower <- upper <- row$reference_continuous_years
      padding <- 0
      visits <- 0L
    } else {
      message("Tightening ", m$labels[k], " ", 100*epsilon, "% bounds.")
      #' Evaluate the upper spectral envelope's threshold residual
      #' @param t Time since the coverage change, in years.
      #' @return Upper spectral bound minus one.
      low_function <- function(t) envelope(t, k, epsilon)["upper"]-1
      #' Evaluate the lower spectral envelope's threshold residual
      #' @param t Time since the coverage change, in years.
      #' @return Lower spectral bound minus one.
      high_function <- function(t) envelope(t, k, epsilon)["lower"]-1
      lower <- uniroot(low_function,
        c(before[1], row$reference_continuous_years), tol = opts$root_tol)$root
      upper <- uniroot(high_function,
        c(row$reference_continuous_years, before[2]), tol = opts$root_tol)$root
      d <- opts$first_event_resolution
      if (!(low_function(lower-d) < 0 && low_function(lower+d) > 0 &&
            high_function(upper-d) < 0 && high_function(upper+d) > 0))
        stop("Constrained spectral envelope does not cross upward.")
      visits <- exclude_earlier(before[1], lower-d, k, epsilon)
      grid <- seq(0, opts$horizon, by = opts$dt)
      grid <- grid[grid >= before[3]-1e-12 & grid <= before[4]+1e-12]
      ranges <- t(vapply(grid, envelope, numeric(2), k = k, epsilon = epsilon))
      lower_index <- which(ranges[, "upper"] > 1)[1]
      upper_index <- which(ranges[, "lower"] > 1)[1]
      if (is.na(lower_index) || is.na(upper_index)) stop("Constrained weekly bound missing.")
      if (min(abs(ranges[c(lower_index, upper_index), , drop = FALSE]-1)) < 1e-10)
        stop("Constrained weekly envelope too close to equality.")
      padding <- d
      after <- c(max(before[1], lower-d), min(before[2], upper+d),
                 grid[lower_index], grid[upper_index])
      record(paste0("constrained_lower_root_", k, "_", epsilon), abs(low_function(lower)), 1e-9)
      record(paste0("constrained_upper_root_", k, "_", epsilon), abs(high_function(upper)), 1e-9)
    }
    record(paste0("constrained_bracket_nested_", k, "_", epsilon),
      max(0, before[c(1, 3)]-after[c(1, 3)], after[c(2, 4)]-before[c(2, 4)]), 1e-8, "years")
    for (i in seq_along(fields)) times[indices, fields[i]] <- after[i]
    times$continuous_lower_root_years[indices] <- lower
    times$continuous_upper_root_years[indices] <- upper
    times$continuous_bound_padding_years[indices] <- padding
    probes <- unique(c(0, before[1:2], after[1:2], row$reference_continuous_years,
                       times$continuous_years[indices]))
    for (t in probes) {
      e <- envelope(t, k, epsilon)
      p <- point(t, k)
      for (index in indices) {
        s <- as.vector(steady+p$P %*% (initial[, times$variant[index]]-steady))
        rho <- honeymoon_radius(s, B[[k]])
        record(paste0("constrained_spectral_envelope_", k, "_", index, "_", format(t, digits = 10)),
          max(0, e["lower"]-rho, rho-e["upper"]), 1e-10)
      }
    }
    bounds[[length(bounds)+1L]] <- data.frame(WAIFW = k, matrix = m$labels[k], epsilon = epsilon,
      continuous_lower_years = after[1], continuous_upper_years = after[2],
      continuous_lower_root_years = lower, continuous_upper_root_years = upper,
      continuous_bound_padding_years = padding,
      weekly_lower_years = after[3], weekly_upper_years = after[4],
      earlier_exclusion_intervals = visits)
  }
  for (i in seq_len(nrow(times))) {
    r <- times[i, ]
    record(paste0("total_preserving_continuous_time_", i),
      max(0, r$continuous_lower_years-r$continuous_years,
          r$continuous_years-r$continuous_upper_years), 1e-8, "years")
    record(paste0("total_preserving_weekly_time_", i),
      max(0, r$weekly_lower_years-r$weekly_years, r$weekly_years-r$weekly_upper_years), 1e-12, "years")
  }
  for (method in c("continuous", "weekly")) {
    reference_time <- times[[paste0("reference_", method, "_years")]]
    if (any(reference_time <= 0)) stop("Percent timing deviations require positive reference times.")
    times[[paste0(method, "_shift_percent")]] <-
      100*(times[[paste0(method, "_years")]]-reference_time)/reference_time
    for (side in c("lower", "upper")) {
      shift <- times[[paste0(method, "_", side, "_years")]]-reference_time
      times[[paste0(method, "_", side, "_shift_days")]] <- 365*shift
      times[[paste0(method, "_", side, "_shift_percent")]] <- 100*shift/reference_time
    }
  }
  result$version <- 2L
  result$times <- times
  result$constrained_bounds <- do.call(rbind, bounds)
  result$positive_vector_fallback_count <- fallback_count
  result$checks <- rbind(result$checks, do.call(rbind, added_checks))
  result
}
