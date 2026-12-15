#' Construct age-structured SIR inputs and endemic reference states
#'
#' @param repo Path to the repository root containing the R and data directories.
#' @return Model list containing age bins, demographic and transmission parameters,
#'   contact matrices, initial conditions, equilibria, and plotting settings.
#' @details Time is measured in years and compartment sizes are proportions of the
#'   total population. The initial infectious individual occupies the age-5 bin.
diag_model <- function(repo) {
  model <- diag_model_inputs(repo)
  model$equilibria <- lapply(seq_along(model$matrices), diag_equilibrium, m = model)
  model
}

#' Solve for an endemic age-structured equilibrium
#'
#' @param id Index of the contact matrix in the model list.
#' @param m Model list returned by diag_model().
#' @return List of susceptible, infected, recovered, and population proportions by
#'   age, the aggregate transmission coefficient, and the fixed-point residual.
#' @details A nonlinear solve in log infected proportions enforces the recursive
#'   age-bin balance equations while maintaining positive infected proportions.
diag_equilibrium <- function(id, m) {
  population <- numeric(m$a)
  for (k in seq_len(m$a)) population[k] <- if (k == 1)
    m$mu/(m$mu + m$aging[k]) else
      m$aging[k - 1]*population[k - 1]/(m$mu + m$aging[k])
  w <- m$beta[id]*m$matrices[[id]]
  #' Evaluate age-bin balance equations for a candidate infectious distribution
  #'
  #' @param logI Log infected population proportions in each age bin.
  #' @return List of susceptible, infected, and recovered proportions by age.
  state <- function(logI) {
    force <- as.vector(w %*% exp(logI))
    S <- I <- numeric(m$a)
    for (k in seq_len(m$a)) {
      S_in <- if (k == 1) m$mu*(1 - m$v) else m$aging[k - 1]*S[k - 1]
      I_in <- if (k == 1) 0 else m$aging[k - 1]*I[k - 1]
      S[k] <- S_in/(m$mu + m$aging[k] + force[k])
      I[k] <- (force[k]*S[k] + I_in)/(m$gamma + m$mu + m$aging[k])
    }
    list(S = S, I = I, R = population - S - I)
  }
  #' Calculate the logarithmic fixed-point residual
  #'
  #' @param logI Candidate log infected proportions by age.
  #' @return Difference between the log balance-equation solution and logI.
  f <- function(logI) log(state(logI)$I) - logI
  fit <- nleqslv::nleqslv(log(population*0.0003), f, method = "Newton",
                        global = "dbldog", control = list(ftol = 1e-11,
                          xtol = 1e-11, maxit = 200))
  eq <- state(fit$x)
  if (max(abs(fit$fvec)) > 1e-8 || any(!is.finite(unlist(eq))) ||
      min(eq$R) < -1e-9 || sum(eq$I) <= 0)
    stop("Endemic equilibrium calculation failed: ", m$labels[id])
  eq$bh <- sum((w %*% eq$I)*eq$S)/(sum(eq$I)*sum(eq$S))
  eq$population <- population
  eq$residual <- max(abs(fit$fvec))
  eq
}

#' Calculate net movement between consecutive age bins
#'
#' @param x Vector of compartment amounts or age weights.
#' @param rates Aging-out rates aligned with x.
#' @return Vector of incoming minus outgoing aging flows for each age bin.
diag_aging <- function(x, rates) {
  out <- x*rates
  c(0, head(out, -1)) - out
}

#' Evaluate the structured model and instantaneous aggregate reconstruction
#'
#' @param t Time in years.
#' @param y Combined structured and aggregate state vector.
#' @param parms List containing model inputs as model and contact-matrix index as id.
#' @return deSolve-compatible list containing state derivatives and the current
#'   aggregate transmission coefficient bh.
#' @details y contains age-specific susceptible proportions,
#'   recovered proportions, infectious age weights summing to one, log total infected,
#'   aggregate S, log aggregate I, aggregate R, integrated bh, and cumulative
#'   incidence for the structured and reconstructed systems, in that order.
diag_rhs <- function(t, y, parms) {
  m <- parms$model
  a <- m$a
  S <- y[seq_len(a)]
  R <- y[a + seq_len(a)]
  p <- y[2*a + seq_len(a)]
  J <- exp(y[3*a + 1])
  n <- sum(S) + sum(R) + J
  contact <- as.vector(m$matrices[[parms$id]] %*% p)
  incidence_per_I <- m$beta[parms$id]*S*contact/n
  total_per_I <- sum(incidence_per_I)
  bh <- m$beta[parms$id]*sum(S*contact)/sum(S)
  dS <- -J*incidence_per_I - m$mu*S + diag_aging(S, m$aging)
  dR <- m$gamma*J*p - m$mu*R + diag_aging(R, m$aging)
  dS[1] <- dS[1] + m$mu*n*(1 - m$v)
  dR[1] <- dR[1] + m$mu*n*m$v
  dp <- diag_aging(p, m$aging) + incidence_per_I - p*total_per_I
  dl <- total_per_I - m$gamma - m$mu
  zs <- y[3*a + 2]
  zi <- exp(y[3*a + 3])
  zr <- y[3*a + 4]
  zn <- zs + zi + zr
  dzs <- m$mu*zn*(1 - m$v) - bh*zs*zi/zn - m$mu*zs
  dzl <- bh*zs/zn - m$gamma - m$mu
  dzr <- m$mu*zn*m$v + m$gamma*zi - m$mu*zr
  list(c(dS, dR, dp, dl, dzs, dzl, dzr, bh,
         J*total_per_I, bh*zs*zi/zn), bh = bh)
}

#' Assemble the combined structured and aggregate initial state
#'
#' @param initial List with age-specific S and R, infectious age weights p, and logI.
#' @param m Model list containing the reference aggregate initial totals.
#' @return State vector in the layout accepted by diag_rhs(), with cumulative
#'   coefficient and incidence states initialized to zero.
diag_state <- function(initial, m) {
  ref <- m$reference
  c(initial$S, initial$R, initial$p, initial$logI,
    sum(ref$S), ref$logI, sum(ref$R), 0, 0, 0)
}

#' Check transformed derivatives against the age-structured SIR implementation
#'
#' @param m Model list containing parameters and sourced model helper functions.
#' @param initial Initial structured state used for the derivative comparison.
#' @return NULL invisibly; raises an error if a derivative or coefficient check fails.
#' @details Infectious age-weight and log-total derivatives are converted back to
#'   infected counts before comparing all age-specific compartment derivatives.
diag_verify_rhs <- function(m, initial = m$reference) {
  ref <- initial
  for (id in seq_along(m$matrices)) {
    y <- diag_state(ref, m)
    own <- diag_rhs(0, y, list(model = m, id = id))[[1]]
    a <- m$a
    J <- exp(ref$logI)
    age_states <- c(t(cbind(S = ref$S, I = J*ref$p, R = ref$R)))*m$pop
    original <- m$helper$sir_age_structured(
      0, c(age_states, new_inf = 0, BH = 0),
      c(beta0 = m$beta[id], beta1 = 0, p = 0, gamma = m$gamma, delta = 0),
      compartments = c("S", "I", "R"), age_classes = m$ages,
      mort = rep(m$mu, a), Fmat = m$helper$buildFMatrix(m$ages, rep(m$mu, a), 3),
      vax_rates = m$v, waifw = m$matrices[[id]])[[1]]
    derived_I <- J*(own[2*a + seq_len(a)] + ref$p*own[3*a + 1])
    ours <- c(t(cbind(own[seq_len(a)], derived_I, own[a + seq_len(a)])))*m$pop
    if (max(abs(ours - head(original, 3*a)))/max(1, abs(original)) > 1e-11)
      stop("Structured derivative disagrees with the reference model for ", m$labels[id])
    if (abs(own[3*a + 5] - tail(original, 1)) > 1e-8)
      stop("Coefficient definition disagrees with the reference model.")
  }
}

#' Integrate an age-structured trajectory and its aggregate reconstruction
#'
#' @param initial Structured initial-condition list.
#' @param id Index of the contact matrix in m.
#' @param m Model list containing parameters and endemic states.
#' @param times Increasing vector of output times in years.
#' @param opts Solver settings containing atol and rtol.
#' @param state Optional complete state vector for continuing an existing solution.
#' @param hmax Maximum internal solver step in years.
#' @param retain_age Logical; retain matrices of age-specific S, I, and R values.
#' @return Trajectory list with aggregate states, transmission coefficient,
#'   cumulative incidence, equilibrium distances, final state, and conservation
#'   diagnostics; age-resolved matrices are included when retain_age is TRUE.
#' @details LSODA integrates log total infected to resolve small prevalence.
#'   Positivity, population conservation, and cumulative-incidence checks are
#'   applied to the sampled solution.
diag_solve <- function(initial, id, m, times, opts, state = NULL, hmax = opts$dt,
                       retain_age = FALSE) {
  a <- m$a
  y <- if (is.null(state)) diag_state(initial, m) else state
  names(y) <- c(paste0("S", seq_len(a)), paste0("R", seq_len(a)),
                paste0("p", seq_len(a)), "logI", "zS", "zlogI", "zR", "BH", "C", "zC")
  tol <- rep(opts$atol, length(y))
  tol[c(3*a + 1, 3*a + 3)] <- opts$rtol
  sol <- as.matrix(deSolve::ode(y, times, diag_rhs, list(model = m, id = id),
                               rtol = opts$rtol, atol = tol, hmax = hmax,
                               maxsteps = 100000, method = "lsoda"))
  if (nrow(sol) != length(times) || any(!is.finite(sol))) stop("Incomplete or nonfinite solution.")
  S <- sol[, 1 + seq_len(a), drop = FALSE]
  R <- sol[, 1 + a + seq_len(a), drop = FALSE]
  p <- sol[, 1 + 2*a + seq_len(a), drop = FALSE]
  logI <- sol[, "logI"]
  true_total <- rowSums(S) + rowSums(R) + exp(logI)
  reconstruction_total <- sol[, "zS"] + sol[, "zR"] + exp(sol[, "zlogI"])
  drift <- max(abs(c(true_total - 1, reconstruction_total - 1, rowSums(p) - 1)))
  if (min(c(S, R, p, sol[, "zS"], sol[, "zR"])) < -1e-8 || drift > 1e-7)
    stop("Positivity or population conservation check failed: ", m$labels[id])
  eq <- m$equilibria[[id]]
  state_distance <- 100*(rowSums(abs(sweep(S, 2, eq$S))) +
    rowSums(abs(sweep(R, 2, eq$R))) +
    rowSums(abs(sweep(p*exp(logI), 2, eq$I))))
  if (any(diff(sol[, "C"]) < -1e-10) || any(diff(sol[, "zC"]) < -1e-10))
    stop("Cumulative incidence decreased: ", m$labels[id])
  result <- list(time = times, S = rowSums(S), R = rowSums(R), logI = logI,
       reconstruction_logI = sol[, "zlogI"], bh = sol[, "bh"],
       cumulative_incidence = sol[, "C"], reconstruction_incidence = sol[, "zC"],
       state_distance_percent = state_distance,
       integral_bh = sol[, "BH"], drift = drift,
       end_state = unname(sol[nrow(sol), 1 + seq_along(y)]),
       initial = initial, id = id)
  if (retain_age) {
    result$age_S <- S
    result$age_I <- p*exp(logI)
    result$age_R <- R
  }
  result
}

#' Continue and concatenate a trajectory on the long-time output grid
#'
#' @param short Trajectory list returned by diag_solve().
#' @param m Model list containing parameters and equilibria.
#' @param opts Settings containing long_years, long_dt, long_hmax, and tolerances.
#' @return Combined short- and long-time trajectory with the shared endpoint
#'   included once and age-resolved histories retained when available.
diag_extend <- function(short, m, opts) {
  start <- tail(short$time, 1)
  times <- seq(start, opts$long_years, by = opts$long_dt)
  if (tail(times, 1) < opts$long_years - 1e-12) times <- c(times, opts$long_years)
  long <- diag_solve(short$initial, short$id, m, times, opts,
                     state = short$end_state, hmax = opts$long_hmax,
                     retain_age = !is.null(short$age_S))
  fields <- c("time", "S", "R", "logI", "reconstruction_logI", "bh",
              "cumulative_incidence", "reconstruction_incidence",
              "state_distance_percent", "integral_bh")
  for (field in fields) long[[field]] <- c(short[[field]], long[[field]][-1])
  if (!is.null(short$age_S)) for (field in c("age_S", "age_I", "age_R"))
    long[[field]] <- rbind(short[[field]], long[[field]][-1, , drop = FALSE])
  long$drift <- max(short$drift, long$drift)
  long
}

#' Reconstruct aggregate dynamics from interval-averaged transmission coefficients
#'
#' @param ref Reference trajectory containing time and integrated bh.
#' @param m Model list containing demographic, recovery, and immunization parameters.
#' @param opts Solver tolerances and maximum step dt.
#' @return List of interval endpoint times, averaged coefficients, reconstructed
#'   log infected proportions and cumulative incidence, and contact-matrix index.
#' @details Coefficients are differences of integrated bh divided by interval
#'   lengths, assigned to right endpoints and linearly interpolated. Integration
#'   starts from the reference state at the first positive output time. A leading
#'   NA log prevalence and zero cumulative incidence align results to ref$time.
diag_interval_reconstruction <- function(ref, m, opts) {
  times <- ref$time[-1]
  averaged <- diff(ref$integral_bh)/diff(ref$time)
  bt <- approxfun(times, averaged, rule = 2)
  #' Evaluate aggregate SIR dynamics with the interpolated interval coefficient
  #'
  #' @param t Time in years.
  #' @param y Vector containing S, log I, R, and cumulative incidence.
  #' @param parms Parameter argument accepted by the deSolve callback interface.
  #' @return List containing derivatives of S, log I, R, and cumulative incidence.
  rhs <- function(t, y, parms) {
    i <- exp(y[2])
    n <- y[1] + i + y[3]
    b <- bt(t)
    list(c(m$mu*n*(1 - m$v) - b*y[1]*i/n - m$mu*y[1],
           b*y[1]/n - m$gamma - m$mu,
           m$mu*n*m$v + m$gamma*i - m$mu*y[3], b*y[1]*i/n))
  }
  initial <- c(ref$S[2], ref$logI[2], ref$R[2], ref$cumulative_incidence[2])
  sol <- as.matrix(deSolve::ode(initial, times, rhs, NULL,
                               rtol = opts$rtol, atol = opts$atol,
                               hmax = opts$dt, maxsteps = 100000))
  list(time = times, bh = averaged,
       reconstruction_logI = c(NA_real_, sol[, 3]),
       reconstruction_incidence = c(0, sol[, 5]), id = ref$id)
}

#' Tilt normalized age weights while bounding relative changes
#'
#' @param weights Nonnegative age weights with positive total.
#' @param eps Maximum magnitude of the relative change in positive age weights.
#' @param profile Age-specific scores defining the direction of reweighting.
#' @return Normalized tilted weights with the original support.
#' @details Scores are centered at their weighted mean and scaled by their largest
#'   absolute value on occupied age bins before multiplying the weights.
diag_tilt <- function(weights, eps, profile) {
  weights <- weights/sum(weights)
  centered <- profile - sum(weights*profile)
  bound <- max(abs(centered[weights > 0]))
  if (bound < 1e-14) return(weights)
  updated <- weights*(1 + eps*centered/bound)
  updated/sum(updated)
}
