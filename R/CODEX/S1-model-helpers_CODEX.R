#' Construct age-structured SIR model inputs
#'
#' @param repo Path to the repository root containing the R and data directories.
#' @return Model list containing age bins, demographic and transmission parameters,
#'   contact matrices, initial conditions, and plotting settings.
#' @details Time is measured in years and compartment sizes are proportions of the
#'   total population. The initial infectious individual occupies the age-5 bin.
diag_model_inputs <- function(repo) {
  helper <- new.env(parent = globalenv())
  source(file.path(repo, "R", "0_helper-functions.R"), local = helper)
  source(file.path(repo, "R", "0_SIR-age-functions.R"), local = helper)
  formals(helper$get.polymod.WAIFW)$file_path <- file.path(repo, "data", "polymodRaw.csv")
  ages <- c(seq(4, 180, 4), seq(240, 1200, 60))/12
  a <- length(ages)
  mu <- 1/80
  gamma <- 365/14
  pop <- 500000
  stable <- helper$findStableStruct(ages, rep(mu, a), rep(mu, a), 1/52)$stable.age
  matrices <- helper$get_waifws(ages, background = 0.001, rescale = TRUE)
  #' Calibrate one contact matrix to the target reproduction number
  #' @param w Age-specific contact matrix.
  #' @return Transmission multiplier giving the closest reproduction number to 17.
  scalars <- vapply(matrices, function(w) {
    optimize(helper$find_scalar, interval = c(0, 100), tol = 1e-8,
             R0 = 17, waifw = w, S = stable, beta0 = (gamma + mu)*17,
             gamma = gamma, mu = mu, N = 1, age_classes = ages)$minimum
  }, numeric(1))
  reference <- list(S = 0.05*stable, R = 0.95*stable,
                    p = rep(0, a), logI = log(1/pop))
  seed <- which(abs(ages - 5) < 1e-10)
  reference$p[seed] <- 1
  reference$R[seed] <- reference$R[seed] - 1/pop
  aging <- 1/diff(c(0, ages))
  aging[a] <- 0
  model <- list(ages = ages, midages = (ages + c(0, head(ages, -1)))/2,
       a = a, mu = mu, gamma = gamma, pop = pop, v = 0.2,
       matrices = matrices, beta = (gamma + mu)*17*scalars,
       stable = stable, reference = reference, aging = aging, helper = helper,
       order = c(1, 5, 4, 2, 3),
       labels = c("Flat", "Peak age 5", "Peak age 10", "Diagonal", "POLYMOD"),
       colors = c("#000000", "#4DAF4A", "#984EA3", "#377EB8", "#E41A1C"))
  model
}
