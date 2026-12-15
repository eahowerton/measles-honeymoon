#' Convert saved initial states into an age-specific immunity comparison table
#' @param s1_results Saved Figure S1 aggregate-reconstruction results.
#' @param extremal Saved extremal-immunity search results.
#' @param cohort Saved cohort-shaped immunity results.
#' @return Data frame containing the reference and twelve perturbed profiles.
immunity_comparison_profiles <- function(s1_results, extremal, cohort) {
  reference <- s1_results$model$reference
  population <- reference$S + reference$R + exp(reference$logI)*reference$p
  lower <- c(0, head(s1_results$model$ages, -1L))
  upper <- s1_results$model$ages
  upper[length(upper)] <- Inf
  midpoint <- s1_results$model$midages
  baseline <- reference$S
  if (any(abs(100*(population-baseline)/population-95) > 1e-10))
    stop("The reference initial state is not 95% immune in every age bin.")
  #' Add a validated susceptibility allocation to the comparison table
  #' @param key Unique profile identifier.
  #' @param panel Figure panel identifier.
  #' @param style Profile construction.
  #' @param label Human-readable curve label.
  #' @param susceptible Susceptible population shares by age.
  #' @param n Age-bin population shares.
  #' @param color Curve color, or black for the reference.
  #' @return Data frame with one row per age bin.
  add_profile <- function(key, panel, style, label, susceptible,
                          n = population, color = "#111111") {
    if (length(susceptible) != length(population) ||
        length(n) != length(population) ||
        any(!is.finite(c(susceptible, n))) ||
        any(n <= 0) || any(susceptible < 0) || any(susceptible > n))
      stop("Invalid compartment values in profile: ", key)
    if (max(abs(n-population)) > 1e-12)
      stop("An age-bin population changed in profile: ", key)
    if (abs(sum(susceptible)-sum(baseline)) > 1e-12)
      stop("Total susceptibility changed in profile: ", key)
    relative <- susceptible/baseline-1
    if (max(abs(relative)) > 0.05+1e-10)
      stop("The 5% susceptibility limit was exceeded in profile: ", key)
    data.frame(profile = key, panel = panel, style = style, label = label,
      age_lower = lower, age_upper = upper, midpoint_age = midpoint,
      population = n, S = susceptible, I = 0, R = n-susceptible,
      susceptible_fraction_in_age_bin = susceptible/n,
      immune_percent_in_age_bin = 100*(n-susceptible)/n,
      immunity_change_percentage_points = 100*(baseline-susceptible)/n,
      relative_S_change = relative, color = color, stringsAsFactors = FALSE)
  }
  blue <- "#0072B2"
  orange <- "#D55E00"
  profiles <- list(add_profile("reference", "all", "Emily reference",
    "Emily's original: 95% immune at every age", baseline))
  tilt_keys <- c("older_5", "younger_5")
  tilt_labels <- c("More immunity at younger ages", "Less immunity at younger ages")
  for (i in seq_along(tilt_keys)) {
    state <- s1_results$variants[[tilt_keys[i]]]$initial
    n <- state$S+state$R+exp(state$logI)*state$p
    profiles[[length(profiles)+1L]] <- add_profile(tilt_keys[i], "A",
      "Whole-age tilt", tilt_labels[i], state$S, n, c(blue, orange)[i])
  }
  directions <- c("latest", "earliest")
  extremal_labels <- c("Latest honeymoon: more immunity young",
                       "Earliest honeymoon: less immunity young")
  for (i in seq_along(directions)) {
    key <- paste0("POLYMOD_5_", directions[i])
    rows <- extremal$profiles[extremal$profiles$case_id == key, , drop = FALSE]
    rows <- rows[order(rows$age_lower), , drop = FALSE]
    if (nrow(rows) != length(population))
      stop("Incomplete extremal profile: ", key)
    profiles[[length(profiles)+1L]] <- add_profile(key, "B",
      "Optimized age-bin extreme (POLYMOD)", extremal_labels[i],
      rows$S0, rows$n0, c(blue, orange)[i])
  }
  cohort_keys <- c("child", "young_adult", "middle", "older")
  cohort_labels <- c("childhood", "young adulthood", "middle ages", "older ages")
  for (j in seq_along(cohort_keys)) {
    for (i in seq_len(2L)) {
      direction <- c("less_susceptible", "more_susceptible")[i]
      key <- paste0(cohort_keys[j], "_", direction, "_5")
      rows <- cohort$profiles[cohort$profiles$variant == key, , drop = FALSE]
      rows <- rows[order(rows$lower_age), , drop = FALSE]
      if (nrow(rows) != length(population))
        stop("Incomplete cohort-shaped profile: ", key)
      label <- paste(c("More", "Less")[i], "immunity in", cohort_labels[j])
      profiles[[length(profiles)+1L]] <- add_profile(key, LETTERS[j+2L],
        "Localized cohort-shaped change", label, rows$S, rows$population,
        c(blue, orange)[i])
    }
  }
  do.call(rbind, profiles)
}

#' Draw one age-specific immunity comparison panel
#' @param profiles Comparison table with reference and perturbed profiles.
#' @param panel Panel identifier, A through F.
#' @param title Panel heading.
#' @return Invisible NULL after drawing the panel.
immunity_comparison_panel <- function(profiles, panel, title) {
  values <- profiles[profiles$panel == panel, , drop = FALSE]
  keys <- unique(values$profile)
  reference <- profiles[profiles$profile == "reference", , drop = FALSE]
  par(mex = 1, mar = c(3.1, 4.1, 4.2, 0.7), mgp = c(2.1, 0.7, 0),
      cex = 1, xaxs = "i", yaxs = "i")
  plot(NA_real_, NA_real_, xlim = c(0, 100), ylim = c(94.7, 95.3),
    xlab = "", ylab = "",
    axes = FALSE, cex.lab = 0.88)
  mtext("Age (years)", side = 1, line = 2.1, cex = 0.88)
  mtext("Immune within age class (%)", side = 2, line = 3.1, cex = 0.88)
  abline(h = c(94.75, 95, 95.25), col = "#E5E5E5", lwd = 0.8)
  axis(1, at = c(0, 20, 40, 60, 80, 97.5),
    labels = c("0", "20", "40", "60", "80", "95+"), cex.axis = 0.85)
  axis(2, at = c(94.75, 95, 95.25),
    labels = c("94.75", "95.00", "95.25"), las = 1, cex.axis = 0.85)
  for (key in keys) {
    row <- values[values$profile == key, , drop = FALSE]
    lines(row$midpoint_age, row$immune_percent_in_age_bin,
      col = row$color[1], lwd = 2.3)
  }
  lines(reference$midpoint_age, reference$immune_percent_in_age_bin,
    col = "#111111", lty = 2, lwd = 1.8)
  box(col = "#444444", lwd = 0.8)
  mtext(paste0(panel, ". ", title), side = 3, line = 3.1,
    adj = 0, font = 2, cex = 0.94)
  labels <- values[match(keys, values$profile), , drop = FALSE]
  legend(x = 0, y = 95.42, legend = labels$label,
    col = labels$color, lty = 1, lwd = 2.3, bty = "n", xpd = NA,
    cex = 0.79, x.intersp = 0.65, y.intersp = 1.05,
    xjust = 0, yjust = 1, seg.len = 1.6)
  invisible(NULL)
}

#' Draw the six-panel comparison of initial immunity profiles
#' @param profiles Validated comparison table.
#' @return Invisible NULL after drawing the complete figure.
immunity_comparison_draw <- function(profiles) {
  par(mfrow = c(2, 3), oma = c(4.5, 0.2, 5.5, 0.2),
      family = "sans", cex = 1)
  titles <- c("Whole-age younger/older tilts", "Optimized extremes: POLYMOD",
    "Childhood shape: ages 0-15", "Young-adult shape: ages 15-35",
    "Middle-age shape: ages 30-60", "Older-age shape: ages 55-85")
  for (i in seq_along(titles))
    immunity_comparison_panel(profiles, LETTERS[i], titles[i])
  mtext("Initial immunity: whole-age tilts and cohort-shaped changes",
    outer = TRUE, side = 3, line = 3.4, font = 2, cex = 1.22)
  mtext("Black dashed in every panel: Emily's original profile, 95% immune at every age.",
    outer = TRUE, side = 3, line = 1.7, cex = 0.94)
  mtext("Blue adds immunity to the younger or named group; orange removes it. Compensation occurs at other ages.",
    outer = TRUE, side = 3, line = 0.3, cex = 0.91)
  mtext("Every age-bin population and total susceptibility are unchanged; these are immunity profiles, not population age distributions.",
    outer = TRUE, side = 1, line = 0.9, cex = 0.84)
  mtext("All examples use a 5% relative susceptibility limit: at most 0.25 percentage points of immunity from the 95% reference.",
    outer = TRUE, side = 1, line = 2.1, cex = 0.84)
  mtext("Lines join age-bin midpoints (last bin: 95+). These are the infection-free initial states used in the honeymoon calculations.",
    outer = TRUE, side = 1, line = 3.3, cex = 0.82)
  invisible(NULL)
}

#' Write a PDF or PNG comparison figure
#' @param profiles Validated comparison table.
#' @param path Output filename.
#' @param format Device format, PDF or PNG.
#' @return Output path invisibly after closing the device.
immunity_comparison_write_graph <- function(profiles, path, format) {
  if (format == "pdf") {
    grDevices::pdf(path, width = 11, height = 8.5, pointsize = 10,
      family = "Helvetica", useDingbats = FALSE,
      title = "Comparison of initial age-specific immunity profiles")
  } else if (format == "png") {
    grDevices::png(path, width = 11, height = 8.5, units = "in", res = 160,
      pointsize = 10, type = "cairo")
  } else stop("Unknown graph format: ", format)
  on.exit(grDevices::dev.off(), add = TRUE)
  immunity_comparison_draw(profiles)
  invisible(path)
}

#' Build an immunity-profile comparison from saved diagnostic results
#' @param args Command-line arguments: --force or --help.
#' @param script_path Absolute path to this script.
#' @return Output filenames invisibly after writing the figure and data table.
immunity_comparison_main <- function(args, script_path) {
  if (any(!args %in% c("--force", "--help")))
    stop("Supported options: --force, --help.")
  if ("--help" %in% args) {
    cat("Usage: Rscript R/CODEX/Honeymoon-immunity-profile-comparison_CODEX.R [--force]\n",
      "Reads existing Figure S1, extremal and cohort-shaped result caches; writes a comparison PDF, PNG and CSV.\n",
      "--force permits replacement of those three comparison outputs.\n", sep = "")
    return(invisible(NULL))
  }
  script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
  root <- dirname(dirname(script_dir))
  directory <- file.path(root, "diagnostics")
  caches <- file.path(directory, c("FigureS1-further-analysis-plot-data.rds",
    "Honeymoon-extremal-immunity-search-search-data.rds",
    "Honeymoon-cohort-shaped-immunity-plot-data.rds"))
  if (any(!file.exists(caches)))
    stop("Required saved result files are missing: ",
      paste(basename(caches[!file.exists(caches)]), collapse = ", "))
  prefix <- "Honeymoon-immunity-profile-comparison"
  outputs <- file.path(directory, paste0(prefix, c(".pdf", ".png", "-profiles.csv")))
  if (!"--force" %in% args && any(file.exists(outputs)))
    stop("Comparison outputs already exist; use --force to replace them.")
  profiles <- immunity_comparison_profiles(readRDS(caches[1]),
    readRDS(caches[2]), readRDS(caches[3]))
  stage <- tempfile(".immunity-profile-comparison-", tmpdir = directory)
  if (!dir.create(stage)) stop("Cannot create the output staging directory.")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  staged <- file.path(stage, basename(outputs))
  immunity_comparison_write_graph(profiles, staged[1], "pdf")
  immunity_comparison_write_graph(profiles, staged[2], "png")
  utils::write.csv(profiles, staged[3], row.names = FALSE)
  for (i in seq_along(outputs))
    if (!file.rename(staged[i], outputs[i]))
      stop("Cannot move comparison output into place: ", outputs[i])
  cat(paste(outputs, collapse = "\n"), "\n", sep = "")
  invisible(outputs)
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg) != 1L) stop("Cannot identify this script's path.")
  immunity_comparison_main(commandArgs(trailingOnly = TRUE),
    sub("^--file=", "", script_arg))
}
