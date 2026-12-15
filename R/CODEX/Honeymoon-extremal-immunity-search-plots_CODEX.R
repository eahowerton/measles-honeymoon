extremal_plot_styles <- list(
  earliest = list(col = "#0072B2", lty = 1, lwd = 2.0, pch = 16),
  latest = list(col = "#D55E00", lty = 2, lwd = 2.0, pch = 17)
)

#' Select one contact matrix and perturbation limit from a result table
#' @param data Data frame containing matrix and epsilon columns.
#' @param matrix Contact-matrix label.
#' @param epsilon Relative susceptibility perturbation limit.
#' @return Data frame of matching rows, retaining the original columns.
extremal_plot_select <- function(data, matrix, epsilon) {
  data[data$matrix == matrix & abs(data$epsilon - epsilon) < 1e-12,
       , drop = FALSE]
}

#' Draw extremal honeymoon-time deviations and analytical bounds
#' @param result Extremal-search result containing crossing times and bound gaps.
#' @param matrix Contact-matrix label.
#' @param epsilon Maximum relative initial susceptibility change.
#' @return Invisible NULL; draws continuous and weekly percentage-deviation rows.
extremal_plot_time_panel <- function(result, matrix, epsilon) {
  values <- extremal_plot_select(result$times, matrix, epsilon)
  if (nrow(values) != 2L ||
      !setequal(values$direction, c("earliest", "latest")))
    stop("Each matrix/epsilon pair must have one earliest and one latest profile.")
  #' Convert one crossing convention's times and bounds to percentage deviations
  #' @param method Crossing convention, either continuous or weekly.
  #' @return List with the reference time in years and percentage times and bounds.
  shifts <- lapply(c("continuous", "weekly"), function(method) {
    reference <- values[[paste0("reference_", method, "_years")]][1]
    if (!is.finite(reference) || reference <= 0)
      stop("Timing panels require finite, positive reference times.")
    list(reference = reference,
         time = 100 * (values[[paste0(method, "_years")]] - reference) / reference,
         lower = 100 * (values[[paste0(method, "_lower_years")]][1] - reference) /
           reference,
         upper = 100 * (values[[paste0(method, "_upper_years")]][1] - reference) /
           reference)
  })
  #' Collect plotted timing deviations and bound endpoints
  #' @param x Reference-scaled timing record.
  #' @return Numeric vector of percentage deviations and bounds.
  limits <- range(unlist(lapply(shifts, function(x)
    c(x$time, x$lower, x$upper))), 0, finite = TRUE)
  padding <- max(diff(limits) * 0.10, 0.05)
  xlim <- limits + c(-padding, padding)
  plot(NA_real_, NA_real_, xlim = xlim, ylim = c(0.45, 2.65),
       xlab = "Honeymoon-time deviation (%)", ylab = "", yaxt = "n", xaxt = "n",
       main = sprintf("%s: %g%%", matrix, 100 * epsilon),
       cex.main = 1.08, cex.lab = 0.92, las = 1)
  ticks <- pretty(xlim, n = 5)
  axis(1, at = ticks[ticks >= xlim[1] & ticks <= xlim[2]], cex.axis = 0.86)
  abline(v = 0, col = "#AAAAAA", lty = 3, lwd = 1.0)
  labels <- character(2)
  for (j in seq_along(shifts)) {
    row <- 3 - j
    shift <- shifts[[j]]
    labels[j] <- sprintf("%s\nref %.4f yr",
                         if (j == 1L) "Continuous" else "Weekly",
                         shift$reference)
    abline(h = row, col = "#EAEAEA", lwd = 0.8)
    segments(shift$lower, row, shift$upper, row,
             col = "#222222", lwd = 2.0, lty = if (j == 1L) 1 else 2)
    segments(c(shift$lower, shift$upper), row - 0.08,
             c(shift$lower, shift$upper), row + 0.08,
             col = "#222222", lwd = 1.4)
    for (direction in names(extremal_plot_styles)) {
      index <- which(values$direction == direction)
      style <- extremal_plot_styles[[direction]]
      points(shift$time[index], row + if (direction == "earliest") 0.14 else -0.14,
             col = style$col, pch = style$pch, cex = 1.2)
      if (j == 2L) {
        endpoint <- if (direction == "earliest")
          values$weekly_lower_years[index] else values$weekly_upper_years[index]
        if (abs(values$weekly_years[index] - endpoint) < 1e-12)
          text(shift$time[index], row + if (direction == "earliest") 0.29 else -0.30,
               labels = "*", col = style$col, cex = 1.2)
      }
    }
  }
  axis(2, at = c(2, 1), labels = labels, tick = FALSE, las = 1,
       cex.axis = 0.77, line = -0.1)
  #' Select the bound gap for one candidate direction
  #' @param direction Candidate direction, either earliest or latest.
  #' @return Continuous-time distance to the analytical endpoint, in days.
  gaps <- vapply(c("earliest", "latest"), function(direction)
    values$optimality_gap_days[values$direction == direction], numeric(1))
  mtext(sprintf("Continuous endpoint gaps: early %.3f d; late %.3f d",
                gaps[1], gaps[2]), side = 3, line = 0.15,
        cex = 0.69, col = "#444444")
}

#' Draw age-specific susceptibility changes for extremal candidate profiles
#' @param result Extremal-search result containing age-profile tables.
#' @param matrix Contact-matrix label.
#' @param epsilon Maximum relative initial susceptibility change.
#' @return Invisible NULL; draws step curves of percentage changes by age class.
extremal_plot_profile_panel <- function(result, matrix, epsilon) {
  profiles <- extremal_plot_select(result$profiles, matrix, epsilon)
  if (!nrow(profiles)) stop("Missing age-specific profiles.")
  bound <- 100 * epsilon
  plot(NA_real_, NA_real_, xlim = c(0, 100), ylim = c(-bound, bound) * 1.18,
       xlab = "Age (years; final class 95+)",
       ylab = "Initial susceptible-share change (%)",
       main = sprintf("%s: %g%%", matrix, bound),
       xaxt = "n", yaxt = "n", las = 1,
       cex.main = 1.08, cex.lab = 0.90)
  usr <- par("usr")
  rect(95, usr[3], usr[2], usr[4], col = "#F2F2F2", border = NA)
  abline(h = 0, col = "#CCCCCC", lwd = 1.0)
  abline(h = c(-bound, bound), col = "#777777", lty = 3, lwd = 1.1)
  axis(1, at = c(0, 20, 40, 60, 80, 97.5),
       labels = c("0", "20", "40", "60", "80", "95+"), cex.axis = 0.85)
  axis(2, at = c(-bound, -bound / 2, 0, bound / 2, bound),
       labels = format(c(-bound, -bound / 2, 0, bound / 2, bound), trim = TRUE),
       las = 1, cex.axis = 0.85)
  for (direction in names(extremal_plot_styles)) {
    values <- profiles[profiles$direction == direction, , drop = FALSE]
    values <- values[order(values$age_lower), , drop = FALSE]
    if (!nrow(values) || any(!is.finite(values$relative_S_change_percent)))
      stop("Incomplete age-specific profile data.")
    upper <- pmin(values$age_upper, 100)
    x <- as.vector(rbind(values$age_lower, upper))
    y <- rep(values$relative_S_change_percent, each = 2L)
    style <- extremal_plot_styles[[direction]]
    lines(x, y, col = style$col, lty = style$lty, lwd = style$lwd)
  }
  box()
  mtext("Recovered shares compensate within each age class.",
        side = 3, line = 0.15, cex = 0.75, col = "#444444")
}

#' Write the two-page extremal-immunity diagnostic PDF
#' @param result Extremal-search result containing timing and age-profile tables.
#' @param path Output PDF filename in an existing directory.
#' @return Output path invisibly after writing the PDF.
extremal_plot_pdf <- function(result, path) {
  required_times <- c("matrix", "epsilon", "direction", "continuous_years",
    "weekly_years", "reference_continuous_years", "reference_weekly_years",
    "continuous_lower_years", "continuous_upper_years", "weekly_lower_years",
    "weekly_upper_years", "optimality_gap_days")
  required_profiles <- c("matrix", "epsilon", "direction", "age_lower",
    "age_upper", "relative_S_change_percent")
  if (!all(required_times %in% names(result$times)) ||
      !all(required_profiles %in% names(result$profiles)))
    stop("The extremal-profile plotting data lack required columns.")
  if (!dir.exists(dirname(path))) stop("The PDF output directory does not exist.")
  grDevices::pdf(path, width = 8.5, height = 11, onefile = TRUE,
                 family = "Helvetica", useDingbats = FALSE,
                 title = "Extremal immunity profiles: POLYMOD and Diagonal")
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(2, 2), oma = c(6.0, 0.5, 3.7, 0.5),
      mar = c(4.4, 5.1, 3.0, 0.7), family = "sans", las = 1, cex = 1)
  for (matrix in c("POLYMOD", "Diagonal")) {
    for (epsilon in c(0.01, 0.05))
      extremal_plot_time_panel(result, matrix, epsilon)
  }
  mtext("Extremal immunity profiles: timing sensitivity", outer = TRUE,
        side = 3, line = 2.0, cex = 1.25, font = 2)
  mtext(expression(100 * (T[plain(pert)] - T[plain(ref)]) / T[plain(ref)] ~
    "(each method uses its own reference time)"), outer = TRUE,
    side = 3, line = 0.50, cex = 0.88)
  mtext("Blue circles: best-found earliest crossing. Orange triangles: best-found latest crossing.",
        outer = TRUE, side = 1, line = 0.70, cex = 0.83)
  mtext("Black whiskers: analytical bounds; solid for continuous, dashed for weekly.",
        outer = TRUE, side = 1, line = 1.60, cex = 0.83)
  mtext("Endpoint gaps measure the distance between each continuous candidate and its bound.",
        outer = TRUE, side = 1, line = 2.50, cex = 0.81)
  mtext("Continuous extrema are best-found, not globally certified; * marks a weekly bound reached.",
        outer = TRUE, side = 1, line = 3.40, cex = 0.78)
  mtext("Weekly times use 1/52-year sampling; gaps use 365 days/year.",
        outer = TRUE, side = 1, line = 4.30, cex = 0.80)
  mtext("1 / 2", outer = TRUE, side = 1, line = 4.85,
        adj = 1, cex = 0.75, col = "#555555")
  par(mfrow = c(2, 2), oma = c(5.0, 0.5, 3.7, 0.5),
      mar = c(4.5, 4.8, 3.0, 0.7), family = "sans", las = 1, cex = 1)
  for (matrix in c("POLYMOD", "Diagonal")) {
    for (epsilon in c(0.01, 0.05))
      extremal_plot_profile_panel(result, matrix, epsilon)
  }
  mtext("Age-specific susceptibility redistributions", outer = TRUE,
        side = 3, line = 2.0, cex = 1.25, font = 2)
  mtext(expression(100 * (s[a](0) / s[paste(a, ",", plain(ref))](0) - 1)),
        outer = TRUE, side = 3, line = 0.50, cex = 1.04)
  mtext("Blue solid: best-found earliest crossing. Orange dashed: best-found latest crossing.",
        outer = TRUE, side = 1, line = 0.70, cex = 0.83)
  mtext("Dotted lines: allowed relative-change limits (1% or 5%).", outer = TRUE,
        side = 1, line = 1.60, cex = 0.83)
  mtext("Total susceptibility and every age-class population are unchanged; no infectives.",
        outer = TRUE, side = 1, line = 2.50, cex = 0.82)
  mtext("The open-ended 95+ class is drawn from age 95 to 100 only for display.",
        outer = TRUE, side = 1, line = 3.40, cex = 0.80)
  mtext("2 / 2", outer = TRUE, side = 1, line = 3.90,
        adj = 1, cex = 0.75, col = "#555555")
  invisible(path)
}
