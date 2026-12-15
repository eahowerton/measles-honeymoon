honeymoon_plot_styles <- list(
  reference = list(col = "#111111", lty = 1, lwd = 2.7),
  younger_1 = list(col = "#0072B2", lty = 2, lwd = 1.7),
  older_1 = list(col = "#D55E00", lty = 2, lwd = 1.7),
  younger_5 = list(col = "#0072B2", lty = 1, lwd = 1.8),
  older_5 = list(col = "#D55E00", lty = 1, lwd = 1.8)
)

#' Wrap a plot annotation to a target text width
#' @param value Text to wrap.
#' @param width Approximate maximum characters per line.
#' @return Single string containing newline-separated text.
honeymoon_plot_wrap <- function(value, width = 43) {
  paste(strwrap(value, width = width), collapse = "\n")
}

#' Draw reproduction-number curves near a honeymoon threshold crossing
#' @param result Honeymoon diagnostic result containing times, curves, and model labels.
#' @param id Contact-matrix index to display.
#' @return Invisible NULL; draws one panel on the active graphics device.
honeymoon_plot_curve_panel <- function(result, id) {
  times <- result$times[result$times$WAIFW == id, , drop = FALSE]
  curves <- result$curves[result$curves$WAIFW == id, , drop = FALSE]
  limits <- range(c(times$continuous_lower_years, times$continuous_upper_years,
                    times$continuous_years), finite = TRUE)
  width <- max(diff(limits), 0.04)
  xlim <- limits + c(-0.35, 0.35) * width
  xlim[1] <- max(0, xlim[1])
  subset <- curves[curves$time_years >= xlim[1] - 1 / 52 &
                     curves$time_years <= xlim[2] + 1 / 52, , drop = FALSE]
  ylim <- range(c(1, subset$R_eff), finite = TRUE)
  ylim <- ylim + c(-1, 1) * max(diff(ylim) * 0.07, 0.002)
  plot(NA_real_, NA_real_, xlim = xlim, ylim = ylim,
       xlab = "Time since coverage reduction (years)",
       ylab = expression(R[plain(eff)](t)),
       main = "", las = 1, cex.main = 1.05,
       cex.axis = 0.82, cex.lab = 0.88)
  title(main = result$model$labels[id], line = 1.45, cex.main = 1.05)
  abline(h = 1, col = "#888888", lty = 3, lwd = 1.2)
  for (key in names(honeymoon_plot_styles)) {
    values <- subset[subset$variant == key, , drop = FALSE]
    values <- values[order(values$time_years), , drop = FALSE]
    style <- honeymoon_plot_styles[[key]]
    if (nrow(values)) lines(values$time_years, values$R_eff,
                           col = style$col, lty = style$lty, lwd = style$lwd)
  }
  mtext(sprintf("Reference crossing: %.4f years",
                times$reference_continuous_years[1]), side = 3, line = 0.25,
        cex = 0.72, col = "#444444")
}

#' Draw the immunity-profile legend and explain crossing definitions
#' @return Invisible NULL; draws a legend panel on the active graphics device.
honeymoon_plot_legend_panel <- function() {
  par(mar = c(0.2, 0.6, 0.6, 0.3))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0, 1, "Profiles and crossing definitions", adj = c(0, 1),
       font = 2, cex = 1.0)
  labels <- c("Reference", "1% toward younger ages", "1% toward older ages",
              "5% toward younger ages", "5% toward older ages")
  legend(0, 0.92, legend = labels, bty = "n", cex = 0.82, x.intersp = 0.75,
         y.intersp = 0.94, seg.len = 2.1,
         #' Extract a profile's line colour
         #' @param x Line-style record.
         #' @return Character colour specification.
         col = vapply(honeymoon_plot_styles, function(x) x$col, character(1)),
         #' Extract a profile's line type
         #' @param x Line-style record.
         #' @return Numeric line-type code.
         lty = vapply(honeymoon_plot_styles, function(x) x$lty, numeric(1)),
         #' Extract a profile's line width
         #' @param x Line-style record.
         #' @return Numeric line width.
         lwd = vapply(honeymoon_plot_styles, function(x) x$lwd, numeric(1)))
  text(0, 0.62, honeymoon_plot_wrap(paste(
    "Same total susceptibility and age-bin populations; no infectives.",
    "Crossing is the return to supercritical conditions, not an outbreak peak.")),
    adj = c(0, 1), cex = 0.80)
  text(0, 0.36, expression(R[plain(lower)](t) <=
    {R[plain(eff)](t) <= R[plain(upper)](t)}), adj = c(0, 0.5), cex = 0.92)
  text(0, 0.26, honeymoon_plot_wrap(paste(
    "Bounds preserve total susceptibility. Pointwise spectral bounds give lower and",
    "upper bounds on honeymoon time.",
    "Flat is exactly invariant. The weekly grid is 1/52 year (7.02 days).")),
    adj = c(0, 1), cex = 0.77)
}

#' Choose shared limits for continuous and weekly timing-deviation panels
#' @param result Honeymoon diagnostic result containing crossing times and bounds.
#' @param epsilon Relative perturbation limit identifying the profiles to display.
#' @param metric Display timing deviations in percent or days.
#' @return Symmetric numeric pair of horizontal-axis limits in the chosen units.
honeymoon_plot_time_limits <- function(result, epsilon, metric = c("percent", "days")) {
  metric <- match.arg(metric)
  values <- result$times[result$times$epsilon == epsilon, , drop = FALSE]
  #' Convert a sampling method's times and bounds to reference deviations
  #' @param method Crossing convention, either continuous or weekly.
  #' @return Numeric vector of deviations in the selected plotting units.
  offsets <- unlist(lapply(c("continuous", "weekly"), function(method) {
    reference <- values[[paste0("reference_", method, "_years")]]
    if (any(!is.finite(reference) | reference <= 0))
      stop("The timing panels require finite, positive reference times.")
    scale <- if (metric == "days") rep(365, length(reference)) else 100 / reference
    c(values[[paste0(method, "_years")]] - reference,
      values[[paste0(method, "_lower_years")]] - reference,
      values[[paste0(method, "_upper_years")]] - reference) * rep(scale, 3)
  }))
  radius <- max(abs(offsets[is.finite(offsets)]),
                if (metric == "days") 0.5 else 0.05)
  c(-radius, radius) * 1.12
}

#' Draw honeymoon-time deviations and analytical bounds by contact matrix
#' @param result Honeymoon diagnostic result containing model labels and times.
#' @param epsilon Maximum relative initial susceptibility change.
#' @param method Crossing convention, either continuous or weekly.
#' @param metric Display deviations in percent or days, using 365 days per year.
#' @return Vertical-axis positions invisibly; draws one panel on the active device.
honeymoon_plot_time_panel <- function(result, epsilon, method,
                                      metric = c("percent", "days")) {
  metric <- match.arg(metric)
  fields <- if (method == "continuous") {
    c(time = "continuous_years", reference = "reference_continuous_years",
      lower = "continuous_lower_years", upper = "continuous_upper_years")
  } else {
    c(time = "weekly_years", reference = "reference_weekly_years",
      lower = "weekly_lower_years", upper = "weekly_upper_years")
  }
  order <- result$model$order
  rows <- rev(seq_along(order))
  xlim <- honeymoon_plot_time_limits(result, epsilon, metric)
  plot(NA_real_, NA_real_, xlim = xlim, ylim = c(0.55, length(order) + 0.45),
       xlab = if (metric == "days") "Honeymoon-time shift (days)" else
         "Honeymoon-time deviation (%)", ylab = "", yaxt = "n", xaxt = "n",
       main = sprintf("%g%% profiles: %s", 100 * epsilon,
                      if (method == "continuous") "continuous crossing" else "weekly sample"),
       cex.main = 0.96, cex.lab = 0.87, las = 1)
  ticks <- pretty(xlim, n = 4)
  axis(1, at = ticks[ticks >= xlim[1] & ticks <= xlim[2]], cex.axis = 0.79)
  abline(v = 0, col = "#888888", lty = 3, lwd = 1.1)
  references <- numeric(length(order))
  for (j in seq_along(order)) {
    values <- result$times[result$times$WAIFW == order[j] &
                            result$times$epsilon == epsilon, , drop = FALSE]
    if (nrow(values) != 2L) stop("Each WAIFW/epsilon pair must contain two profiles.")
    reference <- values[[fields["reference"]]][1]
    if (!is.finite(reference) || reference <= 0)
      stop("The timing panels require finite, positive reference times.")
    references[j] <- reference
    scale <- if (metric == "days") 365 else 100 / reference
    lower <- (values[[fields["lower"]]][1] - reference) * scale
    upper <- (values[[fields["upper"]]][1] - reference) * scale
    if (!all(is.finite(c(reference, lower, upper))))
      stop("The timing panels require finite reference times and bounds.")
    y <- rows[j]
    abline(h = y, col = "#EAEAEA", lwd = 0.7)
    segments(lower, y, upper, y, col = "#222222", lwd = 1.9,
             lty = if (method == "continuous") 1 else 2)
    segments(c(lower, upper), y - 0.07, c(lower, upper), y + 0.07,
             col = "#222222", lwd = 1.3)
    for (direction in c("younger", "older")) {
      value <- values[values$direction == direction, , drop = FALSE]
      if (nrow(value) != 1L) stop("Missing or duplicate direction in timing data.")
      shift <- (value[[fields["time"]]] - reference) * scale
      younger <- direction == "younger"
      points(shift, y + if (younger) 0.13 else -0.13,
             pch = if (younger) 16 else 17, cex = 1.08,
             col = if (younger) "#0072B2" else "#D55E00")
    }
  }
  axis(2, at = rows,
       labels = sprintf("%s\n%.4f yr", result$model$labels[order], references),
       tick = FALSE, las = 1, cex.axis = 0.73, line = -0.1)
}

#' Write the three-page honeymoon-sensitivity diagnostic PDF
#' @param result Honeymoon diagnostic result containing curves, times, and model metadata.
#' @param path Output PDF filename in an existing directory.
#' @return Output path invisibly after writing the PDF.
honeymoon_plot_pdf <- function(result, path) {
  required_times <- c("WAIFW", "variant", "label", "epsilon", "direction",
    "continuous_years", "weekly_years", "reference_continuous_years",
    "reference_weekly_years", "continuous_lower_years", "continuous_upper_years",
    "weekly_lower_years", "weekly_upper_years")
  required_curves <- c("WAIFW", "variant", "time_years", "R_eff")
  if (!all(required_times %in% names(result$times)) ||
      !all(required_curves %in% names(result$curves)))
    stop("The honeymoon plotting data do not have the required columns.")
  if (!dir.exists(dirname(path))) stop("The PDF output directory does not exist.")
  grDevices::pdf(path, width = 8.5, height = 11, onefile = TRUE,
                 family = "Helvetica", useDingbats = FALSE,
                 title = "Honeymoon times: immunity-profile sensitivity and analytical bounds")
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(3, 2), oma = c(1.6, 0.5, 3.5, 0.5),
      mar = c(4.2, 4.1, 2.9, 0.8), family = "sans", las = 1, cex = 1)
  for (id in result$model$order) honeymoon_plot_curve_panel(result, id)
  honeymoon_plot_legend_panel()
  mtext("Honeymoon times: immunity-profile sensitivity", outer = TRUE,
        side = 3, line = 1.8, cex = 1.30, font = 2)
  mtext(expression("Threshold-region curves: " * R[plain(eff)](t)),
        outer = TRUE, side = 3, line = 0.35, cex = 1.0)
  mtext("1 / 3", outer = TRUE, side = 1, line = 0.45, adj = 1,
        cex = 0.75, col = "#555555")
  for (metric in c("percent", "days")) {
    par(mfrow = c(2, 2), oma = c(6.0, 0.5, 3.6, 0.5),
        mar = c(4.1, 5.5, 2.5, 0.6), family = "sans", las = 1, cex = 1)
    honeymoon_plot_time_panel(result, 0.01, "continuous", metric)
    honeymoon_plot_time_panel(result, 0.05, "continuous", metric)
    honeymoon_plot_time_panel(result, 0.01, "weekly", metric)
    honeymoon_plot_time_panel(result, 0.05, "weekly", metric)
    mtext(if (metric == "percent") "Percentage timing deviations and bounds" else
      "Day-unit timing shifts and bounds", outer = TRUE,
      side = 3, line = 1.8, cex = 1.30, font = 2)
    if (metric == "percent") {
      mtext(expression(100 * (T[plain(pert)] - T[plain(ref)]) / T[plain(ref)] ~
        "(each method uses its own reference time)"),
        outer = TRUE, side = 3, line = 0.35, cex = 0.91)
    } else {
      mtext("Each shift is relative to the same matrix's reference time.",
            outer = TRUE, side = 3, line = 0.35, cex = 0.94)
    }
    mtext("Blue circles: younger ages. Orange triangles: older ages.",
          outer = TRUE, side = 1, line = 0.65, cex = 0.86)
    mtext("Top: continuous first crossings and bounds. Bottom: first weekly exceedances and bounds.",
          outer = TRUE, side = 1, line = 1.45, cex = 0.81)
    mtext("Black whiskers: solid for continuous; dashed for weekly.",
          outer = TRUE, side = 1, line = 2.25, cex = 0.81)
    mtext("Each whisker applies to both younger and older profiles.",
          outer = TRUE, side = 1, line = 3.05, cex = 0.81)
    mtext(if (metric == "days")
      "Row labels give reference years. Day units use 365 days/year. Flat has a zero-width bound." else
      "Row labels give reference years. Bounds preserve total susceptibility; Flat has a zero-width bound.",
      outer = TRUE, side = 1, line = 3.85, cex = 0.79)
    mtext(if (metric == "percent") "2 / 3" else "3 / 3",
          outer = TRUE, side = 1, line = 4.9, adj = 1,
          cex = 0.75, col = "#555555")
  }
  invisible(path)
}
