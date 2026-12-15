cohort_plot_colors <- c(child = "#0072B2", young_adult = "#D55E00",
                        middle = "#009E73", older = "#CC79A7")

#' Draw an explanatory block in normalized plot coordinates
#' @param text Character vector of paragraphs.
#' @param title Block heading.
#' @return Invisible NULL after drawing the block.
cohort_plot_note <- function(text, title) {
  par(cex = 1, mar = c(0, 0.4, 0.5, 0.4))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0, 0.99, title, adj = c(0, 1), font = 2, cex = 1.05)
  wrapped_paragraphs <- lapply(text, strwrap, width = 102)
  line_step <- 0.77/(sum(lengths(wrapped_paragraphs)) +
    0.7*(length(wrapped_paragraphs)-1))
  y <- 0.83
  for (wrapped in wrapped_paragraphs) {
    text(0, y, paste(wrapped, collapse = "\n"), adj = c(0, 1), cex = 0.83)
    y <- y-(length(wrapped)+0.7)*line_step
  }
  invisible(NULL)
}

#' Draw the cohort-shaped susceptibility changes at the 5% limit
#' @param result Cohort-shaped diagnostic result containing profile tables.
#' @return Invisible NULL after drawing the profile panel.
cohort_plot_profiles <- function(result) {
  par(cex = 1, mar = c(6, 4.4, 2, 0.7), mgp = c(2.8, 0.75, 0))
  plot(NA_real_, NA_real_, xlim = c(0, 100), ylim = c(-5.5, 5.5),
    xlab = "Age (years; final bin is 95+)",
    ylab = "Relative change in susceptible number (%)", las = 1,
    main = "Localized changes with compensating susceptibility elsewhere",
    cex.main = 0.92, cex.lab = 0.87, cex.axis = 0.85)
  abline(h = 0, col = "#888888", lty = 3)
  profiles <- result$profiles[result$profiles$epsilon == 0.05, , drop = FALSE]
  for (key in unique(profiles$variant)) {
    values <- profiles[profiles$variant == key, , drop = FALSE]
    lines(values$midpoint_age, 100*values$relative_S_change,
      col = cohort_plot_colors[values$cohort[1]],
      lty = if (values$sign[1] == 1) 1 else 2, lwd = 1.8)
  }
  legend("topright", legend = result$cohort_definitions$cohort_label,
    col = cohort_plot_colors, lty = 1, lwd = 2, cex = 0.80, bty = "n")
  mtext("Solid: more susceptible in the named cohort; dashed: the opposite allocation.",
    side = 1, line = 4.5, cex = 0.75)
  invisible(NULL)
}

#' Draw percentage changes in honeymoon time for every cohort and matrix
#' @param result Cohort-shaped diagnostic result.
#' @param epsilon Relative perturbation limit, as a fraction.
#' @return Invisible NULL after drawing the timing-deviation panel.
cohort_plot_time_panel <- function(result, epsilon) {
  values <- result$times[result$times$epsilon == epsilon, , drop = FALSE]
  order <- result$model$order
  radius <- max(0.1, abs(values$continuous_shift_percent))*1.1
  par(cex = 1, mar = c(4.0, 8.5, 2.4, 0.9), mgp = c(2.8, 0.75, 0))
  plot(NA_real_, NA_real_, xlim = c(-radius, radius), ylim = c(0.5, 5.5),
    xlab = "Honeymoon-time deviation from the same matrix's reference (%)",
    ylab = "", yaxt = "n", las = 1, cex.lab = 0.83, cex.axis = 0.85,
    main = sprintf("Up to %g%% relative changes in each age class's susceptible number", 100*epsilon),
    cex.main = 0.88)
  abline(v = 0, col = "#555555", lty = 3)
  offsets <- seq(0.24, -0.24, length.out = 4)
  references <- numeric(length(order))
  for (i in seq_along(order)) {
    y <- 6-i
    abline(h = y, col = "#E6E6E6")
    reference <- values[values$WAIFW == order[i], , drop = FALSE]
    references[i] <- reference$reference_continuous_years[1]
    for (j in seq_len(4)) {
      pair <- reference[reference$cohort == names(cohort_plot_colors)[j], , drop = FALSE]
      segments(min(pair$continuous_shift_percent), y+offsets[j],
        max(pair$continuous_shift_percent), y+offsets[j],
        col = cohort_plot_colors[j], lwd = 1.2)
      points(pair$continuous_shift_percent, rep(y+offsets[j], nrow(pair)),
        col = cohort_plot_colors[j], pch = ifelse(pair$sign == 1, 16, 1),
        cex = 1.05, lwd = 1.4)
    }
  }
  axis(2, at = 5:1, labels = sprintf("%s\nreference %.3f years",
    result$model$labels[order], references), tick = FALSE, las = 1, cex.axis = 0.82)
  invisible(NULL)
}

#' Draw changes in pairwise contact-matrix honeymoon contrasts
#' @param result Cohort-shaped diagnostic result.
#' @param epsilon Relative perturbation limit, as a fraction.
#' @return Invisible NULL after drawing a heatmap. A star marks a strict reversal
#'   of the continuous-time ordering, not the creation or removal of a tie.
cohort_plot_comparison_panel <- function(result, epsilon) {
  values <- result$comparisons[result$comparisons$epsilon == epsilon &
    result$comparisons$method == "continuous", , drop = FALSE]
  pairs <- unique(values[c("first_WAIFW", "second_WAIFW", "first_matrix", "second_matrix",
                          "reference_gap_days")])
  keys <- names(result$variants)
  #' Select cohort variants at the displayed perturbation limit
  #' @param key Variant identifier.
  #' @return Logical scalar indicating membership in this limit.
  keys <- keys[vapply(keys, function(key) result$variants[[key]]$eps == epsilon, logical(1))]
  z <- matrix(0, nrow = length(keys), ncol = nrow(pairs))
  reversals <- matrix(FALSE, nrow = nrow(z), ncol = ncol(z))
  for (i in seq_along(keys)) for (j in seq_len(nrow(pairs))) {
    row <- values[values$variant == keys[i] & values$first_WAIFW == pairs$first_WAIFW[j] &
      values$second_WAIFW == pairs$second_WAIFW[j], , drop = FALSE]
    if (nrow(row) != 1L) stop("Missing or duplicate pairwise comparison.")
    z[i, j] <- row$gap_change_days
    reversals[i, j] <- row$strict_order_reversal
  }
  limit <- max(0.01, abs(z))
  palette <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
  par(cex = 1, mar = c(4.6, 9.0, 2.4, 1.0))
  image(seq_along(keys), seq_len(nrow(pairs)), z, zlim = c(-limit, limit),
    col = palette, axes = FALSE, xlab = "", ylab = "",
    main = sprintf("%g%% profiles: change in (first minus second) honeymoon time, days", 100*epsilon),
    cex.main = 0.87, ylim = c(nrow(pairs)+0.5, 0.5),
    xlim = c(0.5, length(keys)+0.5), useRaster = FALSE)
  abline(v = seq(0.5, length(keys)+0.5), h = seq(0.5, nrow(pairs)+0.5), col = "white", lwd = 0.8)
  axis(2, at = seq_len(nrow(pairs)),
    labels = sprintf("%s - %s\nreference gap %+.1f d", pairs$first_matrix,
      pairs$second_matrix, pairs$reference_gap_days), tick = FALSE, las = 1, cex.axis = 0.70)
  labels <- c("Child +", "Child -", "Young +", "Young -",
              "Middle +", "Middle -", "Older +", "Older -")
  axis(1, at = seq_along(keys), labels = labels, las = 2, tick = FALSE, cex.axis = 0.76)
  for (i in seq_along(keys)) for (j in seq_len(nrow(pairs)))
    text(i, j, sprintf("%+.1f%s", z[i, j], if (reversals[i, j]) "*" else ""),
      col = if (abs(z[i, j])/limit > 0.65) "white" else "#111111", cex = 0.75)
  invisible(NULL)
}

#' Write a three-page cohort-shaped immunity sensitivity diagnostic
#' @param result Validated cohort-shaped diagnostic result.
#' @param path Output PDF filename.
#' @return Output path invisibly after the PDF device is closed.
cohort_plot_pdf <- function(result, path) {
  pdf(path, width = 8.5, height = 11, onefile = TRUE, family = "Helvetica",
      title = "Cohort-shaped immunity: honeymoon sensitivity and matrix comparisons")
  on.exit(dev.off(), add = TRUE)
  par(oma = c(1.6, 0.4, 1.0, 0.4), family = "sans")
  layout(matrix(1:2, nrow = 2), heights = c(0.94, 1.06))
  par(cex = 1)
  cohort_plot_note(c(
    "These illustrative sensitivity tests change the initial allocation of immunity across ages. The population in every age bin and the total susceptible proportion are unchanged. There are no infectious individuals: the honeymoon ends at the first upward crossing of the effective reproduction number through one.",
    "Four smooth raised-cosine shapes cover ages 0-15, 15-35, 30-60 and 55-85. Each shape is averaged over the actual age bins, centered using the reference susceptible weights, and rescaled so that no bin's susceptible number changes by more than 1% or 5%. The offset outside the named cohort compensates for the local change. Both signs are tested.",
    "These localized, smooth cross-sectional shapes differ from a whole-population younger/older tilt and from independently optimized age-bin extremes. All three constructions preserve the same population age structure. A cohort shape here is an illustrative initial condition, not a fitted vaccination-history model.",
    "The same sixteen profiles are applied to all five contact matrices. Plots use continuously located threshold crossings. The tables also retain the first weekly sample strictly above one; one model week is 365/52 days. At 5% initially susceptible, a 5% relative susceptibility change is at most 0.25 percentage points of immunity."),
    "Cohort-shaped immunity and honeymoon times")
  cohort_plot_profiles(result)
  mtext("1 / 3", side = 1, outer = TRUE, line = 0.3, cex = 0.70)
  layout(matrix(1:3, nrow = 3), heights = c(0.22, 1, 1))
  par(cex = 1, mar = c(0, 0.4, 0.1, 0.4))
  plot.new()
  text(0, 0.93, "Honeymoon-time sensitivity", adj = c(0, 1), font = 2, cex = 1.12)
  legend("bottomleft", legend = result$cohort_definitions$cohort_label,
    col = cohort_plot_colors, pch = 16, ncol = 2, bty = "n", cex = 0.80, x.intersp = 0.6)
  cohort_plot_time_panel(result, 0.01)
  cohort_plot_time_panel(result, 0.05)
  mtext("Filled: more susceptible in the named cohort; open: less susceptible. Lines join the two signs.",
    side = 1, outer = TRUE, line = 0.3, cex = 0.72)
  mtext("2 / 3", side = 3, outer = TRUE, line = -0.2, adj = 1, cex = 0.65)
  layout(matrix(1:3, nrow = 3), heights = c(0.17, 1, 1))
  par(cex = 1, mar = c(0, 0.4, 0.1, 0.4))
  plot.new()
  text(0, 0.95, "Do identical immunity changes alter matrix comparisons?", adj = c(0, 1),
    font = 2, cex = 1.04)
  text(0, 0.24, "Blue: pairwise gap decreases. Red: gap increases. *: strict reversal of the reference ordering.",
    adj = c(0, 0.5), cex = 0.75)
  cohort_plot_comparison_panel(result, 0.01)
  cohort_plot_comparison_panel(result, 0.05)
  mtext("Numbers are changes in the pairwise gap, not the perturbed gap itself. Both crossing conventions are in comparisons.csv.",
    side = 1, outer = TRUE, line = 0.3, cex = 0.66)
  mtext("3 / 3", side = 3, outer = TRUE, line = -0.2, adj = 1, cex = 0.65)
  invisible(path)
}
