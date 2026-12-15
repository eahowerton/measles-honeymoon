feedback_plot_styles <- list(
  original = list(col = "#0072B2", lty = 1, lwd = 3.2),
  feedback = list(col = "#D55E00", lty = 2, lwd = 2.0)
)

#' Draw instantaneous transmission ratios on a common linear scale
#' @param saved Numerical results containing curves, matrix labels and display order.
#' @param styles Original and feedback lists with col, lty and lwd settings.
#' @return NULL invisibly after drawing one complete figure.
feedback_plot_page <- function(saved, styles = feedback_plot_styles) {
  layout(rbind(rep(1, 5), 2:6), heights = c(1.2, 4))
  par(mar = c(0, 0, 0, 0), oma = c(4.5, 0.5, 0.2, 0.5), cex = 0.9)
  plot.new()
  text(0.5, 0.88, "Aggregate transmission: original and feedback trajectories",
       cex = 1.35, font = 2)
  legend("center",
    legend = c(expression("Original trajectory: " * hat(beta)[orig](t)/beta),
               expression("Feedback trajectory: " * 1/k(t) ==
                            hat(beta)[feedback](t)/beta)),
    col = c(styles$original$col, styles$feedback$col),
    lty = c(styles$original$lty, styles$feedback$lty),
    lwd = c(styles$original$lwd, styles$feedback$lwd),
    bty = "n", horiz = TRUE, cex = 1.03, x.intersp = 0.8, seg.len = 2.8)
  values <- c(saved$curves$original_ratio, saved$curves$feedback_inverse_k)
  stopifnot(all(is.finite(values)), all(values > 0))
  linear <- c(0, max(values)*1.04)
  for (id in saved$order) {
    label <- saved$labels[id]
    d <- saved$curves[saved$curves$matrix == label, ]
    par(mar = c(2.5, 3.6, 2.1, 0.6), mgp = c(2.2, 0.7, 0), las = 1)
    plot(d$time_years, d$original_ratio, type = "n",
      xlim = c(0, 10), ylim = linear, xlab = "", ylab = "",
      main = label, xaxt = "n", yaxt = "n", cex.main = 1.1)
    axis(1, at = seq(0, 10, 2))
    axis(2)
    if (id == saved$order[1])
      mtext("Transmission ratio", side = 2, line = 2.4, las = 0)
    abline(h = 1, col = "grey50", lty = 3, lwd = 1)
    lines(d$time_years, d$original_ratio, col = styles$original$col,
          lty = styles$original$lty, lwd = styles$original$lwd)
    lines(d$time_years, d$feedback_inverse_k, col = styles$feedback$col,
          lty = styles$feedback$lty, lwd = styles$feedback$lwd)
  }
  mtext("Years since effective immunization coverage declines", side = 1,
        outer = TRUE, line = 0.5, cex = 1)
  mtext(expression(beta * " is the common homogeneous reference; the dotted line marks a ratio of one."),
        side = 1, outer = TRUE, line = 2.1, cex = 0.83)
  mtext("Both curves are instantaneous. Coverage falls from 95% to 20%; one infectious individual starts in the age-5 bin.",
        side = 1, outer = TRUE, line = 3.3, cex = 0.83)
  invisible(NULL)
}

#' Write vector and raster versions of the transmission-feedback comparison
#' @param saved Numerical results accepted by feedback_plot_page().
#' @param prefix Output basename including its directory.
#' @param styles Named line settings passed to feedback_plot_page().
#' @return NULL invisibly after writing PDF and PNG files.
feedback_plot_outputs <- function(saved, prefix, styles = feedback_plot_styles) {
  pdf(paste0(prefix, ".pdf"), width = 13.5, height = 5.2)
  feedback_plot_page(saved, styles)
  dev.off()
  png(paste0(prefix, ".png"), width = 2160, height = 832, res = 160)
  feedback_plot_page(saved, styles)
  dev.off()
  invisible(NULL)
}
