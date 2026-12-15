s1_reconstruction_baseline_style <- list(
  interval = list(lty = 1, lwd = 4.8, col = "#E34A33"),
  reference = list(lty = 1, lwd = 3.0, col = "#111111"),
  instantaneous = list(lty = 1, lwd = 1.2, col = "#FFD54F")
)

#' Validate line styles for the baseline reconstruction comparison
#' @return List of interval, reference and instantaneous line styles, with
#'   numeric line-type codes converted to graphics line-type names.
s1_reconstruction_baseline_settings <- function() {
  settings <- s1_reconstruction_baseline_style
  required <- c("interval", "reference", "instantaneous")
  if (!is.list(settings) || !all(required %in% names(settings)))
    stop("s1_reconstruction_baseline_style must contain interval, reference and instantaneous.")
  for (key in required) {
    style <- settings[[key]]
    if (!is.list(style) || !all(c("lty", "lwd", "col") %in% names(style)) ||
        length(style$lty) != 1 || is.na(style$lty) ||
        length(style$lwd) != 1 || !is.numeric(style$lwd) ||
        !is.finite(style$lwd) || style$lwd <= 0 ||
        length(style$col) != 1 || !is.character(style$col) || is.na(style$col))
      stop("Invalid lty, lwd or col in s1_reconstruction_baseline_style$", key)
    if (is.numeric(style$lty)) {
      if (!is.finite(style$lty) || style$lty != floor(style$lty) ||
          style$lty < 0 || style$lty > 6) stop("Numeric lty must be an integer from 0 to 6.")
      style$lty <- c("blank", "solid", "dashed", "dotted", "dotdash", "longdash", "twodash")[style$lty + 1L]
    } else if (!is.character(style$lty)) stop("lty must be a numeric code or character pattern.")
    grDevices::col2rgb(style$col)
    settings[[key]] <- style
  }
  settings
}

#' Extract the last finite value in a numeric series
#' @param x Numeric vector that may contain missing or infinite values.
#' @return Last finite value, or NA_real_ when all values are non-finite.
s1_reconstruction_finite_last <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) tail(x, 1) else NA_real_
}

#' Format a numerical annotation to a chosen significant precision
#' @param x Numeric scalar to format.
#' @param digits Number of significant digits.
#' @return Character scalar, using "undefined" for non-finite values.
s1_reconstruction_number <- function(x, digits = 3) {
  if (!is.finite(x)) return("undefined")
  formatC(x, digits = digits, format = "g")
}

#' Find padded plotting limits shared across a row of panels
#' @param values Numeric vector or nested list of plotted values.
#' @param nonnegative Logical; use zero as the lower limit.
#' @return Finite length-two axis limits including zero and all finite values.
s1_reconstruction_bounds <- function(values, nonnegative = FALSE) {
  x <- unlist(values)
  x <- x[is.finite(x)]
  if (!length(x)) stop("No finite values are available for a panel row.")
  bounds <- range(c(0, x))
  if (diff(bounds) == 0) bounds <- if (nonnegative) c(0, 1e-8) else c(-0.1, 0.1)
  padding <- diff(bounds) * 0.065
  bounds <- bounds + c(-padding, padding)
  if (nonnegative) bounds[1] <- 0
  bounds
}

#' Label an inverse-hyperbolic-sine axis in untransformed percentages
#' @param bounds Length-two limits in transformed asinh coordinates.
#' @return List of transformed tick positions and character labels for zero
#'   and signed powers of ten within the limits.
s1_reconstruction_asinh_ticks <- function(bounds) {
  max_power <- max(0, ceiling((max(abs(bounds)) - log(2))/log(10)))
  powers <- 10^seq(0, min(300, max_power))
  values <- c(-rev(powers), 0, powers)
  positions <- asinh(values)
  keep <- positions >= bounds[1] & positions <= bounds[2]
  list(at = positions[keep], labels = format(values[keep], scientific = FALSE, trim = TRUE))
}

#' Initialize a letter-sized plotting canvas in inch coordinates
#' @return Invisible NULL; sets graphics parameters and opens a new plot with
#'   coordinates spanning 8.5 by 11 inches.
s1_reconstruction_page_canvas <- function() {
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), oma = rep(0, 4),
      xaxs = "i", yaxs = "i", cex = 1, las = 1, family = "sans")
  plot.new()
  plot.window(xlim = c(0, 8.5), ylim = c(0, 11))
}

#' Wrap prose using rendered word widths on the current device
#' @param value Character scalar to wrap at whitespace.
#' @param width Available width in current plot coordinates.
#' @param cex Graphics character expansion factor.
#' @param font Graphics font code.
#' @return Character vector containing the wrapped lines.
s1_reconstruction_wrap <- function(value, width, cex = 1, font = 1) {
  words <- strsplit(value, "[[:space:]]+")[[1]]
  result <- character()
  line <- ""
  for (word in words) {
    candidate <- if (nzchar(line)) paste(line, word) else word
    if (nzchar(line) && strwidth(candidate, units = "user", cex = cex, font = font) > width) {
      result <- c(result, line)
      line <- word
    } else line <- candidate
  }
  c(result, line)
}

#' Draw wrapped prose and return the next vertical text position
#' @param value Character scalar containing the prose.
#' @param y Vertical center of the first line, in page coordinates.
#' @param x Horizontal position of the left edge.
#' @param width Maximum text width in page coordinates.
#' @param cex Graphics character expansion factor.
#' @param font Graphics font code.
#' @param leading Vertical distance between line centers.
#' @param after Additional vertical space following the paragraph.
#' @return Vertical position available for the next paragraph.
s1_reconstruction_text <- function(value, y, x = 0.68, width = 7.12, cex = 1.04,
                         font = 1, leading = 0.210, after = 0.08) {
  lines <- s1_reconstruction_wrap(value, width = width, cex = cex, font = font)
  for (j in seq_along(lines))
    text(x, y - (j - 1) * leading, lines[j], adj = c(0, 0.5), cex = cex, font = font)
  y - length(lines) * leading - after
}

#' Calculate rolling-incidence deviations for a baseline reconstruction
#' @param saved Figure S1 analysis data with reference and interval solutions.
#' @param id Contact-matrix index in the model.
#' @param method Reconstruction method: "interval" or "instantaneous".
#' @return Numeric vector of signed percentage deviations on the reference grid.
s1_reconstruction_reference_error <- function(saved, id, method = c("interval", "instantaneous")) {
  method <- match.arg(method)
  ref <- saved$references[[id]]
  reconstruction <- if (method == "interval") saved$intervals[[id]]$reconstruction_incidence else
    ref$reconstruction_incidence
  s1_reconstruction_rolling_error(ref$time, reconstruction, ref$cumulative_incidence,
                        saved$options$window)$error_percent
}

#' Draw wrapped prose containing plotmath symbols
#' @param value Character scalar containing words and double-braced symbol tokens.
#' @param y Vertical center of the first line, in page coordinates.
#' @param x Horizontal position of the left edge.
#' @param width Maximum text width in page coordinates.
#' @param cex Graphics character expansion factor.
#' @param font Graphics font code.
#' @param leading Vertical distance between line centers.
#' @param after Additional space following the paragraph.
#' @return Vertical position available for the next paragraph.
#' @details Tokens select mathematical labels such as betahat, gamma and W.
#'   Symbol-adjacent punctuation stays in the same wrapped word group.
s1_reconstruction_math_text <- function(value, y, x = 0.68, width = 7.12, cex = 1.00,
                              font = 1, leading = 0.190, after = 0.08) {
  symbols <- list(betahat = expression(hat(beta)(t)), scale = expression(hat(beta)/gamma),
    gamma = expression(gamma), mu = expression(mu), R0 = expression(R[0]),
    S = expression(S), I = expression(I), R = expression(R), X = expression(X), t = expression(t),
    a = expression(a(t)), B = expression(B[X](t)), C = expression(C[X](t)),
    W = expression(W), E = expression(E[paste(C, ",", W)](t)),
    mu_value = expression(mu == 1/80 ~ plain(yr)^{-1}),
    gamma_value = expression(gamma == 365/14 ~ plain(yr)^{-1}))
  match <- gregexpr("\\{\\{[A-Za-z0-9_]+\\}\\}|[^[:space:]{}]+", value, perl = TRUE)[[1]]
  sizes <- attr(match, "match.length")
  groups <- list()
  previous_end <- 0
  for (j in seq_along(match)) {
    token <- substr(value, match[j], match[j] + sizes[j] - 1)
    gap <- j > 1 && match[j] > previous_end + 1
    label <- token
    if (grepl("^\\{\\{", token)) {
      key <- sub("^\\{\\{(.*)\\}\\}$", "\\1", token)
      if (!key %in% names(symbols)) stop("Unknown mathematical text symbol: ", key)
      label <- symbols[[key]]
    }
    if (gap || !length(groups)) groups[[length(groups) + 1L]] <- list()
    last <- length(groups)
    groups[[last]][[length(groups[[last]]) + 1L]] <- label
    previous_end <- match[j] + sizes[j] - 1
  }
  space <- strwidth(" ", units = "user", cex = cex, font = font)
  line_width <- 0
  line <- 0
  for (group in groups) {
    widths <- vapply(group, strwidth, numeric(1), units = "user", cex = cex, font = font)
    gap <- if (line_width > 0) space else 0
    if (line_width > 0 && line_width + gap + sum(widths) > width) {
      line <- line + 1L
      line_width <- 0
      gap <- 0
    }
    cursor <- x + line_width + gap
    for (j in seq_along(group)) {
      label <- group[[j]]
      text(cursor, y - line*leading, label, adj = c(0, 0.5), cex = cex, font = font)
      cursor <- cursor + widths[j]
    }
    line_width <- line_width + gap + sum(widths)
  }
  y - (line + 1L)*leading - after
}

#' Draw the explanatory first page of the Figure S1 analysis
#' @param saved Figure S1 analysis data containing the model, options and results.
#' @return Invisible NULL; draws the model description, reconstruction comparison
#'   and rolling-incidence definition on the current graphics device.
s1_reconstruction_note_page <- function(saved) {
  m <- saved$model
  opts <- saved$options
  plain_text <- s1_reconstruction_text
  #' Apply the explanatory page's default prose spacing
  #' @param value Character scalar containing paragraph text.
  #' @param y Vertical center of its first line.
  #' @param ... Additional placement arguments passed to the prose renderer.
  #' @param cex Graphics character expansion factor.
  #' @param leading Vertical distance between line centers.
  #' @param after Space following the paragraph.
  #' @return Vertical position available for the next paragraph.
  s1_reconstruction_text <- function(value, y, ..., cex = 1.00, leading = 0.190, after = 0.08)
    plain_text(value, y, ..., cex = cex, leading = leading, after = after)
  s1_reconstruction_page_canvas()
  text(0.68, 10.35, "Figure S1: aggregate reconstruction and sensitivity",
       adj = c(0, 0.5), cex = 1.45, font = 2)
  y <- s1_reconstruction_text("Aggregate reconstruction", 9.85, cex = 1.11, font = 2)
  y <- s1_reconstruction_math_text(paste0("Summing the age-structured model equations gives SIR equations ",
    "with a trajectory-specific transmission coefficient {{betahat}}. Calculating this coefficient ",
    "from an age-structured solution reconstructs the aggregate dynamics of that same solution ",
    "exactly, apart from numerical error. Although the coefficient depends on the initial age-specific ",
    "{{S}}, {{I}} and {{R}} states, the sensitivity tests below show similar qualitative dynamics ",
    "across the tested perturbations of the initial immunity profile."), y)
  y <- s1_reconstruction_math_text(paste0("The five WAIFW matrices are calibrated to an unvaccinated age-structured ",
    "basic reproduction number {{R0}} of approximately 17. Row A plots {{scale}}: dividing the ",
    "reconstructed aggregate transmission rate by the recovery rate {{gamma}} gives a dimensionless ",
    "scale on which its magnitude can be compared with {{R0}}."), y, after = 0.16)
  y <- s1_reconstruction_text("Model and initial state", y, cex = 1.11, font = 2)
  y <- s1_reconstruction_math_text(paste0("The population is 500,000, with the age distribution specified for ",
    "Figure S1. Before introduction, the reference is very close to the disease-free equilibrium ",
    "under 95% effective immunization: each age class is 5% susceptible and 95% immune, with no ",
    "infectives and an approximately stationary population age profile. At time zero, coverage falls ",
    "to 20% and one individual in the age bin 4 2/3 to 5 years is transferred from {{R}} to {{I}}. ",
    "The mortality and recovery rates are {{mu_value}} ",
    "and {{gamma_value}}, respectively."), y, after = 0.16)
  y <- s1_reconstruction_text("Numerical reconstruction and immunity sensitivity", y, cex = 1.11, font = 2)
  id <- which(m$labels == "POLYMOD")
  finding <- if (length(id) == 1) {
    interval_end <- s1_reconstruction_finite_last(s1_reconstruction_reference_error(saved, id, "interval"))
    paste0(" At ", s1_reconstruction_number(opts$years), " years, the POLYMOD interval procedure differs ",
           "from reference cumulative incidence by ", s1_reconstruction_number(interval_end), "%.")
  } else ""
  y <- s1_reconstruction_text(paste0("Page 2 checks numerical reconstruction: the reference age-structured ",
    "solution is compared with interval-based and instantaneous aggregate reconstructions. ",
    "The interval procedure uses interval-mean coefficients at right endpoints with linear ",
    "interpolation; its reconstruction is initialized at the first positive output time. ",
    "The instantaneous reconstruction is integrated together with its coefficient source.", finding), y)
  y <- s1_reconstruction_math_text(paste0("Pages 3 and 4 examine sensitivity to the initial age-specific immunity profile. Susceptible ",
    "age weights are tilted toward younger or older ages, with each relative change bounded ",
    "by 1% or 5%. Recovered individuals compensate within each age bin. Every age-bin ",
    "population, the aggregate initial {{S}}, {{I}} and {{R}} totals, and the infectious seed are the same ",
    "in all comparisons. The perturbed source supplies {{betahat}}, and its homogeneous reconstruction ",
    "is compared with the reference using the same initial aggregate state. ",
    "These are illustrative sensitivity tests, not worst-case bounds."), y, after = 0.16)
  y <- s1_reconstruction_text("Row C: rolling-incidence deviation", y, cex = 1.11, font = 2)
  y <- s1_reconstruction_math_text(paste0("Pointwise prevalence differences can exaggerate discrepancies caused by small ",
    "phase shifts of otherwise similar outbreaks. To compare incidence burden with less sensitivity ",
    "to timing, use a rolling window of length {{W}}, chosen here to be ", s1_reconstruction_number(opts$window),
    " years. Let {{C}} denote cumulative incidence for trajectory {{X}}, with {{t}} in years."), y,
    after = 0.14)
  text(4.25, y, expression(a(t) == plain(max) * group("(", list(0, t - W), ")") ~ "," ~
    B[X](t) == C[X](t) - C[X](a(t))), cex = 1.06)
  y <- y - 0.44
  text(4.25, y, expression(E[paste(C, ",", W)](t) == 100 ~
    frac(B[plain(recon)](t) - B[plain(ref)](t), B[plain(ref)](t))), cex = 1.10)
  y <- y - 0.43
  y <- s1_reconstruction_math_text(paste0("A positive {{E}} means more infections in the reconstruction. For {{t}} less than {{W}}, ",
    "the window is from time zero to {{t}}; the percentage at time zero is undefined."), y)
  y <- s1_reconstruction_text(paste0("The measure is less phase-sensitive, not phase-invariant: outbreaks crossing window ",
    "boundaries and small reference burdens can give large percentages. Pages 3 and 4 use an asinh ",
    "scale (unit 1%); ticks report actual percentages, with no clipping or denominator floor. ",
    "Recent burden agreement need not imply agreement in outbreak timing or age-specific states."), y)
  if (y < 0.65) stop("The explanatory page text extends into its footer.")
  text(7.82, 0.34, "1 / 4", adj = c(1, 0.5), cex = 0.82, col = "#555555")
}

#' Assemble line styles and labels for a comparison page
#' @param saved Figure S1 analysis data containing immunity-perturbation records.
#' @param baseline Logical; select the numerical-reconstruction comparison.
#' @return List of curve labels, colors, line types and widths, together with
#'   the reference curve style.
s1_reconstruction_styles <- function(saved, baseline) {
  if (baseline) {
    settings <- s1_reconstruction_baseline_settings()
    curves <- settings[c("interval", "instantaneous")]
    return(list(labels = c("Interval reconstruction", "Instantaneous reconstruction"),
      colors = vapply(curves, `[[`, character(1), "col"),
      types = vapply(curves, `[[`, character(1), "lty"),
      widths = vapply(curves, `[[`, numeric(1), "lwd"), reference = settings$reference))
  }
  keys <- vapply(saved$variants, `[[`, character(1), "key")
  palette <- c(younger_1 = "#148A82", older_1 = "#A85F21",
               younger_5 = "#1264A3", older_5 = "#9F3D78")
  types <- c(younger_1 = 2, older_1 = 3, younger_5 = 1, older_5 = 4)
  list(labels = vapply(saved$variants, `[[`, character(1), "label"),
       colors = unname(palette[keys]), types = unname(types[keys]), widths = rep(1.15, length(keys)),
       reference = list(col = "#111111", lty = 1, lwd = 1.7))
}

#' Draw a page legend using the selected reconstruction styles
#' @param styles Line-style list returned by s1_reconstruction_styles.
#' @param baseline Logical; use the three-entry baseline legend layout.
#' @return Invisible NULL; draws line samples and labels on the page canvas.
s1_reconstruction_legend <- function(styles, baseline) {
  labels <- c("Age-structured reference", styles$labels)
  colors <- c(styles$reference$col, styles$colors)
  types <- c(styles$reference$lty, styles$types)
  widths <- c(styles$reference$lwd, styles$widths)
  x <- if (baseline) c(0.75, 3.18, 5.52) else c(0.75, 3.18, 5.52, 3.18, 5.52)
  y <- if (baseline) rep(9.89, 3) else c(9.96, 9.96, 9.96, 9.72, 9.72)
  for (j in seq_along(labels)) {
    segments(x[j], y[j], x[j] + 0.30, y[j], col = colors[j], lty = types[j], lwd = widths[j])
    text(x[j] + 0.37, y[j], labels[j], adj = c(0, 0.5), cex = 0.79)
  }
}

#' Match transmission coefficients to observation times
#' @param source Solution list with time and bh vectors.
#' @return Time vector aligned with bh, omitting time zero when coefficients
#'   describe the intervals ending at subsequent observation times.
s1_reconstruction_coefficient_time <- function(source) {
  if (length(source$time) == length(source$bh)) return(source$time)
  if (length(source$time) == length(source$bh) + 1L) return(source$time[-1])
  stop("Coefficient and time grids have incompatible lengths.")
}

#' Draw a three-row, five-matrix reconstruction comparison
#' @param saved Figure S1 analysis data with reference and perturbed solutions.
#' @param page Page number: 2 for baseline reconstruction, 3 for short-time
#'   immunity sensitivity, or 4 for long-time immunity sensitivity.
#' @return Invisible NULL; draws transmission scales, prevalence and
#'   rolling-incidence deviations with shared row limits.
s1_reconstruction_plot_page <- function(saved, page) {
  m <- saved$model
  opts <- saved$options
  baseline <- page == 2L
  long <- page == 4L
  refs <- if (long) saved$long_references else saved$references
  donors <- if (long) saved$long_donors else saved$donors
  styles <- s1_reconstruction_styles(saved, baseline)
  #' Collect reconstructed series and incidence deviations for one contact matrix
  #' @param id Contact-matrix index in the model.
  #' @return List of source solution records and rolling-deviation vectors.
  curves <- lapply(m$order, function(id) {
    ref <- refs[[id]]
    sources <- if (baseline) list(saved$intervals[[id]], ref) else
      #' Select the current contact matrix's solution for one perturbation
      #' @param v Immunity-perturbation record containing its key.
      #' @return Source solution for that perturbation and contact matrix.
      lapply(saved$variants, function(v) donors[[v$key]][[id]])
    #' Compare one source reconstruction with the current reference burden
    #' @param source Source solution with reconstructed cumulative incidence.
    #' @return Numeric vector of rolling-incidence deviations in percent.
    list(sources = sources, errors = lapply(sources, function(source)
      s1_reconstruction_rolling_error(ref$time, source$reconstruction_incidence,
                            ref$cumulative_incidence, opts$window)$error_percent))
  })
  limits <- list(
    #' Extract the reference dimensionless transmission scale
    #' @param x Reference trajectory containing beta-hat values.
    #' @return Numeric beta-hat/gamma vector for the shared transmission axis.
    s1_reconstruction_bounds(c(lapply(refs[m$order], function(x) x$bh/m$gamma),
      #' Collect reconstructed transmission scales for one contact matrix
      #' @param x Per-matrix curve record containing source trajectories.
      #' @return List of beta-hat/gamma vectors for the shared transmission axis.
      lapply(curves, function(x)
        #' Extract a reconstructed dimensionless transmission scale
        #' @param y Source trajectory containing beta-hat values.
        #' @return Numeric beta-hat/gamma vector.
        lapply(x$sources, function(y) y$bh/m$gamma))), TRUE),
    #' Extract reference infectious prevalence
    #' @param x Reference trajectory containing log infectious proportions.
    #' @return Numeric infectious proportions for the shared prevalence axis.
    s1_reconstruction_bounds(c(lapply(refs[m$order], function(x) exp(x$logI)),
      #' Collect reconstructed prevalence curves for one contact matrix
      #' @param x Per-matrix curve record containing source trajectories.
      #' @return List of infectious-proportion vectors for the shared axis.
      lapply(curves, function(x)
        #' Extract reconstructed infectious prevalence
        #' @param y Source trajectory containing reconstructed log prevalence.
        #' @return Numeric reconstructed infectious proportions.
        lapply(x$sources, function(y) exp(y$reconstruction_logI)))), TRUE),
    #' Collect displayed incidence deviations for one contact matrix
    #' @param x Per-matrix curve record containing percentage-error vectors.
    #' @return List of untransformed baseline or asinh sensitivity deviations.
    s1_reconstruction_bounds(lapply(curves, function(x)
      #' Transform one rolling-incidence deviation curve for display
      #' @param error Numeric vector of signed percentage deviations.
      #' @return Unchanged baseline percentages or their asinh transformation.
      lapply(x$errors, function(error) if (baseline) error else asinh(error)))))
  titles <- c("", "Baseline: numerical reconstruction, years 0-10",
              "Immunity sensitivity, years 0-10", "Immunity sensitivity, years 0-50")
  if (opts$years != 10 || opts$long_years != 50) {
    titles[2] <- paste0("Baseline: numerical reconstruction, years 0-", opts$years)
    titles[3] <- paste0("Immunity sensitivity, years 0-", opts$years)
    titles[4] <- paste0("Immunity sensitivity, years 0-", opts$long_years)
  }
  s1_reconstruction_page_canvas()
  text(0.68, 10.55, titles[page], adj = c(0, 0.5), cex = 1.25, font = 2)
  subtitle <- if (baseline) "Identical initial age-specific states; approximation error only" else
    "Only initial S/R allocation varies; age-bin populations and infectious seed remain fixed"
  text(0.68, 10.24, subtitle, adj = c(0, 0.5), cex = 0.88)
  s1_reconstruction_legend(styles, baseline)
  left <- 0.115
  right <- 0.985
  top <- 0.830
  bottom <- 0.150
  column_width <- (right - left)/5
  row_height <- (top - bottom)/3
  for (row in 1:3) for (k in seq_along(m$order)) {
    id <- m$order[k]
    ref <- refs[[id]]
    panel <- curves[[k]]
    par(fig = c(left + (k - 1)*column_width, left + k*column_width,
                top - row*row_height, top - (row - 1)*row_height),
        mar = c(2.25, 2.45, 2.0, 0.20), new = TRUE, mgp = c(1.7, 0.48, 0),
        tcl = -0.16, cex = 1, las = 1, xaxs = "i", yaxs = "i")
    xrange <- c(min(ref$time), if (long) opts$long_years else opts$years)
    plot(NA, xlim = xrange, ylim = limits[[row]], xlab = "", ylab = "",
         axes = FALSE, main = "")
    ticks <- sort(unique(c(pretty(xrange, n = if (long) 4 else 3), xrange)))
    ticks <- ticks[ticks >= xrange[1] & ticks <= xrange[2]]
    axis(1, at = ticks, cex.axis = 0.72)
    if (row == 3 && !baseline) {
      ordinate_ticks <- s1_reconstruction_asinh_ticks(limits[[row]])
      axis(2, at = ordinate_ticks$at, labels = ordinate_ticks$labels, cex.axis = 0.64)
    } else axis(2, cex.axis = 0.68)
    box(col = "#555555", lwd = 0.6)
    if (row == 1) {
      if (baseline) {
        source <- panel$sources[[1]]
        lines(s1_reconstruction_coefficient_time(source), source$bh/m$gamma,
              col = styles$colors[1], lty = styles$types[1], lwd = styles$widths[1])
        lines(ref$time, ref$bh/m$gamma, col = styles$reference$col,
              lty = styles$reference$lty, lwd = styles$reference$lwd)
        source <- panel$sources[[2]]
        lines(s1_reconstruction_coefficient_time(source), source$bh/m$gamma,
              col = styles$colors[2], lty = styles$types[2], lwd = styles$widths[2])
      } else {
        lines(ref$time, ref$bh/m$gamma, col = "#111111", lwd = 1.7)
        for (j in seq_along(panel$sources)) {
          source <- panel$sources[[j]]
          lines(s1_reconstruction_coefficient_time(source), source$bh/m$gamma,
                col = styles$colors[j], lty = styles$types[j], lwd = styles$widths[j])
        }
      }
      mtext(m$labels[id], side = 3, line = 0.6, font = 2, cex = 0.90)
    } else if (row == 2) {
      if (baseline) {
        lines(ref$time, exp(panel$sources[[1]]$reconstruction_logI),
              col = styles$colors[1], lty = styles$types[1], lwd = styles$widths[1])
        lines(ref$time, exp(ref$logI), col = styles$reference$col,
              lty = styles$reference$lty, lwd = styles$reference$lwd)
        lines(ref$time, exp(panel$sources[[2]]$reconstruction_logI),
              col = styles$colors[2], lty = styles$types[2], lwd = styles$widths[2])
      } else {
        lines(ref$time, exp(ref$logI), col = "#111111", lwd = 1.7)
        for (j in seq_along(panel$sources))
          lines(ref$time, exp(panel$sources[[j]]$reconstruction_logI),
                col = styles$colors[j], lty = styles$types[j], lwd = styles$widths[j])
      }
    } else {
      if (baseline) {
        lines(ref$time, panel$errors[[1]], col = styles$colors[1],
              lty = styles$types[1], lwd = styles$widths[1])
        abline(h = 0, col = styles$reference$col,
               lty = styles$reference$lty, lwd = styles$reference$lwd)
        lines(ref$time, panel$errors[[2]], col = styles$colors[2],
              lty = styles$types[2], lwd = styles$widths[2])
      } else {
        abline(h = 0, col = "#BBBBBB", lwd = 0.7)
        for (j in seq_along(panel$errors))
          lines(ref$time, asinh(panel$errors[[j]]), col = styles$colors[j],
                lty = styles$types[j], lwd = styles$widths[j])
      }
      end_error <- max(abs(vapply(panel$errors, s1_reconstruction_finite_last, numeric(1))), na.rm = TRUE)
      mtext(paste0("end max |deviation| ", s1_reconstruction_number(end_error), "%"),
            side = 3, line = 0.35, cex = 0.60)
    }
  }
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE,
      xaxs = "i", yaxs = "i", cex = 1, las = 1)
  plot(NA, xlim = c(0, 8.5), ylim = c(0, 11), axes = FALSE, xlab = "", ylab = "")
  centers <- (top - (seq_len(3) - 0.5)*row_height)*11
  text(0.16, centers, c("A", "B", "C"), font = 2, cex = 1.15)
  text(0.51, centers[1], expression(hat(beta)/gamma), srt = 90, cex = 1.00)
  text(0.51, centers[2], "Proportion infected", srt = 90, cex = 0.94)
  text(0.51, centers[3], "Rolling incidence deviation (%)", srt = 90, cex = 0.89)
  text(4.8, 1.49, "Years since immunization decline", cex = 0.92)
  notes <- if (baseline) c(
    "Drawing order in A/B/C: interval reconstruction underneath, reference in the middle, instantaneous reconstruction on top.",
    "Interval means are linearly interpolated at right endpoints; reconstruction starts at the first positive output time.") else c(
    "A: coefficient from each perturbed age-structured source. B/C: its aggregate reconstruction vs the original reference.",
    "Each susceptible age-weight change is bounded by 1% or 5%; recovered compensation preserves every age-bin total.")
  notes <- c(notes,
    paste0("C: percentage difference in infections over [max(0, t - ", opts$window,
           "), t]; time zero undefined. Less phase-sensitive, not phase-invariant."),
    if (baseline) "The reference denominator is the burden in that same window. Shared row scales within each page; scales differ between pages." else
      "C uses an asinh scale (unit 1%); ticks report actual percentages. No clipping or denominator floor.")
  y <- 1.10
  for (note in notes) y <- s1_reconstruction_text(note, y, x = 0.68, width = 7.15,
    cex = 0.74, leading = 0.145, after = 0.035)
  if (y < 0.22) stop("Plot captions extend into the page footer.")
  text(7.82, 0.18, paste0(page, " / 4"), adj = c(1, 0.5), cex = 0.79, col = "#555555")
}

#' Write the four-page aggregate-reconstruction diagnostic PDF
#' @param saved Validated Figure S1 analysis data.
#' @param file Path for the PDF graphics device.
#' @return The output path invisibly, after closing the letter-sized PDF device.
s1_reconstruction_draw <- function(saved, file) {
  pdf(file, width = 8.5, height = 11, pointsize = 10, useDingbats = FALSE,
      title = "Figure S1: aggregate reconstruction and sensitivity")
  on.exit(dev.off(), add = TRUE)
  s1_reconstruction_note_page(saved)
  for (page in 2:4) s1_reconstruction_plot_page(saved, page)
  invisible(file)
}
