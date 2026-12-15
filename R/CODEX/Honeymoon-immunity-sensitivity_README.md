# Honeymoon-time sensitivity and analytical bounds

`Honeymoon-immunity-sensitivity_CODEX.R` produces a three-page PDF and numerical tables for four younger/older susceptibility tilts at relative limits of 1% and 5%, using the model inputs and initial profiles from `FigureS1-further-analysis.pdf`.

Page 1 shows threshold-region curves. Page 2 gives signed percentage timing deviations and analytical bounds; page 3 gives day-scale plots. In both summaries, the top row uses continuous times and bounds, and the bottom row uses first weekly exceedances and weekly bounds. Continuous whiskers are solid and weekly whiskers dashed. One whisker applies to both younger and older profiles at the specified perturbation amplitude; it is not a pair of overlapping intervals.

## Results

All 20 perturbed cases satisfy both the continuous and weekly total-preserving analytical timing brackets. Signed percentage changes in continuous honeymoon time are:

| WAIFW | 1% younger / older (%) | 5% younger / older (%) |
| --- | ---: | ---: |
| Flat | 0 / 0 | 0 / 0 |
| POLYMOD | -2.09 / +2.02 | -11.33 / +9.42 |
| Diagonal | -0.54 / +0.51 | -3.14 / +2.26 |
| Peak age 5 | -1.05 / +1.01 | -5.74 / +4.70 |
| Peak age 10 | -0.52 / +0.50 | -2.86 / +2.31 |

Percentage deviation is 100(T_pert-T_ref)/T_ref. Each continuous/weekly calculation uses its own reference time and its own bounds. The largest absolute weekly deviations are 2.63% for the 1% profiles and 11.84% for the 5% profiles; grid rounding explains why these differ slightly from the continuous percentages. These quantify sensitivity to a changed initial profile, not numerical integration error.

Continuous-time changes in days relative to the same contact matrix's reference are:

| WAIFW | Reference time (years) | 1% younger / older (days) | 5% younger / older (days) |
| --- | ---: | ---: | ---: |
| Flat | 0.94676 | 0 / 0 | 0 / 0 |
| POLYMOD | 1.45055 | -11.07 / +10.67 | -59.96 / +49.87 |
| Diagonal | 1.46866 | -2.90 / +2.72 | -16.81 / +12.14 |
| Peak age 5 | 1.99029 | -7.62 / +7.32 | -41.72 / +34.14 |
| Peak age 10 | 5.91964 | -11.23 / +10.77 | -61.89 / +49.93 |

A negative shift means a shorter honeymoon. Day units use 365 days/year. These are the four specified illustrative profiles, not a worst-case search over all immunity distributions. The plotted bounds impose both the relative initial susceptibility limit and preservation of its total. Flat has an exact zero-width bound. The other intervals are tighter than componentwise-only brackets but remain conservative, not necessarily sharp attainable extrema.

The first weekly exceedances occur between zero and one output week after the continuous crossings; the largest delay here is 6.990 days. One output week is 1/52 year, or approximately 7.019 days, not exactly seven days.

## Run and redraw

From the repository root:

```tcsh
Rscript R/CODEX/Honeymoon-immunity-sensitivity_CODEX.R
```

On macOS, `open diagnostics/Honeymoon-immunity-sensitivity.pdf` opens the PDF.

The Figure S1 cache `diagnostics/FigureS1-further-analysis-plot-data.rds` must exist and match its source hashes. To generate it, run `Rscript R/CODEX/FigureS1-further-analysis_CODEX.R` as described in [FigureS1-further-analysis_README.md](FigureS1-further-analysis_README.md). The sensitivity calculation requires the R package `expm`; plots use base R graphics.

To repeat this calculation, replacing its five primary outputs and completed-timing receipt:

```tcsh
Rscript R/CODEX/Honeymoon-immunity-sensitivity_CODEX.R --force
```

To redraw from its saved numerical calculation:

```tcsh
Rscript R/CODEX/Honeymoon-immunity-sensitivity_CODEX.R --plots-only --force
```

The line styles are set at the top of `R/CODEX/Honeymoon-immunity-sensitivity-plots_CODEX.R`. Numerical-source and input-cache hashes must still match for a redraw, including the constraint-aware calculations in `R/CODEX/Honeymoon-immunity-sensitivity-mass-bounds_CODEX.R`. Plotting-source changes do not invalidate the numerical cache.

## Initial states and definition

The calculation uses the same model, WAIFWs, transmission scalars, and reference/four perturbed susceptible profiles as the Figure S1 analysis. It retains the population age distribution, mortality 1/80 per year, recovery 365/14 per year, and coverage decline from 95% to 20%. No contact matrix or initial population is recalibrated.

The 1% and 5% values bound the relative change in each age-bin susceptible share. Younger/older tilts preserve total susceptibility, while recovered shares compensate in the same bin. Each initial age-bin population remains unchanged. For the infection-free honeymoon calculation, the infectious seed is returned to recovered individuals; susceptibility is unchanged. The endpoint is the effective-reproduction-number threshold, with no infectives present.

The weekly time is the first sample at which the next-generation spectral radius strictly exceeds one, on the grid t = 0, 1/52, 2/52, ... years. The continuous time is the infimum of times with the same strict exceedance. At a persistent upward crossing this equals the threshold-root time, even though the spectral radius equals one at the root itself.

## Analytical brackets

Let s be susceptible proportions normalized by total population. If each initial perturbed value lies between (1-epsilon)s and (1+epsilon)s, positivity of the infection-free susceptible dynamics and next-generation operator gives

$$
(1-\epsilon)R_{\mathrm{eff,ref}}(t)
\le R_{\mathrm{eff,pert}}(t)
\le (1+\epsilon)R_{\mathrm{eff,ref}}(t).
$$

Write T_ref(q) for the first reference exceedance of q. With q_minus = 1/(1+epsilon) and q_plus = 1/(1-epsilon),

$$
T_{\mathrm{ref}}(q_-)\le T_{\mathrm{pert}}(1)
\le T_{\mathrm{ref}}(q_+).
$$

The same statement holds when all three times use the weekly grid. These componentwise-only bounds are recorded in the CSV's `generic_...` columns for comparison; the plotted whiskers also impose preservation of total susceptibility.

The total-preserving bounds impose sum(delta_s0)=0. For any linear coefficient vector c, the sharp support of that constrained initial perturbation set is

$$
H_\epsilon(c)=\epsilon\min_\lambda\sum_a s_{0,a}|c_a-\lambda|.
$$

The minimizing lambda is a weighted median of the coefficients, with weights s0. Let P=exp(Lt), B=Theta V^-1, and u be a positive left Perron vector of the reference NGM. For each column j, form c_j=P^T(u multiplied componentwise by B_column_j)/u_j. The perturbed weighted column sum differs from its reference by at most H_epsilon(c_j). Minimum/maximum weighted column sums bound the spectral radius, giving the reference radius plus or minus max_j H_epsilon(c_j). A positive-vector fallback with actual unequal reference column sums is available if a positive Perron vector is unavailable. Intersection with the multiplicative bounds prevents any worsening.

For Flat, u can be all ones, each c_j is constant across ages, and its zero-sum support vanishes. The spectral envelopes and both timing bounds therefore collapse exactly to the reference. The median support is sharp for a linear functional, but separate columns need not attain their extrema for the same perturbation, so the general spectral bounds need not be sharp.

The upper spectral envelope supplies a lower timing bound; the lower spectral envelope supplies an upper timing bound. Continuous endpoints and weekly endpoints are calculated separately. Continuous points use continuous bounds, and weekly points use weekly bounds.

## Numerical method and verification

All five susceptible profiles evolve under the same linear system ds/dt = Ls+b. Matrix exponentials give the exact linear-system formula, evaluated in floating-point arithmetic. Common propagators advance the weekly grid; direct exponentials evaluate continuous roots. With V = gamma I-L, each next-generation matrix is diag(s) Theta V^-1, matching `get_Rt` in [0_helper-functions.R](../0_helper-functions.R).

The reference and both younger profiles have a nonnegative initial derivative. Positivity then certifies componentwise monotonicity for those entire susceptible paths. This certificate does not hold for the older profiles, so the calculation does not simply assume their first sampled bracket contains the first continuous crossing. It numerically evaluates analytical interval enclosures to exclude earlier excursions: for an interval of length h starting at s(a), define H(h) = integral from 0 to h of exp(Lu) du and g(a) = Ls(a)+b. Every susceptible state in that interval is bounded above by s(a)+H(h)g(a)_+. A subcritical spectral radius for this upper profile excludes any earlier exceedance in the interval; unresolved intervals are subdivided.

The root tolerance is 1e-10 years, with a separate 1e-7-year first-event exclusion resolution. Small upward sign changes around the root and all subsequent weekly samples through year 20 are checked. These are numerical evaluations of analytical enclosures, not a formal interval-arithmetic proof. Refined root searches and independent daily/weekly propagations are compared.

For the total-preserving universal lower timing bound, earlier excursions are also excluded for every profile in the box-plus-zero-sum set. At an interval's left endpoint, rows of LP map initial uncertainty into derivative uncertainty; their weighted-median support gives an upper derivative vector. Propagating its positive part with H(h) bounds the time increment. The weighted-column support then bounds the spectral radius for all admissible profiles throughout the interval. The monotone-reference certificate is explicitly checked before using the componentwise-only multiplicative bound as an additional interval bound.

The displayed continuous limits are expanded outward by the 1e-7-year first-event resolution and intersected with the componentwise-only bracket; raw spectral-envelope roots and the padding are recorded in the CSV. Exact Flat limits are not padded. This tiny numerical allowance is much smaller than a day or the plotting precision. Verification uses floating-point evaluations of analytical enclosures, not formal interval arithmetic.

The recorded checks cover agreement with the model's NGM helper, nonnegative states, preserved population ages and susceptibility totals, componentwise susceptibility and spectral envelopes, timing bounds, the scalar susceptible solution, Flat invariance and its homogeneous closed-form time, zero-sum support examples, and nesting of the total-preserving brackets. Full tolerances and residuals are saved in the checks table.

## Outputs

The outputs are:

- `diagnostics/Honeymoon-immunity-sensitivity.pdf`: threshold curves, percentage deviations, and day shifts, with separate continuous/weekly bounds.
- `diagnostics/Honeymoon-immunity-sensitivity-times.csv`: all 20 cases, both absolute times, reference times, total-preserving and componentwise-only bounds, percentage/day shifts and bounds, raw continuous envelope roots, padding, and weekly delays.
- `diagnostics/Honeymoon-immunity-sensitivity-curves.csv`: plotted spectral-radius curves.
- `diagnostics/Honeymoon-immunity-sensitivity-checks.csv`: numerical verification residuals and tolerances.
- `diagnostics/Honeymoon-immunity-sensitivity-plot-data.rds`: saved model, profiles, event details, data, and provenance for redraw.
- `diagnostics/Honeymoon-immunity-sensitivity-timing.rds`: complete generation timing, including final cache writing and output copies; preserved during redraws.

Files are written to a temporary directory before copying to these output paths. Existing outputs require `--force` to be replaced.
