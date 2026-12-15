# Figure S1 aggregate reconstruction

`FigureS1-further-analysis_CODEX.R` creates a four-page, 8.5-by-11-inch portrait PDF examining aggregate reconstruction and sensitivity to initial age-specific immunity. Model and reconstruction functions are defined in [FigureS1-further-analysis-helpers_CODEX.R](FigureS1-further-analysis-helpers_CODEX.R).

| Page | Contents |
| --- | --- |
| 1 | Interpretation, model assumptions, reconstruction methods, and incidence-window definition |
| 2 | Reference trajectory and interval/instantaneous aggregate reconstructions, years 0-10 |
| 3 | Four initial-immunity perturbations with population ages and infectious seed unchanged, years 0-10 |
| 4 | The same four perturbations, years 0-50 |

Inline mathematical quantities and the rolling-incidence equations are typeset with R's plotmath expressions, including the hatted transmission coefficient, recovery and mortality symbols, and subscripted reproduction number. No separate LaTeX compiler is required.

The interpretation distinguishes exact reconstruction of a specified trajectory from the similar qualitative dynamics observed across the tested initial-immunity perturbations. The initial reference is close to the disease-free equilibrium under 95% immunization, before the infectious seed and the decline to 20% coverage. Row A uses recovery-rate scaling to make the reconstructed transmission rate dimensionless and comparable in magnitude with R0. Row C is motivated by sensitivity of pointwise prevalence differences to small phase shifts; its notation uses a window W, chosen to be ten years here.

All three figure pages have five WAIFW columns, in the order Flat, POLYMOD, Diagonal, Peak age 5, Peak age 10. Rows show the instantaneous aggregate coefficient divided by recovery, infected proportion, and signed ten-year rolling-incidence deviation. Axis ranges are shared within a row on each page, but may differ across pages. Baseline curves layer a thick solid red interval reconstruction underneath the black reference, with a narrower solid gold-yellow instantaneous reconstruction on top. Sensitivity row C uses asinh scaling with a unit of one percentage point and tick labels reporting actual percentages; baseline row C is linear. No values are clipped or denominators floored. This transformation prevents very large early ratios from hiding all other differences.

## Files needed to reproduce the document

The five scripts are in `R/CODEX/`:

- [cache-timing_CODEX.R](cache-timing_CODEX.R): elapsed-time measurements and saved timing records.
- [S1-model-helpers_CODEX.R](S1-model-helpers_CODEX.R): model inputs and reference initial state.
- [FigureS1-further-analysis-helpers_CODEX.R](FigureS1-further-analysis-helpers_CODEX.R): endemic reference states, numerical solvers, reconstruction, and age-weight perturbation functions.
- [FigureS1-further-analysis_CODEX.R](FigureS1-further-analysis_CODEX.R): aggregate-reconstruction analysis driver.
- [FigureS1-further-analysis-plots_CODEX.R](FigureS1-further-analysis-plots_CODEX.R): document text and plotting functions.

The required inputs are:

- [0_helper-functions.R](../0_helper-functions.R), in `R/`.
- [0_SIR-age-functions.R](../0_SIR-age-functions.R), in `R/`.
- [polymodRaw.csv](../../data/polymodRaw.csv), in `data/`.

R packages `deSolve`, `KernSmooth`, and `nleqslv` must be installed. Figures use base R graphics. The driver creates `diagnostics/` if needed and generates its numerical cache when run.

## Run and redraw

From the repository root:

```tcsh
Rscript R/CODEX/FigureS1-further-analysis_CODEX.R
```

On macOS, `open diagnostics/FigureS1-further-analysis.pdf` opens the PDF.

To repeat the numerical calculation and replace its outputs:

```tcsh
Rscript R/CODEX/FigureS1-further-analysis_CODEX.R --force
```

To redraw from saved numerical data:

```tcsh
Rscript R/CODEX/FigureS1-further-analysis_CODEX.R --plots-only --force
```

The saved-data schema, numerical options, and hashes of the numerical driver, reconstruction helper, timing helper, model helpers, and POLYMOD input must match before redraw. Plot-only changes in `FigureS1-further-analysis-plots_CODEX.R` do not invalidate the numerical cache. Cached redraw repeats algebraic/rolling-window checks, not numerical integration or fresh derivative comparisons. Model-source or numerical-option changes require a fresh calculation.

## Page 2 line settings

Edit `s1_reconstruction_baseline_style` at the very top of `R/CODEX/FigureS1-further-analysis-plots_CODEX.R`. Each of the three entries has independently adjustable `lty`, `lwd` and `col`:

```r
s1_reconstruction_baseline_style <- list(
  interval = list(lty = 1, lwd = 4.8, col = "#E34A33"),
  reference = list(lty = 1, lwd = 3.0, col = "#111111"),
  instantaneous = list(lty = 1, lwd = 1.2, col = "#FFD54F")
)
```

These settings control all three page-2 rows and their legend. Drawing order is interval, reference, instantaneous. The default widths leave red outer edges and black middle edges visible when the solid gold center coincides with them. Pages 3-4 use independent sensitivity styles.

Use R line-type codes `1` for solid, `2` for dashed, `3` for dotted, or standard line-type names; `lwd` is a positive line-width multiplier and `col` accepts an R color name or hexadecimal color. After editing, run the `--plots-only --force` command above; no numerical reintegration is needed. The PDF caption describes layer order without hardcoding colors or line types, so it remains accurate after these edits.

The packages needed for numerical generation are `deSolve`, `KernSmooth`, and `nleqslv`; figures use base R graphics. Options `--dt`, `--long-dt`, `--long-hmax`, `--rtol`, and `--atol` allow refinement. Time horizons and the ten-year window are fixed for this four-page document. The default output is `diagnostics/FigureS1-further-analysis.pdf`. `--output=diagnostics/FigureS1-further-analysis-NAME.pdf` allows a named variant using letters, digits, hyphens, or underscores; output names outside that naming pattern or the diagnostics directory are rejected. Without `--force`, existing outputs are not replaced.

## Model and immunity perturbations

The model uses weekly-discrete stable initial population age proportions, five WAIFW matrices rescaled to unvaccinated age-structured R0 approximately 17, population 500,000, recovery rate 365/14 per year, mortality 1/80 per year at every age, and an effective immunization decline from 95% to 20%. Initial totals are S=25,000, I=1, R=474,999. The single infectious seed is in the age bin ending at five years (4 2/3 to 5), transferred from recovered individuals.

The population age profile is identical between scenarios, not frozen in time: aging, births, and deaths continue in every simulation. Because the demographic equations are independent of infection status with the same mortality rate in all compartments, matching each initial age-bin population gives the same demographic age trajectory in every case. The weekly-discrete initial demographic profile differs slightly from the continuous-ODE demographic equilibrium.

For normalized reference susceptible age weights w, use a profile g equal to age-bin midpoint (older tilt) or its negative (younger tilt), and set

$$
h_a=\frac{g_a-\sum_b w_bg_b}
{\max_{b:w_b>0}|g_b-\sum_c w_cg_c|},\qquad
S'_a=S_a(1+\epsilon h_a),\quad
I'_a=I_a,\quad R'_a=R_a+S_a-S'_a.
$$

The two percentages are epsilon=0.01 and 0.05. Each susceptible age weight changes by at most the stated percentage relative to its reference value; this is not moving 1% or 5% of the whole population. Recovered changes compensate in the same age bin. Every initial age-bin population and each aggregate initial compartment total are unchanged, and every state remains nonnegative. These younger/older directions are illustrative tests, not a worst-case bound over all immunity profiles.

Each instantaneous reconstruction uses a coefficient extracted from its specified source trajectory. With matching aggregate initial states and common demographic/recovery rates, it equals that source's own aggregate trajectory up to numerical tolerance. Page 2 therefore tests numerical reconstruction, not general homogeneous predictive equivalence. Pages 3-4 compare differently initialized immunity profiles at identical population ages: row C is an initial-status sensitivity discrepancy, not a solver-error measure.

## Rolling incidence definition

Let C be incidence integrated from time zero by the ODE, let W be the window length (chosen as ten years here), and define a(t)=max(0,t-W). For each trajectory,

$$
B(t)=C(t)-C(a(t)),\qquad
E_{C,W}(t)=100\frac{B_{\mathrm{recon}}(t)-B_{\mathrm{ref}}(t)}{B_{\mathrm{ref}}(t)}.
$$

A positive percentage means more infections than the reference over the same window. Before year ten the window is [0,t], explicitly described on the pages; time zero is undefined and omitted. A zero reference window burden gives an undefined value, without a denominator floor. Very small reference burdens can give large percentages. This metric is less phase-sensitive than pointwise prevalence error, not phase-invariant: an outbreak crossing a window boundary can matter.

The metric avoids an ever-growing historical denominator. Early burden offsets eventually leave the window, while persistent differences in average recent incidence remain visible. Agreement in recent burden does not imply identical age-specific states or outbreak timing. Beta-hat/gamma provides a dimensionless scale for comparing the reconstructed aggregate transmission rate with R0.

Cumulative states are integrated directly, not estimated from plotted prevalence. Endpoint cumulative values are linearly interpolated only when a lagged time falls between saved samples. Defaults use a daily short grid (1/364 year) and weekly long grid (1/52 year), with the ten-year lag aligned to both grids up to floating-point rounding. Relative and absolute solver tolerances are 1e-10 and 1e-12; log-infected states use absolute tolerance 1e-10. The interval baseline uses interval-mean coefficients and right-endpoint linear interpolation, initialized at the first positive output time; instantaneous source and reconstruction are integrated together.

## Outputs and verification

The driver saves five primary outputs and a separate completed-timing receipt:

- `diagnostics/FigureS1-further-analysis.pdf`: four-page document.
- `diagnostics/FigureS1-further-analysis-summary.csv`: 50 rows of final and maximum rolling-incidence deviations, with actual window burdens and boundaries.
- `diagnostics/FigureS1-further-analysis-initial-states.csv`: reference and all four perturbations, 310 age-bin records with S/I/R, population, and relative susceptibility changes.
- `diagnostics/FigureS1-further-analysis-curves.csv`: plotted numerical curves, cumulative and window incidence, reference quantities, and signed rolling deviations. Undefined samples are recorded as NA.
- `diagnostics/FigureS1-further-analysis-plot-data.rds`: numerical cache.
- `diagnostics/FigureS1-further-analysis-timing.rds`: complete generation timing, including final cache writing and output moves; preserved during redraws.

The driver verifies each perturbed derivative against the model ODE, preservation of initial population ages and infectious seed, positivity and aggregate totals, common demographic age trajectories throughout, source/reconstruction identities, and unit tests for rolling-window proportional bias, agreement, zero denominators, and an early discrepancy leaving the window.
