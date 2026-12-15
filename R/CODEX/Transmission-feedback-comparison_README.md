# Aggregate transmission with and without feedback

This analysis compares two dimensionless transmission coefficients for five
age-specific contact matrices: Flat, POLYMOD, Diagonal, Peak age 5, and Peak age 10.

The first coefficient is calculated along the unmodified age-structured
trajectory, $\mathbf{x}(t)$:

$$
h_{\mathrm{original}}(t)
=\frac{\widehat{\beta}(\mathbf{x}(t))}{\beta}.
$$

The second is calculated along a feedback-modified trajectory,
$\mathbf{y}(t)$:

$$
h_{\mathrm{feedback}}(t)
=\frac{1}{k(t)}
=\frac{\widehat{\beta}(\mathbf{y}(t))}{\beta}.
$$

Here $\beta$ is the homogeneous reference transmission rate, and
$\widehat{\beta}$ is the instantaneous aggregate coefficient obtained from
age-specific susceptibility, infection and contacts. For compartment counts,
incidence is $\widehat{\beta}SI/N$.

The feedback model multiplies every age-specific force of infection by
$k(t)=\beta/\widehat{\beta}(\mathbf{y}(t))$. Its aggregate incidence is therefore
$\beta SI/N$, and its aggregate susceptible, infected and recovered totals
follow the homogeneous SIR trajectory. The coefficient shown for this model is
calculated **before** the feedback multiplier is applied. After applying the
multiplier, its aggregate transmission coefficient is simply $\beta$.

The two plotted curves differ because they are evaluated along different
age-structured trajectories. A ratio above one means that the corresponding
unscaled structured incidence exceeds homogeneous incidence at the same aggregate
$S,I$; a ratio below one means the opposite. These ratios are not factors
rescaling epidemic time.

## Model and numerical calculation

Both trajectories begin with the same population of 500,000 and the same stable
population age distribution. Before introduction of one infectious individual
in the age bin ending at 5 years, 95% of each age group is immune. The infectious
individual is moved from the recovered compartment in that bin. Coverage for
newborns drops immediately to 20%. Birth and death rates are
$\mu=1/80$ per year, recovery is $\gamma=365/14$ per year, and transmission
is calibrated to a structured basic reproduction number of 17.

The simulation follows the model's contact-matrix calibration convention in each
run. In the feedback run, the instantaneous coefficient is evaluated with the
calibrated contact matrix before rescaling transmission. Both plotted
coefficients are evaluated directly at the saved age-specific states, not from
interval-averaged auxiliary outputs.

Writing the matrix-specific calibration scalar as $s_i$ and
$B=17(\gamma+\mu)$, the original run uses transmission prefactor $Bs_i$.
The feedback run uses $\beta s_i$, with $\beta=Bs_{\rm Flat}$, matching the
Figure S2 normalization. The fitted $s_{\rm Flat}$ differs from one by about
$8\times10^{-9}$. This uniform factor cancels from the feedback dynamics
and is visually negligible, but is retained in the recorded pre-feedback
coefficient. Ratios within $10^{-6}$ of one are treated as neutral when
counting grid points at which the curves lie on opposite sides of one.

Output times cover 0–10 years at daily intervals. The solver uses log total
infection and normalized infectious age weights to resolve small infectious
populations.

The five panels use a common linear scale. Solid blue lines show the original trajectories and dashed
orange lines show inverse feedback multipliers. The dotted horizontal line is
one. Colour, line type and width are set in the
feedback_plot_styles list at the start of Transmission-feedback-comparison-plots_CODEX.R.

## Reproduce

From the repository root:

~~~tcsh
Rscript R/CODEX/Transmission-feedback-comparison_CODEX.R --force
~~~

The calculation uses:

- [Transmission-feedback-comparison_CODEX.R](Transmission-feedback-comparison_CODEX.R):
  model integration, coefficient comparison, validation, numerical tables and cache.
- [Transmission-feedback-comparison-plots_CODEX.R](Transmission-feedback-comparison-plots_CODEX.R):
  plotting functions.
- [S1-model-helpers_CODEX.R](S1-model-helpers_CODEX.R): model parameters, contact
  matrices, calibration and initial states.
- [cache-timing_CODEX.R](cache-timing_CODEX.R): calculation and output-writing timings.
- [0_helper-functions.R](../0_helper-functions.R),
  [0_SIR-age-functions.R](../0_SIR-age-functions.R), and
  [polymodRaw.csv](../../data/polymodRaw.csv): model functions and contact data.
- [2.3_plot-example-rebounds.R](../2.3_plot-example-rebounds.R) and
  [2.4_demonstrate-beta-hat.R](../2.4_demonstrate-beta-hat.R): source files checked when validating the cache.

R requires deSolve and KernSmooth. Plotting uses base R graphics.

To redraw a matching saved calculation after changing plotting styles:

~~~tcsh
Rscript R/CODEX/Transmission-feedback-comparison_CODEX.R --plots-only --force
~~~

The redraw reuses numerical results and preserves their generation timings.
Numerical-source, input and configuration fingerprints must still match.

## Outputs

All files are written in `diagnostics/`:

| File | Contents |
| --- | --- |
| `Transmission-feedback-comparison.pdf` | Comparison of the two instantaneous coefficient ratios. |
| `Transmission-feedback-comparison.png` | Raster version of the comparison figure. |
| `Transmission-feedback-comparison-curves.csv` | Saved trajectories and plotted coefficient values. |
| `Transmission-feedback-comparison-summary.csv` | Numerical summaries of the curve differences. |
| `Transmission-feedback-comparison-checks.csv` | Numerical validation results. |
| `Transmission-feedback-comparison-inputs.csv` | Source and input-file fingerprints. |
| `Transmission-feedback-comparison-plot-data.rds` | Numerical results, model inputs, configuration and timing checkpoints. |
| `Transmission-feedback-comparison-timing.rds` | Completed calculation and output-writing timings. |
