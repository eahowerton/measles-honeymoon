# Cohort-shaped immunity and contact-matrix comparisons

[Honeymoon-cohort-shaped-immunity_CODEX.R](Honeymoon-cohort-shaped-immunity_CODEX.R) calculates infection-free honeymoon times for sixteen smooth initial susceptibility perturbations, applying every identical profile to all five contact matrices. It produces `diagnostics/Honeymoon-cohort-shaped-immunity.pdf` and separately named numerical tables. The plotting functions are in [Honeymoon-cohort-shaped-immunity-plots_CODEX.R](Honeymoon-cohort-shaped-immunity-plots_CODEX.R).

## What changes, and what stays fixed

The younger/older tilts use a smooth gradient across the full age range. The extremal search allows independently bounded age-bin changes and finds nearly step-like profiles. The cohort-shaped tests instead use a smooth localized bump or dip across adjacent ages, with a compensating offset elsewhere. These are illustrative cross-sectional uncertainty scenarios, not profiles fitted to vaccination histories.

`diagnostics/Honeymoon-immunity-profile-comparison.pdf` shows these differences directly on one page: the flat 95%-immune reference appears in every panel, alongside the two whole-age tilts, the two optimized POLYMOD profiles, or a pair of localized cohort-shaped changes. All panels use the same immunity scale and the 5% relative susceptibility limit, equivalent to at most 0.25 percentage points of immunity. Blue increases immunity at younger ages or near the named cohort; orange decreases it, with compensation elsewhere. The companion `diagnostics/Honeymoon-immunity-profile-comparison.png` displays the same figure.

All three constructions preserve the population in **every** age bin and total susceptibility. Susceptible and recovered numbers compensate within each bin. The model uses the same mortality rate in every compartment, so demographic equations do not depend on infection status, and all these initial immunity profiles produce the same subsequent population-age trajectory. The reference initial age structure differs slightly from the continuous-ODE demographic equilibrium.

The calculation starts from an infection-free reference state obtained by returning the infectious seed to the recovered compartment without changing susceptibility. The honeymoon ends at the first time the age-structured effective reproduction number exceeds one.

## Cohort shapes and normalization

Four raised-cosine shapes are defined by center age $c$ and half-width $w$:

| Shape | Age support | Center | Half-width |
| --- | --- | ---: | ---: |
| Children | 0–15 years | 7.5 | 7.5 |
| Young adults | 15–35 years | 25 | 10 |
| Middle ages | 30–60 years | 45 | 15 |
| Older adults | 55–85 years | 70 | 15 |

For each shape,

$$
q(a)=\begin{cases}
\tfrac12[1+\cos\{\pi(a-c)/w\}],& |a-c|\le w,\\
0,&\text{otherwise}.
\end{cases}
$$

The function and its first derivative are continuous at the support endpoints. Its exact unweighted average over each finite model age bin defines $q_i$. All supports end below age 95, so the raw shape is zero throughout the terminal 95+ bin. This bin averaging defines the perturbation coefficients; it is not an estimate of an observed within-bin immunity distribution.

With reference susceptible weights $p_i=S_{0,i}/\sum_jS_{0,j}$, define

$$
h_i=\frac{q_i-\sum_jp_jq_j}{\max_k|q_k-\sum_jp_jq_j|},\qquad
\widetilde S_{0,i}=S_{0,i}(1+d\epsilon h_i),\qquad
\widetilde R_{0,i}=N_{0,i}-\widetilde S_{0,i},
$$

where $d\in\{-1,+1\}$ and $\epsilon\in\{0.01,0.05\}$. Then $\sum_i p_i h_i=0$ and $\max_i|h_i|=1$, preserving total susceptibility and limiting every relative susceptible change. Centering introduces a compensating change outside the named cohort, including in 95+; the final perturbation is not identically zero outside the raw bump's support.

Both signs at both limits give sixteen profiles, evaluated under Flat, POLYMOD, Diagonal, Peak age 5, and Peak age 10 mixing. Starting from 5% susceptible, a 5% relative susceptible change is at most 0.25 percentage points of immunity within an age bin.

## Times and comparisons

[Honeymoon-threshold-helpers_CODEX.R](Honeymoon-threshold-helpers_CODEX.R) evolves the linear infection-free susceptible system using matrix exponentials. It locates continuous upward crossings and first strict weekly exceedances on the grid $t=k/52$ years, checks earlier intervals when componentwise monotonicity is unavailable, and verifies subsequent weekly persistence. [Honeymoon-immunity-sensitivity_CODEX.R](Honeymoon-immunity-sensitivity_CODEX.R) uses the same calculation functions for the younger/older tilts.

For every profile and each of the ten contact-matrix pairs, the comparison table records

$$
D_{AB}=T_A-T_B,\qquad
\Delta D_{AB}=D_{AB,\mathrm{pert}}-D_{AB,\mathrm{ref}}.
$$

A strict ordering reversal requires opposite nonzero signs of the reference and perturbed gaps. Ties are recorded separately: continuous comparisons use a $10^{-7}$-year tolerance and weekly comparisons use $10^{-12}$ years. A changed tie is not labeled a strict reversal. Every comparison uses the **same** immunity allocation on both sides, not independently chosen extrema for the two matrices.

The PDF displays continuous-time results; CSV files retain both conventions. Pairwise heatmap entries are changes in the gap in days, not the resulting gap itself. Reference gaps appear in the row labels, and stars identify strict reversals. One model week is $365/52$ days. The componentwise analytical brackets checked by the calculator are universal outer brackets, not a claim that these sixteen profiles find worst cases.

## Results for the specified cohort shapes

Continuous-time percentage changes over the eight profiles at each limit are:

| Matrix | 1%: minimum / maximum (%) | 5%: minimum / maximum (%) |
| --- | ---: | ---: |
| Flat | 0 / 0 | 0 / 0 |
| POLYMOD | -0.969 / +0.952 | -5.020 / +4.601 |
| Diagonal | -0.231 / +0.218 | -1.312 / +0.984 |
| Peak age 5 | -0.345 / +0.339 | -1.801 / +1.631 |
| Peak age 10 | -0.284 / +0.275 | -1.535 / +1.289 |

The child-cohort shapes give the largest changes among these examples. For POLYMOD at 5%, these span approximately 26.58 days earlier to 24.36 days later than its reference threshold time. These are ranges over the specified scenarios, not confidence intervals or global extrema over all smooth profiles. They are smaller than the whole-age tilt and independently optimized examples, but this does not establish that every smooth immunity perturbation has a smaller effect.

Only the POLYMOD–Diagonal pair undergoes a strict ordering reversal. When the child cohort is less susceptible at the 5% limit, the continuous POLYMOD-minus-Diagonal gap changes from -6.61 days to +12.48 days. The weekly gap changes from -7.02 to +7.02 days. At 1% there is no strict continuous reversal; weekly rounding can create a tie. Across all sixteen profiles, every non-Flat matrix remains later than Flat, and Peak age 10 remains longest.

All 800 recorded numerical checks pass. Independent direct evaluations verify the 80 continuous roots, their weekly brackets, all 320 pairwise records, and containment within the total-preserving analytical bounds. The largest direct threshold residual is approximately $1.2\times10^{-11}$.

## Run and redraw

From the repository root:

```tcsh
Rscript R/CODEX/Honeymoon-cohort-shaped-immunity_CODEX.R
```

The model inputs are built directly when the driver runs. The required files are the driver, its plotting module, [S1-model-helpers_CODEX.R](S1-model-helpers_CODEX.R), [Honeymoon-threshold-helpers_CODEX.R](Honeymoon-threshold-helpers_CODEX.R), [cache-timing_CODEX.R](cache-timing_CODEX.R), [0_helper-functions.R](../0_helper-functions.R), [0_SIR-age-functions.R](../0_SIR-age-functions.R), and [polymodRaw.csv](../../data/polymodRaw.csv). Required additional packages are `expm` and `KernSmooth`; figures use base R graphics.

Existing cohort outputs require `--force` to be replaced. To change plotting styles without repeating calculations:

```tcsh
Rscript R/CODEX/Honeymoon-cohort-shaped-immunity_CODEX.R --plots-only --force
```

Matching numerical-source fingerprints are required for a redraw. [Honeymoon-workflow_README.md](Honeymoon-workflow_README.md) lists the scripts and commands for all four analysis documents and the profile-comparison figure.

After creating the Figure S1, extremal, and cohort-shaped caches, draw the profile comparison without repeating any calculations:

```tcsh
Rscript R/CODEX/Honeymoon-immunity-profile-comparison_CODEX.R --force
```

This reads saved initial states and writes only the comparison PDF, PNG, and profile CSV; it has no numerical-model dependencies beyond those saved results.

## Outputs and checks

All files begin `diagnostics/Honeymoon-cohort-shaped-immunity`:

- `.pdf`: three-page explanation, age profiles, timing deviations, and pairwise comparisons.
- `-times.csv`: 80 cohort/matrix cases, continuous and weekly times, reference times, and signed deviations.
- `-profiles.csv`: all sixteen age-specific initial allocations and their relative susceptible and immunity-percentage-point changes.
- `-comparisons.csv`: 320 paired comparisons, including gap changes, ties, and strict reversals for both crossing conventions.
- `-checks.csv`: preservation, nonnegativity, perturbation-limit, crossing, propagation, NGM-helper agreement, Flat-invariance, and componentwise-bracket checks.
- `-curves.csv`: effective-reproduction-number curves.
- `-plot-data.rds`: numerical results, configuration, and source fingerprints.
- `-timing.rds`: complete generation timings, including cache writing.

The driver validates total susceptibility, every age-bin population, nonnegative states, and relative limits before calculating. Every profile is constructed once and reused for every matrix.
