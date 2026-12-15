# Search for extremal initial immunity profiles

`Honeymoon-extremal-immunity-search_CODEX.R` searches for the earliest and latest infection-free honeymoon times for POLYMOD and Diagonal, at relative initial susceptibility limits of 1% and 5%. It reads the model and analytical bounds from the immunity-sensitivity cache and writes a two-page PDF plus search data.

## Best-found results

These are best-found feasible profiles for the continuous endpoint, not a proof of global continuous extrema. The independent starting points agree to within approximately six seconds in their final threshold times; the retained profiles also satisfy the first-event checks and the linearized stationarity test.

Two weekly endpoints attain the universal analytical bounds: the latest POLYMOD time at 1% is 1.500000 years, and the earliest Diagonal time at 1% is 1.461538 years. These candidates are therefore global extrema for those weekly endpoints, subject to the numerical verification of the bounds and crossings. The PDF marks a reached weekly bound with an asterisk.

| WAIFW | Relative limit | Earliest time (years) | Latest time (years) | Earliest / latest deviation (%) |
| --- | ---: | ---: | ---: | ---: |
| POLYMOD | 1% | 1.411375 | 1.487832 | -2.7006 / +2.5702 |
| POLYMOD | 5% | 1.231503 | 1.621073 | -15.1009 / +11.7558 |
| Diagonal | 1% | 1.460149 | 1.476589 | -0.5797 / +0.5397 |
| Diagonal | 5% | 1.418204 | 1.503692 | -3.4357 / +2.3851 |

Percentages use the continuous reference honeymoon time for the same contact matrix. The CSV also reports first weekly exceedances and their percentages, using the weekly reference time. A negative deviation means a shorter honeymoon.

For all eight retained cases, the normalized earliest profile has the same age pattern, to the reported precision:

| Age class | Relative initial susceptible change |
| --- | ---: |
| Under 55 years | +epsilon |
| 55-60 years | approximately -0.29754 epsilon |
| 60 years and older | -epsilon |

The latest profile reverses these signs. The intermediate 55-60 value balances the initial susceptible total exactly using the saved population age weights. Every bin except this balancing bin is at a box limit. Susceptible and recovered shares compensate within the same age bin; the population age structure is identical to the reference initial profile.

The limits are relative changes in susceptible shares, not percentage-point changes in immunity. Since initial susceptible fractions within age bins are 5%, a 1% susceptibility limit permits an absolute immunity change of at most 0.05 percentage points within a bin, and a 5% limit permits at most 0.25 percentage points. The full initial states and fractions are saved in the profiles CSV. There are no infectives in this theoretical honeymoon calculation.

## Remaining global-optimality uncertainty

The universal analytical brackets give the following maximum possible remaining improvement beyond each best-found endpoint:

| WAIFW | Relative limit | Earlier-endpoint gap (days) | Later-endpoint gap (days) |
| --- | ---: | ---: | ---: |
| POLYMOD | 1% | 3.810 | 4.013 |
| POLYMOD | 5% | 16.840 | 21.986 |
| Diagonal | 1% | 2.039 | 2.123 |
| Diagonal | 5% | 9.254 | 11.388 |

These gaps compare feasible candidates with universal outer bounds. They are not measured optimizer errors or evidence that the bound endpoints are attainable. Agreement of multiple starts and small first-order stationarity gaps do not prove global optimality for this nonlinear problem.

## Run and redraw

From the repository root:

```tcsh
Rscript R/CODEX/Honeymoon-extremal-immunity-search_CODEX.R
```

On macOS, `open diagnostics/Honeymoon-extremal-immunity-search.pdf` opens the PDF.

The cache `diagnostics/Honeymoon-immunity-sensitivity-plot-data.rds` must exist and match its numerical-source hashes. See [Honeymoon-immunity-sensitivity_README.md](Honeymoon-immunity-sensitivity_README.md) to generate it. The search requires `expm` and `nloptr`; plots use base R graphics.

To repeat the search and replace its seven primary outputs and completed-timing receipt:

```tcsh
Rscript R/CODEX/Honeymoon-extremal-immunity-search_CODEX.R --force
```

To redraw the plots without repeating optimization:

```tcsh
Rscript R/CODEX/Honeymoon-extremal-immunity-search_CODEX.R --plots-only --force
```

To use more random starts or a different seed:

```tcsh
Rscript R/CODEX/Honeymoon-extremal-immunity-search_CODEX.R --random-starts=30 --maxeval=1200 --seed=20261013 --force
```

The defaults are 12 random starts per search, 800 SLSQP evaluations per start, and seed 20261012. These are recorded in the saved search data, together with package versions. Saved younger/older profiles, reference, linearized spectral extrema, weighted-column support extrema, age-block profiles, and warm starts supplement the random starts. There are 23 starts per 1% search and 25 per 5% search, for 192 optimized starts in total. Changing numerical settings requires recalculation. Plotting styles are at the top of `R/CODEX/Honeymoon-extremal-immunity-search-plots_CODEX.R`.

## Constraints and numerical method

Let s0 be the reference susceptible proportions normalized by total population, and w=s0/sum(s0). The initial profiles are parameterized as

$$
\widetilde s_{0,a}=s_{0,a}(1+\epsilon h_a),
\qquad -1\le h_a\le1,\qquad\sum_a w_a h_a=0.
$$

The immune state is the age-bin population minus the perturbed susceptible state. Thus all age-bin populations and the initial susceptible total are preserved. Every state is nonnegative at the 1% and 5% limits. The saved infectious seed is returned to immunity, giving the infection-free initial state.

Exact linear-system matrix-exponential formulas evolve susceptibility. For B=Theta V^-1, the effective reproduction number is the spectral radius of diag(s(t))B. SLSQP optimizes the initial profile and a scaled threshold time together, with equality constraints for the susceptible total and spectral radius equal to one. Perron left/right eigenvectors supply analytical gradients, verified against finite differences.

After multi-start optimization, a constrained line search polishes the winning profile using a linear oracle over the box-plus-zero-sum set. The linear oracle acts on costs per unit susceptible weight: the unweighted h-gradient must be divided by w before constructing the weighted-median vertex. Its stationarity gap is a first-order necessary condition, not a global certificate. A separate regression test for this distinction gives the correct -0.1 linear objective and zero mass residual.

Maximizing a threshold-root time could select a later crossing. Each retained candidate is therefore checked independently for an upward root and for no earlier supercritical excursion. A nonnegative initial derivative certifies the entire susceptible path is componentwise increasing for the earliest candidates. For the others, numerical evaluation of analytical interval enclosures excludes earlier excursions through 1e-7 year before the root. Weekly persistence is checked through year 20. This is floating-point verification, not a formal interval-arithmetic proof.

The 88 recorded checks include finite-difference gradients, total and age-bin preservation, box limits, positivity, threshold residuals, agreement with the model's NGM helper, weekly delay, and inclusion within the continuous/weekly universal brackets. Raw optimizer status, mass residuals, projection adjustments, and stationarity gaps for every start are recorded in the starts CSV.

## Outputs

- `diagnostics/Honeymoon-extremal-immunity-search.pdf`: percentage timing comparisons and age-specific initial profiles.
- `diagnostics/Honeymoon-extremal-immunity-search-times.csv`: eight retained endpoints, continuous/weekly times and deviations, analytical bounds, remaining endpoint gaps, and validation metadata.
- `diagnostics/Honeymoon-extremal-immunity-search-profiles.csv`: all 496 age-bin records, initial susceptible/immune proportions, population shares, and relative changes. The last age class has upper bound Inf and label 95+.
- `diagnostics/Honeymoon-extremal-immunity-search-starts.csv`: all 192 starts, optimized times, statuses, and numerical residuals.
- `diagnostics/Honeymoon-extremal-immunity-search-checks.csv`: recorded checks and tolerances.
- `diagnostics/Honeymoon-extremal-immunity-search-curves.csv`: daily effective reproduction-number curves for retained profiles and their references.
- `diagnostics/Honeymoon-extremal-immunity-search-search-data.rds`: complete saved search, initial states, options, package versions, and provenance for redraw.
- `diagnostics/Honeymoon-extremal-immunity-search-timing.rds`: complete generation timing, including final cache writing and output copies; preserved during redraws.

The seven primary outputs are written to a temporary directory and copied to their output paths before the completed-timing receipt is saved. Existing files require `--force` to be replaced.
