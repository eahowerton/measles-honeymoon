# Comparing initial immunity by age

`diagnostics/Honeymoon-immunity-profile-comparison.pdf` shows the original 95% immunity at every age alongside three ways of redistributing immunity: a gradual shift between younger and older ages, a change concentrated in a particular age range, and the distributions found in the search for the shortest and longest POLYMOD honeymoon times. Each comparison preserves the population of each age group and the total number susceptible.

## Reproduce the figure

From the repository root, run the first four commands in [Honeymoon-workflow_README.md](Honeymoon-workflow_README.md#commands) to generate the required data. Then run:

```tcsh
Rscript R/CODEX/Honeymoon-immunity-profile-comparison_CODEX.R --force
```

[Honeymoon-immunity-profile-comparison_CODEX.R](Honeymoon-immunity-profile-comparison_CODEX.R) reads the saved initial conditions from the [Figure S1 analysis](FigureS1-further-analysis_README.md), [extremal search](Honeymoon-extremal-immunity-search_README.md), and [cohort-shaped analysis](Honeymoon-cohort-shaped-immunity_README.md). It writes the PDF, `Honeymoon-immunity-profile-comparison.png`, and `Honeymoon-immunity-profile-comparison-profiles.csv` in `diagnostics/`. The `--force` option permits replacing those three outputs.
