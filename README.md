# CyTOF Power Analysis Framework

A lightweight R pipeline for estimating sample-size requirements for CyTOF immune-population studies using published or pilot summary statistics.

The pipeline was developed for settings where individual-level CyTOF data are not available, but group-level means and standard deviations are available for immune-cell relative abundances. It combines analytical power calculations with simulation-based power estimation to support feasibility assessment and endpoint prioritisation.

## Overview

This framework uses summary statistics from healthy controls and Parkinson’s disease patients to estimate which immune populations are realistically detectable at feasible sample sizes. As an example we used publicly available data from the publication Capelle et al. "Early-to-mid stage idiopathic Parkinson’s disease shows enhanced cytotoxicity and differentiation in CD8 T-cells in females"

The analysis has two main components:

1. **Analytical sample-size estimation**
   - Calculates observed HC–PD differences.
   - Calculates pooled standard deviations.
   - Calculates standardized effect sizes using Cohen’s d.
   - Estimates required sample size per group for 80% and 90% power.
   - Compares nominal alpha = 0.05 with Bonferroni correction across tested populations.

2. **Simulation-based power analysis**
   - Generates synthetic HC and PD cohorts from published means and standard deviations.
   - Tests group differences across repeated simulated studies.
   - Estimates power as the proportion of simulations where the group difference is detected.
   - Compares the observed published effect with a conservative 50% effect scenario.
   - Supports both unadjusted and BH/FDR-adjusted testing.

## Why this framework is useful

CyTOF panels often include many immune populations, but not all populations are realistic primary endpoints. Some populations have moderate-to-large differences and relatively low variability, whereas rare or highly variable populations may require prohibitively large cohorts.

This pipeline helps identify:

- populations with feasible sample-size requirements;
- populations that should be treated as exploratory;
- the effect of multiple-testing correction;
- the impact of conservative effect-size assumptions;
- whether a planned cohort size is realistic for the intended biological question.

## Repository structure

```text
cytof-power-framework/
├── README.md
├── LICENSE
├── .gitignore
├── data/
│   ├── example/
│   │   └── cytof_power_calc_template.csv
│   └── raw/
│       └── .gitkeep
├── scripts/
│   └── 01_run_cytof_power_framework.R
├── R/
│   └── .gitkeep
├── results/
│   └── .gitkeep
└── figures/
    └── .gitkeep
```

## Input data format

The input file should contain one row per immune population and the following columns:

| Column | Description |
|---|---|
| `population` | Name of the immune population |
| `mean_HC` | Mean abundance in healthy controls |
| `sd_HC` | Standard deviation in healthy controls |
| `mean_PD` | Mean abundance in Parkinson’s disease patients |
| `sd_PD` | Standard deviation in Parkinson’s disease patients |

Values are expected as percentages. For example, `25.3` means 25.3%.

Example:

```text
We provide a small example based on the data published in Supplementary Table 5 of Capelle et al. 2023 
```

The populations do not need to sum to 100%, because they may be reported as percentages of different parent gates.

## Main outputs

The pipeline produces several tables and figures.

### Tables

| Output | Description |
|---|---|
| `01_observed_effect_sizes.csv` | Observed HC–PD differences and Cohen’s d per population |
| `02_analytical_sample_size_results.csv` | Analytical sample-size estimates for 80% and 90% power |
| `03_analytical_threshold_summary.csv` | Number of populations powered at selected sample-size thresholds |
| `04_top_feasible_populations_analytical.csv` | Populations ranked by analytical feasibility |
| `07_simulation_power_results_long.csv` | Long-format simulation power results |
| `08_simulation_sample_size_summary.csv` | Simulation-derived n/group for 80% and 90% power |
| `09_simulation_threshold_summary.csv` | Number of populations reaching power thresholds in simulation |
| `12_final_reporting_table.csv` | Compact combined reporting table |

### Figures

| Output | Description |
|---|---|
| `05_effect_size_vs_required_sample_size.png` | Theoretical relationship between Cohen’s d and required sample size |
| `06_observed_populations_effect_size_vs_n.png` | Observed populations plotted by effect size and required sample size |
| `10_power_curves_top15_BH.png` | Simulation-based power curves for the top 15 populations with BH/FDR correction |
| `11_power_curves_top15_none_vs_BH.png` | Optional comparison of unadjusted and BH/FDR-adjusted simulation results |

## Analytical approach

For each immune population, the observed difference is calculated as:

```text
difference = mean_PD - mean_HC
```

The pooled standard deviation is calculated as:

```text
pooled SD = sqrt((sd_HC^2 + sd_PD^2) / 2)
```

The standardized effect size is calculated as:

```text
Cohen's d = abs(mean_PD - mean_HC) / pooled SD
```

Analytical sample-size estimates are then calculated for a two-sample comparison using 80% and 90% power under nominal and Bonferroni-adjusted alpha thresholds.

## Simulation approach

Synthetic HC and PD cohorts are generated from the published means and standard deviations for each immune population. Since the values represent percentages, they are converted to fractions between 0 and 1 for simulation.

Two simulation scenarios are considered:

1. **Observed published effect**  
   The simulated PD mean is equal to the published PD mean.

2. **Conservative 50% effect**  
   The simulated PD mean is moved halfway from the HC mean toward the published PD mean. This represents a conservative scenario where the true effect is only half of the published effect.

For each sample size, repeated simulated datasets are generated and tested. Power is estimated as the proportion of simulations where the group difference is detected.

## Interpretation

The framework should be used for feasibility assessment and endpoint prioritisation.

A typical interpretation is:

> The power analysis supports CyTOF as a feasible approach for detecting moderate-to-large disease-associated immune differences in selected predefined populations. However, many rare or weakly shifted populations would require substantially larger cohorts if treated as independent endpoints. Therefore, selected biologically motivated populations or immune-state modules should be treated as primary readouts, while the full CyTOF panel should be interpreted as exploratory immune profiling.

## Limitations

This framework uses summary statistics only. Therefore, it does not model:

- individual-level covariance between immune populations;
- batch effects;
- age, sex, or other covariate adjustment;
- longitudinal or paired designs;
- full compositional dependencies between populations.

The estimates should therefore be interpreted as approximate feasibility guidance rather than definitive study-level power guarantees.

## Recommended use

For exploratory testing, start with:

```r
nsim <- 100
```

For final reporting, use at least:

```r
nsim <- 2000
```

or preferably:

```r
nsim <- 5000
```

## License

This project is released under the MIT License.

