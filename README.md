# Bounded Quadratic Calibration

R code and simulation scripts for the computational study of bounded quadratic
\(L_2\) calibration in survey sampling.

## Important status

This repository is a reproducibility scaffold built from the simulation-driver
and finite-population-generation code supplied so far. The original calibration
implementation file has **not** yet been incorporated. Before running the
scripts, add your complete source file as:

`R/calibration_function_revised.R`

Also set the exact simulation values of `gammas` in `R/config.R`. Do not guess
these values.

## Repository structure

```text
bounded-quadratic-calibration/
├── README.md
├── CITATION.cff
├── .gitignore
├── R/
│   ├── config.R
│   ├── generate_population.R
│   └── calibration_function_revised.R  # add original source file
├── scripts/
│   ├── 01_run_main_simulation.R
│   ├── 02_generate_tables_7_1_to_7_4.R
│   ├── 03_generate_tables_7_5_to_7_6.R
│   └── 04_run_bound_sensitivity.R
├── results/
│   └── README.md
└── appendix/
    └── computational_environment.txt
```

## Before running

1. Add the original calibration source file to `R/`, named
   `calibration_function_revised.R`.
2. Set `gammas` in `R/config.R` to the exact values used in the study.
3. Check that the original source defines `run_design()` and all table functions
   called below.
4. Run commands from the repository root.

The finite population is generated once by `R/generate_population.R`.
The script intentionally does not call `rm(list = ls())`, so it will not erase
configuration objects or other objects in the current R session.

## Reproducing the simulation

```r
source("R/config.R")
source("R/generate_population.R")
source("R/calibration_function_revised.R")
source("scripts/01_run_main_simulation.R")
```

The main simulation saves:

`results/all_results_l2_calibration_MS.rds`

Generate Tables 7.1--7.4:

```r
source("scripts/02_generate_tables_7_1_to_7_4.R")
```

Generate Tables 7.5--7.6:

```r
source("scripts/03_generate_tables_7_5_to_7_6.R")
```

Run the prespecified bound sensitivity analysis:

```r
source("scripts/04_run_bound_sensitivity.R")
```

## Table map

| Table | Content | Script |
|---|---|---|
| 7.1 | RMSE and confidence intervals | `02_generate_tables_7_1_to_7_4.R` |
| 7.2 | Bias | `02_generate_tables_7_1_to_7_4.R` |
| 7.3 | Effective sample size (ESS) | `02_generate_tables_7_1_to_7_4.R` |
| 7.4 | Weight-bound diagnostics | `02_generate_tables_7_1_to_7_4.R` |
| 7.5 | Computational time | `03_generate_tables_7_5_to_7_6.R` |
| 7.6 | Computational checks | `03_generate_tables_7_5_to_7_6.R` |

The output filenames in the scripts are proposed repository filenames. Confirm
that the table-writing functions accept these arguments and produce the
expected LaTeX files after inspecting the original source.

## Finite population and repeated sampling

`R/generate_population.R` creates a finite population of size `N = 5000`,
constructs the covariates and outcomes, calculates the population outcome
means, and calculates the calibration totals. The random seed is set to 1
before population generation.

The simulation driver then calls `run_design()` for each value in `gammas`.
Confirm in the original implementation that the finite population is held
fixed across replications and that sampling seeds are handled as intended.

## Computational implementations

Document the methods in the terminology used in the manuscript. Distinguish
computational implementations that solve the same bounded quadratic \(L_2\)
objective from methods that use a different objective. In particular, timing
tables may list implementations separately even when estimation tables report
a single estimator-level row.

## Computational environment

Populate `appendix/computational_environment.txt` using the environment from
the final benchmark run. Record R and package versions, operating system,
hardware, BLAS/LAPACK, solver options, starting values, tolerances, iteration
limits, ridge settings, line-search settings, timing repetitions, and the
operations included in the timing.

The supplied main simulation call uses `time_reps = 20`. Verify that the
manuscript's timing description and table caption report the actual number of
repetitions. The sensitivity call in the supplied code does not explicitly
set `time_reps`; inspect the default in `run_design()` before documenting it.

## Citation and DOI

Citation metadata are in `CITATION.cff`. After enabling the GitHub repository
in Zenodo and creating a tagged GitHub release, Zenodo can archive that release
and assign a DOI. Add the version-specific DOI to this README after the record
has been created.

## License

No license is included at this stage. Add a license only after confirming
permission to license all code in the repository.
