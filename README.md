# Multi-Imputation Bootstrap Stacking (MIBS): analysis code

Code for the manuscript "Multi-Imputation Bootstrap Stacking for survival prediction with
missing predictors in training and test data". This is the code that produced the results
reported in the manuscript.

## Structure

```
Code/
├── 00_check_metrics.R            independent checks of the performance measures (optional)
├── 01_benchmark_study.R          benchmark study: settings, data, main loop, output files
├── 02_pbc_application.R          PBC application: settings, data, main loop, output files
├── 04_nested_level1_sensitivity.R  nested sensitivity analysis of the level-1 step (revision)
├── 03_tables_and_figures.py      tables and figures of the manuscript from the R output
├── R/                            functions shared by both studies (sourced automatically)
│   ├── 01_missingness.R              induced MAR/MCAR missingness (mice::ampute)
│   ├── 02_utilities_and_imputation.R seeds, folds, timing; mean, kNN and MICE imputation
│   ├── 03_base_learners.R            CoxPH, GBM and SurvKNN base learners
│   ├── 04_mibs_level0_level1.R       MIBS: bootstrap learners, out-of-fold predictions,
│   │                                 ridge Cox meta-learner
│   ├── 05_performance_measures.R     C-index, integrated Brier score, time grid
│   ├── 06_one_split_all_methods.R    one train/test split for all methods
│   └── 07_summary_helpers.R          Kendall's W, ranks, timing summaries
└── data/                         input data for the benchmark study
```

| Part of the manuscript | Code |
|---|---|
| Induced missingness (MAR, MCAR) | `R/01_missingness.R` |
| Outcome-blind imputation estimated from training rows only (five MICE engines, kNN, mean) | `R/02_utilities_and_imputation.R` |
| Base learners | `R/03_base_learners.R` |
| MIBS level 0 (random predictor subsets, bootstrap, out-of-fold predictions) and level 1 (ridge Cox meta-learner, non-negative weights) | `R/04_mibs_level0_level1.R` |
| MIBS-Mean, MIE-SE and the individual imputation methods | `R/06_one_split_all_methods.R` |
| C-index and integrated Brier score | `R/05_performance_measures.R` |
| Mean ranks and Kendall's W | `R/07_summary_helpers.R`, `03_tables_and_figures.py` |

## Requirements

R (>= 4.3; the analyses used R 4.6.1) with the packages survival, gbm, bnnSurvival, mice,
glmnet, riskRegression, prodlim, dplyr, tidyr, ggplot2, readr and scales (missing packages
are installed automatically). Python 3 with pandas, numpy, scipy and matplotlib.

## Running the analyses

Run everything from this folder, so that `R/` and `data/` are found. All results are
saved in `../Revision_R1_results/` (the folder next to this code folder; set
`MIBS_RESULTS_DIR` to change it), one subfolder per analysis, each with a `checkpoints/`
folder so that an interrupted run resumes where it stopped. Each `R/` file
contains complete function definitions and can be sourced on its own; the two main
scripts set all parameters and source the whole folder.

Run order (revised manuscript):

```bash
cd "<this folder>"
Rscript 00_check_metrics.R                     # optional checks, about 2-4 minutes
Rscript 01_benchmark_study.R                   # main benchmark study  -> surv_mibs_1_datasets_R1/
Rscript 02_pbc_application.R                   # PBC application       -> surv_mibs_3_natural_pbc_R1/
Rscript 04_nested_level1_sensitivity.R         # nested level-1 check, PBC        -> surv_mibs_4_nested_level1/
MIBS_NESTED_STUDY=benchmark Rscript 04_nested_level1_sensitivity.R   # nested check, benchmark MAR 30%

# Sensitivity analyses
MIBS_WHAS_KEEP_LOS=1 MIBS_ONLY_DATASETS=WHAS500 Rscript 01_benchmark_study.R
                                               # WHAS500 with length of stay (as submitted)
MIBS_ROUND_DISCRETE=1 Rscript 02_pbc_application.R
                                               # discrete predictors rounded after imputation
MIBS_ROUND_DISCRETE=1 Rscript 01_benchmark_study.R

python3 03_tables_and_figures.py ../Revision_R1_results/surv_mibs_1_datasets_R1 ../Revision_R1_results/surv_mibs_3_natural_pbc_R1
```

For Revision 1, the runs that followed the main runs are collected in two shell scripts
(each step writes a log to `logs/`, stops on an error and resumes from checkpoints):

```bash
bash run_R1_part1_reseed_nested_los.sh   # seeded MIE-SE, kNN and mean imputation (PBC, benchmark),
                                         # WHAS500 with length of stay, nested check (benchmark)
bash run_R1_part2_rounding.sh            # discrete predictors rounded (PBC, benchmark)
```

In RStudio, open `run_R1_part1_reseed_nested_los.R` (then `run_R1_part2_rounding.R`) and press
Source; these do the same as the shell scripts.

### Settings and seeds

All settings are in section 1 of `01_benchmark_study.R` and `02_pbc_application.R`:
B = 25 bootstrap learners, K = 3 cross-fitting folds, 5 meta-learner folds, M = 5 imputed
datasets, 5 chained-equation iterations, 20-point IBS grid, 70/30 event-stratified
splits, 5 splits per setting (benchmark) and 20 splits (PBC). `GLOBAL_SEED = 2024`.
The seed of each split is `make_split_seed(split, dataset, proportion, mechanism)` in
`R/02_utilities_and_imputation.R`; all other seeds (missing values, imputation, folds,
feature plans, bootstrap samples, and the base and meta-learners of MIE-SE, KNNSI and
MeanSI) are fixed offsets of this seed, so every split is reproducible on its own and
results do not depend on the number of cores or on which other methods are run.
Before Revision 1, the MIE-SE base layer, KNNSI and MeanSI drew random numbers from the
shared stream (unseeded parallel workers for MIE-SE), so their results could differ
slightly between machines; MIBS and the single MICE engines were already seeded and are
unchanged.

### Environment variables

| Variable | Effect |
|---|---|
| `MIBS_WHAS_KEEP_LOS=1` | keep length of stay in WHAS500 (submitted analysis); output folder suffix `_WHAS_with_los` |
| `MIBS_ONLY_DATASETS=WHAS500,GBSG2` | run only these benchmark datasets |
| `MIBS_ROUND_DISCRETE=1` | round imputed values of discrete predictors (at most 10 observed levels) to the nearest observed level; output folder suffix `_rounded` |
| `MIBS_NESTED_STUDY=benchmark` | nested level-1 analysis on the benchmark datasets (default PBC) |
| `MIBS_ONLY_RESEEDED=1` | recompute only MIE-SE, KNNSI and MeanSI (with their fixed seeds) for the splits in the existing checkpoints and replace their rows; MIBS and the MICE engines are not refitted. The old checkpoint is kept in `checkpoints/old/`; all output tables are then regenerated |

### Additional outputs of the revision

| File | Content |
|---|---|
| `*_IBS_rules.csv` | agreement of riskRegression and the independent IBS under the same (left-endpoint; trapezoidal) and different integration rules |
| `*_level0_diagnostics.csv` | failed level-0 fits, median-filled cells and retained columns per base learner |
| `*_discrete_check.csv` | imputed values of discrete predictors that are not observed levels or lie outside the observed range, by engine |
| `surv_mibs_4_nested_level1/*_nested_summary.csv` | IBS with pre-validated versus fully nested level-1 scores |

Results are saved per split in `checkpoints/`, so an interrupted run resumes where it
stopped. Level-0 models are fitted in parallel with `parallel::mclapply` (one core on
Windows). The settings (B = 25, K = 3, M = 5, missing proportions, number of splits, seeds)
are at the top of `01_benchmark_study.R` and `02_pbc_application.R`.

## Data

The PBC data are loaded from the R package survival. The CSV files in `data/` were prepared
from the following public sources, keeping complete cases and numeric predictors:

| File | Source |
|---|---|
| WHAS500.csv | Hosmer, Lemeshow and May (2008), Applied Survival Analysis, 2nd ed. (length of stay `los` is in the file but not used in the revised main analysis) |
| GBSG2.csv | R package TH.data |
| MGUS2.csv | R package survival (mgus2) |
| WIHS.csv | R package randomForestSRC (wihs); event = AIDS or death, initiation of HAART treated as censoring |
| Colon.csv | R package survival (colon, recurrence) |
| HeartFailure.csv | Ahmad et al. (2017), PLoS ONE 12(7): e0181001 |
