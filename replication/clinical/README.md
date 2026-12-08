# Six-month CGM worked example

The installed package reproduces five comparisons of six-month change in HbA1c: RCT ANOVA, RCT ANCOVA, HCT AIPW-R, HCT AIPW-U, and ECT AIPW. All five use analytic uncertainty calculations.

## Install directly from R
Download the current source package from the project website and run the following commands in the download directory.
```r
install.packages("UnifiedEIFHCT_0.2.2.tar.gz", repos = NULL, type = "source")
library(UnifiedEIFHCT)
```

## Prepare the study data and fit the estimators

Download these two datasets through their Jaeb access pages. The filenames are listed in the [official diabetes catalog](https://public.jaeb.org/datasets/diabetes).

| Source | Dataset ZIP |
| --- | --- |
| [JDRF CGM randomized trial](https://public.jaeb.org/dataset/563) | `RT_CGM_Randomized_Clinical_Trial.zip` |
| [T1D Exchange Registry](https://public.jaeb.org/dataset/536) | `T1DXRegistry_2025-03-28.zip` |

Complete each access form with your name, email, institution (or "none"), and planned use of at most 500 characters. Review and accept its terms, and use the dataset-specific attribution in its Read Me file when reporting results. The package does not include participant records.

Select the trial ZIP first and the registry ZIP second:

```r
trial_source <- file.choose()     # RT_CGM_Randomized_Clinical_Trial.zip
registry_source <- file.choose()  # T1DXRegistry_2025-03-28.zip
cohort <- prepare_cgm_cohort(trial_source, registry_source)
results <- analyze_cgm(cohort)
print(results, row.names = FALSE, digits = 4)
```

These commands work from any working directory. Each source can also be a path to its extracted study directory. No additional R scripts need to be sourced.

The preparation function reads `tblAPtSummary.csv` and `tblALabHbA1c.csv` from the trial, and `VisitsLong.txt` and `Hba1cLong.txt` from the registry's `Registry - Longitudinal/Data Tables/` directory. It selects and constructs the cohort before fitting; the study records are not bundled with the software. The reported cohort contains 229 trial CGM participants, 213 internal controls, and 273 external controls: `n_HCT = 715` total records and `n_RCT = 442` randomized records. After ECT eligibility restrictions, 228 treated plus 273 external records give `n_ECT = 501`. These total analysis sizes differ from the trial counts used to standardize the contrast: 442 for HCT/RCT and 228 for ECT.

## Use an already prepared cohort

```r
cohort <- read.csv(file.choose())  # select your prepared cohort CSV
results <- analyze_cgm(cohort)
print(results, row.names = FALSE, digits = 4)
```

The CSV has one row per participant and these eight numeric columns.

| Field | Definition |
| --- | --- |
| `R`, `A` | Trial membership and assignment to CGM, coded 0/1. External records have both indicators equal to zero. |
| `Y` | Follow-up minus baseline HbA1c, in percentage points. |
| `hba1c0` | Baseline HbA1c, in percent. |
| `age`, `duration` | Baseline age and diabetes duration, in years. |
| `male`, `pump` | Binary indicators for male sex and insulin pump use as recorded at baseline. |

## Cohort construction

The trial outcome is the change from randomization to protocol week 26 under the original assignment. Registry participants enter at their earliest eligible visit with recorded CGM nonuse, age of at least 8 years, diabetes duration of at least 1 year, pump or injection use, and baseline HbA1c below 10%. Baseline HbA1c is the closest measurement in months -3 to 0; the endpoint is the closest measurement to month 6 within months 5 to 7 after the index visit. Ties use the earlier time, then the assay order of laboratory, DCA, Afinion, other point-of-care, and unknown. Distinct same-time measurements with the selected assay are averaged. Complete outcomes and model fields are required.

## Fitted models and analytic intervals

The seven result columns are `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. Standard errors account for fitting the working regressions. The HCT calculation conditions on the three original group counts: 229 treated, 213 internal controls, and 273 external controls. The ECT calculation first restricts to its eligible records and conditions on its two counts: 228 treated and 273 external controls. Its source probability is fitted to that two-group sample. Thus the ECT uncertainty calculation does not include variation in the number excluded from the original treated group. These sampling conventions accompany the different target populations; they are not interchangeable iid-mixture variance calculations.

The ANOVA and ANCOVA intervals use HC2 regression standard errors. The HCT and ECT calculations use the joint sandwich for their fitted nuisance and target equations, center scores within their respective fixed groups, and apply each group's finite-sample factor `n_g / (n_g - 1)`. The `variance_method` column identifies the calculation for each row.

ANOVA is the difference between trial-arm means; ANCOVA adjusts the treatment coefficient for the five covariates. AIPW-R pools eligible controls and uses variance ratio one, with source-probability bounds of 0.000001 and 0.999999. RCT and HCT standardize to all 442 retained trial profiles. AIPW-U fits separate linear outcome regressions in the three groups using baseline HbA1c, age, diabetes duration, sex, and pump use. Its source logistic regression uses the 440 registry-eligible trial records and 273 registry controls. Each control variance uses a log-link quasi-Gamma regression of leverage-adjusted squared residuals, with the original squares entering the estimating equation. The two trial profiles with HbA1c of at least 10% have internal share one. The nominal allocation probability 0.5 is a working assumption for the complete-record trial cohort.

ECT standardizes to 228 eligible treated profiles and bounds its own source probability at 0.01 and 0.99. The analytic standard errors describe the fitted procedures under their stated regularity and sampling assumptions. They do not remove model bias or establish control-mean transportability.

## Reproduce the reported results from aggregates

The five-row [cgm-analytic-estimates.csv](cgm-analytic-estimates.csv) contains the estimates, analytic standard errors, 95% interval endpoints, and variance-method labels. No participant records, refitting, or package installation are needed to read it.

```r
est <- read.csv(file.choose())  # select cgm-analytic-estimates.csv
print(est, row.names = FALSE, digits = 4)
```

The columns are `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. The five estimators appear in the order ANOVA, ANCOVA, AIPW-R, AIPW-U, and AIPW. Intervals use the original estimate plus or minus `qnorm(.975)` times its analytic standard error. Reading this file reproduces the reported summaries, not the calculation from patient records.

## Published JDRF comparisons

[cgm-published-rct.csv](cgm-published-rct.csv) records four estimates and 95% confidence intervals reported in the original publications, with source links and locations. These are transcribed publication results, not estimates refitted by this replication code. Read them separately from the five current reanalysis estimates:

```r
published <- read.csv(file.choose())  # select cgm-published-rct.csv
print(published[c("study", "age_group", "estimate", "lower", "upper")],
      row.names = FALSE)
```

The [2008 trial](https://doi.org/10.1056/NEJMoa0805017) reported baseline-to-week-26 HbA1c changes separately for ages 8-14, 15-24, and at least 25 years in its 322-participant cohort. The [2009 trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713649/) reported a secondary HbA1c comparison in its 129-participant cohort with entry HbA1c below 7%; its primary outcome was change in hypoglycemia time. Its methods specify an HbA1c change model, while Table 3 describes baseline-adjusted week-26 HbA1c. Including baseline HbA1c makes the treatment coefficient identical for change and follow-up level under the same ANCOVA model.

Both publications adjusted their HbA1c ANCOVA models for baseline HbA1c and clinical center. The available released tables omit clinical center, so they do not support an exact refit of those published models. We therefore provide the reported intervals as source-labelled reference values. The five current estimates use the explicitly documented complete-record population and models above; `analyze_cgm(cohort)` recalculates those estimates and analytic intervals from authorized records.

## Optional bootstrap and historical comparisons

The following optional scripts require a full repository checkout or the extracted clinical-code ZIP. Run them from the directory containing `replication/`. Bootstrap calculations are retained only when explicitly requested. An explicit `B = 0L` gives point estimates; an integer `B >= 2` requests that many resamples. The original API and covariance option remain available:

```r
source("replication/clinical/refit.R")
points <- refit_cgm(cohort, B = 0L)
boot <- refit_cgm(cohort, B = 2000L, return_covariance = TRUE)
covariance <- attr(boot, "bootstrap_covariance")
```

These historical outputs retain six estimators, including the augmented trial comparison. A final command-line argument `0` or `2000`, for example, selects the corresponding explicit calculation. Omitting `B` in `refit_cgm(cohort)` selects the analytic five-estimator workflow. Requesting bootstrap covariance requires an explicit `B >= 2`.

The archived `cgm-estimates.csv` and `cgm-bootstrap-covariance.csv` preserve the original six-row bootstrap results; they are not the source of the current analytic intervals. `paired-contrasts.R` remains an optional historical comparison and explicitly passes its requested bootstrap count to `refit_cgm()`. Without patient arguments it reads the archived aggregates.

The historical bootstrap fixes each observed group's counts and its five random partitions. Every draw refits the models on its full eligible sample. Exact reproduction requires the original row order: trial rows follow the participant-summary order; registry rows follow the trial rows and are ordered by the character-valued patient key. Its ECT calculation inherits the resampling of the original treated group, whereas the current analytic ECT calculation conditions on the eligible two-group sample.

The standalone command-line entry scripts also use analytic inference when no bootstrap count is supplied. Their `read_cohort()` helper accepts a prepared eight-column CSV or a six-month RDS with complete-record data frames `trial` and `external_primary`; older caches may use `S` for trial membership. These script-specific helpers are separate from the installed package's public API.

## Clinical illustrations and attribution

The cohort-flow, observed-HbA1c, and covariate-balance illustrations use distributed aggregate summaries. This R command writes their vector PDFs, together with the retained additional borrowing-profile illustration, into `figures/`:

```r
system2("Rscript", c("replication/clinical/cgm-figures.R", "figures"))
```

With authorized prepared study records, recompute the aggregate inputs using:

```r
system2("Rscript", c("replication/clinical/profile-summaries.R",
                     "private/cohort.rds", "replication/clinical"))
```

The prepared eight-column CSV supplies borrowing, overlap, and within-person change summaries. The full study-cohort RDS also supplies intermediate trial measurements for the observed-outcomes panel. All clinical figures use Times New Roman. The borrowing-profile illustration and paired-comparison outputs are retained additional analyses, not part of the current main-article display.

The source data were provided by the JDRF Continuous Glucose Monitoring Study Group and the T1D Exchange Clinic Network through the Jaeb Center for Health Research. The study groups and the Jaeb Center have not reviewed or approved the analyses, content, or conclusions, which are the author's responsibility.
