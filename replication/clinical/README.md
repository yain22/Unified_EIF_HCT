# Six-month CGM worked example

The installed package reproduces the four EIF-based AIPW estimates of six-month change in HbA1c for the RCT, ECT, HCT-R, and HCT-U. Each analysis reports an analytic 95% Wald interval.

## Install directly from R

From the project root, install and load the package. If you extracted the clinical bundle, run the following code from its root.

```r
package <- if (file.exists("DESCRIPTION")) "." else list.files(pattern = "^UnifiedEIFHCT_.*[.]tar[.]gz$")
install.packages(package, repos = NULL, type = "source")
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

The preparation function reads `tblAPtSummary.csv` and `tblALabHbA1c.csv` from the trial, and `VisitsLong.txt` and `Hba1cLong.txt` from the registry's `Registry - Longitudinal/Data Tables/` directory. It selects and constructs the cohort before fitting; the study records are not bundled with the software. The trial contributes `n_RCT = 442` randomized records (229 treated and 213 controls). ECT eligibility leaves 228 treated records and 273 external controls, giving `n_ECT = 501`. Both hybrid analyses use all `n_HCT = 715` records. Standardization uses 442 trial participants for RCT, 228 for ECT, and 442 for each hybrid analysis.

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

The seven result columns are `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. All AIPW analyses share a two-fold split. The code sets seed 9302026 and randomly divides each of the three observed groups as evenly as possible before applying ECT eligibility criteria. Each fold supplies the outcome, source-probability, and variance fits used to score the other fold. The estimator sums held-out contributions and divides by the total number of trial participants in its analysis.

The AIPW intervals use a joint sandwich for the fold-specific nuisance fits and the held-out target contributions. The calculation conditions on each analysis group's observed count in each fold. The ECT calculation uses the 228 eligible treated participants and 273 external controls. The hybrid analyses use 229 treated participants, 213 internal controls, and 273 external controls.

RCT AIPW fits separate outcome regressions in the two randomized arms using baseline HbA1c, age, diabetes duration, sex, and pump use. Its analytic variance conditions on the 229 treated and 213 internal control records, stratified by fold. RCT and HCT standardize to all 442 retained trial profiles. The nominal allocation probability 0.5 is a working assumption for the complete-record trial cohort.

ECT estimates its own source probabilities from eligible treated participants and external controls and standardizes to the 228 eligible treated profiles. ECT and both hybrid analyses bound predicted source probabilities to [0.01, 0.99] on shared support. Trial-only hybrid profiles retain source probability one.

AIPW-R fits a common control mean on shared support and uses the internal control mean at trial-only profiles. For each training fold, it averages squared outcome residuals separately among internal and external controls and divides the internal average by the external average. The resulting single ratio, together with the allocation and source probabilities, determines the weights in the evaluation fold.

AIPW-U fits separate linear outcome regressions in the three groups using the same five covariates. The source logistic regression for each hybrid analysis uses the eligible trial and registry records in the training fold. Within each control source, a log-link quasi-Gamma regression relates its squared training residuals to the five baseline covariates. The resulting conditional variances determine the variance ratio at each evaluation profile. The two trial profiles with HbA1c of at least 10% have internal share one.

The analytic standard errors describe the fitted procedures under their stated regularity and sampling assumptions. They do not remove model bias or establish control-mean transportability.

## Reproduce the reported results from aggregates

The four-row [cgm-analytic-estimates.csv](cgm-analytic-estimates.csv) contains the estimates, analytic standard errors, 95% interval endpoints, and variance-method labels. No participant records, refitting, or package installation are needed to read it.

```r
est <- read.csv(file.choose())  # select cgm-analytic-estimates.csv
print(est, row.names = FALSE, digits = 4)
```

The columns are `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. Rows are ordered by design: RCT, ECT, HCT-R, HCT-U. Intervals use the original estimate plus or minus `qnorm(.975)` times its analytic standard error. Reading this file reproduces the reported summaries, not the calculation from patient records.

From the project or clinical bundle root, these commands reproduce the four estimates and Wald limits, the optional bootstrap comparisons, and the forest plot from aggregates.

```r
system2("Rscript", "replication/clinical/table.R")
system2("Rscript", "replication/clinical/paired-contrasts.R")
system2("Rscript", "Figure/Figure3.R")
```

Supporting Information Section S3.2 compares randomized ANOVA and common-slope ANCOVA using HC2 standard errors. Their [two-row results](cgm-rct-comparators.csv) can be reproduced by calling `analyze_cgm(cohort, include_comparators = TRUE)` and selecting the ANOVA and ANCOVA rows.

## Published randomized comparisons

[cgm-published-rct.csv](cgm-published-rct.csv) records four estimates and 95% confidence intervals reported in the original publications, with source links and locations. These are transcribed publication results, not estimates refitted by this replication code. Read them separately from the four primary AIPW estimates:

```r
published <- read.csv(file.choose())  # select cgm-published-rct.csv
print(published[c("study", "age_group", "estimate", "lower", "upper")],
      row.names = FALSE)
```

The [2008 trial](https://doi.org/10.1056/NEJMoa0805017) reported baseline-to-week-26 HbA1c changes separately for ages 8-14, 15-24, and at least 25 years in its 322-participant cohort. The [2009 trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713649/) reported a secondary HbA1c comparison in its 129-participant cohort with entry HbA1c below 7%; its primary outcome was change in hypoglycemia time. Its methods specify an HbA1c change model, while Table 3 describes baseline-adjusted week-26 HbA1c. Including baseline HbA1c makes the treatment coefficient identical for change and follow-up level under the same ANCOVA model.

Both publications adjusted their HbA1c ANCOVA models for baseline HbA1c and clinical center. The available released tables omit clinical center, so they do not support an exact refit of those published models. We therefore provide the reported intervals as source-labelled reference values. The four primary estimates use the explicitly documented complete-record population and models above; `analyze_cgm(cohort)` recalculates those estimates and analytic intervals from authorized records.

[cgm-independent-trials.csv](cgm-independent-trials.csv) gives the published CGM-minus-control difference in HbA1c percentage points, 95% confidence interval, follow-up time, endpoint, and source DOI for DIAMOND, GOLD, and CITY. DIAMOND and CITY compared change from baseline. GOLD compared HbA1c at the end of each crossover period.

## Paired difference between the hybrid estimates

The [paired hybrid contrast](cgm-hybrid-contrast.csv) reports HCT-U minus HCT-R in HbA1c percentage points. Both fits use the same 715 participants, the same folds, and the same 442 trial participants for standardization. The standard error uses the difference between each participant's two sandwich contributions, centered within each group and fold. The interval and two-sided Wald test use that paired standard error.

To recompute the two rows from the replication root with the package installed, run the following R code. The first row uses the protocol allocation of 0.5. The sensitivity row uses the observed treated fraction of 229/442 among complete trial records. For both rows, inference conditions on the group and fold counts.

```r
source("replication/clinical/analytic-se.R")
cohort <- read_cohort(file.choose())
for (e in c(.5, mean(cohort$A[cohort$R == 1]))) {
  print(analytic_cgm(cohort, e = e, hybrid_contrast = TRUE), row.names = FALSE)
}
```

## Optional bootstrap and paired comparisons

The following optional scripts require a full repository checkout or the extracted clinical-code ZIP. Run them from the directory containing `replication/`. Bootstrap calculations are retained only when explicitly requested. An explicit `B = 0L` gives point estimates; an integer `B >= 2` requests that many resamples. The original API and covariance option remain available:

```r
source("replication/clinical/refit.R")
points <- refit_cgm(cohort, B = 0L)
boot <- refit_cgm(cohort, B = 2000L, return_covariance = TRUE)
covariance <- attr(boot, "bootstrap_covariance")
```

The bootstrap outputs include all four AIPW methods and both supplementary regression comparisons. A final command-line argument of `0` selects point estimates and `2000` requests 2,000 bootstrap draws. Omitting `B` in `refit_cgm(cohort)` gives the primary estimates and analytic intervals.

The files `cgm-estimates.csv` and `cgm-bootstrap-covariance.csv` contain six estimates and their bootstrap summaries. Each resample recomputes the training-fold variance ratio for AIPW-R and refits the two conditional variance regressions for AIPW-U. The manuscript intervals use the analytic standard errors. The optional script `paired-contrasts.R` reads the bootstrap aggregates or refits the models when given the prepared cohort and a bootstrap count.

Running `paired-contrasts.R` without arguments reads the archived bootstrap covariance matrix. A refit requires both the prepared cohort and an explicit bootstrap count. The bootstrap U minus R standard error is 0.0704. The main analysis uses the paired joint sandwich standard error of 0.0261.

The paired bootstrap resamples participants within their original group and fold. Every draw refits the training regressions and evaluates the resulting predictions in the opposite fold. To reproduce the common partition from its seed, retain the original row order. Trial rows follow the participant-summary order and registry rows follow in character-valued patient-key order. The bootstrap resamples the original trial treatment group, so its number of ECT-eligible treated participants can vary. The primary analytic ECT interval conditions on the eligible counts.

The scripts `refit.R` and `refit_from_archives.R` use analytic inference when no bootstrap count is supplied. The former accepts a prepared eight-column CSV or a six-month RDS with complete-record data frames `trial` and `external_primary`. Older caches may use `S` for trial membership. The latter accepts the same trial and registry sources as `prepare_cgm_cohort()`.

## Clinical illustrations and attribution

The cohort-flow, observed-HbA1c, and covariate-balance illustrations use distributed aggregate summaries. This R command writes their vector PDFs, together with the retained additional borrowing-profile illustration, into `figures/`:

```r
system2("Rscript", c("replication/clinical/cgm-figures.R", "figures"))
```

With authorized prepared study records, write fresh summaries and the allocation sensitivity results to a separate directory.

```r
system2("Rscript", c("replication/clinical/profile-summaries.R",
                     "cohort.csv", "results"))
system2("Rscript", c("replication/clinical/allocation-sensitivity.R",
                     "cohort.csv", "results"))
```

A prepared eight-column CSV or RDS supplies the profile, overlap, balance, and within-person change summaries. To regenerate `cgm-outcomes.csv`, also include the numeric week-13 measurement `hba1c3` in the CSV or the RDS trial data frame, with `NA` for missing visits. The script recovers the endpoint as `hba1c0 + Y`. Without week-13 data it skips this file. The distributed visit summaries suffice to draw the figure. The cohort-flow figure uses the study counts recorded in the plotting script.

In `allocation-weights.csv`, the `above_half` entries in the two internal-share rows count trial participants on shared support whose fitted share exceeds one half. The two allocation settings use the same folds.

The source data were provided by the JDRF Continuous Glucose Monitoring Study Group and the T1D Exchange Clinic Network through the Jaeb Center for Health Research. The study groups and the Jaeb Center have not reviewed or approved the analyses, content, or conclusions, which are the author's responsibility.
