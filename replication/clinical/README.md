# Exploratory six-month CGM analysis

Section 7 compares six estimates of six-month HbA1c change with CGM versus standard monitoring. The four AIPW estimates use five-fold cross-fitting and influence-function SEs. The two additional hybrid comparisons use full shared-sample fits and working SEs.

## Installation

Install UnifiedEIFHCT 0.3.5 with withr, glmnet, MASS and nleqslv. The clinical ZIP includes the package source. Start R from the extracted archive root. Reading aggregate results requires no study files. Refitting the analyses requires authorized access to both studies.

```r
library(UnifiedEIFHCT)
```

## Prepare the study data and fit the estimators

Download these two datasets through their Jaeb access pages. The filenames are listed in the [official diabetes catalog](https://public.jaeb.org/datasets/diabetes).

| Source | Dataset ZIP |
| --- | --- |
| [JDRF CGM randomized trial](https://public.jaeb.org/dataset/563) | `RT_CGM_Randomized_Clinical_Trial.zip` |
| [T1D Exchange Registry](https://public.jaeb.org/dataset/536) | `T1DXRegistry_2025-03-28.zip` |

Review the access terms at both pages, complete the required forms and use the dataset-specific attribution when reporting results. No clinical participant records are included.

Select the trial ZIP first and the registry ZIP second.

```r
trial_source <- file.choose()     # RT_CGM_Randomized_Clinical_Trial.zip
registry_source <- file.choose()  # T1DXRegistry_2025-03-28.zip
cohort <- prepare_cgm_cohort(trial_source, registry_source)
results <- analyze_cgm(cohort)
print(results, row.names = FALSE, digits = 4)
```

The package accepts a ZIP file or an extracted study directory for each source. These first commands return the four AIPW estimates.

The preparation function reads `tblAPtSummary.csv` and `tblALabHbA1c.csv` from the trial, and `VisitsLong.txt` and `Hba1cLong.txt` from the registry's `Registry - Longitudinal/Data Tables/` directory. It selects and constructs the cohort before fitting; the study records are not bundled with the software. The trial contributes `n_RCT = 442` randomized records (229 treated and 213 controls). ECT eligibility leaves 228 treated records and 273 external controls, giving `n_ECT = 501`. All four hybrid analyses use all `n_HCT = 715` records. Standardization uses 442 trial participants for RCT, 228 for ECT, and 442 for each hybrid analysis.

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

The trial outcome is the change from randomization to protocol week 26 under the original assignment. Registry participants enter at their earliest eligible visit with recorded CGM nonuse, age of at least 8 years, diabetes duration of at least 1 year, pump or injection use, and baseline HbA1c below 10%. Baseline HbA1c is the closest measurement in months -3 to 0. The endpoint is the closest measurement to month 6 within months 5 to 7 after the index visit. Ties use the earlier time, then the assay order of laboratory, DCA, Afinion, other point-of-care, and unknown. Distinct same-time measurements with the selected assay are averaged. Complete outcomes and model fields are required.

## AIPW fits and Wald intervals

The four analyses share five folds. Using seed 9302026, the code distributes each observed group as evenly as possible across folds before applying ECT eligibility criteria. For each held-out fold, the other four folds supply the nuisance regressions. Each outcome regression uses baseline HbA1c, age, diabetes duration, sex and pump use.

For each AIPW estimate, the SE is the sample standard deviation of the held-out influence contributions divided by the square root of the number of records in that design. The RCT uses 442 records, the ECT uses 501 and both hybrid analyses use 715. Each 95% Wald interval extends `qnorm(.975)` SEs on either side of its estimate.

RCT AIPW fits a separate outcome regression in each randomized arm. The RCT and both hybrid analyses standardize to the same 442 trial participants. We use 0.5 as the reference probability of assignment to CGM.

ECT estimates its own source probabilities from eligible treated participants and external controls and standardizes to the 228 eligible treated profiles. ECT and both hybrid analyses bound predicted source probabilities to [0.01, 0.99] on shared support. Trial-only hybrid profiles retain source probability one.

AIPW-R fits a common control mean on shared support and uses the internal control mean at trial-only profiles. For each training sample, it averages squared outcome residuals separately among internal and external controls and divides the internal average by the external average. The resulting single ratio, together with the allocation and source probabilities, determines the weights in the evaluation fold.

AIPW-U fits separate linear outcome regressions in the three groups using the same five covariates. The source logistic regression for each hybrid analysis uses the eligible trial and registry records in the training sample. Within each control source, a log-link quasi-Gamma regression relates its squared training residuals to the five baseline covariates. The resulting conditional variances determine the variance ratio at each evaluation profile. The two trial profiles with HbA1c of at least 10% have internal share one.

The pooled SE uses an independent-mixture approximation. The clinical analysis combines groups of fixed size, and the allocation among completers may differ from the reference allocation. The intervals are exploratory. Their interpretation requires the influence functions to capture all first-order sampling variation, including any first-order effects of nuisance estimation.

## ACW and adaptive lasso

With UnifiedEIFHCT 0.3.5, use the same prepared cohort to fit the two additional hybrid comparisons.

```r
extra <- gao_cgm(cohort)
print(extra, row.names = FALSE, digits = 5)
```

On shared support the analysis calibrates 273 registry controls to 440 trial participants on the intercept, baseline HbA1c, age, diabetes duration, sex and pump use. Both estimates add randomized AIPW contributions for the two trial-only participants and normalize by all 442 trial participants. The two arm regressions for those contributions use the full trial.

ACW uses all registry residuals. The pre-matching adaptive lasso calculation retains 5 of 273 registry residuals in the final correction. All registry records contribute to the initial fits and calibration. The software calculation differs from the published selective estimator in its choice of response and weights. See Section 5 and Supporting Information Section S2.11.

The [two additional rows](../cgm-comparators.csv) give ACW at -0.26441 percentage points (working SE 0.05029) and adaptive lasso at -0.23048 (working SE 0.04627). The working SEs omit uncertainty from refitting and selection. The intervals are exploratory.

For a prepared eight-column CSV, run `Rscript replication/clinical/analytic-se.R cohort.csv` from the extracted archive root to refit and print all six rows. An optional second filename saves just the aggregate results.

## Reproduce the reported results from aggregates

The [four AIPW rows](cgm-analytic-estimates.csv) and [two additional rows](../cgm-comparators.csv) provide the six estimates, SEs and nominal intervals. Run these commands at the archive root to print the six estimates and regenerate Figure 10.

```r
source("replication/clinical/table.R")
source("Figure/Figure3.R")
```

The supplement compares randomized ANOVA and common-slope ANCOVA under constant randomization. For each regression, multiply its residuals by the inverse observed treatment fraction in the treated arm and by the negative inverse observed control fraction in the control arm. Divide the sample standard deviation of these contributions by the square root of the randomized sample size. Their [two-row results](cgm-rct-comparators.csv) can be reproduced by calling `analyze_cgm(cohort, include_comparators = TRUE)` and selecting the ANOVA and ANCOVA rows.

## Published randomized comparisons

[cgm-published-rct.csv](cgm-published-rct.csv) records four estimates and 95% confidence intervals reported in the original publications, with source links and locations. These transcribed estimates describe different analyses from the six refits above.

```r
published <- read.csv(file.choose())  # select cgm-published-rct.csv
print(published[c("study", "age_group", "estimate", "lower", "upper")],
      row.names = FALSE)
```

The [2008 trial](https://doi.org/10.1056/NEJMoa0805017) reported baseline-to-week-26 HbA1c changes separately for ages 8-14, 15-24, and at least 25 years in its 322-participant cohort. The [2009 trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713649/) reported a secondary HbA1c comparison in its 129-participant cohort with entry HbA1c below 7%; its primary outcome was change in hypoglycemia time. Its methods specify an HbA1c change model, while Table 3 describes baseline-adjusted week-26 HbA1c. Including baseline HbA1c makes the treatment coefficient identical for change and follow-up level under the same ANCOVA model.

Both publications adjusted their HbA1c ANCOVA models for baseline HbA1c and clinical center. The available released tables omit clinical center, so they do not support an exact refit of those published models. We therefore provide the reported intervals as source-labelled reference values. The four AIPW estimates use the explicitly documented complete-record population and models above. `analyze_cgm(cohort)` recalculates those estimates and analytic intervals from authorized records.

[cgm-independent-trials.csv](cgm-independent-trials.csv) gives the published CGM-minus-control difference in HbA1c percentage points, 95% confidence interval, follow-up time, endpoint, and source DOI for DIAMOND, GOLD, and CITY. DIAMOND and CITY compared change from baseline. GOLD compared HbA1c at the end of each crossover period.

## Clinical illustrations and attribution

The following command draws the cohort flow, observed HbA1c, covariate balance and borrowing profiles from aggregate summaries. It saves vector PDFs in `figures/`.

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

The two allocation settings use the same five folds. [Allocation estimates](allocation-estimates.csv) give each hybrid estimate and its interval. In [allocation weights](allocation-weights.csv), `above_half` in the two internal-share rows counts trial participants on shared support whose fitted share exceeds one half.

The source data were provided by the JDRF Continuous Glucose Monitoring Study Group and the T1D Exchange Clinic Network through the Jaeb Center for Health Research. The study groups and the Jaeb Center have not reviewed or approved the analyses, content, or conclusions, which are the author's responsibility.

## Follow-up timing and CGM use

With the bundled version of `UnifiedEIFHCT` installed, run this code from the replication root. Select the authorized T1D Exchange longitudinal registry ZIP. An extracted registry directory also works. The eight-column analysis cohort omits the measurement dates and subsequent visits needed here.

```r
source("replication/clinical/registry-follow-up.R")
registry_source <- file.choose()
registry_follow_up(registry_source)
```

Follow-up timing uses the interval between the selected baseline and endpoint HbA1c measurements. The script counts documented CGM use strictly after the index visit through the endpoint, inclusive. Any recorded use takes precedence over recorded nonuse. Patients with no yes or no response in that window form a separate group.

The expected counts are 18,579 indexed patients, 274 with endpoints and 273 analyzed. The median measurement interval is 6.27 months, with 25 intervals exceeding seven months. Of the 273 patients, 17 had recorded CGM use, 199 had only recorded nonuse and 57 had no recorded status. The script returns only aggregate results.
