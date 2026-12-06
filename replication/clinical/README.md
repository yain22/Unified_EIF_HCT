# Six-month CGM worked example

The manuscript reports five comparisons of six-month change in HbA1c: RCT ANOVA, RCT ANCOVA, HCT AIPW-U, HCT AIPW-R, and ECT AIPW. The primary uncertainty calculation is analytic. Run the R examples below from the extracted replication directory.

## Reproduce the reported results from aggregates

The five-row file `replication/clinical/cgm-analytic-estimates.csv` contains the estimates, analytic standard errors, 95% interval endpoints, and variance-method labels. No participant records, refitting, or package installation are needed to read it.

```r
est <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
print(est, row.names = FALSE, digits = 4)
```

The columns are `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. The five estimators appear in the order ANOVA, ANCOVA, AIPW-U, AIPW-R, and AIPW. Intervals use the original estimate plus or minus `qnorm(.975)` times its analytic standard error. Reading this file reproduces the reported summaries, not the calculation from patient records.

## Published JDRF comparisons

`cgm-published-rct.csv` records four estimates and 95% confidence intervals reported in the original publications, with source links and locations. These are transcribed publication results, not estimates refitted by this replication code. Read them separately from the five current reanalysis estimates:

```r
published <- read.csv("replication/clinical/cgm-published-rct.csv")
print(published[c("study", "age_group", "estimate", "lower", "upper")],
      row.names = FALSE)
```

The [2008 trial](https://doi.org/10.1056/NEJMoa0805017) reported baseline-to-week-26 HbA1c changes separately for ages 8-14, 15-24, and at least 25 years in its 322-participant cohort. The [2009 trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713649/) reported a secondary HbA1c comparison in its 129-participant cohort with entry HbA1c below 7%; its primary outcome was change in hypoglycemia time. Its methods specify an HbA1c change model, while Table 3 describes baseline-adjusted week-26 HbA1c. Including baseline HbA1c makes the treatment coefficient identical for change and follow-up level under the same ANCOVA model.

Both publications adjusted their HbA1c ANCOVA models for baseline HbA1c and clinical center. The available released tables omit clinical center, so they do not support an exact refit of those published models. We therefore provide the reported intervals as source-labelled reference values. The five current estimates use the explicitly documented complete-record population and models below; `analytic_cgm(d)` recalculates those estimates and analytic intervals from authorized records.

## Prepare participant records

Refitting requires authorized participant records. Obtain the JDRF CGM trial data and the March 28, 2025 T1D Exchange longitudinal registry release from the Jaeb Center for Health Research. Each dataset has its own access form, terms of use, and study attribution: [JDRF CGM trial](https://public.jaeb.org/dataset/563) and [T1D Exchange Registry](https://public.jaeb.org/dataset/536).

Install the package once, then load the analytic workflow. In a full package checkout, `install.packages(".", repos = NULL, type = "source")` installs the local source. If you downloaded only `clinical-code.zip`, also download the R source package from the methods website and select that `.tar.gz` file in the first command below. Extract the ZIP and run from the directory containing `replication/`. For an already prepared cohort, use:

```r
install.packages(file.choose(), repos = NULL, type = "source")
source("replication/clinical/analytic-se.R")
d <- read_cohort("private/cohort.csv")
```

The CSV has one row per participant and these eight numeric columns.

| Field | Definition |
| --- | --- |
| `R`, `A` | Trial membership and assignment to CGM, coded 0/1. External records have both indicators equal to zero. |
| `Y` | Follow-up minus baseline HbA1c, in percentage points. |
| `hba1c0` | Baseline HbA1c, in percent. |
| `age`, `duration` | Baseline age and diabetes duration, in years. |
| `male`, `pump` | Binary indicators for male sex and insulin pump use as recorded at baseline. |

`read_cohort()` also accepts a six-month RDS with the complete-record data frames `trial` and `external_primary`. Older caches may use `S` for trial membership. The final cohort contains 229 trial CGM patients, 213 internal controls, and 273 external controls.

To build that cohort from original archives instead, load the preparation functions and replace the `read_cohort()` call with:

```r
source("replication/clinical/refit_from_archives.R")
d <- rbind(trial_cohort("private/trial.zip"),
           registry_cohort("private/registry.zip"))
```

Each argument can instead name a directory of extracted study tables. The trial inputs are `tblAPtSummary.csv` and `tblALabHbA1c.csv`; the registry inputs are `VisitsLong.txt` and `Hba1cLong.txt` from the longitudinal data tables. The functions keep participant records in memory and do not write them to disk.

The trial outcome is the change from randomization to protocol week 26 under the original assignment. Registry participants enter at their earliest eligible visit with recorded CGM nonuse, age of at least 8 years, diabetes duration of at least 1 year, pump or injection use, and baseline HbA1c below 10%. Baseline HbA1c is the closest measurement in months -3 to 0; the endpoint is the closest measurement to month 6 within months 5 to 7 after the index visit. Ties use the earlier time, then the assay order of laboratory, DCA, Afinion, other point-of-care, and unknown. Distinct same-time measurements with the selected assay are averaged. Complete outcomes and model fields are required.

## Calculate the five estimates and analytic intervals

```r
est <- analytic_cgm(d)
print(est, row.names = FALSE, digits = 4)
```

This returns the same seven columns as the aggregate file. Standard errors account for fitting the working regressions. The HCT calculation conditions on the three original group counts: 229 treated, 213 internal controls, and 273 external controls. The ECT calculation first restricts to its eligible records and conditions on its two counts: 228 treated and 273 external controls. Its source probability is fitted to that two-group sample. Thus the ECT uncertainty calculation does not include variation in the number excluded from the original treated group. These sampling conventions accompany the different target populations; they are not interchangeable iid-mixture variance calculations.

The ANOVA and ANCOVA intervals use HC2 regression standard errors. The HCT and ECT calculations use the joint sandwich for their fitted nuisance and target equations, center scores within their respective fixed groups, and apply each group's finite-sample factor `n_g / (n_g - 1)`. The `variance_method` column identifies the calculation for each row.

RCT and HCT standardize to all 442 retained trial profiles. AIPW-U fits separate linear outcome regressions in the three groups using baseline HbA1c, age, diabetes duration, sex, and pump use. Its source logistic regression uses the 440 registry-eligible trial records and 273 registry controls. Each control variance uses a log-link quasi-Gamma regression of leverage-adjusted squared residuals, with the original squares entering the estimating equation. The two trial profiles with HbA1c of at least 10% have internal share one. The nominal allocation probability 0.5 is a working assumption for the complete-record trial cohort.

AIPW-R pools eligible controls and uses variance ratio one, with source-probability bounds of 0.000001 and 0.999999. ECT standardizes to 228 eligible treated profiles and bounds its own source probability at 0.01 and 0.99. ANOVA is the difference between trial-arm means; ANCOVA adjusts the treatment coefficient for the five covariates. The analytic standard errors describe the fitted procedures under their stated regularity and sampling assumptions. They do not remove model bias or establish control-mean transportability.

Both command-line entry scripts also use analytic inference when no bootstrap count is supplied:

```r
system2("Rscript", c("replication/clinical/refit.R", "private/cohort.csv"))
system2("Rscript", c("replication/clinical/refit_from_archives.R",
                     "private/trial.zip", "private/registry.zip"))
```

## Optional bootstrap and historical comparisons

Bootstrap calculations are retained only when explicitly requested. An explicit `B = 0L` gives point estimates; an integer `B >= 2` requests that many resamples. The original API and covariance option remain available:

```r
points <- refit_cgm(d, B = 0L)
boot <- refit_cgm(d, B = 2000L, return_covariance = TRUE)
covariance <- attr(boot, "bootstrap_covariance")
```

These historical outputs retain six estimators, including the augmented trial comparison. A final command-line argument `0` or `2000`, for example, selects the corresponding explicit calculation. Omitting `B` in `refit_cgm(d)` selects the analytic five-estimator workflow. Requesting bootstrap covariance requires an explicit `B >= 2`.

The archived `cgm-estimates.csv` and `cgm-bootstrap-covariance.csv` preserve the original six-row bootstrap results; they are not the source of the current analytic intervals. `paired-contrasts.R` remains an optional historical comparison and explicitly passes its requested bootstrap count to `refit_cgm()`. Without patient arguments it reads the archived aggregates.

The historical bootstrap fixes each observed group's counts and its five random partitions. Every draw refits the models on its full eligible sample. Exact reproduction requires the original row order: trial rows follow the participant-summary order; registry rows follow the trial rows and are ordered by the character-valued patient key. Its ECT calculation inherits the resampling of the original treated group, whereas the current analytic ECT calculation conditions on the eligible two-group sample.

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

