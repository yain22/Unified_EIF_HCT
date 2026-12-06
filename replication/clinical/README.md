# Six-month CGM analysis

The primary table compares six estimators of the difference in HbA1c change between continuous glucose monitoring (CGM) and control. The published estimates and bootstrap standard errors are in `cgm-estimates.csv`. To reproduce them from patient records, install the package and run either of the following commands from the package root. Both scripts print aggregate estimates and keep patient records in memory.

## Refit from the original study tables

Obtain the JDRF CGM trial data and the March 28, 2025 T1D Exchange longitudinal registry release from the Jaeb Center for Health Research. Each dataset has its own access form, terms of use, and study attribution. [JDRF CGM trial](https://public.jaeb.org/dataset/563) · [T1D Exchange Registry](https://public.jaeb.org/dataset/536)

```sh
R CMD INSTALL .
Rscript replication/clinical/refit_from_archives.R ../private/trial.zip ../private/registry.zip 2000
```

Each input can also be a directory containing the extracted study tables. The script reads `tblAPtSummary.csv` and `tblALabHbA1c.csv` from the trial, and `VisitsLong.txt` and `Hba1cLong.txt` from the registry's longitudinal data tables. A final argument of `0` computes point estimates only.

The trial endpoint is the change from the randomization visit to protocol week 26 under the original treatment assignment. Registry participants enter at their earliest eligible visit with recorded CGM nonuse, age of at least 8 years, diabetes duration of at least 1 year, pump or injection use, and baseline HbA1c under 10%. Baseline HbA1c is the closest measurement in months −3 to 0. The endpoint uses the closest measurement to month 6 in months 5–7 after the index visit. Ties use the earlier time, then the assay order of laboratory, DCA, Afinion, other point-of-care, and unknown. Distinct same-time measurements with the selected assay are averaged. The analysis retains complete outcome and model fields, including compatible baseline sex coding. The final groups comprise 229 trial CGM patients, 213 randomized controls, and 273 registry controls.

## Refit from a prepared cohort

```sh
Rscript replication/clinical/refit.R ../private/cohort.csv 2000
```

Supply one row per patient, in the original order for exact bootstrap replication. The trial rows retain the patient-summary order. Registry rows follow the trial rows, ordered by the character-valued patient key as in the preparation script. The CSV needs these numeric fields.

| Field | Definition |
| --- | --- |
| `R`, `A` | Trial membership and assignment to CGM, each coded 0/1. External records have both indicators equal to zero. |
| `Y` | Follow-up minus baseline HbA1c, in percentage points. |
| `hba1c0` | Baseline HbA1c, in percent. |
| `age`, `duration` | Baseline age and duration of diabetes, each in years. |
| `male`, `pump` | Indicators for male sex and insulin pump use, each coded 0/1 as recorded at baseline. |

The same command accepts a six-month cohort RDS containing the complete-record data frames `trial` and `external_primary` with those fields. Older caches can use `S` for trial membership.

## Models and uncertainty

HCT AIPW-U and augmented RCT use separate linear outcome regressions by group with the five baseline covariates. Both use the trial's nominal allocation probability of 0.5. The HCT source logistic regression uses all eligible trial and registry records. Each control variance uses a log-link quasi-Gamma regression of the HC2-adjusted squared residuals, with the original residual squares entering the AIPW-U estimating equation. The two trial patients with baseline HbA1c of at least 10% receive internal-control share one. AIPW-R pools both eligible control groups and uses working variance ratio one. Its source probabilities have bounds of 0.000001 and 0.999999.

ECT averages over the 228 eligible treated patients, fits its own source probability model against the 273 registry controls, and bounds those probabilities at 0.01 and 0.99. ANOVA is the unadjusted difference between the two randomized-arm means. ANCOVA adjusts the treatment coefficient for the five baseline covariates.

The 2,000 paired bootstrap samples preserve the counts in each observed group and each of its five fixed partitions. Each replicate refits the outcome, variance, and source models on that replicate's full eligible sample. The partitions are used for resampling. The reported standard error is the standard deviation of the replicate estimates.

The source data were provided by the JDRF Continuous Glucose Monitoring Study Group and the T1D Exchange Clinic Network through the Jaeb Center for Health Research. The study groups and the Jaeb Center have not reviewed or approved the analyses, content, or conclusions, which are the author's responsibility.

