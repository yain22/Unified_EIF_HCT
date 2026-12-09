# Simulations for randomized, externally controlled, and hybrid trials

The [allocation experiments](#allocation-and-external-control-mean) compare all four estimators as randomization and external enrollment vary. Separate experiments examine [RCT covariate adjustment and HCT-U local robustness](#rct-covariate-adjustment-and-local-robustness-of-aipw-u) and [double robustness in ECT and HCT-R](#double-robustness-in-ect-and-hct-r).

## Four-estimator comparison under a common control mean

This experiment generates 500 independent datasets at each generated hybrid sample size `n_HCT = 500, 1000`. Each dataset is analyzed by RCT, ECT, HCT-R, and HCT-U using the installed package. All four population contrasts equal one outcome unit. The script generates fresh data and nuisance fits; it does not read precomputed results. Only aggregate tables are saved.

## Run

After [installing the package](../../README.md), run this from the extracted archive root:

```r
source("replication/four-settings/simulation.R")
result <- simulate_four_settings(output = "four-settings-results")
result$results
```

The default experiment uses 500 repetitions at each generated hybrid sample size (500 and 1,000), with seed `20261206`. Running `Rscript replication/four-settings/simulation.R` from the project root writes the two CSV files beside the script. The code uses Mersenne-Twister with Inversion normal draws and Rejection sampling. Package version 0.2.4 reproduces the archived operating characteristics and group counts. All 1,000 datasets yielded estimates and intervals for all four settings.

## Data and fitted nuisances

For each participant, generate `x ~ Bernoulli(0.5)`, `R ~ Bernoulli(plogis(0.3 - 0.5*x))`, and `A = R * Bernoulli(0.5)`. Conditional outcomes are normal with mean `1 + x + A`. The standard deviation is 1 in the trial and `1.2 + 0.3*x` externally. Thus the control means agree conditional on `x`, although their variances differ. Records are iid; source and arm counts are random.

A random balanced two-fold split is shared across all four methods in each repetition. At each covariate level, the other fold supplies the group means and sample variances, trial proportion, pooled control mean, and internal-to-external variance ratio. Only the allocation `e = 0.5` is supplied as known. For ECT, the source proportion is re-estimated among treated trial participants and external controls only. The code follows `demo("four_settings", package = "UnifiedEIFHCT")` directly, using the same package scorer functions and analytic influence-function standard errors. It does not use the clinical fixed-group sandwich or bootstrap.

## Metrics and denominators

Let `B = 500`, `estimate[b]` be the estimate, `se[b]` its package standard error, and `z = qnorm(0.975)`. The reported metrics are:

- Bias: `mean(estimate - 1)`.
- RMSE: `sqrt(mean((estimate - 1)^2))`.
- Coverage: `sum(abs(estimate - 1) <= z*se) / B`.
- Coverage Monte Carlo SE: `sqrt(coverage*(1 - coverage)/B)`.
- Mean interval width: `mean(2*z*se)`.

Bias, RMSE, and width are in outcome units. Coverage and its Monte Carlo SE are proportions. Every metric uses all 500 replications at its sample size. `results.csv` also records the exact covered count, coverage denominator, and successful and failed fit counts. Both CSVs contain `n_HCT` and retain the original `N` column as its compatibility alias. The `sizes` function argument supplies this generated hybrid total. In `results.csv`, `mean_n_analyzed` and `mean_n_trial` give the mean total analyzed size and the mean trial-standardization count for that row's estimator. In `sample-counts.csv`, `sample_notation` identifies the group count or design total.

Write `n_1`, `n_{1,0}`, and `n_0` for the realized trial-treated, internal-control, and external-control counts. RCT analyzes and standardizes over `n_RCT = n_1 + n_{1,0}` records. ECT analyzes `n_ECT = n_1 + n_0` records and divides its numerator by `n_1`. Both HCT fits analyze `n_HCT = n_1 + n_{1,0} + n_0` records and divide their estimating-equation numerators by `n_1 + n_{1,0}`. The table's generated `n_HCT` is not the RCT or ECT analyzed sample size. Each package SE is the sample SD of its normalized influence values divided by the square root of that design's analyzed sample size. Thus the ECT source probability, sample size, and trial fraction belong to its own two-group design.

## Results

| Generated n_HCT | Estimator | Bias | RMSE | Coverage (covered/500) | Coverage MCSE | Mean width |
| ---: | :--- | ---: | ---: | :--- | ---: | ---: |
| 500 | RCT | -0.00818 | 0.12825 | 0.946 (473/500) | 0.01011 | 0.49530 |
| 500 | ECT | -0.01119 | 0.13640 | 0.934 (467/500) | 0.01110 | 0.49837 |
| 500 | HCT-R | -0.00886 | 0.11455 | 0.940 (470/500) | 0.01062 | 0.42830 |
| 500 | HCT-U | -0.00951 | 0.11903 | 0.934 (467/500) | 0.01110 | 0.43492 |
| 1000 | RCT | -0.00735 | 0.09186 | 0.952 (476/500) | 0.00956 | 0.34708 |
| 1000 | ECT | -0.00919 | 0.09022 | 0.942 (471/500) | 0.01045 | 0.34620 |
| 1000 | HCT-R | -0.00841 | 0.07958 | 0.940 (470/500) | 0.01062 | 0.29990 |
| 1000 | HCT-U | -0.00831 | 0.08058 | 0.952 (476/500) | 0.00956 | 0.30205 |

There were 500 successful fits and zero failures in every row (4,000 fits across 1,000 datasets). The coverage Monte Carlo SEs are about 0.01, so small differences between coverage estimates should not be overinterpreted.

## Realized sample counts

The totals below sum counts across all 500 replications at each generated `n_HCT`; means and ranges describe the realized per-replication sizes. The trial-treated row is also the ECT target denominator. The RCT sample row is also the HCT target denominator. Both HCT analysis sizes equal the stated `n_HCT` in every replication.

| Generated n_HCT | Group or design sample | Total | Mean | Minimum–maximum |
| ---: | :--- | ---: | ---: | :--- |
| 500 | Trial treated | 64151 | 128.302 | 100–155 |
| 500 | Internal control | 64103 | 128.206 | 99–161 |
| 500 | External control | 121746 | 243.492 | 210–279 |
| 500 | n_RCT / HCT trial count | 128254 | 256.508 | 221–290 |
| 500 | n_ECT | 185897 | 371.794 | 339–401 |
| 1000 | Trial treated | 128360 | 256.720 | 214–300 |
| 1000 | Internal control | 128223 | 256.446 | 222–298 |
| 1000 | External control | 243417 | 486.834 | 437–539 |
| 1000 | n_RCT / HCT trial count | 256583 | 513.166 | 461–563 |
| 1000 | n_ECT | 371777 | 743.554 | 702–778 |

## Allocation and external control mean

All four enrollment settings use treatment-to-control allocations of 1:1 and 2:1. The external control mean is either unchanged or lowered by 0.5 at both covariate levels. The trial means, covariate distributions within source, and conditional outcome variances are shared across settings. Run both R scripts from the extracted archive root after installing the package.

### Original enrollment

~~~sh
Rscript replication/four-settings/original-allocation-simulation.R
~~~

At generated totals of 500 and 1,000, the original source probability is `plogis(0.3 - 0.5*x)`. Each total uses 500 independent repetitions with the original random-number stream (seed `20261206`). Each repetition shares the same patients, allocation uniforms, outcome noise, and two folds across both ratios and mean shifts. A participant assigned to treatment at 1:1 remains assigned to treatment at 2:1. The 1:1 equal-mean cells reproduce the original experiment. `original-allocation-results.csv` contains 32 estimator rows. `original-allocation-sample-counts.csv` gives group counts for each total and allocation. Both mean shifts use the same counts.

### Expanded external enrollment

~~~sh
Rscript replication/four-settings/allocation-simulation.R
~~~

The script writes the 32 rows of `allocation-results.csv` beside the script. Each enrollment setting uses 1,000 independent repetitions. Expected enrollment is 500 randomized participants and either 1,000 or 2,000 external controls (seeds `20261209` and `20261210`, respectively). For each of the 1,500 or 2,500 records, source membership is sampled independently with trial probability `500 / n_HCT`. Conditional on source, the binary covariate follows the distribution from the original experiment. Observed trial and external group counts fluctuate across repetitions.

Within each repetition, the four combinations of allocation and mean shift share baseline covariates, source membership, allocation uniforms, outcome noise, and two folds.

### Interval targets

The trial effect is 1 throughout. For a decrement `d`, the ECT statistical target is `1 + d` and the HCT-U statistical target is `1 + d * mean_external_share`. Both scripts average the external precision share over the two covariate levels using their probabilities among trial participants. For expanded external enrollment, Bayes' rule gives the trial participation probability at each covariate level. Coverage, bias, and RMSE use the reference printed in each row. HCT-R always uses the trial effect as its reference, and both results files flag violation of its common-mean assumption when `d = 0.5`. A separate column reports coverage of the trial effect for every estimator. An unusable fit stops the run.

### RCT covariate adjustment and local robustness of AIPW-U

From the archive root, run

~~~sh
Rscript replication/four-settings/rct-adjustment.R
Rscript replication/four-settings/local-robustness.R
Rscript Figure/local-robustness.R
~~~

The simulation scripts write `rct-adjustment-results.csv` and `local-robustness-results.csv` beside the scripts. The figure uses the local robustness summary.

## Double robustness in ECT and HCT-R

The conditional control mean agrees across sources in this experiment. A binary baseline covariate predicts the outcome and differs in prevalence between trial participants and external controls. The four scenarios vary whether the control regression and participation model include this covariate. Each scenario compares outcome standardization, control weighting, and AIPW.

Run `Rscript replication/four-settings/double-robustness.R` to regenerate the summary and simulated estimates, then `Rscript Figure/double-robustness.R` to draw the AIPW distributions for both designs. The dashed line marks the trial effect. The estimates stay near that line when either working model is correct and shift away when both omit the covariate.
