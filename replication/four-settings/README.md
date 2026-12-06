# Four-estimator simulation

This experiment generates 500 independent datasets at each generated hybrid sample size `n_HCT = 500, 1000`. Each dataset is analyzed by HCT-R, HCT-U, RCT, and ECT using the installed package. All four population contrasts equal one outcome unit. The script generates fresh data and nuisance fits; it does not read precomputed results. Only aggregate tables are saved.

## Run

After [installing the package](../../README.md#installation), run the simulation from an R session:

```r
source("https://raw.githubusercontent.com/yain22/Unified_EIF_HCT/main/replication/four-settings/simulation.R")
result <- simulate_four_settings(output = "four-settings-results")
result$results
```

Alternatively, `Rscript path/to/simulation.R` runs the full default experiment and writes `results.csv` and `sample-counts.csv` beside the script. The function's defaults are 500 repetitions, generated `n_HCT` sizes 500 then 1,000, and seed `20261206`. The RNG is explicitly Mersenne-Twister with Inversion normal draws and Rejection sampling. The archived run used R 4.5.1 and package version 0.2.0. A failed fit or insufficient training cell stops the run; replications are never discarded or replaced. The completed run had no failures.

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

Write `n_1`, `n_{1,0}`, and `n_0` for the realized trial-treated, internal-control, and external-control counts. Both HCT fits analyze `n_HCT = n_1 + n_{1,0} + n_0` records and divide their estimating-equation numerators by `n_1 + n_{1,0}`. RCT analyzes and standardizes over `n_RCT = n_1 + n_{1,0}` records. ECT analyzes `n_ECT = n_1 + n_0` records and divides its numerator by `n_1`. The table's generated `n_HCT` is not the RCT or ECT analyzed sample size. Each package SE is the sample SD of its normalized influence values divided by the square root of that design's analyzed sample size. Thus the ECT source probability, sample size, and trial fraction belong to its own two-group design.

## Results

| Generated n_HCT | Estimator | Bias | RMSE | Coverage (covered/500) | Coverage MCSE | Mean width |
| ---: | :--- | ---: | ---: | :--- | ---: | ---: |
| 500 | HCT-R | -0.00886 | 0.11455 | 0.940 (470/500) | 0.01062 | 0.42830 |
| 500 | HCT-U | -0.00951 | 0.11903 | 0.934 (467/500) | 0.01110 | 0.43492 |
| 500 | RCT | -0.00818 | 0.12825 | 0.946 (473/500) | 0.01011 | 0.49530 |
| 500 | ECT | -0.01119 | 0.13640 | 0.934 (467/500) | 0.01110 | 0.49837 |
| 1000 | HCT-R | -0.00841 | 0.07958 | 0.940 (470/500) | 0.01062 | 0.29990 |
| 1000 | HCT-U | -0.00831 | 0.08058 | 0.952 (476/500) | 0.00956 | 0.30205 |
| 1000 | RCT | -0.00735 | 0.09186 | 0.952 (476/500) | 0.00956 | 0.34708 |
| 1000 | ECT | -0.00919 | 0.09022 | 0.942 (471/500) | 0.01045 | 0.34620 |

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
