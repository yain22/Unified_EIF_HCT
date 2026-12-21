# Fixed-count AIPW-U experiment (Section S3.4, Table S9)

Run these commands from the software root using base R. To check the fits without replacing the supplied aggregates, use `Rscript replication/simulation/refit.R 2 original` and `Rscript replication/simulation/refit.R 2 additional`.

- `Rscript replication/simulation/table.R` prints all six scenarios of the fixed-target table in the Supporting Information using the supplied aggregates.
- `Rscript replication/simulation/refit.R 5000 original 6` refits the two original scenarios with six workers and updates the `Estimated` rows in `fixed-target-aggregates.csv`. Table S9 uses these fitted rows together with the four additional scenarios. It excludes the archived `Oracle` rows. Omitting the worker argument runs sequentially.
- `Rscript replication/simulation/refit.R 1000 additional 6` refits the four additional scenarios with six workers and writes `fixed-target-additional.csv`. Omitting the worker argument runs sequentially. A smaller repetition count prints a short run without overwriting the published aggregates.

| Randomized enrollment | External controls | Treatment to control | Treatment group | Internal controls | Repetitions | Seed base |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 250 | 500 | 1:1 | 125 | 125 | 1,000 | 52661004 |
| 250 | 500 | 2:1 | 167 | 83 | 5,000 | 52461004 |
| 500 | 1,000 | 1:1 | 250 | 250 | 1,000 | 52761004 |
| 500 | 1,000 | 2:1 | 333 | 167 | 5,000 | 52561004 |
| 500 | 2,000 | 1:1 | 250 | 250 | 1,000 | 52861004 |
| 500 | 2,000 | 2:1 | 333 | 167 | 1,000 | 52961004 |

All group counts are fixed. Repetition $`b`$ uses the seed base plus $`b`$. The ten independent standard normal baseline covariates have the same law in all groups. The treatment and internal control means are $`f(x)=0.5+0.6\sum_{j=1}^5 x_j/\sqrt{5}+0.25\sum_{j=1}^5 x_j^2/\sqrt{5}`$. The external control mean is $`f(x)-a-x_1`$. The three conditional variances are $`1,\exp(0.4x_1),\exp(-0.4x_1)`$, respectively. With $`h(z)=n_0\exp(0.8z)/[n_{1,0}+n_0\exp(0.8z)]`$, the intercept solves $`E[h(Z)(a+Z)]=0.15`$ for standard normal $`Z`$. Every scenario therefore has HCT-U target 0.15 and trial effect zero.

Separate linear regressions include all ten covariates and their squares for each group mean. The logistic source model uses all ten linear terms. Within each control group, a log-link regression models its squared outcome residuals using an intercept and all ten covariates. AIPW-U and its nuisance regressions use the full sample. Its joint sandwich standard error centers the estimating functions separately within each fixed group. Coverage uses a two-sided 95% Wald interval for the calibrated target. The table gives coverage as a percentage and its Monte Carlo standard error in percentage points.

## Type I error of the paired HCT-U versus HCT-R test (Section S3.5, Table S10)

For the two Figure 7 examples on fixed datasets, start with the [worked example](../four-settings/worked-example.R) and [paired test illustration](../../Figure/paired-test.pdf). The experiments below assess rejection rates over repeated samples.

Both scripts generate datasets under a common conditional control mean. On the same participants, they compare the fitted test with a benchmark that uses the true nuisance functions. Both use the paired analytic standard error and a two-sided 5% rejection threshold. Run these commands from the software root.

- `Rscript replication/simulation/paired-share-null.R 6` reproduces the design with three equally likely groups at each enrollment using 20,000 datasets. It writes `paired-share-null.csv`.
- `Rscript replication/simulation/paired-share-allocation.R 6` varies the ratio of expected trial to external sample sizes and randomized treatment allocation, using 10,000 datasets per design and enrollment. It writes `paired-share-allocation.csv`.

The two CSV files supply Table S10. Each row gives the number of rejections and repetitions, the rejection proportion and its exact 95% binomial Monte Carlo interval, the empirical SD of the paired contrast, and the mean analytic SE. Both scripts load shared functions from `hct-share-test.R` and write their output beside the script.

## Additional exploratory comparisons of HCT-U and HCT-R

`Rscript replication/simulation/hct-share-test.R 3000 6` runs the 15 exploratory settings with six workers and writes `hct-share-test.csv` beside the script. A smaller repetition count prints a pilot run. The script uses base R and defaults to 3,000 repetitions and one worker. Setting `j` uses seed `7163100 + j`, with sample size varying fastest within each scenario in the order shown in the CSV.

Each participant has a binary baseline covariate with probability 0.5 and independently enters one of three equally likely groups. The two evaluation folds have fixed, equal sizes. Each training fold supplies the empirical participation probabilities, group means and control variances within each covariate value. HCT-R uses one ratio of the two sources' mean squared residuals around the pooled control mean. HCT-U uses the ratio of the conditional variances. Both estimators use the known treatment probability of 0.5. The paired standard error is the sample SD of the participant-level difference of fitted influence contributions divided by the square root of the total sample size.

In these equally likely groups, the population pooled control mean is the midpoint of the two source means at each `x`. If `delta` is the internal minus external mean, the two pooled residual means are `delta/2` and `-delta/2`. Their conditional second moments equal the respective source variances plus `delta^2/4`. The source variances average to the same value across the two profiles, so the working ratio is one. The two pooled residual corrections then cancel in expectation. AIPW-U centers each control outcome at its own source mean.

The CSV reports the population and estimated HCT-U minus HCT-R differences, empirical and estimated standard errors, their root-sample-size-scaled values, and the two-sided rejection proportion at 0.05. Under unequal control means this proportion describes the test's response to the alternative. The analytic SE uses the null calibration. For a rejection proportion `a` from `B` repetitions, `mcse = sqrt(a * (1-a) / B)`. The cancellation scenario has unequal conditional control means and zero population difference. The degenerate null has equal limiting shares, so its rejection and Monte Carlo standard error cells are empty (`NA`).
