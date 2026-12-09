# Fixed-count AIPW-U experiment

Run these commands from the software root using base R.

- `Rscript replication/simulation/table.R` prints all six scenarios of the fixed-target table in the Supporting Information using the supplied aggregates.
- `Rscript replication/simulation/refit.R 5000` refits the two original scenarios. `fixed-target-aggregates.csv` preserves their original aggregates. The table uses the rows marked `Estimated`.
- `Rscript replication/simulation/refit.R 1000 additional 6` refits the four additional scenarios with six workers and writes `fixed-target-additional.csv`. Omitting the worker argument runs sequentially. A smaller repetition count prints a short run without overwriting the published aggregates.

| Randomized enrollment | External controls | Treatment to control | Treatment group | Internal controls | Repetitions | Seed base |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 250 | 500 | 1:1 | 125 | 125 | 1,000 | 52661004 |
| 250 | 500 | 2:1 | 167 | 83 | 5,000 | 52461004 |
| 500 | 1,000 | 1:1 | 250 | 250 | 1,000 | 52761004 |
| 500 | 1,000 | 2:1 | 333 | 167 | 5,000 | 52561004 |
| 500 | 2,000 | 1:1 | 250 | 250 | 1,000 | 52861004 |
| 500 | 2,000 | 2:1 | 333 | 167 | 1,000 | 52961004 |

All group counts are fixed. Repetition \(b\) uses the seed base plus \(b\). The ten independent standard normal baseline covariates have the same law in all groups. The treatment and internal control means are \(f(x)=0.5+0.6\sum_{j=1}^5 x_j/\sqrt{5}+0.25\sum_{j=1}^5 x_j^2/\sqrt{5}\). The external control mean is \(f(x)-a-x_1\). The three conditional variances are \(1,\exp(0.4x_1),\exp(-0.4x_1)\), respectively. With \(h(z)=n_0\exp(0.8z)/[n_{1,0}+n_0\exp(0.8z)]\), the intercept solves \(E[h(Z)(a+Z)]=0.15\) for standard normal \(Z\). Every scenario therefore has HCT-U target 0.15 and trial effect zero.

Separate linear regressions include all ten covariates and their squares for each group mean. The logistic source model uses all ten linear terms. The two log-link variance regressions use an intercept and the first covariate, with squared residuals divided by one minus leverage as responses. AIPW-U and its nuisance regressions use the full sample. Its joint sandwich standard error centers the estimating functions separately within each fixed group. Coverage uses a two-sided 95% Wald interval for the calibrated target. The table gives coverage as a percentage and its Monte Carlo standard error in percentage points.
