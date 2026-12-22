# Fixed-count AIPW-U experiment (Section S3.4, Table S9)

Run the commands below from the software root using base R. Pilot runs with 10 repetitions print results without replacing the supplied aggregates. Use `Rscript replication/simulation/refit.R 10 original` and `Rscript replication/simulation/refit.R 10 additional`.

- `Rscript replication/simulation/table.R` prints all six scenarios of the fixed-target table in the Supporting Information using the supplied aggregates.
- `Rscript replication/simulation/refit.R 5000 original 6` refits the two original scenarios with six workers and writes `fixed-target-aggregates.csv`. Omitting the worker argument runs sequentially.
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

We use five-fold cross-fitting. After drawing the data, we cycle through fold labels 1 to 5 in the order of the three groups. Each entry in a group is an independent draw, and within each group the fold sizes differ by at most one. The allocation probability equals the prespecified treatment count divided by randomized enrollment. For each held-out fold, the other four folds supply all fitted regressions. Separate group means use all ten covariates and their squares. The logistic source regression uses the ten linear terms. Within each control group, a log-link regression models the squared training residuals from that group's fitted mean using an intercept and the ten linear terms.

We evaluate AIPW-U on each held-out fold and pool the influence contributions from all five folds. The SE is their sample standard deviation divided by the square root of the total sample size. Since group counts are fixed, the experiment evaluates the coverage of this pooled SE empirically. Coverage uses a two-sided 95% Wald interval for the calibrated target. The table gives coverage as a percentage and its Monte Carlo standard error in percentage points. A failed fit stops the run and reports its seed.
