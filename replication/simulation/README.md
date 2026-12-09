# AIPW-U at a fixed hybrid contrast

Run the following commands from the software root. All scripts use base R and the estimator source provided in this project.

- `Rscript replication/simulation/table.R` reproduces the fixed-count AIPW-U table in the Supporting Information using the fitted AIPW-U rows in `fixed-target-aggregates.csv`. The script prints coverage as a proportion. The table reports it as a percentage.
- `Rscript replication/simulation/refit.R 2` simulates two patient datasets at each enrollment and fits AIPW-U. Increase the argument to 5000 to reproduce the full experiment. The script prints the results for the requested repetitions.

The randomized enrollment is `n_RCT = n_1 + n_{1,0}`; the hybrid total is `n_HCT = n_1 + n_{1,0} + n_0`. Here `n_1` counts treated trial participants, `n_{1,0}` internal controls, and `n_0` external controls. Both printed outputs include `n_RCT` and `n_HCT`.

| n_RCT | n_HCT | n_1 | n_{1,0} | n_0 |
| ---: | ---: | ---: | ---: | ---: |
| 250 | 750 | 167 | 83 | 500 |
| 500 | 1500 | 333 | 167 | 1000 |

The estimating-equation numerator uses all `n_HCT` records and is divided by `n_RCT`, the number supplying the trial covariate distribution. The joint sandwich uses all three independent groups and conditions on their displayed counts.

For each group the ten independent covariates are standard normal. The treated and internal control means equal `f(x) = .5 + .6/sqrt(5) * sum(x[1:5]) + .25/sqrt(5) * sum(x[1:5]^2)`. The external mean is `f(x) - a - x[1]`. Conditional on the covariates, Gaussian outcomes have variances 1, `exp(.4*x[1])`, and `exp(-.4*x[1])` in treated, internal control, and external control patients. The counts are (167, 83, 500) and (333, 167, 1000). The internal share is `lambda = n_internal / (n_internal + n_external * exp(.8*x[1]))`. For each enrollment the intercept solves `E[(1-lambda)*(a+X[1])] = .15`. The solutions are .057049433 and .056680859. The hybrid target is .15 at both enrollments, and the trial treatment effect is zero.

Repetition `b = 1, ..., 5000` uses seed `52461004 + b` at 250 randomized patients and `52561004 + b` at 500. AIPW-U uses group-specific outcome regressions on ten linear and ten squared terms, a logistic source model on the ten covariates, and separate log-link quasi-Gamma variance regressions for the two control groups on the first covariate. The variance response is the squared residual divided by one minus its leverage. All fits use the full eligible sample. The standard error uses the joint sandwich for the nuisance parameters and hybrid contrast, centered within the three fixed groups.

Each row of the supplied aggregates summarizes 5,000 datasets. The table script subtracts .15 from the mean estimate to obtain bias, takes the square root of the empirical variance to obtain the empirical SD, and divides the average interval width by twice the .975 standard normal quantile to obtain the average estimated SE. Coverage is the number of intervals containing .15 divided by 5,000.

The original aggregate file also retains two generating-function benchmark rows for provenance. The fixed-count table and the refitting script use the fitted AIPW-U rows.
