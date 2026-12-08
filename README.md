<img src="man/figures/logo.svg" align="right" alt="Two source means and their precision-weighted average" width="100">

# UnifiedEIFHCT

**UnifiedEIFHCT** is an R package for randomized controlled trials (RCTs), externally controlled single-arm trials (ECTs), and hybrid randomized controlled trials (HCTs). Its hybrid estimator, AIPW-U, allows randomized and external controls with the same baseline characteristics to have different mean outcomes. It estimates the treatment contrast defined by their precision-weighted control mean.

The **Website** link in the repository's About panel opens the illustrated methods guide. To use R directly, start with the [four-estimator quickstart](#four-estimator-quickstart) or [refit the CGM analysis](#clinical-application).

## Installation

Download the [R source package](docs/downloads/UnifiedEIFHCT_0.2.3.tar.gz). From the directory containing the file, run:

```r
install.packages("UnifiedEIFHCT_0.2.3.tar.gz", repos = NULL, type = "source")
library(UnifiedEIFHCT)
```

Earlier source packages are available for [0.2.2](docs/downloads/UnifiedEIFHCT_0.2.2.tar.gz), [0.2.1](docs/downloads/UnifiedEIFHCT_0.2.1.tar.gz), [0.2.0](docs/downloads/UnifiedEIFHCT_0.2.0.tar.gz), and [0.1.0](docs/downloads/UnifiedEIFHCT_0.1.0.tar.gz).

## Four-estimator quickstart

The simulated trial contains 4,000 records. The RCT retains the randomized participants. The ECT retains treated trial participants and external controls. Both hybrid estimators use all three groups.

```r
data("hybrid_trial")
trial <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)

rct   <- aipw_rct(trial, strata = "x", fold = "fold", e = 0.5)
ect   <- aipw_ect(external_comparison, strata = "x", fold = "fold")
hct_r <- aipw_r(hybrid_trial, strata = "x", fold = "fold", e = 0.5)
hct_u <- aipw_u(hybrid_trial, strata = "x", fold = "fold", e = 0.5)

round(rbind(RCT = rct$summary, ECT = ect$summary,
            "HCT-R" = hct_r$summary, "HCT-U" = hct_u$summary), 3)
```

The four summaries give estimates, influence-function standard errors and 95% Wald limits. Each nuisance fit uses the other fold at the same baseline covariate value. For continuous covariates, supply fitted nuisance predictions as described below. The same [simulated trial data](docs/downloads/hybrid-trial.csv) are available as a CSV.

To repeat the four-way comparison on freshly simulated datasets, see the [simulation script and results](replication/four-settings/README.md).

For the fixed-target HCT-U study with unequal control means, see the [replication script and published aggregates](replication/simulation/README.md). Its randomized enrollments of 250 and 500 correspond to hybrid totals of 750 and 1500.

## Clinical application

The installed package prepares the six-month CGM cohort and fits RCT ANOVA and ANCOVA, ECT AIPW, HCT AIPW-R, and HCT AIPW-U with analytic standard errors.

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

The result contains `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. The current HCT-U estimate is -0.278 HbA1c percentage points (95% interval -0.376 to -0.180); randomized ANCOVA gives -0.226 (-0.331 to -0.121). See the [clinical guide](replication/clinical/README.md) for eligibility, fitted models, variance assumptions, and prepared-data input. The [five-row aggregate file](replication/clinical/cgm-analytic-estimates.csv) and [four originally published JDRF intervals](replication/clinical/cgm-published-rct.csv) can be read separately without participant records.

## Methods and guides

| Design | Comparison | R implementation |
| --- | --- | --- |
| RCT | Compare the two randomized arms, adjusting to the trial covariate distribution. | [`aipw_rct()`](R/estimators.R) |
| ECT | Compare the treated trial cohort with external controls, standardized to the treated trial population. The source probabilities belong to this two-group design. | [`aipw_ect()`](R/estimators.R) |
| HCT-R | Under equal conditional control means, pool the controls for their mean and allow a different variance in each source. | [`aipw_r()`](R/estimators.R) |
| HCT-U | Compare treated outcomes with a precision-weighted average of separate randomized and external control means. | [`aipw_u()`](R/estimators.R) and [`precision_share()`](R/precision_share.R) |

The control mean depends on the observed groups and their sampling law. An RCT uses the randomized control mean. An ECT estimates the external control mean under its two-group law and averages over its single-arm trial population. Both hybrid analyses use the same three groups. HCT-R assumes a common conditional control mean on shared support. HCT-U allows the two means to differ and weights them by precision.

## Sample sizes and trial standardization

Write `n_1`, `n_{1,0}`, and `n_0` for the treated trial, internal-control, and external-control counts in the records retained for an analysis.

| Design | Total records analyzed | Trial count dividing the estimating-equation numerator |
| --- | --- | --- |
| RCT | `n_RCT = n_1 + n_{1,0}` | `n_RCT` |
| ECT | `n_ECT = n_1 + n_0` | `n_1` |
| HCT-R or HCT-U | `n_HCT = n_1 + n_{1,0} + n_0` | `n_1 + n_{1,0}` |

Each scorer's `se` is `sd(influence) / sqrt(n_d)`, where `n_d` counts all records analyzed under that design. The influence values already include division by the empirical trial fraction. Recompute counts after any design-specific eligibility restriction. In the clinical example, `n_RCT = 442`, `n_ECT = 501`, and `n_HCT = 715`. The HCT trial count is 442 and the ECT trial count is 228. The simulation CSV column `N` is an alias for the generated `n_HCT`.

## Nuisance-prediction inputs

For your own records, pass an outcome data frame and a nuisance-prediction data frame in the same row order:

| Function | Nuisance columns |
| --- | --- |
| `aipw_rct(data, nuisance)` | `e, m1, m10`; trial records only |
| `aipw_ect(data, nuisance)` | `p, m0`; treated trial and external records only |
| `aipw_r(data, nuisance)` | `p, e, m1, mP, rho` |
| `aipw_u(data, nuisance)` | `p, e, m1, m10, m0, v10, v0` |

Here `p` is trial membership under the analyzed design. ECT refits it in the two-group sample. The variable `e` is known randomization, and `mP` is the common control mean for HCT-R. Its positive `rho` is internal divided by external control variance; set it to one only as an explicit working choice. HCT-U fits the control means and variances separately. Each function returns `estimate`, `se`, `summary`, `influence`, and `components`; the hybrid functions also return `lambda`. When supplying predictions, fit the nuisance regressions before calling the estimators. Cross-fitting alone does not establish their rates, positivity, model assumptions, or interval coverage; fixed group counts require a corresponding design-specific variance calculation.

## Checking the implementation

Run `R CMD build .` followed by `R CMD check --no-manual UnifiedEIFHCT_0.2.3.tar.gz`. The [package reference (PDF)](docs/downloads/reference.pdf) documents the inputs and return values. The package includes numerical and support checks under [tests](tests/). The estimators return empirical influence-function standard errors for independent mixture sampling. The clinical walkthrough uses the design-specific analytic variances. Participant bootstrap refitting remains available as an option.

The circle and square in the project mark denote the two conditional control means. The diamond locates their precision-weighted average.
