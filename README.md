<img src="man/figures/logo.svg" align="right" alt="Two source means and their precision-weighted average" width="100">

# UnifiedEIFHCT

**UnifiedEIFHCT** is an R package for randomized controlled trials (RCTs), externally controlled single-arm trials (ECTs), and hybrid randomized controlled trials (HCTs). Its hybrid estimator, AIPW-U, allows randomized and external controls with the same baseline characteristics to have different mean outcomes. It estimates the treatment contrast defined by their precision-weighted control mean.

This repository accompanies *A Review of a Unified Semiparametric Framework for Randomized, Externally Controlled, and Hybrid Trials*, prepared for *Statistics in Medicine*. [Explore the illustrated guide](https://yain22.github.io/Unified_EIF_HCT/#lessons) · [Fit the worked example in R](#four-estimator-quickstart) · [Reproduce the review](#reproduce-the-sim-review).

## Interactive lessons

| Question | Explore in the browser | Reproduce in R |
| --- | --- | --- |
| How does adjustment change the randomized comparison? | [RCT ANOVA and ANCOVA](https://yain22.github.io/Unified_EIF_HCT/lessons/designs/rct.html) | [Randomized comparison](docs/lessons/designs/examples/rct.R) |
| Who supplies the control outcomes in a single-arm trial? | [ECT comparison and source odds](https://yain22.github.io/Unified_EIF_HCT/lessons/designs/ect.html) | [External comparison](docs/lessons/designs/examples/ect.R) |
| How do the control means and variances affect borrowing? | [HCT-R and HCT-U side by side](https://yain22.github.io/Unified_EIF_HCT/lessons/designs/hct.html) | [Hybrid borrowing](docs/lessons/designs/examples/hct.R) |
| How do the target and its uncertainty change across models? | [Four observed-data models](https://yain22.github.io/Unified_EIF_HCT/lessons/eif/eif-models.html) · [Efficiency bounds](https://yain22.github.io/Unified_EIF_HCT/lessons/eif/efficiency-bounds.html) · [Check an influence function](https://yain22.github.io/Unified_EIF_HCT/lessons/eif/eif-lab.html) | [Model reductions](docs/lessons/eif/examples/model-reductions.R) · [Bounds](docs/lessons/eif/examples/efficiency-bounds.R) |
| What happens to power and false-positive rates at a planned enrollment? | [Planning calculator](https://yain22.github.io/Unified_EIF_HCT/lessons/planning/design-lab.html) · [Protocol-to-analysis walkthrough](https://yain22.github.io/Unified_EIF_HCT/lessons/planning/trial-workflow.html) | [Fixed-weight planning calculation](docs/lessons/planning/planning.Rmd) |

These lessons adapt teaching materials from the [companion project on prospective causal-gap sensitivity analysis](https://github.com/yain22/Unified_Semiparametric_HCT). The planning calculator illustrates a prespecified borrowing weight. The simulations below evaluate the review's estimators.

## Installation

Download the [R source package](docs/downloads/UnifiedEIFHCT_0.2.6.tar.gz). From the directory containing the file, run:

```r
install.packages("UnifiedEIFHCT_0.2.6.tar.gz", repos = NULL, type = "source")
library(UnifiedEIFHCT)
```

Earlier source packages are available for [0.2.5](docs/downloads/UnifiedEIFHCT_0.2.5.tar.gz), [0.2.4](docs/downloads/UnifiedEIFHCT_0.2.4.tar.gz), [0.2.3](docs/downloads/UnifiedEIFHCT_0.2.3.tar.gz), [0.2.2](docs/downloads/UnifiedEIFHCT_0.2.2.tar.gz), [0.2.1](docs/downloads/UnifiedEIFHCT_0.2.1.tar.gz), [0.2.0](docs/downloads/UnifiedEIFHCT_0.2.0.tar.gz), and [0.1.0](docs/downloads/UnifiedEIFHCT_0.1.0.tar.gz).

<a id="four-estimator-quickstart"></a>

## Worked example across four settings

The [Section 6.2 R script](replication/four-settings/worked-example.R) compares the four EIF-based AIPW estimators. The RCT uses the 2,075 randomized participants, the ECT uses 3,005 treated-trial and external records, and both HCTs use all 4,000 records.

After installing the package, run the example from the repository root.

```r
source("replication/four-settings/worked-example.R")
```

| Analysis | Estimate | SE | Lower 95% limit | Upper 95% limit |
| --- | ---: | ---: | ---: | ---: |
| RCT AIPW | 0.935 | 0.044 | 0.850 | 1.021 |
| ECT AIPW | 0.987 | 0.043 | 0.903 | 1.072 |
| HCT-R AIPW | 0.959 | 0.038 | 0.884 | 1.033 |
| HCT-U AIPW | 0.956 | 0.038 | 0.881 | 1.031 |

The four AIPW fits use two-fold cross-fitting within levels of the baseline covariate and influence-function standard errors for the 95% Wald intervals. The [simulated trial data](docs/downloads/hybrid-trial.csv) are also available as a CSV. To reproduce the randomized ANOVA and ANCOVA comparisons in Supporting Information S3.2, run `Rscript replication/four-settings/worked-example.R --rct-comparators`.

For regression-based fits, supply the baseline predictors in `W`. Set `os = "GLM"` for linear outcome regressions and `ps = "GLM"` for logistic trial participation. The hybrid `variance_model` can use within-profile sample variances (`"empirical"`) or a log-link quasi-Gamma regression (`"GLM"`). Each model also accepts a one-sided formula. Use `control_mean = "restricted"` for HCT-R and `"unrestricted"` for HCT-U. With `cross_fitting = TRUE`, nuisance predictions use the other folds. The trial allocation probability `e` is known by design.

## Reproduce the SIM review

| Where in the review | Code and results |
| --- | --- |
| Section 6.1 · Precision and interval coverage | [Four-estimator simulations](replication/four-settings/README.md) |
| Section 6.2 · Worked example | [Four EIF-based AIPW estimates](replication/four-settings/worked-example.R) |
| Supporting Information S3.1 · Four-estimator comparison | [Simulation settings, allocation experiments and aggregate results](replication/four-settings/README.md) |
| S3.2 · Covariate adjustment in the RCT | [RCT covariate-adjustment simulation](replication/four-settings/rct-adjustment.R) · [Results](replication/four-settings/rct-adjustment-results.csv) |
| S3.3 · Double robustness in ECT and HCT-R | [Nuisance-model experiments](replication/four-settings/double-robustness.R) · [Results](replication/four-settings/double-robustness-results.csv) |
| S3.4 · Coverage and local robustness in HCT-U | [Fixed-target coverage](replication/simulation/README.md) · [Local robustness experiment](replication/four-settings/local-robustness.R) · [Local robustness results](replication/four-settings/local-robustness-results.csv) |
| Clinical application · Continuous glucose monitoring | [Cohorts and refitting instructions](replication/clinical/README.md) · [Four AIPW estimates and intervals](replication/clinical/cgm-analytic-estimates.csv) · [Reference-allocation sensitivity](replication/clinical/allocation-sensitivity.R) |

## Clinical application

The installed package prepares the six-month CGM cohort and fits the four EIF-based AIPW estimators for RCT, ECT, HCT-R, and HCT-U. The AIPW analyses share a two-fold split. Each participant's predictions come from regressions trained on the opposite fold. Their analytic standard errors account for the fitted regressions and the fixed group counts within each fold.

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

The result contains `design`, `estimator`, `estimate`, `analytic_se`, `lower`, `upper`, and `variance_method`. The cross-fitted HCT-U estimate is -0.296 HbA1c percentage points (95% interval -0.410 to -0.181). RCT AIPW gives -0.227 (-0.333 to -0.122). Supporting Information Section S3.2 gives randomized ANOVA and ANCOVA comparisons with HC2 intervals. See the [clinical guide](replication/clinical/README.md) for eligibility, fitted models, variance assumptions, and prepared-data input. The [four-row aggregate file](replication/clinical/cgm-analytic-estimates.csv) and [four originally published JDRF intervals](replication/clinical/cgm-published-rct.csv) can be read separately without participant records.

## Methods and guides

| Design | Comparison | R implementation |
| --- | --- | --- |
| RCT | Compare the two randomized arms, adjusting to the trial covariate distribution. | [`aipw_rct()`](R/estimators.R) |
| ECT | Compare the treated trial cohort with external controls, standardized to the treated trial population. The source probabilities belong to this two-group design. | [`aipw_ect()`](R/estimators.R) |
| HCT-R | Under equal conditional control means, pool the controls for their mean and allow a different variance in each source. | [`aipw_hct(control_mean = "restricted")`](R/estimators.R) |
| HCT-U | Compare treated outcomes with a precision-weighted average of separate randomized and external control means. | [`aipw_hct(control_mean = "unrestricted")`](R/estimators.R) and [`precision_share()`](R/precision_share.R) |

The control mean depends on the observed groups and their sampling law. An RCT uses the randomized control mean. An ECT estimates the external control mean under its two-group law and averages over its single-arm trial population. Both hybrid analyses use the same three groups. HCT-R assumes a common conditional control mean on shared support. HCT-U allows the two means to differ and weights them by precision.

## Sample sizes and trial standardization

Write `n_1`, `n_{1,0}`, and `n_0` for the treated trial, internal-control, and external-control counts in the records retained for an analysis.

| Design | Total records analyzed | Trial count dividing the estimating-equation numerator |
| --- | --- | --- |
| RCT | `n_RCT = n_1 + n_{1,0}` | `n_RCT` |
| ECT | `n_ECT = n_1 + n_0` | `n_1` |
| HCT-R or HCT-U | `n_HCT = n_1 + n_{1,0} + n_0` | `n_1 + n_{1,0}` |

Each scorer's `se` is `sd(influence) / sqrt(n_d)`, where `n_d` counts all records analyzed under that design. The influence values already include division by the observed trial fraction. For the ECT this fraction is $\widehat{\pi}_{R,E}=n_1/(n_1+n_0)$, where $n_1$ counts trial participants and $n_0$ counts external controls. Recompute counts after any design-specific eligibility restriction. In the clinical example, `n_RCT = 442`, `n_ECT = 501`, and `n_HCT = 715`. The HCT trial count is 442 and the ECT trial count is 228. The simulation CSV column `N` is an alias for the generated `n_HCT`.

## Nuisance-prediction inputs

For your own records, pass an outcome data frame and a nuisance-prediction data frame in the same row order:

| Function | Nuisance columns |
| --- | --- |
| `aipw_rct(data, nuisance)` | `e, m1, m10`; trial records only |
| `aipw_ect(data, nuisance)` | `p, m0`; treated trial and external records only |
| `aipw_hct(data, nuisance, control_mean = "restricted")` | `p, e, m1, mP, rho` |
| `aipw_hct(data, nuisance, control_mean = "unrestricted")` | `p, e, m1, m10, m0, v10, v0` |

In the ECT interface, `p` and `m0` denote the review's $p_E(x)$ and $m_{0,E}(x)$ under the two-group ECT law. In the randomized designs, `e` is the protocol allocation probability. In the clinical HCT analysis the reported fits use a reference allocation of 0.5.

For **HCT-R**, `mP` is the common conditional control mean on shared support. The SIM application fits an internal and an external control variance around this mean and supplies their ratio $r(x)=v_{1,0}(x)/v_0(x)$ as `rho`. The ratio determines how efficiently the two sources estimate the common mean.

For **HCT-U**, the estimator uses separate means and both variances. The same variance ratio enters the internal share $\lambda(x)$. The two variances also enter separate corrections for estimating that share. The causal gap (statistical target minus trial effect) is $\mathbb{E}_R[(1-\lambda)(m_{1,0}-m_0)]$, with zero contribution at trial-only profiles.

Each function returns `estimate`, `se`, `summary`, `influence`, and `components`. Both options of `aipw_hct()` also return `lambda`. Fit any external nuisance predictions before calling the estimator. Mixture-sampling intervals require positivity, suitable nuisance convergence and finite influence-function variance. For fixed group counts, see the [clinical variance calculation](replication/clinical/README.md).

## Checking the implementation

Run `R CMD build .` followed by `R CMD check --no-manual UnifiedEIFHCT_0.2.6.tar.gz`. The [package reference (PDF)](docs/downloads/reference.pdf) documents the inputs and return values. The package includes numerical and support checks under [tests](tests/). The estimators return empirical influence-function standard errors for independent mixture sampling. The clinical walkthrough uses the design-specific analytic variances. Participant bootstrap refitting remains available as an option.

The [lesson checks](replication/check-lessons.R) compare the design-specific R examples with the influence-function walkthrough and verify the clinical table against its downloadable results. GitHub runs these checks with the package tests.
