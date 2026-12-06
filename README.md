<img src="man/figures/logo.svg" align="right" alt="Two source means and their precision-weighted average" width="100">

# UnifiedEIFHCT

**UnifiedEIFHCT** is an R package for randomized controlled trials (RCTs), externally controlled single-arm trials (ECTs), and hybrid randomized controlled trials (HCTs). Its hybrid estimator, AIPW-U, allows randomized and external controls with the same baseline characteristics to have different mean outcomes. It estimates the treatment contrast defined by their precision-weighted control mean.

The **Website** link in the repository's About panel opens the illustrated methods guide. To use R directly, start with the [four-estimator quickstart](#four-estimator-quickstart) or [reproduce the CGM table](#clinical-application).

## Methods and guides

| Design | Comparison | R implementation |
| --- | --- | --- |
| RCT | Compare the two randomized arms, adjusting to the trial covariate distribution. | [`aipw_rct()`](R/estimators.R) |
| ECT | Compare the treated trial cohort with external controls, standardized to the treated trial population. The source probabilities belong to this two-group design. | [`aipw_ect()`](R/estimators.R) |
| HCT-U | Compare treated outcomes with a precision-weighted average of separate randomized and external control means. | [`aipw_u()`](R/estimators.R) and [`precision_share()`](R/precision_share.R) |
| HCT-R | Under equal conditional control means, pool the controls for their mean and allow a different variance in each source. | [`aipw_r()`](R/estimators.R) |

## Installation

From a local checkout of this repository, run `R CMD INSTALL .` in a terminal. Alternatively, download the [R source package](docs/downloads/UnifiedEIFHCT_0.1.0.tar.gz) and install it from R.

```r
install.packages(file.choose(), repos = NULL, type = "source")
library(UnifiedEIFHCT)
```

## Four-estimator quickstart

The [runnable R script](inst/examples/three-designs.R) generates synthetic continuous outcomes, fits the nuisance functions, and prints estimates, standard errors, and 95% intervals for HCT-R, HCT-U, augmented RCT, and ECT AIPW. From a local checkout:

```r
install.packages(".", repos = NULL, type = "source")
source("inst/examples/three-designs.R")
```

If the package is already installed, the same example is included with it:

```r
source(system.file("examples", "three-designs.R", package = "UnifiedEIFHCT"))
```

The example uses independent mixture sampling, known 1:1 randomization, two covariate cells, and positive normal outcome variances. Every nuisance prediction comes from the other fold. Cell means, source proportions, and sample variances estimate the nuisances; they are not oracle inputs. Under this finite-dimensional correctly specified setup, the package's influence-function standard errors give asymptotic Wald intervals. HCT-R is shown under a common control mean. A second scenario fits HCT-U, RCT, and ECT with different control means to illustrate their different targets; a restricted-model HCT-R interval is not reported under that violated assumption.

For your own records, pass an outcome data frame and a nuisance-prediction data frame in the same row order:

| Function | Nuisance columns |
| --- | --- |
| `aipw_r(data, nuisance)` | `p, e, m1, mP, rho` |
| `aipw_u(data, nuisance)` | `p, e, m1, m10, m0, v10, v0` |
| `aipw_rct(data, nuisance)` | `e, m1, m10`; trial records only |
| `aipw_ect(data, nuisance)` | `p, m0`; treated trial and external records only |

Here `p` is trial membership under the analyzed design, `e` is known randomization, and `mP` is the common control mean for HCT-R. Its positive `rho` is internal divided by external control variance; set it to one only as an explicit working choice. HCT-U fits the control means and variances separately. ECT refits source membership in its two-group sample. Each function returns `estimate`, `se`, `influence`, and `components`; the hybrid functions also return `lambda`. These scorer APIs do not fit the nuisance regressions. Cross-fitting alone does not establish their rates, positivity, model assumptions, or interval coverage; fixed group counts require a corresponding design-specific variance calculation.

## Clinical application

The CGM example estimates six-month change in HbA1c from the JDRF randomized trial and T1D Exchange registry controls. The unrestricted HCT estimate is -0.278 percentage points (95% interval -0.376 to -0.180). The randomized ANCOVA estimate is -0.226 (-0.331 to -0.121).

Run `Rscript replication/clinical/table.R` from the repository root to reconstruct the reported intervals from the [aggregate estimates and analytic standard errors](replication/clinical/cgm-analytic-estimates.csv). The HCT and ECT fits use a joint sandwich. The randomized regressions use HC2. To refit the estimators using authorized patient records, follow the [clinical analysis instructions](replication/clinical/README.md). Individual patient records are available from their respective data custodians under their access terms. [JDRF data](https://public.jaeb.org/dataset/563) · [T1D Exchange data](https://public.jaeb.org/dataset/536) The [four original published JDRF intervals](replication/clinical/cgm-published-rct.csv) are supplied separately as source-labelled reported results; the released study tables lack the clinical-center variable needed to refit those published ANCOVA models exactly.

## Checking the implementation

Run `R CMD build .` followed by `R CMD check --no-manual UnifiedEIFHCT_0.1.0.tar.gz`. The [package reference (PDF)](docs/downloads/reference.pdf) documents the inputs and return values. The package includes numerical and support checks under [tests](tests/). The estimators return empirical influence-function standard errors for independent mixture sampling. The clinical walkthrough uses the design-specific analytic variances. Participant bootstrap refitting remains available as an option.

The circle and square in the project mark denote the two conditional control means. The diamond locates their precision-weighted average.

