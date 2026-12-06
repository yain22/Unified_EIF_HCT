<img src="man/figures/logo.svg" align="right" alt="Two source means and their precision-weighted average" width="100">

# Unified_EIF_HCT

**UnifiedEIFHCT** is an R package for randomized controlled trials (RCTs), externally controlled single-arm trials (ECTs), and hybrid randomized controlled trials (HCTs). Its hybrid estimator, AIPW-U, allows randomized and external controls with the same baseline characteristics to have different mean outcomes. It estimates the treatment contrast defined by their precision-weighted control mean.

The **Website** link in the repository's About panel opens the illustrated methods guide. To use R directly, start with the [worked example](inst/examples/three-designs.R) or [reproduce the CGM table](#clinical-application).

## Methods and guides

| Design | Comparison | R implementation |
| --- | --- | --- |
| RCT | Compare the two randomized arms, adjusting to the trial covariate distribution. | [`aipw_rct()`](R/estimators.R) |
| ECT | Compare the treated trial cohort with external controls, standardized to the treated trial population. The source probabilities belong to this two-group design. | [`aipw_ect()`](R/estimators.R) |
| HCT | Compare treated outcomes with a precision-weighted average of the randomized and external control means. The influence function accounts for the source probabilities and both control variances. | [`aipw_u()`](R/estimators.R) and [`precision_share()`](R/precision_share.R) |

## Installation

From a local checkout of this repository, run `R CMD INSTALL .` in a terminal. Alternatively, download the [R source package](docs/downloads/UnifiedEIFHCT_0.1.0.tar.gz) and install it from R.

```r
install.packages(file.choose(), repos = NULL, type = "source")
library(UnifiedEIFHCT)
```

## Worked HCT example

Suppose half the records come from a trial and half the trial participants receive control. With equal within-source variances, the expected ratio of randomized to external controls is one to two. The randomized controls therefore supply one third of the comparator.

```r
library(UnifiedEIFHCT)
internal <- precision_share(p = 0.5, e = 0.5, v10 = 1, v0 = 1)
control <- internal * 0 + (1 - internal) * (-1)
1 - control
# 1.666667
```

Here the treated mean is 1, the randomized control mean is 0, and the external control mean is −1. The trial-only contrast is 1. The [complete R example](inst/examples/three-designs.R) evaluates the augmented estimators and their participant-level influence functions. In applications, supply nuisance predictions in participant order. For cross-fitting, each prediction must come from a fit that excluded that participant.

## Clinical application

The CGM study uses randomized trial data in type 1 diabetes with external controls from the T1D Exchange registry. AIPW-U gave a six-month change in HbA1c of −0.278 percentage points for CGM versus its weighted comparator (95% interval −0.374 to −0.182). The corresponding trial-only augmented estimate was −0.228 (−0.330 to −0.126).

Run `Rscript replication/clinical/table.R` from the repository root to reconstruct the reported intervals from the [aggregate estimates and bootstrap standard errors](replication/clinical/cgm-estimates.csv). The standard errors summarize 2,000 refits. To refit the estimators using authorized patient records, follow the [clinical analysis instructions](replication/clinical/README.md). Individual patient records are available from their respective data custodians under their access terms. [JDRF data](https://public.jaeb.org/dataset/563) · [T1D Exchange data](https://public.jaeb.org/dataset/536)

## Checking the implementation

Run `R CMD build .` followed by `R CMD check --no-manual UnifiedEIFHCT_0.1.0.tar.gz`. The [package reference (PDF)](docs/downloads/reference.pdf) documents the inputs and return values. The package includes numerical and support checks under [tests](tests/). The estimators return empirical influence-function standard errors for independent mixture sampling. The clinical table uses a design-stratified bootstrap.

The circle and square in the project mark denote the two conditional control means. The diamond locates their precision-weighted average.

