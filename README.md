<img src="man/figures/logo.svg" align="right" alt="Two source means and their precision-weighted average" width="100">

# UnifiedEIFHCT

**UnifiedEIFHCT** is an R package that estimates treatment contrasts in randomized, externally controlled and hybrid trials using augmented inverse probability weighting (AIPW). In a hybrid trial, the **paired U–R test** asks whether the data are compatible with a common mean outcome for internal and external controls at the same baseline profile.

**[Explore the paired U–R test](https://yain22.github.io/Unified_EIF_HCT/#lessons)** · [Run the example in R](#installation) · [Browse the lessons](#interactive-lessons) · [Match notation to R](#from-the-paper-to-r) · [Find code and results](#reproduce-the-sim-review)

<a id="paired-example"></a>

## Paired U–R test

In Figure 7 of the four-design review, we fit the same 4,000 participants twice, keeping both cross-fitting folds fixed. The restricted analysis (**HCT-R**) pools the control means. The unrestricted analysis (**HCT-U**) fits a separate mean for each source and combines them using precision weights. Each arrow runs from the restricted estimate to the unrestricted estimate.

[![Paired U–R test. With equal means the difference is −0.0066 and Z is −1.61. Changing only the external outcomes gives a difference of 0.0668 and Z of 4.39.](docs/assets/paired-comparison.svg)](Figure/paired-test.pdf)

The first example gives **p = 0.108**. In the second, subtracting one unit from each external outcome at `x = 0` and adding one at `x = 1` changes the external mean from 1 + x to 3x. The paired test now gives **p = 0.0000114**, evidence against a common conditional control mean. The dashed lines mark the two-sided 5% cutoffs. All calculations use unrounded fits.

**Why pair the estimates?** In the first example, each estimate has a standard error near 0.038. Their influence values have correlation 0.994. Subtracting the influence values participant by participant gives a paired standard error of 0.00411.

**What can the test miss?** Differences can cancel across profiles. A large p-value cannot establish that the conditional means agree. The interactive example shows how this can happen even when the means differ at every profile.

[Figure 7 (PDF)](Figure/paired-test.pdf) · [Both examples in R](replication/four-settings/worked-example.R) · [`UR_test()` reference](man/UR_test.Rd) · [Null simulations](replication/simulation/README.md#type-i-error-of-the-paired-hct-u-versus-hct-r-test-section-s35-table-s10) · [Clinical example](#clinical-application)

<details>
<summary>Test statistic, assumptions and interpretation</summary>

The null hypothesis is $`m_{1,0}(x)=m_0(x)`$ at almost every baseline profile shared by the two control sources. Theorem 4 of the hybrid-trial paper tests an implication of this restriction using the signed difference

$$
\widehat{D} = \widehat{\theta}_{\text{HCT-U}} - \widehat{\theta}_{\text{HCT-R}},
\qquad Z = \frac{\widehat{D}}{\widehat{\mathrm{SE}}(\widehat{D})}.
$$

Under independent mixture sampling, pair the fitted contributions from AIPW-U (23) and AIPW-R (20) by participant. For $`n_{\mathrm{HCT}}`$ observations the standard error in (25) uses the sample standard deviation of these differences.

$$
\widehat{\psi}_D(O_i)=\widehat{\phi}_{\mathrm{HCT-U}}^{\mathrm{eff}}(O_i)-\widehat{\phi}_{\mathrm{HCT-R},r_R}(O_i),\qquad
\widehat{\mathrm{SE}}(\widehat D)=\frac{\operatorname{sd}_i\{\widehat{\psi}_D(O_i)\}}{\sqrt{n_{\mathrm{HCT}}}}.
$$

Under the assumptions of Theorem 4, the paired Wald statistic is asymptotically standard normal when $`r_R\ne r(X)`$ with positive probability on shared support. AIPW-U is efficient for the hybrid contrast under Theorem 3. The AIPW-R influence function attains the HCT-R bound only when $`r_R=r(X)`$ almost surely on shared support. In that case the first-order difference vanishes, so the usual Wald calibration does not follow.

The U–R difference compares two fitted analyses. The displacement $`\widetilde{\theta}_{\lambda^\ast} - \theta`$ compares the HCT-U target with the trial effect. These can differ because HCT-R can also depart from the trial effect when the common-mean assumption fails. The clinical example uses a joint sandwich variance for fixed group counts.

</details>

## Installation

For the archived replication, download the [0.2.12 source package](docs/downloads/UnifiedEIFHCT_0.2.12.tar.gz) and the [standalone worked example](docs/downloads/worked-example.R) to the same folder. In a fresh R session, run the installation commands from that folder. If you use a newer release, keep this archived version in a separate library.

```r
install.packages("UnifiedEIFHCT_0.2.12.tar.gz", repos = NULL, type = "source")
library(UnifiedEIFHCT)
```

<details>
<summary>Earlier archived source packages</summary>

Earlier source packages are available for [0.2.11](docs/downloads/UnifiedEIFHCT_0.2.11.tar.gz), [0.2.10](docs/downloads/UnifiedEIFHCT_0.2.10.tar.gz), [0.2.9](docs/downloads/UnifiedEIFHCT_0.2.9.tar.gz), [0.2.6](docs/downloads/UnifiedEIFHCT_0.2.6.tar.gz), [0.2.5](docs/downloads/UnifiedEIFHCT_0.2.5.tar.gz), [0.2.4](docs/downloads/UnifiedEIFHCT_0.2.4.tar.gz), [0.2.3](docs/downloads/UnifiedEIFHCT_0.2.3.tar.gz), [0.2.2](docs/downloads/UnifiedEIFHCT_0.2.2.tar.gz), [0.2.1](docs/downloads/UnifiedEIFHCT_0.2.1.tar.gz), [0.2.0](docs/downloads/UnifiedEIFHCT_0.2.0.tar.gz), and [0.1.0](docs/downloads/UnifiedEIFHCT_0.1.0.tar.gz).

</details>

<a id="four-estimator-quickstart"></a>

## Worked example across four settings

The [worked example for Sections 5.4 and 6 of the four-design review](replication/four-settings/worked-example.R) runs the four AIPW estimators and both U–R comparisons. The RCT uses the 2,075 randomized participants, the ECT uses 3,005 treated-trial and external records, and both HCTs use all 4,000 records.

With the standalone download, open `worked-example.R` and source it in an interactive R session to draw Figure 7. With a full checkout, run the following command from the repository root.

```r
source("replication/four-settings/worked-example.R")
```

| Analysis | Estimate | SE | Lower 95% limit | Upper 95% limit |
| --- | ---: | ---: | ---: | ---: |
| RCT AIPW | 0.935 | 0.044 | 0.850 | 1.021 |
| ECT AIPW | 0.987 | 0.043 | 0.903 | 1.072 |
| HCT-R AIPW | 0.963 | 0.038 | 0.888 | 1.038 |
| HCT-U AIPW | 0.956 | 0.038 | 0.881 | 1.031 |

The four AIPW fits reuse the fold labels supplied with the data. Each analysis trains on one fold and evaluates the other. The 95% Wald intervals use influence-function standard errors. The [simulated trial data](docs/downloads/hybrid-trial.csv) are also available as a CSV. To reproduce the randomized ANOVA and ANCOVA comparisons in Supporting Information S3.2, run `Rscript replication/four-settings/worked-example.R --rct-comparators`.

For regression fits, supply baseline predictors in `W` and, for randomized participants in the RCT and HCT analyses, the known treatment probability in `e`. The example uses `os = "GLM"` for linear outcome regressions and `ps = "GLM"` for logistic trial participation. With `cross_fitting = TRUE`, each observation is scored using models fitted on the other folds. The HCT-U fit models squared residuals separately in the two control groups.

## Interactive lessons

| Question | Explore in the browser | Reproduce in R |
| --- | --- | --- |
| What does the paired U–R test detect? | [Figure 7 and interpretation](#paired-example) | [Both paired comparisons](replication/four-settings/worked-example.R) |
| How does adjustment change the randomized comparison? | [RCT ANOVA and ANCOVA](https://yain22.github.io/Unified_EIF_HCT/lessons/designs/rct.html) | [Randomized comparison](docs/lessons/designs/examples/rct.R) |
| Who supplies the control outcomes in a single-arm trial? | [ECT comparison and source odds](https://yain22.github.io/Unified_EIF_HCT/lessons/designs/ect.html) | [External comparison](docs/lessons/designs/examples/ect.R) |
| How do the control means and variances affect borrowing? | [HCT-R and HCT-U side by side](https://yain22.github.io/Unified_EIF_HCT/lessons/designs/hct.html) | [Hybrid borrowing](docs/lessons/designs/examples/hct.R) |
| How do the target and its uncertainty change across models? | [Four observed-data models](https://yain22.github.io/Unified_EIF_HCT/lessons/eif/eif-models.html) · [Efficiency bounds](https://yain22.github.io/Unified_EIF_HCT/lessons/eif/efficiency-bounds.html) · [Check an influence function](https://yain22.github.io/Unified_EIF_HCT/lessons/eif/eif-lab.html) | [Model reductions](docs/lessons/eif/examples/model-reductions.R) · [Bounds](docs/lessons/eif/examples/efficiency-bounds.R) |
| What happens to power and false-positive rates at a planned enrollment? | [Planning calculator](https://yain22.github.io/Unified_EIF_HCT/lessons/planning/design-lab.html) · [Protocol-to-analysis walkthrough](https://yain22.github.io/Unified_EIF_HCT/lessons/planning/trial-workflow.html) | [Fixed-weight planning calculation](docs/lessons/planning/planning.Rmd) |

These lessons adapt teaching materials from the [companion project on prospective causal-gap sensitivity analysis](https://github.com/yain22/Unified_Semiparametric_HCT). The planning calculator illustrates a prespecified borrowing weight. The simulation studies evaluate the review's estimators.

## From the paper to R

The statistical target is a population quantity. A hat marks the AIPW estimate computed from the data. In each row, $`\mathbb{E}_R`$ averages over the trial participants in that analysis. For the hybrid designs, see Supporting Information Table S1 of the hybrid-trial paper. The four-design comparison appears in Table 1 of the review.

| Setting | Statistical target | AIPW estimate | R function and option |
| --- | --- | --- | --- |
| RCT | $`\mathbb{E}_{R}[m_{1}(X) - m_{1,0}(X)]`$ | $`\widehat{\theta}_{\mathrm{RCT}}`$ | `aipw_rct()` |
| ECT | $`\theta_{E} = \mathbb{E}_{R}[m_{1}(X) - m_{0,E}(X)]`$ | $`\widehat{\theta}_{\mathrm{ECT}}`$ | `aipw_ect()` |
| HCT-R | $`\mathbb{E}_{R}[m_{1}(X) - m_{\mathrm{pool}}(X)]`$ | $`\widehat{\theta}_{\text{HCT-R}}`$ | `aipw_hct()`<br>`control_mean = "restricted"` |
| HCT-U | $`\widetilde{\theta}_{\lambda^\ast} = \mathbb{E}_{R}[m_{1}(X) - \widetilde m(X;\lambda^\ast(X))]`$ | $`\widehat{\theta}_{\text{HCT-U}}`$ | `aipw_hct()`<br>`control_mean = "unrestricted"` |

Under the identification assumptions in Table 1 of the review, the first three targets equal the trial effect $`\theta`$ in their respective trial populations. In $`\widetilde{\theta}_{\lambda^\ast}`$, the subscript $`\lambda^\ast`$ denotes the entire function $`x\mapsto\lambda^\ast(x)`$. At each profile $`x`$, $`\widetilde m(x;\lambda^\ast(x))`$ uses the share assigned at that profile.

**ECT.** After selecting the trial treatment and external control groups, `p` and `m0` represent $`p_E(x)`$ and $`m_{0,E}(x)`$. The estimator uses the observed trial treatment outcomes directly.

**HCT.** The columns `m1`, `m10` and `m0` represent $`m_1(x)`$, $`m_{1,0}(x)`$ and $`m_0(x)`$. AIPW-R uses the pooled control mean `mP` ($`m_{\mathrm{pool}}(x)`$) and one working variance ratio `r_R` per training fold. AIPW-U uses the conditional ratio $`r(x)=v_{1,0}(x)/v_0(x)`$ from `v10` and `v0`.

### How much weight should each control group receive?

At a shared baseline profile $`x`$, let $`\lambda(x)\in[0,1]`$ be the internal control share. The external control share is $`1-\lambda(x)`$. The hybrid control mean is

$$
\widetilde m(x;\lambda(x))=\lambda(x)m_{1,0}(x)+\{1-\lambda(x)\}m_0(x).
$$

At a trial-only profile, $`\lambda(x)=1`$, so the hybrid mean equals the internal control mean. In HCT-R the two means agree on shared support, so the choice of share affects precision while leaving the mean unchanged.

At a fixed profile $`x`$, write $`p(x)`$ for the probability of trial participation and $`e(x)`$ for the probability of receiving treatment in the trial. The probabilities of observing an internal and an external control are $`s_{1,0}(x)=p(x)\{1-e(x)\}`$ and $`s_0(x)=1-p(x)`$, respectively. Center each outcome at its own group mean. Weight the internal control residual by $`\lambda(x)/s_{1,0}(x)`$ and the external control residual by $`\{1-\lambda(x)\}/s_0(x)`$. Both terms have conditional mean zero and their product is always zero, so the conditional variance of their sum is

$$
V_x\{\lambda(x)\}=\lambda(x)^2\frac{v_{1,0}(x)}{s_{1,0}(x)}+\{1-\lambda(x)\}^2\frac{v_0(x)}{s_0(x)}.
$$

For a scalar $`\rho>0`$ shared across profiles, define $`\lambda(x;\rho)=s_{1,0}(x)/\{s_{1,0}(x)+s_0(x)\rho\}`$. Even for a constant ratio, the share can vary with $`x`$. Equal conditional variances give $`\lambda(x;1)`$. Evaluating the rule at the true conditional ratio $`r(x)`$ gives the precision share.

For finite, positive conditional control variances, the precision contributions are $`J_{1,0}(x)=s_{1,0}(x)/v_{1,0}(x)`$ and $`J_0(x)=s_0(x)/v_0(x)`$. With $`r(x)=v_{1,0}(x)/v_0(x)`$, setting the derivative to zero gives the unique minimizer

$$
\lambda^\ast(x)=\lambda(x;r(x))=\frac{J_{1,0}(x)}{J_{1,0}(x)+J_0(x)}
=\frac{p(x)\{1-e(x)\}}{p(x)\{1-e(x)\}+\{1-p(x)\}r(x)}.
$$

`precision_share(p, e, v10, v0)` returns this share. For example, with equal control probabilities and conditional variances of 1 for internal controls and 4 for external controls, internal controls supply four fifths of the precision. In HCT-U, the minimum applies only to the control residual variance. When the means differ, varying the share can change the treatment contrast itself.

## Reproduce the SIM review

This repository accompanies *A Review of a Unified Semiparametric Framework for Randomized, Externally Controlled, and Hybrid Trials*, prepared for *Statistics in Medicine*.

| Where in the review | Code and results |
| --- | --- |
| Section 5.4 · Paired U–R test | [Test implementation](R/UR_test.R) · [Both examples](replication/four-settings/worked-example.R) · [Plotting code](Figure/paired-test.R) · [Figure 7](Figure/paired-test.pdf) |
| Section 6 · Worked example | [Four EIF-based AIPW estimates](replication/four-settings/worked-example.R) |
| Supporting Information S3.1 · Four-estimator comparison | [Simulation settings, allocation experiments and aggregate results](replication/four-settings/README.md) |
| S3.2 · Covariate adjustment in the RCT | [RCT covariate-adjustment simulation](replication/four-settings/rct-adjustment.R) · [Results](replication/four-settings/rct-adjustment-results.csv) |
| S3.3 · Double robustness in ECT and HCT-R | [Nuisance-model experiments](replication/four-settings/double-robustness.R) · [Results](replication/four-settings/double-robustness-results.csv) |
| S3.4 · Coverage and local robustness in HCT-U | [Fixed-target coverage](replication/simulation/README.md) · [Local robustness experiment](replication/four-settings/local-robustness.R) · [Local robustness results](replication/four-settings/local-robustness-results.csv) |
| S3.5 · Size of the paired U–R test | [Simulation settings](replication/simulation/README.md) · [Three equally likely groups](replication/simulation/paired-share-null.csv) · [Allocation sensitivity](replication/simulation/paired-share-allocation.csv) |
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

The cross-fitted HCT-R and HCT-U estimates are −0.270 (95% interval −0.371 to −0.168) and −0.296 (−0.412 to −0.180) HbA1c percentage points. Their [paired difference](replication/clinical/cgm-hybrid-contrast.csv) is −0.026 (SE 0.026, p = 0.315) at the reference allocation of 0.5. This calculation uses a joint sandwich variance for fixed group counts. Supporting Information Section S3.2 gives randomized ANOVA and ANCOVA comparisons with HC2 intervals. See the [clinical guide](replication/clinical/README.md) for eligibility, fitted models, variance assumptions, and prepared-data input. The [four-row aggregate file](replication/clinical/cgm-analytic-estimates.csv) and [four originally published JDRF intervals](replication/clinical/cgm-published-rct.csv) can be read separately without participant records.


## Sample sizes and trial standardization

Write `n_1`, `n_{1,0}`, and `n_0` for the treated trial, internal-control, and external-control counts in the records retained for an analysis.

| Design | Total records analyzed | Trial count dividing the estimating-equation numerator |
| --- | --- | --- |
| RCT | `n_RCT = n_1 + n_{1,0}` | `n_RCT` |
| ECT | `n_ECT = n_1 + n_0` | `n_1` |
| HCT-R or HCT-U | `n_HCT = n_1 + n_{1,0} + n_0` | `n_R = n_1 + n_{1,0}` |

Each scorer's `se` is `sd(influence) / sqrt(n_d)`, where `n_d` counts all records analyzed under that design. The influence values already include division by the observed trial fraction. For the ECT this fraction is $`\widehat{\pi}_{R,E}=n_1/(n_1+n_0)`$, where $`n_1`$ counts trial participants and $`n_0`$ counts external controls. Recompute counts after any design-specific eligibility restriction. In the clinical example, `n_RCT = 442`, `n_ECT = 501`, and `n_HCT = 715`. The HCT trial count is 442 and the ECT trial count is 228. The simulation CSV column `N` is an alias for the generated `n_HCT`.

## Nuisance-prediction inputs

For your own records, pass an outcome data frame and a nuisance-prediction data frame in the same row order:

| Function | Nuisance columns |
| --- | --- |
| `aipw_rct(data, nuisance)` | `e, m1, m10`; trial records only |
| `aipw_ect(data, nuisance)` | `p, m0`; treated trial and external records only |
| `aipw_hct(data, nuisance, control_mean = "restricted")` | `p, e, m1, mP, r_R` |
| `aipw_hct(data, nuisance, control_mean = "unrestricted")` | `p, e, m1, m10, m0, v10, v0` |

In the RCT and HCT, `e` is the known treatment probability within the trial. In the clinical HCT analysis the reference allocation is 0.5.

Prespecify which profiles both sources can supply. On shared support, require `0 < p < 1` for every prediction and finite, positive `v10` and `v0` for HCT-U or `r_R` for HCT-R. With supplied predictions, reserve `p = 1` for trial-only HCT profiles and `p = 0` for external-only profiles. A missing source in a training fold does not establish a structural boundary. The built-in participation fits require interior probabilities throughout.

For HCT-R, the input column `r_R` gives one fitted ratio of mean squared residuals about the pooled regression per training fold. The earlier name `rho` is accepted for compatibility. Write $`r_R=\operatorname{plim}\widehat r_R`$ for its positive, finite population limit. With a correctly fitted common mean and consistent residual moments, it equals the ratio of the two group averages of the conditional variances. If the means differ, each group’s mean squared residual includes the squared gap between its own mean and the pooled regression, averaged over that source.

The population shares are $`\lambda_R(x)=\lambda(x;r_R)`$ for AIPW-R and $`\lambda^\ast(x)=\lambda(x;r(x))`$ for AIPW-U. Their difference $`w(x)=\lambda_R(x)-\lambda^\ast(x)`$ is the change in external share from AIPW-R to AIPW-U. Set $`w(x)=0`$ outside shared support.

For **HCT-U**, the estimator uses separate means and both variances. The fitted variance ratio, trial participation probability and treatment allocation determine the internal control share. The two variances also enter separate corrections for estimating that share. The difference between the statistical target and the trial effect is $`\widetilde{\theta}_{\lambda^\ast}-\theta=\mathbb{E}_R[\{1-\lambda^\ast(X)\}\{m_{1,0}(X)-m_0(X)\}]`$, with zero contribution at trial-only profiles.

Each function returns `estimate`, `se`, `summary`, `influence`, and `components`. Both options of `aipw_hct()` also return `lambda`. Fit any external nuisance predictions before calling the estimator. Mixture-sampling intervals require positivity, suitable nuisance convergence and finite influence-function variance. For fixed group counts, see the [clinical variance calculation](replication/clinical/README.md).

## Checking the implementation

To check the archived 0.2.12 source tree, run `R CMD build .` followed by `R CMD check --no-manual UnifiedEIFHCT_0.2.12.tar.gz`. The [package reference (PDF)](docs/downloads/reference.pdf) documents the inputs and return values. The package includes numerical and support checks under [tests](tests/). The estimators return empirical influence-function standard errors for independent mixture sampling. The clinical walkthrough uses the design-specific analytic variances. Participant bootstrap refitting remains available as an option.

The [localized path checks](tests/localized-paths.R) reproduce the derivative calculations in Sections S2.2 and S2.3 of the four-design review. With the package installed, run `Rscript tests/localized-paths.R`. They check the joint participation and outcome path, the external-only perturbation at equal control means, and matched shifts in the restricted model. The moment cutoff is used to construct paths and leaves the fitted estimators unchanged.

The [lesson checks](replication/check-lessons.R) compare the design-specific R examples with the influence-function walkthrough and verify the clinical table against its downloadable results. GitHub runs these checks with the package tests.
