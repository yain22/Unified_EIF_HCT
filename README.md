<img src="man/figures/logo.svg" align="right" alt="Two source means and their precision-weighted average" width="100">

# UnifiedEIFHCT

**UnifiedEIFHCT** estimates treatment contrasts in randomized (RCT), externally controlled (ECT) and hybrid (HCT) trials with continuous outcomes. Version 0.3.6 provides four augmented inverse probability weighting (AIPW) analyses. It also implements **augmented calibration weighting (ACW)** and **adaptive lasso** for hybrid trials.

[Guide](docs/index.html) · [Installation](#installation) · [Six estimates](#four-estimator-quickstart) · [Clinical application](#clinical-application) · [Interactive lessons](#interactive-lessons) · [Notation](#from-the-paper-to-r) · [Code and results](#reproduce-the-sim-review)

## Calibration and selective borrowing

Section 5 asks two questions. Can external controls reproduce the trial's baseline covariate totals? After weighting, do the two control sources have comparable outcomes at the same covariate values?

- **HCT-R ACW** balances the specified baseline functions, including an intercept. It fits the control regression to internal controls and uses that prediction to center both sources' residuals. With a common conditional control mean, known allocation, overlap and the stated regularity conditions, correct participation odds or a correct control regression suffices for consistency. Balance alone cannot establish the common mean.
- **HCT-R Adaptive Lasso** uses all external records for calibration and initial fits, then keeps selected residuals for the final correction. A zero penalized coefficient **includes** the record in that correction. HCT-R indicates the common control mean assumed for borrowing.

The distinction between a fitted mean difference and an individual residual matters here. [Gao et al. (2025)](https://doi.org/10.1093/biomet/asae069) shrink the estimated conditional differences and account for retention in the control weight. The examples in Sections 6 and 7 reproduce the pre-matching calculation in `SelectiveIntegrative` 0.5. It uses those differences to set the penalties, shrinks individual residuals, and changes the variance ratio and omits the retention probability in the control weight. Supporting Information S2.11 describes the calculation.

## Installation

Download the [0.3.6 source package](docs/downloads/UnifiedEIFHCT_0.3.6.tar.gz) and [worked example](docs/downloads/worked-example.R) to the same folder. Start R there. The package requires `withr` (at least 2.5.0). The additional hybrid comparisons require the optional packages `glmnet`, `MASS` and `nleqslv`.

```r
install.packages(c("withr", "glmnet", "MASS", "nleqslv"))
install.packages("UnifiedEIFHCT_0.3.6.tar.gz", repos = NULL, type = "source")
library(UnifiedEIFHCT)
demo(six_estimators, ask = FALSE)
```

Alternatively, run `source("worked-example.R")` with the installed package. See the [reference manual](docs/downloads/reference.pdf) and the [comparison functions](docs/downloads/gao-comparators.R).

<details>
<summary>Earlier archived source packages</summary>

Earlier source packages are available for [0.2.12](docs/downloads/UnifiedEIFHCT_0.2.12.tar.gz), [0.2.11](docs/downloads/UnifiedEIFHCT_0.2.11.tar.gz), [0.2.10](docs/downloads/UnifiedEIFHCT_0.2.10.tar.gz), [0.2.9](docs/downloads/UnifiedEIFHCT_0.2.9.tar.gz), [0.2.6](docs/downloads/UnifiedEIFHCT_0.2.6.tar.gz), [0.2.5](docs/downloads/UnifiedEIFHCT_0.2.5.tar.gz), [0.2.4](docs/downloads/UnifiedEIFHCT_0.2.4.tar.gz), [0.2.3](docs/downloads/UnifiedEIFHCT_0.2.3.tar.gz), [0.2.2](docs/downloads/UnifiedEIFHCT_0.2.2.tar.gz), [0.2.1](docs/downloads/UnifiedEIFHCT_0.2.1.tar.gz), [0.2.0](docs/downloads/UnifiedEIFHCT_0.2.0.tar.gz), and [0.1.0](docs/downloads/UnifiedEIFHCT_0.1.0.tar.gz).

</details>

<a id="four-estimator-quickstart"></a>

## Worked example across four settings

Section 6 uses `hybrid_trial` with 1,080 treated participants, 995 internal controls and 1,925 external controls. The RCT uses 2,075 randomized participants. The ECT compares the treated participants with external controls, using 3,005 records. Each hybrid analysis starts from all 4,000 records and standardizes to the randomized participants.

```r
data("hybrid_trial")
extra <- gao_comparators(hybrid_trial, "x")
extra[c("estimator", "estimate", "analytic_se", "lower", "upper", "retained")]
```

| Analysis | Estimate | SE | Lower 95% limit | Upper 95% limit |
| --- | ---: | ---: | ---: | ---: |
| RCT AIPW | 0.935 | 0.044 | 0.850 | 1.021 |
| ECT AIPW | 0.980 | 0.043 | 0.896 | 1.065 |
| HCT-R AIPW | 0.961 | 0.038 | 0.886 | 1.036 |
| HCT-U AIPW | 0.956 | 0.038 | 0.881 | 1.031 |
| HCT-R ACW | 0.961 | 0.038 | 0.886 | 1.036 |
| HCT-R Adaptive Lasso | 0.935 | 0.032 | 0.874 | 0.997 |

The four AIPW fits use the five supplied folds and influence-function SEs. ACW and the selective fit use the full shared sample and working SEs. In this simulation both conditional control means equal 1 + x. ACW uses all 1,925 external residuals. Adaptive lasso keeps 38, all at `x = 0`. The other 1,887 records also come from profiles with equal population means. The narrower adaptive lasso interval misses the true effect of 1 and omits selection uncertainty.

[Simulated records (CSV)](docs/downloads/hybrid-trial.csv) · [Full replication script](replication/four-settings/worked-example.R)

For the four AIPW fits, supply baseline predictors in `W` and, for randomized participants in the RCT and HCT analyses, the known treatment probability in `e`. The example uses `os = "GLM"` for linear outcome regressions and `ps = "GLM"` for logistic trial participation. With `cross_fitting = TRUE`, each observation is scored using models fitted on the other folds. The HCT-U fit models squared residuals separately in the two control groups.

## Interactive lessons

| Question | Explore in the browser | Reproduce in R |
| --- | --- | --- |
| How do calibration and selection affect borrowing? | [Compare two external records](docs/index.html#borrowing) | [Six fits](docs/downloads/worked-example.R) |
| How does adjustment change the randomized comparison? | [RCT ANOVA and ANCOVA](docs/lessons/designs/rct.html) | [Randomized comparison](docs/lessons/designs/examples/rct.R) |
| Who supplies the control outcomes in a single-arm trial? | [ECT comparison and source odds](docs/lessons/designs/ect.html) | [External comparison](docs/lessons/designs/examples/ect.R) |
| How do the control means and variances affect borrowing? | [HCT-R and HCT-U side by side](docs/lessons/designs/hct.html) | [Hybrid borrowing](docs/lessons/designs/examples/hct.R) |
| How do the target and its uncertainty change across models? | [Four observed-data models](docs/lessons/eif/eif-models.html) · [Efficiency bounds](docs/lessons/eif/efficiency-bounds.html) · [Check an influence function](docs/lessons/eif/eif-lab.html) | [Model reductions](docs/lessons/eif/examples/model-reductions.R) · [Bounds](docs/lessons/eif/examples/efficiency-bounds.R) |
| What happens to power and false-positive rates at a planned enrollment? | [Planning calculator](docs/lessons/planning/design-lab.html) · [Protocol-to-analysis walkthrough](docs/lessons/planning/trial-workflow.html) | [Fixed-weight planning calculation](docs/lessons/planning/planning.Rmd) |

The planning calculator uses a prespecified borrowing weight. The simulation studies evaluate the review's four AIPW estimators.

## From the paper to R

The statistical target is a population quantity. A hat marks the estimate computed from the data. In each row, $`\mathbb{E}_R`$ averages over the trial participants in that analysis. Table 1 of the review compares these four settings.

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
| Section 5 · Calibration and selection | [ACW and adaptive lasso code](docs/downloads/gao-comparators.R) · [Guide](docs/index.html#borrowing) |
| Section 6 · Worked example | [Six estimates](replication/four-settings/worked-example.R) · [Two additional fits](replication/hybrid-comparators.csv) |
| Section 7 · CGM | [Clinical guide](replication/clinical/README.md) · [Four AIPW rows](replication/clinical/cgm-analytic-estimates.csv) · [Two hybrid comparisons](replication/cgm-comparators.csv) · [Allocation sensitivity](replication/clinical/allocation-sensitivity.R) |
| Supporting Information S3.1 · Four-estimator comparison | [Simulation settings, allocation experiments and aggregate results](replication/four-settings/README.md) |
| S3.2 · Covariate adjustment in the RCT | [RCT covariate-adjustment simulation](replication/four-settings/rct-adjustment.R) · [Results](replication/four-settings/rct-adjustment-results.csv) |
| S3.3 · Double robustness in ECT and HCT-R | [Nuisance-model experiments](replication/four-settings/double-robustness.R) · [Results](replication/four-settings/double-robustness-results.csv) |
| S3.4 · Coverage and local robustness in HCT-U | [Fixed-target coverage](replication/simulation/README.md) · [Local robustness experiment](replication/four-settings/local-robustness.R) · [Local robustness results](replication/four-settings/local-robustness-results.csv) |

## Clinical application

Figure 10 reports six-month changes in HbA1c, in percentage points, as continuous glucose monitoring (CGM) minus standard monitoring. Negative estimates favor CGM. The randomized and hybrid analyses average over all 442 trial participants. The ECT averages over the 228 eligible participants assigned to CGM.

| Analysis | Estimate | SE | Nominal 95% interval |
| --- | ---: | ---: | ---: |
| RCT AIPW | −0.232 | 0.055 | −0.339 to −0.124 |
| ECT AIPW | −0.360 | 0.061 | −0.480 to −0.240 |
| HCT-R AIPW | −0.275 | 0.052 | −0.376 to −0.174 |
| HCT-U AIPW | −0.295 | 0.055 | −0.402 to −0.188 |
| HCT-R ACW | −0.264 | 0.050 | −0.363 to −0.166 |
| HCT-R Adaptive Lasso | −0.230 | 0.046 | −0.321 to −0.140 |

The AIPW fits use five folds. The two additional analyses calibrate 273 registry controls to 440 trial participants on shared support and add randomized AIPW contributions for two trial-only participants. ACW uses all 273 registry residuals. Adaptive lasso retains five. Both use working SEs. The selective interval holds the chosen set fixed. All six clinical intervals are exploratory.

[Four AIPW estimates](docs/downloads/cgm-analytic-estimates.csv) · [Two additional estimates](docs/downloads/cgm-comparators.csv) · [Clinical code](docs/downloads/clinical-code.zip)

To refit the comparisons, obtain authorized access to the two datasets through the [Jaeb diabetes catalog](https://public.jaeb.org/datasets/diabetes). The package contains no clinical participant records.

| Source | Dataset ZIP |
| --- | --- |
| [JDRF CGM randomized trial](https://public.jaeb.org/dataset/563) | `RT_CGM_Randomized_Clinical_Trial.zip` |
| [T1D Exchange Registry](https://public.jaeb.org/dataset/536) | `T1DXRegistry_2025-03-28.zip` |

Choose the trial ZIP first, then the registry ZIP. Extracted directories also work.

```r
library(UnifiedEIFHCT)
trial_source <- file.choose()
registry_source <- file.choose()
cohort <- prepare_cgm_cohort(trial_source, registry_source)
aipw <- analyze_cgm(cohort)
extra <- gao_cgm(cohort)
print(aipw, row.names = FALSE, digits = 5)
print(extra, row.names = FALSE, digits = 5)
```

The optional `include_comparators = TRUE` argument in `analyze_cgm()` adds the randomized ANOVA and ANCOVA fits. Use `gao_cgm()` for ACW and adaptive lasso.

## Sample sizes and trial standardization

Write `n_1`, `n_{1,0}`, and `n_0` for the treated trial, internal-control, and external-control counts in the records retained for an analysis.

| Design | Total records analyzed | Trial count dividing the estimating-equation numerator |
| --- | --- | --- |
| RCT | `n_RCT = n_1 + n_{1,0}` | `n_RCT` |
| ECT | `n_ECT = n_1 + n_0` | `n_1` |
| HCT-R or HCT-U | `n_HCT = n_1 + n_{1,0} + n_0` | `n_R = n_1 + n_{1,0}` |

Each AIPW scorer's `se` is `sd(influence) / sqrt(n_d)`, where `n_d` counts all records analyzed under that design. The influence values already include division by the observed trial fraction. For the ECT this fraction is $`\widehat{\pi}_{R,E}=n_1/(n_1+n_0)`$, where $`n_1`$ counts trial participants and $`n_0`$ counts external controls. Recompute counts after any design-specific eligibility restriction. In the clinical example, `n_RCT = 442`, `n_ECT = 501`, and `n_HCT = 715`. The HCT trial count is 442 and the ECT trial count is 228. The simulation CSV column `N` is an alias for the generated `n_HCT`.

## Nuisance-prediction inputs

For your own records, pass an outcome data frame and a nuisance-prediction data frame in the same row order.

| Function | Nuisance columns |
| --- | --- |
| `aipw_rct(data, nuisance)` | `e, m1, m10` for trial records only |
| `aipw_ect(data, nuisance)` | `p, m0` for treated trial and external records only |
| `aipw_hct(data, nuisance, control_mean = "restricted")` | `p, e, m1, mP, r_R` |
| `aipw_hct(data, nuisance, control_mean = "unrestricted")` | `p, e, m1, m10, m0, v10, v0` |

In the RCT and HCT, `e` is the known treatment probability within the trial. In the clinical HCT analysis the reference allocation is 0.5.

Prespecify which profiles both sources can supply. On shared support, require `0 < p < 1` for every prediction and finite, positive `v10` and `v0` for HCT-U or `r_R` for HCT-R. With supplied predictions, reserve `p = 1` for trial-only HCT profiles and `p = 0` for external-only profiles. A missing source in a training fold does not establish a structural boundary. The built-in participation fits require interior probabilities throughout.

For HCT-R, the input column `r_R` gives one fitted ratio of mean squared residuals about the pooled regression per training fold. The earlier name `rho` is accepted for compatibility. Write $`r_R=\operatorname{plim}\widehat r_R`$ for its positive, finite population limit. With a correctly fitted common mean and consistent residual moments, it equals the ratio of the two group averages of the conditional variances. If the means differ, each group’s mean squared residual includes the squared gap between its own mean and the pooled regression, averaged over that source.

The population shares are $`\lambda_R(x)=\lambda(x;r_R)`$ for AIPW-R and $`\lambda^\ast(x)=\lambda(x;r(x))`$ for AIPW-U. Their difference $`w(x)=\lambda_R(x)-\lambda^\ast(x)`$ is the change in external share from AIPW-R to AIPW-U. Set $`w(x)=0`$ outside shared support.

For **HCT-U**, the estimator uses separate means and both variances. The fitted variance ratio, trial participation probability and treatment allocation determine the internal control share. The two variances also enter separate corrections for estimating that share. The difference between the statistical target and the trial effect is $`\widetilde{\theta}_{\lambda^\ast}-\theta=\mathbb{E}_R[\{1-\lambda^\ast(X)\}\{m_{1,0}(X)-m_0(X)\}]`$, with zero contribution at trial-only profiles.

Each AIPW function returns `estimate`, `se`, `summary`, `influence`, and `components`. Both options of `aipw_hct()` also return `lambda`. Fit any external nuisance predictions before calling the estimator. Mixture-sampling intervals require positivity, suitable nuisance convergence and finite influence-function variance. See the [clinical guide](replication/clinical/README.md) for limitations with fixed group counts.

<a id="paired-example"></a>

## Optional paired U–R analysis

`UR_test()` and `plot_ur()` provide a separate comparison of the restricted and unrestricted AIPW fits. They are optional package tools outside the six review estimates. The paired statistic uses the difference of influence contributions on the same participants and folds. A large p-value cannot establish equality of conditional means because differences can cancel across profiles.

$$
\widehat{D} = \widehat{\theta}_{\text{HCT-U}} - \widehat{\theta}_{\text{HCT-R}},
\qquad Z = \frac{\widehat{D}}{\widehat{\mathrm{SE}}(\widehat{D})}.
$$

Under independent mixture sampling, define the paired contribution and its estimated standard error as follows.

$$
\widehat{\psi}_D(O_i)=\widehat{\phi}_{\mathrm{HCT-U}}^{\mathrm{eff}}(O_i)-\widehat{\phi}_{\mathrm{HCT-R},r_R}(O_i),\qquad
\widehat{\mathrm{SE}}(\widehat D)=\frac{\operatorname{sd}_i\{\widehat{\psi}_D(O_i)\}}{\sqrt{n_{\mathrm{HCT}}}}.
$$

For the paired Wald calibration, the fitted contributions must consistently estimate their population limits in empirical mean square and the paired difference must have a nonzero first-order variance. This requires the working ratio and the true conditional ratio to differ with positive probability on shared support, along with the nuisance convergence, overlap and moment assumptions. See the [function reference](man/UR_test.Rd).

## Checking the implementation

To check the source tree, run `R CMD build .` followed by `R CMD check --no-manual UnifiedEIFHCT_0.3.6.tar.gz`. See the [package reference](docs/downloads/reference.pdf) and [tests](tests/).

The [localized path checks](tests/localized-paths.R) reproduce the derivative calculations in Sections S2.2 and S2.3 of the four-design review. With the package installed, run `Rscript tests/localized-paths.R`. They check the joint participation and outcome path, the external-only perturbation at equal control means, and matched shifts in the restricted model. The moment cutoff is used to construct paths and leaves the fitted estimators unchanged.

The [lesson checks](replication/check-lessons.R) compare the R examples and the clinical estimates with the downloadable results.

## License

The R package uses the MIT license specified in [DESCRIPTION](DESCRIPTION) and [LICENSE](LICENSE). The [research materials notice](LICENSE-replication.txt) covers the accompanying material outside the package.
