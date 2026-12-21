\name{aipw_hct}
\alias{aipw_rct}
\alias{aipw_ect}
\alias{aipw_hct}
\alias{aipw_r}
\alias{aipw_u}
\title{Estimate a trial-standardized contrast under three sampling designs}
\usage{
aipw_rct(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
         strata = NULL, cross_fitting = TRUE, os = "empirical")
aipw_ect(data, nuisance = NULL, W = NULL, fold = NULL, strata = NULL,
         cross_fitting = TRUE, os = "empirical", ps = "empirical")
aipw_hct(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
         control_mean = c("unrestricted", "restricted"), strata = NULL,
         cross_fitting = TRUE, os = "empirical", ps = "empirical")
}
\arguments{
  \item{control_mean}{For hybrid trials, \code{"unrestricted"} fits HCT-U with separate
  control means. Use \code{"restricted"} for HCT-R with a common conditional control mean.}
  \item{data}{One row per participant. \code{Y} is the numeric outcome.
  \code{A} equals one for active treatment and zero for control. \code{R} equals
  one for trial participants and zero for external controls. The RCT function
  accepts trial rows only and does not require the \code{R} column. The ECT
  function requires \code{A == R}. External controls always have \code{A == 0}.}
  \item{nuisance}{Optional data frame of numeric predictions, in exactly the same row
  order as \code{data}. RCT requires \code{e, m1, m10}. ECT requires \code{p, m0}.
  HCT-R requires \code{p, e, m1, mP, r_R}, with the pooled conditional control
  mean \code{mP} and positive working variance ratio \code{r_R}.
  Earlier prediction data frames can supply this ratio in \code{rho}.
  HCT-U requires \code{p, e, m1, m10, m0, v10, v0}.
  Within the retained design, \code{p} denotes the trial membership
  probability given covariates and \code{e} the known trial randomization
  probability. \code{m1}, \code{m10}, and \code{m0} are the respective
  outcome means in trial treatment, trial control, and external control
  conditional on the covariates. \code{v10} and \code{v0} are the conditional
  outcome variances of the internal and external controls. When supplied,
  do not also supply \code{W}, \code{fold}, or \code{e}.}
  \item{W}{Baseline covariates in participant order. Supply a vector, matrix,
  or data frame. For formulas, use the column names of the matrix or data frame.
  A vector has the column name \code{W}. A single baseline column name is also accepted.}
  \item{os}{Outcome mean learner. \code{"empirical"} (default) estimates a mean
  at each observed discrete covariate profile. \code{"GLM"} uses a Gaussian
  identity-link regression with main effects of all columns of \code{W}.
  A one-sided formula specifies a different predictor, e.g., \code{~ x + I(x^2)}.}
  \item{ps}{Trial participation learner for ECT and HCT. Choose a within-profile
  participation proportion (\code{"empirical"}, default), logistic regression
  (\code{"GLM"}), or a one-sided formula for its linear predictor.}
  \item{strata}{Legacy argument naming one baseline column. Omit when supplying \code{W}.}
  \item{fold}{Optional column name for user-defined evaluation folds.}
  \item{cross_fitting}{Logical. With \code{TRUE} (default), each participant's
  prediction uses other-fold records. Folds come from \code{fold}, then a data
  column named \code{fold} if available. Otherwise the function creates two random
  folds of nearly equal size using seed 1, independently of group membership
  and participant outcomes. With \code{FALSE},
  the built-in learner uses the full analysis sample. This argument only affects
  the built-in learner. Supplied nuisance predictions are used as provided.}
  \item{e}{For built-in fits, the known randomization probability
  for HCT or RCT, supplied as a scalar or numeric vector of length
  \code{nrow(data)}, strictly between zero and one. For fully empirical HCT fits,
  it must be constant within each covariate level, but may differ across levels.
  It is not estimated.
  ECT does not use randomization probabilities.}
}
\description{
Evaluate the design-specific augmented inverse probability weighted estimate
with supplied nuisance predictions or built-in empirical and regression learners.
For HCT-U the precision share is itself a
function of the observed-data law. The unrestricted influence function accounts
for its dependence on trial membership and both control-group variances.
}
\details{
The compatibility functions \code{aipw_r} and \code{aipw_u} select the
restricted and unrestricted control means, respectively.

Let \eqn{n_1}, \eqn{n_{1,0}}, and \eqn{n_0} be the treated trial,
internal-control, and external-control counts after any eligibility restriction.
The total analyzed sizes are
\eqn{n_{\mathrm{RCT}}=n_1+n_{1,0}}{n_RCT = n_1 + n_10},
\eqn{n_{\mathrm{ECT}}=n_1+n_0}{n_ECT = n_1 + n_0}, and
\eqn{n_{\mathrm{HCT}}=n_1+n_{1,0}+n_0}{n_HCT = n_1 + n_10 + n_0}.
We divide the estimating-equation numerator by the trial count. This count is
\eqn{n_{\mathrm{RCT}}}{n_RCT} in RCT, \eqn{n_1} in ECT, and \eqn{n_R=n_1+n_{1,0}}{n_R = n_1 + n_10} in HCT.
Dividing the trial count by the design's total size gives the empirical trial fraction,
which is already incorporated into \code{influence}.

Write \eqn{E_R} for expectation over the trial covariates.
RCT estimates \eqn{E_R[m_1(X)-m_{1,0}(X)]}{E_R[m1(X) - m10(X)]}.
ECT estimates \eqn{E_R[m_1(X)-m_0(X)]}{E_R[m1(X) - m0(X)]} under the single-arm trial
and external control sampling law. The \code{p} predictions must represent this
law when internal trial controls are removed. External control support is
required throughout the ECT trial population.
HCT-R assumes equal conditional means for internal and external controls on
shared support, and estimates the trial effect using their common regression
\code{mP}. For the built-in fit, average the squared residuals about this
pooled mean separately in each control source. The ratio of the internal to
external averages gives one positive working ratio \code{r_R} per training fold.
Write \eqn{r_R}{r_R} for its positive, finite probability limit. The population
share is \eqn{\lambda_R(x)=\lambda(x;r_R)}{lambda_R(x) = lambda(x; r_R)}.
Efficient weighting requires the true conditional variance ratio. With the same variance ratio,
the restricted score equals the unrestricted score evaluated at
\code{m10 = m0 = mP}. It contains only
standardization and the three outcome-residual components.
If the two control means differ, residuals about the pooled mean generally
have nonzero means within each source. Their conditional second moments
include the squared distance from the source mean to the pooled mean.
The restricted-model standard error then has no automatic trial-effect interpretation.
HCT-U estimates
\eqn{\widetilde\theta_{\lambda^{\ast}}=E_R[m_1(X)-\lambda^{\ast}(X)m_{1,0}(X)-\{1-\lambda^{\ast}(X)\}m_0(X)]}{theta_tilde_lambda* = E_R[m1(X) - lambda*(X)*m10(X) - (1-lambda*(X))*m0(X)]}.
Here \eqn{\lambda^{\ast}(x)=\lambda(x;r(x))}{lambda*(x) = lambda(x; r(x))}. See \code{\link{precision_share}}.
If the two control means differ, the HCT-U and ECT contrasts can differ from
the treatment effect in the trial population.

Prespecify which covariate profiles both sources can supply. On shared
support, every fitted \code{p} must satisfy \code{0 < p < 1}. The built-in
participation fits require this throughout. With supplied predictions,
reserve the endpoints for structural boundaries. An empty training cell
alone does not establish such a boundary.
With trial-only HCT support (\code{p == 1}), the internal share is one
and the external mean and control variances may be \code{NA_real_}.
At external-only profiles (\code{p == 0}), HCT and ECT contributions are zero
and the nuisance columns other than \code{p} may be \code{NA_real_}.
For HCT-R, \code{mP} is the internal control regression at trial-only profiles;
\code{r_R} can be missing there and at external-only profiles.
Where the two sources overlap, both HCT-U variances and the HCT-R ratio must be
finite and strictly positive.
HCT and RCT require \code{0 < e < 1} on trial support.

The RCT uses separate treatment and internal control regressions. The ECT fits
its external control mean and its own two-group trial participation probability.
HCT-U fits the two control means separately. Within each control source it
regresses raw squared residuals on the main effects of \code{W} using a log
link and quasi-Gamma variance function. With one binary covariate, its fitted
variance at each level equals the average squared residual at that level in
that source. These two conditional variances enter the unrestricted score. The supplied
treatment allocation probability \code{e} is known by design.

The empirical outcome and participation fits use training records at the same
discrete profile. Each evaluated profile needs the relevant training groups.
A GLM or a specified formula uses the training records for that component
across covariate profiles. Supply held-out nuisance predictions to use other learners.

The reported standard error treats participants as independent draws under the
corresponding observation law. Its validity requires appropriate moments, nuisance
convergence rates, and control of the empirical process. Full-sample learning
requires conditions appropriate to the chosen learner.
For fixed finite strata with positive cell probabilities, adequate moments,
and positive control variances, the cell fits are regular parametric estimates.
Cross-fitting alone does not guarantee interval coverage. Fixed arm or source counts, clustering, or a different
sampling law may call for a design-specific variance calculation. For HCT-R,
a correct common-mean restriction and negligible weighted product of the source
and common-mean estimation errors are needed in addition to score convergence.
A positive working ratio need not equal the true ratio for consistency under
these conditions, but its interval need not attain the efficiency bound.
The runnable installed example fits all nuisance functions on synthetic data:
\code{source(system.file("examples", "three-designs.R", package = "UnifiedEIFHCT"))}.
}
\value{
A list with scalar \code{estimate} and \code{se}, a named numeric
\code{summary} vector with \code{estimate}, \code{se}, \code{lower}, and
\code{upper} for the normal 95\% Wald interval, the vector \code{influence}
of estimated centered influence values, and a data frame \code{components}
whose row sums equal \code{influence}. \code{se} is the sample standard
deviation of \code{influence} divided by \eqn{\sqrt{n_d}}{sqrt(n_d)},
where \eqn{n_d=\mathrm{nrow}(data)}{n_d = nrow(data)} is the total analyzed
size for that function's design (\code{NA} for a single observation).
In HCT the denominator is \eqn{\sqrt{n_{\mathrm{HCT}}}}{sqrt(n_HCT)}.
Both hybrid options also return the fitted internal control
share \code{lambda}. It is \eqn{\widehat\lambda_R(X_i)}{lambda_R_hat(X_i)} for AIPW-R
and \eqn{\widehat\lambda^{\ast}(X_i)}{lambda_star_hat(X_i)} for AIPW-U.
Under HCT-U, \code{source_probability},
\code{internal_variance}, and \code{external_variance} are the corrections
for the estimated borrowing weight.
}
\examples{
data("hybrid_trial", package = "UnifiedEIFHCT")
randomized <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)
rct <- aipw_rct(randomized, W = randomized["x"],
      cross_fitting = TRUE, e = 0.5, os = "GLM")
ect <- aipw_ect(external_comparison, W = external_comparison["x"],
      cross_fitting = TRUE, os = "GLM", ps = "GLM")
hct_r <- aipw_hct(hybrid_trial, W = hybrid_trial["x"],
      cross_fitting = TRUE, e = 0.5, control_mean = "restricted", os = "GLM", ps = "GLM")
hct_u <- aipw_hct(hybrid_trial, W = hybrid_trial["x"],
      cross_fitting = TRUE, e = 0.5, control_mean = "unrestricted", os = "GLM", ps = "GLM")
rbind(RCT = rct$summary, ECT = ect$summary,
      "HCT-R" = hct_r$summary, "HCT-U" = hct_u$summary)

# Supplied nuisance predictions remain supported.
d <- data.frame(R = c(1, 1, 1, 1, 0, 0), A = c(1, 1, 0, 0, 0, 0),
                Y = c(3, 5, 2, 4, 1, 3))
eta <- data.frame(p = rep(2/3, 6), e = 0.5, m1 = 4, m10 = 3, m0 = 2,
                  v10 = 1, v0 = 1)
common <- data.frame(p = eta$p, e = eta$e, m1 = eta$m1, mP = 2.5, rho = 1)
aipw_rct(d[d$R == 1, ], eta[d$R == 1, ])$estimate
keep <- d$A == d$R
aipw_ect(d[keep, ], data.frame(p = rep(0.5, 4), m0 = 2))$estimate
aipw_hct(d, common, control_mean = "restricted")$estimate
aipw_hct(d, eta, control_mean = "unrestricted")$estimate
}
\seealso{\code{\link{precision_share}}}
