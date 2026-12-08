\name{aipw_u}
\alias{aipw_rct}
\alias{aipw_ect}
\alias{aipw_r}
\alias{aipw_u}
\title{Estimate a trial-standardized contrast under three sampling designs}
\usage{
aipw_rct(data, nuisance = NULL, strata = NULL, fold = NULL, e = NULL)
aipw_ect(data, nuisance = NULL, strata = NULL, fold = NULL)
aipw_r(data, nuisance = NULL, strata = NULL, fold = NULL, e = NULL)
aipw_u(data, nuisance = NULL, strata = NULL, fold = NULL, e = NULL)
}
\arguments{
  \item{data}{One row per participant. \code{Y} is the numeric outcome.
  \code{A} equals one for active treatment and zero for control. \code{R} equals
  one for trial participants and zero for external controls. The RCT function
  accepts trial rows only and does not require the \code{R} column. The ECT
  function requires \code{A == R}. External controls always have \code{A == 0}.}
  \item{nuisance}{Optional data frame of numeric predictions, in exactly the same row
  order as \code{data}. RCT requires \code{e, m1, m10}. ECT requires \code{p, m0}.
  HCT-R requires \code{p, e, m1, mP, rho}, with the pooled conditional control
  mean \code{mP} and positive working variance ratio \code{rho}.
  HCT-U requires \code{p, e, m1, m10, m0, v10, v0}.
  Within the retained design, \code{p} denotes the trial membership
  probability given covariates and \code{e} the known trial randomization
  probability. \code{m1}, \code{m10}, and \code{m0} are the respective
  outcome means in trial treatment, trial control, and external control
  conditional on the covariates. \code{v10} and \code{v0} are the conditional
  outcome variances of the internal and external controls. When supplied,
  do not also supply \code{strata}, \code{fold}, or \code{e}.}
  \item{strata}{With \code{nuisance = NULL}, the name of one discrete
  baseline-covariate column defining the fitting strata. No binning of
  continuous covariates is performed.}
  \item{fold}{With \code{nuisance = NULL}, the name of a column of prespecified
  evaluation-fold labels, with at least two distinct nonmissing values.
  Every nuisance prediction uses only records in the other folds.}
  \item{e}{With \code{nuisance = NULL}, the known randomization probability
  for HCT or RCT, supplied as a scalar or numeric vector of length
  \code{nrow(data)}, strictly between zero and one. For HCT convenience fits,
  it must be constant within each stratum, but may differ across strata.
  It is not estimated.
  ECT does not use randomization probabilities.}
}
\description{
Evaluate the design-specific augmented inverse probability weighted estimate
with supplied nuisance functions or cross-fitted discrete-stratum estimates.
For HCT-U the precision share is itself a
function of the observed-data law. The unrestricted influence function accounts
for its dependence on trial membership and both control-group variances.
}
\details{
Let \eqn{n_1}, \eqn{n_{1,0}}, and \eqn{n_0} be the treated trial,
internal-control, and external-control counts after any eligibility restriction.
The total analyzed sizes are
\eqn{n_{\mathrm{RCT}}=n_1+n_{1,0}}{n_RCT = n_1 + n_10},
\eqn{n_{\mathrm{ECT}}=n_1+n_0}{n_ECT = n_1 + n_0}, and
\eqn{n_{\mathrm{HCT}}=n_1+n_{1,0}+n_0}{n_HCT = n_1 + n_10 + n_0}.
The estimating-equation numerator is divided by the trial count:
all \eqn{n_{\mathrm{RCT}}} records in RCT, \eqn{n_1} in ECT, and
\eqn{n_1+n_{1,0}} in HCT. The empirical trial fraction is this count divided
by the design's total size. It is already incorporated into \code{influence}.

Write \eqn{E_R} for expectation over the trial covariates.
RCT estimates \eqn{E_R(m_1-m_{1,0})}{E_R(m1 - m10)}.
ECT estimates \eqn{E_R(m_1-m_0)}{E_R(m1 - m0)} under the single-arm trial
and external control sampling law. The \code{p} predictions must represent this
law when internal trial controls are removed. External control support is
required throughout the ECT trial population.
HCT-R assumes equal conditional means for internal and external controls on
shared support, and estimates the trial effect using their common regression
\code{mP}. The ratio \code{rho} gives internal variance divided by external
variance. It may be specified (for example, one) or consistently estimated;
efficient weighting requires the true ratio. With the same variance ratio,
the restricted score equals the unrestricted score evaluated at
\code{m10 = m0 = mP}. It contains only
standardization and the three outcome-residual components. Unequal true control means violate this restriction; the
restricted-model standard error then has no automatic trial-effect interpretation.
HCT-U estimates
\eqn{E_R[m_1-\lambda m_{1,0}-(1-\lambda)m_0]}{E_R[m1 - lambda*m10 - (1-lambda)*m0]}.
See \code{\link{precision_share}} for the weight.
If the two control means differ, the HCT-U and ECT contrasts can differ from
the treatment effect in the trial population.

With trial-only HCT support (\code{p == 1}), the internal share is one
and the external mean and control variances may be \code{NA_real_}.
At external-only profiles (\code{p == 0}), HCT and ECT contributions are zero
and the nuisance columns other than \code{p} may be \code{NA_real_}.
For HCT-R, \code{mP} is the internal control regression at trial-only profiles;
\code{rho} can be missing there and at external-only profiles.
Where the two sources overlap, both HCT-U variances and the HCT-R ratio must be
strictly positive.
HCT and RCT require \code{0 < e < 1} on trial support.

When \code{nuisance = NULL}, each held-out stratum is predicted from that
stratum's other-fold records. RCT fits its two arm means. ECT fits its external
control mean and its own two-group source proportion. HCT-R pools the control
mean, retains separate control variances for their ratio, and fits the treated
mean and HCT source proportion. HCT-U fits separate group means, separate
sample control variances, and the HCT source proportion. The input must already
be restricted to the chosen design, as in the example below.

Each RCT training cell requires one record in each arm. Each ECT cell requires
one treated trial record and one external control. Both HCT fits require at
least one treated record and two records in each control group.
HCT sample control variances must be positive and finite; HCT-R also requires
a positive finite ratio.
Strata and folds cannot have missing values. These requirements apply to
every evaluated stratum in every other-fold training sample. Inadequate cells
produce an error; no pooling, extrapolation, or propensity clipping is done.
Trial-only or external-only strata can instead use the supplied-prediction
interface and its support conventions above.

For continuous covariates or other learners, supply each participant's
\code{nuisance} predictions from a training sample excluding that participant's
evaluation fold. Flexible variance estimation needs a suitable training-only
residual procedure. The standard error treats
participants as independent draws under the corresponding observation law. Its
large-sample justification requires finite influence-function variance,
consistent nuisance predictions with negligible first-order remainder, and
valid control of the empirical process (e.g., a fixed number of prespecified
folds with proportional sizes and suitable nuisance convergence rates).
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
It is not divided by the square root of the trial count again. Both HCT functions also return the internal precision
share \code{lambda}. Under HCT-U, \code{source_probability},
\code{internal_variance}, and \code{external_variance} are the corrections
for the estimated borrowing weight.
}
\examples{
data("hybrid_trial", package = "UnifiedEIFHCT")
randomized <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)
rct <- aipw_rct(randomized, strata = "x", fold = "fold", e = 0.5)
ect <- aipw_ect(external_comparison, strata = "x", fold = "fold")
hct_r <- aipw_r(hybrid_trial, strata = "x", fold = "fold", e = 0.5)
hct_u <- aipw_u(hybrid_trial, strata = "x", fold = "fold", e = 0.5)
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
aipw_r(d, common)$estimate
aipw_u(d, eta)$estimate
}
\seealso{\code{\link{precision_share}}}
