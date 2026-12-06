\name{aipw_u}
\alias{aipw_u}
\alias{aipw_rct}
\alias{aipw_ect}
\title{Estimate a trial-standardized contrast under three sampling designs}
\usage{
aipw_u(data, nuisance)
aipw_rct(data, nuisance)
aipw_ect(data, nuisance)
}
\arguments{
  \item{data}{One row per participant. \code{Y} is the numeric outcome.
  \code{A} equals one for active treatment and zero for control. \code{R} equals
  one for trial participants and zero for external controls. The RCT function
  accepts trial rows only and does not require the \code{R} column. The ECT
  function requires \code{A == R}. External controls always have \code{A == 0}.}
  \item{nuisance}{A data frame of numeric predictions, in exactly the same row
  order as \code{data}. HCT requires \code{p, e, m1, m10, m0, v10, v0}.
  RCT requires \code{e, m1, m10}. ECT requires \code{p, m0}.
  Within the retained design, \code{p} denotes the trial membership
  probability given covariates and \code{e} the known trial randomization
  probability. \code{m1}, \code{m10}, and \code{m0} are the respective
  outcome means in trial treatment, trial control, and external control
  conditional on the covariates. \code{v10} and \code{v0} are the conditional
  outcome variances of the internal and external controls.}
}
\description{
Evaluate the design-specific augmented inverse probability weighted estimate
with supplied nuisance functions. For HCT the precision share is itself a
function of the observed-data law. The unrestricted influence function accounts
for its dependence on trial membership and both control-group variances.
}
\details{
Write \eqn{E_R} for expectation over the trial covariates.
RCT estimates \eqn{E_R(m_1-m_{1,0})}{E_R(m1 - m10)}.
ECT estimates \eqn{E_R(m_1-m_0)}{E_R(m1 - m0)} under the single-arm trial
and external control sampling law. The \code{p} predictions must represent this
law when internal trial controls are removed. External control support is
required throughout the ECT trial population.
HCT estimates
\eqn{E_R[m_1-\lambda m_{1,0}-(1-\lambda)m_0]}{E_R[m1 - lambda*m10 - (1-lambda)*m0]}.
See \code{\link{precision_share}} for the weight. If the two control means
differ, the HCT and ECT contrasts can differ from the treatment effect in the
trial population.

With trial-only HCT support (\code{p == 1}), the internal share is one
and the external mean and control variances may be \code{NA_real_}.
At external-only profiles (\code{p == 0}), HCT and ECT contributions are zero
and the nuisance columns other than \code{p} may be \code{NA_real_}.
Where the two sources overlap, both HCT variances must be strictly positive.
HCT and RCT require \code{0 < e < 1} on trial support.

For cross-fitting, supply each participant's predictions from a training sample
excluding that participant's evaluation fold. The functions evaluate the
scores and do not fit the nuisance models. The standard error treats
participants as independent draws under the corresponding observation law. Its
large-sample justification requires finite influence-function variance,
consistent nuisance predictions with negligible first-order remainder, and
valid control of the empirical process (e.g., cross-fitting with suitable
convergence rates). Fixed arm or source counts, clustering, or a different
sampling law may call for a design-specific variance calculation.
}
\value{
A list with scalar \code{estimate} and \code{se}, the vector \code{influence}
of estimated centered influence values, and a data frame \code{components}
whose row sums equal \code{influence}. \code{se} is the sample standard
deviation of \code{influence} divided by the square root of the sample size
(\code{NA} for a single observation). HCT also returns the internal precision
share \code{lambda}. Under HCT, \code{source_probability},
\code{internal_variance}, and \code{external_variance} are the corrections
for the estimated borrowing weight.
}
\examples{
d <- data.frame(R = c(1, 1, 1, 1, 0, 0), A = c(1, 1, 0, 0, 0, 0),
                Y = c(3, 5, 2, 4, 1, 3))
eta <- data.frame(p = rep(2/3, 6), e = 0.5, m1 = 4, m10 = 3, m0 = 2,
                  v10 = 1, v0 = 1)
aipw_u(d, eta)$estimate
aipw_rct(d[d$R == 1, ], eta[d$R == 1, ])$estimate
keep <- d$A == d$R
aipw_ect(d[keep, ], data.frame(p = rep(0.5, 4), m0 = 2))$estimate
}
\seealso{\code{\link{precision_share}}}
