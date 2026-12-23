\name{aipw_hct}
\alias{aipw_hct}
\alias{aipw_rct}
\alias{aipw_ect}
\alias{aipw_r}
\alias{aipw_u}
\title{Estimate a treatment contrast in a trial population}
\description{
Compute augmented inverse probability weighted (AIPW) estimates for a
randomized controlled trial (RCT), an externally controlled trial (ECT)
or a hybrid controlled trial (HCT). The hybrid analyses can assume a
common control mean (HCT-R) or allow separate means (HCT-U).
}
\usage{
aipw_rct(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
         strata = NULL, cross_fitting = TRUE, os = "empirical")

aipw_ect(data, nuisance = NULL, W = NULL, fold = NULL, strata = NULL,
         cross_fitting = TRUE, os = "empirical", ps = "empirical")

aipw_hct(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
         control_mean = c("unrestricted", "restricted"), strata = NULL,
         cross_fitting = TRUE, os = "empirical", ps = "empirical")

aipw_r(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
       strata = NULL, cross_fitting = TRUE, os = "empirical",
       ps = "empirical")

aipw_u(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
       strata = NULL, cross_fitting = TRUE, os = "empirical",
       ps = "empirical")
}
\arguments{
  \item{data}{A data frame with at least two participants, one row
  per participant. Supply a finite numeric outcome \code{Y}, a
  treatment indicator \code{A} (one for treatment) and a
  trial indicator \code{R} (one for trial participants). External controls
  have \code{R = A = 0}. For an RCT, retain only trial rows and optionally
  omit \code{R}. For an ECT, retain only rows with \code{A == R}.}
  \item{nuisance}{An optional data frame of numeric predictions in the same
  row order as \code{data}. See Details for required columns. Supply either
  predictions or arguments for fitting models. With predictions, leave
  \code{W}, \code{fold}, \code{e}, \code{strata}, \code{os} and \code{ps}
  at their defaults.}
  \item{W}{Baseline covariates in participant order. Supply a complete
  vector, matrix, data frame or the name of one column in \code{data}.
  In formulas use the column names or \code{W} for a single vector.}
  \item{fold}{Optional name of a column in \code{data} with at least two
  distinct evaluation fold labels. Requires cross-fitting.}
  \item{e}{Known probability of treatment in the trial. For built-in RCT
  and HCT fits supply one number or one value per row, strictly between
  zero and one. Fully empirical HCT fits require a constant probability
  within each baseline profile.}
  \item{control_mean}{Use \code{"unrestricted"} for HCT-U or
  \code{"restricted"} for HCT-R. The functions \code{aipw_u} and
  \code{aipw_r} select these options directly.}
  \item{strata}{Legacy name of one baseline column. Omit when using \code{W}.}
  \item{cross_fitting}{If true, fit models on the other folds. By default
  the functions use the column named \code{fold} when available. Otherwise
  they generate five nearly equal random folds with local seed 1. If false,
  fit on the full sample. This option has no effect on supplied predictions.}
  \item{os}{Outcome mean model. Use \code{"empirical"} for a mean at each
  discrete profile or \code{"GLM"} for linear regression on all main effects.
  A one-sided formula such as \code{~ x + I(x^2)} specifies other terms.}
  \item{ps}{Trial participation model. Use \code{"empirical"} for a
  proportion at each discrete profile, \code{"GLM"} for logistic regression
  on all main effects or a one-sided formula for the logistic predictor.}
}
\details{
\strong{Prediction columns.} The required columns depend on the design.
\describe{
  \item{RCT}{\code{e}, \code{m1} and \code{m10}.}
  \item{ECT}{\code{p} and \code{m0}, both for the ECT sample.}
  \item{HCT-R}{\code{p}, \code{e}, \code{m1}, \code{mP} and \code{r_R}.
  The older name \code{rho} is also accepted for \code{r_R}.}
  \item{HCT-U}{\code{p}, \code{e}, \code{m1}, \code{m10}, \code{m0},
  \code{v10} and \code{v0}.}
}
At a given baseline profile, \code{p} is the trial participation probability
and \code{e} is the known trial randomization probability. The outcome means
for treated trial participants, internal controls and external controls are
\code{m1}, \code{m10} and \code{m0}, respectively. The pooled control
mean is \code{mP}. The conditional control variances are \code{v10}
(internal) and \code{v0} (external). The positive working ratio \code{r_R}
approximates the internal variance divided by the external variance.

\strong{Targets.} Write \eqn{E_R} for an average over the trial
covariate distribution in the selected design. The RCT contrast is
\eqn{E_R(m_1-m_{1,0})}{E_R(m1 - m10)}. Under consistency, randomization
given baseline covariates and positive assignment probabilities for both
arms, this contrast identifies the trial average treatment effect.

In an ECT, all trial participants receive treatment. The contrast is
\eqn{E_R(m_1-m_{0,E})}{E_R(m1 - m0)}, where \eqn{m_{0,E}} is the
external control mean for this design. The estimator uses observed
trial outcomes directly. The contrast identifies the trial effect under consistency, external
support at almost every trial profile and equality of the conditional
mean outcome under control across sources. Refit participation
probabilities for the retained sample if internal controls are removed.

HCT-R assumes a common conditional control mean wherever both sources
are represented. Under the trial assumptions above, subtracting that
mean from the trial treatment mean and averaging over trial profiles
identifies the trial effect. The efficient weighting rule for HCT-R in
Li et al. (2023) uses the conditional control variance ratio. The
built-in fit uses one working ratio per training fold. It
divides the internal controls' mean squared residual about the pooled
regression by the corresponding external average. This ratio can give
a consistent estimate of the trial effect under the restriction without
attaining the efficiency bound.

HCT-U estimates
\eqn{E_R[m_1-\lambda m_{1,0}-(1-\lambda)m_0]}{E_R[m1 - lambda*m10 - (1-lambda)*m0]},
where \code{\link{precision_share}} gives the internal share
\eqn{\lambda}. When control means differ, this contrast can differ
from the trial effect. The influence function accounts for the share's
dependence on trial participation and both control variances.
When the means agree and the two fits use the same variance ratio,
their scores agree.

\strong{Support and fitting.} Built-in participation fits require
probabilities strictly between zero and one. Supply predictions for
structural support boundaries. At trial-only profiles in an HCT
(\code{p == 1}), the internal share is one. Use the internal control
regression for \code{mP}. The external mean, control variances and
working ratio can be missing there. At external-only profiles
(\code{p == 0}), the HCT and ECT contributions are zero. Predictions
other than \code{p} may be missing there. Use \code{NA_real_} for missing
predictions. Both control variances and the working ratio must be
strictly positive wherever required on shared support.

Empirical fits require training observations from the relevant groups
at each evaluated profile. Regression fits require full rank. To guard against
separation, a logistic participation fit stops if any fitted training
probability lies within \code{sqrt(.Machine$double.eps)} of zero or one.

HCT-U models squared training residuals separately in each control group
using a log link, a quasi-Gamma variance function and the main effects
of \code{W}. With one binary covariate this gives the mean squared
residual within each level and source. Supply held-out predictions
to use other models.

\strong{Inference.} The standard error assumes independent draws from
the same design distribution. It requires finite influence variance,
consistent scores and negligible first-order bias from nuisance fitting.
For HCT-R the weighted product of the participation and common-mean
estimation errors must be negligible on the inverse square root sample
size scale. Cross-fitting alone cannot guarantee coverage. Full-sample
fitting requires additional control of the empirical process. Fixed group
sizes and clustering can require different variance calculations.
}
\value{
A list with the point estimate \code{estimate}, its standard error
\code{se} and a named vector \code{summary} containing both plus
\code{lower} and \code{upper} for a normal 95\% Wald interval.
The estimating equation uses the trial count as denominator. The
vector \code{influence} contains centered participant contributions
scaled by the inverse trial fraction. The rows of the data frame
\code{components} sum to those contributions. The standard error is
\code{sd(influence) / sqrt(nrow(data))}, using all analyzed records.

Hybrid fits also return \code{lambda}, the internal control share.
For HCT-U, the last three component columns give corrections for
participation and the two control variances.
}
\references{
Li, X., Miao, W., Lu, F. and Zhou, X. H. (2023).
Improving efficiency of inference in clinical trials with external
control data. \emph{Biometrics}, 79, 394--403.
\doi{10.1111/biom.13583}
}
\examples{
data("hybrid_trial")
trial <- subset(hybrid_trial, R == 1)
ect <- subset(hybrid_trial, A == R)
fit_rct <- aipw_rct(trial, W = "x", e = 0.5)
fit_ect <- aipw_ect(ect, W = "x")
fit_r <- aipw_hct(hybrid_trial, W = "x", e = 0.5,
                  control_mean = "restricted")
fit_u <- aipw_hct(hybrid_trial, W = "x", e = 0.5)
rbind(RCT = fit_rct$summary, ECT = fit_ect$summary,
      "HCT-R" = fit_r$summary, "HCT-U" = fit_u$summary)

# Predictions from the known outcome models for this simulated trial.
eta <- with(trial, data.frame(e = 0.5, m1 = 2 + x, m10 = 1 + x))
aipw_rct(trial, nuisance = eta)$summary
}
\seealso{\code{\link{precision_share}}, \code{\link{UR_test}},
\code{\link{hybrid_trial}}}
