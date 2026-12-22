\name{UR_test}
\alias{UR_test}
\title{Paired test of conditional control means in a hybrid trial}
\description{
Compare two augmented inverse probability weighted estimates computed
on the same participants. The unrestricted analysis (HCT-U) fits
separate control means. The restricted analysis (HCT-R) fits a common
control mean. The U-R test uses the difference between the estimates
and accounts for their covariance.
}
\usage{
UR_test(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
        os = "empirical", ps = "empirical", conf.level = 0.95)
}
\arguments{
  \item{data}{A participant data frame with outcome \code{Y}, trial
  indicator \code{R} and treatment indicator \code{A}. See
  \code{\link{aipw_hct}} for coding and support requirements.}
  \item{nuisance}{A data frame of predictions, if supplied.
  Match the row order of the participant data. Include the shared fields \code{p}, \code{e} and \code{m1}, the restricted
  columns \code{mP} and \code{r_R}, and the unrestricted columns \code{m10},
  \code{m0}, \code{v10} and \code{v0}. Use the same training folds for
  both models and omit the fitting arguments.}
  \item{W}{Baseline covariates or the name of one covariate column.}
  \item{fold}{Optional name of a column containing evaluation fold labels.
  Both fits use the same folds. The default uses the column \code{fold}
  if present and otherwise creates five random folds with local seed 1.}
  \item{e}{Known treatment probability in the trial. For built-in fits,
  supply one value or one per participant.}
  \item{os}{Outcome mean model, as in \code{\link{aipw_hct}}.}
  \item{ps}{Trial participation model, as in \code{\link{aipw_hct}}.}
  \item{conf.level}{Level of the two-sided Wald limits, strictly between
  zero and one.}
}
\details{
Under the null hypothesis, the conditional mean outcomes of internal
and external controls agree at almost every baseline profile shared by
the two groups. The alternative is a difference on a set of shared
profiles with positive trial probability.

With correct participation and treatment probabilities and consistent
fits for the respective estimating equations, the limiting difference
between the two estimates is
\deqn{D = E_R[(\lambda_R-\lambda_U)(m_{1,0}-m_0)].}{
D = E_R[(lambda_R - lambda_U) * (m10 - m0)].}
Here \eqn{E_R} averages over the trial covariates, the two shares are
the limiting weights on internal controls and \eqn{m_{1,0}-m_0} is
the internal minus external control mean. The product is zero outside
shared support. The null implies \eqn{D=0}. Weighted differences can
cancel, so a large p-value cannot establish equality across profiles.

For \eqn{N} independent draws from the trial and external mixture,
the standard error is the sample standard deviation of the paired
influence differences divided by \eqn{\sqrt{N}}{sqrt(N)}. The normal
approximation requires valid first-order expansions of both estimators,
consistent fitted influence contributions in mean square and a finite
positive variance of their difference. Under the null with positive
control variances, the limiting shares must differ with positive
probability on shared support. The pooled standard error assumes iid
sampling. Its calibration need not hold conditional on fixed group counts.

With one observed baseline profile the built-in fits have equal
limiting shares under the null. In this case, or when the fitted
shares coincide throughout shared support or the standard error is
numerically zero or nonfinite, the function warns and withholds Wald
inference. With supplied predictions, check the limiting shares
separately. Nearly coincident shares can make calibration unreliable.

The two-sided test rejects when the Wald limits exclude zero. Coverage for
\eqn{D} under a fixed alternative generally requires accounting for
estimation of the restricted weights as well.
}
\value{
A named numeric vector. The entry \code{difference} is the HCT-U
estimate minus the HCT-R estimate and \code{se} is its paired
standard error. The Wald limits \code{lower} and \code{upper}, the
standardized difference \code{z} and the two-sided \code{p.value}
are \code{NA} when Wald inference is unavailable.
}
\examples{
data("hybrid_trial")
UR_test(hybrid_trial, W = "x", e = 0.5)

# The control means differ in opposite directions at the two profiles.
data("hybrid_trial_gap")
UR_test(hybrid_trial_gap, W = "x", e = 0.5)
}
\seealso{\code{\link{plot_ur}}, \code{\link{aipw_hct}}, \code{\link{hybrid_trial}}}
