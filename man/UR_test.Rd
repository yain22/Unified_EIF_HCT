\name{UR_test}
\alias{UR_test}
\title{U-R test for equal conditional control means in a hybrid trial}
\description{
Compare the unrestricted (HCT-U) and restricted (HCT-R) AIPW estimates
on the same participants using the paired Wald test in Theorem 4.
}
\usage{
UR_test(data, nuisance = NULL, W = NULL, fold = NULL, e = NULL,
        os = "empirical", ps = "empirical", conf.level = 0.95)
}
\arguments{
  \item{data}{Participant data frame with outcome \code{Y}, trial indicator
  \code{R}, and treatment indicator \code{A}, as in \code{\link{aipw_hct}}.}
  \item{nuisance}{Optional data frame of predictions for both models, in
  participant order. Supply the shared columns \code{p}, \code{e}, and
  \code{m1}, the restricted columns \code{mP} and \code{r_R}, and the
  unrestricted columns \code{m10}, \code{m0}, \code{v10}, and \code{v0}.
  See \code{\link{aipw_hct}} for their definitions and support conventions.
  Supply predictions from the same training folds for both models. When
  using this argument, omit the fitting arguments.}
  \item{W}{Baseline covariates for the built-in learners. Accepts the same
  inputs as \code{\link{aipw_hct}}.}
  \item{fold}{Optional column name for the evaluation folds. Both estimators
  use the same folds. The default uses a column named \code{fold} when
  available and otherwise generates two folds.}
  \item{e}{Known trial randomization probability for the built-in fits,
  supplied as a scalar or one value per participant.}
  \item{os}{Outcome mean learner, as in \code{\link{aipw_hct}}.}
  \item{ps}{Trial participation learner, as in \code{\link{aipw_hct}}.}
  \item{conf.level}{Level of the two-sided Wald limits, strictly between zero and one.}
}
\details{
The null hypothesis is that internal and external controls have the same
conditional mean outcome at almost every shared baseline profile. Under
this restriction the two analyses target the same trial effect. For
\eqn{n_{\mathrm{HCT}}}{n_HCT} independent participants sampled from the trial and external
mixture, form the paired contribution from Theorems 3 and 2, in that order,
\deqn{\widehat\psi_D(O_i)=\widehat\phi^{\mathrm{eff}}_{\mathrm{HCT-U}}(O_i)-
\widehat\phi_{\mathrm{HCT-R},r_R}(O_i).}{
psi_D_hat(O_i) = phi_eff_HCT-U_hat(O_i) - phi_HCT-R,r_R_hat(O_i).}
The paired standard error in Theorem 4 is
\deqn{\widehat{\mathrm{SE}}(\widehat D)=
\frac{\mathrm{sd}_i\{\widehat\psi_D(O_i)\}}{\sqrt{n_{\mathrm{HCT}}}}.}{
SE_hat(D_hat) = sd(psi_D_hat(O_i)) / sqrt(n_HCT).}
Each subtraction uses contributions from the same participant. The CGM
analysis with fixed group counts uses a separate joint sandwich calculation.

The normal approximation requires the regularity conditions of Theorem 4,
including different limiting internal-control shares on a set of positive
probability on shared support. With one observed covariate profile, the
built-in fits have equal limiting shares under the null, so the function
withholds Wald inference. With supplied predictions the user must assess
this condition. When both fitted shares coincide throughout
shared support, or the paired standard error is numerically zero, the
function issues a warning and returns \code{NA} for the Wald interval,
statistic, and p-value. Nearly coincident shares can also make calibration
unreliable. Differences in conditional control means can cancel across
profiles, so a large p-value cannot establish equality.

The standard error and Wald limits use the null expansion. Comparing
zero with these limits gives the two-sided test. Coverage for the
population difference under a fixed alternative generally requires
a joint calculation that includes estimation of the restricted weights.
}
\value{
A named numeric vector with the HCT-U minus HCT-R contrast
(\code{difference}), paired analytic standard error (\code{se}), lower
and upper Wald limits (\code{lower}, \code{upper}), standardized contrast
(\code{z}), and two-sided p-value (\code{p.value}).
}
\examples{
# Internal and external controls have the same conditional mean.
data("hybrid_trial")
UR_test(hybrid_trial, W = "x", e = 0.5)

# The internal minus external control mean is 1 at x = 0 and -1 at x = 1.
data("hybrid_trial_gap")
UR_test(hybrid_trial_gap, W = "x", e = 0.5)
}
\seealso{\code{\link{aipw_hct}}}
