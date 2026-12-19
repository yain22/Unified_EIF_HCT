\name{precision_share}
\alias{precision_share}
\title{Precision weighting of control residuals in a hybrid trial}
\usage{
precision_share(p, e, v10, v0)
}
\arguments{
\item{p}{Trial membership probabilities conditional on covariates.}
\item{e}{Known treatment randomization probability within the trial.}
\item{v10}{Conditional outcome variance among internal controls.}
\item{v0}{Conditional outcome variance among external controls.}
}
\description{Compute the internal control share that minimizes the conditional
variance of the combined control residuals at each shared baseline profile.}
\details{
At a shared profile \eqn{x}, any internal control share
\eqn{\lambda(x) \in [0,1]}{lambda(x) in [0,1]} assigns the remaining share
\eqn{1-\lambda(x)}{1-lambda(x)} to external controls. Fix \eqn{x} and write
\eqn{\lambda=\lambda(x)}{lambda=lambda(x)}. The probabilities of observing
an internal control and an external control are
\eqn{s_{1,0}=p(1-e)}{s10=p*(1-e)} and \eqn{s_0=1-p}{s0=1-p}.
Center each control outcome at its own group's conditional mean. Weight its
residual by \eqn{\lambda/s_{1,0}}{lambda/s10} for an internal control or
\eqn{(1-\lambda)/s_0}{(1-lambda)/s0} for an external control. The resulting
contribution is zero for a treated participant and has conditional variance
\deqn{V_x(\lambda)=\lambda^2 v_{1,0}/s_{1,0}+(1-\lambda)^2 v_0/s_0.}{
V_x(lambda) = lambda^2 * v10/s10 + (1-lambda)^2 * v0/s0.}
Let \eqn{J_{1,0}=s_{1,0}/v_{1,0}}{J10=s10/v10} and
\eqn{J_0=s_0/v_0}{J0=s0/v0} denote the two precision contributions.
For a positive scalar \eqn{\rho}{rho} common to all profiles, the rule is
\eqn{\lambda(x;\rho)=s_{1,0}/(s_{1,0}+s_0\rho)}{lambda(x; rho) = s10/(s10+s0*rho)}.
Equal conditional variances give \eqn{\lambda(x;1)}{lambda(x; 1)}.
With \eqn{r(x)=v_{1,0}/v_0}{r(x)=v10/v0}, the unique minimizer is
\deqn{\lambda^{\ast}(x)=\lambda(x;r(x))=
\frac{J_{1,0}}{J_{1,0}+J_0}=\frac{p(1-e)}{p(1-e)+(1-p)r(x)}.}{
lambda*(x) = lambda(x; r(x)) = J10/(J10+J0) = p*(1-e)/(p*(1-e)+(1-p)*r(x)).}
In HCT-R both control means agree, so every share gives the same mean.
In HCT-U the means may differ. The share can then change the
target. The minimum concerns only the control residual variance.

Each argument must be numeric, with length one or the common vector length.
Both variances must be positive and finite where \eqn{0 < p < 1}.
The known probability \code{e} must lie strictly between zero and one
where \eqn{p > 0}.}
\value{A numeric vector. The weight is one on trial-only profiles
(\eqn{p=1}) and undefined (\code{NA_real_}) on external-only profiles
(\eqn{p=0}).}
\examples{
precision_share(c(0, 0.5, 1), e = 0.5, v10 = 1, v0 = 2)
}
\seealso{\code{\link{aipw_hct}}}
