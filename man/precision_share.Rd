\name{precision_share}
\alias{precision_share}
\title{Precision weighting of control residuals in a hybrid trial}
\usage{
precision_share(p, e, v10, v0)
}
\arguments{
\item{p}{Trial membership probabilities conditional on covariates.
Use \code{0 < p < 1} on shared support. Reserve zero and one for
prespecified external-only and trial-only profiles, respectively.}
\item{e}{Known treatment randomization probability within the trial.}
\item{v10}{Conditional outcome variance among internal controls.}
\item{v0}{Conditional outcome variance among external controls.}
}
\description{Compute the internal control share that minimizes the conditional
variance of the combined control residuals at each shared baseline profile.}
\details{
At a shared profile \eqn{x}, any internal control share
\eqn{\lambda(x) \in [0,1]}{lambda(x) in [0,1]} assigns the remaining share
\eqn{1-\lambda(x)}{1-lambda(x)} to external controls. An internal control
has probability \eqn{s_{1,0}(x)=p(x)\{1-e(x)\}}{s10(x) = p(x)*(1-e(x))}
and an external control has probability \eqn{s_0(x)=1-p(x)}{s0(x) = 1-p(x)}.
Center each control outcome at its own conditional mean. Weight its residual
by \eqn{\lambda(x)/s_{1,0}(x)}{lambda(x)/s10(x)} for an internal control
or \eqn{\{1-\lambda(x)\}/s_0(x)}{(1-lambda(x))/s0(x)} for an external control.
The contribution is zero for a treated participant. Its conditional variance is
\deqn{V_x\{\lambda(x)\}=\lambda(x)^2\frac{v_{1,0}(x)}{s_{1,0}(x)}
+\{1-\lambda(x)\}^2\frac{v_0(x)}{s_0(x)}.}{
V_x(lambda(x)) = lambda(x)^2 * v10(x)/s10(x) + (1-lambda(x))^2 * v0(x)/s0(x).}
For a scalar \eqn{\rho>0}{rho > 0} shared across profiles, write
\eqn{\lambda(x;\rho)=s_{1,0}(x)/\{s_{1,0}(x)+s_0(x)\rho\}}{lambda(x; rho) = s10(x)/(s10(x)+s0(x)*rho)}.
The limiting share for AIPW-R is \eqn{\lambda_R(x)=\lambda(x;r_R)}{lambda_R(x) = lambda(x; r_R)}.
With \eqn{r(x)=v_{1,0}(x)/v_0(x)}{r(x) = v10(x)/v0(x)}, the unique minimizer
used by AIPW-U is
\deqn{\lambda^{\ast}(x)=\lambda(x;r(x))=
\frac{p(x)\{1-e(x)\}}{p(x)\{1-e(x)\}+\{1-p(x)\}r(x)}.}{
lambda*(x) = lambda(x; r(x)) = p(x)*(1-e(x))/(p(x)*(1-e(x))+(1-p(x))*r(x)).}
In HCT-R both control means agree, so every share gives the same mean.
In HCT-U the means may differ. The share can then change the
target. The minimum concerns only the control residual variance.

Each argument must be numeric, with length one or the common vector length.
Both variances must be positive and finite where \eqn{0 < p(x) < 1}.
The known probability \eqn{e(x)} must lie strictly between zero and one
where \eqn{p(x) > 0}.}
\value{A numeric vector. The weight is one on trial-only profiles
(\eqn{p(x)=1}) and undefined (\code{NA_real_}) on external-only profiles
(\eqn{p(x)=0}).}
\examples{
precision_share(c(0, 0.5, 1), e = 0.5, v10 = 1, v0 = 2)
}
\seealso{\code{\link{aipw_hct}}}
