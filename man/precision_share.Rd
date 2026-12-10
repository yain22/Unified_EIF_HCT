\name{precision_share}
\alias{precision_share}
\title{Internal control share in a hybrid trial}
\usage{
precision_share(p, e, v10, v0)
}
\arguments{
\item{p}{Trial membership probabilities conditional on covariates.}
\item{e}{Known treatment randomization probability within the trial.}
\item{v10}{Conditional outcome variance among internal controls.}
\item{v0}{Conditional outcome variance among external controls.}
}
\description{Compute the internal control weight for the precision-weighted
control mean in the hybrid trial.}
\details{On shared support the weight equals
\deqn{\lambda = \frac{p(1-e)v_0}{p(1-e)v_0+(1-p)v_{1,0}}.}{
lambda = p*(1-e)*v0 / (p*(1-e)*v0 + (1-p)*v10).}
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
