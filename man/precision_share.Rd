\name{precision_share}
\alias{precision_share}
\title{Internal control share in a hybrid trial}
\description{
Compute the weight on the internal control mean at each baseline
profile. The external control mean receives the complementary weight.
}
\usage{
precision_share(p, e, v10, v0)
}
\arguments{
  \item{p}{Trial participation probability given baseline covariates.}
  \item{e}{Known probability of treatment within the trial.}
  \item{v10}{Conditional outcome variance among internal controls.}
  \item{v0}{Conditional outcome variance among external controls.}
}
\details{
On shared support the precision weight is
\deqn{\lambda = \frac{p(1-e)v_0}{p(1-e)v_0+(1-p)v_{1,0}}.}{
lambda = p*(1-e)*v0 / (p*(1-e)*v0 + (1-p)*v10).}
Each argument must be a numeric vector of length one or the common
vector length. The trial participation probability must lie in
\eqn{[0,1]}. Both variances must be positive and finite where
\eqn{0 < p < 1}. The probability \code{e} must lie strictly between
zero and one where \eqn{p > 0}.
}
\value{
A numeric vector of internal shares. The weight is one at trial-only
profiles (\eqn{p=1}) and undefined (\code{NA_real_}) at external-only
profiles (\eqn{p=0}).
}
\examples{
precision_share(c(0, 0.5, 1), e = 0.5, v10 = 1, v0 = 2)
}
\seealso{\code{\link{aipw_hct}}}
