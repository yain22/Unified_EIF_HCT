\name{hybrid_trial}
\alias{hybrid_trial}
\docType{data}
\title{Simulated hybrid trial with a continuous outcome}
\description{Independent simulated records with a common conditional control
mean and unequal trial and external outcome variances. The trial treatment
effect is one outcome unit at both covariate levels.}
\usage{data("hybrid_trial")}
\format{A data frame with 4,000 rows (\eqn{n_{\mathrm{HCT}}=4000}{n_HCT = 4000}) and five columns.
\describe{
  \item{x}{Binary baseline covariate.}
  \item{R}{Trial membership (1 for a trial participant, 0 for an external control).}
  \item{A}{Assigned treatment (1 for treatment, 0 for control).}
  \item{Y}{Continuous outcome.}
  \item{fold}{Prespecified two-fold split used in the worked example.}
}}
\details{The baseline covariate has probability 0.5. The trial participation
probability is the inverse logit of \eqn{0.3 - 0.5x}. Trial participants
receive treatment with probability 0.5. Given the covariate, source and
treatment, the outcome is normal with mean \eqn{1+x+A}. The conditional
standard deviation is 1 in the trial and \eqn{1.2+0.3x} externally.
The realized counts are 1,080 treated trial, 995 internal controls and 1,925
external controls. Thus the RCT subset has \eqn{n_{\mathrm{RCT}}=2075}{n_RCT = 2075}
and the ECT subset has \eqn{n_{\mathrm{ECT}}=3005}{n_ECT = 3005} records.
Trial-standardization counts are 2,075 for RCT, 1,080 for ECT, and 2,075 for both hybrid fits.}
\examples{
data("hybrid_trial")
with(hybrid_trial, table(R, A))
}
\keyword{datasets}
