\name{hybrid_trial}
\alias{hybrid_trial}
\alias{hybrid_trial_gap}
\docType{data}
\title{Simulated hybrid trials with equal or unequal conditional control means}
\description{Two datasets illustrate the U-R test on a continuous outcome.
The internal and external control means agree at both covariate levels in
\code{hybrid_trial} (A4 holds) and differ at both levels in
\code{hybrid_trial_gap} (A4 fails). The trial treatment effect is one
outcome unit in both datasets.}
\usage{
data("hybrid_trial")
data("hybrid_trial_gap")
}
\format{Each data frame has 4,000 rows (\eqn{n_{\mathrm{HCT}}=4000}{n_HCT = 4000}) and five columns.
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
treatment, the outcome in \code{hybrid_trial} is normal with mean \eqn{1+x+A}.
The companion \code{hybrid_trial_gap} adds \eqn{2x-1} to each external outcome,
giving external and internal control means of \eqn{3x} and \eqn{1+x},
respectively. Both datasets use the same participants, residual draws and folds.
The conditional
standard deviation is 1 in the trial and \eqn{1.2+0.3x} externally.
The realized counts are 1,080 treated trial, 995 internal controls and 1,925
external controls. Thus the RCT subset has \eqn{n_{\mathrm{RCT}}=2075}{n_RCT = 2075}
and the ECT subset has \eqn{n_{\mathrm{ECT}}=3005}{n_ECT = 3005} records.
Trial-standardization counts are 2,075 for RCT, 1,080 for ECT, and 2,075 for both hybrid fits.}
\examples{
data("hybrid_trial")
with(hybrid_trial, table(R, A))
}
\seealso{\code{\link{UR_test}}}
\keyword{datasets}
