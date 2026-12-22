\name{hybrid_trial}
\alias{hybrid_trial}
\alias{hybrid_trial_gap}
\docType{data}
\title{Simulated hybrid trials with equal or unequal conditional control means}
\description{
Two simulated datasets illustrate the paired U-R test. The conditional
control means agree at both covariate levels in \code{hybrid_trial}
and differ at both levels in \code{hybrid_trial_gap}. The treatment
effect in the trial population is one outcome unit in each case.
}
\usage{
data("hybrid_trial")
data("hybrid_trial_gap")
}
\format{
Each data frame contains 4,000 rows and five columns.
\describe{
  \item{x}{Binary baseline covariate.}
  \item{R}{Trial membership, one for a trial participant and zero for
  an external control.}
  \item{A}{Treatment, one for active treatment and zero for control.}
  \item{Y}{Continuous outcome.}
  \item{fold}{Evaluation fold, numbered 1 through 5.}
}
}
\details{
The baseline covariate is Bernoulli with probability 0.5. Trial
participation has probability equal to the inverse logit of
\eqn{0.3 - 0.5x}. Trial participants receive active treatment with
probability 0.5. In \code{hybrid_trial}, outcomes given covariate,
source and treatment are normal with mean \eqn{1+x+A}. The conditional
standard deviation is one in the trial and \eqn{1.2+0.3x} externally.

The second dataset adds \eqn{2x-1} to each external outcome. The external
control mean becomes \eqn{3x}, while the internal mean remains \eqn{1+x}.
Both datasets use the same participants, residual draws and folds.

Each dataset contains 1,080 treated trial participants, 995 internal
controls and 1,925 external controls. The randomized comparison uses
2,075 participants. The externally controlled comparison uses 3,005
participants and averages over the 1,080 treated trial participants.
Both hybrid comparisons average over all 2,075 trial participants.
}
\source{
Simulated in R using seed 10423. The five evaluation folds of 800 records
were assigned by permuting repeated labels 1 through 5 with seed 1.
}
\examples{
data("hybrid_trial")
data("hybrid_trial_gap")
with(hybrid_trial, table(R, A))
shift <- hybrid_trial_gap$Y - hybrid_trial$Y
with(hybrid_trial, tapply(shift, list(x, R), mean))
}
\seealso{\code{\link{UR_test}}, \code{\link{aipw_hct}}}
\keyword{datasets}
