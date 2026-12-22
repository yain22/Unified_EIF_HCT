\name{gao_comparators}
\alias{gao_comparators}
\alias{gao_cgm}
\title{Augmented calibration weighting and adaptive lasso in a hybrid trial}
\description{
Compare two ways of borrowing external control outcomes for the mean
treatment effect among randomized participants. Both assume a continuous
outcome, a single external source, and a fixed treatment allocation
probability of 0.5 within the trial.
}
\usage{
gao_comparators(d, covariates, shared = rep(TRUE, nrow(d)))

gao_cgm(cohort)
}
\arguments{
  \item{d}{Data frame with one row per person. Numeric columns
    \code{R} and \code{A} indicate trial membership and receipt of the
    trial treatment. Both equal zero for external controls. Column
    \code{Y} is the numeric outcome. All analysis fields must be finite.}
  \item{covariates}{Character vector of distinct numeric baseline column
    names. An intercept is added automatically.}
  \item{shared}{Logical vector indicating records on shared support.
    All external controls must be on shared support. Set this to
    \code{FALSE} for trial participants without external support.
    The default assumes full overlap.}
  \item{cohort}{Data frame as returned by \code{\link{prepare_cgm_cohort}},
    with \code{R}, \code{A}, \code{Y}, \code{hba1c0}, \code{age},
    \code{duration}, \code{male} and \code{pump}.}
}
\details{
Both rows are labeled HCT-R in the worked analyses because borrowing
assumes a common conditional control mean for the controls used. Under
randomization, consistency, overlap and this mean restriction, the
target is the mean trial treatment outcome minus the mean trial control
outcome, standardized to the trial covariate distribution.
The functions require \pkg{glmnet}, \pkg{MASS} and \pkg{nleqslv}.

\strong{Calibration.} On shared support, exponential weights balance
the external covariate totals to the trial totals, including the
intercept. Separate linear regressions in the trial arms provide the
treatment and control predictions. Both control sources use residuals
about the internal control regression. Full augmented calibration
weighting (ACW) uses their internal to external mean square ratio.
All shared records enter these fits together.

\strong{Selective borrowing.} The adaptive lasso row reproduces the
continuous-outcome, pre-matching calculation of \code{acw.lasso} in
SelectiveIntegrative 0.5. The published criterion of Gao et al. shrinks
estimated conditional mean differences and accounts for retention in
the weights. Here the external minus internal control prediction sets
the penalty, and the individual external residual is shrunk.
For each exponent 1 and 2, the software compares 100 penalty levels.
A coefficient of absolute value below \eqn{10^{-8}} retains that
external residual. The retained set determines a ratio of mean square
deviations of fitted controls around observed source means.
The external weight denominator uses the observed treated fraction
in the shared trial. The weights omit the retention probability.
An empty selection falls back to the randomized AIPW fit on shared
support. Trial-only records contribute trial AIPW terms fitted using
the full trial.

\strong{Limits.} The procedure requires both trial arms on shared
support, at least two external controls, full-rank regressions and
feasible calibration. The normalized software penalties require
nonzero pilot differences, and the fitted ratios must be positive and
finite. The identity design uses memory quadratic in the external
sample size. The working SE centers full ACW contributions separately
by source. The selective SE adjusts for calibration with the selected
set held fixed. Both omit uncertainty from refitting. Screening on
outcomes can shift the mean retained residual even when the original
means agree. Nominal intervals are exploratory and have no general
post-selection coverage guarantee.

\strong{CGM.} \code{gao_cgm} uses the five baseline fields in
\code{cohort}. Shared support requires age at least eight years,
diabetes duration at least one year and baseline HbA1c below ten
percent. \code{Y} is follow-up minus baseline HbA1c in percentage
points. Use \code{\link{analyze_cgm}} for the four AIPW analyses.
Its option \code{include_comparators = TRUE} adds randomized ANOVA
and ANCOVA comparisons.
}
\value{
A data frame with one row for ACW and one for adaptive lasso.
\describe{
  \item{\code{design}, \code{estimator}}{The design code \code{"HCT"}
    and the method name.}
  \item{\code{estimate}, \code{analytic_se}}{Treatment contrast and
    working standard error.}
  \item{\code{lower}, \code{upper}}{Nominal 95\% normal interval limits.}
  \item{\code{trial_n}, \code{shared_trial_n}}{Numbers of trial
    participants overall and on shared support.}
  \item{\code{external_n}, \code{retained}}{Number of external
    records and number retained in the final residual correction.}
}
}
\references{
Gao et al. (2025). \emph{Biometrika} 112(2), asae069.
\doi{10.1093/biomet/asae069}.
}
\examples{
if (requireNamespace("glmnet", quietly = TRUE) &&
    requireNamespace("MASS", quietly = TRUE) &&
    requireNamespace("nleqslv", quietly = TRUE)) {
  data("hybrid_trial")
  extra <- gao_comparators(hybrid_trial, "x")
  print(extra[c("estimator", "estimate", "analytic_se", "retained")])
}
}
\seealso{\code{\link{aipw_hct}}, \code{\link{analyze_cgm}}}
