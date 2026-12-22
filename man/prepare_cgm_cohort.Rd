\name{prepare_cgm_cohort}
\alias{prepare_cgm_cohort}
\alias{analyze_cgm}
\title{Prepare and analyze six-month glucose monitoring data}
\description{
Build a complete-record cohort for the comparison of continuous glucose
monitoring (CGM) with control. Estimate the difference in six-month
change in glycated hemoglobin (HbA1c) using randomized, externally
controlled and hybrid analyses. The analysis also accepts an
already prepared cohort.
}
\usage{
prepare_cgm_cohort(trial_source, registry_source)

analyze_cgm(cohort, include_comparators = FALSE, hybrid_contrast = FALSE,
            e = 0.5)
}
\arguments{
  \item{trial_source}{Path to a JDRF trial archive or an extracted
  directory. The required tables are \file{tblAPtSummary.csv}
  and \file{tblALabHbA1c.csv}.}
  \item{registry_source}{Path to a T1D Exchange longitudinal registry
  archive or an extracted directory. Supply the pipe-delimited tables
  \file{VisitsLong.txt} and \file{Hba1cLong.txt}.}
  \item{cohort}{A data frame with one row per participant. Each of the
  eight numeric fields listed below must occur once and have complete,
  finite values. Extra columns are ignored.}
  \item{include_comparators}{Logical. If true, also fit an unadjusted
  randomized comparison and a common-slope analysis of covariance.
  Use \code{\link{gao_cgm}} separately to add the two hybrid
  comparisons with fixed allocation 0.5.}
  \item{hybrid_contrast}{Logical. If true, return the paired difference
  between the unrestricted and restricted hybrid estimates. Request
  this separately from \code{include_comparators = TRUE}.}
  \item{e}{Trial treatment allocation probability strictly between zero
  and one. The default is 0.5. Inference treats this value as fixed.}
}
\details{
\strong{Data access.} Study records are not distributed with the package.
Access to the \href{https://public.jaeb.org/dataset/563}{JDRF CGM trial}
and the \href{https://public.jaeb.org/dataset/536}{T1D Exchange registry}
is subject to the respective Jaeb Center terms. The registry definitions
refer to the March 28, 2025 longitudinal release. The original study
groups and the Jaeb Center have not reviewed or approved these analyses,
content or conclusions, which are the author's responsibility.

Both inputs can be directories or archives. The functions read ZIP
members directly and extract selected tar members into temporary storage.
Supported tar suffixes include \file{.tar}, \file{.tar.gz}, \file{.tgz},
\file{.tar.bz2}, \file{.tbz2}, \file{.tar.xz} and \file{.txz}. In a
combined release, the registry reader prefers the Data Tables directory
under Registry - Longitudinal. The functions return no participant
identifiers and save no analysis records or results.

\strong{Cohort fields.}
\describe{
  \item{\code{R}, \code{A}}{Binary trial membership and treatment
  indicators. Both equal zero for external controls.}
  \item{\code{Y}}{Follow-up minus baseline HbA1c in percentage points.}
  \item{\code{hba1c0}}{Baseline HbA1c in percent.}
  \item{\code{age}, \code{duration}}{Age and diabetes duration in years.}
  \item{\code{male}, \code{pump}}{Binary indicators of male sex and pump use.}
}

\strong{Selection.} Trial outcomes use the randomization and phase-1
week-26 central laboratory measurements under original assignment.
Registry participants enter at their earliest eligible visit with
recorded CGM nonuse, age at least eight, diabetes duration at least one
year, pump or injection use and baseline HbA1c below ten percent.
Baseline is the measurement nearest the visit in months -3 to 0.
Follow-up is nearest month six within months 5 to 7. Ties favor the
earlier measurement. Within a month the assay order is laboratory,
DCA, Afinion, other point-of-care, then unknown. Distinct values for
the same participant, month and selected assay are averaged. Absence
of follow-up excludes a participant without changing the index visit.

\strong{Analyses.} All four augmented inverse probability weighted
(AIPW) estimators use the same five folds. The function randomly divides
each group into five nearly equal parts using the input row order and
local seed 9302026, before applying design-specific eligibility criteria.
Each group must have at least ten records. For each held-out fold,
the models use the other four folds for training. Predictors are baseline
HbA1c, age, diabetes duration, sex and pump use. Training models require
full rank and adequate overlap.

The randomized analysis (RCT) fits a linear mean in each arm. The
externally controlled analysis (ECT) uses eligible treated participants
and external controls, fitting a logistic participation model and a
linear external control mean. Both hybrid analyses fit participation
on registry-eligible profiles. The randomized and hybrid analyses
use the supplied allocation probability.
Each logistic fit stops for complete separation or if a training
probability lies within \code{sqrt(.Machine$double.eps)} of zero or one.
The ECT and hybrid analyses bound held-out participation probabilities
to [0.01, 0.99] on shared support. At trial-only profiles both hybrid
analyses use the internal control mean and set participation and the
internal share to one.

The restricted hybrid analysis (HCT-R) fits a common linear control
mean on shared support. Dividing the internal controls' mean squared
training residual by the external average gives one working variance
ratio per fold. The unrestricted analysis (HCT-U) fits separate linear
means in all three groups. In each control group, a log-link quasi-Gamma
regression of squared training residuals gives a conditional variance
at each held-out profile.

\strong{Inference.} For each AIPW estimator the standard error is
\eqn{\mathrm{sd}(\widehat\phi_i)/\sqrt{n}}{sd(phi_hat) / sqrt(n)}, where
\eqn{n} counts all records in that design. The sample standard deviation
uses held-out influence contributions pooled across the five folds.
For the paired influence-function-based Wald test, the contribution
for participant \eqn{i} is
\eqn{\widehat\phi_{U,i}-\widehat\phi_{R,i}}{phi_hat_U[i] - phi_hat_R[i]}.
This accounts for the covariance between the two hybrid estimates.

The Wald intervals and test use a working model of independent draws
from a common mixture. They do not condition on group or fold counts.
Inference is exploratory for these separately assembled cohorts and
does not account for selection into the complete-record sample.
The optional ANOVA and common-slope ANCOVA comparisons fit all randomized
participants. Under constant randomization their fitted contributions are
\eqn{(A_i-\widehat\pi)\widehat u_i/\{\widehat\pi(1-\widehat\pi)\}}{(A - pi_hat) * residual / (pi_hat * (1 - pi_hat))},
where \eqn{\widehat\pi} is the treated fraction and \eqn{\widehat u_i}
is the residual from the corresponding regression. We divide their sample
standard deviation by the square root of the randomized sample size.
}
\value{
\code{prepare_cgm_cohort} returns a data frame with the eight fields
above. In the study releases described here, there are 229 treated
trial participants, 213 internal controls and 273 external controls.
The RCT uses all 442 trial participants. The ECT uses 228 eligible
treated participants and 273 external controls. Both hybrid analyses
use 715 records and average over the 442 trial participants.

By default \code{analyze_cgm} returns a data frame with one row each for RCT,
ECT, HCT-R and HCT-U. Requesting comparators adds ANOVA and ANCOVA
rows. The columns are
\describe{
  \item{\code{design}, \code{estimator}}{Trial design and estimator labels.}
  \item{\code{estimate}}{Treatment contrast in HbA1c percentage points.}
  \item{\code{analytic_se}}{Analytic standard error.}
  \item{\code{lower}, \code{upper}}{Normal 95\% Wald interval endpoints.}
  \item{\code{variance_method}}{Variance calculation used for the row.}
}

With \code{hybrid_contrast = TRUE}, the result is one row with the
allocation, the HCT-U minus HCT-R difference, its paired standard error
(\code{paired_se}), the lower and upper limits of the 95\% Wald interval,
the standardized difference (\code{z}) and its two-sided normal
\code{p_value}. The columns \code{se_R}, \code{se_U} and
\code{covariance_UR} give the marginal standard errors and covariance.
The test requires positive limiting variance for the scaled difference.
If the fitted shares coincide or the standard error is numerically zero,
\code{\link{UR_test}} warns and returns missing interval limits, test
statistic and p-value. The test assesses a scalar implication of equal
conditional control means. Differences at individual profiles can
cancel, so a zero contrast does not establish equality.
}
\examples{
# Small synthetic study tables illustrate cohort construction.
local({
  path <- withr::local_tempdir()
  trial <- data.frame(PtID = 1:2, TxGroup = c("RT-CGM", "Control"),
    Gender = c("F", "M"), InsulinModality = "Pump",
    AgeAsOfRandDt = 30, DavDiabetes = 10)
  labs <- data.frame(PtID = rep(1:2, 2),
    Visit = rep(c("Randomization", "Phase 1: 26 week"), each = 2),
    LabA1cResult = c(8, 7, 7.6, 7.1))
  visits <- data.frame(PtID = 3, Visit = 1, ExamDtMnC = 0, age = 25,
    diabDur = 5, Pt_Gender = "F", CGMUsed = "no",
    Pt_InsulinDeliveryMethod = "insulin pump")
  tests <- data.frame(PtID = 3, HbA1cImputeDtMnC = c(0, 6),
                      Method = "lab", HbA1c = c(7.5, 7.3))
  write.csv(trial, file.path(path, "tblAPtSummary.csv"), row.names = FALSE)
  write.csv(labs, file.path(path, "tblALabHbA1c.csv"), row.names = FALSE)
  write.table(visits, file.path(path, "VisitsLong.txt"), sep = "|",
              quote = FALSE, row.names = FALSE)
  write.table(tests, file.path(path, "Hba1cLong.txt"), sep = "|",
              quote = FALSE, row.names = FALSE)
  prepare_cgm_cohort(path, path)
})

# Use five-fold cross-fitting on a larger synthetic cohort.
cohort <- withr::with_seed(20416, {
  n <- 600
  d <- data.frame(R = rep(c(1, 1, 0), each = n / 3),
                  A = rep(c(1, 0, 0), each = n / 3),
                  Y = rnorm(n), hba1c0 = runif(n, 6, 9),
                  age = runif(n, 10, 60), duration = runif(n, 2, 9),
                  male = rbinom(n, 1, 0.5), pump = rbinom(n, 1, 0.6))
  transform(d, Y = Y - 0.3 * A + 0.1 * (hba1c0 - 7))
})
analyze_cgm(cohort)
analyze_cgm(cohort, hybrid_contrast = TRUE)
if (requireNamespace("glmnet", quietly = TRUE) &&
    requireNamespace("MASS", quietly = TRUE) &&
    requireNamespace("nleqslv", quietly = TRUE)) {
  gao_cgm(cohort)
}
}
\seealso{\code{\link{aipw_rct}}, \code{\link{aipw_ect}},
\code{\link{aipw_hct}}, \code{\link{gao_cgm}}}
