\name{prepare_cgm_cohort}
\alias{prepare_cgm_cohort}
\alias{analyze_cgm}
\title{Prepare and analyze the six-month CGM example}
\usage{
prepare_cgm_cohort(trial_source, registry_source)
analyze_cgm(cohort, include_comparators = FALSE)
}
\arguments{
  \item{trial_source}{Path to an authorized JDRF trial ZIP or tar archive, or a
  directory containing the extracted study tables. Required files are
  \file{tblAPtSummary.csv} and \file{tblALabHbA1c.csv}.}
  \item{registry_source}{Path to the authorized T1D Exchange longitudinal
  registry ZIP or tar archive, or an extracted directory. Required pipe-delimited
  files are \file{VisitsLong.txt} and \file{Hba1cLong.txt}. Within a combined
  release, the \file{Registry - Longitudinal/Data Tables/} entries are preferred.
  Supported tar compression suffixes are \file{.tar.gz}, \file{.tgz},
  \file{.tar.bz2}, \file{.tbz2}, \file{.tar.xz}, and \file{.txz}.}
  \item{include_comparators}{Append randomized ANOVA and common-slope ANCOVA
  estimates with HC2 standard errors for Supporting Information Section S3.2.}
  \item{cohort}{One complete numeric row per participant, with columns
  \code{R, A, Y, hba1c0, age, duration, male, pump}. Trial membership \code{R},
  treatment assignment \code{A}, male sex and pump use are binary; external
  controls have \code{R = A = 0}. \code{Y} is follow-up minus baseline HbA1c
  in percentage points, \code{hba1c0} is baseline HbA1c in percent, and age and
  diabetes duration are in years. Extra columns are ignored.}
}
\description{
Construct the prespecified complete-record CGM cohort from authorized study
tables, then fit RCT AIPW, ECT AIPW, HCT AIPW-R, and HCT AIPW-U with
analytic standard errors and 95 percent Wald intervals. Both functions work
from an installed package without sourcing repository scripts.
}
\details{
Study records are not distributed with the package. Obtain the JDRF CGM trial
and the March 28, 2025 T1D Exchange longitudinal registry release under the
respective Jaeb Center access terms:
\url{https://public.jaeb.org/dataset/563} and
\url{https://public.jaeb.org/dataset/536}.

Trial outcomes use the randomization and phase-1 week-26 central laboratory
measurements under original assignment. Registry participants enter at their
earliest eligible visit with recorded CGM nonuse, age at least eight, diabetes
duration at least one year, pump or injection use, and baseline HbA1c below ten
percent. Baseline is the nearest HbA1c in months -3 to 0. Follow-up is nearest
month six within months 5 to 7. Ties select the earlier measurement, then assay
priority laboratory, DCA, Afinion, other point-of-care, unknown. Distinct values
at the same patient, time and selected assay are averaged. The first eligible
index is chosen before requiring an observed follow-up; later visits do not
replace it. Complete outcomes and all five model covariates are required.
No participant identifiers are returned. ZIP inputs are read without extraction;
selected tar members use temporary files that are removed when reading finishes.
The functions do not save analysis records or results.

\code{analyze_cgm} uses two-fold cross-fitting for RCT AIPW, ECT AIPW, and both hybrid
estimators. Within each observed group, participants are randomly assigned to
two nearly equal folds using seed 9302026 and the prepared cohort's row order.
All designs use the same assignments before applying eligibility criteria.
Every participant's nuisance predictions come from models fitted in the other fold.

The adjustment variables are baseline HbA1c, age, diabetes duration, sex and
pump use. RCT AIPW fits a separate linear outcome mean in each randomized
arm and averages the held-out augmented contrasts over all trial records.
ECT estimates participation by logistic regression in its eligible
two-group sample and the outcome mean by linear regression in external controls.
Both hybrid analyses fit participation on registry-eligible profiles. HCT-R
fits a common linear control mean on shared support and uses the internal
control mean at trial-only profiles. It divides the internal controls' mean
squared training residual by the corresponding external control average,
giving one variance ratio per fold. HCT-U fits a separate linear mean in each
of the three groups. Within each control source, a log-link quasi-Gamma
regression relates its squared training residuals to the five baseline
covariates. The fitted variances give a ratio at each held-out profile.

The ECT and both HCT fits bound the predicted trial participation probability
to [0.01, 0.99] on shared support. At trial-only profiles the hybrid analyses
set the trial participation probability and the internal control share to one.
The hybrid analyses use a reference allocation of 0.5.

ANOVA and ANCOVA use the full randomized cohort and HC2 standard errors.
The AIPW intervals use a joint sandwich for the training-fold nuisance fits
and the held-out estimating equation, centering contributions within each
observed group and fold. RCT conditions on its two arm counts,
ECT on its eligible treated and external
counts, and HCT on its three group counts. The calculation concerns the
population root of the fitted estimating equations and assumes nonsingular
derivatives, appropriate moments and regularity at the clipping thresholds.

The original study groups and the Jaeb Center have not reviewed or approved
these analyses, content or conclusions, which are the author's responsibility.
}
\value{
\code{prepare_cgm_cohort} returns a data frame containing only the eight analysis
columns listed above. For the study releases used in the manuscript, it has
229 treated trial records, 213 internal controls and 273 external controls.
The randomized analysis uses \eqn{n_{\mathrm{RCT}}=442}{n_RCT = 442} trial records.
The ECT analysis retains 228 eligible treated records and all 273 external controls,
giving \eqn{n_{\mathrm{ECT}}=501}{n_ECT = 501}. The two hybrid analyses use
all \eqn{n_{\mathrm{HCT}}=715}{n_HCT = 715} records. The standardization counts
are 442 for RCT, 228 for ECT, and 442 for both hybrid fits.

\code{analyze_cgm} returns four rows in design order RCT, ECT, HCT-R,
and HCT-U, with columns \code{design}, \code{estimator}, \code{estimate},
\code{analytic_se}, \code{lower}, \code{upper}, and \code{variance_method}.
With \code{include_comparators = TRUE}, two further rows give the randomized
ANOVA and ANCOVA comparisons. Interval endpoints equal the estimate plus or minus
\code{qnorm(0.975) * analytic_se}.
}
\examples{
\dontrun{
library(UnifiedEIFHCT)
cohort <- prepare_cgm_cohort("private/trial.zip", "private/registry.zip")
analyze_cgm(cohort)

# Or use an already prepared, authorized eight-column cohort.
cohort <- read.csv("private/cohort.csv")
analyze_cgm(cohort)
}
}
\seealso{\code{\link{aipw_rct}}, \code{\link{aipw_ect}}, \code{\link{aipw_hct}}}
