\name{prepare_cgm_cohort}
\alias{prepare_cgm_cohort}
\alias{analyze_cgm}
\title{Prepare and analyze the six-month CGM example}
\usage{
prepare_cgm_cohort(trial_source, registry_source)
analyze_cgm(cohort)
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
  \item{cohort}{One complete numeric row per participant, with columns
  \code{R, A, Y, hba1c0, age, duration, male, pump}. Trial membership \code{R},
  treatment assignment \code{A}, male sex and pump use are binary; external
  controls have \code{R = A = 0}. \code{Y} is follow-up minus baseline HbA1c
  in percentage points, \code{hba1c0} is baseline HbA1c in percent, and age and
  diabetes duration are in years. Extra columns are ignored.}
}
\description{
Construct the prespecified complete-record CGM cohort from authorized study
tables, then fit ANOVA, ANCOVA, ECT AIPW, HCT AIPW-R, and HCT AIPW-U with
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

\code{analyze_cgm} uses the same fixed clinical specifications as the accompanying
replication scripts. The three outcome means are fitted separately by linear
regression on baseline HbA1c, age, diabetes duration, sex and pump use.
ECT uses the eligible treated trial participants and external controls. Its fitted
source probabilities are clipped to [0.01, 0.99]. HCT-R fits a common mean to
eligible controls. Each source has its own log-link quasi-Gamma regression of
HC2-adjusted squared residuals from that common mean on the five baseline
covariates. The HC2 leverages come from the pooled mean fit. The ratio of the
internal to the external fitted variance supplies the weight at each eligible
profile, together with the allocation and source probabilities. The fitted
source probabilities are clipped to [0.000001, 0.999999].
HCT-U fits trial membership on registry-eligible profiles and separate log-link
quasi-Gamma variance regressions using HC2-adjusted squared training residuals.
Its target equation uses the raw squared residuals. Trial-only profiles use
internal share one. The nominal trial assignment probability is fixed at 0.5,
which is a working assumption after complete-record selection.

RCT and HCT standardize to the retained trial profiles. ECT uses its eligible
treated profiles. Different controls or populations can define different contrasts.

ANOVA and ANCOVA use HC2 standard errors. ECT conditions on its two eligible
group counts for the joint sandwich variance. Both HCT fits condition on their
three original group counts. Scores are centered within groups with the finite-sample factor
\eqn{n_g/(n_g-1)}. These are full-sample parametric fits, not cross-fitted
machine-learning inference. Regularity includes nonsingular estimating equations,
appropriate moments, and no limiting probability at a clipping threshold.
The HC2 training leverages are held fixed in the Jacobian, requiring their
adjustment to be negligible at first order. Under working models, the sandwich
describes the population estimating-equation root, which need not equal the
intended precision-share target. It does not establish causal transportability.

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

\code{analyze_cgm} returns five rows in order ANOVA, ANCOVA, AIPW,
AIPW-R, AIPW-U, with columns \code{design}, \code{estimator}, \code{estimate},
\code{analytic_se}, \code{lower}, \code{upper}, and \code{variance_method}.
Interval endpoints equal the estimate plus or minus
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
\seealso{\code{\link{aipw_u}}, \code{\link{aipw_r}}}
