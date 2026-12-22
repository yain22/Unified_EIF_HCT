\name{UnifiedEIFHCT-package}
\alias{UnifiedEIFHCT-package}
\alias{UnifiedEIFHCT}
\docType{package}
\title{Efficient inference for trials with external controls}
\description{
Estimate a treatment contrast using randomized controls, external
controls or both. The augmented inverse probability weighted estimators
return the estimate, participant contributions to its influence function,
a standard error and a confidence interval.
}
\details{
\code{\link{aipw_rct}} uses the two randomized groups.
\code{\link{aipw_ect}} compares treated trial participants with
external controls. For a hybrid trial, \code{\link{aipw_hct}} can
fit a common conditional control mean or combine the two means using
\code{\link{precision_share}}. The latter contrast can differ from
the trial effect when the control means differ.

Use \code{\link{UR_test}} to compare the two hybrid estimates on
the same records and folds. Differences of opposite signs across
profiles can cancel in this paired comparison.

Run \code{demo(four_settings, package = "UnifiedEIFHCT")} to fit all
four AIPW estimators and reproduce the paired comparisons on simulated data.
The demo calls \code{\link{plot_ur}} to draw the four panels and print
the paired estimates, standard errors, test statistics and p-values.
See \code{\link{prepare_cgm_cohort}} and \code{\link{analyze_cgm}} for
the exploratory glucose monitoring analysis with five-fold cross-fitting.

For two additional hybrid analyses, \code{\link{gao_comparators}} fits
augmented calibration weighting and a pre-matching adaptive lasso.
Run \code{demo(six_estimators, package = "UnifiedEIFHCT")} for these
two comparisons and the four AIPW fits on the same simulated data.
The two additional comparisons use working intervals and require the
suggested packages \pkg{glmnet}, \pkg{MASS} and \pkg{nleqslv}.
Use \code{\link{gao_cgm}} on a prepared glucose monitoring cohort.
}
\note{
Automatic fold assignment uses a local seed. If the normal generator
is Box-Muller, resetting the seed discards a cached second normal draw.
To specify the split in the general estimators, supply a fold column.
}
\examples{
data("hybrid_trial")
fit <- aipw_hct(hybrid_trial, W = "x", e = 0.5,
                control_mean = "unrestricted")
fit$summary
}
\keyword{package}
