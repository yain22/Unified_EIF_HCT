\name{plot_ur}
\alias{plot_ur}
\title{Plot the paired U-R test for two simulated hybrid trials}
\description{
Draw four panels comparing the restricted and unrestricted treatment
contrast estimates and the corresponding paired tests in
\code{\link{hybrid_trial}} and \code{\link{hybrid_trial_gap}}.
}
\usage{
plot_ur(x)
}
\arguments{
  \item{x}{A numeric matrix with two rows and six named columns. Use
  results for \code{hybrid_trial} in the first row and
  \code{hybrid_trial_gap} in the second. Supply the unrounded estimates
  and test results from the same participants and evaluation folds.
  \describe{
    \item{\code{R}}{Restricted estimate from \code{\link{aipw_hct}}.}
    \item{\code{U}}{Unrestricted estimate from \code{\link{aipw_hct}}.}
    \item{\code{difference}}{The signed difference \code{U - R}.}
    \item{\code{se}}{Positive paired standard error of the difference.}
    \item{\code{z}}{Standardized difference \code{difference / se}.}
    \item{\code{p.value}}{Two-sided standard normal p-value.}
  }
  Use \code{\link{UR_test}} for the last four columns. All entries
  must be finite.}
}
\details{
The panel titles, control mean functions and axes are fixed for these
two examples. In the first trial, the internal and external control
means both equal \eqn{1+x} at baseline covariate value \eqn{x}.
In the second, the internal mean remains \eqn{1+x} and the external
mean equals \eqn{3x}.

The upper panels show the two estimates on a scale from 0.93 to 1.07.
An arrow points from the restricted estimate to the unrestricted
estimate. The lower panels locate the observed standardized difference
on the standard normal reference density from \eqn{-5} to \eqn{5}.
The shaded tails are the rejection regions of the two-sided test at
the 5\% level, with critical values approximately \eqn{\pm 1.96}{+/-1.96}.
}
\value{
A data frame of formatted character labels with columns \code{AIPW-R},
\code{AIPW-U}, \code{difference}, \code{SE}, \code{Z} and \code{p.value}.
The function draws the figure on a new page of the current graphics device.
}
\examples{
data("hybrid_trial")
data("hybrid_trial_gap")

compare <- function(d) {
  fit <- function(model) {
    aipw_hct(d, W = d["x"], e = 0.5, fold = "fold",
             os = "GLM", ps = "GLM", control_mean = model)
  }
  test <- UR_test(d, W = d["x"], e = 0.5, fold = "fold",
                  os = "GLM", ps = "GLM")
  c(R = fit("restricted")$estimate, U = fit("unrestricted")$estimate,
    test[c("difference", "se", "z", "p.value")])
}

results <- rbind("(a), (c)" = compare(hybrid_trial),
                 "(b), (d)" = compare(hybrid_trial_gap))
labels <- plot_ur(results)
print(labels)
}
\seealso{\code{\link{UR_test}}, \code{\link{aipw_hct}}}
\keyword{hplot}
