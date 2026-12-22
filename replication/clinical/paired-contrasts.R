# Optional earlier bootstrap example. For the six current analyses use table.R or analytic-se.R.
# No arguments uses published aggregates. For a refit, supply both the cohort and B.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  point <- read.csv("replication/clinical/cgm-estimates.csv")
  values <- setNames(point$estimate, point$estimator)
  covariance <- as.matrix(read.csv("replication/clinical/cgm-bootstrap-covariance.csv",
                                   row.names = 1L, check.names = FALSE))
} else {
  if (length(args) != 2L) stop("Usage: paired-contrasts.R [cohort.csv bootstrap_reps]")
  source("replication/clinical/optional-bootstrap.R")
  B <- as.numeric(args[2L])
  if (B < 2 || !is.finite(B)) stop("At least two paired bootstrap draws are needed.")
  fit <- refit_cgm(read_cohort(args[1L]), B, return_covariance = TRUE)
  values <- setNames(fit$estimate, fit$estimator)
  covariance <- attr(fit, "bootstrap_covariance")
}
first <- c("ANCOVA", "AIPW", "AIPW-U", "AIPW-U")
second <- c("ANOVA", "RCT-AIPW", "RCT-AIPW", "AIPW-R")
variance <- diag(covariance)
difference <- unname(values[first] - values[second])
paired_covariance <- covariance[cbind(match(first, rownames(covariance)),
                                      match(second, colnames(covariance)))]
se <- unname(sqrt(variance[first] + variance[second] - 2 * paired_covariance))
half_width <- qnorm(.975) * se
stopifnot(all(is.finite(c(difference, se))))
table <- data.frame(first, second, difference, paired_se = se,
                    lower = difference - half_width, upper = difference + half_width)
cat("Paired bootstrap comparisons (95% Wald intervals)\n")
print(table, row.names = FALSE, digits = 5)
