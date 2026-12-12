# Run from the replication root with the prepared six-month cohort.
# Rscript replication/clinical/allocation-sensitivity.R cohort.csv output-directory
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
source("replication/clinical/refit.R")
source("replication/clinical/analytic-se.R")
d <- read_cohort(args[1L])
out <- args[2L]

fold <- clinical_folds(d)
nu <- clinical_nuisance(d, fold)
trial <- d$R == 1
shared_trial <- trial & with(d, age >= 8 & duration >= 1 & hba1c0 < 10)
p <- nu$p_used[shared_trial]
ratio_R <- with(nu[shared_trial, ], vP10 / vP0)
ratio_U <- with(nu[shared_trial, ], v10 / v0)

result <- list()
weights <- list()
for (e in c(.5, mean(d$A[trial]))) {
  fit <- analytic_cgm(d, fold = fold, e = e)
  fit <- fit[match(c("AIPW-R", "AIPW-U"), fit$estimator), ]
  result[[length(result) + 1L]] <- data.frame(
    allocation = e, estimator = c("HCT-R", "HCT-U"), estimate = fit$estimate,
    se = fit$analytic_se, lower = fit$lower, upper = fit$upper)

  summaries <- list(variance_ratio_R = ratio_R, variance_ratio_U = ratio_U,
                    internal_share_R = p * (1 - e) / (p * (1 - e) + (1 - p) * ratio_R),
                    internal_share_U = p * (1 - e) / (p * (1 - e) + (1 - p) * ratio_U))
  for (name in names(summaries)) {
    z <- summaries[[name]]
    v <- quantile(z, c(.05, .25, .50, .75, .95), names = FALSE)
    weights[[length(weights) + 1L]] <- data.frame(
      allocation = e, quantity = name, n = length(z), q05 = v[1], q25 = v[2],
      median = v[3], q75 = v[4], q95 = v[5], mean = mean(z),
      above_half = sum(z > .5))
  }
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, result), file.path(out, "allocation-estimates.csv"), row.names = FALSE)
write.csv(do.call(rbind, weights), file.path(out, "allocation-weights.csv"), row.names = FALSE)
