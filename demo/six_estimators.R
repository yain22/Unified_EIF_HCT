# Compare four AIPW fits with two additional hybrid analyses.
library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")
trial <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)

# The supplied folds apply to the four AIPW fits.
rct <- aipw_rct(trial, W = "x", e = 0.5, os = "GLM", cross_fitting = TRUE)
ect <- aipw_ect(external_comparison, W = "x", os = "GLM", ps = "GLM",
                cross_fitting = TRUE)
hct_r <- aipw_hct(hybrid_trial, W = "x", e = 0.5, os = "GLM", ps = "GLM",
                  control_mean = "restricted", cross_fitting = TRUE)
hct_u <- aipw_hct(hybrid_trial, W = "x", e = 0.5, os = "GLM", ps = "GLM",
                  control_mean = "unrestricted", cross_fitting = TRUE)
aipw <- rbind("RCT AIPW" = rct$summary, "ECT AIPW" = ect$summary,
              "HCT-R AIPW" = hct_r$summary, "HCT-U AIPW" = hct_u$summary)

# The last two rows fit the full shared sample. Their SEs are working SEs.
if (requireNamespace("glmnet", quietly = TRUE) &&
    requireNamespace("MASS", quietly = TRUE) &&
    requireNamespace("nleqslv", quietly = TRUE)) {
  extra <- gao_comparators(hybrid_trial, "x")
  other <- extra[c("estimate", "analytic_se", "lower", "upper")]
  names(other)[2] <- "se"
  rownames(other) <- c("HCT-R ACW", "HCT-R Adaptive Lasso")
  results <- rbind(aipw, as.matrix(other))
  print(round(results, 3))
  print(extra[c("estimator", "external_n", "retained")], row.names = FALSE)
  # The selective interval omits uncertainty from choosing controls.
} else {
  print(round(aipw, 3))
  message("Install glmnet, MASS and nleqslv for the two additional hybrid rows.")
}
