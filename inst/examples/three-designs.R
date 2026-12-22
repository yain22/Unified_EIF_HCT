library(UnifiedEIFHCT)

# Use the same draws and folds as the four-setting demonstration.
data("hybrid_trial")
data("hybrid_trial_gap")
results <- list()
for (setting in c("Common control means", "Different control means")) {
  d <- if (setting == "Common control means") hybrid_trial else hybrid_trial_gap
  trial <- subset(d, R == 1)
  external <- subset(d, A == 1 | R == 0)
  fits <- list(
    RCT = aipw_rct(trial, W = "x", e = 0.5, os = "GLM"),
    ECT = aipw_ect(external, W = "x", os = "GLM", ps = "GLM"),
    "HCT-R" = aipw_hct(d, W = "x", e = 0.5, control_mean = "restricted",
                       os = "GLM", ps = "GLM"),
    "HCT-U" = aipw_hct(d, W = "x", e = 0.5, control_mean = "unrestricted",
                       os = "GLM", ps = "GLM")
  )
  # When the means differ, the common-mean restriction fails. The HCT-R
  # estimate is included for comparison. Its usual interval is unreliable.
  values <- do.call(rbind, lapply(fits, function(fit) fit$summary))
  results[[setting]] <- data.frame(setting = setting, estimator = names(fits),
                                   values, row.names = NULL)
}
results <- do.call(rbind, results)
rownames(results) <- NULL
print(results)
