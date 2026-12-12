library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")

# Synthetic iid records with a binary baseline covariate, common control means,
# positive variances, full overlap, and known 1:1 trial randomization.
# Prespecified folds exclude each evaluated record from its nuisance fits.
randomized <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)

rct <- aipw_rct(randomized, W = randomized["x"], cross_fitting = TRUE, e = 0.5,
      os = "GLM")
ect <- aipw_ect(external_comparison, W = external_comparison["x"], cross_fitting = TRUE,
      os = "GLM", ps = "GLM")
hct_r <- aipw_hct(hybrid_trial, W = hybrid_trial["x"], cross_fitting = TRUE, e = 0.5, control_mean = "restricted",
      os = "GLM", ps = "GLM")
hct_u <- aipw_hct(hybrid_trial, W = hybrid_trial["x"], cross_fitting = TRUE, e = 0.5, control_mean = "unrestricted",
      os = "GLM", ps = "GLM")

results <- rbind(RCT = rct$summary, ECT = ect$summary,
                 "HCT-R" = hct_r$summary, "HCT-U" = hct_u$summary)
print(round(results, 3))

data("hybrid_trial_gap", package = "UnifiedEIFHCT")
common <- UR_test(hybrid_trial, W = hybrid_trial["x"], e = 0.5,
                  os = "GLM", ps = "GLM")
gap <- UR_test(hybrid_trial_gap, W = hybrid_trial_gap["x"], e = 0.5,
               os = "GLM", ps = "GLM")
print(signif(rbind("A4 holds" = common, "A4 fails" = gap)[, c("difference", "se", "z", "p.value")], 3))

# Each SE uses its design's analyzed total n_RCT, n_ECT, or n_HCT.
# These cell fits are regular under this data-generating law; cross-fitting
# alone does not establish valid inference for arbitrary nuisance learners.
