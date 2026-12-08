library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")

# Synthetic iid records with a binary baseline covariate, common control means,
# positive variances, full overlap, and known 1:1 trial randomization.
# Prespecified folds exclude each evaluated record from its nuisance fits.
randomized <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)

rct <- aipw_rct(randomized, strata = "x", fold = "fold", e = 0.5)
hct_r <- aipw_r(hybrid_trial, strata = "x", fold = "fold", e = 0.5)
hct_u <- aipw_u(hybrid_trial, strata = "x", fold = "fold", e = 0.5)
ect <- aipw_ect(external_comparison, strata = "x", fold = "fold")

results <- rbind(RCT = rct$summary, "HCT-R" = hct_r$summary,
                 "HCT-U" = hct_u$summary, ECT = ect$summary)
print(round(results, 3))

# Each SE uses its design's analyzed total n_HCT, n_RCT, or n_ECT.
# These cell fits are regular under this data-generating law; cross-fitting
# alone does not establish valid inference for arbitrary nuisance learners.
