library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")
print(with(hybrid_trial, table(R, A)))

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

compare <- function(d) {
  fit <- function(model) aipw_hct(d, W = d["x"], e = 0.5, fold = "fold",
                                os = "GLM", ps = "GLM", control_mean = model)
  test <- UR_test(d, W = d["x"], e = 0.5, fold = "fold", os = "GLM", ps = "GLM")
  c(R = fit("restricted")$estimate, U = fit("unrestricted")$estimate,
    test[c("difference", "se", "z", "p.value")])
}
results <- rbind("(a), (c)" = compare(hybrid_trial),
                 "(b), (d)" = compare(hybrid_trial_gap))
print(plot_ur(results))
print(c(influence_correlation = cor(hct_r$influence, hct_u$influence)))

# Hold out fold 1 and estimate the two covariate profiles on the other four.
train <- subset(hybrid_trial, fold != 1)
internal <- subset(train, R == 1 & A == 0)
external <- subset(train, R == 0)
controls <- subset(train, A == 0)
pool <- with(controls, ave(Y, x))
mse <- tapply((controls$Y - pool)^2, controls$R, mean)
v <- function(y) mean((y - mean(y))^2)
profiles <- data.frame(
  x = 0:1,
  m10 = with(internal, tapply(Y, x, mean)),
  m0 = with(external, tapply(Y, x, mean)),
  p = with(train, tapply(R, x, mean)),
  p_E = with(subset(train, A == 1 | R == 0), tapply(R, x, mean)),
  r_R = unname(mse["1"] / mse["0"]),
  r_U = with(internal, tapply(Y, x, v)) / with(external, tapply(Y, x, v))
)
profiles$odds_E <- profiles$p_E / (1 - profiles$p_E)
print(round(profiles, 3), row.names = FALSE)
