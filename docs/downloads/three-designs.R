library(UnifiedEIFHCT)

# Synthetic iid records, known 1:1 trial randomization, full overlap, a binary
# covariate, and positive conditional variances. Finite-cell nuisance fits are
# regular here; cross-fitting alone gives no general coverage guarantee.
set.seed(10423)
n <- 4000  # n_HCT; RCT and ECT retain their own analysis subsets.
x <- rbinom(n, 1, 0.5)
r <- rbinom(n, 1, plogis(0.3 - 0.5 * x))
a <- r * rbinom(n, 1, 0.5)
noise <- rnorm(n)
fold <- sample(rep(1:2, length.out = n))
results <- list()

for (setting in c("Common control means", "Different control means")) {
  mu <- ifelse(a == 1, 2 + x, 1 + x)
  if (setting == "Different control means")
    mu[r == 0] <- 0.5 + 0.5 * x[r == 0]
  d <- data.frame(R = r, A = a, Y = mu + noise * ifelse(r == 0, 1.2 + 0.3*x, 1),
                  x = x, fold = fold)
  randomized <- subset(d, R == 1)
  external_comparison <- subset(d, A == 1 | R == 0)

  fits <- list(RCT = aipw_rct(randomized, W = randomized["x"], cross_fitting = TRUE, e = 0.5),
        os = "GLM")
  fits$ECT <- aipw_ect(external_comparison, W = external_comparison["x"], cross_fitting = TRUE,
        os = "GLM", ps = "GLM")
  if (setting == "Common control means")
    fits[["HCT-R"]] <- aipw_hct(d, W = d["x"], cross_fitting = TRUE, e = 0.5, control_mean = "restricted",
          os = "GLM", ps = "GLM", variance_model = "empirical")
  fits[["HCT-U"]] <- aipw_hct(d, W = d["x"], cross_fitting = TRUE, e = 0.5, control_mean = "unrestricted",
        os = "GLM", ps = "GLM", variance_model = "empirical")

  values <- do.call(rbind, lapply(fits, function(fit) fit$summary))
  results[[setting]] <- data.frame(setting = setting, estimator = names(fits),
                                    values, row.names = NULL)
}
results <- do.call(rbind, results)
rownames(results) <- NULL
print(results, row.names = FALSE, digits = 4)

# The restricted-model HCT-R interval is shown only under common control means.
# When control means differ, HCT-U and ECT target different contrasts from the
# trial effect; a narrower interval does not imply a better common estimand.
