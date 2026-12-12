# Sections 5.4 and 6. Paired U-R examples and the four AIPW estimates.
library(UnifiedEIFHCT)
data("hybrid_trial")
trial <- subset(hybrid_trial, R == 1)
rct <- aipw_rct(trial, W = trial["x"], cross_fitting = TRUE, e = 0.5,
      os = "GLM")

if ("--rct-comparators" %in% commandArgs(trailingOnly = TRUE)) {
  # Supporting Information S3.2. Randomized regression comparators with HC2 inference.
  hc2 <- function(fit) {
    D <- model.matrix(fit)
    w <- solve(crossprod(D), t(D))["A", ]
    se <- sqrt(sum((w * resid(fit))^2 / (1 - hatvalues(fit))))
    b <- unname(coef(fit)["A"])
    half <- qnorm(0.975) * se
    c(estimate = b, se = se, lower = b - half, upper = b + half)
  }
  results <- rbind("RCT ANOVA" = hc2(lm(Y ~ A, data = trial)),
                   "RCT ANCOVA" = hc2(lm(Y ~ A + x, data = trial)),
                   "RCT AIPW" = rct$summary)
  print(round(results, 3))
} else {
  external_comparison <- subset(hybrid_trial, A == 1 | R == 0)
  ect <- aipw_ect(external_comparison, W = external_comparison["x"], cross_fitting = TRUE,
        os = "GLM", ps = "GLM")
  hct_r <- aipw_hct(hybrid_trial, W = hybrid_trial["x"], cross_fitting = TRUE, e = 0.5, control_mean = "restricted",
        os = "GLM", ps = "GLM")
  hct_u <- aipw_hct(hybrid_trial, W = hybrid_trial["x"], cross_fitting = TRUE, e = 0.5, control_mean = "unrestricted",
        os = "GLM", ps = "GLM")
  results <- rbind("RCT AIPW" = rct$summary, "ECT AIPW" = ect$summary,
                   "HCT-R AIPW" = hct_r$summary, "HCT-U AIPW" = hct_u$summary)
  print(round(results, 3))
  source("Figure/paired-test.R")
  data("hybrid_trial_gap")
  compare <- function(d) {
    fit <- function(model) aipw_hct(d, W = d["x"], e = 0.5, fold = "fold",
                                  os = "GLM", ps = "GLM", control_mean = model)
    test <- UR_test(d, W = d["x"], e = 0.5, fold = "fold", os = "GLM", ps = "GLM")
    c(R = fit("restricted")$estimate, U = fit("unrestricted")$estimate,
      test[c("difference", "se", "z", "p.value")])
  }
  results <- rbind("(a), (c)" = compare(hybrid_trial),
                   "(b), (d)" = compare(hybrid_trial_gap))
  print(figure7_labels(results))
  if (interactive()) invisible(plot_ur(results))
}
