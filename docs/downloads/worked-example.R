# Section 6. Run with UnifiedEIFHCT 0.3.5 and its optional comparison packages.
library(UnifiedEIFHCT)
data("hybrid_trial")
print(with(hybrid_trial, table(R, A)))
trial <- subset(hybrid_trial, R == 1)
rct <- aipw_rct(trial, W = trial["x"], cross_fitting = TRUE, e = 0.5,
      os = "GLM")

if ("--rct-comparators" %in% commandArgs(trailingOnly = TRUE)) {
  # Supporting Information S3.2. Use the treatment coefficient's influence function.
  regression_if <- function(fit) {
    a <- trial$A
    pi_hat <- mean(a)
    phi <- (a - pi_hat) * resid(fit) / (pi_hat * (1 - pi_hat))
    se <- sd(phi) / sqrt(length(phi))
    b <- unname(coef(fit)["A"])
    half <- qnorm(0.975) * se
    c(estimate = b, se = se, lower = b - half, upper = b + half)
  }
  results <- rbind("RCT ANOVA" = regression_if(lm(Y ~ A, data = trial)),
                   "RCT ANCOVA" = regression_if(lm(Y ~ A + x, data = trial)),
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

  # ACW and the pre-matching adaptive lasso use all shared records together.
  extra <- gao_comparators(hybrid_trial, "x")
  other <- extra[c("estimate", "analytic_se", "lower", "upper")]
  names(other)[2] <- "se"
  rownames(other) <- c("HCT-R ACW", "HCT-R Adaptive Lasso")
  base <- rbind("RCT AIPW" = rct$summary, "ECT AIPW" = ect$summary,
                "HCT-R AIPW" = hct_r$summary, "HCT-U AIPW" = hct_u$summary)
  results <- rbind(base, as.matrix(other))
  print(round(results, 3))
  print(extra[c("estimator", "retained", "external_n")], row.names = FALSE)
}
