# Section 6.2. Six estimates from the same simulated trial.
library(UnifiedEIFHCT)
data("hybrid_trial")
trial <- subset(hybrid_trial, R == 1)
external_comparison <- subset(hybrid_trial, A == 1 | R == 0)

# Treatment coefficient, HC2 standard error and 95% Wald interval.
hc2 <- function(fit) {
  D <- model.matrix(fit)
  w <- solve(crossprod(D), t(D))["A", ]
  se <- sqrt(sum((w * resid(fit))^2 / (1 - hatvalues(fit))))
  b <- unname(coef(fit)["A"])
  half <- qnorm(0.975) * se
  c(estimate = b, se = se, lower = b - half, upper = b + half)
}

anova_fit  <- lm(Y ~ A, data = trial)
ancova_fit <- lm(Y ~ A + x, data = trial)
rct   <- aipw_rct(trial, strata = "x", fold = "fold", e = 0.5)
ect   <- aipw_ect(external_comparison, strata = "x", fold = "fold")
hct_r <- aipw_r(hybrid_trial, strata = "x", fold = "fold", e = 0.5)
hct_u <- aipw_u(hybrid_trial, strata = "x", fold = "fold", e = 0.5)

results <- rbind("RCT ANOVA" = hc2(anova_fit), "RCT ANCOVA" = hc2(ancova_fit),
                 "RCT AIPW" = rct$summary, "ECT AIPW" = ect$summary,
                 "HCT-R AIPW" = hct_r$summary, "HCT-U AIPW" = hct_u$summary)
print(round(results, 3))
