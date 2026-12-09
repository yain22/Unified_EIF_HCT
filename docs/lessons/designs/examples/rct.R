# Four hypothetical randomized participants. X is the first baseline covariate.
rct_example <- function(first_x = 0.20) {
  trial <- data.frame(
    id = c("P01", "P02", "P03", "P04"),
    A = c(1, 1, 0, 0),
    X = c(first_x, 0.70, 0.30, 0.80),
    Y = c(8.4, 10.1, 7.2, 8.5)
  )
  anova_fit <- lm(Y ~ A, data = trial)
  ancova_fit <- lm(Y ~ A + X, data = trial)
  # Residualizing A gives the weight attached to each observed outcome.
  u <- residuals(lm(A ~ X, data = trial))
  a_centered <- trial$A - mean(trial$A)
  trial$weight_anova <- a_centered / sum(a_centered^2)
  trial$weight_ancova <- u / sum(u^2)
  trial$anova_term <- trial$weight_anova * trial$Y
  trial$ancova_term <- trial$weight_ancova * trial$Y
  estimates <- c(ANOVA = unname(coef(anova_fit)["A"]),
                 ANCOVA = unname(coef(ancova_fit)["A"]))
  list(records = trial, estimates = estimates)
}

if (sys.nframe() == 0L) {
  print(rct_example())
  cat("\nEqualizing the baseline covariate means across randomized groups\n")
  print(rct_example(first_x = 0.40)$estimates)
}
