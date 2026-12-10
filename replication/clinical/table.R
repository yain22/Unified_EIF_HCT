# Four EIF-based six-month contrasts with analytic 95% Wald intervals.
est <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
margin <- qnorm(.975) * est$analytic_se
est$lower <- est$estimate - margin
est$upper <- est$estimate + margin
print(est[c("design", "estimator", "estimate", "analytic_se", "lower", "upper")],
      row.names = FALSE, digits = 4)
