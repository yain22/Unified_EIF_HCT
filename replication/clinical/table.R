# Five six-month contrasts with analytic 95% Wald intervals.
est <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
est <- est[match(c("ANOVA", "ANCOVA", "AIPW", "AIPW-R", "AIPW-U"), est$estimator), ]
margin <- qnorm(.975) * est$analytic_se
est$lower <- est$estimate - margin
est$upper <- est$estimate + margin
print(est[c("design", "estimator", "estimate", "analytic_se", "lower", "upper")],
      row.names = FALSE, digits = 4)
