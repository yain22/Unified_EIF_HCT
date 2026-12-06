# Save this script beside cgm-estimates.csv and run it from that folder.
# Intervals use the standard errors from 2,000 participant bootstrap resamples.
results <- read.csv("cgm-estimates.csv")
margin <- qnorm(0.975) * results$bootstrap_se
results$lower <- results$estimate - margin
results$upper <- results$estimate + margin
print(results[c("design", "estimator", "estimate", "lower", "upper")],
      digits = 4, row.names = FALSE)

