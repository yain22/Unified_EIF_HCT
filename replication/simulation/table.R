# Run from the repository root with Rscript replication/simulation/table.R.
x <- read.csv("replication/simulation/fixed-target-aggregates.csv")
x <- x[x$nuisance == "Estimated", ]
target <- 0.15
result <- data.frame(n_RCT = x$n_RCT,
                     n_HCT = x$n_treated + x$n_internal + x$n_external,
                     bias = x$mean_estimate - target, empirical_SD = sqrt(x$empirical_variance),
                     mean_SE = x$mean_interval_width / (2 * qnorm(.975)),
                     coverage = x$covered_target / x$repetitions)
metrics <- c("bias", "empirical_SD", "mean_SE", "coverage")
result[metrics] <- lapply(result[metrics], sprintf, fmt = "%.4f")
print(result, row.names = FALSE, right = FALSE)
