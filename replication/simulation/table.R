# Reproduce the six fixed-count scenarios from their Monte Carlo aggregates.
original <- read.csv("replication/simulation/fixed-target-aggregates.csv")
original <- subset(original, nuisance == "Estimated")
extra <- read.csv("replication/simulation/fixed-target-additional.csv")

original$n_HCT <- original$n_RCT + original$n_external
original$target <- .15
original$bias <- original$mean_estimate - original$target
original$empirical_SD <- sqrt(original$empirical_variance)
original$mean_SE <- original$mean_interval_width / (2 * qnorm(.975))
columns <- c("n_HCT","n_RCT","n_treated","n_internal","n_external","repetitions","target","bias",
             "empirical_SD","mean_SE","covered_target")
result <- rbind(original[columns],extra[columns])
result <- result[order(result$n_RCT,result$n_external,result$n_treated), ]
result$allocation <- ifelse(result$n_treated == result$n_internal, "1:1", "2:1")
coverage <- result$covered_target/result$repetitions
result$coverage_pct <- 100*coverage
result$MCSE_pp <- 100*sqrt(coverage*(1-coverage)/result$repetitions)
print(result[c("n_HCT","n_RCT","n_external","allocation","repetitions","target","bias",
               "empirical_SD","mean_SE","coverage_pct","MCSE_pp")], row.names = FALSE, digits = 5)
