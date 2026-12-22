# Reproduce the six fixed-count scenarios from their Monte Carlo aggregates.
original <- read.csv("replication/simulation/fixed-target-aggregates.csv")
extra <- read.csv("replication/simulation/fixed-target-additional.csv")
result <- rbind(original, extra)
stopifnot(identical(result$folds, rep(5L, 6L)))
result <- result[order(result$n_RCT,result$n_external,result$n_treated), ]
result$allocation <- ifelse(result$n_treated == result$n_internal, "1:1", "2:1")
coverage <- result$covered_target/result$repetitions
result$coverage_pct <- 100*coverage
result$MCSE_pp <- 100*sqrt(coverage*(1-coverage)/result$repetitions)
print(result[c("n_HCT","n_RCT","n_external","allocation","repetitions","target","bias",
               "empirical_SD","mean_SE","coverage_pct","MCSE_pp")], row.names = FALSE, digits = 5)
