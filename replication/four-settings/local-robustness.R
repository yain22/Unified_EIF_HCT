# Local robustness of AIPW-U under controlled nuisance perturbations.
# Run with Rscript; the results CSV is written next to this script.
set.seed(41206)
B <- 200000L
n1 <- 200L
n10 <- 100L
n0 <- 300L
n_trial <- n1 + n10
q <- n_trial / (n_trial + n0)
e <- n1 / n_trial
target <- 0.95
t_grid <- c(-0.5, -0.25, -0.125, -0.0625, 0, 0.0625, 0.125, 0.25, 0.5)

# Each entry is one independent Gaussian dataset with fixed group counts.
# The group mean and within-group sum of squares are independent.
treated_mean <- rnorm(B, mean = 1, sd = 1 / sqrt(n1))
internal_mean <- rnorm(B, mean = 0.2, sd = 1 / sqrt(n10))
external_mean <- rnorm(B, mean = 0, sd = 1 / sqrt(n0))
internal_ss <- rchisq(B, df = n10 - 1)
external_ss <- rchisq(B, df = n0 - 1)

# Evaluate the seven terms of the manuscript estimator using group moments.
# The squared residuals are centered at the working means.
hybrid_perturbation_estimate <- function(t, joint) {
  p <- if (joint) plogis(t) else q
  m0 <- if (joint) t / 4 else 0
  v0 <- exp(t)
  odds <- p / (1 - p)
  share <- p * (1 - e) / (p * (1 - e) + (1 - p) / v0)
  plugin <- 1 - share * 0.2 - (1 - share) * m0
  internal_residual <- internal_mean - 0.2
  external_residual <- external_mean - m0
  internal_mse <- internal_ss / n10 + internal_residual^2
  external_mse <- external_ss / n0 + external_residual^2

  augmented <- plugin + n1 / n_trial * (treated_mean - 1) / e -
    n10 / n_trial * share * internal_residual / (1 - e) -
    n0 / n_trial * odds * (1 - share) * external_residual
  source_correction <- (p - q) / (q * (1 - p))
  internal_correction <- n10 / n_trial * (internal_mse - 1) / (1 - e)
  external_correction <- -n0 / n_trial * odds * (external_mse / v0 - 1)
  augmented + (0.2 - m0) * share * (1 - share) *
    (source_correction + internal_correction + external_correction)
}

# Exact biases for the two paths obtained by taking expectations under the
# same generating law. At t = 0 the estimator has expectation target.
oracle <- hybrid_perturbation_estimate(0, FALSE)
results <- expand.grid(t = t_grid,
                       path = c("External variance", "Joint perturbation"),
                       stringsAsFactors = FALSE)
results$target <- target
for (i in seq_len(nrow(results))) {
  t <- results$t[i]
  joint <- results$path[i] == "Joint perturbation"
  s <- exp(t)
  if (joint) {
    m0 <- t / 4
    share <- s^2 / (s^2 + 3)
    population_bias <- -0.2 * (share - 0.25) +
      (1 - share) * (s - 1) * m0 +
      (0.2 - m0) * share * (1 - share) * (2 * (s - 1) - m0^2)
  } else {
    m0 <- 0
    share <- s / (s + 3)
    population_bias <- -0.15 * ((s - 1) / (s + 3))^2
  }
  shift <- hybrid_perturbation_estimate(t, joint) - oracle
  results$aipw_population_bias[i] <- population_bias
  results$aipw_paired_bias[i] <- mean(shift)
  results$paired_mcse[i] <- sd(shift) / sqrt(B)
  results$plugin_bias[i] <- -0.2 * (share - 0.25) - (1 - share) * m0
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
output <- file.path(dirname(normalizePath(script)), "local-robustness-results.csv")
write.csv(results, output, row.names = FALSE)
