library(UnifiedEIFHCT)

# Five-fold fits at a fixed expected enrollment of 500 randomized participants.
simulate_enrollment <- function(expected_external, reps, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  expected_trial <- 500L
  n <- expected_trial + expected_external
  q <- expected_trial / n
  original_p <- plogis(0.3 - 0.5*(0:1))
  trial_mass <- original_p / sum(original_p)
  external_mass <- (1 - original_p) / sum(1 - original_p)
  # Preserve each source's original distribution of X when changing enrollment.
  p <- q*trial_mass / (q*trial_mass + (1 - q)*external_mass)
  allocation <- c("1:1", "2:1")
  probability <- c(1/2, 2/3)
  shift <- c(0, 0.5)
  methods <- c("RCT", "ECT", "HCT-R", "HCT-U")
  estimates <- standard_errors <- array(NA_real_, c(reps, length(methods),
                                                   length(probability), length(shift)))
  sizes <- array(NA_integer_, c(reps, 3L, length(probability)))

  for (b in seq_len(reps)) {
    R <- rbinom(n, 1, q)
    x <- rbinom(n, 1, ifelse(R == 1, trial_mass[2], external_mass[2]))
    assignment <- runif(n)
    noise <- rnorm(n, sd = ifelse(R == 1, 1, 1.2 + 0.3*x))
    fold <- sample(rep(1:5, length.out = n))
    for (j in seq_along(probability)) {
      e <- probability[j]
      A <- R * (assignment < e)
      dat <- data.frame(x, R, A, Y = 1 + x + A + noise, fold)
      sizes[b, , j] <- c(sum(A), sum(R - A), sum(1 - R))
      # Trial records and their folds are identical across the two shifts.
      randomized <- aipw_rct(dat[R == 1, ], W = x[R == 1], fold = "fold", cross_fitting = TRUE, e = e)
      for (k in seq_along(shift)) {
        dat$Y <- 1 + x + A + noise - (1 - R)*shift[k]
        fits <- list(
          randomized,
          aipw_ect(dat[A == 1 | R == 0, ], W = x[A == 1 | R == 0], fold = "fold", cross_fitting = TRUE),
          aipw_hct(dat, W = dat["x"], fold = "fold", cross_fitting = TRUE, e = e, control_mean = "restricted"),
          aipw_hct(dat, W = dat["x"], fold = "fold", cross_fitting = TRUE, e = e, control_mean = "unrestricted")
        )
        estimates[b, , j, k] <- vapply(fits, function(fit) fit$estimate, numeric(1))
        standard_errors[b, , j, k] <- vapply(fits, function(fit) fit$se, numeric(1))
      }
    }
  }
  # A package error or an unusable interval stops the experiment.
  stopifnot(all(is.finite(estimates)),
            all(is.finite(standard_errors) & standard_errors > 0))

  x <- 0:1
  variance_ratio <- 1 / (1.2 + 0.3*x)^2
  critical <- qnorm(0.975)
  results <- list()
  for (j in seq_along(probability)) {
    e <- probability[j]
    internal_share <- p*(1 - e) / (p*(1 - e) + (1 - p)*variance_ratio)
    external_share <- sum(trial_mass * (1 - internal_share))
    counts <- colMeans(sizes[, , j])
    for (k in seq_along(shift)) {
      d <- shift[k]
      target <- c(1, 1 + d, 1, 1 + d*external_share)
      se <- standard_errors[, , j, k]
      estimate <- estimates[, , j, k]
      error <- sweep(estimate, 2, target, "-")
      covered <- colSums(abs(error) <= critical*se)
      causal_covered <- colSums(abs(estimate - 1) <= critical*se)
      coverage <- covered / reps
      causal_coverage <- causal_covered / reps
      results[[length(results) + 1L]] <- data.frame(
        expected_trial, expected_external, n_HCT = n, allocation = allocation[j],
        e, external_decrement = d,
        estimator = methods, reference = target,
        reference_parameter = c("trial ATE", "ECT statistical target",
                                "trial ATE", "HCT-U statistical target"),
        restricted_model_status = c(NA, NA, if (d == 0) "holds" else "violated", NA),
        trial_ATE = 1, trial_mean_external_share = external_share,
        repetitions = reps, successful = reps, failed = 0L,
        mean_estimate = colMeans(estimate), bias = colMeans(error),
        bias_mcse = apply(error, 2, sd) / sqrt(reps),
        rmse = sqrt(colMeans(error^2)), covered, coverage,
        coverage_mcse = sqrt(coverage*(1 - coverage) / reps),
        mean_width = colMeans(2*critical*se),
        trial_ATE_covered = causal_covered, trial_ATE_coverage = causal_coverage,
        trial_ATE_coverage_mcse = sqrt(causal_coverage*(1 - causal_coverage) / reps),
        mean_n_randomized = sum(counts[1:2]), mean_n_treated = counts[1], mean_n_internal = counts[2],
        mean_n_external = counts[3], row.names = NULL
      )
    }
  }
  do.call(rbind, results)
}

simulate_allocations <- function(reps = 1000L, seed = 20261209L) {
  rbind(simulate_enrollment(1000L, reps, seed),
        simulate_enrollment(2000L, reps, seed + 1L))
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  results <- simulate_allocations()
  write.csv(results, file.path(dirname(normalizePath(script)), "allocation-results.csv"),
            row.names = FALSE, na = "")
}
