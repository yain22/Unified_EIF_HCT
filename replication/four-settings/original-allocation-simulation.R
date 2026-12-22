library(UnifiedEIFHCT)

# Panel A, original enrollment law. The same patients and folds serve both ratios.
simulate_original_allocations <- function(reps = 500L, seed = 20261206L) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  methods <- c("RCT", "ECT", "HCT-R", "HCT-U")
  allocation <- c("1:1", "2:1")
  probability <- c(1/2, 2/3)
  shift <- c(0, .5)
  p <- plogis(.3 - .5*(0:1))
  trial_mass <- p/sum(p)
  variance_ratio <- 1/(1.2 + .3*(0:1))^2
  critical <- qnorm(.975)
  summaries <- counts <- list()
  for (n in c(500L, 1000L)) {
    estimates <- ses <- array(NA_real_, c(reps, length(methods), length(allocation), length(shift)))
    groups <- array(NA_integer_, c(reps, 3L, length(allocation)))
    for (b in seq_len(reps)) {
      x <- rbinom(n, 1, .5)
      R <- rbinom(n, 1, plogis(.3 - .5*x))
      # At e = 1/2, R's Bernoulli sampler gives 1 for a uniform above 1/2.
      # Using the same uniform at both ratios retains every 1:1 treated patient.
      u <- runif(n)
      noise <- rnorm(n, sd = ifelse(R == 1, 1, 1.2 + .3*x))
      fold <- sample(rep(1:5, length.out = n))
      for (j in seq_along(allocation)) {
        e <- probability[j]
        A <- R * (u > 1 - e)
        dat <- data.frame(x, R, A, Y = 1 + x + A + noise, fold)
        groups[b, , j] <- c(sum(A), sum(R - A), sum(1 - R))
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
          ses[b, , j, k] <- vapply(fits, function(fit) fit$se, numeric(1))
        }
      }
    }
    stopifnot(all(is.finite(estimates)), all(is.finite(ses) & ses > 0))
    for (j in seq_along(allocation)) {
      e <- probability[j]
      internal_share <- p*(1 - e) / (p*(1 - e) + (1 - p)*variance_ratio)
      external_share <- sum(trial_mass * (1 - internal_share))
      group <- groups[, , j]
      n_trial <- group[, 1] + group[, 2]
      n_ect <- group[, 1] + group[, 3]
      for (k in seq_along(shift)) {
        d <- shift[k]
        target <- c(1, 1 + d, 1, 1 + d*external_share)
        se <- ses[, , j, k]
        estimate <- estimates[, , j, k]
        error <- sweep(estimate, 2, target, "-")
        covered <- colSums(abs(error) <= critical*se)
        causal_covered <- colSums(abs(estimate - 1) <= critical*se)
        coverage <- covered / reps
        causal_coverage <- causal_covered / reps
        summaries[[length(summaries) + 1L]] <- data.frame(
          N = n, n_HCT = n, expected_trial = n*mean(p), expected_external = n*(1 - mean(p)),
          allocation = allocation[j], e, external_decrement = d,
          estimator = methods, reference = target,
          reference_parameter = c("trial ATE", "ECT statistical target",
                                  "trial ATE", "HCT-U statistical target"),
          restricted_model_status = c(NA, NA, if (d == 0) "holds" else "violated", NA),
          trial_ATE = 1, trial_mean_external_share = external_share,
          repetitions = reps, successful = reps, failed = 0L, covered, coverage_denominator = reps,
          mean_estimate = colMeans(estimate), bias = colMeans(error),
          bias_mcse = apply(error, 2, sd)/sqrt(reps), rmse = sqrt(colMeans(error^2)),
          coverage, coverage_mcse = sqrt(coverage*(1 - coverage)/reps),
          mean_width = colMeans(2*critical*se),
          trial_ATE_covered = causal_covered, trial_ATE_coverage = causal_coverage,
          trial_ATE_coverage_mcse = sqrt(causal_coverage*(1 - causal_coverage)/reps),
          mean_n_randomized = mean(n_trial), mean_n_treated = mean(group[, 1]),
          mean_n_internal = mean(group[, 2]), mean_n_external = mean(group[, 3]),
          mean_n_analyzed = c(mean(n_trial), mean(n_ect), n, n),
          mean_n_trial = c(mean(n_trial), mean(group[, 1]), rep(mean(n_trial), 2L)),
          row.names = NULL
        )
      }
      sample_n <- cbind(group, n_trial, n_ect)
      counts[[length(counts) + 1L]] <- data.frame(
        N = n, n_HCT = n, allocation = allocation[j], e = probability[j],
        sample = c("Trial treated", "Internal control", "External control",
                   "RCT sample / HCT target", "ECT sample"),
        sample_notation = c("n_1", "n_{1,0}", "n_0", "n_RCT", "n_ECT"),
        repetitions = reps, total = colSums(sample_n), mean = colMeans(sample_n),
        minimum = apply(sample_n, 2, min), maximum = apply(sample_n, 2, max),
        row.names = NULL
      )
    }
  }
  list(results = do.call(rbind, summaries), counts = do.call(rbind, counts))
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  output <- dirname(normalizePath(script))
  sim <- simulate_original_allocations()
  write.csv(sim$results, file.path(output, "original-allocation-results.csv"), row.names = FALSE)
  write.csv(sim$counts, file.path(output, "original-allocation-sample-counts.csv"), row.names = FALSE)
  print(sim$results[, c("n_HCT", "allocation", "external_decrement", "estimator", "repetitions",
                        "bias", "rmse", "coverage", "coverage_mcse", "mean_width")],
        row.names = FALSE, digits = 4)
}
