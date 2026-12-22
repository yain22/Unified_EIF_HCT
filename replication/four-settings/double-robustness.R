# ECT and HCT-R analyses of the same simulated records.
simulate_double_robustness <- function(n_treatment = c(250L, 500L, 1000L),
                                       repetitions = 5000L, seed = 20261209L) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  summaries <- plotted <- list()
  methods <- c("Outcome standardization", "Control weighting", "AIPW")
  target <- 1

  # Each row is a repetition. Given the cell counts, the normal outcome sums
  # are sufficient for all fits and have exactly their individual-data law.
  draw_group <- function(size, prevalence, treated) {
    n_high <- rbinom(repetitions, size, prevalence)
    n <- cbind(size - n_high, n_high)
    means <- c(1, 2) + treated
    y <- sweep(n, 2L, means, "*") + sqrt(n) * rnorm(2L * repetitions)
    list(n = n, y = y)
  }

  for (n1 in n_treatment) {
    n_internal <- n1
    n_external <- 2L * n1
    stopifnot(n1 %% 5L == 0L)
    folds <- lapply(1:5, function(fold) {
      list(treatment = draw_group(n1 / 5L, .7, 1),
           internal = draw_group(n_internal / 5L, .7, 0),
           external = draw_group(n_external / 5L, .3, 0))
    })
    # Pool counts and outcome sums over the four training folds.
    training <- lapply(seq_along(folds), function(k) {
      Reduce(function(a, b) Map(function(x, y) Map(`+`, x, y), a, b), folds[-k])
    })
    for (design in c("ECT", "HCT-R")) {
      hybrid <- design == "HCT-R"
      n_target_trial <- if (hybrid) n1 + n_internal else n1
      omitted_bias <- if (hybrid) 4/15 else .4
      for (outcome_model in c("Correct", "Misspecified")) {
        for (odds_model in c("Correct", "Misspecified")) {
          estimate <- matrix(0, repetitions, 3L, dimnames = list(NULL, methods))
          for (f in seq_along(folds)) {
            train <- training[[f]]
            test <- folds[[f]]
            train_trial <- train$treatment$n
            train_control <- train$external
            test_trial <- test$treatment$n
            test_control <- test$external
            if (hybrid) {
              train_trial <- train_trial + train$internal$n
              train_control$n <- train_control$n + train$internal$n
              train_control$y <- train_control$y + train$internal$y
              test_trial <- test_trial + test$internal$n
              test_control$n <- test_control$n + test$internal$n
              test_control$y <- test_control$y + test$internal$y
            }
            # Fit the control mean and trial participation separately in the
            # training sample. An intercept-only fit omits the binary covariate.
            if (outcome_model == "Correct") {
              control_mean <- train_control$y / train_control$n
            } else {
              control_mean <- rowSums(train_control$y) / rowSums(train_control$n)
            }
            if (odds_model == "Correct") {
              odds <- train_trial / train$external$n
            } else {
              odds <- rowSums(train_trial) / rowSums(train$external$n)
            }
            # With fixed e=1/2 and variance ratio 1, the HCT-R control
            # coefficient p/[p(1-e)+(1-p)] equals odds/(1+odds/2).
            weight <- if (hybrid) odds / (1 + odds/2) else odds
            treated <- rowSums(test$treatment$y) / n1
            standardized <- rowSums(test_trial * control_mean) / n_target_trial
            weighted <- rowSums(test_control$y * weight) / n_target_trial
            residual <- test_control$y - test_control$n * control_mean
            correction <- rowSums(residual * weight) / n_target_trial
            estimate <- estimate + cbind(treated - standardized, treated - weighted,
                                         treated - standardized - correction)
          }
          stopifnot(all(is.finite(estimate)))
          common <- data.frame(design, n_trial = n1,
                               n_internal = if (hybrid) n_internal else 0L,
                               n_external, outcome_model, odds_model)
          # Wrong fits omit X. ECT then uses an external prevalence of .3
          # instead of .7. Pooling both control groups in HCT-R gives 13/30.
          wrong <- c(outcome_model == "Misspecified", odds_model == "Misspecified")
          sig <- apply(estimate, 2L, sd)
          summaries[[length(summaries) + 1L]] <- data.frame(
            common[rep(1L, 3L), ], estimator = methods, target,
            limiting_bias = omitted_bias * c(wrong, all(wrong)), repetitions,
            mean_estimate = colMeans(estimate), bias = colMeans(estimate) - target,
            bias_mcse = sig / sqrt(repetitions), empirical_sd = sig,
            rmse = sqrt(colMeans((estimate - target)^2)), row.names = NULL)
          if (n1 == 500L) {
            plotted[[length(plotted) + 1L]] <- data.frame(
              common[rep(1L, length(estimate)), ],
              estimator = rep(methods, each = repetitions),
              replicate = rep(seq_len(repetitions), 3L),
              estimate = as.vector(estimate), row.names = NULL)
          }
        }
      }
    }
  }
  list(results = do.call(rbind, summaries), replicates = do.call(rbind, plotted))
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  folder <- dirname(normalizePath(script))
  simulation <- simulate_double_robustness()
  write.csv(simulation$results, file.path(folder, "double-robustness-results.csv"),
            row.names = FALSE)
  out <- gzfile(file.path(folder, "double-robustness-replicates.csv.gz"), "wt")
  write.csv(simulation$replicates, out, row.names = FALSE)
  close(out)
}
