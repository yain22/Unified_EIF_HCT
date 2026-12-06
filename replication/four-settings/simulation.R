library(UnifiedEIFHCT)

# Fresh iid records and two-fold nuisance fits, as in demo("four_settings").
# sizes supplies n_HCT, the generated total. CSV N is its compatibility alias.
simulate_four_settings <- function(reps = 500L, sizes = c(500L, 1000L),
                                  seed = 20261206L, output = ".") {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  methods <- c("HCT-R", "HCT-U", "RCT", "ECT")
  critical <- qnorm(.975)
  summaries <- counts <- vector("list", length(sizes))
  cell_fit <- function(z) {
    treated <- z$Y[z$A == 1]
    internal <- z$Y[z$R == 1 & z$A == 0]
    external <- z$Y[z$R == 0]
    stopifnot(min(length(treated), length(internal), length(external)) >= 2L)
    data.frame(e = .5, p = mean(z$R), m1 = mean(treated),
               m10 = mean(internal), m0 = mean(external),
               v10 = var(internal), v0 = var(external),
               mP = mean(z$Y[z$A == 0]), rho = var(internal) / var(external),
               pE = mean(z$R[z$A == z$R]))
  }

  for (s in seq_along(sizes)) {
    N <- sizes[s]  # N = n_HCT; RCT and ECT retain different numbers of records.
    estimates <- ses <- matrix(NA_real_, reps, length(methods),
                               dimnames = list(NULL, methods))
    group_n <- matrix(NA_integer_, reps, 3L,
                      dimnames = list(NULL, c("Trial treated", "Internal control", "External control")))
    for (b in seq_len(reps)) {
      x <- rbinom(N, 1, .5)
      R <- rbinom(N, 1, plogis(.3 - .5 * x))
      A <- R * rbinom(N, 1, .5)
      Y <- rnorm(N, 1 + x + A, ifelse(R == 1, 1, 1.2 + .3 * x))
      d <- data.frame(x, R, A, Y, fold = sample(rep(1:2, length.out = N)))
      group_n[b, ] <- c(sum(A), sum(R - A), sum(1 - R))

      # Every method uses the same observations and held-out folds.
      eta <- data.frame(row.names = seq_len(N))
      for (k in 1:2) {
        train <- d[d$fold != k, ]
        test <- which(d$fold == k)
        cells <- do.call(rbind, lapply(split(train, train$x), cell_fit))
        eta[test, names(cells)] <- cells[as.character(d$x[test]), ]
      }
      trial <- d$R == 1
      ect <- d$A == d$R
      eta_E <- data.frame(p = eta$pE[ect], m0 = eta$m0[ect])
      fits <- list("HCT-R" = aipw_r(d, eta), "HCT-U" = aipw_u(d, eta),
                   RCT = aipw_rct(d[trial, ], eta[trial, ]),
                   ECT = aipw_ect(d[ect, ], eta_E))
      estimates[b, ] <- vapply(fits, function(fit) fit$estimate, numeric(1))
      ses[b, ] <- vapply(fits, function(fit) fit$se, numeric(1))
    }

    valid <- is.finite(estimates) & is.finite(ses) & ses > 0
    stopifnot(all(valid))  # Never discard or replace a failed replication.
    error <- estimates - 1
    covered <- colSums(abs(error) <= critical * ses)
    coverage <- covered / reps
    summaries[[s]] <- data.frame(N, n_HCT = N, estimator = methods, repetitions = reps,
      successful = colSums(valid), failed = reps - colSums(valid),
      covered, coverage_denominator = reps,
      bias = colMeans(error), rmse = sqrt(colMeans(error^2)),
      coverage, coverage_mcse = sqrt(coverage * (1 - coverage) / reps),
      mean_width = colMeans(2 * critical * ses),
      mean_n_analyzed = c(N, N, mean(group_n[, 1] + group_n[, 2]),
                          mean(group_n[, 1] + group_n[, 3])),
      mean_n_trial = c(rep(mean(group_n[, 1] + group_n[, 2]), 3L), mean(group_n[, 1])),
      row.names = NULL)

    # n_RCT is also the HCT trial count. ECT uses n_ECT records and n_1 trial records.
    sample_n <- cbind(group_n, "RCT sample / HCT target" = group_n[, 1] + group_n[, 2],
                     "ECT sample" = group_n[, 1] + group_n[, 3])
    counts[[s]] <- data.frame(N, n_HCT = N, sample = colnames(sample_n),
      sample_notation = c("n_1", "n_{1,0}", "n_0", "n_RCT", "n_ECT"), repetitions = reps,
      total = colSums(sample_n), mean = colMeans(sample_n),
      minimum = apply(sample_n, 2, min), maximum = apply(sample_n, 2, max), row.names = NULL)
    message("Completed ", reps, " replications at n_HCT = ", N, "; no failures.")
  }
  results <- do.call(rbind, summaries)
  sample_counts <- do.call(rbind, counts)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(results, file.path(output, "results.csv"), row.names = FALSE)
  write.csv(sample_counts, file.path(output, "sample-counts.csv"), row.names = FALSE)
  invisible(list(results = results, sample_counts = sample_counts))
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  result <- simulate_four_settings(output = dirname(normalizePath(script)))
  print(result$results, digits = 4, row.names = FALSE)
}
