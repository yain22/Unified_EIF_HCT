library(UnifiedEIFHCT)

# Fresh iid records and five-fold nuisance fits, as in demo("four_settings").
# sizes supplies n_HCT, the generated total. CSV N is its compatibility alias.
simulate_four_settings <- function(reps = 500L, sizes = c(500L, 1000L),
                                  seed = 20261206L, output = ".") {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  methods <- c("RCT", "ECT", "HCT-R", "HCT-U")
  critical <- qnorm(.975)
  summaries <- counts <- vector("list", length(sizes))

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
      d <- data.frame(x, R, A, Y, fold = sample(rep(1:5, length.out = N)))
      group_n[b, ] <- c(sum(A), sum(R - A), sum(1 - R))

      trial <- subset(d, R == 1)
      external_comparison <- subset(d, A == 1 | R == 0)
      fits <- list(
        RCT = aipw_rct(trial, W = trial["x"], fold = "fold", cross_fitting = TRUE, e = 0.5),
        ECT = aipw_ect(external_comparison, W = external_comparison["x"], fold = "fold", cross_fitting = TRUE),
        "HCT-R" = aipw_hct(d, W = d["x"], fold = "fold", cross_fitting = TRUE, e = 0.5, control_mean = "restricted"),
        "HCT-U" = aipw_hct(d, W = d["x"], fold = "fold", cross_fitting = TRUE, e = 0.5, control_mean = "unrestricted")
      )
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
      mean_n_analyzed = c(mean(group_n[, 1] + group_n[, 2]),
                          mean(group_n[, 1] + group_n[, 3]), N, N),
      mean_n_trial = c(mean(group_n[, 1] + group_n[, 2]), mean(group_n[, 1]),
                       rep(mean(group_n[, 1] + group_n[, 2]), 2L)),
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
