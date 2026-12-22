# Cross-fitted AIPW in randomized trials with three outcome regressions.
# Run with Rscript; the results CSV is written next to this script.
set.seed(41207)
n <- 504L
B <- 5000L
methods <- c("Intercept only", "Linear", "Quadratic")

predict_means <- function(basis, y, train, test) {
  xtrain <- basis[train, , drop = FALSE]
  xtest <- basis[test, , drop = FALSE]
  b_linear <- lm.fit(xtrain[, 1:2], y[train])$coefficients
  b_quadratic <- lm.fit(xtrain, y[train])$coefficients
  cbind(intercept = rep(mean(y[train]), sum(test)),
        linear = drop(xtest[, 1:2] %*% b_linear),
        quadratic = drop(xtest %*% b_quadratic))
}

rct_fit <- function(x, y, a, fold, e) {
  basis <- cbind(1, x, x^2 - 1)
  score <- matrix(0, nrow = length(y), ncol = 3L)
  for (k in 1:5) {
    test <- fold == k
    m1 <- predict_means(basis, y, !test & a == 1L, test)
    m0 <- predict_means(basis, y, !test & a == 0L, test)
    score[test, ] <- m1 - m0 + a[test] * (y[test] - m1) / e -
      (1 - a[test]) * (y[test] - m0) / (1 - e)
  }
  estimate <- colMeans(score)
  se <- apply(score, 2L, sd) / sqrt(length(y))
  list(estimate = estimate, se = se)
}

summaries <- list()
for (ratio in 1:2) {
  e <- ratio / (1 + ratio)
  n1 <- as.integer(n * e)
  n0 <- n - n1
  # Assign whole allocation blocks to five folds, then randomly permute
  # the paired labels. Each fold retains the exact treatment ratio.
  treatment <- rep(c(1L, 0L), c(n1, n0))
  control_fold <- rep_len(1:5, n0)
  fold_id <- c(rep(control_fold, each = ratio), control_fold)
  estimates <- errors <- matrix(0, nrow = B, ncol = length(methods))
  for (b in seq_len(B)) {
    x <- rnorm(n)
    index <- sample.int(n)
    a <- treatment[index]
    fold <- fold_id[index]
    y <- x + (x^2 - 1) / 2 + a * (1 + x / 2) + rnorm(n)
    fit <- rct_fit(x, y, a, fold, e)
    estimates[b, ] <- fit$estimate
    errors[b, ] <- fit$se
  }
  empirical_sd <- apply(estimates, 2L, sd)
  deviation <- estimates - 1
  coverage <- colMeans(abs(deviation) <= qnorm(0.975) * errors)
  inv_allocation <- 1 / e + 1 / (1 - e)
  asymptotic_variance <- c(3.75 / e + 2.5 / (1 - e),
                           0.25 + 1.5 * inv_allocation,
                           0.25 + inv_allocation)
  summaries[[ratio]] <- data.frame(
    allocation = paste0(ratio, ":1"), n_RCT = n, n1 = n1, n10 = n0,
    repetitions = B, method = methods, target = 1,
    bias = colMeans(deviation), bias_mcse = empirical_sd / sqrt(B),
    empirical_sd = empirical_sd, mean_se = colMeans(errors),
    asymptotic_sd = sqrt(asymptotic_variance / n),
    rmse = sqrt(colMeans(deviation^2)), coverage = coverage,
    coverage_mcse = sqrt(coverage * (1 - coverage) / B),
    variance_reduction = 1 - (empirical_sd / empirical_sd[1L])^2
  )
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
output <- file.path(dirname(normalizePath(script)), "rct-adjustment-results.csv")
write.csv(do.call(rbind, summaries), output, row.names = FALSE)
