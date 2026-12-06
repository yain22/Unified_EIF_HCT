library(UnifiedEIFHCT)

# Four fitted estimators with 95% Wald intervals. Only synthetic data are used.
# Sampling: iid mixture records, known 1:1 trial randomization, full overlap,
# a binary covariate, and normal outcomes with positive conditional variances.
# Cell estimates are regular, correctly specified finite-dimensional nuisance
# fits here. Outer cross-fitting plus these conditions justify the EIF SEs
# asymptotically; cross-fitting alone gives no general coverage guarantee.
set.seed(10423)
n <- 4000  # n_HCT: generated total; retained RCT and ECT totals differ.
x <- rbinom(n, 1, 0.5)
r <- rbinom(n, 1, plogis(0.3 - 0.5 * x))
a <- r * rbinom(n, 1, 0.5)
noise <- rnorm(n)
fold <- sample(rep(1:2, length.out = n))
results <- list()

for (setting in c("Common control means", "Different control means")) {
  mu <- ifelse(a == 1, 2 + x, 1 + x)
  if (setting == "Different control means")
    mu[r == 0] <- 0.5 + 0.5 * x[r == 0]
  d <- data.frame(R = r, A = a, Y = mu + noise * ifelse(r == 0, 1.2 + 0.3*x, 1), x = x)
  eta <- data.frame(p = rep(NA_real_, n), e = 0.5, m1 = NA_real_, m10 = NA_real_,
                    m0 = NA_real_, v10 = NA_real_, v0 = NA_real_)
  pooled_mean <- p_ect <- rep(NA_real_, n)

  # Fit every nuisance on the other fold, using only its relevant group.
  # With two covariate cells, ordinary within-cell sample variances suffice;
  # flexible mean learners need an appropriate residual-variance procedure.
  for (k in 1:2) {
    for (level in 0:1) {
      train <- d[fold != k & x == level, ]
      test <- fold == k & x == level
      treated <- train$Y[train$A == 1]
      internal <- train$Y[train$R == 1 & train$A == 0]
      external <- train$Y[train$R == 0]
      stopifnot(min(length(treated), length(internal), length(external)) >= 2)
      eta[test, c("p", "m1", "m10", "m0", "v10", "v0")] <-
        as.list(c(mean(train$R), mean(treated), mean(internal), mean(external),
                  var(internal), var(external)))
      pooled_mean[test] <- mean(train$Y[train$A == 0])
      p_ect[test] <- mean(train$R[train$R == train$A])
    }
  }

  # HCT-U fits the two control means separately and estimates the share.
  fit <- list("HCT-U" = aipw_u(d, eta))
  if (setting == "Common control means") {
    restricted <- data.frame(p = eta$p, e = eta$e, m1 = eta$m1,
                             mP = pooled_mean, rho = eta$v10 / eta$v0)
    fit <- c(list("HCT-R" = aipw_r(d, restricted)), fit)
  }
  # HCT-R's common-mean assumption fails in the second scenario, so its
  # restricted-model EIF interval is not presented there as a trial-effect CI.
  trial <- d$R == 1
  ect <- d$A == d$R
  # n_RCT = sum(trial), n_ECT = sum(ect); each SE uses its analyzed total.
  # HCT/RCT numerator divisor = sum(trial); ECT numerator divisor = sum(d$A).
  fit$RCT <- aipw_rct(d[trial, ], eta[trial, ])
  fit$ECT <- aipw_ect(d[ect, ], data.frame(p = p_ect[ect], m0 = eta$m0[ect]))

  values <- t(vapply(fit, function(z) c(estimate = z$estimate, se = z$se), numeric(2)))
  results[[setting]] <- data.frame(setting = setting, estimator = names(fit),
    estimate = values[, "estimate"], se = values[, "se"],
    lower = values[, "estimate"] - qnorm(.975) * values[, "se"],
    upper = values[, "estimate"] + qnorm(.975) * values[, "se"], row.names = NULL)
}
results <- do.call(rbind, results)
rownames(results) <- NULL
print(results, row.names = FALSE, digits = 4)
# RCT/HCT average over both trial arms. ECT uses treated trial profiles and
# its own source probabilities. With different control means their targets
# differ; a narrower interval is not evidence of a better common estimand.
