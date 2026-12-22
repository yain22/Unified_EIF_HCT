library(UnifiedEIFHCT)

if (requireNamespace("glmnet", quietly = TRUE) &&
    requireNamespace("MASS", quietly = TRUE) &&
    requireNamespace("nleqslv", quietly = TRUE)) {
  data("hybrid_trial")
  fits <- gao_comparators(hybrid_trial, "x")
  stopifnot(identical(fits$estimator, c("ACW", "Adaptive lasso")),
            all(fits$trial_n == 2075), all(fits$shared_trial_n == 2075),
            all(fits$external_n == 1925), all(fits$retained == c(1925, 38)),
            max(abs(fits$estimate - c(.961098870011606, .935398079137053))) < 1e-8,
            max(abs(fits$analytic_se - c(.0382579130052543, .0315484250112583))) < 1e-8,
            max(abs(fits$lower - fits$estimate + qnorm(.975) * fits$analytic_se)) < 1e-12,
            max(abs(fits$upper - fits$estimate - qnorm(.975) * fits$analytic_se)) < 1e-12)

  # A synthetic cohort with two trial-only records.
  d <- withr::with_seed(20416, {
    n <- 600
    data.frame(R = rep(c(1, 1, 0), each = n / 3), A = rep(c(1, 0, 0), each = n / 3),
               Y = rnorm(n), hba1c0 = runif(n, 6, 9), age = runif(n, 10, 60),
               duration = runif(n, 2, 9), male = rbinom(n, 1, 0.5), pump = rbinom(n, 1, 0.6))
  })
  d$hba1c0[c(1, 202)] <- 10.5
  shared <- d$hba1c0 < 10
  covariates <- c("hba1c0", "age", "duration", "male", "pump")
  both <- gao_cgm(d)
  restricted <- gao_comparators(d[shared, ], covariates)
  m1 <- lm(Y ~ hba1c0 + age + duration + male + pump, d, subset = A == 1)
  m10 <- lm(Y ~ hba1c0 + age + duration + male + pump, d, subset = R == 1 & A == 0)
  rows <- d[!shared, ]
  one <- predict(m1, rows)
  zero <- predict(m10, rows)
  score <- one - zero + 2 * rows$A * (rows$Y - one) -
    2 * (1 - rows$A) * (rows$Y - zero)
  target <- (398 * restricted$estimate + sum(score)) / 400
  extra <- vapply(target, function(x) sum((score - x)^2), numeric(1))
  variance <- ((398 * restricted$analytic_se)^2 +
                 398 * (restricted$estimate - target)^2 + extra) / 400^2
  stopifnot(all(both$trial_n == 400), all(both$shared_trial_n == 398),
            all(both$external_n == 200), identical(both$retained, restricted$retained),
            max(abs(both$estimate - target)) < 1e-9,
            max(abs(both$analytic_se - sqrt(variance))) < 1e-9,
            identical(tail(analyze_cgm(d, include_comparators = TRUE)$estimator, 2),
                      c("ANOVA", "ANCOVA")))

  # The software criterion does not define normalized infinite penalties.
  block <- data.frame(x = rep(0:1, 6), R = 1, A = 0, Y = rep(c(0, 1, 1, 2, 2, 3), 2))
  tied <- rbind(block, transform(block, A = 1, Y = Y + 1), transform(block, R = 0))
  expect_error <- function(expr, pattern) {
    err <- tryCatch(expr, error = identity)
    stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), fixed = TRUE))
  }
  expect_error(gao_comparators(tied, "x"), "nonzero pilot")
  expect_error(gao_comparators(tied, "x", tied$R == 1), "include all external")
  expect_error(gao_comparators(tied, "Y"), "baseline covariate")
  tied$Y[tied$R == 1 & tied$A == 0] <- 0
  expect_error(gao_comparators(tied, "x"), "residual variance ratio")
}
