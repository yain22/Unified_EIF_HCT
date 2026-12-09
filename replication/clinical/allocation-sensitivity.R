# Run from the unpacked root with UnifiedEIFHCT 0.2.4 and numDeriv installed.
# Rscript replication/clinical/allocation-sensitivity.R six-month-cohort.rds output-directory
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
source("replication/clinical/refit.R")
d <- read_cohort(args[1])
out <- args[2]

trial <- d$R == 1
treated <- trial & d$A == 1
internal <- trial & d$A == 0
external <- !trial
shared <- with(d, age >= 8 & duration >= 1 & hba1c0 < 10)
pooled <- shared & !treated
group <- ifelse(treated, "treated", ifelse(internal, "internal", "external"))
stopifnot(sum(treated) == 229, sum(internal) == 213, sum(external) == 273,
          sum(trial & shared) == 440, all(shared[external]))
y <- d$Y
x <- model.matrix(~ hba1c0 + age + duration + male + pump, d)
x[, -1L] <- scale(x[, -1L])
groups <- list(treated, internal, external, pooled)
fits <- lapply(groups, function(i) lm.fit(x[i, ], y[i]))
coefficients <- vapply(fits, coef, numeric(ncol(x)))
source_fit <- glm.fit(x[shared, ], d$R[shared], family = binomial(),
                      control = glm.control(epsilon = 1e-10, maxit = 100))
variance_control <- fit_variance(x[internal, ], fits[[2]], x)
variance_external <- fit_variance(x[external, ], fits[[3]], x)
b <- cbind(coefficients, coef(source_fit),
           lm.fit(x, log(variance_control))$coefficients,
           lm.fit(x, log(variance_external))$coefficients)
xs <- x[shared, , drop = FALSE]
vi <- fit_variance(x[pooled, ], fits[[4]], xs, internal[pooled])
ve <- fit_variance(x[pooled, ], fits[[4]], xs, external[pooled])
b <- cbind(b, lm.fit(xs, log(vi))$coefficients, lm.fit(xs, log(ve))$coefficients)
h <- numeric(nrow(d))
h[internal] <- rowSums(qr.Q(fits[[2]]$qr)^2)
h[external] <- rowSums(qr.Q(fits[[3]]$qr)^2)
h_pool <- numeric(nrow(d))
h_pool[pooled] <- rowSums(qr.Q(fits[[4]]$qr)^2)

# Score rows reproduce the published full-sample mean, source and variance fits.
scores <- function(beta, e) {
  f <- x %*% matrix(beta, nrow = ncol(x))
  vi <- ve <- rep(1, nrow(x))
  vi[shared] <- exp(f[shared, 8])
  ve[shared] <- exp(f[shared, 9])
  r <- y - f[, 1:4, drop = FALSE]
  p <- rep(1, nrow(d))
  p[shared] <- plogis(f[shared, 5])
  v_c <- exp(f[, 6])
  v_x <- exp(f[, 7])
  ratio <- v_c / v_x
  l <- p * (1 - e) / (p * (1 - e) + (1 - p) * ratio)
  w <- numeric(nrow(d))
  w[shared] <- p[shared] / (1 - p[shared])
  qc <- r[, 2]^2 / v_c
  qx <- r[, 3]^2 / v_x
  # -(R-p)/(1-p) equals -1 for eligible trial and w for external records.
  share_score <- -trial + external * w +
    internal * (qc - 1) / (1 - e) - external * w * (qx - 1)
  u <- trial * (f[, 1] - l * f[, 2] - (1 - l) * f[, 3]) +
    treated * r[, 1] / e - internal * l * r[, 2] / (1 - e) -
    external * w * (1 - l) * r[, 3] +
    (f[, 2] - f[, 3]) * l * (1 - l) * share_score
  p_r <- p
  p_r[shared] <- pmin(1 - 1e-6, pmax(1e-6, p[shared]))
  common <- ifelse(shared, f[, 4], f[, 2])
  rho <- vi / ve
  den_r <- p_r * (1 - e) + (1 - p_r) * rho
  control_weight <- p_r * (internal + external * rho) / den_r
  r_score <- trial * (f[, 1] - common) + treated * r[, 1] / e -
    control_weight * (y - common)
  nuisance <- cbind(x * (treated * r[, 1]), x * (internal * r[, 2]),
                    x * (external * r[, 3]), x * (pooled * r[, 4]),
                    x * (shared * (trial - p)),
                    x * (internal * (qc / (1 - h) - 1)),
                    x * (external * (qx / (1 - h) - 1)),
                    x * ((internal & shared) * (r[, 4]^2 / ((1 - h_pool) * vi) - 1)),
                    x * (external * (r[, 4]^2 / ((1 - h_pool) * ve) - 1)))
  list(nuisance = nuisance, numerator = cbind("HCT-R" = r_score, "HCT-U" = u),
       share_r = p_r * (1 - e) / den_r, share_u = l, ratio_r = rho)
}

result <- list()
weights <- list()
for (e in c(.5, sum(treated) / sum(trial))) {
  s <- scores(b, e)
  q <- mean(trial)
  t <- colMeans(s$numerator) / q
  # Differentiate the actual joint score, with the allocation held fixed.
  D <- numDeriv::jacobian(function(beta) {
    fitted <- scores(beta, e)
    colMeans(cbind(fitted$nuisance, fitted$numerator))
  }, as.vector(b))
  k <- seq_len(length(b))
  a <- solve(t(D[k, , drop = FALSE]), t(D[-k, , drop = FALSE]))
  influence <- (s$numerator - outer(trial, t) - s$nuisance %*% a) / q
  se <- apply(influence, 2, function(z) {
    v <- tapply(z, group, var)
    sqrt(sum(table(group) * v)) / nrow(d)
  })
  result[[length(result) + 1L]] <- data.frame(
    allocation = e, estimator = names(t), estimate = t, se = se,
    lower = t - qnorm(.975) * se, upper = t + qnorm(.975) * se)
  summaries <- list(variance_ratio_R = s$ratio_r,
                    variance_ratio_U = variance_control / variance_external,
                    internal_share_R = s$share_r, internal_share_U = s$share_u)
  for (nm in names(summaries)) {
    z <- summaries[[nm]][trial & shared]
    v <- quantile(z, c(.05, .25, .50, .75, .95), names = FALSE)
    weights[[length(weights) + 1L]] <- data.frame(
      allocation = e, quantity = nm, n = length(z), q05 = v[1], q25 = v[2],
      median = v[3], q75 = v[4], q95 = v[5], mean = mean(z))
  }
}
est <- do.call(rbind, result)
baseline <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
ref <- baseline[match(c("AIPW-R", "AIPW-U"), as.character(baseline$estimator)), ]
stopifnot(max(abs(est$estimate[1:2] - ref$estimate)) < 1e-7,
          max(abs(est$se[1:2] - ref$analytic_se)) < 1e-7)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(est, file.path(out, "allocation-estimates.csv"), row.names = FALSE)
write.csv(do.call(rbind, weights), file.path(out, "allocation-weights.csv"), row.names = FALSE)
