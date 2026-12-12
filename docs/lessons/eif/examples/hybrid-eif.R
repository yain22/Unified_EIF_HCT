# Exact finite version of the example in the EIF lab.
# Each row is equally likely; the 72 rows enumerate the law, not a random sample.

hybrid_example <- function(delta = 0.2, external_variance = 1) {
  z <- c(-sqrt(3), 0, 0, 0, 0, sqrt(3))
  x <- rep(0:1, each = 36)
  s <- rep(rep(c(1, 1, 1, 0, 0, 0), each = 6), 2)
  a <- rep(rep(c(1, 1, 0, 0, 0, 0), each = 6), 2)
  m <- 0.4 * x
  p <- 0.5
  e <- 2/3
  lambda <- p * (1 - e) / (p * (1 - e) + (1 - p) / external_variance)
  y <- ifelse(a == 1, m + 1, ifelse(s == 1, m, m - delta)) +
    ifelse(s == 1, 1, sqrt(external_variance)) * rep(z, 12)
  internal <- s * (1 - a)
  external <- 1 - s
  treated_term <- a / e * (y - (m + 1))
  internal_residual <- y - m
  external_residual <- y - (m - delta)
  trial_if <- (treated_term - internal / (1 - e) * internal_residual) / p
  fixed_if <- (treated_term - internal / (1 - e) * lambda * internal_residual -
    external * p / (1 - p) * (1 - lambda) * external_residual) / p
  # The source and variance derivatives are needed because lambda is fitted.
  log_variance_score <- internal / (1 - e) * (internal_residual^2 - 1) -
    external * p / (1 - p) * (external_residual^2 / external_variance - 1)
  hybrid_if <- fixed_if + delta * lambda * (1 - lambda) / p *
    (-(s - p) / (1 - p) + log_variance_score)
  gap <- (1 - lambda) * delta
  list(estimate = c(hybrid = 1 + gap, trial = 1, gap = gap), lambda = lambda,
       influence = data.frame(hybrid = hybrid_if, trial = trial_if,
                              gap = hybrid_if - trial_if))
}

fit <- hybrid_example()
print(setNames(fit$estimate, c("HCT-U statistical target", "Trial effect", "Hybrid target minus trial effect")))
print(unique(fit$lambda))                    # internal-control share = 0.25
print(mean(fit$influence$hybrid^2))          # variance coefficient = 4.528125
print(sqrt(mean(fit$influence$hybrid^2) / 300)) # asymptotic SE for 300 iid records

# At equal means the targets coincide. Their difference can still change
# along paths in HCT-U, so the EIF of the difference can be nonzero.
common <- hybrid_example(delta = 0)
print(common$estimate["gap"])                # zero
print(mean(common$influence$gap^2))          # 4.5

stopifnot(isTRUE(all.equal(unname(fit$estimate), c(1.15, 1, 0.15))),
          isTRUE(all.equal(mean(fit$influence$hybrid^2), 4.528125)),
          isTRUE(all.equal(mean(common$influence$gap^2), 4.5)))
