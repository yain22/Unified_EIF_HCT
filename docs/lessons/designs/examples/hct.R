# Six hypothetical records. X is X1. Variances and source probabilities
# are supplied for this illustration of the two estimating equations.
hct_example <- function(external_shift = 0, external_variance = 1.5) {
  dat <- data.frame(
    id = sprintf("P%02d", 1:6),
    R = c(1, 1, 1, 1, 0, 0), A = c(1, 1, 0, 0, 0, 0),
    X = c(0.20, 0.70, 0.30, 0.80, 0.25, 0.65),
    Y = c(8.4, 10.1, 7.2, 8.5, 6.9, 8.0)
  )
  ic <- dat$R * (1 - dat$A)
  ec <- 1 - dat$R
  dat$Y <- dat$Y + ec * external_shift
  e <- 0.5
  p <- 0.55 + 0.15 * dat$X
  v10 <- 1
  v0 <- external_variance
  # The supplied ratio is constant across profiles for both fits.
  r <- v10 / v0
  d <- p * (1 - e) + (1 - p) * r
  lambda <- p * (1 - e) / d
  m1 <- 8 + 2 * dat$X
  treated <- dat$R * dat$A / e * (dat$Y - m1)

  # HCT-R fits the common mean using both control groups.
  pooled_fit <- lm(Y ~ X, data = dat, subset = A == 0)
  mP <- predict(pooled_fit, newdata = dat)
  restricted <- cbind(standardization = dat$R * (m1 - mP), treated = treated,
                      pooled = -p * (ic + ec * r) * (dat$Y - mP) / d)

  # In HCT-U, term sums correspond to the precision-weighted target.
  m10 <- 7 + 1.5 * dat$X
  m0 <- 6.5 + 1.5 * dat$X
  m_tilde <- lambda * m10 + (1 - lambda) * m0
  zeta_star <- (m10 - m0) * lambda * (1 - lambda)
  q <- p / (1 - p)
  unrestricted <- cbind(
    standardization = dat$R * (m1 - m_tilde), treated = treated,
    internal = -ic * lambda / (1 - e) * (dat$Y - m10),
    external = -ec * q * (1 - lambda) * (dat$Y - m0),
    source = -zeta_star * (dat$R - p) / (1 - p),
    internal_variance = zeta_star * ic / (1 - e) * ((dat$Y - m10)^2 / v10 - 1),
    external_variance = -zeta_star * ec * q * ((dat$Y - m0)^2 / v0 - 1)
  )
  dat$lambda <- lambda
  dat$common_mean <- mP
  dat$hybrid_mean <- m_tilde
  dat$restricted <- rowSums(restricted)
  dat$unrestricted <- rowSums(unrestricted)
  n_R <- sum(dat$R)
  estimates <- c(AIPW_R = sum(restricted), AIPW_U = sum(unrestricted)) / n_R
  list(records = dat, estimates = estimates,
       restricted_terms = colSums(restricted) / n_R,
       unrestricted_terms = colSums(unrestricted) / n_R)
}

if (sys.nframe() == 0L) {
  baseline <- hct_example()
  names(baseline$estimates) <- c("AIPW-R", "AIPW-U")
  print(baseline)
  cat("\nDoubling the external control variance\n")
  print(setNames(hct_example(external_variance = 3)$estimates, names(baseline$estimates)))
}
