# Group-centered variance for independent groups of fixed size.
fixed_se <- function(influence, group) {
  groups <- split(influence, group)
  sqrt(sum(vapply(groups, function(u) length(u) * var(u), numeric(1)))) / length(influence)
}

# Log-link quasi-Gamma fit to HC2-adjusted squared residuals.
fit_logvariance <- function(v, response) {
  center <- c(0, mean(v[, 2]))
  scale <- c(1, sd(v[, 2]))
  design <- sweep(sweep(v, 2, center, "-"), 2, scale, "/")
  beta <- c(log(mean(response)), 0)
  state <- function(b) {
    eta <- drop(design %*% b)
    ratio <- response * exp(-eta)
    list(objective = sum(eta + ratio), gradient = drop(crossprod(design, 1 - ratio)),
         ratio = ratio)
  }
  for (iter in seq_len(100L)) {
    current <- state(beta)
    if (max(abs(current$gradient)) < nrow(v) * 1e-10) break
    step <- solve(crossprod(design, design * current$ratio), current$gradient)
    decrease <- sum(step * current$gradient)
    rate <- 1
    repeat {
      trial <- state(beta - rate * step)
      threshold <- current$objective - 1e-4 * rate * decrease + 1e-12 * max(1, abs(current$objective))
      if (is.finite(trial$objective) && trial$objective <= threshold) break
      rate <- rate / 2
      if (rate < 2^-35) stop("Variance regression line search failed.")
    }
    beta <- beta - rate * step
  }
  stopifnot(max(abs(state(beta)$gradient)) < nrow(v) * 1e-10)
  beta <- beta / scale
  beta[1] <- beta[1] - center[2] * beta[2]
  beta
}

fit_hybrid_sandwich <- function(data, group) {
  x <- as.matrix(data[paste0("X", 1:10)])
  g <- cbind(1, x)
  z <- cbind(g, x^2)
  v <- g[, 1:2, drop = FALSE]
  y <- data$Y
  R <- data$R
  T <- data$R * data$A
  C <- R - T
  E <- 1 - R
  N <- length(y)
  q <- mean(R)
  e <- sum(T) / sum(R)
  a <- 1 - e

  # Outcome, source, and control variance regressions.
  groups <- list(bT = T, bC = C, bE = E)
  means <- list()
  leverage <- numeric(N)
  for (name in names(groups)) {
    rows <- groups[[name]] == 1
    fit <- lm.fit(z[rows, , drop = FALSE], y[rows])
    stopifnot(fit$rank == ncol(z))
    means[[name]] <- drop(z %*% fit$coefficients)
    leverage[rows] <- rowSums(qr.Q(fit$qr)^2)
  }
  stopifnot(all(leverage < 1 - 1e-10))
  source <- glm.fit(g, R, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 100))
  stopifnot(source$converged, !source$boundary, source$rank == ncol(g))
  eta <- drop(g %*% source$coefficients)
  p <- plogis(eta)
  w <- exp(eta)
  rT <- y - means$bT
  rC <- y - means$bC
  rE <- y - means$bE
  variance <- function(rows, residual) {
    beta <- fit_logvariance(v[rows, , drop = FALSE], residual[rows]^2 / (1 - leverage[rows]))
    exp(drop(v %*% beta))
  }
  vC <- variance(C == 1, rC)
  vE <- variance(E == 1, rE)
  nuisance <- data.frame(p = p, e = e, m1 = means$bT, m10 = means$bC, m0 = means$bE,
                         v10 = vC, v0 = vE)
  fit <- aipw_hct(data, nuisance, control_mean = "unrestricted")

  # Nuisance equations and their empirical Jacobian.
  basis <- list(bT = z, bC = z, bE = z, eta = g, gC = v, gE = v)
  sizes <- vapply(basis, ncol, integer(1))
  index <- split(seq_len(sum(sizes)), rep(names(sizes), sizes))
  jacobian <- matrix(0, sum(sizes), sum(sizes))
  RC <- rC^2 / vC
  RE <- rE^2 / vE
  equations <- cbind(z * (T * rT), z * (C * rC), z * (E * rE), g * (R - p),
                     v * (C * (RC / (1 - leverage) - 1)),
                     v * (E * (RE / (1 - leverage) - 1)))
  weights <- list(bT = T, bC = C, bE = E, eta = p * (1 - p),
                  gC = C * RC / (1 - leverage), gE = E * RE / (1 - leverage))
  for (name in names(basis)) {
    j <- index[[name]]
    jacobian[j, j] <- -crossprod(basis[[name]], basis[[name]] * weights[[name]]) / N
  }
  jacobian[index$gC, index$bC] <- -2 * crossprod(v, z * (C * rC / ((1 - leverage) * vC))) / N
  jacobian[index$gE, index$bE] <- -2 * crossprod(v, z * (E * rE / ((1 - leverage) * vE))) / N

  # Differentiate the AIPW-U numerator with respect to each nuisance block.
  L <- fit$lambda
  H <- L * (1 - L)
  D <- means$bC - means$bE
  B <- -R + C / a * (RC - 1) + E * w * (2 - RE)
  dL <- -R * D - C / a * rC + E * w * rE
  gradient <- list(
    bT = R - T / e,
    bC = L * (-R + C / a) + H * B - 2 * D * H * C / a * rC / vC,
    bE = (1 - L) * (-R + E * w) - H * B + 2 * D * H * E * w * rE / vE,
    eta = H * dL - E * (1 - L) * w * rE + D * H * ((1 - 2 * L) * B + E * w * (2 - RE)),
    gC = -H * dL + D * H * (-(1 - 2 * L) * B - C / a * RC),
    gE = H * dL + D * H * ((1 - 2 * L) * B + E * w * RE)
  )
  derivative <- unlist(Map(function(X, d) colMeans(X * d), basis, gradient), use.names = FALSE)
  adjustment <- solve(t(jacobian), derivative)
  influence <- fit$influence - drop(equations %*% adjustment) / q
  stopifnot(max(abs(colMeans(equations))) < 1e-7, all(is.finite(influence)))
  list(estimate = fit$estimate, se = fixed_se(influence, group))
}
