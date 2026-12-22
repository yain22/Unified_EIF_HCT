# Log-link quasi-Gamma fit to squared residuals.
fit_logvariance <- function(v, response) {
  center <- c(0, colMeans(v[, -1, drop = FALSE]))
  scale <- c(1, apply(v[, -1, drop = FALSE], 2, sd))
  design <- sweep(sweep(v, 2, center, "-"), 2, scale, "/")
  beta <- c(log(mean(response)), rep(0, ncol(v) - 1L))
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
  beta[1] <- beta[1] - sum(center[-1] * beta[-1])
  beta
}

fit_aipw_u <- function(data) {
  x <- as.matrix(data[paste0("X", 1:10)])
  g <- cbind(1, x)
  z <- cbind(g, x^2)
  y <- data$Y
  R <- data$R
  T <- data$R * data$A
  C <- R - T
  E <- 1 - R
  e <- sum(T) / sum(R)

  # The data are sorted by group. Cycling fold labels balances each group
  # to within one participant and uses no additional random draws.
  fold <- rep(1:5, length.out = nrow(data))
  nuisance <- data.frame(p = NA_real_, e = rep(e, nrow(data)), m1 = NA_real_,
                         m10 = NA_real_, m0 = NA_real_, v10 = NA_real_, v0 = NA_real_)
  for (k in 1:5) {
    test <- fold == k
    train <- !test
    # Regressions and squared residuals use only the four training folds.
    fit_group <- function(group, variance = FALSE) {
      rows <- train & group == 1L
      fit <- lm.fit(z[rows, , drop = FALSE], y[rows])
      stopifnot(fit$rank == ncol(z))
      result <- list(mean = drop(z[test, , drop = FALSE] %*% fit$coefficients))
      if (variance) {
        beta <- fit_logvariance(g[rows, , drop = FALSE], fit$residuals^2)
        result$variance <- exp(drop(g[test, , drop = FALSE] %*% beta))
      }
      result
    }
    internal <- fit_group(C, TRUE)
    external <- fit_group(E, TRUE)
    source <- glm.fit(g[train, , drop = FALSE], R[train], family = binomial(),
                      control = glm.control(epsilon = 1e-10, maxit = 100))
    stopifnot(source$converged, !source$boundary, source$rank == ncol(g))
    nuisance$p[test] <- plogis(drop(g[test, , drop = FALSE] %*% source$coefficients))
    nuisance$m1[test] <- fit_group(T)$mean
    nuisance$m10[test] <- internal$mean
    nuisance$m0[test] <- external$mean
    nuisance$v10[test] <- internal$variance
    nuisance$v0[test] <- external$variance
  }

  # Each participant contributes once to the pooled estimate and SE.
  aipw_hct(data, nuisance, control_mean = "unrestricted")
}
