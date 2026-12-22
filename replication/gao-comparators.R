# Two hybrid comparisons for a continuous outcome and fixed 1:1 trial allocation.
# Either use these functions from UnifiedEIFHCT or source this file directly.
# The selective row follows the pre-matching Gaussian acw.lasso calculation
# in SelectiveIntegrative 0.5. The published method instead shrinks estimated
# conditional differences and adjusts weights for retention.
# Reference: Gao et al. (2025), doi:10.1093/biomet/asae069.
# Working intervals omit refitting and any uncertainty from selection.

gao_comparators <- function(d, covariates, shared = rep(TRUE, nrow(d))) {
  if (!requireNamespace("glmnet", quietly = TRUE) ||
      !requireNamespace("MASS", quietly = TRUE) ||
      !requireNamespace("nleqslv", quietly = TRUE))
    stop("Install glmnet, MASS and nleqslv for these comparisons.", call. = FALSE)
  if (!is.data.frame(d) || !nrow(d) || !is.character(covariates) ||
      !length(covariates) || anyNA(covariates) || any(!nzchar(covariates)) ||
      anyDuplicated(c("R", "A", "Y", covariates)))
    stop("Supply a data frame and distinct baseline covariate names.", call. = FALSE)
  fields <- c("R", "A", "Y", covariates)
  complete <- function(v) is.numeric(v) && is.null(dim(v)) && all(is.finite(v))
  if (!all(fields %in% names(d)) || any(fields %in% names(d)[duplicated(names(d))]) ||
      !all(vapply(d[fields], complete, logical(1))))
    stop("Each analysis field must be a unique, finite numeric column.", call. = FALSE)
  if (!is.logical(shared) || !is.null(dim(shared)) || length(shared) != nrow(d) ||
      anyNA(shared) || !all(shared[d$R == 0]))
    stop("Supply one logical shared indicator per row and include all external controls.",
         call. = FALSE)
  if (!all(d$A %in% 0:1 & d$R %in% 0:1 & d$A <= d$R))
    stop("R and A must be binary, with A = 0 outside the trial.", call. = FALSE)
  e <- 0.5
  X <- cbind(1, as.matrix(d[covariates]))
  tr <- d$R == 1 & shared
  ext <- d$R == 0
  kt <- sum(!shared)
  n <- sum(tr)
  m <- sum(ext)
  nr <- n + kt
  if (m < 2L || !any(tr & d$A == 0) || !any(tr & d$A == 1))
    stop("Shared support needs both trial arms and at least two external controls.",
         call. = FALSE)
  Tmat <- X[tr, , drop = FALSE]
  Emat <- X[ext, , drop = FALSE]
  y <- d$Y[tr]
  z <- d$Y[ext]
  a <- d$A[tr]

  # Only shared trial profiles enter the balancing equations and model fits.
  beta <- function(rows) {
    fit <- stats::lm.fit(X[rows, , drop = FALSE], d$Y[rows])
    if (fit$rank < ncol(X)) stop("A group regression is rank deficient.")
    fit$coefficients
  }
  b0 <- beta(tr & d$A == 0)
  b1 <- beta(tr & d$A == 1)
  m0 <- drop(Tmat %*% b0)
  m1 <- drop(Tmat %*% b1)
  me <- drop(Emat %*% beta(ext))
  m0e <- drop(Emat %*% b0)
  balance <- nleqslv::nleqslv(
    rep(0, ncol(X)),
    function(b) drop(crossprod(Emat, exp(Emat %*% b))) - colSums(Tmat),
    function(b) crossprod(Emat, Emat * exp(drop(Emat %*% b))),
    method = "Newton", control = list(maxit = 500L, ftol = 1e-10))
  qt <- exp(drop(Tmat %*% balance$x))
  qe <- exp(drop(Emat %*% balance$x))
  if (any(!is.finite(c(balance$fvec, qt, qe))) || min(qt, qe) <= 0 ||
      max(abs(balance$fvec)) > 1e-6 || max(qt, qe) >= 1e8)
    stop("The calibration checks failed for these data.")

  # Gao et al., equation (1) and Remark 1. Both residuals use the trial
  # control regression. The plug-in SE centers within each source.
  mu <- m1 - m0 + a * (y - m1) / e
  trial_res <- (1 - a) * (y - m0)
  ext_res <- z - m0e
  ratio <- mean(trial_res[a == 0]^2) / mean(ext_res^2)
  if (!is.finite(ratio) || ratio <= 0)
    stop("ACW requires a finite, positive residual variance ratio.", call. = FALSE)
  trial_part <- mu - qt * trial_res / (qt * (1 - e) + ratio)
  ext_part <- -qe * ratio * ext_res / (qe * (1 - e) + ratio)
  acw <- (sum(trial_part) + sum(ext_part)) / n
  ss <- function(v) sum((v - mean(v))^2)
  acw_se <- sqrt(ss(trial_part) + ss(ext_part)) / n

  # Adaptive penalties attach to external individuals. Select the retained
  # rows by the software's residual criterion over the two grids.
  b_hat <- me - m0e
  if (any(!is.finite(b_hat)) || any(b_hat == 0))
    stop("The normalized software penalties require finite, nonzero pilot differences.",
         call. = FALSE)
  if (max(ext_res) == min(ext_res))
    stop("The external residuals must vary for the Gaussian penalty fit.", call. = FALSE)
  select_rows <- function(nu) {
    penalty <- abs(b_hat)^(-nu)
    penalty <- m * penalty / sum(penalty)
    if (any(!is.finite(penalty)) || any(penalty <= 0))
      stop("Nonfinite or zero adaptive penalty weights.", call. = FALSE)
    grid <- seq(m^(-(1 + nu/5)) / 2, m^(-0.1), length.out = 100)
    fit <- glmnet::glmnet(diag(m), ext_res, family = "gaussian",
                          lambda = grid, alpha = 1, penalty.factor = penalty,
                          intercept = FALSE, standardize = FALSE,
                          standardize.response = FALSE)
    if (length(fit$lambda) != length(grid) || fit$jerr != 0)
      stop("The adaptive lasso grid did not converge.", call. = FALSE)
    keep <- abs(as.matrix(fit$beta)) < 1e-8
    criterion <- apply(keep, 2, function(k) {
      v <- ext_res * k
      (sum(v) / n)^2 + ss(c(numeric(n), v)) / n
    })
    j <- which.min(criterion)
    list(loss = criterion[j], keep = keep[, j])
  }
  candidates <- lapply(1:2, select_rows)
  best <- which.min(vapply(candidates, function(s) s$loss, numeric(1)))
  keep <- candidates[[best]]$keep
  if (!any(keep)) {
    # Use the trial AIPW fallback when the selected set is empty.
    score <- mu - trial_res / (1 - e)
    sel <- mean(score)
    sel_se <- sqrt(ss(score)) / n
  } else {
    # In version 0.5 the ratio uses fitted values around observed means.
    # The registry denominator uses the observed shared trial fraction.
    rho <- mean((m0[a == 0] - mean(y[a == 0]))^2) /
           mean((me[keep] - mean(z[keep]))^2)
    if (!is.finite(rho) || rho <= 0)
      stop("The selective fit requires a finite, positive fitted-value ratio.",
           call. = FALSE)
    den_t <- rho + qt * (1 - e)
    den_e <- rho * keep + qe * (1 - mean(a))
    ct <- qt * trial_res / den_t
    ce <- qe * rho * keep * ext_res / den_e
    tau <- c(mu - ct, -ce)
    sel <- sum(tau) / n
    # Reconstruct the calibration adjustment used for the acw.lasso SE.
    eq <- rbind(-Tmat, qe * Emat)
    slope <- crossprod(Emat, qe * Emat) / n
    delta <- (crossprod(Tmat, rho * ct / den_t) +
              crossprod(Emat, rho * ce / den_e)) / n
    score <- tau + drop(eq %*% t(MASS::ginv(slope)) %*% delta)
    center <- c(rep(sum(score) / n, n), numeric(m))
    sel_se <- sqrt(sum((score - center)^2)) / n
  }

  # Restore trial-only profiles with randomized-trial AIPW terms. These
  # regressions use both arms of the full trial, fitted separately by arm.
  internal <- numeric(0)
  if (kt > 0) {
    x <- X[!shared, , drop = FALSE]
    f0 <- drop(x %*% beta(d$R == 1 & d$A == 0))
    f1 <- drop(x %*% beta(d$R == 1 & d$A == 1))
    arm <- d$A[!shared]
    obs <- d$Y[!shared]
    internal <- f1 - f0 + arm * (obs - f1) / e - (1 - arm) * (obs - f0) / (1 - e)
  }
  theta_s <- c(acw, sel)
  se_s <- c(acw_se, sel_se)
  estimate <- (n * theta_s + sum(internal)) / nr
  # Approximate uncertainty combines the shared fit, variation in the
  # trial support mix and the trial-only terms. The selection rule is
  # treated as fitted. No refitting or matching uncertainty is added.
  extra <- vapply(estimate, function(b) sum((internal - b)^2), numeric(1))
  analytic_se <- sqrt((n * se_s)^2 + n * (theta_s - estimate)^2 + extra) / nr
  half <- stats::qnorm(.975) * analytic_se
  if (any(!is.finite(c(estimate, half))))
    stop("Nonfinite estimates or working interval widths.", call. = FALSE)
  data.frame(design = "HCT", estimator = c("ACW", "Adaptive lasso"),
             estimate, analytic_se, lower = estimate - half, upper = estimate + half,
             trial_n = nr, shared_trial_n = n, external_n = m, retained = c(m, sum(keep)))
}

gao_cgm <- function(cohort) {
  covariates <- c("hba1c0", "age", "duration", "male", "pump")
  if (!is.data.frame(cohort) || !all(covariates %in% names(cohort)) ||
      !all(cohort$male %in% 0:1) || !all(cohort$pump %in% 0:1))
    stop("Supply the prepared CGM covariates with binary male and pump.", call. = FALSE)
  shared <- cohort$age >= 8 & cohort$duration >= 1 & cohort$hba1c0 < 10
  gao_comparators(cohort, covariates, shared)
}
