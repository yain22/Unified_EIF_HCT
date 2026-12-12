# Two treated trial participants and two external controls. X is X1.
ect_example <- function(external_shift = 0) {
  dat <- data.frame(
    id = c("P01", "P02", "P05", "P06"),
    R = c(1, 1, 0, 0),
    X = c(0.20, 0.70, 0.25, 0.65),
    Y = c(8.4, 10.1, 6.9, 8.0)
  )
  dat$Y <- dat$Y + (1 - dat$R) * external_shift
  # p and e describe the original HCT. In the ECT, A = R.
  e <- 0.5
  p <- 0.55 + 0.15 * dat$X
  # This ECT retains the treated trial participants and the external controls.
  # Of the hybrid source probabilities, ep and 1-p remain.
  dat$p_E <- e * p / (e * p + 1 - p)
  q_E <- dat$p_E / (1 - dat$p_E)
  dat$m0_E <- 6.5 + 1.5 * dat$X
  residual <- dat$Y - dat$m0_E
  dat$contribution <- dat$R * residual - (1 - dat$R) * q_E * residual
  n_1 <- sum(dat$R)
  standardization <- sum(dat$R * residual) / n_1
  correction <- -sum((1 - dat$R) * q_E * residual) / n_1
  estimates <- c(standardization = standardization, correction = correction,
                 AIPW = standardization + correction)
  list(records = dat, estimates = estimates)
}

if (sys.nframe() == 0L) {
  print(ect_example())
  cat("\nIncreasing both external outcomes by one unit\n")
  print(ect_example(external_shift = 1)$estimates)
}
