library(UnifiedEIFHCT)
data("hybrid_trial")

# Reproduce the paired result with the exported fits, including the
# sign, participant covariance, and nondefault confidence level.
d <- hybrid_trial
r <- aipw_hct(d, W = "x", fold = "fold", e = 0.5, control_mean = "restricted")
u <- aipw_hct(d, W = "x", fold = "fold", e = 0.5, control_mean = "unrestricted")
diff_ur <- u$estimate - r$estimate
paired_se <- sd(u$influence - r$influence) / sqrt(nrow(d))
z <- diff_ur / paired_se
half <- qnorm(0.95) * paired_se
expected <- c(difference = diff_ur, se = paired_se, lower = diff_ur - half,
              upper = diff_ur + half, z = z, p.value = 2 * pnorm(-abs(z)))
observed <- UR_test(d, W = "x", fold = "fold", e = 0.5, conf.level = 0.90)
stopifnot(isTRUE(all.equal(observed[names(expected)], expected, tolerance = 1e-12)))

# Automatic fold construction must also align both fits.
d$fold <- NULL
auto <- UR_test(d, W = "x", e = 0.5)
r <- aipw_hct(d, W = "x", e = 0.5, control_mean = "restricted")
u <- aipw_hct(d, W = "x", e = 0.5, control_mean = "unrestricted")
stopifnot(isTRUE(all.equal(auto[["difference"]], u$estimate - r$estimate)),
          isTRUE(all.equal(auto[["se"]], sd(u$influence - r$influence) / sqrt(nrow(d)))))

# Supplied predictions include both branches and a row outside trial support.
records <- data.frame(R = c(1, 1, 1, 1, 0, 0, 0), A = c(1, 1, 0, 0, 0, 0, 0),
                      Y = c(3, 5, 2, 4, 1, 3, 2))
eta <- data.frame(p = c(rep(2/3, 6), 0), e = .5, m1 = 4, mP = 2.5, r_R = 1,
                  m10 = 3, m0 = 2, v10 = 1, v0 = 4)
eta[7, names(eta) != "p"] <- NA_real_
r <- aipw_hct(records, eta, control_mean = "restricted")
u <- aipw_hct(records, eta, control_mean = "unrestricted")
result <- UR_test(records, nuisance = eta)
stopifnot(isTRUE(all.equal(result[["difference"]], u$estimate - r$estimate)),
          isTRUE(all.equal(result[["se"]], sd(u$influence - r$influence) / sqrt(nrow(records)))))

check_unavailable <- function(data, predictions) {
  warned <- FALSE
  result <- withCallingHandlers(UR_test(data, nuisance = predictions),
    warning = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    })
  stopifnot(warned, all(is.finite(result[c("difference", "se")])),
            all(is.na(result[c("lower", "upper", "z", "p.value")])))
}
# Equal fitted shares despite different fitted means.
check_unavailable(records, transform(eta, v0 = v10))
# Different shares, but all outcome residuals and the contrast vanish.
check_unavailable(transform(records, Y = 3), transform(eta, m1 = 3, m10 = 3, m0 = 3, mP = 3))
