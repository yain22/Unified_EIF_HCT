library(UnifiedEIFHCT)

near <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-12))
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
d <- data.frame(R = c(1, 1, 1, 1, 0, 0), A = c(1, 1, 0, 0, 0, 0),
                Y = c(3, 5, 2, 4, 1, 3))
fits <- data.frame(p = rep(2/3, 6), e = 0.5, m1 = 4, m10 = 3, m0 = 2,
                   v10 = 1, v0 = 1)
rct <- aipw_rct(d[1:4, ], fits[1:4, ])
ect <- aipw_ect(d[c(1, 2, 5, 6), ], data.frame(p = rep(0.5, 4), m0 = 2))
hct <- aipw_hct(d, fits, control_mean = "unrestricted")
stopifnot(near(rct$estimate, 1), near(ect$estimate, 2), near(hct$estimate, 1.5),
          near(hct$lambda, rep(0.5, 6)))
for (result in list(rct, ect, hct)) {
  phi <- result$influence
  stopifnot(abs(mean(phi)) < 1e-14, near(phi, rowSums(result$components)),
            near(result$se, sd(phi) / sqrt(length(phi))))
}

# The trial-only HCT fit equals the RCT for every influence value.
eta <- fits[1:4, ]
eta$p <- 1
eta$m0 <- eta$v0 <- eta$v10 <- NA_real_
only_trial <- aipw_hct(d[1:4, ], eta, control_mean = "unrestricted")
stopifnot(near(only_trial$estimate, rct$estimate),
          near(only_trial$influence, rct$influence), all(only_trial$lambda == 1))

# Out-of-target external records need no outcome-model prediction.
outside <- data.frame(R = 0, A = 0, Y = 4)
new_row <- fits[1, ]
new_row[,] <- NA_real_
new_row$p <- 0
hct_plus <- aipw_hct(rbind(d, outside), rbind(fits, new_row), control_mean = "unrestricted")
ect_plus <- aipw_ect(rbind(d[c(1, 2, 5, 6), ], outside),
                     data.frame(p = c(rep(0.5, 4), 0), m0 = c(rep(2, 4), NA)))
stopifnot(near(hct$estimate, hct_plus$estimate), hct_plus$influence[7] == 0,
          is.na(hct_plus$lambda[7]), near(ect$estimate, ect_plus$estimate),
          ect_plus$influence[5] == 0)
# Equality of the two means eliminates all three weight corrections.
equal <- fits
equal$m0 <- equal$m10
stopifnot(all(aipw_hct(d, equal, control_mean = "unrestricted")$components[, 5:7] == 0))
stopifnot(fails(aipw_rct(d, fits)), fails(aipw_ect(d, fits)),
          fails(aipw_ect(d[c(1, 2, 5, 6), ], data.frame(p = c(1, 0.5, 0.5, 0.5), m0 = 2))),
          fails(aipw_hct(d, transform(fits, p = 1), control_mean = "unrestricted")),
          fails(aipw_hct(d, transform(fits, v10 = 0), control_mean = "unrestricted")),
          fails(aipw_hct(d, transform(fits, e = 1), control_mean = "unrestricted")),
          fails(precision_share(c(0.2, 0.5, 0.8), c(0.25, 0.5), 1, 1)))
stopifnot(near(precision_share(0.5, 0.5, 1, 2), 0.5),
          near(precision_share(0.5, 0.5, 1e300, 1e-300), 0),
          near(precision_share(0.5, 0.5, 1e-300, 1e300), 1))

# HCT-R equals the restricted estimating equation for any positive ratio.
common <- data.frame(p = fits$p, e = fits$e, m1 = fits$m1, mP = 2.5, rho = 2)
restricted <- aipw_hct(d, common, control_mean = "restricted")
denominator <- common$p * (1 - common$e) + (1 - common$p) * common$rho
numerator <- d$R * (common$m1 - common$mP) +
  d$R*d$A * (d$Y - common$m1) / common$e -
  common$p * (d$R*(1-d$A) + (1-d$R)*common$rho) / denominator * (d$Y-common$mP)
stopifnot(near(restricted$estimate, sum(numerator)/sum(d$R)),
          ncol(restricted$components) == 4L)
equal <- transform(fits, m10 = 2.5, m0 = 2.5, v10 = 2, v0 = 1)
equal_fit <- aipw_hct(d, equal, control_mean = "unrestricted")
stopifnot(near(restricted$estimate, equal_fit$estimate),
          near(restricted$se, equal_fit$se),
          near(restricted$influence, equal_fit$influence),
          near(restricted$lambda, equal_fit$lambda))
trial_common <- transform(common[1:4, ], p = 1, rho = NA_real_)
trial_eta <- transform(fits[1:4, ], m10 = 2.5)
stopifnot(near(aipw_hct(d[1:4, ], trial_common, control_mean = "restricted")$influence,
               aipw_rct(d[1:4, ], trial_eta)$influence))
outside_common <- data.frame(p = 0, e = NA_real_, m1 = NA_real_, mP = NA_real_, rho = NA_real_)
extended <- aipw_hct(rbind(d, outside), rbind(common, outside_common), control_mean = "restricted")
stopifnot(near(extended$estimate, restricted$estimate), extended$influence[7] == 0,
          fails(aipw_hct(d, transform(common, rho = 0), control_mean = "restricted")),
          fails(aipw_hct(d, transform(common, rho = -1), control_mean = "restricted")),
          fails(aipw_hct(d, transform(common, mP = NA_real_), control_mean = "restricted")),
          fails(aipw_hct(d, common[-1, ], control_mean = "restricted")))
# With equal variances the control residual uses the pooled-control coefficient.
one <- transform(common, rho = 1)
pooled <- aipw_hct(d, one, control_mean = "restricted")
expected <- d$R * (one$m1-one$mP) + d$R*d$A*(d$Y-one$m1)/one$e -
  (1-d$A)*one$p/(1-one$p*one$e)*(d$Y-one$mP)
stopifnot(near(pooled$estimate, sum(expected)/sum(d$R)))


# Tiny positive working ratios must not trigger unused squared-residual terms.
tiny <- aipw_hct(d, transform(common, rho = 1e-310), control_mean = "restricted")
stopifnot(is.finite(tiny$estimate), is.finite(tiny$se),
          all(is.finite(tiny$influence)), all(is.finite(tiny$lambda)))

stopifnot(identical(aipw_r(d, common), restricted),
          identical(aipw_u(d, fits), hct),
          identical(aipw_hct(d, fits), hct),
          fails(aipw_hct(d, common, control_mean = "invalid")))
