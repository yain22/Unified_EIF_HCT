library(UnifiedEIFHCT)
data("hybrid_trial")
trial <- hybrid_trial

# The automatic iid split is independent of the observed groups.
split_id <- getFromNamespace("evaluation_folds", "UnifiedEIFHCT")
indices <- split_id(trial, NULL, "HCT-U")
reordered <- trial[rev(seq_len(nrow(trial))), ]
stopifnot(identical(indices, split_id(reordered, NULL, "HCT-U")),
          identical(indices, hybrid_trial$fold), all(table(indices) == 800L))

# With one profile, sample noise does not justify a first-order test.
trial$x <- 0
single <- suppressWarnings(UR_test(trial, W = "x", e = .5))
stopifnot(is.finite(single["difference"]), is.na(single["p.value"]))

# An equal variance ratio gives equal shares even in very small outcome units.
g <- rep(1:3, 12)
d <- data.frame(A = as.numeric(g == 1), R = as.numeric(g != 3), Y = 1e-40 * c(0, 1, -1)[g])
eta <- data.frame(m0 = rep(0, length(g)), m10 = 0, mP = 0, m1 = 0,
                  v0 = 1e-80, v10 = 1e-80, r_R = 1, e = .5, p = .69)
same <- suppressWarnings(UR_test(d, nuisance = eta))
stopifnot(is.na(same["p.value"]), identical(precision_share(.69, .5, 1, 1),
                                           precision_share(.69, .5, 1e-80, 1e-80)))
flat <- aipw_u(transform(d, Y = Y * 1e40), transform(eta, v0 = 1e-310, v10 = 1e-310))
stopifnot(all(is.finite(flat$influence)))
large <- data.frame(A = c(1, 0, 0), R = c(1, 1, 0), Y = c(100, 1e18, 0))
nu <- data.frame(m0 = rep(0, 3), m10 = 1e18, m1 = 100, v0 = 1, v10 = 1e18, e = .5, p = 2/3)
stopifnot(abs(aipw_u(large, nu)$estimate - 99) < 1e-10)

# Regression roundoff cannot supply a positive control variance.
d <- expand.grid(x = 0:1, g = 1:3, fold = 1:5, k = 1:3)
d <- transform(d, A = as.numeric(g == 1), R = as.numeric(g != 3),
               Y = ifelse(g == 2, 1 + x, 1 + x + k))
fails <- function(z, text) tryCatch({force(z); FALSE},
  error = function(e) grepl(text, conditionMessage(e), fixed = TRUE))
stopifnot(fails(UR_test(d, W = "x", e = .5, os = "GLM", ps = "GLM"),
                "positive finite training variance"))

# Only one of the two training profiles contains both sources.
d <- expand.grid(k = 1:5, fold = 1:5, id = 1:3)
d <- transform(d, R = as.numeric(id != 3), A = as.numeric(id != 3),
               x = as.numeric(id != 1), Y = k + id)
stopifnot(fails(aipw_ect(d, W = "x", os = ~1, ps = "GLM"), "Separation"))

# One training fold has quasi-separation without a saturated design.
d <- expand.grid(g = 0:1, i = 0:2, fold = 1:5, k = 1:4)
d$R <- d$A <- d$g
d$x <- with(d, ifelse(fold == 1, i - 1, ifelse(i == 0, 0, 2*g - 1)))
d$Y <- 1 + d$A + d$x
stopifnot(fails(aipw_ect(d, W = "x", os = ~1, ps = "GLM"), "separation"))

# Names on the learner specification must not bypass the profile check.
e <- rep_len(c(.3, .6), nrow(hybrid_trial))
stopifnot(fails(aipw_hct(hybrid_trial, W = "x", e = e, os = c(a = "empirical")),
                "constant within each covariate profile"))
bad <- hybrid_trial
names(bad)[1] <- "Y"
stopifnot(fails(aipw_hct(bad, W = "x", e = .5), "must be unique"))
bad <- cbind(eta, eta["m1"])
names(bad)[ncol(bad)] <- "m1"
stopifnot(fails(aipw_u(data.frame(Y = 1:nrow(bad), R = 1, A = 1), bad), "must be unique"))

# Reproducible folds leave the caller on the same random stream.
withr::with_seed(17, {
  before <- .Random.seed
  stopifnot(identical(indices, split_id(trial, NULL, "HCT-U")),
            identical(before, .Random.seed))
}, .rng_kind = "L'Ecuyer-CMRG")
