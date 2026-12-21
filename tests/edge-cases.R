library(UnifiedEIFHCT)
data("hybrid_trial")
trial <- hybrid_trial

# The automatic iid split is independent of the observed groups.
split_id <- getFromNamespace("evaluation_folds", "UnifiedEIFHCT")
indices <- split_id(trial, NULL, "HCT-U")
reordered <- trial[rev(seq_len(nrow(trial))), ]
stopifnot(identical(indices, split_id(reordered, NULL, "HCT-U")),
          diff(range(table(indices))) <= 1L)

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
d <- expand.grid(x = 0:1, g = 1:3, fold = 1:2, k = 1:3)
d <- transform(d, A = as.numeric(g == 1), R = as.numeric(g != 3),
               Y = ifelse(g == 2, 1 + x, 1 + x + k))
fails <- function(z, text) tryCatch({force(z); FALSE},
  error = function(e) grepl(text, conditionMessage(e), fixed = TRUE))
stopifnot(fails(UR_test(d, W = "x", e = .5, os = "GLM", ps = "GLM"),
                "positive finite training variance"))

# Only one of the two training profiles contains both sources.
d <- expand.grid(k = 1:5, fold = 1:2, id = 1:3)
d <- transform(d, R = as.numeric(id != 3), A = as.numeric(id != 3),
               x = as.numeric(id != 1), Y = k + id)
stopifnot(fails(aipw_ect(d, W = "x", os = ~1, ps = "GLM"), "Separation"))

# An empirical boundary in a training fold does not establish structural support.
d$A <- as.numeric(d$id == 1L)
for (id in c(1L, 3L)) {
  d$x <- as.numeric(d$id == id)
  for (model in c("restricted", "unrestricted"))
    stopifnot(fails(aipw_hct(d, W = "x", e = .5, os = ~1, ps = "empirical",
                             control_mean = model),
                    "Participation predictions must be strictly between zero and one"))
}

# Finite positive mean squares can give a zero or infinite working ratio.
for (scale in c(1e100, 1e-100)) {
  extreme <- data.frame(x = 0, fold = rep(1:2, each = 6),
                        R = c(1, 1, 1, 1, 0, 0), A = c(1, 1, 0, 0, 0, 0),
                        Y = c(-1, 1, -scale, scale, -1/scale, 1/scale))
  stopifnot(fails(aipw_hct(extreme, W = "x", e = .5, control_mean = "restricted"),
                  "The fitted working ratio must be finite and positive"))
}
