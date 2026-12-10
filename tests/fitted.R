library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")
d <- hybrid_trial
randomized <- subset(d, R == 1)
external_comparison <- subset(d, A == 1 | R == 0)
fits <- list(RCT = aipw_rct(randomized, W = "x", fold = "fold", e = .5),
             ECT = aipw_ect(external_comparison, W = "x", fold = "fold"),
             "HCT-R" = aipw_hct(d, W = "x", fold = "fold", e = .5, control_mean = "restricted"),
             "HCT-U" = aipw_hct(d, W = "x", fold = "fold", e = .5, control_mean = "unrestricted"))
observed <- do.call(rbind, lapply(fits, function(fit) fit$summary))
# Frozen results from the original explicit-nuisance demonstration, version 0.2.0.
expected <- matrix(c(
  .935249509918513, .0435179679679042, .849955860021053, 1.02054315981597,
  .987477643912359, .0431634113294570, .902878912256735, 1.07207637556798,
  .958646390318000, .0381505018524391, .883872780695090, 1.03341999994091,
  .955962155939478, .0381961622093204, .881099053661561, 1.03082525821740),
  nrow = 4, byrow = TRUE, dimnames = dimnames(observed))
stopifnot(identical(rownames(observed), c("RCT", "ECT", "HCT-R", "HCT-U")),
          max(abs(observed - expected)) < 1e-12)
for (fit in fits) {
  stopifnot(identical(names(fit$summary), c("estimate", "se", "lower", "upper")),
            fit$summary[["estimate"]] == fit$estimate, fit$summary[["se"]] == fit$se)
}

# Changing held-out outcomes must not change that fold's nuisance predictions.
fit_cells <- getFromNamespace("fit_strata", "UnifiedEIFHCT")
samples <- list(RCT = randomized, ECT = external_comparison, "HCT-R" = d, "HCT-U" = d)
for (design in names(samples)) {
  z <- samples[[design]]
  probability <- if (design == "ECT") NULL else .5
  before <- fit_cells(z, "x", "fold", probability, design)
  held_out <- z$fold == z$fold[1]
  z$Y[held_out] <- z$Y[held_out] + 1000 * seq_len(sum(held_out))
  after <- fit_cells(z, "x", "fold", probability, design)
  stopifnot(identical(before[held_out, ], after[held_out, ]))
}

fails <- function(expr, text) {
  error <- tryCatch({force(expr); NULL}, error = identity)
  inherits(error, "error") && grepl(text, conditionMessage(error), fixed = TRUE)
}
stopifnot(fails(aipw_rct(d, W = "x", fold = "fold", e = .5), "only randomized"),
          fails(aipw_ect(d, W = "x", fold = "fold"), "treated trial records"),
          fails(aipw_hct(d, W = c("x", "fold"), fold = "fold", e = .5, control_mean = "unrestricted"), "baseline covariate"),
          fails(aipw_hct(d, W = "Y", fold = "fold", e = .5, control_mean = "restricted"), "baseline covariate"),
          fails(aipw_hct(d, W = "x", fold = "fold", control_mean = "restricted"), "known randomization"),
          fails(aipw_rct(randomized, W = "x", fold = "fold", e = 0), "known randomization"),
          fails(aipw_hct(transform(d, fold = 1), W = "x", fold = "fold", e = .5, control_mean = "unrestricted"), "two folds"),
          fails(aipw_hct(transform(d, x = NA), W = "x", fold = "fold", e = .5, control_mean = "unrestricted"), "complete finite"))
functions <- list(RCT = aipw_rct, ECT = aipw_ect,
                  "HCT-R" = function(...) aipw_hct(..., control_mean = "restricted"),
                  "HCT-U" = function(...) aipw_hct(..., control_mean = "unrestricted"))
for (design in names(samples)) {
  z <- samples[[design]]
  z$x <- seq_len(nrow(z))
  args <- list(data = z, W = "x", fold = "fold")
  if (design != "ECT") args$e <- .5
  stopifnot(fails(do.call(functions[[design]], args), "training covariate profile"))
}
constant_control <- d
constant_control$Y[d$R == 1 & d$A == 0] <- 1
stopifnot(fails(aipw_hct(constant_control, W = "x", fold = "fold", e = .5, control_mean = "unrestricted"),
                "positive finite training variance"))
varying_e <- rep(.5, nrow(d))
varying_e[1] <- .4
stopifnot(fails(aipw_hct(d, W = "x", fold = "fold", e = varying_e, control_mean = "unrestricted"), "constant within"),
          fails(aipw_hct(d, W = "x", fold = "fold", e = varying_e, control_mean = "restricted"), "constant within"),
          all(is.finite(aipw_hct(d, W = "x", fold = "fold",
                               e = ifelse(d$x == 1, .4, .6), control_mean = "unrestricted")$summary)))
# Label spelling and an optional R column do not change the cell definitions.
labels <- transform(d, x = factor(ifelse(x == 1, "a.b", "a")), fold = factor(fold))
stopifnot(identical(aipw_hct(labels, W = "x", fold = "fold", e = .5, control_mean = "unrestricted")$summary,
                    fits[["HCT-U"]]$summary),
          identical(aipw_rct(randomized[c("A", "Y", "x", "fold")],
                              W = "x", fold = "fold", e = rep(.5, nrow(randomized)))$summary,
                    fits$RCT$summary))

# The previous argument name and the original positional order still select the same fits.
stopifnot(identical(aipw_rct(randomized, strata = "x", fold = "fold", e = .5), fits$RCT),
          identical(aipw_ect(external_comparison, NULL, "x", "fold"), fits$ECT),
          identical(aipw_r(d, strata = "x", fold = "fold", e = .5), fits[["HCT-R"]]),
          identical(aipw_u(d, strata = "x", fold = "fold", e = .5), fits[["HCT-U"]]),
          fails(aipw_hct(d, W = "x", strata = "A", fold = "fold", e = .5), "single argument"))

joint <- data.frame(x = d$x, duplicate = factor(d$x))
stopifnot(identical(aipw_hct(d, W = joint, e = .5, cross_fitting = TRUE), fits[["HCT-U"]]),
          identical(aipw_hct(d, W = as.matrix(d["x"]), e = .5), fits[["HCT-U"]]),
          identical(aipw_hct(d, W = d$x, e = .5), fits[["HCT-U"]]))
full <- aipw_rct(randomized, W = randomized["x"], e = .5, cross_fitting = FALSE)
means <- tapply(randomized$Y, list(randomized$x, randomized$A), mean)
pooled_x <- match(randomized$x, rownames(means))
m1 <- means[pooled_x, "1"]; m10 <- means[pooled_x, "0"]
expected_full <- aipw_rct(randomized, data.frame(e = .5, m1 = m1, m10 = m10))
stopifnot(identical(full, expected_full),
          fails(aipw_rct(randomized, W = randomized$x, fold = "fold", e = .5,
                         cross_fitting = FALSE), "require cross_fitting"))
generated <- d[names(d) != "fold"]
set.seed(21)
rng_before <- .Random.seed
h <- aipw_hct(generated, W = generated["x"], e = .5, cross_fitting = TRUE)
stopifnot(identical(rng_before, .Random.seed),
          identical(h, aipw_hct(generated, W = generated$x, e = .5)))
