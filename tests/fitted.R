library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")
d <- hybrid_trial
randomized <- subset(d, R == 1)
external_comparison <- subset(d, A == 1 | R == 0)
fits <- list(RCT = aipw_rct(randomized, strata = "x", fold = "fold", e = .5),
             ECT = aipw_ect(external_comparison, strata = "x", fold = "fold"),
             "HCT-R" = aipw_r(d, strata = "x", fold = "fold", e = .5),
             "HCT-U" = aipw_u(d, strata = "x", fold = "fold", e = .5))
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
stopifnot(fails(aipw_rct(d, strata = "x", fold = "fold", e = .5), "only randomized"),
          fails(aipw_ect(d, strata = "x", fold = "fold"), "treated trial records"),
          fails(aipw_u(d, strata = c("x", "fold"), fold = "fold", e = .5), "one baseline"),
          fails(aipw_r(d, strata = "Y", fold = "fold", e = .5), "one baseline"),
          fails(aipw_r(d, strata = "x", fold = "fold"), "known randomization"),
          fails(aipw_rct(randomized, strata = "x", fold = "fold", e = 0), "known randomization"),
          fails(aipw_u(transform(d, fold = 1), strata = "x", fold = "fold", e = .5), "two folds"),
          fails(aipw_u(transform(d, x = NA), strata = "x", fold = "fold", e = .5), "complete finite"))
functions <- list(RCT = aipw_rct, ECT = aipw_ect, "HCT-R" = aipw_r, "HCT-U" = aipw_u)
for (design in names(samples)) {
  z <- samples[[design]]
  z$x <- seq_len(nrow(z))
  args <- list(data = z, strata = "x", fold = "fold")
  if (design != "ECT") args$e <- .5
  stopifnot(fails(do.call(functions[[design]], args), "other-fold training sample"))
}
constant_control <- d
constant_control$Y[d$R == 1 & d$A == 0] <- 1
stopifnot(fails(aipw_u(constant_control, strata = "x", fold = "fold", e = .5),
                "positive finite control variances"))
varying_e <- rep(.5, nrow(d))
varying_e[1] <- .4
stopifnot(fails(aipw_u(d, strata = "x", fold = "fold", e = varying_e), "constant within"),
          fails(aipw_r(d, strata = "x", fold = "fold", e = varying_e), "constant within"),
          all(is.finite(aipw_u(d, strata = "x", fold = "fold",
                               e = ifelse(d$x == 1, .4, .6))$summary)))
# Label spelling and an optional R column do not change the cell definitions.
labels <- transform(d, x = factor(ifelse(x == 1, "a.b", "a")), fold = factor(fold))
stopifnot(identical(aipw_u(labels, strata = "x", fold = "fold", e = .5)$summary,
                    fits[["HCT-U"]]$summary),
          identical(aipw_rct(randomized[c("A", "Y", "x", "fold")],
                              strata = "x", fold = "fold", e = rep(.5, nrow(randomized)))$summary,
                    fits$RCT$summary))
