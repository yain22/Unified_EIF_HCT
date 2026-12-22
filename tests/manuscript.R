library(UnifiedEIFHCT)
data("hybrid_trial", package = "UnifiedEIFHCT")
data("hybrid_trial_gap", package = "UnifiedEIFHCT")

trial <- subset(hybrid_trial, R == 1)
ect <- subset(hybrid_trial, A == R)
keys <- c("x", "R", "A", "fold")
stopifnot(nrow(hybrid_trial) == 4000L, nrow(trial) == 2075L, nrow(ect) == 3005L,
          sum(trial$A == 1) == 1080L, sum(trial$A == 0) == 995L, sum(ect$R == 0) == 1925L,
          identical(hybrid_trial[keys], hybrid_trial_gap[keys]))

# Both hybrid fits and the paired test use the supplied evaluation folds.
paired <- function(d) {
  fit <- function(model) aipw_hct(d, W = d["x"], e = 0.5, fold = "fold",
                                 os = "GLM", ps = "GLM", control_mean = model)
  r <- fit("restricted")
  u <- fit("unrestricted")
  test <- UR_test(d, W = d["x"], e = 0.5, fold = "fold", os = "GLM", ps = "GLM")
  list(r = r, u = u, row = c(R = r$estimate, U = u$estimate,
                              test[c("difference", "se", "z", "p.value")]))
}
common <- paired(hybrid_trial)
different <- paired(hybrid_trial_gap)
results <- rbind("(a), (c)" = common$row, "(b), (d)" = different$row)

# Check the two displayed rows and close only the test's own graphics device.
local({
  path <- tempfile(fileext = ".pdf")
  on.exit(unlink(path))
  grDevices::pdf(path, width = 7.3, height = 4.95)
  device <- grDevices::dev.cur()
  labels <- tryCatch(plot_ur(results), finally = grDevices::dev.off(device))
  expected <- rbind(
    c("0.9609", "0.9561", "-0.0048", "0.00409", "-1.17", "0.243"),
    c("0.9720", "1.0377", "0.0657", "0.01513", "4.34", "1.42e-05"))
  stopifnot(file.size(path) > 0, identical(rownames(labels), rownames(results)),
            identical(colnames(labels), c("AIPW-R", "AIPW-U", "difference", "SE", "Z", "p.value")),
            identical(unname(as.matrix(labels)), expected))
})

# The common-mean example supplies all four estimates, SEs and 95% limits.
rct_fit <- aipw_rct(trial, W = trial["x"], e = 0.5, os = "GLM")
ect_fit <- aipw_ect(ect, W = ect["x"], os = "GLM", ps = "GLM")
estimates <- rbind(rct_fit$summary, ect_fit$summary, common$r$summary, common$u$summary)
expected <- rbind(c(0.935, 0.044, 0.850, 1.021),
                  c(0.980, 0.043, 0.896, 1.065),
                  c(0.961, 0.038, 0.886, 1.036),
                  c(0.956, 0.038, 0.881, 1.031))
stopifnot(all(round(estimates, 3) == expected),
          round(cor(common$r$influence, common$u$influence), 3) == 0.994)
