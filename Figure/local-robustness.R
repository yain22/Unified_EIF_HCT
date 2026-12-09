# Plot the AIPW-U simulation and the bias obtained from the population score.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
fig_dir <- dirname(normalizePath(script))
root <- dirname(fig_dir)
input <- file.path("replication", "four-settings", "local-robustness-results.csv")
data_file <- if (file.exists(file.path(root, input))) file.path(root, input) else
  file.path(root, "software", input)
results <- read.csv(data_file)

population_bias <- function(t, joint) {
  s <- exp(t)
  if (!joint) return(-0.15 * ((s - 1) / (s + 3))^2)
  m0 <- t / 4
  share <- s^2 / (s^2 + 3)
  -0.2 * (share - 0.25) + (1 - share) * (s - 1) * m0 +
    (0.2 - m0) * share * (1 - share) * (2 * (s - 1) - m0^2)
}

paths <- c("External variance", "Joint perturbation")
titles <- c("(a) External control variance only", "(b) Joint nuisance perturbation")
grDevices::cairo_pdf(file.path(fig_dir, "local-robustness.pdf"),
                     width = 7.35, height = 2.82, pointsize = 10,
                     family = "Times New Roman")
par(mfrow = c(1, 2), mar = c(3.25, 3.95, 1.9, 0.50),
    mgp = c(2.05, 0.55, 0), tcl = -0.25, las = 1)
for (i in seq_along(paths)) {
  panel <- results[results$path == paths[i], ]
  grid <- seq(min(panel$t), max(panel$t), length.out = 401)
  expected <- population_bias(grid, joint = i == 2)
  stopifnot(isTRUE(all.equal(population_bias(panel$t, i == 2),
                             panel$aipw_population_bias)))
  y_ticks <- pretty(range(expected, panel$aipw_paired_bias), n = 4)
  plot(grid, expected, type = "n", axes = FALSE, xlab = "", ylab = "",
       ylim = range(y_ticks))
  abline(h = 0, col = "gray60", lty = 2)
  axis(1, at = seq(-0.5, 0.5, by = 0.25))
  axis(2, at = y_ticks, labels = format(y_ticks, trim = TRUE, scientific = FALSE))
  box(lwd = 0.65)
  lines(grid, expected, lwd = 1.55, col = "#006A73")
  points(panel$t, panel$aipw_paired_bias, pch = 21, cex = 0.92,
         col = "#004850", bg = "white", lwd = 1.1)
  title(titles[i], adj = 0, line = 0.42, cex.main = 0.98)
  mtext(expression("Perturbation " * t), side = 1, line = 1.97)
  if (i == 1) mtext("Bias of AIPW-U", side = 2, line = 3.02, las = 0)
}
invisible(dev.off())
