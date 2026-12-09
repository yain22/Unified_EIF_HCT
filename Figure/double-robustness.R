# Run Rscript Figure/double-robustness.R after the double-robustness simulation.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
fig_dir <- dirname(normalizePath(script))
input <- file.path("replication", "four-settings", "double-robustness-replicates.csv.gz")
root <- dirname(fig_dir)
input <- if (file.exists(file.path(root, input))) file.path(root, input) else
  file.path(root, "software", input)
draws <- read.csv(input)
draws <- subset(draws, n_trial == 500 & n_external == 1000 & estimator == "AIPW")

designs <- c("ECT", "HCT-R")
settings <- data.frame(
  outcome = c("Correct", "Misspecified", "Correct", "Misspecified"),
  participation = c("Correct", "Correct", "Misspecified", "Misspecified"),
  title = c("(a) Both models correct", "(b) Only the participation model is correct",
            "(c) Only the control regression is correct", "(d) Both models misspecified")
)
outline <- c("ECT" = "#9A4E27", "HCT-R" = "#006A73")[designs]
fill <- c("ECT" = "#F1D6C6", "HCT-R" = "#B5DDDB")[designs]
truth <- 1
ticks <- pretty(range(c(draws$estimate, truth)), n = 5)

grDevices::cairo_pdf(file.path(fig_dir, "double-robustness.pdf"),
                     width = 7.35, height = 4.70, pointsize = 10,
                     family = "Times New Roman")
par(mfrow = c(2, 2), cex = 1, oma = c(0.08, 0.17, 0.35, 0.12),
    mar = c(1.65, 2.95, 1.36, 0.55), las = 1, mgp = c(1.9, 0.40, 0),
    tcl = -0.23, xaxs = "i", yaxs = "i")
for (i in seq_len(nrow(settings))) {
  panel <- subset(draws, outcome_model == settings$outcome[i] &
                         odds_model == settings$participation[i])
  estimates <- split(panel$estimate, factor(panel$design, levels = designs))
  stopifnot(all(lengths(estimates) > 0))
  plot.new()
  plot.window(xlim = c(0.5, 2.5), ylim = range(ticks))
  abline(h = truth, lty = 2, col = "#454545", lwd = 1)
  boxplot(estimates, add = TRUE, axes = FALSE, names = FALSE,
          boxwex = 0.33, col = fill, border = outline, medcol = outline,
          medlwd = 1.5, whisklty = 1, staplelty = 1,
          outpch = 16, outcex = 0.28, outcol = outline)
  axis(1, at = seq_along(designs), labels = designs, tick = FALSE, cex.axis = 1.06)
  axis(2, at = ticks, cex.axis = 0.9)
  box(lwd = 0.65)
  mtext(settings$title[i], side = 3, adj = 0, line = 0.38, font = 2, cex = 0.94)
  if (i %% 2 == 1) mtext("Estimated mean difference", side = 2, line = 2.03,
                         las = 0, cex = 0.92)
}
invisible(dev.off())
