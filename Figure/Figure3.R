# From the replication root, run Rscript Figure/Figure3.R.
library(grid)

fits <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
extra <- read.csv("replication/cgm-comparators.csv")
extra$design <- "HCT-R"
cols <- c("design", "estimator", "estimate", "analytic_se")
fits <- rbind(fits[cols], extra[cols])
trials <- read.csv("replication/clinical/cgm-independent-trials.csv")
half <- qnorm(0.975) * fits$analytic_se
estimate <- c(fits$estimate, trials$estimate)
lower <- c(fits$estimate - half, trials$lower)
upper <- c(fits$estimate + half, trials$upper)
digits <- c(rep(3, nrow(fits)), trials$digits)
row_label <- c(paste(fits$design, fits$estimator, sep = ", "),
               paste0(trials$trial, " (", trials$followup_weeks, " weeks)"))

cairo_pdf("Figure/Figure3.pdf", width = 6.85, height = 4.75, family = "Times New Roman")
grid.newpage()
pushViewport(viewport(width = .98, height = .97,
                      gp = gpar(fontfamily = "Times New Roman", fontsize = 10)))
label <- function(x, y, value, just = "left", face = "plain", size = 10) {
  grid.text(value, x, y, just = just, gp = gpar(fontface = face, fontsize = size))
}
line <- function(x1, y1, x2, y2, color = "#41494C", width = .8, type = 1) {
  grid.lines(c(x1, x2), c(y1, y2), gp = gpar(col = color, lwd = width, lty = type))
}

xlim <- c(-.85, .4)
x <- function(value) .285 + .435 * (value - xlim[1]) / diff(xlim)
rows <- c(.862, .786, .710, .634, .558, .482, .336, .268, .200)
color <- c(RCT = "#485665", HCT = "#006A73", ECT = "#9A4E27", Published = "#333333")
symbol <- c(RCT = 15, HCT = 18, ECT = 17, Published = 1)
groups <- c(sub("HCT-R", "HCT", fits$design), rep("Published", nrow(trials)))

label(.01, .944, "JDRF and registry analyses", face = "bold")
label(.75, .944, "Difference (95% CI)", face = "bold")
line(.01, .905, .99, .905, color = "#AAB2B5")
label(.01, .418, "Published randomized trials", face = "bold")
line(.01, .389, .99, .389, color = "#AAB2B5")
line(x(0), .451, x(0), .893, color = "#707A80", type = 2)
line(x(0), .153, x(0), .370, color = "#707A80", type = 2)

for (i in seq_along(rows)) {
  y <- rows[i]
  ink <- color[groups[i]]
  label(.025, y, row_label[i])
  line(x(lower[i]), y, x(upper[i]), y, color = ink, width = 1.5)
  for (limit in c(lower[i], upper[i])) {
    line(x(limit), y - .012, x(limit), y + .012, color = ink, width = 1.1)
  }
  grid.points(x(estimate[i]), y, pch = unname(symbol[groups[i]]),
              size = unit(.105, "in"), gp = gpar(col = ink, lwd = 1.3))
  values <- formatC(c(estimate[i], lower[i], upper[i]), digits = digits[i], format = "f")
  values <- sub("^-", "\u2212", values)
  label(.75, y, sprintf("%s (%s, %s)", values[1], values[2], values[3]))
}

line(x(xlim[1]), .153, x(xlim[2]), .153)
for (tick in seq(-.8, .4, by = .2)) {
  line(x(tick), .153, x(tick), .141)
  value <- if (abs(tick) < 1e-8) "0" else sub("^-", "\u2212", sprintf("%.1f", tick))
  label(x(tick), .113, value, just = "center", size = 9)
}
label(.49, .061, "CGM minus control (HbA1c percentage points)", just = "center", size = 9.5)
label(x(-.50), .012, "\u2190  Favors CGM", just = "center", size = 9)
label(x(.19), .012, "Favors standard monitoring  \u2192", just = "center", size = 9)
popViewport()
invisible(dev.off())
