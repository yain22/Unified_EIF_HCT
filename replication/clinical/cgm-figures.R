# From the package root: Rscript replication/clinical/cgm-figures.R output-directory
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
where <- "replication/clinical"
read_summary <- function(stem) read.csv(file.path(where, paste0("cgm-", stem, ".csv")))
open_plot <- function(stem, width, height) {
  cairo_pdf(file.path(out, paste0("cgm-", stem, ".pdf")), width, height, pointsize = 10, family = "Times New Roman")
  par(fg = "#35434A", col = "black", col.axis = "black", col.lab = "black", col.main = "black", col.sub = "black",
      xaxs = "i", yaxs = "i", tcl = -0.22, mgp = c(2, 0.45, 0), las = 1)
}
trial_col <- "#485C70"
hybrid_col <- "#006C72"
registry_col <- "#A9572E"
pale <- "#DDE3E5"
cohort_colors <- c("#208744", "#276A9C", "#8A5BA8")

# Each row contains only aggregate results for an observed covariate stratum.
s <- read_summary("profiles")
key <- c("below7_injections", "below7_pump", "7to10_injections", "7to10_pump")
s <- s[match(key, s$stratum), ]
text_rows <- paste0(c("<7%, injections", "<7%, pump", "7 to <10%, injections", "7 to <10%, pump"),
                    " (", s$n, ")")
open_plot("borrowing", 7, 2.85)
layout(matrix(1:3, nrow = 1), widths = c(.95, 1.04, 1.29))
y <- 4:1
par(cex = 1, mar = c(3.45, 0.25, 2.8, 0.05))
plot.new()
plot.window(c(0, 1), c(.5, 4.5))
text(col = "black", 0, y, text_rows, adj = 0, cex = 1)
mtext(col = "black", "Trial profiles (n)", side = 3, adj = 0, line = .7, cex = 1.05, font = 2)
par(cex = 1, mar = c(3.45, .55, 2.8, .75))
plot(NA, xlim = c(0, .70), ylim = c(.5, 4.5), axes = FALSE, xlab = "", ylab = "")
axis(1, at = c(0, .2, .4, .6), cex.axis = .94)
abline(h = y, col = pale, lwd = .7)
segments(0, y, s$external_share, y, lwd = 2, col = hybrid_col)
points(s$external_share, y, pch = 16, col = hybrid_col)
mtext(col = "black", "(a) Mean registry share", 3, adj = 0, line = .7, cex = 1.05, font = 2)
mtext(col = "black", "Share in hybrid mean", 1, line = 1.85, cex = 1)
par(cex = 1, mar = c(3.45, .6, 2.8, .95))
plot(NA, xlim = c(-.155,.115), ylim = c(.5, 4.5), axes = FALSE, xlab = "", ylab = "")
axis(1, at = c(-.15,-.10,-.05,0,.05,.10), labels = c("-.15","-.10","-.05","0",".05",".10"), cex.axis = .94)
abline(h = y, col = pale, lwd = .7)
abline(v = 0, lty = 2, col = trial_col)
segments(0, y, s$comparator_change, y, lwd = 2, col = registry_col)
points(s$comparator_change, y, pch = 15, col = registry_col)
mtext(col = "black", "(b) Change in fitted control mean", 3, adj = 0, line = .7, cex = 1.05, font = 2)
mtext(col = "black", "HbA1c percentage points", 1, line = 1.85, cex = 1)
dev.off()

open_plot("balance", 7, 3.15)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.01))
b <- read_summary("balance")
par(cex = 1, mar = c(4.8, 6.6, 2.15, .6))
plot(NA, xlim = c(-.015, .70), ylim = c(.5, 5.55), axes = FALSE, xlab = "", ylab = "")
y <- 5:1
axis(1, at = seq(0,.6,.2), cex.axis = .94)
axis(2, at = y, labels = c("Baseline HbA1c","Age","Diabetes duration","Male sex","Pump use"),
     tick = FALSE, cex.axis = 1)
segments(b$before, y, b$after, y, lwd = 1.55, col = "#A8B5BA")
points(b$before, y, pch = 1, col = trial_col)
points(b$after, y, pch = 16, col = hybrid_col)
mtext(col = "black", "(a) Baseline covariate balance", 3, adj = 0, line = .55, cex = 1.05, font = 2)
mtext(col = "black", "Absolute standardized difference", 1, line = 1.7, cex = 1)
legend(text.col = "black", "bottom", inset = c(0,-.43), xpd = NA, horiz = TRUE, bty = "n",
       legend = c("Before", "After odds weighting"), pch = c(1,16), col = c(trial_col, hybrid_col),
       cex = 1, x.intersp = .65)
p <- read_summary("overlap")
par(cex = 1, mar = c(4.8, 6.5, 2.15, 1.05))
plot(NA, xlim = c(0,1), ylim = c(.5,3.45), axes = FALSE, xlab = "", ylab = "")
y <- 3:1
axis(1, at = c(0,.25,.50,.75,1), cex.axis = .94)
axis(2, at = y, labels = sub("Registry controls", "External controls", p$group,
                            fixed = TRUE), tick = FALSE, cex.axis = 1)
segments(p$q05, y, p$q95, y, col = cohort_colors, lwd = 1.1)
segments(p$q25, y, p$q75, y, col = cohort_colors, lwd = 4.1, lend = 1)
points(p$median, y, pch = 21, bg = "white", col = cohort_colors, cex = .88)
mtext(col = "black", "(b) Fitted trial membership", 3, adj = 0, line = .55, cex = 1.05, font = 2)
mtext(col = "black", "Fitted probability", 1, line = 1.7, cex = 1)
dev.off()

observed <- read_summary("outcomes")
changes <- read_summary("change-distribution")
groups <- c("Trial CGM", "Internal controls", "Registry controls")
group_names <- c("Trial CGM", "Internal controls", "External controls")

symbols <- c(16, 17, 15)
changes <- changes[match(groups, changes$group), ]
open_plot("outcomes", 7, 3.4)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.06))
par(cex = 1, mar = c(5.4, 3.8, 2.1, .45))
plot(NA, xlim = c(-.35, 6.4), ylim = c(6.8, 8.2), axes = FALSE, xlab = "", ylab = "")
horizontal <- seq(6.8, 8.2, by = .2)
abline(h = horizontal, col = pale, lwd = .55)
axis(1, at = c(0, 3, 6), cex.axis = .94)
axis(2, at = horizontal, labels = sprintf("%.1f", horizontal), gap.axis = -1, cex.axis = .94)
mtext(col = "black", "Mean HbA1c (%)", 2, line = 2.35, las = 0, cex = 1)
mtext(col = "black", "Nominal month", 1, line = 1.65, cex = 1)
mtext(col = "black", "(a) HbA1c at each visit", 3, adj = 0, line = .6, font = 2, cex = 1.05)
for (j in seq_along(groups)) {
  z <- subset(observed, group == groups[j] & visit != "Change")
  xx <- 3 * (match(z$visit, c("Baseline", "Week 13", "Endpoint")) - 1) + (j - 2) * .12
  if (j < 3) lines(xx, z$mean, col = cohort_colors[j], lwd = 1.15)
  segments(xx, z$lower, xx, z$upper, col = cohort_colors[j], lwd = .95)
  segments(xx - .05, z$lower, xx + .05, z$lower, col = cohort_colors[j])
  segments(xx - .05, z$upper, xx + .05, z$upper, col = cohort_colors[j])
  points(xx, z$mean, pch = symbols[j], col = cohort_colors[j], cex = .82)
}
legend(text.col = "black", "bottom", inset = c(0, -.37), xpd = NA, bty = "n", ncol = 2,
       legend = group_names, pch = symbols, col = cohort_colors, cex = .92,
       x.intersp = .60, y.intersp = .94)
par(cex = 1, mar = c(5.4, 6.4, 2.1, .8))
plot(NA, xlim = c(-1.04, 1.04), ylim = c(.62, 3.41), axes = FALSE, xlab = "", ylab = "")
at <- seq(-1, 1, by = .5)
abline(v = at, col = pale, lwd = .6)
abline(v = 0, col = "#617078", lty = 2, lwd = .8)
axis(1, at = at, labels = sprintf("%.1f", at), cex.axis = .94)
y <- 3:1
axis(2, at = y, labels = group_names, tick = FALSE, cex.axis = 1)
for (j in seq_along(y)) {
  z <- changes[j, ]; col <- cohort_colors[j]
  segments(z$p10, y[j], z$p90, y[j], col = col, lwd = 1.1)
  segments(c(z$p10, z$p90), y[j] - .065, c(z$p10, z$p90), y[j] + .065, col = col)
  rect(z$p25, y[j] - .13, z$p75, y[j] + .13,
       col = grDevices::adjustcolor(col, alpha.f = .30), border = col)
  segments(z$median, y[j] - .13, z$median, y[j] + .13, col = col, lwd = 1.55)
  points(z$mean, y[j] + .215, pch = 18, col = col, cex = .89)
}
mtext(col = "black", "(b) Six-month change", 3, adj = 0, line = .6, font = 2, cex = 1.05)
mtext(col = "black", "Paired change (percentage points)", 1, line = 1.65, cex = 1)
dev.off()

# Counts trace mutually exclusive participant exclusions in the published cohorts.
open_plot("cohort-flow", 7, 3.63)
library(grid)
grid.newpage()
ink <- "black"
face <- "Times New Roman"
green <- cohort_colors[1]; blue <- cohort_colors[2]; purple <- cohort_colors[3]
node <- function(x, y, w, h, heading, detail = NULL, stroke, tinted = FALSE) {
  fill <- if (tinted) adjustcolor(stroke, alpha.f = .11) else "white"
  grid.roundrect(x, y, w, h, r = unit(1.7, "mm"),
                 gp = gpar(col = stroke, fill = fill, lwd = if (tinted) 1.3 else .9))
  yy <- if (is.null(detail)) y else y + .023
  grid.text(heading, x, yy, gp = gpar(fontfamily = face, fontsize = 10.65,
            fontface = "bold", col = ink))
  if (!is.null(detail)) {
    grid.text(detail, x, y - .028, gp = gpar(fontfamily = face, fontsize = 9.7, col = ink))
  }
}
edge <- function(x1, y1, x2, y2, color, end = TRUE) {
  tip <- if (end) arrow(length = unit(1.45, "mm"), type = "closed") else NULL
  grid.lines(c(x1,x2), c(y1,y2), gp = gpar(col = color, fill = color, lwd = .85), arrow = tip)
}
exclusion <- function(x, y, words, color) {
  edge(x,y,x+.025,y,color)
  grid.text(words,x+.035,y,just="left",
            gp=gpar(fontfamily=face,fontsize=9.1,col=ink,lineheight=1.02))
}
left <- .147; mid <- .451; right <- .811
rail <- c(.031, .336, .649)
node(.300,.911,.586,.145,"JDRF randomized study program","451 participants randomized",trial_col)
node(right,.911,.370,.145,"T1D Exchange registry","34,013 participants",purple)
edge(.300,.838,.300,.798,trial_col,FALSE)
edge(.300,.798,left,.798,green,FALSE); edge(left,.798,left,.742,green)
edge(.300,.798,mid,.798,blue,FALSE); edge(mid,.798,mid,.742,blue)
edge(rail[3],.838,rail[3],.742,purple)
exclusion(rail[3],.795,"15,434 without an eligible index visit",purple)
node(left,.675,.286,.129,"232 assigned to","continuous glucose monitoring",green)
node(mid,.675,.286,.129,"219 assigned to","standard blood glucose monitoring",blue)
node(right,.675,.370,.129,"18,579 eligible at baseline","Earliest eligible visit per participant",purple)
edge(rail[1],.610,rail[1],.458,green)
edge(rail[2],.610,rail[2],.458,blue)
edge(rail[3],.610,rail[3],.458,purple)
exclusion(rail[1],.535,"3 without week 26 HbA1c",green)
exclusion(rail[2],.535,"5 without week 26 HbA1c",blue)
exclusion(rail[3],.535,"18,305 without HbA1c in months 5 to 7",purple)
node(left,.388,.286,.133,"229 with week 26 HbA1c",stroke=green)
node(mid,.388,.286,.133,"214 with week 26 HbA1c",stroke=blue)
node(right,.388,.370,.133,"274 with six-month HbA1c","Measurement nearest month 6",purple)
edge(rail[1],.321,rail[1],.153,green)
edge(rail[2],.321,rail[2],.153,blue)
edge(rail[3],.321,rail[3],.153,purple)
exclusion(rail[2],.243,"1 missing baseline HbA1c",blue)
exclusion(rail[3],.243,"1 with incompatible sex coding",purple)
node(left,.084,.286,.135,"Trial CGM","229 analyzed",green,TRUE)
node(mid,.084,.286,.135,"Internal controls","213 analyzed",blue,TRUE)
node(right,.084,.370,.135,"External controls","273 analyzed",purple,TRUE)
dev.off()

