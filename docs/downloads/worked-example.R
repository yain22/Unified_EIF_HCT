# Sections 5.4 and 6. Paired U-R examples and the four AIPW estimates.
library(UnifiedEIFHCT)

# Figure 7 uses the estimates and paired standard errors calculated below.
figure7_labels <- function(x) {
  data.frame("AIPW-R" = sprintf("%.4f", x[, "R"]),
             "AIPW-U" = sprintf("%.4f", x[, "U"]),
             difference = sprintf("%.4f", x[, "difference"]),
             SE = sprintf("%.5f", x[, "se"]),
             Z = sprintf("%.2f", x[, "z"]),
             p.value = formatC(x[, "p.value"], format = "g", digits = 3, width = 1),
             row.names = rownames(x), check.names = FALSE)
}

plot_ur <- function(x) {
  stopifnot(nrow(x) == 2L, all(is.finite(x)), all(x[, "se"] > 0),
            max(abs(x[, "U"] - x[, "R"] - x[, "difference"])) < 1e-10,
            max(abs(x[, "difference"] / x[, "se"] - x[, "z"])) < 1e-8)
  labels <- figure7_labels(x)
  grid::grid.newpage()
  scale <- min(grDevices::dev.size("in") * 72 / c(525, 356))
  unit <- grid::unit
  grid::pushViewport(grid::viewport(width = unit(525 * scale, "bigpts"),
                                     height = unit(356 * scale, "bigpts"),
                                     xscale = c(0, 525), yscale = c(0, 356)))
  on.exit(grid::popViewport())
  ink <- "#26353A"
  blue <- "#185286"
  teal <- "#146A72"
  rust <- "#AC4E1D"
  pale <- "#DEE5E5"
  guide <- "#647277"
  family <- "serif"
  txt <- function(u, v, text, size = 10.5, col = "black", just = "centre",
                  face = "plain", rot = 0) {
    grid::grid.text(text, u, v, default.units = "native", just = just, rot = rot,
                    gp = grid::gpar(col = col, fontfamily = family, fontface = face,
                                    fontsize = scale * size))
  }
  stroke <- function(u, v, col = ink, width = .65, type = 1, tip = FALSE) {
    a <- if (tip) grid::arrow(type = "closed", length = unit(4 * scale, "bigpts"))
    grid::grid.lines(u, v, default.units = "native", arrow = a,
                     gp = grid::gpar(col = col, fill = col, lwd = width * scale * 4/3,
                                     lty = type, lineend = "butt"))
  }
  dot <- function(u, v, r, color) {
    grid::grid.circle(u, v, r = unit(r * scale, "bigpts"), default.units = "native",
                      gp = grid::gpar(fill = color, col = NA))
  }
  box_at <- function(u, v, w, h, fill = "white", col = NA) {
    grid::grid.rect(u, v, w, h, default.units = "native",
                    gp = grid::gpar(fill = fill, col = col, lwd = scale * 4/3))
  }
  signed_label <- function(value) {
    if (startsWith(value, "-")) bquote(-.(substring(value, 2L))) else value
  }
  crit <- qnorm(.975)
  for (j in 1:2) {
    left <- c(47, 309)[j]
    right <- left + 200
    center <- left + 100
    top_x <- function(t) left + (t - .93) / .14 * 200
    z_x <- function(z) center + 20 * z
    den_y <- function(f) 59 + 198 * f
    r <- top_x(x[j,"R"])
    u <- top_x(x[j,"U"])
    z <- x[j,"z"]
    txt(left, 346, c("(a) Equal control means", "(b) Unequal control means")[j],
        10.7, just = "left", face = "bold")
    subtitle <- if (j == 1)
      expression(italic(m)["1,0"](italic(x)) == {italic(m)[0](italic(x)) == 1 + italic(x)}) else
      expression({italic(m)["1,0"](italic(x)) == 1 + italic(x)} * "," ~~~ {italic(m)[0](italic(x)) == 3 * italic(x)})
    txt(left, 331, subtitle, just = "left")
    for (y in c(251, 301)) {
      stroke(c(left, right), c(y, y), pale, .5)
      stroke(c(left-2.5, left), c(y, y))
    }
    stroke(c(left, left, right), c(319, 233, 233))
    for (a in seq(.94, 1.06, .03)) {
      v <- top_x(a)
      stroke(c(v, v), c(233, 230.5))
      txt(v, 223, sprintf("%.2f", a), 9.4)
    }
    txt(left-6, 301, "AIPW-U", 9.8, just = "right")
    txt(left-6, 251, "AIPW-R", 9.8, just = "right")
    stroke(c(r, r), c(251, 276), guide, .8, "13")
    stroke(c(u, u), c(301, 276), guide, .8, "13")
    stroke(c(r, u), c(276, 276), ink, .9, tip = TRUE)
    dot(u, 301, 2.6, teal)
    box_at(r, 251, 4.6, 4.6, col = ink)
    txt(u, 311, labels[j,"AIPW-U"], 10.3, teal)
    txt(r, 241, labels[j,"AIPW-R"], 10.3, ink)
    mid <- if (j == 1) left + 112 else (r+u)/2
    dlab <- bquote(hat(italic(D)) == .(signed_label(labels$difference[j])))
    txt(mid, if (j==1) 282 else 286, dlab, 10.2, ink)
    txt(mid, if (j==1) 268 else 266, paste("Paired SE",labels$SE[j]), 10.2, ink)
    txt(center, 209, "Estimated treatment contrast")
    txt(left, 187, c("(c) Paired test for (a)", "(d) Paired test for (b)")[j],
        10.7, just = "left", face = "bold")
    p <- labels$p.value[j]
    ptext <- if (grepl("e", p)) {
      parts <- strsplit(p, "e")[[1]]
      bquote(.(parts[1]) %*% 10^.(as.integer(parts[2])))
    } else p
    ztext <- bquote({italic(Z) == .(signed_label(labels$Z[j]))} * "," ~~~ {italic(p) == .(ptext)})
    txt(left, 172, ztext, just = "left")
    shade <- function(a, b, fill) {
      zz <- seq(a, b, length.out = 401)
      grid::grid.polygon(z_x(c(a, zz, b)), den_y(c(0, dnorm(zz), 0)),
                         default.units = "native", gp = grid::gpar(col = NA, fill = fill))
    }
    shade(-5, 5, "#EDF3F8")
    shade(-5, -crit, "#D9A78E")
    shade(crit, 5, "#D9A78E")
    for (f in c(0, .2, .4)) {
      y <- den_y(f)
      stroke(c(left, right), c(y, y), pale, .5)
      stroke(c(left-2.5, left), c(y, y))
      txt(left-6, y, format(f), 9.5, just = "right")
    }
    for (k in seq(-4, 4, 2)) {
      stroke(rep(z_x(k),2), c(59, 56.5))
      txt(z_x(k), 49, sub("^-", "\u2212", as.character(k)), 9.5)
    }
    stroke(c(left,left,right),c(158,59,59))
    stroke(c(center, center), c(59, den_y(.45)), guide, .7, "13")
    for (k in c(-crit, crit)) stroke(rep(z_x(k),2), c(59,den_y(.38)),rust,.85,"44")
    zz <- seq(-5, 5, length.out = 801)
    stroke(z_x(zz), den_y(dnorm(zz)), blue, 1.45)
    stroke(rep(z_x(z),2), c(59,den_y(.45)), ink, 1.1)
    stroke(c(center,z_x(z)),rep(den_y(.45),2),ink,.8,tip = TRUE)
    dot(z_x(z),den_y(.45),1.75,ink)
    txt(center, 34, expression("Standardized difference" ~ italic(Z)))
  }
  txt(11, 108.5, "Density", rot = 90)
  stroke(c(56,78), c(10.5,10.5), blue,1.45)
  txt(84, 10.5, "Null density", 10.4, just = "left")
  stroke(c(176,176),c(5,16),ink,1.1)
  dot(176,16,1.75,ink)
  txt(184, 10.5, expression("Observed" ~ italic(Z)), 10.4, just = "left")
  stroke(c(269,291),c(10.5,10.5),rust,.85,"44")
  txt(297, 10.5, "Critical values \u00b11.96", 10.4, just = "left")
  box_at(415,10.5,11,8,"#D9A78E")
  txt(426, 10.5, "Rejection region", 10.4, just = "left")
  labels
}

data("hybrid_trial")
trial <- subset(hybrid_trial, R == 1)
rct <- aipw_rct(trial, W = trial["x"], cross_fitting = TRUE, e = 0.5,
      os = "GLM")

if ("--rct-comparators" %in% commandArgs(trailingOnly = TRUE)) {
  # Supporting Information S3.2. Randomized regression comparators with HC2 inference.
  hc2 <- function(fit) {
    D <- model.matrix(fit)
    w <- solve(crossprod(D), t(D))["A", ]
    se <- sqrt(sum((w * resid(fit))^2 / (1 - hatvalues(fit))))
    b <- unname(coef(fit)["A"])
    half <- qnorm(0.975) * se
    c(estimate = b, se = se, lower = b - half, upper = b + half)
  }
  results <- rbind("RCT ANOVA" = hc2(lm(Y ~ A, data = trial)),
                   "RCT ANCOVA" = hc2(lm(Y ~ A + x, data = trial)),
                   "RCT AIPW" = rct$summary)
  print(round(results, 3))
} else {
  external_comparison <- subset(hybrid_trial, A == 1 | R == 0)
  ect <- aipw_ect(external_comparison, W = external_comparison["x"], cross_fitting = TRUE,
        os = "GLM", ps = "GLM")
  hct_r <- aipw_hct(hybrid_trial, W = hybrid_trial["x"], cross_fitting = TRUE, e = 0.5, control_mean = "restricted",
        os = "GLM", ps = "GLM")
  hct_u <- aipw_hct(hybrid_trial, W = hybrid_trial["x"], cross_fitting = TRUE, e = 0.5, control_mean = "unrestricted",
        os = "GLM", ps = "GLM")
  results <- rbind("RCT AIPW" = rct$summary, "ECT AIPW" = ect$summary,
                   "HCT-R AIPW" = hct_r$summary, "HCT-U AIPW" = hct_u$summary)
  print(round(results, 3))

  data("hybrid_trial_gap")
  compare <- function(d) {
    fit <- function(model) aipw_hct(d, W = d["x"], e = 0.5, fold = "fold",
                                  os = "GLM", ps = "GLM", control_mean = model)
    test <- UR_test(d, W = d["x"], e = 0.5, fold = "fold", os = "GLM", ps = "GLM")
    c(R = fit("restricted")$estimate, U = fit("unrestricted")$estimate,
      test[c("difference", "se", "z", "p.value")])
  }
  results <- rbind("(a), (c)" = compare(hybrid_trial),
                   "(b), (d)" = compare(hybrid_trial_gap))
  print(figure7_labels(results))
  if (interactive()) invisible(plot_ur(results))
}
