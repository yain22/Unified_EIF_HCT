# Run in the directory containing both downloaded CGM aggregate CSV files.
# The additional hybrid rows use working SEs. Selection uncertainty is omitted.
fits <- read.csv("cgm-analytic-estimates.csv")
extra <- read.csv("cgm-comparators.csv")
extra$design <- "HCT-R"
cols <- c("design", "estimator", "estimate", "analytic_se")
est <- rbind(fits[cols], extra[cols])
margin <- qnorm(.975) * est$analytic_se
est$lower <- est$estimate - margin
est$upper <- est$estimate + margin
print(est, row.names = FALSE, digits = 5)
print(extra[c("estimator", "retained", "external_n")], row.names = FALSE)
