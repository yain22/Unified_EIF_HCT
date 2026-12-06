# Run from the repository root with Rscript replication/clinical/table.R.
tab <- read.csv("replication/clinical/cgm-estimates.csv")
half_width <- qnorm(0.975) * tab$bootstrap_se
tab$lower <- round(tab$estimate - half_width, 3)
tab$upper <- round(tab$estimate + half_width, 3)
tab$estimate <- round(tab$estimate, 3)
print(tab[c("design", "estimator", "estimate", "lower", "upper")], row.names = FALSE)

