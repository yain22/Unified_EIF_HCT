# Run from the package root to regenerate the simulated data in the article.
set.seed(10423)
n <- 4000  # n_HCT: total generated records before selecting a design.
x <- rbinom(n, 1, 0.5)
R <- rbinom(n, 1, plogis(0.3 - 0.5 * x))
A <- R * rbinom(n, 1, 0.5)
Y <- 1 + x + A + rnorm(n, sd = ifelse(R == 1, 1, 1.2 + 0.3 * x))
fold <- sample(rep(1:2, length.out = n))
hybrid_trial <- data.frame(x, R, A, Y, fold)

dir.create("data", showWarnings = FALSE)
save(hybrid_trial, file = "data/hybrid_trial.rda", version = 2)
write.csv(hybrid_trial, "docs/downloads/hybrid-trial.csv", row.names = FALSE)
