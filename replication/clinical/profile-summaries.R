# From the package root, run:
# Rscript replication/clinical/profile-summaries.R six-month-cohort.rds output-directory
# The input is the authorized prepared six-month cohort. Only group summaries are written.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Supply the prepared cohort and an output directory.")
source("replication/clinical/refit.R")
d <- read_cohort(args[1L])
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
trial <- d$R == 1
active <- trial & d$A == 1
internal <- trial & d$A == 0
external <- !trial
eligible <- with(d, age >= 8 & duration >= 1 & hba1c0 < 10)
x <- model.matrix(~ hba1c0 + age + duration + male + pump, d)
fit_c <- lm.fit(x[internal, ], d$Y[internal])
fit_e <- lm.fit(x[external, ], d$Y[external])
xs <- x[eligible, , drop = FALSE]
p <- source_probability(xs, d$R[eligible])
v_c <- fit_variance(x[internal, ], fit_c, xs)
v_e <- fit_variance(x[external, ], fit_e, xs)
ratio <- v_c / v_e
share_ext <- (1 - p) * ratio / (0.5 * p + (1 - p) * ratio)
m_c <- drop(xs %*% fit_c$coefficients)
m_e <- drop(xs %*% fit_e$coefficients)
fit <- transform(d[eligible, ], p = p, ratio = ratio, share_ext = share_ext,
                 internal_mean = m_c, registry_mean = m_e,
                 comparator_change = share_ext * (m_e - m_c))
t <- subset(fit, R == 1)
profile_group <- interaction(ifelse(t$hba1c0 < 7, "below7", "7to10"),
                             ifelse(t$pump == 1, "pump", "injections"), sep = "_")
profile <- do.call(rbind, lapply(split(t, profile_group), function(g) {
  data.frame(n = nrow(g), source_probability = mean(g$p), variance_ratio = mean(g$ratio),
             external_share = mean(g$share_ext), internal_mean = mean(g$internal_mean),
             registry_mean = mean(g$registry_mean), comparator_change = mean(g$comparator_change))
}))
profile <- data.frame(stratum = rownames(profile), profile, row.names = NULL)
write.csv(profile, file.path(out, "cgm-profiles.csv"), row.names = FALSE)
covariates <- c("hba1c0", "age", "duration", "male", "pump")
omega <- with(subset(fit, R == 0), p / (1 - p))
balance <- do.call(rbind, lapply(covariates, function(name) {
  a <- t[[name]]
  b <- fit[[name]][fit$R == 0]
  pooled_sd <- sqrt((var(a) + var(b)) / 2)
  data.frame(variable = name, before = abs(mean(a) - mean(b)) / pooled_sd,
             after = abs(mean(a) - weighted.mean(b, omega)) / pooled_sd)
}))
write.csv(balance, file.path(out, "cgm-balance.csv"), row.names = FALSE)
labels <- c("Trial CGM", "Internal controls", "Registry controls")
probability <- do.call(rbind, lapply(seq_along(labels), function(j) {
  sel <- list(fit$A == 1, fit$R == 1 & fit$A == 0, fit$R == 0)[[j]]
  z <- quantile(fit$p[sel], c(0, .05, .25, .50, .75, .95, 1), names = FALSE)
  data.frame(group = labels[j], n = sum(sel), min = z[1], q05 = z[2], q25 = z[3],
             median = z[4], q75 = z[5], q95 = z[6], max = z[7])
}))
write.csv(probability, file.path(out, "cgm-overlap.csv"), row.names = FALSE)

if (!grepl("\\.csv$", args[1L], ignore.case = TRUE)) {
  cohort <- readRDS(args[1L])
  trial_data <- cohort$trial
  registry <- cohort$external_primary
  rows <- list("Trial CGM" = subset(trial_data, A == 1),
               "Internal controls" = subset(trial_data, A == 0),
               "Registry controls" = registry)
  visits <- lapply(names(rows), function(group) {
    dat <- rows[[group]]
    fields <- c("hba1c0", "hba1c3", "hba1c_followup", "Y")
    times <- c("Baseline", "Week 13", "Endpoint", "Change")
    use <- if (group == "Registry controls") c(1L, 3L, 4L) else seq_along(fields)
    do.call(rbind, lapply(use, function(j) {
      y <- na.omit(dat[[fields[j]]])
      half <- qt(.975, length(y) - 1L) * sd(y) / sqrt(length(y))
      data.frame(group = group, visit = times[j], n = length(y), mean = mean(y),
                 lower = mean(y) - half, upper = mean(y) + half)
    }))
  })
  write.csv(do.call(rbind, visits), file.path(out, "cgm-outcomes.csv"), row.names = FALSE)
}

groups <- list("Trial CGM" = d$Y[active], "Internal controls" = d$Y[internal],
               "Registry controls" = d$Y[external])
change <- do.call(rbind, lapply(names(groups), function(label) {
  y <- groups[[label]]
  q <- quantile(y, c(.10, .25, .50, .75, .90), type = 7, names = FALSE)
  data.frame(group = label, n = length(y), mean = mean(y), p10 = q[1], p25 = q[2],
             median = q[3], p75 = q[4], p90 = q[5])
}))
write.csv(change, file.path(out, "cgm-change-distribution.csv"), row.names = FALSE)

