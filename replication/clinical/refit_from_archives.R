# Refit from Jaeb study tables, using analytic standard errors by default.
# Pass the trial and registry sources as separate ZIP files or extracted directories.
# An explicit final 0 returns point estimates; B >= 2 requests bootstrap draws.
if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  source(file.path(dirname(normalizePath(script)), "refit.R"))
  args <- commandArgs(TRUE)
  if (length(args) < 2L || length(args) > 3L)
    stop("Usage: refit_from_archives.R trial_source registry_source [bootstrap_reps]")
  B <- if (length(args) == 3L) as.numeric(args[3L]) else NULL
  if (is.null(B)) source(file.path(dirname(normalizePath(script)), "analytic-se.R"))
  cohort <- UnifiedEIFHCT::prepare_cgm_cohort(args[1L], args[2L])
  print(refit_cgm(cohort, B), row.names = FALSE, digits = 10)
}
