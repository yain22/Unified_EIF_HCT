# Refit from Jaeb study tables using pooled influence-function SEs.
# Pass the trial and registry sources as separate ZIP files or extracted directories.
if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  source(file.path(dirname(normalizePath(script)), "refit.R"))
  args <- commandArgs(TRUE)
  if (length(args) != 2L) stop("Usage: refit_from_archives.R trial_source registry_source")
  source(file.path(dirname(normalizePath(script)), "analytic-se.R"))
  cohort <- UnifiedEIFHCT::prepare_cgm_cohort(args[1L], args[2L])
  print(refit_cgm(cohort), row.names = FALSE, digits = 10)
}
