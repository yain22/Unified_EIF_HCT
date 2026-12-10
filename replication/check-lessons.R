# Run from the repository root. Both walkthroughs use the six records in Figure 2.
source("docs/lessons/designs/examples/rct.R")
source("docs/lessons/designs/examples/ect.R")
source("docs/lessons/designs/examples/hct.R")
source("docs/lessons/eif/examples/fitted-estimators.R")

# The visible selector and the interactive Figure 7 must identify the same model.
models <- c(unrestricted = "HCT-U", transportable = "HCT-R", rct = "RCT", ect = "ECT")
selector <- paste(readLines("docs/lessons/eif/eif-models.html", encoding = "UTF-8"), collapse = " ")
for (key in names(models)) {
  radio <- sprintf('name="model" value="%s"[^>]*>\\s*<span>%s</span>', key, models[key])
  region <- sprintf('data-model="%s" aria-label="%s"', key, models[key])
  stopifnot(grepl(radio, selector, perl = TRUE), grepl(region, selector, fixed = TRUE))
}

design_records <- read.csv("docs/lessons/designs/examples/observed-records.csv")
eif_records <- read.csv("docs/lessons/eif/examples/observed-records.csv")
stopifnot(identical(design_records, eif_records))
for (shift in c(-1, 0, 0.5, 1)) {
  by_design <- c(rct_example()$estimates,
                 ECT = unname(ect_example(shift)$estimates["AIPW"]),
                 hct_example(shift)$estimates)
  by_term <- worked_estimates(shift)$summary
  stopifnot(setequal(names(by_design), rownames(by_term)),
            isTRUE(all.equal(unname(by_design), by_term[names(by_design), "estimate"],
                             tolerance = 1e-10, check.attributes = FALSE)))
}

# Check the four estimates and eight interval endpoints printed in the guide.
clinical <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
download <- read.csv("docs/downloads/cgm-analytic-estimates.csv")
stopifnot(identical(clinical, download))
guide <- paste(readLines("docs/index.html", encoding = "UTF-8"), collapse = " ")
guide <- trimws(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", guide)))
for (i in seq_len(nrow(clinical))) {
  displayed <- with(clinical[i, ], sprintf("%s %s %.3f %.3f to %.3f",
                                           design, estimator, estimate, lower, upper))
  stopifnot(grepl(displayed, guide, fixed = TRUE))
}
cat("The design and influence-function examples agree. Clinical summaries match the guide.\n")
