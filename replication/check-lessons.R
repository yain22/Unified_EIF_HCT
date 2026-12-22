# Run from the repository root. Both walkthroughs use the six records in Figure 2.
source("docs/lessons/designs/examples/rct.R")
source("docs/lessons/designs/examples/ect.R")
source("docs/lessons/designs/examples/hct.R")
source("docs/lessons/eif/examples/fitted-estimators.R")

# The selector and the model diagram must identify the same setting.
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

# Match all six estimates and twelve nominal interval endpoints to the guide.
clinical <- read.csv("replication/clinical/cgm-analytic-estimates.csv")
download <- read.csv("docs/downloads/cgm-analytic-estimates.csv")
stopifnot(identical(clinical, download))
extra <- read.csv("replication/cgm-comparators.csv")
stopifnot(identical(extra, read.csv("docs/downloads/cgm-comparators.csv")),
          identical(extra$retained, c(273L, 5L)), all(extra$shared_trial_n == 440L))
extra$design <- "HCT-R"
cols <- c("design", "estimator", "estimate", "analytic_se", "lower", "upper")
clinical <- rbind(clinical[cols], extra[cols])
guide <- paste(readLines("docs/index.html", encoding = "UTF-8"), collapse = " ")
guide <- trimws(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", guide)))
for (i in seq_len(nrow(clinical))) {
  displayed <- with(clinical[i, ], sprintf("%s %s %.3f %.3f to %.3f",
                                           design, estimator, estimate, lower, upper))
  stopifnot(grepl(displayed, guide, fixed = TRUE))
}
cat("The design and influence-function examples agree. Clinical summaries match the guide.\n")

# Verify the release and the labels attached to the four AIPW estimates.
version <- read.dcf("DESCRIPTION")[1, "Version"]
package_file <- paste0("UnifiedEIFHCT_", version, ".tar.gz")
readme <- readLines("README.md", encoding = "UTF-8")
stopifnot(file.exists(file.path("docs/downloads", package_file)),
          grepl(paste0('install.packages("', package_file, '"'), guide, fixed = TRUE),
          any(grepl(paste0('install.packages("', package_file, '"'), readme, fixed = TRUE)))
# Protect subscripts from Markdown emphasis and keep each target with its estimator.
targets <- c(RCT = "\\mathbb{E}_{R}[m_{1}(X) - m_{1,0}(X)]",
             ECT = "\\theta_{E} = \\mathbb{E}_{R}[m_{1}(X) - m_{0,E}(X)]",
             "HCT-R" = "\\mathbb{E}_{R}[m_{1}(X) - m_{\\mathrm{pool}}(X)]",
             "HCT-U" = "\\widetilde{\\theta}_{\\lambda^\\ast} = \\mathbb{E}_{R}[m_{1}(X) - \\widetilde m(X;\\lambda^\\ast(X))]")
calls <- c(RCT = "aipw_rct()", ECT = "aipw_ect()",
           "HCT-R" = 'aipw_hct()`<br>`control_mean = "restricted"',
           "HCT-U" = 'aipw_hct()`<br>`control_mean = "unrestricted"')
math_cell <- function(tex) paste0("$`", tex, "`$")
for (setting in names(targets)) {
  row <- readme[startsWith(readme, paste0("| ", setting, " | $"))]
  stopifnot(length(row) == 1L)
  cells <- trimws(strsplit(row, "|", fixed = TRUE)[[1]])
  estimator <- sprintf("\\widehat{\\theta}_{\\%s{%s}}",
                       if (startsWith(setting, "HCT")) "text" else "mathrm", setting)
  stopifnot(length(cells) == 5L, cells[3] == math_cell(targets[setting]),
            cells[4] == math_cell(estimator), cells[5] == paste0("`", calls[setting], "`"))
}

# Check the standalone clinical download against the files used by the guide.
archive <- "docs/downloads/clinical-code.zip"
members <- c(list.files("replication/clinical", full.names = TRUE),
             "replication/gao-comparators.R", "replication/cgm-comparators.csv",
             "Figure/Figure3.R", "Figure/Figure3.pdf", package_file)
entries <- unzip(archive, list = TRUE)$Name
stopifnot(!anyDuplicated(entries), setequal(entries, members))
bundle <- tempfile()
unzip(archive, exdir = bundle)
for (member in members) {
  original <- if (member == package_file) file.path("docs/downloads", member) else member
  copy <- file.path(bundle, member)
  if (grepl("[.](R|md|csv)$", member)) {
    stopifnot(identical(readLines(original, encoding = "UTF-8"), readLines(copy, encoding = "UTF-8")))
  } else {
    stopifnot(tools::md5sum(original) == tools::md5sum(copy))
  }
}
unlink(bundle, recursive = TRUE)
cat("The README targets, estimates, R calls and clinical download match the release.\n")

paired <- read.csv("replication/clinical/cgm-hybrid-contrast.csv")
at_half <- subset(paired, allocation == 0.5)
contrast <- with(clinical, estimate[estimator == "AIPW-U"] - estimate[estimator == "AIPW-R"])
stopifnot(nrow(at_half) == 1L, abs(contrast - at_half$difference) < 1e-12,
          abs(at_half$se_R^2 + at_half$se_U^2 - 2 * at_half$covariance_UR -
              at_half$paired_se^2) < 1e-12,
          identical(paired, read.csv("docs/downloads/cgm-hybrid-contrast.csv")))

# The example offered in the derivative lesson is the tested package example.
stopifnot(identical(readLines("tests/localized-paths.R", warn = FALSE),
                    readLines("docs/lessons/eif/examples/localized-paths.R", warn = FALSE)))

# Verify the installed interface, the downloaded example and the stand-alone source.
library(UnifiedEIFHCT)
stopifnot(as.character(packageVersion("UnifiedEIFHCT")) == version)
example_env <- new.env()
sys.source("docs/downloads/worked-example.R", envir = example_env)
reference <- read.csv("replication/hybrid-comparators.csv")
standalone <- new.env()
sys.source("docs/downloads/gao-comparators.R", envir = standalone)
again <- standalone$gao_comparators(hybrid_trial, "x")
stopifnot(nrow(example_env$results) == 6L,
          identical(again$retained, c(1925L, 38L)),
          isTRUE(all.equal(example_env$extra, again, tolerance = 1e-10)),
          isTRUE(all.equal(reference, again, tolerance = 1e-10)))
cat("ACW and adaptive lasso results match the release.\n")
