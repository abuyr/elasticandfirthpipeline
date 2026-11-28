# ==============================================================================
# 00_run_all.R
# Runs all analyses of the article in order. Start from the repository root:
#   Rscript 00_run_all.R          (or open in RStudio and click "Source")
# Each script runs in its own R process; console output goes to
# 03_output/logs/<script>.log. The run stops at the first failing script.
# Set a step to FALSE below to skip it (e.g. when its results already exist).
# ==============================================================================

RUN <- c(
  "02_main_analysis.R"                   = TRUE,   # Tables 2-3, Supplementary Tables S2-S3 (several hours: bootstrap)
  "03_alternative_operationalizations.R" = TRUE,   # Supplementary Table S1 (9 runs of 02 without bootstrap)
  "04_cooccurrence.R"                    = TRUE,   # Supplementary Table S5, Panel D (needs the results of 02 and 03)
  "05_posthoc_analyses.R"                = TRUE,   # post hoc analyses (Results; response to the reviewers)
  "06_table1.R"                          = TRUE,   # Table 1
  "07_attrition.R"                       = TRUE,   # Supplementary Table S4 (needs the raw data file)
  "08_figures.R"                         = TRUE    # Figures 2 and 3
)
# working directory of each script (02_main_analysis.R expects 03_output/)
WD <- c("02_main_analysis.R" = "03_output")

if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable() &&
    nzchar(rstudioapi::getSourceEditorContext()$path))
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
root <- normalizePath(".", winslash = "/")
stopifnot("Start from the repository root (folders 01_data, 02_scripts, 03_output)" =
            all(dir.exists(file.path(root, c("01_data", "02_scripts", "03_output")))))
log_dir <- file.path(root, "03_output", "logs"); dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

for (s in names(RUN)[RUN]) {
  wd     <- file.path(root, if (s %in% names(WD)) WD[[s]] else "02_scripts")
  driver <- tempfile(fileext = ".R")
  writeLines(c('options(repos = c(CRAN = "https://cloud.r-project.org"))',
               sprintf('setwd("%s")', wd),
               sprintf('source("%s", echo = FALSE)', file.path(root, "02_scripts", s))), driver)
  log <- file.path(log_dir, sub("\\.R$", ".log", s))
  t0  <- Sys.time()
  cat(sprintf("%s  %-40s ", format(t0, "%H:%M"), s))
  code <- system2(rscript, shQuote(driver), stdout = log, stderr = log)
  cat(sprintf("%s (%.1f min)\n", if (code == 0) "done" else "FAILED",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (code != 0) stop(s, " failed - see ", log)
}
cat("\nAll selected scripts finished. Results: 03_output/, figures: 04_figures/\n")
