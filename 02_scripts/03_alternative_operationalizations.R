# ==============================================================================
# 03_alternative_operationalizations.R
# Variable selection under the nine alternative PTSD x HPPD operationalizations
# (Supplementary Table S1)
# Authors: Abdo Uyar, Julien P. Irmer
# ==============================================================================
# Runs 02_main_analysis.R once per alternative operationalization, each in its
# own R process and without the bootstrap optimism correction
# (RUN_BOOTSTRAP = FALSE). The primary operationalization (original / original)
# is run by 02_main_analysis.R itself.
#   PTSD: original, dsm5_count, cutoff_only, dsm5_pure, cutoff_pure
#   HPPD: original, strict
# (definitions in 02_main_analysis.R, section "SENSITIVITY ANALYSIS:
# ALTERNATIVE OUTCOME DEFINITIONS"; letters A-J as in Supplementary Table S1).
#
# Usage: from 02_scripts/ (00_run_all.R does this) or with "Source" in RStudio.
# Runtime: one run of 02_main_analysis.R (without bootstrap) per operationalization.
#
# Output (in 03_output/):
#   Sensitivity_PTSD-<def>_HPPD-<def>_final/  one full results folder per run
#   AltDefs_console_<def>.txt                 console output of each run
#   AltDefs_status.csv                        exit code, minutes, success per run
#   AltDefs_Summary.csv                       all runs in one table (aggregated
#                                             results only, no person-level data)
# ==============================================================================

# The runner sets the working folder to 03_output/; result folders, console files and
# summaries are written there. The main analysis script is sourced from 02_scripts/.
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
}

MASTER <- "02_main_analysis.R"
if (!file.exists(MASTER)) {
  message("Please select 02_main_analysis.R (folder 02_scripts)")
  master_path <- file.choose()
  setwd(dirname(master_path))
  MASTER <- basename(master_path)
}
MASTER <- normalizePath(MASTER, winslash = "/")
dir.create(file.path("..", "03_output"), showWarnings = FALSE)
setwd(file.path("..", "03_output"))
cat("Working folder:", getwd(), "\n")

# Frozen data file (see README.md)
data_file <- "../01_data/2003data_FROZEN.sav"
if (!file.exists(data_file)) stop("Frozen data file not found: ", normalizePath(data_file, mustWork = FALSE))
cat("Data file:", data_file, "\n\n")

defs <- expand.grid(PTSD = c("original", "dsm5_count", "cutoff_only", "dsm5_pure", "cutoff_pure"),
                    HPPD = c("original", "strict"), stringsAsFactors = FALSE)
defs <- defs[!(defs$PTSD == "original" & defs$HPPD == "original"), ]   # primary: 02_main_analysis.R

rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
status  <- data.frame()

for (i in seq_len(nrow(defs))) {
  tag     <- paste0("PTSD-", defs$PTSD[i], "_HPPD-", defs$HPPD[i])
  out_dir <- paste0("Sensitivity_", tag, "_final")
  console <- paste0("AltDefs_console_", tag, ".txt")
  driver  <- tempfile(fileext = ".R")
  writeLines(c(
    'options(repos = c(CRAN = "https://cloud.r-project.org"))',   # in case a package is missing
    sprintf('RUN_OVERRIDE <- list(PTSD_DEFINITION = "%s", HPPD_DEFINITION = "%s", RUN_BOOTSTRAP = FALSE, DATA_FILE = "%s")',
            defs$PTSD[i], defs$HPPD[i], data_file),
    sprintf('source("%s")', MASTER)
  ), driver)

  t0 <- Sys.time()
  cat(sprintf("[%d/%d] %s  start %s\n", i, nrow(defs), tag, format(t0, "%H:%M")))
  code <- system2(rscript, shQuote(driver), stdout = console, stderr = console)
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  ok   <- dir.exists(out_dir) &&
          any(grepl("Script completed successfully",
                    readLines(console, warn = FALSE), fixed = TRUE))
  cat(sprintf("        %s after %.1f min%s\n", if (ok) "done" else "FAILED", mins,
              if (ok) "" else paste0(" (see ", console, ")")))
  status <- rbind(status, data.frame(Definition = tag, Exit_code = code, Minutes = mins, Success = ok))
  utils::write.csv(status, "AltDefs_status.csv", row.names = FALSE)
}

# ------------------------------------------------------------------------------
# One summary table across all runs (aggregated results only)
# ------------------------------------------------------------------------------
read_run <- function(out_dir, file) {
  f <- list.files(out_dir, pattern = paste0("^", file, "$"), recursive = TRUE, full.names = TRUE)
  f <- f[!grepl("share_results", f)]
  if (!length(f)) return(NULL)
  utils::read.csv(f[1], stringsAsFactors = FALSE)
}
summary_rows <- list()
for (i in seq_len(nrow(status))) {
  tag     <- status$Definition[i]
  out_dir <- paste0("Sensitivity_", tag, "_final")
  if (!dir.exists(out_dir)) next
  tiers <- read_run(out_dir, "Predictor_Summary_Tiers.csv")
  cpss  <- read_run(out_dir, "CPSS_Summary.csv")
  if (is.null(tiers)) {
    # run stopped early: use the per-model selection tables written so far
    fs <- list.files(out_dir, pattern = "^CPSS_[1-6]_.*\\.csv$", full.names = TRUE)
    fs <- fs[!grepl("share_results", fs)]
    if (!length(fs)) next
    tiers <- do.call(rbind, lapply(fs, function(f) {
      d <- utils::read.csv(f, stringsAsFactors = FALSE)
      d$Model <- sub("\\.csv$", "", basename(f))
      d[, intersect(c("Model", "Variable", "Tier", "Selection_Freq", "Estimate",
                      "Lower_IJ95", "Upper_IJ95"), names(d))]
    }))
  }
  keep  <- intersect(c("Model", "Variable", "Tier", "Selection_Freq", "Estimate", "Lower_IJ95",
                       "Upper_IJ95", "Tier_Sens", "Selection_Freq_Sens"), names(tiers))
  tiers <- tiers[, keep]
  if (!is.null(cpss))
    tiers <- merge(tiers, cpss[, intersect(c("Model", "N", "N_cases"), names(cpss))],
                   by = "Model", all.x = TRUE)
  summary_rows[[tag]] <- cbind(Definition = tag, Run_complete = status$Success[i], tiers)
}
if (length(summary_rows)) {
  all_cols <- unique(unlist(lapply(summary_rows, names)))
  summary_rows <- lapply(summary_rows, function(d) {
    for (cl in setdiff(all_cols, names(d))) d[[cl]] <- NA
    d[, all_cols]
  })
  all_runs <- do.call(rbind, summary_rows)
  utils::write.csv(all_runs, "AltDefs_Summary.csv", row.names = FALSE)
  cat("\nAltDefs_Summary.csv written:", nrow(all_runs), "rows from",
      length(summary_rows), "runs.\n")
}
cat("\nFinished.", sum(status$Success), "of", nrow(status), "runs successful.\n")
print(status, row.names = FALSE)
