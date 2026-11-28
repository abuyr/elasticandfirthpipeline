# ==============================================================================
# 04_cooccurrence.R
# PTSD-HPPD co-occurrence under the primary and all alternative
# operationalizations (Supplementary Table S5, Panel D)
# Authors: Abdo Uyar, Julien P. Irmer
# ==============================================================================
#
# What it does
# ------------
# Reads CPSS_Summary.csv from the output folder of every run of
# 02_main_analysis.R (Primary_final/ and Sensitivity_PTSD-<def>_HPPD-<def>_final/
# in 03_output/) and derives the four groups from the model sizes:
#   subclinical = N(M4) - cases(M4)      PTSD-only = cases(M4)
#   HPPD-only   = cases(M5)              comorbid  = cases(M6)
# (if M5 is missing: HPPD-only = cases(M3) - cases(M6)). The groups are
# checked against M1-M3 (cases M1 = sum of the three case groups,
# cases M2 = PTSD-only + comorbid, cases M3 = HPPD-only + comorbid, N = 237).
# For each operationalization the 2 x 2 table PTSD (yes/no) x HPPD (yes/no) is
# tested as for the primary operationalization in Supplementary Table S5:
#   - Fisher's exact test: conditional maximum-likelihood OR with 95% CI, p
#   - Pearson chi-square with continuity correction, p
#   - phi from the uncorrected chi-square
#   - P(HPPD | PTSD), P(HPPD | no PTSD), observed and expected comorbid count
# No data file is read; only the aggregated outputs of 02 and 03.
#
# Usage: after 02_main_analysis.R and 03_alternative_operationalizations.R;
# from 02_scripts/ (00_run_all.R does this) or with "Source" in RStudio.
# Output: 03_output/Cooccurrence_AllDefinitions.csv
# ==============================================================================

# ---- Settings -----------------------------------------------------------------

BASE_DIR_COOC <- NULL   # NULL = 03_output/ next to the folder of this file; or set a folder by hand
SUFFIX        <- "_final"
# Fallback for the primary run if Primary_final/CPSS_Summary.csv is missing
# (e.g. only the shareable results bundle of the primary run is available)
PRIMARY_FALLBACK <- file.path("Primary_final", "share_results", "01_main", "CPSS_Summary.csv")

# Letters as in Supplementary Table S1, Panel A
DEFS <- data.frame(
  Letter = LETTERS[1:10],
  PTSD   = c("original", "dsm5_count", "cutoff_only", "original", "dsm5_count",
             "cutoff_only", "dsm5_pure", "cutoff_pure", "dsm5_pure", "cutoff_pure"),
  HPPD   = c("original", "original", "original", "strict", "strict",
             "strict", "original", "original", "strict", "strict"),
  stringsAsFactors = FALSE)

# ---- Functions ----------------------------------------------------------------

script_dir_cooc <- function() {
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  getwd()
}

summary_file <- function(base, ptsd, hppd) {
  folder <- if (ptsd == "original" && hppd == "original") "Primary" else
    paste0("Sensitivity_PTSD-", ptsd, "_HPPD-", hppd)
  f <- file.path(base, paste0(folder, SUFFIX), "CPSS_Summary.csv")
  if (!file.exists(f) && ptsd == "original" && hppd == "original")
    f <- file.path(base, PRIMARY_FALLBACK)
  if (!file.exists(f)) stop("CPSS_Summary.csv not found for PTSD = ", ptsd,
                            ", HPPD = ", hppd, " (", f, ")")
  f
}

groups_from_summary <- function(f) {
  s <- read.csv(f, stringsAsFactors = FALSE)
  k <- as.integer(sub("^Model ([0-9]).*$", "\\1", s$Model))
  get <- function(m, col) { v <- s[[col]][k == m]; if (length(v)) v[1] else NA }
  sub_n   <- get(4, "N") - get(4, "N_cases")
  ptsd_o  <- get(4, "N_cases")
  comorb  <- get(6, "N_cases")
  hppd_o  <- get(5, "N_cases")
  if (is.na(hppd_o)) hppd_o <- get(3, "N_cases") - comorb
  g <- c(Subclinical = sub_n, PTSD_only = ptsd_o, HPPD_only = hppd_o, Comorbid = comorb)
  stopifnot("groups do not add up to N of M1" = sum(g) == get(1, "N"),
            "M1 cases"  = get(1, "N_cases") == ptsd_o + hppd_o + comorb,
            "M2 cases"  = get(2, "N_cases") == ptsd_o + comorb,
            "M3 cases"  = get(3, "N_cases") == hppd_o + comorb,
            "M6 sample" = get(6, "N") == sub_n + comorb)
  g
}

cooccurrence_tests <- function(g) {
  tab <- matrix(c(g["Comorbid"], g["PTSD_only"], g["HPPD_only"], g["Subclinical"]),
                nrow = 2, byrow = TRUE,
                dimnames = list(PTSD = c("yes", "no"), HPPD = c("yes", "no")))
  n  <- sum(tab)
  fe <- fisher.test(tab)
  cs <- suppressWarnings(chisq.test(tab, correct = TRUE))
  cu <- suppressWarnings(chisq.test(tab, correct = FALSE))
  data.frame(
    N = n, Subclinical = g[["Subclinical"]], PTSD_only = g[["PTSD_only"]],
    HPPD_only = g[["HPPD_only"]], Comorbid = g[["Comorbid"]],
    P_HPPD_given_PTSD   = round(tab["yes", "yes"] / sum(tab["yes", ]), 3),
    P_HPPD_given_noPTSD = round(tab["no", "yes"]  / sum(tab["no", ]), 3),
    Comorbid_expected   = round(sum(tab["yes", ]) * sum(tab[, "yes"]) / n, 1),
    Fisher_OR = round(unname(fe$estimate), 2),
    Fisher_CI_low = round(fe$conf.int[1], 2), Fisher_CI_high = round(fe$conf.int[2], 2),
    Fisher_p = signif(fe$p.value, 3),
    Chisq_cc = round(unname(cs$statistic), 2), Chisq_cc_p = signif(cs$p.value, 3),
    Phi = round(sqrt(unname(cu$statistic) / n), 3),
    Min_expected_cell = round(min(cs$expected), 1))
}

# ---- Run ----------------------------------------------------------------------

base_cooc <- if (is.null(BASE_DIR_COOC)) normalizePath(file.path(script_dir_cooc(), "..", "03_output")) else normalizePath(BASE_DIR_COOC)
rows <- lapply(seq_len(nrow(DEFS)), function(i) {
  f <- summary_file(base_cooc, DEFS$PTSD[i], DEFS$HPPD[i])
  cbind(DEFS[i, ], cooccurrence_tests(groups_from_summary(f)),
        Source = sub(paste0("^", normalizePath(base_cooc, winslash = "/"), "/?"), "",
                     normalizePath(f, winslash = "/")))
})
cooc <- do.call(rbind, rows)
stopifnot("all definitions must use the same sample" = length(unique(cooc$N)) == 1)

out_file <- file.path(base_cooc, "Cooccurrence_AllDefinitions.csv")
write.csv(cooc, out_file, row.names = FALSE)
cat("\nPTSD-HPPD co-occurrence under each case definition (Fisher: conditional ML OR):\n")
print(cooc[, c("Letter", "PTSD", "HPPD", "Comorbid", "Comorbid_expected",
               "Fisher_OR", "Fisher_CI_low", "Fisher_CI_high", "Fisher_p",
               "Chisq_cc", "Chisq_cc_p", "Phi")], row.names = FALSE)
cat("\nSaved to:", out_file, "\n")
