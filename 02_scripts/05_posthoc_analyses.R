# =============================================================================
# 05_posthoc_analyses.R
# Post hoc and descriptive analyses reported in the Results and in the
# response to the reviewers
#   (1) participants with perceptual phenomena who did / did not screen
#       positive for HPPD, and participants without phenomena: age, PTSD,
#       PCL-5 sum (Welch t, Fisher's exact test, Cohen's d)
#   (2) agreement of the primary PTSD operationalization with the DSM-5
#       symptom-count rule (Cohen's kappa, bootstrap CI)
#   (3) PTSD-HPPD co-occurrence (Fisher OR) under HPPD variants
#
# Usage: from 02_scripts/ (00_run_all.R does this) or with "Source" in RStudio.
# Reads 01_data/2003data_FROZEN.sav. Output: console and
# 03_output/PostHoc_Analyses.txt (aggregated results only).
# =============================================================================

suppressPackageStartupMessages(library(haven))

ROOT <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable() &&
            nzchar(rstudioapi::getSourceEditorContext()$path)) {
  normalizePath(file.path(dirname(rstudioapi::getSourceEditorContext()$path), ".."), winslash = "/")
} else normalizePath(file.path(getwd(), ".."), winslash = "/")
DATA_FILE <- file.path(ROOT, "01_data", "2003data_FROZEN.sav")
OUT_FILE  <- file.path(ROOT, "03_output", "PostHoc_Analyses.txt")
dir.create(dirname(OUT_FILE), showWarnings = FALSE)
sink(OUT_FILE, split = TRUE)

data <- zap_labels(read_sav(DATA_FILE))
for (v in names(data)) if (is.numeric(data[[v]])) data[[v]][data[[v]] == -9] <- NA
data <- data[!is.na(data$group_test), ]          # analysis sample (as in 02_main_analysis.R)
cat("N =", nrow(data), "| groups 0/1/2/3:", paste(table(data$group_test), collapse = "/"),
    "(expected 237 | 140/50/21/26)\n\n")

pcl_items  <- sprintf("pcl_%02d", 1:20)
hppd_items <- c("hppd_peripher", "hppd_color_flashes", "hppd_intense_colors", "hppd_lines",
                "hppd_afterimage", "hppd_halo", "hppd_micro", "hppd_macro", "hppd_other")
hppd_max <- suppressWarnings(apply(data[hppd_items], 1, max, na.rm = TRUE))
hppd_max[!is.finite(hppd_max)] <- NA
pcl_sum  <- rowSums(data[pcl_items], na.rm = TRUE)          # missing items counted as 0, as in the classification
ptsd     <- data$group_test %in% c(1, 3)
hppd     <- data$group_test %in% c(2, 3)
phen     <- hppd_max %in% 1:3
suffer   <- data$hppd_suffering %in% 2
attr_34  <- data$hppd_disease %in% c(3, 4)
attr_3   <- data$hppd_disease %in% 3

cohen_d <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  sp <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) / (length(x) + length(y) - 2))
  (mean(x) - mean(y)) / sp
}
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)
fisher_line <- function(a, b, label) {
  ft <- fisher.test(table(factor(a, c(TRUE, FALSE)), factor(b, c(TRUE, FALSE))))
  cat(sprintf("%-55s OR = %s [%s, %s], p = %s\n", label, f2(ft$estimate), f2(ft$conf.int[1]),
              f2(ft$conf.int[2]), formatC(ft$p.value, format = "f", digits = 3)))
}

# ---- (1) three-group comparison -------------------------------------------------
g <- ifelse(hppd, "A_HPPD", ifelse(phen, "B_phen_noHPPD", "C_none"))
cat("=== (1) Results: perceptual phenomena x HPPD ===\n")
print(table(g)); cat("\n")
for (pair in list(c("A_HPPD", "B_phen_noHPPD"), c("B_phen_noHPPD", "C_none"))) {
  s <- g %in% pair
  cat("--", pair[1], "vs", pair[2], "--\n")
  tt <- t.test(data$age[s] ~ factor(g[s], pair))
  cat(sprintf("Age: M = %s vs %s; Welch t(%s) = %s, p = %s, d = %s\n",
              f2(mean(data$age[g == pair[1]], na.rm = TRUE), 1), f2(mean(data$age[g == pair[2]], na.rm = TRUE), 1),
              f2(tt$parameter, 1), f2(tt$statistic), formatC(tt$p.value, format = "f", digits = 3),
              f2(abs(cohen_d(data$age[g == pair[1]], data$age[g == pair[2]])))))
  cat(sprintf("PTSD: %s%% vs %s%%\n", f2(100 * mean(ptsd[g == pair[1]]), 1), f2(100 * mean(ptsd[g == pair[2]]), 1)))
  fisher_line(ptsd[s], g[s] == pair[1], "PTSD (Fisher)")
  cat(sprintf("PCL-5 sum: M = %s vs %s, d = %s\n\n", f2(mean(pcl_sum[g == pair[1]]), 1),
              f2(mean(pcl_sum[g == pair[2]]), 1), f2(cohen_d(pcl_sum[g == pair[1]], pcl_sum[g == pair[2]]))))
}

# ---- (2) agreement primary vs DSM-5 symptom-count rule -----------------------------
n_ge2 <- function(items) rowSums(sapply(items, function(v) data[[v]] >= 2), na.rm = TRUE)
dsm5 <- n_ge2(pcl_items[1:5]) >= 1 & n_ge2(pcl_items[6:7]) >= 1 &
        n_ge2(pcl_items[8:14]) >= 2 & n_ge2(pcl_items[15:20]) >= 2 &
        (data$ptsd_duration > 4) %in% TRUE & (data$ptsd_suffering_general == 1) %in% TRUE
kappa2 <- function(a, b) { po <- mean(a == b); pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b)); (po - pe) / (1 - pe) }
set.seed(2026)
boot <- replicate(2000, { i <- sample(length(ptsd), replace = TRUE); kappa2(ptsd[i], dsm5[i]) })
cat("=== (2) Primary PTSD vs DSM-5 symptom-count rule (+ duration + distress) ===\n")
cat(sprintf("n PTSD primary = %d, DSM-5 count = %d; agreement = %s%%; kappa = %s, 95%% bootstrap CI [%s, %s]\n",
            sum(ptsd), sum(dsm5), f2(100 * mean(ptsd == dsm5), 1), f2(kappa2(ptsd, dsm5)),
            f2(quantile(boot, .025)), f2(quantile(boot, .975))))
cat("\n")

# ---- (3) co-occurrence under HPPD variants ------------------------------------------
cat("=== (3) PTSD (primary) x HPPD variants ===\n")
variants <- list(
  "Primary"                                              = hppd,
  "Strict"                                               = hppd_max %in% 2:3 & suffer & attr_3,
  "Any frequency, attribution 3/4, no distress"         = phen & attr_34,
  "Any frequency, regardless of attribution/distress"   = phen,
  ">5 times, regardless of attribution/distress"        = hppd_max %in% 2:3,
  ">5 times, attribution 3 only, no distress"           = hppd_max %in% 2:3 & attr_3,
  "Strict frequency only, with distress"                = hppd_max %in% 2:3 & suffer & attr_34,
  "Strict attribution only, with distress"              = phen & suffer & attr_3)
for (nm in names(variants)) {
  v <- variants[[nm]]
  fisher_line(v, ptsd, sprintf("%s  n = %d", nm, sum(v)))
}
cat("\n"); print(sessionInfo())
sink()
