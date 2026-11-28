# ==============================================================================
# 02_main_analysis.R
# Correlates of PTSD and HPPD following challenging psychedelic experiences:
# stability selection with elastic net, split-sample Firth estimation,
# FLIC prediction models and bootstrap optimism correction (primary analysis)
# Authors: Abdo Uyar, Julien P. Irmer
# ==============================================================================
#
# OVERVIEW
# --------
# Six outcome contrasts (M1-M6) are analysed with the same pipeline:
#   M1 any case vs. subclinical         M4 PTSD-only vs. subclinical
#   M2 PTSD (full sample)               M5 HPPD-only vs. subclinical
#   M3 HPPD (full sample)               M6 comorbid vs. subclinical
# 82 candidate variables (52 main effects + 30 motive x setting interactions).
#
# 1. Variable selection: stability selection (sections 11-13)
#    B_SPLITS = 1000 random splits into two halves (stratified by the outcome).
#    In each selection half the complete elastic-net path (alpha = 0.5, 500
#    lambda values, no cross-validation) is fitted and the first q variables
#    entering the path are selected. Selection frequency f = share of the 1000
#    halves in which a variable is selected.
#    Sources: Meinshausen & Buehlmann (2006, 2010); Shah & Samworth (2013);
#    Wallisch et al. (2021); Hofner, Boccuto & Goeker (2015).
#
# 2. Error bound
#    q from E(V) <= q^2 / ((2 pi_thr - 1) p) (Meinshausen & Buehlmann, 2010,
#    Theorem 1) with PFER = 2 (q = 9 for p = 82; primary) and PFER = 1 (q = 6;
#    sensitivity analysis). PFER = 2 lies within alpha <= PFER <= p * alpha
#    recommended by Hofner et al. (2015; alpha = .05, p * alpha = 4.10). The
#    bound is E(V) <= 1.98 for associations and <= 4.94 for associations and
#    candidates combined; candidates are therefore reported as hypotheses.
#
# 3. Reporting tiers (selection frequency f)
#    association   f >= 0.75 (PI_THR)
#    candidate     0.60 <= f < 0.75 (PI_CANDIDATE)
#    not stably selected  f < 0.60
#    The output additionally labels f <= q/p (9/82 = 11%) as "rarely selected"
#    (the average selection probability; Shah & Samworth, 2013, p. 65). In the
#    manuscript both lower tiers are reported together as "not stably
#    selected". ORs and confidence intervals are interpreted only for
#    associations and candidates.
#
# 4. Effect estimation: splitting and smoothing (section 12)
#    In every split, variable j is refitted with Firth logistic regression
#    together with the variables selected in the selection half, on the OTHER
#    half (main effects are added to every refit that contains an interaction).
#    Reported: smoothed OR = exp(mean of the 1000 refit coefficients), 95% CI
#    from the bias-corrected infinitesimal-jackknife (IJ) variance, the same
#    CI Bonferroni-adjusted over the reported variables, 2.5th/97.5th
#    percentile of the refits, sign consistency, multi-split p-value.
#    Sources: Heinze, Wallisch & Dunkler (2018, 2019); Fei & Li (2021);
#    Meinshausen, Meier & Buehlmann (2009); Dezeure et al. (2015);
#    Nelder (1977); Dunn (1961).
#
# 5. Prediction model (section 17)
#    Firth logistic regression with intercept correction (FLIC; Puhr et al.,
#    2017) on the full sample, containing the associations and the main effects
#    of selected interactions. The full-data Firth table is written for
#    transparency only; its CIs and p-values are conditional on a selection
#    made on the same data and are not reported.
#
# 6. Internal validation (section 19)
#    Harrell's bootstrap (B_BOOT = 200) repeating the WHOLE pipeline in every
#    resample (1000 splits, same q, FLIC): AUC, calibration slope,
#    calibration-in-the-large, scaled Brier score; SD and Monte Carlo SE of the
#    optimism; check of >= 100 events and non-events (Van Calster et al., 2016).
#    The selection frequencies of every resample are kept to describe the
#    bootstrap stability of the tiers.
#    Sources: Harrell, Lee & Mark (1996); Steyerberg et al. (2001, 2010);
#    Collins et al. (2015, TRIPOD 10b); Efron & Tibshirani (1993).
#
# 7. Further outputs
#    Lambdas implied by q (section 14), minimum detectable ORs at 80% power
#    (section 15; Supplementary Table S3), VIF and separation diagnostics of
#    the prediction models (sections 18, 22), sensitivity analyses for the
#    stability threshold (0.60 / 0.90; section 20) and PFER = 1 (section 21),
#    forest plots (section 24), Results_Overview.xlsx (section 26) and a
#    bundle of aggregated results without person-level data (section 27).
#
# Hierarchy of interaction terms: the elastic net treats each of the 30
# interaction terms as a separate candidate, so an interaction can be selected
# without its main effects (hierarchical lasso methods, e.g. Lim & Hastie,
# 2015, would need a custom implementation for 30 pre-specified terms).
# Hierarchy is therefore enforced at the estimation stage. Selection
# frequencies of interaction terms mean "the product term was selected".
#
# Usage: see README.md. Run from 03_output/ (00_run_all.R does this). With
# RUN_BOOTSTRAP = TRUE the run takes several hours; results do not depend on
# N_CORES (reproducible parallel random-number streams via doRNG).
#
# ==============================================================================
# References
# ==============================================================================
#  Bien, Taylor & Tibshirani (2013). A lasso for hierarchical interactions.
#    Annals of Statistics, 41, 1111-1141.
#  Collins, Reitsma, Altman & Moons (2015). Transparent reporting of a
#    multivariable prediction model for individual prognosis or diagnosis
#    (TRIPOD). BMJ, 350, g7594.
#  Dezeure, Buehlmann, Meier & Meinshausen (2015). High-dimensional inference:
#    confidence intervals, p-values and R-software hdi. Statistical Science,
#    30, 533-558.
#  Dinga et al. (2018). Predicting the naturalistic course of depression from a
#    wide range of clinical, psychological, and biological data: a machine
#    learning approach. Translational Psychiatry, 8, 241.
#  Dunn (1961). Multiple comparisons among means. JASA, 56, 52-64.
#  Efron & Tibshirani (1993). An introduction to the bootstrap. Chapman & Hall.
#  Fei & Li (2021). Estimation and inference for high dimensional generalized
#    linear models: A splitting and smoothing approach. JMLR, 22(58), 1-32.
#  Firth (1993). Bias reduction of maximum likelihood estimates. Biometrika,
#    80, 27-38.
#  Friedman, Hastie & Tibshirani (2010). Regularization paths for generalized
#    linear models via coordinate descent. J Stat Softw, 33(1), 1-22.
#  Harrell, Lee & Mark (1996). Multivariable prognostic models. Statistics in
#    Medicine, 15, 361-387.
#  Heinze & Schemper (2002). A solution to the problem of separation in
#    logistic regression. Statistics in Medicine, 21, 2409-2419.
#  Heinze, Wallisch & Dunkler (2018). Variable selection - A review and
#    recommendations for the practicing statistician. Biometrical Journal,
#    60, 431-449.
#  Heinze, Wallisch & Dunkler (2019). Authors' reply. Biometrical Journal, 61,
#    1598-1599.
#  Hofner, Boccuto & Goeker (2015). Controlling false discoveries in
#    high-dimensional situations: boosting with stability selection. BMC
#    Bioinformatics, 16, 144.
#  Hosmer & Lemeshow (2000). Applied logistic regression (2nd ed.). Wiley.
#  Hsieh, Bloch & Larsen (1998). A simple method of sample size calculation for
#    linear and logistic regression. Statistics in Medicine, 17, 1623-1634.
#  Koehler, Brown & Haneuse (2009). On the assessment of Monte Carlo error in
#    simulation-based statistical analyses. The American Statistician, 63,
#    155-162.
#  Lim & Hastie (2015). Learning interactions via hierarchical group-lasso
#    regularization. JCGS, 24, 627-654.
#  Meinshausen & Buehlmann (2006). High-dimensional graphs and variable
#    selection with the lasso. Annals of Statistics, 34, 1436-1462.
#  Meinshausen & Buehlmann (2010). Stability selection. JRSS-B, 72, 417-473.
#  Meinshausen, Meier & Buehlmann (2009). p-Values for high-dimensional
#    regression. JASA, 104, 1671-1681.
#  Nelder (1977). A reformulation of linear models. JRSS-A, 140, 48-77.
#  Puhr, Heinze, Nold, Lusa & Geroldinger (2017). Firth's logistic regression
#    with rare events: accurate effect estimates and predictions? Statistics
#    in Medicine, 36, 2302-2317.
#  Riley et al. (2020). Calculating the sample size required for developing a
#    clinical prediction model. BMJ, 368, m441.
#  Shah & Samworth (2013). Variable selection with error control: another look
#    at stability selection. JRSS-B, 75, 55-80.
#  Steyerberg et al. (2001). Internal validation of predictive models:
#    efficiency of some procedures for logistic regression analysis. Journal
#    of Clinical Epidemiology, 54, 774-781.
#  Steyerberg et al. (2010). Assessing the performance of prediction models.
#    Epidemiology, 21, 128-138.
#  Van Calster et al. (2016). A calibration hierarchy for risk models was
#    defined. Journal of Clinical Epidemiology, 74, 167-176.
#  van den Goorbergh et al. (2022). The harm of class imbalance corrections for
#    risk prediction models. JAMIA, 29, 1525-1534.
#  Wager, Hastie & Efron (2014). Confidence intervals for random forests: the
#    jackknife and the infinitesimal jackknife. JMLR, 15, 1625-1651.
#  Wallisch, Dunkler, Rauch, de Bin & Heinze (2021). Selection of variables for
#    multivariable models: Opportunities and limitations in quantifying model
#    stability by resampling. Statistics in Medicine, 40, 369-381.
#  Wasserstein, Schirm & Lazar (2019). Moving to a world beyond "p < 0.05".
#    The American Statistician, 73(sup1), 1-19.
# ==============================================================================

# Project structure: scripts in 02_scripts/, data in 01_data/, results in 03_output/.
# In RStudio, the working directory is set to 03_output/ (output folders are created there;
# data are read from ../01_data/). With Rscript, start in 03_output/ (00_run_all.R does this).
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  rstudioapi::documentPath() |> dirname() |> setwd()
  setwd(file.path("..", "03_output"))
}
set.seed(42)

#  CONFIGURATION FLAGS ----
SKIP_PLOTS <- FALSE  # Set to TRUE to avoid overwriting manually edited plots

# ==============================================================================
# SENSITIVITY ANALYSIS: ALTERNATIVE OUTCOME DEFINITIONS
# ==============================================================================
# PTSD_DEFINITION
#   "original"   : primary definition (PCL-5 > 32 + >= 1 item > 0 per cluster
#                  + duration > 1 month + distress/impairment) -> 76 cases
#   "dsm5_count" : DSM-5 symptom-count rule (items >= 2 "moderately";
#                  >= 1 B, >= 1 C, >= 2 D, >= 2 E) + duration + distress -> 69
#   "cutoff_only": PCL-5 > 32 + duration + distress (no cluster rule) -> 82
#   "dsm5_pure"  : DSM-5 symptom-count rule only (no duration, no distress;
#                  validated PCL-5 provisional-diagnosis rule)
#   "cutoff_pure": PCL-5 > 32 only (no cluster rule, no duration, no distress;
#                  validated PCL-5 provisional-diagnosis rule)
#
# HPPD_DEFINITION
#   "original"   : >= 1 symptom >= "rarely" + distress + attribution
#                  "psychedelics" or "I don't know" -> 47 cases
#   "strict"     : >= 1 symptom >= "more than 5 times" + distress
#                  + attribution "psychedelics" only -> 28 cases
#
# RUN_BOOTSTRAP
#   FALSE skips section 19 (optimism-corrected performance). All other
#   sections still run.
# B_BOOT
#   Bootstrap resamples of section 19; each resample repeats the whole
#   pipeline (1000 splits).
# N_CORES
#   Number of parallel workers. Results do not depend on N_CORES (doRNG makes
#   the random streams reproducible).
#
# Outputs: "Primary_final/" when both definitions are "original", otherwise
# "Sensitivity_PTSD-<def>_HPPD-<def>_final/". Each run writes a full log file
# and sessionInfo.txt to its output folder.
# ==============================================================================

DATA_FILE        <- "../01_data/2003data_FROZEN.sav"       # frozen analysis data file (see README.md)
PTSD_DEFINITION  <- "original"                  # primary definition
HPPD_DEFINITION  <- "original"                  # primary definition
RUN_BOOTSTRAP    <- TRUE                        # performance results are part of the primary analysis
B_BOOT           <- 200                         # bootstrap resamples ("e.g., 200 repetitions": Steyerberg et al., 2001)
N_CORES          <- max(1, parallel::detectCores() - 2)  # at least 1 worker
OUTPUT_SUFFIX    <- "_final"                    # suffix of the output folder

# stability selection
ALPHA_EN     <- 0.5    # elastic-net mixing parameter
NLAMBDA      <- 500    # lambda values on the EN path (finer than the glmnet default of 100, so that
                       # the selection stops close to exactly q predictors)
B_SPLITS     <- 1000   # independent random half splits (= 1000 selections + 1000 refits; B = O(n)
                       # refits for the IJ variance: Fei & Li, 2021, Sec. 4)
# error bound
PFER         <- 2      # primary: expected number of falsely selected associations <= 2
                       # (within alpha <= PFER <= m * alpha: Hofner et al., 2015, p. 15)
PFER_SENS    <- 1      # sensitivity analysis
# reporting tiers
PI_THR       <- 0.75   # association: selected in >= 75% of the half samples
PI_CANDIDATE <- 0.60   # candidate: 60% to < 75% (lower end of 0.6-0.9, Meinshausen & Buehlmann, 2010, p. 424)
# pre-specified sensitivity thresholds (same q as the primary analysis)
PI_THR_SENS  <- c(0.60, 0.90)
# estimation and p-values
GAMMA_MIN       <- 0.05   # lower bound of the quantile search for multi-split p-values
HIERARCHY_REFIT <- TRUE   # main effects of interaction terms in every refit (Nelder, 1977)
# events and non-events needed for precise calibration (Van Calster et al., 2016)
CAL_MIN_N    <- 100
# forest plots: tiers 1-2 + the top-k by selection frequency
FOREST_TOP_K <- 15
# outputs
RESULTS_WORKBOOK <- TRUE
SHARE_BUNDLE     <- TRUE

# Settings passed by Run_All_Analyses.R (batch mode) override the values above.
# In an interactive session RUN_OVERRIDE does not exist and nothing changes.
if (exists("RUN_OVERRIDE", envir = globalenv())) {
  for (nm in names(RUN_OVERRIDE)) assign(nm, RUN_OVERRIDE[[nm]])
  cat("Batch mode - settings overridden:",
      paste(names(RUN_OVERRIDE), unlist(RUN_OVERRIDE), sep = " = ", collapse = ", "), "\n")
}

stopifnot(PTSD_DEFINITION %in% c("original", "dsm5_count", "cutoff_only", "dsm5_pure", "cutoff_pure"),
          HPPD_DEFINITION %in% c("original", "strict"),
          PI_THR > 0.5, PI_THR < 1, PI_CANDIDATE > 0.5, PI_CANDIDATE < PI_THR,
          all(PI_THR_SENS > 0.5), all(PI_THR_SENS < 1), PFER > 0, PFER_SENS > 0)
OUTPUT_DIR <- if (PTSD_DEFINITION == "original" && HPPD_DEFINITION == "original") "Primary" else
  paste0("Sensitivity_PTSD-", PTSD_DEFINITION, "_HPPD-", HPPD_DEFINITION)
OUTPUT_DIR <- paste0(OUTPUT_DIR, OUTPUT_SUFFIX)

# 1. LOAD PACKAGES ----
required_packages <- c(
  "glmnet",      # Elastic net
  "logistf",     # Firth logistic regression (incl. FLIC; logistf >= 1.24)
  "dplyr",       # Data manipulation
  "tidyr",       # Data tidying
  "ggplot2",     # Visualization
  "caret",       # ML utilities
  "pROC",        # ROC curves
  "haven",       # Read SPSS .sav files
  "doParallel",  # Parallel backend
  "foreach",     # Parallel loops
  "doRNG",       # Reproducible parallel RNG
  "detectseparation",  # Separation diagnostics (section 22)
  "openxlsx"     # results workbook (section 26)
)
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}
stopifnot("logistf >= 1.24 is needed for flic()" = packageVersion("logistf") >= "1.24")
cat("All packages loaded successfully!\n\n")

# 2. LOAD DATA ----

data <- read_sav(DATA_FILE)   # frozen file was written by haven (UTF-8)
data <- zap_labels(data)

cat("Data file:", DATA_FILE, "| MD5:", tools::md5sum(DATA_FILE), "\n")

# 2b. ALTERNATIVE OUTCOME DEFINITIONS ----

req_vars <- c(sprintf("pcl_%02d", 1:20), "ptsd_duration", "ptsd_suffering_general",
              "hppd_peripher", "hppd_color_flashes", "hppd_intense_colors", "hppd_lines",
              "hppd_afterimage", "hppd_halo", "hppd_micro", "hppd_macro", "hppd_other",
              "hppd_suffering", "hppd_disease", "group_test")
missing_vars <- setdiff(req_vars, names(data))
if (length(missing_vars) > 0) stop("Missing variables: ", paste(missing_vars, collapse = ", "))

pcl_items <- sprintf("pcl_%02d", 1:20)
stopifnot(all(unlist(data[pcl_items]) %in% c(0:4, NA)))   # PCL-5 must be coded 0-4

# Count items rated >= 2 per cluster (missing items count as not endorsed)
n_ge2 <- function(items) rowSums(sapply(items, function(v) data[[v]] >= 2), na.rm = TRUE)
dsm_B <- n_ge2(sprintf("pcl_%02d", 1:5))   >= 1
dsm_C <- n_ge2(sprintf("pcl_%02d", 6:7))   >= 1
dsm_D <- n_ge2(sprintf("pcl_%02d", 8:14))  >= 2
dsm_E <- n_ge2(sprintf("pcl_%02d", 15:20)) >= 2
pcl_sum_r <- rowSums(data[pcl_items], na.rm = TRUE)

duration_ok <- (data$ptsd_duration > 4) %in% TRUE
distress_ok <- (data$ptsd_suffering_general == 1) %in% TRUE

ptsd_original    <- data$group_test %in% c(1, 3)
ptsd_dsm5_count  <- dsm_B & dsm_C & dsm_D & dsm_E & duration_ok & distress_ok
ptsd_cutoff_only <- (pcl_sum_r > 32) & duration_ok & distress_ok
# "Pure" PCL-5 scoring rules without the study-specific duration/distress criteria
ptsd_dsm5_pure   <- dsm_B & dsm_C & dsm_D & dsm_E
ptsd_cutoff_pure <- (pcl_sum_r > 32)

hppd_items <- c("hppd_peripher", "hppd_color_flashes", "hppd_intense_colors", "hppd_lines",
                "hppd_afterimage", "hppd_halo", "hppd_micro", "hppd_macro", "hppd_other")
hppd_max <- suppressWarnings(apply(data[hppd_items], 1, max, na.rm = TRUE))
hppd_original <- data$group_test %in% c(2, 3)
hppd_strict   <- (hppd_max >= 2) & (data$hppd_suffering == 2) %in% TRUE &
                 (data$hppd_disease == 3) %in% TRUE

# Participants without a valid original group (excluded from the primary analysis)
# stay excluded under every definition
valid_group <- !is.na(data$group_test)
ptsd_dsm5_count  <- ptsd_dsm5_count  & valid_group
ptsd_cutoff_only <- ptsd_cutoff_only & valid_group
ptsd_dsm5_pure   <- ptsd_dsm5_pure   & valid_group
ptsd_cutoff_pure <- ptsd_cutoff_pure & valid_group
hppd_strict      <- hppd_strict      & valid_group

ptsd_new <- switch(PTSD_DEFINITION, original = ptsd_original,
                   dsm5_count = ptsd_dsm5_count, cutoff_only = ptsd_cutoff_only,
                   dsm5_pure = ptsd_dsm5_pure, cutoff_pure = ptsd_cutoff_pure)
hppd_new <- switch(HPPD_DEFINITION, original = hppd_original, strict = hppd_strict)

# Reproduction check against the counts established in SPSS
# (no SPSS reference values exist for the two "pure" definitions -> NA, not checked)
expected <- c(ptsd_original = 76, ptsd_dsm5_count = 69, ptsd_cutoff_only = 82,
              ptsd_dsm5_pure = NA, ptsd_cutoff_pure = NA,
              hppd_original = 47, hppd_strict = 28)
observed <- c(ptsd_original = sum(ptsd_original), ptsd_dsm5_count = sum(ptsd_dsm5_count),
              ptsd_cutoff_only = sum(ptsd_cutoff_only), ptsd_dsm5_pure = sum(ptsd_dsm5_pure),
              ptsd_cutoff_pure = sum(ptsd_cutoff_pure), hppd_original = sum(hppd_original),
              hppd_strict = sum(hppd_strict))
cat("Case counts under each definition (observed vs. expected from SPSS):\n")
print(rbind(observed = observed, expected = expected))
if (any(observed != expected, na.rm = TRUE)) {
  warning("Case counts differ from SPSS values - check coding before interpreting results.")
}

data$group_test_original <- data$group_test
data$group_test <- ifelse(!valid_group, NA,
                   ifelse(ptsd_new & hppd_new, 3,
                   ifelse(hppd_new, 2,
                   ifelse(ptsd_new, 1, 0))))

cat("\nPTSD definition:", PTSD_DEFINITION, "| HPPD definition:", HPPD_DEFINITION, "\n")
cat("Reclassification (rows = original group, cols = new group; 0 = subclinical,",
    "1 = PTSD-only, 2 = HPPD-only, 3 = comorbid):\n")
print(table(original = data$group_test_original, new = data$group_test, useNA = "ifany"))

# All outputs go to a separate folder so primary results are not overwritten
dir.create(OUTPUT_DIR, showWarnings = FALSE)
setwd(OUTPUT_DIR)

# Log: all console output is also written to a time-stamped file; warnings are
# printed (and logged) as they occur
while (sink.number() > 0) sink()
log_file <- paste0("Analysis_Log_", format(Sys.time(), "%Y%m%d_%H%M"), ".txt")
sink(log_file, split = TRUE)
options(warn = 1)
invisible(try(globalCallingHandlers(warning = function(w)
  cat("WARNING:", conditionMessage(w), "\n")), silent = TRUE))
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
cat("Run started:", format(Sys.time()), "\n")
cat("Data file:", DATA_FILE, "| MD5:", tools::md5sum(file.path("..", DATA_FILE)), "\n")
cat("PTSD definition:", PTSD_DEFINITION, "| HPPD definition:", HPPD_DEFINITION, "\n")
# settings of the pipeline
cat("B_SPLITS:", B_SPLITS, "| PFER:", PFER, "(sensitivity:", PFER_SENS, ") | PI_THR:", PI_THR,
    "| PI_CANDIDATE:", PI_CANDIDATE, "| ALPHA_EN:", ALPHA_EN, "| NLAMBDA:", NLAMBDA, "\n")
cat("RUN_BOOTSTRAP:", RUN_BOOTSTRAP, "| B_BOOT:", B_BOOT, "| N_CORES:", N_CORES, "\n\n")
print(rbind(observed = observed, expected = expected))
print(table(original = data$group_test_original, new = data$group_test, useNA = "ifany"))
cat("\nOutputs will be written to:", getwd(), "\n\n")

cat("Data loaded. Total N =", nrow(data), "\n")
cat("Variables:", ncol(data), "\n\n")

# 3. CREATE OUTCOME VARIABLES ----

cat("Creating outcome variables...\n")

table(data$group_test, useNA = "ifany")

data$outcome_multi <- factor(
  data$group_test,
  levels = c(0, 1, 2, 3),
  labels = c("Subclinical", "PTSD", "HPPD", "Both")
)

data$outcome_any_clinical <- ifelse(data$group_test %in% c(1, 2, 3), 1, 0)
data$outcome_any_ptsd     <- ifelse(data$group_test %in% c(1, 3), 1, 0)
data$outcome_any_hppd     <- ifelse(data$group_test %in% c(2, 3), 1, 0)
data$outcome_ptsd_only    <- ifelse(data$group_test == 1, 1, 0)
data$outcome_hppd_only    <- ifelse(data$group_test == 2, 1, 0)
data$outcome_both         <- ifelse(data$group_test == 3, 1, 0)

cat("\nOutcome distributions:\n")
cat("  Subclinical:", sum(data$group_test == 0, na.rm = TRUE), "\n")
cat("  PTSD-only:",  sum(data$group_test == 1, na.rm = TRUE), "\n")
cat("  HPPD-only:",  sum(data$group_test == 2, na.rm = TRUE), "\n")
cat("  Both:",       sum(data$group_test == 3, na.rm = TRUE), "\n")
cat("  Any Clinical:", sum(data$outcome_any_clinical == 1, na.rm = TRUE), "\n")
cat("  Any PTSD:",     sum(data$outcome_any_ptsd == 1, na.rm = TRUE), "\n")
cat("  Any HPPD:",     sum(data$outcome_any_hppd == 1, na.rm = TRUE), "\n\n")

# 4. RECODE GROUP SIZE VARIABLE ----

cat("Recoding group size variable...\n")

data$group_size_cat <- case_when(
  data$setting_others_numb == -9 ~ NA_real_,
  data$setting_others_numb == 1  ~ 0,
  data$setting_others_numb %in% c(2, 3) ~ 1,
  data$setting_others_numb %in% c(4, 5) ~ 2,
  data$setting_others_numb %in% c(6, 7) ~ 3
)

data$group_small  <- ifelse(data$group_size_cat == 1, 1, 0)
data$group_medium <- ifelse(data$group_size_cat == 2, 1, 0)
data$group_large  <- ifelse(data$group_size_cat == 3, 1, 0)

cat("Group size categories created\n\n")

# 5. CREATE GENDER AND REGION DUMMIES ----

cat("Creating demographic dummy variables...\n")

# Gender in the frozen file is coded 1 = female (87), 2 = male (136), 3 and 4 = other
# reference = male.
stopifnot("gender must be coded 1-4" = all(data$gender %in% c(1, 2, 3, 4, NA)))
data$gender_0 <- ifelse(data$gender == 1, 1, 0)            # female
data$gender_2 <- ifelse(data$gender %in% c(3, 4), 1, 0)    # other
cat("Gender dummies: female =", sum(data$gender_0, na.rm = TRUE),
    "| other =", sum(data$gender_2, na.rm = TRUE), "| reference male =",
    sum(data$gender == 2, na.rm = TRUE), "\n")

# Binary predictors stored as 1/2 in the frozen file, recoded to 0/1 (1 = yes)
stopifnot(all(data$diagnosis_other %in% c(1, 2, NA)), all(data$subs_mix_all %in% c(1, 2, NA)))
data$diagnosis_other <- ifelse(data$diagnosis_other == 1, 1, 0)   # 1 = yes (138), 2 = no (99)
data$subs_mix_all    <- ifelse(data$subs_mix_all == 2, 1, 0)      # 2 = yes (110)
cat("Pre-existing diagnosis (yes) =", sum(data$diagnosis_other, na.rm = TRUE),
    "| polysubstance use (yes) =", sum(data$subs_mix_all, na.rm = TRUE), "\n")

data$region_2 <- ifelse(data$region == 2, 1, 0)
data$region_3 <- ifelse(data$region == 3, 1, 0)
data$region_4 <- ifelse(data$region == 4, 1, 0)
data$region_5 <- ifelse(data$region == 5, 1, 0)
data$region_6 <- ifelse(data$region == 6, 1, 0)

cat("Demographic dummies created\n\n")

# 6. STANDARDIZE CONTINUOUS VARIABLES ----
# The standardised variables created here are only used to determine the
# complete cases (missingness does not change by standardising). They are
# recomputed on the analysis sample in section 10.

cat("Standardizing continuous variables...\n")

continuous_vars <- c(
  "age", "subs_others_count", "ceq_mean",
  "apeq_ACE_mean", "apeq_AVE_mean", "apeq_Intro_mean", "apeq_inter_mean",
  "dose_exp", "strength_exp", "duration_exp", "before_use",
  "edu_casmin", "FAC1_1", "FAC2_1", "FAC3_1"
)

data[continuous_vars] <- lapply(data[continuous_vars], as.numeric)

for (var in continuous_vars) {
  if (var %in% names(data)) {
    data[[paste0(var, "_std")]] <- scale(data[[var]])[, 1]
  }
}

cat("Standardization complete\n\n")

# 7. CREATE INTERACTION TERMS ----
# provisional (see section 6); rebuilt on the analysis sample in section 10.

cat("Creating interaction terms...\n")

setting_vars    <- c("setting_quiet_nature", "setting_quiet_inside",
                     "setting_therapeutics", "setting_party",
                     "setting_retreat", "setting_ceremony", "setting_research")
factor_vars_std <- c("FAC1_1_std", "FAC2_1_std", "FAC3_1_std")
group_size_vars <- c("group_small", "group_medium", "group_large")

for (fac in factor_vars_std) {
  for (sett in setting_vars) {
    if (fac %in% names(data) && sett %in% names(data))
      data[[paste0(fac, "_x_", sett)]] <- data[[fac]] * data[[sett]]
  }
}

for (fac in factor_vars_std) {
  for (grp in group_size_vars) {
    if (fac %in% names(data) && grp %in% names(data))
      data[[paste0(fac, "_x_", grp)]] <- data[[fac]] * data[[grp]]
  }
}

cat("30 interaction terms created (21 Factor x Setting + 9 Factor x Group Size)\n\n")

# 8. DEFINE PREDICTOR SETS ----

continuous_predictors <- paste0(continuous_vars, "_std")

substance_predictors <- c(
  "subs_mix_all", "subs_LSD", "subs_Psilo", "subs_DMT", "subs_Aya",
  "subs_Mesc", "subs_5MeO", "subs_MDMA", "subs_2CB", "subs_Keta",
  "subs_Cannabis", "subs_Other", "other_subs_alc"
)

setting_predictors <- c(
  "setting_quiet_nature", "setting_quiet_inside", "setting_therapeutics",
  "setting_party", "setting_retreat", "setting_ceremony", "setting_research",
  "setting_tripsitter", "setting_tripsitter_fam_recoded_binary",
  "setting_trippsitter_drug_binary"
)

trauma_predictors <- c(
  "trauma_group_exp", "trauma_group_mem", "trauma_group_trauma"
)

demographic_dummies <- c(
  "gender_0", "gender_2",
  "region_2", "region_3", "region_4", "region_5", "region_6"
)

factor_setting_interactions <- c()
for (fac in factor_vars_std)
  for (sett in setting_vars)
    factor_setting_interactions <- c(factor_setting_interactions,
                                     paste0(fac, "_x_", sett))

factor_group_interactions <- c()
for (fac in factor_vars_std)
  for (grp in group_size_vars)
    factor_group_interactions <- c(factor_group_interactions,
                                   paste0(fac, "_x_", grp))

all_predictors <- c(
  continuous_predictors, demographic_dummies, substance_predictors,
  setting_predictors, group_size_vars, trauma_predictors,
  "diagnosis_other", factor_setting_interactions, factor_group_interactions
)

cat("Total predictors:", length(all_predictors), "\n\n")

available_predictors <- all_predictors[all_predictors %in% names(data)]
missing_predictors   <- all_predictors[!all_predictors %in% names(data)]

if (length(missing_predictors) > 0) {
  cat("WARNING: Missing predictors:\n")
  print(missing_predictors)
  cat("\n")
}

cat("Available predictors:", length(available_predictors), "\n\n")

# 9. PREPARE DATA - COMPLETE CASES ----

cat("Preparing data for elastic net...\n")

data_temp      <- data[!is.na(data$outcome_multi), ]
X              <- data_temp[, available_predictors]
complete_cases <- complete.cases(X)

cat("\nComplete case analysis:\n")
cat("  Total cases:", nrow(X), "\n")
cat("  Complete cases:", sum(complete_cases), "\n")
cat("  Cases removed:", sum(!complete_cases), "\n")
cat("  Percentage retained:",
    round(100 * sum(complete_cases) / nrow(X), 1), "%\n\n")

data_complete <- data_temp[complete_cases, ]
X_complete    <- X[complete_cases, ]
X_matrix      <- as.matrix(X_complete)

cat("Final dimensions: N =", nrow(X_matrix), ", P =", ncol(X_matrix), "\n\n")

# Safety check: data alignment
stopifnot(nrow(data_complete) == nrow(X_matrix))

# 10. STANDARDISE AND BUILD INTERACTIONS ON THE ANALYSIS SAMPLE ----
# ORs "per SD" refer to the analysed sample, and the factor scores entering the
# interaction terms are centred in the analysed sample. Standardisation does
# not use the outcome, so doing it once on the analysis sample does not leak
# outcome information; glmnet additionally standardises internally.

for (var in continuous_vars) {
  if (var %in% names(data_complete)) {
    data_complete[[paste0(var, "_std")]] <- scale(data_complete[[var]])[, 1]
  }
}
for (fac in factor_vars_std) {
  for (sett in setting_vars) {
    if (fac %in% names(data_complete) && sett %in% names(data_complete))
      data_complete[[paste0(fac, "_x_", sett)]] <- data_complete[[fac]] * data_complete[[sett]]
  }
  for (grp in group_size_vars) {
    if (fac %in% names(data_complete) && grp %in% names(data_complete))
      data_complete[[paste0(fac, "_x_", grp)]] <- data_complete[[fac]] * data_complete[[grp]]
  }
}
data_complete <- as.data.frame(data_complete)  # plain data.frame for model fitting
X_complete    <- data_complete[, available_predictors]
X_matrix      <- as.matrix(X_complete)
std_cols <- intersect(paste0(continuous_vars, "_std"), colnames(X_matrix))
stopifnot(nrow(data_complete) == nrow(X_matrix), !anyNA(X_matrix),
          all(abs(colMeans(X_matrix[, std_cols, drop = FALSE])) < 1e-8))
cat("Continuous predictors re-standardised and interactions rebuilt",
    "on the analysis sample (N =", nrow(X_matrix), ")\n\n")

# ==============================================================================
# 11. STABILITY SELECTION + SPLITTING & SMOOTHING: FUNCTIONS ----
# ==============================================================================
# Procedure per model:
#   repeat B_SPLITS times:
#     split the analysis sample at random into halves A and B (stratified by
#     the outcome)
#     1. SELECTION  : EN path (alpha = ALPHA_EN, no CV) on A;
#                     S = the first q predictors entering the path
#     2. ESTIMATION : on B, Firth regression of the outcome on j + S
#                     (+ main effects of interactions) for every candidate j;
#                     the coefficient of j is stored
#     3. P-VALUES   : on B, Firth regression on S; raw p-values of S
#                     multiplied by |S| (Bonferroni), all others set to 1
#   selection frequency of j = share of the B_SPLITS halves A selecting j
#   tier                     = assign_tier()
#   split-smoothed OR        = exp(mean of the stored coefficients of j)
#   IJ 95% CI                = exp(mean +/- 1.96 SE_IJ) (Fei & Li, 2021)
#   percentile interval      = exp(2.5th / 97.5th percentile of the refits)
#   multi-split p-value      = quantile aggregation (Meinshausen et al., 2009)
# ==============================================================================

#' Add the main effects of interaction terms to a set of predictors
#'
#' Interaction terms are named "<main1>_x_<main2>" (section 7). Refits that
#' contain an interaction also contain its main effects (marginality
#' principle); otherwise the product term mixes main and interaction effects.
#'
#' @param vars Character vector of predictor names.
#' @return Character vector: `vars` followed by the main effects of all
#'   interaction terms in `vars` that are not yet included (no duplicates).
#' @references Nelder, J. A. (1977). A reformulation of linear models. JRSS-A,
#'   140, 48-77.
add_main_effects <- function(vars) {
  ints <- grep("_x_", vars, value = TRUE, fixed = TRUE)
  if (length(ints) == 0) return(vars)
  unique(c(vars, unlist(strsplit(ints, "_x_", fixed = TRUE))))
}

#' Number of predictors selected per half sample (q) for a given PFER
#'
#' Largest integer q satisfying E(V) <= q^2 / ((2 * pi_thr - 1) * p). V counts
#' selected noise variables under the exchangeability assumption of
#' Meinshausen & Buehlmann (2010, Theorem 1); without it, V counts selected
#' predictors with selection probability <= q/p (Shah & Samworth, 2013).
#'
#' @param p Number of candidate predictors.
#' @param pfer Upper bound for E(V) (per-family error rate).
#' @param pi_thr Stability threshold in (0.5, 1).
#' @return Integer q >= 1.
#' @references Meinshausen & Buehlmann (2010), Theorem 1; Shah & Samworth (2013).
cpss_q <- function(p, pfer, pi_thr) {
  stopifnot(pi_thr > 0.5, pi_thr < 1)
  max(1L, as.integer(floor(sqrt(pfer * (2 * pi_thr - 1) * p))))
}

#' Upper bound for the expected number of falsely selected predictors
#'
#' @param q Number of predictors selected per half sample.
#' @param p Number of candidate predictors.
#' @param pi_thr Selection-frequency threshold in (0.5, 1).
#' @return Numeric bound q^2 / ((2 * pi_thr - 1) * p).
#' @references Meinshausen & Buehlmann (2010), Theorem 1.
pfer_bound <- function(q, p, pi_thr) q^2 / ((2 * pi_thr - 1) * p)

#' Reporting tier of a predictor
#'
#' @param freq Selection frequencies (share of half samples).
#' @param q Number of predictors selected per half sample.
#' @param p Number of candidate predictors.
#' @param pi_thr Association threshold (default PI_THR).
#' @param pi_cand Candidate threshold (default PI_CANDIDATE).
#' @return Character vector: "association" (freq >= pi_thr), "candidate"
#'   (pi_cand <= freq < pi_thr), "not stably selected" (q/p < freq < pi_cand)
#'   or "rarely selected" (freq <= q/p). q/p is the average selection
#'   probability over all p candidates (each half selects at most q of p); it
#'   is fixed by p, PFER and pi_thr and does not depend on the results.
#' @references Meinshausen & Buehlmann (2010, p. 424); Shah & Samworth (2013):
#'   L_theta = {k: p_k <= theta} (p. 58), theta = q/p as "a natural choice",
#'   i.e. below-average selection probability (Sec. 3.4.2, p. 65).
assign_tier <- function(freq, q, p, pi_thr = PI_THR, pi_cand = PI_CANDIDATE) {
  chance <- q / p
  ifelse(freq >= pi_thr, "association",
         ifelse(freq >= pi_cand, "candidate",
                ifelse(freq > chance, "not stably selected", "rarely selected")))
}

#' Stratified random split into two halves
#'
#' Rows with the same id (duplicates created by bootstrap resampling, section
#' 19) are always allocated to the same half, so that no person is in the
#' selection half and in the estimation half at the same time.
#'
#' @param ids Unit identifier per row.
#' @param strata Stratum per row (the binary outcome).
#' @return Logical vector per row: TRUE = half A, FALSE = half B.
#' @references Shah & Samworth (2013), Sec. 4.2 (stratified subsampling);
#'   Fei & Li (2021), Sec. 6 (equal halves).
split_halves <- function(ids, strata) {
  uid  <- unique(ids)
  st_u <- strata[match(uid, ids)]
  in_a <- logical(length(uid))
  for (s in unique(st_u)) {
    idx <- which(st_u == s)
    n_a <- floor(length(idx) / 2) + (length(idx) %% 2 == 1) * sample(0:1, 1)
    in_a[idx[sample.int(length(idx), n_a)]] <- TRUE
  }
  in_a[match(ids, uid)]
}

#' Select the first q predictors entering the elastic-net path
#'
#' Fits the complete logistic EN path without cross-validation and returns
#' the union of all active sets from lambda_max down to the smallest lambda at
#' which at most q predictors have entered (|S| <= q, so the PFER bound holds).
#'
#' @param x Numeric predictor matrix with column names.
#' @param y Binary outcome (0/1).
#' @param q Maximum number of selected predictors.
#' @param alpha Elastic-net mixing parameter.
#' @param nlambda Number of lambda values on the path.
#' @return Character vector of selected predictors (length <= q; may be empty)
#'   with attributes `lambda` (lambda at which the selection stops) and
#'   `lambda_max` (first lambda of the path); both NA if the path failed.
#' @references Meinshausen & Buehlmann (2010, p. 424 and rejoinder p. 471);
#'   Shah & Samworth (2013), Sec. 3.4.3; Friedman, Hastie & Tibshirani (2010).
select_first_q <- function(x, y, q, alpha, nlambda = 500) {
  fit <- tryCatch(suppressWarnings(
    glmnet::glmnet(x, y, family = "binomial", alpha = alpha, standardize = TRUE,
                   nlambda = nlambda)),
    error = function(e) NULL)
  none <- structure(character(0), lambda = NA_real_, lambda_max = NA_real_)
  if (is.null(fit)) return(none)
  active <- as.matrix(fit$beta) != 0                    # p x n_lambda
  ever   <- if (ncol(active) > 1) t(apply(active, 1, cummax)) > 0 else active
  k <- max(c(0L, which(colSums(ever) <= q)))
  if (k == 0L) return(none)
  structure(rownames(active)[ever[, k]],
            lambda = fit$lambda[k], lambda_max = fit$lambda[1])
}

#' Firth logistic refit on given predictors (estimation step)
#'
#' @param data Data frame (one half sample) with outcome and predictors.
#' @param outcome Name of the outcome column.
#' @param vars Predictor names.
#' @param pl Logical; profile penalized likelihood p-values (only where
#'   p-values are used).
#' @return List with `coef` and `p` (named, without intercept), or NULL if
#'   `vars` is empty or the model could not be fitted.
#' @references Firth (1993); Heinze & Schemper (2002).
refit_firth <- function(data, outcome, vars, pl = FALSE) {
  if (length(vars) == 0) return(NULL)
  f <- as.formula(paste(outcome, "~", paste(vars, collapse = " + ")))
  tryCatch(suppressWarnings({
    m  <- logistf::logistf(f, data = data, pl = pl,
                           control = logistf::logistf.control(maxit = 100))
    cf <- coef(m)
    pv <- setNames(as.numeric(m$prob), names(cf))
    list(coef = cf[-1], p = pv[-1])
  }), error = function(e) NULL)
}

#' Stability selection with splitting & smoothing (independent random splits)
#'
#' @param X Numeric predictor matrix (rows = analysis sample, named columns).
#' @param data Data frame with the outcome and all columns of X (same rows).
#' @param outcome Name of the binary outcome column.
#' @param q Number of predictors selected per half sample (see cpss_q()).
#' @param B_splits Number of independent random splits.
#' @param alpha Elastic-net mixing parameter.
#' @param ids Unit identifier per row (default: row number); needed when X
#'   contains duplicated persons (bootstrap samples, section 19).
#' @param refit Logical; FALSE = selection only (used inside the bootstrap).
#' @param hierarchy Logical; add main effects of interactions in all refits.
#' @param seed Integer seed for the random splits.
#' @param parallel Logical; distribute the splits over the registered foreach
#'   backend (doRNG streams, independent of the number of workers).
#' @param nlambda Number of lambda values on the EN path.
#' @return List with `sel` (B x p logical: selected in the selection half),
#'   `est` (B x p: coefficient of j refitted on the other half), `pval`
#'   (B x p: Bonferroni-adjusted per-split p-values, 1 = not selected), `freq`
#'   (selection frequency per predictor), `lambda` (data.frame per split:
#'   lambda at which the selection stopped, lambda_max, their ratio, number of
#'   selected predictors), `J` (B x n logical: persons in the refit half; NULL
#'   if refit = FALSE), `q`, `p`, `B_splits`.
#' @references Meinshausen & Buehlmann (2010); Shah & Samworth (2013); Fei & Li
#'   (2021), Algorithm 1; Meinshausen, Meier & Buehlmann (2009); Wallisch et
#'   al. (2021) for subsampling with m = n/2; Heinze et al. (2019).
run_cpss <- function(X, data, outcome, q, B_splits, alpha,
                     ids = seq_len(nrow(X)), refit = TRUE, hierarchy = TRUE,
                     seed = 1, parallel = TRUE, nlambda = NLAMBDA) {
  force(nlambda)   # evaluate on the calling process (workers see the value)
  y  <- data[[outcome]]
  vn <- colnames(X)
  p  <- length(vn)

  one_split <- function() {
    in_a <- split_halves(ids, y)
    S <- select_first_q(X[in_a, , drop = FALSE], y[in_a], q, alpha, nlambda = nlambda)
    out <- list(sel    = setNames(vn %in% S, vn),
                lambda = c(Lambda = attr(S, "lambda"), Lambda_max = attr(S, "lambda_max"),
                           N_selected = length(S)),
                est    = setNames(rep(NA_real_, p), vn),
                pval   = setNames(rep(1, p), vn),
                J      = if (refit) !in_a else NULL)
    if (!refit) return(out)
    d2 <- data[!in_a, , drop = FALSE]
    # model with the selected set: estimates for j in S + multi-split p-values
    if (length(S) > 0) {
      m_S <- refit_firth(d2, outcome, if (hierarchy) add_main_effects(S) else S, pl = TRUE)
      if (!is.null(m_S)) {
        out$est[S] <- m_S$coef[S]
        p_adj <- pmin(m_S$p[S] * length(S), 1)       # Bonferroni within split
        p_adj[is.na(p_adj)] <- 1
        out$pval[S] <- p_adj
      }
    }
    # every candidate not in S: refit j + S on the estimation half
    for (j in setdiff(vn, S)) {
      vars_j <- c(j, S)
      if (hierarchy) vars_j <- add_main_effects(vars_j)
      m_j <- refit_firth(d2, outcome, vars_j, pl = FALSE)
      if (!is.null(m_j)) out$est[j] <- m_j$coef[j]
    }
    out
  }

  if (parallel && foreach::getDoParWorkers() > 1) {
    res <- foreach::foreach(
      b = seq_len(B_splits),
      .packages = c("glmnet", "logistf"),
      .export = c("split_halves", "select_first_q", "refit_firth", "add_main_effects"),
      .options.RNG = seed
    ) %dorng% one_split()
  } else {
    set.seed(seed)
    res <- lapply(seq_len(B_splits), function(b) one_split())
  }

  sel <- do.call(rbind, lapply(res, `[[`, "sel"))
  lam <- do.call(rbind, lapply(res, `[[`, "lambda"))
  list(sel     = sel,
       lambda  = data.frame(Split        = seq_len(B_splits),
                            Lambda       = lam[, "Lambda"],
                            Lambda_max   = lam[, "Lambda_max"],
                            Lambda_ratio = lam[, "Lambda"] / lam[, "Lambda_max"],
                            N_selected   = lam[, "N_selected"]),
       est     = do.call(rbind, lapply(res, `[[`, "est")),
       J       = if (refit) do.call(rbind, lapply(res, `[[`, "J")) else NULL,
       pval    = do.call(rbind, lapply(res, `[[`, "pval")),
       freq    = colMeans(sel),
       q = q, p = p, B_splits = B_splits)
}

#' Aggregate multi-split p-values (Meinshausen, Meier & Buehlmann, 2009)
#'
#' P_j = min(1, (1 - log(gamma_min)) * min_gamma Q_j(gamma)) with
#' Q_j(gamma) = min(1, empirical gamma-quantile of P_j^(b) / gamma), searched
#' over gamma in (gamma_min, 1). Controls the family-wise error rate over all
#' candidates of one model (asymptotically, if the selection step retains the
#' relevant predictors).
#'
#' @param pmat Matrix (splits x predictors) of per-split p-values
#'   (Bonferroni-adjusted within split; 1 if not selected).
#' @param gamma_min Lower bound of the quantile search (default 0.05).
#' @return Named numeric vector of aggregated p-values.
#' @references Meinshausen, Meier & Buehlmann (2009), eqs. (2.2)-(2.3);
#'   Dezeure et al. (2015), Appendix A.1 and Sec. 3.1 (GLM version).
multisplit_pvalue <- function(pmat, gamma_min = 0.05) {
  pmat[is.na(pmat)] <- 1
  n_s    <- nrow(pmat)
  gammas <- seq(ceiling(gamma_min * n_s) / n_s, 1 - 1 / n_s, by = 1 / n_s)
  # type = 1: empirical (inverse ECDF) quantile, no interpolation
  Q <- sapply(gammas, function(g)
    pmin(1, apply(pmat, 2, stats::quantile, probs = g, type = 1, names = FALSE) / g))
  if (is.null(dim(Q))) Q <- matrix(Q, nrow = ncol(pmat))
  setNames(pmin(1, (1 - log(gamma_min)) * apply(Q, 1, min)), colnames(pmat))
}

#' Infinitesimal-jackknife variance of the split-smoothed estimates
#'
#' Bias-corrected IJ variance of beta_hat_j = mean_b(beta_tilde_j^b) over the
#' B refits. With n = analysis sample size, n1 = size of the refit half and
#' J_bi = 1 if person i is in the refit half of refit b:
#'   cov_ij = (1/B) sum_b (J_bi - J_.i) (beta_tilde_j^b - beta_hat_j)
#'   V_j    = n (n - 1) / (n - n1)^2 * sum_i cov_ij^2                (eq. 5)
#'   V_j^B  = V_j - (n / B^2) * n1 / (n - n1) * sum_b (beta_tilde_j^b - beta_hat_j)^2
#'                                                                   (eq. 6)
#' beta_hat_j +/- z sqrt(V_j^B) is the asymptotic CI of Fei & Li (Sec. 4). The
#' bias correction needs B = O(n) refits. Theory: ML refits and independent
#' random splits; here Firth refits are used. Refits that failed (NA) are
#' dropped for the predictor concerned.
#'
#' @param est Matrix (refits x predictors) of refit estimates (run_cpss()$est).
#' @param J Logical or 0/1 matrix (refits x persons) of refit-half indicators.
#' @param min_fits Minimum number of valid refits per predictor (default 20).
#' @return data.frame per predictor: SE_IJ (sqrt(V^B); NA if V^B <= 0), V_IJ,
#'   V_IJ_BC, Correction_Share (share of V_IJ removed by the bias correction;
#'   values near 1 = too few refits), B_used, Variable.
#' @references Fei & Li (2021), Sec. 4 and Algorithm 2; Wager, Hastie & Efron
#'   (2014).
ij_variance <- function(est, J, min_fits = 20) {
  J  <- J * 1                     # logical -> 0/1
  n  <- ncol(J)
  vn <- colnames(est)
  out <- lapply(vn, function(v) {
    ok <- !is.na(est[, v])
    B  <- sum(ok)
    if (B < min_fits) return(c(NA_real_, NA_real_, NA_real_, NA_real_, B))
    Jo <- J[ok, , drop = FALSE]
    ec <- est[ok, v] - mean(est[ok, v])
    Jc <- sweep(Jo, 2, colMeans(Jo))
    cov_i <- drop(crossprod(Jc, ec)) / B                 # n-vector of cov_ij
    n1 <- mean(rowSums(Jo))                              # size of the refit half
    V  <- n * (n - 1) / (n - n1)^2 * sum(cov_i^2)        # eq. (5)
    corr <- (n / B^2) * (n1 / (n - n1)) * sum(ec^2)      # bias correction, eq. (6)
    VB <- V - corr
    c(if (VB > 0) sqrt(VB) else NA_real_, V, VB, if (V > 0) corr / V else NA_real_, B)
  })
  out <- as.data.frame(do.call(rbind, out))
  names(out) <- c("SE_IJ", "V_IJ", "V_IJ_BC", "Correction_Share", "B_used")
  out$Variable <- vn
  out
}

#' Summarise stability selection / splitting & smoothing per predictor
#'
#' @param res Output of run_cpss().
#' @param pi_thr Association threshold.
#' @param pi_cand Candidate threshold.
#' @param gamma_min Lower bound for the multi-split quantile search.
#' @return data.frame, one row per candidate predictor, sorted by selection
#'   frequency: Selection_Freq, Tier (assign_tier()), Stable (= association),
#'   Chance_Level (q/p), Scale ("OR"), Estimate (split-smoothed OR),
#'   Lower_P2.5 / Upper_P97.5 (percentile interval over the refits),
#'   Lower_IJ95 / Upper_IJ95 (95% CI from the bias-corrected IJ variance; NA if
#'   the corrected variance is <= 0), SE_IJ (log-OR scale),
#'   IJ_Correction_Share, Lower_IJ_Bonf / Upper_IJ_Bonf / Bonf_m (IJ CI at
#'   level 1 - 0.05 / m for the m reported predictors = tiers 1-2, so that
#'   all reported intervals hold jointly with probability >= 95%; Dunn, 1961),
#'   Sign_Consistency (share of refits with the sign of the smoothed
#'   estimate), N_Fits, p_MultiSplit (FWER-adjusted).
#' @references Fei & Li (2021); Wasserstein, Schirm & Lazar (2019) for
#'   reporting selection frequencies as continuous values.
summarise_cpss <- function(res, pi_thr = PI_THR, pi_cand = PI_CANDIDATE,
                           gamma_min = GAMMA_MIN) {
  est <- res$est
  vn  <- colnames(est)
  smooth <- colMeans(est, na.rm = TRUE)
  q_lo   <- apply(est, 2, function(e) stats::quantile(e, 0.025, na.rm = TRUE, names = FALSE))
  q_hi   <- apply(est, 2, function(e) stats::quantile(e, 0.975, na.rm = TRUE, names = FALSE))
  ij <- if (is.null(res$J)) {
    data.frame(SE_IJ = rep(NA_real_, length(vn)), Correction_Share = NA_real_)
  } else ij_variance(est, res$J)
  z <- stats::qnorm(0.975)
  reported <- res$freq >= pi_cand
  m_bonf   <- sum(reported)
  z_bonf   <- if (m_bonf > 0) stats::qnorm(1 - 0.05 / (2 * m_bonf)) else NA_real_
  sign_c <- sapply(vn, function(v) {
    e <- est[!is.na(est[, v]), v]
    if (length(e) == 0) NA else mean(sign(e) == sign(smooth[v]))
  })
  out <- data.frame(
    Variable            = vn,
    Selection_Freq      = round(res$freq, 3),
    Tier                = assign_tier(res$freq, res$q, res$p, pi_thr, pi_cand),
    Stable              = res$freq >= pi_thr,
    Chance_Level        = round(res$q / res$p, 3),
    Scale               = "OR",
    Estimate            = exp(smooth),
    Lower_P2.5          = exp(q_lo),
    Upper_P97.5         = exp(q_hi),
    Lower_IJ95          = exp(smooth - z * ij$SE_IJ),
    Upper_IJ95          = exp(smooth + z * ij$SE_IJ),
    SE_IJ               = round(ij$SE_IJ, 4),
    IJ_Correction_Share = round(ij$Correction_Share, 3),
    Lower_IJ_Bonf       = ifelse(reported, exp(smooth - z_bonf * ij$SE_IJ), NA_real_),
    Upper_IJ_Bonf       = ifelse(reported, exp(smooth + z_bonf * ij$SE_IJ), NA_real_),
    Bonf_m              = m_bonf,
    Sign_Consistency    = round(sign_c, 3),
    N_Fits              = colSums(!is.na(est)),
    p_MultiSplit        = multisplit_pvalue(res$pval, gamma_min),
    row.names = NULL, stringsAsFactors = FALSE)
  out[order(-out$Selection_Freq, out$p_MultiSplit), ]
}

# ==============================================================================
# 12. RUN STABILITY SELECTION (6 MODELS) ----
# ==============================================================================

# Sub-samples for the exploratory contrasts
data_ptsd_only <- data_complete[data_complete$group_test %in% c(0, 1), ]
X_ptsd_only    <- X_matrix[data_complete$group_test %in% c(0, 1), ]
y_ptsd_only    <- data_ptsd_only$outcome_ptsd_only

data_hppd_only <- data_complete[data_complete$group_test %in% c(0, 2), ]
X_hppd_only    <- X_matrix[data_complete$group_test %in% c(0, 2), ]
y_hppd_only    <- data_hppd_only$outcome_hppd_only

data_both <- data_complete[data_complete$group_test %in% c(0, 3), ]
X_both    <- X_matrix[data_complete$group_test %in% c(0, 3), ]
y_both    <- data_both$outcome_both

model_configs <- list(
  any_clinical = list(k = 1, label = "Model 1: Any Clinical vs Subclinical",
                      file = "AnyClinical", data = data_complete, X = X_matrix,
                      outcome = "outcome_any_clinical"),
  any_ptsd     = list(k = 2, label = "Model 2: Any PTSD vs No PTSD",
                      file = "AnyPTSD", data = data_complete, X = X_matrix,
                      outcome = "outcome_any_ptsd"),
  any_hppd     = list(k = 3, label = "Model 3: Any HPPD vs No HPPD",
                      file = "AnyHPPD", data = data_complete, X = X_matrix,
                      outcome = "outcome_any_hppd"),
  ptsd_only    = list(k = 4, label = "Model 4: PTSD-only vs Subclinical (Exploratory)",
                      file = "PTSDonly", data = data_ptsd_only, X = X_ptsd_only,
                      outcome = "outcome_ptsd_only"),
  hppd_only    = list(k = 5, label = "Model 5: HPPD-only vs Subclinical (Exploratory)",
                      file = "HPPDonly", data = data_hppd_only, X = X_hppd_only,
                      outcome = "outcome_hppd_only"),
  both         = list(k = 6, label = "Model 6: Comorbid vs Subclinical (Exploratory)",
                      file = "Comorbid", data = data_both, X = X_both,
                      outcome = "outcome_both")
)

# Parallel backend for all resampling steps (sections 12, 19, 21)
cl <- makeCluster(N_CORES)
registerDoParallel(cl)
cat("Parallel workers:", foreach::getDoParWorkers(), "\n\n")

cat("\n", rep("=", 80), "\n", sep = "")
cat("STABILITY SELECTION + SPLITTING & SMOOTHING\n")
cat("PFER =", PFER, "| association >=", PI_THR, "| candidate >=", PI_CANDIDATE,
    "| B_SPLITS =", B_SPLITS, "| alpha =", ALPHA_EN, "\n")
cat(rep("=", 80), "\n\n", sep = "")

cpss_results   <- list()   # raw resampling results per model
cpss_tables    <- list()   # per-predictor summaries per model
stable_sets    <- list()   # associations per model
candidate_sets <- list()   # candidates per model
start_time <- Sys.time()

for (mn in names(model_configs)) {
  cfg <- model_configs[[mn]]
  y   <- cfg$data[[cfg$outcome]]
  q   <- cpss_q(ncol(cfg$X), PFER, PI_THR)

  cat(cfg$label, "\n")
  cat("  n =", length(y), "| cases =", sum(y == 1), "| p =", ncol(cfg$X), "| q =", q,
      "| chance level q/p =", round(q / ncol(cfg$X), 3),
      "| E(V) <=", round(pfer_bound(q, ncol(cfg$X), PI_THR), 2), "(associations),",
      round(pfer_bound(q, ncol(cfg$X), PI_CANDIDATE), 2), "(incl. candidates)",
      "| cases per half ~", floor(sum(y == 1) / 2), "\n")

  res <- run_cpss(cfg$X, cfg$data, cfg$outcome, q, B_SPLITS, ALPHA_EN,
                  hierarchy = HIERARCHY_REFIT, seed = 1000 * cfg$k + 1)
  tab <- summarise_cpss(res)
  cpss_results[[mn]]   <- res
  cpss_tables[[mn]]    <- tab
  stable_sets[[mn]]    <- tab$Variable[tab$Tier == "association"]
  candidate_sets[[mn]] <- tab$Variable[tab$Tier == "candidate"]

  f_out <- paste0("CPSS_", cfg$k, "_", cfg$file, ".csv")
  write.csv(tab, f_out, row.names = FALSE)
  cat("  Associations:", length(stable_sets[[mn]]),
      "| candidates:", length(candidate_sets[[mn]]), "\n")
  show <- tab[tab$Tier %in% c("association", "candidate") | seq_len(nrow(tab)) <= 5, ]
  for (r in seq_len(nrow(show))) {
    cat(sprintf("    %s %-45s sel = %3.0f%% | OR = %6.2f [%5.2f, %6.2f] (%5.2f, %6.2f) | sign = %3.0f%% | p_ms = %.3f\n",
                switch(show$Tier[r], association = "A", candidate = "C", " "),
                show$Variable[r], 100 * show$Selection_Freq[r], show$Estimate[r],
                show$Lower_IJ95[r], show$Upper_IJ95[r], show$Lower_P2.5[r],
                show$Upper_P97.5[r], 100 * show$Sign_Consistency[r], show$p_MultiSplit[r]))
  }
  cat("  (A = association, C = candidate; other rows = top-5 by selection frequency;",
      "[IJ 95% CI] (P2.5, P97.5)) ->", f_out, "\n")
  rep_tab <- tab[tab$Tier %in% c("association", "candidate"), , drop = FALSE]
  for (r in seq_len(nrow(rep_tab)))
    cat(sprintf("    Bonferroni IJ CI (m = %d, level %.1f%%): %-35s OR = %6.2f [%5.2f, %6.2f]\n",
                rep_tab$Bonf_m[r], 100 * (1 - 0.05 / rep_tab$Bonf_m[r]), rep_tab$Variable[r],
                rep_tab$Estimate[r], rep_tab$Lower_IJ_Bonf[r], rep_tab$Upper_IJ_Bonf[r]))
  # Monte Carlo check of the IJ variance: a large share removed by the bias
  # correction signals too few refits (Fei & Li, 2021, Sec. 4)
  cat("  IJ: median correction share =", round(stats::median(tab$IJ_Correction_Share, na.rm = TRUE), 2),
      "| predictors with V_IJ_BC <= 0:", sum(is.na(tab$SE_IJ)), "of", nrow(tab), "\n\n")
  if (isTRUE(stats::median(tab$IJ_Correction_Share, na.rm = TRUE) > 0.5) ||
      mean(is.na(tab$SE_IJ)) > 0.05)
    warning("IJ variance dominated by Monte Carlo noise for ", cfg$label,
            ": increase B_SPLITS (Fei & Li, 2021, Sec. 4: B = O(n) refits).", call. = FALSE)
}
end_time <- Sys.time()

# ==============================================================================
# 13. STABILITY SELECTION SUMMARY TABLE ----
# ==============================================================================

cpss_summary <- do.call(rbind, lapply(names(model_configs), function(mn) {
  cfg <- model_configs[[mn]]; res <- cpss_results[[mn]]
  y   <- cfg$data[[cfg$outcome]]
  data.frame(
    Model                  = cfg$label,
    N                      = length(y),
    N_cases                = sum(y == 1),
    Prevalence             = round(100 * mean(y == 1), 1),
    p                      = res$p,
    q                      = res$q,
    Chance_level           = round(res$q / res$p, 3),
    PFER_bound_association = round(pfer_bound(res$q, res$p, PI_THR), 2),
    PFER_bound_candidate   = round(pfer_bound(res$q, res$p, PI_CANDIDATE), 2),
    N_association          = length(stable_sets[[mn]]),
    N_candidate            = length(candidate_sets[[mn]]),
    Associations           = paste(stable_sets[[mn]], collapse = "; "),
    Candidates             = paste(candidate_sets[[mn]], collapse = "; "),
    N_MultiSplit_p05       = sum(cpss_tables[[mn]]$p_MultiSplit < 0.05))
}))
print(cpss_summary[, !names(cpss_summary) %in% c("Associations", "Candidates")], row.names = FALSE)
write.csv(cpss_summary, "CPSS_Summary.csv", row.names = FALSE)
cat("\nStability selection runtime:", round(difftime(end_time, start_time, units = "mins"), 1), "min\n")
cat("Saved to: CPSS_Summary.csv and CPSS_<k>_<model>.csv\n\n")
save(cpss_results, cpss_tables, stable_sets, candidate_sets, cpss_summary,
     data_complete, X_matrix, file = "CPSS_Results.RData")

# ==============================================================================
# 14. LAMBDAS IMPLIED BY q IN THE SELECTION HALVES ----
# ==============================================================================
# In each selection half the EN path is followed down from lambda_max until q
# predictors have entered; that lambda is the penalty implicitly chosen for
# this half. Reported: distribution over halves, ratio to lambda_max, share of
# halves with fewer than q selected predictors (ties at one lambda step), and,
# as a descriptive reference only, lambda.min / lambda.1se of one stratified
# 10-fold CV on the full analysis sample (NOT used for selection).

#' Stratified fold ids for cross-validation
#'
#' @param y Binary outcome.
#' @param k Number of folds.
#' @return Integer vector of fold ids with (approximately) equal numbers of
#'   cases and non-cases per fold.
stratified_folds <- function(y, k = 10) {
  f <- integer(length(y))
  for (lv in unique(y)) {
    idx <- which(y == lv)
    f[idx] <- sample(rep(seq_len(k), length.out = length(idx)))
  }
  f
}

lambda_all <- do.call(rbind, lapply(names(model_configs), function(mn)
  cbind(Model = model_configs[[mn]]$label,
        q = cpss_results[[mn]]$q, cpss_results[[mn]]$lambda)))

lambda_summary <- do.call(rbind, lapply(names(model_configs), function(mn) {
  cfg <- model_configs[[mn]]
  lam <- cpss_results[[mn]]$lambda
  q   <- cpss_results[[mn]]$q
  set.seed(3000 + 10 * cfg$k + 1)
  yb <- cfg$data[[cfg$outcome]]
  cv <- tryCatch(suppressWarnings(glmnet::cv.glmnet(
    cfg$X, yb, family = "binomial",
    alpha = ALPHA_EN, type.measure = "deviance", foldid = stratified_folds(yb),
    nlambda = NLAMBDA)),
    error = function(e) NULL)
  l_min <- if (is.null(cv)) NA_real_ else cv$lambda.min
  l_1se <- if (is.null(cv)) NA_real_ else cv$lambda.1se
  data.frame(
    Model              = cfg$label,
    q                  = q,
    N_half_samples     = sum(!is.na(lam$Lambda)),
    Lambda_median      = signif(stats::median(lam$Lambda, na.rm = TRUE), 3),
    Lambda_P25         = signif(stats::quantile(lam$Lambda, 0.25, na.rm = TRUE, names = FALSE), 3),
    Lambda_P75         = signif(stats::quantile(lam$Lambda, 0.75, na.rm = TRUE, names = FALSE), 3),
    Lambda_min         = signif(min(lam$Lambda, na.rm = TRUE), 3),
    Lambda_max_obs     = signif(max(lam$Lambda, na.rm = TRUE), 3),
    Ratio_median       = round(stats::median(lam$Lambda_ratio, na.rm = TRUE), 3),
    Share_fewer_than_q = round(mean(lam$N_selected < q, na.rm = TRUE), 3),
    Mean_N_selected    = round(mean(lam$N_selected, na.rm = TRUE), 2),
    CV_lambda_min      = signif(l_min, 3),
    CV_lambda_1se      = signif(l_1se, 3),
    CV_nonzero_1se     = if (is.null(cv)) NA_integer_ else
      cv$nzero[which(cv$lambda == cv$lambda.1se)],
    Share_above_1se    = round(mean(lam$Lambda > l_1se, na.rm = TRUE), 3))
}))
print(lambda_summary[, c("Model", "q", "Lambda_median", "Lambda_P25",
                         "Lambda_P75", "Ratio_median", "Share_fewer_than_q",
                         "CV_lambda_1se", "Share_above_1se")], row.names = FALSE)
write.csv(lambda_all, "CPSS_Lambdas_All.csv", row.names = FALSE)
write.csv(lambda_summary, "CPSS_Lambdas_Summary.csv", row.names = FALSE)
cat("Saved to: CPSS_Lambdas_All.csv (one row per split) and CPSS_Lambdas_Summary.csv\n\n")

if (!SKIP_PLOTS) {
  ref_long <- rbind(
    data.frame(Model = lambda_summary$Model,
               Reference = "CV lambda.min (full sample)", Value = lambda_summary$CV_lambda_min),
    data.frame(Model = lambda_summary$Model,
               Reference = "CV lambda.1se (full sample)", Value = lambda_summary$CV_lambda_1se))
  p_lam <- ggplot(lambda_all[!is.na(lambda_all$Lambda), ], aes(x = Lambda, y = Model)) +
    geom_jitter(height = 0.15, width = 0, alpha = 0.5, size = 1.2) +
    geom_point(data = ref_long[!is.na(ref_long$Value), ],
               aes(x = Value, y = Model, shape = Reference), size = 3) +
    scale_shape_manual(values = c(4, 17)) +
    scale_x_log10() +
    labs(x = "Lambda at which q predictors had entered (log scale)", y = NULL,
         shape = NULL, title = "Implicitly chosen lambdas in the selection halves") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
  ggsave("CPSS_Lambdas.pdf", p_lam, width = 8, height = 5)
  cat("Saved to: CPSS_Lambdas.pdf\n\n")
}

# 15. POST-HOC SENSITIVITY: MINIMUM DETECTABLE OR ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("POST-HOC SENSITIVITY ANALYSIS: MINIMUM DETECTABLE ODDS RATIO\n")
cat(rep("=", 80), "\n\n", sep = "")

cat("NOTE: This analysis assumes a single binary predictor with 50%, 10%, or 1%\n")
cat("prevalence. In multivariable models with continuous and binary predictors,\n")
cat("actual detectable effects may differ. Results represent a rough guide.\n")
cat("See Hsieh, Bloch & Larsen (1998), Statistics in Medicine, 17, 1623-1634.\n\n")

min_detectable_or <- function(n_total, p_event, p_exposed = 0.5,
                              alpha = 0.05, power = 0.80) {
  z_alpha <- qnorm(1 - alpha / 2)
  z_beta  <- qnorm(power)
  for (or_val in seq(1.01, 15, by = 0.01)) {
    p1    <- p_event
    p2    <- (p1 * or_val) / (1 - p1 + p1 * or_val)
    p_bar <- p_exposed * p2 + (1 - p_exposed) * p1
    denom <- p_exposed * (1 - p_exposed)
    if (denom <= 0) next
    n_req <- ((z_alpha * sqrt(p_bar * (1 - p_bar) / denom) +
                 z_beta  * sqrt(p1 * (1 - p1) / (1 - p_exposed) +
                                  p2 * (1 - p2) / p_exposed))^2) / (p2 - p1)^2
    if (n_req <= n_total) return(round(or_val, 2))
  }
  return(">15")
}

model_info <- list(
  list(name = "1. Any Clinical",
       n = nrow(data_complete),
       n_event = sum(data_complete$outcome_any_clinical)),
  list(name = "2. Any PTSD",
       n = nrow(data_complete),
       n_event = sum(data_complete$outcome_any_ptsd)),
  list(name = "3. Any HPPD",
       n = nrow(data_complete),
       n_event = sum(data_complete$outcome_any_hppd)),
  list(name = "4. PTSD-only vs Subclinical",
       n = nrow(data_ptsd_only),
       n_event = sum(data_ptsd_only$outcome_ptsd_only)),
  list(name = "5. HPPD-only vs Subclinical",
       n = nrow(data_hppd_only),
       n_event = sum(data_hppd_only$outcome_hppd_only)),
  list(name = "6. Comorbid vs Subclinical",
       n = nrow(data_both),
       n_event = sum(data_both$outcome_both))
)

sensitivity_results <- data.frame()
for (m in model_info) {
  p_event <- m$n_event / m$n
  for (p_exp in c(0.50, 0.10, 0.01)) {
    sensitivity_results <- rbind(sensitivity_results, data.frame(
      Model               = m$name,
      N                   = m$n,
      N_Events            = m$n_event,
      Event_Rate          = round(p_event, 3),
      Predictor_Prevalence= paste0(p_exp * 100, "%"),
      Min_Detectable_OR   = min_detectable_or(m$n, p_event, p_exposed = p_exp)
    ))
  }
}

cat("Minimum detectable OR at 80% power, alpha = .05 (two-sided):\n\n")
print(sensitivity_results, row.names = FALSE)
write.csv(sensitivity_results, "Sensitivity_MinDetectableOR.csv", row.names = FALSE)
cat("\nSaved to: Sensitivity_MinDetectableOR.csv\n\n")

# 16. FIRTH REGRESSION FUNCTION ----
# run_firth() is only used for the full-data
# model on the associations (section 17). Its CIs and p-values are conditional
# on a selection made on the same data and are NOT reported.

cat(rep("=", 80), "\n", sep = "")
cat("FIRTH LOGISTIC REGRESSIONS\n")
cat(rep("=", 80), "\n\n", sep = "")

run_firth <- function(data, outcome_var, selected_vars, model_name, filename) {

  cat("\n", rep("-", 60), "\n", sep = "")
  cat(model_name, "\n")
  cat(rep("-", 60), "\n\n", sep = "")

  if (length(selected_vars) == 0) {
    cat("No variables selected by elastic net - skipping Firth regression\n\n")
    return(NULL)
  }

  formula_obj <- as.formula(paste(outcome_var, "~",
                                  paste(selected_vars, collapse = " + ")))

  cat("Fitting Firth logistic regression...\n")
  cat("N =", nrow(data), "\n")
  cat("Cases =", sum(data[[outcome_var]] == 1), "\n")
  cat("Controls =", sum(data[[outcome_var]] == 0), "\n")
  cat("Predictors =", length(selected_vars), "\n\n")

  firth_model <- logistf(formula = formula_obj, data = data,
                         control = logistf.control(maxit = 100))

  results <- data.frame(
    Variable  = names(coef(firth_model))[-1],
    Coefficient = coef(firth_model)[-1],
    SE        = sqrt(diag(vcov(firth_model)))[-1],
    OR        = exp(coef(firth_model)[-1]),
    OR_Lower  = exp(confint(firth_model)[, 1])[-1],
    OR_Upper  = exp(confint(firth_model)[, 2])[-1],
    p_value   = firth_model$prob[-1]
  )

  # BH correction per model
  results$p_adjusted_BH <- p.adjust(results$p_value, method = "BH")

  results$Sig <- ifelse(results$p_value < 0.001, "***",
                        ifelse(results$p_value < 0.01,  "**",
                               ifelse(results$p_value < 0.05,  "*", "")))

  results$Sig_BH <- ifelse(results$p_adjusted_BH < 0.05, "*", "")

  results$p_formatted    <- ifelse(results$p_value < 0.001, "< .001",
                                   sprintf("%.3f", results$p_value))
  results$p_BH_formatted <- ifelse(results$p_adjusted_BH < 0.001, "< .001",
                                   sprintf("%.3f", results$p_adjusted_BH))

  results <- results[order(results$p_value), ]

  write.csv(results, filename, row.names = FALSE)
  cat("Results saved to:", filename, "\n\n")

  # Print significant results (raw p < .05)
  sig_results <- results[results$p_value < 0.05,
                         c("Variable", "OR", "OR_Lower", "OR_Upper",
                           "p_formatted", "Sig", "p_BH_formatted", "Sig_BH")]

  if (nrow(sig_results) > 0) {
    cat("Significant predictors (raw p < .05):\n")
    print(sig_results, row.names = FALSE)
  } else {
    cat("No significant predictors at p < .05\n")
  }

  # Also flag BH-significant only
  bh_sig <- results[results$p_adjusted_BH < 0.05, ]
  cat("\nBH-corrected significant predictors (p_BH < .05):",
      nrow(bh_sig), "\n\n")

  return(firth_model)
}

# 17. PREDICTION MODEL: FLIC ON THE ASSOCIATIONS ----
# The full-data model on the associations (+ main effects of selected
# interactions) is the prediction model validated in section 19 and checked in
# sections 18 / 22. Reported effects are the split-smoothed ORs (section 12).

#' Firth logistic regression with intercept correction (FLIC)
#'
#' Firth's penalty also shrinks the intercept, so predicted probabilities are
#' biased towards 0.5. FLIC re-estimates the intercept by ML with the Firth
#' linear predictor as offset: slopes (ORs) are identical to Firth, and the
#' mean predicted probability equals the observed event rate. logistf() is
#' fitted first and logistf::flic() is applied to the fitted object (calling
#' flic() with a formula inside a function fails).
#'
#' @param data Data frame with outcome and predictors.
#' @param outcome Outcome column name.
#' @param vars Predictor names (may be empty: intercept-only prediction).
#' @return A `flic` object (logistf >= 1.24) or NULL if `vars` is empty.
#' @references Puhr, Heinze, Nold, Lusa & Geroldinger (2017).
fit_flic <- function(data, outcome, vars) {
  if (length(vars) == 0) return(NULL)
  f   <- as.formula(paste(outcome, "~", paste(vars, collapse = " + ")))
  fit <- suppressWarnings(logistf::logistf(f, data = data, pl = FALSE,
                                           control = logistf::logistf.control(maxit = 100)))
  suppressWarnings(logistf::flic(fit))
}

#' Predicted probabilities of a FLIC model
#'
#' @param fit Output of fit_flic() (NULL = intercept-only model).
#' @param newdata Data frame to predict for.
#' @param ybar Event rate of the development data (prediction of the
#'   intercept-only model).
#' @return Numeric vector of predicted probabilities.
predict_flic <- function(fit, newdata, ybar) {
  if (is.null(fit)) return(rep(ybar, nrow(newdata)))
  as.numeric(predict(fit, newdata = newdata, type = "response"))
}

pred_models <- list()
for (mn in names(model_configs)) {
  cfg  <- model_configs[[mn]]
  vars <- stable_sets[[mn]]
  if (HIERARCHY_REFIT) vars <- add_main_effects(vars)
  if (length(vars) == 0)
    cat(cfg$label, ": no association -> intercept-only prediction model",
        "(predicted risk = event rate", round(mean(cfg$data[[cfg$outcome]]), 3), ")\n")
  pred_models[[mn]] <- list(
    vars  = vars,
    firth = run_firth(cfg$data, cfg$outcome, vars,
                      paste0(toupper(cfg$label), " [full-data prediction model]"),
                      paste0("Firth_FullData_", cfg$k, "_", cfg$file, ".csv")),
    flic  = fit_flic(cfg$data, cfg$outcome, vars))
}

# 18. COLLINEARITY DIAGNOSTICS (VIF) ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("COLLINEARITY DIAGNOSTICS (VIF FOR FIRTH MODELS)\n")
cat(rep("=", 80), "\n\n", sep = "")

compute_vif_for_firth <- function(data, outcome_var, selected_vars, model_name) {

  if (length(selected_vars) < 2) {
    cat(model_name, ": <2 predictors, VIF not applicable\n\n")
    return(NULL)
  }

  cat("--- ", model_name, " ---\n", sep = "")

  vif_values <- numeric(length(selected_vars))
  names(vif_values) <- selected_vars

  for (j in seq_along(selected_vars)) {
    other_vars <- selected_vars[-j]
    if (length(other_vars) == 0) { vif_values[j] <- 1; next }
    tryCatch({
      vif_lm        <- lm(as.formula(paste(selected_vars[j], "~",
                                           paste(other_vars, collapse = " + "))),
                          data = data)
      r2            <- summary(vif_lm)$r.squared
      vif_values[j] <- 1 / (1 - r2)
    }, error = function(e) { vif_values[j] <<- NA })
  }

  vif_df <- data.frame(
    Variable  = names(vif_values),
    VIF       = round(vif_values, 2),
    Tolerance = round(1 / vif_values, 3),
    Flag      = ifelse(vif_values > 5, "HIGH (>5)",
                       ifelse(vif_values > 2.5, "moderate", "ok"))
  )
  vif_df <- vif_df[order(-vif_df$VIF), ]
  print(vif_df, row.names = FALSE)

  if (max(vif_values, na.rm = TRUE) > 5) {
    cat("  WARNING: VIF >5 detected.\n")
  } else {
    cat("  No concerning collinearity (all VIF < 5)\n")
  }

  # Flag structural collinearity from interactions
  has_interactions <- any(grepl("_x_", selected_vars))
  if (has_interactions && max(vif_values, na.rm = TRUE) > 2.5) {
    cat("  NOTE: This model contains interaction terms. Elevated VIF between\n")
    cat("        main effects and their interactions reflects structural\n")
    cat("        collinearity, which is expected and not problematic\n")
    cat("        (see Aiken & West, 1991).\n")
  }

  cat("\n")
  return(vif_df)
}

# VIF for the prediction models (associations) of all models
vif_results <- list()
for (mn in names(model_configs)) {
  cfg <- model_configs[[mn]]
  vif_results[[mn]] <- compute_vif_for_firth(cfg$data, cfg$outcome,
                                             pred_models[[mn]]$vars, cfg$label)
}
cat("VIF diagnostics complete.\n\n")

# ==============================================================================
# 19. OPTIMISM-CORRECTED PERFORMANCE: BOOTSTRAP OF THE WHOLE PIPELINE ----
# ==============================================================================
# Harrell's bootstrap:
#   apparent performance P_app : pipeline on the original data, evaluated there
#   for b = 1..B_BOOT          : draw a bootstrap sample, repeat the ENTIRE
#                                pipeline (stability selection with B_SPLITS
#                                splits and the same q -> FLIC on the
#                                associations), P_boot = performance on the
#                                bootstrap sample, P_orig = performance on the
#                                original data, optimism_b = P_boot - P_orig
#   corrected performance      : P_app - mean(optimism_b)
# Measures:
#   AUC               discrimination (rank based; unaffected by the intercept)
#   Calibration slope b in logit P(y = 1) = a + b * LP; b < 1 = predictions too
#                     extreme (overfitting); main calibration measure at
#                     internal validation (Van Calster et al., 2016)
#   CITL              calibration-in-the-large: intercept with LP as offset;
#                     0 by construction for FLIC on the development data, kept
#                     as a check (Van Calster et al., 2016)
#   Scaled Brier      1 - Brier / [ybar (1 - ybar)]
# FLIC is used because plain Firth biases predicted probabilities towards 0.5
# (Puhr et al., 2017). Internal validation of all model-building steps:
# TRIPOD item 10b (Collins et al., 2015).

#' Performance measures for a binary prediction
#'
#' @param y Observed outcome (0/1).
#' @param p Predicted probabilities.
#' @return Named numeric vector: AUC, Cal_Slope, CITL, Scaled_Brier
#'   (Cal_Slope = NA for constant predictions).
#' @references Steyerberg et al. (2010); Van Calster et al. (2016).
perf_metrics <- function(y, p) {
  p  <- pmin(pmax(p, 1e-8), 1 - 1e-8)
  lp <- qlogis(p)
  const <- length(unique(round(p, 10))) == 1
  auc <- if (const) 0.5 else as.numeric(pROC::auc(pROC::roc(y, p, quiet = TRUE,
                                                             direction = "<")))
  slope <- if (const) NA_real_ else
    unname(coef(suppressWarnings(glm(y ~ lp, family = binomial())))[2])
  citl  <- unname(coef(suppressWarnings(glm(y ~ 1, offset = lp, family = binomial())))[1])
  ybar  <- mean(y)
  sbrier <- 1 - mean((p - y)^2) / (ybar * (1 - ybar))
  c(AUC = auc, Cal_Slope = slope, CITL = citl, Scaled_Brier = sbrier)
}

#' Optimism-corrected performance of the stability selection -> FLIC pipeline
#'
#' @param cfg Model configuration (element of model_configs plus `mn`, the
#'   name of the model in model_configs).
#' @param B Number of bootstrap resamples.
#' @param seed Seed for the doRNG streams.
#' @return List: `table` (Measure, Apparent, Optimism, Optimism_SD,
#'   Optimism_MCSE = Optimism_SD / sqrt(number of valid resamples; Monte Carlo
#'   error of the mean optimism), Corrected), `stable_freq` (share of resamples
#'   in which each predictor is an association), `sel_freq` (matrix: valid
#'   resamples x candidates of the selection frequencies, input of
#'   summarise_boot_selection()), `n_valid`, `n_error`.
#' @references Harrell, Lee & Mark (1996); Steyerberg et al. (2001);
#'   Efron & Tibshirani (1993, Ch. 19).
bootstrap_pipeline <- function(cfg, B, seed) {
  X <- cfg$X
  d <- cfg$data
  y <- d[[cfg$outcome]]
  n <- nrow(X)
  q <- cpss_q(ncol(X), PFER, PI_THR)

  # apparent performance (pipeline on the original data = sections 12 + 17)
  S_app <- stable_sets[[cfg$mn]]
  if (HIERARCHY_REFIT) S_app <- add_main_effects(S_app)
  p_app <- predict_flic(fit_flic(d, cfg$outcome, S_app), d, mean(y))
  m_app <- perf_metrics(y, p_app)

  boot <- foreach::foreach(
    b = seq_len(B), .packages = c("glmnet", "logistf", "pROC"),
    .export = c("run_cpss", "split_halves", "select_first_q", "refit_firth",
                "add_main_effects", "fit_flic", "predict_flic", "perf_metrics",
                "PI_THR", "B_SPLITS", "ALPHA_EN", "HIERARCHY_REFIT", "NLAMBDA"),
    .errorhandling = "pass", .options.RNG = seed
  ) %dorng% {
    idx <- sample.int(n, n, replace = TRUE)
    yb  <- y[idx]
    if (length(unique(yb)) < 2) return(NULL)
    db  <- d[idx, , drop = FALSE]
    # whole pipeline on the bootstrap sample, selection only, with the same
    # number of splits as the primary analysis; duplicated persons stay in the
    # same half (ids = idx)
    res <- run_cpss(X[idx, , drop = FALSE], db, cfg$outcome, q, B_SPLITS, ALPHA_EN,
                    ids = idx, refit = FALSE, hierarchy = HIERARCHY_REFIT,
                    seed = sample.int(.Machine$integer.max, 1), parallel = FALSE)
    S <- names(res$freq)[res$freq >= PI_THR]
    if (HIERARCHY_REFIT) S <- add_main_effects(S)
    fit <- fit_flic(db, cfg$outcome, S)
    m_boot <- perf_metrics(yb, predict_flic(fit, db, mean(yb)))
    m_orig <- perf_metrics(y,  predict_flic(fit, d,  mean(yb)))
    list(opt = m_boot - m_orig, stable = names(res$freq)[res$freq >= PI_THR],
         freq = res$freq[colnames(X)])
  }

  ok  <- vapply(boot, function(r) is.list(r) && !inherits(r, "error"), logical(1))
  opt <- do.call(rbind, lapply(boot[ok], `[[`, "opt"))
  mean_opt <- colMeans(opt, na.rm = TRUE)
  sd_opt   <- apply(opt, 2, stats::sd, na.rm = TRUE)
  mcse_opt <- sd_opt / sqrt(colSums(!is.na(opt)))
  stab_freq <- sort(table(unlist(lapply(boot[ok], `[[`, "stable")))) / sum(ok)
  sel_freq <- do.call(rbind, lapply(boot[ok], function(r) as.numeric(r$freq)))
  if (!is.null(sel_freq)) colnames(sel_freq) <- colnames(X)
  list(table = data.frame(Measure  = names(m_app),
                          Apparent = round(m_app, 3),
                          Optimism = round(mean_opt, 3),
                          Optimism_SD = round(sd_opt, 3),
                          Optimism_MCSE = round(mcse_opt, 4),
                          Corrected = round(m_app - mean_opt, 3),
                          row.names = NULL),
       stable_freq = rev(stab_freq),
       sel_freq = sel_freq,
       n_valid = sum(ok), n_error = sum(!ok))
}

#' Bootstrap uncertainty of the selection frequencies
#'
#' Summarises, per candidate, the selection frequencies obtained when the
#' whole stability selection is rerun in each bootstrap resample. Reported:
#' mean and 5th / 95th percentile (90% resampling interval), and the share of
#' resamples in which the predictor reaches the association (pi_thr) or the
#' candidate (pi_cand) threshold. The 2.5th / 97.5th percentiles are computed
#' but not meant for reporting (B_BOOT = 200 leaves 5 resamples per tail;
#' percentile intervals need about 1000 resamples). These are resampling
#' intervals, not calibrated CIs: bootstrap samples contain duplicated persons,
#' and selection frequencies are estimated consistently only by subsampling.
#'
#' @param sel_freq Matrix (resamples x candidates) from bootstrap_pipeline().
#' @param sel_orig Named vector of the selection frequencies in the original
#'   data (section 12).
#' @param pi_thr,pi_cand Association and candidate thresholds.
#' @return data.frame with Variable, Sel_Original, Boot_Mean, Boot_P5,
#'   Boot_P95, Boot_P2.5_notreported, Boot_P97.5_notreported,
#'   Boot_Stable_Association, Boot_Stable_Candidate (share of resamples with
#'   frequency >= pi_cand), N_Boot; NULL if `sel_freq` is empty.
#' @references Efron & Tibshirani (1993); Wallisch et al. (2021).
summarise_boot_selection <- function(sel_freq, sel_orig, pi_thr = PI_THR,
                                     pi_cand = PI_CANDIDATE) {
  if (is.null(sel_freq) || !nrow(sel_freq)) return(NULL)
  qf <- function(pr) apply(sel_freq, 2, stats::quantile, probs = pr, names = FALSE)
  data.frame(Variable = colnames(sel_freq),
             Sel_Original = unname(sel_orig[colnames(sel_freq)]),
             Boot_Mean = round(colMeans(sel_freq), 3),
             Boot_P5   = round(qf(0.05), 3),
             Boot_P95  = round(qf(0.95), 3),
             Boot_P2.5_notreported  = round(qf(0.025), 3),
             Boot_P97.5_notreported = round(qf(0.975), 3),
             Boot_Stable_Association = round(colMeans(sel_freq >= pi_thr), 3),
             Boot_Stable_Candidate   = round(colMeans(sel_freq >= pi_cand), 3),
             N_Boot = nrow(sel_freq), row.names = NULL)
}

#' Sample-size check for calibration measures
#'
#' Van Calster et al. (2016) name at least 100 events and 100 non-events to
#' assess calibration intercept and slope precisely. Below that, the slope
#' (and CITL) are reported with this caveat; AUC and scaled Brier score are
#' unaffected by this rule.
#'
#' @param y Binary outcome (0/1) of the analysis sample.
#' @param min_n Minimum number of events and of non-events (default CAL_MIN_N).
#' @return data.frame with N, N_events, N_nonevents, Min_required,
#'   Meets_requirement and Events_missing (shortfall of the smaller class).
#' @references Van Calster et al. (2016).
check_calibration_n <- function(y, min_n = CAL_MIN_N) {
  n_ev  <- sum(y == 1)
  n_non <- sum(y == 0)
  data.frame(N = length(y), N_events = n_ev, N_nonevents = n_non,
             Min_required = min_n,
             Meets_requirement = n_ev >= min_n && n_non >= min_n,
             Events_missing = max(0, min_n - min(n_ev, n_non)))
}

calibration_check <- do.call(rbind, lapply(names(model_configs), function(mn) {
  cfg <- model_configs[[mn]]
  cbind(Model = cfg$label, check_calibration_n(cfg$data[[cfg$outcome]]))
}))
cat("\nSample size for calibration (Van Calster et al., 2016: >=", CAL_MIN_N,
    "events and non-events):\n")
print(calibration_check, row.names = FALSE)
if (!all(calibration_check$Meets_requirement)) {
  cat("  NOTE: calibration slope / CITL of the flagged models are imprecise;",
      "report them with this caveat (Van Calster et al., 2016).\n")
  warning(sum(!calibration_check$Meets_requirement), " of ", nrow(calibration_check),
          " models have fewer than ", CAL_MIN_N,
          " events or non-events (calibration measures imprecise).", call. = FALSE)
}
write.csv(calibration_check, "Calibration_SampleSize_Check.csv", row.names = FALSE)
cat("Saved to: Calibration_SampleSize_Check.csv\n\n")

if (RUN_BOOTSTRAP) {
  cat("\n", rep("=", 80), "\n", sep = "")
  cat("OPTIMISM-CORRECTED PERFORMANCE: BOOTSTRAP OF STABILITY SELECTION -> FLIC (B =",
      B_BOOT, ")\n")
  cat(rep("=", 80), "\n\n", sep = "")
  pipeline_results <- list()
  for (mn in names(model_configs)) {
    cfg <- c(model_configs[[mn]], mn = mn)
    t0  <- Sys.time()
    pr  <- bootstrap_pipeline(cfg, B_BOOT, seed = 5000 + 10 * cfg$k + 1)
    pr$runtime_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    pipeline_results[[mn]] <- pr
    cat(cfg$label, "| valid resamples:", pr$n_valid, "/", B_BOOT,
        "| runtime:", round(pr$runtime_min, 1), "min\n")
    print(pr$table, row.names = FALSE)
    cat("\n")
    saveRDS(pipeline_results, "pipeline_checkpoint.rds")
  }
  performance_table <- do.call(rbind, lapply(names(model_configs), function(mn) {
    tb <- pipeline_results[[mn]]$table
    cc <- calibration_check[calibration_check$Model == model_configs[[mn]]$label, ]
    no_assoc <- length(stable_sets[[mn]]) == 0
    data.frame(Model = model_configs[[mn]]$label,
               Measure = tb$Measure, Apparent = tb$Apparent,
               Optimism = tb$Optimism, Optimism_SD = tb$Optimism_SD,
               Optimism_MCSE = tb$Optimism_MCSE, Corrected = tb$Corrected,
               Calibration_N_ok = ifelse(tb$Measure %in% c("Cal_Slope", "CITL"),
                                         cc$Meets_requirement, NA),
               Note = if (no_assoc) paste("no association: intercept-only model;",
                                          "corrected values not interpretable") else "")
  }))
  write.csv(performance_table, "Performance_OptimismCorrected.csv", row.names = FALSE)
  cat("Saved to: Performance_OptimismCorrected.csv\n\n")
  # bootstrap uncertainty of the selection frequencies
  boot_selection <- do.call(rbind, lapply(names(model_configs), function(mn) {
    ct <- cpss_tables[[mn]]
    bs <- summarise_boot_selection(pipeline_results[[mn]]$sel_freq,
                                   stats::setNames(ct$Selection_Freq, ct$Variable))
    if (is.null(bs)) return(NULL)
    cbind(Model = model_configs[[mn]]$label, bs)
  }))
  write.csv(boot_selection, "Bootstrap_SelectionFreq.csv", row.names = FALSE)
  cat("Bootstrap stability of associations and candidates (share of", B_BOOT,
      "resamples reaching", PI_THR, "/", PI_CANDIDATE, "; 90% resampling interval):\n")
  print(boot_selection[boot_selection$Sel_Original >= PI_CANDIDATE,
                       c("Model", "Variable", "Sel_Original", "Boot_P5", "Boot_P95",
                         "Boot_Stable_Association", "Boot_Stable_Candidate")], row.names = FALSE)
  cat("Saved to: Bootstrap_SelectionFreq.csv\n\n")
} else {
  pipeline_results  <- list()
  performance_table <- data.frame()
  boot_selection    <- NULL
  cat("Section 19 skipped (RUN_BOOTSTRAP = FALSE): no performance results.\n\n")
}

# 20. SENSITIVITY: STABILITY THRESHOLD (0.60 / 0.90) ----
# Pre-specified. Same splits and same q as the primary analysis; only the
# threshold changes. Results "tend to be very similar" for pi_thr in 0.6-0.9
# (Meinshausen & Buehlmann, 2010, p. 424). 0.60 equals the candidate threshold.

cat("\n", rep("=", 80), "\n", sep = "")
cat("SENSITIVITY ANALYSIS: STABILITY THRESHOLD\n")
cat(rep("=", 80), "\n\n", sep = "")

threshold_sensitivity <- do.call(rbind, lapply(names(model_configs), function(mn) {
  res <- cpss_results[[mn]]
  primary <- stable_sets[[mn]]
  do.call(rbind, lapply(c(PI_THR, PI_THR_SENS), function(thr) {
    st <- names(res$freq)[res$freq >= thr]
    data.frame(Model = model_configs[[mn]]$label, pi_thr = thr,
               q = res$q, PFER_bound = round(pfer_bound(res$q, res$p, thr), 2),
               N_stable = length(st),
               Added_vs_primary   = paste(setdiff(st, primary), collapse = "; "),
               Removed_vs_primary = paste(setdiff(primary, st), collapse = "; "))
  }))
}))
print(threshold_sensitivity[, 1:5], row.names = FALSE)
write.csv(threshold_sensitivity, "Sensitivity_StabilityThreshold.csv", row.names = FALSE)
cat("\nSaved to: Sensitivity_StabilityThreshold.csv\n\n")

# 21. SENSITIVITY: ERROR BOUND PFER = 1, AND CENTRAL PREDICTOR TABLE ----
# Pre-specified. Same splits as the primary analysis (same seeds), same
# thresholds, but q from PFER_SENS (q = 6 for the 82 candidates): stricter
# error bound (E(V) <= 0.88 for associations). With refits, so that ORs and IJ
# CIs are available under both bounds.

cat(rep("=", 80), "\n", sep = "")
cat("SENSITIVITY ANALYSIS: ERROR BOUND PFER =", PFER_SENS, "\n")
cat(rep("=", 80), "\n\n", sep = "")

pfer_sens_results <- list()
pfer_sens_tables  <- list()
pfer_sensitivity <- do.call(rbind, lapply(names(model_configs), function(mn) {
  cfg <- model_configs[[mn]]
  q_s <- cpss_q(ncol(cfg$X), PFER_SENS, PI_THR)
  res <- run_cpss(cfg$X, cfg$data, cfg$outcome, q_s, B_SPLITS, ALPHA_EN,
                  hierarchy = HIERARCHY_REFIT, seed = 1000 * cfg$k + 1)  # same splits
  tab <- summarise_cpss(res)
  pfer_sens_results[[mn]] <<- res
  pfer_sens_tables[[mn]]  <<- tab
  write.csv(tab, paste0("CPSS_PFER", PFER_SENS, "_", cfg$k, "_", cfg$file, ".csv"),
            row.names = FALSE)
  assoc_s <- tab$Variable[tab$Tier == "association"]
  cand_s  <- tab$Variable[tab$Tier == "candidate"]
  data.frame(Model = cfg$label, PFER = PFER_SENS, q = q_s,
             PFER_bound_association = round(pfer_bound(q_s, ncol(cfg$X), PI_THR), 2),
             PFER_bound_candidate   = round(pfer_bound(q_s, ncol(cfg$X), PI_CANDIDATE), 2),
             N_association = length(assoc_s),
             N_association_primary = length(stable_sets[[mn]]),
             N_candidate = length(cand_s),
             N_candidate_primary = length(candidate_sets[[mn]]),
             Associations_added   = paste(setdiff(assoc_s, stable_sets[[mn]]), collapse = "; "),
             Associations_removed = paste(setdiff(stable_sets[[mn]], assoc_s), collapse = "; "))
}))
print(pfer_sensitivity[, 1:9], row.names = FALSE)
write.csv(pfer_sensitivity, paste0("Sensitivity_PFER", PFER_SENS, ".csv"), row.names = FALSE)
cat("\nSaved to: Sensitivity_PFER", PFER_SENS, ".csv and CPSS_PFER", PFER_SENS,
    "_*.csv\n\n", sep = "")

# CENTRAL PREDICTOR TABLE: one row per model x candidate with the
# primary tier, selection frequency, split-smoothed OR, IJ CIs, the tier under
# the PFER sensitivity analysis (marker) and the bootstrap stability. File: Predictor_Summary_Tiers.csv
# (main results table).
predictor_summary <- do.call(rbind, lapply(names(model_configs), function(mn) {
  t1 <- cpss_tables[[mn]]
  t2 <- pfer_sens_tables[[mn]]
  t2 <- t2[match(t1$Variable, t2$Variable), ]
  bs <- if (!is.null(boot_selection))
    boot_selection[boot_selection$Model == model_configs[[mn]]$label, ]
  bs <- if (!is.null(bs) && nrow(bs)) bs[match(t1$Variable, bs$Variable), ] else NULL
  data.frame(Model = model_configs[[mn]]$label, Variable = t1$Variable,
             Scale = t1$Scale, Tier = t1$Tier,
             Selection_Freq = t1$Selection_Freq, Chance_Level = t1$Chance_Level,
             Estimate = round(t1$Estimate, 3),
             Lower_IJ95 = round(t1$Lower_IJ95, 3), Upper_IJ95 = round(t1$Upper_IJ95, 3),
             Lower_IJ_Bonf = round(t1$Lower_IJ_Bonf, 3), Upper_IJ_Bonf = round(t1$Upper_IJ_Bonf, 3),
             Lower_P2.5 = round(t1$Lower_P2.5, 3), Upper_P97.5 = round(t1$Upper_P97.5, 3),
             Sign_Consistency = t1$Sign_Consistency, p_MultiSplit = t1$p_MultiSplit,
             Tier_Sens = t2$Tier, Selection_Freq_Sens = t2$Selection_Freq,
             Estimate_Sens = round(t2$Estimate, 3),
             Lower_IJ95_Sens = round(t2$Lower_IJ95, 3), Upper_IJ95_Sens = round(t2$Upper_IJ95, 3),
             Boot_Stable_Association = if (is.null(bs)) NA else bs$Boot_Stable_Association,
             Boot_Stable_Candidate   = if (is.null(bs)) NA else bs$Boot_Stable_Candidate,
             Boot_P5  = if (is.null(bs)) NA else bs$Boot_P5,
             Boot_P95 = if (is.null(bs)) NA else bs$Boot_P95,
             row.names = NULL, stringsAsFactors = FALSE)
}))
tier_levels <- c("association", "candidate", "not stably selected", "rarely selected")
predictor_summary <- predictor_summary[order(predictor_summary$Model,
  match(predictor_summary$Tier, tier_levels), -predictor_summary$Selection_Freq), ]
write.csv(predictor_summary, "Predictor_Summary_Tiers.csv", row.names = FALSE)
cat("Associations (>=", PI_THR, ") and candidates (>=", PI_CANDIDATE, "), q from PFER =", PFER,
    "; tier under PFER =", PFER_SENS, "in column Tier_Sens:\n")
print(predictor_summary[predictor_summary$Tier %in% c("association", "candidate"),
                        c("Model", "Variable", "Tier", "Selection_Freq", "Estimate",
                          "Lower_IJ95", "Upper_IJ95", "Tier_Sens", "Selection_Freq_Sens",
                          "Boot_Stable_Association", "Boot_Stable_Candidate")],
      row.names = FALSE)
cat("\nSaved to: Predictor_Summary_Tiers.csv\n\n")

# 22. SEPARATION DIAGNOSTICS ----

check_separation <- function(data, outcome_var, selected_vars, model_name) {
  if (length(selected_vars) == 0) {
    return(data.frame(Model = model_name, N_vars = 0, Separation = NA,
                      Infinite_terms = "no variables selected"))
  }
  f   <- as.formula(paste(outcome_var, "~", paste(selected_vars, collapse = " + ")))
  sep <- glm(f, data = data, family = binomial(), method = "detect_separation")
  inf <- names(coef(sep))[is.infinite(coef(sep))]
  data.frame(Model = model_name, N_vars = length(selected_vars),
             Separation = sep$outcome,
             Infinite_terms = if (length(inf)) paste(inf, collapse = ", ") else "none")
}

# separation diagnostics for the prediction models (associations)
sep_results <- do.call(rbind, lapply(names(model_configs), function(mn) {
  cfg <- model_configs[[mn]]
  check_separation(cfg$data, cfg$outcome, pred_models[[mn]]$vars, paste0("M", cfg$k))
}))
print(sep_results, row.names = FALSE)
write.csv(sep_results, "Separation_Diagnostics.csv", row.names = FALSE)

stopCluster(cl)
registerDoSEQ()

# 23. SAVE ALL RESULTS ----
save(data_complete, X_matrix, model_configs,
     cpss_results, cpss_tables, stable_sets, candidate_sets, cpss_summary,
     pred_models, sensitivity_results, vif_results, sep_results,
     pipeline_results, performance_table, boot_selection, calibration_check,
     threshold_sensitivity, lambda_all, lambda_summary,
     pfer_sens_results, pfer_sens_tables, pfer_sensitivity, predictor_summary,
     file = "Full_Analysis_Results.RData")
cat("All results saved to: Full_Analysis_Results.RData\n\n")

# 24. FOREST PLOTS - APA 7TH EDITION ----

if (!SKIP_PLOTS) {

  cat("\n", rep("=", 80), "\n", sep = "")
  cat("FOREST PLOTS - APA STYLE\n")
  cat(rep("=", 80), "\n\n", sep = "")

  # Install/load ggtext for bold markdown labels
  if (!require("ggtext", character.only = TRUE)) {
    install.packages("ggtext", dependencies = TRUE)
    library(ggtext)
  }

  variable_labels <- c(
    age_std                              = "Age",
    edu_casmin_std                       = "Education level",
    diagnosis_other                      = "Pre-existing diagnosis",
    gender_0                             = "Gender: Female",
    gender_2                             = "Gender: Other",
    region_2                             = "Region: Northern Europe",
    region_3                             = "Region: Northern America",
    region_4                             = "Region: Southern Europe",
    region_5                             = "Region: Australia/NZ",
    region_6                             = "Region: Other",
    subs_5MeO                            = "5-MeO-DMT",
    subs_LSD                             = "LSD",
    subs_Psilo                           = "Psilocybin",
    subs_DMT                             = "DMT (N,N-DMT)",
    subs_Aya                             = "Ayahuasca",
    subs_Mesc                            = "Mescaline",
    subs_MDMA                            = "MDMA",
    subs_2CB                             = "2C-B",
    subs_Keta                            = "Ketamine",
    subs_Cannabis                        = "Cannabis",
    subs_Other                           = "Other psychedelics",
    subs_mix_all                         = "Polysubstance use",
    other_subs_alc                       = "Alcohol co-use",
    subs_others_count_std                = "Number of co-used substances",
    ceq_mean_std                         = "Challenging experiences (CEQ)",
    dose_exp_std                         = "Subjective dose",
    strength_exp_std                     = "Subjective intensity",
    duration_exp_std                     = "Duration (hours)",
    before_use_std                       = "Prior psychedelic experience",
    apeq_ACE_mean_std                    = "Acceptance-related experiences (APEQ-ACE)",
    apeq_AVE_mean_std                    = "Avoidance-related experiences (APEQ-AVE)",
    apeq_Intro_mean_std                  = "Introspection (APEQ-Intro)",
    apeq_inter_mean_std                  = "Interaction (APEQ-Inter)",
    FAC1_1_std                           = "Hedonistic intention",
    FAC2_1_std                           = "Self-exploration intention",
    FAC3_1_std                           = "Escapist intention",
    trauma_group_exp                     = "Acute trauma: Drug effects",
    trauma_group_mem                     = "Acute trauma: Distressing memory",
    trauma_group_trauma                  = "Acute trauma: External threat",
    setting_quiet_nature                 = "Setting: Quiet nature",
    setting_quiet_inside                 = "Setting: Quiet indoors",
    setting_therapeutics                 = "Setting: Therapeutic",
    setting_party                        = "Setting: Party/festival",
    setting_retreat                      = "Setting: Retreat",
    setting_ceremony                     = "Setting: Ceremonial",
    setting_research                     = "Setting: Research/clinical",
    setting_tripsitter                   = "Trip-sitter present",
    setting_trippsitter_drug_binary      = "Trip-sitter intoxicated",
    setting_tripsitter_fam_recoded_binary= "Trip-sitter familiarity",
    group_small                          = "Group: Small (1\u20135 people)",
    group_medium                         = "Group: Medium (6\u201330 people)",
    group_large                          = "Group: Large (31+ people)",
    FAC1_1_std_x_setting_quiet_nature    = "Hedonistic \u00d7 Quiet nature",
    FAC1_1_std_x_setting_quiet_inside    = "Hedonistic \u00d7 Quiet indoors",
    FAC1_1_std_x_setting_therapeutics    = "Hedonistic \u00d7 Therapeutic",
    FAC1_1_std_x_setting_party           = "Hedonistic \u00d7 Party/festival",
    FAC1_1_std_x_setting_retreat         = "Hedonistic \u00d7 Retreat",
    FAC1_1_std_x_setting_ceremony        = "Hedonistic \u00d7 Ceremonial",
    FAC1_1_std_x_setting_research        = "Hedonistic \u00d7 Research",
    FAC1_1_std_x_group_small             = "Hedonistic \u00d7 Small group",
    FAC1_1_std_x_group_medium            = "Hedonistic \u00d7 Medium group",
    FAC1_1_std_x_group_large             = "Hedonistic \u00d7 Large group",
    FAC2_1_std_x_setting_quiet_nature    = "Self-exploration \u00d7 Quiet nature",
    FAC2_1_std_x_setting_quiet_inside    = "Self-exploration \u00d7 Quiet indoors",
    FAC2_1_std_x_setting_therapeutics    = "Self-exploration \u00d7 Therapeutic",
    FAC2_1_std_x_setting_party           = "Self-exploration \u00d7 Party/festival",
    FAC2_1_std_x_setting_retreat         = "Self-exploration \u00d7 Retreat",
    FAC2_1_std_x_setting_ceremony        = "Self-exploration \u00d7 Ceremonial",
    FAC2_1_std_x_setting_research        = "Self-exploration \u00d7 Research",
    FAC2_1_std_x_group_small             = "Self-exploration \u00d7 Small group",
    FAC2_1_std_x_group_medium            = "Self-exploration \u00d7 Medium group",
    FAC2_1_std_x_group_large             = "Self-exploration \u00d7 Large group",
    FAC3_1_std_x_setting_quiet_nature    = "Escapist \u00d7 Quiet nature",
    FAC3_1_std_x_setting_quiet_inside    = "Escapist \u00d7 Quiet indoors",
    FAC3_1_std_x_setting_therapeutics    = "Escapist \u00d7 Therapeutic",
    FAC3_1_std_x_setting_party           = "Escapist \u00d7 Party/festival",
    FAC3_1_std_x_setting_retreat         = "Escapist \u00d7 Retreat",
    FAC3_1_std_x_setting_ceremony        = "Escapist \u00d7 Ceremonial",
    FAC3_1_std_x_setting_research        = "Escapist \u00d7 Research",
    FAC3_1_std_x_group_small             = "Escapist \u00d7 Small group",
    FAC3_1_std_x_group_medium            = "Escapist \u00d7 Medium group",
    FAC3_1_std_x_group_large             = "Escapist \u00d7 Large group"
  )

  get_label <- function(v) {
    if (v %in% names(variable_labels)) variable_labels[[v]] else v
  }

  create_forest_plot <- function(results_file, title, output_file) {
    cat("Processing:", title, "\n")

    if (!file.exists(results_file)) {
      cat("  SKIPPING - file not found:", results_file, "\n\n")
      return(invisible(NULL))
    }

    df <- read.csv(results_file, stringsAsFactors = FALSE)
    if (nrow(df) == 0) {
      cat("  SKIPPING - no results in file\n\n")
      return(invisible(NULL))
    }

    cat("  Loaded", nrow(df), "variables\n")

    # input = stability selection table (section 12): OR = split-smoothed
    # Firth OR, thin interval = 2.5th-97.5th percentile of the refits, thick
    # interval = IJ 95% CI. Shown: associations, candidates and the
    # FOREST_TOP_K predictors with the highest selection frequency.
    df$OR       <- df$Estimate
    df$OR_Lower <- df$Lower_P2.5
    df$OR_Upper <- df$Upper_P97.5
    df$IJ_Lower <- df$Lower_IJ95
    df$IJ_Upper <- df$Upper_IJ95
    df <- df[!is.na(df$OR), ]
    df$is_assoc <- df$Tier == "association"
    df$is_cand  <- df$Tier == "candidate"
    df <- df[df$is_assoc | df$is_cand |
               rank(-df$Selection_Freq, ties.method = "first") <= FOREST_TOP_K, ]

    # --- Labels ---
    df$label <- sapply(df$Variable, get_label)

    # bold = association, italic = candidate
    df$label_fmt <- ifelse(df$is_assoc, paste0("**", df$label, "**"),
                           ifelse(df$is_cand, paste0("*", df$label, "*"), df$label))

    # --- Sort and assign y positions ---
    df <- df[order(df$OR, decreasing = TRUE), ]
    df$y <- seq(nrow(df), 1)

    # OR [IJ 95% CI] (percentile interval) and selection frequency; no
    # p-value stars (p-values after selection on the same data are not valid)
    df$or_label <- sprintf("%.2f [%s] (%.2f\u2013%.2f)  %3.0f%%", df$OR,
                           ifelse(is.na(df$IJ_Lower), "n/a",
                                  sprintf("%.2f\u2013%.2f", df$IJ_Lower, df$IJ_Upper)),
                           df$OR_Lower, df$OR_Upper, 100 * df$Selection_Freq)

    # --- Axis scaling ---
    all_breaks <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200)
    raw_min    <- min(c(df$OR_Lower, df$IJ_Lower), na.rm = TRUE)
    raw_max    <- max(c(df$OR_Upper, df$IJ_Upper), na.rm = TRUE)

    cand_min <- all_breaks[all_breaks <= raw_min * 0.95]
    x_min    <- if (length(cand_min) == 0) 0.01 else max(cand_min)
    cand_max <- all_breaks[all_breaks >= raw_max * 1.05]
    x_max    <- if (length(cand_max) == 0) 200 else min(cand_max)

    label_x <- x_max * 1.08
    y_top   <- max(df$y) + 1.2
    breaks  <- all_breaks[all_breaks >= x_min & all_breaks <= x_max]

    df <- df %>% mutate(
      lo_plot         = pmax(OR_Lower, x_min),
      hi_plot         = pmin(OR_Upper, x_max),
      or_plot         = pmin(pmax(OR, x_min), x_max),
      ij_lo_plot      = pmax(IJ_Lower, x_min),
      ij_hi_plot      = pmin(IJ_Upper, x_max),
      truncated_upper = OR_Upper > x_max,
      truncated_lower = OR_Lower < x_min
    )

    fig_h <- max(4.5, nrow(df) * 0.30 + 1.5)

    # --- Build plot ---
    p <- ggplot(df, aes(y = y)) +

      # Reference line at OR = 1
      geom_vline(xintercept = 1, linetype = "dashed",
                 color = "black", linewidth = 0.4) +

      # thick grey segment = IJ 95% CI; thin black segment = percentile
      # interval (grey vs. black and line width: no hue, colour-blind safe)
      geom_segment(data = df[!is.na(df$ij_lo_plot), ],
                   aes(x = ij_lo_plot, xend = ij_hi_plot, yend = y),
                   color = "grey65", linewidth = 2.2) +
      geom_segment(aes(x = lo_plot, xend = hi_plot, yend = y),
                   color = "black", linewidth = 0.4) +

      # Arrows for truncated upper CIs
      {if (any(df$truncated_upper))
        geom_segment(data = df[df$truncated_upper, ],
                     aes(x = x_max * 0.90, xend = x_max, y = y, yend = y),
                     arrow = arrow(length = unit(0.10, "cm"), type = "closed",
                                   ends = "last"),
                     color = "black", linewidth = 0.55)
      } +

      # Arrows for truncated lower CIs
      {if (any(df$truncated_lower))
        geom_segment(data = df[df$truncated_lower, ],
                     aes(x = x_min * 1.15, xend = x_min, y = y, yend = y),
                     arrow = arrow(length = unit(0.10, "cm"), type = "closed",
                                   ends = "last"),
                     color = "black", linewidth = 0.55)
      } +

      # Point estimates ( open point, visible on the thick segment)
      geom_point(aes(x = or_plot), shape = 21, size = 2.4, color = "black",
                 fill = "white", stroke = 0.8) +

      # OR labels on right side (bold = association, italic = candidate)
      ggtext::geom_richtext(
        aes(x = label_x, label = ifelse(is_assoc, paste0("<b>", or_label, "</b>"),
                                        ifelse(is_cand, paste0("<i>", or_label, "</i>"),
                                               or_label))),
        hjust = 0, size = 2.8, color = "black",
        family = "Times New Roman",
        fill = NA, label.color = NA, label.padding = unit(0, "pt")
      ) +

      # Axis scales
      scale_x_log10(breaks = breaks, labels = breaks,
                    expand = expansion(mult = c(0, 0.05))) +
      coord_cartesian(xlim = c(x_min, label_x * 3.0), clip = "off") +

      # Y-axis labels with markdown
      scale_y_continuous(breaks = df$y, labels = df$label_fmt,
                         limits = c(0.4, y_top), expand = c(0, 0)) +

      # Column headers
      annotate("text", x = x_min, y = y_top - 0.1,
               label = "Variable", hjust = 0, fontface = "bold",
               size = 3.2, family = "Times New Roman") +
      annotate("text", x = label_x, y = y_top - 0.1,
               label = "OR [95% CI IJ] (P2.5\u2013P97.5)  sel.", hjust = 0, fontface = "bold",
               size = 3.2, family = "Times New Roman") +
      annotate("segment", x = x_min, xend = label_x * 2.5,
               y = y_top - 0.55, yend = y_top - 0.55,
               color = "black", linewidth = 0.4) +

      # Title and x-axis label
      labs(title = title, x = "Split-smoothed odds ratio", y = NULL) +

      # Theme
      theme_classic(base_size = 11, base_family = "Times New Roman") +
      theme(
        plot.title   = element_text(face = "bold", hjust = 0.5,
                                    size = 12, margin = margin(b = 10)),
        axis.title.x = element_text(size = 11, margin = margin(t = 8)),
        axis.text.y  = ggtext::element_markdown(hjust = 1, size = 9.5,
                                                color = "black",
                                                family = "Times New Roman"),
        axis.text.x  = element_text(size = 9.5, color = "black"),
        axis.line.y  = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid   = element_blank(),
        plot.margin  = margin(10, 200, 10, 10)
      )

    # footnote
    footnote <- paste0("OR = split-smoothed Firth OR (mean over ", B_SPLITS,
                       " half-sample refits). Thick grey line / [ ] = 95% CI of the smoothed OR\n",
                       "(bias-corrected infinitesimal jackknife; Fei & Li, 2021); thin black line / ( ) = ",
                       "2.5th\u201397.5th percentile of the refits. % = selection frequency.\n",
                       "Bold = association (selected in \u2265 ", 100 * PI_THR,
                       "% of half samples); italic = candidate (", 100 * PI_CANDIDATE, "% to < ",
                       100 * PI_THR, "%); q from PFER = ", PFER, ".")
    p <- p + labs(caption = footnote) +
      theme(plot.caption = element_text(size = 8, hjust = 0,
                                        family = "Times New Roman",
                                        margin = margin(t = 8)))

    # Save
    ggsave(output_file, p, width = 10, height = fig_h,
           units = "in", dpi = 300, device = cairo_pdf)

    cat("  Saved:", output_file,
        sprintf("(%d variables, %.1f\" tall)\n\n", nrow(df), fig_h))
    invisible(p)
  }

  # forest plots for all 6 models from the stability selection tables
  for (mn in names(model_configs)) {
    cfg <- model_configs[[mn]]
    tryCatch(
      create_forest_plot(paste0("CPSS_", cfg$k, "_", cfg$file, ".csv"),
                         sub("^Model [0-9]: ", "", sub(" \\(Exploratory\\)", "", cfg$label)),
                         paste0("ForestPlot_", cfg$k, "_", cfg$file, ".pdf")),
      error = function(e) cat("  ERROR:", conditionMessage(e), "\n\n")
    )
  }

  cat("Note: Models with only 1 predictor produce a single-row forest plot.\n")
  cat("Consider reporting those in text instead.\n\n")

} else {
  cat("SKIP_PLOTS = TRUE: Forest plots skipped.\n\n")
}

# 25. FINAL SUMMARY ----
# files and settings of the run

cat("\n", rep("=", 80), "\n", sep = "")
cat("ANALYSIS COMPLETE\n")
cat(rep("=", 80), "\n\n", sep = "")

cat("Files created:\n")
cat("  1.  Predictor_Summary_Tiers.csv  (main predictor table: tier, selection %, OR [IJ CI],\n")
cat("      tier under PFER =", PFER_SENS, ", bootstrap stability)\n")
cat("  2.  CPSS_<k>_<model>.csv, CPSS_Summary.csv, CPSS_Results.RData\n")
cat("  3.  Performance_OptimismCorrected.csv, Bootstrap_SelectionFreq.csv (if RUN_BOOTSTRAP = TRUE)\n")
cat("  4.  Sensitivity_StabilityThreshold.csv, Sensitivity_PFER", PFER_SENS,
    ".csv, CPSS_PFER", PFER_SENS, "_*.csv\n", sep = "")
cat("  5.  Sensitivity_MinDetectableOR.csv\n")
cat("  6.  CPSS_Lambdas_All.csv, CPSS_Lambdas_Summary.csv, CPSS_Lambdas.pdf\n")
cat("  7.  Firth_FullData_<k>_<model>.csv (prediction model; not for effect reporting)\n")
cat("  8.  Separation_Diagnostics.csv, Calibration_SampleSize_Check.csv\n")
cat("  9.  Full_Analysis_Results.RData\n")
cat("  10. ForestPlot_<k>_<model>.pdf (if SKIP_PLOTS = FALSE)\n")
cat("  11. Results_Overview.xlsx (all tables with README)\n")
cat("  12. share_results/ (+ share_results.zip): aggregated results without person-level data\n\n")

cat("Key settings:\n")
cat("  - Selection: stability selection,", B_SPLITS, "independent half splits, EN alpha =",
    ALPHA_EN, ", first q predictors on the path\n")
cat("  - Error bound: PFER =", PFER, "(primary), PFER =", PFER_SENS, "(sensitivity)\n")
cat("  - Tiers: association >=", PI_THR, "| candidate >=", PI_CANDIDATE,
    "| not stably selected > q/p | rarely selected <= q/p\n")
cat("  - Effects: splitting & smoothing, Firth refit on the other half;",
    "hierarchy in refits:", HIERARCHY_REFIT, "\n")
cat("  - Intervals: IJ 95% CI (Fei & Li, 2021), Bonferroni IJ CI for tiers 1-2,",
    "P2.5-P97.5 over", B_SPLITS, "refits\n")
cat("  - Multi-split p-values: FWER-adjusted, gamma_min =", GAMMA_MIN, "\n")
cat("  - Performance: FLIC, Harrell bootstrap of the whole pipeline:",
    ifelse(RUN_BOOTSTRAP, paste0("run (B = ", B_BOOT, ")"), "skipped"), "\n")
cat("  - Sensitivity: PI_THR =", paste(PI_THR_SENS, collapse = " / "),
    "| PFER =", PFER_SENS, "(same splits, with refits)\n\n")

cat("\nScript completed successfully!\n")
cat("Run finished:", format(Sys.time()), "\n")
cat("Log saved to:", log_file, "\n")
sink()

# ==============================================================================
# 26. RESULTS WORKBOOK (Excel) ----
# ==============================================================================
# All aggregated result tables of this run in one Excel file with a README
# sheet (sheet guide, how to read the measures), readable predictor labels and
# rounded numbers. Built FROM the CSV files of the run, so CSV and Excel agree.

#' Readable labels for predictor names
#'
#' @param v Character vector of variable names as used in the model matrix
#'   (e.g. \code{"ceq_mean_std"}, \code{"FAC3_1_std_x_group_large"}).
#' @param labels Named character vector (names = variables, values = labels),
#'   e.g. \code{variable_labels} from section 24; \code{NULL} = no labels.
#' @return Character vector of the same length. Interactions \code{a_x_b} that
#'   are not in \code{labels} are composed as "label(a) x label(b)"; names
#'   without a label are returned unchanged.
label_vars <- function(v, labels = NULL) {
  one <- function(x) {
    if (is.na(x) || !nzchar(x)) return(x)
    if (!is.null(labels) && x %in% names(labels)) return(unname(labels[[x]]))
    if (grepl("_x_", x, fixed = TRUE)) {
      return(paste(vapply(strsplit(x, "_x_", fixed = TRUE)[[1]], one, ""),
                   collapse = " \u00d7 "))
    }
    x
  }
  vapply(as.character(v), one, "", USE.NAMES = FALSE)
}

#' Readable labels for a "; "-separated list of predictor names
#'
#' @param s Character vector; each element holds zero or more variable names
#'   separated by ";" or "," (e.g. \code{Associations} in CPSS_Summary.csv).
#' @inheritParams label_vars
#' @return Character vector with the labels joined by "; ".
label_var_list <- function(s, labels = NULL) {
  vapply(as.character(s), function(x) {
    if (is.na(x) || !nzchar(trimws(x))) return("")
    paste(label_vars(trimws(strsplit(x, "[;,]")[[1]]), labels), collapse = "; ")
  }, "", USE.NAMES = FALSE)
}

#' Build the Excel results workbook from the CSV files of one run
#'
#' Reads the aggregated CSV files of sections 12-22 from \code{out_dir} and
#' writes one workbook with a README sheet and one sheet per table. Missing CSV
#' files are skipped (listed in the README), so the function also works for
#' runs with RUN_BOOTSTRAP = FALSE.
#'
#' @param out_dir Folder with the CSV files of the run.
#' @param file Name of the workbook written to \code{out_dir}.
#' @param labels Named character vector of predictor labels (see
#'   \code{\link{label_vars}}).
#' @param run_info Named list of settings shown in the README sheet; \code{NULL}
#'   = none.
#' @param tier_note Character string with the error bounds and the chance
#'   level (shown in the README); \code{NULL} = none.
#' @param pfer_sens PFER of the sensitivity analysis (file and column names).
#' @param digits Number of decimals for performance measures.
#' @return Invisibly, the path of the workbook.
build_results_workbook <- function(out_dir = ".", file = "Results_Overview.xlsx",
                                   labels = NULL, run_info = NULL, tier_note = NULL,
                                   pfer_sens = PFER_SENS, digits = 3) {
  rd <- function(f) {
    p <- file.path(out_dir, f)
    if (file.exists(p)) utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE) else NULL
  }
  short_model <- function(m) sub("^Model (\\d+): ", "M\\1 ", m)
  r  <- function(x, d = digits) round(as.numeric(x), d)
  pc <- function(x) round(100 * as.numeric(x))
  fp <- function(p) {  # p-values as text, so that p < .001 is not shown as 0
    p <- as.numeric(p)
    ifelse(is.na(p), "", ifelse(p < 0.001, "< .001", sprintf("%.3f", p)))
  }
  or_ci <- function(est, lo, hi) ifelse(is.na(est), "",
                                        sprintf("%.2f [%.2f, %.2f]", as.numeric(est),
                                                as.numeric(lo), as.numeric(hi)))
  sheets  <- list()
  missing <- character(0)

  # --- Performance (wide: one row per model) ---------------------------------
  perf <- rd("Performance_OptimismCorrected.csv")
  cpss <- rd("CPSS_Summary.csv")
  if (!is.null(perf)) {
    models <- unique(perf$Model)
    g <- function(m, meas, col) {
      x <- perf[perf$Model == m & perf$Measure == meas, col]
      if (length(x)) x[1] else NA
    }
    sheets$Performance <- do.call(rbind, lapply(models, function(m) {
      cs <- if (!is.null(cpss)) cpss[cpss$Model == m, ] else NULL
      has_cs  <- !is.null(cs) && nrow(cs) > 0
      n_assoc <- if (has_cs) cs$N_association[1] else NA
      data.frame(
        Model = short_model(m),
        N = if (has_cs) cs$N[1] else NA,
        Cases = if (has_cs) cs$N_cases[1] else NA,
        Associations = if (has_cs) label_var_list(cs$Associations[1], labels) else NA,
        `AUC apparent` = r(g(m, "AUC", "Apparent")),
        `AUC corrected` = r(g(m, "AUC", "Corrected")),
        `AUC MCSE` = r(g(m, "AUC", "Optimism_MCSE"), 4),
        `Calibration slope corrected` = r(g(m, "Cal_Slope", "Corrected")),
        `Slope MCSE` = if (is.na(g(m, "Cal_Slope", "Corrected"))) NA else
          r(g(m, "Cal_Slope", "Optimism_MCSE"), 4),
        `CITL corrected` = r(g(m, "CITL", "Corrected")),
        `Scaled Brier corrected` = r(g(m, "Scaled_Brier", "Corrected")),
        `>= 100 events and non-events` = ifelse(as.character(g(m, "Cal_Slope", "Calibration_N_ok")) == "TRUE",
                                                "yes", "no"),
        Note = ifelse(!is.na(n_assoc) && n_assoc == 0,
                      "No association: intercept-only prediction model; performance not applicable (a corrected AUC < 0.5 is an artefact of correcting a constant model)",
                      ""),
        check.names = FALSE)
    }))
  } else missing <- c(missing, "Performance_OptimismCorrected.csv")

  # --- Predictors -------------------------------------------------------------
  ps <- rd("Predictor_Summary_Tiers.csv")
  if (!is.null(ps)) {
    tier_rank <- c(association = 1, candidate = 2, `not stably selected` = 3,
                   `rarely selected` = 4)
    ps <- ps[order(ps$Model, tier_rank[ps$Tier], -ps$Selection_Freq), ]
    bpct <- function(x) if (is.null(x)) NA else round(100 * as.numeric(x))
    b5 <- bpct(ps$Boot_P5); b95 <- bpct(ps$Boot_P95)
    all_tab <- data.frame(
      Model = short_model(ps$Model),
      Predictor = label_vars(ps$Variable, labels), Variable = ps$Variable,
      Tier = ps$Tier,
      `Selected %` = pc(ps$Selection_Freq),
      `OR [95% IJ CI]` = or_ci(ps$Estimate, ps$Lower_IJ95, ps$Upper_IJ95),
      `Same direction %` = pc(ps$Sign_Consistency),
      `p multi-split` = fp(ps$p_MultiSplit),
      `Bootstrap: >= 75% in % of resamples` = bpct(ps$Boot_Stable_Association),
      `Bootstrap: >= 60% in % of resamples` = bpct(ps$Boot_Stable_Candidate),
      `Bootstrap selected % [90% interval]` = ifelse(is.na(b5), "",
                                                     paste0("[", b5, ", ", b95, "]")),
      TierSens = ps$Tier_Sens,
      SelSens = pc(ps$Selection_Freq_Sens),
      `Chance level %` = pc(ps$Chance_Level),
      OR = r(ps$Estimate, 2), Lower = r(ps$Lower_IJ95, 2), Upper = r(ps$Upper_IJ95, 2),
      `Lower (Bonferroni)` = r(ps$Lower_IJ_Bonf, 2), `Upper (Bonferroni)` = r(ps$Upper_IJ_Bonf, 2),
      check.names = FALSE)
    names(all_tab)[names(all_tab) == "TierSens"] <- paste0("Tier at PFER = ", pfer_sens)
    names(all_tab)[names(all_tab) == "SelSens"]  <- paste0("Selected % at PFER = ", pfer_sens)
    sheets$Predictors_main <- all_tab[all_tab$Tier %in% c("association", "candidate"), 1:13]
    sheets$Predictors_all  <- all_tab
  } else missing <- c(missing, "Predictor_Summary_Tiers.csv")

  # --- Sensitivity analyses ---------------------------------------------------
  lab_cols <- function(d, cols) {
    for (cc in intersect(cols, names(d))) d[[cc]] <- label_var_list(d[[cc]], labels)
    if ("Model" %in% names(d)) d$Model <- short_model(d$Model)
    d
  }
  st <- rd("Sensitivity_StabilityThreshold.csv")
  if (!is.null(st)) sheets$Sens_threshold <- lab_cols(st, c("Added_vs_primary", "Removed_vs_primary"))
  sp <- rd(paste0("Sensitivity_PFER", pfer_sens, ".csv"))
  if (!is.null(sp)) sheets[[paste0("Sens_PFER", pfer_sens)]] <-
    lab_cols(sp, c("Associations_added", "Associations_removed"))
  bsel <- rd("Bootstrap_SelectionFreq.csv")
  if (!is.null(bsel)) {
    bsel <- bsel[order(bsel$Model, -bsel$Sel_Original), ]
    sheets$Boot_selection <- data.frame(
      Model = short_model(bsel$Model),
      Predictor = label_vars(bsel$Variable, labels), Variable = bsel$Variable,
      `Selected % (original data)` = pc(bsel$Sel_Original),
      `Bootstrap mean %` = pc(bsel$Boot_Mean),
      `Bootstrap 90% interval` = paste0("[", pc(bsel$Boot_P5), ", ", pc(bsel$Boot_P95), "]"),
      `Association (>= 75%) in % of resamples` = pc(bsel$Boot_Stable_Association),
      `>= 60% in % of resamples` = pc(bsel$Boot_Stable_Candidate),
      Resamples = bsel$N_Boot, check.names = FALSE)
  }
  mo <- rd("Sensitivity_MinDetectableOR.csv")
  if (!is.null(mo)) sheets$Power_min_OR <- mo

  # --- Technical diagnostics --------------------------------------------------
  for (x in list(c("Diag_lambdas", "CPSS_Lambdas_Summary.csv"),
                 c("Diag_separation", "Separation_Diagnostics.csv"),
                 c("Diag_event_counts", "Calibration_SampleSize_Check.csv"))) {
    d <- rd(x[2])
    if (!is.null(d)) sheets[[x[1]]] <- lab_cols(d, character(0)) else missing <- c(missing, x[2])
  }

  # --- README -----------------------------------------------------------------
  sens_sheet <- paste0("Sens_PFER", pfer_sens)
  sheet_guide <- data.frame(
    Sheet = c("Performance", "Predictors_main", "Predictors_all", "Boot_selection",
              "Sens_threshold", sens_sheet, "Power_min_OR", "Diag_lambdas",
              "Diag_separation", "Diag_event_counts"),
    Content = c(
      "Discrimination and calibration of the prediction model per outcome, corrected for the whole pipeline",
      "Associations and candidates with the OR to report and the tier under the PFER sensitivity analysis",
      "All predictors x models with all four tiers; filterable",
      "Bootstrap uncertainty of the selection frequencies (90% resampling interval; share of resamples reaching 75% / 60%)",
      "Associations with pi = 0.60 / 0.90 instead of 0.75 (same q)",
      paste0("Associations and candidates with PFER = ", pfer_sens, " (smaller q) instead of the primary PFER"),
      "Smallest OR detectable with 80% power at alpha = .05 (Hsieh et al., 1998)",
      "Lambda reached per selection half (first q predictors on the EN path); share of halves with fewer than q",
      "Separation check of the full-data Firth models",
      "Events and non-events per model (>= 100 needed for precise calibration)"),
    `Source CSV` = c("Performance_OptimismCorrected.csv + CPSS_Summary.csv", "Predictor_Summary_Tiers.csv",
                     "Predictor_Summary_Tiers.csv", "Bootstrap_SelectionFreq.csv",
                     "Sensitivity_StabilityThreshold.csv", paste0("Sensitivity_PFER", pfer_sens, ".csv"),
                     "Sensitivity_MinDetectableOR.csv", "CPSS_Lambdas_Summary.csv",
                     "Separation_Diagnostics.csv", "Calibration_SampleSize_Check.csv"),
    Use = c("Main text, performance table", "Main text, predictor table", "Supplement",
            "Supplement (and bootstrap stability in the main table)", "Supplement",
            "Supplement / marker in the main table", "Limitations", "Supplement (methods)",
            "Supplement (methods)", "Limitations"),
    check.names = FALSE)
  sheet_guide <- sheet_guide[sheet_guide$Sheet %in% names(sheets), ]

  how_to_read <- data.frame(
    Measure = c("AUC (c statistic)", "Calibration slope", "CITL (calibration-in-the-large)",
                "Scaled Brier score", "Apparent vs. corrected", "MCSE",
                "Selected %", "Tier", "OR [95% IJ CI]", "Same direction %", "p multi-split",
                "Bootstrap stability"),
    Meaning = c(
      "Probability that a randomly chosen case gets a higher predicted risk than a randomly chosen non-case",
      "Factor by which the linear predictor would have to be multiplied in new data",
      "Observed minus mean predicted log-odds (intercept with the linear predictor as offset)",
      "1 - Brier / Brier of the base-rate model: share of the prediction error removed compared with predicting the prevalence for everyone",
      "Apparent = evaluated on the data used to build the model. Corrected = apparent minus mean optimism over the bootstrap resamples, each repeating selection and estimation",
      "Monte Carlo standard error of the corrected value (SD of optimism / sqrt(B)); simulation noise only, NOT the sampling uncertainty",
      "Share of the half samples in which the predictor is among the first q predictors on the elastic-net path",
      "association = selected in >= 75% of the half samples; candidate = 60% to < 75%; not stably selected = above q/p but < 60%; rarely selected = at or below q/p (q/p = average selection probability over all candidates, because each half selects at most q of p)",
      "Firth OR refitted in the other half and averaged over all splits; infinitesimal-jackknife interval. Interpreted only for associations and candidates",
      "Share of refits whose OR points in the same direction as the averaged OR",
      "Multi-split p-value, adjusted for all candidate predictors (family-wise error)",
      "Share of the 200 bootstrap resamples (whole stability selection rerun) in which the predictor reaches 75% (or 60%); 90% interval = 5th-95th percentile of the bootstrap selection frequency"),
    `Reference value` = c(
      "0.5 = chance, 1 = perfect separation",
      "1 = ideal; < 1 = predictions too extreme (overfitting); > 1 = too moderate",
      "0 = ideal; > 0 = risks underestimated on average; < 0 = overestimated",
      "0 = no better than the prevalence; 1 = perfect; < 0 = worse than the prevalence",
      "Report the corrected value; the difference is the optimism",
      "Should be small relative to the reported decimals",
      "See Tier",
      if (is.null(tier_note)) "" else tier_note,
      "OR per SD (continuous predictors) or vs. reference category (dummies)",
      "Close to 100% = direction is clear",
      "< .05 after adjustment",
      "High = the classification would likely recur in a new sample"),
    `Rough guide` = c(
      "0.70-0.80 acceptable, 0.80-0.90 excellent, >= 0.90 outstanding; below 0.70 = below the acceptable range",
      "No conventional categories; sample-size planning targets >= 0.90, so values < 0.90 indicate relevant overfitting",
      "", "No conventional categories; read like a (small) R-squared, together with the AUC",
      "", "", "",
      "'not stably selected' means 'not supported by these data', not 'no effect'",
      "A CI including 1 for an association / candidate: selected consistently, but its adjusted contribution cannot be distinguished from OR = 1",
      "", "",
      "Resampling interval, not a calibrated CI (duplicated persons in bootstrap samples; Wallisch et al., 2021)"),
    Source = c("Hosmer & Lemeshow (2000)",
               "Steyerberg et al. (2010); Riley et al. (2020)",
               "Steyerberg et al. (2010); Van Calster et al. (2016)",
               "Steyerberg et al. (2010)",
               "Harrell et al. (1996); Steyerberg et al. (2001)",
               "Koehler, Brown & Haneuse (2009)",
               "Meinshausen & Buehlmann (2010); Shah & Samworth (2013)",
               "Meinshausen & Buehlmann (2010, p. 424); Shah & Samworth (2013, p. 65); Hofner et al. (2015, p. 15)",
               "Fei & Li (2021)", "", "Meinshausen, Meier & Buehlmann (2009)",
               "Efron & Tibshirani (1993); Wallisch et al. (2021)"),
    check.names = FALSE)

  info <- c(paste("Created:", format(Sys.time(), "%Y-%m-%d %H:%M")),
            paste("Results folder:", basename(normalizePath(out_dir))),  # no local path in a shared file
            "Built from the CSV files of this folder; the CSV files remain the primary record.",
            "Fewer than 100 events or non-events in a model: calibration measures are imprecise (Van Calster et al., 2016).",
            if (length(run_info)) paste0(names(run_info), " = ",
                                         vapply(run_info, function(z) paste(z, collapse = " / "), ""),
                                         collapse = " | "),
            if (length(missing)) paste("Not found (sheet skipped):", paste(missing, collapse = ", ")))

  # --- Write ------------------------------------------------------------------
  wb  <- openxlsx::createWorkbook()
  hdr <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E6E6E6",
                               border = "bottom", wrapText = TRUE, valign = "top")
  wrp <- openxlsx::createStyle(wrapText = TRUE, valign = "top")
  ttl <- openxlsx::createStyle(textDecoration = "bold", fontSize = 13)

  openxlsx::addWorksheet(wb, "README")
  row <- 1
  openxlsx::writeData(wb, "README", "Results overview", startRow = row)
  openxlsx::addStyle(wb, "README", ttl, rows = row, cols = 1)
  openxlsx::writeData(wb, "README", info, startRow = row + 1)
  row <- row + length(info) + 3
  for (part in list(list("Sheets", sheet_guide), list("How to read the measures", how_to_read))) {
    openxlsx::writeData(wb, "README", part[[1]], startRow = row)
    openxlsx::addStyle(wb, "README", ttl, rows = row, cols = 1)
    openxlsx::writeData(wb, "README", part[[2]], startRow = row + 1, headerStyle = hdr)
    openxlsx::addStyle(wb, "README", wrp, rows = row + 1 + seq_len(nrow(part[[2]])),
                       cols = seq_len(ncol(part[[2]])), gridExpand = TRUE)
    row <- row + nrow(part[[2]]) + 3
  }
  openxlsx::setColWidths(wb, "README", cols = 1:5, widths = c(28, 60, 45, 45, 40))

  for (s in names(sheets)) {
    d <- sheets[[s]]
    openxlsx::addWorksheet(wb, s)
    openxlsx::writeData(wb, s, d, headerStyle = hdr, withFilter = TRUE)
    openxlsx::freezePane(wb, s, firstRow = TRUE)
    w <- vapply(seq_along(d), function(j)
      min(50, max(10, nchar(names(d)[j]) * 0.9, nchar(as.character(d[[j]])), na.rm = TRUE)), 0)
    openxlsx::setColWidths(wb, s, cols = seq_along(d), widths = w)
  }
  path <- file.path(out_dir, file)
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  cat("Results workbook:", path, sprintf("(%d sheets)", length(sheets) + 1), "\n")
  invisible(path)
}

if (RESULTS_WORKBOOK) {
  p_all <- ncol(X_matrix)
  q_all <- cpss_q(p_all, PFER, PI_THR)
  tier_note <- sprintf(
    "p = %d, q = %d: E(V) <= %.2f (associations), <= %.2f (incl. candidates); chance level q/p = %.0f%%",
    p_all, q_all, pfer_bound(q_all, p_all, PI_THR), pfer_bound(q_all, p_all, PI_CANDIDATE),
    100 * q_all / p_all)
  build_results_workbook(
    labels = if (exists("variable_labels")) variable_labels else NULL,
    run_info = list(PTSD_DEFINITION = PTSD_DEFINITION, HPPD_DEFINITION = HPPD_DEFINITION,
                    B_SPLITS = B_SPLITS, PFER = PFER, PFER_SENS = PFER_SENS,
                    PI_THR = PI_THR, PI_CANDIDATE = PI_CANDIDATE,
                    B_BOOT = if (RUN_BOOTSTRAP) B_BOOT else "bootstrap skipped"),
    tier_note = tier_note)
}

# ==============================================================================
# 27. SHAREABLE RESULTS BUNDLE ----
# ==============================================================================
# Collects the aggregated result files into share_results/ (and
# share_results.zip): *.csv, *.pdf, the log, sessionInfo.txt and
# Results_Overview.xlsx. Excluded: *.RData / *.rds (they contain data_complete
# and X_matrix, i.e. person-level data) and data files. Before sharing, check
# small counts (e.g. the comorbid group) against your data-protection rules.

#' Folder and one-line description of a result file in the shareable bundle
#'
#' @param f File name (without path).
#' @return Character vector of length 2: folder (01_main / 02_supplement /
#'   03_technical) and description.
classify_result_file <- function(f) {
  rules <- list(
    c("^Results_Overview\\.xlsx$", "01_main", "Excel workbook: all tables, README, how to read the measures"),
    c("^Performance_OptimismCorrected", "01_main", "AUC, calibration slope, CITL, scaled Brier: apparent, optimism (SD, MCSE), corrected"),
    c("^Predictor_Summary_Tiers", "01_main", "Tier, selection %, OR [IJ CI] and p of every predictor; tier under the PFER sensitivity analysis; bootstrap stability"),
    c("^CPSS_Summary", "01_main", "Associations, candidates, error bounds and case numbers per model"),
    c("^ForestPlot_", "01_main", "Forest plot: associations, candidates and the most frequently selected predictors"),
    c("^CPSS_PFER[0-9]+_", "02_supplement", "Sensitivity analysis of the error bound: selection and refits, one file per model"),
    c("^CPSS_[0-9]+_", "02_supplement", "Primary analysis: selection and refits for all predictors, one file per model"),
    c("^Sensitivity_", "02_supplement", "Sensitivity analysis (stability threshold, PFER, minimum detectable OR)"),
    c("^Bootstrap_SelectionFreq", "02_supplement", "Bootstrap uncertainty of the selection frequencies"),
    c("^CPSS_Lambdas", "03_technical", "Lambda per selection half (smallest lambda with at most q predictors)"),
    c("^Separation_", "03_technical", "Separation check of the full-data Firth models"),
    c("^Calibration_SampleSize", "03_technical", "Events and non-events per model (>= 100 needed for precise calibration)"),
    c("^Firth_FullData_", "03_technical", "Coefficients of the full-data prediction model (p-values not valid after selection; do not report)"),
    c("^Analysis_Log_", "03_technical", "Console log of the run"),
    c("^sessionInfo", "03_technical", "R and package versions"))
  for (r in rules) if (grepl(r[1], f)) return(r[2:3])
  c("03_technical", "")
}

#' Copy aggregated result files into a shareable folder
#'
#' @param out_dir Folder with the results of this run (working directory).
#' @param share_dir Name of the subfolder that is created.
#' @param patterns Regular expressions of files to include.
#' @param exclude Regular expression of files that are never copied.
#' @param include_always Regular expression of files that are copied even if
#'   they match \code{exclude} (the results workbook; other .xlsx files stay
#'   excluded because they could hold raw data).
#' @return Invisibly, the character vector of copied files; writes
#'   MANIFEST.txt and MANIFEST.csv (folder, file, description, size, MD5) and,
#'   if possible, <share_dir>.zip. A bundle of an earlier run in the same
#'   folder is removed first.
make_share_bundle <- function(out_dir = ".", share_dir = "share_results",
                              patterns = c("\\.csv$", "\\.pdf$", "^Analysis_Log_.*\\.txt$",
                                           "^sessionInfo\\.txt$"),
                              exclude = "\\.(RData|rda|rds|sav|dta|xlsx?)$",
                              include_always = "^Results_Overview\\.xlsx$") {
  files <- list.files(out_dir)
  keep  <- files[(Reduce(`|`, lapply(patterns, grepl, x = files)) &
                    !grepl(exclude, files, ignore.case = TRUE)) |
                   grepl(include_always, files)]
  unlink(file.path(out_dir, share_dir), recursive = TRUE)
  unlink(file.path(out_dir, paste0(share_dir, ".zip")))
  cls  <- t(vapply(keep, classify_result_file, character(2)))
  dest <- file.path(out_dir, share_dir, cls[, 1])
  for (d in unique(dest)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(file.path(out_dir, keep), file.path(dest, keep), overwrite = TRUE)
  man <- data.frame(Folder = cls[ok, 1], File = keep[ok], Description = cls[ok, 2],
                    Bytes = file.size(file.path(dest[ok], keep[ok])),
                    MD5 = unname(tools::md5sum(file.path(dest[ok], keep[ok]))),
                    row.names = NULL)
  man <- man[order(man$Folder, man$File), ]
  op <- options(width = 10000); on.exit(options(op), add = TRUE)
  writeLines(c("Shareable results bundle",
               paste("Created:", format(Sys.time())),
               paste("Run folder:", basename(normalizePath(out_dir))),
               "Contains aggregated results only; *.RData / *.rds / data files are excluded.",
               "Check small counts against your data-protection rules before sharing.",
               "Start with 01_main/Results_Overview.xlsx (sheet README).",
               "", utils::capture.output(print(man, row.names = FALSE, right = FALSE))),
             file.path(out_dir, share_dir, "MANIFEST.txt"))
  utils::write.csv(man, file.path(out_dir, share_dir, "MANIFEST.csv"), row.names = FALSE)
  zip_ok <- tryCatch({
    old <- setwd(out_dir); on.exit(setwd(old), add = TRUE)
    utils::zip(paste0(share_dir, ".zip"), share_dir, flags = "-r9Xq") == 0
  }, error = function(e) FALSE, warning = function(w) FALSE)
  cat("Shareable bundle:", file.path(out_dir, share_dir),
      sprintf("(%d files)", sum(ok)),
      if (isTRUE(zip_ok)) paste0("+ ", share_dir, ".zip") else
        "(zip not created: no zip program found; share the folder instead)", "\n")
  invisible(keep[ok])
}

if (SHARE_BUNDLE) make_share_bundle()
