
# ELASTIC NET & FIRTH REGRESSION ANALYSIS - BINARY APPROACH
# Post-Psychedelic Difficulties Prediction
# Author: Abdo Uyar
# Approach: 6 separate binary elastic nets for each outcome comparison
# Fixed α=0.5 (standard elastic net)
# BH correction applied per model


setwd("C:/Users/uyarabdo.psychologie/OneDrive/Desktop/HPPD/DATA")
set.seed(42)

#  CONFIGURATION FLACTS ----
SKIP_PLOTS         <- FALSE  # Set to TRUE to avoid overwriting manually edited plots
WEIGHT_THRESHOLD   <- 20     # Used only for sensitivity analysis
STABILITY_THRESHOLD <- 50     # Out of 100 reps now (so 50/100 = 50%)

# 1. LOAD PACKAGES ----
required_packages <- c(
  "glmnet",      # Elastic net
  "logistf",     # Firth logistic regression
  "dplyr",       # Data manipulation
  "tidyr",       # Data tidying
  "ggplot2",     # Visualization
  "caret",       # ML utilities
  "pROC",        # ROC curves
  "haven",       # Read SPSS .sav files
  "doParallel",  # Parallel backend
  "foreach",     # Parallel loops
  "doRNG"        # Reproducible parallel RNG
)
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}
cat("All packages loaded successfully!\n\n")

# 2. LOAD DATA ----

data <- read_sav("2003data.sav", encoding = "windows-1252")
data <- zap_labels(data)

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

data$gender_0 <- ifelse(data$gender == 0, 1, 0)
data$gender_2 <- ifelse(data$gender == 2, 1, 0)

data$region_2 <- ifelse(data$region == 2, 1, 0)
data$region_3 <- ifelse(data$region == 3, 1, 0)
data$region_4 <- ifelse(data$region == 4, 1, 0)
data$region_5 <- ifelse(data$region == 5, 1, 0)
data$region_6 <- ifelse(data$region == 6, 1, 0)

cat("Demographic dummies created\n\n")

# 6. STANDARDIZE CONTINUOUS VARIABLES ----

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

# 10. ELASTIC NET FUNCTION (FIXED alpha = 0.5) ----

run_elastic_net <- function(X, y, outcome_name, n_reps = 100, n_folds = 10,
                            lambda_choice = "lambda.min",
                            force_weighted = FALSE) {

  cat("\n", rep("=", 80), "\n", sep = "")
  cat(toupper(outcome_name), "\n")
  cat(rep("=", 80), "\n\n", sep = "")

  cat("Sample: n =", length(y), "\n")
  cat("Cases:", sum(y == 1), "| Controls:", sum(y == 0), "\n")
  prevalence <- 100 * sum(y == 1) / length(y)
  cat("Prevalence:", round(prevalence, 1), "%\n\n")
  
  if (force_weighted && prevalence <= WEIGHT_THRESHOLD) {
    use_weights <- TRUE
    n_pos <- sum(y == 1); n_neg <- sum(y == 0); n_total <- length(y)
    weight_pos  <- n_total / (2 * n_pos)
    weight_neg  <- n_total / (2 * n_neg)
    obs_weights <- ifelse(y == 1, weight_pos, weight_neg)
    cat("Applying inverse prevalence weighting (sensitivity analysis,",
        "threshold <=", WEIGHT_THRESHOLD, "%)\n")
    cat("   Weight for cases:", round(weight_pos, 3), "\n")
    cat("   Weight for controls:", round(weight_neg, 3), "\n\n")
  } else {
    use_weights <- FALSE
    obs_weights <- NULL
    cat("No weighting applied (primary analysis)\n\n")
  }
  
  repeated_cv_aucs    <- numeric()
  repeated_resub_aucs <- numeric()
  repeated_nvars     <- numeric()
  repeated_models    <- list()

  cat("Running ", n_reps, "-repeated ", n_folds, "-fold CV with alpha=0.5, ",
      lambda_choice, "...\n", sep = "")

  for (rep in 1:n_reps) {
    set.seed(1995 * rep + 5)

    cv_fit <- cv.glmnet(
      x = X, y = y, family = "binomial", alpha = 0.5,
      nfolds = n_folds, type.measure = "auc", weights = obs_weights
    )

    # Get CV AUC at the chosen lambda
    lambda_val <- cv_fit[[lambda_choice]]
    lambda_idx <- which.min(abs(cv_fit$lambda - lambda_val))
    repeated_cv_aucs[rep] <- cv_fit$cvm[lambda_idx]

    coef_vals <- coef(cv_fit, s = lambda_choice)
    repeated_nvars[rep] <- sum(coef_vals[, 1] != 0) - 1

    pred_probs <- predict(cv_fit, newx = X, s = lambda_choice, type = "response")
    if (length(unique(pred_probs)) > 1) {
      repeated_resub_aucs[rep] <- as.numeric(auc(roc(y, pred_probs[, 1],
                                                      quiet = TRUE)))
    } else {
      repeated_resub_aucs[rep] <- 0.5
    }

    repeated_models[[rep]] <- cv_fit
  }

  # Select most representative repetition (closest to mean CV AUC)
  get_cvm_at_lambda <- function(m) {
    lv  <- m[[lambda_choice]]
    idx <- which.min(abs(m$lambda - lv))
    m$cvm[idx]
  }
  best_rep_aucs <- sapply(repeated_models, get_cvm_at_lambda)
  best_rep      <- which.min(abs(best_rep_aucs - mean(best_rep_aucs)))
  final_model   <- repeated_models[[best_rep]]

  coef_vals     <- coef(final_model, s = lambda_choice)
  selected_vars <- rownames(coef_vals)[coef_vals[, 1] != 0]
  selected_vars <- selected_vars[selected_vars != "(Intercept)"]

  cat("\nResults:\n")
  cat("  Lambda choice:", lambda_choice, "\n")
  cat("  Mean CV AUC:", round(mean(repeated_cv_aucs), 4),
      "+-", round(sd(repeated_cv_aucs), 4), "\n")
  cat("  Mean resubstitution AUC:", round(mean(repeated_resub_aucs), 3),
      "+-", round(sd(repeated_resub_aucs), 3), "\n")
  cat("  Variables selected (best rep):", length(selected_vars), "\n")
  cat("  Representative repetition:", best_rep, "\n")

  if (length(selected_vars) == 0) {
    cat("\nWARNING: No variables selected!\n")
    cat("   Model will default to majority class prediction.\n")
  }

  cat("\n")

  return(list(
    model           = final_model,
    selected_vars   = selected_vars,
    n_cases         = sum(y == 1),
    n_controls      = sum(y == 0),
    prevalence      = prevalence,
    cv_auc          = mean(repeated_cv_aucs),
    cv_auc_sd       = sd(repeated_cv_aucs),
    resub_auc       = mean(repeated_resub_aucs),
    resub_auc_sd    = sd(repeated_resub_aucs),
    resub_auc_range = range(repeated_resub_aucs),
    all_resub_aucs  = repeated_resub_aucs,
    all_cv_aucs     = repeated_cv_aucs,
    n_vars          = length(selected_vars),
    used_weights    = use_weights,
    repeated_models = repeated_models,
    best_rep        = best_rep,
    lambda_choice   = lambda_choice
  ))
}

# 10b. STABILITY FILTER FUNCTION ----

apply_stability_filter <- function(results, threshold, lambda_choice = "lambda.min") {

  n_reps <- length(results$repeated_models)
  rep_selections <- list()
  all_vars <- character()

  for (r in 1:n_reps) {
    cv  <- coef(results$repeated_models[[r]], s = lambda_choice)
    sel <- rownames(cv)[cv[, 1] != 0]
    sel <- sel[sel != "(Intercept)"]
    rep_selections[[r]] <- sel
    all_vars <- union(all_vars, sel)
  }

  if (length(all_vars) == 0) {
    return(list(retained = character(0), freq = integer(0),
                rep_selections = rep_selections))
  }

  freq <- sapply(all_vars, function(v)
    sum(sapply(rep_selections, function(s) v %in% s)))

  retained <- names(freq[freq >= threshold])
  retained <- retained[order(-freq[retained])]

  return(list(retained = retained, freq = freq,
              rep_selections = rep_selections))
}

# 11. RUN ELASTIC NET FOR ALL 6 MODELS ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("ELASTIC NET VARIABLE SELECTION (alpha=0.5, FIXED)\n")
cat(rep("=", 80), "\n")

start_time <- Sys.time()

all_results      <- list()
all_selected_vars <- list()

result <- run_elastic_net(X_matrix, data_complete$outcome_any_clinical,
                          "Model 1: Any Clinical vs Subclinical")
all_results$any_clinical <- result

result <- run_elastic_net(X_matrix, data_complete$outcome_any_ptsd,
                          "Model 2: Any PTSD vs No PTSD")
all_results$any_ptsd <- result

result <- run_elastic_net(X_matrix, data_complete$outcome_any_hppd,
                          "Model 3: Any HPPD vs No HPPD")
all_results$any_hppd <- result

data_ptsd_only <- data_complete[data_complete$group_test %in% c(0, 1), ]
X_ptsd_only    <- X_matrix[data_complete$group_test %in% c(0, 1), ]
y_ptsd_only    <- data_ptsd_only$outcome_ptsd_only

result <- run_elastic_net(X_ptsd_only, y_ptsd_only,
                          "Model 4: PTSD-only vs Subclinical (Exploratory)")
all_results$ptsd_only <- result

data_hppd_only <- data_complete[data_complete$group_test %in% c(0, 2), ]
X_hppd_only    <- X_matrix[data_complete$group_test %in% c(0, 2), ]
y_hppd_only    <- data_hppd_only$outcome_hppd_only

result <- run_elastic_net(X_hppd_only, y_hppd_only,
                          "Model 5: HPPD-only vs Subclinical (Exploratory)")
all_results$hppd_only <- result

data_both <- data_complete[data_complete$group_test %in% c(0, 3), ]
X_both    <- X_matrix[data_complete$group_test %in% c(0, 3), ]
y_both    <- data_both$outcome_both

result <- run_elastic_net(X_both, y_both,
                          "Model 6: Comorbid vs Subclinical (Exploratory)")
all_results$both <- result

end_time <- Sys.time()

# 11b. STABILITY-BASED VARIABLE SELECTION ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("STABILITY-BASED VARIABLE SELECTION\n")
cat("Threshold:", STABILITY_THRESHOLD, "/ 100 reps (",
    STABILITY_THRESHOLD / 100 * 100, "%)\n")
cat(rep("=", 80), "\n\n", sep = "")

model_names_list  <- c("any_clinical", "any_ptsd", "any_hppd",
                       "ptsd_only", "hppd_only", "both")
model_labels_list <- c("Model 1: Any Clinical", "Model 2: Any PTSD",
                       "Model 3: Any HPPD", "Model 4: PTSD-only",
                       "Model 5: HPPD-only", "Model 6: Comorbid")

all_selected_vars <- list()

for (i in seq_along(model_names_list)) {
  mn  <- model_names_list[i]
  ml  <- model_labels_list[i]
  res <- all_results[[mn]]

  cat(ml, "(threshold:", STABILITY_THRESHOLD, "/100)\n")

  sf <- apply_stability_filter(res, STABILITY_THRESHOLD, "lambda.min")
  retained <- sf$retained
  freq     <- sf$freq

  all_selected_vars[[mn]] <- retained
  all_results[[mn]]$selected_vars <- retained
  all_results[[mn]]$n_vars <- length(retained)

  if (length(retained) == 0) {
    cat("  No variables met stability threshold\n\n")
    next
  }

  cat("  Retained:", length(retained), "vars\n")
  for (v in retained) {
    cat(sprintf("    %-50s %d/100\n", v, freq[v]))
  }
  cat("\n")
}

cat("Summary of selected variables:\n")
for (i in seq_along(model_names_list)) {
  mn <- model_names_list[i]
  ml <- model_labels_list[i]
  cat("  ", ml, ":", length(all_selected_vars[[mn]]), "predictors\n")
}
cat("\n")

# 12. ELASTIC NET SUMMARY TABLE ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("ELASTIC NET SUMMARY (alpha=0.5, FIXED)\n")
cat(rep("=", 80), "\n\n", sep = "")

summary_table <- data.frame(
  Model      = c("1. Any Clinical", "2. Any PTSD", "3. Any HPPD",
                 "4. PTSD-only*",   "5. HPPD-only*", "6. Comorbid*"),
  N_cases    = sapply(all_results, function(x) x$n_cases),
  N_controls = sapply(all_results, function(x) x$n_controls),
  Prevalence = sapply(all_results, function(x) round(x$prevalence, 1)),
  Weighted   = sapply(all_results, function(x) ifelse(x$used_weights, "Yes", "No")),
  CV_AUC     = sapply(all_results, function(x) round(x$cv_auc, 4)),
  CV_AUC_SD  = sapply(all_results, function(x) round(x$cv_auc_sd, 4)),
  Resub_AUC  = sapply(all_results, function(x) round(x$resub_auc, 3)),
  Resub_AUC_SD = sapply(all_results, function(x) round(x$resub_auc_sd, 3)),
  Resub_AUC_Range = sapply(all_results, function(x)
    paste0("[", round(x$resub_auc_range[1], 3), "-",
           round(x$resub_auc_range[2], 3), "]")),
  N_vars     = sapply(all_results, function(x) x$n_vars)
)

print(summary_table, row.names = FALSE)
cat("\n* Exploratory comparisons\n")
cat("Weighting threshold: <=", WEIGHT_THRESHOLD, "% minority class\n")
cat("Stability threshold:", STABILITY_THRESHOLD, "/100 reps\n")
cat("Total runtime:", round(difftime(end_time, start_time, units = "mins"), 2),
    "minutes\n\n")

save(all_results, all_selected_vars, data_complete, X_matrix, summary_table,
     file = "ElasticNet_Fixed_Alpha_Results.RData")
cat("Results saved to: ElasticNet_Fixed_Alpha_Results.RData\n\n")

# 13. POST-HOC SENSITIVITY: MINIMUM DETECTABLE OR ----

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

# 14. FIRTH REGRESSION FUNCTION (with BH correction per model) ----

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

# 15. RUN ALL FIRTH REGRESSIONS ----

firth_any_clinical <- run_firth(
  data_complete, "outcome_any_clinical",
  all_selected_vars$any_clinical,
  "MODEL 1: ANY CLINICAL VS SUBCLINICAL",
  "Firth_1_AnyClinical.csv")

firth_any_ptsd <- run_firth(
  data_complete, "outcome_any_ptsd",
  all_selected_vars$any_ptsd,
  "MODEL 2: ANY PTSD VS NO PTSD",
  "Firth_2_AnyPTSD.csv")

firth_any_hppd <- run_firth(
  data_complete, "outcome_any_hppd",
  all_selected_vars$any_hppd,
  "MODEL 3: ANY HPPD VS NO HPPD",
  "Firth_3_AnyHPPD.csv")

firth_ptsd_only <- run_firth(
  data_complete[data_complete$group_test %in% c(0, 1), ],
  "outcome_ptsd_only", all_selected_vars$ptsd_only,
  "MODEL 4: PTSD-ONLY VS SUBCLINICAL (EXPLORATORY)",
  "Firth_4_PTSDonly.csv")

firth_hppd_only <- run_firth(
  data_complete[data_complete$group_test %in% c(0, 2), ],
  "outcome_hppd_only", all_selected_vars$hppd_only,
  "MODEL 5: HPPD-ONLY VS SUBCLINICAL (EXPLORATORY)",
  "Firth_5_HPPDonly.csv")

firth_both <- run_firth(
  data_complete[data_complete$group_test %in% c(0, 3), ],
  "outcome_both", all_selected_vars$both,
  "MODEL 6: COMORBID VS SUBCLINICAL (EXPLORATORY)",
  "Firth_6_Comorbid.csv")

# 16. COLLINEARITY DIAGNOSTICS (VIF) ----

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

vif_results <- list()
vif_results$m1 <- compute_vif_for_firth(data_complete, "outcome_any_clinical",
                                        all_selected_vars$any_clinical, "Model 1: Any Clinical")
vif_results$m2 <- compute_vif_for_firth(data_complete, "outcome_any_ptsd",
                                        all_selected_vars$any_ptsd, "Model 2: Any PTSD")
vif_results$m3 <- compute_vif_for_firth(data_complete, "outcome_any_hppd",
                                        all_selected_vars$any_hppd, "Model 3: Any HPPD")
vif_results$m4 <- compute_vif_for_firth(
  data_complete[data_complete$group_test %in% c(0, 1), ],
  "outcome_ptsd_only", all_selected_vars$ptsd_only, "Model 4: PTSD-only")
vif_results$m5 <- compute_vif_for_firth(
  data_complete[data_complete$group_test %in% c(0, 2), ],
  "outcome_hppd_only", all_selected_vars$hppd_only, "Model 5: HPPD-only")
vif_results$m6 <- compute_vif_for_firth(
  data_complete[data_complete$group_test %in% c(0, 3), ],
  "outcome_both", all_selected_vars$both, "Model 6: Comorbid")
cat("VIF diagnostics complete.\n\n")

# 17. CALIBRATION METRICS: BRIER SCORE ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("CALIBRATION METRICS: BRIER SCORE & CALIBRATION ASSESSMENT\n")
cat(rep("=", 80), "\n\n", sep = "")

compute_calibration <- function(firth_model, data, outcome_var,
                                model_name, n_groups = 5) {
  if (is.null(firth_model)) {
    cat(model_name, ": Skipped (no model)\n\n"); return(NULL)
  }

  cat("--- ", model_name, " ---\n", sep = "")

  pred_probs <- predict(firth_model, type = "response")
  observed   <- data[[outcome_var]]

  brier       <- mean((pred_probs - observed)^2)
  p_bar       <- mean(observed)
  brier_max   <- p_bar * (1 - p_bar)
  brier_scaled <- 1 - (brier / brier_max)

  cat("  Brier Score:        ", round(brier, 4), "\n")
  cat("  Brier Score (max):  ", round(brier_max, 4), "\n")
  cat("  Brier Scaled (1=perfect, 0=useless):", round(brier_scaled, 4), "\n")

  actual_groups <- max(3, min(n_groups, floor(length(pred_probs) / 10)))
  cuts <- quantile(pred_probs, probs = seq(0, 1, length.out = actual_groups + 1))
  cuts[1] <- cuts[1] - 0.001
  cuts <- unique(cuts)

  if (length(cuts) >= 3) {
    groups    <- cut(pred_probs, breaks = cuts, include.lowest = TRUE)
    cal_table <- data.frame(
      Group          = levels(groups),
      N              = as.numeric(table(groups)),
      Mean_Predicted = round(tapply(pred_probs, groups, mean), 3),
      Mean_Observed  = round(tapply(observed,   groups, mean), 3)
    )
    cal_table$Difference <- round(cal_table$Mean_Predicted -
                                    cal_table$Mean_Observed, 3)
    cat("\n  Calibration Table (", length(unique(groups)), " groups):\n", sep = "")
    print(cal_table, row.names = FALSE)
  } else {
    cat("  Insufficient variation for calibration table.\n")
    cal_table <- NULL
  }

  cal_intercept <- NA; cal_slope <- NA
  lp <- log(pred_probs / (1 - pred_probs))
  if (length(unique(lp)) > 1 && all(is.finite(lp))) {
    tryCatch({
      cal_model     <- glm(observed ~ lp, family = binomial)
      cal_intercept <- coef(cal_model)[1]
      cal_slope     <- coef(cal_model)[2]
      cat("\n  Calibration intercept (ideal=0):", round(cal_intercept, 3), "\n")
      cat("  Calibration slope (ideal=1):    ", round(cal_slope, 3), "\n")
    }, error = function(e) cat("  Could not compute calibration slope.\n"))
  }

  if (!SKIP_PLOTS) {
    plot_name <- paste0("Calibration_", gsub("[^A-Za-z0-9]", "_", model_name), ".png")
    tryCatch({
      png(plot_name, width = 600, height = 600)
      plot(cal_table$Mean_Predicted, cal_table$Mean_Observed,
           xlim = c(0, 1), ylim = c(0, 1),
           xlab = "Mean Predicted Probability",
           ylab = "Observed Proportion",
           main = paste("Calibration:", model_name),
           pch = 19, cex = 1.5)
      abline(0, 1, lty = 2, col = "gray50")
      text(0.7, 0.1, paste("Brier =", round(brier, 3)), cex = 1.1)
      dev.off()
      cat("  Plot saved:", plot_name, "\n")
    }, error = function(e) cat("  Could not save calibration plot.\n"))
  }

  cat("\n")
  return(list(brier = brier, brier_scaled = brier_scaled,
              cal_intercept = cal_intercept, cal_slope = cal_slope,
              cal_table = cal_table))
}

calibration_results <- list()
calibration_results$m1 <- compute_calibration(firth_any_clinical, data_complete,
                                              "outcome_any_clinical", "Model 1: Any Clinical")
calibration_results$m2 <- compute_calibration(firth_any_ptsd, data_complete,
                                              "outcome_any_ptsd", "Model 2: Any PTSD")
calibration_results$m3 <- compute_calibration(firth_any_hppd, data_complete,
                                              "outcome_any_hppd", "Model 3: Any HPPD")
calibration_results$m4 <- compute_calibration(firth_ptsd_only,
                                              data_complete[data_complete$group_test %in% c(0, 1), ],
                                              "outcome_ptsd_only", "Model 4: PTSD-only")
calibration_results$m5 <- compute_calibration(firth_hppd_only,
                                              data_complete[data_complete$group_test %in% c(0, 2), ],
                                              "outcome_hppd_only", "Model 5: HPPD-only")
calibration_results$m6 <- compute_calibration(firth_both,
                                              data_complete[data_complete$group_test %in% c(0, 3), ],
                                              "outcome_both", "Model 6: Comorbid")

cat("\n--- CALIBRATION SUMMARY ---\n\n")
cal_summary <- data.frame(
  Model         = c("1. Any Clinical", "2. Any PTSD", "3. Any HPPD",
                    "4. PTSD-only", "5. HPPD-only", "6. Comorbid"),
  Brier         = sapply(paste0("m", 1:6), function(mn) {
    x <- calibration_results[[mn]]; if (!is.null(x)) round(x$brier, 4) else NA }),
  Brier_Scaled  = sapply(paste0("m", 1:6), function(mn) {
    x <- calibration_results[[mn]]; if (!is.null(x)) round(x$brier_scaled, 4) else NA }),
  Cal_Intercept = sapply(paste0("m", 1:6), function(mn) {
    x <- calibration_results[[mn]]; if (!is.null(x)) round(x$cal_intercept, 3) else NA }),
  Cal_Slope     = sapply(paste0("m", 1:6), function(mn) {
    x <- calibration_results[[mn]]; if (!is.null(x)) round(x$cal_slope, 3) else NA })
)
print(cal_summary, row.names = FALSE)
write.csv(cal_summary, "Calibration_Summary.csv", row.names = FALSE)
cat("\nSaved to: Calibration_Summary.csv\n\n")

# 18. BOOTSTRAP OPTIMISM-CORRECTED AUC ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("BOOTSTRAP OPTIMISM-CORRECTED DISCRIMINATION (AUC) - FIRTH ONLY\n")
cat(rep("=", 80), "\n\n", sep = "")

bootstrap_optimism_auc <- function(firth_model, data, outcome_var,
                                   selected_vars, model_name, B = 200) {
  if (is.null(firth_model) || length(selected_vars) == 0) {
    cat(model_name, ": Skipped\n\n"); return(NULL)
  }
  
  cat("--- ", model_name, " (B = ", B, ") ---\n", sep = "")
  
  y    <- data[[outcome_var]]
  n    <- nrow(data)
  pred <- predict(firth_model, type = "response")
  
  if (length(unique(pred)) <= 1) {
    cat("  WARNING: Constant predictions, skipping.\n\n"); return(NULL)
  }
  
  # Apparent performance
  auc_apparent   <- as.numeric(auc(roc(y, pred, quiet = TRUE)))
  brier_apparent <- mean((pred - y)^2)
  
  cat("  Apparent AUC:   ", round(auc_apparent, 3), "\n")
  cat("  Apparent Brier: ", round(brier_apparent, 4), "\n")
  cat("  Running", B, "bootstrap resamples...\n")
  
  formula_obj      <- as.formula(paste(outcome_var, "~",
                                       paste(selected_vars, collapse = " + ")))
  auc_optimism     <- rep(NA, B)
  brier_optimism   <- rep(NA, B)
  successful_b     <- 0
  
  set.seed(42)
  for (b in 1:B) {
    tryCatch({
      boot_idx  <- sample(1:n, n, replace = TRUE)
      boot_data <- data[boot_idx, ]
      if (length(unique(boot_data[[outcome_var]])) < 2) next
      
      boot_model <- logistf(formula_obj, data = boot_data, pl = FALSE,
                            control = logistf.control(maxit = 100))
      
      # Performance on bootstrap sample
      p_boot <- predict(boot_model, type = "response")
      if (length(unique(p_boot)) <= 1) next
      auc_boot   <- as.numeric(auc(roc(boot_data[[outcome_var]],
                                       p_boot, quiet = TRUE)))
      brier_boot <- mean((p_boot - boot_data[[outcome_var]])^2)
      
      # Performance of bootstrap model on original data
      p_orig <- predict(boot_model, newdata = data, type = "response")
      if (length(unique(p_orig)) <= 1) next
      auc_orig   <- as.numeric(auc(roc(y, p_orig, quiet = TRUE)))
      brier_orig <- mean((p_orig - y)^2)
      
      auc_optimism[b]   <- auc_boot - auc_orig
      brier_optimism[b] <- brier_boot - brier_orig
      successful_b      <- successful_b + 1
      
    }, error = function(e) {})
    
    if (b %% 50 == 0) cat("    Completed", b, "of", B, "\n")
  }
  
  valid_auc   <- auc_optimism[!is.na(auc_optimism)]
  valid_brier <- brier_optimism[!is.na(brier_optimism)]
  
  mean_auc_opt   <- mean(valid_auc)
  mean_brier_opt <- mean(valid_brier)
  corrected_auc   <- auc_apparent   - mean_auc_opt
  corrected_brier <- brier_apparent - mean_brier_opt
  
  cat("\n  Apparent AUC:            ", round(auc_apparent, 3), "\n")
  cat("  AUC optimism:            ", round(mean_auc_opt, 3),
      " (SD =", round(sd(valid_auc), 3), ")\n")
  cat("  Optimism-corrected AUC:  ", round(corrected_auc, 3), "\n")
  cat("\n  Apparent Brier:          ", round(brier_apparent, 4), "\n")
  cat("  Brier optimism:          ", round(mean_brier_opt, 4),
      " (SD =", round(sd(valid_brier), 4), ")\n")
  cat("  Optimism-corrected Brier:", round(corrected_brier, 4), "\n")
  cat("  Successful resamples:    ", successful_b, "/", B, "\n\n")
  
  return(list(
    apparent_auc     = auc_apparent,
    mean_auc_optimism= mean_auc_opt,
    corrected_auc    = corrected_auc,
    apparent_brier   = brier_apparent,
    mean_brier_optimism = mean_brier_opt,
    corrected_brier  = corrected_brier,
    n_successful     = successful_b
  ))
}

optimism_results <- list()
optimism_results$m1 <- bootstrap_optimism_auc(firth_any_clinical, data_complete,
                                              "outcome_any_clinical", all_selected_vars$any_clinical, "Model 1", B = 200)
optimism_results$m2 <- bootstrap_optimism_auc(firth_any_ptsd, data_complete,
                                              "outcome_any_ptsd", all_selected_vars$any_ptsd, "Model 2", B = 200)
optimism_results$m3 <- bootstrap_optimism_auc(firth_any_hppd, data_complete,
                                              "outcome_any_hppd", all_selected_vars$any_hppd, "Model 3", B = 200)
optimism_results$m4 <- bootstrap_optimism_auc(firth_ptsd_only,
                                              data_complete[data_complete$group_test %in% c(0, 1), ],
                                              "outcome_ptsd_only", all_selected_vars$ptsd_only, "Model 4", B = 200)
optimism_results$m5 <- bootstrap_optimism_auc(firth_hppd_only,
                                              data_complete[data_complete$group_test %in% c(0, 2), ],
                                              "outcome_hppd_only", all_selected_vars$hppd_only, "Model 5", B = 200)
optimism_results$m6 <- bootstrap_optimism_auc(firth_both,
                                              data_complete[data_complete$group_test %in% c(0, 3), ],
                                              "outcome_both", all_selected_vars$both, "Model 6", B = 200)

cat("\n--- OPTIMISM CORRECTION SUMMARY (FIRTH ONLY) ---\n\n")
opt_summary <- data.frame(
  Model         = c("1. Any Clinical", "2. Any PTSD", "3. Any HPPD",
                    "4. PTSD-only", "5. HPPD-only", "6. Comorbid"),
  Apparent_AUC  = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$apparent_auc, 3) else NA }),
  Corrected_AUC = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$corrected_auc, 3) else NA }),
  AUC_Optimism  = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$mean_auc_optimism, 3) else NA }),
  Apparent_Brier = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$apparent_brier, 4) else NA }),
  Corrected_Brier = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$corrected_brier, 4) else NA }),
  Brier_Optimism = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$mean_brier_optimism, 4) else NA }),
  N_Successful  = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) x$n_successful else NA })
)

print(opt_summary, row.names = FALSE)
write.csv(opt_summary, "Bootstrap_Optimism_Summary.csv", row.names = FALSE)
cat("\nSaved to: Bootstrap_Optimism_Summary.csv\n\n")


# 18b. BOOTSTRAP OPTIMISM-CORRECTED AUC: FULL EN->FIRTH PIPELINE (PARALLEL) ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("BOOTSTRAP OPTIMISM CORRECTION: FULL PIPELINE (EN -> FIRTH) - PARALLEL\n")
cat(rep("=", 80), "\n\n")

N_CORES <- 10
N_INTERNAL_REPS <- 100
STABILITY_THRESHOLD <- 50  # 50% of 100 reps

cat("Configuration:\n")
cat("  Parallel cores:          ", N_CORES, "\n")
cat("  Internal EN reps:        ", N_INTERNAL_REPS, "\n")
cat("  Stability threshold:     ", STABILITY_THRESHOLD, "/", N_INTERNAL_REPS, " (50%)\n\n")

bootstrap_full_pipeline <- function(X_mat, y, data_df, outcome_var,
                                    selected_vars_original, model_name,
                                    B = 200, alpha = 0.5, n_folds = 10,
                                    use_weights = FALSE) {
  
  if (length(selected_vars_original) == 0) {
    cat(model_name, ": Skipped (no variables selected in original)\n\n")
    return(NULL)
  }
  
  cat("--- ", model_name, " (B = ", B, ", full pipeline, parallel) ---\n", sep = "")
  
  n <- nrow(X_mat)
  
  # --- Apparent performance (original model) ---
  formula_orig <- as.formula(paste(outcome_var, "~",
                                   paste(selected_vars_original, collapse = " + ")))
  firth_orig   <- logistf(formula_orig, data = data_df, pl = FALSE,
                          control = logistf.control(maxit = 100))
  pred_orig    <- predict(firth_orig, type = "response")
  
  if (length(unique(pred_orig)) <= 1) {
    cat("  WARNING: Constant predictions in original model, skipping.\n\n")
    return(NULL)
  }
  
  auc_apparent   <- as.numeric(auc(roc(y, pred_orig, quiet = TRUE)))
  brier_apparent <- mean((pred_orig - y)^2)
  
  cat("  Apparent AUC:   ", round(auc_apparent, 3), "\n")
  cat("  Apparent Brier: ", round(brier_apparent, 4), "\n")
  cat("  Running", B, "full pipeline bootstrap resamples (parallel)...\n")
  cat("  (Each resample:", N_INTERNAL_REPS, "internal EN reps -> stability filter -> Firth)\n")
  cat("  Started at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  
  
  t_start <- Sys.time()
  
  # --- Set up parallel cluster with doRNG ---
  cl <- makeCluster(N_CORES)
  on.exit({
    stopCluster(cl)
    registerDoSEQ()
  }, add = TRUE)
  registerDoParallel(cl)
  registerDoRNG(42)
  
  # --- Export constants to workers ---
  n_internal_reps <- N_INTERNAL_REPS
  stability_threshold <- STABILITY_THRESHOLD
  
  # --- Run parallel bootstrap ---
  boot_results <- foreach(
    b = 1:B,
    .packages = c("glmnet", "logistf", "pROC"),
    .errorhandling = "pass",
    .export = c("n_internal_reps", "stability_threshold")
  ) %dorng% {
    
    result <- tryCatch({
      # 1. Draw bootstrap sample
      boot_idx  <- sample(1:n, n, replace = TRUE)
      X_boot    <- X_mat[boot_idx, , drop = FALSE]
      y_boot    <- y[boot_idx]
      data_boot <- data_df[boot_idx, ]
      
      if (length(unique(y_boot)) < 2) {
        return(list(status = "skip_class"))
      }
      
      # 2. Run stability-filtered elastic net (100 internal reps)
      boot_rep_selections <- list()
      for (internal_rep in 1:n_internal_reps) {
        cv_internal <- cv.glmnet(
          x = X_boot, y = y_boot, family = "binomial", alpha = 0.5,
          nfolds = 10, type.measure = "auc", weights = NULL
        )
        cv_coef <- coef(cv_internal, s = "lambda.min")
        internal_sel <- rownames(cv_coef)[cv_coef[, 1] != 0]
        internal_sel <- internal_sel[internal_sel != "(Intercept)"]
        boot_rep_selections[[internal_rep]] <- internal_sel
      }
      
      # Apply stability filter (50/100 = 50%)
      all_boot_internal_vars <- unique(unlist(boot_rep_selections))
      if (length(all_boot_internal_vars) == 0) {
        return(list(status = "ok", auc_opt = 0, brier_opt = 0,
                    sel_vars = character(0)))
      }
      internal_freq <- sapply(all_boot_internal_vars, function(v)
        sum(sapply(boot_rep_selections, function(s) v %in% s)))
      sel_boot <- names(internal_freq[internal_freq >= stability_threshold])
      
      if (length(sel_boot) == 0) {
        return(list(status = "ok", auc_opt = 0, brier_opt = 0,
                    sel_vars = character(0)))
      }
      
      # 3. Fit Firth on bootstrap sample
      formula_boot <- as.formula(paste(outcome_var, "~",
                                       paste(sel_boot, collapse = " + ")))
      firth_boot   <- logistf(formula_boot, data = data_boot, pl = FALSE,
                              control = logistf.control(maxit = 100))
      
      # 4. Performance on bootstrap sample
      p_boot_on_boot <- predict(firth_boot, type = "response")
      if (length(unique(p_boot_on_boot)) <= 1) {
        return(list(status = "skip_pred"))
      }
      auc_boot   <- as.numeric(auc(roc(y_boot, p_boot_on_boot, quiet = TRUE)))
      brier_boot <- mean((p_boot_on_boot - y_boot)^2)
      
      # 5. Performance on original data
      p_boot_on_orig <- predict(firth_boot, newdata = data_df, type = "response")
      if (length(unique(p_boot_on_orig)) <= 1) {
        return(list(status = "skip_pred"))
      }
      auc_orig   <- as.numeric(auc(roc(y, p_boot_on_orig, quiet = TRUE)))
      brier_orig <- mean((p_boot_on_orig - y)^2)
      
      # 6. Optimism
      return(list(status = "ok",
                  auc_opt   = auc_boot - auc_orig,
                  brier_opt = brier_boot - brier_orig,
                  sel_vars  = sel_boot))
      
    }, error = function(e) {
      return(list(status = "error", msg = conditionMessage(e)))
    })
    
    result
  }
  
  
  t_end <- Sys.time()
  
  # --- Collect results ---
  auc_optimism   <- numeric()
  brier_optimism <- numeric()
  vars_selected_per_boot <- list()
  successful_b   <- 0
  error_count    <- 0
  
  for (b in 1:B) {
    res <- boot_results[[b]]
    if (is.null(res) || inherits(res, "error")) {
      error_count <- error_count + 1
      next
    }
    if (res$status == "ok") {
      auc_optimism   <- c(auc_optimism, res$auc_opt)
      brier_optimism <- c(brier_optimism, res$brier_opt)
      vars_selected_per_boot[[b]] <- res$sel_vars
      successful_b <- successful_b + 1
    } else if (res$status == "error") {
      error_count <- error_count + 1
    }
  }
  
  if (length(auc_optimism) == 0) {
    cat("  WARNING: No successful bootstrap iterations!\n\n")
    return(NULL)
  }
  
  mean_auc_opt    <- mean(auc_optimism)
  mean_brier_opt  <- mean(brier_optimism)
  corrected_auc   <- auc_apparent - mean_auc_opt
  corrected_brier <- brier_apparent - mean_brier_opt
  
  # Variable selection frequency
  all_boot_vars <- unlist(vars_selected_per_boot)
  if (length(all_boot_vars) > 0) {
    boot_var_freq <- sort(table(all_boot_vars) / successful_b, decreasing = TRUE)
  } else {
    boot_var_freq <- NULL
  }
  
  n_vars_per_boot <- sapply(vars_selected_per_boot, function(x) {
    if (is.null(x)) return(NA) else return(length(x))
  })
  n_vars_valid <- n_vars_per_boot[!is.na(n_vars_per_boot)]
  
  runtime_mins <- as.numeric(difftime(t_end, t_start, units = "mins"))
  
  cat("\n  === RESULTS ===\n")
  cat("  Apparent AUC:                    ", round(auc_apparent, 3), "\n")
  cat("  Pipeline AUC optimism:           ", round(mean_auc_opt, 3),
      " (SD =", round(sd(auc_optimism), 3), ")\n")
  cat("  Pipeline-corrected AUC:          ", round(corrected_auc, 3), "\n")
  cat("\n  Apparent Brier:                  ", round(brier_apparent, 4), "\n")
  cat("  Pipeline Brier optimism:         ", round(mean_brier_opt, 4),
      " (SD =", round(sd(brier_optimism), 4), ")\n")
  cat("  Pipeline-corrected Brier:        ", round(corrected_brier, 4), "\n")
  cat("\n  Successful resamples:            ", successful_b, "/", B, "\n")
  cat("  Errors:                          ", error_count, "\n")
  if (length(n_vars_valid) > 0) {
    cat("  Median vars selected per boot:   ", median(n_vars_valid), "\n")
    cat("  Range vars selected per boot:    ",
        min(n_vars_valid), "-", max(n_vars_valid), "\n")
  }
  cat("  Runtime:                         ", round(runtime_mins, 1), " min (",
      round(runtime_mins / 60, 1), " hours)\n")
  cat("  Finished at:                     ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  
  if (!is.null(boot_var_freq) && length(boot_var_freq) > 0) {
    cat("\n  Variable selection frequency across bootstrap:\n")
    top_n <- min(15, length(boot_var_freq))
    for (k in 1:top_n) {
      cat(sprintf("    %-50s %.0f%%\n",
                  names(boot_var_freq)[k], boot_var_freq[k] * 100))
    }
    if (length(boot_var_freq) > top_n)
      cat("    ... and", length(boot_var_freq) - top_n, "more\n")
  }
  
  cat("\n")
  
  return(list(
    apparent_auc         = auc_apparent,
    mean_auc_optimism    = mean_auc_opt,
    corrected_auc        = corrected_auc,
    apparent_brier       = brier_apparent,
    mean_brier_optimism  = mean_brier_opt,
    corrected_brier      = corrected_brier,
    n_successful         = successful_b,
    n_errors             = error_count,
    boot_var_freq        = boot_var_freq,
    median_vars_selected = if (length(n_vars_valid) > 0) median(n_vars_valid) else NA,
    range_vars_selected  = if (length(n_vars_valid) > 0) range(n_vars_valid) else c(NA, NA),
    runtime_min          = runtime_mins
  ))
}

# --- Run for all 6 models with checkpoints ---

cat("Starting full pipeline bootstrap for 6 models...\n")
cat("Expected runtime: ~30-40 hours total\n\n")

pipeline_results <- list()

pipeline_results$m1 <- bootstrap_full_pipeline(
  X_mat = X_matrix, y = data_complete$outcome_any_clinical,
  data_df = data_complete, outcome_var = "outcome_any_clinical",
  selected_vars_original = all_selected_vars$any_clinical,
  model_name = "Model 1: Any Clinical", B = 200,
  use_weights = FALSE)
saveRDS(pipeline_results, "pipeline_checkpoint.rds")
cat(">>> Checkpoint saved after Model 1 <<<\n\n")

pipeline_results$m2 <- bootstrap_full_pipeline(
  X_mat = X_matrix, y = data_complete$outcome_any_ptsd,
  data_df = data_complete, outcome_var = "outcome_any_ptsd",
  selected_vars_original = all_selected_vars$any_ptsd,
  model_name = "Model 2: Any PTSD", B = 200,
  use_weights = FALSE)
saveRDS(pipeline_results, "pipeline_checkpoint.rds")
cat(">>> Checkpoint saved after Model 2 <<<\n\n")

pipeline_results$m3 <- bootstrap_full_pipeline(
  X_mat = X_matrix, y = data_complete$outcome_any_hppd,
  data_df = data_complete, outcome_var = "outcome_any_hppd",
  selected_vars_original = all_selected_vars$any_hppd,
  model_name = "Model 3: Any HPPD", B = 200,
  use_weights = FALSE)
saveRDS(pipeline_results, "pipeline_checkpoint.rds")
cat(">>> Checkpoint saved after Model 3 <<<\n\n")

pipeline_results$m4 <- bootstrap_full_pipeline(
  X_mat = X_ptsd_only, y = y_ptsd_only,
  data_df = data_complete[data_complete$group_test %in% c(0, 1), ],
  outcome_var = "outcome_ptsd_only",
  selected_vars_original = all_selected_vars$ptsd_only,
  model_name = "Model 4: PTSD-only", B = 200,
  use_weights = FALSE)
saveRDS(pipeline_results, "pipeline_checkpoint.rds")
cat(">>> Checkpoint saved after Model 4 <<<\n\n")

pipeline_results$m5 <- bootstrap_full_pipeline(
  X_mat = X_hppd_only, y = y_hppd_only,
  data_df = data_complete[data_complete$group_test %in% c(0, 2), ],
  outcome_var = "outcome_hppd_only",
  selected_vars_original = all_selected_vars$hppd_only,
  model_name = "Model 5: HPPD-only", B = 200,
  use_weights = FALSE)
saveRDS(pipeline_results, "pipeline_checkpoint.rds")
cat(">>> Checkpoint saved after Model 5 <<<\n\n")

pipeline_results$m6 <- bootstrap_full_pipeline(
  X_mat = X_both, y = y_both,
  data_df = data_complete[data_complete$group_test %in% c(0, 3), ],
  outcome_var = "outcome_both",
  selected_vars_original = all_selected_vars$both,
  model_name = "Model 6: Comorbid", B = 200,
  use_weights = FALSE)
saveRDS(pipeline_results, "pipeline_checkpoint.rds")
cat(">>> Checkpoint saved after Model 6 <<<\n\n")

# --- Comparison table: Firth-only vs. full pipeline optimism ---

cat("\n", rep("=", 80), "\n", sep = "")
cat("COMPARISON: FIRTH-ONLY vs FULL PIPELINE OPTIMISM CORRECTION\n")
cat(rep("=", 80), "\n\n", sep = "")

pipeline_comparison <- data.frame(
  Model = c("1. Any Clinical", "2. Any PTSD", "3. Any HPPD",
            "4. PTSD-only", "5. HPPD-only", "6. Comorbid"),
  Apparent_AUC = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$apparent_auc, 3) else NA }),
  Firth_Corrected_AUC = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$corrected_auc, 3) else NA }),
  Firth_Optimism = sapply(paste0("m", 1:6), function(mn) {
    x <- optimism_results[[mn]]; if (!is.null(x)) round(x$mean_auc_optimism, 3) else NA }),
  Pipeline_Corrected_AUC = sapply(paste0("m", 1:6), function(mn) {
    x <- pipeline_results[[mn]]; if (!is.null(x)) round(x$corrected_auc, 3) else NA }),
  Pipeline_Optimism = sapply(paste0("m", 1:6), function(mn) {
    x <- pipeline_results[[mn]]; if (!is.null(x)) round(x$mean_auc_optimism, 3) else NA }),
  Additional_Optimism = sapply(1:6, function(i) {
    pr <- pipeline_results[[paste0("m", i)]]; or <- optimism_results[[paste0("m", i)]]
    if (!is.null(pr) && !is.null(or)) round(pr$mean_auc_optimism - or$mean_auc_optimism, 3) else NA }),
  Median_Vars_Boot = sapply(paste0("m", 1:6), function(mn) {
    x <- pipeline_results[[mn]]; if (!is.null(x)) x$median_vars_selected else NA }),
  Runtime_Min = sapply(paste0("m", 1:6), function(mn) {
    x <- pipeline_results[[mn]]; if (!is.null(x)) round(x$runtime_min, 1) else NA })
)

print(pipeline_comparison, row.names = FALSE)

cat("\nInterpretation:\n")
cat("  Additional_Optimism = how much extra optimism the variable selection step adds\n")
cat("  Values near 0 = EN selection is stable and not inflating performance\n")
cat("  Large positive values = EN selection is contributing to overfitting\n\n")

total_runtime <- sum(sapply(paste0("m", 1:6), function(mn) {
  x <- pipeline_results[[mn]]; if (!is.null(x)) x$runtime_min else 0 }))
cat("Total pipeline runtime:", round(total_runtime, 1), "min (",
    round(total_runtime / 60, 1), "hours)\n\n")

write.csv(pipeline_comparison, "Bootstrap_Pipeline_Comparison.csv", row.names = FALSE)
cat("Saved to: Bootstrap_Pipeline_Comparison.csv\n\n")

# 19. VARIABLE SELECTION STABILITY ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("VARIABLE SELECTION STABILITY ACROSS CV REPETITIONS\n")
cat(rep("=", 80), "\n\n", sep = "")

stability_results <- list()
model_names  <- c("any_clinical", "any_ptsd", "any_hppd",
                  "ptsd_only", "hppd_only", "both")
model_labels <- c("Model 1: Any Clinical", "Model 2: Any PTSD",
                  "Model 3: Any HPPD", "Model 4: PTSD-only",
                  "Model 5: HPPD-only", "Model 6: Comorbid")

for (i in seq_along(model_names)) {
  mn  <- model_names[i]; ml <- model_labels[i]
  res <- all_results[[mn]]

  cat(ml, "\n")

  sf <- apply_stability_filter(res, threshold = 1, lambda_choice = "lambda.min")
  freq     <- sf$freq
  all_vars <- names(freq)

  if (length(all_vars) == 0) {
    cat("  No variables selected in any repetition\n\n")
    stability_results[[mn]] <- data.frame(
      Model = ml, Variable = "None", Times_Selected = 0,
      Out_of = length(res$repeated_models), Frequency = 0,
      In_Final_Model = FALSE)
    next
  }

  n_reps     <- length(res$repeated_models)
  freq_table <- data.frame(
    Model    = ml,
    Variable = all_vars,
    Times_Selected = as.integer(freq),
    Out_of   = n_reps, stringsAsFactors = FALSE
  )
  freq_table$Frequency      <- freq_table$Times_Selected / n_reps
  freq_table$In_Final_Model <- freq_table$Variable %in% res$selected_vars
  freq_table <- freq_table[order(-freq_table$Times_Selected,
                                 freq_table$Variable), ]

  for (j in 1:nrow(freq_table)) {
    marker <- ifelse(freq_table$In_Final_Model[j], " v", "")
    cat(sprintf("    %-50s %d/%d (%.0f%%)%s\n",
                freq_table$Variable[j], freq_table$Times_Selected[j],
                n_reps, freq_table$Frequency[j] * 100, marker))
  }
  cat("\n")
  stability_results[[mn]] <- freq_table
}

stability_all <- do.call(rbind, stability_results)
rownames(stability_all) <- NULL
write.csv(stability_all, "Variable_Selection_Stability.csv", row.names = FALSE)
cat("Saved to: Variable_Selection_Stability.csv\n\n")

# 20. SENSITIVITY ANALYSIS: WEIGHTED (MODELS 3, 5, 6 ONLY) ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("SENSITIVITY ANALYSIS: WEIGHTED ELASTIC NET\n")
cat("(Only for models with prevalence <=", WEIGHT_THRESHOLD, "%: 3, 5, 6)\n")
cat(rep("=", 80), "\n\n", sep = "")

weighted_model_configs <- list(
  list(name = "any_hppd",  label = "Model 3: Any HPPD",
       X = X_matrix,    y = data_complete$outcome_any_hppd),
  list(name = "hppd_only", label = "Model 5: HPPD-only",
       X = X_hppd_only, y = y_hppd_only),
  list(name = "both",      label = "Model 6: Comorbid",
       X = X_both,       y = y_both)
)

sensitivity_weighted <- list()
all_selected_vars_weighted <- list()

for (cfg in weighted_model_configs) {
  result_w <- run_elastic_net(
    cfg$X, cfg$y,
    paste0(cfg$label, " [WEIGHTED SENSITIVITY]"),
    lambda_choice = "lambda.min",
    force_weighted = TRUE
  )
  sensitivity_weighted[[cfg$name]] <- result_w
  
  sf_w <- apply_stability_filter(result_w, STABILITY_THRESHOLD, "lambda.min")
  
  cat("  Stability-filtered (threshold ", STABILITY_THRESHOLD, "/100): ",
      length(sf_w$retained), " vars retained\n", sep = "")
  if (length(sf_w$retained) > 0) {
    for (v in sf_w$retained) {
      cat(sprintf("    %-50s %d/100\n", v, sf_w$freq[v]))
    }
  }
  cat("\n")
  
  all_selected_vars_weighted[[cfg$name]] <- sf_w$retained
  sensitivity_weighted[[cfg$name]]$selected_vars <- sf_w$retained
  sensitivity_weighted[[cfg$name]]$n_vars <- length(sf_w$retained)
}

# 21. COMPARISON: UNWEIGHTED (PRIMARY) vs WEIGHTED (SENSITIVITY) ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("COMPARISON: UNWEIGHTED (PRIMARY) vs WEIGHTED (SENSITIVITY)\n")
cat("(Models 3, 5, 6)\n")
cat(rep("=", 80), "\n\n", sep = "")

comparison_rows <- list()
for (cfg in weighted_model_configs) {
  mn <- cfg$name
  ml <- cfg$label
  vars_primary  <- all_selected_vars[[mn]]
  vars_w_sens   <- all_selected_vars_weighted[[mn]]
  all_v         <- union(vars_primary, vars_w_sens)
  
  if (length(all_v) == 0) {
    comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
      Model = ml, Variable = "No variables selected",
      In_Primary_Unweighted = FALSE, In_Sensitivity_Weighted = FALSE,
      Agreement = TRUE)
    next
  }
  for (v in all_v) {
    comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
      Model = ml, Variable = v,
      In_Primary_Unweighted   = v %in% vars_primary,
      In_Sensitivity_Weighted = v %in% vars_w_sens,
      Agreement = (v %in% vars_primary) == (v %in% vars_w_sens))
  }
  
  shared   <- intersect(vars_primary, vars_w_sens)
  only_pri <- setdiff(vars_primary, vars_w_sens)
  only_w   <- setdiff(vars_w_sens, vars_primary)
  
  cat(ml, "\n")
  cat("  Primary (unweighted):", length(vars_primary),
      "| Sensitivity (weighted):", length(vars_w_sens),
      "| Shared:", length(shared), "\n")
  if (length(all_v) > 0)
    cat("  Jaccard similarity:",
        round(length(shared) / length(all_v), 3), "\n")
  if (length(only_pri) > 0)
    cat("  Only in primary:", paste(only_pri, collapse = ", "), "\n")
  if (length(only_w) > 0)
    cat("  Only in weighted:", paste(only_w, collapse = ", "), "\n")
  cat("\n")
}

comparison_table <- do.call(rbind, comparison_rows)
rownames(comparison_table) <- NULL
write.csv(comparison_table, "Sensitivity_Unweighted_vs_Weighted.csv",
          row.names = FALSE)
cat("Saved to: Sensitivity_Unweighted_vs_Weighted.csv\n\n")

# 22. SENSITIVITY ANALYSIS: LAMBDA.1SE (ALL 6 MODELS) ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("SENSITIVITY ANALYSIS: LAMBDA.1SE VARIABLE SELECTION\n")
cat(rep("=", 80), "\n\n", sep = "")

sensitivity_lambda1se <- list()
all_selected_vars_1se <- list()

# Model configs for lambda.1se (all 6 models)
lambda1se_configs <- list(
  list(name = "any_clinical", label = "Model 1: Any Clinical",
       X = X_matrix,     y = data_complete$outcome_any_clinical),
  list(name = "any_ptsd",     label = "Model 2: Any PTSD",
       X = X_matrix,     y = data_complete$outcome_any_ptsd),
  list(name = "any_hppd",     label = "Model 3: Any HPPD",
       X = X_matrix,     y = data_complete$outcome_any_hppd),
  list(name = "ptsd_only",    label = "Model 4: PTSD-only",
       X = X_ptsd_only,  y = y_ptsd_only),
  list(name = "hppd_only",    label = "Model 5: HPPD-only",
       X = X_hppd_only,  y = y_hppd_only),
  list(name = "both",         label = "Model 6: Comorbid",
       X = X_both,        y = y_both)
)

for (cfg in lambda1se_configs) {
  result_1se <- run_elastic_net(
    cfg$X, cfg$y,
    paste0(cfg$label, " [lambda.1se SENSITIVITY]"),
    lambda_choice = "lambda.1se"
  )
  sensitivity_lambda1se[[cfg$name]] <- result_1se

  # Apply stability filtering
  sf_1se <- apply_stability_filter(result_1se, STABILITY_THRESHOLD, "lambda.1se")

  cat("  Stability-filtered (threshold ", STABILITY_THRESHOLD, "/100): ",
      length(sf_1se$retained), " vars retained\n", sep = "")
  if (length(sf_1se$retained) > 0) {
    for (v in sf_1se$retained) {
      cat(sprintf("    %-50s %d/100\n", v, sf_1se$freq[v]))
    }
  }
  cat("\n")

  all_selected_vars_1se[[cfg$name]] <- sf_1se$retained
  sensitivity_lambda1se[[cfg$name]]$selected_vars <- sf_1se$retained
  sensitivity_lambda1se[[cfg$name]]$n_vars <- length(sf_1se$retained)
}

# Comparison: lambda.min vs lambda.1se
cat("\n--- COMPARISON: lambda.min vs lambda.1se ---\n\n")

lambda_comparison_rows <- list()
for (cfg in lambda1se_configs) {
  mn <- cfg$name
  ml <- cfg$label
  vars_min <- all_selected_vars[[mn]]
  vars_1se <- all_selected_vars_1se[[mn]]
  all_v    <- union(vars_min, vars_1se)
  shared   <- intersect(vars_min, vars_1se)
  only_min <- setdiff(vars_min, vars_1se)
  only_1se <- setdiff(vars_1se, vars_min)

  cat(ml, "\n")
  cat("  lambda.min:", length(vars_min), "| lambda.1se:", length(vars_1se),
      "| Shared:", length(shared), "\n")
  if (length(all_v) > 0)
    cat("  Jaccard similarity:",
        round(length(shared) / length(all_v), 3), "\n")
  if (length(only_min) > 0)
    cat("  Only in lambda.min:", paste(only_min, collapse = ", "), "\n")
  if (length(only_1se) > 0)
    cat("  Only in lambda.1se:", paste(only_1se, collapse = ", "), "\n")
  cat("\n")

  if (length(all_v) == 0) {
    lambda_comparison_rows[[length(lambda_comparison_rows) + 1]] <- data.frame(
      Model = ml, Variable = "No variables selected",
      In_Lambda_Min = FALSE, In_Lambda_1SE = FALSE, Agreement = TRUE)
    next
  }
  for (v in all_v) {
    lambda_comparison_rows[[length(lambda_comparison_rows) + 1]] <- data.frame(
      Model = ml, Variable = v,
      In_Lambda_Min = v %in% vars_min,
      In_Lambda_1SE = v %in% vars_1se,
      Agreement     = (v %in% vars_min) == (v %in% vars_1se))
  }
}

lambda_comparison_table <- do.call(rbind, lambda_comparison_rows)
rownames(lambda_comparison_table) <- NULL
write.csv(lambda_comparison_table, "Sensitivity_LambdaMin_vs_Lambda1SE.csv",
          row.names = FALSE)
cat("Saved to: Sensitivity_LambdaMin_vs_Lambda1SE.csv\n\n")

# 23. SAVE ALL RESULTS ----

if (!exists("optimism_results"))    optimism_results    <- list()
if (!exists("pipeline_results"))    pipeline_results    <- list()
if (!exists("pipeline_comparison")) pipeline_comparison <- data.frame()

save(all_results, all_selected_vars, data_complete, X_matrix,
     summary_table, sensitivity_results,
     vif_results, calibration_results, optimism_results,
     pipeline_results, pipeline_comparison,    # <-- ADD THESE TWO
     stability_results,
     sensitivity_weighted, all_selected_vars_weighted, comparison_table,
     sensitivity_lambda1se, all_selected_vars_1se, lambda_comparison_table,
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
    subs_others_count_std                = "Number of substances used",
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

    # --- Labels ---
    df$label <- sapply(df$Variable, get_label)

    # --- BH-bold: wrap label in **bold** markdown if BH-corrected p < .05 ---
    if ("p_adjusted_BH" %in% names(df)) {
      df$is_bh_sig <- !is.na(df$p_adjusted_BH) & df$p_adjusted_BH < 0.05
    } else {
      df$is_bh_sig <- FALSE
    }
    df$label_fmt <- ifelse(df$is_bh_sig,
                           paste0("**", df$label, "**"),
                           df$label)

    # --- Sort and assign y positions ---
    df <- df[order(df$OR, decreasing = TRUE), ]
    df$y <- seq(nrow(df), 1)

    # --- Significance stars (raw p) ---
    df$stars <- ifelse(df$p_value < 0.001, "***",
                       ifelse(df$p_value < 0.01,  "**",
                              ifelse(df$p_value < 0.05,  "*", "")))

    # --- BH dagger marker ---
    df$bh_marker <- ifelse(df$is_bh_sig, "\u2020", "")

    # --- OR label for right side ---
    df$or_label <- paste0(
      sprintf("%.2f (%.2f\u2013%.2f)", df$OR, df$OR_Lower, df$OR_Upper),
      df$stars, df$bh_marker
    )

    # --- Axis scaling ---
    all_breaks <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200)
    raw_min    <- min(df$OR_Lower, na.rm = TRUE)
    raw_max    <- max(df$OR_Upper, na.rm = TRUE)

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
      truncated_upper = OR_Upper > x_max,
      truncated_lower = OR_Lower < x_min
    )

    fig_h <- max(4.5, nrow(df) * 0.30 + 1.5)

    # --- Build plot ---
    p <- ggplot(df, aes(y = y)) +

      # Reference line at OR = 1
      geom_vline(xintercept = 1, linetype = "dashed",
                 color = "black", linewidth = 0.4) +

      # CI segments
      geom_segment(aes(x = lo_plot, xend = hi_plot, yend = y),
                   color = "black", linewidth = 0.55) +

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

      # Point estimates
      geom_point(aes(x = or_plot), shape = 16, size = 2.2, color = "black") +

      # OR labels on right side - use richtext for bold BH-sig
      ggtext::geom_richtext(
        aes(x = label_x, label = ifelse(is_bh_sig,
                                        paste0("<b>", or_label, "</b>"),
                                        or_label)),
        hjust = 0, size = 2.8, color = "black",
        family = "Times New Roman",
        fill = NA, label.color = NA, label.padding = unit(0, "pt")
      ) +

      # Axis scales
      scale_x_log10(breaks = breaks, labels = breaks,
                    expand = expansion(mult = c(0, 0.05))) +
      coord_cartesian(xlim = c(x_min, label_x * 3.0), clip = "off") +

      # Y-axis: use label_fmt (with **bold** markdown for BH-sig)
      scale_y_continuous(breaks = df$y, labels = df$label_fmt,
                         limits = c(0.4, y_top), expand = c(0, 0)) +

      # Column headers
      annotate("text", x = x_min, y = y_top - 0.1,
               label = "Variable", hjust = 0, fontface = "bold",
               size = 3.2, family = "Times New Roman") +
      annotate("text", x = label_x, y = y_top - 0.1,
               label = "OR (95% CI)", hjust = 0, fontface = "bold",
               size = 3.2, family = "Times New Roman") +
      annotate("segment", x = x_min, xend = label_x * 2.5,
               y = y_top - 0.55, yend = y_top - 0.55,
               color = "black", linewidth = 0.4) +

      # Title and x-axis label
      labs(title = title, x = "Odds Ratio (95% CI)", y = NULL) +

      # Theme
      theme_classic(base_size = 11, base_family = "Times New Roman") +
      theme(
        plot.title   = element_text(face = "bold", hjust = 0.5,
                                    size = 12, margin = margin(b = 10)),
        axis.title.x = element_text(size = 11, margin = margin(t = 8)),
        # element_markdown for bold y-axis labels
        axis.text.y  = ggtext::element_markdown(hjust = 1, size = 9.5,
                                                color = "black",
                                                family = "Times New Roman"),
        axis.text.x  = element_text(size = 9.5, color = "black"),
        axis.line.y  = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid   = element_blank(),
        plot.margin  = margin(10, 200, 10, 10)
      )

    # Footnote
    footnote <- paste0("* p < .05  ** p < .01  *** p < .001  ",
                       "\u2020 BH-corrected p < .05  Bold = BH-corrected p < .05")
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

  # Run forest plots for all 6 models
  forest_models <- list(
    list(file   = "Firth_1_AnyClinical.csv",
         title  = "Any Clinical vs Subclinical",
         output = "ForestPlot_AnyClinical.pdf"),
    list(file   = "Firth_2_AnyPTSD.csv",
         title  = "Any PTSD vs No PTSD",
         output = "ForestPlot_AnyPTSD.pdf"),
    list(file   = "Firth_3_AnyHPPD.csv",
         title  = "Any HPPD vs No HPPD",
         output = "ForestPlot_AnyHPPD.pdf"),
    list(file   = "Firth_4_PTSDonly.csv",
         title  = "PTSD-only vs Subclinical",
         output = "ForestPlot_PTSDonly.pdf"),
    list(file   = "Firth_5_HPPDonly.csv",
         title  = "HPPD-only vs Subclinical",
         output = "ForestPlot_HPPDonly.pdf"),
    list(file   = "Firth_6_Comorbid.csv",
         title  = "Comorbid vs Subclinical",
         output = "ForestPlot_Comorbid.pdf")
  )

  for (m in forest_models) {
    tryCatch(
      create_forest_plot(m$file, m$title, m$output),
      error = function(e) cat("  ERROR:", conditionMessage(e), "\n\n")
    )
  }

  cat("Note: Models with only 1 predictor produce a single-row forest plot.\n")
  cat("Consider reporting those in text instead.\n\n")

} else {
  cat("SKIP_PLOTS = TRUE: Forest plots skipped.\n\n")
}

# 25. FINAL SUMMARY ----

cat("\n", rep("=", 80), "\n", sep = "")
cat("ANALYSIS COMPLETE\n")
cat(rep("=", 80), "\n\n", sep = "")

cat("Files created:\n")
cat("  1.  ElasticNet_Fixed_Alpha_Results.RData\n")
cat("  2.  Firth_1_AnyClinical.csv  (incl. BH-corrected p-values)\n")
cat("  3.  Firth_2_AnyPTSD.csv\n")
cat("  4.  Firth_3_AnyHPPD.csv\n")
cat("  5.  Firth_4_PTSDonly.csv\n")
cat("  6.  Firth_5_HPPDonly.csv\n")
cat("  7.  Firth_6_Comorbid.csv\n")
cat("  8.  Sensitivity_MinDetectableOR.csv\n")
cat("  9.  Calibration_Summary.csv + PNGs (if SKIP_PLOTS = FALSE)\n")
cat("  10. Bootstrap_Optimism_Summary.csv (if bootstrap enabled)\n")
cat("  11. Bootstrap_Pipeline_Comparison.csv (if bootstrap enabled)\n")
cat("  12. Variable_Selection_Stability.csv\n")
cat("  13. Sensitivity_Weighted_vs_Unweighted.csv (Models 3, 5, 6)\n")
cat("  14. Sensitivity_LambdaMin_vs_Lambda1SE.csv (all models)\n")
cat("  15. Full_Analysis_Results.RData\n")
cat("  16. ForestPlot_*.pdf x 6 (if SKIP_PLOTS = FALSE)\n\n")

cat("Key settings:\n")
cat("  - alpha = 0.5 (standard elastic net)\n")
cat("  - 100-repeated 10-fold CV, lambda.min (primary)\n")
cat("  - Primary analysis: all models unweighted\n")
cat("  - Stability threshold:", STABILITY_THRESHOLD, "/100 reps\n")
cat("  - BH correction applied per model (within-model)\n")
cat("  - Forest plots: * raw p  dagger BH-corrected p\n")
cat("  - Sensitivity analyses: weighted (Models 3, 5, 6 at <=", WEIGHT_THRESHOLD, "%), lambda.1se (all)\n")
cat("  - Bootstrap: if(FALSE) wrapper - remove to enable\n\n")

cat("Models weighted (prevalence <=", WEIGHT_THRESHOLD, "%):\n")
for (i in seq_along(model_names_list)) {
  mn <- model_names_list[i]
  ml <- model_labels_list[i]
  w  <- all_results[[mn]]$used_weights
  p  <- round(all_results[[mn]]$prevalence, 1)
  cat("  ", ml, ": ", p, "% -> ", ifelse(w, "WEIGHTED", "unweighted"), "\n", sep = "")
}

cat("\nScript completed successfully!\n")
