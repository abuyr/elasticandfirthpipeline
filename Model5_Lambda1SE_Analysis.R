# =============================================================================
# MODEL 5 (HPPD-only vs Subclinical) — LAMBDA.1SE SENSITIVITY ANALYSIS
# Assumes the main script has already been run in this R session,
# so data_complete, X_hppd_only, y_hppd_only, and all functions are available.
# =============================================================================

cat("\n", rep("=", 80), "\n", sep = "")
cat("MODEL 5: HPPD-only — LAMBDA.1SE SENSITIVITY ANALYSIS\n")
cat(rep("=", 80), "\n\n", sep = "")

# -----------------------------------------------------------------------------
# STEP 1: RE-RUN ELASTIC NET WITH LAMBDA.1SE TO GET STABLE VARIABLE SET
# (uses apply_stability_filter already defined in main script)
# -----------------------------------------------------------------------------

cat("--- Step 1: Elastic net with lambda.1se ---\n\n")

result_m5_1se <- run_elastic_net(
  X_hppd_only, y_hppd_only,
  "Model 5: HPPD-only vs Subclinical [lambda.1se]",
  lambda_choice = "lambda.1se"
)

sf_m5_1se <- apply_stability_filter(result_m5_1se, STABILITY_THRESHOLD, "lambda.1se")
vars_m5_1se <- sf_m5_1se$retained

cat("\nStability-filtered variables (threshold", STABILITY_THRESHOLD, "/100):\n")
for (v in vars_m5_1se) {
  cat(sprintf("  %-50s %d/100\n", v, sf_m5_1se$freq[v]))
}
cat("\nTotal retained:", length(vars_m5_1se), "variables\n\n")

# CV AUC from lambda.1se elastic net
cat("CV AUC (lambda.1se):", round(result_m5_1se$cv_auc, 4),
    "+-", round(result_m5_1se$cv_auc_sd, 4), "\n\n")

# -----------------------------------------------------------------------------
# STEP 2: FIRTH REGRESSION WITH LAMBDA.1SE VARIABLES
# -----------------------------------------------------------------------------

cat("--- Step 2: Firth regression ---\n\n")

data_hppd_only <- data_complete[data_complete$group_test %in% c(0, 2), ]

firth_m5_1se <- run_firth(
  data      = data_hppd_only,
  outcome_var = "outcome_hppd_only",
  selected_vars = vars_m5_1se,
  model_name = "MODEL 5 (HPPD-only) — lambda.1se",
  filename   = "Firth_5_HPPDonly_lambda1se.csv"
)

# -----------------------------------------------------------------------------
# STEP 3: VIF
# -----------------------------------------------------------------------------

cat("--- Step 3: VIF diagnostics ---\n\n")

vif_m5_1se <- compute_vif_for_firth(
  data        = data_hppd_only,
  outcome_var = "outcome_hppd_only",
  selected_vars = vars_m5_1se,
  model_name  = "Model 5 (lambda.1se)"
)

# -----------------------------------------------------------------------------
# STEP 4: CALIBRATION (Brier score, intercept, slope)
# -----------------------------------------------------------------------------

cat("--- Step 4: Calibration ---\n\n")

cal_m5_1se <- compute_calibration(
  firth_model = firth_m5_1se,
  data        = data_hppd_only,
  outcome_var = "outcome_hppd_only",
  model_name  = "Model 5 (HPPD-only, lambda.1se)"
)

# -----------------------------------------------------------------------------
# STEP 5: BOOTSTRAP OPTIMISM — FIRTH ONLY (B = 200)
# -----------------------------------------------------------------------------

cat("--- Step 5: Bootstrap optimism correction (Firth-only, B = 200) ---\n\n")

opt_m5_1se <- bootstrap_optimism_auc(
  firth_model   = firth_m5_1se,
  data          = data_hppd_only,
  outcome_var   = "outcome_hppd_only",
  selected_vars = vars_m5_1se,
  model_name    = "Model 5 (lambda.1se)",
  B             = 200
)

# -----------------------------------------------------------------------------
# STEP 6: FULL PIPELINE BOOTSTRAP — EN -> FIRTH WITH LAMBDA.1SE (B = 200)
# -----------------------------------------------------------------------------

cat("--- Step 6: Full pipeline bootstrap (EN -> Firth, lambda.1se, B = 200) ---\n\n")

# We need a version of bootstrap_full_pipeline that uses lambda.1se internally.
# The function below is adapted from the main script with lambda_choice = "lambda.1se".

bootstrap_full_pipeline_1se <- function(X_mat, y, data_df, outcome_var,
                                        selected_vars_original, model_name,
                                        B = 200) {

  if (length(selected_vars_original) == 0) {
    cat(model_name, ": Skipped (no variables selected)\n\n")
    return(NULL)
  }

  cat("--- ", model_name, " (B = ", B, ", full pipeline, lambda.1se, parallel) ---\n", sep = "")

  n <- nrow(X_mat)

  # Apparent performance using the lambda.1se Firth model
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
  cat("  Running", B, "full pipeline bootstrap resamples (parallel, lambda.1se)...\n")
  cat("  Started at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  t_start <- Sys.time()

  n_internal_reps     <- 100
  stability_threshold <- STABILITY_THRESHOLD

  cl <- makeCluster(N_CORES)
  on.exit({ stopCluster(cl); registerDoSEQ() }, add = TRUE)
  registerDoParallel(cl)
  registerDoRNG(42)

  boot_results <- foreach(
    b = 1:B,
    .packages  = c("glmnet", "logistf", "pROC"),
    .errorhandling = "pass",
    .export    = c("n_internal_reps", "stability_threshold")
  ) %dorng% {

    result <- tryCatch({
      boot_idx  <- sample(1:n, n, replace = TRUE)
      X_boot    <- X_mat[boot_idx, , drop = FALSE]
      y_boot    <- y[boot_idx]
      data_boot <- data_df[boot_idx, ]

      if (length(unique(y_boot)) < 2) return(list(status = "skip_class"))

      # Internal EN reps with lambda.1se
      boot_rep_selections <- list()
      for (internal_rep in 1:n_internal_reps) {
        cv_internal <- cv.glmnet(
          x = X_boot, y = y_boot, family = "binomial", alpha = 0.5,
          nfolds = 10, type.measure = "auc", weights = NULL
        )
        cv_coef      <- coef(cv_internal, s = "lambda.1se")   # <-- lambda.1se
        internal_sel <- rownames(cv_coef)[cv_coef[, 1] != 0]
        internal_sel <- internal_sel[internal_sel != "(Intercept)"]
        boot_rep_selections[[internal_rep]] <- internal_sel
      }

      # Stability filter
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

      # Firth on bootstrap sample
      formula_boot <- as.formula(paste(outcome_var, "~",
                                       paste(sel_boot, collapse = " + ")))
      firth_boot   <- logistf(formula_boot, data = data_boot, pl = FALSE,
                              control = logistf.control(maxit = 100))

      # Performance on bootstrap sample
      p_boot_on_boot <- predict(firth_boot, type = "response")
      if (length(unique(p_boot_on_boot)) <= 1) return(list(status = "skip_pred"))
      auc_boot   <- as.numeric(auc(roc(y_boot, p_boot_on_boot, quiet = TRUE)))
      brier_boot <- mean((p_boot_on_boot - y_boot)^2)

      # Performance on original data
      p_boot_on_orig <- predict(firth_boot, newdata = data_df, type = "response")
      if (length(unique(p_boot_on_orig)) <= 1) return(list(status = "skip_pred"))
      auc_orig   <- as.numeric(auc(roc(y, p_boot_on_orig, quiet = TRUE)))
      brier_orig <- mean((p_boot_on_orig - y)^2)

      return(list(status  = "ok",
                  auc_opt  = auc_boot - auc_orig,
                  brier_opt = brier_boot - brier_orig,
                  sel_vars = sel_boot))

    }, error = function(e) list(status = "error", msg = conditionMessage(e)))

    result
  }

  t_end <- Sys.time()

  # Collect results
  auc_optimism   <- numeric()
  brier_optimism <- numeric()
  vars_per_boot  <- list()
  successful_b   <- 0
  error_count    <- 0

  for (b in 1:B) {
    res <- boot_results[[b]]
    if (is.null(res) || inherits(res, "error")) { error_count <- error_count + 1; next }
    if (res$status == "ok") {
      auc_optimism   <- c(auc_optimism, res$auc_opt)
      brier_optimism <- c(brier_optimism, res$brier_opt)
      vars_per_boot[[b]] <- res$sel_vars
      successful_b <- successful_b + 1
    } else if (res$status == "error") {
      error_count <- error_count + 1
    }
  }

  if (length(auc_optimism) == 0) {
    cat("  WARNING: No successful bootstrap iterations!\n\n"); return(NULL)
  }

  mean_auc_opt    <- mean(auc_optimism)
  mean_brier_opt  <- mean(brier_optimism)
  corrected_auc   <- auc_apparent - mean_auc_opt
  corrected_brier <- brier_apparent - mean_brier_opt

  n_vars_per_boot <- sapply(vars_per_boot, function(x) if (is.null(x)) NA else length(x))
  n_vars_valid    <- n_vars_per_boot[!is.na(n_vars_per_boot)]
  runtime_mins    <- as.numeric(difftime(t_end, t_start, units = "mins"))

  cat("\n  === RESULTS (lambda.1se pipeline) ===\n")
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
    cat("  Range vars selected per boot:    ", min(n_vars_valid), "-", max(n_vars_valid), "\n")
  }
  cat("  Runtime:                         ", round(runtime_mins, 1), "min\n")
  cat("  Finished at:                     ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  return(list(
    apparent_auc        = auc_apparent,
    mean_auc_optimism   = mean_auc_opt,
    corrected_auc       = corrected_auc,
    apparent_brier      = brier_apparent,
    mean_brier_optimism = mean_brier_opt,
    corrected_brier     = corrected_brier,
    n_successful        = successful_b,
    n_errors            = error_count,
    median_vars_selected = if (length(n_vars_valid) > 0) median(n_vars_valid) else NA,
    range_vars_selected  = if (length(n_vars_valid) > 0) range(n_vars_valid) else c(NA, NA),
    runtime_min         = runtime_mins
  ))
}

pipeline_m5_1se <- bootstrap_full_pipeline_1se(
  X_mat                = X_hppd_only,
  y                    = y_hppd_only,
  data_df              = data_hppd_only,
  outcome_var          = "outcome_hppd_only",
  selected_vars_original = vars_m5_1se,
  model_name           = "Model 5: HPPD-only (lambda.1se)",
  B                    = 200
)

# -----------------------------------------------------------------------------
# STEP 7: SUMMARY TABLE FOR TABLE 3
# -----------------------------------------------------------------------------

cat("\n--- Step 7: Summary for Table 3 ---\n\n")

cat("MODEL 5 (lambda.1se) — values to enter in Table 3:\n\n")
cat(sprintf("  Variables selected (lambda.1se, stability-filtered): %d\n",
            length(vars_m5_1se)))
cat(sprintf("  CV AUC (Mean, SD):     %.3f (%.3f)\n",
            result_m5_1se$cv_auc, result_m5_1se$cv_auc_sd))
cat(sprintf("  AUC apparent:          %.3f\n",
            if (!is.null(opt_m5_1se)) opt_m5_1se$apparent_auc else NA))
cat(sprintf("  AUC optimism:          %.3f\n",
            if (!is.null(opt_m5_1se)) opt_m5_1se$mean_auc_optimism else NA))
cat(sprintf("  AUC corrected:         %.3f\n",
            if (!is.null(opt_m5_1se)) opt_m5_1se$corrected_auc else NA))
cat(sprintf("  Brier score:           %.4f\n",
            if (!is.null(cal_m5_1se)) cal_m5_1se$brier else NA))
cat(sprintf("  Brier scaled:          %.4f\n",
            if (!is.null(cal_m5_1se)) cal_m5_1se$brier_scaled else NA))
cat(sprintf("  Calibration intercept: %.3f\n",
            if (!is.null(cal_m5_1se)) cal_m5_1se$cal_intercept else NA))
cat(sprintf("  Calibration slope:     %.3f\n",
            if (!is.null(cal_m5_1se)) cal_m5_1se$cal_slope else NA))

# Save everything
save(result_m5_1se, vars_m5_1se, firth_m5_1se, vif_m5_1se,
     cal_m5_1se, opt_m5_1se, pipeline_m5_1se,
     file = "Model5_Lambda1SE_Results.RData")
cat("\nAll Model 5 lambda.1se results saved to: Model5_Lambda1SE_Results.RData\n\n")
