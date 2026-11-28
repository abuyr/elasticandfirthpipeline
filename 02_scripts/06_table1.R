# ==============================================================================
# 06_table1.R
# Table 1: descriptive statistics and group comparisons (N = 237)
#
#  - Data: 01_data/2003data_FROZEN.sav (rows with a valid group, N = 237)
#  - Continuous: M (SD); Welch ANOVA (unequal variances) + eta^2; if omnibus
#    p < .05: Games-Howell pairwise comparisons (consistent with Welch)
#  - Binary: n (%); Pearson chi^2 with Monte Carlo p (10,000 replications) +
#    Cramer's V; if omnibus p < .05: pairwise Fisher's exact tests, Holm-adjusted
#  - Superscripts generated automatically from the pairwise results:
#    c = significantly higher than Subclinical, d = significantly lower
#  - Flags (for the Table 1 note): omnibus p < .05 without any surviving
#    pairwise contrast; significant contrasts not involving Subclinical
#  - Motivation x setting rows: mean intention score among participants who
#    were in that setting (descriptive; the models keep using product terms)
#  - Coding check: observed totals vs. the published Table 1 (catches 0/1 vs 1/2
#    coding problems)
#
# All tests are descriptive (not corrected across the table).
# Usage: from 02_scripts/ (00_run_all.R does this) or with "Source" in RStudio.
# Output: 03_output/Table1_Frozen/Table1_Descriptives.xlsx
# ==============================================================================

# project root = parent of the folder of this script (02_scripts/..)
ROOT <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable() &&
            nzchar(rstudioapi::getSourceEditorContext()$path)) {
  normalizePath(file.path(dirname(rstudioapi::getSourceEditorContext()$path), ".."), winslash = "/")
} else normalizePath(file.path(getwd(), ".."), winslash = "/")   # run from 02_scripts/
DATA_DIR  <- file.path(ROOT, "01_data")
DATA_FILE <- "2003data_FROZEN.sav"
OUT_DIR   <- file.path(ROOT, "03_output", "Table1_Frozen")
MC_REPS   <- 10000

for (pkg in c("haven", "dplyr", "rstatix", "openxlsx")) if (!require(pkg, character.only = TRUE)) {
  install.packages(pkg); library(pkg, character.only = TRUE) }

data <- zap_labels(read_sav(file.path(DATA_DIR, DATA_FILE)))
data <- data[!is.na(data$group_test), ]
stopifnot("Expected N = 237" = nrow(data) == 237)
data$grp <- factor(data$group_test, 0:3, c("Subclinical", "PTSD-only", "HPPD-only", "Comorbid"))
GROUPS <- levels(data$grp)
cat("N =", nrow(data), "|", paste(GROUPS, table(data$grp), sep = " = ", collapse = ", "), "\n\n")

# ---- derived variables (as in 02_main_analysis.R) ---------------------------
data$group_size_cat <- dplyr::case_when(
  data$setting_others_numb == -9 ~ NA_real_,
  data$setting_others_numb == 1 ~ 0,
  data$setting_others_numb %in% c(2, 3) ~ 1,
  data$setting_others_numb %in% c(4, 5) ~ 2,
  data$setting_others_numb %in% c(6, 7) ~ 3)
data$group_small  <- as.numeric(data$group_size_cat == 1)
data$group_medium <- as.numeric(data$group_size_cat == 2)
data$group_large  <- as.numeric(data$group_size_cat == 3)
# gender in the frozen file: 1 = female, 2 = male, 3 and 4 = other (12 + 2)
stopifnot("gender must be coded 1-4" = all(data$gender %in% c(1, 2, 3, 4, NA)))
data$gender_f <- as.numeric(data$gender == 1); data$gender_m <- as.numeric(data$gender == 2)
data$gender_o <- as.numeric(data$gender %in% c(3, 4))
for (k in 1:6) data[[paste0("region_", k)]] <- as.numeric(data$region == k)

# ---- binary variables: which code means "yes" -------------------------------
# default: variables coded 0/1 -> 1 = yes. Variables coded 1/2 must be listed here.
YES_CODE <- c(diagnosis_other = 1,   # 1 = yes, 2 = no
              other_subs_alc = 2, other_subs_amph = 2, other_subs_cocaine = 2,
              other_subsr_opiate = 2, other_subs_benzo = 2, other_subs_disso = 2,
              other_subs_inhal = 2)   # SPSS preparation: 2 = yes
CODED_12 <- character()   # variables found with 1/2 coding (printed at the end)
to_yes <- function(var, expected = NULL) {
  x <- data[[var]]; vals <- sort(unique(na.omit(x)))
  if (all(vals %in% c(0, 1))) return(as.numeric(x))                       # 0/1 is unambiguous
  CODED_12 <<- unique(c(CODED_12, var))
  if (var %in% names(YES_CODE)) return(as.numeric(x == YES_CODE[[var]]))
  if (!is.null(expected) && length(vals) == 2) {                          # pick the code that reproduces Table 1
    hit <- vals[sapply(vals, function(v) sum(x == v, na.rm = TRUE) == expected)]
    if (length(hit) == 1) {
      cat(sprintf("  NOTE: %s coded %s; 'yes' = %s (reproduces n = %d)\n", var, paste(vals, collapse = "/"), hit, expected))
      return(as.numeric(x == hit))
    }
  }
  stop("Variable ", var, " has values ", paste(vals, collapse = "/"), " (counts: ",
       paste(sapply(vals, function(v) sum(x == v, na.rm = TRUE)), collapse = "/"),
       ") - add it to YES_CODE with the code that means 'yes'.")
}

# ---- table layout (rows as in the published Table 1) -------------------------
# type: "c" continuous, "b" binary; expected = published Table 1 total (n or M) for the coding check
ROWS <- list(
  list("Demographics & Background Characteristics", NULL),
  list("Age", "age", "c", 37.95),
  list("Education level (CASMIN)", "edu_casmin", "c", 2.73),
  list("Gender: Female", "gender_f", "b", 87),
  list("Gender: Male", "gender_m", "b", 136),
  list("Gender: Other", "gender_o", "b", 14),
  list("Region: Western Europe", "region_1", "b", 119),
  list("Region: Northern Europe", "region_2", "b", 31),
  list("Region: Northern America", "region_3", "b", 54),
  list("Region: Southern Europe", "region_4", "b", 7),
  list("Region: Australia/New Zealand", "region_5", "b", 10),
  list("Region: Other", "region_6", "b", 16),
  list("Pre-existing psychiatric diagnosis", "diagnosis_other", "b", 138),
  list("Prior psychedelic experience", "before_use", "c", 2.76),
  list("Substance Characteristics of Index Experience", NULL),
  list("LSD", "subs_LSD", "b", 107), list("Psilocybin", "subs_Psilo", "b", 74),
  list("DMT (N,N-DMT)", "subs_DMT", "b", 11), list("Ayahuasca", "subs_Aya", "b", 26),
  list("Mescaline", "subs_Mesc", "b", 5), list("5-MeO-DMT", "subs_5MeO", "b", 8),
  list("MDMA", "subs_MDMA", "b", 33), list("2C-B", "subs_2CB", "b", 9),
  list("Ketamine", "subs_Keta", "b", 29), list("Cannabis", "subs_Cannabis", "b", 59),
  list("Other psychedelics", "subs_Other", "b", 11), list("Polysubstance use", "subs_mix_all", "b", 110),
  list("Alcohol co-use", "other_subs_alc", "b", 33), list("Amphetamines co-use", "other_subs_amph", "b", 6),
  list("Cocaine co-use", "other_subs_cocaine", "b", 8), list("Opiates co-use", "other_subsr_opiate", "b", 4),
  list("Benzodiazepines co-use", "other_subs_benzo", "b", 4), list("Dissociatives co-use", "other_subs_disso", "b", 5),
  list("Inhalants co-use", "other_subs_inhal", "b", 1),
  list("Number of co-used substances", "subs_others_count", "c", 0.32),
  list("Subjective dose", "dose_exp", "c", 3.13), list("Subjective intensity", "strength_exp", "c", 4.30),
  list("Duration (hours)", "duration_exp", "c", 3.64),
  list("Acute Psychological Experiences of Index Experience & Type of Challenging/Traumatic Event", NULL),
  list("Intensity of challenging experience (CEQ)", "ceq_mean", "c", 0.54),
  list("Acceptance-related experiences (APEQ-ACE)", "apeq_ACE_mean", "c", 32.31),
  list("Avoidance-related experiences (APEQ-AVE)", "apeq_AVE_mean", "c", 61.42),
  list("Introspection (APEQ-Intro)", "apeq_Intro_mean", "c", 75.26),
  list("Interaction (APEQ-Inter)", "apeq_inter_mean", "c", 49.55),
  list("Encountering challenging or frightening thoughts, perceptions, or feelings", "trauma_group_exp", "b", 209),
  list("Recalling challenging or traumatic experiences", "trauma_group_mem", "b", 71),
  list("Experiencing a threatening or dangerous event", "trauma_group_trauma", "b", 27),
  list("Motivational Factors", NULL),
  list("Hedonic intention (z)", "FAC1_1", "c", 0), list("Self-exploration intention (z)", "FAC2_1", "c", 0),
  list("Escapist intention (z)", "FAC3_1", "c", 0),
  list("Setting and Social Context", NULL),
  list("Setting: Quiet nature", "setting_quiet_nature", "b", 55), list("Setting: Quiet indoors", "setting_quiet_inside", "b", 156),
  list("Setting: Therapeutic", "setting_therapeutics", "b", 76), list("Setting: Party/festival/concert", "setting_party", "b", 48),
  list("Setting: Retreat", "setting_retreat", "b", 37), list("Setting: Ceremonial/spiritual", "setting_ceremony", "b", 24),
  list("Setting: Research/clinical", "setting_research", "b", 10),
  list("Sitter present", "setting_tripsitter", "b", 105), list("Sitter intoxicated", "setting_trippsitter_drug_binary", "b", 54),
  list("Sitter familiarity", "setting_tripsitter_fam_recoded_binary", "b", 95),
  list("Group size: Small (1–5 people)", "group_small", "b", 119), list("Group size: Medium (6–30 people)", "group_medium", "b", 44),
  list("Group size: Large (31+ people)", "group_large", "b", 30))

fp <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "< .001", sub("^0\\.", ".", sprintf("%.3f", p))))
stars <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))

# superscripts and flags from pairwise results (data frame with group1, group2, p.adj)
superscripts <- function(pw, centre) {          # centre: named vector of group means/proportions
  sup <- setNames(rep("", length(GROUPS)), GROUPS); other <- character()
  if (is.null(pw) || !nrow(pw)) return(list(sup = sup, other = other, any = FALSE))
  sig <- pw[!is.na(pw$p.adj) & pw$p.adj < .05, ]
  for (k in seq_len(nrow(sig))) {
    g1 <- sig$group1[k]; g2 <- sig$group2[k]
    if ("Subclinical" %in% c(g1, g2)) {
      g <- setdiff(c(g1, g2), "Subclinical")
      sup[g] <- if (is.na(centre[g]) || is.na(centre["Subclinical"])) "" else
                  if (centre[g] > centre["Subclinical"]) "c" else "d"
    } else other <- c(other, paste(g1, "vs", g2))
  }
  list(sup = sup, other = other, any = nrow(sig) > 0)
}

analyse_c <- function(x, g) {
  d <- data.frame(x = x, g = droplevels(g))[!is.na(x), ]
  keep <- names(which(table(d$g) >= 2)); d <- d[d$g %in% keep, ]; d$g <- droplevels(d$g)
  if (nlevels(d$g) < 2) return(NULL)
  w  <- tryCatch(oneway.test(x ~ g, data = d, var.equal = FALSE), error = function(e) NULL)
  ss <- summary(aov(x ~ g, data = d))[[1]]$`Sum Sq`; eta <- ss[1] / sum(ss)
  pw <- NULL
  if (!is.null(w) && is.finite(w$p.value) && w$p.value < .05) {
    pw <- tryCatch(as.data.frame(rstatix::games_howell_test(d, x ~ g)), error = function(e) NULL)
    if (!is.null(pw)) pw <- pw[, c("group1", "group2", "estimate", "conf.low", "conf.high", "p.adj")]
  }
  list(stat = if (is.null(w)) "" else sprintf("F(%d, %.1f) = %.2f", w$parameter[1], w$parameter[2], w$statistic),
       p = if (is.null(w)) NA else w$p.value, es = sprintf("%.3f", eta), pw = pw, groups_tested = keep)
}

analyse_b <- function(y, g, seed) {
  tab <- table(g, factor(y, c(0, 1)))
  set.seed(seed)
  chi <- suppressWarnings(chisq.test(tab, simulate.p.value = TRUE, B = MC_REPS))
  chi_u <- suppressWarnings(chisq.test(tab, correct = FALSE))
  v <- sqrt(unname(chi_u$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
  pw <- NULL
  if (is.finite(chi$p.value) && chi$p.value < .05) {
    pairs <- combn(GROUPS, 2, simplify = FALSE)
    raw <- sapply(pairs, function(pr) { t2 <- tab[pr, , drop = FALSE]
      if (any(rowSums(t2) == 0) || any(colSums(t2) == 0)) NA else fisher.test(t2)$p.value })
    pw <- data.frame(group1 = sapply(pairs, `[`, 1), group2 = sapply(pairs, `[`, 2),
                     estimate = NA, conf.low = NA, conf.high = NA, p.adj = p.adjust(raw, "holm"))
  }
  list(stat = sprintf("%.2f", chi$statistic), p = chi$p.value, es = sprintf("%.3f", v), pw = pw)
}

# ---- main rows ---------------------------------------------------------------
out <- list(); pairwise_all <- list(); flags <- list(); checks <- list(); seed <- 1000
for (r in ROWS) {
  if (is.null(r[[2]])) { out[[length(out) + 1]] <- data.frame(Variable = r[[1]], section = TRUE); next }
  lab <- r[[1]]; var <- r[[2]]; type <- r[[3]]; expected <- r[[4]]
  if (!var %in% names(data)) { cat("MISSING VARIABLE:", var, "\n"); next }
  if (type == "c") {
    x <- as.numeric(data[[var]])
    m <- tapply(x, data$grp, mean, na.rm = TRUE); s <- tapply(x, data$grp, sd, na.rm = TRUE)
    cells <- sprintf("%.2f (%.2f)", m, s); total <- sprintf("%.2f (%.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
    res <- analyse_c(x, data$grp); centre <- m
    checks[[length(checks) + 1]] <- data.frame(Variable = lab, observed = round(mean(x, na.rm = TRUE), 2), expected = expected,
                                               match = abs(mean(x, na.rm = TRUE) - expected) < .01)
  } else {
    y <- to_yes(var, expected); seed <- seed + 1
    n <- tapply(y, data$grp, sum, na.rm = TRUE); N <- tapply(!is.na(y), data$grp, sum)
    cells <- sprintf("%d (%.1f%%)", n, 100 * n / N); total <- sprintf("%d (%.1f%%)", sum(y, na.rm = TRUE), 100 * mean(y, na.rm = TRUE))
    res <- analyse_b(y, data$grp, seed); centre <- n / N
    checks[[length(checks) + 1]] <- data.frame(Variable = lab, observed = sum(y, na.rm = TRUE), expected = expected,
                                               match = sum(y, na.rm = TRUE) == expected)
  }
  su <- superscripts(res$pw, centre)
  cells <- paste0(cells, su$sup)
  if (!is.na(res$p) && res$p < .05 && !su$any) flags[[length(flags) + 1]] <- data.frame(Variable = lab, flag = "omnibus p < .05, no pairwise contrast survived")
  if (length(su$other)) flags[[length(flags) + 1]] <- data.frame(Variable = lab, flag = paste("significant contrast not involving Subclinical:", paste(su$other, collapse = "; ")))
  if (!is.null(res$pw)) pairwise_all[[length(pairwise_all) + 1]] <- cbind(Variable = lab, res$pw)
  out[[length(out) + 1]] <- data.frame(Variable = lab, section = FALSE, Total = total,
    Subclinical = cells[1], `PTSD-only` = cells[2], `HPPD-only` = cells[3], Comorbid = cells[4],
    Test = res$stat, p = fp(res$p), Sig = stars(res$p), `Effect size` = res$es, check.names = FALSE)
}

# ---- motivation x setting: mean intention within each setting ----------------
FACS <- c(FAC1_1 = "Hedonic intention", FAC2_1 = "Self-exploration", FAC3_1 = "Escapist intention")
SETS <- c(setting_quiet_nature = "Quiet nature", setting_quiet_inside = "Quiet indoors", setting_therapeutics = "Therapeutic",
          setting_party = "Party/festival", setting_retreat = "Retreat", setting_ceremony = "Ceremonial", setting_research = "Research",
          group_small = "Small group", group_medium = "Medium group", group_large = "Large group")
out[[length(out) + 1]] <- data.frame(Variable = "Motivational Factors × Contextual Variables (M [SD] of the intention score among participants in that setting; n)", section = TRUE)
for (f in names(FACS)) for (s in names(SETS)) {
  inset <- (to_yes(s) == 1) %in% TRUE
  x <- as.numeric(data[[f]])[inset]; g <- data$grp[inset]
  m <- tapply(x, g, mean, na.rm = TRUE); sdv <- tapply(x, g, sd, na.rm = TRUE); nn <- tapply(!is.na(x), g, sum)
  cells <- ifelse(nn == 0, "—", ifelse(nn == 1, sprintf("%.2f (—); 1", m), sprintf("%.2f (%.2f); %d", m, sdv, nn)))
  res <- analyse_c(x, g); lab <- paste(FACS[f], "×", SETS[s])
  if (is.null(res)) res <- list(stat = "", p = NA, es = "", pw = NULL, groups_tested = character())
  su <- superscripts(res$pw, m); cells <- paste0(cells, ifelse(nn == 0, "", su$sup))
  if (!is.na(res$p) && res$p < .05 && !su$any) flags[[length(flags) + 1]] <- data.frame(Variable = lab, flag = "omnibus p < .05, no pairwise contrast survived")
  if (length(su$other)) flags[[length(flags) + 1]] <- data.frame(Variable = lab, flag = paste("significant contrast not involving Subclinical:", paste(su$other, collapse = "; ")))
  if (length(res$groups_tested) && length(res$groups_tested) < 4) flags[[length(flags) + 1]] <- data.frame(Variable = lab,
      flag = paste("groups with n < 2 excluded from the test; tested:", paste(res$groups_tested, collapse = ", ")))
  if (!is.null(res$pw)) pairwise_all[[length(pairwise_all) + 1]] <- cbind(Variable = lab, res$pw)
  out[[length(out) + 1]] <- data.frame(Variable = lab, section = FALSE,
    Total = sprintf("%.2f (%.2f); %d", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x))),
    Subclinical = cells[1], `PTSD-only` = cells[2], `HPPD-only` = cells[3], Comorbid = cells[4],
    Test = res$stat, p = fp(res$p), Sig = stars(res$p), `Effect size` = res$es, check.names = FALSE)
}

# ---- assemble, print checks, save ---------------------------------------------
tab1 <- dplyr::bind_rows(out); tab1$section[is.na(tab1$section)] <- FALSE
chk <- do.call(rbind, checks); flg <- if (length(flags)) do.call(rbind, flags) else data.frame(Variable = character(), flag = character())
pw  <- if (length(pairwise_all)) do.call(rbind, pairwise_all) else data.frame()

cat("CODING CHECK (observed vs published Table 1):\n")
if (all(chk$match)) cat("  all", nrow(chk), "rows match\n") else print(chk[!chk$match, ], row.names = FALSE)
cat("\nVariables coded 1/2 (check the direction of their ORs in the models!):", if (length(CODED_12)) paste(CODED_12, collapse = ", ") else "none", "\n")
cat("\nFLAGS FOR THE TABLE 1 NOTE:\n"); if (nrow(flg)) print(flg, row.names = FALSE) else cat("  none\n")

dir.create(OUT_DIR, showWarnings = FALSE)
wb <- createWorkbook()
addWorksheet(wb, "Table1"); writeData(wb, "Table1", tab1[, setdiff(names(tab1), "section")])
bold <- createStyle(textDecoration = "bold", fgFill = "#E8E8E8")
addStyle(wb, "Table1", bold, rows = which(tab1$section) + 1, cols = 1:10, gridExpand = TRUE)
setColWidths(wb, "Table1", 1, 60); setColWidths(wb, "Table1", 2:10, 16)
addWorksheet(wb, "Pairwise"); writeData(wb, "Pairwise", pw)
addWorksheet(wb, "Flags_for_note"); writeData(wb, "Flags_for_note", flg)
addWorksheet(wb, "Coding_check"); writeData(wb, "Coding_check", chk)
saveWorkbook(wb, file.path(OUT_DIR, "Table1_Descriptives.xlsx"), overwrite = TRUE)
cat("\nSaved:", file.path(OUT_DIR, "Table1_Descriptives.xlsx"), "\n")
