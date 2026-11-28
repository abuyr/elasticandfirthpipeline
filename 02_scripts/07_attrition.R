# ==============================================================================
# 07_attrition.R
# Analyzed sample (N = 237) vs. eligible non-completers (n = 182)
# (Supplementary Table S4)
#
#   1. Participant flow from the raw SoSci file (N = 512):
#      93 excluded before the survey (63 not eligible, 27 eligibility screening
#      not completed, 3 data quality), 182 discontinued, 237 analyzed.
#   2. Raw SoSci variable names are matched to the renamed variables of the
#      frozen file automatically, using the 237 participants who are in both
#      files (value agreement, allowing the recodes of the SPSS preparation
#      syntax: identity, -1, 2 -> 0, 2 -> 1 / 1 -> 0).
#   3. All variables are scored from the RAW file for both groups with the
#      rules of 01_data_preparation.sps, so both columns of S4 use the same
#      coding (substances: raw checkboxes, without the free-text recoding of
#      the frozen file; hence e.g. psilocybin 73 here vs. 74 in Table 1).
#      Motive factor scores: linear rebuild of the frozen regression scores
#      from the 22 motive items (R^2 reported).
#   4. SMD = non-completers minus analyzed sample (pooled SD for continuous
#      variables; for proportions, SD from both proportions). Tests (Welch t,
#      Fisher's exact test, chi^2 with Monte Carlo p for blocks with > 2
#      categories) only if at least 10 non-completers answered the item.
#   5. Check against the published S4 values (sheet "S4_check").
#
# Usage: from 02_scripts/ (00_run_all.R does this) or with "Source" in RStudio.
# Input : 01_data/raw/20250207_Datensatz_SPSS_ENG_n512.sav (raw, N = 512)
#         01_data/2003data_FROZEN.sav                   (analyzed, N = 237)
# Output: 03_output/Attrition/Attrition_Comparison.xlsx (aggregates only)
# No individual data are written.
# ==============================================================================

ROOT <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable() &&
            nzchar(rstudioapi::getSourceEditorContext()$path)) {
  normalizePath(file.path(dirname(rstudioapi::getSourceEditorContext()$path), ".."), winslash = "/")
} else normalizePath(file.path(getwd(), ".."), winslash = "/")   # run from 02_scripts/
DATA_DIR    <- file.path(ROOT, "01_data")
RAW_FILE    <- file.path("raw", "20250207_Datensatz_SPSS_ENG_n512.sav")
FROZEN_FILE <- "2003data_FROZEN.sav"
OUT_DIR     <- file.path(ROOT, "03_output", "Attrition")
QUALITY_EXCLUDED <- c(720, 924, 1625)   # nonsense free text; colleague test run; implausible age (1)
MIN_ANSWERED <- 10                      # tests only if >= 10 non-completers answered
MC_REPS <- 10000; MC_SEED <- 2026          # chi^2 across categories: Monte Carlo p (seeded)

for (pkg in c("haven", "openxlsx")) if (!require(pkg, character.only = TRUE)) {
  install.packages(pkg); library(pkg, character.only = TRUE) }

raw_lab <- read_sav(file.path(DATA_DIR, RAW_FILE), encoding = "latin1")   # with value labels (country, device)
raw_labels <- vapply(raw_lab, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else as.character(l) }, "")
raw <- zap_labels(raw_lab)
frz <- zap_labels(read_sav(file.path(DATA_DIR, FROZEN_FILE)))
frz <- frz[!is.na(frz$group_test), ]
stopifnot("raw N = 512" = nrow(raw) == 512, "frozen N = 237" = nrow(frz) == 237,
          "CASE in both files" = "CASE" %in% names(raw) && "CASE" %in% names(frz))

# ---- 1. participant flow --------------------------------------------------------
num <- function(x) suppressWarnings(as.numeric(x))
elig <- ifelse(num(raw$A101) == 1 & num(raw$A102) == 1 & num(raw$A103) == 1, 1,
        ifelse(num(raw$A101) == 2 | num(raw$A102) == 2 | num(raw$A103) == 2, 0, 3))
elig[is.na(elig)] <- 3
analyzed <- raw$CASE %in% frz$CASE
stopifnot("all 237 analyzed CASE IDs found in the raw file" = sum(analyzed) == 237)
quality  <- raw$CASE %in% QUALITY_EXCLUDED
noncomp  <- elig == 1 & !analyzed & !quality
flow <- data.frame(
  Step = c("Consented (raw file)", "Not eligible", "Eligibility screening not completed",
           "Excluded for data quality", "Remaining after exclusions", "Discontinued (non-completers)", "Analyzed"),
  n = c(nrow(raw), sum(elig == 0), sum(elig == 3), sum(quality & elig == 1),
        sum(elig == 1 & !quality), sum(noncomp), sum(analyzed)))
print(flow, row.names = FALSE)
if (!all(flow$n[2:7] == c(63, 27, 3, 419, 182, 237)))
  warning("Participant flow differs from the manuscript (63 / 27 / 3 / 419 / 182 / 237) - check before using the table.")

# ---- 2. match raw names to the renamed (frozen) variables ----------------------------
m <- match(frz$CASE, raw$CASE)            # raw rows of the 237 analyzed participants
TRANSFORMS <- list(identity = function(x) x, minus1 = function(x) x - 1,
                   r2to0 = function(x) ifelse(x == 2, 0, x), yes2 = function(x) ifelse(x == 2, 1, ifelse(x == 1, 0, x)))
cand_cols <- names(raw)[vapply(raw, function(x) is.numeric(x) || all(is.na(num(x)) == is.na(x)), TRUE)]
# label hints break ties between columns with equal agreement (rare binary items such as
# inhalant co-use agree with many near-constant columns)
# raw labels (SoSci): "Substanz: ..." = psychedelic substance list, "weiterer Einfluss: ..." = co-used substances
HINTS <- c(subs_LSD = "^Substanz.*LSD", subs_Psilo = "^Substanz.*(psilo|mushroom)", subs_DMT = "^Substanz: *DMT",
           subs_Aya = "^Substanz.*ayahuasca", subs_Mesc = "^Substanz.*mescal", subs_5MeO = "^Substanz.*5-?MeO",
           subs_DOM = "^Substanz: *DOM", subs_DOI = "^Substanz: *DOI", subs_MDMA = "^Substanz.*MDMA",
           subs_2CB = "^Substanz.*2C-?B", subs_Keta = "^Substanz.*ketamin", subs_Cannabis = "^Substanz.*cannabis",
           subs_Other = "^Substanz: *(other|andere)", subs_na = "^Substanz.*know",
           other_subs_alc = "^weiterer Einfluss.*alcohol", other_subs_amph = "^weiterer Einfluss.*amphet",
           other_subs_cocaine = "^weiterer Einfluss.*coca", other_subsr_opiate = "^weiterer Einfluss.*opi",
           other_subs_benzo = "^weiterer Einfluss.*benzo", other_subs_disso = "^weiterer Einfluss.*dissoc",
           other_subs_inhal = "^weiterer Einfluss.*inhal", other_subs_other = "^weiterer Einfluss: *(other|andere|sonstig)", setting_quiet_nature = "nature|natur", setting_quiet_inside = "indoor|inside|drinnen",
           setting_therapeutics = "therap", setting_party = "party|festival|concert", setting_retreat = "retreat",
           setting_ceremony = "ceremon|spiritual|religio", setting_research = "research|clinic|studie",
           trauma_group_exp = "itself|bad trip|frighten", trauma_group_mem = "memor|erinner", trauma_group_trauma = "threat|danger|assault")
find_raw <- function(fvar, used, min_agree = .97, require_hint = FALSE) {
  f <- num(frz[[fvar]]); res <- list()
  for (col in setdiff(cand_cols, c("CASE", used))) {
    r <- num(raw[[col]])[m]; ok0 <- !is.na(f) & !is.na(r)
    if (sum(ok0) < 30) next
    for (tn in names(TRANSFORMS)) {
      a <- mean(TRANSFORMS[[tn]](r[ok0]) == f[ok0])
      if (a >= min_agree) res[[length(res) + 1]] <- data.frame(col = col, tr = tn, agree = a, n = sum(ok0))
    }
  }
  if (!length(res)) return(list(col = NA, tr = NA, agree = NA, n = 0, n_candidates = 0, hint_used = FALSE))
  res <- do.call(rbind, res); res <- res[!duplicated(res$col), ]
  res$hint <- if (fvar %in% names(HINTS)) grepl(HINTS[[fvar]], raw_labels[res$col], ignore.case = TRUE) else FALSE
  if (grepl("^subs_", fvar)) res <- res[!grepl("^weiterer Einfluss", raw_labels[res$col]), ]
  if (grepl("^other_subs", fvar)) res <- res[!grepl("^Substanz", raw_labels[res$col]), ]
  if (require_hint) res <- res[res$hint, ]
  if (!nrow(res)) return(list(col = NA, tr = NA, agree = NA, n = 0, n_candidates = 0, hint_used = FALSE))
  res <- res[order(-res$agree, -res$hint, -res$n), ]
  top <- res[res$agree == res$agree[1], ]
  pick <- if (any(top$hint)) top[top$hint, ][1, ] else top[1, ]
  list(col = pick$col, tr = pick$tr, agree = pick$agree, n = pick$n, n_candidates = nrow(top), hint_used = isTRUE(pick$hint))
}
# item-level variables of the frozen file used for S4 (scored below with the SPSS rules)
ITEMS <- c("edu", "gender", "diagnosis_other", "before_use",
           "subs_LSD", "subs_Psilo", "subs_DMT", "subs_Aya", "subs_Mesc", "subs_5MeO", "subs_DOM", "subs_DOI",
           "subs_MDMA", "subs_2CB", "subs_Keta", "subs_Cannabis", "subs_Other", "subs_na",
           "other_subs_alc", "other_subs_amph", "other_subs_cocaine", "other_subsr_opiate", "other_subs_benzo",
           "other_subs_disso", "other_subs_inhal", "other_subs_other",
           "dose_exp", "strength_exp", "duration_exp",
           sprintf("ceq_%02d", 1:26), sprintf("apeq_%02d", 1:32),
           "trauma_group_exp", "trauma_group_mem", "trauma_group_trauma",
           "set_psych", "set_somatic", "set_confront_feelings", "set_escape_feelings", "set_wellbeing",
           "set_performance", "set_friends", "set_curiosity", "set_distraction", "set_boredom", "set_grwoth",
           "set_intox", "set_fun", "set_spiritual", "set_party", "set_selfaware", "set_peer", "set_religion",
           "set_creativity", "set_nature", "set_relaxation", "set_sex",
           "setting_quiet_nature", "setting_quiet_inside", "setting_therapeutics", "setting_party", "setting_retreat",
           "setting_ceremony", "setting_research", "setting_tripsitter", "setting_tripsitter_drug",
           "setting_tripsitter_fam", "setting_others_numb")
missing_in_frozen <- setdiff(ITEMS, names(frz))
if (length(missing_in_frozen)) cat("Not in the frozen file (skipped):", paste(missing_in_frozen, collapse = ", "), "\n")
ITEMS <- intersect(ITEMS, names(frz))
info <- vapply(ITEMS, function(v) { x <- na.omit(num(frz[[v]])); p <- prop.table(table(x)); -sum(p * log(p)) }, 0)
used <- character(); map <- list()
for (v in ITEMS[order(-info)]) { b <- find_raw(v, used); if (!is.na(b$col)) used <- c(used, b$col)
  map[[v]] <- data.frame(frozen = v, raw = b$col, transform = b$tr, agreement = round(b$agree, 3), n_compared = b$n,
                         tied_candidates = b$n_candidates, label_hint_used = b$hint_used,
                         raw_label = if (is.na(b$col)) "" else raw_labels[[b$col]]) }
# second pass: checkbox items that the frozen file recoded from free-text "other" entries
# (cannabis, other psychedelics, other co-used substances) agree less with the raw checkbox;
# accept >= 85% agreement only if the raw label matches the item
for (v in ITEMS[order(-info)]) if (is.na(map[[v]]$raw)) {
  b <- find_raw(v, used, min_agree = .85, require_hint = TRUE)
  if (!is.na(b$col)) { used <- c(used, b$col)
    map[[v]] <- data.frame(frozen = v, raw = b$col, transform = b$tr, agreement = round(b$agree, 3), n_compared = b$n,
                           tied_candidates = b$n_candidates, label_hint_used = b$hint_used, raw_label = raw_labels[[b$col]])
    cat(sprintf("  %s -> %s (agreement %.3f; label: %s) [free-text recoding in the frozen file]\n", v, b$col, b$agree, raw_labels[[b$col]])) }
}
map <- do.call(rbind, map[ITEMS])
amb <- map$frozen[map$tied_candidates > 1 & !map$label_hint_used]
if (length(amb)) warning("Ambiguous raw match (several equally good columns, no label hint) - check sheet Variable_map: ", paste(amb, collapse = ", "))
dup <- map$raw[!is.na(map$raw) & duplicated(map$raw)]
if (length(dup)) warning("Same raw column matched to several frozen variables: ", paste(unique(dup), collapse = ", "))
unmatched <- map$frozen[is.na(map$raw)]
for (v in unmatched) {   # diagnostics: the three closest raw columns (aggregate agreement only)
  f <- num(frz[[v]]); cc <- setdiff(cand_cols, c("CASE", used))
  ag <- sapply(cc, function(col) { r <- num(raw[[col]])[m]; ok <- !is.na(f) & !is.na(r); if (sum(ok) < 30) NA else
    max(sapply(TRANSFORMS, function(t) mean(t(r[ok]) == f[ok]))) })
  top <- head(sort(ag, decreasing = TRUE), 3)
  cat(sprintf("  UNMATCHED %s - closest: %s\n", v, paste(sprintf("%s (%.3f; %s)", names(top), top, substr(raw_labels[names(top)], 1, 40)), collapse = " | ")))
}
if (length(unmatched)) warning("No raw column with >= 97% agreement for: ", paste(unmatched, collapse = ", "))

# raw values in the coding of the frozen file BEFORE the SPSS recodes of step 3
# (i.e. as renamed in SPSS: checkboxes 1/2, CEQ 1-6, APEQ 1-101, motives 1-4)
R <- data.frame(CASE = raw$CASE)
for (i in seq_len(nrow(map))) if (!is.na(map$raw[i])) {
  x <- num(raw[[map$raw[i]]])
  R[[map$frozen[i]]] <- x
}
for (v in setdiff(ITEMS, names(R))) R[[v]] <- NA_real_   # unmatched items stay missing (see warning)
R <- R[elig == 1 & !quality, ]                       # 419 = 237 analyzed + 182 non-completers
R$group <- ifelse(R$CASE %in% frz$CASE, "Analyzed", "Non-completer")
yes2 <- function(x) ifelse(is.na(x), NA, as.numeric(x == 2))   # SoSci checkbox / yes-no: 2 = yes
yes1 <- function(x) ifelse(is.na(x), NA, as.numeric(x == 1))

# ---- 3. scoring (rules of 01_data_preparation.sps) -------------------------------------
S <- data.frame(CASE = R$CASE, group = R$group)
# age: digits only, implausible values (< 16 or > 100) set to missing (as in the SPSS preparation)
age_raw <- NULL   # raw column that reproduces the frozen age after removing text
for (col in setdiff(names(raw), "CASE")) { a <- num(gsub("[^0-9]", "", as.character(raw[[col]])))[m]
  if (sum(!is.na(a)) > 200 && mean(a == frz$age, na.rm = TRUE) > .97) { age_raw <- raw[[col]]; age_col <- col; break } }
stopifnot("raw age column found" = !is.null(age_raw))
age <- num(gsub("[^0-9]", "", as.character(age_raw)))[match(R$CASE, raw$CASE)]
age[age < 16 | age > 100] <- NA
S$age <- age
S$edu_casmin <- c(1, 1, 1, 2, 2, 2, 3, 3, 3)[R$edu]
S$gender_f <- as.numeric(R$gender == 1); S$gender_m <- as.numeric(R$gender == 2)
S$gender_o <- ifelse(is.na(R$gender), NA, as.numeric(R$gender %in% c(3, 4)))
S$diagnosis_other <- yes1(R$diagnosis_other)
S$before_use <- R$before_use
SUBS <- c("subs_LSD", "subs_Psilo", "subs_DMT", "subs_Aya", "subs_Mesc", "subs_5MeO", "subs_MDMA", "subs_2CB",
          "subs_Keta", "subs_Cannabis", "subs_Other")
for (v in SUBS) S[[v]] <- yes2(R[[v]])
PSY_ALL <- intersect(c(SUBS, "subs_DOM", "subs_DOI", "subs_na"), names(R))
CO_USE  <- intersect(c("other_subs_alc", "other_subs_amph", "other_subs_cocaine", "other_subsr_opiate", "other_subs_benzo",
                       "other_subs_disso", "other_subs_inhal", "other_subs_other"), names(R))
answered_subs <- rowSums(!is.na(R[, c(PSY_ALL, CO_USE)])) > 0
psy_count <- rowSums(sapply(PSY_ALL, function(v) R[[v]] == 2), na.rm = TRUE)
S$subs_others_count <- rowSums(sapply(CO_USE, function(v) R[[v]] == 2), na.rm = TRUE)
S$subs_mix_all <- as.numeric(psy_count + S$subs_others_count > 1)
S$other_subs_alc <- yes2(R$other_subs_alc)
S$subs_others_count[!answered_subs] <- NA; S$subs_mix_all[!answered_subs] <- NA
for (v in SUBS) S[[v]][!answered_subs] <- NA; S$other_subs_alc[!answered_subs] <- NA
S$dose_exp <- R$dose_exp; S$strength_exp <- R$strength_exp; S$duration_exp <- R$duration_exp
# CEQ: (item - 1) / 5, mean of 26 items; APEQ: item - 1, subscale means
ceq <- sapply(sprintf("ceq_%02d", 1:26), function(v) (R[[v]] - 1) / 5)
S$ceq_mean <- ifelse(rowSums(!is.na(ceq)) > 0, rowMeans(ceq, na.rm = TRUE), NA)
apeq <- sapply(sprintf("apeq_%02d", 1:32), function(v) R[[v]] - 1)
sub_mean <- function(items) { a <- apeq[, sprintf("apeq_%02d", items), drop = FALSE]
  ifelse(rowSums(is.na(a)) == 0, rowMeans(a), NA) }   # all items of the subscale answered
S$apeq_ACE_mean   <- sub_mean(c(7, 13, 18, 32, 3, 9, 22, 27, 4, 11, 20, 30))
S$apeq_AVE_mean   <- sub_mean(c(5, 15, 24, 28, 8, 14, 23, 31, 6, 16, 19, 29))
S$apeq_Intro_mean <- sub_mean(c(2, 12, 17, 25))
S$apeq_inter_mean <- sub_mean(c(1, 10, 21, 26))
for (v in c("trauma_group_exp", "trauma_group_mem", "trauma_group_trauma")) S[[v]] <- yes2(R[[v]])
# motive factor scores: linear rebuild of the frozen regression scores from the 22 items
MOT <- intersect(c("set_psych", "set_somatic", "set_confront_feelings", "set_escape_feelings", "set_wellbeing",
                   "set_performance", "set_friends", "set_curiosity", "set_distraction", "set_boredom", "set_grwoth",
                   "set_intox", "set_fun", "set_spiritual", "set_party", "set_selfaware", "set_peer", "set_religion",
                   "set_creativity", "set_nature", "set_relaxation", "set_sex"), names(R))
fac_r2 <- c()
for (f in c("FAC1_1", "FAC2_1", "FAC3_1")) {
  X <- as.matrix(R[match(frz$CASE, R$CASE), MOT]); y <- num(frz[[f]])
  fit <- lm(y ~ X); fac_r2[f] <- summary(fit)$r.squared
  Xall <- as.matrix(R[, MOT]); ok <- rowSums(is.na(Xall)) == 0
  S[[f]] <- NA; S[[f]][ok] <- drop(cbind(1, Xall[ok, ]) %*% coef(fit))
}
if (any(fac_r2 < .999)) warning("Motive factor rebuild R^2 < .999: ", paste(names(fac_r2), round(fac_r2, 4), collapse = ", "))
# setting (SoSci 1 = selected, 2 = not selected; SPSS: 2 -> 0)
SET <- c("setting_quiet_nature", "setting_quiet_inside", "setting_therapeutics", "setting_party", "setting_retreat",
         "setting_ceremony", "setting_research")
for (v in SET) S[[v]] <- yes1(R[[v]])
S$setting_tripsitter <- yes1(R$setting_tripsitter)
S$sitter_intox <- ifelse(S$setting_tripsitter == 1, yes1(R$setting_tripsitter_drug), ifelse(S$setting_tripsitter == 0, 0, NA))
S$sitter_fam <- ifelse(S$setting_tripsitter == 1, R$setting_tripsitter_fam, NA)
gs <- R$setting_others_numb
gcat <- ifelse(gs %in% 1, 0, ifelse(gs %in% 2:3, 1, ifelse(gs %in% 4:5, 2, ifelse(gs %in% 6:7, 3, NA))))
S$group_small <- as.numeric(gcat == 1); S$group_medium <- as.numeric(gcat == 2); S$group_large <- as.numeric(gcat == 3)

# region: lookup learned from the analyzed sample (country -> frozen region), hand mapping for
# countries named only by non-completers (Italy/Serbia/Bosnia -> Southern Europe; Norway/Aland ->
# Northern Europe; all others -> Other)
country_col <- NA; best_purity <- 0
for (col in names(raw_lab)) {
  x <- raw_lab[[col]]; lab <- if (haven::is.labelled(x)) as.character(haven::as_factor(x)) else as.character(x)
  if (col == "CASE") next
  lab <- lab[m]; nu <- length(unique(lab)); if (sum(!is.na(lab) & lab != "") < 200 || nu < 10 || nu > 120) next
  tb <- table(lab, frz$region); pur <- sum(apply(tb, 1, max)) / sum(tb)
  if (pur > best_purity) { best_purity <- pur; country_col <- col }
}
cty_all <- { x <- raw_lab[[country_col]]; if (haven::is.labelled(x)) as.character(haven::as_factor(x)) else as.character(x) }
lookup <- tapply(frz$region, cty_all[m], function(r) as.numeric(names(which.max(table(r)))))
cty <- cty_all[match(R$CASE, raw$CASE)]
region <- unname(lookup[cty])
hand <- is.na(region) & !is.na(cty) & cty != ""
region[hand] <- ifelse(grepl("^Itali|^Serbi|^Bosni", cty[hand], ignore.case = TRUE), 4,
                ifelse(grepl("^Norw|land-Insel|land Islands", cty[hand], ignore.case = TRUE), 2, 6))
region_map <- data.frame(country = cty[hand], region = region[hand])
for (k in 1:6) S[[paste0("region_", k)]] <- as.numeric(region == k)

# device (computer / tablet / smartphone): a column with value labels naming these devices,
# answered by (nearly) all 419; categories assigned by value label
dev_col <- NA; dev_codes <- NULL
for (col in setdiff(names(raw_lab), "CASE")) {
  vl <- attr(raw_lab[[col]], "labels"); if (is.null(vl)) next
  nm <- names(vl)
  if (!(any(grepl("smartphone|handy|mobil", nm, ignore.case = TRUE)) && any(grepl("tablet", nm, ignore.case = TRUE)))) next
  x <- num(raw[[col]])[match(R$CASE, raw$CASE)]
  if (sum(x %in% vl) < .9 * nrow(R)) next
  dev_col <- col
  dev_codes <- list(computer = vl[grepl("computer|laptop|desktop|pc", nm, ignore.case = TRUE)],
                    tablet = vl[grepl("tablet", nm, ignore.case = TRUE)],
                    phone = vl[grepl("smartphone|handy|mobil", nm, ignore.case = TRUE)])
  break
}
if (!is.na(dev_col)) {
  d <- num(raw[[dev_col]])[match(R$CASE, raw$CASE)]; d[!d %in% unlist(dev_codes)] <- NA
  S$dev_computer <- as.numeric(d %in% dev_codes$computer); S$dev_tablet <- as.numeric(d %in% dev_codes$tablet)
  S$dev_phone <- as.numeric(d %in% dev_codes$phone)
  for (v in c("dev_computer", "dev_tablet", "dev_phone")) S[[v]][is.na(d)] <- NA
  cat(sprintf("Device variable: %s (%s); codes: %s\n", dev_col, raw_labels[[dev_col]],
              paste(names(unlist(dev_codes)), unlist(dev_codes), sep = " = ", collapse = ", ")))
} else {
  warning("No device variable found (value labels naming smartphone and tablet). Candidates by variable label are listed below.")
  cand <- names(raw_labels)[grepl("device|ger.t|browser|endger|format|mobil", raw_labels, ignore.case = TRUE)]
  for (cc in cand) cat(sprintf("  %s: %s | values: %s\n", cc, raw_labels[[cc]], paste(head(names(table(raw[[cc]])), 6), collapse = ", ")))
}

# ---- validation of the raw scoring against the frozen file (analyzed sample) ------------------
VAL <- c(age = "age", edu_casmin = "edu_casmin", before_use = "before_use", subs_others_count = "subs_others_count",
         dose_exp = "dose_exp", strength_exp = "strength_exp", duration_exp = "duration_exp", ceq_mean = "ceq_mean",
         apeq_ACE_mean = "apeq_ACE_mean", apeq_AVE_mean = "apeq_AVE_mean", apeq_Intro_mean = "apeq_Intro_mean",
         apeq_inter_mean = "apeq_inter_mean", FAC1_1 = "FAC1_1", FAC2_1 = "FAC2_1", FAC3_1 = "FAC3_1")
ia <- match(frz$CASE, S$CASE)
validation <- do.call(rbind, lapply(names(VAL), function(v) if (VAL[[v]] %in% names(frz)) {
  a <- S[[v]][ia]; b <- num(frz[[VAL[[v]]]]); ok <- !is.na(a) & !is.na(b)
  data.frame(variable = v, n = sum(ok), r = round(cor(a[ok], b[ok]), 4), identical = round(mean(abs(a[ok] - b[ok]) < 1e-6), 3)) }))
validation <- rbind(validation, data.frame(variable = paste0(names(fac_r2), " (rebuild R^2)"), n = 237, r = round(fac_r2, 4), identical = NA))

# ---- 4. comparison --------------------------------------------------------------------------
an <- S$group == "Analyzed"; nc <- S$group == "Non-completer"
ROWS <- list(
  list("Demographics & Background Characteristics"),
  list("Age", "age", "c"), list("Education level (CASMIN)", "edu_casmin", "c"),
  list("Gender: Female", "gender_f", "b", "gender"), list("Gender: Male", "gender_m", "b", "gender"), list("Gender: Other", "gender_o", "b", "gender"),
  list("Region: Western Europe", "region_1", "b", "region"), list("Region: Northern Europe", "region_2", "b", "region"),
  list("Region: Northern America", "region_3", "b", "region"), list("Region: Southern Europe", "region_4", "b", "region"),
  list("Region: Australia/New Zealand", "region_5", "b", "region"), list("Region: Other", "region_6", "b", "region"),
  list("Prior psychedelic experience", "before_use", "c"),
  list("Substance Characteristics of Index Experience"),
  list("LSD", "subs_LSD", "b"), list("Psilocybin", "subs_Psilo", "b"), list("DMT (N,N-DMT)", "subs_DMT", "b"),
  list("Ayahuasca", "subs_Aya", "b"), list("Mescaline", "subs_Mesc", "b"), list("5-MeO-DMT", "subs_5MeO", "b"),
  list("MDMA", "subs_MDMA", "b"), list("2C-B", "subs_2CB", "b"), list("Ketamine", "subs_Keta", "b"),
  list("Cannabis", "subs_Cannabis", "b"), list("Other psychedelics", "subs_Other", "b"),
  list("Polysubstance use", "subs_mix_all", "b"), list("Alcohol co-use", "other_subs_alc", "b"),
  list("Number of co-used non-psychedelic substances", "subs_others_count", "c"),
  list("Subjective dose", "dose_exp", "c"), list("Subjective intensity", "strength_exp", "c"), list("Duration (hours)", "duration_exp", "c"),
  list("Acute Psychological Experiences of Index Experience & Type of Challenging/Traumatic Event"),
  list("Acute challenge (CEQ)", "ceq_mean", "c"),
  list("Acceptance-related experiences (APEQ-ACE)", "apeq_ACE_mean", "c"), list("Avoidance-related experiences (APEQ-AVE)", "apeq_AVE_mean", "c"),
  list("Introspection (APEQ-Intro)", "apeq_Intro_mean", "c"), list("Interaction (APEQ-Inter)", "apeq_inter_mean", "c"),
  list("Event type: acute experience itself", "trauma_group_exp", "b"), list("Event type: re-emergence of traumatic memories", "trauma_group_mem", "b"),
  list("Event type: external threat", "trauma_group_trauma", "b"),
  list("Use Motives"),
  list("Hedonic motive (z)", "FAC1_1", "c"), list("Self-exploration motive (z)", "FAC2_1", "c"), list("Escapist motive (z)", "FAC3_1", "c"),
  list("Setting and Social Context"),
  list("Setting: Calm outdoor/nature", "setting_quiet_nature", "b"), list("Setting: Calm indoor", "setting_quiet_inside", "b"),
  list("Setting: Therapeutic", "setting_therapeutics", "b"), list("Setting: Party/concert/festival", "setting_party", "b"),
  list("Setting: Psychedelic retreat", "setting_retreat", "b"), list("Setting: Ceremonial/religious/spiritual", "setting_ceremony", "b"),
  list("Setting: Clinical/research", "setting_research", "b"),
  list("Sitter present", "setting_tripsitter", "b"), list("Sitter intoxicated", "sitter_intox", "b"), list("Sitter familiarity", "sitter_fam", "c"),
  list("Group size: Small (1–5 people)", "group_small", "b", "gsize"), list("Group size: Medium (6–30 people)", "group_medium", "b", "gsize"),
  list("Group size: Large (31+ people)", "group_large", "b", "gsize"),
  list("Survey Characteristics"),
  list("Device: Computer/laptop", "dev_computer", "b", "device"), list("Device: Tablet", "dev_tablet", "b", "device"),
  list("Device: Smartphone", "dev_phone", "b", "device"))
BLOCKS <- list(gender = c("gender_f", "gender_m", "gender_o"), region = paste0("region_", 1:6),
               gsize = c("group_small", "group_medium", "group_large"), device = c("dev_computer", "dev_tablet", "dev_phone"))
fp <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "< .001", sub("^0\\.", ".", sprintf("%.3f", p))))
out <- list(); done_block <- character()
for (r in ROWS) {
  if (length(r) == 1) { out[[length(out) + 1]] <- data.frame(Variable = r[[1]], section = TRUE); next }
  v <- r[[2]]; if (!v %in% names(S)) { out[[length(out) + 1]] <- data.frame(Variable = r[[1]], section = FALSE, note = "not computed"); next }
  x <- S[[v]]; xa <- x[an & !is.na(x)]; xn <- x[nc & !is.na(x)]
  if (r[[3]] == "c") {
    sp <- sqrt(((length(xa) - 1) * var(xa) + (length(xn) - 1) * var(xn)) / (length(xa) + length(xn) - 2))
    smd <- (mean(xn) - mean(xa)) / sp
    p <- if (length(xn) >= MIN_ANSWERED) t.test(xn, xa, var.equal = FALSE)$p.value else NA
    ca <- sprintf("%.2f (%.2f)", mean(xa), sd(xa)); cn <- sprintf("%.2f (%.2f)", mean(xn), sd(xn))
  } else {
    pa <- mean(xa); pn <- mean(xn); smd <- (pn - pa) / sqrt((pa * (1 - pa) + pn * (1 - pn)) / 2)
    p <- NA
    if (length(xn) >= MIN_ANSWERED) {
      if (length(r) == 4) {                       # block with > 2 categories: chi^2 on the first row only
        b <- r[[4]]
        if (!b %in% done_block) { done_block <- c(done_block, b)
          M <- as.matrix(S[, BLOCKS[[b]]])   # category 0 = none of the listed (e.g. alone for group size)
          k <- apply(M, 1, function(z) if (all(is.na(z))) NA else if (any(z %in% 1)) which(z %in% 1)[1] else 0)
          set.seed(MC_SEED + match(b, names(BLOCKS)))   # Monte Carlo p, 10,000 replications (as in Table 1)
          p <- suppressWarnings(chisq.test(table(S$group[!is.na(k)], k[!is.na(k)]), simulate.p.value = TRUE, B = MC_REPS)$p.value) }
      } else p <- fisher.test(table(factor(S$group[!is.na(x)]), factor(x[!is.na(x)], 0:1)))$p.value
    }
    ca <- sprintf("%d (%.1f%%)", sum(xa), 100 * pa); cn <- sprintf("%d (%.1f%%)", sum(xn), 100 * pn)
  }
  out[[length(out) + 1]] <- data.frame(Variable = r[[1]], section = FALSE, n_analyzed = length(xa), analyzed = ca,
    n_noncompleters = length(xn), noncompleters = cn, SMD = sprintf("%.2f", smd), p = fp(p), flag = ifelse(abs(smd) >= .20, "|SMD| >= .20", ""))
}
comp <- do.call(rbind, lapply(out, function(d) { for (k in c("section", "n_analyzed", "analyzed", "n_noncompleters", "noncompleters", "SMD", "p", "flag", "note"))
  if (!k %in% names(d)) d[[k]] <- NA; d[, c("Variable", "section", "n_analyzed", "analyzed", "n_noncompleters", "noncompleters", "SMD", "p", "flag", "note")] }))

# ---- 5. check against the published Supplementary Table S4 (non-completer column) -------------
S4 <- c("Age" = "166|32.59 (11.38)|-0.41", "Education level (CASMIN)" = "168|2.56 (0.64)|-0.30",
        "Gender: Female" = "169|60 (35.5%)|-0.03", "Region: Other" = "167|18 (10.8%)|0.14",
        "Prior psychedelic experience" = "133|2.89 (1.21)|0.11", "Psilocybin" = "139|41 (29.5%)|-0.03",
        "Polysubstance use" = "139|78 (56.1%)|0.19", "Number of co-used non-psychedelic substances" = "139|0.48 (0.78)|0.18",
        "Subjective dose" = "134|3.16 (1.10)|0.03", "Acute challenge (CEQ)" = "102|0.56 (0.21)|0.12",
        "Acceptance-related experiences (APEQ-ACE)" = "78|35.86 (26.44)|0.13", "Introspection (APEQ-Intro)" = "77|70.03 (25.77)|-0.22",
        "Event type: re-emergence of traumatic memories" = "116|45 (38.8%)|0.19", "Escapist motive (z)" = "125|0.25 (1.04)|0.25",
        "Setting: Psychedelic retreat" = "118|9 (7.6%)|-0.25", "Sitter intoxicated" = "118|21 (17.8%)|-0.11",
        "Sitter familiarity" = "48|3.15 (0.97)|0.02", "Device: Smartphone" = "182|116 (63.7%)|0.28")
chk <- do.call(rbind, lapply(names(S4), function(k) { e <- strsplit(S4[[k]], "\\|")[[1]]; o <- comp[comp$Variable == k, ]
  got <- if (nrow(o)) paste(o$n_noncompleters, o$noncompleters, sub("−", "-", o$SMD), sep = "|") else "missing"
  data.frame(Variable = k, published = S4[[k]], this_run = got, match = got == S4[[k]]) }))
cat("\nCHECK AGAINST PUBLISHED S4:", sum(chk$match), "of", nrow(chk), "rows match\n")
if (!all(chk$match)) print(chk[!chk$match, ], row.names = FALSE)
cat("\nVALIDATION (raw scoring vs frozen file, analyzed sample):\n"); print(validation, row.names = FALSE)

# ---- drop-off point (SoSci LASTPAGE, if present) ----------------------------------------------
dropoff <- if ("LASTPAGE" %in% names(raw)) {
  as.data.frame(table(last_page = raw$LASTPAGE[noncomp]), responseName = "n_noncompleters") } else data.frame(note = "LASTPAGE not in raw file")

# ---- save -----------------------------------------------------------------------------------
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
wb <- createWorkbook()
addWorksheet(wb, "Comparison"); writeData(wb, "Comparison", comp)
addWorksheet(wb, "Flow"); writeData(wb, "Flow", flow)
addWorksheet(wb, "DropOff"); writeData(wb, "DropOff", dropoff)
addWorksheet(wb, "Validation"); writeData(wb, "Validation", validation)
addWorksheet(wb, "Variable_map"); writeData(wb, "Variable_map", map)
addWorksheet(wb, "Region_map"); writeData(wb, "Region_map", unique(region_map))
addWorksheet(wb, "S4_check"); writeData(wb, "S4_check", chk)
addWorksheet(wb, "Notes"); writeData(wb, "Notes", data.frame(Note = c(
  "SMD = non-completers minus analyzed sample; continuous: pooled SD; proportions: SD from both proportions.",
  sprintf("Tests only if >= %d non-completers answered: Welch t (continuous), Fisher's exact (binary), chi^2 across categories with Monte Carlo p, 10,000 replications, seeded (gender, region, group size incl. alone, device; p on the first row).", MIN_ANSWERED),
  "Both columns scored from the raw file with the rules of 01_data_preparation.sps (substances: raw checkboxes, no free-text recoding).",
  "Motive scores: linear rebuild of the frozen regression factor scores from the 22 items (R^2 in Validation).",
  sprintf("Raw columns found automatically: age = %s; country = %s (country -> region purity %.3f); device = %s.", age_col, country_col, best_purity, dev_col))))
saveWorkbook(wb, file.path(OUT_DIR, "Attrition_Comparison.xlsx"), overwrite = TRUE)
cat("\nSaved:", file.path(OUT_DIR, "Attrition_Comparison.xlsx"), "\n")
