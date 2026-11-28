# ============================================================================
# 08_figures.R
# Figure 2 (PCL-5 symptom severity and DSM-5 criteria across groups) and
# Figure 3 (perceptual phenomena and DSM-5 criteria for HPPD across groups)
#
# Heatmaps of item means (SD) by group (Total, subclinical, PTSD-only,
# HPPD-only, comorbid; panel a) and of the further classification criteria
# (panel b). PCL-5 subscale and total sums count missing items as 0, as in the
# classification. Font: Calibri (must be installed; as in the manuscript).
#
# Usage: from 02_scripts/ (00_run_all.R does this) or with "Source" in RStudio.
# Reads 01_data/2003data_FROZEN.sav. Output in 04_figures/: Figure2_PCL5 and
# Figure3_HPPD as PDF, EPS and 600-dpi TIFF (174 mm wide).
# ============================================================================

# 1. PACKAGES ---------------------------------------------------------------
library(haven)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(grid)

ADD_TOTAL <- TRUE                                 # FALSE = figures without Total column

# one font for all figures (Calibri, as in the manuscript; must be installed)
FONT <- "Calibri"
if (.Platform$OS.type == "windows") windowsFonts(Calibri = windowsFont("Calibri"))
FS <- list(cell = 3.2, cell_sd = 2.7, code = 3.6, axis_y = 10, axis_x = 9.5, legend_title = 10,
           legend_text = 8.5, tag = 13)     # text sizes (cell/code in mm, others in pt)

# 2. LOAD DATA --------------------------------------------------------------
# project root = parent of the folder of this script (02_scripts/..)
ROOT <- if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable() &&
            nzchar(rstudioapi::getSourceEditorContext()$path)) {
  normalizePath(file.path(dirname(rstudioapi::getSourceEditorContext()$path), ".."), winslash = "/")
} else normalizePath(file.path(getwd(), ".."), winslash = "/")   # run from 02_scripts/
DATA_DIR <- file.path(ROOT, "01_data")
dir.create(file.path(ROOT, "04_figures"), showWarnings = FALSE)
setwd(file.path(ROOT, "04_figures"))              # figures are saved in 04_figures/
data <- read_sav(file.path(DATA_DIR, "2003data_FROZEN.sav"))   # same frozen file as the analysis
data <- zap_labels(data)
cat("Data loaded. Total N =", nrow(data), "\n\n")

# 3. GROUP FACTOR -----------------------------------------------------------
# group_test: 0 = subclinical, 1 = PTSD-only, 2 = HPPD-only, 3 = comorbid (as in 02_main_analysis.R)
GROUPS <- c("Subclinical", "PTSD-only", "HPPD-only", "Comorbid")
data$grp <- factor(data$group_test, levels = c(0, 1, 2, 3), labels = GROUPS)
if (any(is.na(data$grp))) {                      # participants without group are dropped
  cat("Dropping", sum(is.na(data$grp)), "participants without valid group\n")
  data <- data[!is.na(data$grp), ]
}
N_PERSONS <- nrow(data)

# Total column = all participants once more, as group "Total"
if (ADD_TOTAL) {
  data$grp <- as.character(data$grp)
  data_total <- data; data_total$grp <- "Total"
  data <- bind_rows(data_total, data)
  data$grp <- factor(data$grp, levels = c("Total", GROUPS))
}
GRP_LEVELS <- levels(data$grp)
group_ns   <- table(data$grp)

# column labels "Group (n = x)" with italic n (N for Total)
x_labels <- do.call(expression, lapply(GRP_LEVELS, function(g) {
  sym <- if (g == "Total") quote(italic(N)) else quote(italic(n))
  bquote(atop(bold(.(g)), "(" * .(sym) ~ "=" ~ .(as.integer(group_ns[[g]])) * ")"))
}))

# 4. SHARED PALETTES & THEME -----------------------------------------------
BLUE_LOW  <- "#f0f5fa"; BLUE_HIGH  <- "#0d3b66"
GREEN_LOW <- "#eaf3ea"; GREEN_HIGH <- "#1f5128"
TEXT_DK   <- "#1A2238"

# rows printed in bold (code + label) = totals and all criterion rows;
#     single items plain. BOLD_ROWS is extended below once the labels are defined.
BOLD_ROWS <- character(0)
is_bold_row <- function(label) label %in% BOLD_ROWS | grepl("^Subscale total|^Total PCL-5", label)

# 5. RECODE MISSING (-9 -> NA) ----------------------------------------------
recode_missing <- function(vars, miss_val = -9) {
  for (v in vars) data[[v]][data[[v]] == miss_val] <<- NA
}

# ========================= HPPD DATA PREP =================================
hppd_items <- c("hppd_peripher","hppd_color_flashes","hppd_intense_colors",
                "hppd_lines","hppd_afterimage","hppd_halo","hppd_micro","hppd_macro")
hppd_item_labels <- c(                            # sentence case (Sci Rep)
  "Peripheral movement perceptions","Flashes of color","Intensified colors",
  "Trails of moving images","Positive afterimages","Halos around objects",
  "Micropsia","Macropsia"
)
recode_missing(c(hppd_items, "hppd_other", "hppd_suffering", "hppd_disease"))

# Sum (SUM.6 rule)
item_mat <- as.matrix(data[, hppd_items])
# check whether the SUM.6 rule matters at all (0 = no missing HPPD items)
cat("HPPD: participants with >= 1 missing item:", sum(rowSums(is.na(item_mat[data$grp != "Total", , drop = FALSE])) > 0), "\n")
n_nm <- rowSums(!is.na(item_mat))
data$hppd_sum <- ifelse(n_nm >= 6, rowSums(item_mat, na.rm = TRUE), NA)

# has_symptoms: >=1 of 8 items > 0 OR hppd_other == 1
data$has_symptoms <- apply(item_mat, 1, function(r) any(r > 0, na.rm = TRUE)) |
  (!is.na(data$hppd_other) & data$hppd_other == 1)

# B and C binary
data$B_distress <- dplyr::case_when(
  data$hppd_suffering == 2 ~ 1L,
  data$hppd_suffering %in% c(1, 3) ~ 0L, TRUE ~ NA_integer_)
# C: 3 (not attributable) or 4 (unknown) = criterion met, as in the primary definition
# (Methods: "excluded or unknown"); the strict sensitivity definition uses 3 only.
data$C_attrib <- dplyr::case_when(
  data$hppd_disease %in% c(3, 4) ~ 1L,
  data$hppd_disease %in% c(1, 2) ~ 0L, TRUE ~ NA_integer_)

hppd_item_stats <- data %>%
  select(grp, all_of(hppd_items)) %>%
  pivot_longer(-grp, names_to = "var", values_to = "val") %>%
  group_by(grp, var) %>%
  summarise(M = mean(val, na.rm = TRUE), SD = sd(val, na.rm = TRUE), .groups = "drop") %>%
  mutate(label = hppd_item_labels[match(var, hppd_items)],
         code = paste0("A", match(var, hppd_items)),   # A1-A8 as in the PCL-5 figure
         row_id = 1 + match(var, hppd_items))

hppd_sum_stats <- data %>%
  group_by(grp) %>%
  summarise(M = mean(hppd_sum, na.rm = TRUE),
            SD = sd(hppd_sum, na.rm = TRUE), .groups = "drop") %>%
  mutate(var = "hppd_sum", label = "Subscale total  (range 0–24)",
         code = "A", row_id = 1)

hppd_other_pct <- data %>%
  group_by(grp) %>%
  # denominator = all participants (NA = no codable free text = not endorsed),
  #     consistent with has_symptoms
  summarise(M = 100 * mean(hppd_other %in% 1),
            SD = NA_real_, .groups = "drop") %>%
  mutate(var = "hppd_other", label = "Other perceptual phenomena  (%)",
         code = "", row_id = 10)

hppd_atleast1_pct <- data %>%
  group_by(grp) %>%
  summarise(M = 100 * mean(has_symptoms, na.rm = TRUE),
            SD = NA_real_, .groups = "drop") %>%
  mutate(var = "atleast1", label = "≥ 1 phenomenon reported  (%)",
         code = "", row_id = 11)

hppd_crit_stats <- data %>%
  filter(has_symptoms) %>%
  group_by(grp) %>%
  summarise(B = 100 * mean(B_distress, na.rm = TRUE),
            C = 100 * mean(C_attrib,   na.rm = TRUE), .groups = "drop")
cat("HPPD Criterion B/C denominators (symptomatic) by group:\n")
print(data %>% filter(has_symptoms) %>% count(grp))

# ========================= PCL-5 DATA PREP =================================
pcl_items <- sprintf("pcl_%02d", 1:20)
pcl_item_labels_short <- c(                       # sentence case (Sci Rep)
  "Intrusive memories","Trauma-related dreams","Flashbacks",
  "Psychological reactivity","Physiological reactivity",          # B1-B5
  "Internal avoidance","External avoidance",                       # C1-C2
  "Trauma amnesia","Negative beliefs","Distorted blame",
  "Negative emotions","Anhedonia","Estrangement","Emotional numbing",  # D1-D7
  "Irritability / aggression","Reckless behavior","Hypervigilance",
  "Exaggerated startle","Concentration problems","Sleep disturbance"   # E1-E6
)
pcl_codes <- c(sprintf("B%d",1:5), sprintf("C%d",1:2),
               sprintf("D%d",1:7), sprintf("E%d",1:6))
pcl_subscale <- c(rep("B",5), rep("C",2), rep("D",7), rep("E",6))

recode_missing(c(pcl_items, "ptsd_duration", "ptsd_suffering_acute", "ptsd_suffering_general"))

# Per-item M/SD by group
pcl_item_stats <- data %>%
  select(grp, all_of(pcl_items)) %>%
  pivot_longer(-grp, names_to = "var", values_to = "val") %>%
  group_by(grp, var) %>%
  summarise(M = mean(val, na.rm = TRUE), SD = sd(val, na.rm = TRUE), .groups = "drop") %>%
  mutate(idx = match(var, pcl_items),
         label = pcl_item_labels_short[idx],
         code = pcl_codes[idx],
         subscale = pcl_subscale[idx])

# Subscale totals (sum of items within subscale, per participant)
# missing items counted as 0, as in the classification (pcl_sum); all 237 shown.
#     Item means (rows B1-E6) stay based on the available responses.
pcl_subscale_sums <- function(items) {
  m <- as.matrix(data[, items])
  ifelse(rowSums(!is.na(m)) == 0, NA, rowSums(m, na.rm = TRUE))
}
cat("PCL-5: participants with >= 1 missing item (counted as 0 in sums):",
    sum(rowSums(is.na(as.matrix(data[data$grp != "Total", pcl_items]))) > 0), "\n")
data$pcl_B <- pcl_subscale_sums(pcl_items[1:5])
data$pcl_C <- pcl_subscale_sums(pcl_items[6:7])
data$pcl_D <- pcl_subscale_sums(pcl_items[8:14])
data$pcl_E <- pcl_subscale_sums(pcl_items[15:20])
data$pcl_total <- pcl_subscale_sums(pcl_items)

pcl_total_row <- function(varname, label_text, code_text, scale_max) {
  data %>% group_by(grp) %>%
    summarise(M = mean(.data[[varname]], na.rm = TRUE),
              SD = sd(.data[[varname]], na.rm = TRUE), .groups = "drop") %>%
    mutate(var = varname, label = label_text, code = code_text,
           scale_max = scale_max)
}
pcl_B_tot <- pcl_total_row("pcl_B", "Subscale total  (range 0–20)", "B", 20)
pcl_C_tot <- pcl_total_row("pcl_C", "Subscale total  (range 0–8)",  "C", 8)
pcl_D_tot <- pcl_total_row("pcl_D", "Subscale total  (range 0–28)", "D", 28)
pcl_E_tot <- pcl_total_row("pcl_E", "Subscale total  (range 0–24)", "E", 24)
pcl_grand <- pcl_total_row("pcl_total", "Total PCL-5  (range 0–80)",  "Σ", 80)

# F1, F2, G group %s / means
pcl_F1 <- data %>% group_by(grp) %>%
  summarise(val = 100 * mean(ptsd_duration >= 5, na.rm = TRUE), .groups = "drop") %>%
  mutate(label = "Duration > 1 month  (%)", code = "F1")
pcl_F2 <- data %>% group_by(grp) %>%
  summarise(val = mean(ptsd_suffering_acute, na.rm = TRUE),
            SD  = sd(ptsd_suffering_acute, na.rm = TRUE), .groups = "drop") %>%
  mutate(label = "Current suffering  (VAS 0–100)", code = "F2")   # term as in Methods
pcl_G  <- data %>% group_by(grp) %>%
  summarise(val = 100 * mean(ptsd_suffering_general == 1, na.rm = TRUE), .groups = "drop") %>%
  mutate(label = "Distress or impairment  (%)", code = "G")   # item asks about distress OR impairment (criterion d)

# 6. UNIFIED FIGURE FUNCTION ------------------------------------------------

FIG_WIDTH_MM <- 174                               # journal double-column width

# y-axis label style (bold only for subscale/total rows)
y_text <- function(rows_bottom_up)
  suppressWarnings(element_text(hjust = 1, size = FS$axis_y, color = TEXT_DK, lineheight = 0.9, family = FONT,
                                face = ifelse(is_bold_row(rows_bottom_up), "bold", "plain")))

# colour bar with fixed length (works with ggplot2 < 3.5 and >= 3.5)
BAR_W_CM <- 7
cbar <- function() {
  if (packageVersion("ggplot2") >= "3.5.0") {
    guide_colorbar(theme = theme(legend.key.width = unit(BAR_W_CM, "cm"),
                                 legend.key.height = unit(0.35, "cm"),
                                 legend.title.position = "top",
                                 legend.title = element_text(size = FS$legend_title, face = "bold", hjust = 0.5, family = FONT)))
  } else {
    guide_colorbar(title.position = "top", title.hjust = 0.5,
                   barwidth = unit(BAR_W_CM, "cm"), barheight = unit(0.35, "cm"))
  }
}

make_dsm_figure <- function(blue_df, green_df, out_name,
                            blue_rows, green_rows, fig_h_in = 11,
                            blue_title, blue_breaks, blue_labels,
                            green_title = "Criteria (%)",
                            green_row_w = 1) {               # relative row height of panel b (multi-line labels)

  # Ensure all rows have a `code` column (may be "")
  blue_df  <- blue_df  %>% mutate(code = ifelse(is.na(code), "", code))
  green_df <- green_df %>% mutate(code = ifelse(is.na(code), "", code))

  # stop if a label does not match the row order (would silently drop a row)
  miss <- setdiff(c(unique(blue_df$label), unique(green_df$label)), c(blue_rows, green_rows))
  if (length(miss)) stop("Labels not in row order: ", paste(miss, collapse = " | "))

  # M on line 1, (SD) smaller on line 2; cells without SD (percentages) centred
  split_cells <- function(df) df %>%
    mutate(cell_text = gsub("\n", " ", cell_text),
           has_sd = grepl(" \\(", cell_text),
           m_txt  = sub(" \\(.*$", "", cell_text),
           sd_txt = ifelse(has_sd, sub("^[^ ]* ", "", cell_text), NA_character_))
  blue_df  <- split_cells(blue_df)
  green_df <- split_cells(green_df)
  cell_layers <- list(
    geom_text(data = function(d) dplyr::filter(d, has_sd),  aes(label = m_txt,  color = fill_val > 0.5),
              size = FS$cell, nudge_y = 0.19, family = FONT),
    geom_text(data = function(d) dplyr::filter(d, has_sd),  aes(label = sd_txt, color = fill_val > 0.5),
              size = FS$cell_sd, nudge_y = -0.23, family = FONT),
    geom_text(data = function(d) dplyr::filter(d, !has_sd), aes(label = m_txt,  color = fill_val > 0.5),
              size = FS$cell, family = FONT))

  blue_df <- blue_df %>%
    mutate(grp = factor(as.character(grp), levels = GRP_LEVELS),
           label_fct = factor(label, levels = rev(blue_rows)))
  green_df <- green_df %>%
    mutate(grp = factor(as.character(grp), levels = GRP_LEVELS),
           label_fct = factor(label, levels = rev(green_rows)))

  # One code per row label; bold only for subscale/total rows
  blue_codes <- blue_df %>% distinct(label, code) %>%
    mutate(label_fct = factor(label, levels = rev(blue_rows)),
           face = ifelse(is_bold_row(label), "bold", "plain")) %>% arrange(label_fct)
  green_codes <- green_df %>% distinct(label, code) %>%
    mutate(label_fct = factor(label, levels = rev(green_rows)),
           face = ifelse(is_bold_row(label), "bold", "plain")) %>% arrange(label_fct)

  # Code-strip (narrow plot to the left of the heatmap)
  make_code_strip <- function(codes_df, tag) {
    n_rows <- nrow(codes_df)
    ggplot(codes_df, aes(x = 1, y = label_fct)) +
      geom_tile(fill = "white", color = NA) +
      geom_text(aes(label = code, fontface = face), size = FS$code,
                color = TEXT_DK, hjust = 1, family = FONT) +
      # panel letter just above the top-left corner of the panel
      annotate("text", x = 0.5, y = n_rows + 0.5, label = tag, hjust = 0, vjust = -0.4,
               fontface = "bold", size = FS$tag / .pt, family = FONT, color = TEXT_DK) +
      scale_x_continuous(expand = c(0, 0), limits = c(0.5, 1.05)) +
      scale_y_discrete(expand = c(0, 0)) +
      coord_cartesian(clip = "off") +
      theme_void() +
      theme(plot.margin = margin(0, 0, 0, 0),
            plot.background = element_rect(fill = "white", colour = NA))   # no frame
  }

  blue_codes_plot  <- make_code_strip(blue_codes, "a")
  green_codes_plot <- make_code_strip(green_codes, "b")

  # white gap between Total and the four groups
  total_gap <- if (ADD_TOTAL) geom_vline(xintercept = 1.5, color = "white", linewidth = 2.5) else NULL

  p_blue <- ggplot(blue_df, aes(x = grp, y = label_fct, fill = fill_val)) +
    geom_tile(color = "white", linewidth = 0.6) +
    total_gap +
    cell_layers +
    scale_fill_gradient(low = BLUE_LOW, high = BLUE_HIGH, limits = c(0, 1),
                        breaks = blue_breaks, labels = blue_labels,
                        name = blue_title) +
    scale_color_manual(values = c(`FALSE` = TEXT_DK, `TRUE` = "white"), guide = "none") +
    scale_x_discrete(position = "top", breaks = GRP_LEVELS, labels = x_labels) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 10, base_family = FONT) +
    theme(panel.grid = element_blank(),
          panel.border = element_blank(),                       # no frame
          text = element_text(family = FONT),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.tag = element_text(face = "bold", size = FS$tag, family = FONT),
          plot.tag.position = "topleft",
          axis.text.x.top = element_text(size = FS$axis_x, lineheight = 0.95, color = TEXT_DK),
          axis.text.y = y_text(rev(blue_rows)),
          legend.position = "bottom",
          legend.title = element_text(size = FS$legend_title, face = "bold"),
          legend.text = element_text(size = FS$legend_text)) +
    guides(fill = cbar())

  p_green <- ggplot(green_df, aes(x = grp, y = label_fct, fill = fill_val)) +
    geom_tile(color = "white", linewidth = 0.6) +
    total_gap +
    cell_layers +
    scale_fill_gradient(low = GREEN_LOW, high = GREEN_HIGH, limits = c(0, 1),
                        breaks = c(0, 0.25, 0.5, 0.75, 1),
                        labels = c("0%","25%","50%","75%","100%"),
                        name = green_title) +
    scale_color_manual(values = c(`FALSE` = TEXT_DK, `TRUE` = "white"), guide = "none") +
    scale_x_discrete(position = "top", breaks = GRP_LEVELS) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 10, base_family = FONT) +
    theme(panel.grid = element_blank(),
          panel.border = element_blank(),                       # no frame
          text = element_text(family = FONT),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.tag = element_text(face = "bold", size = FS$tag, family = FONT),
          plot.tag.position = "topleft",
          axis.text.x.top = element_blank(),
          axis.text.y = y_text(rev(green_rows)),
          legend.position = "bottom",
          legend.title = element_text(size = FS$legend_title, face = "bold"),
          legend.text = element_text(size = FS$legend_text)) +
    guides(fill = cbar())

  # one 2 x 2 grid (code strip | heatmap) so that the columns of the
  #     blue and green panels line up exactly
  n_blue <- length(blue_rows); n_green <- length(green_rows)
  fig <- wrap_plots(blue_codes_plot, p_blue, green_codes_plot, p_green,
                    ncol = 2, widths = c(0.05, 1), heights = c(n_blue, n_green * green_row_w)) &
    theme(plot.background = element_rect(fill = "white", colour = NA))   # no outer frame

  # 174 mm wide, 600 dpi TIFF (LZW) + vector PDF; check that labels fit
  # TIFF via ragg (uses system fonts such as Calibri), fallback: cairo; plus EPS (vector, Sci Rep)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(paste0(out_name, ".tiff"), fig, width = FIG_WIDTH_MM, height = fig_h_in * 25.4,
           units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
  } else {
    ggsave(paste0(out_name, ".tiff"), fig, width = FIG_WIDTH_MM, height = fig_h_in * 25.4,
           units = "mm", dpi = 600, compression = "lzw", bg = "white", type = "cairo")
  }
  ggsave(paste0(out_name, ".pdf"), fig, width = FIG_WIDTH_MM, height = fig_h_in * 25.4,
         units = "mm", device = cairo_pdf, family = FONT)
  ggsave(paste0(out_name, ".eps"), fig, width = FIG_WIDTH_MM, height = fig_h_in * 25.4,
         units = "mm", device = cairo_ps, family = FONT, fallback_resolution = 600)
  cat("Saved: ", out_name, ".tiff + .pdf + .eps\n", sep = "")
  invisible(fig)
}

# 7. BUILD HPPD FIGURE -------------------------------------------------------
hppd_blue <- bind_rows(
  hppd_sum_stats    %>% mutate(fill_val = M / 24,
                               cell_text = sprintf("%.2f (%.2f)", M, SD)),
  hppd_item_stats   %>% mutate(fill_val = M / 3,
                               cell_text = sprintf("%.2f (%.2f)", M, SD)),
  hppd_other_pct    %>% mutate(fill_val = M / 100,
                               cell_text = sprintf("%.0f%%", M)),
  hppd_atleast1_pct %>% mutate(fill_val = M / 100,
                               cell_text = sprintf("%.0f%%", M))
) %>% arrange(row_id)

HPPD_B_LABEL <- "Distress / impairment\n(% with phenomena)"            # criterion B wording, phenomena
HPPD_C_LABEL <- "Not attributable to another\ncondition  (% with phenomena)"   # wording as in Methods (criterion c); "incl. unknown" in the figure note

hppd_green <- hppd_crit_stats %>%
  select(grp, B_pct = B, C_pct = C) %>%
  pivot_longer(c(B_pct, C_pct), names_to = "which", values_to = "pct") %>%
  mutate(label = ifelse(which == "B_pct", HPPD_B_LABEL, HPPD_C_LABEL),
         code  = ifelse(which == "B_pct", "B", "C"),
         fill_val = pct / 100,
         cell_text = ifelse(is.na(pct), "—", sprintf("%.0f%%", pct)))

hppd_blue_order <- c(
  "Subscale total  (range 0–24)",
  hppd_item_labels,
  "Other perceptual phenomena  (%)",
  "≥ 1 phenomenon reported  (%)"
)
hppd_green_order <- c(HPPD_B_LABEL, HPPD_C_LABEL)
BOLD_ROWS <- c(BOLD_ROWS, "≥ 1 phenomenon reported  (%)", hppd_green_order)

make_dsm_figure(hppd_blue, hppd_green, "Figure3_HPPD",       # name, height, wording
                hppd_blue_order, hppd_green_order, fig_h_in = 7.5,
                blue_title  = "Frequency (0–3)",
                blue_breaks = c(0, 1/3, 2/3, 1),
                blue_labels = c("Absent", "Rarely", "> 5 times but\ninfrequent",
                                "Persistently /\ncontinuously"),
                green_title = "Criteria (%)", green_row_w = 1)   # same row height as panel a

# 8. BUILD PCL-5 FIGURE -----------------------------------------------------
pcl_blue_parts <- list(
  pcl_B_tot %>% mutate(scale_max = 20),
  pcl_item_stats %>% filter(subscale == "B") %>% mutate(scale_max = 4),
  pcl_C_tot,
  pcl_item_stats %>% filter(subscale == "C") %>% mutate(scale_max = 4),
  pcl_D_tot,
  pcl_item_stats %>% filter(subscale == "D") %>% mutate(scale_max = 4),
  pcl_E_tot,
  pcl_item_stats %>% filter(subscale == "E") %>% mutate(scale_max = 4),
  pcl_grand
)
pcl_blue <- bind_rows(pcl_blue_parts) %>%
  mutate(fill_val = pmin(M / scale_max, 1),
         cell_text = sprintf("%.2f (%.2f)", M, SD))

pcl_green <- bind_rows(
  pcl_F1 %>% mutate(fill_val = val / 100, cell_text = sprintf("%.0f%%", val)),
  pcl_F2 %>% mutate(fill_val = val / 100, cell_text = sprintf("%.1f (%.1f)", val, SD)),   # M (SD) as stated in the note
  pcl_G  %>% mutate(fill_val = val / 100, cell_text = sprintf("%.0f%%", val))
)

pcl_blue_order <- c(
  "Subscale total  (range 0–20)",
  pcl_item_labels_short[1:5],
  "Subscale total  (range 0–8)",
  pcl_item_labels_short[6:7],
  "Subscale total  (range 0–28)",
  pcl_item_labels_short[8:14],
  "Subscale total  (range 0–24)",
  pcl_item_labels_short[15:20],
  "Total PCL-5  (range 0–80)"
)
pcl_green_order <- c("Duration > 1 month  (%)",
                     "Current suffering  (VAS 0–100)",
                     "Distress or impairment  (%)")
BOLD_ROWS <- c(BOLD_ROWS, pcl_green_order)                    # all criterion rows bold

make_dsm_figure(pcl_blue, pcl_green, "Figure2_PCL5",         # name, height
                pcl_blue_order, pcl_green_order, fig_h_in = 10.5,
                blue_title  = "Item score (0–4)",
                blue_breaks = c(0, 0.25, 0.5, 0.75, 1),
                blue_labels = c("Not at all", "A little bit", "Moderately",
                                "Quite a bit", "Extremely"),
                green_title = "Criteria (% or VAS mean)")    # VAS row is a mean, not a %

# 9. PRINT VALUES FOR CHECKING ----------------------------------------------
cat("\n=== HPPD sum by group ===\n");   print(hppd_sum_stats)
cat("\n=== HPPD Criteria B/C (among symptomatic) ===\n"); print(hppd_crit_stats)
cat("\n=== PCL-5 totals by group ===\n"); print(pcl_grand)
cat("\n=== PCL-5 F1/F2/G ===\n")
print(pcl_F1); print(pcl_F2); print(pcl_G)

# exact counts for the Results
# computed on the four groups only (the Total rows are copies)
cat("\n=== Perceptual symptoms: counts ===\n")
d4 <- data %>% filter(grp != "Total")
counts <- d4 %>% group_by(grp) %>%
  summarise(n = n(),
            n_symptom = sum(has_symptoms),
            pct_symptom = round(100 * n_symptom / n, 1),
            n_distress = sum(has_symptoms & B_distress %in% 1), .groups = "drop")
print(counts, n = Inf)
n_all  <- nrow(d4)
n_sym  <- sum(d4$has_symptoms)
n_dist <- sum(d4$has_symptoms & d4$B_distress %in% 1)
stopifnot(n_all == N_PERSONS)
cat(sprintf("Any symptom: %d / %d (%.1f%%)\n", n_sym, n_all, 100 * n_sym / n_all))
cat(sprintf("Distress among symptomatic: %d / %d (%.1f%%)\n", n_dist, n_sym, 100 * n_dist / n_sym))
