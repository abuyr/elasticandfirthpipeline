# Correlates of PTSD and HPPD following challenging psychedelic experiences

Analysis code for

> Uyar, A., Irmer, J. P., Lueken, U., Repantis, D., Wolff, M., & Evens, R. *Correlates of PTSD and HPPD Following Challenging Psychedelic Experiences: A Cross-Sectional Study Using Penalized Regression.* Scientific Reports (under review).

The scripts reproduce all analyses reported in the article and its supplement: stability selection with elastic net, split-sample Firth estimation, FLIC prediction models with bootstrap optimism correction, the alternative PTSD and HPPD operationalizations, the descriptive and post hoc analyses, and Figures 2 and 3.

## Data

The data are **not** included. They contain potentially sensitive information (including free-text reports) and are available from the corresponding author on reasonable request (see the Data Availability Statement of the article). With the data, place the files as follows:

| File | Used by | Content |
|---|---|---|
| `01_data/2003data_FROZEN.sav` | 02, 03, 05, 06, 07, 08 | frozen analysis data file (N = 237 with a valid group) |
| `01_data/raw/20250207_Datensatz_SPSS_ENG_n512.sav` | 07 | raw SoSci Survey export of all consenting respondents (N = 512) |

`01_data_preparation.sps` documents how the frozen data file was prepared from the raw export in SPSS (comments in German). It is not part of the R pipeline.

## Scripts

| Script | Reproduces | Runtime |
|---|---|---|
| `02_scripts/01_data_preparation.sps` | data preparation (SPSS; documentation) | – |
| `02_scripts/02_main_analysis.R` | Tables 2 and 3, Supplementary Tables S2 and S3 | several hours (bootstrap) |
| `02_scripts/03_alternative_operationalizations.R` | Supplementary Table S1 (nine reruns of 02 without bootstrap) | several hours |
| `02_scripts/04_cooccurrence.R` | Supplementary Table S5, Panel D | seconds |
| `02_scripts/05_posthoc_analyses.R` | post hoc comparisons in the Results; agreement and co-occurrence checks of the response to the reviewers | seconds |
| `02_scripts/06_table1.R` | Table 1 | about a minute |
| `02_scripts/07_attrition.R` | participant flow and Supplementary Table S4 | seconds |
| `02_scripts/08_figures.R` | Figures 2 and 3 | seconds |

Figure 1 (analysis pipeline) is a diagram and is not produced by code.

## How to run

1. Install R (4.6.2 was used) and the packages below.
2. Place the data files in `01_data/` as described above.
3. From the repository root, run `Rscript 00_run_all.R` (or open `00_run_all.R` in RStudio and click *Source*). Each script runs in its own R process; console output is written to `03_output/logs/`. Steps can be switched off at the top of `00_run_all.R`.

Each script can also be run on its own in RStudio (*Source*): it sets its working directory itself. Results are written to `03_output/` (one folder per run of the main analysis, e.g. `Primary_final/`), figures to `04_figures/`. All random processes are seeded; parallel random-number streams use `doRNG`, so results do not depend on the number of cores.

**Packages**: glmnet (5.2), logistf (1.26.1), pROC (1.19.1), detectseparation (0.4.0), doRNG (1.8.6.3), doParallel, foreach, caret, haven, dplyr, tidyr, ggplot2, ggtext, patchwork, ragg, rstatix, openxlsx. The versions of all packages used are written to `sessionInfo.txt` in each output folder of the main analysis. Figures 2 and 3 use the font Calibri.

## Notes

- **Reporting tiers.** Variables are classified by their selection frequency f across 1,000 random half-samples: association (f ≥ .75), candidate (.60 ≤ f < .75) and not stably selected (f < .60). The output of `02_main_analysis.R` additionally labels f ≤ q/p (9/82 ≈ .11) as "rarely selected"; the article reports both lower tiers together as "not stably selected".
- **Outcome contrasts.** M1 any case vs. subclinical, M2 PTSD (full sample), M3 HPPD (full sample), M4 PTSD-only vs. subclinical, M5 HPPD-only vs. subclinical, M6 comorbid vs. subclinical.
- **Alternative operationalizations.** PTSD: `original`, `dsm5_count`, `cutoff_only`, `dsm5_pure`, `cutoff_pure`; HPPD: `original`, `strict` (definitions in `02_main_analysis.R`; letters A–J as in Supplementary Table S1).
- **No person-level data** are written to the shareable outputs (`share_results/` of the main analysis contains aggregated results only). The `.RData` files of the main analysis contain the analysis data and must not be shared.
- Parts of the code were written with the help of generative AI tools (see the AI Statement of the article); all code was checked by J.P.I. and A.U.

## License

MIT (see `LICENSE`). If you use this code, please cite the article.
