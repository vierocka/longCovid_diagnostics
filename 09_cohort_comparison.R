###############################################################################
##  09_cohort_comparison.R                                                   ##
##                                                                           ##
##  Purpose : Intra- and inter-cohort protein comparison.                   ##
##            Asks: are protein levels consistent within the derivation      ##
##            cohort (2Long4COVID T1 vs T2) and between cohorts (2Long4COVID ##
##            T1 vs BEYOND)?  Quantifies systematic technical offsets and   ##
##            whether z-scaling removes them.                                ##
##                                                                           ##
##  Key questions:                                                           ##
##    1. Within 2Long4COVID: do proteins change from T1 to T2 (paired)?     ##
##    2. Between cohorts: do raw OD values differ (cohort / batch effects)?  ##
##    3. After z-scaling to full derivation (T1+T2) mean/SD: offset gone?   ##
##    4. Siglec-9 ×2 correction in BEYOND cohort: what is its magnitude?    ##
##    5. Protein OD range overlap between cohorts (density plots).          ##
##                                                                           ##
##  Background on inter-cohort differences:                                  ##
##    Raw ELISA optical density values differ SYSTEMATICALLY between the     ##
##    derivation cohort (2Long4COVID, Cologne) and the BEYOND validation     ##
##    cohort (multi-centre German government programme).  These differences  ##
##    are attributed to assay / batch effects: different laboratories,       ##
##    reagent lots, measurement platforms, and operator protocols.  They     ##
##    do NOT represent biological differences per se.                        ##
##                                                                           ##
##  Z-scaling rationale (no-leakage normalisation):                          ##
##    The full derivation cohort (2Long4COVID T1+T2) mean and SD define      ##
##    the reference: z = (x - mu_deriv) / sigma_deriv                       ##
##    These SAME parameters are applied to BEYOND — no data from the         ##
##    validation cohort informs the scaling.  Z-scaling removes     ##
##    the systematic mean offset (location effect), but a residual offset    ##
##    may persist if scale differences or non-linear batch effects exist.    ##
##    After z-scaling, Wilcoxon tests show whether any residual inter-batch  ##
##    offset remains; significant results indicate that z-scoring alone is   ##
##    insufficient to fully harmonise cohorts.                               ##
##                                                                           ##
##    The diagnostic AUC is rank-based and is therefore ROBUST to these     ##
##    residual offsets.  However, sensitivity and specificity at a fixed     ##
##    probability threshold depend on calibration; the derivation threshold  ##
##    should be applied in external validation to assess true generalisability##
##    (see 04_validation.R for threshold-locking logic).                    ##
##                                                                           ##
##  Siglec-9 correction:                                                     ##
##    BEYOND cohort used a different quantification algorithm yielding ~0.5× ##
##    values; the corrected column Siglec-9_corrected (= Siglec-9 × 2) is   ##
##    already stored in dataset_BEYONDcohort.csv and is used here.           ##
##                                                                           ##
##  Input   : datasets/dataset_2Long4COVID.csv  (246 rows × 29 cols)        ##
##            datasets/dataset_BEYONDcohort.csv (199 rows × 10 cols)        ##
##  Produces:                                                                ##
##    figures/cohort_raw_OD_boxplots.{pdf,tiff}                             ##
##    figures/cohort_zscaled_boxplots.{pdf,tiff}                            ##
##    figures/T1_vs_T2_paired_change.{pdf,tiff}                             ##
##    figures/cohort_OD_range_overlap.{pdf,tiff}                            ##
##                                                                           ##
##  Run order: 9 of 10  (independent of 01-08; only needs the two CSVs)     ##
###############################################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# setwd("<path/to/repo>")  # set working directory to repo root before running

# ── Load data ─────────────────────────────────────────────────────────────────

lc <- read.table("datasets/dataset_2Long4COVID.csv",
                 sep = "\t", header = TRUE,
                 na.strings = c("", "NA", "na"))

bey <- read.table("datasets/dataset_BEYONDcohort.csv",
                  sep = "\t", header = TRUE,
                  na.strings = c("", "NA", "na"))

# Protein column names in 2Long4COVID (as read by R with check.names=TRUE)
# NBL-1 → NBL.1, Siglec-9 → Siglec.9
proteins_lc <- c("VSP29", "CCL7", "NBL.1", "Serglycin", "CD44", "Siglec.9", "LILRB2")

# BEYOND protein columns — Siglec-9 is replaced by Siglec-9_corrected
# check.names=TRUE converts "Siglec-9_corrected" → "Siglec.9_corrected"
proteins_bey <- c("VSP29", "CCL7", "NBL.1", "Serglycin", "CD44",
                  "Siglec.9_corrected", "LILRB2")

# Common display names for plots
protein_labels <- c("VSP29", "CCL7", "NBL-1", "Serglycin", "CD44", "Siglec-9", "LILRB2")

# ── 1. Intra-cohort: T1 vs T2 paired changes in 2Long4COVID ──────────────────

# Strip a/b replicate suffix to recover unique patient IDs
lc$patient <- gsub("[ab]$", "", as.character(lc$sample))

# Patients with BOTH T1 and T2 rows
paired_pts <- lc %>%
  group_by(patient) %>%
  filter(any(PCSinTime == 1) & any(PCSinTime == 2)) %>%
  pull(patient) %>%
  unique()

# For replicates (a/b), average within patient × timepoint before pairing
lc_paired <- lc %>%
  filter(patient %in% paired_pts, PCSinTime %in% c(1, 2)) %>%
  group_by(patient, PCSinTime) %>%
  summarise(across(all_of(proteins_lc), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

# Wide format: one row per patient, T1 and T2 columns per protein
lc_wide <- lc_paired %>%
  pivot_wider(names_from = PCSinTime,
              values_from = all_of(proteins_lc),
              names_glue = "{.value}_T{PCSinTime}")

# Paired tests: Wilcoxon signed-rank (T1 vs T2) for each protein
paired_tests <- lapply(seq_along(proteins_lc), function(ii) {
  p <- proteins_lc[ii]
  col_T1 <- paste0(p, "_T1")
  col_T2 <- paste0(p, "_T2")
  x1 <- lc_wide[[col_T1]]
  x2 <- lc_wide[[col_T2]]
  ok <- complete.cases(x1, x2)
  if (sum(ok) < 5) return(data.frame(protein = protein_labels[ii], n_pairs = sum(ok),
                                      W = NA, p_value = NA))
  wt <- wilcox.test(x1[ok], x2[ok], paired = TRUE)
  data.frame(protein  = protein_labels[ii],
             n_pairs  = sum(ok),
             W        = wt$statistic,
             p_value  = wt$p.value)
})
paired_test_df <- do.call(rbind, paired_tests)
paired_test_df$p_adj <- p.adjust(paired_test_df$p_value, method = "BH")
paired_test_df

# Long format for plotting T1 vs T2 within paired patients
lc_paired_long <- lc_paired %>%
  pivot_longer(cols = all_of(proteins_lc),
               names_to = "protein_raw", values_to = "OD") %>%
  mutate(
    protein  = protein_labels[match(protein_raw, proteins_lc)],
    timepoint = factor(PCSinTime, levels = c(1, 2), labels = c("T1", "T2"))
  )

p_paired <- ggplot(lc_paired_long, aes(x = timepoint, y = log(OD + 1e-6),
                                        group = patient)) +
  geom_line(alpha = 0.3, colour = "grey50") +
  geom_point(aes(colour = timepoint), size = 1.5, alpha = 0.7) +
  facet_wrap(~protein, scales = "free_y", nrow = 2) +
  scale_colour_manual(values = c("T1" = "#2166AC", "T2" = "#D6604D")) +
  labs(title = "Within-patient protein change: T1 vs T2 (2Long4COVID, n=43 pairs)",
       subtitle = "Each line = one patient. y-axis: log(OD). BH-adjusted Wilcoxon p-values see paired_test_df.",
       x = "Timepoint", y = "log(OD)", colour = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")

ggsave("figures/T1_vs_T2_paired_change.pdf",  p_paired, width = 12, height = 6)
ggsave("figures/T1_vs_T2_paired_change.tiff", p_paired, width = 12, height = 6, dpi = 300)


# ── 2. Z-scaling: standardise to full derivation cohort mean/SD ───────────────
# All downstream between-cohort comparisons use z-scores.
# Reference: full 2Long4COVID derivation cohort (all complete cases, T1+T2).
# The same mu and sd are applied to BEYOND — no data leakage.
#
# IMPORTANT: z-scoring is applied to log(OD), not raw OD, consistent with
# 04_validation.R where models are fit on log(OD) and z-scoring uses:
#   mean_NBL1 <- mean(df$log_NBL1)   # df = all complete cases, T1+T2, N=157
#   df$log_NBL1_z <- (df$log_NBL1 - mean_NBL1) / sd_NBL1
# 04_validation.R uses the full derivation set (NOT T1 only): verified parameters
#   log_NBL1: mean=6.2884, sd=0.2717; log_Sig9: mean=-0.4289, sd=0.3493

z_params <- sapply(proteins_lc, function(p) {
  x <- log(lc[[p]])
  c(mu = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
})
z_params   # inspect reference parameters (log-scale mean and SD)

# Apply z-scoring to log(OD) for 2Long4COVID (all timepoints)
lc_z <- lc
for (ii in seq_along(proteins_lc)) {
  p <- proteins_lc[ii]
  lc_z[[paste0(p, "_z")]] <- (log(lc[[p]]) - z_params["mu", p]) / z_params["sd", p]
}

# Apply same z-scoring to BEYOND (using full derivation log-scale mu/sd)
# Siglec-9_corrected in BEYOND maps to Siglec.9 in 2Long4COVID
# BEYOND only contains NBL-1, Serglycin, Siglec-9_corrected (3 of 7 proteins); skip missing.
bey_z <- bey
for (ii in seq_along(proteins_lc)) {
  p_lc  <- proteins_lc[ii]      # reference parameter key
  p_bey <- proteins_bey[ii]     # column name in BEYOND CSV
  if (!is.null(bey[[p_bey]]) && length(bey[[p_bey]]) > 0) {
    bey_z[[paste0(p_lc, "_z")]] <-
      (log(bey[[p_bey]]) - z_params["mu", p_lc]) / z_params["sd", p_lc]
  }
}


# ── 3. Between-cohort comparison: raw ODs and z-scores ────────────────────────

# Build a combined long-format table for plotting
# 2Long4COVID: use T1 only for primary comparison (same as derivation)
# BEYOND only has 3 proteins; filter to those present for the BEYOND raw-OD plot
valid_bey_prots <- proteins_bey[proteins_bey %in% colnames(bey)]

lc_T1_long <- lc %>%
  filter(PCSinTime == 1) %>%
  dplyr::select(all_of(proteins_lc)) %>%
  pivot_longer(everything(), names_to = "protein_raw", values_to = "OD") %>%
  mutate(cohort   = "2Long4COVID T1",
         protein  = protein_labels[match(protein_raw, proteins_lc)])

lc_T2_long <- lc %>%
  filter(PCSinTime == 2) %>%
  dplyr::select(all_of(proteins_lc)) %>%
  pivot_longer(everything(), names_to = "protein_raw", values_to = "OD") %>%
  mutate(cohort   = "2Long4COVID T2",
         protein  = protein_labels[match(protein_raw, proteins_lc)])

bey_long <- bey %>%
  dplyr::select(all_of(valid_bey_prots)) %>%
  pivot_longer(everything(), names_to = "protein_raw", values_to = "OD") %>%
  mutate(cohort   = "BEYOND",
         protein  = protein_labels[match(protein_raw, proteins_bey)])

all_raw_long <- bind_rows(lc_T1_long, lc_T2_long, bey_long) %>%
  filter(!is.na(OD)) %>%
  mutate(cohort = factor(cohort,
                         levels = c("2Long4COVID T1", "2Long4COVID T2", "BEYOND")))

p_raw <- ggplot(all_raw_long, aes(x = cohort, y = log(OD + 1e-6), fill = cohort)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.7) +
  facet_wrap(~protein, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("2Long4COVID T1" = "#2166AC",
                                "2Long4COVID T2" = "#92C5DE",
                                "BEYOND"         = "#D6604D")) +
  labs(title = "Raw protein OD: inter-cohort comparison (log scale)",
       subtitle = "BEYOND Siglec-9 uses ×2-corrected values (Siglec-9_corrected column).",
       x = NULL, y = "log(OD)", fill = "Cohort") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave("figures/cohort_raw_OD_boxplots.pdf",  p_raw, width = 13, height = 7)
ggsave("figures/cohort_raw_OD_boxplots.tiff", p_raw, width = 13, height = 7, dpi = 300)

# Z-scaled version
z_cols_lc  <- paste0(proteins_lc, "_z")

# z-cols present in bey_z depend on which proteins existed in BEYOND
z_cols_bey <- z_cols_lc[z_cols_lc %in% colnames(bey_z)]

lc_T1_z_long <- lc_z %>%
  filter(PCSinTime == 1) %>%
  dplyr::select(all_of(z_cols_lc)) %>%
  pivot_longer(everything(), names_to = "z_col", values_to = "z") %>%
  mutate(cohort  = "2Long4COVID T1",
         protein = protein_labels[match(sub("_z$", "", z_col), proteins_lc)])

lc_T2_z_long <- lc_z %>%
  filter(PCSinTime == 2) %>%
  dplyr::select(all_of(z_cols_lc)) %>%
  pivot_longer(everything(), names_to = "z_col", values_to = "z") %>%
  mutate(cohort  = "2Long4COVID T2",
         protein = protein_labels[match(sub("_z$", "", z_col), proteins_lc)])

bey_z_long <- bey_z %>%
  dplyr::select(all_of(z_cols_bey)) %>%
  pivot_longer(everything(), names_to = "z_col", values_to = "z") %>%
  mutate(cohort  = "BEYOND",
         protein = protein_labels[match(sub("_z$", "", z_col), proteins_lc)])

all_z_long <- bind_rows(lc_T1_z_long, lc_T2_z_long, bey_z_long) %>%
  filter(!is.na(z)) %>%
  mutate(cohort = factor(cohort,
                         levels = c("2Long4COVID T1", "2Long4COVID T2", "BEYOND")))

p_z <- ggplot(all_z_long, aes(x = cohort, y = z, fill = cohort)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~protein, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("2Long4COVID T1" = "#2166AC",
                                "2Long4COVID T2" = "#92C5DE",
                                "BEYOND"         = "#D6604D")) +
  labs(title = "Z-scaled proteins: inter-cohort comparison",
       subtitle = "Z-scored in log(OD) space using full derivation cohort (T1+T2) mean/SD (matches 04_validation.R). Dashed line = z = 0.",
       x = NULL, y = "Z-score of log(OD)", fill = "Cohort") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave("figures/cohort_zscaled_boxplots.pdf",  p_z, width = 13, height = 7)
ggsave("figures/cohort_zscaled_boxplots.tiff", p_z, width = 13, height = 7, dpi = 300)


# ── 4. OD range overlap — density curves per cohort ───────────────────────────
# Focus: NBL-1, Serglycin, Siglec-9 (the 3 proteins present in both cohorts
# and informative for the diagnostic/severity model).
# Three panels:
#   (a) raw log(OD)          — shows inter-cohort batch offset
#   (b) log(z-scaled), classic  — within-cohort z-score of log(OD); each cohort
#       centred at 0 by its own mean/SD → maximum possible overlap
#   (c) log(z-scaled), derivation ref — z-score of log(OD) using full derivation
#       (T1+T2) mean/SD (no-leakage; matches 04_validation.R); residual offset reveals batch effect

proteins_3    <- c("NBL-1", "Serglycin", "Siglec-9")
col_vals      <- c("2Long4COVID T1" = "#2166AC",
                   "2Long4COVID T2" = "#92C5DE",
                   "BEYOND"         = "#D6604D")

raw_3 <- all_raw_long %>% filter(protein %in% proteins_3)

# Panel (a) — raw log(OD)
p_dens_raw <- ggplot(raw_3, aes(x = log(OD), fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  facet_wrap(~protein, scales = "free", nrow = 1) +
  scale_fill_manual(values = col_vals) +
  scale_colour_manual(values = col_vals) +
  labs(title = "Protein OD distribution overlap: raw (log scale)",
       subtitle = "Natural log; consistent with log(OD) used in all regression models.",
       x = "log(OD)", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 11)

# Panel (b) — classic within-cohort z-score of log(OD)
# Each cohort normalised by its own log(OD) mean and SD, so all cohorts are
# centred at 0 by construction. Shows the maximum achievable overlap.
z_classic <- raw_3 %>%
  group_by(protein, cohort) %>%
  mutate(z = (log(OD) - mean(log(OD), na.rm = TRUE)) / sd(log(OD), na.rm = TRUE)) %>%
  ungroup()

p_dens_z_classic <- ggplot(z_classic, aes(x = z, fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~protein, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = col_vals) +
  scale_colour_manual(values = col_vals) +
  labs(title = "Protein OD distribution overlap: log(z-scaled)",
       subtitle = "Classic z-scaling: each cohort centred by its own log(OD) mean/SD. Dashed line = z = 0.",
       x = "Z-score of log(OD)", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 11)

# Panel (c) — full-derivation z-score of log(OD), matching 04_validation.R.
# Reuses z_params from section 2 (full lc, na.rm=TRUE) for consistency with
# cohort_zscaled_boxplots. 04_validation.R uses all derivation rows (T1+T2), not T1 only.
# Lookup table: protein label -> column index in z_params
z_params_lookup <- setNames(
  list("NBL.1", "Serglycin", "Siglec.9"),
  c("NBL-1",   "Serglycin", "Siglec-9")
)

z_model_3 <- raw_3 %>%
  group_by(protein) %>%
  mutate(z = (log(OD) - z_params["mu", z_params_lookup[[protein[1]]]]) /
               z_params["sd", z_params_lookup[[protein[1]]]]) %>%
  ungroup() %>%
  mutate(protein = factor(protein, levels = proteins_3))

p_dens_z_T1 <- ggplot(z_model_3, aes(x = z, fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~protein, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = col_vals) +
  scale_colour_manual(values = col_vals) +
  labs(title = "Protein OD distribution overlap: log(z-scaled)",
       subtitle = "Z-scored in log(OD) space using full derivation cohort (T1+T2) mean/SD (matches 04_validation.R). Dashed line = z = 0.",
       x = "Z-score of log(OD)", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 11)

p_dens_combined <- p_dens_raw / p_dens_z_classic / p_dens_z_T1 +
  plot_annotation(title = "OD range and distribution overlap: NBL-1, Serglycin, Siglec-9")

ggsave("figures/cohort_OD_range_overlap.pdf",
       p_dens_combined, width = 10, height = 14)
ggsave("figures/cohort_OD_range_overlap.tiff",
       p_dens_combined, width = 10, height = 14, dpi = 300)

# Version 0 (original): z-scored on raw OD — appended below current panels
# Recovered from first committed version of this script (commit ed90061).
# The original z-params were computed from raw (not log) T1 OD values, which
# produces extreme z-scores for skewed proteins (e.g. CCL7 z ~ 254) and is
# inconsistent with 04_validation.R.  Retained here for comparison.
lc_T1 <- lc %>% filter(PCSinTime == 1)
z_params_orig <- sapply(proteins_lc, function(p) {
  x <- lc_T1[[p]]
  c(mu = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
})

lc_z_orig <- lc
for (ii in seq_along(proteins_lc)) {
  p <- proteins_lc[ii]
  lc_z_orig[[paste0(p, "_z")]] <- (lc[[p]] - z_params_orig["mu", p]) / z_params_orig["sd", p]
}
bey_z_orig <- bey
for (ii in seq_along(proteins_lc)) {
  p_lc <- proteins_lc[ii]; p_bey <- proteins_bey[ii]
  if (!is.null(bey[[p_bey]]) && length(bey[[p_bey]]) > 0)
    bey_z_orig[[paste0(p_lc, "_z")]] <-
      (bey[[p_bey]] - z_params_orig["mu", p_lc]) / z_params_orig["sd", p_lc]
}
z_cols_bey_orig <- z_cols_lc[z_cols_lc %in% colnames(bey_z_orig)]

lc_T1_z_orig <- lc_z_orig %>% filter(PCSinTime == 1) %>% dplyr::select(all_of(z_cols_lc)) %>%
  pivot_longer(everything(), names_to = "z_col", values_to = "z") %>%
  mutate(cohort = "2Long4COVID T1", protein = protein_labels[match(sub("_z$", "", z_col), proteins_lc)])
lc_T2_z_orig <- lc_z_orig %>% filter(PCSinTime == 2) %>% dplyr::select(all_of(z_cols_lc)) %>%
  pivot_longer(everything(), names_to = "z_col", values_to = "z") %>%
  mutate(cohort = "2Long4COVID T2", protein = protein_labels[match(sub("_z$", "", z_col), proteins_lc)])
bey_z_orig_long <- bey_z_orig %>% dplyr::select(all_of(z_cols_bey_orig)) %>%
  pivot_longer(everything(), names_to = "z_col", values_to = "z") %>%
  mutate(cohort = "BEYOND", protein = protein_labels[match(sub("_z$", "", z_col), proteins_lc)])
all_z_orig_long <- bind_rows(lc_T1_z_orig, lc_T2_z_orig, bey_z_orig_long) %>%
  filter(!is.na(z)) %>%
  mutate(cohort = factor(cohort, levels = c("2Long4COVID T1", "2Long4COVID T2", "BEYOND")))

p_dens_raw_orig <- ggplot(all_raw_long, aes(x = log(OD + 1e-6), fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  facet_wrap(~protein, scales = "free", nrow = 2) +
  scale_fill_manual(values   = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  scale_colour_manual(values = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  labs(title = "Protein OD distribution overlap: raw (log scale) [original]",
       x = "log(OD)", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 10)

p_dens_z_orig <- ggplot(all_z_orig_long, aes(x = z, fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~protein, scales = "free_y", nrow = 2) +
  scale_fill_manual(values   = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  scale_colour_manual(values = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  labs(title = "Protein OD distribution overlap: z-scaled (original — raw OD z-scored)",
       subtitle = "Original version: z-scored on raw OD, not log(OD). CCL7 z-scores reach ~254.",
       x = "Z-score of raw OD", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 10)

p_dens_all <- p_dens_raw / p_dens_z_T1 / p_dens_raw_orig / p_dens_z_orig +
  plot_annotation(title = "OD range overlap: corrected (top two) vs original raw-OD z-scoring (bottom two)")

# Saved to a separate file — does NOT overwrite the main 3-panel figure.
ggsave("figures/cohort_OD_range_overlap_v0comparison.pdf",
       p_dens_all, width = 14, height = 24)
ggsave("figures/cohort_OD_range_overlap_v0comparison.tiff",
       p_dens_all, width = 14, height = 24, dpi = 300)

# Version 2: linear scale (no log transformation)
p_dens_raw_lin <- ggplot(all_raw_long, aes(x = OD, fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  facet_wrap(~protein, scales = "free", nrow = 2) +
  scale_fill_manual(values   = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  scale_colour_manual(values = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  labs(title = "Protein OD distribution overlap: raw (linear scale)",
       x = "OD", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 10)

p_dens_z_lin <- ggplot(all_z_long, aes(x = z, fill = cohort, colour = cohort)) +
  geom_density(alpha = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~protein, scales = "free", nrow = 2) +
  scale_fill_manual(values   = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  scale_colour_manual(values = c("2Long4COVID T1" = "#2166AC",
                                  "2Long4COVID T2" = "#92C5DE",
                                  "BEYOND"         = "#D6604D")) +
  labs(title = "Protein OD distribution overlap: z-scaled (linear scale)",
       subtitle = "Z-scored in log(OD) space using full derivation cohort (T1+T2) mean/SD (matches 04_validation.R). Dashed line = z = 0.",
       x = "Z-score of log(OD)", y = "Density", fill = "Cohort", colour = "Cohort") +
  theme_bw(base_size = 10)

p_dens_combined_lin <- p_dens_raw_lin / p_dens_z_lin +
  plot_annotation(title = "OD range and distribution overlap before and after z-scaling")

ggsave("figures/cohort_OD_range_overlap_nolog.pdf",
       p_dens_combined_lin, width = 14, height = 12)
ggsave("figures/cohort_OD_range_overlap_nolog.tiff",
       p_dens_combined_lin, width = 14, height = 12, dpi = 300)


# ── 5. Population-level hypothesis tests: 2Long4COVID T1 vs BEYOND ────────────
# Wilcoxon rank-sum test on z-scaled values per protein.
# Significant = systematic offset remains after z-scaling (unexpected if batches are comparable).

cross_cohort_tests <- lapply(seq_along(proteins_lc), function(ii) {
  p  <- proteins_lc[ii]
  zc <- paste0(p, "_z")
  x1 <- lc_z[[zc]][lc_z$PCSinTime == 1]
  x2 <- bey_z[[zc]]
  # Protein absent from BEYOND — return NA row
  if (is.null(x2) || length(x2) == 0) {
    return(data.frame(protein = protein_labels[ii],
                      n_T1 = sum(complete.cases(x1)), n_BEYOND = 0,
                      W = NA, p_value = NA,
                      median_T1 = median(x1, na.rm = TRUE), median_BEYOND = NA))
  }
  x1 <- x1[complete.cases(x1)]
  x2 <- x2[complete.cases(x2)]
  wt <- wilcox.test(x1, x2)
  data.frame(protein   = protein_labels[ii],
             n_T1      = length(x1),
             n_BEYOND  = length(x2),
             W         = wt$statistic,
             p_value   = wt$p.value,
             median_T1 = median(x1, na.rm = TRUE),
             median_BEYOND = median(x2, na.rm = TRUE))
})
cross_cohort_df <- do.call(rbind, cross_cohort_tests)
cross_cohort_df$p_adj <- p.adjust(cross_cohort_df$p_value, method = "BH")
cross_cohort_df
# Significant p after z-scaling → residual inter-batch offset beyond a simple location shift.
