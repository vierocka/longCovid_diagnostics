###############################################################################
##  10_sex_age_protein.R                                                     ##
##                                                                           ##
##  Purpose : Assess whether protein concentrations co-vary with patient     ##
##            Sex and Age, independently of PCS diagnosis.                   ##
##            If Sex or Age strongly predicts a diagnostic protein, it may   ##
##            confound the NBL-1 / Siglec-9 classifier and limit             ##
##            generalisability.                                               ##
##                                                                           ##
##  Focus proteins: NBL-1, Serglycin, Siglec-9                              ##
##    (the three proteins with strongest diagnostic / severity signal)       ##
##  All 7 proteins are tested; focus proteins are highlighted.               ##
##                                                                           ##
##  Analyses:                                                                ##
##    1. Descriptive: Age and Sex distribution in 2Long4COVID (T1 only).    ##
##    2. Protein vs Age: Spearman correlation, scatter + smooth.             ##
##    3. Protein vs Sex: Mann-Whitney U test, violin/box plots.             ##
##    4. Protein ~ Sex * Age interaction model (linear on log scale).        ##
##    5. Within PCS+ and controls separately (check for confounding).        ##
##    6. Partial correlation: protein ~ Age controlling for PCS diagnosis.   ##
##                                                                           ##
##  Input   : datasets/dataset_2Long4COVID.csv  (246 rows × 29 cols)        ##
##            T1 rows (PCSinTime == 1) are the primary analysis set.        ##
##            Age and Sex were propagated to T2 rows in the data prep step   ##
##            (script 01 region), so T2 rows can also be used if desired.   ##
##                                                                           ##
##  Produces:                                                                ##
##    figures/protein_vs_age_scatter.{pdf,tiff}                             ##
##    figures/protein_vs_sex_boxplot.{pdf,tiff}                             ##
##    figures/protein_sex_age_interaction.{pdf,tiff}                        ##
##                                                                           ##
##  Run order: 10 of 10  (independent of 01-09; only needs the CSV)         ##
###############################################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ppcor)     # for pcor.test (partial correlation)

# setwd("<path/to/repo>")  # set working directory to repo root before running

# ── Load data ─────────────────────────────────────────────────────────────────

lc <- read.table("datasets/dataset_2Long4COVID.csv",
                 sep = "\t", header = TRUE,
                 na.strings = c("", "NA", "na"))

# Primary analysis: T1 only (PCSinTime == 1); Age/Sex are known for all T1 rows.
# Controls (PCSinTime == 0) lack Age/Sex; exclude them from Sex/Age analyses.
lc_T1 <- lc %>% filter(PCSinTime == 1)

# Protein columns (as read by R)
proteins    <- c("VSP29", "CCL7", "NBL.1", "Serglycin", "CD44", "Siglec.9", "LILRB2")
focus_prots <- c("NBL.1", "Serglycin", "Siglec.9")   # highlighted throughout
prot_labels <- c("VSP29", "CCL7", "NBL-1", "Serglycin", "CD44", "Siglec-9", "LILRB2")
focus_labels <- c("NBL-1", "Serglycin", "Siglec-9")

# ── 1. Descriptive: Age and Sex in T1 PCS+ ───────────────────────────────────

cat("=== T1 descriptives ===\n")
cat("N T1 rows:", nrow(lc_T1), "\n")
cat("Sex distribution:\n"); print(table(lc_T1$Sex, useNA = "ifany"))
cat("Age range:", range(lc_T1$Age, na.rm = TRUE), "\n")
cat("Age median (IQR):", median(lc_T1$Age, na.rm = TRUE),
    "(", quantile(lc_T1$Age, 0.25, na.rm = TRUE), "-",
    quantile(lc_T1$Age, 0.75, na.rm = TRUE), ")\n")

# ── 2. Protein vs Age: Spearman correlation ───────────────────────────────────

age_tests <- lapply(seq_along(proteins), function(ii) {
  p  <- proteins[ii]
  df_i <- lc_T1[, c("Age", p)]
  df_i <- df_i[complete.cases(df_i), ]
  ct <- cor.test(log(df_i[[p]]), df_i$Age, method = "spearman", exact = FALSE)
  data.frame(protein  = prot_labels[ii],
             n        = nrow(df_i),
             rho      = ct$estimate,
             p_value  = ct$p.value,
             focus    = prot_labels[ii] %in% focus_labels)
})
age_cor_df <- do.call(rbind, age_tests)
age_cor_df$p_adj <- p.adjust(age_cor_df$p_value, method = "BH")
age_cor_df
# N T1 PCS+ rows: 104  (Sex: F=64, M=27, NA=13; Age range 21–75, median 48 IQR 38.5–57)
# protein    n    rho      p_value  focus  p_adj
# VSP29     74  -0.059   0.620    FALSE  0.787
# CCL7      74   0.055   0.641    FALSE  0.787
# NBL-1     74  -0.048   0.686    TRUE   0.787
# Serglycin 90   0.029   0.787    TRUE   0.787
# CD44      91   0.106   0.319    FALSE  0.787
# Siglec-9  91  -0.041   0.701    TRUE   0.787
# LILRB2    91  -0.098   0.355    FALSE  0.787
# All p_adj=0.787 → no protein shows significant Age association after FDR correction.

# Scatter plot: log(protein) vs Age, one panel per protein
lc_T1_long <- lc_T1 %>%
  dplyr::select(Age, Sex, PCS, all_of(proteins)) %>%
  pivot_longer(cols = all_of(proteins),
               names_to = "protein_raw", values_to = "OD") %>%
  mutate(
    protein    = prot_labels[match(protein_raw, proteins)],
    log_OD     = log(OD),
    focus      = protein %in% focus_labels,
    diagnosis  = factor(PCS, levels = c(0, 1), labels = c("Control", "PCS+"))
  ) %>%
  filter(!is.na(Age), !is.na(OD))

p_age <- ggplot(lc_T1_long, aes(x = Age, y = log_OD,
                                  colour = diagnosis, shape = diagnosis)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, colour = "black", linewidth = 0.8) +
  facet_wrap(~protein, scales = "free_y", nrow = 2) +
  scale_colour_manual(values = c("Control" = "#2166AC", "PCS+" = "#D6604D")) +
  labs(title  = "Protein concentration vs patient Age (T1, log scale)",
       subtitle = "Black line: linear fit across all T1 samples. Spearman rho: see age_cor_df.",
       x = "Age (years)", y = "log(OD)", colour = "Diagnosis", shape = "Diagnosis") +
  theme_bw(base_size = 10)

ggsave("figures/protein_vs_age_scatter.pdf",  p_age, width = 13, height = 7)
ggsave("figures/protein_vs_age_scatter.tiff", p_age, width = 13, height = 7, dpi = 300)


# ── 3. Protein vs Sex: Mann-Whitney U test ────────────────────────────────────

sex_tests <- lapply(seq_along(proteins), function(ii) {
  p    <- proteins[ii]
  df_i <- lc_T1 %>% filter(!is.na(Sex)) %>% dplyr::select(all_of(c(p, "Sex")))
  df_i <- df_i[complete.cases(df_i), ]
  xF   <- log(df_i[[p]][df_i$Sex == "F"])
  xM   <- log(df_i[[p]][df_i$Sex == "M"])
  if (length(xF) < 2 || length(xM) < 2) {
    return(data.frame(protein = prot_labels[ii], nF = length(xF), nM = length(xM),
                      W = NA, p_value = NA, medF = NA, medM = NA))
  }
  wt <- wilcox.test(xF, xM)
  data.frame(protein  = prot_labels[ii],
             nF       = length(xF),
             nM       = length(xM),
             W        = wt$statistic,
             p_value  = wt$p.value,
             medF     = median(xF),
             medM     = median(xM),
             focus    = prot_labels[ii] %in% focus_labels)
})
sex_test_df <- do.call(rbind, sex_tests)
sex_test_df$p_adj <- p.adjust(sex_test_df$p_value, method = "BH")
sex_test_df
# protein    nF  nM   W      p_value  p_adj
# VSP29      50  24  441.5   0.068    0.476
# CCL7       50  24  523.0   0.376    0.520
# NBL-1      50  24  505.5   0.278    0.520
# Serglycin  63  27  718.5   0.247    0.520
# CD44       64  27  783.5   0.487    0.520
# Siglec-9   64  27  948.5   0.465    0.520
# LILRB2     64  27  789.5   0.520    0.520
# All p_adj > 0.47 → no protein shows significant Sex difference after FDR correction.

# Box / violin plot
lc_T1_sex_long <- lc_T1_long %>% filter(!is.na(Sex))

p_sex <- ggplot(lc_T1_sex_long, aes(x = Sex, y = log_OD, fill = Sex)) +
  geom_violin(alpha = 0.4, trim = TRUE) +
  geom_boxplot(width = 0.2, outlier.size = 0.8, fill = "white", alpha = 0.8) +
  facet_wrap(~protein, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("F" = "#E08FAC", "M" = "#5B9BD5")) +
  labs(title    = "Protein concentration by Sex (T1, log scale)",
       subtitle = "Mann-Whitney p-values (BH-adjusted): see sex_test_df.",
       x = "Sex", y = "log(OD)", fill = "Sex") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")

ggsave("figures/protein_vs_sex_boxplot.pdf",  p_sex, width = 13, height = 7)
ggsave("figures/protein_vs_sex_boxplot.tiff", p_sex, width = 13, height = 7, dpi = 300)


# ── 4. Protein ~ Sex * Age interaction (linear model on log scale) ─────────────
# Tests whether the Sex difference in protein level changes with Age,
# and whether Age effect differs between sexes.

interaction_results <- lapply(seq_along(proteins), function(ii) {
  p    <- proteins[ii]
  df_i <- lc_T1 %>%
    filter(!is.na(Sex), !is.na(Age)) %>%
    mutate(log_prot = log(.data[[p]]),
           sex_M    = as.integer(Sex == "M"))
  df_i <- df_i[complete.cases(df_i[, c("log_prot", "Age", "sex_M")]), ]
  if (nrow(df_i) < 10) return(NULL)

  fit <- lm(log_prot ~ Age * sex_M, data = df_i)
  fit_s <- summary(fit)
  s     <- fit_s$coefficients
  data.frame(
    protein      = prot_labels[ii],
    n            = nrow(df_i),
    beta_Age     = s["Age",          "Estimate"],
    p_Age        = s["Age",          "Pr(>|t|)"],
    beta_sexM    = s["sex_M",        "Estimate"],
    p_sexM       = s["sex_M",        "Pr(>|t|)"],
    beta_inter   = if ("Age:sex_M" %in% rownames(s)) s["Age:sex_M", "Estimate"] else NA,
    p_inter      = if ("Age:sex_M" %in% rownames(s)) s["Age:sex_M", "Pr(>|t|)"] else NA,
    R2           = fit_s$r.squared
  )
})
interact_df <- do.call(rbind, Filter(Negate(is.null), interaction_results))
interact_df
# protein    n   beta_Age   p_Age   beta_sexM  p_sexM  beta_inter  p_inter  R2
# VSP29     74   0.0018    0.805    1.085      0.083   -0.0165     0.180    0.077
# CCL7      74   0.0021    0.592    0.576      0.089   -0.0093     0.161    0.061
# NBL-1     74  -0.0021    0.495   -0.040      0.881    0.0021     0.691    0.020
# Serglycin 90   0.0008    0.368    0.054      0.541   -0.0008     0.655    0.022
# CD44      91   0.0022    0.198    0.166      0.317   -0.0030     0.349    0.024
# Siglec-9  91   0.0004    0.917    0.093      0.809   -0.0021     0.777    0.001
# LILRB2    91  -0.0107    0.060   -0.783      0.155    0.0177     0.100    0.051
# No term reaches p<0.05 for any focus protein. LILRB2 p_Age=0.060 marginal (NS after FDR).
# All R2 < 0.08; demographic variables explain negligible protein variance.

# Visualise interaction for focus proteins
focus_long <- lc_T1_sex_long %>% filter(protein %in% focus_labels, !is.na(Sex))

p_inter <- ggplot(focus_long, aes(x = Age, y = log_OD, colour = Sex)) +
  geom_point(alpha = 0.5, size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  facet_wrap(~protein, scales = "free_y") +
  scale_colour_manual(values = c("F" = "#E08FAC", "M" = "#5B9BD5")) +
  labs(title    = "Sex × Age interaction for focus proteins (T1, log scale)",
       subtitle = "Separate regression lines per Sex. Interaction p-values: see interact_df.",
       x = "Age (years)", y = "log(OD)", colour = "Sex") +
  theme_bw(base_size = 11)

ggsave("figures/protein_sex_age_interaction.pdf",  p_inter, width = 11, height = 5)
ggsave("figures/protein_sex_age_interaction.tiff", p_inter, width = 11, height = 5, dpi = 300)


# ── 5. Stratified analysis: PCS+ (controls lack Age/Sex — no stratification possible) ──
# Controls (PCSinTime == 0) have no Age or Sex data; lc_T1 contains only T1 PCS+ rows.
# Stratified analysis is therefore only meaningful within PCS+.

cat("\n=== Protein-Age Spearman in PCS+ T1 (n =", nrow(lc_T1), ") ===\n")
for (p in focus_prots) {
  df_i <- lc_T1[, c("Age", p)]
  df_i <- df_i[complete.cases(df_i), ]
  if (nrow(df_i) < 5) next
  ct <- cor.test(log(df_i[[p]]), df_i$Age, method = "spearman", exact = FALSE)
  cat(sprintf("  %s: rho = %.3f, p = %.4f (n=%d)\n",
              p, ct$estimate, ct$p.value, nrow(df_i)))
}
cat("  (Controls excluded: no Age/Sex data in dataset)\n")


# ── 6. Partial correlation: protein ~ Age, controlling for sampling time ────────
# Controls for the T1/T2 time effect within PCS+ by using all PCS+ rows (T1 + T2)
# and partialling out PCSinTime.
# NOTE: Partialling PCS diagnosis itself is not possible — controls lack Age data,
# so after complete.cases() all remaining rows are PCS+ (PCS constant → singular matrix).

cat("\n=== Partial correlation: protein ~ Age | PCSinTime (all PCS+) ===\n")
lc_pcs <- lc %>% filter(PCS == 1)
for (p in focus_prots) {
  df_pc <- lc_pcs[, c("Age", p, "PCSinTime")]
  df_pc <- df_pc[complete.cases(df_pc), ]
  df_pc[[p]] <- log(df_pc[[p]])
  if (nrow(df_pc) < 10) next
  pc <- pcor.test(df_pc[[p]], df_pc$Age, df_pc$PCSinTime, method = "spearman")
  cat(sprintf("  %s: partial rho = %.3f, p = %.4f (n=%d)\n",
              p, pc$estimate, pc$p.value, nrow(df_pc)))
}
# NBL.1:     partial rho=-0.034, p=0.7456 (n=92)
# Serglycin: partial rho= 0.026, p=0.7640 (n=133)
# Siglec.9:  partial rho=-0.056, p=0.5246 (n=134)
# All NS after controlling for sampling time. Confirms no independent Age effect.
