###############################################################################
##  05_sensitivity.R                                                         ##
##                                                                           ##
##  Purpose : Sensitivity and supplementary analyses addressing reviewers    ##
##            and testing robustness of the diagnostic framework.            ##
##            These results informed final model choices but are not the     ##
##            primary findings.                                              ##
##            Includes:                                                      ##
##              - Severity-based PCS redefinition (Score >= 26.25 = PCS+)   ##
##                Conclusion: NBL-1 loses signal; definition rejected.       ##
##              - Two-stage clinical model (Stage 1: diagnosis via           ##
##                NBL-1 + Siglec-9; Stage 2: severity via Serglycin)        ##
##              - Merged cohort analysis (derivation + BEYOND combined)      ##
##  Depends : Run 04_validation.R first                                      ##
##            (needs: df, df3, newDF, newMAT, newMAT3, fit_z, fit3_z,       ##
##             fit2_z_ref, bootstrap_auc_firth(), roc_to_df(),              ##
##             smooth_interp(), fpr_grid)                                    ##
##  Input   : (all data already loaded by 04_validation.R)                  ##
##  Produces: Sensitivity ROC plots, two-stage model figure,                 ##
##            merged cohort ROC (ROC_merged_cohort_Firth.{tiff,pdf})        ##
##                                                                           ##
##  Run order: 5 of 6                                                        ##
###############################################################################



#######################################################################################################
# ############# NEW LONG COVID CLUSTERING BASED ON SEVERITY ###############
# IF SEVERITY SCORE >= 26.25 THEN PCS=1 (YES), IF LESS THEN PCS=0 (NO) ####################
# Key change in PCS definition
# Group Original_model  New_severity_model
# Healthy (Score = 0 or NA) PCS = 0 PCS = 0
# Mild PCS+ (0 < Score < 26.25) PCS = 1 PCS = 0 ← main change
# Severe PCS+ (Score ≥ 26.25) PCS = 1 PCS = 1

# if NBL-1 and Siglec-9 still point the same way as the diagnostic model, the proteins track severity too. 
# If they flip or lose significance, they primarily mark PCS presence rather than severity per se.


###############################################################################
##  SEVERITY-BASED PCS CUTOFF: Score >= 26.25  =  PCS+                      ##
##                                                                           ##
##  Previously: PCS = 0 if Score == 0  (healthy controls only)              ##
##  NOW:        PCS = 0 if Score <  26.25  (mild / healthy)                 ##
##              PCS = 1 if Score >= 26.25  (severe COVID)                   ##
##                                                                           ##
##  Everything below is independent of the earlier PCS-diagnosis section.   ##
##  Just source it after the rest of the script (df, newDF, newMAT, and     ##
##  the helper functions roc_to_df / bootstrap_auc_firth must be in scope). ##
###############################################################################

suppressPackageStartupMessages({
  library(logistf)
  library(pROC)
  library(dplyr)
  library(ggplot2)
})

SEV_CUTOFF <- 26.25   # ← change here if you ever want to test another value


# ── 1. Redefine PCS in the DERIVATION cohort ─────────────────────────────────
# tab$Score is NA for healthy controls → NA < 26.25 is FALSE → PCS = 0  (correct)
tab_sev <- tab %>%
  mutate(PCS_sev = as.integer(!is.na(Score) & Score >= SEV_CUTOFF))

cat("=== Derivation — severity-based PCS (Score >=", SEV_CUTOFF, ") ===\n")
print(table(tab_sev$PCS_sev, dnn = "PCS_sev"))
# PCS_sev
# 0   1 
# 180  66 


cat("\nCross-tab: original PCS vs severity PCS\n")
print(table(Original_PCS = tab_sev$PCS, Severity_PCS = tab_sev$PCS_sev))
# Rows = 0 / 1 (original); Columns = 0 / 1 (new severity definition)
# Patients originally PCS+ but Score < 26.25 → now PCS-;
#                   Severity_PCS
# Original_PCS    0   1
#             0  45   0
#             1 135  66


# ── 2. Build analysis data frame ─────────────────────────────────────────────
df_sev <- tab_sev %>%
  transmute(
    PCS      = PCS_sev,
    NBL1     = as.numeric(NBL.1),
    Sig9     = as.numeric(Siglec.9)
  ) %>%
  mutate(
    log_NBL1 = log(NBL1),
    log_Sig9 = log(Sig9)
  ) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9))

cat("\nDerivation df_sev: N =", nrow(df_sev), "\n")
cat("PCS distribution (0 = mild/healthy, 1 = severe):\n")
print(table(df_sev$PCS))
# EPV = n_PCS1 / 2 predictors — print so you can judge sample size
# 0   1 
# 112  45 

# ── 3. Correlation check (should stay similar to original) ───────────────────
cat("\nSpearman correlation log_NBL1 vs log_Sig9:\n")
print(cor.test(df_sev$log_NBL1, df_sev$log_Sig9, method = "spearman"))
# p-value = 0.4876
# rho=-0.05580254 

# ── 4. Firth penalised logistic regression ───────────────────────────────────
fit_sev <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df_sev)

cat("\n--- Firth model (severity-based PCS, derivation) ---\n")
print(summary(fit_sev))
# Compare directions and magnitudes to the original diagnostic model:
# Original intercept ~69, NBL1 ~-10, Sig9 ~+3.85
# New model coefficients may differ if the severe subgroup has a
# different protein signature than the full PCS+ group.

# logistf(formula = PCS ~ log_NBL1 + log_Sig9, data = df_sev)
# Model fitted by Penalized ML
# Coefficients:
#  coef  se(coef) lower 0.95 upper 0.95      Chisq            p method
# (Intercept)  4.6807751 4.5505118  -4.121841 14.0387605  1.0685132 3.012815e-01      2
# log_NBL1    -0.7219105 0.7261884  -2.214729  0.6831401  0.9968105 3.180835e-01      2
# log_Sig9     2.8150494 0.6532566   1.600655  4.2066739 23.8742292 1.028393e-06      2

# Likelihood ratio test=25.57018 on 2 df, p=2.802245e-06, n=157
# Wald test = 36.86046 on 2 df, p = 9.904963e-09logistf(formula = PCS ~ log_NBL1 + log_Sig9, data = df_sev)
# Model fitted by Penalized ML
# Confidence intervals and p-values by Profile Likelihood 

# Coefficients:
#  (Intercept)    log_NBL1    log_Sig9 
#   4.6807751  -0.7219105   2.8150494 

# Likelihood ratio test=25.57018 on 2 df, p=2.802245e-06, n=157

# ── 5. Apparent AUC ──────────────────────────────────────────────────────────
roc_sev_deriv  <- roc(df_sev$PCS, fit_sev$predict, quiet = TRUE)
auc_sev_deriv  <- as.numeric(auc(roc_sev_deriv))
ci_sev_deriv   <- ci.auc(roc_sev_deriv)
cut_sev_deriv  <- coords(roc_sev_deriv, "best", best.method = "youden")

cat("\nDerivation apparent AUC:", round(auc_sev_deriv, 4), "\n") # 0.7716 
cat("95% CI (DeLong):", round(ci_sev_deriv[1], 4), "-", round(ci_sev_deriv[3], 4), "\n") # 0.6977 - 0.8456 
cat("Youden threshold:", round(cut_sev_deriv$threshold, 4), "\n") # 0.2205 
cat("Sensitivity:     ", round(cut_sev_deriv$sensitivity, 4), "\n") # 0.9111 
cat("Specificity:     ", round(cut_sev_deriv$specificity, 4), "\n") # 0.5446


# ── 6. Bootstrap optimism-corrected AUC ──────────────────────────────────────
# bootstrap_auc_firth() must already be defined and called earlier in the script.
boot_sev <- bootstrap_auc_firth(
  PCS ~ log_NBL1 + log_Sig9,
  data = df_sev,
  B    = 500
)
cat("\nBootstrap validation (Firth, severity-based):\n")
cat("  Apparent AUC:           ", round(boot_sev$auc_apparent, 4), "\n") #  0.7716 
cat("  Optimism (mean):        ", round(boot_sev$optimism_mean, 4), "\n") # NaN
cat("  Optimism-corrected AUC: ", round(boot_sev$auc_optimism_corrected, 4), "\n") # NaN
cat("  Optimism 95% CI: [",
    round(boot_sev$optimism_q025, 4), ",",
    round(boot_sev$optimism_q975, 4), "]\n")
cat("  Bootstrap failures:", boot_sev$n_failed, "/ 500\n") # Bootstrap failures: 500 / 500
# If failures >> original, near-separation is even more pronounced after
# re-labelling mild PCS+ patients as controls.

# ── 7. Z-score derivation parameters (needed for cross-cohort application) ───
mean_NBL1_sev <- mean(df_sev$log_NBL1)
sd_NBL1_sev   <- sd(df_sev$log_NBL1)
mean_Sig9_sev <- mean(df_sev$log_Sig9)
sd_Sig9_sev   <- sd(df_sev$log_Sig9)

cat("\nDerivation scaling (severity model):\n")
cat("  log_NBL1: mean =", round(mean_NBL1_sev, 4), " sd =", round(sd_NBL1_sev, 4), "\n")
# log_NBL1: mean = 6.2884  sd = 0.2717 
cat("  log_Sig9:  mean =", round(mean_Sig9_sev, 4), " sd =", round(sd_Sig9_sev, 4), "\n")
# log_Sig9:  mean = -0.4289  sd = 0.3493 

df_sev$log_NBL1_z <- (df_sev$log_NBL1 - mean_NBL1_sev) / sd_NBL1_sev
df_sev$log_Sig9_z <- (df_sev$log_Sig9  - mean_Sig9_sev) / sd_Sig9_sev

fit_sev_z <- logistf(PCS ~ log_NBL1_z + log_Sig9_z, data = df_sev)

bsev0 <- fit_sev_z$coefficients["(Intercept)"]
bsev1 <- fit_sev_z$coefficients["log_NBL1_z"]
bsev2 <- fit_sev_z$coefficients["log_Sig9_z"]

cat("\nZ-scored Firth coefficients (severity model):\n")
cat("  Intercept: ", round(bsev0, 4), "\n") # -1.0662 
cat("  log_NBL1_z:", round(bsev1, 4), "\n") # -0.1962 
cat("  log_Sig9_z:", round(bsev2, 4), "\n") # 0.9832 


# ── 8. Apply to VALIDATION cohort ─────────────────────────────────────────────
# newDF must already be loaded (read.table in the original script).
# Columns used: same as the original section — c(2, 5, 7) = Score, NBL.1, Siglec.9.

newDFred_sev        <- newDF[, c(2, 5, 7)]
newMAT_sev          <- newDFred_sev[complete.cases(newDFred_sev), ]

# Redefine PCS using the severity cutoff
# Score = 0  → healthy → PCS 0 (below threshold)
# Score > 0 but < 26.25 → mild PCS → PCS 0
# Score >= 26.25 → severe → PCS 1
newMAT_sev$PCS <- as.integer(newMAT_sev$Score >= SEV_CUTOFF)

# Clean protein columns (same NA-string handling as original)
newMAT_sev$NBL.1    <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT_sev$NBL.1))))
newMAT_sev$Siglec.9 <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT_sev$Siglec.9))))
newMAT_sev          <- newMAT_sev[!is.na(newMAT_sev$NBL.1) & !is.na(newMAT_sev$Siglec.9), ]

# Sebastian's assay correction (×2) — same as original
newMAT_sev$Siglec.9_corrected <- newMAT_sev$Siglec.9 * 2

cat("\n=== Validation — severity-based PCS (Score >=", SEV_CUTOFF, ") ===\n")
cat("N =", nrow(newMAT_sev), "\n") # 155
cat("PCS distribution:\n")
print(table(newMAT_sev$PCS))
# Expect 0 = healthy + mild,  1 = severe only → far fewer positives
#   0   1 
#  46 109 


# Z-score using DERIVATION parameters (no leakage)
newMAT_sev$log_NBL1_z <- (log(newMAT_sev$NBL.1)                   - mean_NBL1_sev) / sd_NBL1_sev
newMAT_sev$log_Sig9_z <- (log(newMAT_sev$Siglec.9_corrected) - mean_Sig9_sev) / sd_Sig9_sev

# Apply z-scored model
lp_new_sev   <- bsev0 + bsev1 * newMAT_sev$log_NBL1_z + bsev2 * newMAT_sev$log_Sig9_z
prob_new_sev <- 1 / (1 + exp(-lp_new_sev))


# ── 9. Validation metrics ─────────────────────────────────────────────────────
roc_sev_valid <- roc(newMAT_sev$PCS, prob_new_sev, quiet = TRUE)
auc_sev_valid <- as.numeric(auc(roc_sev_valid))
ci_sev_valid  <- ci.auc(roc_sev_valid)
cut_sev_valid <- coords(roc_sev_valid, "best", best.method = "youden")

cat("\nValidation AUC:", round(auc_sev_valid, 4), "\n") # 0.7402 
cat("95% CI (DeLong):", round(ci_sev_valid[1], 4), "-", round(ci_sev_valid[3], 4), "\n") # 95% CI (DeLong): 0.6511 - 0.8294 
print(cut_sev_valid)
# threshold specificity sensitivity
# 0.02123773   0.7826087   0.6605505

cat("\nConfusion matrix (Youden threshold):\n")
print(table(
  predicted = ifelse(prob_new_sev > cut_sev_valid$threshold, 1, 0),
  actual    = newMAT_sev$PCS
))
#           actual
# predicted  0  1
#         0 36 37
#         1 10 72

# ── 10. ROC plot (derivation vs validation) ───────────────────────────────────
# roc_to_df() is defined earlier in the script
roc_deriv_sev_z <- roc(df_sev$PCS, fit_sev_z$predict, quiet = TRUE)

roc_df_sev <- rbind(
  roc_to_df(roc_deriv_sev_z,
            paste0("Derivation  AUC = ", round(auc(roc_deriv_sev_z), 3),
                   "\n95% CI: ", round(ci.auc(roc_deriv_sev_z)[1], 3),
                   "\u2013", round(ci.auc(roc_deriv_sev_z)[3], 3))),
  roc_to_df(roc_sev_valid,
            paste0("Validation  AUC = ", round(auc_sev_valid, 3),
                   "\n95% CI: ", round(ci_sev_valid[1], 3),
                   "\u2013", round(ci_sev_valid[3], 3)))
)

p_roc_sev <- ggplot(roc_df_sev, aes(x = FPR, y = TPR, colour = cohort)) +
  geom_line(linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  scale_colour_manual(values = c("cornflowerblue", "salmon")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  labs(
    title  = paste0("ROC curves \u2014 Firth severity model (Score \u2265 ", SEV_CUTOFF, ")\nNBL-1 + Siglec-9"),
    x      = "1 \u2212 Specificity (False Positive Rate)",
    y      = "Sensitivity (True Positive Rate)",
    colour = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.62, 0.18),
    legend.text       = element_text(size = 10),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold")
  )

print(p_roc_sev)

# ggsave("ROC_severity_26.25_derivation_vs_validation.tiff", plot = p_roc_sev, width = 5.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("ROC_severity_26.25_derivation_vs_validation.pdf", plot = p_roc_sev, width = 5.5, height = 5.5)


# ── 11. Decision boundary plot (derivation, raw log-scale) ───────────────────
b0_sev <- fit_sev$coefficients["(Intercept)"]
b1_sev <- fit_sev$coefficients["log_NBL1"]
b2_sev <- fit_sev$coefficients["log_Sig9"]

df_sev$prob      <- fit_sev$predict
df_sev$PCS_label <- factor(df_sev$PCS, levels = c(0, 1),
                           labels = c("Non-severe (Score < 26.25)", "Severe (Score \u2265 26.25)"))

x_range_sev <- range(df_sev$log_NBL1, na.rm = TRUE)
y_range_sev <- range(df_sev$log_Sig9,  na.rm = TRUE)

x_seq_sev <- seq(x_range_sev[1] - 0.1, x_range_sev[2] + 0.1, length.out = 200)

# Decision boundary (P = 0.50): b0 + b1*x + b2*y = 0  →  y = -(b0+b1*x)/b2
y_bound_sev  <- -(b0_sev + b1_sev * x_seq_sev) / b2_sev
boundary_sev <- data.frame(log_NBL1 = x_seq_sev, log_Sig9 = y_bound_sev) %>%
  filter(log_Sig9 >= y_range_sev[1] - 0.1,
         log_Sig9 <= y_range_sev[2] + 0.1)

# Probability contour lines
probs_contour   <- c(0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95)
contour_sev_lst <- lapply(probs_contour, function(p) {
  lp_target <- log(p / (1 - p))
  y_vals    <- (lp_target - b0_sev - b1_sev * x_seq_sev) / b2_sev
  data.frame(log_NBL1   = x_seq_sev,
             log_Sig9   = y_vals,
             prob_level = p) %>%
    filter(log_Sig9 >= y_range_sev[1] - 0.1,
           log_Sig9 <= y_range_sev[2] + 0.1)
})
contour_df_sev <- bind_rows(contour_sev_lst)

p_bound_sev <- ggplot() +
  
  # probability contour lines
  geom_line(data   = contour_df_sev,
            aes(x = log_NBL1, y = log_Sig9, group = prob_level),
            colour = "red", linewidth = 0.6, alpha = 0.8) +
  
  # decision boundary (P = 0.50)
  geom_line(data   = boundary_sev,
            aes(x = log_NBL1, y = log_Sig9),
            colour = "red", linewidth = 1.5) +
  
  # patient points coloured by predicted probability
  geom_point(data = df_sev,
             aes(x = log_NBL1, y = log_Sig9, fill = prob),
             shape = 21, size = 2.8, colour = "grey30", stroke = 0.3, alpha = 0.85) +
  
  scale_fill_viridis_c(
    name      = "P(Severe)",
    limits    = c(0, 1),
    breaks    = c(0.25, 0.50, 0.75, 1.00),
    option    = "viridis",
    direction = -1
  ) +
  
  labs(
    title    = paste0("Decision boundary \u2014 Firth severity model\n",
                      "PCS (Score \u2265 ", SEV_CUTOFF, ") ~ log(NBL-1) + log(Siglec-9)"),
    subtitle = paste0("Threshold = 0.50 (red line)  |  AUC = ", round(auc_sev_deriv, 3),
                      "  |  Sens = ", round(cut_sev_deriv$sensitivity, 3),
                      "  |  Spec = ", round(cut_sev_deriv$specificity, 3)),
    x        = "log(NBL-1)",
    y        = "log(Siglec-9)"
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "right",
    plot.title       = element_text(face = "bold")
  )

print(p_bound_sev)

# ggsave("NBL1_Siglec9_Firth_severity_26.25.tiff", plot = p_bound_sev, width = 8, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("NBL1_Siglec9_Firth_severity_26.25.pdf", plot = p_bound_sev, width = 8, height = 5.5)


cat("\nDone \u2014 severity-based Firth model (Score \u2265", SEV_CUTOFF, ").\n")

###############################################################################
##  TWO-STAGE CLINICAL MODEL                                                 ##
##                                                                           ##
##  Stage 1 — DIAGNOSIS  : Is this patient PCS+?                            ##
##            Markers    : NBL-1 + Siglec-9  (Firth logistic, additive)     ##
##            Outcome    : PCS (0 = healthy, 1 = any Long COVID)            ##
##                                                                           ##
##  Stage 2 — SEVERITY   : How severe is this PCS+ patient?                 ##
##            Marker     : Serglycin (linear model, restricted to PCS+)     ##
##            Outcome    : Score (continuous)                                ##
##                                                                           ##
##  Rationale (already demonstrated in the script):                         ##
##    • NBL1 + Siglec-9 AUC = 0.968  for diagnosis                         ##
##    • NBL1 + Siglec-9 AUC = 0.699  for severity (BioPCS3, lines 500-506) ##
##    • Serglycin R² = 0.505 for Score in linear regression (line 240)      ##
##    • Score cutoff 26.25 collapses EPV and loses NBL1's entire signal     ##
##                                                                           ##
##  Prerequisites: df, newMAT (with log_Serg / Serglycin) already in scope ##
##  from the main script.                                                    ##
###############################################################################

suppressPackageStartupMessages({
  library(logistf)   # Firth Stage 1
  library(pROC)
  library(dplyr)
  library(ggplot2)
  library(rms)       # calibrate / validate Stage 1
})

SEV_CUTOFF <- 26.25   # only used for descriptive labelling below


# ════════════════════════════════════════════════════════════════════════════
# STAGE 1 — DIAGNOSIS  (NBL-1 + Siglec-9, Firth)
# ════════════════════════════════════════════════════════════════════════════
# This is the model already validated in the main script (AUC 0.968 / 0.888).
# We just re-confirm it here for the two-stage narrative.

cat("══ Stage 1: Diagnostic model (NBL-1 + Siglec-9) ══\n")
fit_diag <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df)

roc_diag  <- roc(df$PCS, fit_diag$predict, quiet = TRUE)
cut_diag  <- coords(roc_diag, "best", best.method = "youden")

cat("Apparent AUC:", round(auc(roc_diag), 4), "\n")
cat("Youden threshold:", round(cut_diag$threshold, 4),
    " Sens:", round(cut_diag$sensitivity, 4),
    " Spec:", round(cut_diag$specificity, 4), "\n")

# Add predicted diagnosis probability to df
df$p_diag   <- fit_diag$predict
df$pred_PCS <- as.integer(df$p_diag >= cut_diag$threshold)

cat("\nConfusion matrix (derivation):\n")
print(table(predicted = df$pred_PCS, actual = df$PCS))


# ════════════════════════════════════════════════════════════════════════════
# STAGE 2 — SEVERITY  (Serglycin linear model, PCS+ only)
# ════════════════════════════════════════════════════════════════════════════
# Restricted to clinically confirmed PCS+ patients who have a Score.
# The healthy controls have Score = NA and are excluded by design.

cat("\n══ Stage 2: Severity model (Serglycin ~ Score, PCS+ only) ══\n")

df_sev2 <- df %>%
  filter(PCS == 1, !is.na(log_Serg)) %>%
  # pull Score from tab (aligned by complete-case rows used for df)
  mutate(Score = tab$Score[complete.cases(tab[, c("PCS", "NBL.1", "Siglec.9")])]) %>%
  filter(!is.na(Score))

cat("N (PCS+ with Score):", nrow(df_sev2), "\n")
cat("Score range:", min(df_sev2$Score), "-", max(df_sev2$Score), "\n")
cat("Score >= 26.25:", sum(df_sev2$Score >= SEV_CUTOFF), "patients\n")

# Linear model: Score ~ log(Serglycin)
fit_sev2 <- lm(Score ~ log_Serg, data = df_sev2)
cat("\nSeverity model summary:\n")
print(summary(fit_sev2))
# Expect: large positive Serglycin coefficient, R² ~0.50 (from earlier section)

# Spearman correlation (non-parametric check)
cor_sev <- cor.test(df_sev2$log_Serg, df_sev2$Score, method = "spearman")
cat("\nSpearman rho:", round(cor_sev$estimate, 4),
    " p =", format(cor_sev$p.value, scientific = TRUE, digits = 3), "\n")

# Severity predictions for PCS+ patients
df_sev2$pred_Score <- predict(fit_sev2)

# Classify severe (predicted Score >= 26.25) vs non-severe within PCS+
df_sev2$pred_severe <- as.integer(df_sev2$pred_Score >= SEV_CUTOFF)
df_sev2$true_severe <- as.integer(df_sev2$Score       >= SEV_CUTOFF)

cat("\nSeverity confusion matrix (PCS+ only, threshold", SEV_CUTOFF, "):\n")
print(table(predicted_severe = df_sev2$pred_severe,
            actual_severe    = df_sev2$true_severe))


# ════════════════════════════════════════════════════════════════════════════
# VALIDATION — Stage 2 in independent cohort
# ════════════════════════════════════════════════════════════════════════════
# newMAT must have: Score, NBL.1, Siglec.9, Siglec.9_corrected, PCS, log_Serg
# (log_Serg = log(Serglycin) — add if missing)

cat("\n══ Validation cohort — Stage 2 (Serglycin severity) ══\n")

if (!"log_Serg" %in% colnames(newMAT)) {
  newMAT$log_Serg <- log(as.numeric(newMAT$Serglycin))
}

newMAT_sev2 <- newMAT %>%
  filter(PCS == 1, !is.na(Score), !is.na(log_Serg))

cat("N (validation PCS+ with Score):", nrow(newMAT_sev2), "\n")
cat("Score >= 26.25:", sum(newMAT_sev2$Score >= SEV_CUTOFF), "patients\n")

# Apply derivation model to validation PCS+
newMAT_sev2$pred_Score   <- predict(fit_sev2, newdata = newMAT_sev2)
newMAT_sev2$pred_severe  <- as.integer(newMAT_sev2$pred_Score  >= SEV_CUTOFF)
newMAT_sev2$true_severe  <- as.integer(newMAT_sev2$Score       >= SEV_CUTOFF)

# Spearman in validation
cor_val <- cor.test(newMAT_sev2$log_Serg, newMAT_sev2$Score, method = "spearman")
cat("Validation Spearman rho:", round(cor_val$estimate, 4),
    " p =", format(cor_val$p.value, scientific = TRUE, digits = 3), "\n")

# R² in validation (variance explained)
ss_res <- sum((newMAT_sev2$Score - newMAT_sev2$pred_Score)^2)
ss_tot <- sum((newMAT_sev2$Score - mean(newMAT_sev2$Score))^2)
r2_val <- 1 - ss_res / ss_tot
cat("Validation R²:", round(r2_val, 4), "\n")

cat("\nValidation severity confusion matrix (threshold", SEV_CUTOFF, "):\n")
print(table(predicted_severe = newMAT_sev2$pred_severe,
            actual_severe    = newMAT_sev2$true_severe))


# ════════════════════════════════════════════════════════════════════════════
# PLOT — Summary figure for the two-stage model
# ════════════════════════════════════════════════════════════════════════════

# ── Plot A: Stage 1 ROC (derivation) ─────────────────────────────────────────
roc_df_diag <- data.frame(
  FPR    = 1 - roc_diag$specificities,
  TPR    = roc_diag$sensitivities,
  panel  = paste0("Stage 1: Diagnosis\nNBL-1 + Siglec-9 (Firth)\nAUC = ",
                  round(auc(roc_diag), 3))
)

# ── Plot B: Stage 2 scatter — derivation + validation ─────────────────────────
scatter_df <- rbind(
  data.frame(log_Serg = df_sev2$log_Serg,
             Score    = df_sev2$Score,
             cohort   = "Derivation"),
  data.frame(log_Serg = newMAT_sev2$log_Serg,
             Score    = newMAT_sev2$Score,
             cohort   = "Validation")
)

# Spearman labels per cohort
rho_labels <- data.frame(
  cohort = c("Derivation", "Validation"),
  label  = c(
    paste0("\u03c1 = ", round(cor_sev$estimate, 3),
           "  p ", ifelse(cor_sev$p.value < 1e-6, "< 10\u207b\u2076",
                          paste0("= ", signif(cor_sev$p.value, 2)))),
    paste0("\u03c1 = ", round(cor_val$estimate, 3),
           "  p ", ifelse(cor_val$p.value < 1e-6, "< 10\u207b\u2076",
                          paste0("= ", signif(cor_val$p.value, 2))))
  ),
  x = c(min(df_sev2$Score,       na.rm = TRUE) + 1,
        min(newMAT_sev2$Score,    na.rm = TRUE) + 1),
  y = c(max(df_sev2$log_Serg,    na.rm = TRUE) * 0.95,
        max(newMAT_sev2$log_Serg, na.rm = TRUE) * 0.95)
)

p_stage1 <- ggplot(roc_df_diag, aes(x = FPR, y = TPR)) +
  geom_line(colour = "cornflowerblue", linewidth = 1.3) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  geom_hline(yintercept = cut_diag$sensitivity, linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = 1 - cut_diag$specificity, linetype = "dotted", colour = "grey40") +
  annotate("point",
           x = 1 - cut_diag$specificity,
           y = cut_diag$sensitivity,
           size = 3, colour = "red") +
  annotate("text",
           x = 1 - cut_diag$specificity + 0.04,
           y = cut_diag$sensitivity - 0.04,
           label = paste0("Youden\nSens=", round(cut_diag$sensitivity, 2),
                          "\nSpec=", round(cut_diag$specificity, 2)),
           size = 3, hjust = 0) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(title = unique(roc_df_diag$panel),
       x = "1 \u2212 Specificity", y = "Sensitivity") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11))

p_stage2 <- ggplot(scatter_df, aes(x = Score, y = log_Serg)) +
  geom_point(alpha = 0.5, size = 1.8, colour = "steelblue") +
  geom_smooth(method = "lm", colour = "red", se = TRUE, linewidth = 1) +
  geom_vline(xintercept = SEV_CUTOFF, linetype = "dashed",
             colour = "orange", linewidth = 0.8) +
  annotate("text", x = SEV_CUTOFF + 1, y = -Inf, vjust = -0.5,
           label = paste0("Severe\n\u2265 ", SEV_CUTOFF),
           size = 3, colour = "orange4", hjust = 0) +
  geom_text(data  = rho_labels,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE, size = 3.2, hjust = 0) +
  facet_wrap(~cohort, scales = "free") +
  labs(title = "Stage 2: Severity (Serglycin ~ Score, PCS+ only)",
       x = "Severity score", y = "log(Serglycin)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11))

# Combine with patchwork if available, otherwise print separately
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_combined <- (p_stage1 | p_stage2) +
    plot_annotation(
      title   = "Two-stage model: Diagnosis (NBL-1 + Siglec-9) → Severity (Serglycin)",
      subtitle = paste0("Stage 1 classifies PCS+ vs healthy | ",
                        "Stage 2 grades severity among PCS+ (Score \u2265 ", SEV_CUTOFF, " = severe)"),
      theme = theme(plot.title    = element_text(face = "bold", size = 13),
                    plot.subtitle = element_text(size = 10))
    )
  print(p_combined)
#  ggsave("TwoStage_diagnosis_severity.tiff", plot = p_combined, width = 12, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("TwoStage_diagnosis_severity.pdf", plot = p_combined, width = 12, height = 5.5)
} else {
  print(p_stage1)
  print(p_stage2)
#  ggsave("Stage1_diagnosis_ROC.tiff", plot = p_stage1, width = 5.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("Stage2_severity_scatter.tiff", plot = p_stage2, width = 9, height = 5, dpi = 300, device = "tiff", compression = "lzw")
}

cat("\nDone \u2014 two-stage model complete.\n")

######################## merged #########################
# ═══════════════════════════════════════════════════════════════════════════════
# PLOT 2 — Merged cohort analysis (derivation + validation combined)
# ═══════════════════════════════════════════════════════════════════════════════

# ── 2a. Build merged data frame ───────────────────────────────────────────────
# Derivation: log values already in df3
deriv_merged <- df3 %>%
  transmute(
    PCS      = PCS,
    log_NBL1 = log_NBL1,
    log_Sig9 = log_Sig9,       # raw log(Siglec.9)
    log_Serg = log_Serg,
    cohort   = "Derivation"
  )

# Validation: use Siglec.9_corrected (×2) to match assay to derivation
valid_merged <- newMAT3 %>%
  transmute(
    PCS      = PCS,
    log_NBL1 = log(NBL.1),
    log_Sig9 = log(Siglec.9_corrected),
    log_Serg = log(Serglycin),
    cohort   = "Validation"
  )

merged <- bind_rows(deriv_merged, valid_merged)

cat("\n╔══════════════════════════════════════════════╗\n")
cat("║  Merged cohort                                ║\n")
cat("╚══════════════════════════════════════════════╝\n")
cat("N total:", nrow(merged), "\n")
cat("PCS distribution:\n")
print(table(merged$PCS, dnn = "PCS"))
cat("EPV (minority / 3 predictors):",
    round(min(table(merged$PCS)) / 3, 1), "\n")
# With both cohorts combined EPV should be comfortably > 10.


# ── 2b. Z-score on merged data (self-contained — no leakage issue here) ───────
# For a merged-cohort analysis we use merged-cohort grand mean/sd.
m_NBL1 <- mean(merged$log_NBL1);  s_NBL1 <- sd(merged$log_NBL1)
m_Sig9 <- mean(merged$log_Sig9);  s_Sig9 <- sd(merged$log_Sig9)
m_Serg <- mean(merged$log_Serg);  s_Serg <- sd(merged$log_Serg)

merged$z_NBL1 <- (merged$log_NBL1 - m_NBL1) / s_NBL1
merged$z_Sig9 <- (merged$log_Sig9 - m_Sig9)  / s_Sig9
merged$z_Serg <- (merged$log_Serg - m_Serg)  / s_Serg

cat("\nMerged scaling parameters:\n")
cat("  log_NBL1: mean =", round(m_NBL1, 4), "  sd =", round(s_NBL1, 4), "\n")
cat("  log_Sig9: mean =", round(m_Sig9, 4), "  sd =", round(s_Sig9, 4), "\n")
cat("  log_Serg: mean =", round(m_Serg, 4), "  sd =", round(s_Serg, 4), "\n")


# ── 2c. Firth model on merged data — 3-protein ────────────────────────────────
fit_merged3 <- logistf(PCS ~ z_NBL1 + z_Sig9 + z_Serg, data = merged)

cat("\n--- Firth model — merged cohort, 3-protein ---\n")
print(summary(fit_merged3))

# ── 2d. Firth model on merged data — 2-protein (for comparison) ───────────────
fit_merged2 <- logistf(PCS ~ z_NBL1 + z_Sig9, data = merged)

# ── 2e. ROC — merged (apparent) ───────────────────────────────────────────────
roc_merged3 <- roc(merged$PCS, fit_merged3$predict, quiet = TRUE)
roc_merged2 <- roc(merged$PCS, fit_merged2$predict, quiet = TRUE)

cat("\n── Merged cohort AUC (apparent) ────────────────\n")
cat("2-protein:", round(as.numeric(auc(roc_merged2)), 4),
    "  95% CI:", round(ci.auc(roc_merged2)[1], 4),
    "-", round(ci.auc(roc_merged2)[3], 4), "\n")
cat("3-protein:", round(as.numeric(auc(roc_merged3)), 4),
    "  95% CI:", round(ci.auc(roc_merged3)[1], 4),
    "-", round(ci.auc(roc_merged3)[3], 4), "\n")

# DeLong test on merged
dl_merged <- roc.test(roc_merged3, roc_merged2, method = "delong")
cat("DeLong 2 vs 3 protein (merged): p =", round(dl_merged$p.value, 4), "\n")


# ── 2f. Bootstrap optimism correction — merged ────────────────────────────────
cat("\n── Bootstrap validation — merged 3-protein ─────\n")
boot_merged3 <- bootstrap_auc_firth(
  PCS ~ z_NBL1 + z_Sig9 + z_Serg,
  data = merged,
  B    = 500
)
cat("Apparent AUC:            ", round(boot_merged3$auc_apparent,           4), "\n")
cat("Optimism (mean):         ", round(boot_merged3$optimism_mean,          4), "\n")
cat("Optimism-corrected AUC:  ", round(boot_merged3$auc_optimism_corrected, 4), "\n")
cat("Optimism 95% CI: [",
    round(boot_merged3$optimism_q025, 4), ",",
    round(boot_merged3$optimism_q975, 4), "]\n")
cat("Bootstrap failures:", boot_merged3$n_failed, "/ 500\n") # 500/500

cat("\n── Bootstrap validation — merged 2-protein ─────\n")
boot_merged2 <- bootstrap_auc_firth(
  PCS ~ z_NBL1 + z_Sig9,
  data = merged,
  B    = 500
)
cat("Apparent AUC:            ", round(boot_merged2$auc_apparent,           4), "\n")
cat("Optimism-corrected AUC:  ", round(boot_merged2$auc_optimism_corrected, 4), "\n")


# ── 2g. Youden thresholds ─────────────────────────────────────────────────────
cut_merged3 <- coords(roc_merged3, "best", best.method = "youden")
cut_merged2 <- coords(roc_merged2, "best", best.method = "youden")

cat("\n── Youden thresholds (merged) ──────────────────\n")
cat("3-protein  threshold:", round(cut_merged3$threshold,   4),
    " Sens:", round(cut_merged3$sensitivity, 4),
    " Spec:", round(cut_merged3$specificity, 4), "\n")
cat("2-protein  threshold:", round(cut_merged2$threshold,   4),
    " Sens:", round(cut_merged2$sensitivity, 4),
    " Spec:", round(cut_merged2$specificity, 4), "\n")


# ── 2h. Cohort-stratified AUC (sanity check — should resemble split results) ──
roc_m3_deriv <- roc(merged$PCS[merged$cohort == "Derivation"],
                    fit_merged3$predict[merged$cohort == "Derivation"],
                    quiet = TRUE)
roc_m3_valid <- roc(merged$PCS[merged$cohort == "Validation"],
                    fit_merged3$predict[merged$cohort == "Validation"],
                    quiet = TRUE)

cat("\n── Merged model stratified by cohort ───────────\n")
cat("Derivation stratum AUC:", round(as.numeric(auc(roc_m3_deriv)), 4), "\n") # 0.956
cat("Validation stratum AUC:", round(as.numeric(auc(roc_m3_valid)), 4), "\n") # 0.9356
# If these are substantially higher than the split-model validation AUC,
# the merged model is benefiting from data leakage — note it in methods.


# ── 2i. Smoothed ROC data for plot ────────────────────────────────────────────
sm_merged3 <- smooth_interp(roc_merged3,
                            paste0("3-protein merged\nAUC = ",
                                   round(as.numeric(auc(roc_merged3)), 3),
                                   "  (corr. ",
                                   round(boot_merged3$auc_optimism_corrected, 3),
                                   ")"),
                            fpr_grid)

sm_merged2 <- smooth_interp(roc_merged2,
                            paste0("2-protein merged\nAUC = ",
                                   round(as.numeric(auc(roc_merged2)), 3),
                                   "  (corr. ",
                                   round(boot_merged2$auc_optimism_corrected, 3),
                                   ")"),
                            fpr_grid)

# Also add per-cohort curves from the merged model for context
sm_m3_deriv <- smooth_interp(roc_m3_deriv, "3-protein — Derivation stratum", fpr_grid)
sm_m3_valid <- smooth_interp(roc_m3_valid, "3-protein — Validation stratum", fpr_grid)


# ── 2j. Plot ─────────────────────────────────────────────────────────────────
plot_merged <- bind_rows(sm_merged3, sm_merged2, sm_m3_deriv, sm_m3_valid)

p2 <- ggplot(plot_merged,
             aes(x = FPR, y = TPR, colour = cohort, linetype = cohort)) +
  
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  geom_line(linewidth = 1.1) +
  
  scale_colour_manual(
    name   = NULL,
    values = c(
      "dimgray",       # 3-protein merged (overall)
      "dimgray",       # 2-protein merged (overall)
      "#1f77b4",       # Derivation stratum
      "#ff7f0e"        # Validation stratum
    )
  ) +
  scale_linetype_manual(
    name   = NULL,
    values = c(
      "solid",         # 3-protein merged
      "dashed",        # 2-protein merged
      "solid",         # Derivation stratum
      "solid"          # Validation stratum
    )
  ) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  labs(
    title    = "ROC curves \u2014 merged cohort Firth model\nNBL-1 + Siglec-9 + Serglycin",
    subtitle = paste0("Gray: overall merged-cohort model (solid = 3-protein, dashed = 2-protein)\n",
                      "Coloured: same model stratified by original cohort"),
    caption  = paste0("N merged = ", nrow(merged),
                      " (Derivation ", sum(merged$cohort == "Derivation"),
                      " + Validation ", sum(merged$cohort == "Validation"), ")\n",
                      "Apparent AUC in parentheses = optimism-corrected (500-bootstrap).\n",
                      "Kernel-smoothed for display; AUC from empirical curves."),
    x = "1 \u2212 Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.60, 0.28),
    legend.text       = element_text(size = 8.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p2)

ggsave("ROC_merged_cohort_Firth.tiff",
       plot = p2, width = 7, height = 6,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("ROC_merged_cohort_Firth.pdf",
       plot = p2, width = 7, height = 6)

