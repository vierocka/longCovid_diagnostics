###############################################################################
##  06_publication_figures.R                                                 ##
##                                                                           ##
##  Purpose : Publication-quality figures summarising the key results of    ##
##            the diagnostic and severity analyses.                          ##
##            Figures address:                                               ##
##              1. Serglycin as a recovery/severity marker — 3-panel figure  ##
##                 showing Serglycin by classification group, NBL-1 vs       ##
##                 Siglec-9 scatter in the validation cohort, and severity   ##
##                 score by group                                            ##
##              2. Smoothed ROC curves — 2-protein and 3-protein models     ##
##                 across derivation, validation, and averaged curves        ##
##            Note: symptom-protein FDR heatmap and conditional AUC figures ##
##            are produced by 08a_protein_symptom_screen.R and              ##
##            08b_protein_independence.R.                               ##
##  Depends : Run 05_sensitivity.R first (or 04_validation.R at minimum)    ##
##            (needs: df3, newMAT3, fit3_z, fit2_z_ref, prob_val3,          ##
##             prob_val2_ref, cut3_valid, cut2_ref, smooth_interp())        ##
##  Produces: figures/ directory (TIFF + PDF)                               ##
##  Run order: 6 of 10                                                        ##
###############################################################################


##  Three curves: Derivation, Validation, Average                           ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    df3, fit3_z         — derivation cohort + z-scored Firth fit          ##
##    newMAT3, prob_val3  — validation cohort + predicted probabilities      ##
##    smooth_interp()     — defined in ROC_smoothed_average_merged.R        ##
###############################################################################

suppressPackageStartupMessages({
  library(pROC)
  library(dplyr)
  library(ggplot2)
})

# ── ROC objects ───────────────────────────────────────────────────────────────
roc_deriv <- roc(df3$PCS,      fit3_z$predict, quiet = TRUE)
roc_valid  <- roc(newMAT3$PCS, prob_val3,       quiet = TRUE)

auc_deriv <- as.numeric(auc(roc_deriv));  ci_deriv <- ci.auc(roc_deriv)
auc_valid <- as.numeric(auc(roc_valid));  ci_valid  <- ci.auc(roc_valid)
auc_avg   <- (auc_deriv + auc_valid) / 2

cat("Derivation AUC:", round(auc_deriv, 4),
    "  95% CI:", round(ci_deriv[1], 4), "-", round(ci_deriv[3], 4), "\n")
cat("Validation AUC:", round(auc_valid, 4),
    "  95% CI:", round(ci_valid[1],  4), "-", round(ci_valid[3],  4), "\n")
cat("Average AUC:   ", round(auc_avg,   4), "\n")

# ── Smooth onto common grid ───────────────────────────────────────────────────
fpr_grid <- seq(0, 1, length.out = 500)

sm_deriv <- smooth_interp(roc_deriv, "Derivation", fpr_grid)
sm_valid <- smooth_interp(roc_valid, "Validation",  fpr_grid)

sm_avg <- data.frame(
  FPR    = fpr_grid,
  TPR    = (sm_deriv$TPR + sm_valid$TPR) / 2,
  cohort = "Average"
)

plot_df <- bind_rows(sm_deriv, sm_valid, sm_avg) %>%
  mutate(cohort = factor(cohort, levels = c("Derivation", "Validation", "Average")))

# ── Legend labels with AUC ────────────────────────────────────────────────────
leg_labels <- c(
  "Derivation" = paste0("Derivation  AUC = ", round(auc_deriv, 3),
                        "  (", round(ci_deriv[1], 3), "\u2013", round(ci_deriv[3], 3), ")"),
  "Validation" = paste0("Validation   AUC = ", round(auc_valid, 3),
                        "  (", round(ci_valid[1],  3), "\u2013", round(ci_valid[3],  3), ")"),
  "Average"    = paste0("Average       AUC = ", round(auc_avg, 3))
)

# ── Plot ──────────────────────────────────────────────────────────────────────
p <- ggplot(plot_df, aes(x = FPR, y = TPR,
                         colour    = cohort,
                         linetype  = cohort,
                         linewidth = cohort)) +
  
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  geom_line() +
  
  scale_colour_manual(
    values = c(
      "Derivation" = "cornflowerblue",
      "Validation" = "salmon",
      "Average"    = "dimgray"
    ),
    labels = leg_labels
  ) +
  scale_linetype_manual(
    values = c(
      "Derivation" = "solid",
      "Validation" = "solid",
      "Average"    = "dotted"
    ),
    labels = leg_labels
  ) +
  scale_linewidth_manual(
    values = c(
      "Derivation" = 1.1,
      "Validation" = 1.1,
      "Average"    = 1.4
    ),
    labels = leg_labels
  ) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  guides(colour    = guide_legend(override.aes = list(linewidth = c(1.1, 1.1, 1.4))),
         linetype  = guide_legend(),
         linewidth = "none") +
  
  labs(
    title   = "ROC curves \u2014 3-protein Firth model",
    subtitle = "NBL-1 + Siglec-9 + Serglycin",
    caption  = paste0("Kernel-smoothed (density method) for display; ",
                      "AUC and 95% CI (DeLong) from empirical curves.\n",
                      "Dotted line = point-wise average of derivation and validation."),
    x        = "1 \u2212 Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL, linetype = NULL
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.58, 0.15),
    legend.text       = element_text(size = 9),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p)

ggsave("figures/ROC_3protein_smoothed.tiff", plot = p, width = 6.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
ggsave("figures/ROC_3protein_smoothed.pdf", plot = p, width = 6.5, height = 5.5)
################################################################################

###############################################################################
##  Figure: Serglycin rescues near-recovered patients missed by 2-protein   ##
##                                                                           ##
##  Three panels:                                                            ##
##  A — Dot-strip: Serglycin by patient classification group                ##
##  B — NBL-1 vs Siglec-9 scatter, coloured by group, validation cohort    ##
##  C — Severity score by group (Serglycin positions patients on recovery)  ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    newMAT3, prob_val3, prob_val2_ref, cut3_valid, cut2_ref               ##
##    (all produced by firth_3protein_NBL1_Siglec9_Serglycin.R)            ##
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # install.packages("patchwork") if needed
})

# ═══════════════════════════════════════════════════════════════════════════════
# 1. Classify each validation patient into one of four groups
# ═══════════════════════════════════════════════════════════════════════════════

newMAT3 <- newMAT3 %>%
  mutate(
    pred2  = as.integer(prob_val2_ref > cut2_ref$threshold),
    pred3  = as.integer(prob_val3     > cut3_valid$threshold),
    
    group  = case_when(
      PCS == 0                          ~ "PCS\u2212 (healthy)",
      PCS == 1 & pred2 == 1             ~ "Correctly classified\nby 2-protein",
      PCS == 1 & pred2 == 0 & pred3 == 1 ~ "Recovered by\nSerglycin",
      PCS == 1 & pred2 == 0 & pred3 == 0 ~ "Still missed\n(both models)",
      TRUE                              ~ NA_character_
    ),
    
    log_NBL1  = log(NBL.1),
    log_Sig9  = log(Siglec.9_corrected),
    log_Serg  = log(Serglycin)
  )

cat("Patient groups (validation cohort):\n")
print(table(newMAT3$group, useNA = "ifany"))

# ── Group order and palette ───────────────────────────────────────────────────
grp_levels <- c(
  "PCS\u2212 (healthy)",
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

grp_colours <- c(
  "PCS\u2212 (healthy)"                  = "#4dac26",   # green
  "Still missed\n(both models)"           = "#d01c8b",   # magenta
  "Recovered by\nSerglycin"               = "#f1a340",   # amber
  "Correctly classified\nby 2-protein"    = "#3a86ff"    # blue
)

newMAT3$group <- factor(newMAT3$group, levels = grp_levels)


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL A — Serglycin by group (strip + box)
# ═══════════════════════════════════════════════════════════════════════════════

# Kruskal-Wallis + pairwise Wilcoxon for annotation
kw <- kruskal.test(log_Serg ~ group, data = newMAT3)
cat("\nKruskal-Wallis across groups: p =",
    format(kw$p.value, scientific = TRUE, digits = 3), "\n")

# Key comparison: recovered vs still-missed
w_rm <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Still missed\n(both models)"],
  exact = FALSE
)
cat("Wilcoxon recovered vs still-missed: p =",
    round(w_rm$p.value, 4), "\n")

# Key comparison: recovered vs correctly classified
w_rc <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Correctly classified\nby 2-protein"],
  exact = FALSE
)
cat("Wilcoxon recovered vs correct: p =",
    round(w_rc$p.value, 4), "\n")

pA <- ggplot(newMAT3 %>% filter(!is.na(group), !is.na(log_Serg)),
             aes(x = group, y = log_Serg, fill = group, colour = group)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # horizontal reference: median of healthy controls
  geom_hline(
    yintercept = median(newMAT3$log_Serg[newMAT3$group == "PCS\u2212 (healthy)"],
                        na.rm = TRUE),
    linetype = "dashed", colour = "grey50", linewidth = 0.5
  ) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "A",
    x       = NULL,
    y       = "log(Serglycin)",
    caption = paste0("Dashed line = median healthy Serglycin\n",
                     "Recovered vs still-missed: p = ",
                     round(w_rm$p.value, 3))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x     = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL B — NBL-1 vs Siglec-9 scatter (the 2-protein decision space)
# ═══════════════════════════════════════════════════════════════════════════════
# Draw the 2-protein decision boundary on the validation data

# z-scored boundary: b2ref_0 + b2ref_1*z_NBL1 + b2ref_2*z_Sig9 = logit(threshold)
# → z_Sig9 = (logit(thr) - b2ref_0 - b2ref_1*z_NBL1) / b2ref_2
# Back-transform: log_Sig9 = z_Sig9 * sd_Sig9_2 + mean_Sig9_2

logit_thr <- log(cut2_ref$threshold / (1 - cut2_ref$threshold))

x_seq_v   <- seq(min(newMAT3$log_NBL1, na.rm = TRUE) - 0.1,
                 max(newMAT3$log_NBL1, na.rm = TRUE) + 0.1,
                 length.out = 200)

z_NBL1_seq <- (x_seq_v - mean_NBL1_2) / sd_NBL1_2
z_Sig9_bnd <- (logit_thr - b2ref_0 - b2ref_1 * z_NBL1_seq) / b2ref_2
y_bnd      <- z_Sig9_bnd * sd_Sig9_2 + mean_Sig9_2

bnd_df <- data.frame(log_NBL1 = x_seq_v, log_Sig9 = y_bnd) %>%
  filter(log_Sig9 >= min(newMAT3$log_Sig9, na.rm = TRUE) - 0.2,
         log_Sig9 <= max(newMAT3$log_Sig9, na.rm = TRUE) + 0.2)

pB <- ggplot(newMAT3 %>% filter(!is.na(group)),
             aes(x = log_NBL1, y = log_Sig9,
                 fill = group, colour = group)) +
  
  # 2-protein decision boundary
  geom_line(data = bnd_df,
            aes(x = log_NBL1, y = log_Sig9),
            inherit.aes = FALSE,
            colour = "grey30", linewidth = 1.0, linetype = "dashed") +
  
  geom_point(size = 2.8, shape = 21, colour = "grey20",
             stroke = 0.3, alpha = 0.85) +
  
  scale_fill_manual(values   = grp_colours, name = NULL) +
  scale_colour_manual(values = grp_colours, name = NULL, guide = "none") +
  
  annotate("text", x = min(newMAT3$log_NBL1, na.rm=TRUE) + 0.05,
           y = max(newMAT3$log_Sig9, na.rm=TRUE) - 0.1,
           label = "2-protein\nboundary",
           size = 3, colour = "grey30", hjust = 0) +
  
  labs(
    title = "B",
    x     = "log(NBL-1)",
    y     = "log(Siglec-9 \u00d72)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = c(0.70, 0.82),
    legend.text      = element_text(size = 7.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL C — Severity score by group
# Shows "recovered" patients are at the LOW end of the score distribution
# ═══════════════════════════════════════════════════════════════════════════════

# Exclude healthy (Score = 0) for this panel — focus on PCS+ subgroups
pcs_groups <- newMAT3 %>%
  filter(!is.na(group), PCS == 1, !is.na(Score), Score > 0)

# Severity median per group
med_df <- pcs_groups %>%
  group_by(group) %>%
  summarise(med = median(Score, na.rm = TRUE), .groups = "drop")

cat("\nMedian severity score by group (PCS+ only):\n")
print(med_df)

# Kruskal-Wallis on PCS+ subgroups
kw_sev <- kruskal.test(Score ~ group, data = pcs_groups)
cat("Kruskal-Wallis severity across PCS+ groups: p =",
    format(kw_sev$p.value, scientific = TRUE, digits = 3), "\n")

pC <- ggplot(pcs_groups,
             aes(x = group, y = Score, fill = group, colour = group)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # severity threshold reference line
  geom_hline(yintercept = 26.25, linetype = "dotted",
             colour = "firebrick", linewidth = 0.7) +
  annotate("text", x = "Correctly classified\nby 2-protein", y = 27.5,
           label = "Severe (26.25)", size = 3,
           colour = "firebrick", hjust = 1) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "C",
    x       = NULL,
    y       = "Clinical severity score",
    caption = paste0("PCS+ patients only (Score > 0)\n",
                     "Kruskal-Wallis p = ",
                     format(kw_sev$p.value, scientific = TRUE, digits = 2))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# Assemble with patchwork
# ═══════════════════════════════════════════════════════════════════════════════

fig <- (pA | pB | pC) +
  plot_annotation(
    title    = "Serglycin identifies near-recovered Long COVID patients\nmissed by the 2-protein model",
    subtitle = paste0("Validation cohort (N = ", nrow(newMAT3), ")  |  ",
                      "Amber = recovered by adding Serglycin  |  ",
                      "Magenta = still missed"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

print(fig)

ggsave("figures/Serglycin_recovery_figure.tiff",
       plot = fig, width = 13, height = 5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("figures/Serglycin_recovery_figure.pdf",
       plot = fig, width = 13, height = 5)

cat("\nDone.\n")

######################################

###############################################################################
##  Figure: Serglycin rescues near-recovered patients missed by 2-protein   ##
##                                                                           ##
##  Three panels:                                                            ##
##  A — Dot-strip: Serglycin by patient classification group                ##
##  B — NBL-1 vs Siglec-9 scatter, coloured by group, validation cohort    ##
##  C — Severity score by group (Serglycin positions patients on recovery)  ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    newMAT3, prob_val3, prob_val2_ref, cut3_valid, cut2_ref               ##
##    (all produced by firth_3protein_NBL1_Siglec9_Serglycin.R)            ##
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # install.packages("patchwork") if needed
})

# ═══════════════════════════════════════════════════════════════════════════════
# 1. Classify each validation patient into one of four groups
# ═══════════════════════════════════════════════════════════════════════════════

newMAT3 <- newMAT3 %>%
  mutate(
    pred2  = as.integer(prob_val2_ref > cut2_ref$threshold),
    pred3  = as.integer(prob_val3     > cut3_valid$threshold),
    
    group  = case_when(
      PCS == 0                          ~ "PCS\u2212 (healthy)",
      PCS == 1 & pred2 == 1             ~ "Correctly classified\nby 2-protein",
      PCS == 1 & pred2 == 0 & pred3 == 1 ~ "Recovered by\nSerglycin",
      PCS == 1 & pred2 == 0 & pred3 == 0 ~ "Still missed\n(both models)",
      TRUE                              ~ NA_character_
    ),
    
    log_NBL1  = log(NBL.1),
    log_Sig9  = log(Siglec.9_corrected),
    log_Serg  = log(Serglycin)
  )

cat("Patient groups (validation cohort):\n")
print(table(newMAT3$group, useNA = "ifany"))

# ── Group order and palette ───────────────────────────────────────────────────
grp_levels <- c(
  "PCS\u2212 (healthy)",
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

grp_colours <- c(
  "PCS\u2212 (healthy)"                  = "#4dac26",   # green
  "Still missed\n(both models)"           = "#d01c8b",   # magenta
  "Recovered by\nSerglycin"               = "#f1a340",   # amber
  "Correctly classified\nby 2-protein"    = "#3a86ff"    # blue
)

newMAT3$group <- factor(newMAT3$group, levels = grp_levels)


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL A — Serglycin by group (strip + box)
# ═══════════════════════════════════════════════════════════════════════════════

# Kruskal-Wallis + pairwise Wilcoxon for annotation
kw <- kruskal.test(log_Serg ~ group, data = newMAT3)
cat("\nKruskal-Wallis across groups: p =",
    format(kw$p.value, scientific = TRUE, digits = 3), "\n")

# Key comparison: recovered vs still-missed
w_rm <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Still missed\n(both models)"],
  exact = FALSE
)
cat("Wilcoxon recovered vs still-missed: p =",
    round(w_rm$p.value, 4), "\n")

# Key comparison: recovered vs correctly classified
w_rc <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Correctly classified\nby 2-protein"],
  exact = FALSE
)
cat("Wilcoxon recovered vs correct: p =",
    round(w_rc$p.value, 4), "\n")

# PCS+ subgroups only for Panel A — healthy shown only as reference line
pcs_levels_AC <- c(
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

med_healthy_serg <- median(
  newMAT3$log_Serg[newMAT3$group == "PCS\u2212 (healthy)"], na.rm = TRUE
)

pA <- ggplot(
  newMAT3 %>% filter(!is.na(group), !is.na(log_Serg),
                     group != "PCS\u2212 (healthy)") %>%
    mutate(group = factor(group, levels = pcs_levels_AC)),
  aes(x = group, y = log_Serg, fill = group, colour = group)
) +
  
  # healthy median reference line
  geom_hline(yintercept = med_healthy_serg,
             linetype = "dashed", colour = "grey55", linewidth = 0.6) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # "Healthy median" label sitting exactly ON the dashed line, mid-panel
  annotate("text", x = 2, y = med_healthy_serg + 0.04,
           label = "Healthy median", size = 3, colour = "grey45", hjust = 0.5) +
  
  # p-value bracket between group 1 (still missed) and group 2 (recovered)
  # bracket top sits just above the higher of the two group maxima
  annotate("segment",
           x = 1, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.13,
           label = paste0("p = ", round(w_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "A",
    x       = NULL,
    y       = "log(Serglycin)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL B — NBL-1 vs Siglec-9 scatter (the 2-protein decision space)
# ═══════════════════════════════════════════════════════════════════════════════
# Draw the 2-protein decision boundary on the validation data

# z-scored boundary: b2ref_0 + b2ref_1*z_NBL1 + b2ref_2*z_Sig9 = logit(threshold)
# → z_Sig9 = (logit(thr) - b2ref_0 - b2ref_1*z_NBL1) / b2ref_2
# Back-transform: log_Sig9 = z_Sig9 * sd_Sig9_2 + mean_Sig9_2

logit_thr <- log(cut2_ref$threshold / (1 - cut2_ref$threshold))

x_seq_v   <- seq(min(newMAT3$log_NBL1, na.rm = TRUE) - 0.1,
                 max(newMAT3$log_NBL1, na.rm = TRUE) + 0.1,
                 length.out = 200)

z_NBL1_seq <- (x_seq_v - mean_NBL1_2) / sd_NBL1_2
z_Sig9_bnd <- (logit_thr - b2ref_0 - b2ref_1 * z_NBL1_seq) / b2ref_2
y_bnd      <- z_Sig9_bnd * sd_Sig9_2 + mean_Sig9_2

bnd_df <- data.frame(log_NBL1 = x_seq_v, log_Sig9 = y_bnd) %>%
  filter(log_Sig9 >= min(newMAT3$log_Sig9, na.rm = TRUE) - 0.2,
         log_Sig9 <= max(newMAT3$log_Sig9, na.rm = TRUE) + 0.2)

pB <- ggplot(newMAT3 %>% filter(!is.na(group)),
             aes(x = log_NBL1, y = log_Sig9,
                 fill = group, colour = group)) +
  
  # 2-protein decision boundary
  geom_line(data = bnd_df,
            aes(x = log_NBL1, y = log_Sig9),
            inherit.aes = FALSE,
            colour = "grey30", linewidth = 1.0, linetype = "dashed") +
  
  geom_point(size = 2.8, shape = 21, colour = "grey20",
             stroke = 0.3, alpha = 0.85) +
  
  scale_fill_manual(values   = grp_colours, name = NULL) +
  scale_colour_manual(values = grp_colours, name = NULL, guide = "none") +
  
  annotate("text", x = min(newMAT3$log_NBL1, na.rm=TRUE) + 0.05,
           y = max(newMAT3$log_Sig9, na.rm=TRUE) - 0.1,
           label = "2-protein\nboundary",
           size = 3, colour = "grey30", hjust = 0) +
  
  labs(
    title = "B",
    x     = "log(NBL-1)",
    y     = "log(Siglec-9 \u00d72)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = c(0.70, 0.82),
    legend.text      = element_text(size = 7.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL C — Severity score by group (boxplot, PCS+ only)
# ═══════════════════════════════════════════════════════════════════════════════

pcs_groups <- newMAT3 %>%
  filter(!is.na(group), PCS == 1, !is.na(Score), Score > 0,
         group != "PCS\u2212 (healthy)") %>%
  mutate(group = factor(group, levels = pcs_levels_AC))

kw_sev <- kruskal.test(Score ~ group, data = pcs_groups)
cat("Kruskal-Wallis severity across PCS+ groups: p =",
    format(kw_sev$p.value, scientific = TRUE, digits = 3), "\n")

# Wilcoxon: still-missed vs recovered
w_sev_rm <- wilcox.test(
  pcs_groups$Score[pcs_groups$group == "Still missed\n(both models)"],
  pcs_groups$Score[pcs_groups$group == "Recovered by\nSerglycin"],
  exact = FALSE
)
cat("Wilcoxon severity still-missed vs recovered: p =", round(w_sev_rm$p.value, 4), "\n")

y_brack <- max(pcs_groups$Score, na.rm = TRUE) + 2

pC <- ggplot(pcs_groups,
             aes(x = group, y = Score, fill = group, colour = group)) +
  
  geom_hline(yintercept = 26.25, linetype = "dotted",
             colour = "firebrick", linewidth = 0.7) +
  annotate("text", x = "Correctly classified\nby 2-protein", y = 27.8,
           label = "Severe (26.25)", size = 2.8,
           colour = "firebrick", hjust = 1) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # p-value bracket between still-missed (1) and recovered (2)
  annotate("segment", x = 1, xend = 2,
           y = y_brack, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_brack + 1.5,
           label = paste0("p = ", round(w_sev_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "C",
    x       = NULL,
    y       = "Clinical severity score",
    caption = paste0("PCS+ patients only (Score > 0)  |  ",
                     "Kruskal-Wallis p = ",
                     format(kw_sev$p.value, scientific = TRUE, digits = 2))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# Assemble with patchwork
# ═══════════════════════════════════════════════════════════════════════════════

fig <- (pA | pB | pC) +
  plot_annotation(
    title    = "Serglycin identifies near-recovered Long COVID patients\nmissed by the 2-protein model",
    subtitle = paste0("Validation cohort (N = ", nrow(newMAT3), ")  |  ",
                      "Amber = recovered by adding Serglycin  |  ",
                      "Magenta = still missed"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

print(fig)

ggsave("figures/Serglycin_recovery_figure_v2.tiff",
       plot = fig, width = 13, height = 5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("figures/Serglycin_recovery_figure_v2.pdf",
       plot = fig, width = 13, height = 5)

cat("\nDone.\n")



#####
###############################################################################
##  Figure: Serglycin rescues near-recovered patients missed by 2-protein   ##
##                                                                           ##
##  Three panels:                                                            ##
##  A — Dot-strip: Serglycin by patient classification group                ##
##  B — NBL-1 vs Siglec-9 scatter, coloured by group, validation cohort    ##
##  C — Severity score by group (Serglycin positions patients on recovery)  ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    newMAT3, prob_val3, prob_val2_ref, cut3_valid, cut2_ref               ##
##    (all produced by firth_3protein_NBL1_Siglec9_Serglycin.R)            ##
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # install.packages("patchwork") if needed
})

# ═══════════════════════════════════════════════════════════════════════════════
# 1. Classify each validation patient into one of four groups
# ═══════════════════════════════════════════════════════════════════════════════

newMAT3 <- newMAT3 %>%
  mutate(
    pred2  = as.integer(prob_val2_ref > cut2_ref$threshold),
    pred3  = as.integer(prob_val3     > cut3_valid$threshold),
    
    group  = case_when(
      PCS == 0                          ~ "PCS\u2212 (healthy)",
      PCS == 1 & pred2 == 1             ~ "Correctly classified\nby 2-protein",
      PCS == 1 & pred2 == 0 & pred3 == 1 ~ "Recovered by\nSerglycin",
      PCS == 1 & pred2 == 0 & pred3 == 0 ~ "Still missed\n(both models)",
      TRUE                              ~ NA_character_
    ),
    
    log_NBL1  = log(NBL.1),
    log_Sig9  = log(Siglec.9_corrected),
    log_Serg  = log(Serglycin)
  )

cat("Patient groups (validation cohort):\n")
print(table(newMAT3$group, useNA = "ifany"))

# ── Group order and palette ───────────────────────────────────────────────────
grp_levels <- c(
  "PCS\u2212 (healthy)",
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

grp_colours <- c(
  "PCS\u2212 (healthy)"                  = "#4dac26",   # green
  "Still missed\n(both models)"           = "#d01c8b",   # magenta
  "Recovered by\nSerglycin"               = "#f1a340",   # amber
  "Correctly classified\nby 2-protein"    = "#3a86ff"    # blue
)

newMAT3$group <- factor(newMAT3$group, levels = grp_levels)


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL A — Serglycin by group (strip + box)
# ═══════════════════════════════════════════════════════════════════════════════

# Kruskal-Wallis + pairwise Wilcoxon for annotation
kw <- kruskal.test(log_Serg ~ group, data = newMAT3)
cat("\nKruskal-Wallis across groups: p =",
    format(kw$p.value, scientific = TRUE, digits = 3), "\n")

# Key comparison: recovered vs still-missed
w_rm <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Still missed\n(both models)"],
  exact = FALSE
)
cat("Wilcoxon recovered vs still-missed: p =",
    round(w_rm$p.value, 4), "\n")

# Key comparison: recovered vs correctly classified
w_rc <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Correctly classified\nby 2-protein"],
  exact = FALSE
)
cat("Wilcoxon recovered vs correct: p =",
    round(w_rc$p.value, 4), "\n")

# PCS+ subgroups only for Panel A — healthy shown only as reference line
pcs_levels_AC <- c(
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

med_healthy_serg <- median(
  newMAT3$log_Serg[newMAT3$group == "PCS\u2212 (healthy)"], na.rm = TRUE
)

pA <- ggplot(
  newMAT3 %>% filter(!is.na(group), !is.na(log_Serg),
                     group != "PCS\u2212 (healthy)") %>%
    mutate(group = factor(group, levels = pcs_levels_AC)),
  aes(x = group, y = log_Serg, fill = group, colour = group)
) +
  
  # healthy median reference line
  geom_hline(yintercept = med_healthy_serg,
             linetype = "dashed", colour = "grey55", linewidth = 0.6) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # "Healthy median" label sitting exactly ON the dashed line, mid-panel
  annotate("text", x = 2, y = med_healthy_serg + 0.04,
           label = "Healthy median", size = 3, colour = "grey45", hjust = 0.5) +
  
  # p-value bracket between group 1 (still missed) and group 2 (recovered)
  # bracket top sits just above the higher of the two group maxima
  annotate("segment",
           x = 1, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.13,
           label = paste0("p = ", round(w_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "A",
    x       = NULL,
    y       = "log(Serglycin)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL B — NBL-1 vs Siglec-9 scatter (the 2-protein decision space)
# ═══════════════════════════════════════════════════════════════════════════════
# Draw the 2-protein decision boundary on the validation data

# z-scored boundary: b2ref_0 + b2ref_1*z_NBL1 + b2ref_2*z_Sig9 = logit(threshold)
# → z_Sig9 = (logit(thr) - b2ref_0 - b2ref_1*z_NBL1) / b2ref_2
# Back-transform: log_Sig9 = z_Sig9 * sd_Sig9_2 + mean_Sig9_2

logit_thr <- log(cut2_ref$threshold / (1 - cut2_ref$threshold))

x_seq_v   <- seq(min(newMAT3$log_NBL1, na.rm = TRUE) - 0.1,
                 max(newMAT3$log_NBL1, na.rm = TRUE) + 0.1,
                 length.out = 200)

z_NBL1_seq <- (x_seq_v - mean_NBL1_2) / sd_NBL1_2
z_Sig9_bnd <- (logit_thr - b2ref_0 - b2ref_1 * z_NBL1_seq) / b2ref_2
y_bnd      <- z_Sig9_bnd * sd_Sig9_2 + mean_Sig9_2

bnd_df <- data.frame(log_NBL1 = x_seq_v, log_Sig9 = y_bnd) %>%
  filter(log_Sig9 >= min(newMAT3$log_Sig9, na.rm = TRUE) - 0.2,
         log_Sig9 <= max(newMAT3$log_Sig9, na.rm = TRUE) + 0.2)

pB <- ggplot(newMAT3 %>% filter(!is.na(group)),
             aes(x = log_NBL1, y = log_Sig9,
                 fill = group, colour = group)) +
  
  # 2-protein decision boundary
  geom_line(data = bnd_df,
            aes(x = log_NBL1, y = log_Sig9),
            inherit.aes = FALSE,
            colour = "grey30", linewidth = 1.0, linetype = "dashed") +
  
  geom_point(size = 2.8, shape = 21, colour = "grey20",
             stroke = 0.3, alpha = 0.85) +
  
  scale_fill_manual(values   = grp_colours, name = NULL) +
  scale_colour_manual(values = grp_colours, name = NULL, guide = "none") +
  
  annotate("text", x = min(newMAT3$log_NBL1, na.rm=TRUE) + 0.05,
           y = max(newMAT3$log_Sig9, na.rm=TRUE) - 0.1,
           label = "2-protein\nboundary",
           size = 3, colour = "grey30", hjust = 0) +
  
  labs(
    title = "B",
    x     = "log(NBL-1)",
    y     = "log(Siglec-9 \u00d72)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = c(0.70, 0.82),
    legend.text      = element_text(size = 7.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL C — Severity score by group (boxplot, PCS+ only)
# ═══════════════════════════════════════════════════════════════════════════════

pcs_groups <- newMAT3 %>%
  filter(!is.na(group), PCS == 1, !is.na(Score), Score > 0,
         group != "PCS\u2212 (healthy)") %>%
  mutate(group = factor(group, levels = pcs_levels_AC))

kw_sev <- kruskal.test(Score ~ group, data = pcs_groups)
cat("Kruskal-Wallis severity across PCS+ groups: p =",
    format(kw_sev$p.value, scientific = TRUE, digits = 3), "\n")

# Wilcoxon: still-missed vs recovered
w_sev_rm <- wilcox.test(
  pcs_groups$Score[pcs_groups$group == "Still missed\n(both models)"],
  pcs_groups$Score[pcs_groups$group == "Recovered by\nSerglycin"],
  exact = FALSE
)
cat("Wilcoxon severity still-missed vs recovered: p =", round(w_sev_rm$p.value, 4), "\n")

y_brack <- max(pcs_groups$Score, na.rm = TRUE) + 2

pC <- ggplot(pcs_groups,
             aes(x = group, y = Score, fill = group, colour = group)) +
  
  geom_hline(yintercept = 26.25, linetype = "dotted",
             colour = "firebrick", linewidth = 0.7) +
  annotate("text", x = "Correctly classified\nby 2-protein", y = 27.8,
           label = "Severe (26.25)", size = 2.8,
           colour = "firebrick", hjust = 1) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # p-value bracket between still-missed (1) and recovered (2)
  annotate("segment", x = 1, xend = 2,
           y = y_brack, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_brack + 1.5,
           label = paste0("p = ", round(w_sev_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "C",
    x       = NULL,
    y       = "Clinical severity score",
    caption = paste0("PCS+ patients only (Score > 0)  |  ",
                     "Kruskal-Wallis p = ",
                     format(kw_sev$p.value, scientific = TRUE, digits = 2))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# Assemble with patchwork
# ═══════════════════════════════════════════════════════════════════════════════

fig <- (pA | pB | pC) +
  plot_annotation(
    title    = "Serglycin identifies near-recovered Long COVID patients\nmissed by the 2-protein model",
    subtitle = paste0("Validation cohort (N = ", nrow(newMAT3), ")  |  ",
                      "Amber = recovered by adding Serglycin  |  ",
                      "Magenta = still missed"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

print(fig)

ggsave("figures/Serglycin_recovery_figure_v3.tiff",
       plot = fig, width = 13, height = 5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("figures/Serglycin_recovery_figure_v3.pdf",
       plot = fig, width = 13, height = 5)

cat("\nDone.\n")

###############

###############################################################################
##  Smoothed ROC — 2-protein Firth model                                    ##
##  Three curves: Derivation, Validation, Average                           ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    df3, fit2_z_ref       — derivation cohort + z-scored 2-protein fit    ##
##    newMAT3, prob_val2_ref — validation cohort + 2-protein predictions    ##
##    smooth_interp()       — defined in ROC_smoothed_average_merged.R      ##
###############################################################################

suppressPackageStartupMessages({
  library(pROC)
  library(dplyr)
  library(ggplot2)
})

# ── ROC objects ───────────────────────────────────────────────────────────────
roc_deriv2 <- roc(df3$PCS,       fit2_z_ref$predict, quiet = TRUE)
roc_valid2  <- roc(newMAT3$PCS,  prob_val2_ref,       quiet = TRUE)

auc_deriv2 <- as.numeric(auc(roc_deriv2));  ci_deriv2 <- ci.auc(roc_deriv2)
auc_valid2 <- as.numeric(auc(roc_valid2));  ci_valid2  <- ci.auc(roc_valid2)
auc_avg2   <- (auc_deriv2 + auc_valid2) / 2

cat("Derivation AUC:", round(auc_deriv2, 4),
    "  95% CI:", round(ci_deriv2[1], 4), "-", round(ci_deriv2[3], 4), "\n")
cat("Validation AUC:", round(auc_valid2, 4),
    "  95% CI:", round(ci_valid2[1],  4), "-", round(ci_valid2[3],  4), "\n")
cat("Average AUC:   ", round(auc_avg2,   4), "\n")

# ── Smooth onto common grid ───────────────────────────────────────────────────
fpr_grid <- seq(0, 1, length.out = 500)

sm_deriv2 <- smooth_interp(roc_deriv2, "Derivation", fpr_grid)
sm_valid2  <- smooth_interp(roc_valid2, "Validation",  fpr_grid)

sm_avg2 <- data.frame(
  FPR    = fpr_grid,
  TPR    = (sm_deriv2$TPR + sm_valid2$TPR) / 2,
  cohort = "Average"
)

plot_df2 <- bind_rows(sm_deriv2, sm_valid2, sm_avg2) %>%
  mutate(cohort = factor(cohort, levels = c("Derivation", "Validation", "Average")))

# ── Legend labels with AUC ────────────────────────────────────────────────────
leg_labels2 <- c(
  "Derivation" = paste0("Derivation  AUC = ", round(auc_deriv2, 3),
                        "  (", round(ci_deriv2[1], 3), "\u2013",
                        round(ci_deriv2[3], 3), ")"),
  "Validation" = paste0("Validation   AUC = ", round(auc_valid2, 3),
                        "  (", round(ci_valid2[1],  3), "\u2013",
                        round(ci_valid2[3],  3), ")"),
  "Average"    = paste0("Average       AUC = ", round(auc_avg2, 3))
)

# ── Plot ──────────────────────────────────────────────────────────────────────
p2 <- ggplot(plot_df2, aes(x = FPR, y = TPR,
                           colour    = cohort,
                           linetype  = cohort,
                           linewidth = cohort)) +
  
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  geom_line() +
  
  scale_colour_manual(
    values = c(
      "Derivation" = "cornflowerblue",
      "Validation" = "salmon",
      "Average"    = "dimgray"
    ),
    labels = leg_labels2
  ) +
  scale_linetype_manual(
    values = c(
      "Derivation" = "solid",
      "Validation" = "solid",
      "Average"    = "dotted"
    ),
    labels = leg_labels2
  ) +
  scale_linewidth_manual(
    values = c(
      "Derivation" = 1.1,
      "Validation" = 1.1,
      "Average"    = 1.4
    ),
    labels = leg_labels2
  ) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  guides(colour    = guide_legend(override.aes = list(linewidth = c(1.1, 1.1, 1.4))),
         linetype  = guide_legend(),
         linewidth = "none") +
  
  labs(
    title    = "ROC curves \u2014 2-protein Firth model",
    subtitle = "NBL-1 + Siglec-9",
    caption  = paste0("Kernel-smoothed (density method) for display; ",
                      "AUC and 95% CI (DeLong) from empirical curves.\n",
                      "Dotted line = point-wise average of derivation and validation."),
    x        = "1 \u2212 Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL, linetype = NULL
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.58, 0.15),
    legend.text       = element_text(size = 9),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p2)

ggsave("figures/ROC_2protein_smoothed.tiff",
       plot = p2, width = 6.5, height = 5.5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("figures/ROC_2protein_smoothed.pdf",
       plot = p2, width = 6.5, height = 5.5)

cat("Done.\n")

