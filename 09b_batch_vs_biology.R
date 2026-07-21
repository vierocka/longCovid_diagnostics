###############################################################################
##  09b_batch_vs_biology.R                                                    ##
##                                                                            ##
##  Purpose : Discriminate TECHNICAL (batch) from BIOLOGICAL causes of the    ##
##            between-cohort protein shifts (2Long4COVID T1 vs BEYOND).       ##
##            09_ asserts the offsets are batch effects; this script provides ##
##            the EVIDENCE for that claim, and quantifies the residual        ##
##            Siglec-9 gap that drives the external calibration challenge.    ##
##                                                                            ##
##  Logic — the two hypotheses make different predictions:                    ##
##    H_batch (technical): a laboratory/lot/platform offset displaces the     ##
##       WHOLE panel COHERENTLY — proteins shift in the same direction by a   ##
##       similar amount (a shared location offset), because the offset is a   ##
##       property of the run, not of any protein. Rank structure within each  ##
##       protein is preserved; only the absolute level moves.                 ##
##    H_biology (real): shifts are PROTEIN-SPECIFIC and track disease         ##
##       relevance — the diagnostic proteins move, inert ones do not, and     ##
##       the pattern mirrors the derivation control-vs-PCS contrast.          ##
##                                                                            ##
##  Four analyses:                                                            ##
##    A. Cross-protein coherence of cohort shifts (the central test).         ##
##       Batch => tight clustering of per-protein shifts; a common offset.    ##
##    B. Distribution shape, not just mean: ECDF + Q-Q per protein.           ##
##       Pure location offset => Q-Q points on a line of slope ~1, shifted    ##
##       by an intercept. Slope != 1 or curvature => scale/shape change       ##
##       (harder to attribute to a simple batch offset).                      ##
##    C. Inert-protein control. Proteins NOT associated with PCS in the       ##
##       derivation cohort should still shift between cohorts if the cause    ##
##       is technical. A shift in a disease-irrelevant protein is a positive  ##
##       control for a batch effect.                                          ##
##    D. Residual Siglec-9 gap after derivation-locked z-scaling, reported    ##
##       in SD units, as the quantity explaining the 04_ calibration need.    ##
##                                                                            ##
##  Run order: after 09_ (reuses lc, bey, proteins_lc, proteins_bey,          ##
##             protein_labels). If run standalone, source the load + column   ##
##             blocks from 09_cohort_comparison.R first.                      ##
##                                                                            ##
##  Produces:                                                                 ##
##    figures/09b_shift_coherence.{pdf,tiff}                                  ##
##    figures/09b_ecdf_qq.{pdf,tiff}                                          ##
##    tables/09b_batch_biology_summary.csv                                    ##
###############################################################################

library(dplyr); library(tidyr); library(ggplot2); library(patchwork)

stopifnot(exists("lc"), exists("bey"),
          exists("proteins_lc"), exists("proteins_bey"),
          exists("protein_labels"))
dir.create("tables",  showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ── 0. Assemble per-cohort protein matrices on a common (log) scale ──────────
# Derivation reference stratum = 2Long4COVID T1 (matches 04_ validation framing).
# All proteins log-transformed; batch offsets are location shifts in log space.

lc$patient <- gsub("[ab]$", "", as.character(lc$sample))

# derivation T1, replicate-averaged per patient
lc_T1 <- lc %>%
  filter(PCSinTime == 1) %>%
  group_by(patient) %>%
  summarise(across(all_of(proteins_lc), ~ mean(.x, na.rm = TRUE)),
            PCS = dplyr::first(PCSinTime >= 1), .groups = "drop")

# derivation PCS status for the inert-protein control (analysis C).
# Uses the same disease grouping variable as the modelling scripts. Adjust the
# column name if your outcome flag differs.
if ("PCS" %in% names(lc)) {
  lc_status <- lc %>% filter(PCSinTime == 1) %>%
    group_by(patient) %>%
    summarise(PCSpos = as.integer(any(PCS == 1)), .groups = "drop")
} else {
  lc_status <- NULL
  message("09b: no 'PCS' column found; analysis C (inert control) will be skipped.")
}

log_mat <- function(df, cols, labels = protein_labels) {
  missing <- setdiff(cols, names(df))
  if (length(missing))
    stop("log_mat: columns not found in data frame: ",
         paste(missing, collapse = ", "),
         "\n  Available names: ", paste(names(df), collapse = ", "))
  # vapply guarantees a matrix of the right dimensions (no silent collapse)
  n <- nrow(df)
  M <- vapply(cols, function(cc) log(as.numeric(df[[cc]])),
              FUN.VALUE = numeric(n))
  M <- matrix(M, nrow = n, ncol = length(cols))   # force 2-D even if length(cols)==1
  colnames(M) <- labels[seq_along(cols)]
  M
}
# Restrict to proteins measured in BOTH cohorts (BEYOND lacks CD44, LILRB2).
# Keeps proteins_lc / proteins_bey / labels in lockstep by protein identity.
shared_mask    <- (proteins_lc %in% names(lc)) & (proteins_bey %in% names(bey))
proteins_lc_s  <- proteins_lc[shared_mask]
proteins_bey_s <- proteins_bey[shared_mask]
labels_s       <- protein_labels[shared_mask]
cat(sprintf("09b: shared panel = %s\n", paste(labels_s, collapse = ", ")))
cat(sprintf("09b: dropped (not in BEYOND): %s\n",
            paste(protein_labels[!shared_mask], collapse = ", ")))

X_lc  <- log_mat(lc_T1, proteins_lc_s,  labels_s)
X_bey <- log_mat(bey,   proteins_bey_s, labels_s)   # Siglec-9 already ×2-corrected

# ── A. Cross-protein coherence of the between-cohort shift ───────────────────
# For each protein, shift = mean(log BEYOND) - mean(log derivation-T1), and a
# standardized shift = shift / pooled_SD (so proteins are comparable). Under a
# pure batch offset these standardized shifts cluster; under biology they scatter
# and the diagnostic proteins separate from the inert ones.

coh <- data.frame(protein = labels_s,
                  mean_lc  = colMeans(X_lc,  na.rm = TRUE),
                  mean_bey = colMeans(X_bey, na.rm = TRUE),
                  sd_lc    = apply(X_lc,  2, sd, na.rm = TRUE),
                  sd_bey   = apply(X_bey, 2, sd, na.rm = TRUE))
coh$shift_raw <- coh$mean_bey - coh$mean_lc
coh$sd_pooled <- sqrt((coh$sd_lc^2 + coh$sd_bey^2) / 2)
coh$shift_sd  <- coh$shift_raw / coh$sd_pooled      # standardized shift (SD units)
coh$sd_ratio  <- coh$sd_bey / coh$sd_lc             # scale change (≈1 => location only)

# Coherence statistics: if batch-driven, shift_sd values are tightly grouped.
shift_cv   <- sd(coh$shift_sd) / abs(mean(coh$shift_sd))   # dispersion of shifts
shift_mean <- mean(coh$shift_sd)
cat("\n── A. Cross-protein shift coherence ──\n")
cat(sprintf("Mean standardized cohort shift: %.2f SD\n", shift_mean))
cat(sprintf("Between-protein dispersion of shifts (CV): %.2f\n", shift_cv))
cat(sprintf("SD ratios (BEYOND/deriv) range: %.2f - %.2f  (near 1 => location-only)\n",
            min(coh$sd_ratio), max(coh$sd_ratio)))
cat("Interpretation: low dispersion + same-sign shifts + SD ratios ~1\n")
cat("=> coherent panel-wide location offset (technical/batch signature).\n")
print(coh[, c("protein", "shift_sd", "sd_ratio")], row.names = FALSE)

pA <- ggplot(coh, aes(reorder(protein, shift_sd), shift_sd)) +
  geom_hline(yintercept = shift_mean, linetype = "dashed", colour = "grey40") +
  geom_segment(aes(xend = protein, yend = shift_mean), colour = "grey70") +
  geom_point(aes(size = sd_ratio), colour = "#2171b5") +
  coord_flip() +
  labs(x = NULL, y = "Standardized between-cohort shift (SD)",
       size = "SD ratio\n(BEYOND/deriv)",
       title = "A  Cross-protein shift coherence",
       subtitle = sprintf("Dashed = mean shift (%.2f SD). Tight clustering around it = panel-wide (batch) offset.",
                          shift_mean)) +
  theme_bw(base_size = 11)

# ── B. Distribution shape: ECDF + Q-Q per protein ────────────────────────────
# A pure location offset => Q-Q(deriv vs BEYOND) falls on a straight line of
# slope ~1 with a non-zero intercept. Curvature or slope != 1 signals a scale
# or shape change that a single additive offset cannot fully explain.

qq_list <- lapply(seq_along(labels_s), function(j) {
  a <- sort(X_lc[, j][is.finite(X_lc[, j])])
  b <- sort(X_bey[, j][is.finite(X_bey[, j])])
  probs <- seq(0.02, 0.98, by = 0.02)
  data.frame(protein = labels_s[j],
             q_deriv  = quantile(a, probs),
             q_beyond = quantile(b, probs))
})
qq_df <- do.call(rbind, qq_list)
# slope of BEYOND-vs-deriv quantile fit per protein (≈1 => location-only)
qq_slopes <- qq_df %>% group_by(protein) %>%
  summarise(slope = coef(lm(q_beyond ~ q_deriv))[2], .groups = "drop")
cat("\n── B. Q-Q slopes (BEYOND ~ derivation), per protein ──\n")
print(qq_slopes, row.names = FALSE)
cat("Slopes near 1 => between-cohort difference is a location shift, not a\n")
cat("distortion of the distribution (supports batch-offset interpretation).\n")

pB <- ggplot(qq_df, aes(q_deriv, q_beyond)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dotted") +
  geom_point(size = 0.7, colour = "#cb181d", alpha = 0.7) +
  facet_wrap(~ protein, scales = "free") +
  labs(x = "Derivation quantiles (log OD)", y = "BEYOND quantiles (log OD)",
       title = "B  Between-cohort Q-Q by protein",
       subtitle = "Dotted = identity. Parallel offset from identity = pure location shift.") +
  theme_bw(base_size = 10)

# ── C. Inert-protein control ─────────────────────────────────────────────────
# Which proteins are disease-associated in the derivation cohort? A between-
# cohort shift in a NON-associated protein is a positive control for a technical
# offset (it cannot be a PCS effect). Uses simple univariate Wilcoxon deriv-only.

if (!is.null(lc_status)) {
  lc_T1s <- lc_T1 %>% left_join(lc_status, by = "patient")
  disease_p <- sapply(seq_along(proteins_lc_s), function(j) {
    v <- log(as.numeric(lc_T1s[[proteins_lc_s[j]]]))
    g <- lc_T1s$PCSpos
    ok <- is.finite(v) & !is.na(g)
    if (length(unique(g[ok])) < 2) return(NA_real_)
    wilcox.test(v[ok] ~ g[ok])$p.value
  })
  coh$deriv_PCS_p    <- p.adjust(disease_p, method = "BH")
  coh$disease_linked <- ifelse(is.na(coh$deriv_PCS_p), NA,
                               coh$deriv_PCS_p < 0.05)
  cat("\n── C. Inert-protein control ──\n")
  print(coh[, c("protein", "shift_sd", "deriv_PCS_p", "disease_linked")],
        row.names = FALSE)
  inert <- coh$protein[which(coh$disease_linked == FALSE)]
  if (length(inert)) {
    cat(sprintf("Disease-INDEPENDENT proteins (%s) still shift by %.2f-%.2f SD\n",
                paste(inert, collapse = ", "),
                min(abs(coh$shift_sd[coh$protein %in% inert])),
                max(abs(coh$shift_sd[coh$protein %in% inert]))))
    cat("=> a shift with no possible disease cause = positive control for batch.\n")
  }
}

# ── D. Residual Siglec-9 gap after derivation-locked z-scaling ───────────────
# Reproduces the headline residual offset in SD units, isolated for reporting.
sig_idx <- which(labels_s == "Siglec-9")
mu_d  <- mean(X_lc[, sig_idx],  na.rm = TRUE)
sd_d  <- sd(  X_lc[, sig_idx],  na.rm = TRUE)
z_bey <- (X_bey[, sig_idx] - mu_d) / sd_d          # derivation-locked z
resid_sig9 <- mean(z_bey, na.rm = TRUE)            # residual offset in SD
cat("\n── D. Residual Siglec-9 offset (derivation-locked z) ──\n")
cat(sprintf("Residual Siglec-9 mean offset after z-scaling: %.2f SD\n", resid_sig9))
cat("This is the quantity underlying the external calibration adjustment in 04_.\n")

# ── Save ─────────────────────────────────────────────────────────────────────
write.csv(coh, "tables/09b_batch_biology_summary.csv", row.names = FALSE)
ggsave("figures/09b_shift_coherence.pdf", pA, width = 6.5, height = 4,
       device = cairo_pdf)
ggsave("figures/09b_shift_coherence.tiff", pA, width = 6.5, height = 4,
       dpi = 300, compression = "lzw")
ggsave("figures/09b_ecdf_qq.pdf", pB, width = 8, height = 6, device = cairo_pdf)
ggsave("figures/09b_ecdf_qq.tiff", pB, width = 8, height = 6,
       dpi = 300, compression = "lzw")
cat("\nSaved: 09b_shift_coherence, 09b_ecdf_qq, 09b_batch_biology_summary.csv\n")

# ── Verdict helper (printed, not asserted in manuscript without your review) ──
cat("\n── Batch-vs-biology read-out ──\n")
cat(sprintf(" • Shift dispersion CV = %.2f (low => coherent panel offset)\n", shift_cv))
cat(sprintf(" • Q-Q slopes %.2f-%.2f (near 1 => location-only)\n",
            min(qq_slopes$slope), max(qq_slopes$slope)))
if (exists("inert") && length(inert))
  cat(sprintf(" • Disease-inert protein(s) shift too => positive batch control\n"))
cat(" Weigh these together; no single test proves 'batch'. State the pattern.\n")
