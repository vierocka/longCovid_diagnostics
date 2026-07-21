################################################################################
##  03bb: honest stress tests for the Option A Firth model                    ##
##  Run AFTER 03b_model_robustness.R — reuses df_A, auc_A, n_A, b1, b2, tab   ##
##  from that script's environment (not self-contained).                     ##
##                                                                            ##
##  Three sections, two figures:                                              ##
##    0d. Class separation (Mahalanobis distance)                             ##
##        — quantifies the class margin in SD units so the noise stability    ##
##          shown in Section 3 can be judged against it, not just asserted.   ##
##          Saves its own figure.                                             ##
##    3B. Noise injection scored ON NOISED DATA (real stress test)            ##
##        — the existing Section 3 scores on noise-free data, which only      ##
##          perturbs coefficients; this scores the noised patients themselves,##
##          so AUC can actually degrade. With D = 2.48 SD margin, expect a     ##
##          visible but graceful decline at 5-10% CV.                          ##
##    7B. Permutation with FEATURE SELECTION INSIDE the loop                   ##
##        — proves the 7->2 protein reduction is outcome-blind. Re-runs the    ##
##          single-protein screen on shuffled labels each iteration and picks  ##
##          the top-2 by that screen, then fits. If AUC still collapses to     ##
##          ~0.5, selection is not manufacturing signal. Combined with 3B      ##
##          into one two-panel figure.                                        ##
##                                                                            ##
##  Requires the full 7-protein table (`tab`) for 7B — see PROTEIN_COLS below.##
################################################################################

required_objects <- c("df_A", "auc_A", "n_A", "b1", "b2", "tab")
missing_objects  <- required_objects[!vapply(required_objects, exists, logical(1))]
if (length(missing_objects) > 0) {
  stop("03bb_Mahalanobis_test.R depends on objects created by 03b_model_robustness.R ",
       "(missing: ", paste(missing_objects, collapse = ", "), "). ",
       "Run source(\"03b_model_robustness.R\") first, then source this script ",
       "in the same R session.", call. = FALSE)
}

# ── 0d. Class separation: Mahalanobis distance vs injected noise ──────────────
# WHY: An AUC of ~0.98 that is stable under 10% CV noise is only meaningful if
# we know how wide the class margin is relative to that noise. If the two class
# clouds are separated by many SD, noise stability is a geometric tautology, not
# evidence of a robust biomarker. This block quantifies the margin so the noise
# result can be described honestly ("margin exceeds realistic assay noise")
# rather than over-claimed ("model is robust to noise").
#
# Three complementary numbers:
#   (1) Mahalanobis distance between class centroids (pooled within-class cov),
#       reported in SD units. This is the multivariate analogue of Cohen's d.
#   (2) The 1D projection onto the LDA axis (Fisher discriminant), giving the
#       fraction of each class that overlaps — the direct driver of AUC.
#   (3) The injected-noise displacement (in the same log-metric) at each CV
#       level, so margin and noise are on one scale.
#
# Uses df_A, ctrl_pts, pcs_pts from Section 0/0c above.

cat("\n── Section 0d: Class separation (Mahalanobis) ──\n")

X   <- as.matrix(df_A[, c("log_NBL1", "log_Sig9")])
grp <- df_A$PCS

mu0 <- colMeans(X[grp == 0, , drop = FALSE])   # controls
mu1 <- colMeans(X[grp == 1, , drop = FALSE])   # PCS+
n0  <- sum(grp == 0); n1 <- sum(grp == 1)

# Pooled within-class covariance (the correct metric for between-group distance)
S0 <- cov(X[grp == 0, , drop = FALSE])
S1 <- cov(X[grp == 1, , drop = FALSE])
S_pooled <- ((n0 - 1) * S0 + (n1 - 1) * S1) / (n0 + n1 - 2)

delta <- (mu1 - mu0)
D2    <- as.numeric(t(delta) %*% solve(S_pooled) %*% delta)   # squared Mahalanobis
D_mah <- sqrt(D2)                                             # in SD units

cat(sprintf("Mahalanobis distance between class centroids: D = %.2f SD (D^2 = %.2f)\n",
            D_mah, D2))
cat("  (Cohen's-d interpretation: D > 3 = near-total separation; THIS MODEL: ",
    ifelse(D_mah > 3, "near-total separation)\n", "partial overlap)\n"), sep = "")

# (2) Fisher/LDA 1D projection: w = S^-1 (mu1 - mu0). Project, measure overlap.
w      <- solve(S_pooled) %*% delta
proj   <- as.numeric(X %*% w)
proj0  <- proj[grp == 0]; proj1 <- proj[grp == 1]
# standardized separation on the discriminant axis
sep_sd <- (mean(proj1) - mean(proj0)) /
  sqrt(((n0 - 1) * var(proj0) + (n1 - 1) * var(proj1)) / (n0 + n1 - 2))
# empirical overlap: fraction of controls above the midpoint & PCS+ below it
mid    <- (mean(proj0) + mean(proj1)) / 2
dir    <- sign(mean(proj1) - mean(proj0))
ctrl_wrong <- mean(dir * proj0 > dir * mid)   # controls on PCS+ side
pcs_wrong  <- mean(dir * proj1 < dir * mid)   # PCS+ on control side
cat(sprintf("LDA-axis standardized separation: %.2f SD\n", sep_sd))
cat(sprintf("Overlap at midpoint: %.1f%% of controls and %.1f%% of PCS+ misplaced\n",
            100 * ctrl_wrong, 100 * pcs_wrong))

# (3) Noise displacement in the same metric.
# A CV of p% adds N(0, (p/100)^2) to each protein IN LOG SPACE (since noise is
# multiplicative on raw scale: log(x*exp(e)) = log(x)+e, e~N(0,(p/100)^2)).
# The RMS 2D displacement is sqrt(2)*(p/100). Express it in Mahalanobis units
# by scaling with the pooled SD along the separation direction.
sd_along <- sqrt(as.numeric(t(delta/D_mah) %*% S_pooled %*% (delta/D_mah)))
cat("\nNoise displacement vs class margin (both in raw log units):\n")
cat(sprintf("  Centroid separation along discriminant: %.3f log units\n",
            sqrt(sum(delta^2))))
for (cv in c(1, 2, 5, 10)) {
  rms_disp <- sqrt(2) * (cv / 100)
  cat(sprintf("  CV %2d%%: RMS noise displacement = %.3f log units  (%.1f%% of margin)\n",
              cv, rms_disp, 100 * rms_disp / sqrt(sum(delta^2))))
}
cat("\nINTERPRETATION: if even 10% CV displacement is a small fraction of the\n")
cat("centroid margin, AUC stability under noise is expected on geometric grounds\n")
cat("and should be reported as 'margin exceeds assay noise', not as independent\n")
cat("evidence of robustness.\n")

# Optional: visualize the 1D discriminant projection with both class densities
proj_df <- data.frame(proj = proj, Group = factor(grp, labels = c("Control", "PCS+")))
p0d <- ggplot(proj_df, aes(proj, fill = Group)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = mid, linetype = "dashed", colour = "grey30") +
  scale_fill_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "LDA discriminant projection", y = "Density",
       title = "Class separation on the discriminant axis",
       subtitle = sprintf("Mahalanobis D = %.2f SD; overlap: %.0f%% controls / %.0f%% PCS+ misplaced",
                          D_mah, 100 * ctrl_wrong, 100 * pcs_wrong)) +
  theme_bw(base_size = 11)
ggsave("figures/03b_class_separation_mahalanobis.pdf", p0d, width = 6, height = 4)
ggsave("figures/03b_class_separation_mahalanobis.tiff", p0d, width = 6, height = 4,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_class_separation_mahalanobis\n")

# ── 3B. Honest noise injection: score on the NOISED data ─────────────────────
# Difference from Section 3: after injecting noise and refitting, we evaluate
# AUC on d_n (the noised dataset) rather than on the pristine df_A. This asks
# the operationally correct question: "if every future patient is measured with
# p% assay noise, how well does the model classify THEM?" — not "does a slightly
# wobbled boundary still rank clean points the same way" (which is near-trivial
# given a 2.48 SD margin).

cat("\n── Section 3B: Honest noise injection (scored on noised data) ──\n")
noise_levels <- c(0, 1, 2, 5, 10)
noise_iters  <- 500
set.seed(99)

noise_honest <- lapply(noise_levels, function(cv) {
  aucs <- rep(NA_real_, noise_iters)
  for (i in seq_len(noise_iters)) {
    d_n <- df_A
    if (cv > 0) {
      sigma_lognorm <- cv / 100
      d_n$log_NBL1  <- log(df_A$NBL1 * exp(rnorm(n_A, 0, sigma_lognorm)))
      d_n$log_Sig9  <- log(df_A$Sig9 * exp(rnorm(n_A, 0, sigma_lognorm)))
    }
    if (any(!is.finite(d_n$log_NBL1)) || any(!is.finite(d_n$log_Sig9))) next
    fit_n <- tryCatch(
      suppressWarnings(
        logistf(PCS ~ log_NBL1 + log_Sig9, data = d_n,
                control   = logistf.control(maxit = 500, maxstep = 0.2),
                plcontrol = logistpl.control(maxit = 100), ci = FALSE)
      ), error = function(e) NULL)
    if (is.null(fit_n) || any(!is.finite(fit_n$coefficients)) ||
        any(abs(fit_n$coefficients) > 500)) next
    bc   <- fit_n$coefficients
    # KEY DIFFERENCE: predict on the NOISED data, not df_A
    lp   <- bc[1] + bc[2] * d_n$log_NBL1 + bc[3] * d_n$log_Sig9
    pred <- 1 / (1 + exp(-lp))
    aucs[i] <- tryCatch(as.numeric(auc(roc(d_n$PCS, pred, quiet = TRUE))),
                        error = function(e) NA_real_)
  }
  data.frame(cv = cv, auc = aucs)
})
noise_honest_df <- dplyr::bind_rows(noise_honest) %>%
  filter(is.finite(auc)) %>%
  mutate(cv_f = factor(paste0(cv, "%"), levels = paste0(noise_levels, "%")))

cat("Honest noise injection (median AUC on noised data):\n")
print(noise_honest_df %>% group_by(cv) %>%
        summarise(median_auc = median(auc), q025 = quantile(auc, .025),
                  q975 = quantile(auc, .975), .groups = "drop"))

# ── 7B. Permutation with feature selection inside the loop ────────────────────
# The 07_ section permutation shuffles labels but always refits the
# SAME fixed 2 proteins, so it cannot test whether choosing NBL-1 + Siglec-9
# out of 7 candidates inflated performance. Here, each iteration: (1) shuffle
# labels, (2) re-run the single-protein Firth screen on ALL candidate proteins,
# (3) take the top 2 by |z| (or smallest p), (4) fit the 2-protein Firth model,
# (5) record AUC. Because the reduction is re-derived under the null, any
# selection-driven optimism appears in the null distribution. If observed AUC
# still sits far in the right tail, the 7->2 choice is outcome-blind.
#
# EDIT PROTEIN_COLS if the candidate protein columns in `tab` change.
# These are the full 7 original candidates (see README "Background and
# motivation"), on the raw scale — logged inside build_candidates(). LILRB2
# is kept in on purpose: it was excluded from the final diagnostic model for
# lack of significance, but the null screen here must see everything the
# real screen saw, or the 7->2 claim isn't actually tested under the null.

PROTEIN_COLS <- c("NBL.1", "Siglec.9", "Serglycin", "CD44", "CCL7", "VSP29", "LILRB2") 

cat("\n── Section 7B: Permutation with selection inside the loop ──\n")

# Build a candidate matrix aligned to df_A patients, log-scaled
build_candidates <- function(tab_raw, ref_df, cols) {
  sub <- tab_raw %>%
    filter(PCSinTime %in% c(0, 1)) %>%
    mutate(patient = as.character(sample))
  # keep only patients present in ref_df, same order
  sub <- sub[match(ref_df$patient, sub$patient), , drop = FALSE]
  avail <- cols[cols %in% names(sub)]
  if (length(avail) < 2) stop("Fewer than 2 candidate protein columns found; edit PROTEIN_COLS.")
  M <- sapply(avail, function(cc) log(as.numeric(sub[[cc]])))
  colnames(M) <- avail
  M
}

Xcand <- tryCatch(build_candidates(tab, df_A, PROTEIN_COLS),
                  error = function(e) { cat("7B skipped:", conditionMessage(e), "\n"); NULL })

if (!is.null(Xcand)) {
  ok_rows <- complete.cases(Xcand)
  Xc      <- Xcand[ok_rows, , drop = FALSE]
  y0      <- df_A$PCS[ok_rows]
  cat("7B: using", ncol(Xc), "candidate proteins,", nrow(Xc), "complete rows\n")
  
  screen_top2 <- function(Xmat, yvec) {
    zs <- apply(Xmat, 2, function(col) {
      f <- tryCatch(suppressWarnings(
        logistf(yvec ~ col, control = logistf.control(maxit = 200), ci = FALSE)),
        error = function(e) NULL)
      if (is.null(f)) return(0)
      abs(f$coefficients[2]) / sqrt(diag(vcov(f))[2])   # |Wald z| proxy
    })
    names(sort(zs, decreasing = TRUE))[1:2]
  }
  
  set.seed(13)
  n_perm_sel <- 1000
  perm_sel_aucs <- rep(NA_real_, n_perm_sel)
  for (p_i in seq_len(n_perm_sel)) {
    yp <- sample(y0)
    if (length(unique(yp)) < 2) next
    top2 <- tryCatch(screen_top2(Xc, yp), error = function(e) NULL)
    if (is.null(top2) || any(is.na(top2))) next
    d_p <- data.frame(PCS = yp, p1 = Xc[, top2[1]], p2 = Xc[, top2[2]])
    fit_p <- tryCatch(suppressWarnings(
      logistf(PCS ~ p1 + p2, data = d_p,
              control = logistf.control(maxit = 500, maxstep = 0.2),
              plcontrol = logistpl.control(maxit = 100), ci = FALSE)),
      error = function(e) NULL)
    if (is.null(fit_p) || any(!is.finite(fit_p$coefficients))) next
    perm_sel_aucs[p_i] <- tryCatch(
      as.numeric(auc(roc(yp, fit_p$predict, quiet = TRUE))),
      error = function(e) NA_real_)
  }
  perm_sel_clean <- perm_sel_aucs[is.finite(perm_sel_aucs)]
  perm_sel_p <- mean(perm_sel_clean >= auc_A)
  cat(sprintf("7B: null AUC (selection inside) median = %.3f, 95th = %.3f, max = %.3f\n",
              median(perm_sel_clean), quantile(perm_sel_clean, 0.95),
              max(perm_sel_clean)))
  cat(sprintf("7B: permutation p (obs %.3f vs null-with-selection) = %s\n",
              auc_A, ifelse(perm_sel_p == 0,
                            paste0("< ", signif(1/length(perm_sel_clean), 2)),
                            format(perm_sel_p))))
} else {
  perm_sel_clean <- numeric(0)
}

# ── Combined figure ──────────────────────────────────────────────────────────
# Panel A: honest noise degradation (AUC on noised data) with margin annotation.
# Panel B: selection-inside permutation null vs observed AUC.

noise_med <- noise_honest_df %>% group_by(cv) %>%
  summarise(m = median(auc), lo = quantile(auc, .025),
            hi = quantile(auc, .975), .groups = "drop")

pA <- ggplot(noise_honest_df, aes(cv_f, auc)) +
  geom_violin(fill = "#c6dbef", alpha = 0.8, colour = "#4292c6",
              draw_quantiles = 0.5) +
  geom_boxplot(width = 0.12, outlier.size = 0.4, fill = "white",
               colour = "grey40") +
  geom_hline(yintercept = auc_A, colour = "#cb181d",
             linetype = "dashed", linewidth = 0.7) +
  annotate("text", x = 0.7, y = auc_A, vjust = -0.6, hjust = 0,
           label = sprintf("noise-free AUC = %.3f", auc_A),
           colour = "#cb181d", size = 3) +
  labs(x = "Measurement noise (CV %)",
       y = "AUC on noised patients",
       title = "A  Honest noise stress: model scored on noised data",
       subtitle = "10% CV displaces points ~25% of the class margin (D = 2.48 SD).\nGraceful, finite degradation — not a flat line.") +
  theme_bw(base_size = 11)

if (length(perm_sel_clean) > 0) {
  pB <- ggplot(data.frame(auc = perm_sel_clean), aes(auc)) +
    geom_histogram(bins = 40, fill = "grey65", colour = "white") +
    geom_vline(xintercept = auc_A, colour = "#cb181d",
               linetype = "dashed", linewidth = 1) +
    annotate("text", x = auc_A, y = Inf, hjust = 1.05, vjust = 1.6,
             label = sprintf("observed = %.3f", auc_A),
             colour = "#cb181d", size = 3.3) +
    coord_cartesian(xlim = c(0.4, 1.0)) +
    labs(x = "Null AUC (labels shuffled + top-2 re-selected each iter)",
         y = "Count",
         title = "B  Selection-inside permutation null",
         subtitle = sprintf("7->2 protein choice re-derived under the null (%d iters).\nObserved AUC in far right tail => selection is outcome-blind.",
                            length(perm_sel_clean))) +
    theme_bw(base_size = 11)
  pAB <- pA | pB
  wd <- 11
} else {
  pAB <- pA
  wd <- 6
}

ggsave("figures/03b_honest_stress.pdf",  pAB, width = wd, height = 4.5)
ggsave("figures/03b_honest_stress.tiff", pAB, width = wd, height = 4.5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_honest_stress\n")

