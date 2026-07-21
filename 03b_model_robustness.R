################################################################################
##  03b_model_robustness.R                                                    ##
##  Model robustness and boundary behaviour analysis                          ##
##                                                                            ##
##  Model : Option A — T1 measurements + healthy controls only (N = 105).    ##
##    Firth penalised logistic regression: PCS ~ log(NBL-1) + log(Siglec-9). ##
##    Self-contained: reads CSVs directly; does not require 03 environment.  ##
##                                                                            ##
##  Analyses (one section per question):                                      ##
##    0b. FLIC: Firth with Intercept Correction (probability calibration)     ##
##    0c. Control representativeness: convex hull + BEYOND Score=0 overlap    ##
##    1.  Replicate consistency: biological a/b replicates in model space     ##
##    2.  Decision boundary bootstrap (B=500): boundary envelope              ##
##    3.  Protein noise injection: 0/1/2/5/10% CV, 500 fits per level        ##
##    4.  Control sample size: k=5–26, 300 subsamples per k                  ##
##    5.  Leave-one-out: ΔAUC + out-of-sample prediction per observation      ##
##    6.  Residual diagnostics: Pearson, deviance, IRLS, leverage, Cook's    ##
##    7.  Permutation surrogate: null AUC under 300 label shuffles           ##
##    8.  BEYOND robustness: Siglec-9 correction factor sweep + subsampling  ##
##                                                                            ##
##  ── STATISTICAL METHODOLOGY NOTES ──────────────────────────────────────  ##
##                                                                            ##
##  Q: Can individual binary logistic regression exhibit overdispersion?      ##
##  A: No. Each row is one Bernoulli trial (one patient, one 0/1 label);     ##
##     variance is fixed at μ(1−μ) and there is no free dispersion parameter.##
##     Overdispersion only arises in grouped binomial (n > 1 trials per row) ##
##     or Poisson data. The relevant concern here is non-independence of T1/  ##
##     T2 rows for the 43 paired patients — addressed by Options A/B/C in    ##
##     script 03, not by quasi-binomial modelling.                            ##
##  Why document this: reviewers familiar with Poisson/grouped-binomial GLMs  ##
##     may raise overdispersion as a gap; this note pre-empts the objection. ##
##  Ref: Hilbe JM (2013) highstat.com/Books/BGS/GLMGLMM/pdfs/HILBE-Can_    ##
##       binary_logistic_models_be_overdispersed2Jul2013.pdf                 ##
##                                                                            ##
##  Q: Does the 1:3 class imbalance (26 controls, 79 PCS+) invalidate AUC?  ##
##  A: No. AUC depends only on the rank order of predicted probabilities      ##
##     across all control-PCS+ pairs, not on absolute values or group sizes. ##
##     Published comparisons of balanced vs imbalanced clinical prediction   ##
##     models show AUROC variation < 0.01 (Dhiman et al. 2022, JAMIA        ##
##     29:1525-1534, doi:10.1093/jamia/ocac093).                             ##
##  Why test: class imbalance is visually salient and will draw reviewer      ##
##     attention; demonstrating AUC stability preempts this objection.        ##
##                                                                            ##
##  Q: Does Firth's penalty distort predicted probabilities under imbalance? ##
##  A: Yes. Firth's Jeffrey's-prior penalty maximises at π = 0.5, pushing   ##
##     all predicted probabilities toward the midpoint rather than toward the ##
##     true event rate (~83% PCS+). The stronger the imbalance, the larger  ##
##     this bias (Puhr et al. 2017, Stat Med 36:2302-2317,                  ##
##     doi:10.1002/sim.7273). Coefficients (b1, b2) are fine; the intercept ##
##     b0 absorbs all the bias.                                               ##
##  Why correct: for clinical use, P(PCS+) must reflect reality, not a        ##
##     mathematical artifact. Uncorrected, Firth over-estimates control risk. ##
##                                                                            ##
##  Q: How do we correct Firth's probability bias without changing predictors?##
##  A: FLIC (Firth with Intercept Correction) adjusts only the intercept     ##
##     post-hoc so the mean predicted probability equals the observed event   ##
##     rate, leaving b1 and b2 unchanged. AUC is unaffected because it       ##
##     depends on rank order only (Puhr et al. 2017, doi:10.1002/sim.7273). ##
##  Why FLIC and not a full refit: minimal intervention — preserves Firth's  ##
##     finite estimates under near-separation while removing calibration bias. ##
##  Ref: R implementation: logistf::flic()                                   ##
##                                                                            ##
##  Q: Should we use SMOTE or resampling to address the class imbalance?     ##
##  A: No. Resampling methods (SMOTE, oversampling, undersampling) worsen    ##
##     calibration for clinical prediction models — calibration intercepts    ##
##     shift by ~−1.4 without improving AUC. The problem is that artificially ##
##     balanced training data learns the wrong event rate, and subsequent     ##
##     recalibration does not fully recover correct probabilities.            ##
##  Why reject: we need reliable probability estimates for clinical use, not  ##
##     just class rankings. The literature is unambiguous on this point.      ##
##  Ref: Dhiman P et al. (2022) JAMIA 29:1525-1534 doi:10.1093/jamia/ocac093##
##       Van den Goorbergh R et al. (2022) BMC Med Res Methodol 22:309.     ##
##                                                                            ##
##  Q: Are 26 controls representative, or just coincidentally separated?     ##
##  A: We test this with two approaches: (1) convex hull of controls in      ##
##     log(NBL-1) × log(Siglec-9) space — ideally no PCS+ observations fall ##
##     inside it; (2) overlay BEYOND Score=0 patients (independently         ##
##     recovered individuals from a different cohort) — if they cluster with ##
##     derivation controls, the controls are representative.                  ##
##  Why test: a small control group that sits in one corner of protein space  ##
##     produces a fragile model. BEYOND Score=0 overlap tests representati-  ##
##     veness against an external benchmark without circular reasoning.       ##
##                                                                            ##
##  Q: Is IRLS relevant for interpreting logistic regression residuals?      ##
##  A: Yes. Logistic regression is solved via Iteratively Reweighted Least   ##
##     Squares (IRLS): at each step, weight w_i = μ_i(1−μ_i), and working   ##
##     response z_i = η_i + (y_i−μ_i)/w_i (linearised outcome). At          ##
##     convergence, the Pearson residual (y_i−μ_i)/√w_i equals the IRLS     ##
##     weighted residual rescaled by √w_i. Leverage (h_ii from the weighted  ##
##     hat matrix) and Cook's distance are therefore valid influence metrics. ##
##  Why useful: standard OLS diagnostics carry over directly, so we can       ##
##     identify influential observations using familiar tools.                ##
##                                                                            ##
##  Inputs:  datasets/dataset_2Long4COVID.csv                                ##
##           datasets/dataset_BEYONDcohort.csv                               ##
##  Outputs: figures/03b_*.{pdf,tiff}                                        ##
##  Run order: 3b (self-contained; does not require 03 environment)          ##
################################################################################

suppressPackageStartupMessages({
  library(logistf)
  library(pROC)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggbreak)
})

dir.create("figures", showWarnings = FALSE)

# ── 0. Data and model setup ───────────────────────────────────────────────────

tab <- read.table("datasets/dataset_2Long4COVID.csv",
                  sep = "\t", header = TRUE,
                  na.strings = c("", "NA", "na"),
                  stringsAsFactors = FALSE)
cat("Loaded 2Long4COVID:", nrow(tab), "rows x", ncol(tab), "cols\n")

beyond <- read.table("datasets/dataset_BEYONDcohort.csv",
                     sep = "\t", header = TRUE,
                     na.strings = c("", "NA", "na"),
                     stringsAsFactors = FALSE)
cat("Loaded BEYOND:     ", nrow(beyond), "rows x", ncol(beyond), "cols\n")

# Option A: T1 rows + healthy controls, complete cases for both proteins
df_A <- tab %>%
  filter(PCSinTime %in% c(0, 1)) %>%
  transmute(
    patient  = as.character(sample),
    PCS      = as.numeric(PCS),
    NBL1     = as.numeric(NBL.1),
    Sig9     = as.numeric(Siglec.9)
  ) %>%
  mutate(log_NBL1 = log(NBL1), log_Sig9 = log(Sig9)) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9))

cat("Option A: N =", nrow(df_A), "  PCS+ =", sum(df_A$PCS == 1),
    "  controls =", sum(df_A$PCS == 0), "\n")

# Primary Firth model on Option A
fit_A  <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df_A)
b0     <- fit_A$coefficients["(Intercept)"]
b1     <- fit_A$coefficients["log_NBL1"]
b2     <- fit_A$coefficients["log_Sig9"]
prob_A <- fit_A$predict
auc_A  <- as.numeric(auc(roc(df_A$PCS, prob_A, quiet = TRUE)))
cat("Apparent AUC (Option A):", round(auc_A, 4), "\n")
cat("Coefficients: b0 =", round(b0, 3),
    " b1(log_NBL1) =", round(b1, 3),
    " b2(log_Sig9) =", round(b2, 3), "\n")

# Decision boundary: lines of constant P(PCS+)
# Solving logit(p) = b0 + b1*x + b2*y  =>  y = (logit(p) - b0 - b1*x) / b2
boundary_line <- function(log_NBL1_vals, p = 0.5) {
  (qlogis(p) - b0 - b1 * log_NBL1_vals) / b2
}

x_grid <- seq(min(df_A$log_NBL1) - 0.2, max(df_A$log_NBL1) + 0.2, length.out = 200)

# ── 0b. FLIC: Firth with Intercept Correction ─────────────────────────────────
# Firth's penalty biases predicted probabilities toward 0.5 (not toward the
# true event rate). With 26 controls and 79 PCS+ patients (~1:3 imbalance),
# Firth over-estimates control P(PCS+) and under-estimates PCS+ P(PCS+).
# FLIC corrects only the intercept post-hoc so the mean predicted probability
# equals the observed event rate, leaving predictor coefficients unchanged.
# AUC is unaffected (it depends on rank order only); calibration is improved.

flic_A <- tryCatch(flic(fit_A), error = function(e) NULL)
if (!is.null(flic_A)) {
  prob_flic  <- flic_A$predict
  auc_flic   <- as.numeric(auc(roc(df_A$PCS, prob_flic, quiet = TRUE)))
  b0_flic    <- flic_A$coefficients["(Intercept)"]
  cat("FLIC intercept:", round(b0_flic, 3), "(vs Firth:", round(b0, 3), ")\n")
  cat("FLIC AUC:", round(auc_flic, 4), "(vs Firth:", round(auc_A, 4), ")\n")
  cat("Mean predicted P(PCS+): Firth =", round(mean(prob_A), 3),
      "  FLIC =", round(mean(prob_flic), 3),
      "  Observed =", round(mean(df_A$PCS), 3), "\n")
} else {
  cat("FLIC failed — using Firth probabilities only.\n")
  prob_flic <- prob_A
}

# ── 0c. Control representativeness — convex hull and BEYOND overlap ───────────
# "Big enough" and "representative" are different questions. Section 4 (control
# k-sensitivity) addresses the former. Here we ask: do the 26 controls cover
# the protein space that healthy recovered individuals can occupy, and do they
# cluster consistently with BEYOND Score=0 patients (independent recovered
# group)?

cat("\n── Section 0c: Control representativeness ──\n")

# Convex hull of controls in log-log space
ctrl_pts  <- df_A[df_A$PCS == 0, c("log_NBL1", "log_Sig9")]
pcs_pts   <- df_A[df_A$PCS == 1, c("log_NBL1", "log_Sig9")]
hull_idx  <- chull(ctrl_pts$log_NBL1, ctrl_pts$log_Sig9)
ctrl_hull <- ctrl_pts[c(hull_idx, hull_idx[1]), ]

# Count PCS+ observations inside the control convex hull
point_in_hull <- function(pts, hull) {
  # test each point in pts against the polygon defined by hull
  n_hull <- nrow(hull) - 1
  inside <- logical(nrow(pts))
  for (i in seq_len(nrow(pts))) {
    px <- pts$log_NBL1[i]; py <- pts$log_Sig9[i]
    cnt <- 0L
    for (j in seq_len(n_hull)) {
      x1 <- hull$log_NBL1[j];  y1 <- hull$log_Sig9[j]
      x2 <- hull$log_NBL1[j+1]; y2 <- hull$log_Sig9[j+1]
      if (((y1 > py) != (y2 > py)) &&
          (px < (x2 - x1) * (py - y1) / (y2 - y1) + x1)) cnt <- cnt + 1L
    }
    inside[i] <- (cnt %% 2L == 1L)
  }
  inside
}
pcs_in_ctrl_hull <- sum(point_in_hull(pcs_pts, ctrl_hull))
cat("PCS+ observations inside control convex hull:", pcs_in_ctrl_hull,
    "/", nrow(pcs_pts), "\n")

# BEYOND Score=0 patients in log-log space (using cf=2 for Siglec-9)
bey_neg <- beyond %>%
  filter(!is.na(NBL.1), !is.na(Siglec.9), Score == 0) %>%
  mutate(log_NBL1 = log(as.numeric(NBL.1)),
         log_Sig9 = log(as.numeric(Siglec.9) * 2.0),
         source   = "BEYOND Score=0")
cat("BEYOND Score=0 patients (recovered):", nrow(bey_neg), "\n")

# Plot: control hull + PCS+ cloud + BEYOND negatives
hull_plot_df <- data.frame(log_NBL1 = ctrl_hull$log_NBL1,
                            log_Sig9 = ctrl_hull$log_Sig9)
p0c <- ggplot() +
  geom_polygon(data = hull_plot_df, aes(log_NBL1, log_Sig9),
               fill = "#c6dbef", alpha = 0.4, colour = "#2171b5", linewidth = 0.6) +
  geom_point(data = pcs_pts,  aes(log_NBL1, log_Sig9),
             colour = "#cb181d", alpha = 0.4, size = 1.2) +
  geom_point(data = ctrl_pts, aes(log_NBL1, log_Sig9),
             colour = "#2171b5", size = 2) +
  {if (nrow(bey_neg) > 0)
    geom_point(data = bey_neg, aes(log_NBL1, log_Sig9),
               colour = "#238b45", shape = 17, size = 2, alpha = 0.7)} +
  geom_line(data = data.frame(x = x_grid, y = boundary_line(x_grid, 0.5)),
            aes(x, y), colour = "grey30", linetype = "dashed", linewidth = 0.7,
            inherit.aes = FALSE) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5,
           label = paste0(pcs_in_ctrl_hull, " PCS+ inside control hull"),
           size = 3.5, colour = "#cb181d") +
  labs(x = "log(NBL-1)", y = "log(Siglec-9)",
       title = "Control representativeness in log-log protein space",
       subtitle = paste0("Blue polygon = convex hull of ", nrow(ctrl_pts),
                         " derivation controls. Red = PCS+. Green triangles = BEYOND Score=0.")) +
  theme_bw(base_size = 11)

ggsave("figures/03b_control_representativeness.pdf",  p0c, width = 6, height = 5)
ggsave("figures/03b_control_representativeness.tiff", p0c, width = 6, height = 5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_control_representativeness\n")

# ── 1. Replicate consistency ──────────────────────────────────────────────────
# Two patients (6820265 and 6841755) had a/b biological replicates at T1.
# Only 6841755 yields a complete pair in Option A (both a and b passed the
# complete.cases filter for NBL-1 and Siglec-9); 6820265's second replicate
# was missing one protein and was dropped. The distance between 6841755a and
# 6841755b in log(NBL-1) × log(Siglec-9) space, relative to within-group SD,
# indicates short-term within-individual biological variability.

cat("\n── Section 1: Replicate consistency ──\n")

rep_pts <- df_A %>%
  filter(grepl("[ab]$", patient)) %>%
  mutate(base = gsub("[ab]$", "", patient),
         rep  = sub(".*([ab])$", "\\1", patient))

rep_summary <- rep_pts %>%
  group_by(base) %>%
  filter(n() == 2) %>%          # drop incomplete pairs (one replicate missing data)
  summarise(
    dNBL1 = diff(log_NBL1),
    dSig9 = diff(log_Sig9),
    eucl  = sqrt(dNBL1^2 + dSig9^2),
    .groups = "drop"
  )
cat("Euclidean distance in log-log space for replicate pairs:\n")
print(rep_summary)

# Within-group spread (SD in each dimension for T1 PCS+ and controls)
spread <- df_A %>%
  group_by(PCS) %>%
  summarise(sd_NBL1 = sd(log_NBL1), sd_Sig9 = sd(log_Sig9), .groups = "drop")
cat("Within-group SDs (log scale):\n")
print(spread)

# Plot replicates on the main scatter
p1 <- ggplot(df_A, aes(log_NBL1, log_Sig9, colour = factor(PCS))) +
  geom_point(alpha = 0.5, size = 1.5) +
  # connect replicate pairs with a line
  geom_line(data = rep_pts, aes(log_NBL1, log_Sig9, group = base),
            colour = "black", linewidth = 0.8) +
  geom_point(data = rep_pts, aes(log_NBL1, log_Sig9,
             shape = rep, colour = factor(PCS)), size = 3) +
  # decision boundary at 50%
  geom_line(data = data.frame(x = x_grid,
                               y = boundary_line(x_grid, 0.5)),
            aes(x, y), colour = "grey30", linetype = "dashed", linewidth = 0.7,
            inherit.aes = FALSE) +
  scale_colour_manual(values = c("0" = "#2171b5", "1" = "#cb181d"),
                      labels = c("Control", "PCS+"), name = "Group") +
  scale_shape_manual(values = c(a = 17, b = 15), name = "Replicate") +
  labs(x = "log(NBL-1)", y = "log(Siglec-9)",
       title = "Biological replicates in model space",
       subtitle = paste0("Line connects 6841755 a/b replicates (only complete pair). ",
                         "Dashed line = P(PCS+) = 0.50 decision boundary.")) +
  theme_bw(base_size = 11)

ggsave("figures/03b_replicate_consistency.pdf",  p1, width = 6, height = 5)
ggsave("figures/03b_replicate_consistency.tiff", p1, width = 6, height = 5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_replicate_consistency\n")

# ── 2. Decision boundary bootstrap ───────────────────────────────────────────
# Resample the Option A dataset with replacement (B = 500), refit the Firth
# model, and draw the resulting decision boundary (P = 0.5 line) for each
# bootstrap sample. The envelope of lines shows how much the boundary can
# move given sampling variability.

cat("\n── Section 2: Decision boundary bootstrap (B = 500) ──\n")
set.seed(42)
B   <- 500
n_A <- nrow(df_A)
boot_lines <- vector("list", B)
boot_coefs <- matrix(NA_real_, nrow = B, ncol = 3,
                     dimnames = list(NULL, c("b0", "b1", "b2")))
boot_aucs  <- numeric(B)
fail_count <- 0

for (b in seq_len(B)) {
  idx  <- sample.int(n_A, n_A, replace = TRUE)
  d_b  <- df_A[idx, ]
  if (length(unique(d_b$PCS)) < 2) { fail_count <- fail_count + 1; next }
  fit_b <- tryCatch(
    suppressWarnings(
      logistf(PCS ~ log_NBL1 + log_Sig9, data = d_b,
              control   = logistf.control(maxit = 500, maxstep = 0.2),
              plcontrol = logistpl.control(maxit = 100), ci = FALSE)
    ), error = function(e) NULL)
  if (is.null(fit_b) || any(!is.finite(fit_b$coefficients)) ||
      any(abs(fit_b$coefficients) > 500)) {
    fail_count <- fail_count + 1; next
  }
  bc <- fit_b$coefficients
  boot_coefs[b, ] <- bc
  # record boundary y-values at each x for plotting
  y_bnd <- (qlogis(0.5) - bc[1] - bc[2] * x_grid) / bc[3]
  boot_lines[[b]] <- data.frame(x = x_grid, y = y_bnd, iter = b)
  # AUC on original data
  lp_orig     <- bc[1] + bc[2] * df_A$log_NBL1 + bc[3] * df_A$log_Sig9
  pred_orig   <- 1 / (1 + exp(-lp_orig))
  auc_v       <- tryCatch(as.numeric(auc(roc(df_A$PCS, pred_orig, quiet = TRUE))),
                          error = function(e) NA_real_)
  boot_aucs[b] <- auc_v
}
cat("  Bootstrap failures:", fail_count, "/", B, "\n")

# combine boundary lines for plotting
boot_df <- dplyr::bind_rows(Filter(Negate(is.null), boot_lines))

p2a <- ggplot() +
  geom_line(data = boot_df, aes(x, y, group = iter),
            colour = "grey70", alpha = 0.25, linewidth = 0.3) +
  geom_point(data = df_A, aes(log_NBL1, log_Sig9, colour = factor(PCS)),
             alpha = 0.5, size = 1.5) +
  geom_line(data = data.frame(x = x_grid, y = boundary_line(x_grid, 0.5)),
            aes(x, y), colour = "black", linetype = "dashed", linewidth = 1,
            inherit.aes = FALSE) +
  scale_colour_manual(values = c("0" = "#2171b5", "1" = "#cb181d"),
                      labels = c("Control", "PCS+"), name = "Group") +
  labs(x = "log(NBL-1)", y = "log(Siglec-9)",
       title = "Bootstrap decision boundary envelope (B = 500)",
       subtitle = "Grey lines = P = 0.5 boundary per bootstrap. Black dashed = full-data model.") +
  theme_bw(base_size = 11)

# Coefficient distribution plot
coef_df <- as.data.frame(boot_coefs[rowSums(is.na(boot_coefs)) == 0, ])
p2b <- ggplot(coef_df, aes(b1, b2)) +
  geom_point(alpha = 0.3, size = 0.8, colour = "steelblue") +
  geom_point(data = data.frame(b1 = b1, b2 = b2), colour = "red",
             size = 3, shape = 18) +
  labs(x = "b1 (log_NBL1)", y = "b2 (log_Sig9)",
       title = "Bootstrap coefficient scatter",
       subtitle = "Red diamond = full-data estimate") +
  theme_bw(base_size = 11)

p2 <- p2a + p2b + plot_layout(widths = c(3, 2))
ggsave("figures/03b_boundary_bootstrap.pdf",  p2, width = 10, height = 4.5)
ggsave("figures/03b_boundary_bootstrap.tiff", p2, width = 10, height = 4.5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_boundary_bootstrap\n")

# ── 3. Protein measurement noise injection ───────────────────────────────────
# Inject multiplicative Gaussian noise to the raw protein values before taking
# logs. A CV of p% means multiplying each measurement by exp(ε) where
# ε ~ N(0, p/100). This simulates day-to-day ELISA measurement imprecision.
# 500 iterations per noise level; we track the resulting AUC on the original
# (noise-free) Option A dataset to assess boundary stability.

cat("\n── Section 3: Noise injection ──\n")
noise_levels <- c(0, 1, 2, 5, 10)
noise_iters  <- 500
set.seed(99)

noise_results <- lapply(noise_levels, function(cv) {
  aucs <- numeric(noise_iters)
  b0s  <- numeric(noise_iters); b1s <- b0s; b2s <- b0s
  for (i in seq_len(noise_iters)) {
    d_n <- df_A
    if (cv > 0) {
      sigma_lognorm <- cv / 100
      d_n$log_NBL1  <- log(df_A$NBL1 * exp(rnorm(n_A, 0, sigma_lognorm)))
      d_n$log_Sig9  <- log(df_A$Sig9  * exp(rnorm(n_A, 0, sigma_lognorm)))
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
    bc <- fit_n$coefficients
    b0s[i] <- bc[1]; b1s[i] <- bc[2]; b2s[i] <- bc[3]
    # evaluate on original (noise-free) data
    lp   <- bc[1] + bc[2] * df_A$log_NBL1 + bc[3] * df_A$log_Sig9
    pred <- 1 / (1 + exp(-lp))
    aucs[i] <- tryCatch(as.numeric(auc(roc(df_A$PCS, pred, quiet = TRUE))),
                        error = function(e) NA_real_)
  }
  data.frame(cv = cv, auc = aucs, b0 = b0s, b1 = b1s, b2 = b2s)
})
noise_df <- dplyr::bind_rows(noise_results) %>%
  filter(is.finite(auc)) %>%
  mutate(cv_f = factor(paste0(cv, "%"),
                       levels = paste0(noise_levels, "%")))

cat("Noise injection summary (median AUC):\n")
print(noise_df %>% group_by(cv) %>%
        summarise(median_auc = median(auc, na.rm = TRUE),
                  sd_auc     = sd(auc, na.rm = TRUE),
                  .groups    = "drop"))

p3a <- ggplot(noise_df, aes(cv_f, auc)) +
  geom_violin(fill = "lightblue", alpha = 0.7, draw_quantiles = 0.5) +
  geom_boxplot(width = 0.15, outlier.size = 0.5, fill = "white") +
  geom_hline(yintercept = auc_A, colour = "red", linetype = "dashed",
             linewidth = 0.7) +
  labs(x = "Measurement noise (CV %)", y = "AUC on noise-free data",
       title = "AUC stability under multiplicative protein noise",
       subtitle = paste0("Red dashed = noise-free model AUC (", round(auc_A, 3),
                         "). 500 iterations per level.")) +
  theme_bw(base_size = 11)

# Coefficient stability under noise
p3b <- ggplot(noise_df, aes(cv_f, b1, fill = cv_f)) +
  geom_violin(alpha = 0.7, draw_quantiles = 0.5, show.legend = FALSE) +
  geom_hline(yintercept = b1, colour = "red", linetype = "dashed") +
  labs(x = "Noise (CV %)", y = "b1 (log_NBL1)",
       title = "Coefficient b1 under noise") +
  theme_bw(base_size = 11)

p3c <- ggplot(noise_df, aes(cv_f, b2, fill = cv_f)) +
  geom_violin(alpha = 0.7, draw_quantiles = 0.5, show.legend = FALSE) +
  geom_hline(yintercept = b2, colour = "red", linetype = "dashed") +
  labs(x = "Noise (CV %)", y = "b2 (log_Sig9)",
       title = "Coefficient b2 under noise") +
  theme_bw(base_size = 11)

p3 <- p3a / (p3b + p3c)
ggsave("figures/03b_noise_injection.pdf",  p3, width = 8, height = 8)
ggsave("figures/03b_noise_injection.tiff", p3, width = 8, height = 8,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_noise_injection\n")

### y axis starts at 0
p3Ao <- ggplot(noise_df, aes(cv_f, auc)) +
  geom_violin(fill = "lightblue", alpha = 0.7, draw_quantiles = 0.5) +
  geom_boxplot(width = 0.15, outlier.size = 0.5, fill = "white") +
  geom_hline(yintercept = auc_A, colour = "red", linetype = "dashed",
             linewidth = 0.7) +
  labs(x = "Measurement noise (CV %)", y = "AUC on noise-free data",
       title = "AUC stability under multiplicative protein noise",
       subtitle = paste0("Red dashed = noise-free model AUC (", round(auc_A, 3),
                         "). 500 iterations per level.")) +
  theme_bw(base_size = 11) + ylim(c(0.965,0.98))

p3Ao
ggsave("figures/03b_noise_injection_Yat0.pdf",  p3Ao, width = 8, height = 8)

### y axis starts at 0 with break
p3Aoi <- p3a + scale_y_break(c(0.05, 0.965), scale=0.75, space=0.05) +
          scale_y_continuous(limits=c(0,0.98), breaks=seq(0,0.98,0.965))
p3Aoi
ggsave("figures/03b_noise_injection_Yat0_withBreak.pdf",  p3Aoi, width = 8, height = 8)

# ── 4. Control sample size sensitivity ───────────────────────────────────────
# The 26 healthy controls are the smallest group. What if fewer controls had
# been enrolled? For each k = 5, 10, 15, 20, 25, 26, draw k controls without
# replacement 300 times, combine with all PCS+ T1 rows, and refit the model.
# This quantifies how much the model depends on having enough negative examples.

cat("\n── Section 4: Control sample size sensitivity ──\n")
ctrl_rows <- df_A[df_A$PCS == 0, ]
pcs_rows  <- df_A[df_A$PCS == 1, ]
n_ctrl    <- nrow(ctrl_rows)
k_vals    <- c(5, 10, 15, 20, 25, 26)
ctrl_sims <- 300
set.seed(7)

ctrl_results <- lapply(k_vals, function(k) {
  aucs <- numeric(ctrl_sims)
  for (i in seq_len(ctrl_sims)) {
    d_k  <- rbind(pcs_rows, ctrl_rows[sample.int(n_ctrl, k, replace = FALSE), ])
    if (length(unique(d_k$PCS)) < 2) next
    fit_k <- tryCatch(
      suppressWarnings(
        logistf(PCS ~ log_NBL1 + log_Sig9, data = d_k,
                control   = logistf.control(maxit = 500, maxstep = 0.2),
                plcontrol = logistpl.control(maxit = 100), ci = FALSE)
      ), error = function(e) NULL)
    if (is.null(fit_k) || any(!is.finite(fit_k$coefficients)) ||
        any(abs(fit_k$coefficients) > 500)) next
    bc   <- fit_k$coefficients
    lp   <- bc[1] + bc[2] * df_A$log_NBL1 + bc[3] * df_A$log_Sig9
    pred <- 1 / (1 + exp(-lp))
    aucs[i] <- tryCatch(as.numeric(auc(roc(df_A$PCS, pred, quiet = TRUE))),
                        error = function(e) NA_real_)
  }
  data.frame(k = k, auc = aucs[is.finite(aucs)])
})
ctrl_df <- dplyr::bind_rows(ctrl_results) %>%
  mutate(k_f = factor(k, levels = k_vals))

cat("Control subsample AUC summary:\n")
print(ctrl_df %>% group_by(k) %>%
        summarise(median_auc = median(auc), sd_auc = sd(auc), .groups = "drop"))

p4 <- ggplot(ctrl_df, aes(k_f, auc)) +
  geom_violin(fill = "#c6dbef", alpha = 0.8, draw_quantiles = 0.5) +
  geom_boxplot(width = 0.12, outlier.size = 0.5, fill = "white") +
  geom_hline(yintercept = auc_A, colour = "red", linetype = "dashed",
             linewidth = 0.7) +
  labs(x = "Number of controls included (of 26 available)",
       y = "AUC on full Option-A dataset",
       title = "Sensitivity to control sample size (300 subsamples per k)",
       subtitle = paste0("Red dashed = full model AUC (", round(auc_A, 3),
                         "). PCS+ rows unchanged (N = ", sum(df_A$PCS == 1), ").")) +
  theme_bw(base_size = 11)

ggsave("figures/03b_control_sample_size.pdf",  p4, width = 7, height = 4.5)
ggsave("figures/03b_control_sample_size.tiff", p4, width = 7, height = 4.5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_control_sample_size\n")

# ── 5. Leave-one-out influence analysis ──────────────────────────────────────
# Refit the model N times, each time leaving one observation out. Record:
#   (a) ΔAUC: how much does the AUC drop when observation i is excluded?
#   (b) LOO prediction: is the left-out observation correctly classified?
# Large |ΔAUC| flags observations that single-handedly drive model performance.

cat("\n── Section 5: Leave-one-out influence ──\n")

loo_res <- data.frame(
  i        = seq_len(n_A),
  patient  = df_A$patient,
  PCS      = df_A$PCS,
  log_NBL1 = df_A$log_NBL1,
  log_Sig9 = df_A$log_Sig9,
  prob_full = prob_A,
  delta_auc = NA_real_,
  loo_prob  = NA_real_
)

for (i in seq_len(n_A)) {
  d_loo <- df_A[-i, ]
  if (length(unique(d_loo$PCS)) < 2) next
  fit_l <- tryCatch(
    suppressWarnings(
      logistf(PCS ~ log_NBL1 + log_Sig9, data = d_loo,
              control   = logistf.control(maxit = 500, maxstep = 0.2),
              plcontrol = logistpl.control(maxit = 100), ci = FALSE)
    ), error = function(e) NULL)
  if (is.null(fit_l) || any(!is.finite(fit_l$coefficients)) ||
      any(abs(fit_l$coefficients) > 500)) next
  bc <- fit_l$coefficients
  # AUC on the n-1 observations (excluding obs i)
  lp_loo   <- bc[1] + bc[2] * d_loo$log_NBL1 + bc[3] * d_loo$log_Sig9
  pred_loo  <- 1 / (1 + exp(-lp_loo))
  auc_loo   <- tryCatch(as.numeric(auc(roc(d_loo$PCS, pred_loo, quiet = TRUE))),
                        error = function(e) NA_real_)
  loo_res$delta_auc[i] <- auc_A - auc_loo   # positive = observation inflated AUC
  # out-of-sample prediction for observation i
  lp_i <- bc[1] + bc[2] * df_A$log_NBL1[i] + bc[3] * df_A$log_Sig9[i]
  loo_res$loo_prob[i] <- 1 / (1 + exp(-lp_i))
}

loo_res <- loo_res %>% filter(!is.na(delta_auc))
cat("LOO: max |ΔAUC| =", round(max(abs(loo_res$delta_auc)), 4),
    "  obs:", loo_res$patient[which.max(abs(loo_res$delta_auc))], "\n")

# Observations with largest influence
cat("Top 10 most influential observations:\n")
print(loo_res %>% arrange(desc(abs(delta_auc))) %>% head(10) %>%
        select(patient, PCS, delta_auc, loo_prob, log_NBL1, log_Sig9))

p5a <- ggplot(loo_res, aes(log_NBL1, log_Sig9, colour = delta_auc, size = abs(delta_auc))) +
  geom_point(alpha = 0.8) +
  scale_colour_gradient2(low = "#d73027", mid = "grey80", high = "#4575b4",
                         midpoint = 0, name = "ΔAUC") +
  scale_size_continuous(range = c(1, 5), name = "|ΔAUC|") +
  geom_line(data = data.frame(x = x_grid, y = boundary_line(x_grid, 0.5)),
            aes(x, y), colour = "black", linetype = "dashed", linewidth = 0.7,
            inherit.aes = FALSE) +
  labs(x = "log(NBL-1)", y = "log(Siglec-9)",
       title = "LOO influence: ΔAUC per observation",
       subtitle = "Positive ΔAUC (blue): removing obs. improves AUC. Negative (red): obs. inflated AUC.") +
  theme_bw(base_size = 11)

# LOO predicted probability vs full-model probability
p5b <- ggplot(loo_res, aes(prob_full, loo_prob, colour = factor(PCS))) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  scale_colour_manual(values = c("0" = "#2171b5", "1" = "#cb181d"),
                      labels = c("Control", "PCS+"), name = "Group") +
  labs(x = "Full-model P(PCS+)", y = "LOO P(PCS+)",
       title = "Full vs LOO out-of-sample prediction",
       subtitle = "Points near diagonal: model not strongly influenced by that observation.") +
  theme_bw(base_size = 11)

p5 <- p5a | p5b
ggsave("figures/03b_LOO_influence.pdf",  p5, width = 11, height = 4.5)
ggsave("figures/03b_LOO_influence.tiff", p5, width = 11, height = 4.5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_LOO_influence\n")

# ── 6. Residual diagnostics ───────────────────────────────────────────────────
# Connection to IRLS / least squares:
#   mu_i = P(PCS+ | i),  eta_i = log(mu_i/(1-mu_i))
#   w_i  = mu_i * (1 - mu_i)   (IRLS weight)
#   Pearson residual:  r_P = (y - mu) / sqrt(mu*(1-mu))
#   Deviance residual: r_D = sign(y - mu) * sqrt(-2*(y*log(mu) + (1-y)*log(1-mu)))
#   IRLS working response: z = eta + (y - mu)/w   (the linearised outcome at convergence)
#   IRLS unweighted residual: (y - mu)/w  =  working_response - eta
#   Leverage (hat value): h_ii = w_i * x_i^T (X^T W X)^{-1} x_i  (approximate)
#   Cook's distance (approx): D_i ≈ r_P^2 * h_ii / (p * (1 - h_ii)^2)
#   where p = number of parameters.
#
#   OLS residuals: fitting log(protein) ~ PCS as a plain linear model captures
#   protein-space deviations independently of the logistic model, identifying
#   observations that are outliers in protein concentration regardless of label.

cat("\n── Section 6: Residual diagnostics ──\n")

mu     <- prob_A
eta    <- qlogis(mu)
w      <- mu * (1 - mu)
y      <- df_A$PCS
p_par  <- 3   # intercept + 2 predictors

r_pear <- (y - mu) / sqrt(w)                # Pearson residuals
r_dev  <- sign(y - mu) * sqrt(pmax(0,
           -2 * (y * log(mu + 1e-15) + (1 - y) * log(1 - mu + 1e-15))))  # deviance
z_work <- eta + (y - mu) / w               # IRLS working response
r_work <- (y - mu) / w                     # working residual (unweighted part)

# Approximate hat matrix
X_mat  <- model.matrix(PCS ~ log_NBL1 + log_Sig9, data = df_A)
W_diag <- diag(w)
XtWX   <- t(X_mat) %*% W_diag %*% X_mat
XtWX_inv <- tryCatch(solve(XtWX), error = function(e) MASS::ginv(XtWX))
# h_i = w_i * x_i^T (X^T W X)^{-1} x_i
H_diag <- diag(W_diag %*% X_mat %*% XtWX_inv %*% t(X_mat))
H_diag <- pmin(pmax(H_diag, 0), 1 - 1e-6)   # numerical safety

cooks_D <- (r_pear^2 * H_diag) / (p_par * (1 - H_diag)^2)

resid_df <- df_A %>%
  mutate(
    mu       = mu,
    r_pear   = r_pear,
    r_dev    = r_dev,
    z_work   = z_work,
    r_work   = r_work,
    leverage = H_diag,
    cooks    = cooks_D,
    group    = ifelse(PCS == 1, "PCS+", "Control"),
    idx      = seq_len(n())
  )

cat("Residual summary:\n")
print(resid_df %>% summarise(
  mean_rP = mean(r_pear), sd_rP = sd(r_pear),
  mean_rD = mean(r_dev),  sd_rD = sd(r_dev),
  max_h   = max(leverage), max_cook = max(cooks)))

# OLS: log(NBL1) ~ PCS and log(Sig9) ~ PCS
ols_NBL1 <- lm(log_NBL1 ~ factor(PCS), data = df_A)
ols_Sig9 <- lm(log_Sig9 ~ factor(PCS), data = df_A)
resid_df$ols_NBL1_resid <- residuals(ols_NBL1)
resid_df$ols_Sig9_resid <- residuals(ols_Sig9)

# Plot panel: 6 diagnostic sub-plots
pa <- ggplot(resid_df, aes(idx, r_pear, colour = group)) +
  geom_point(size = 1) + geom_hline(yintercept = 0) +
  scale_colour_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "Observation index", y = "Pearson residual",
       title = "Pearson residuals", colour = "Group") +
  theme_bw(base_size = 10) + theme(legend.position = "none")

pb <- ggplot(resid_df, aes(idx, r_dev, colour = group)) +
  geom_point(size = 1) + geom_hline(yintercept = 0) +
  scale_colour_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "Observation index", y = "Deviance residual",
       title = "Deviance residuals", colour = "Group") +
  theme_bw(base_size = 10) + theme(legend.position = "none")

pc <- ggplot(resid_df, aes(mu, z_work, colour = group)) +
  geom_point(size = 1) +
  scale_colour_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "Fitted P(PCS+)", y = "IRLS working response",
       title = "Working response vs fitted", colour = "Group") +
  theme_bw(base_size = 10)

pd <- ggplot(resid_df, aes(leverage, cooks, colour = group)) +
  geom_point(size = 1.5) +
  geom_hline(yintercept = 4 / n_A, colour = "orange", linetype = "dashed") +
  geom_vline(xintercept = 2 * p_par / n_A, colour = "purple", linetype = "dashed") +
  scale_colour_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "Leverage h_ii", y = "Cook's distance",
       title = "Leverage vs Cook's distance",
       subtitle = "Orange: 4/n cook threshold; purple: 2p/n leverage threshold") +
  theme_bw(base_size = 10) + theme(legend.position = "none")

pe <- ggplot(resid_df, aes(mu, ols_NBL1_resid, colour = group)) +
  geom_point(size = 1) + geom_hline(yintercept = 0) +
  scale_colour_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "Fitted P(PCS+)", y = "OLS residual log(NBL-1)~PCS",
       title = "OLS NBL-1 residuals", colour = "Group") +
  theme_bw(base_size = 10) + theme(legend.position = "none")

pf <- ggplot(resid_df, aes(mu, ols_Sig9_resid, colour = group)) +
  geom_point(size = 1) + geom_hline(yintercept = 0) +
  scale_colour_manual(values = c("Control" = "#2171b5", "PCS+" = "#cb181d")) +
  labs(x = "Fitted P(PCS+)", y = "OLS residual log(Siglec-9)~PCS",
       title = "OLS Siglec-9 residuals", colour = "Group") +
  theme_bw(base_size = 10) + theme(legend.position = "none")

p6 <- (pa + pb) / (pc + pd) / (pe + pf)
ggsave("figures/03b_residual_diagnostics.pdf",  p6, width = 9, height = 10)
ggsave("figures/03b_residual_diagnostics.tiff", p6, width = 9, height = 10,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_residual_diagnostics\n")

# Flag high-influence observations
infl_thresh_cook  <- 4 / n_A
infl_thresh_lev   <- 2 * p_par / n_A
influential <- resid_df %>%
  filter(cooks > infl_thresh_cook | leverage > infl_thresh_lev) %>%
  select(patient, PCS, log_NBL1, log_Sig9, mu, r_pear, leverage, cooks)
cat("Influential observations (Cook > 4/n or h > 2p/n):\n")
print(influential)

# ── 7. Permutation surrogate test ────────────────────────────────────────────
# Shuffle PCS labels 300 times while keeping protein values fixed. Refit the
# Firth model each time and record the resulting AUC. The distribution of null
# AUCs quantifies how much AUC is achievable by chance alone with this sample
# size and class imbalance. The observed AUC should lie far in the right tail.

cat("\n── Section 7: Permutation surrogate test (300 permutations) ──\n")
set.seed(13)
n_perm  <- 300
perm_aucs <- numeric(n_perm)

for (p_i in seq_len(n_perm)) {
  d_p <- df_A
  d_p$PCS <- sample(d_p$PCS)
  if (length(unique(d_p$PCS)) < 2) { perm_aucs[p_i] <- NA; next }
  fit_p <- tryCatch(
    suppressWarnings(
      logistf(PCS ~ log_NBL1 + log_Sig9, data = d_p,
              control   = logistf.control(maxit = 500, maxstep = 0.2),
              plcontrol = logistpl.control(maxit = 100), ci = FALSE)
    ), error = function(e) NULL)
  if (is.null(fit_p) || any(!is.finite(fit_p$coefficients)) ||
      any(abs(fit_p$coefficients) > 500)) { perm_aucs[p_i] <- NA; next }
  perm_aucs[p_i] <- tryCatch(
    as.numeric(auc(roc(d_p$PCS, fit_p$predict, quiet = TRUE))),
    error = function(e) NA_real_)
}

perm_clean <- perm_aucs[is.finite(perm_aucs)]
perm_p <- mean(perm_clean >= auc_A)
cat("Observed AUC:", round(auc_A, 4), "\n")
cat("Null AUC median:", round(median(perm_clean), 4),
    "  95th pct:", round(quantile(perm_clean, 0.95), 4), "\n")
cat("Permutation p-value (fraction null >=", round(auc_A, 4), "):", perm_p, "\n")

perm_df <- data.frame(auc = perm_clean)
p7 <- ggplot(perm_df, aes(auc)) +
  geom_histogram(bins = 40, fill = "grey60", colour = "white") +
  geom_vline(xintercept = auc_A, colour = "red", linetype = "dashed",
             linewidth = 1) +
  annotate("text", x = auc_A - 0.003, y = Inf, hjust = 1, vjust = 1.5,
           label = paste0("Observed AUC = ", round(auc_A, 3),
                          "\np = ", ifelse(perm_p == 0,
                                           paste0("< ", 1/n_perm), perm_p)),
           colour = "red", size = 3.5) +
  labs(x = "AUC under shuffled PCS labels",
       y = "Count",
       title = "Permutation surrogate test (N = 300)",
       subtitle = "Null distribution: label shuffle. Red line = observed model AUC.") +
  theme_bw(base_size = 11)

ggsave("figures/03b_permutation_surrogate.pdf",  p7, width = 6, height = 4)
ggsave("figures/03b_permutation_surrogate.tiff", p7, width = 6, height = 4,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_permutation_surrogate\n")

# ── 8. BEYOND cohort robustness ───────────────────────────────────────────────
# The BEYOND cohort uses a different Siglec-9 quantification algorithm, so its
# raw Siglec-9 values are approximately half of the derivation cohort values.
# A correction factor of 2 (stored as Siglec.9_corrected in the CSV) is the
# working assumption; but the true factor is uncertain. This section:
#   (a) Sweeps the correction factor from 1.5 to 2.5 and records AUC in BEYOND.
#       We use the raw Siglec.9 column × factor, NOT Siglec.9_corrected, so
#       the factor can be varied freely.
#   (b) Draws 500 × 80% random subsamples of BEYOND (without replacement) to
#       assess how sensitive the AUC estimate is to which BEYOND patients are
#       included.
#
# Z-scoring: uses Option A (T1 + controls) mean/SD as reference — same as in
# scripts 03 and 04. This avoids any data leakage from BEYOND into model fitting.

cat("\n── Section 8: BEYOND cohort robustness ──\n")

# Prepare BEYOND: derive PCS binary, raw Siglec-9 for sweep
beyond_work <- beyond %>%
  mutate(PCS = as.integer(Score > 0)) %>%
  select(PCS, NBL.1, Siglec.9, Score) %>%
  filter(complete.cases(PCS, NBL.1, Siglec.9))
cat("BEYOND complete cases for robustness:", nrow(beyond_work), "\n")

# Z-scoring parameters from Option A (T1 + controls derivation set)
mu_NBL1 <- mean(df_A$log_NBL1)
sd_NBL1 <- sd(df_A$log_NBL1)
mu_Sig9 <- mean(df_A$log_Sig9)   # NOTE: this uses log(Siglec.9) at cf=1; we add log(cf) as an offset
sd_Sig9 <- sd(df_A$log_Sig9)

# Fit z-scored model on Option A for BEYOND prediction
df_Az <- df_A %>%
  mutate(log_NBL1_z = (log_NBL1 - mu_NBL1) / sd_NBL1,
         log_Sig9_z = (log_Sig9 - mu_Sig9)  / sd_Sig9)
fit_Az <- logistf(PCS ~ log_NBL1_z + log_Sig9_z, data = df_Az)
cat("Z-scored model coefficients:\n"); print(fit_Az$coefficients)

# Section 8a: Correction factor sweep
# Note: AUC is invariant to the correction factor. In the z-scored model,
# log(Siglec9 × cf) = log(Siglec9) + log(cf). Adding log(cf) shifts all
# log_Sig9_z values by the constant log(cf)/sd_Sig9 — a uniform offset across
# all observations. A constant shift in the linear predictor does not change
# the rank order of predicted probabilities, and AUC is a rank-order measure.
# Therefore AUC is flat across all cf values (confirmed: AUC = 0.8982 for
# cf = 1.5 to 2.5). Calibration (probability scale) does change with cf, but
# AUC does not. The cf sweep is retained as documentation of this invariance.
cf_seq <- seq(1.5, 2.5, by = 0.1)
cf_results <- lapply(cf_seq, function(cf) {
  bw <- beyond_work %>%
    mutate(
      log_NBL1_z = (log(NBL.1)        - mu_NBL1) / sd_NBL1,
      log_Sig9_z = (log(Siglec.9 * cf) - mu_Sig9)  / sd_Sig9
    ) %>%
    filter(is.finite(log_NBL1_z), is.finite(log_Sig9_z))
  if (nrow(bw) < 5 || length(unique(bw$PCS)) < 2) return(NULL)
  bc    <- fit_Az$coefficients
  lp    <- bc[1] + bc[2] * bw$log_NBL1_z + bc[3] * bw$log_Sig9_z
  pred  <- 1 / (1 + exp(-lp))
  auc_v <- tryCatch(as.numeric(auc(roc(bw$PCS, pred, quiet = TRUE))),
                    error = function(e) NA_real_)
  data.frame(cf = cf, auc = auc_v, n = nrow(bw))
})
cf_df <- dplyr::bind_rows(cf_results)
cat("BEYOND AUC by Siglec-9 correction factor:\n")
print(cf_df)

# Section 8b: Subsampling of BEYOND (500 x 80%)
bey_full <- beyond_work %>%
  mutate(
    log_NBL1_z = (log(NBL.1)             - mu_NBL1) / sd_NBL1,
    log_Sig9_z = (log(Siglec.9 * 2.0)    - mu_Sig9)  / sd_Sig9
  ) %>%
  filter(is.finite(log_NBL1_z), is.finite(log_Sig9_z))

n_bey   <- nrow(bey_full)
k_bey   <- floor(0.8 * n_bey)
bey_aucs <- numeric(500)
set.seed(55)
for (j in seq_len(500)) {
  idx_j <- sample.int(n_bey, k_bey, replace = FALSE)
  bj    <- bey_full[idx_j, ]
  if (length(unique(bj$PCS)) < 2) { bey_aucs[j] <- NA; next }
  bc    <- fit_Az$coefficients
  lp_j  <- bc[1] + bc[2] * bj$log_NBL1_z + bc[3] * bj$log_Sig9_z
  pred_j <- 1 / (1 + exp(-lp_j))
  bey_aucs[j] <- tryCatch(as.numeric(auc(roc(bj$PCS, pred_j, quiet = TRUE))),
                           error = function(e) NA_real_)
}
bey_clean <- bey_aucs[is.finite(bey_aucs)]
cat("BEYOND subsampling AUC (80%, 500 iter):",
    "median =", round(median(bey_clean), 4),
    "  95% CI: [", round(quantile(bey_clean, 0.025), 4), ",",
    round(quantile(bey_clean, 0.975), 4), "]\n")

# Plot
p8a <- ggplot(cf_df, aes(cf, auc)) +
  geom_line(colour = "#2171b5", linewidth = 1) +
  geom_point(size = 2, colour = "#2171b5") +
  geom_vline(xintercept = 2.0, colour = "red", linetype = "dashed") +
  annotate("text", x = 2.05, y = min(cf_df$auc, na.rm = TRUE),
           label = "cf = 2 (working value)", hjust = 0, size = 3.2,
           colour = "red") +
  labs(x = "Siglec-9 correction factor", y = "AUC in BEYOND cohort",
       title = "Sensitivity to Siglec-9 correction factor",
       subtitle = "All other parameters fixed (z-scored model, cf = 2 working assumption)") +
  ylim(0.5, 1.0) +
  theme_bw(base_size = 11)

p8b <- ggplot(data.frame(auc = bey_clean), aes(auc)) +
  geom_histogram(bins = 40, fill = "#9ecae1", colour = "white") +
  geom_vline(xintercept = median(bey_clean), colour = "#2171b5",
             linetype = "dashed", linewidth = 0.8) +
  labs(x = "AUC in 80% BEYOND subsample",
       y = "Count",
       title = "BEYOND cohort subsampling stability (500 × 80%)",
       subtitle = paste0("Median AUC = ", round(median(bey_clean), 3),
                         "  [", round(quantile(bey_clean, 0.025), 3), ", ",
                         round(quantile(bey_clean, 0.975), 3), "]")) +
  theme_bw(base_size = 11)

p8 <- p8a | p8b
ggsave("figures/03b_BEYOND_robustness.pdf",  p8, width = 10, height = 4.5)
ggsave("figures/03b_BEYOND_robustness.tiff", p8, width = 10, height = 4.5,
       dpi = 300, compression = "lzw")
cat("Saved: 03b_BEYOND_robustness\n")

# ── Summary ───────────────────────────────────────────────────────────────────
cat("\n========== 03b_model_robustness.R COMPLETE ==========\n")
cat("Option A model AUC:          ", round(auc_A, 4), "\n")
cat("Permutation p-value:         ", ifelse(perm_p == 0,
                                             paste0("< ", round(1/n_perm, 4)), perm_p), "\n")
cat("Noise 10% CV median AUC:     ",
    round(median(noise_df$auc[noise_df$cv == 10], na.rm = TRUE), 4), "\n")
cat("LOO max |ΔAUC|:              ",
    round(max(abs(loo_res$delta_auc), na.rm = TRUE), 4), "\n")
cat("BEYOND AUC (cf=2):           ",
    round(cf_df$auc[cf_df$cf == 2.0], 4), "\n")
cat("BEYOND subsample AUC median: ",
    round(median(bey_clean), 4), "\n")
cat("======================================================\n")
