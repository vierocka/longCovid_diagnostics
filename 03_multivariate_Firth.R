###############################################################################
##  03_multivariate_Firth.R                                                  ##
##                                                                           ##
##  Purpose : Two-protein Firth penalised logistic regression (NBL-1 +       ##
##            Siglec-9). Addresses near-separation in the derivation cohort. ##
##            Includes bootstrap optimism correction (B=500), calibration    ##
##            via rms, decision boundary plots, and Serglycin uncertainty    ##
##            zone analysis.                                                 ##
##  Depends : Run 01_QC_exploratory.R first                                  ##
##  Input   : dataset_2Long4COVID.csv                                        ##
##  Produces: df, fit_add (Firth 2-protein), fit_z, bootstrap_auc_firth()    ##
##            Decision boundary figures (TIFF + PDF)                         ##
##                                                                           ##
##  Key result: Apparent AUC = 0.968; optimism-corrected = 0.974             ##
##  Run order: 3 of 10                                                       ##
##  Note: The two-protein model was biologically specified from a small      ##  
##  candidate panel based on pathway independence, non-collinearity, and     ##   
##  complementary diagnostic directionality. Bootstrap validation            ##
##  therefore estimates optimism of the fixed biologically motivated model,  ##
##  not of an automated variable-selection procedure.                        ##  
##  Because the candidate panel was small and biologically motivated, no     ##
##  high-dimensional feature-selection procedure was performed. The final    ##  
##  NBL-1/Siglec-9 model was then stress-tested by bootstrap optimism        ##
##  correction, leave-one-out influence analysis, noise injection,           ##
## control-size subsampling, permutation testing, and external validation.   ##
###############################################################################

# Assumes columns exist: PCS (0/1), NBL.1, Siglec-9
# Replace with the exact column names from the dataset.
df <- tab %>%
  transmute(
    PCS  = as.numeric(PCS),            # or diagnosis
    NBL1 = as.numeric(NBL.1),          # rename if needed
    Sig9 = as.numeric(Siglec.9)        # rename if needed
  ) %>%
  mutate(
    log_NBL1  = log(NBL1),
    log_Sig9  = log(Sig9)
  ) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9))

# sanity
table(df$PCS)


#### corelation checks
cor.test(df$log_NBL1, df$log_Sig9, method="spearman") 
# p-value = 0.4876 rho=-0.05580254 

########### MODEL STABILITY
# A) Bootstrap optimism-corrected AUC (500 resamples)

# compute AUC from a fitted glm on a given dataset
auc_fun <- function(fit, data) {
  pred <- predict(fit, newdata = data, type = "response")
  roc_obj <- roc(data$PCS, pred, quiet = TRUE)
  c(auc = as.numeric(auc(roc_obj)))
}

set.seed(123)
B <- 500  # 500 subsets

bootstrap_auc <- function(formula, data, B=500){
  n <- nrow(data)
  auc_app <- auc_fun(glm(formula, data=data, family=binomial), data)["auc"]
  
  opt <- numeric(B)
  
  for (b in seq_len(B)){
    idx <- sample.int(n, n, replace=TRUE)
    d_b <- data[idx, , drop=FALSE]
    
    fit_b <- glm(formula, data=d_b, family=binomial)
    
    # AUC on bootstrap sample (apparent in bootstrap)
    auc_boot <- auc_fun(fit_b, d_b)["auc"]
    
    # AUC when applying bootstrap-trained model to original data (test)
    auc_test <- auc_fun(fit_b, data)["auc"]
    
    opt[b] <- auc_boot - auc_test
  }
  
  list(
    auc_apparent = auc_app,
    optimism_mean = mean(opt, na.rm=TRUE),
    auc_optimism_corrected = auc_app - mean(opt, na.rm=TRUE),
    optimism_distribution = opt
  )
}

# the final model formula
form_final <- PCS ~ log_NBL1 * log_Sig9
boot_res <- bootstrap_auc(form_final, df, B=B)
boot_res$auc_apparent # 0.9762184
boot_res$auc_optimism_corrected # 0.9736939 
quantile(boot_res$optimism_distribution, c(0.025, 0.5, 0.975), na.rm=TRUE)
# 2.5%          50%        97.5% 
# -0.023793276  0.003400222  0.023778502 

# Apparent AUC = 0.9762
# Optimism-corrected AUC = 0.9737
# Median optimism ≈ 0.0034  --> very small
# 95% range of optimism: approx -0.024 to +0.024  --> strongly argues against major overfitting.
# In 3/500 bootstrap resamples quasi-separation occurred; however, optimism-corrected discrimination remained stable, indicating negligible impact on performance estimation.

# calibration check
library(rms)
# ============================================================
# Calibration + internal validation with rms
# Model: PCS ~ log_NBL1 * log_Sig9   (binary outcome 0/1)
# ============================================================

# --- 0) rms requires datadist ---
dd <- datadist(df)
options(datadist = "dd")

# --- 1) Fit logistic model in rms (lrm) ---
fit <- lrm(PCS ~ log_NBL1 * log_Sig9, data = df, x = TRUE, y = TRUE)

print(fit)

# Model Likelihood     Discrimination    Rank Discrim.    
# Ratio Test            Indexes          Indexes    
# Obs           157    LR chi2      92.62     R2       0.752    C       0.976    
# 0             26    d.f.             3     R2(3,157)0.435    Dxy     0.952    
# 1            131    Pr(> chi2) <0.0001    R2(3,65.1)0.748    gamma   0.952    
# max |deriv| 4e-06                           Brier    0.046    tau-a   0.265    

# Coef      S.E.    Wald Z Pr(>|Z|)
# Intercept             14.3005 27.3070  0.52  0.6005  
# log_NBL1              -1.5365  4.2938 -0.36  0.7205  
# log_Sig9            -120.2853 58.3532 -2.06  0.0393  
# log_NBL1 * log_Sig9   19.5656  9.2375  2.12  0.0342 

# ============================================================
# 2) Bootstrap validation (discrimination + calibration)
#    Dxy relates to AUC: AUC = (Dxy + 1)/2
#    "slope" near 1 is good; "intercept" near 0 is good
# ============================================================

set.seed(123)
B <- 500  # 200–500 typical

val <- validate(fit, method = "boot", B = B, pr = TRUE)
print(val)
# index.orig training   test optimism index.corrected   Lower  Upper   n
# Dxy           0.9524   0.9495 0.9469   0.0026          0.9498  0.9069 1.0063 500
# R2            0.7521   0.7597 0.7417   0.0180          0.7342  0.6069 0.8870 500
# Intercept     0.0000   0.0000 0.0579  -0.0579          0.0579 -1.3575 1.2621 500
# Slope         1.0000   1.0000 0.9298   0.0702          0.9298  0.4066 1.4335 500
# Emax          0.0000   0.0000 0.1335  -0.1335          0.1335 -0.0407 0.4073 500
# D             0.5836   0.5917 0.5726   0.0191          0.5645  0.3679 0.7675 500
# U            -0.0127  -0.0127 0.0093  -0.0220          0.0093 -0.0275 0.1799 500
# Q             0.5963   0.6044 0.5633   0.0411          0.5552  0.2844 0.7659 500
# B             0.0458   0.0435 0.0487  -0.0052          0.0510  0.0240 0.0772 500
# g             3.6980   4.1447 3.6576   0.4870          3.2110 -0.3103 4.8657 500
# gp            0.2586   0.2579 0.2573   0.0006          0.2580  0.1804 0.3363 500
# Convert Dxy to AUC (apparent and optimism-corrected)
# validate() reports "index.corrected" for each metric

# extract rows robustly
get_row <- function(x, nm) {
  rn <- rownames(x)
  if (!(nm %in% rn)) return(NULL)
  x[nm, , drop = FALSE]
}

dxy_row <- get_row(val, "Dxy")
if (!is.null(dxy_row)) {
  dxy_app <- dxy_row[, "index.orig"]
  dxy_cor <- dxy_row[, "index.corrected"]
  auc_app <- (dxy_app + 1) / 2
  auc_cor <- (dxy_cor + 1) / 2
  cat("\nAUC (from rms Dxy):\n")
  cat("  Apparent AUC:", round(auc_app, 4), "\n")
  cat("  Optimism-corrected AUC:", round(auc_cor, 4), "\n")
}

# AUC (from rms Dxy):
# Apparent AUC: 0.9762
# Optimism-corrected AUC: 0.9749

# ============================================================
# 3) Calibration curve (bootstrap bias-corrected)
#    This is the plot you can show in supplement.
# ============================================================

set.seed(123)
cal <- calibrate(fit, method = "boot", B = B)

# Plot calibration curve
plot(cal,
     xlab = "Predicted probability (PCS+)",
     ylab = "Observed probability (PCS+)",
     subtitles = FALSE)

abline(0, 1, lty = 2)  # ideal calibration line

# ============================================================
# 4) Optional: Numerical calibration intercept & slope
#    (Approximate, via regressing outcome on logit(pred))
# ============================================================

p <- predict(fit, type = "fitted")           # predicted prob
lp <- predict(fit, type = "lp")              # linear predictor (logit)

# Calibration-in-the-large (intercept) and slope:
# Fit: PCS ~ offset(0) + lp   -> intercept only (cal-in-large)
cal_int <- glm(PCS ~ 1, data = df, family = binomial, offset = lp)
cat("\nCalibration-in-the-large (intercept adjustment):\n")
# print(summary(cal_int))
# Estimate Std. Error z value Pr(>|z|)
# (Intercept) -2.727e-09  3.840e-01       0        1
# Null deviance: 48.319  on 156  degrees of freedom
# Residual deviance: 48.319  on 156  degrees of freedom
# AIC: 50.319

# Fit: PCS ~ lp  -> slope should be ~1
cal_slope <- glm(PCS ~ lp, data = df, family = binomial)
cat("\nCalibration slope (ideal ~1):\n")
print(summary(cal_slope))

# Estimate Std. Error z value Pr(>|z|)    
# (Intercept) 4.286e-12  4.385e-01   0.000        1    
# lp          1.000e+00  1.938e-01   5.161 2.46e-07 ***
#   ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# (Dispersion parameter for binomial family taken to be 1)

# Null deviance: 140.938  on 156  degrees of freedom
# Residual deviance:  48.319  on 155  degrees of freedom
# AIC: 52.319

# ============================================================
# Notes for interpretation:
# - validate(): look at "Slope" (shrinkage) and "Intercept" if present
# - calibrate() plot: curve close to diagonal means good calibration
# ============================================================

#Is the direction of Serglycin T1 > T2 or T2 > T1 within PCS+?

# ============================================================
# PCS+ only: (1) Serglycin direction T1 vs T2
#            (2) collinearity / association between time & severity
# Assumptions:
#   - mat column 1 = time (1/2 within PCS+), column 2 = PCS (0/1), column 3 = severity
#   - Serglycin column name is "Serglycin" (adjust if different; use grep helper below)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(car)
})

# ---- If you still have tab/mat as before ----
tab <- read.table("datasets/dataset_2Long4COVID.csv", sep="\t", header=TRUE, check.names=TRUE, na.strings=c("","NA","na"))
mat <- tab[, -1]  # all columns except sample ID; row names stay as default integers

# ---- locate Serglycin column name (adjust if needed) ----
grep("Serg", colnames(mat), value = TRUE)
# Suppose it returns "Serglycin" (edit below if needed)
serg_col <- grep("Serg", colnames(mat), value = TRUE)[1]

# ---- build PCS+ subset dataframe ----
df_pcs <- data.frame(
  time     = as.numeric(mat[, 1]),
  PCS      = as.numeric(mat[, 2]),
  severity = as.numeric(mat[, 3]),
  Serglycin = as.numeric(mat[, serg_col])
) %>%
  filter(PCS == 1) %>%
  filter(!is.na(time), !is.na(severity), !is.na(Serglycin)) %>%
  mutate(time = factor(time))   # treat as groups (T1/T2) if coded 1/2

table(df_pcs$time)

# ============================================================
# (1) Serglycin direction: T1 > T2 or T2 > T1 within PCS+
# ============================================================

# A) Summary stats by time
serg_name <- grep("Serg", colnames(mat), value = TRUE)[1]

df_pcs <- data.frame(
  time = as.numeric(mat[, 1]),
  PCS  = as.numeric(mat[, 2]),
  severity = as.numeric(mat[, 3]),
  Serglycin = as.numeric(mat[, serg_name])
)

# Keep PCS+ only
# PCS+ subset
df_pcs <- tab %>%
  filter(PCS == 1, !is.na(Serglycin)) %>%
  mutate(time = as.numeric(PCSinTime), severity=Score)  
# Summary
serg_summary <- aggregate(Serglycin ~ time, data=df_pcs, function(x)
  c(n=length(x),
    mean=mean(x),
    median=median(x),
    sd=sd(x))
)
serg_summary
# time Serglycin.n Serglycin.mean Serglycin.median Serglycin.sd
# 1    1 103.0000000      1.3983883        1.3920000    0.1093733
# 2    2  94.0000000      1.2834894        1.3020000    0.1452807

# Paired analysis: restrict to patients measured at BOTH T1 and T2
# (same patient at two timepoints — tests are not independent)
df_pcs$base_id <- gsub("[ab]$", "", df_pcs$sample)
paired_ids <- df_pcs %>%
  group_by(base_id) %>% filter(n_distinct(time) == 2) %>% pull(base_id) %>% unique()

df_paired_wide <- df_pcs %>%
  filter(base_id %in% paired_ids) %>%
  group_by(base_id, time) %>%
  summarise(Serglycin = mean(Serglycin, na.rm = TRUE), .groups = "drop")

serg_T1 <- df_paired_wide$Serglycin[df_paired_wide$time == 1]
serg_T2 <- df_paired_wide$Serglycin[df_paired_wide$time == 2]
cat("Paired patients with Serglycin at both T1+T2:", length(serg_T1), "\n")

# Paired nonparametric (correct for within-patient correlation)
wilcox.test(serg_T1, serg_T2, paired = TRUE)  # p ~ 8e-05 (corrected from 4.9e-08 unpaired)

# Paired parametric
t.test(serg_T1, serg_T2, paired = TRUE)

# NOTE: The old unpaired tests below are kept for reference only — they are
# inflated because the same patients contribute T1 and T2 rows independently.
# Unpaired (inflated — kept for comparison):
# wilcox.test(Serglycin ~ factor(time), data=df_pcs, exact=FALSE) # p=4.9e-08 (too small)
# t.test(Serglycin ~ factor(time), data=df_pcs) # p=3.6e-09 (too small)

# Direction from medians (robust)
med_T1 <- serg_summary$Serglycin[1,3] # 1.392 
med_T2 <- serg_summary$Serglycin[2,3] # 1.302

cat("\nDirection by median:\n")
if (med_T1 > med_T2) cat("  Serglycin: T1 > T2 (median)\n")  #  Serglycin: T1 > T2 (median)
if (med_T2 > med_T1) cat("  Serglycin: T2 > T1 (median)\n")
if (med_T1 == med_T2) cat("  Serglycin: T1 == T2 (median)\n")

# Optional: effect size as "probability of superiority" (AUC-style)
# P(Serglycin_T2 > Serglycin_T1); >0.5 suggests T2 higher
psup <- function(x, g){
  x1 <- x[g == levels(g)[1]]
  x2 <- x[g == levels(g)[2]]
  mean(outer(x2, x1, FUN=">"))
}
# factor() needed: psup() uses levels() which returns NULL on numeric vectors
cat("  P(T2 > T1) ~", round(psup(df_pcs$Serglycin, factor(df_pcs$time)), 3), "\n")

# Optional plot
ggplot(df_pcs, aes(x = factor(time), y = Serglycin)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.6) +
  labs(x = "Time group (PCS+)", y = "Serglycin") +
  theme_classic()

# ============================================================
# (2) Are time and severity collinear / associated in PCS+?
# ============================================================

# A) If time is ordinal (1/2), correlation makes sense
# Spearman: tests monotonic association
# CORRECT
cor_ts <- cor.test(as.numeric(as.character(df_pcs$time)), df_pcs$Score, method = "spearman")
print(cor_ts) # p-value = 0.0001537; rho=-0.300376

# B) Group difference: severity differs between T1 and T2?
sev_w <- wilcox.test(severity ~ time, data = df_pcs, exact = FALSE)
print(sev_w) # p-value = 0.0002043

# C) "VIF-style" check: does severity explain time (or vice versa)?
# Treat time as numeric 1/2 and use a simple linear model
lm_ts <- lm(as.numeric(as.character(time)) ~ severity, data = df_pcs)
summary(lm_ts)
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  1.865423   0.081026  23.022  < 2e-16 ***
# severity    -0.012793   0.002981  -4.291 3.15e-05 ***
# Residual standard error: 0.4721 on 152 degrees of freedom
# (43 observations deleted due to missingness)
# Multiple R-squared:  0.108,	Adjusted R-squared:  0.1022 
# F-statistic: 18.41 on 1 and 152 DF,  p-value: 3.154e-05

# With only one predictor, VIF is 1 by definition; more useful is R^2:
cat("\nR^2 for time ~ severity (PCS+):", round(summary(lm_ts)$r.squared, 4), "\n")
# R^2 for time ~ severity (PCS+): 0.108 

# If you want a VIF in a multivariable PCS+ model including both:
# Example: Serglycin ~ time + severity (linear model as collinearity diagnostic)
lm_serg <- lm(Serglycin ~ as.numeric(as.character(time)) + severity, data = df_pcs)
car::vif(lm_serg)
# as.numeric(as.character(time))                       severity 
# 1.121131                       1.121131 

#### Issue 1 — Near-separation is caused by the 26 vs 131 imbalance. This inflates coefficients and 
# standard errors. Firth directly fixes this.
#### Issue 2 — EPV (events per variable). With 26 negatives and 4 parameters 
# (intercept + log_NBL1 + log_Sig9 + the interaction term), EPV = 26/4 = 6.5. The conventional minimum
# is 10. The interaction term is the expensive one — it costs a full parameter for a sample of 26.
# This is not fixed by Firth; it is a data limitation.

#######################################################################################################
############### SIMPLIFIED MODEL WITH FIRTH CORRECTION ###############
library(logistf)
library(pROC)

# ── Original df: all complete cases on NBL-1 + Siglec-9 (T0 + T1 + T2) ─────
# WARNING: df includes both T1 and T2 from the same patients → independence
# assumption violated. See 3-option comparison below. Kept here for continuity
# with downstream scripts (04-06).
# Additive model (no interaction) — EPV = 26/3 = 8.7
fit_add <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df)

# Interaction model — EPV = 26/4 = 6.5
fit_int <- logistf(PCS ~ log_NBL1 * log_Sig9, data = df)
# Firth penalization itself cannot stabilise the interaction model. 
# The coefficient space is too curved for the algorithm to find a reliable maximum even with penalization applied. 

# Compare coefficients — are they now stable?
summary(fit_add)
# Model fitted by Penalized ML
# Coefficients:
# coef  se(coef) lower 0.95 upper 0.95    Chisq            p method
# (Intercept)  69.398224 12.907994  46.677618 100.161894      Inf 0.000000e+00      2
# log_NBL1    -10.224823  1.955015 -14.873008  -6.771772 65.23100 6.661338e-16      2
# log_Sig9      3.849733  1.086216   1.880307   6.480480 16.67121 4.445044e-05      2

# Method: 1-Wald, 2-Profile penalized log-likelihood, 3-None
# Likelihood ratio test=82.78945 on 2 df, p=0, n=157
# Wald test = 37.28923 on 2 df, p = 7.99369e-09

################################# AUC ######################

pred_firth <- fit_add$predict 

# QC: should be probabilities between 0 and 1
summary(pred_firth)
# Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
# 0.002749 0.847162 0.976024 0.832713 0.995946 0.999999
length(pred_firth)   # should equal nrow(df) = 157

########### AUC
auc_apparent <- as.numeric(auc(roc(df$PCS, pred_firth, quiet = TRUE)))
cat("Apparent AUC:", round(auc_apparent, 4), "\n") # 0.968 

bootstrap_auc_firth <- function(formula, data, B = 500, seed = 123,
                                maxit = 500, maxstep = 0.2) {
  set.seed(seed)
  n <- nrow(data)
  
  fit0    <- logistf(formula, data = data)
  auc_app <- as.numeric(auc(roc(data$PCS, fit0$predict, quiet = TRUE)))
  
  opt       <- numeric(B)
  test_aucs <- numeric(B)
  fail <- 0
  X_orig <- model.matrix(formula, data = data)
  
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    d_b <- data[idx, , drop = FALSE]
    
    if (length(unique(d_b$PCS)) < 2) { opt[b] <- NA; fail <- fail + 1; next }
    
    fit_b <- tryCatch(
      suppressWarnings(
        logistf(formula, data = d_b,
                control   = logistf.control(maxit = maxit, maxstep = maxstep),
                plcontrol = logistpl.control(maxit = 100),
                ci        = FALSE)
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit_b))                                     { opt[b] <- NA; fail <- fail + 1; next }
    # isTRUE() fails on vectors — logistf$iter can be a named vector; use all()
    if (!all(fit_b$iter < maxit))                           { opt[b] <- NA; fail <- fail + 1; next }
    coefs <- fit_b$coefficients
    if (is.null(coefs) || any(!is.finite(coefs)))           { opt[b] <- NA; fail <- fail + 1; next }
    if (any(abs(coefs) > 500))                              { opt[b] <- NA; fail <- fail + 1; next }
    
    preds_boot <- fit_b$predict
    if (is.null(preds_boot) || any(!is.finite(preds_boot))) { opt[b] <- NA; fail <- fail + 1; next }
    if (length(unique(round(preds_boot, 6))) == 1)          { opt[b] <- NA; fail <- fail + 1; next }
    
    auc_boot <- tryCatch(
      as.numeric(auc(roc(d_b$PCS, preds_boot, quiet = TRUE))),
      error = function(e) NA_real_
    )
    if (is.na(auc_boot))                                    { opt[b] <- NA; fail <- fail + 1; next }
    
    lp_orig   <- as.numeric(X_orig %*% coefs)
    pred_orig <- 1 / (1 + exp(-lp_orig))
    
    auc_test <- tryCatch(
      as.numeric(auc(roc(data$PCS, pred_orig, quiet = TRUE))),
      error = function(e) NA_real_
    )
    if (is.na(auc_test))                                    { opt[b] <- NA; fail <- fail + 1; next }

    opt[b]       <- auc_boot - auc_test
    test_aucs[b] <- auc_test
  }

  keep      <- !is.na(opt)
  opt_clean <- opt[keep]

  list(
    auc_apparent           = auc_app,
    optimism_mean          = mean(opt_clean),
    auc_optimism_corrected = auc_app - mean(opt_clean),
    optimism_q025          = quantile(opt_clean, 0.025),
    optimism_q975          = quantile(opt_clean, 0.975),
    boot_aucs              = test_aucs[keep],   # per-iter test AUCs for density plot
    n_failed               = fail,
    n_used                 = length(opt_clean)
  )
}

boot_res <- bootstrap_auc_firth(
  PCS ~ log_NBL1 + log_Sig9, 
  data = df, 
  B    = 500
#  maxit   = 2000,    # much higher ceiling
#  maxstep = 0.05     # smaller steps, more stable on curved surfaces
)

cat("Apparent AUC:", round(boot_res$auc_apparent,4), "\n")
# Apparent AUC: 0.968
cat("Optimism (mean):", round(boot_res$optimism_mean,4), "\n")
# Optimism (mean): -5e-04  (negative optimism = test AUC slightly exceeds bootstrap AUC — no overfitting)
cat("Optimism-corrected AUC:", round(boot_res$auc_optimism_corrected, 4), "\n")
# Optimism-corrected AUC: 0.9685
cat("Optimism 95% CI:[",
    round(boot_res$optimism_q025, 4), ",",
    round(boot_res$optimism_q975, 4), "]\n")
# Optimism 95% CI: [ -0.0326 , 0.0229 ]
cat("Bootstrap failures:     ", boot_res$n_failed, "/ 500\n")
# Bootstrap failures: 27 / 500  (27 resamples hit the maxit ceiling — excluded from mean)

library(pROC)
roc_firth <- roc(df$PCS, fit_add$predict, quiet = TRUE)
ci.auc(roc_firth) 
# 95% CI: 0.9404-0.9956 (DeLong)
cut <- coords(roc_firth, "best", best.method = "youden")
cut
# threshold specificity sensitivity
# 0.7205622   0.9230769   0.9465649

cat("Optimal threshold:", round(cut$threshold, 4), "\n") # 0.7206
cat("Sensitivity:", round(cut$sensitivity, 4), "\n") # 0.9466
cat("Specificity:", round(cut$specificity, 4), "\n") # 0.9231

############### RMS ############
library(rms)

dd <- datadist(df)
options(datadist = "dd")

# ── Fit penalised lrm ─────────────────────────────────────────────────────
# penalty= TRUE tells lrm to prepare for penalization
fit_pen <- lrm(PCS ~ log_NBL1 + log_Sig9, data = df,
               x = TRUE, y = TRUE)

# ── Find the optimal penalty ──────────────────────────────────────────────
# pentrace tests a grid of penalty values and finds which minimises AIC
# (lower AIC = better bias-variance tradeoff)
pen <- pentrace(fit_pen,
                penalty = c(0.01, 0.05, 0.1, 0.5, 1, 2, 5, 10, 20, 50))
plot(pen)          # visual: AIC vs penalty — look for the minimum
pen$penalty        # optimal penalty returned directly by pentrace: 0.1
# pen$aic is NULL in some rms versions — pentrace already returns the single optimal value
best_pen <- pen$penalty   # pentrace returns the optimal penalty directly
cat("Optimal penalty:", best_pen, "\n")

# ── Refit with optimal penalty ────────────────────────────────────────────
fit_final <- update(fit_pen, penalty = best_pen)
print(fit_final)
# lrm(formula = PCS ~ log_NBL1 + log_Sig9, data = df, x = TRUE, y = TRUE, penalty = best_pen)

# Model Likelihood     Discrimination    Rank Discrim.
# Ratio Test            Indexes          Indexes
# Obs           157    LR chi2      86.87     R2       0.711    C       0.968
# 0             26    d.f.         1.952     R2(2,157)0.414    Dxy     0.937
# 1            131    Pr(> chi2) <0.0001    R2(2,65.1)0.724    gamma   0.937
# max |deriv| 4e-06    Penalty     1.04      Brier    0.053    tau-a   0.260
# Coef     S.E.    Wald Z Pr(>|Z|)  Penalty Scale
# Intercept  72.2875 13.5825  5.32  <0.0001   0.0000
# log_NBL1  -10.6435  2.0552 -5.18  <0.0001   0.0859
# log_Sig9    4.0939  1.1802  3.47  0.0005    0.1104
# Note: penalty=0.1 shrinks coefficients slightly vs the unpenalized lrm
# (Intercept 72.3 vs 74.9; log_NBL1 -10.6 vs -11.0; log_Sig9 4.09 vs 4.24)

# ── Bootstrap validation ──────────────────────────────────────────────────
set.seed(123)
val <- validate(fit_final, method = "boot", B = 500)
print(val)
# index.orig training   test optimism index.corrected   Lower  Upper   n
# Dxy           0.9366   0.9329 0.9315   0.0015          0.9351  0.8817 1.0023 500
# R2            0.7108   0.7173 0.7095   0.0078          0.7029  0.5767 0.8572 500
# Intercept     0.0000   0.0000 0.0244  -0.0244          0.0244 -1.1664 1.0033 500
# Slope         1.0000   1.0000 0.9796   0.0204          0.9796  0.5624 1.4146 500
# Emax          0.0000   0.0000 0.1058  -0.1058          0.1058 -0.0225 0.3073 500
# D             0.5470   0.5473 0.5390   0.0083          0.5387  0.3473 0.7299 500
# U            -0.0127  -0.0127 0.0017  -0.0144          0.0017 -0.0217 0.0629 500
# Q             0.5597   0.5600 0.5373   0.0227          0.5370  0.3216 0.7241 500
# B             0.0527   0.0500 0.0544  -0.0045          0.0572  0.0307 0.0835 500
# g             3.6837   3.9472 3.7726   0.1746          3.5090  1.7867 4.7924 500
# gp            0.2548   0.2537 0.2555  -0.0018          0.2566  0.1805 0.3342 500
#   AUC apparent (Dxy): (0.9366+1)/2 = 0.9683; AUC corrected: (0.9351+1)/2 = 0.9676

# Optimism is negligible (Dxy optimism = 0.0015) — the penalized additive model is not overfit.
# Slope corrected = 0.9796 — excellent; penalty shrinkage nearly eliminates overconfidence.
# Emax corrected = 0.106 — maximum calibration error; borderline acceptable (ideal < 0.10).
# Brier score = 0.0527 — good for a 26/131 imbalanced outcome (corrected 0.0572).
# Mean absolute error = 0.023 — predicted probabilities are off by 2.3 percentage points on average.
# 0.9 quantile of absolute error = 0.075 — the worst 10% of predictions off by up to 7.5 pp.
# The penalized coefficients (penalty=0.1) are slightly shrunk vs the unpenalized logistf:
# log_NBL1: coef = −10.64, SE = 2.06, p < 0.0001
# log_Sig9:  coef = +4.09, SE = 1.18, p = 0.0005

# ── Calibration curve ─────────────────────────────────────────────────────
set.seed(123)
cal <- calibrate(fit_final, method = "boot", B = 500)
plot(cal,
     xlab = "Predicted probability (PCS+)",
     ylab = "Observed probability (PCS+)",
     subtitles = FALSE)
abline(0, 1, lty = 2)

# n=157   Mean absolute error=0.023   Mean squared error=0.00254
# 0.9 Quantile of absolute error=0.075



################################################################################
##  LONGITUDINAL STRUCTURE: 3-option diagnostic model comparison             ##
##                                                                           ##
##  The derivation cohort contains paired measurements for most PCS+         ##
##  patients (T1 ≤ 6 months and T2 6-18 months post-infection from the       ##
##  same individual). The df above mixes T1 and T2, violating the           ##
##  independence assumption of logistic regression. Three corrected          ##
##  approaches are compared here:                                            ##
##                                                                           ##
##  A) T1 + controls only  — first clinical presentation; most natural      ##
##     for a diagnostic test. N = 105 (79 PCS+ + 26 controls).              ##
##  B) T1 + T2 with patient random effect (glmmTMB) — uses all data;        ##
##     no Firth penalty but near-separation is less severe with more N.      ##
##  C) One row per patient (T1 preferred; average a/b replicates) —         ##
##     conservative; N = 143 (117 PCS+ + 26 controls).                      ##
##                                                                           ##
##  The original df (options B equivalent without random effect) gives       ##
##  N = 157 (131 PCS+ + 26 controls) and is kept for downstream scripts.    ##
################################################################################

suppressPackageStartupMessages({
  library(logistf); library(pROC); library(dplyr); library(ggplot2)
})

# Helper: strip a/b replicate suffix to get base patient ID
base_id <- function(x) gsub("[ab]$", "", as.character(x))

# ── Option A: T1 + controls only ─────────────────────────────────────────────
df_A <- tab %>%
  filter(PCSinTime %in% c(0, 1)) %>%
  transmute(
    patient  = sample,
    PCS      = as.numeric(PCS),
    NBL1     = as.numeric(NBL.1),
    Sig9     = as.numeric(Siglec.9)
  ) %>%
  mutate(log_NBL1 = log(NBL1), log_Sig9 = log(Sig9)) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9))
cat("Option A (T1+controls): N =", nrow(df_A), " PCS+ =", sum(df_A$PCS == 1), "\n")

fit_A <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df_A)
auc_A <- as.numeric(auc(roc(df_A$PCS, fit_A$predict, quiet = TRUE)))
boot_A <- bootstrap_auc_firth(PCS ~ log_NBL1 + log_Sig9, data = df_A, B = 500, seed = 42)
cat("  AUC (apparent):", round(auc_A, 4),
    " corrected:", round(boot_A$auc_optimism_corrected, 4), "\n")

# ── Option B: T1 + T2 with patient random effect (glmmTMB) ───────────────────
suppressPackageStartupMessages(library(glmmTMB))
df_B <- tab %>%
  transmute(
    patient  = base_id(sample),
    PCSinTime = as.numeric(PCSinTime),
    PCS      = as.numeric(PCS),
    NBL1     = as.numeric(NBL.1),
    Sig9     = as.numeric(Siglec.9)
  ) %>%
  mutate(log_NBL1 = log(NBL1), log_Sig9 = log(Sig9)) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9))
cat("Option B (T1+T2 mixed): N =", nrow(df_B),
    " unique patients =", length(unique(df_B$patient)), "\n")

fit_B <- glmmTMB(PCS ~ log_NBL1 + log_Sig9 + (1 | patient),
                 data = df_B, family = binomial)
prob_B <- predict(fit_B, type = "response")
auc_B  <- as.numeric(auc(roc(df_B$PCS, prob_B, quiet = TRUE)))
cat("  AUC (mixed-effects, marginal):", round(auc_B, 4), "\n")
# AUC (mixed-effects, marginal): 1.0000
# AUC = 1 signals near-perfect separation pushed into the random effect.
# Fixed-effect coefficients are inflated (~900 intercept, -132 NBL1, +62 Sig9)
# because the patient random effect absorbs residual variation — the model
# cannot be used for prediction on new patients and no bootstrap correction is possible.
cat("  Fixed-effect coefficients:\n")
print(summary(fit_B)$coefficients$cond[, 1:2])
#               Estimate  Std. Error
# (Intercept)  901.86     495.19      (inflated — separation pushed into RE)
# log_NBL1    -132.17      72.75
# log_Sig9      62.21      34.24

# ── Option C: One per patient (T1 preferred; average a/b replicates) ─────────
df_C <- tab %>%
  transmute(
    patient   = base_id(sample),
    PCSinTime = as.numeric(PCSinTime),
    PCS       = as.numeric(PCS),
    NBL1      = as.numeric(NBL.1),
    Sig9      = as.numeric(Siglec.9)
  ) %>%
  mutate(log_NBL1 = log(NBL1), log_Sig9 = log(Sig9)) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9)) %>%
  group_by(patient, PCSinTime) %>%
  summarise(across(c(PCS, log_NBL1, log_Sig9), mean), .groups = "drop") %>%
  arrange(patient, PCSinTime) %>%
  group_by(patient) %>% slice(1) %>% ungroup()
cat("Option C (one per patient): N =", nrow(df_C), " PCS+ =", sum(df_C$PCS == 1), "\n")

fit_C <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df_C)
auc_C <- as.numeric(auc(roc(df_C$PCS, fit_C$predict, quiet = TRUE)))
boot_C <- bootstrap_auc_firth(PCS ~ log_NBL1 + log_Sig9, data = df_C, B = 500, seed = 42)
cat("  AUC (apparent):", round(auc_C, 4),
    " corrected:", round(boot_C$auc_optimism_corrected, 4), "\n")

# ── Summary comparison table ──────────────────────────────────────────────────
model_comp <- data.frame(
  Option      = c("Original (T1+T2, no RE)", "A: T1+controls", "B: T1+T2 mixed-effects", "C: one-per-patient"),
  N           = c(nrow(df),  nrow(df_A), nrow(df_B), nrow(df_C)),
  N_PCS_pos   = c(sum(df$PCS == 1), sum(df_A$PCS == 1), sum(df_B$PCS == 1), sum(df_C$PCS == 1)),
  AUC_apparent= round(c(auc_apparent, auc_A, auc_B, auc_C), 4),
  AUC_corrected = round(c(boot_res$auc_optimism_corrected, boot_A$auc_optimism_corrected, NA, boot_C$auc_optimism_corrected), 4)
)
print(model_comp)
#                    Option   N N_PCS_pos AUC_apparent AUC_corrected
# 1 Original (T1+T2, no RE) 157       131       0.9680        0.9685
# 2          A: T1+controls 105        79       0.9771        0.9806
# 3  B: T1+T2 mixed-effects 157       131       1.0000            NA
# 4      C: one-per-patient 143       117       0.9688        0.9689
# All three corrected strategies give consistent corrected AUC (0.969–0.981).
# Option B (glmmTMB) gives AUC=1 due to separation pushed into the random intercept — unusable.
# Option A (T1+controls, N=105) is the primary diagnostic model used in scripts 04-06.

# ── Coefficient comparison plot ───────────────────────────────────────────────
coef_orig <- data.frame(
  term   = c("log_NBL1", "log_Sig9"),
  est    = fit_add$coefficients[c("log_NBL1","log_Sig9")],
  lo     = fit_add$ci.lower[c("log_NBL1","log_Sig9")],
  hi     = fit_add$ci.upper[c("log_NBL1","log_Sig9")],
  option = "Original"
)
coef_A <- data.frame(
  term   = c("log_NBL1", "log_Sig9"),
  est    = fit_A$coefficients[c("log_NBL1","log_Sig9")],
  lo     = fit_A$ci.lower[c("log_NBL1","log_Sig9")],
  hi     = fit_A$ci.upper[c("log_NBL1","log_Sig9")],
  option = "A: T1+controls"
)
coef_C <- data.frame(
  term   = c("log_NBL1", "log_Sig9"),
  est    = fit_C$coefficients[c("log_NBL1","log_Sig9")],
  lo     = fit_C$ci.lower[c("log_NBL1","log_Sig9")],
  hi     = fit_C$ci.upper[c("log_NBL1","log_Sig9")],
  option = "C: one-per-patient"
)
coef_all <- rbind(coef_orig, coef_A, coef_C)

p_coef_compare <- ggplot(coef_all, aes(x = est, xmin = lo, xmax = hi,
                                        y = option, colour = option)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(height = 0.2) +
  geom_point(size = 3) +
  facet_wrap(~term, scales = "free_x") +
  labs(x = "Coefficient (log-OR)", y = NULL, colour = NULL,
       title = "Firth coefficient stability across sample-selection strategies") +
  theme_classic() +
  theme(legend.position = "bottom")
print(p_coef_compare)
ggsave("figures/Firth_model_option_comparison_coefficients.pdf", p_coef_compare,
       width = 9, height = 4)

# ── Bootstrap AUC distributions: A vs C ──────────────────────────────────────
boot_df <- rbind(
  data.frame(option = "Original (T1+T2)", auc = boot_res$boot_aucs),
  data.frame(option = "A: T1+controls",   auc = boot_A$boot_aucs),
  data.frame(option = "C: one-per-patient", auc = boot_C$boot_aucs)
)
p_boot <- ggplot(boot_df, aes(x = auc, fill = option)) +
  geom_density(alpha = 0.5) +
  geom_vline(data = model_comp[model_comp$Option != "B: T1+T2 mixed-effects", ],
             aes(xintercept = AUC_apparent, colour = Option), linetype = "dashed") +
  labs(x = "Bootstrap AUC", y = "Density", fill = NULL, colour = "Apparent AUC",
       title = "Bootstrap AUC distribution by sample-selection strategy") +
  theme_classic() + theme(legend.position = "bottom")
print(p_boot)
ggsave("figures/Firth_model_option_comparison_bootstrap_AUC.pdf", p_boot,
       width = 8, height = 4)

############# PLOT #############
library(ggplot2)
library(logistf)
library(dplyr)

# ── 1. Fit Firth additive model ───────────────────────────────────────────
fit_firth <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df)

# extract coefficients
b0 <- fit_firth$coefficients["(Intercept)"]
b1 <- fit_firth$coefficients["log_NBL1"]
b2 <- fit_firth$coefficients["log_Sig9"]

cat("Intercept:", round(b0, 3), "\n") # 69.398 
cat("log_NBL1: ", round(b1, 3), "\n") # -10.225
cat("log_Sig9: ", round(b2, 3), "\n") # 3.85

# ── 2. Add predicted probabilities to data ───────────────────────────────
df$prob <- fit_firth$predict
df$PCS_label <- factor(df$PCS, levels = c(0, 1),
                       labels = c("Healthy (PCS−)", "Long COVID (PCS+)"))

# ── 3. Build probability contour grid ────────────────────────────────────
# grid spanning the data range
x_range <- range(df$log_NBL1, na.rm = TRUE)
y_range <- range(df$log_Sig9,  na.rm = TRUE)

grid <- expand.grid(
  log_NBL1 = seq(x_range[1] - 0.1, x_range[2] + 0.1, length.out = 300),
  log_Sig9  = seq(y_range[1] - 0.1, y_range[2] + 0.1, length.out = 300)
)
lp_grid    <- b0 + b1 * grid$log_NBL1 + b2 * grid$log_Sig9
grid$prob  <- 1 / (1 + exp(-lp_grid))

# ── 4. Decision boundary line (prob = 0.5, i.e. lp = 0) ─────────────────
# Solve: b0 + b1*x + b2*y = 0  →  y = -(b0 + b1*x) / b2
x_seq    <- seq(x_range[1] - 0.1, x_range[2] + 0.1, length.out = 200)
y_bound  <- -(b0 + b1 * x_seq) / b2
boundary <- data.frame(log_NBL1 = x_seq, log_Sig9 = y_bound) %>%
  filter(log_Sig9 >= y_range[1] - 0.1,
         log_Sig9 <= y_range[2] + 0.1)

# ── 5. Probability contour lines (matching original style) ───────────────
probs_to_show <- c(0.10, 0.20, 0.30, 0.40, 0.50,
                   0.60, 0.70, 0.80, 0.90, 0.95)

contour_lines <- lapply(probs_to_show, function(p) {
  lp_target <- log(p / (1 - p))   # logit(p)
  # y = (lp_target - b0 - b1*x) / b2
  y_vals <- (lp_target - b0 - b1 * x_seq) / b2
  data.frame(
    log_NBL1 = x_seq,
    log_Sig9  = y_vals,
    prob_level = p
  ) %>%
    filter(log_Sig9 >= y_range[1] - 0.1,
           log_Sig9 <= y_range[2] + 0.1)
})
contour_df <- bind_rows(contour_lines)

# ── 6. Plot ───────────────────────────────────────────────────────────────
p <- ggplot() +
  
  # probability contour lines (red, like original)
  geom_line(data = contour_df,
            aes(x = log_NBL1, y = log_Sig9, group = prob_level),
            colour = "red", linewidth = 0.6, alpha = 0.8) +
  
  # decision boundary (prob = 0.5) — thicker
  geom_line(data = boundary,
            aes(x = log_NBL1, y = log_Sig9),
            colour = "red", linewidth = 1.5) +
  
  # patient points coloured by predicted probability
  geom_point(data = df,
             aes(x = log_NBL1, y = log_Sig9, fill = prob),
             shape = 21, size = 2.8, colour = "grey30", stroke = 0.3,
             alpha = 0.85) +
  
  # shape distinguishes PCS status (optional — add if you want)
  # aes(shape = PCS_label) +
  
  scale_fill_viridis_c(
    name   = "P(PCS+)",
    limits = c(0, 1),
    breaks = c(0.25, 0.50, 0.75, 1.00),
    option = "viridis",
    direction = -1    # yellow = high prob, purple = low (matches original)
  ) +
  
  labs(
    title    = "Decision boundary — Firth additive model\nPCS ~ log(NBL-1) + log(Siglec-9)",
    subtitle = paste0("Threshold = 0.50 (red line)  |  AUC = 0.968  |  Sens = 0.947  |  Spec = 0.923"),
    x        = "log(NBL-1)",
    y        = "log(Siglec-9)"
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "right",
    plot.title       = element_text(face = "bold")
  )

print(p)

# ── 7. Save ───────────────────────────────────────────────────────────────
ggsave("figures/NBL1_Siglec9_Firth_additive.tiff",
       plot   = p,
       width  = 8, height = 5.5,
       dpi    = 300,
       device = "tiff",
       compression = "lzw")

ggsave("figures/NBL1_Siglec9_Firth_additive.pdf",
       plot  = p,
       width = 8, height = 5.5)

####################################################
####### ?? Would Serglycin improve the model?? ############
library(dplyr)
library(ggplot2)

# ── 1. Define uncertainty zone ────────────────────────────────────────────
# "uncertain" = predicted probability between 0.35 and 0.65
df$prob      <- fit_firth$predict
df$zone      <- case_when(
  df$prob < 0.35  ~ "Confident healthy",
  df$prob > 0.65  ~ "Confident PCS+",
  TRUE            ~ "Uncertain (teal zone)"
)

table(df$zone)   # how many patients fall in each zone?

# ── 2. Add Serglycin (merge back from original table if needed) ───────────
# if df does not already have Serglycin, add it
df$log_Serg <- log(as.numeric(tab$Serglycin)[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])])

# Confident healthy        Confident PCS+ Uncertain (teal zone) 
# 19                   131                     7 

# ── 3. Compare Serglycin across zones ─────────────────────────────────────
# Summary stats
df %>%
  filter(!is.na(log_Serg)) %>%
  group_by(zone) %>%
  summarise(
    n       = n(),
    median  = round(median(log_Serg), 3),
    mean    = round(mean(log_Serg),   3),
    sd      = round(sd(log_Serg),     3),
    min     = round(min(log_Serg),    3),
    max     = round(max(log_Serg),    3)
  )

# zone                      n median  mean    sd    min   max
# <chr>                 <int>  <dbl> <dbl> <dbl>  <dbl> <dbl>
#  1 Confident PCS+          131  0.305 0.288 0.108 -0.261 0.506
# 2 Confident healthy        19  0.113 0.108 0.149 -0.288 0.281
# 3 Uncertain (teal zone)     7  0.131 0.137 0.164 -0.163 0.38 

# ── 4. Statistical test: is Serglycin different in uncertain zone? ─────────
# Kruskal-Wallis across all three zones
kruskal.test(log_Serg ~ zone, data = df)
# Kruskal-Wallis chi-squared = 33.246, df = 2, p-value = 6.035e-08

# Wilcoxon: uncertain vs confident PCS+
wilcox.test(
  df$log_Serg[df$zone == "Uncertain (teal zone)"],
  df$log_Serg[df$zone == "Confident PCS+"],
  exact = FALSE
)

# W = 183.5, p-value = 0.007731
# alternative hypothesis: true location shift is not equal to 0

# Wilcoxon: uncertain vs confident healthy
wilcox.test(
  df$log_Serg[df$zone == "Uncertain (teal zone)"],
  df$log_Serg[df$zone == "Confident healthy"],
  exact = FALSE
)

# W = 73, p-value = 0.7285
# alternative hypothesis: true location shift is not equal to 0

# ── 5. Plot ───────────────────────────────────────────────────────────────
ggplot(df %>% filter(!is.na(log_Serg)),
       aes(x = zone, y = log_Serg, fill = zone)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  scale_fill_manual(values = c(
    "Confident healthy"    = "#440154",   # purple
    "Uncertain (teal zone)"= "#21918c",   # teal
    "Confident PCS+"       = "#fde725"    # yellow
  )) +
  labs(
    title = "Serglycin levels by model confidence zone",
    subtitle = "Does Serglycin resolve uncertainty where NBL-1 and Siglec-9 are ambiguous?",
    x     = NULL,
    y     = "log(Serglycin)"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none")

####
# ground truth diagnosis
table(df$zone, df$PCS)

# time category for the uncertain PCS+ patients
uncertain_idx <- which(df$zone == "Uncertain (teal zone)" & df$PCS == 1)
table(tab$PCSinTime[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][uncertain_idx])

#### 
missed_pcs <- which(df$zone == "Confident healthy" & df$PCS == 1)
# Serglycin
cat("Serglycin of missed PCS+ patients:\n")
print(df$log_Serg[missed_pcs])
# 0.280657458  0.207014169 -0.008032172  0.260824618
# Three of the four missed PCS+ have near-normal Serglycin (0.207, -0.008, 0.261)
# vs confident PCS+ median 0.305. Patient 3 (-0.008) is at the low end of the healthy range.
cat("Time category:\n")
print(tab$PCSinTime[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][missed_pcs])
# 1 2 2 2  — three of four are T2 (late, 6-18 months) = recovery trajectory
cat("Severity:\n")
print(tab$Score[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][missed_pcs])
# NA  0  0 NA  — the two with Score=0 are very low severity; Score=NA for the other two

### 
false_pos <- which(df$zone == "Confident PCS+" & df$PCS == 0)
cat("Serglycin of false positives:\n")
print(df$log_Serg[false_pos])
# 0.1906204  0.1988509  0.2623643  0.2390169 -0.0618754  (5 false positives)
# All below confident PCS+ median (0.305); one at -0.062 is in the healthy range.
cat("Time (should all be T0 = healthy):\n")
print(tab$PCSinTime[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][false_pos])
# 0 0 0 0 0  — confirmed controls (PCSinTime=0)
cat("Severity:\n")
print(tab$Score[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][false_pos])
# NA NA NA NA NA  — controls have no severity score; they are healthy by design

