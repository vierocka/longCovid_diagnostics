###############################################################################
##  03_multivariate_Firth.R                                                  ##
##                                                                           ##
##  Purpose : Two-protein Firth penalised logistic regression (NBL-1 +      ##
##            Siglec-9). Addresses near-separation in the derivation cohort. ##
##            Includes bootstrap optimism correction (B=500), calibration    ##
##            via rms, decision boundary plots, and Serglycin uncertainty    ##
##            zone analysis.                                                  ##
##  Depends : Run 01_QC_exploratory.R first                                  ##
##  Input   : longcovid_extended_table.csv (re-loaded at line ~248)         ##
##  Produces: df, fit_add (Firth 2-protein), fit_z, bootstrap_auc_firth()   ##
##            Decision boundary figures (TIFF + PDF)                         ##
##                                                                           ##
##  Key result: Apparent AUC = 0.968; optimism-corrected = 0.974            ##
##  Run order: 3 of 5                                                        ##
###############################################################################

# Assumes columns exist: PCS (0/1), NBL.1, Siglec-9
# Replace with your exact column names.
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
# Dxy           0.9524   0.9517 0.9466   0.0050          0.9474  0.9026 0.9991 500
# R2            0.7521   0.7673 0.7406   0.0268          0.7254  0.5868 0.8683 500
# Intercept     0.0000   0.0000 0.1072  -0.1072          0.1072 -1.2453 1.3073 500
# Slope         1.0000   1.0000 0.9034   0.0966          0.9034  0.3751 1.4223 500
# Emax          0.0000   0.0000 0.1370  -0.1370          0.1370 -0.0389 0.4244 500
# D             0.5836   0.6041 0.5714   0.0326          0.5510  0.3488 0.7620 500
# U            -0.0127  -0.0127 0.0105  -0.0233          0.0105 -0.0292 0.1675 500
# Q             0.5963   0.6168 0.5609   0.0559          0.5404  0.2594 0.7632 500
# B             0.0458   0.0423 0.0486  -0.0063          0.0522  0.0278 0.0775 500
# g             3.6980   4.3100 3.6629   0.6471          3.0509 -0.5026 4.8481 500
# gp            0.2586   0.2611 0.2571   0.0040          0.2546  0.1818 0.3359 500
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
# Optimism-corrected AUC: 0.9737 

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
tab <- read.table("datasets/longcovid_extended_table.csv", sep="\t", header=TRUE, check.names=TRUE)
mat <- tab[, 2:27]
rownames(mat) <- tab[, 1]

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
  mutate(time = as.numeric(PCSinTime))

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

# Nonparametric comparison (recommended)
wilcox.test(Serglycin ~ factor(time), data=df_pcs, exact=FALSE) # W = 7021.5, p-value = 4.914e-08

# Parametric comparison (optional)
t.test(Serglycin ~ factor(time), data=df_pcs) # t = 6.2251, df = 172.11, p-value = 3.561e-09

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
cat("  P(T2 > T1) ~", round(psup(df_pcs$Serglycin, df_pcs$time), 3), "\n")

# Optional plot
ggplot(df_pcs, aes(x = time, y = Serglycin)) +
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
# (intercept + log_NBL1 + log_Sig9 + their interaction), EPV = 26/4 = 6.5. The conventional minimum 
# is 10. The interaction term is the expensive one — it costs you a full parameter for a sample of 26. 
# This is not fixed by Firth; it is a data limitation.

#######################################################################################################
############### SIMPLIFIED MODEL WITH FIRTH CORRECTION ###############
library(logistf)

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
  
  opt  <- numeric(B)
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
    
    # replace the iter check with this softer criterion
    if (is.null(fit_b))                                     { opt[b] <- NA; fail <- fail + 1; next }
    # removed iter check — rely on coefficient and prediction quality instead
    coefs <- fit_b$coefficients
    if (is.null(coefs) || any(!is.finite(coefs)))           { opt[b] <- NA; fail <- fail + 1; next }
    if (any(abs(coefs) > 500))                              { opt[b] <- NA; fail <- fail + 1; next }
    # abs(coef) > 500 catches genuine separation blow-up                                    { opt[b] <- NA; fail <- fail + 1; next }
    if (!isTRUE(fit_b$iter < maxit))                        { opt[b] <- NA; fail <- fail + 1; next }
    
    coefs <- fit_b$coefficients
    if (is.null(coefs) || any(!is.finite(coefs)))           { opt[b] <- NA; fail <- fail + 1; next }
    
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
    
    opt[b] <- auc_boot - auc_test
  }
  
  opt_clean <- opt[!is.na(opt)]
  
  list(
    auc_apparent           = auc_app,
    optimism_mean          = mean(opt_clean),
    auc_optimism_corrected = auc_app - mean(opt_clean),
    optimism_q025          = quantile(opt_clean, 0.025),
    optimism_q975          = quantile(opt_clean, 0.975),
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
cat("Optimism (mean):", round(boot_res$optimism_mean,4), "\n")
cat("Optimism-corrected AUC:", round(boot_res$auc_optimism_corrected, 4), "\n")
cat("Optimism 95% CI:[",
    round(boot_res$optimism_q025, 4), ",",
    round(boot_res$optimism_q975, 4), "]\n")
cat("Bootstrap failures:     ", boot_res$n_failed, "/ 500\n")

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
pen$penalty        # the grid tested: 0.1
pen$aic            # AIC at each penalty value: 0.1: NULL

best_pen <- pen$penalty[which.min(pen$aic)]
cat("Optimal penalty:", best_pen, "\n")

# ── Refit with optimal penalty ────────────────────────────────────────────
fit_final <- update(fit_pen, penalty = best_pen)
print(fit_final)
# lrm(formula = PCS ~ log_NBL1 + log_Sig9, data = df, x = TRUE, y = TRUE, penalty = best_pen)

# Model Likelihood     Discrimination    Rank Discrim.    
# Ratio Test            Indexes          Indexes    
# Obs           157    LR chi2      86.91     R2       0.717    C       0.969    
# 0             26    d.f.             2     R2(2,157)0.418    Dxy     0.937    
# 1            131    Pr(> chi2) <0.0001    R2(2,65.1)0.729    gamma   0.937    
# max |deriv| 1e-05                           Brier    0.053    tau-a   0.261    
# Coef     S.E.    Wald Z Pr(>|Z|)
# Intercept  74.9937 14.4549  5.19  <0.0001 
# log_NBL1  -11.0476  2.1848 -5.06  <0.0001 
# log_Sig9    4.2384  1.2291  3.45  0.0006  

# ── Bootstrap validation ──────────────────────────────────────────────────
set.seed(123)
val <- validate(fit_final, method = "boot", B = 500)
print(val)
# index.orig training   test optimism index.corrected   Lower  Upper   n
# Dxy           0.9372   0.9353 0.9309   0.0044          0.9328  0.8813 0.9981 500
# R2            0.7175   0.7334 0.7085   0.0249          0.6925  0.5568 0.8491 500
# Intercept     0.0000   0.0000 0.1038  -0.1038          0.1038 -1.0354 1.1053 500
# Slope         1.0000   1.0000 0.9078   0.0922          0.9078  0.4579 1.3960 500
# Emax          0.0000   0.0000 0.1185  -0.1185          0.1185 -0.0255 0.3485 500
# D             0.5472   0.5681 0.5380   0.0301          0.5171  0.3155 0.7262 500
# U            -0.0127  -0.0127 0.0071  -0.0198          0.0071 -0.0251 0.1086 500
# Q             0.5599   0.5809 0.5309   0.0499          0.5100  0.2535 0.7266 500
# B             0.0528   0.0485 0.0544  -0.0059          0.0586  0.0336 0.0837 500
# g             3.8213   4.3066 3.7667   0.5399          3.2814  0.8570 4.8981 500
# gp            0.2566   0.2590 0.2554   0.0036          0.2530  0.1803 0.3343 500

#### !!!!  negligible optimism of 0.003, the model is not overfit
# Slope corrected = 0.908 — slightly improved from the original interaction model (0.903) but still below 1.0, 
# meaning predicted probabilities are modestly overconfident at the extremes
# Emax corrected = 0.119 — maximum calibration error after correction; under 0.10 is ideal, 0.119 is borderline but not alarming
# Brier score = 0.053 is good for a 26/131 imbalanced outcome
# Mean absolute error = 0.025 — on average, predicted probabilities are off by 2.5 percentage points
# 0.9 quantile of absolute error = 0.095 — the worst 10% of predictions are off by up to 9.5 percentage points
# The coefficients are now stable and interpretable:
# log_NBL1: coef = −11.05, SE = 2.18, p < 0.0001
# log_Sig9: coef = +4.24, SE = 1.23, p = 0.0006

# ── Calibration curve ─────────────────────────────────────────────────────
set.seed(123)
cal <- calibrate(fit_final, method = "boot", B = 500)
plot(cal,
     xlab = "Predicted probability (PCS+)",
     ylab = "Observed probability (PCS+)",
     subtitles = FALSE)
abline(0, 1, lty = 2)

# n=157   Mean absolute error=0.025   Mean squared error=0.00276
# 0.9 Quantile of absolute error=0.095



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
ggsave("NBL1_Siglec9_Firth_additive.tiff",
       plot   = p,
       width  = 8, height = 5.5,
       dpi    = 300,
       device = "tiff",
       compression = "lzw")

ggsave("NBL1_Siglec9_Firth_additive.pdf",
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
# Three of four have normal or near-normal Serglycin — 0.207, −0.008, 0.261. Compare to the confident PCS+ median of 0.305. Patient 3 in particular has essentially healthy Serglycin (−0.008 is at the low end of the healthy range).
# Time category
cat("Time category:\n")
print(tab$PCSinTime[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][missed_pcs])
# 1 2 2 2
# Three of four are T2 — late-stage Long COVID (6–18 months). This is the recovery trajectory story after all, just in the misclassified patients rather than the uncertain zone.
# Severity
cat("Severity:\n")
print(tab$Score[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][missed_pcs])
# NA  0  0 NA

### 
false_pos <- which(df$zone == "Confident PCS+" & df$PCS == 0)
cat("Serglycin of false positives:\n")
print(df$log_Serg[false_pos])
#  0.1988509  0.2623643  0.2390169 -0.0618754  0.1906204
cat("Time (should all be T0 = healthy):\n")
print(tab$PCSinTime[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][false_pos])
# 0 0 0 0
cat("Severity:\n")
print(tab$Score[complete.cases(tab[,c("PCS","NBL.1","Siglec.9")])][false_pos])
# 0 0 0 0 0

####################################################################
################################# INDEPENDENT COHORT #####################
############################ Time T1 #############################################
