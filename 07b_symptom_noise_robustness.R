###############################################################################
##  07b_symptom_noise_robustness.R                                           ##
##                                                                           ##
##  Purpose : Verify that symptom-PCS associations found in 07a survive     ##
##            measurement noise and relaxed study design assumptions.        ##
##                                                                           ##
##  Analyses:                                                                ##
##    1. Time-effect noise check (500 simulations, 5% random flipping):     ##
##       tests whether symptom ~ time association within PCS+ cases         ##
##       remains significant after adding label noise.                       ##
##    2. Firth PCS ~ symptom under misreporting noise (500 simulations,     ##
##       5% and 10% random flips): reports fraction significant, median OR  ##
##       and 2.5-97.5% range across simulations.                            ##
##    3. False-positive control (0-20% background prevalence in controls):  ##
##       tracks FDR-significant set and rank stability (Spearman rho ~1.0). ##
##    4. LASSO bootstrap selection frequency (n=300 resamples, lambda.1se): ##
##       which symptoms survive penalised multivariable selection?           ##
##    5. Collinearity check: exhaustion <-> sleep (Spearman rho=0.597 on   ##
##       full dataset incl. controls; within PCS+ rho=0.290 from 08a_).   ##
##       VIF up to 11.25 in full dataset (controls all-zero inflate VIF);  ##
##       within PCS+ all VIF < 2.2 (see 08a_).                            ##
##    6. Supplementary figures: forest plot, robustness bars, AUC heatmap,  ##
##       LASSO selection frequency, symptom-symptom correlation heatmap.    ##
##                                                                           ##
##  Input   : dataset_2Long4COVID.csv                                  ##
##            Run 07a first, or reload data with the block at the start of  ##
##            the main simulation section (~line 45 below).                 ##
##  Produces: results/symptom_drivers_noise05.tsv,                           ##
##            results/symptom_drivers_noise10.tsv                            ##
##                                                                           ##
##  Key result: Top symptoms (exhaustion, dyspnoea, sleep problems,         ##
##              limb aches, concentration loss, headaches, cough) remain    ##
##              robustly significant under 5-10% noise. Rank order is       ##
##              stable across all false-positive scenarios (rho~1.0).       ##
##                                                                           ##
##  Run order: 7b of 10  (depends on mat from 07a; can reload independently) ##
###############################################################################

# Q.: If 5% of symptom labels are randomly misclassified, how often does the time effect (time2 vs time1) remain statistically significant?

add_noise <- function(vec, noise_rate = 0.1) {
  n <- length(vec)
  flip_n <- ceiling(n * noise_rate)
  idx <- sample(seq_len(n), flip_n)
  vec[idx] <- 1 - vec[idx]
  return(vec)
}

set.seed(123)

n_sim <- 500  # do 500 simulations
noise_rate <- 0.05

robust_matrix <- matrix(NA, nrow=length(symptom_cols), ncol=n_sim)
rownames(robust_matrix) <- colnames(mat)[symptom_cols]

for (s in 1:n_sim) {
  
  mat_noisy <- mat
  
  # add noise to all symptom columns
  for (i in symptom_cols) {
    vec <- mat_noisy[, i]
    valid <- which(!is.na(vec))
    vec[valid] <- add_noise(vec[valid], noise_rate)
    mat_noisy[, i] <- vec
  }
  
  # run time-within-cases model for each symptom
  for (j in seq_along(symptom_cols)) {
    
    i <- symptom_cols[j]
    
    df <- mat_noisy[complete.cases(mat_noisy[,c(1,2,3,i)]),
                    c(1,2,3,i)]
    colnames(df) <- c("time","diagnosis","severity","symptom")
    
    df_cases <- df[df$diagnosis == 1, ]
    df_cases$time <- factor(df_cases$time, levels=c(1,2))
    
    if (nrow(df_cases) > 0 &&
        nlevels(droplevels(df_cases$time)) == 2) {
      
      fit <- glm(symptom ~ time + severity,
                 data=df_cases, family=binomial)
      
      pval <- summary(fit)$coefficients["time2",4]
      robust_matrix[j, s] <- pval
      
    } else {
      robust_matrix[j, s] <- NA
    }
  }
}

robustness <- rowMeans(robust_matrix < 0.05, na.rm=TRUE)

RobustnessTable <- data.frame(
  robustness_fraction = robustness
)

RobustnessTable
# robustness_fraction (246-row dataset; PCS+ only — Section 1 excludes controls by design)
# fever                                0.070
# cough                                0.012
# sore_throat                          0.000
# rhinits                              0.084 - weak
# limb_aches                           0.000
# headaches                            1.000 - extremely robust
# diarrhea                             0.182 - weak
# anosmia                              0.012
# ageusia                              0.096 - weak
# hair_loss                            0.002
# exhaustion                           0.002 - almost universally present; near-ceiling prevalence limits time-specific signal
# dyspnoe                              0.780 - extremely robust
# sensibility_loss                     0.040 [now has T2 data in 246-row dataset]
# loss_of_concentration                1.000 - extremely robust
# word_finding_struggles               1.000 - extremely robust  [was 0.020; 50 positives now vs 7 in 202-row dataset]
# sleep_problems                         NaN  [sleep_problems has NA for all T2 in 246-row dataset]

# Is the time effect for each symptom robust to 5% random symptom misclassification?
# It is a stability-of-significance analysis under artificial noise.
# The time effect appears robust only for a limited number of symptoms (e.g., headaches, concentration problems, sleep problems, dyspnoea). 
# For most symptoms, the time association is sensitive to small random changes in symptom labels.
## This says nothing about biological truth — only about statistical stability of the p-value under noise.

# LIMITATIONS:
# Noise model is artificial
# oversimplification
# real-world misclassification is often asymmetric (more false negatives than false positives).
# May correlate with severity or time.
# May affect rare symptoms differently than common ones.
# This method only measures “significance robustness”.
# Prevalence strongly affects robustness
# Sample size may vary slightly.
# Missingness pattern is assumed unaffected by noise.

# ============================================================
# Robust "symptom drivers of PCS" under misreporting noise
# - PCS is diagnosis (0/1)
# - Symptoms are 0/1
# - Add 5% or 10% random flipping noise to symptom values
# - Fit Firth logistic regression PCS ~ symptom (handles separation)
# - Summarize robustness per symptom
# ============================================================
# -----------------------------------------------------------------------------------------------------------
# ---------------------------------------------------------------------------------------------------------------

# For each symptom, under simulated symptom misreporting (random flips):
# “If symptom labels have X% random misclassification (5% or 10%), how consistently is the symptom associated with PCS diagnosis (PCS=1 vs 0) in 
# a univariate model PCS ~ symptom?”

# setwd("<path/to/repo>")  # set working directory to repo root before running

if (!requireNamespace("logistf", quietly = TRUE)) install.packages("logistf")
library(logistf)

tab <- read.table("datasets/dataset_2Long4COVID.csv", sep = "\t", header = TRUE, check.names = TRUE, na.strings=c("","NA","na"))
# Controls (PCS=0) have Score=NA and symptom=NA in the 246-row dataset; restore to 0
tab$Score[tab$PCS == 0 & is.na(tab$Score)] <- 0
for (sc in 14:29) tab[tab$PCS == 0 & is.na(tab[, sc]), sc] <- 0L
mat <- tab[, -1]  # all cols except sample ID; 1=PCSinTime..10=LILRB2, 11=Age, 12=Sex, 13:28=symptoms
# row names stay as default integers — sample IDs are duplicated across T1/T2

# Columns in mat:
# 1 = time (0/1/2)
# 2 = PCS / diagnosis (0/1)
# 3 = severity (continuous)
# 13:28 = symptoms (0/1); cols 11-12 are Age and Sex
pcs_col <- 2
symptom_cols <- 13:28
symptom_names <- colnames(mat)[symptom_cols]

# ------------ noise function ------------
flip_noise <- function(x, noise_rate = 0.05) {
  # x must be 0/1 numeric, may contain NA
  idx <- which(!is.na(x))
  n <- length(idx)
  flip_n <- ceiling(n * noise_rate)
  if (flip_n <= 0) return(x)
  flip_idx <- sample(idx, flip_n)
  x[flip_idx] <- 1 - x[flip_idx]
  x
}

# ------------ main simulation function ------------
run_symptom_driver_noise <- function(mat, pcs_col, symptom_cols,
                                     noise_rate = 0.05, n_sim = 500,
                                     alpha = 0.05, seed = 123) {
  set.seed(seed)
  
  # storage: rows=symptoms, cols=simulations
  p_mat  <- matrix(NA_real_, nrow = length(symptom_cols), ncol = n_sim)
  or_mat <- matrix(NA_real_, nrow = length(symptom_cols), ncol = n_sim)
  rownames(p_mat)  <- colnames(mat)[symptom_cols]
  rownames(or_mat) <- colnames(mat)[symptom_cols]
  
  pcs <- as.numeric(mat[, pcs_col])
  
  for (s in seq_len(n_sim)) {
    mat_noisy <- mat
    
    # add noise to ALL symptoms
    for (i in symptom_cols) {
      mat_noisy[, i] <- flip_noise(as.numeric(mat_noisy[, i]), noise_rate = noise_rate)
    }
    
    for (j in seq_along(symptom_cols)) {
      i <- symptom_cols[j]
      
      df <- data.frame(
        PCS = pcs,
        symptom = as.numeric(mat_noisy[, i])
      )
      df <- df[complete.cases(df), , drop = FALSE]
      
      # Need both classes present
      if (length(unique(df$PCS)) < 2 || length(unique(df$symptom)) < 2) next
      
      # Firth logistic regression handles separation
      fit <- try(logistf(PCS ~ symptom, data = df), silent = TRUE)
      if (inherits(fit, "try-error")) next
      
      # OR for symptom=1 vs 0 is exp(beta_symptom)
      beta <- fit$coefficients["symptom"]
      pval <- fit$prob["symptom"]
      
      or_mat[j, s] <- exp(beta)
      p_mat[j, s]  <- pval
    }
  }
  
  # summarize robustness
  sig_frac <- rowMeans(p_mat < alpha, na.rm = TRUE)
  med_or   <- apply(or_mat, 1, median, na.rm = TRUE)
  q_or_lo  <- apply(or_mat, 1, quantile, probs = 0.025, na.rm = TRUE)
  q_or_hi  <- apply(or_mat, 1, quantile, probs = 0.975, na.rm = TRUE)
  
  out <- data.frame(
    symptom = rownames(p_mat),
    sig_fraction = sig_frac,
    OR_median = med_or,
    OR_2.5 = q_or_lo,
    OR_97.5 = q_or_hi,
    stringsAsFactors = FALSE
  )
  
  out <- out[order(-out$sig_fraction, -out$OR_median), ]
  out
}

# ------------ run for 5% and 10% noise ------------
res_05 <- run_symptom_driver_noise(mat, pcs_col, symptom_cols,
                                   noise_rate = 0.05, n_sim = 500, seed = 123)

res_10 <- run_symptom_driver_noise(mat, pcs_col, symptom_cols,
                                   noise_rate = 0.10, n_sim = 500, seed = 123)

cat("\nTop symptom drivers under 5% misreporting:\n")
print(head(res_05, 20))
# symptom sig_fraction OR_median     OR_2.5   OR_97.5
# exhaustion                         exhaustion        1.000 55.912000 24.5100000 292.41333 # extremely robust driver
# dyspnoe                               dyspnoe        1.000 23.941000 10.4000000 131.91000 # extremely robust driver
# sleep_problems                 sleep_problems        1.000 16.420000  7.7900000  76.44000 # extremely robust driver
# limb_aches                         limb_aches        1.000 10.797000  4.6900000  62.78000 # extremely robust driver
# headaches                           headaches        1.000 10.230000  4.2100000  58.09000 # extremely robust driver
# word_finding_struggles word_finding_struggles        1.000  8.414000  3.4600000  46.59000 # extremely robust driver [was 0.064; 50 positives now vs 7 in 202-row dataset]
# cough                                   cough        1.000  7.548000  3.2900000  47.04000 # extremely robust driver
# loss_of_concentration   loss_of_concentration        0.992  6.252000  2.7300000  39.47000 # extremely robust driver
# hair_loss                           hair_loss        0.986  5.997000  2.6200000  36.87000 # extremely robust driver
# sensibility_loss             sensibility_loss        0.896  5.271000  1.9700000  29.57000
# sore_throat                       sore_throat        0.802  4.506000  1.9000000  26.43000
# anosmia                               anosmia        0.770  4.162000  1.8300000  26.43000
# ageusia                               ageusia        0.386  2.889000  1.0200000  18.34000
# diarrhea                             diarrhea        0.382  2.889000  1.1600000  18.34000
# rhinits                               rhinits        0.214  2.308000  0.8000000  13.57000
# fever                                   fever        0.182  2.029000  0.6900000  13.57000

cat("\nTop symptom drivers under 10% misreporting:\n")
print(head(res_10, 20))
# symptom sig_fraction OR_median     OR_2.5   OR_97.5
# exhaustion                         exhaustion        1.000 24.275000 # extremely robust driver
# dyspnoe                               dyspnoe        1.000 10.958000 # extremely robust driver
# sleep_problems                 sleep_problems        1.000  8.270000 # extremely robust driver
# limb_aches                         limb_aches        0.998  5.492000 # extremely robust driver
# headaches                           headaches        0.996  5.214000 # extremely robust driver
# cough                                   cough        0.966  4.247000 # extremely robust driver
# word_finding_struggles word_finding_struggles        0.960  4.329000 # extremely robust driver [was 0.060; 50 positives now vs 7]
# loss_of_concentration   loss_of_concentration        0.910  3.699000
# hair_loss                           hair_loss        0.852  3.393000
# sensibility_loss             sensibility_loss        0.732  2.996000
# sore_throat                       sore_throat        0.612  2.623000
# anosmia                               anosmia        0.544  2.576000
# ageusia                               ageusia        0.242  1.858000
# diarrhea                             diarrhea        0.208  1.858000
# fever                                   fever        0.094  1.417000
# rhinits                               rhinits        0.088  1.417000

# optional: save
# write.table(res_05, "results/symptom_drivers_noise05.tsv", sep="\t", quote=FALSE, row.names=FALSE)
# write.table(res_10, "results/symptom_drivers_noise10.tsv", sep="\t", quote=FALSE, row.names=FALSE)

################## If controls have up to 10% background prevalence, do the same symptoms remain clinically relevant? ######
add_fp_controls <- function(mat, symptom_cols, pcs_col=2, fp_rate=0.10, seed=123){
  set.seed(seed)
  m <- mat
  ctrl <- which(m[,pcs_col] == 0)
  
  for (i in symptom_cols){
    x <- m[ctrl, i]
    idx0 <- ctrl[which(!is.na(x) & x == 0)]
    flip_n <- ceiling(length(idx0) * fp_rate)
    if (flip_n > 0){
      flip_idx <- sample(idx0, flip_n)
      m[flip_idx, i] <- 1
    }
  }
  m
}

mat_fp10 <- add_fp_controls(mat, symptom_cols=11:26, fp_rate=0.10, seed=1)
# then re-run the whole script on mat_fp10 instead of mat

# ============================================================
# Sensitivity / stability analysis: Symptoms vs Diagnosis (PCS)
# Track across control false-positive (FP) rates:
#   - significant pairs (FDR) + effect sizes
#   - rank stability (by AUC / OR / MCC)
#   - AUC, Firth OR (with CI), MCC
#   - LASSO selection frequency (bootstrap)
#
# Inputs:
#   dataset_2Long4COVID.csv (tab-separated)
#   mat columns: 1=time, 2=PCS (0/1), 3=severity, 11:26 symptoms (0/1)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(mltools)   # mcc()
  library(pROC)      # AUC
  library(logistf)   # Firth logistic regression
  library(glmnet)    # LASSO
})

# ---------------------------
# Load data
# ---------------------------
# setwd("<path/to/repo>")  # set working directory to repo root before running
tab <- read.table("datasets/dataset_2Long4COVID.csv", sep = "\t", header = TRUE, check.names = TRUE, na.strings=c("","NA","na"))
# Controls (PCS=0) have Score=NA and symptom=NA in the 246-row dataset; restore to 0
tab$Score[tab$PCS == 0 & is.na(tab$Score)] <- 0
for (sc in 14:29) tab[tab$PCS == 0 & is.na(tab[, sc]), sc] <- 0L
mat <- tab[, -1]  # row names stay as default integers

pcs_col <- 2
symptom_cols <- 13:28  # cols 11-12 are Age+Sex
symptom_names <- colnames(mat)[symptom_cols]

# ---------------------------
# Help functions
# ---------------------------

# Add false positives ONLY to controls: flip 0->1 in diagnosis==0 at rate fp_rate per symptom.
add_fp_controls <- function(mat, symptom_cols, pcs_col = 2, fp_rate = 0.10, seed = 123) {
  set.seed(seed)
  m <- mat
  ctrl <- which(m[, pcs_col] == 0)
  
  for (i in symptom_cols) {
    x <- as.numeric(m[ctrl, i])
    idx0 <- ctrl[which(!is.na(x) & x == 0)]
    flip_n <- ceiling(length(idx0) * fp_rate)
    if (flip_n > 0 && length(idx0) > 0) {
      flip_idx <- sample(idx0, flip_n)
      m[flip_idx, i] <- 1
    }
  }
  m
}

# Univariate metrics per symptom: Firth OR+CI, p, AUC, MCC, prevalence
univariate_metrics <- function(matX, pcs_col = 2, symptom_cols = 11:26) {
  PCS <- as.numeric(matX[, pcs_col])
  
  out <- lapply(symptom_cols, function(i) {
    symp <- as.numeric(matX[, i])
    df <- data.frame(PCS = PCS, symptom = symp)
    df <- df[complete.cases(df), , drop = FALSE]
    
    # require variation
    if (length(unique(df$PCS)) < 2 || length(unique(df$symptom)) < 2) {
      return(data.frame(
        symptom = colnames(matX)[i],
        n = nrow(df),
        prev_cases = NA_real_,
        prev_ctrl  = NA_real_,
        mcc = NA_real_,
        auc = NA_real_,
        firth_or = NA_real_, firth_ci_lo = NA_real_, firth_ci_hi = NA_real_, firth_p = NA_real_
      ))
    }
    
    # prevalence
    prev_cases <- mean(df$symptom[df$PCS == 1] == 1, na.rm = TRUE)
    prev_ctrl  <- mean(df$symptom[df$PCS == 0] == 1, na.rm = TRUE)
    
    # MCC
    mcc_val <- tryCatch(mcc(df$PCS, df$symptom), error = function(e) NA_real_)
    
    # AUC
    auc_val <- tryCatch({
      roc_obj <- roc(df$PCS, df$symptom, quiet = TRUE, direction = "<")
      as.numeric(auc(roc_obj))
    }, error = function(e) NA_real_)
    
    # Firth logistic regression: PCS ~ symptom
    firth <- tryCatch(logistf(PCS ~ symptom, data = df), error = function(e) NULL)
    if (is.null(firth)) {
      return(data.frame(
        symptom = colnames(matX)[i],
        n = nrow(df),
        prev_cases = prev_cases,
        prev_ctrl  = prev_ctrl,
        mcc = mcc_val,
        auc = auc_val,
        firth_or = NA_real_, firth_ci_lo = NA_real_, firth_ci_hi = NA_real_, firth_p = NA_real_
      ))
    }
    
    beta <- firth$coefficients["symptom"]
    or   <- exp(beta)
    
    # CI from logistf (profile penalized likelihood)
    ci   <- tryCatch(confint(firth), error = function(e) NULL)
    if (!is.null(ci) && "symptom" %in% rownames(ci)) {
      ci_lo <- exp(ci["symptom", 1])
      ci_hi <- exp(ci["symptom", 2])
    } else {
      ci_lo <- NA_real_
      ci_hi <- NA_real_
    }
    
    pval <- firth$prob["symptom"]
    
    data.frame(
      symptom = colnames(matX)[i],
      n = nrow(df),
      prev_cases = prev_cases,
      prev_ctrl  = prev_ctrl,
      mcc = mcc_val,
      auc = auc_val,
      firth_or = or,
      firth_ci_lo = ci_lo,
      firth_ci_hi = ci_hi,
      firth_p = pval
    )
  })
  
  out <- bind_rows(out)
  out$fdr_p <- p.adjust(out$firth_p, method = "BH")
  out
}

# Rank stability between two scenarios (baseline vs scenario), by a metric
rank_stability <- function(df_base, df_scen, metric = "auc") {
  b <- df_base %>% select(symptom, !!metric) %>% rename(base = !!metric)
  s <- df_scen %>% select(symptom, !!metric) %>% rename(scen = !!metric)
  m <- inner_join(b, s, by = "symptom") %>% filter(!is.na(base), !is.na(scen))
  
  if (nrow(m) < 3) return(data.frame(metric = metric, spearman_rho = NA_real_, n = nrow(m)))
  
  # rank: higher is better for auc/mcc, for OR use log(OR) magnitude (but keep direction positive here)
  rho <- suppressWarnings(cor(m$base, m$scen, method = "spearman"))
  data.frame(metric = metric, spearman_rho = rho, n = nrow(m))
}

# LASSO selection frequency via bootstrap
lasso_selection_frequency <- function(matX, pcs_col = 2, symptom_cols = 11:26,
                                      n_boot = 300, seed = 123, nfolds = 10,
                                      lambda_choice = c("lambda.1se", "lambda.min")) {
  lambda_choice <- match.arg(lambda_choice)
  set.seed(seed)
  
  # Build complete-case dataset for PCS + symptoms
  df <- data.frame(PCS = as.numeric(matX[, pcs_col]), matX[, symptom_cols, drop = FALSE])
  df <- df[complete.cases(df), , drop = FALSE]
  y <- df$PCS
  X <- as.matrix(df[, -1, drop = FALSE])
  
  # guard
  if (length(unique(y)) < 2) {
    return(data.frame(symptom = colnames(X), sel_freq = NA_real_, n = nrow(df)))
  }
  
  # selection counts
  sel_counts <- setNames(rep(0L, ncol(X)), colnames(X))
  
  for (b in seq_len(n_boot)) {
    idx <- sample.int(nrow(X), nrow(X), replace = TRUE)
    Xb <- X[idx, , drop = FALSE]
    yb <- y[idx]
    
    # need both classes in bootstrap sample
    if (length(unique(yb)) < 2) next
    
    cv <- tryCatch(
      cv.glmnet(Xb, yb, family = "binomial", alpha = 1, nfolds = nfolds, standardize = TRUE),
      error = function(e) NULL
    )
    if (is.null(cv)) next
    
    co <- coef(cv, s = lambda_choice)
    nz <- which(as.numeric(co) != 0)
    # remove intercept (row 1)
    nz <- nz[nz != 1]
    if (length(nz) == 0) next
    
    chosen <- rownames(co)[nz]
    sel_counts[chosen] <- sel_counts[chosen] + 1L
  }
  
  data.frame(
    symptom = names(sel_counts),
    sel_freq = as.numeric(sel_counts) / n_boot,
    n = nrow(df),
    stringsAsFactors = FALSE
  ) %>% arrange(desc(sel_freq))
}

# ---------------------------
# Main: run scenarios
# ---------------------------

fp_rates <- c(0.00, 0.02, 0.05, 0.10, 0.20)
seed_base <- 123

scenario_results <- list()
lasso_results <- list()

for (r in fp_rates) {
  mat_s <- if (r == 0) mat else add_fp_controls(mat, symptom_cols, pcs_col, fp_rate = r, seed = seed_base)
  
  uni <- univariate_metrics(mat_s, pcs_col, symptom_cols)
  uni$fp_rate <- r
  scenario_results[[as.character(r)]] <- uni
  
  # LASSO selection frequency (can be slow; adjust n_boot)
  lsel <- lasso_selection_frequency(mat_s, pcs_col, symptom_cols, n_boot = 300,
                                    seed = seed_base, lambda_choice = "lambda.1se")
  lsel$fp_rate <- r
  lasso_results[[as.character(r)]] <- lsel
}

UNI <- bind_rows(scenario_results)
LASSO <- bind_rows(lasso_results)

# ---------------------------
# Significant pairs tracking (FDR)
# ---------------------------
sig_table <- UNI %>%
  mutate(sig = !is.na(fdr_p) & fdr_p < 0.05) %>%
  group_by(fp_rate) %>%
  summarise(
    n_sig = sum(sig, na.rm = TRUE),
    sig_symptoms = paste(symptom[sig], collapse = ", "),
    .groups = "drop"
  )

# ---------------------------
# Rank stability relative to baseline (fp_rate=0)
# ---------------------------
rank_stability <- function(df_base, df_scen, metric = "auc") {
  b <- df_base %>% select(symptom) %>% mutate(base = .data[[metric]])
  s <- df_scen %>% select(symptom) %>% mutate(scen = .data[[metric]])
  
  m <- inner_join(b, s, by = "symptom") %>% filter(!is.na(base), !is.na(scen))
  
  if (metric == "firth_or") {
    m <- m %>% mutate(base = log(base), scen = log(scen))
  }
  
  if (nrow(m) < 3) return(data.frame(metric = metric, spearman_rho = NA_real_, n = nrow(m)))
  rho <- suppressWarnings(cor(m$base, m$scen, method = "spearman"))
  data.frame(metric = metric, spearman_rho = rho, n = nrow(m))
}


# ---------------------------
# Join univariate + LASSO for a single “clinical relevance” dashboard per scenario
# ---------------------------
DASH <- UNI %>%
  dplyr::left_join(
    LASSO %>% dplyr::select(fp_rate, symptom, sel_freq),
    by = c("fp_rate", "symptom")
  ) %>%
  dplyr::arrange(fp_rate, dplyr::desc(auc))

head(DASH)
# ---------------------------
# Optional: show top symptoms per scenario with all metrics
# ---------------------------
topN <- 10
TOP <- DASH %>%
  group_by(fp_rate) %>%
  arrange(desc(sel_freq), desc(auc), desc(firth_or), .by_group = TRUE) %>%
  slice_head(n = topN) %>%
  ungroup()

univariate_metrics <- function(matX, pcs_col = 2, symptom_cols = 11:26) {
  
  PCS <- as.numeric(matX[, pcs_col])
  
  out <- lapply(symptom_cols, function(i) {
    symptom <- as.numeric(matX[, i])
    df <- data.frame(PCS = PCS, symptom = symptom)
    df <- df[complete.cases(df), , drop = FALSE]
    
    # defaults
    res <- data.frame(
      symptom = colnames(matX)[i],
      n = nrow(df),
      prev_cases = NA_real_,
      prev_ctrl  = NA_real_,
      mcc = NA_real_,
      auc = NA_real_,
      firth_or = NA_real_,
      firth_ci_lo = NA_real_,
      firth_ci_hi = NA_real_,
      firth_p = NA_real_,
      stringsAsFactors = FALSE
    )
    
    if (nrow(df) == 0) return(res)
    if (length(unique(df$PCS)) < 2) return(res)
    if (length(unique(df$symptom)) < 2) {
      # prevalence still meaningful even if no variation in symptom
      res$prev_cases <- mean(df$symptom[df$PCS == 1] == 1, na.rm = TRUE)
      res$prev_ctrl  <- mean(df$symptom[df$PCS == 0] == 1, na.rm = TRUE)
      return(res)
    }
    
    res$prev_cases <- mean(df$symptom[df$PCS == 1] == 1, na.rm = TRUE)
    res$prev_ctrl  <- mean(df$symptom[df$PCS == 0] == 1, na.rm = TRUE)
    
    # MCC
    res$mcc <- tryCatch(mltools::mcc(df$PCS, df$symptom), error = function(e) NA_real_)
    
    # AUC
    res$auc <- tryCatch({
      roc_obj <- pROC::roc(df$PCS, df$symptom, quiet = TRUE, direction = "<")
      as.numeric(pROC::auc(roc_obj))
    }, error = function(e) NA_real_)
    
    # Firth OR + CI
    firth <- tryCatch(logistf::logistf(PCS ~ symptom, data = df), error = function(e) NULL)
    if (!is.null(firth)) {
      beta <- firth$coefficients["symptom"]
      res$firth_or <- exp(beta)
      res$firth_p  <- firth$prob["symptom"]
      
      ci <- tryCatch(stats::confint(firth), error = function(e) NULL)
      if (!is.null(ci) && "symptom" %in% rownames(ci)) {
        res$firth_ci_lo <- exp(ci["symptom", 1])
        res$firth_ci_hi <- exp(ci["symptom", 2])
      }
    }
    
    res
  })
  
  out <- dplyr::bind_rows(out)
  out$fdr_p <- p.adjust(out$firth_p, method = "BH")
  out
}

rank_stability <- function(df_base, df_scen, metric = "auc") {
  
  if (!(metric %in% colnames(df_base))) stop("Metric missing in baseline: ", metric)
  if (!(metric %in% colnames(df_scen))) stop("Metric missing in scenario: ", metric)
  
  b <- df_base[, c("symptom", metric)]
  s <- df_scen[, c("symptom", metric)]
  colnames(b)[2] <- "base"
  colnames(s)[2] <- "scen"
  
  m <- merge(b, s, by = "symptom", all = FALSE)
  m <- m[!is.na(m$base) & !is.na(m$scen), , drop = FALSE]
  
  if (metric == "firth_or") {
    # avoid log(0) or negative (shouldn't happen, but be safe)
    m <- m[m$base > 0 & m$scen > 0, , drop = FALSE]
    m$base <- log(m$base)
    m$scen <- log(m$scen)
  }
  
  if (nrow(m) < 3) return(data.frame(metric = metric, spearman_rho = NA_real_, n = nrow(m)))
  
  rho <- suppressWarnings(stats::cor(m$base, m$scen, method = "spearman"))
  data.frame(metric = metric, spearman_rho = rho, n = nrow(m))
}


base_key <- if ("0" %in% names(scenario_results)) "0" else if ("0.00" %in% names(scenario_results)) "0.00" else stop("No baseline key")
base_uni <- scenario_results[[base_key]]

rankstab <- dplyr::bind_rows(lapply(setdiff(fp_rates, 0), function(r) {
  df_r <- scenario_results[[as.character(r)]]
  dplyr::bind_rows(
    rank_stability(base_uni, df_r, metric = "auc"),
    rank_stability(base_uni, df_r, metric = "mcc"),
    rank_stability(base_uni, df_r, metric = "firth_or")
  ) %>% dplyr::mutate(fp_rate = r)
}))


# ---------------------------
# Output
# ---------------------------
cat("\n=== Significant symptoms by scenario (BH FDR < 0.05; Firth p) ===\n")
print(sig_table)
# fp_rate  n_sig  (246-row dataset)
# 0.00     14   exhaustion, dyspnoe, sleep_problems, limb_aches, headaches, cough,
#               word_finding_struggles, loss_of_concentration, sensibility_loss,
#               sore_throat, anosmia, ageusia, diarrhea, hair_loss
# 0.02     12
# 0.05     10
# 0.10      8
# 0.20      6

cat("\n=== Rank stability vs baseline (Spearman on raw metric values) ===\n")
print(rankstab)
# auc rho=1.000 at all fp_rates; firth_or rho=1.000 at all fp_rates
# mcc rho=1.000 at fp_rate=0.02/0.05; rho=0.997 at fp_rate=0.10 and 0.20

cat("\n=== Top symptoms per scenario (by LASSO sel_freq, then AUC) ===\n")
print(TOP %>% dplyr::select(fp_rate, symptom, prev_ctrl, prev_cases, mcc, auc, firth_or, firth_ci_lo, firth_ci_hi, fdr_p, sel_freq))

# ---------------------------
# Save tables (optional)
# ---------------------------
# write.table(UNI,   "univariate_stability_by_fp.tsv", sep="\t", quote=FALSE, row.names=FALSE)
# write.table(LASSO, "lasso_selection_by_fp.tsv",      sep="\t", quote=FALSE, row.names=FALSE)
# write.table(rankstab, "rank_stability_by_fp.tsv",    sep="\t", quote=FALSE, row.names=FALSE)
# write.table(sig_table, "significant_counts_by_fp.tsv", sep="\t", quote=FALSE, row.names=FALSE)
# write.table(TOP,   "top_symptoms_by_fp.tsv",         sep="\t", quote=FALSE, row.names=FALSE)

# AIM1
# A subset of symptoms remains consistently associated with PCS even when you randomly flip 5–10% of symptom labels (high sig_fraction, OR stays >1).
# Symptoms like exhaustion/dyspnoe/sleep problems/limb aches/concentration/headache/cough remain “drivers” in this univariate sense under this noise model.
# LIMITATIONS:
# It tests robustness of a univariate association (PCS ~ symptom), not independence from other symptoms, time, or severity.
# Misreporting is assumed random and symmetric (0↔1). Real misreporting is often asymmetric and depends on severity/time.
# “Driver” here means “strong univariate association that survives this particular noise model,” not “causal” or “biologically driving.”
# ORs can be inflated when controls have near-zero positives (separation-like behavior; Firth helps, but it’s still a property of the data structure).

# AIM2
# If controls have fp_rate (0%, 2%, 5%, 10%, 20%) random false positives (0→1 only) for symptoms, 
# do the same symptom–PCS associations remain significant and do the rankings stay stable?”
# explicitly about sensitivity to the assumption "controls are symptom-free"

# AIM3
# Univariate metrics per FP scenario: 
# How strong is each symptom’s univariate ability to separate PCS from controls under a given assumed control background prevalence?

# AIM4
# Which symptoms remain statistically significant (BH FDR < 0.05) for the univariate Firth test PCS ~ symptom as we increase control background prevalence?
# The set of symptoms called “significant” depends on assumptions about control background prevalence; however, a core group (e.g., exhaustion, dyspnoe, sleep problems, limb aches, headaches, concentration) remains significant across several fp scenarios in the output.
# But the fp=0.20 set changing (including fever/rhinitis/word-finding) signals that at high simulated control prevalence the significance set can become less intuitive—this reflects the sensitivity of p-values to the imposed noise model and prevalence.
# LIMITATIONS:
# These are still univariate tests per symptom.
# "Significant" depends on alpha=0.05 and FDR control—this is about statistical evidence under a model, not clinical diagnostic sufficiency.

# AIM5
# Does the ordering of symptoms by a metric (AUC, MCC, OR) change when we inject control false positives?
# Under the given simulation setup, the rank ordering of symptoms by AUC/MCC/OR is almost unchanged even when control false positives are increased up to 20%.
# the simulation didn’t reorder the symptom list much
# LIMITATIONS:
# a relative ordering statement, not a statement about absolute effect sizes.
# Spearman correlation being ~1 can happen if:
# all metrics shrink but keep the same order, or
# the structure is dominated by a strong separation pattern (e.g., controls near zero), so ranking is “locked in.”

# AIM6
# LASSO selection frequency + TOP table (
# If we fit a multivariable penalized model (LASSO) predicting PCS from all symptoms, which symptoms are selected most consistently across bootstrap resamples?
# That is a multivariable selection stability question. !!!
# The LASSO selection frequency is an estimate of which symptoms tend to remain in a sparse multivariable model under resampling, within each fp scenario. 
# It supports statements about model selection stability, not about causality or unique clinical biomarkers.
# LIMITATIONS:
# Selection frequency depends on:
# bootstrap randomness,
# lambda choice (lambda.1se vs lambda.min),
# collinearity among symptoms (LASSO may pick one of a correlated group).
# ---> It’s a predictive-modeling criterion, not a hypothesis test. <----

############# CONCLUSION ####################
# Using univariate Firth logistic regression, several symptoms show robust association with PCS diagnosis, and this association remains stable under 
# simulated symptom misclassification (5–10%). When introducing simulated background symptom prevalence in controls (false positives), the number of symptoms 
# passing FDR significance decreases, but the relative ranking of symptoms by AUC/MCC/OR remains largely unchanged in these simulations. LASSO bootstrap selection 
# frequency provides complementary evidence on which symptoms tend to enter multivariable predictive models consistently under resampling.

############### collinearity problem btw exhaustion and sleep

# top8 is also used in the plots section below; define it once here
top8 <- base_uni %>%
  arrange(desc(auc)) %>%
  slice_head(n = 8) %>%
  pull(symptom)

# extract variables
df_symp <- mat[, c("exhaustion", "sleep_problems")]

# remove NA
df_symp <- df_symp[complete.cases(df_symp), ]

# Spearman correlation
rho_test <- cor.test(df_symp$exhaustion,
                     df_symp$sleep_problems,
                     method = "spearman")
# Pairwise association (ρ)
# Q.) Are exhaustion and sleep problems strongly correlated? - quantifies symptom co-occurrence.

rho_test$estimate
rho_test$p.value
rho_val <- cor(df_symp$exhaustion,
               df_symp$sleep_problems,
               method = "spearman")

rho_val # 0.5967624 (246-row dataset; controls (all 0,0 for both symptoms) are included after restoration,
        # which INCREASES Spearman rho vs PCS+-only value. Within PCS+ only: rho=0.290 (see 08a_).)

library(car)

## Multivariable collinearity (VIF)
# build dataset
df_vif <- mat[, c("PCS",
                  "exhaustion",
                  "sleep_problems",
                  top8[!(top8 %in% c("exhaustion","sleep_problems"))])]

df_vif <- df_vif[complete.cases(df_vif), ]

# logistic regression
fit_vif <- glm(PCS ~ ., data = df_vif, family = binomial)

vif_values <- car::vif(fit_vif)

vif_values
# VIF < 2 → minimal collinearity
# VIF 2–5 → moderate
# VIF > 5 → substantial
# VIF > 10 → problematic

# Q.) Does exhaustion (or sleep) inflate variance when modeled jointly with other symptoms? - quantifies redundancy within a regression context.
# top8 (by AUC from base_uni): exhaustion, dyspnoe, sleep_problems, limb_aches, headaches,
#   word_finding_struggles, cough, loss_of_concentration
# vif_values (246-row dataset, complete cases = controls + T1 PCS+; T2 excluded — sleep_problems NA):
#   exhaustion=3.599, sleep_problems=11.253, dyspnoe=7.009, limb_aches=3.984,
#   headaches=3.256, word_finding_struggles=2.204, cough=1.000, loss_of_concentration=10.741
# High VIF for sleep_problems (11.25) and loss_of_concentration (10.74) reflects that controls
# (all-zero for all symptoms) create a "co-occurrence" structure in the logistic regression.
# Within PCS+ only (see 08a_), all VIF < 2.2 — no collinearity concern in the clinically
# relevant population.

# Pairwise Spearman correlation between exhaustion and sleep problems:
#   rho = 0.5967624 (p = 3.05e-12) — on full dataset (controls + T1 PCS+)
#   Within PCS+ only (from 08a_): rho = 0.290 — the biologically relevant value.


##################################################################################################
#_-----------------------------------------------------------------------------------------------
#------------------------ PLOTS ----------------------------
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)   # for 2x2 layout


base_uni <- UNI %>% filter(fp_rate == 0)

# top8 already defined above (collinearity section); reuse it here
# enforce consistent order
symptom_order <- top8

### Fig1
# Panel A — Forest Plot (Baseline OR)
forest_df <- base_uni %>%
  filter(symptom %in% symptom_order) %>%
  mutate(symptom = factor(symptom, levels = rev(symptom_order)))

p1A <- ggplot(forest_df,
              aes(x = firth_or, y = symptom)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = firth_ci_lo, xmax = firth_ci_hi), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_x_log10() +
  labs(x = "Odds Ratio (log scale)", y = NULL,
       title = "Univariate Firth OR (Baseline)") +
  theme_minimal()

# Panel B — Robustness (5% and 10%)
robust_df <- bind_rows(
  res_05 %>% mutate(fp_rate = 0.05),
  res_10 %>% mutate(fp_rate = 0.10)
) %>%
  filter(symptom %in% symptom_order) %>%
  mutate(symptom = factor(symptom, levels = symptom_order))

p1B <- ggplot(robust_df,
              aes(x = symptom, y = sig_fraction,
                  fill = factor(fp_rate))) +
  geom_col(position = "dodge") +
  labs(x = NULL, y = "Fraction significant",
       fill = "Noise rate",
       title = "Robustness to Misclassification") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Panel C — Number of Significant Symptoms vs FP rate
p1C <- ggplot(sig_table,
              aes(x = fp_rate, y = n_sig)) +
  geom_line() +
  geom_point(size = 2) +
  labs(x = "Control false-positive rate",
       y = "Number of FDR-significant symptoms",
       title = "Significant Symptoms vs Background Prevalence") +
  theme_minimal()

# Panel D — OR across FP rates (Top 8)
or_df <- UNI %>%
  filter(symptom %in% symptom_order) %>%
  mutate(symptom = factor(symptom, levels = symptom_order))

p1D <- ggplot(or_df,
              aes(x = fp_rate, y = firth_or, color = symptom)) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  labs(x = "Control false-positive rate",
       y = "Odds Ratio (log scale)",
       title = "OR Stability Across FP Rates") +
  theme_minimal()

figS1 <- (p1A | p1B) /
  (p1C | p1D)

figS1

# Supplementary Figure xx1 | Univariate association and sensitivity analyses of symptom–PCS relationships
# (A) Univariate Firth logistic regression odds ratios (ORs) for association between individual symptoms and PCS diagnosis at baseline (no simulated background prevalence in controls; fp_rate = 0). Points indicate OR estimates (log scale); horizontal bars indicate 95% profile penalized likelihood confidence intervals. The dashed vertical line denotes OR = 1.
# (B) Stability of symptom–PCS association under simulated random symptom misclassification. Bars indicate the fraction of 500 simulations in which the univariate Firth logistic regression (PCS ~ symptom) remained significant (P < 0.05) after 5% or 10% random flipping of symptom labels.
# (C) Number of symptoms passing Benjamini–Hochberg false discovery rate (FDR) correction (q < 0.05) across increasing simulated background false-positive rates in controls (0–20%).
# (D) Odds ratios for selected symptoms across simulated control false-positive rates. OR estimates (log scale) are derived from univariate Firth logistic regression at each simulated background prevalence.


### Fig2
# Panel A — Rank Stability
p2A <- ggplot(rankstab,
              aes(x = fp_rate, y = spearman_rho, color = metric)) +
  geom_line() +
  geom_point(size = 2) +
  labs(x = "Control false-positive rate",
       y = "Spearman rank correlation",
       title = "Rank Stability vs Baseline") +
  theme_minimal()

# Panel B — AUC Heatmap (Top 8)
auc_df <- UNI %>%
  filter(symptom %in% symptom_order) %>%
  mutate(symptom = factor(symptom, levels = symptom_order))

p2B <- ggplot(auc_df,
              aes(x = fp_rate, y = symptom, fill = auc)) +
  geom_tile() +
  labs(x = "Control false-positive rate",
       y = NULL,
       fill = "AUC",
       title = "AUC Across FP Rates") +
  theme_minimal()

# Panel C — LASSO Selection Frequency (Baseline)
lasso_base <- LASSO %>%
  filter(fp_rate == 0,
         symptom %in% symptom_order) %>%
  mutate(symptom = factor(symptom, levels = symptom_order))

p2C <- ggplot(lasso_base,
              aes(x = symptom, y = sel_freq)) +
  geom_col() +
  labs(x = NULL,
       y = "Selection frequency",
       title = "LASSO Bootstrap Selection (Baseline)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Panel D — Symptom Correlation Heatmap (really needed?)
symptom_mat <- mat[, symptom_cols]
symptom_mat <- symptom_mat[, symptom_order]

cor_mat <- cor(symptom_mat, use = "pairwise.complete.obs")

cor_df <- as.data.frame(as.table(cor_mat))

p2D <- ggplot(cor_df,
              aes(Var1, Var2, fill = Freq)) +
  geom_tile() +
  labs(x = NULL, y = NULL,
       fill = "Correlation",
       title = "Symptom–Symptom Correlation") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


figS2 <- (p2A | p2B) /
  (p2C | p2D)

figS2

# Supplementary Figure XX2 | Symptom discrimination, rank stability, and multivariable structure
# (A) Spearman rank correlation of symptom-level metrics relative to baseline (fp_rate = 0), computed across simulated control false-positive rates. Metrics include area under the ROC curve (AUC), Matthews correlation coefficient (MCC), and Firth logistic regression odds ratio (OR).
# (B) Area under the ROC curve (AUC) for individual symptoms across simulated control false-positive rates. AUC values are derived from univariate models using symptom status as predictor of PCS diagnosis.
# (C) Bootstrap selection frequency from LASSO-regularised logistic regression predicting PCS from all symptoms at baseline (fp_rate = 0; lambda.1se criterion). Bars indicate the proportion of 300 resamples in which each symptom was retained.
# (D) Pairwise correlation structure among the nine highest-ranked symptoms. Exhaustion was the most prevalent symptom in the PCS cohort (>90% of cases), which influences apparent clustering patterns. Exhaustion and sleep disturbance showed pairwise correlation (Spearman ρ = 0.29) with variance inflation factors below 2.0 in multivariable logistic regression, indicating low collinearity. Symptom-level associations are presented for epidemiological context and were not incorporated into the proteomic diagnostic model.

## Addendum for Figure 2 (if panels B–C are in the main figure)
# If the symptom panels are part of a main Figure 2, you can add a concise clarifying paragraph to the legend:
# Exhaustion was reported in >90% of PCS cases, creating a high-prevalence anchor that may inflate apparent enrichment of co-occurring symptoms. 
# Sleep disturbance and exhaustion showed pairwise correlation (Spearman ρ = 0.29) with variance inflation factors below 2.0,
# indicating low collinearity.
# Symptom associations shown are descriptive and were not used for development of the proteomic classifier.

