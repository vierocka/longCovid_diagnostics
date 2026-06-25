###############################################################################
##  08a_protein_symptom_screen.R                                             ##
##                                                                           ##
##  Purpose : Test whether any of the 7 ELISA proteins is specifically      ##
##            associated with individual symptom patterns within PCS+        ##
##            patients. If proteins tracked symptoms, the diagnostic panel   ##
##            would be a proxy for symptom severity rather than an           ##
##            independent biomarker of immune/inflammatory disease state.    ##
##                                                                           ##
##  Analyses:                                                                ##
##    1. Systematic GLM screen (PCS+ only):                                 ##
##         symptom (0/1) ~ biomarker_z + time + severity                   ##
##       7 proteins x 8 top symptoms = 56 tests; BH/FDR correction.        ##
##       Effect size: OR per 1 SD biomarker; Wald 95% CIs.                 ##
##    2. Symptom collinearity diagnostics within PCS+: Spearman correlation ##
##       matrix and VIF from severity ~ time + top8 symptoms.              ##
##    3. Cluster-based analysis: 4 clinically defined symptom clusters      ##
##       (fatigue/sleep/cognition, respiratory, pain/somatic, other);       ##
##       Firth logistic regression for each cluster x protein (28 tests).   ##
##    4. FDR heatmap figures: Panel A (individual symptoms x proteins),     ##
##       Panel B (clusters x proteins); no cell reaches q < 0.05.          ##
##                                                                           ##
##  Input   : dataset_2Long4COVID.csv                                  ##
##  Produces: results/symptoms_proteins_statistics.csv (56-test table)      ##
##            figures/FDR_heatmap_symptoms_proteins.png/.pdf (7×8 FDR heatmap) ##
##                                                                           ##
##  Key result: ALL q-values > 0.5 for every protein x symptom pair.       ##
##              Cluster-level results also show no significant associations. ##
##              Proteins are not proxies for symptom patterns within PCS+.  ##
##                                                                           ##
##  Run order: 8a of 10  (independent of 01-06; only needs the CSV)         ##
###############################################################################

################################################################################################################################
############# PROTEINS vs PHENOTYPE ############
### 7 proteins, 16 symptoms, ~200 patients; 7 × 16 = 112 potential associations.

# setwd("<path/to/repo>")  # set working directory to repo root before running
library(dplyr)
library(tidyr)
library(car)
library(pROC)
library(ggplot2)
library(FactoMineR)
library(mixOmics)
library(mltools)

# setwd("<path/to/repo>")  # set working directory to repo root before running
tab <- read.table("datasets/dataset_2Long4COVID.csv", sep="\t", header=TRUE, na.strings=c("","NA","na"))
head(tab)
dim(tab) # 246 vs 27
mat <- tab[, -1]  # all cols except sample ID; row names stay as default integers
head(mat)
dim(mat)

# ============================================================
# PCS+ only: symptom (0/1) vs biomarker (continuous) association
# Model: symptom ~ biomarker + time + severity
# Effect size: OR per 1 SD biomarker (logistic regression)
# Multiple testing: BH/FDR across all symptom x biomarker tests
# Output: result table + heatmap
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ----------------------------
# Load data
# ----------------------------
# setwd("<path/to/repo>")  # set working directory to repo root before running
tab <- read.table("datasets/dataset_2Long4COVID.csv", sep = "\t", header = TRUE, check.names = TRUE, na.strings=c("","NA","na"))
mat <- tab[, -1]  # row names stay as default integers

# Column indices (adjust if the table layout differs)
time_col     <- 1   # time 0/1/2
pcs_col      <- 2   # PCS 0/1
severity_col <- 3   # severity continuous

biomarker_cols <- 4:10   # <-- adjust if needed (proteins/ELISA columns)
symptom_cols   <- 13:28  # symptoms 0/1 (cols 11-12 are Age+Sex)

biomarker_names <- colnames(mat)[biomarker_cols]
symptom_names   <- colnames(mat)[symptom_cols]

# ----------------------------
# Choose the top 8 symptoms (EDIT THIS)
# ----------------------------
top8 <- c("exhaustion","sleep_problems","dyspnoe","limb_aches",
          "loss_of_concentration","headaches","cough","hair_loss")

# Check names exist
stopifnot(all(top8 %in% symptom_names))

# ----------------------------
# Restrict to PCS+ only
# ----------------------------
df_all <- as.data.frame(mat)
df_pcs <- df_all[df_all[[pcs_col]] == 1, , drop = FALSE]

# Keep needed columns only
df_pcs <- df_pcs[, c(time_col, pcs_col, severity_col, biomarker_cols, symptom_cols), drop = FALSE]
colnames(df_pcs)[1:3] <- c("time","PCS","severity")

# Coerce types
df_pcs$time     <- as.numeric(df_pcs$time)
df_pcs$severity <- as.numeric(df_pcs$severity)

# Ensure symptoms are 0/1 numeric
for (s in symptom_names) df_pcs[[s]] <- as.numeric(df_pcs[[s]])

# Ensure biomarkers are numeric
for (b in biomarker_names) df_pcs[[b]] <- as.numeric(df_pcs[[b]])

# ----------------------------
# Helper: run one model symptom ~ biomarker + time + severity
# OR is per 1 SD increase in biomarker (standardized)
# ----------------------------
fit_one <- function(dat, symptom, biomarker) {
  
  sub <- dat[, c("time","severity", biomarker, symptom)]
  sub <- sub[complete.cases(sub), , drop = FALSE]
  colnames(sub) <- c("time","severity","bio","symptom")
  
  # need variation in symptom and biomarker
  if (nrow(sub) < 10) return(NULL)
  if (length(unique(sub$symptom)) < 2) return(NULL)
  if (sd(sub$bio) == 0) return(NULL)
  
  # standardize biomarker for comparable ORs
  sub$bio_z <- as.numeric(scale(sub$bio))
  
  # logistic regression
  fit <- try(glm(symptom ~ bio_z + time + severity, data = sub, family = binomial),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  
  co <- summary(fit)$coefficients
  
  if (!("bio_z" %in% rownames(co))) return(NULL)
  
  beta <- co["bio_z","Estimate"]
  se   <- co["bio_z","Std. Error"]
  pval <- co["bio_z","Pr(>|z|)"]
  
  # Wald CI on log-OR, then exponentiate
  ci_lo <- beta - 1.96*se
  ci_hi <- beta + 1.96*se
  
  data.frame(
    symptom = symptom,
    biomarker = biomarker,
    n = nrow(sub),
    cases_symptom1 = sum(sub$symptom == 1, na.rm = TRUE),
    OR_perSD = exp(beta),
    OR_CI_lo = exp(ci_lo),
    OR_CI_hi = exp(ci_hi),
    beta_logOR = beta,
    p = pval,
    stringsAsFactors = FALSE
  )
}

# ----------------------------
# 1) Run all symptom x biomarker tests in PCS+
# ----------------------------
res_list <- list()
k <- 1
for (s in top8) {
  for (b in biomarker_names) {
    tmp <- fit_one(df_pcs, symptom = s, biomarker = b)
    if (!is.null(tmp)) {
      res_list[[k]] <- tmp
      k <- k + 1
    }
  }
}
RES <- bind_rows(res_list)

# If nothing returned, stop early
if (nrow(RES) == 0) stop("No valid models were fit (check columns, missingness, variation).")

# ----------------------------
# 2) Multiple testing correction (BH/FDR)
# Across ALL symptom x biomarker tests (PCS+)
# ----------------------------
RES$q <- p.adjust(RES$p, method = "BH")
# write.csv(RES, "results/symptoms_proteins_statistics.csv")

# Within PCS+, no individual symptom shows robust association with the tested circulating proteins after adjustment for time and severity 
# and correction for multiple testing.

# ----------------------------
# 4) Optional: check symptom collinearity within PCS+ (top8)
# Pairwise correlation matrix (phi-like) using Spearman on 0/1
# and VIF in a "severity ~ symptoms + time" linear model (PCS+ only)
# ----------------------------
# Pairwise correlations
symp_mat <- df_pcs[, top8, drop = FALSE]
symp_cor <- suppressWarnings(cor(symp_mat, method = "spearman", use = "pairwise.complete.obs"))
# write.table(symp_cor, "symptoms_correlation", sep="\t")

# VIF (symptoms as predictors; outcome chosen as severity for collinearity diagnostics)
# This is not a "causal" model; it's only to compute VIF among predictors.
if (requireNamespace("car", quietly = TRUE)) {
  library(car)
  vif_df <- df_pcs[, c("severity","time", top8), drop = FALSE]
  vif_df <- vif_df[complete.cases(vif_df), , drop = FALSE]
  # Drop zero-variance predictors to avoid aliased coefficients (e.g., sleep_problems
  # has NA for all T2 rows → time becomes constant after complete.cases → aliased)
  keep_cols <- sapply(vif_df, function(x) var(x, na.rm = TRUE) > 0)
  vif_df <- vif_df[, keep_cols, drop = FALSE]
  if (nrow(vif_df) > 10 && ncol(vif_df) > 2) {
    fit_vif <- lm(severity ~ ., data = vif_df)
    VIF <- car::vif(fit_vif)
  } else {
    VIF <- NA
  }
} else {
  VIF <- NA
}

# ----------------------------
# 5) Plots + tables
# A) Result table (sorted by q then effect size)
# B) Heatmap of beta_logOR (OR per SD) with FDR marking
# ----------------------------
RES_out <- RES %>%
  arrange(q, desc(abs(beta_logOR)))

print(RES_out)

# Heatmap data
hm <- RES %>%
  mutate(
    symptom = factor(symptom, levels = top8),
    biomarker = factor(biomarker, levels = biomarker_names),
    sig = q < 0.05
  )

p_heat <- ggplot(hm, aes(x = biomarker, y = symptom, fill = beta_logOR)) +
  geom_tile() +
  geom_point(data = hm %>% filter(sig), aes(x = biomarker, y = symptom),
             inherit.aes = FALSE, size = 2) +
  labs(
    x = "Biomarker (protein/ELISA)",
    y = "Symptom (PCS+ only)",
    fill = "log(OR) per SD",
    title = "PCS+ symptom–biomarker associations\n(logistic regression: symptom ~ biomarker + time + severity)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_heat)

# Optional: save outputs
# write.table(RES_out, "PCSplus_symptom_biomarker_assoc.tsv", sep="\t", quote=FALSE, row.names=FALSE)
# ggsave("PCSplus_symptom_biomarker_heatmap.png", p_heat, width=10, height=5, dpi=300)

# Optional: save collinearity diagnostics
#write.table(symp_cor, "PCSplus_top8_symptom_spearman_cor.tsv", sep="\t", quote=FALSE)
#if (!all(is.na(VIF))) write.table(VIF, "PCSplus_top8_symptom_VIF.tsv", sep="\t", quote=FALSE, col.names=NA)

# Print collinearity diagnostics to console
cat("\n--- PCS+ top8 symptom Spearman correlation matrix ---\n")
print(round(symp_cor, 3))
# exhaustion sleep_problems dyspnoe limb_aches loss_of_concentration headaches cough hair_loss
# exhaustion                 1.000          0.290   0.410      0.254                 0.260     0.165 0.220     0.279
# sleep_problems             0.290          1.000   0.127      0.211                -0.004     0.277 0.183     0.368
# dyspnoe                    0.410          0.127   1.000      0.180                 0.242     0.058 0.307     0.126
# limb_aches                 0.254          0.211   0.180      1.000                 0.017     0.268 0.092     0.237
# loss_of_concentration      0.260         -0.004   0.242      0.017                 1.000    -0.424 0.220     0.050
# headaches                  0.165          0.277   0.058      0.268                -0.424     1.000 0.100     0.148
# cough                      0.220          0.183   0.307      0.092                 0.220     0.100 1.000     0.236
# hair_loss                  0.279          0.368   0.126      0.237                 0.050     0.148 0.236     1.000
# (246-row dataset; controls included with sleep_problems=exhaustion=0 → correlations lower than 202-row)

cat("\n--- PCS+ top8 symptom VIFs (from severity ~ time + symptoms; diagnostic only) ---\n")
print(VIF)

# ============================================================
# PCS+ only: CLUSTER-BASED symptom analysis vs biomarkers
# - Define symptom clusters (transparent, user-editable)
# - Build cluster variables (binary "any", and optional counts)
# - Test cluster ~ biomarker + time + severity  (logistic)
# - Multiple testing BH/FDR across cluster x biomarker tests
# - Output: results table + heatmap
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


# Column indices (adjust if the table layout differs)
time_col     <- 1   # time 0/1/2
pcs_col      <- 2   # PCS 0/1
severity_col <- 3   # severity continuous

biomarker_cols <- 4:10   # <-- adjust to the proteins/ELISA columns
symptom_cols   <- 13:28  # symptoms 0/1 (cols 11-12 are Age+Sex)

biomarker_names <- colnames(mat)[biomarker_cols]
symptom_names   <- colnames(mat)[symptom_cols]

# ----------------------------
# Define symptom clusters (EDIT THIS)
# Keep them disjoint if possible for interpretability.
# ----------------------------
clusters <- list(
  fatigue_sleep_cog = c("exhaustion", "sleep_problems", "loss_of_concentration", "headaches"),
  respiratory       = c("dyspnoe", "cough"),
  pain_somatic      = c("limb_aches"),
  other             = c("hair_loss")
)

# Validate names
all_cluster_symptoms <- unique(unlist(clusters))
stopifnot(all(all_cluster_symptoms %in% symptom_names))

# ----------------------------
# Restrict to PCS+ only
# ----------------------------
df <- as.data.frame(mat)
df_pcs <- df[df[[pcs_col]] == 1, , drop = FALSE]
df_pcs <- df_pcs[, c(time_col, pcs_col, severity_col, biomarker_cols, symptom_cols), drop = FALSE]
colnames(df_pcs)[1:3] <- c("time","PCS","severity")

# Coerce types
df_pcs$time     <- as.numeric(df_pcs$time)
df_pcs$severity <- as.numeric(df_pcs$severity)
for (s in symptom_names)   df_pcs[[s]] <- as.numeric(df_pcs[[s]])
for (b in biomarker_names) df_pcs[[b]] <- as.numeric(df_pcs[[b]])

# ----------------------------
# Build cluster variables
# - binary: any symptom in cluster present (>=1)
# - count: number of symptoms present in cluster (0..k)
# Choose which to model below.
# ----------------------------
make_cluster_vars <- function(dat, clusters) {
  out <- dat
  for (cl in names(clusters)) {
    cols <- clusters[[cl]]
    m <- as.matrix(out[, cols, drop = FALSE])
    out[[paste0(cl, "_any")]]   <- as.numeric(rowSums(m == 1, na.rm = TRUE) >= 1)
    out[[paste0(cl, "_count")]] <- rowSums(m == 1, na.rm = TRUE)
  }
  out
}

df_pcs <- make_cluster_vars(df_pcs, clusters)

cluster_any_vars   <- paste0(names(clusters), "_any")
cluster_count_vars <- paste0(names(clusters), "_count")

# ----------------------------
# Helper: fit Firth logistic model for cluster_any
# cluster_any ~ biomarker + time + severity
# OR per 1 SD biomarker
# ----------------------------
library(logistf)

fit_cluster_any_firth_safe <- function(dat, cluster_var, biomarker,
                                       maxit_full = 2000, maxstep = 0.25,
                                       maxit_pl = 4000) {
  
  sub <- dat[, c("time","severity", biomarker, cluster_var)]
  sub <- sub[complete.cases(sub), , drop = FALSE]
  colnames(sub) <- c("time","severity","bio","cluster")
  
  if (nrow(sub) < 15) return(NULL)
  if (length(unique(sub$cluster)) < 2) return(NULL)
  if (sd(sub$bio) == 0) return(NULL)
  
  # Standardize biomarker for comparability
  sub$bio_z <- as.numeric(scale(sub$bio))
  
  # If cluster prevalence is extremely low/high, separation is likely
  prev <- mean(sub$cluster == 1)
  if (prev < 0.05 || prev > 0.95) {
    # keep it, but flag so you can report/inspect later
    prev_flag <- TRUE
  } else {
    prev_flag <- FALSE
  }
  
  ctrl_full <- logistf.control(maxit = maxit_full, maxstep = maxstep)
  ctrl_pl   <- logistpl.control(maxit = maxit_pl)
  
  fit <- try(
    logistf::logistf(cluster ~ bio_z + time + severity,
                     data = sub,
                     control = ctrl_full,
                     plcontrol = ctrl_pl),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) return(NULL)
  
  # Extract beta + p for bio_z
  if (!("bio_z" %in% names(fit$coefficients))) return(NULL)
  beta <- fit$coefficients["bio_z"]
  pval <- fit$prob["bio_z"]
  
  # CI may fail to converge -> return NA CI but keep estimate/p
  ci_lo <- NA_real_
  ci_hi <- NA_real_
  ci <- tryCatch(stats::confint(fit), error = function(e) NULL)
  if (!is.null(ci) && "bio_z" %in% rownames(ci)) {
    ci_lo <- ci["bio_z", 1]
    ci_hi <- ci["bio_z", 2]
  }
  
  data.frame(
    cluster = cluster_var,
    biomarker = biomarker,
    n = nrow(sub),
    cluster_prev = prev,
    prev_extreme = prev_flag,
    OR_perSD = exp(beta),
    OR_CI_lo = exp(ci_lo),
    OR_CI_hi = exp(ci_hi),
    beta_logOR = beta,
    p = pval,
    stringsAsFactors = FALSE
  )
}



# ----------------------------
# Run all cluster x biomarker tests (PCS+)
# ----------------------------
res_list <- list()
k <- 1
for (cl in cluster_any_vars) {
  for (b in biomarker_names) {
    tmp <- fit_cluster_any_firth_safe(df_pcs, cluster_var = cl, biomarker = b)
    if (!is.null(tmp)) {
      res_list[[k]] <- tmp
      k <- k + 1
    }
  }
}
CLRES <- dplyr::bind_rows(res_list)
CLRES$q <- p.adjust(CLRES$p, method = "BH")
CLRES <- CLRES %>% arrange(q, desc(abs(beta_logOR)))

print(CLRES)
# cluster biomarker   n cluster_prev prev_extreme  OR_perSD     OR_CI_lo     OR_CI_hi    beta_logOR          p         q
# bio_z...1  fatigue_sleep_cog_any      CCL7 106    0.8490566        FALSE 0.3974293 0.0003334504 1.577214e+01 -0.9227381303 0.61643518 0.9264226
# bio_z...2  fatigue_sleep_cog_any      CD44 156    0.8525641        FALSE 2.0559373 0.0590032782 1.590054e+02  0.7207318269 0.69707513 0.9264226
# bio_z...3        respiratory_any Serglycin 154    0.6753247        FALSE 0.5343727 0.2713401242 1.015511e+00 -0.6266617506 0.05582906 0.9264226
# bio_z...4        respiratory_any      CCL7 106    0.7075472        FALSE 1.4250767 0.7260924918 3.881568e+00  0.3542256155 0.38572506 0.9264226
# bio_z...5  fatigue_sleep_cog_any Serglycin 154    0.8441558        FALSE 1.4240864 0.2833961293 7.557040e+00  0.3535305038 0.66154669 0.9264226
# bio_z...6              other_any      CCL7 106    0.2358491        FALSE 1.3740940 0.9189810588 2.219132e+00  0.3177946064 0.11974287 0.9264226
# bio_z...7  fatigue_sleep_cog_any     VSP29 106    0.8490566        FALSE 0.7415398 0.2725213607 1.258305e+06 -0.2990264667 0.61868093 0.9264226
# bio_z...8       pain_somatic_any Serglycin 154    0.3896104        FALSE 0.7713839 0.4514067691 1.310945e+00 -0.2595691301 0.33620717 0.9264226
# bio_z...9  fatigue_sleep_cog_any     NBL.1 106    0.8490566        FALSE 0.7773058 0.1061913558 5.319336e+00 -0.2519214903 0.85987297 0.9264226
# bio_z...10 fatigue_sleep_cog_any  Siglec.9 156    0.8525641        FALSE 0.8217536 0.0088502969 6.892247e+00 -0.1963147099 0.83924696 0.9264226
# bio_z...11      pain_somatic_any      CD44 156    0.3910256        FALSE 0.8271562 0.4703601222 1.445199e+00 -0.1897617699 0.50422609 0.9264226
# bio_z...12       respiratory_any      CD44 156    0.6666667        FALSE 1.2054802 0.5901750928 2.596294e+00  0.1868780064 0.61482968 0.9264226
# bio_z...13             other_any    LILRB2 156    0.2500000        FALSE 0.8320539 0.5296553736 1.259605e+00 -0.1838580646 0.39254481 0.9264226
# bio_z...14      pain_somatic_any     VSP29 106    0.4339623        FALSE 0.8329757 0.5168649448 1.255429e+00 -0.1827507549 0.39607526 0.9264226
# bio_z...15             other_any  Siglec.9 156    0.2500000        FALSE 0.8369106 0.5231628725 1.294965e+00 -0.1780380387 0.42830434 0.9264226
# bio_z...16 fatigue_sleep_cog_any    LILRB2 156    0.8525641        FALSE 1.1948587 0.4664717222 3.599631e+00  0.1780279225 0.72057820 0.9264226
# bio_z...17      pain_somatic_any    LILRB2 156    0.3910256        FALSE 0.8398657 0.5767044102 1.199475e+00 -0.1745133008 0.34072018 0.9264226
# bio_z...18       respiratory_any     NBL.1 106    0.7075472        FALSE 0.8422491 0.4838443468 1.439928e+00 -0.1716794180 0.53236022 0.9264226
# bio_z...19             other_any Serglycin 154    0.2467532        FALSE 0.8901523 0.4768424974 1.672421e+00 -0.1163627289 0.71384315 0.9264226
# bio_z...20       respiratory_any     VSP29 106    0.7075472        FALSE 1.1195104 0.6907642106 2.050155e+00  0.1128914868 0.64174804 0.9264226
# bio_z...21             other_any     NBL.1 106    0.2358491        FALSE 0.8962953 0.5428377587 1.471242e+00 -0.1094853014 0.66145726 0.9264226
# bio_z...22      pain_somatic_any     NBL.1 106    0.4339623        FALSE 0.8967634 0.5741992252 1.401387e+00 -0.1089632351 0.62924416 0.9264226
# bio_z...23      pain_somatic_any  Siglec.9 156    0.3910256        FALSE 0.9201906 0.6141506404 1.376822e+00 -0.0831744637 0.68173369 0.9264226
# bio_z...24             other_any      CD44 156    0.2500000        FALSE 0.9320462 0.4960291551 1.726737e+00 -0.0703728773 0.82334207 0.9264226
# bio_z...25      pain_somatic_any      CCL7 106    0.4339623        FALSE 0.9481422 0.6306559622 1.413286e+00 -0.0532508177 0.78478605 0.9264226
# bio_z...26       respiratory_any  Siglec.9 156    0.6666667        FALSE 1.0545478 0.6054759077 1.997249e+00  0.0531120412 0.86024955 0.9264226
# bio_z...27             other_any     VSP29 106    0.2358491        FALSE 0.9791317 0.5742181173 1.524059e+00 -0.0210891665 0.93024089 0.9646943
# bio_z...28       respiratory_any    LILRB2 156    0.6666667        FALSE 1.0007887 0.6548868967 1.543891e+00  0.0007884304 0.99709039 0.9970904
# All q > 0.926; no cluster-protein association survives FDR correction.

### **** some CI are absurd (super off numbers) - do biological meaning - profile-likelihood instability

sapply(cluster_any_vars, function(v) mean(df_pcs[[v]] == 1, na.rm = TRUE))
# fatigue_sleep_cog_any       respiratory_any      pain_somatic_any             other_any
# 0.6616915             0.5174129             0.3034826             0.1940299
sapply(cluster_any_vars, function(v) table(df_pcs[[v]]))
# fatigue_sleep_cog_any respiratory_any pain_somatic_any other_any
# 0                    68              97              140       162
# 1                   133             104               61        39

# ----------------------------
# Multiple testing correction (BH/FDR)
# Across ALL cluster x biomarker tests
# ----------------------------
CLRES$q <- p.adjust(CLRES$p, method = "BH")

# Tidy cluster names (remove suffix for plotting)
CLRES <- CLRES %>%
  mutate(cluster_base = sub("_any$", "", cluster))

# ----------------------------
# Output table
# ----------------------------
CLRES_out <- CLRES %>%
  arrange(q, desc(abs(beta_logOR)))

print(CLRES_out)

sapply(cluster_any_vars, function(v) {
  x <- df_pcs[[v]]
  x <- x[!is.na(x)]
  c(prev = mean(x == 1), n = length(x), n1 = sum(x == 1), n0 = sum(x == 0))
})

# fatigue_sleep_cog_any respiratory_any pain_somatic_any   other_any
# prev             0.6616915       0.5174129        0.3034826   0.1940299
# n              201.0000000     201.0000000      201.0000000 201.0000000
# n1             133.0000000     104.0000000       61.0000000  39.0000000
# n0              68.0000000      97.0000000      140.0000000 162.0000000

# Symptoms cluster strongly among themselves (as you showed earlier).
# Proteomic markers do not appear to stratify symptom cluster heterogeneity within PCS+.
# Therefore, protein markers are not just reflecting symptom severity redundancy.

# Although several symptoms robustly discriminate PCS from controls, no circulating protein tested here was independently associated with 
# specific symptom clusters within the PCS+ group after multiple testing correction.

# ----------------------------
# Heatmap of cluster x biomarker log(OR)
# Mark significant (q<0.05) with a dot
# ----------------------------
hm <- CLRES %>%
  mutate(
    cluster_base = factor(cluster_base, levels = names(clusters)),
    biomarker = factor(biomarker, levels = biomarker_names),
    sig = q < 0.05
  )

p_heat <- ggplot(hm, aes(x = biomarker, y = cluster_base, fill = beta_logOR)) +
  geom_tile() +
  geom_point(data = hm %>% filter(sig),
             aes(x = biomarker, y = cluster_base),
             inherit.aes = FALSE, size = 2) +
  labs(
    x = "Biomarker (protein/ELISA)",
    y = "Symptom cluster (PCS+ only)",
    fill = "log(OR) per SD",
    title = "PCS+ cluster–biomarker associations\n(logistic regression: cluster_any ~ biomarker + time + severity)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_heat)

# Optional: save
# write.table(CLRES_out, "PCSplus_cluster_biomarker_assoc.tsv", sep="\t", quote=FALSE, row.names=FALSE)
# ggsave("PCSplus_cluster_biomarker_heatmap.png", p_heat, width=9, height=4, dpi=300)

# ----------------------------
# Optional: VIF diagnostics among cluster predictors (should be low)
# ----------------------------
if (requireNamespace("car", quietly = TRUE)) {
  library(car)
  vif_df <- df_pcs[, c("severity","time", cluster_any_vars), drop = FALSE]
  vif_df <- vif_df[complete.cases(vif_df), , drop = FALSE]
  if (nrow(vif_df) > 10) {
    fit_vif <- lm(severity ~ time + ., data = vif_df)
    cat("\n--- VIFs among cluster_any variables (diagnostic) ---\n")
    print(car::vif(fit_vif))
  }
}

# There is no convincing evidence that any tested biomarker associates with any symptom cluster within PCS+ 
# after multiple testing correction.


# ============================================================
# FDR HEATMAP: Protein × Symptom associations within PCS+
# Purpose: Show that none of the tested proteins specifically
#          drives any symptom pattern — proteins reflect disease
#          presence, not symptom heterogeneity.
# Fill = FDR q-value; text in cells = q-value
# ============================================================

# --- This script assumes RES and CLRES already exist from
#     symptoms_vs_proteins.R (run that script first). ---

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# ============================================================
# PANEL A: Individual symptoms (top 8) × 7 proteins
# ============================================================

# Tidy symptom labels for display
symptom_labels <- c(
  exhaustion            = "Exhaustion",
  sleep_problems        = "Sleep problems",
  dyspnoe              = "Dyspnoea",
  limb_aches           = "Limb aches",
  loss_of_concentration = "Loss of concentration",
  headaches            = "Headaches",
  cough                = "Cough",
  hair_loss            = "Hair loss"
)

# Tidy protein labels
protein_labels <- c(
  NBL.1     = "NBL-1",
  Siglec.9  = "Siglec-9",
  Serglycin = "Serglycin",
  CD44      = "CD44",
  CCL7      = "CCL7",
  LILRB2    = "LILRB2",
  VSP29     = "VPS29"
)

hm_symp <- RES %>%
  mutate(
    symptom_label   = factor(symptom_labels[symptom],
                             levels = rev(symptom_labels)),
    biomarker_label = factor(
      ifelse(biomarker %in% names(protein_labels),
             protein_labels[biomarker], biomarker),
      levels = protein_labels),
    q_text = ifelse(q < 0.001, "<0.001", sprintf("%.2f", q))
  )

p_fdr_symptoms <- ggplot(hm_symp,
                         aes(x = biomarker_label,
                             y = symptom_label,
                             fill = q)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = q_text), size = 3.2, colour = "grey20") +
  # Significance threshold reference line in legend
  scale_fill_gradient2(
    low      = "firebrick3",
    mid      = "lightyellow",
    high     = "grey88",
    midpoint = 0.25,
    limits   = c(0, 1),
    breaks   = c(0, 0.25, 0.5, 0.75, 1.0),
    name     = "FDR q-value"
  ) +
  geom_tile(
    data = hm_symp %>% filter(q < 0.05),
    aes(x = biomarker_label, y = symptom_label),
    fill = NA, colour = "black", linewidth = 1.2,
    inherit.aes = FALSE
  ) +
  labs(
    x     = NULL,
    y     = NULL,
    title = "Symptom–protein associations within PCS+ patients",
    subtitle = "FDR-corrected q-values | model: symptom ~ protein (z) + time + severity"
  ) +
#  annotate("text", x = -Inf, y = -Inf,
#           label = "No association survives FDR correction (all q > 0.05)",
#           hjust = 0, vjust = 0, size = 3.5,
#           fontface = "italic", colour = "grey40") +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 40, hjust = 1, face = "bold"),
    axis.text.y      = element_text(face = "plain"),
    panel.grid       = element_blank(),
    plot.title        = element_text(face = "bold", size = 14),
    plot.subtitle     = element_text(size = 10, colour = "grey40"),
    legend.position   = "right",
    plot.margin       = margin(10, 10, 25, 10)
  )

print(p_fdr_symptoms)

# Save
ggsave("figures/FDR_heatmap_symptoms_proteins.png", p_fdr_symptoms, width = 9, height = 5.5, dpi = 300)
ggsave("figures/FDR_heatmap_symptoms_proteins.pdf", p_fdr_symptoms, width = 9, height = 5.5)


# ============================================================
# PANEL B: Symptom clusters × 7 proteins
# ============================================================

cluster_labels <- c(
  fatigue_sleep_cog = "Fatigue / Sleep / Cognitive",
  respiratory       = "Respiratory",
  pain_somatic      = "Pain / Somatic",
  other             = "Other (hair loss)"
)

hm_clust <- CLRES %>%
  mutate(
    cluster_label   = factor(
      cluster_labels[sub("_any$", "", cluster)],
      levels = rev(cluster_labels)),
    biomarker_label = factor(
      ifelse(biomarker %in% names(protein_labels),
             protein_labels[biomarker], biomarker),
      levels = protein_labels),
    q_text = ifelse(q < 0.001, "<0.001", sprintf("%.2f", q))
  )

p_fdr_clusters <- ggplot(hm_clust,
                         aes(x = biomarker_label,
                             y = cluster_label,
                             fill = q)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = q_text), size = 3.4, colour = "grey20") +
  scale_fill_gradient2(
    low      = "firebrick3",
    mid      = "lightyellow",
    high     = "grey88",
    midpoint = 0.25,
    limits   = c(0, 1),
    breaks   = c(0, 0.05, 0.25, 0.5, 0.75, 1.0),
    name     = "FDR q-value"
  ) +
  geom_tile(
    data = hm_clust %>% filter(q < 0.05),
    aes(x = biomarker_label, y = cluster_label),
    fill = NA, colour = "black", linewidth = 1.2,
    inherit.aes = FALSE
  ) +
  labs(
    x     = NULL,
    y     = NULL,
    title = "Symptom cluster–protein associations within PCS+ patients",
    subtitle = "FDR-corrected q-values | Firth logistic: cluster ~ protein (z) + time + severity"
  ) +
  annotate("text", x = -Inf, y = -Inf,
           label = "No association survives FDR correction (all q > 0.05)",
           hjust = -0.02, vjust = -0.8, size = 3.5,
           fontface = "italic", colour = "grey40") +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 40, hjust = 1, face = "bold"),
    axis.text.y      = element_text(face = "plain"),
    panel.grid       = element_blank(),
    plot.title        = element_text(face = "bold", size = 14),
    plot.subtitle     = element_text(size = 10, colour = "grey40"),
    legend.position   = "right",
    plot.margin       = margin(10, 10, 25, 10)
  )

print(p_fdr_clusters)

# Save
# ggsave("FDR_heatmap_clusters_proteins.png", p_fdr_clusters, width = 9, height = 4, dpi = 300)
# ggsave("FDR_heatmap_clusters_proteins.pdf", p_fdr_clusters, width = 9, height = 4)


# ============================================================
# COMBINED PANEL (optional: stacked for a single combined figure)
# ============================================================
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  
  p_combined <- p_fdr_symptoms /
    p_fdr_clusters +
    plot_layout(heights = c(5.5, 4)) +
    plot_annotation(
      title    = "Circulating proteins do not associate with symptom heterogeneity within PCS+",
      subtitle = "BH/FDR correction across all protein × symptom/cluster tests",
      tag_levels = "A",
      theme = theme(
        plot.title    = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 11, colour = "grey40")
      )
    )
  
  print(p_combined)
  
 # ggsave("FDR_heatmap_combined.png",  p_combined, width = 10, height = 10, dpi = 300)
 # ggsave("FDR_heatmap_combined.pdf", p_combined, width = 10, height = 10)
}
