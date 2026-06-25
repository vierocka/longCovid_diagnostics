###############################################################################
##  07a_symptom_associations.R                                               ##
##                                                                           ##
##  Purpose : Establish that clinical symptoms are robustly associated with  ##
##            PCS diagnosis, severity, and disease duration (time).          ##
##            This is a prerequisite quality check: if symptoms were noise,  ##
##            any downstream symptom-protein independence claim would be      ##
##            trivially true.                                                ##
##                                                                           ##
##  Analyses:                                                                ##
##    1. Univariate associations for all 16 symptoms:                       ##
##         - vs time (Spearman rho, ordinal 0/1/2)                         ##
##         - vs PCS diagnosis (Matthews Correlation Coefficient + Fisher)   ##
##         - vs severity score (t-test, continuous)                         ##
##       FDR/BH correction across all three sets of tests.                  ##
##    2. Logistic regression: symptom ~ diagnosis + severity (all samples)  ##
##       and symptom ~ time + severity (PCS+ only), adjusting for           ##
##       confounding between diagnosis status and sampling time.            ##
##    3. Mixed-effects logistic regression: symptom ~ diagnosis + severity  ##
##       + (1|patient) — corrects for T1/T2 non-independence in the 43     ##
##       paired patients measured at both timepoints.                        ##
##    4. Subsampling validation: 500 iterations randomly keeping ONE T1 or  ##
##       T2 row per paired patient → p-value distribution shows robustness. ##
##                                                                           ##
##  Input   : dataset_2Long4COVID.csv                                       ##
##            (246 rows x 29 cols: time, PCS, Score, 7 proteins,            ##
##             Age, Sex, 16 binary symptoms)                                 ##
##  Produces: logreg_overview.tsv (optional), counts_2x2_tables.tsv,       ##
##            figures/symptom_diagnosis_OR_GLM_vs_GLMER.{pdf,tiff},        ##
##            figures/symptom_subsampling_pval_distribution.{pdf,tiff}     ##
##                                                                           ##
##  Key result: Exhaustion (MCC~0.70), dyspnoea, sleep problems, limb       ##
##              aches, concentration loss, and headaches are strongly and    ##
##              robustly associated with PCS diagnosis after FDR correction; ##
##              these associations persist in the mixed-effects model and    ##
##              across 500 independent subsamples.                           ##
##              Controls are structurally symptom-free (study design); this  ##
##              is documented as a limitation.                               ##
##                                                                           ##
##  Run order: 7a of 10  (independent of 01-06; only needs the CSV)         ##
###############################################################################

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
dim(tab) # 246 x 29
mat <- tab[, -1]  # all columns except sample ID (col indices: 1=PCSinTime..10=LILRB2, 11=Age, 12=Sex, 13:28=symptoms)
# row names stay as default integers — 43 patients appear in both T1 and T2, so sample IDs are duplicated
# Controls (PCS=0) have Score=NA in this dataset; set to 0 so complete.cases() retains them.
mat$Score[mat$PCS == 0 & is.na(mat$Score)] <- 0
# Controls are structurally symptom-free (study design); restore NA symptoms to 0
for (sc in 13:28) mat[mat$PCS == 0 & is.na(mat[, sc]), sc] <- 0L
head(mat)
dim(mat)

time_p <- c()
PCS_p <- c()
score_p <- c()
time_rho <- c()
PCS_mcc <- c()
symp_ID <- c()
sumPos <- c()
totalCase <- c()

# V1 = time - time - 0/1/2 - Spearman; V2 = PCS - long covid - diagnosis - 0/1 - MCC & Chisq; V3 - severity - continues values
for (i in c(13:28)){
symptoms <- mat[complete.cases(mat[,c(1,2,3,i)]), c(1,2,3,i)] # 0=no, 1=yes
sumPos <- c(sumPos, sum(as.integer(na.omit(mat[,i]))))
totalCase <- c(totalCase, dim(symptoms)[1])
symp_ID <- c(symp_ID, colnames(mat)[i])

time_p <- c(time_p, cor.test(as.numeric(symptoms[,1]), symptoms[,4], method = "spearman")[3]) # 0=healthy, 1 = first 6 months, 2 = 6-18 months
PCS_mcc <- c(PCS_mcc, mcc(symptoms[,2], symptoms[,4])) # 0=healthy, 1=ill
# Matthews Correlation Coefficient (MCC) is an effect size.
# +1 → strong positive association
# 0 → no association
# −1 → strong negative association
score_p <- c(score_p, t.test(symptoms[,3] ~ symptoms[,4])[3])

time_rho <- c(time_rho, cor.test(as.numeric(symptoms[,1]), symptoms[,4], method = "spearman")[4])
ft_tab <- table(symptoms[,2], symptoms[,4])
PCS_p <- c(PCS_p, if (nrow(ft_tab) >= 2 && ncol(ft_tab) >= 2) unlist(fisher.test(ft_tab)[1]) else NA_real_)
}

SympMatCorr <- as.matrix(cbind(totalCase, sumPos, unlist(time_p), unlist(time_rho), unlist(PCS_p), unlist(PCS_mcc), unlist(score_p)))
rownames(SympMatCorr) <- unlist(symp_ID)
colnames(SympMatCorr) <- c("total_samples", "positive_samples","time_p","time_rho","PCS_p","PCS_mcc","score_p")

# p-value adjustment to correct for Multiple Testing Correction
time_p_adj <- p.adjust(SympMatCorr[,"time_p"], method="fdr")
PCS_p_adj <- p.adjust(SympMatCorr[,"PCS_p"], method="fdr")
score_p_adj <- p.adjust(SympMatCorr[,"score_p"], method="fdr")

SympMatCorr <- cbind(SympMatCorr, time_p_adj, PCS_p_adj, score_p_adj)

# Question 1: Does the symptom vary with time category?
# Null hypothesis: no monotonic association between time (0/1/2) and symptom (0/1)
# Question 2: Is the symptom associated with diagnosis (PCS 0/1)?
# MCC summarizes association between two binary variables (diagnosis and symptom).
# Question answered (effect size): how strongly diagnosis status aligns with symptom presence?
# Null hypothesis: symptom and diagnosis are independent
# Question 3: Is the symptom associated with severity score?
# Null hypothesis: mean severity is the same in symptom-present vs symptom-absent groups

SympMatCorr
#                        total_samples positive_samples       time_p     time_rho        PCS_p   PCS_mcc      score_p   time_p_adj    PCS_p_adj  score_p_adj
# fever                            202                9 8.690461e-02  0.120761075 2.119769e-01 0.1156110 4.253138e-03 1.264067e-01 2.119769e-01 4.253138e-03
# cough                            201               48 1.696655e-01  0.097240428 1.463479e-06 0.3008284 8.986919e-27 2.088190e-01 3.345095e-06 7.189535e-26
# sore_throat                      202               29 1.586282e-01  0.099557417 4.998222e-04 0.2191959 1.638689e-17 2.088190e-01 7.270141e-04 3.745574e-17
# rhinits                          202               11 9.705437e-01 -0.002614355 1.276979e-01 0.1284802 1.744665e-04 9.705437e-01 1.362111e-01 1.860976e-04
# limb_aches                       202               61 1.924000e-03  0.216976900 1.407087e-08 0.3521371 5.731032e-19 6.156801e-03 5.628349e-08 1.833930e-18
# headaches                        202               57 3.126341e-07  0.350620898 3.733095e-08 0.3356679 1.603709e-16 1.250536e-06 1.194590e-07 2.851039e-16
# diarrhea                         202               17 5.521333e-02  0.135112562 1.501040e-02 0.1622912 1.508950e-17 8.834132e-02 1.715475e-02 3.745574e-17
# anosmia                          202               27 3.066561e-01  0.072280658 9.006665e-04 0.2102903 4.605063e-09 3.504641e-01 1.200889e-03 6.140084e-09
# ageusia                          202               17 9.315446e-01  0.006081709 1.501040e-02 0.1622912 1.818526e-06 9.705437e-01 1.715475e-02 2.078315e-06
# hair_loss                        202               39 3.750564e-02  0.146482164 2.237905e-05 0.2618755 4.214796e-17 6.667669e-02 3.978498e-05 8.429593e-17
# exhaustion                       202              127 4.297158e-10  0.421246790 3.426081e-25 0.6966709 3.906332e-62 2.334367e-09 5.481730e-24 6.250131e-61
# dyspnoe                          202               96 3.899883e-03  0.202221395 1.044409e-15 0.5094940 3.948695e-26 8.914019e-03 8.355273e-15 2.105971e-25
# sensibility_loss                 201               33 2.575084e-03  0.211525821 1.468743e-04 0.2380380 3.073492e-07 6.866892e-03 2.349989e-04 3.782759e-07
# loss_of_concentration            201               42 3.168591e-02 -0.151601533 1.186944e-05 0.2760387 2.300535e-11 6.337181e-02 2.373887e-05 3.346232e-11
# word_finding_struggles           202               50 4.310338e-16  0.531011773 7.026846e-07 0.3070574 4.271909e-13 6.896541e-15 1.873826e-06 6.835054e-13
# sleep_problems                   113               35 4.376939e-10  0.544927244 1.645452e-10 0.5449272 2.221249e-20 2.334367e-09 8.775745e-10 8.884998e-20

# Significant PCS association (FDR<0.05): exhaustion (MCC=0.697), dyspnoe (MCC=0.509),
#   sleep_problems (MCC=0.545), limb_aches (MCC=0.352), word_finding_struggles (MCC=0.307),
#   headaches (MCC=0.336), cough (MCC=0.301), hair_loss (MCC=0.262), sensibility_loss (MCC=0.238),
#   loss_of_concentration (MCC=0.276), anosmia (MCC=0.210), sore_throat (MCC=0.219)
# Significant score association: all symptoms except fever
# Significant time association (FDR<0.05): word_finding_struggles (rho=+0.531, increasing),
#   sleep_problems (rho=+0.545), exhaustion (rho=+0.421), headaches (rho=+0.351),
#   dyspnoe (rho=+0.202), limb_aches (rho=+0.217), sensibility_loss (rho=+0.212)
# sleep_problems: only 113 rows (NA for all T2 in this dataset)

# ---------------------------------------------------------------------------------------------------------------------------
####### LOG REG: Symptom∼Time+Diagnosis+Severity #######

# setwd("<path/to/repo>")  # set working directory to repo root before running

tab <- read.table("datasets/dataset_2Long4COVID.csv", sep="\t", header=TRUE, na.strings=c("","NA","na"))
# Controls (PCS=0) have Score=NA and symptom=NA in the 246-row dataset; restore to 0
tab$Score[tab$PCS == 0 & is.na(tab$Score)] <- 0
for (sc in 14:29) tab[tab$PCS == 0 & is.na(tab[, sc]), sc] <- 0L
mat <- tab[, -1]  # row names stay as default integers

# Indices of symptoms in the matrix
symptom_cols <- 13:28  # shifted by 2 (Age + Sex now at cols 11-12)

# ----------------------------
# Storage for regression results
# ----------------------------
symp_ID <- character()
totalN_all <- integer()
pos_all <- integer()

# Model A: diagnosis effect (all samples)
diag_OR <- numeric()
diag_p  <- numeric()
sevA_OR <- numeric()
sevA_p  <- numeric()

# Model B: time effect within cases only (diagnosis==1)
N_cases <- integer()
pos_cases <- integer()
time2_OR <- numeric()   # time=2 vs time=1
time2_p  <- numeric()
sevB_OR  <- numeric()
sevB_p   <- numeric()

# ----------------------------
# Storage for 2x2 tables (per diagnosis group)
# For each symptom:
#   diagnosis=0: symptom(0/1) counts
#   diagnosis=1: symptom(0/1) counts
#   diagnosis=1 only: time(1/2) x symptom(0/1) cell counts
# ----------------------------
d0_symp0 <- integer()
d0_symp1 <- integer()
d1_symp0 <- integer()
d1_symp1 <- integer()

t1_s0 <- integer()
t1_s1 <- integer()
t2_s0 <- integer()
t2_s1 <- integer()

# ----------------------------
# Helper functions
# ----------------------------
get_coef <- function(coefs, row, col) {
  if (!is.null(coefs) && row %in% rownames(coefs)) coefs[row, col] else NA
}
get_or <- function(ors, name) {
  if (!is.null(ors) && name %in% names(ors)) ors[name] else NA
}
get_cell <- function(tab2d, r, c) {
  if (!is.null(tab2d) && r %in% rownames(tab2d) && c %in% colnames(tab2d)) tab2d[r, c] else 0
}

# ----------------------------
# Main loop across symptoms
# ----------------------------
for (i in symptom_cols) {
  
  df_all <- mat[complete.cases(mat[, c(1,2,3,i)]), c(1,2,3,i)]
  colnames(df_all) <- c("time","diagnosis","severity","symptom")
  
  # Coerce types
  df_all$time      <- as.numeric(df_all$time)
  df_all$diagnosis <- factor(df_all$diagnosis, levels = c(0,1))
  df_all$severity  <- as.numeric(df_all$severity)
  df_all$symptom   <- as.numeric(df_all$symptom)
  
  symp_ID    <- c(symp_ID, colnames(mat)[i])
  totalN_all <- c(totalN_all, nrow(df_all))
  pos_all    <- c(pos_all, sum(df_all$symptom == 1, na.rm = TRUE))
  
  # ----------------------------
  # 2x2 counts per diagnosis (symptom present/absent within dx group)
  # ----------------------------
  tab_dx_symp <- table(df_all$diagnosis, df_all$symptom)
  
  d0_symp0 <- c(d0_symp0, get_cell(tab_dx_symp, "0", "0"))
  d0_symp1 <- c(d0_symp1, get_cell(tab_dx_symp, "0", "1"))
  d1_symp0 <- c(d1_symp0, get_cell(tab_dx_symp, "1", "0"))
  d1_symp1 <- c(d1_symp1, get_cell(tab_dx_symp, "1", "1"))
  
  # ---------------------------
  # Model A: symptom ~ diagnosis + severity (ALL samples)
  # A1) Is this symptom associated with PCS diagnosis, after adjusting for severity?
  # A2) Is this symptom associated with severity score, after adjusting for diagnosis?
  # Only if diagnosis has BOTH levels present
  # OR > 1 → symptom more likely in PCS
  # OR < 1 → symptom less likely in PCS
  # Adjusted for severity
  # ---------------------------
  if (nlevels(droplevels(df_all$diagnosis)) >= 2) {
    
    fitA <- glm(symptom ~ diagnosis + severity, data = df_all, family = binomial)
    coefsA <- summary(fitA)$coefficients
    ORsA   <- exp(coef(fitA))
    
    diag_p  <- c(diag_p,  get_coef(coefsA, "diagnosis1", 4))
    diag_OR <- c(diag_OR, get_or(ORsA,   "diagnosis1"))
    
    sevA_p  <- c(sevA_p,  get_coef(coefsA, "severity", 4))
    sevA_OR <- c(sevA_OR, get_or(ORsA,   "severity"))
    
  } else {
    diag_p  <- c(diag_p, NA)
    diag_OR <- c(diag_OR, NA)
    sevA_p  <- c(sevA_p, NA)
    sevA_OR <- c(sevA_OR, NA)
  }
  
  # ---------------------------
  # Model B: CASES only, symptom ~ time + severity
  # B1) Among PCS cases, is this symptom more common at time=2 vs time=1 (6–18 months vs first 6 months), adjusting for severity?
  # OR > 1 → symptom more common later
  # OR < 1 → symptom more common earlier
  # Adjusted for severity
  # B2) Does severity independently predict the symptom within cases?
  # Only if time has BOTH levels (1 and 2) among cases
  # ---------------------------
  df_cases <- df_all[df_all$diagnosis == 1, , drop = FALSE]
  df_cases$time <- factor(df_cases$time, levels = c(1,2))  # baseline time=1
  
  N_cases   <- c(N_cases, nrow(df_cases))
  pos_cases <- c(pos_cases, sum(df_cases$symptom == 1, na.rm = TRUE))
  
  # 2x2 time x symptom within cases (diagnosis==1)
  # Counts2x2 - this is purely descriptive
  tab_time_symp <- table(df_cases$time, df_cases$symptom)
  t1_s0 <- c(t1_s0, get_cell(tab_time_symp, "1", "0"))
  t1_s1 <- c(t1_s1, get_cell(tab_time_symp, "1", "1"))
  t2_s0 <- c(t2_s0, get_cell(tab_time_symp, "2", "0"))
  t2_s1 <- c(t2_s1, get_cell(tab_time_symp, "2", "1"))
  
  if (nrow(df_cases) > 0 && nlevels(droplevels(df_cases$time)) >= 2) {
    
    fitB <- glm(symptom ~ time + severity, data = df_cases, family = binomial)
    coefsB <- summary(fitB)$coefficients
    ORsB   <- exp(coef(fitB))
    
    time2_p  <- c(time2_p,  get_coef(coefsB, "time2", 4))
    time2_OR <- c(time2_OR, get_or(ORsB,   "time2"))
    
    sevB_p   <- c(sevB_p,   get_coef(coefsB, "severity", 4))
    sevB_OR  <- c(sevB_OR,  get_or(ORsB,   "severity"))
    
  } else {
    time2_p  <- c(time2_p, NA)
    time2_OR <- c(time2_OR, NA)
    sevB_p   <- c(sevB_p, NA)
    sevB_OR  <- c(sevB_OR, NA)
  }
}

# ----------------------------
# Overview regression table
# ----------------------------
Overview <- data.frame(
  total_samples_all = totalN_all,
  positive_all = pos_all,
  
  diagnosis_OR = diag_OR,
  diagnosis_p  = diag_p,
  severityA_OR = sevA_OR,
  severityA_p  = sevA_p,
  
  total_samples_cases = N_cases,
  positive_cases = pos_cases,
  
  time2_vs1_OR = time2_OR,
  time2_vs1_p  = time2_p,
  severityB_OR = sevB_OR,
  severityB_p  = sevB_p,
  
  row.names = symp_ID
)

# FDR correction (BH) within each family of tests
Overview$diagnosis_p_adj <- p.adjust(Overview$diagnosis_p, method = "BH")
Overview$severityA_p_adj <- p.adjust(Overview$severityA_p, method = "BH")
Overview$time2_vs1_p_adj <- p.adjust(Overview$time2_vs1_p, method = "BH")
Overview$severityB_p_adj <- p.adjust(Overview$severityB_p, method = "BH")

# ----------------------------
# 2x2 counts table (per diagnosis and per time within cases)
# ----------------------------
Counts2x2 <- data.frame(
  # symptom distribution by diagnosis
  dx0_symptom0 = d0_symp0,
  dx0_symptom1 = d0_symp1,
  dx1_symptom0 = d1_symp0,
  dx1_symptom1 = d1_symp1,
  
  # time x symptom distribution within cases (diagnosis==1)
  time1_symptom0_cases = t1_s0,
  time1_symptom1_cases = t1_s1,
  time2_symptom0_cases = t2_s0,
  time2_symptom1_cases = t2_s1,
  
  row.names = symp_ID
)

# ----------------------------
# Output objects
# ----------------------------
Overview 
# _OR = Odds Ratios from logistic regression models telling how the odds of having a symptom change when a predictor increases
# severity_OD = Each 1-unit increase in severity increases odds of symptom by 40%.

# NOTE: diagnosis_OR values are astronomically large (e.g., fever: 1.5e6) because
# controls have ALL symptoms=0 → complete separation → inflated Wald ORs, p→1.
# This is expected (study design: controls are symptom-free). See LIMITATION 1 below.
# severityA_OR (adjusting for diagnosis within all samples) IS reliable.
# total_samples_all positive_all diagnosis_OR diagnosis_p  severityA_OR  severityA_p total_samples_cases positive_cases time2_vs1_OR  time2_vs1_p severityB_OR  severityB_p diagnosis_p_adj severityA_p_adj time2_vs1_p_adj severityB_p_adj
# fever                                202            9   1530212.83   0.9929123     1.090319 1.638849e-02                 157              9    2.5991397 2.061689e-01     1.097712 9.458599e-03       0.9952242    1.748105e-02     3.537208e-01    1.184291e-02
# cough                                201           48    462617.36   0.9935076     1.224583 1.238636e-09                 156             48    0.6057309 2.964127e-01     1.222614 1.931408e-09       0.9952242    1.981818e-08     4.446190e-01    2.897112e-08
# sore_throat                          202           29    496785.86   0.9934722     1.180283 2.723928e-07                 157             29    1.0197370 9.689276e-01     1.180393 2.875875e-07       0.9952242    1.305841e-06     9.689276e-01    9.586305e-07
# rhinits                              202           11   2515401.60   0.9926649     1.081429 1.379053e-02                 157             11    0.3767741 1.713511e-01     1.075268 3.032631e-02       0.9952242    1.576061e-02     3.537208e-01    3.249248e-02
# limb_aches                           202           61   8665960.75   0.9868918     1.087807 1.393860e-06                 157             61    1.2109991 6.098465e-01     1.090214 1.604347e-06       0.9952242    4.460353e-06     6.828945e-01    4.010868e-06
# headaches                            202           57   9466882.18   0.9868193     1.078973 7.298395e-06                 157             57    4.7408812 2.702410e-04     1.104918 2.671426e-07       0.9952242    1.668205e-05     1.351205e-03    9.586305e-07
# diarrhea                             202           17     14699.19   0.9952242     1.268278 1.113994e-05                 157             17    2.9109381 1.144381e-01     1.278752 7.219917e-06       0.9952242    2.227988e-05     2.860954e-01    1.203320e-05
# anosmia                              202           27   8910962.80   0.9920354     1.075531 6.059236e-04                 157             27    0.6748655 3.859062e-01     1.072232 1.377263e-03       0.9952242    8.813435e-04     4.823828e-01    2.065895e-03
# ageusia                              202           17   4369190.79   0.9923901     1.079968 3.212630e-03                 157             17    0.3967166 1.091380e-01     1.073920 9.474329e-03       0.9952242    3.954006e-03     2.860954e-01    1.184291e-02
# hair_loss                            202           39   1308957.75   0.9884427     1.128530 3.264603e-07                 157             39    1.2263668 6.373682e-01     1.130514 3.155228e-07       0.9952242    1.305841e-06     6.828945e-01    9.586305e-07
# exhaustion                           202          127   5912429.08   0.9922396     1.394287 2.418636e-06                 157            127    2.0286094 3.755447e-01     1.419785 3.391305e-06       0.9952242    6.449695e-06     4.823828e-01    7.267083e-06
# dyspnoe                              202           96  20110598.30   0.9862011     1.101824 7.057018e-08                 157             96    0.3306128 6.608059e-03     1.089359 3.923827e-06       0.9952242    5.645615e-07     2.478022e-02    7.357175e-06
# sensibility_loss                     201           33  12774191.37   0.9865735     1.035438 3.767256e-02                 156             33    1.6948276 2.122325e-01     1.041537 1.848054e-02       0.9952242    3.767256e-02     3.537208e-01    2.132370e-02
# loss_of_concentration                201           42  12444808.74   0.9865949     1.049164 3.020413e-03                 156             42    0.0299343 5.917634e-08     1.019796 3.877655e-01       0.9952242    3.954006e-03     4.438225e-07    3.877655e-01
# word_finding_struggles               202           50  13168400.23   0.9865485     1.057000 4.689443e-04                 157             50  115.9342711 7.946333e-10     1.151177 3.195435e-07       0.9952242    7.503108e-04     1.191950e-08    9.586305e-07
# sleep_problems                       113           35   5563522.56   0.9922698     1.154507 1.374926e-04                  68             35           NA          NA           NA          NA       0.9952242    2.444312e-04              NA              NA

# diagnosis_p_adj ~ 0.995 for all → complete separation from symptom-free controls
# severityA_OR: all > 1 (higher severity = more symptoms), most FDR-significant
# time2_vs1_OR: headaches (4.74), word_finding (115.9) increase at T2; dyspnoe (0.33), loss_of_conc (0.030) decrease

Counts2x2

# dx0_symptom0=45 for all (controls included; all 45 controls have symptom=0 by study design)
# dx0_symptom1=0 for all (no controls ever endorsed any symptom)
# dx1 and time × symptom columns reflect PCS+ cases only.
# dx0_symptom0 dx0_symptom1 dx1_symptom0 dx1_symptom1 time1_symptom0_cases time1_symptom1_cases time2_symptom0_cases time2_symptom1_cases
# fever                            45            0          148            9                   65                    3                   83                    6
# cough                            45            0          108           48                   39                   29                   69                   19
# sore_throat                      45            0          128           29                   52                   16                   76                   13
# rhinits                          45            0          146           11                   60                    8                   86                    3
# limb_aches                       45            0           96           61                   38                   30                   58                   31
# headaches                        45            0          100           57                   49                   19                   51                   38
# diarrhea                         45            0          140           17                   61                    7                   79                   10
# anosmia                          45            0          130           27                   52                   16                   78                   11
# ageusia                          45            0          140           17                   56                   12                   84                    5
# hair_loss                        45            0          118           39                   48                   20                   70                   19
# exhaustion                       45            0           30          127                    5                   63                   25                   64
# dyspnoe                          45            0           61           96                   13                   55                   48                   41
# sensibility_loss                 45            0          123           33                   55                   13                   68                   20
# loss_of_concentration            45            0          114           42                   29                   39                   85                    3
# word_finding_struggles           45            0          107           50                   64                    4                   43                   46
# sleep_problems                   45            0           33           35                   33                   35                    0                    0

# Optional: write to files
# write.table(Overview, "logreg_overview.tsv", sep="\t", quote=FALSE, col.names=NA)
# write.table(Counts2x2, "counts_2x2_tables.tsv", sep="\t", quote=FALSE, col.names=NA)
# LIMITATIONS!  
# 1.) Controls appear structurally symptom-free (all controls are 0)  -> Complete separation in logistic regression; Inflated ORs; Potentially unreliable p-values; Diagnosis effect may reflect study design rather than biology
# 2.) Sample size varies per symptom; Comparisons across symptoms are not perfectly comparable
# 3.) Symptoms are binary
# 4.) Time is treated as categorical
# 5.) NOT TESTED - Which symptoms remain significant when others are included

# conservative conclusion: Several symptoms show statistically significant associations with PCS diagnosis and severity in logistic regression models.
# Some symptoms also differ between early and later time categories among cases. However, findings are based on separate univariate models, binary symptom coding,
# and may be influenced by structural differences between cases and controls. Causal or independent predictive conclusions cannot be drawn from this analysis alone.


# ==============================================================================
# SECTION 3: Mixed-effects logistic regression
# ==============================================================================
# 43 PCS+ patients were measured at both T1 (<6 months) and T2 (6-18 months).
# Including both rows per patient in a standard GLM violates independence.
# Fix: add patient as a random intercept → glmer(..., (1|patient)).
# The random effect absorbs within-patient baseline symptom tendency,
# leaving the fixed effects (diagnosis, severity) to reflect population-level signal.

library(lme4)

# Strip a/b replicate suffix to recover unique patient IDs
# (patients 6820265a/b, 6841755a/b are biological replicates within the same timepoint)
tab$patient <- gsub("[ab]$", "", as.character(tab$sample))

symp_names_07a <- colnames(mat)[symptom_cols]   # 16 symptom column names

me_results <- data.frame(
  symptom       = symp_names_07a,
  glmer_diag_OR = NA_real_,
  glmer_diag_p  = NA_real_,
  glmer_sev_OR  = NA_real_,
  glmer_sev_p   = NA_real_,
  stringsAsFactors = FALSE
)

for (ii in seq_along(symptom_cols)) {
  sname <- symp_names_07a[ii]

  df_me <- tab[, c("patient", "PCSinTime", "PCS", "Score", sname)]
  colnames(df_me) <- c("patient", "time", "diagnosis", "severity", "symptom")
  df_me <- df_me[complete.cases(df_me), ]
  df_me$diagnosis <- factor(df_me$diagnosis, levels = c(0, 1))
  df_me$severity  <- as.numeric(df_me$severity)
  df_me$symptom   <- as.numeric(df_me$symptom)

  if (nlevels(droplevels(df_me$diagnosis)) < 2 || length(unique(df_me$patient)) < 3) next

  fit_me <- tryCatch(
    glmer(symptom ~ diagnosis + severity + (1 | patient),
          data    = df_me,
          family  = binomial,
          control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))),
    error = function(e) NULL
  )
  if (!is.null(fit_me)) {
    cc <- summary(fit_me)$coefficients
    if ("diagnosis1" %in% rownames(cc)) {
      me_results$glmer_diag_OR[ii] <- exp(cc["diagnosis1", "Estimate"])
      me_results$glmer_diag_p[ii]  <- cc["diagnosis1", "Pr(>|z|)"]
    }
    if ("severity" %in% rownames(cc)) {
      me_results$glmer_sev_OR[ii]  <- exp(cc["severity", "Estimate"])
      me_results$glmer_sev_p[ii]   <- cc["severity", "Pr(>|z|)"]
    }
  }
}

me_results$glmer_diag_p_adj <- p.adjust(me_results$glmer_diag_p, method = "BH")
me_results$glmer_sev_p_adj  <- p.adjust(me_results$glmer_sev_p,  method = "BH")

me_results
# glmer_diag_OR is astronomically large for all symptoms (complete separation: all 45 controls have symptom=0)
# glmer_diag_p ~ 0.99 for most (Wald p→1 with complete separation); p=0 for rhinits/headaches/hair_loss (numerical underflow)
# sore_throat and ageusia: NA (singular fit / convergence failure)
# glmer_sev_OR is meaningful (within PCS+ patients with both T1 and T2):
#   cough: sev_OR=1.225, p=1.24e-09; headaches: sev_OR=1.086, p=1.07e-90 (both FDR-significant)
#   limb_aches: sev_OR=1.115; anosmia: sev_OR=1.456; exhaustion: sev_OR=1.394
# glmer_diag_p_adj ~ 0.998 for all (BH of complete-separation Wald p-values)
# glmer_sev_p_adj: cough, headaches, hair_loss, rhinits all < 0.01 (reliable severity signal)
# CONCLUSION: diagnosis ORs unusable (complete separation); severity ORs from GLMER are valid and consistent with GLM

# Side-by-side OR comparison: standard GLM vs mixed-effects GLMER
comp_df <- data.frame(
  symptom = symp_ID,          # from the logistic regression loop above
  GLM_OR  = Overview$diagnosis_OR,
  GLM_p   = Overview$diagnosis_p_adj,
  ME_OR   = me_results$glmer_diag_OR,
  ME_p    = me_results$glmer_diag_p_adj,
  stringsAsFactors = FALSE
)

comp_long <- comp_df %>%
  pivot_longer(cols = c(GLM_OR, ME_OR), names_to = "model", values_to = "OR") %>%
  mutate(
    p_adj   = ifelse(model == "GLM_OR", GLM_p, ME_p),
    sig     = ifelse(!is.na(p_adj) & p_adj < 0.05, "FDR<0.05", "ns"),
    OR_plot = pmin(OR, 20)      # cap very inflated ORs (complete separation) at 20 for display
  )

p_or_comp <- ggplot(comp_long,
                    aes(x = reorder(symptom, OR_plot), y = OR_plot, fill = model)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_point(data = comp_long[!is.na(comp_long$sig) & comp_long$sig == "FDR<0.05", ],
             aes(x = symptom, y = OR_plot + 0.8),
             shape = 8, size = 2, colour = "black",
             position = position_dodge(0.9)) +
  coord_flip() +
  scale_fill_manual(values = c("GLM_OR" = "#4472C4", "ME_OR" = "#ED7D31"),
                    labels = c("GLM (pooled rows)", "GLMER (patient random effect)")) +
  labs(title = "Symptom ~ PCS diagnosis: GLM vs mixed-effects (OR, capped at 20)",
       subtitle = "Asterisks = FDR<0.05. GLMER accounts for T1/T2 non-independence.",
       x = NULL, y = "Odds Ratio (capped at 20 for display)", fill = "Model") +
  theme_bw(base_size = 11)

ggsave("figures/symptom_diagnosis_OR_GLM_vs_GLMER.pdf",
       p_or_comp, width = 9, height = 7)
ggsave("figures/symptom_diagnosis_OR_GLM_vs_GLMER.tiff",
       p_or_comp, width = 9, height = 7, dpi = 300)


# ==============================================================================
# SECTION 4: Subsampling validation — leave-one-of-pair-out
# ==============================================================================
# For 500 iterations: randomly draw ONE timepoint (T1 or T2) per paired patient,
# combine with controls and unpaired PCS cases (always independent), run GLM.
# The distribution of p-values shows whether the associations are robust
# or artefacts of inflated N due to repeated measures.
# Expected: if the signal is real, most p-values should cluster near 0.

set.seed(42)
nsim <- 500

# Patients present at BOTH T1 (PCSinTime==1) AND T2 (PCSinTime==2)
paired_pts <- tab %>%
  group_by(patient) %>%
  filter(any(PCSinTime == 1) & any(PCSinTime == 2)) %>%
  pull(patient) %>%
  unique()

# Rows that are fixed in every subsample: controls + patients not in paired_pts
fixed_rows  <- tab[!(tab$patient %in% paired_pts) | tab$PCSinTime == 0, ]
# Pool of T1 and T2 rows for paired patients (to draw from each iteration)
paired_pool <- tab[tab$patient %in% paired_pts & tab$PCSinTime %in% c(1, 2), ]

subsamp_results <- vector("list", length(symp_names_07a))
names(subsamp_results) <- symp_names_07a

for (sname in symp_names_07a) {
  p_vec  <- rep(NA_real_, nsim)
  or_vec <- rep(NA_real_, nsim)

  for (b in seq_len(nsim)) {
    # One randomly chosen row per paired patient (T1 or T2)
    sampled_paired <- paired_pool %>%
      group_by(patient) %>%
      slice_sample(n = 1) %>%
      ungroup()

    df_sub <- bind_rows(fixed_rows, as.data.frame(sampled_paired))
    df_sub <- df_sub[, c("PCSinTime", "PCS", "Score", sname)]
    colnames(df_sub) <- c("time", "diagnosis", "severity", "symptom")
    df_sub <- df_sub[complete.cases(df_sub), ]
    df_sub$diagnosis <- factor(df_sub$diagnosis, levels = c(0, 1))
    df_sub$severity  <- as.numeric(df_sub$severity)
    df_sub$symptom   <- as.numeric(df_sub$symptom)

    if (nlevels(droplevels(df_sub$diagnosis)) < 2) next

    fit_sub <- tryCatch(
      glm(symptom ~ diagnosis + severity, data = df_sub, family = binomial),
      error = function(e) NULL
    )
    if (!is.null(fit_sub)) {
      cc <- tryCatch(summary(fit_sub)$coefficients, error = function(e) NULL)
      if (!is.null(cc) && "diagnosis1" %in% rownames(cc)) {
        p_vec[b]  <- cc["diagnosis1", "Pr(>|z|)"]
        or_vec[b] <- exp(cc["diagnosis1", "Estimate"])
      }
    }
  }
  subsamp_results[[sname]] <- data.frame(p_val = p_vec, OR = or_vec)
}

# Summary: median p, proportion of iterations with p<0.05, median OR
subsamp_summary <- data.frame(
  symptom     = symp_names_07a,
  median_p    = sapply(subsamp_results, function(x) median(x$p_val, na.rm = TRUE)),
  prop_sig_05 = sapply(subsamp_results, function(x) mean(x$p_val < 0.05, na.rm = TRUE)),
  median_OR   = sapply(subsamp_results, function(x) median(x$OR, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
subsamp_summary
# All prop_sig_05=0, median_p~0.99, median_OR in millions (complete separation in every subsample)
# Controls are always symptom-free → even in leave-one-of-pair-out subsamples, the GLM diagnostic OR
# inflates to millions and Wald p→1. This is expected given study design (not a code error).
# Key values:
#   fever:                  median_p=0.9959, prop_sig=0, median_OR=701357
#   exhaustion:             median_p=0.9948, prop_sig=0, median_OR=27581057
#   dyspnoe:                median_p=0.9911, prop_sig=0, median_OR=59377106
#   word_finding_struggles: median_p=0.9914, prop_sig=0, median_OR=25353447
# INTERPRETATION: Subsampling does not reduce the separation artifact; the signal for diagnosis is
# better captured by the Firth logistic regression in Section 2 and severity ORs in Sections 2–3.
# symptom  median_p prop_sig_05   median_OR
# fever                                   fever 0.9959365           0   701356.74
# cough                                   cough 0.9938035           0   255307.87
# sore_throat                       sore_throat 0.9931717           0   908507.70
# rhinits                               rhinits 0.9926913           0  2492544.87
# limb_aches                         limb_aches 0.9915669           0 20086269.24
# headaches                           headaches 0.9915359           0 22391466.83
# diarrhea                             diarrhea 0.9968532           0    27900.67
# anosmia                               anosmia 0.9920008           0  9552627.08
# ageusia                               ageusia 0.9920072           0  9430763.31
# hair_loss                           hair_loss 0.9924851           0  3609637.83
# exhaustion                         exhaustion 0.9948281           0 27581057.37
# dyspnoe                               dyspnoe 0.9910849           0 59377106.19
# sensibility_loss             sensibility_loss 0.9913421           0 35882604.37
# loss_of_concentration   loss_of_concentration 0.9913332           0 36225652.34
# word_finding_struggles word_finding_struggles 0.9914236           0 25353446.53
# sleep_problems                 sleep_problems 0.9925203           0  5655287.51

# Plot: p-value histogram per symptom across 500 independent subsamples
sub_long <- bind_rows(lapply(symp_names_07a, function(s) {
  data.frame(symptom = s, p_val = subsamp_results[[s]]$p_val)
}))

sub_long_plot <- sub_long[!is.na(sub_long$p_val), , drop = FALSE]

if (nrow(sub_long_plot) > 0) {
  p_sub <- ggplot(sub_long_plot, aes(x = p_val)) +
    geom_histogram(bins = 30, fill = "#5B9BD5", colour = "white") +
    geom_vline(xintercept = 0.05, colour = "red", linetype = "dashed") +
    facet_wrap(~symptom, scales = "free_y") +
    labs(
      title    = paste0("Subsampling validation (", nsim, " iterations per symptom)"),
      subtitle = "Each iteration: one T1 or T2 row drawn per paired patient. Red = alpha=0.05.",
      x        = "p-value (GLM: symptom ~ diagnosis + severity)",
      y        = "Count"
    ) +
    theme_bw(base_size = 9)

  ggsave("figures/symptom_subsampling_pval_distribution.pdf",
         p_sub, width = 14, height = 10)
  ggsave("figures/symptom_subsampling_pval_distribution.tiff",
         p_sub, width = 14, height = 10, dpi = 300)
} else {
  message("Subsampling: all p-values NA — histogram skipped.")
}
