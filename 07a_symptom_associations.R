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
##                                                                           ##
##  Input   : longcovid_extended_table.csv                                  ##
##            (246 patients x 27 cols: time, PCS, Score, 7 proteins,        ##
##             16 binary symptoms)                                           ##
##  Produces: logreg_overview.tsv (optional), counts_2x2_tables.tsv        ##
##                                                                           ##
##  Key result: Exhaustion (MCC~0.70), dyspnoea, sleep problems, limb       ##
##              aches, concentration loss, and headaches are strongly and    ##
##              robustly associated with PCS diagnosis after FDR correction. ##
##              Controls are structurally symptom-free (study design); this  ##
##              is documented as a limitation.                               ##
##                                                                           ##
##  Run order: 7a of 8  (independent of 01-06; only needs the CSV)         ##
###############################################################################

library(dplyr)
library(tidyr)
library(car)
library(pROC)
library(ggplot2)
library(FactoMineR)
library(mixOmics)
library(mltools)

# setwd("~/Desktop/Sebastian_agRybniker")  # set working directory to repo root before running
tab <- read.table("datasets/longcovid_extended_table.csv", sep="\t", header=TRUE)
head(tab)
dim(tab) # 246 vs 27
mat <- tab[,c(2:27)]
rownames(mat) <- tab[,1]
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
for (i in c(11:26)){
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
PCS_p <- c(PCS_p, unlist(fisher.test(table(symptoms[,2], symptoms[,4]))[1]))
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
# results:
#                       total_samples positive_samples       time_p     time_rho        PCS_p   PCS_mcc      score_p   time_p_adj    PCS_p_adj  score_p_adj
# fever                            202                9 8.690461e-02  0.120761075 2.119769e-01 0.1156110 4.253138e-03 1.544971e-01 2.261087e-01 4.536680e-03
# cough                            201               48 1.696655e-01  0.097240428 1.463479e-06 0.3008284 8.986919e-27 2.467861e-01 3.345095e-06 4.793023e-26
# sore_throat                      202               29 1.586282e-01  0.099557417 4.998222e-04 0.2191959 1.638689e-17 2.467861e-01 8.885728e-04 3.745574e-17
# rhinits                          202               11 9.705437e-01 -0.002614355 1.276979e-01 0.1284802 1.744665e-04 9.705437e-01 1.459405e-01 1.993903e-04
# limb_aches                       202               61 1.924000e-03  0.216976900 1.407087e-08 0.3521371 5.731032e-19 6.156801e-03 5.044096e-08 1.833930e-18
# headaches                        202               57 3.126341e-07  0.350620898 3.733095e-08 0.3356679 1.603709e-16 2.501072e-06 9.954919e-08 2.851039e-16
# diarrhea                         202               17 5.521333e-02  0.135112562 1.501040e-02 0.1622912 1.508950e-17 1.104267e-01 1.847434e-02 3.745574e-17
# anosmia                          202               27 3.066561e-01  0.072280658 9.006665e-04 0.2102903 4.605063e-09 4.088748e-01 1.441066e-03 6.698273e-09
# ageusia                          202               17 9.315446e-01  0.006081709 1.501040e-02 0.1622912 1.818526e-06 9.705437e-01 1.847434e-02 2.238186e-06
# hair_loss                        202               39 3.750564e-02  0.146482164 2.237905e-05 0.2618755 4.214796e-17 8.572717e-02 4.475810e-05 8.429593e-17
# exhaustion                       202              127 4.297158e-10  0.421246790 3.426081e-25 0.6966709 3.906332e-62 6.875452e-09 5.481730e-24 6.250131e-61
# dyspnoe                          202               96 3.899883e-03  0.202221395 1.044409e-15 0.5094940 3.948695e-26 1.039969e-02 8.355273e-15 1.579478e-25
# sensibility_loss                 113               13 1.616663e-03  0.293307708 1.472152e-03 0.2933077 1.743202e-06 6.156801e-03 2.141312e-03 2.238186e-06
# loss_of_concentration            201               59 4.056198e-01  0.058975151 1.576280e-08 0.3461990 1.776871e-12 4.992243e-01 5.044096e-08 2.842993e-12
# word_finding_struggles           201                7 5.542266e-01  0.041960173 3.526967e-01 0.1020216 9.177875e-02 6.334019e-01 3.526967e-01 9.177875e-02
# sleep_problems                   202               81 7.053846e-07  0.340598510 1.932506e-12 0.4380324 2.257689e-32 3.762051e-06 1.030670e-11 1.806151e-31

# Several symptoms show statistically significant association with PCS diagnosis after FDR correction, with effect sizes ranging from moderate (MCC ≈ 0.3–0.5) to strong (exhaustion, MCC ≈ 0.7).
# Many symptoms are associated with higher severity scores (except word_finding_struggles)
# !!! With n≈200, very small differences can become significant.
# positive rho, meaning: These symptoms are more common at later time categories.
# Some symptoms show increasing prevalence across time categories.

# ---------------------------------------------------------------------------------------------------------------------------
####### LOG REG: Symptom∼Time+Diagnosis+Severity #######

# setwd("~/Desktop/Sebastian_agRybniker")  # set working directory to repo root before running

tab <- read.table("datasets/longcovid_extended_table.csv", sep="\t", header=TRUE)
mat <- tab[, 2:27]
rownames(mat) <- tab[, 1]

# Indices of symptoms in the matrix
symptom_cols <- 11:26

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

# total_samples_all positive_all diagnosis_OR diagnosis_p severityA_OR  severityA_p total_samples_cases positive_cases time2_vs1_OR  time2_vs1_p severityB_OR  severityB_p diagnosis_p_adj severityA_p_adj time2_vs1_p_adj severityB_p_adj
# fever                                202            9   1530212.83   0.9929123     1.090319 1.638849e-02                 157              9    2.5991397 0.2061689085     1.097712 9.458599e-03       0.9952242    1.872970e-02     0.386566703    1.184291e-02
# cough                                201           48    462617.36   0.9935076     1.224583 1.238636e-09                 156             48    0.6057309 0.2964126818     1.222614 1.931408e-09       0.9952242    1.178126e-08     0.494021136    1.448556e-08
# sore_throat                          202           29    496785.86   0.9934722     1.180283 2.723928e-07                 157             29    1.0197370 0.9689275724     1.180393 2.875875e-07       0.9952242    1.044673e-06     0.968927572    9.465684e-07
# rhinits                              202           11   2515401.60   0.9926649     1.081429 1.379053e-02                 157             11    0.3767741 0.1713510971     1.075268 3.032631e-02       0.9952242    1.697297e-02     0.367180922    3.499190e-02
# limb_aches                           202           61   8665960.76   0.9868918     1.087807 1.393860e-06                 157             61    1.2109991 0.6098465438     1.090214 1.604347e-06       0.9952242    3.716960e-06     0.682894509    4.010868e-06
# headaches                            202           57   9466882.18   0.9868193     1.078973 7.298395e-06                 157             57    4.7408812 0.0002702410     1.104918 2.671426e-07       0.9952242    1.459679e-05     0.002026808    9.465684e-07
# diarrhea                             202           17     14699.19   0.9952242     1.268278 1.113994e-05                 157             17    2.9109381 0.1144381473     1.278752 7.219917e-06       0.9952242    1.980433e-05     0.286095368    1.203320e-05
# anosmia                              202           27   8910962.83   0.9920354     1.075531 6.059236e-04                 157             27    0.6748655 0.3859062068     1.072232 1.377263e-03       0.9952242    9.694778e-04     0.526235737    2.065895e-03
# ageusia                              202           17   4369190.79   0.9923901     1.079968 3.212630e-03                 157             17    0.3967166 0.1091379531     1.073920 9.474329e-03       0.9952242    4.672917e-03     0.286095368    1.184291e-02
# hair_loss                            202           39   1308957.75   0.9884427     1.128530 3.264603e-07                 157             39    1.2263668 0.6373682088     1.130514 3.155228e-07       0.9952242    1.044673e-06     0.682894509    9.465684e-07
# exhaustion                           202          127   5912429.08   0.9922396     1.394287 2.418636e-06                 157            127    2.0286094 0.3755447121     1.419785 3.391305e-06       0.9952242    5.528310e-06     0.526235737    7.267083e-06
# dyspnoe                              202           96  20110598.29   0.9862011     1.101824 7.057018e-08                 157             96    0.3306128 0.0066080592     1.089359 3.923827e-06       0.9952242    3.763743e-07     0.024780222    7.357175e-06
# sensibility_loss                     113           13   7104064.33   0.9921482     1.079532 3.675959e-02                  68             13           NA           NA           NA           NA       0.9952242    3.921023e-02              NA              NA
# loss_of_concentration                201           59  26665389.78   0.9859697     1.040051 5.543502e-03                 156             59    0.2606959 0.0002514539     1.024925 1.133126e-01       0.9952242    7.391335e-03     0.002026808    1.214064e-01
# word_finding_struggles               201            7  10419902.60   0.9919575     1.014102 6.547046e-01                 156              7    0.6009630 0.5371465747     1.007647 8.222977e-01       0.9952242    6.547046e-01     0.671433218    8.222977e-01
# sleep_problems                       202           81   3759207.37   0.9875771     1.155777 1.472658e-09                 157             81    4.2990697 0.0020653534     1.189703 4.345577e-10       0.9952242    1.178126e-08     0.010326767    6.518365e-09

# Some symptoms are associated with PCS diagnosis even after adjusting for severity.
# CAN NOT SAY:
# They are independent diagnostic markers. They cause PCS. They are sufficient for diagnosis.

Counts2x2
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
# sensibility_loss                 45            0           55           13                   55                   13                    0                    0
# loss_of_concentration            45            0           97           59                   29                   39                   68                   20
# word_finding_struggles           45            0          149            7                   64                    4                   85                    3
# sleep_problems                   45            0           76           81                   33                   35                   43                   46

# Optional: write to files
# write.table(Overview, "logreg_overview.tsv", sep="\t", quote=FALSE, col.names=NA)
# write.table(Counts2x2, "counts_2x2_tables.tsv", sep="\t", quote=FALSE, col.names=NA)
# LIMITATIONS!  
# 1.) Controls appear structurally symptom-free (all controls are 0)  -> Complete separation in logistic regression; Inflated ORs; Potentially unreliable p-values; Diagnosis effect may reflect study design rather than biology
# 2.) Sample size varies per symptom; Missingness may not be random; Comparisons across symptoms are not perfectly comparable
# 3.) Symptoms are binary
# 4.) Time is treated as categorical
# 5.) NOT TESTED - Which symptoms remain significant when others are included

# conservative conclusion: Several symptoms show statistically significant associations with PCS diagnosis and severity in logistic regression models. 
# Some symptoms also differ between early and later time categories among cases. However, findings are based on separate univariate models, binary symptom coding, 
# and may be influenced by structural differences between cases and controls. Causal or independent predictive conclusions cannot be drawn from this analysis alone.

# -----------------------------------------------------------------------
### RANDOM SYMPTOMS FLIPPING - "5 % noise" ###
