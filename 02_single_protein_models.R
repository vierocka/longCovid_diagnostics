###############################################################################
##  02_single_protein_models.R                                               ##
##                                                                           ##
##  Purpose : Diagnostic phase — multicollinearity check, BioPCS severity   ##
##            clustering (Serglycin tertiles), and initial 2-protein         ##
##            logistic model (GLM before Firth correction)                   ##
##  Depends : Run 01_QC_exploratory.R first (needs: tab, df with log cols)  ##
##  Input   : longcovid_extended_table.csv (re-loaded at line ~290)         ##
##  Produces: mod_diag, df with BioPCS + prob columns, initial ROC plots     ##
##                                                                           ##
##  Run order: 2 of 5                                                        ##
###############################################################################

###################### DIAGNOSTIC PHASE ###########################
############ COMPLEX MODEL #################
redtab <- tab[,c(2,3,4,7:10)]
clearMatRed <- redtab[complete.cases(redtab), ]
head(clearMatRed )
dim(clearMatRed) # 131 x 8

Mo <- glm(
  clearMatRed$PCS ~ log(clearMatRed$NBL.1) + log(clearMatRed$Serglycin) + log(clearMatRed$CD44) + log(clearMatRed$Siglec.9),
  family = binomial
)
summary(Mo)

# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                  77.408     19.318   4.007 6.15e-05 ***
# log(clearMatRed$NBL.1)      -11.707      2.925  -4.002 6.28e-05 ***
# log(clearMatRed$Serglycin)    2.797      2.905   0.963   0.3357    
# log(clearMatRed$CD44)         3.001      2.370   1.266   0.2055    
# log(clearMatRed$Siglec.9)     3.371      1.354   2.489   0.0128 * 
  
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.6481947
# CD44 and Serglycin drop out.
# This indicates multicollinearity among these inflammatory proteins.

### ONLY NBL.1 and Sigle.9
redtab <- tab[,c(3,7,10)]
clearMatRed <- redtab[complete.cases(redtab), ]
head(clearMatRed )
dim(clearMatRed) # 157 x 3

Mo <- glm(
  clearMatRed$PCS ~ log(clearMatRed$NBL.1) * log(clearMatRed$Siglec.9),
  family = binomial
)
summary(Mo)

# (Intercept)                                        14.301     27.307   0.524   0.6005  
# log(clearMatRed$NBL.1)                             -1.536      4.294  -0.358   0.7205  
# log(clearMatRed$Siglec.9)                        -120.285     58.353  -2.061   0.0393 *
# log(clearMatRed$NBL.1):log(clearMatRed$Siglec.9)   19.566      9.237   2.118   0.0342 *
  
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.4957775

pred <- predict(Mo, type = "response")
roc_obj <- roc(clearMatRed$PCS, pred)
# AUC value
auc(roc_obj)
# Area under the curve: 0.9762
# Plot ROC curve
plot(roc_obj,
     main = "ROC Curve: NBL.1 & Siglec.9 with their interaction",
     lwd = 3)
ci.auc(roc_obj)
# 95% CI: 0.9541-0.9983 (DeLong)

######################### severity clustering based on Serglycin ########

str(tab)

# Basic log-transformed variables (avoid log(0))
tab <- tab %>%
  mutate(
    log_VSP29      = log(VSP29),
    log_CCL7       = log(CCL7),
    log_NBL1       = log(NBL.1),
    log_Serglycin  = log(Serglycin),
    log_CD44       = log(CD44),
    log_Siglec9    = log(Siglec.9),
    log_LILRB2     = log(LILRB2)
  )

# Use patients with non-missing Sérglycin & Score
sg_df <- tab %>%  filter(!is.na(Serglycin), !is.na(Score))

# Tertiles based on log(Serglycin)
sg_cuts <- quantile(sg_df$log_Serglycin,
                    probs = c(0, 1/20, 1/3, 2/3, 1),
                    na.rm = TRUE)

tab <- tab %>%
  mutate(
    Serg_group_tertile = cut(
      log_Serglycin,
      breaks = sg_cuts,
      include.lowest = TRUE,
      labels = c("Serg_minimal", "Serg_low", "Serg_mid", "Serg_high")
    )
  )

table(tab$Serg_group_tertile, useNA = "ifany")
# Serg_minimal Serg_low  Serg_mid Serg_high      <NA> 
# 10           55           75           78           22  

ggplot(tab %>% filter(!is.na(Serglycin), !is.na(Score)),
       aes(x = log_Serglycin, y = Score)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  xlab("log(Serglycin)") +
  ylab("Clinical severity score") +
  ggtitle("Serglycin as severity marker")

ggplot(tab %>% filter(!is.na(Score), !is.na(Serg_group_tertile)),
       aes(x = Serg_group_tertile, y = Score)) +
  geom_boxplot() +
  xlab("Serglycin tertile group") +
  ylab("Clinical severity score") +
  ggtitle("Score by Serglycin-based severity group")

table(tab$Serg_group_tertile, tab$PCS)

# 0  1
# Serg_minimal  6  4
# Serg_low     15 40
# Serg_mid      6 69
# Serg_high     0 78

chisq.test(table(tab$Serg_group_tertile, tab$PCS))
# data:  table(tab$Serg_group_tertile, tab$PCS)
# X-squared = 44.482, df = 3, p-value = 1.192e-09

ggplot(tab %>% filter(!is.na(Serg_group_tertile), !is.na(Score)),
       aes(x = Serg_group_tertile, y = Score)) +
  geom_boxplot() +
  ggtitle("Score by Serglycin severity group")

# very clear trend: Serg_low < Serg_mid < Serg_high.

table(tab$Serg_group_tertile, tab$PCSinTime)

#               0  1  2
# Serg_minimal  6  0  4
# Serg_low     15  8 32
# Serg_mid      6 35 34
# Serg_high     0 53 25

# Serglycin tertiles are an almost perfect classifier of PCS clinical status.
chisq.test(table(tab$Serg_group_tertile, tab$PCSinTime))
# X-squared = 69.637, df = 6, p-value = 4.854e-13
# Serglycin tertiles are not independent of time
# Using Serglycin may avoid the PCS sampling bias
# Serglycin is partially time-dependent, but this is driven by the sampling schema, not degradation.

# the classifier is: bioPCS = f(NBL.1, Siglec-9)
# severity = Serglycin tertile

tab <- tab %>%
  mutate(
    BioPCS = case_when(
      Serg_group_tertile == "Serg_high" ~ "BioPCS3",   # severe
      Serg_group_tertile == "Serg_mid"  ~ "BioPCS2",   # moderate
      Serg_group_tertile == "Serg_low"  ~ "BioPCS1",   # mild
      Serg_group_tertile == "Serg_minimal"  ~ "BioPCS0",   # healthy/mild
      TRUE ~ NA
    )
  )
table(tab$BioPCS, useNA = "ifany")

# BioPCS0 BioPCS1 BioPCS2 BioPCS3    <NA> 
# 10      55      75      78      22 

df <- tab %>%
  filter(!is.na(BioPCS),
         !is.na(log_NBL1),
         !is.na(log_Siglec9)) %>%
  mutate(BioCase = ifelse(BioPCS == "BioPCS3", 1, 0))

mod_bio <- glm(
  BioCase ~ log_NBL1 * log_Siglec9,
  data = df,
  family = binomial
)

summary(mod_bio)
# (Intercept)           -12.159      7.971  -1.525   0.1271  
# log_NBL1                1.972      1.278   1.543   0.1227  
# log_Siglec9           -39.184     16.793  -2.333   0.0196 *
# log_NBL1:log_Siglec9    6.594      2.705   2.437   0.0148 *
  
# Predicted probability
df$prob_bioPCS3 <- predict(mod_bio, type = "response")

# ROC
roc_bio <- roc(df$BioCase, df$prob_bioPCS3)
auc(roc_bio)
# Area under the curve: 0.6992
ci.auc(roc_bio)
# 95% CI: 0.6142-0.7842 (DeLong)
# NBL.1 and Siglec-9 classify PCS vs non-PCS.
# Serglycin classifies severity, not diagnosis.

plot(roc_bio, main = "ROC: Biomarker-defined Long COVID classifier", lwd = 3)

############### A two-protein diagnostic model ###############

mod_diag <- glm(PCS ~ log_NBL1 * log_Siglec9,
                data = df,
                family = binomial)
coef(mod_diag)
# (Intercept)             log_NBL1          log_Siglec9 log_NBL1:log_Siglec9 
# 14.300548            -1.536482          -120.285264            19.565597 

diagnostic_score <- function(NBL1, Siglec9, model = mod_diag) {
  newdata <- data.frame(
    log_NBL1    = log(NBL1),
    log_Siglec9 = log(Siglec9)
  )
  predict(model, newdata = newdata, type = "response")
}

diagnostic_score(NBL1 = 500, Siglec9 = 20)
# 0.999828 

roc_diag <- roc(df$PCS, predict(mod_diag, type = "response"))
cut <- coords(roc_diag, "best", best.method = "youden")
cut

# threshold specificity sensitivity
# 0.7422636   0.9230769   0.9541985

# False negative rate (FNR) ≈ 4.6% (so only ~1 in 22 PCS+ patients is missed)
# False positive rate (FPR) ≈ 7.7% (so roughly 1 in 13 healthy patients is incorrectly flagged)
# Given your dataset is very PCS-enriched (most patients are PCS+), the overall misclassification rate will be dominated by FNR

diagnose <- function(NBL1, Siglec9, model = mod_diag, cutoff = cut["threshold"]) {
  p <- diagnostic_score(NBL1, Siglec9, model)
  ifelse(p >= cutoff, "PCS+", "PCS-")
}

# Range for contour grid
x_range <- seq(min(df$log_NBL1),    max(df$log_NBL1),    length.out = 200)
y_range <- seq(min(df$log_Siglec9), max(df$log_Siglec9), length.out = 200)

grid <- expand.grid(
  log_NBL1 = x_range,
  log_Siglec9 = y_range
)

grid$prob <- predict(mod_diag, newdata = grid, type = "response")

# Plot with correct contour
ggplot() +
  geom_point(data = df,
             aes(x = log_NBL1, y = log_Siglec9, color = prob),
             size = 3) +
  scale_color_viridis_c() +
  geom_contour(data = grid,
               aes(x = log_NBL1, y = log_Siglec9, z = prob),
               breaks = cut["threshold"],
               color = "red",
               linewidth = 1.2) +
  ggtitle("Decision boundary for NBL.1 × Siglec-9 diagnostic model") +
  xlab("log(NBL.1)") +
  ylab("log(Siglec-9)") +
  theme_bw()
# NBL1_Siglec9_probability_plot
# the red line shows all combinations of log(NBL.1) and log(Siglec-9) that give exactly P(PCS+) = 0.742
# Patients to the “Siglec-9 high / NBL.1 low” side of the red line
## predicted PCS+
## probability ≥ 0.742
# Patients to the “Siglec-9 low / NBL.1 high” side of the red line
## predicted PCS−
## probability < 0.742

######## TIME IMPACT CAN NOT BE TESTED !!!!!!!! ################################

################ NBL.1 and Siglec-9 "back up" each other, represent partially independent axes, and their interaction matters ##########
suppressPackageStartupMessages({
  library(dplyr)
  library(pROC)
  library(car)       # VIF
  library(broom)
})

# ---- Load your table (adjust path) ----
tab <- read.table("datasets/longcovid_extended_table.csv", sep="\t", header=TRUE, check.names=TRUE)

#################### ONLY NBL1 x Siglec9 ##############################################
# ---- Build analysis data frame ----
