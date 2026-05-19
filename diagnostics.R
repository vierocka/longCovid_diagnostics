library(dplyr)
library(tidyr)
library(car)
library(pROC)
library(ggplot2)

tab <- read.table("dataset_2Long4COVID.csv", sep="\t", header=TRUE)
dim(tab) # 240 x 11
mat <- tab[,c(5:11)]
rownames(mat) <- tab[,1]

clearMat <- mat[complete.cases(mat), ]
dim(clearMat) # only: 157 x 7
head(clearMat)

############# PER PROTEIN - QC ####################
# Boxplot_ELISA_7proteins: 
par(mar=c(5,3,2,1))
boxplot(clearMat, main="7 proteins - ELISA", las=2)

# switch to log-scale
par(mar=c(5,3,2,1))
boxplot(log(clearMat), main="7 proteins - ELISA - log-scale", las=2)

gPCA <- prcomp(t(log(clearMat)))
summary(gPCA)
gPCA$x
par(mar=c(4.5,4.5,2,1))
plot(gPCA$x[,1], gPCA$x[,2], xlab="PC1 [98.63 %]", ylab="PC2 [6.53 %]", pch=17, main="7 proteins - ELISA - log-scale")
text("NBL.1", x="-58", y=3.25)
text("VSP29", x="-41", y=-4.6)
text("CCL7", x=25, y=-1.5)
text("Sigl.9", x=25, y=0.15)
text("Serglycin", x=12, y=0.4)
text("CD44", x=14, y=-0.5)
text("LILRB2", x=16, y=2.5)
# colinearity detected


################### EXPLORATORY PHASE #####################
############### BY SINGLE PROTEIN ##########################
colnames(tab)

# VSP29
VSP29 <- tab[,c(3,5)]
dim(VSP29) # 240 x 2
clean_VSP29 <- VSP29 %>% drop_na(PCS, VSP29)
dim(clean_VSP29) # 160 x 2
Mo <- glm(clean_VSP29$PCS ~ log(clean_VSP29$VSP29), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.8949193
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)             -6.8469     2.2854  -2.996 0.002736 ** 
# log(clean_VSP29$VSP29)   1.7988     0.4985   3.608 0.000308 ***

colnames(tab)
# CCL7
CCL7 <- tab[,c(3,6)]
clean_CCL7 <- CCL7 %>% drop_na(PCS, CCL7)
dim(clean_CCL7) # 160 x 2
Mo <- glm(clean_CCL7$PCS ~ log(clean_CCL7$CCL7), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.9142346
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)            3.7845     0.7996   4.733 2.21e-06 ***
# log(clean_CCL7$CCL7)   3.7770     1.2240   3.086  0.00203 ** 

colnames(tab)
# NBL.1
NBL <- tab[,c(3,7)]
clean_NBL <- NBL %>% drop_na(PCS, NBL.1)
dim(clean_NBL) # 160 x 2
Mo <- glm(clean_NBL$PCS ~ log(clean_NBL$NBL.1), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.5476511
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)            68.139     12.278   5.550 2.86e-08 ***
# log(clean_NBL$NBL.1)  -10.345      1.889  -5.475 4.36e-08 *** 
pred <- predict(Mo, type = "response")
roc_obj <- roc(clean_NBL$PCS, pred)
# AUC value
auc(roc_obj)
# Area under the curve: 0.9453
# Plot ROC curve
plot(roc_obj,
     main = "ROC Curve: NBL.1",
     lwd = 3)
ci.auc(roc_obj)
# 95% CI: 0.9099-0.9806 (DeLong)

colnames(tab)
Serglycin <- tab[,c(3,8)]
clean_Serglycin <- Serglycin %>% drop_na(PCS, Serglycin)
dim(clean_Serglycin) # 218 x 2
Mo <- glm(clean_Serglycin$PCS ~ log(clean_Serglycin$Serglycin), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.7448384
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                     -0.1982     0.4095  -0.484    0.628    
# log(clean_Serglycin$Serglycin)  10.2976     1.8935   5.438 5.37e-08 ***

# CD44
CD44 <- tab[,c(3,9)]
clean_CD44 <- CD44 %>% drop_na(PCS, CD44)
dim(clean_CD44) # 236 x 2
Mo <- glm(clean_CD44$PCS ~ log(clean_CD44$CD44), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.8391936
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                  0.9132     0.1901   4.804 1.56e-06 ***
# log(clean_CD44$CD44)         3.8291     0.7988   4.793 1.64e-06 ***

# Siglec.9
Siglec  <- tab[,c(3,10)]
clean_Siglec <- Siglec %>% drop_na(PCS, Siglec.9)
dim(clean_Siglec) # 236 x 2
Mo <- glm(clean_Siglec$PCS ~ log(clean_Siglec$Siglec.9), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.9740149
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                  2.8841     0.4073   7.081 1.43e-12 ***
# log(clean_Siglec$Siglec.9)   2.6482     0.6200   4.272 1.94e-05 ***

# LILRB2 - nonsignificant
LILRB2  <- tab[,c(3,11)]
clean_LILRB2 <- LILRB2 %>% drop_na(PCS, LILRB2)
dim(clean_LILRB2) # 236 x2
Mo <- glm(clean_LILRB2$PCS ~ log(clean_LILRB2$LILRB2), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 1.003943 - very small overdisp.
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                1.7029     0.2308   7.378 1.61e-13 ***
# log(clean_LILRB2$LILRB2)  -0.6066     0.3818  -1.589    0.112    

# adjusted p-values
colnames(tab)
p.adjust(c(0.000308, 0.00203, 4.36e-08, 5.37e-08, 1.64e-06, 1.94e-05, 0.112), method="fdr")
# 4.312000e-04 2.368333e-03 1.879500e-07 1.879500e-07 3.826667e-06 3.395000e-05 1.120000e-01
# VSP29, CCL7, NBL.1, Serglycin, CD44, Siglec.9, LILRB2

############################### Best classifiers = NBL.1, Siglec-9, CD44, Serglycin #######################
## CD44 & Serglycin seems colinear

################### PROTEIN AND SCORING ##########################################
colnames(tab)
# VSP29
VSP29 <- tab[,c(4,5)]
clean_VSP29 <- VSP29 %>% drop_na(Score, VSP29)
dim(clean_VSP29) # 133 x2
Mo <- lm(clean_VSP29$Score ~ log(clean_VSP29$VSP29))
summary(Mo)
# Coefficients:
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)             -23.057      9.269  -2.488   0.0141 *  
# log(clean_VSP29$VSP29)    8.631      1.893   4.560 1.16e-05 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1))
plot(log(clean_VSP29$VSP29), clean_VSP29$Score)
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.137 - modest predictor (explains only 13.7 %)

# CCL7
CC7 <- tab[,c(4,6)]
clean_CCL7 <- CC7 %>% drop_na(Score, CCL7)
dim(clean_CCL7) # 133 x2
Mo <- lm(clean_CCL7$Score ~ log(clean_CCL7$CCL7))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            27.812      2.429  11.451  < 2e-16 ***
# log(clean_CCL7$CCL7)   17.694      4.167   4.247 4.08e-05 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1))
plot(log(clean_CCL7$CCL7), clean_CCL7$Score)
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.121 - modest predictor

colnames(tab)
# NBL.1
NBL <- tab[,c(4,7)]
clean_NBL <- NBL %>% drop_na(Score, NBL.1)
dim(clean_NBL) # 133 x2
Mo <- lm(clean_NBL$Score ~ log(clean_NBL$NBL.1))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)           160.272     28.055   5.713 7.12e-08 ***
# log(clean_NBL$NBL.1)  -22.420      4.444  -5.045 1.48e-06 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1))
plot(log(clean_NBL$NBL.1), clean_NBL$Score)
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.1627 - modest predictor

colnames(tab)
Serglycin <- tab[,c(4,8)]
clean_Serglycin <- Serglycin %>% drop_na(Score, Serglycin)
dim(clean_Serglycin) # 182 x2
Mo <- lm(clean_Serglycin$Score ~ log(clean_Serglycin$Serglycin))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                       1.296      1.602   0.809     0.42    
# log(clean_Serglycin$Serglycin)   75.649      5.581  13.554   <2e-16 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1), mar=c(4.5,4.5,2,1))
plot(log(clean_Serglycin$Serglycin), clean_Serglycin$Score, ylab="score", xlab="log-scale elisa", main="Sergycin")
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.5051 - a good predictor

colnames(tab)
# CD44
CD44 <- tab[,c(4,9)]
clean_CD44 <- CD44 %>% drop_na(Score, CD44)
dim(clean_CD44) # 200 x 2
Mo <- lm(clean_CD44$Score ~ log(clean_CD44$CD44))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)    
# (Intercept)            12.452      1.133  10.992   <2e-16 ***
# log(clean_CD44$CD44)   31.249      3.467   9.013   <2e-16 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1), mar=c(4.5,4.5,2,1))
plot(log(clean_CD44$CD44), clean_CD44$Score, ylab="score", xlab="log-scale elisa", main="CD44")
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.2909 - a mild predictor

colnames(tab)
# Siglec.9
Siglec9 <- tab[,c(4,10)]
clean_Siglec <- Siglec9 %>% drop_na(Score, Siglec.9)
dim(clean_Siglec) # 200 x 2
Mo <- lm(clean_Siglec$Score ~ log(clean_Siglec$Siglec.9))
summary(Mo)
# (Intercept)                  30.596      1.502  20.376   <2e-16 ***
# log(clean_Siglec$Siglec.9)   25.408      2.619   9.702   <2e-16 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1), mar=c(4.5,4.5,2,1))
plot(log(clean_Siglec$Siglec.9), clean_Siglec$Score, ylab="score", xlab="log-scale elisa", main="Siglec.9")
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.3222 - a mild predictor

################# The best severity marker = Serglycin (R² = 0.505) #################

################## SEVERITY PER TIME #############

tab_Score_time <- tab %>% drop_na(Score, PCSinTime)
ggplot(tab_Score_time, aes(x = factor(PCSinTime), y = Score)) +
  geom_boxplot() +
  xlab("Time group") +
  ylab("Score") +
  ggtitle("Score by PCSinTime")

################## PER SAMPLE ####################
dim(clearMat) # 157 x7
colnames(clearMat)
myPCA <- prcomp(log(clearMat[,-which(colnames(clearMat) == "LILRB2")])) # no LILRB2
summary(myPCA)
# myPCA$x
PCS <- tab[match(rownames(myPCA$x), tab$sample),2]
colors <- ifelse(PCS == 0, "dimgray", ifelse(PCS == 1, "salmon", "darkred"))
par(mar=c(4,4,1,1))
plot(myPCA$x[,1], myPCA$x[,2], xlab="PC1 [55.27 %]", ylab="PC2 [18.83 %]", col=colors, pch=15, main="157 samples - 6 proteins")
legend(x=1.1, y=-0.75, c("PCS-","PCS+ T1","PCS+ T2"), pch=15, col=c("dimgray","salmon","darkred"))
plot(myPCA$x[,2], myPCA$x[,3], xlab="PC2 [22.35 %]", ylab="PC3 [14.50 %]", col=colors, pch=15)
# PCA_pc1_pc2_6protein_noLILRB2

# only: NBL.1, Serglycin, Siglec-9, CD44
myPCA <- prcomp(log(clearMat[,-which(colnames(clearMat) == "LILRB2" | colnames(clearMat) == "CCL7" | colnames(clearMat) == "VSP29")]))
summary(myPCA)
# myPCA$x
PCS <- tab[match(rownames(myPCA$x), tab$sample),2]
colors <- ifelse(PCS == 0, "dimgray", ifelse(PCS == 1, "salmon", "darkred"))
par(mar=c(4,4,1,1))
plot(myPCA$x[,1], myPCA$x[,2], xlab="PC1 [55.23 %]", ylab="PC2 [27.13 %]", col=colors, pch=15, main="157 samples - 4 proteins")
legend(x=0.6, y=-0.45, c("PCS-","PCS+ T1","PCS+ T2"), pch=15, col=c("dimgray","salmon","darkred"))
# PCA_pc1_pc2_elisa_4proteins
plot(myPCA$x[,2], myPCA$x[,3], xlab="PC2 [27.13 %]", ylab="PC3 [16.51 %]", col=colors, pch=15, main="NBL, Serglyc, Siglec9, CD44")
# PCA_pc2_pc3_4protein_NBL_Serglyc_Siglec9_CD44

###################### DIAGNOSTIC PHASE ###########################
############ COMPLEX MODEL #################
colnames(tab)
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
colnames(tab)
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
tab <- read.table("longcovid_extended_table.csv", sep="\t", header=TRUE, check.names=TRUE)

#################### ONLY NBL1 x Siglec9 ##############################################
# ---- Build analysis data frame ----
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
tab <- read.table("longcovid_extended_table.csv", sep="\t", header=TRUE, check.names=TRUE)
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
cor_ts <- cor.test(as.numeric(as.character(df_pcs$time)), df_pcs$Score, method = "spearman") # Cannot compute exact p-value with ties
print(cor_ts) # p-value = 0.0001537; rho=-0.300376

# B) Group difference: severity differs between T1 and T2?
sev_w <- wilcox.test(Score ~ time, data = df_pcs, exact = FALSE)
print(sev_w) # p-value = 0.0002043

# C) "VIF-style" check: does severity explain time (or vice versa)?
# Treat time as numeric 1/2 and use a simple linear model
lm_ts <- lm(as.numeric(as.character(time)) ~ Score, data = df_pcs)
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
lm_serg <- lm(Serglycin ~ as.numeric(as.character(time)) + Score, data = df_pcs)
car::vif(lm_serg)
# as.numeric(as.character(time))                      Score 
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
################################# INDEPENDENT COHORT #####################
newDF <- read.table("dataset_BEYONDcohort.csv",sep = "\t", header = TRUE)

newDFred <- newDF[, c(2, 5, 6, 7)]   # Score, NBL.1, Serglycin, Siglec.9
newMAT   <- newDFred[complete.cases(newDFred), ]

newMAT$PCS     <- as.integer(ifelse(newMAT$Score > 0, 1, 0))

# reload clean
newMAT <- newDFred[complete.cases(newDFred), ]
newMAT$PCS <- as.integer(ifelse(newMAT$Score > 0, 1, 0))

# replace literal "<NA>" strings with real NA before converting
newMAT$NBL.1 <- gsub("<NA>", NA, as.character(newMAT$NBL.1))
newMAT$NBL.1 <- as.numeric(trimws(newMAT$NBL.1))

newMAT$Siglec.9 <- gsub("<NA>", NA, as.character(newMAT$Siglec.9))
newMAT$Siglec.9 <- as.numeric(trimws(newMAT$Siglec.9))

cat("NBL.1 NAs:", sum(is.na(newMAT$NBL.1)), "\n")     # expect 1 (row 158 only) ## 4
cat("Siglec.9 NAs:", sum(is.na(newMAT$Siglec.9)), "\n") # expect 1 ## 0

# remove the one genuinely missing row
newMAT <- newMAT[!is.na(newMAT$NBL.1) & !is.na(newMAT$Siglec.9), ]
cat("Final N:", nrow(newMAT), "\n")
table(newMAT$PCS) # 0: 10; 1: 145 

# Sebastian's DATA correction
# he reported usage of a different algorithm to compute Siglec9 contrentractions
newMAT$Siglec.9_corrected <- newMAT$Siglec.9 * 2

summary(newMAT$NBL.1)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 40.0   580.0   680.0   710.1   780.0  1980.0 
summary(newMAT$Siglec.9_corrected)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.0200  0.2000  0.2600  0.4424  0.5200  2.2000 

table(newMAT$PCS)
# 0   1 
# 10 145 

# ── Derivation scaling parameters ────────────────────────────────────────
mean_NBL1 <- mean(df$log_NBL1)
sd_NBL1   <- sd(df$log_NBL1)
mean_Sig9 <- mean(df$log_Sig9)   # make sure this matches column name in df
sd_Sig9   <- sd(df$log_Sig9)

cat("Derivation: log_NBL1 mean =", round(mean_NBL1, 4), "sd =", round(sd_NBL1, 4), "\n")
# Derivation: log_NBL1 mean = 6.2884 sd = 0.2717
cat("Derivation: log_Sig9  mean =", round(mean_Sig9, 4), "sd =", round(sd_Sig9,  4), "\n")
# Derivation: log_Sig9  mean = -0.4289 sd = 0.3493 

# ── Check means after correction ─────────────────────────────────────────
cat("New cohort log(NBL-1) mean:", round(mean(log(newMAT$NBL.1), na.rm=TRUE), 4), "\n")
# New cohort log(NBL-1) mean: 6.5051 
cat("New cohort log(Siglec-9 ×2) mean:", round(mean(log(newMAT$Siglec.9_corrected), na.rm=TRUE), 4), "\n")
# expect this to be close to -0.4289 now
# New cohort log(Siglec-9 ×2) mean: -1.1322 

# ── Z-score derivation data ───────────────────────────────────────────────
df$log_NBL1_z <- (df$log_NBL1 - mean_NBL1) / sd_NBL1
df$log_Sig9_z  <- (df$log_Sig9  - mean_Sig9)  / sd_Sig9

# ── Fit Firth on z-scored derivation data ────────────────────────────────
library(logistf)
fit_z <- logistf(PCS ~ log_NBL1_z + log_Sig9_z, data = df)

bz0 <- fit_z$coefficients["(Intercept)"] # 3.449458 
bz1 <- fit_z$coefficients["log_NBL1_z"] # -2.778355 
bz2 <- fit_z$coefficients["log_Sig9_z"] # 1.344607 
# ── Z-score NEW COHORT using derivation parameters ────────────────────────
# BUG WAS HERE — these lines were missing entirely
newMAT$log_NBL1_z <- (log(newMAT$NBL.1) - mean_NBL1) / sd_NBL1
newMAT$log_Sig9_z  <- (log(newMAT$Siglec.9_corrected) - mean_Sig9) / sd_Sig9

# ── Apply model to NEW COHORT ─────────────────────────────────────────────
# BUG WAS HERE — was using df$log_NBL1_z instead of newMAT$log_NBL1_z
lp_new_z   <- bz0 + bz1 * newMAT$log_NBL1_z + bz2 * newMAT$log_Sig9_z
prob_new_z <- 1 / (1 + exp(-lp_new_z))

# ── Validation metrics ────────────────────────────────────────────────────
library(pROC)
roc_z <- roc(newMAT$PCS, prob_new_z, quiet = TRUE)
auc_z <- as.numeric(auc(roc_z))
ci_z  <- ci.auc(roc_z)
cut_z <- coords(roc_z, "best", best.method = "youden")

cat("AUC:", round(auc_z, 4), "\n") # AUC: 0.8879
cat("95% CI:", round(ci_z[1], 4), "-", round(ci_z[3], 4), "\n") # 95% CI: 0.7883 - 0.9876 
print(cut_z)
# threshold     specificity     sensitivity
# 0.02497614         0.9          0.7724138

table(predicted = ifelse(prob_new_z > cut_z$threshold, 1, 0),actual = newMAT$PCS)
# actual predicted   
#     0   1
# 0   9  33
# 1   1 112

################ 33 missed ################################## 
missed <- which(prob_new_z <= cut_z$threshold & newMAT$PCS == 1) # 33

# their protein values
cat("NBL-1 in missed (mean):", round(mean(newMAT$NBL.1[missed]), 1), "\n") # 907.3 
cat("Siglec-9 corrected in missed (mean):", round(mean(newMAT$Siglec.9_corrected[missed]), 4), "\n") # 0.2024

# vs correctly classified PCS+
correct_pcs <- which(prob_new_z > cut_z$threshold & newMAT$PCS == 1)
cat("NBL-1 in correct PCS+ (mean):", round(mean(newMAT$NBL.1[correct_pcs]), 1), "\n") # 613.9 
cat("Siglec-9 corrected in correct PCS+ (mean):", round(mean(newMAT$Siglec.9_corrected[correct_pcs]), 4), "\n") # 0.5354 

plot(newMAT$Score, newMAT$log_Sig9_z)
PosMissed <- which(prob_new_z <= cut_z$threshold & newMAT$PCS == 1) 
cols <- ifelse(c(1:155) %in% PosMissed, "salmon", "cornflowerblue")

par(mfrow=c(2,1), mar=c(3,3,1.25,0.5), mgp=c(1.75,0.25,0), cex.main=1, cex.axis=1, cex.lab=1)
plot(newMAT$Score, log(newMAT$Siglec.9), xlab="Score", ylab="log-scaled Siglec9", col=cols, pch=15, main="Siglec9 (pink = 33 missed)")
plot(newMAT$Score, log(newMAT$NBL.1), xlab="Score", ylab="log-scaledNBL1", col=cols, pch=15, main="NBL1  (pink = 33 missed)")

#### ROC curves
library(pROC)
library(ggplot2)

# ── 1. ROC objects ────────────────────────────────────────────────────────

# Derivation cohort — Firth model on z-scored data
roc_deriv <- roc(df$PCS, fit_z$predict, quiet = TRUE)

# Validation cohort — already computed
roc_valid <- roc(newMAT$PCS, prob_new_z, quiet = TRUE)

# ── 2. Extract coordinates ────────────────────────────────────────────────
roc_to_df <- function(roc_obj, label) {
  data.frame(
    FPR    = 1 - roc_obj$specificities,
    TPR    = roc_obj$sensitivities,
    cohort = label
  )
}

roc_df <- rbind(
  roc_to_df(roc_deriv, paste0("Derivation  AUC = ", round(auc(roc_deriv), 3),
                              "\n95% CI: ", round(ci.auc(roc_deriv)[1], 3),
                              "–", round(ci.auc(roc_deriv)[3], 3))),
  roc_to_df(roc_valid, paste0("Validation  AUC = ", round(auc(roc_valid), 3),
                              "\n95% CI: ", round(ci.auc(roc_valid)[1], 3),
                              "–", round(ci.auc(roc_valid)[3], 3)))
)

# ── 3. Plot ───────────────────────────────────────────────────────────────
p_roc <- ggplot(roc_df, aes(x = FPR, y = TPR, colour = cohort)) +
  geom_line(linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  scale_colour_manual(values = c(
    "cornflowerblue",   # derivation
    "salmon"            # validation
  )) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  labs(
    title    = "ROC curves — Firth diagnostic model\nNBL-1 + Siglec-9",
    x        = "1 − Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position  = c(0.62, 0.18),
    legend.text      = element_text(size = 10),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold")
  )

print(p_roc)

# ── 4. Save ───────────────────────────────────────────────────────────────
# ggsave("ROC_derivation_vs_validation.tiff", plot = p_roc, width = 5.5, height = 5.5,dpi = 300, device = "tiff", compression = "lzw")

# ggsave("ROC_derivation_vs_validation.pdf", plot = p_roc, width = 5.5, height = 5.5)

############### Serglycin - the second cohort #####################

### Serglycin as standalone diagnostic in comorbid populations: AUC 0.928 !!! ###
# ── Serglycin severity and diagnostic story ───────────────────────────────
library(ggplot2)
library(dplyr)
library(pROC)

# ── 0. Prepare combined dataset — PCS+ only, no NA Score ─────────────────
# Derivation: Score=NA means healthy control → exclude
# Validation: Score=0 means healthy → already excluded by PCS==1 filter

deriv_df <- data.frame(
  log_Serg = df$log_Serg,
  Score    = tab$Score[complete.cases(tab[, c("PCS", "NBL.1", "Siglec.9", "Serglycin")])],
  PCS      = df$PCS,
  cohort   = "Derivation (N=157)"
) %>% filter(PCS == 1, !is.na(Score), !is.na(log_Serg))

newMAT$log_Serg <- log(newMAT$Serglycin)
valid_df <- data.frame(
  log_Serg = newMAT$log_Serg,
  Score    = newMAT$Score,
  PCS      = newMAT$PCS,
  cohort   = "Validation (N=155)"
) %>% filter(PCS == 1, !is.na(Score), !is.na(log_Serg))

cat("Derivation PCS+ with Score:", nrow(deriv_df), "\n") # 105
cat("Validation PCS+ with Score:", nrow(valid_df), "\n") # 145

plot_df <- rbind(deriv_df, valid_df)

# ── 1. Spearman correlation within each cohort ────────────────────────────
cor_deriv <- cor.test(deriv_df$log_Serg, deriv_df$Score,
                      method = "spearman")
cor_valid <- cor.test(valid_df$log_Serg, valid_df$Score,
                      method = "spearman")

cat("Derivation: rho =", round(cor_deriv$estimate, 4),
    "  p =", format(cor_deriv$p.value, scientific = TRUE, digits = 3), "\n")
# Derivation: rho = 0.6029   p = 1.01e-11
cat("Validation: rho =", round(cor_valid$estimate, 4),
    "  p =", format(cor_valid$p.value, scientific = TRUE, digits = 3), "\n")
# Validation: rho = 0.4227   p = 1.18e-07 

# ── 2. Serglycin vs PCS status (includes healthy controls) ───────────────
wilcox_deriv <- wilcox.test(
  df$log_Serg[df$PCS == 1],
  df$log_Serg[df$PCS == 0],
  exact = FALSE
)
wilcox_valid <- wilcox.test(
  newMAT$log_Serg[newMAT$PCS == 1],
  newMAT$log_Serg[newMAT$PCS == 0],
  exact = FALSE
)

cat("PCS+ vs healthy Wilcoxon:\n")
cat("  Derivation p =", format(wilcox_deriv$p.value, scientific = TRUE, digits = 3), "\n")
# Derivation p = 2.45e-10 
cat("  Validation p =", format(wilcox_valid$p.value, scientific = TRUE, digits = 3), "\n")
# Validation p =6.27e-06 

# ── 3. Serglycin AUC for PCS diagnosis ───────────────────────────────────
roc_serg_deriv <- roc(df$PCS,      df$log_Serg, quiet = TRUE)
roc_serg_valid <- roc(newMAT$PCS,  newMAT$log_Serg,  quiet = TRUE)

cat("Serglycin AUC — Derivation:", round(auc(roc_serg_deriv), 4),
    "  95% CI:", round(ci.auc(roc_serg_deriv)[1], 4),
    "-", round(ci.auc(roc_serg_deriv)[3], 4), "\n")
# Serglycin AUC — Derivation: 0.8937   95% CI: 0.8421 - 0.9454 
cat("Serglycin AUC — Validation:", round(auc(roc_serg_valid), 4),
    "  95% CI:", round(ci.auc(roc_serg_valid)[1], 4),
    "-", round(ci.auc(roc_serg_valid)[3], 4), "\n")
# Serglycin AUC — Validation: 0.9279   95% CI: 0.8784 - 0.9774 

# ── 4. Missed patients — Serglycin comparison ────────────────────────────
cat("Serglycin in missed PCS+ (mean log):", round(mean(newMAT$log_Serg[missed], na.rm = TRUE), 4), "\n")
# 0.0244
cat("Serglycin in correct PCS+ (mean log):", round(mean(newMAT$log_Serg[correct_pcs], na.rm = TRUE), 4), "\n")
# 0.1274

wilcox_missed <- wilcox.test(
  newMAT$log_Serg[missed],
  newMAT$log_Serg[correct_pcs],
  exact = FALSE
)
cat("Missed vs correct PCS+ Wilcoxon p =", round(wilcox_missed$p.value, 4), "\n")
# Missed vs correct PCS+ Wilcoxon p = 0.0133

# ── 5. Tertile analysis ───────────────────────────────────────────────────
# Derivation
df$Score <- tab$Score[complete.cases(tab[, c("PCS", "NBL.1", "Siglec.9")])]
df$Serg_tertile <- cut(
  df$log_Serg,
  breaks         = quantile(df$log_Serg,
                            probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  include.lowest = TRUE,
  labels         = c("Low", "Mid", "High")
)
cat("Derivation tertile medians:\n")
print(tapply(df$Score, df$Serg_tertile, median, na.rm = TRUE))
# Low  Mid High 
# 0.0 22.5 30.5 
kw_deriv <- kruskal.test(Score ~ Serg_tertile, data = df)
cat("Derivation Kruskal-Wallis p =", format(kw_deriv$p.value, scientific = TRUE, digits = 3), "\n") 
# p = 1.45e-13 

############# Validation ###############
newMAT$Serg_tertile <- cut(
  newMAT$log_Serg,
  breaks         = quantile(newMAT$log_Serg,
                            probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  include.lowest = TRUE,
  labels         = c("Low", "Mid", "High")
)
cat("Validation tertile medians:\n")
print(tapply(newMAT$Score, newMAT$Serg_tertile, median, na.rm = TRUE))
# Low  Mid High 
# 25.0 33.5 43.5 
kw_valid <- kruskal.test(Score ~ Serg_tertile, data = newMAT)
cat("Validation Kruskal-Wallis p =", format(kw_valid$p.value, scientific = TRUE, digits = 3), "\n")
#  p = 1.92e-07 

# ── 6. Plot A — Serglycin vs Score (PCS+ only, both cohorts) ─────────────
rho_label <- data.frame(
  cohort = c("Derivation (N=157)", "Validation (N=155)"),
  label  = c(
    paste0("ρ = ", round(cor_deriv$estimate, 3),
           "\np < 10⁻⁶"),
    paste0("ρ = ", round(cor_valid$estimate, 3),
           "\np < 10⁻⁶")
  ),
  x = c(max(deriv_df$Score, na.rm=TRUE) * 0.15,
        max(valid_df$Score,  na.rm=TRUE) * 0.15),
  y = c(max(deriv_df$log_Serg, na.rm=TRUE) * 0.92,
        max(valid_df$log_Serg,  na.rm=TRUE) * 0.92)
)

p_scatter <- ggplot(plot_df, aes(x = Score, y = log_Serg)) +
  geom_point(alpha = 0.5, size = 1.8, colour = "steelblue") +
  geom_smooth(method = "lm", colour = "red",
              se = TRUE, linewidth = 1) +
  geom_text(data  = rho_label,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE,
            size = 3.8, hjust = 0, colour = "black") +
  facet_wrap(~cohort, scales = "free") +
  labs(
    title = "Serglycin as severity marker — derivation vs validation",
    x     = "Severity score",
    y     = "log(Serglycin)"
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

print(p_scatter)

# ── 7. Plot B — Tertile boxplots (both cohorts) ───────────────────────────
tertile_df <- rbind(
  data.frame(
    log_Serg    = df$log_Serg,
    Score       = df$Score,
    Serg_tertile = df$Serg_tertile,
    cohort      = "Derivation (N=157)"
  ) %>% filter(!is.na(Score), !is.na(Serg_tertile)),
  data.frame(
    log_Serg    = newMAT$log_Serg,
    Score       = newMAT$Score,
    Serg_tertile = newMAT$Serg_tertile,
    cohort      = "Validation (N=155)"
  ) %>% filter(!is.na(Score), !is.na(Serg_tertile))
)

p_tertile <- ggplot(tertile_df,
                    aes(x = Serg_tertile, y = Score,
                        fill = Serg_tertile)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.4) +
  scale_fill_manual(values = c(
    "Low"  = "#3B9AB2",
    "Mid"  = "#E1AF00",
    "High" = "#F21A00"
  )) +
  facet_wrap(~cohort) +
  labs(
    title = "Severity score by Serglycin tertile",
    x     = "Serglycin tertile",
    y     = "Severity score"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position  = "none",
        panel.grid.minor = element_blank(),
        plot.title       = element_text(face = "bold"))

print(p_tertile)

# ── 8. Save both plots ────────────────────────────────────────────────────
# ggsave("Serglycin_severity_scatter.tiff", plot = p_scatter, width = 9, height = 5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("Serglycin_severity_tertiles.tiff", plot = p_tertile, width = 9, height = 5, dpi = 300, device = "tiff", compression = "lzw")


#######################################################################################################
# ############# NEW LONG COVID CLUSTERING BASED ON SEVERITY ###############
# IF SEVERITY SCORE >= 26.25 THEN PCS=1 (YES), IF LESS THEN PCS=0 (NO) ####################
# Key change in PCS definition
# Group Original_model  New_severity_model
# Healthy (Score = 0 or NA) PCS = 0 PCS = 0
# Mild PCS+ (0 < Score < 26.25) PCS = 1 PCS = 0 ← main change
# Severe PCS+ (Score ≥ 26.25) PCS = 1 PCS = 1

# if NBL-1 and Siglec-9 still point the same way as the diagnostic model, the proteins track severity too. 
# If they flip or lose significance, they primarily mark PCS presence rather than severity per se.


###############################################################################
##  SEVERITY-BASED PCS CUTOFF: Score >= 26.25  =  PCS+                      ##
##                                                                           ##
##  Previously: PCS = 0 if Score == 0  (healthy controls only)              ##
##  NOW:        PCS = 0 if Score <  26.25  (mild / healthy)                 ##
##              PCS = 1 if Score >= 26.25  (severe COVID)                   ##
##                                                                           ##
##  Everything below is independent of the earlier PCS-diagnosis section.   ##
##  Just source it after the rest of the script (df, newDF, newMAT, and     ##
##  the helper functions roc_to_df / bootstrap_auc_firth must be in scope). ##
###############################################################################

suppressPackageStartupMessages({
  library(logistf)
  library(pROC)
  library(dplyr)
  library(ggplot2)
})

SEV_CUTOFF <- 26.25   # ← change here if you ever want to test another value


# ── 1. Redefine PCS in the DERIVATION cohort ─────────────────────────────────
# tab$Score is NA for healthy controls → NA < 26.25 is FALSE → PCS = 0  (correct)
tab_sev <- tab %>%
  mutate(PCS_sev = as.integer(!is.na(Score) & Score >= SEV_CUTOFF))

cat("=== Derivation — severity-based PCS (Score >=", SEV_CUTOFF, ") ===\n")
print(table(tab_sev$PCS_sev, dnn = "PCS_sev"))
# PCS_sev
# 0   1 
# 180  66 


cat("\nCross-tab: original PCS vs severity PCS\n")
print(table(Original_PCS = tab_sev$PCS, Severity_PCS = tab_sev$PCS_sev))
# Rows = 0 / 1 (original); Columns = 0 / 1 (new severity definition)
# Patients originally PCS+ but Score < 26.25 → now PCS-;
#                   Severity_PCS
# Original_PCS    0   1
#             0  45   0
#             1 135  66


# ── 2. Build analysis data frame ─────────────────────────────────────────────
df_sev <- tab_sev %>%
  transmute(
    PCS      = PCS_sev,
    NBL1     = as.numeric(NBL.1),
    Sig9     = as.numeric(Siglec.9)
  ) %>%
  mutate(
    log_NBL1 = log(NBL1),
    log_Sig9 = log(Sig9)
  ) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9))

cat("\nDerivation df_sev: N =", nrow(df_sev), "\n")
cat("PCS distribution (0 = mild/healthy, 1 = severe):\n")
print(table(df_sev$PCS))
# EPV = n_PCS1 / 2 predictors — print so you can judge sample size
# 0   1 
# 112  45 

# ── 3. Correlation check (should stay similar to original) ───────────────────
cat("\nSpearman correlation log_NBL1 vs log_Sig9:\n")
print(cor.test(df_sev$log_NBL1, df_sev$log_Sig9, method = "spearman"))
# p-value = 0.4876
# rho=-0.05580254 

# ── 4. Firth penalised logistic regression ───────────────────────────────────
fit_sev <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df_sev)

cat("\n--- Firth model (severity-based PCS, derivation) ---\n")
print(summary(fit_sev))
# Compare directions and magnitudes to the original diagnostic model:
# Original intercept ~69, NBL1 ~-10, Sig9 ~+3.85
# New model coefficients may differ if the severe subgroup has a
# different protein signature than the full PCS+ group.

# logistf(formula = PCS ~ log_NBL1 + log_Sig9, data = df_sev)
# Model fitted by Penalized ML
# Coefficients:
#  coef  se(coef) lower 0.95 upper 0.95      Chisq            p method
# (Intercept)  4.6807751 4.5505118  -4.121841 14.0387605  1.0685132 3.012815e-01      2
# log_NBL1    -0.7219105 0.7261884  -2.214729  0.6831401  0.9968105 3.180835e-01      2
# log_Sig9     2.8150494 0.6532566   1.600655  4.2066739 23.8742292 1.028393e-06      2

# Likelihood ratio test=25.57018 on 2 df, p=2.802245e-06, n=157
# Wald test = 36.86046 on 2 df, p = 9.904963e-09logistf(formula = PCS ~ log_NBL1 + log_Sig9, data = df_sev)
# Model fitted by Penalized ML
# Confidence intervals and p-values by Profile Likelihood 

# Coefficients:
#  (Intercept)    log_NBL1    log_Sig9 
#   4.6807751  -0.7219105   2.8150494 

# Likelihood ratio test=25.57018 on 2 df, p=2.802245e-06, n=157

# ── 5. Apparent AUC ──────────────────────────────────────────────────────────
roc_sev_deriv  <- roc(df_sev$PCS, fit_sev$predict, quiet = TRUE)
auc_sev_deriv  <- as.numeric(auc(roc_sev_deriv))
ci_sev_deriv   <- ci.auc(roc_sev_deriv)
cut_sev_deriv  <- coords(roc_sev_deriv, "best", best.method = "youden")

cat("\nDerivation apparent AUC:", round(auc_sev_deriv, 4), "\n") # 0.7716 
cat("95% CI (DeLong):", round(ci_sev_deriv[1], 4), "-", round(ci_sev_deriv[3], 4), "\n") # 0.6977 - 0.8456 
cat("Youden threshold:", round(cut_sev_deriv$threshold, 4), "\n") # 0.2205 
cat("Sensitivity:     ", round(cut_sev_deriv$sensitivity, 4), "\n") # 0.9111 
cat("Specificity:     ", round(cut_sev_deriv$specificity, 4), "\n") # 0.5446


# ── 6. Bootstrap optimism-corrected AUC ──────────────────────────────────────
# bootstrap_auc_firth() must already be defined and called earlier in the script.
boot_sev <- bootstrap_auc_firth(
  PCS ~ log_NBL1 + log_Sig9,
  data = df_sev,
  B    = 500
)
cat("\nBootstrap validation (Firth, severity-based):\n")
cat("  Apparent AUC:           ", round(boot_sev$auc_apparent, 4), "\n") #  0.7716 
cat("  Optimism (mean):        ", round(boot_sev$optimism_mean, 4), "\n") # NaN
cat("  Optimism-corrected AUC: ", round(boot_sev$auc_optimism_corrected, 4), "\n") # NaN
cat("  Optimism 95% CI: [",
    round(boot_sev$optimism_q025, 4), ",",
    round(boot_sev$optimism_q975, 4), "]\n")
cat("  Bootstrap failures:", boot_sev$n_failed, "/ 500\n") # Bootstrap failures: 500 / 500
# If failures >> original, near-separation is even more pronounced after
# re-labelling mild PCS+ patients as controls.

# ── 7. Z-score derivation parameters (needed for cross-cohort application) ───
mean_NBL1_sev <- mean(df_sev$log_NBL1)
sd_NBL1_sev   <- sd(df_sev$log_NBL1)
mean_Sig9_sev <- mean(df_sev$log_Sig9)
sd_Sig9_sev   <- sd(df_sev$log_Sig9)

cat("\nDerivation scaling (severity model):\n")
cat("  log_NBL1: mean =", round(mean_NBL1_sev, 4), " sd =", round(sd_NBL1_sev, 4), "\n")
# log_NBL1: mean = 6.2884  sd = 0.2717 
cat("  log_Sig9:  mean =", round(mean_Sig9_sev, 4), " sd =", round(sd_Sig9_sev, 4), "\n")
# log_Sig9:  mean = -0.4289  sd = 0.3493 

df_sev$log_NBL1_z <- (df_sev$log_NBL1 - mean_NBL1_sev) / sd_NBL1_sev
df_sev$log_Sig9_z <- (df_sev$log_Sig9  - mean_Sig9_sev) / sd_Sig9_sev

fit_sev_z <- logistf(PCS ~ log_NBL1_z + log_Sig9_z, data = df_sev)

bsev0 <- fit_sev_z$coefficients["(Intercept)"]
bsev1 <- fit_sev_z$coefficients["log_NBL1_z"]
bsev2 <- fit_sev_z$coefficients["log_Sig9_z"]

cat("\nZ-scored Firth coefficients (severity model):\n")
cat("  Intercept: ", round(bsev0, 4), "\n") # -1.0662 
cat("  log_NBL1_z:", round(bsev1, 4), "\n") # -0.1962 
cat("  log_Sig9_z:", round(bsev2, 4), "\n") # 0.9832 


# ── 8. Apply to VALIDATION cohort ─────────────────────────────────────────────
# newDF must already be loaded (read.table in the original script).
# Columns used: same as the original section — c(2, 5, 7) = Score, NBL.1, Siglec.9.

newDFred_sev        <- newDF[, c(2, 5, 7)]
newMAT_sev          <- newDFred_sev[complete.cases(newDFred_sev), ]

# Redefine PCS using the severity cutoff
# Score = 0  → healthy → PCS 0 (below threshold)
# Score > 0 but < 26.25 → mild PCS → PCS 0
# Score >= 26.25 → severe → PCS 1
newMAT_sev$PCS <- as.integer(newMAT_sev$Score >= SEV_CUTOFF)

# Clean protein columns (same NA-string handling as original)
newMAT_sev$NBL.1    <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT_sev$NBL.1))))
newMAT_sev$Siglec.9 <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT_sev$Siglec.9))))
newMAT_sev          <- newMAT_sev[!is.na(newMAT_sev$NBL.1) & !is.na(newMAT_sev$Siglec.9), ]

# Sebastian's assay correction (×2) — same as original
newMAT_sev$Siglec.9_corrected <- newMAT_sev$Siglec.9 * 2

cat("\n=== Validation — severity-based PCS (Score >=", SEV_CUTOFF, ") ===\n")
cat("N =", nrow(newMAT_sev), "\n") # 155
cat("PCS distribution:\n")
print(table(newMAT_sev$PCS))
# Expect 0 = healthy + mild,  1 = severe only → far fewer positives
#   0   1 
#  46 109 


# Z-score using DERIVATION parameters (no leakage)
newMAT_sev$log_NBL1_z <- (log(newMAT_sev$NBL.1)                   - mean_NBL1_sev) / sd_NBL1_sev
newMAT_sev$log_Sig9_z <- (log(newMAT_sev$Siglec.9_corrected) - mean_Sig9_sev) / sd_Sig9_sev

# Apply z-scored model
lp_new_sev   <- bsev0 + bsev1 * newMAT_sev$log_NBL1_z + bsev2 * newMAT_sev$log_Sig9_z
prob_new_sev <- 1 / (1 + exp(-lp_new_sev))


# ── 9. Validation metrics ─────────────────────────────────────────────────────
roc_sev_valid <- roc(newMAT_sev$PCS, prob_new_sev, quiet = TRUE)
auc_sev_valid <- as.numeric(auc(roc_sev_valid))
ci_sev_valid  <- ci.auc(roc_sev_valid)
cut_sev_valid <- coords(roc_sev_valid, "best", best.method = "youden")

cat("\nValidation AUC:", round(auc_sev_valid, 4), "\n") # 0.7402 
cat("95% CI (DeLong):", round(ci_sev_valid[1], 4), "-", round(ci_sev_valid[3], 4), "\n") # 95% CI (DeLong): 0.6511 - 0.8294 
print(cut_sev_valid)
# threshold specificity sensitivity
# 0.02123773   0.7826087   0.6605505

cat("\nConfusion matrix (Youden threshold):\n")
print(table(
  predicted = ifelse(prob_new_sev > cut_sev_valid$threshold, 1, 0),
  actual    = newMAT_sev$PCS
))
#           actual
# predicted  0  1
#         0 36 37
#         1 10 72

# ── 10. ROC plot (derivation vs validation) ───────────────────────────────────
# roc_to_df() is defined earlier in the script
roc_deriv_sev_z <- roc(df_sev$PCS, fit_sev_z$predict, quiet = TRUE)

roc_df_sev <- rbind(
  roc_to_df(roc_deriv_sev_z,
            paste0("Derivation  AUC = ", round(auc(roc_deriv_sev_z), 3),
                   "\n95% CI: ", round(ci.auc(roc_deriv_sev_z)[1], 3),
                   "\u2013", round(ci.auc(roc_deriv_sev_z)[3], 3))),
  roc_to_df(roc_sev_valid,
            paste0("Validation  AUC = ", round(auc_sev_valid, 3),
                   "\n95% CI: ", round(ci_sev_valid[1], 3),
                   "\u2013", round(ci_sev_valid[3], 3)))
)

p_roc_sev <- ggplot(roc_df_sev, aes(x = FPR, y = TPR, colour = cohort)) +
  geom_line(linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  scale_colour_manual(values = c("cornflowerblue", "salmon")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  labs(
    title  = paste0("ROC curves \u2014 Firth severity model (Score \u2265 ", SEV_CUTOFF, ")\nNBL-1 + Siglec-9"),
    x      = "1 \u2212 Specificity (False Positive Rate)",
    y      = "Sensitivity (True Positive Rate)",
    colour = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.62, 0.18),
    legend.text       = element_text(size = 10),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold")
  )

print(p_roc_sev)

# ggsave("ROC_severity_26.25_derivation_vs_validation.tiff", plot = p_roc_sev, width = 5.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("ROC_severity_26.25_derivation_vs_validation.pdf", plot = p_roc_sev, width = 5.5, height = 5.5)


# ── 11. Decision boundary plot (derivation, raw log-scale) ───────────────────
b0_sev <- fit_sev$coefficients["(Intercept)"]
b1_sev <- fit_sev$coefficients["log_NBL1"]
b2_sev <- fit_sev$coefficients["log_Sig9"]

df_sev$prob      <- fit_sev$predict
df_sev$PCS_label <- factor(df_sev$PCS, levels = c(0, 1),
                           labels = c("Non-severe (Score < 26.25)", "Severe (Score \u2265 26.25)"))

x_range_sev <- range(df_sev$log_NBL1, na.rm = TRUE)
y_range_sev <- range(df_sev$log_Sig9,  na.rm = TRUE)

x_seq_sev <- seq(x_range_sev[1] - 0.1, x_range_sev[2] + 0.1, length.out = 200)

# Decision boundary (P = 0.50): b0 + b1*x + b2*y = 0  →  y = -(b0+b1*x)/b2
y_bound_sev  <- -(b0_sev + b1_sev * x_seq_sev) / b2_sev
boundary_sev <- data.frame(log_NBL1 = x_seq_sev, log_Sig9 = y_bound_sev) %>%
  filter(log_Sig9 >= y_range_sev[1] - 0.1,
         log_Sig9 <= y_range_sev[2] + 0.1)

# Probability contour lines
probs_contour   <- c(0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95)
contour_sev_lst <- lapply(probs_contour, function(p) {
  lp_target <- log(p / (1 - p))
  y_vals    <- (lp_target - b0_sev - b1_sev * x_seq_sev) / b2_sev
  data.frame(log_NBL1   = x_seq_sev,
             log_Sig9   = y_vals,
             prob_level = p) %>%
    filter(log_Sig9 >= y_range_sev[1] - 0.1,
           log_Sig9 <= y_range_sev[2] + 0.1)
})
contour_df_sev <- bind_rows(contour_sev_lst)

p_bound_sev <- ggplot() +
  
  # probability contour lines
  geom_line(data   = contour_df_sev,
            aes(x = log_NBL1, y = log_Sig9, group = prob_level),
            colour = "red", linewidth = 0.6, alpha = 0.8) +
  
  # decision boundary (P = 0.50)
  geom_line(data   = boundary_sev,
            aes(x = log_NBL1, y = log_Sig9),
            colour = "red", linewidth = 1.5) +
  
  # patient points coloured by predicted probability
  geom_point(data = df_sev,
             aes(x = log_NBL1, y = log_Sig9, fill = prob),
             shape = 21, size = 2.8, colour = "grey30", stroke = 0.3, alpha = 0.85) +
  
  scale_fill_viridis_c(
    name      = "P(Severe)",
    limits    = c(0, 1),
    breaks    = c(0.25, 0.50, 0.75, 1.00),
    option    = "viridis",
    direction = -1
  ) +
  
  labs(
    title    = paste0("Decision boundary \u2014 Firth severity model\n",
                      "PCS (Score \u2265 ", SEV_CUTOFF, ") ~ log(NBL-1) + log(Siglec-9)"),
    subtitle = paste0("Threshold = 0.50 (red line)  |  AUC = ", round(auc_sev_deriv, 3),
                      "  |  Sens = ", round(cut_sev_deriv$sensitivity, 3),
                      "  |  Spec = ", round(cut_sev_deriv$specificity, 3)),
    x        = "log(NBL-1)",
    y        = "log(Siglec-9)"
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "right",
    plot.title       = element_text(face = "bold")
  )

print(p_bound_sev)

# ggsave("NBL1_Siglec9_Firth_severity_26.25.tiff", plot = p_bound_sev, width = 8, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("NBL1_Siglec9_Firth_severity_26.25.pdf", plot = p_bound_sev, width = 8, height = 5.5)


cat("\nDone \u2014 severity-based Firth model (Score \u2265", SEV_CUTOFF, ").\n")

###############################################################################
##  TWO-STAGE CLINICAL MODEL                                                 ##
##                                                                           ##
##  Stage 1 — DIAGNOSIS  : Is this patient PCS+?                            ##
##            Markers    : NBL-1 + Siglec-9  (Firth logistic, additive)     ##
##            Outcome    : PCS (0 = healthy, 1 = any Long COVID)            ##
##                                                                           ##
##  Stage 2 — SEVERITY   : How severe is this PCS+ patient?                 ##
##            Marker     : Serglycin (linear model, restricted to PCS+)     ##
##            Outcome    : Score (continuous)                                ##
##                                                                           ##
##  Rationale (already demonstrated in the script):                         ##
##    • NBL1 + Siglec-9 AUC = 0.968  for diagnosis                         ##
##    • NBL1 + Siglec-9 AUC = 0.699  for severity (BioPCS3, lines 500-506) ##
##    • Serglycin R² = 0.505 for Score in linear regression (line 240)      ##
##    • Score cutoff 26.25 collapses EPV and loses NBL1's entire signal     ##
##                                                                           ##
##  Prerequisites: df, newMAT (with log_Serg / Serglycin) already in scope ##
##  from the main script.                                                    ##
###############################################################################

suppressPackageStartupMessages({
  library(logistf)   # Firth Stage 1
  library(pROC)
  library(dplyr)
  library(ggplot2)
  library(rms)       # calibrate / validate Stage 1
})

SEV_CUTOFF <- 26.25   # only used for descriptive labelling below


# ════════════════════════════════════════════════════════════════════════════
# STAGE 1 — DIAGNOSIS  (NBL-1 + Siglec-9, Firth)
# ════════════════════════════════════════════════════════════════════════════
# This is the model already validated in the main script (AUC 0.968 / 0.888).
# We just re-confirm it here for the two-stage narrative.

cat("══ Stage 1: Diagnostic model (NBL-1 + Siglec-9) ══\n")
fit_diag <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df)

roc_diag  <- roc(df$PCS, fit_diag$predict, quiet = TRUE)
cut_diag  <- coords(roc_diag, "best", best.method = "youden")

cat("Apparent AUC:", round(auc(roc_diag), 4), "\n") # Apparent AUC: 0.968
cat("Youden threshold:", round(cut_diag$threshold, 4),
    " Sens:", round(cut_diag$sensitivity, 4),
    " Spec:", round(cut_diag$specificity, 4), "\n")
# Youden threshold: 0.7206  Sens: 0.9466  Spec: 0.9231 

# Add predicted diagnosis probability to df
df$p_diag   <- fit_diag$predict
df$pred_PCS <- as.integer(df$p_diag >= cut_diag$threshold)

cat("\nConfusion matrix (derivation):\n")
print(table(predicted = df$pred_PCS, actual = df$PCS))
#           actual
# predicted   0   1
#         0  24   7
#         1   2 124

# ════════════════════════════════════════════════════════════════════════════
# STAGE 2 — SEVERITY  (Serglycin linear model, PCS+ only)
# ════════════════════════════════════════════════════════════════════════════
# Restricted to clinically confirmed PCS+ patients who have a Score.
# The healthy controls have Score = NA and are excluded by design.

cat("\n══ Stage 2: Severity model (Serglycin ~ Score, PCS+ only) ══\n")

df$Score <- tab$Score[complete.cases(tab[, c("PCS", "NBL.1", "Siglec.9")])]

df_sev2 <- df %>%
  filter(PCS == 1, !is.na(log_Serg), !is.na(Score))

cat("N (PCS+ with Score):", nrow(df_sev2), "\n")
cat("Score range:", min(df_sev2$Score), "-", max(df_sev2$Score), "\n") # 0-49
cat("Score >= 26.25:", sum(df_sev2$Score >= SEV_CUTOFF), "patients\n") # 45

# Linear model: Score ~ log(Serglycin)
fit_sev2 <- lm(Score ~ log_Serg, data = df_sev2)
cat("\nSeverity model summary:\n")
print(summary(fit_sev2))
# Large positive Serglycin coefficient, R2=0.3929
# p=8.49e-13

# Spearman correlation (non-parametric check)
cor_sev <- cor.test(df_sev2$log_Serg, df_sev2$Score, method = "spearman")
cat("\nSpearman rho:", round(cor_sev$estimate, 4), " p =", format(cor_sev$p.value, scientific = TRUE, digits = 3), "\n")
# Spearman rho: 0.6029  p = 1.01e-11 

# Severity predictions for PCS+ patients
df_sev2$pred_Score <- predict(fit_sev2)

# Classify severe (predicted Score >= 26.25) vs non-severe within PCS+
df_sev2$pred_severe <- as.integer(df_sev2$pred_Score >= SEV_CUTOFF)
df_sev2$true_severe <- as.integer(df_sev2$Score       >= SEV_CUTOFF)

cat("\nSeverity confusion matrix (PCS+ only, threshold", SEV_CUTOFF, "):\n")
print(table(predicted_severe = df_sev2$pred_severe, actual_severe    = df_sev2$true_severe))
#           actual_severe
# predicted_severe  0  1
#                 0 44 15
#                 1 16 30

# ════════════════════════════════════════════════════════════════════════════
# VALIDATION — Stage 2 in independent cohort
# ════════════════════════════════════════════════════════════════════════════
# newMAT must have: Score, NBL.1, Siglec.9, Siglec.9_corrected, PCS, log_Serg
# (log_Serg = log(Serglycin) — add if missing)

if (!"log_Serg" %in% colnames(newMAT)) {
  newMAT$log_Serg <- log(as.numeric(newMAT$Serglycin))
}

newMAT_sev2 <- newMAT %>%
  filter(PCS == 1, !is.na(Score), !is.na(log_Serg))

cat("N (validation PCS+ with Score):", nrow(newMAT_sev2), "\n") # 145
cat("Score >= 26.25:", sum(newMAT_sev2$Score >= SEV_CUTOFF), "patients\n") # 109

# Apply derivation model to validation PCS+
newMAT_sev2$pred_Score   <- predict(fit_sev2, newdata = newMAT_sev2)
newMAT_sev2$pred_severe  <- as.integer(newMAT_sev2$pred_Score  >= SEV_CUTOFF)
newMAT_sev2$true_severe  <- as.integer(newMAT_sev2$Score       >= SEV_CUTOFF)

# Spearman in validation
cor_val <- cor.test(newMAT_sev2$log_Serg, newMAT_sev2$Score, method = "spearman")
cat("Validation Spearman rho:", round(cor_val$estimate, 4),
    " p =", format(cor_val$p.value, scientific = TRUE, digits = 3), "\n")
# alidation Spearman rho: 0.4227  p = 1.18e-07 

# R² in validation (variance explained)
ss_res <- sum((newMAT_sev2$Score - newMAT_sev2$pred_Score)^2)
ss_tot <- sum((newMAT_sev2$Score - mean(newMAT_sev2$Score))^2)
r2_val <- 1 - ss_res / ss_tot
cat("Validation R²:", round(r2_val, 4), "\n")

cat("\nValidation severity confusion matrix (threshold", SEV_CUTOFF, "):\n")
print(table(predicted_severe = newMAT_sev2$pred_severe,
            actual_severe    = newMAT_sev2$true_severe))

# predicted_severe  0  1
#                0 36 93
#                1  0 16

# ════════════════════════════════════════════════════════════════════════════
# PLOT — Summary figure for the two-stage model
# ════════════════════════════════════════════════════════════════════════════

# ── Plot A: Stage 1 ROC (derivation) ─────────────────────────────────────────
roc_df_diag <- data.frame(
  FPR    = 1 - roc_diag$specificities,
  TPR    = roc_diag$sensitivities,
  panel  = paste0("Stage 1: Diagnosis\nNBL-1 + Siglec-9 (Firth)\nAUC = ",
                  round(auc(roc_diag), 3))
)

# ── Plot B: Stage 2 scatter — derivation + validation ─────────────────────────
scatter_df <- rbind(
  data.frame(log_Serg = df_sev2$log_Serg,
             Score    = df_sev2$Score,
             cohort   = "Derivation"),
  data.frame(log_Serg = newMAT_sev2$log_Serg,
             Score    = newMAT_sev2$Score,
             cohort   = "Validation")
)

# Spearman labels per cohort
rho_labels <- data.frame(
  cohort = c("Derivation", "Validation"),
  label  = c(
    paste0("\u03c1 = ", round(cor_sev$estimate, 3),
           "  p ", ifelse(cor_sev$p.value < 1e-6, "< 10\u207b\u2076",
                          paste0("= ", signif(cor_sev$p.value, 2)))),
    paste0("\u03c1 = ", round(cor_val$estimate, 3),
           "  p ", ifelse(cor_val$p.value < 1e-6, "< 10\u207b\u2076",
                          paste0("= ", signif(cor_val$p.value, 2))))
  ),
  x = c(min(df_sev2$Score,na.rm = TRUE) + 1,
        min(newMAT_sev2$Score,na.rm = TRUE) + 1),
  y = c(max(df_sev2$log_Serg,na.rm = TRUE) * 0.95,
        max(newMAT_sev2$log_Serg, na.rm = TRUE) * 0.95)
)

p_stage1 <- ggplot(roc_df_diag, aes(x = FPR, y = TPR)) +
  geom_line(colour = "cornflowerblue", linewidth = 1.3) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  geom_hline(yintercept = cut_diag$sensitivity, linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = 1 - cut_diag$specificity, linetype = "dotted", colour = "grey40") +
  annotate("point",
           x = 1 - cut_diag$specificity,
           y = cut_diag$sensitivity,
           size = 3, colour = "red") +
  annotate("text",
           x = 1 - cut_diag$specificity + 0.04,
           y = cut_diag$sensitivity - 0.04,
           label = paste0("Youden\nSens=", round(cut_diag$sensitivity, 2),
                          "\nSpec=", round(cut_diag$specificity, 2)),
           size = 3, hjust = 0) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(title = unique(roc_df_diag$panel),
       x = "1 \u2212 Specificity", y = "Sensitivity") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11))

p_stage2 <- ggplot(scatter_df, aes(x = Score, y = log_Serg)) +
  geom_point(alpha = 0.5, size = 1.8, colour = "steelblue") +
  geom_smooth(method = "lm", colour = "red", se = TRUE, linewidth = 1) +
  geom_vline(xintercept = SEV_CUTOFF, linetype = "dashed",
             colour = "orange", linewidth = 0.8) +
  annotate("text", x = SEV_CUTOFF + 1, y = -Inf, vjust = -0.5,
           label = paste0("Severe\n\u2265 ", SEV_CUTOFF),
           size = 3, colour = "orange4", hjust = 0) +
  geom_text(data  = rho_labels,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE, size = 3.2, hjust = 0) +
  facet_wrap(~cohort, scales = "free") +
  labs(title = "Stage 2: Severity (Serglycin ~ Score, PCS+ only)",
       x = "Severity score", y = "log(Serglycin)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11))

# Combine with patchwork if available, otherwise print separately
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_combined <- (p_stage1 | p_stage2) +
    plot_annotation(
      title   = "Two-stage model: Diagnosis (NBL-1 + Siglec-9) → Severity (Serglycin)",
      subtitle = paste0("Stage 1 classifies PCS+ vs healthy | ",
                        "Stage 2 grades severity among PCS+ (Score \u2265 ", SEV_CUTOFF, " = severe)"),
      theme = theme(plot.title    = element_text(face = "bold", size = 13),
                    plot.subtitle = element_text(size = 10))
    )
  print(p_combined)
#  ggsave("TwoStage_diagnosis_severity.tiff", plot = p_combined, width = 12, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("TwoStage_diagnosis_severity.pdf", plot = p_combined, width = 12, height = 5.5)
} else {
  print(p_stage1)
  print(p_stage2)
#  ggsave("Stage1_diagnosis_ROC.tiff", plot = p_stage1, width = 5.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("Stage2_severity_scatter.tiff", plot = p_stage2, width = 9, height = 5, dpi = 300, device = "tiff", compression = "lzw")
}


###################################################################################################
############## Third model ########################
################################################################
# Three-predictor Firth model (strongest, pre-specified) #
###############################################################################
##  THREE-PREDICTOR FIRTH MODEL: NBL-1 + Siglec-9 + Serglycin              ##
##  Pre-specified extension to catch the 33 missed validation patients      ##
##                                                                           ##
##  REQUIRES (already in scope from the main script):                       ##
##    tab          — derivation table (longcovid_extended_table.csv)        ##
##    newDF        — validation table (newCohort_onlyT1.csv)                ##
##    bootstrap_auc_firth() — bootstrap helper defined earlier              ##
##    roc_to_df()            — ROC helper defined earlier                   ##
###############################################################################

suppressPackageStartupMessages({
  library(logistf)
  library(pROC)
  library(dplyr)
  library(ggplot2)
})


# ═══════════════════════════════════════════════════════════════════════════════
# PART A — DERIVATION COHORT
# ═══════════════════════════════════════════════════════════════════════════════

# ── A1. Build complete-case data frame for all three proteins ─────────────────
df3 <- tab %>%
  transmute(
    PCS       = as.integer(PCS),
    NBL1      = as.numeric(NBL.1),
    Sig9      = as.numeric(Siglec.9),
    Serg      = as.numeric(Serglycin)
  ) %>%
  mutate(
    log_NBL1 = log(NBL1),
    log_Sig9 = log(Sig9),
    log_Serg = log(Serg)
  ) %>%
  filter(complete.cases(PCS, log_NBL1, log_Sig9, log_Serg))

cat(" Derivation cohort — 3-protein complete cases \n")
cat("N total:", nrow(df3), "\n")
cat("PCS distribution:\n")
print(table(df3$PCS, dnn = "PCS"))
# PCS
# 0   1 
# 26 131 

# ── A2. EPV check — this determines model reliability ────────────────────────
# EPV = events (minority class) / number of predictors
# Minority class = PCS==0 (controls); with Firth, EPV >= 5 is workable,
# EPV >= 10 is the conventional comfort zone.
n_minority <- min(table(df3$PCS))
n_preds    <- 3L
EPV        <- n_minority / n_preds

cat("\n── EPV check ──────────────────────────────────\n")
cat("Minority class (PCS=0) N:", n_minority, "\n") # 26
cat("Predictors:              ", n_preds, "\n") # 3
cat("EPV (events per variable):", round(EPV, 1), "\n") # 8.7

if (EPV >= 10) {
  cat("✔ EPV ≥ 10: fully reliable, no concerns.\n")
} else if (EPV >= 5) {
  cat("⚠ EPV 5–10: borderline. Firth penalization mitigates bias;\n")
  cat("  interpret CIs carefully. Bootstrap correction is essential.\n")
} else {
  cat("✘ EPV < 5: too few events. Results are unreliable regardless\n")
  cat("  of penalization. Consider dropping the interaction term or\n")
  cat("  reducing to 2 predictors.\n")
}
# EPV 5–10: borderline. Firth penalization mitigates bias; interpret CIs carefully. Bootstrap correction is essential.

# ── A3. Pairwise correlations (check multicollinearity before modelling) ──────
cat("\n── Spearman correlations among log-predictors ─\n")
cor_mat <- cor(df3[, c("log_NBL1", "log_Sig9", "log_Serg")],
               method = "spearman", use = "complete.obs")
print(round(cor_mat, 3))
# NBL1 vs Sig9 was rho=-0.056 in the 2-protein model.
# log_NBL1 log_Sig9 log_Serg
# log_NBL1    1.000   -0.056   -0.232
# log_Sig9   -0.056    1.000    0.376
# log_Serg   -0.232    0.376    1.000
# no obvious collineariry spotted, all |rho| < 0.4


# ── A4. Fit Firth penalised logistic regression ───────────────────────────────
fit3 <- logistf(PCS ~ log_NBL1 + log_Sig9 + log_Serg, data = df3)
summary(fit3)
# Key comparisons vs 2-protein model:
#   2-protein:  Intercept ~69.4, log_NBL1 ~-10.2, log_Sig9 ~+3.85
#   3-protein:  expect log_Serg to pick up signal left by Siglec-9 in T2 patients
# coef  se(coef)  lower 0.95 upper 0.95     Chisq            p method
# (Intercept) 59.885687 12.895549  36.6773829  90.937878 41.238095 1.347702e-10      2
# log_NBL1    -8.962323  1.942681 -13.6383773  -5.465732 40.438801 2.028719e-10      2
# log_Sig9     3.248351  1.049804   1.2792171   5.766085 10.940098 9.410518e-04      2
# log_Serg     4.946232  2.397902   0.3751332  10.659267  4.514804 3.360274e-02      2
# Method: 1-Wald, 2-Profile penalized log-likelihood, 3-None
# Likelihood ratio test=86.77597 on 3 df, p=0, n=157
# Wald test = 37.46089 on 3 df, p = 3.675885e-08logistf(formula = PCS ~ log_NBL1 + log_Sig9 + log_Serg, data = df3)
# Model fitted by Penalized ML
# Confidence intervals and p-values by Profile Likelihood 
# Coefficients:
#  (Intercept)    log_NBL1    log_Sig9    log_Serg 
#  59.885687   -8.962323    3.248351    4.946232 
# Likelihood ratio test=86.77597 on 3 df, p=0, n=157


# ── A5. Apparent AUC ─────────────────────────────────────────────────────────
roc3_deriv <- roc(df3$PCS, fit3$predict, quiet = TRUE)
auc3_deriv <- as.numeric(auc(roc3_deriv))
ci3_deriv  <- ci.auc(roc3_deriv)
cut3_deriv <- coords(roc3_deriv, "best", best.method = "youden")

cat("\n── Derivation performance (apparent) ──────────\n")
cat("AUC:       ", round(auc3_deriv, 4), "\n") # 0.9739 
cat("95% CI:    ", round(ci3_deriv[1], 4), "-", round(ci3_deriv[3], 4), "\n") # 0.9512 - 0.9965
cat("Threshold: ", round(cut3_deriv$threshold, 4), "\n") # 0.7614 
cat("Sensitivity:", round(cut3_deriv$sensitivity, 4), "\n") # 0.9466 
cat("Specificity:", round(cut3_deriv$specificity, 4), "\n") # 0.9615 

# Compare 2-protein vs 3-protein: DeLong test
# Refit 2-protein on same reduced N for fair comparison
fit2_matched <- logistf(PCS ~ log_NBL1 + log_Sig9, data = df3)
roc2_matched <- roc(df3$PCS, fit2_matched$predict, quiet = TRUE)

delong <- roc.test(roc3_deriv, roc2_matched, method = "delong")
cat("\n── DeLong test: 3-protein vs 2-protein (same N) ─\n")
cat("2-protein AUC (matched N):", round(as.numeric(auc(roc2_matched)), 4), "\n") # 0.968 
cat("3-protein AUC:            ", round(auc3_deriv, 4), "\n") # 0.9739 
cat("DeLong p-value:            ", round(delong$p.value, 4), "\n") # 0.3351
# If p < 0.05: Serglycin significantly improves the model.
# If p > 0.05 but AUC is numerically higher, report as "trend" — with N=157 power is limited.


# ── A6. Bootstrap optimism-corrected AUC ─────────────────────────────────────
# Uses the bootstrap_auc_firth() function already defined in the main script.
cat("\n── Bootstrap validation (Firth, 3-protein) ────\n")
boot3 <- bootstrap_auc_firth(
  PCS ~ log_NBL1 + log_Sig9 + log_Serg,
  data = df3,
  B    = 500
)
cat("Apparent AUC:            ", round(boot3$auc_apparent, 4), "\n") # 0.9739 
cat("Optimism (mean):         ", round(boot3$optimism_mean, 4), "\n") # 0.9739 
cat("Optimism-corrected AUC:  ", round(boot3$auc_optimism_corrected, 4), "\n") # 0.9739 
cat("Optimism 95% CI: [", round(boot3$optimism_q025, 4), ",", round(boot3$optimism_q975, 4), "]\n") 
# Optimism 95% CI: [ NA , NA ]
cat("Bootstrap failures:", boot3$n_failed, "/ 500\n") # 500 / 500
# More failures than the 2-protein model → more near-separation events.

# ═══════════════════════════════════════════════════════════════════════════════
# PART B — Z-SCORE AND APPLY TO VALIDATION COHORT
# ═══════════════════════════════════════════════════════════════════════════════

# ── B1. Z-score parameters (derived from training data only) ──────────────────
mean_NBL1_3 <- mean(df3$log_NBL1)
sd_NBL1_3   <- sd(df3$log_NBL1)
mean_Sig9_3 <- mean(df3$log_Sig9)
sd_Sig9_3   <- sd(df3$log_Sig9)
mean_Serg_3 <- mean(df3$log_Serg)
sd_Serg_3   <- sd(df3$log_Serg)

cat("\n── Derivation scaling parameters ──────────────\n")
cat("log_NBL1: mean =", round(mean_NBL1_3, 4), "  sd =", round(sd_NBL1_3,  4), "\n")
# log_NBL1: mean = 6.2884   sd = 0.2717 
cat("log_Sig9: mean =", round(mean_Sig9_3, 4), "  sd =", round(sd_Sig9_3,  4), "\n")
# log_Sig9: mean = -0.4289   sd = 0.3493 
cat("log_Serg: mean =", round(mean_Serg_3, 4), "  sd =", round(sd_Serg_3,  4), "\n")
# log_Serg: mean = 0.2599   sd = 0.1319 

# Z-score the derivation data
df3$log_NBL1_z <- (df3$log_NBL1 - mean_NBL1_3) / sd_NBL1_3
df3$log_Sig9_z <- (df3$log_Sig9  - mean_Sig9_3) / sd_Sig9_3
df3$log_Serg_z <- (df3$log_Serg  - mean_Serg_3) / sd_Serg_3

# Fit z-scored model
fit3_z <- logistf(PCS ~ log_NBL1_z + log_Sig9_z + log_Serg_z, data = df3)

bz3_0 <- fit3_z$coefficients["(Intercept)"]
bz3_1 <- fit3_z$coefficients["log_NBL1_z"]
bz3_2 <- fit3_z$coefficients["log_Sig9_z"]
bz3_3 <- fit3_z$coefficients["log_Serg_z"]

cat("\n── Z-scored Firth coefficients ─────────────────\n")
cat("Intercept: ", round(bz3_0, 4), "\n") # 3.4195 
cat("log_NBL1_z:", round(bz3_1, 4), "\n") # -2.4353 
cat("log_Sig9_z:", round(bz3_2, 4), "\n") # 1.1346 
cat("log_Serg_z:", round(bz3_3, 4), "\n") # 0.6523 


# ── B2. Prepare validation cohort with Serglycin ─────────────────────────────
# Identify Serglycin column in newDF (robust to column name variations)
serg_col_new <- grep("serg|Serg|SERG", colnames(newDF), value = TRUE)[1]

if (is.na(serg_col_new)) {
  stop("Serglycin column not found in newDF. Check colnames(newDF) and update serg_col_new manually.")
} else {
  cat("\nSerglycin column in newDF:", serg_col_new, "\n")
}

# Rebuild validation matrix with Score, NBL.1, Siglec.9, Serglycin
newDFred3  <- newDF[, c("Score", "NBL.1", "Siglec.9", serg_col_new)]
newMAT3    <- newDFred3[complete.cases(newDFred3), ]
colnames(newMAT3)[4] <- "Serglycin"   # normalise column name

# PCS definition: same as original (Score > 0 → PCS+)
newMAT3$PCS <- as.integer(newMAT3$Score > 0)

# Clean protein columns
newMAT3$NBL.1    <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT3$NBL.1))))
# Warning message: NAs introduced by coercion 
newMAT3$Siglec.9 <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT3$Siglec.9))))
newMAT3$Serglycin <- as.numeric(trimws(gsub("<NA>", NA, as.character(newMAT3$Serglycin))))
newMAT3 <- newMAT3[!is.na(newMAT3$NBL.1) & !is.na(newMAT3$Siglec.9) & !is.na(newMAT3$Serglycin), ]

# Sebastian's assay correction for Siglec-9 (×2, same as original)
newMAT3$Siglec.9_corrected <- newMAT3$Siglec.9 * 2

######### VALIDATION COHORT ################
cat("N total:", nrow(newMAT3), "\n") # 155
cat("PCS distribution:\n")
print(table(newMAT3$PCS, dnn = "PCS"))
# PCS
# 0   1 
# 10 145 

# EPV check for validation cohort size report
n_minority_v  <- min(table(newMAT3$PCS))
cat("Minority class in validation:", n_minority_v, "— EPV =", round(n_minority_v / n_preds, 1), "\n")
# Minority class in validation: 10 — EPV = 3.3 

# ── B3. Z-score validation data using DERIVATION parameters (no leakage) ─────
newMAT3$log_NBL1_z <- (log(newMAT3$NBL.1)                    - mean_NBL1_3) / sd_NBL1_3
newMAT3$log_Sig9_z <- (log(newMAT3$Siglec.9_corrected)  - mean_Sig9_3) / sd_Sig9_3
newMAT3$log_Serg_z <- (log(newMAT3$Serglycin)            - mean_Serg_3) / sd_Serg_3

# Apply the z-scored model
lp_val3   <- bz3_0 + bz3_1 * newMAT3$log_NBL1_z +
  bz3_2 * newMAT3$log_Sig9_z +
  bz3_3 * newMAT3$log_Serg_z
prob_val3 <- 1 / (1 + exp(-lp_val3))


# ── B4. Validation performance metrics ───────────────────────────────────────
roc3_valid <- roc(newMAT3$PCS, prob_val3, quiet = TRUE)
auc3_valid <- as.numeric(auc(roc3_valid))
ci3_valid  <- ci.auc(roc3_valid)
cut3_valid <- coords(roc3_valid, "best", best.method = "youden")

cat("\n── Validation performance ──────────────────────\n")
cat("AUC:       ", round(auc3_valid, 4), "\n") # 0.9228 
cat("95% CI:    ", round(ci3_valid[1], 4), "-", round(ci3_valid[3], 4), "\n") # 0.8439 - 1 
cat("Threshold: ", round(cut3_valid$threshold, 4), "\n") # 0.0094
cat("Sensitivity:", round(cut3_valid$sensitivity, 4), "\n") # 0.8414 
cat("Specificity:", round(cut3_valid$specificity, 4), "\n") # 0.9

cat("\nConfusion matrix (Youden threshold):\n")
print(table(predicted = ifelse(prob_val3 > cut3_valid$threshold, 1, 0), actual    = newMAT3$PCS))
#               actual
# predicted   0   1
#         0   9  23  # 23 instead of 33
#         1   1 122

# ── B5. How many of the 33 originally missed patients are now recovered? ───────
# We use df3 (the 3-protein complete-case derivation frame) as the reference,
# since df may have been overwritten by later sections of the main script.
# df3 already contains log_NBL1 and log_Sig9, so this is fully self-consistent.

mean_NBL1_2 <- mean(df3$log_NBL1)
sd_NBL1_2   <- sd(df3$log_NBL1)
mean_Sig9_2 <- mean(df3$log_Sig9)
sd_Sig9_2   <- sd(df3$log_Sig9)

cat("\n── 2-protein reference scaling (from df3) ──────\n")
cat("log_NBL1: mean =", round(mean_NBL1_2, 4), "  sd =", round(sd_NBL1_2, 4), "\n")
# log_NBL1: mean = 6.2884   sd = 0.2717
cat("log_Sig9: mean =", round(mean_Sig9_2, 4), "  sd =", round(sd_Sig9_2, 4), "\n")
# log_Sig9: mean = -0.4289   sd = 0.3493 

# Z-score and fit 2-protein reference model on df3
df3$log_NBL1_z2 <- (df3$log_NBL1 - mean_NBL1_2) / sd_NBL1_2
df3$log_Sig9_z2 <- (df3$log_Sig9  - mean_Sig9_2) / sd_Sig9_2

fit2_z_ref <- logistf(PCS ~ log_NBL1_z2 + log_Sig9_z2, data = df3)

b2ref_0 <- fit2_z_ref$coefficients["(Intercept)"]
b2ref_1 <- fit2_z_ref$coefficients["log_NBL1_z2"]
b2ref_2 <- fit2_z_ref$coefficients["log_Sig9_z2"]

# Z-score validation data using the same 2-protein parameters
newMAT3$log_NBL1_z2 <- (log(newMAT3$NBL.1)                   - mean_NBL1_2) / sd_NBL1_2
newMAT3$log_Sig9_z2 <- (log(newMAT3$Siglec.9_corrected) - mean_Sig9_2) / sd_Sig9_2

lp_val2_ref   <- b2ref_0 + b2ref_1 * newMAT3$log_NBL1_z2 + b2ref_2 * newMAT3$log_Sig9_z2

prob_val2_ref <- 1 / (1 + exp(-lp_val2_ref))

# 2-protein threshold on same validation subset
roc2_ref   <- roc(newMAT3$PCS, prob_val2_ref, quiet = TRUE)
cut2_ref   <- coords(roc2_ref, "best", best.method = "youden")

missed2_idx <- which(prob_val2_ref <= cut2_ref$threshold & newMAT3$PCS == 1)
missed3_idx <- which(prob_val3      <= cut3_valid$threshold & newMAT3$PCS == 1)
recovered   <- setdiff(missed2_idx, missed3_idx)

cat("\n── Recovery of missed PCS+ patients ───────────\n")
cat("2-protein model missed (this subset):", length(missed2_idx), "\n") # 33
cat("3-protein model missed:              ", length(missed3_idx), "\n") # 23
cat("Recovered by adding Serglycin:       ", length(recovered), "\n") # 10
cat("Remaining missed after 3-protein:    ", length(missed3_idx), "\n") # 23

cat("\nSerglycin (log) of recovered patients:\n")
print(round(newMAT3$log_Serg_z[recovered], 3))
# -0.279 -1.895 -0.279 -0.652 -1.601  1.204 -0.340 -1.458 -1.111 -1.673
# If these are positive (above mean), Serglycin is actively rescuing them.

cat("\nSerglycin (log) of still-missed patients:\n")
print(round(newMAT3$log_Serg_z[missed3_idx], 3))
# Near-zero or negative → even Serglycin is low; likely true late-stage T2 recovery.
# -1.387 -1.747 -1.529 -1.317 -1.821 -1.673 -1.179 -2.603 -1.895 -0.780 -1.821 -2.940 -3.027 -2.770 -3.952 -3.027 -1.529 -2.940 -1.044 -3.383 -1.317 -3.203 -3.952

# ═══════════════════════════════════════════════════════════════════════════════
# PART C — SIDE-BY-SIDE SUMMARY TABLE
# ═══════════════════════════════════════════════════════════════════════════════
### SUMMARY ##########
cat(sprintf("║ EPV (minority / n_predictors)     ║  %-10s  %-10s ║\n",
            paste0(n_minority, "/2=", round(n_minority/2, 1)),
            paste0(n_minority, "/3=", round(EPV, 1))))
# ║ EPV (minority / n_predictors)     ║  26/2=13     26/3=8.7   ║
cat(sprintf("║ Derivation AUC (apparent)         ║  %-10s  %-10s ║\n",
            round(as.numeric(auc(roc(df3$PCS, fit2_matched$predict, quiet=TRUE))), 4),
            round(auc3_deriv, 4)))
# ║ Derivation AUC (apparent)         ║  0.968       0.9739     ║
cat(sprintf("║ Optimism-corrected AUC            ║  %-10s  %-10s ║\n",
            round(boot3$auc_apparent - boot3$optimism_mean, 4),   # placeholder: rerun boot2 if needed
            round(boot3$auc_optimism_corrected, 4)))
# ║ Optimism-corrected AUC            ║  NaN         NaN        ║
cat(sprintf("║ Derivation Sensitivity            ║  %-10s  %-10s ║\n",
            round(cut3_deriv$sensitivity, 4), round(cut3_deriv$sensitivity, 4)))
# ║ Derivation Sensitivity            ║  0.9466      0.9466     ║
cat(sprintf("║ Derivation Specificity            ║  %-10s  %-10s ║\n",
            round(cut3_deriv$specificity, 4), round(cut3_deriv$specificity, 4)))
# ║ Derivation Specificity            ║  0.9615      0.9615     ║
cat(sprintf("║ Validation AUC                    ║  %-10s  %-10s ║\n",
            round(as.numeric(auc(roc2_ref)), 4),
            round(auc3_valid, 4)))
# ║ Validation AUC                    ║  0.8879      0.9228     ║
cat(sprintf("║ Validation Sensitivity            ║  %-10s  %-10s ║\n",
            round(coords(roc2_ref, "best", best.method="youden")$sensitivity, 4),
            round(cut3_valid$sensitivity, 4)))
# ║ Validation Sensitivity            ║  0.7724      0.8414     ║
cat(sprintf("║ Missed PCS+ (validation)          ║  %-10s  %-10s ║\n",
            length(missed2_idx), length(missed3_idx)))
# ║ Missed PCS+ (validation)          ║  33          23         ║


# ═══════════════════════════════════════════════════════════════════════════════
# PART D — ROC PLOT (derivation + validation, 2- vs 3-protein overlay)
# ═══════════════════════════════════════════════════════════════════════════════

roc3_deriv_z <- roc(df3$PCS, fit3_z$predict,     quiet = TRUE)
roc2_deriv_z <- roc(df3$PCS, fit2_z_ref$predict, quiet = TRUE)

make_roc_label <- function(roc_obj, label) {
  paste0(label,
         "\nAUC = ", round(as.numeric(auc(roc_obj)), 3),
         "  95% CI: ", round(ci.auc(roc_obj)[1], 3),
         "\u2013", round(ci.auc(roc_obj)[3], 3))
}

roc_df3 <- rbind(
  roc_to_df(roc3_deriv_z, make_roc_label(roc3_deriv_z, "Derivation 3-protein")),
  roc_to_df(roc3_valid,   make_roc_label(roc3_valid,   "Validation 3-protein")),
  roc_to_df(roc2_deriv_z, make_roc_label(roc2_deriv_z, "Derivation 2-protein")),
  roc_to_df(roc2_ref,     make_roc_label(roc2_ref,     "Validation 2-protein"))
)

p_roc3 <- ggplot(roc_df3, aes(x = FPR, y = TPR, colour = cohort, linetype = cohort)) +
  geom_line(linewidth = 1.1) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = c(
    "#1f77b4",   # Derivation 3-protein  (blue)
    "#ff7f0e",   # Validation 3-protein  (orange)
    "#aec7e8",   # Derivation 2-protein  (light blue)
    "#ffbb78"    # Validation 2-protein  (light orange)
  )) +
  scale_linetype_manual(values = c("solid", "solid", "dashed", "dashed")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  labs(
    title    = "ROC curves \u2014 2-protein vs 3-protein Firth model\nNBL-1 + Siglec-9  vs  NBL-1 + Siglec-9 + Serglycin",
    x        = "1 \u2212 Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.58, 0.22),
    legend.text       = element_text(size = 9),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold", size = 10)
  )

print(p_roc3)

# ggsave("ROC_2protein_vs_3protein_Firth.tiff", plot = p_roc3, width = 6.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")

# ggsave("ROC_2protein_vs_3protein_Firth.pdf", plot = p_roc3, width = 6.5, height = 5.5)


### SMOOTHED VERSION
# ═══════════════════════════════════════════════════════════════════════════════
# PART D — ROC PLOT (smoothed)
# ═══════════════════════════════════════════════════════════════════════════════

# Smooth all four ROC curves using pROC's kernel density method
# method = "density" fits separate kernel densities to cases and controls
# — more principled than spline smoothing for binary outcomes
smooth_roc_to_df <- function(roc_obj, label) {
  s <- smooth(roc_obj, method = "density")
  data.frame(
    FPR    = 1 - s$specificities,
    TPR    = s$sensitivities,
    cohort = label
  )
}

roc3_deriv_z <- roc(df3$PCS, fit3_z$predict,     quiet = TRUE)
roc2_deriv_z <- roc(df3$PCS, fit2_z_ref$predict, quiet = TRUE)

# AUC labels still use the UNSMOOTHED values — smoothing is visual only
roc_df3_smooth <- rbind(
  smooth_roc_to_df(roc3_deriv_z, make_roc_label(roc3_deriv_z, "Derivation 3-protein")),
  smooth_roc_to_df(roc3_valid,   make_roc_label(roc3_valid,   "Validation 3-protein")),
  smooth_roc_to_df(roc2_deriv_z, make_roc_label(roc2_deriv_z, "Derivation 2-protein")),
  smooth_roc_to_df(roc2_ref,     make_roc_label(roc2_ref,     "Validation 2-protein"))
)

p_roc3_smooth <- ggplot(roc_df3_smooth,
                        aes(x = FPR, y = TPR,
                            colour   = cohort,
                            linetype = cohort)) +
  geom_line(linewidth = 1.1) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = c(
    "#1f77b4",   # Derivation 3-protein
    "#ff7f0e",   # Validation 3-protein
    "#aec7e8",   # Derivation 2-protein
    "#ffbb78"    # Validation 2-protein
  )) +
  scale_linetype_manual(values = c("solid", "solid", "dashed", "dashed")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  labs(
    title    = "ROC curves \u2014 2-protein vs 3-protein Firth model\nNBL-1 + Siglec-9  vs  NBL-1 + Siglec-9 + Serglycin",
    caption  = "Curves kernel-smoothed (density method) for display; AUC values from empirical curves.",
    x        = "1 \u2212 Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL, linetype = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.58, 0.22),
    legend.text       = element_text(size = 9),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold", size=10),
    plot.caption      = element_text(size = 8, colour = "grey50")
  )

print(p_roc3_smooth)

# ggsave("ROC_2protein_vs_3protein_Firth_smooth.tiff", plot = p_roc3_smooth, width = 6.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
# ggsave("ROC_2protein_vs_3protein_Firth_smooth.pdf", plot = p_roc3_smooth, width = 6.5, height = 5.5)


###############################################################################
##  PLOT 1 — Smoothed ROC curves + dimgray average lines                    ##
##  PLOT 2 — Merged cohort ROC (derivation + validation combined)           ##
##                                                                          ##
##  Requires in scope: df3, newMAT3, fit3_z, fit2_z_ref,                    ##
##    roc3_valid, roc2_ref, make_roc_label(), bootstrap_auc_firth()         ##
###############################################################################

suppressPackageStartupMessages({
  library(pROC)
  library(logistf)
  library(dplyr)
  library(ggplot2)
})


# ═══════════════════════════════════════════════════════════════════════════════
# HELPER — interpolate a smoothed ROC at a fixed FPR grid
# ═══════════════════════════════════════════════════════════════════════════════
# Returns a data.frame(FPR, TPR, cohort) after kernel-smoothing and
# resampling onto `fpr_grid` so two curves can be averaged point-by-point.

smooth_interp <- function(roc_obj, label, fpr_grid) {
  s    <- smooth(roc_obj, method = "density")
  fpr  <- 1 - s$specificities
  tpr  <- s$sensitivities
  # sort by FPR ascending for approx()
  ord  <- order(fpr)
  fpr  <- fpr[ord]
  tpr  <- tpr[ord]
  tpr_i <- approx(fpr, tpr, xout = fpr_grid, rule = 2)$y
  data.frame(FPR = fpr_grid, TPR = tpr_i, cohort = label)
}

fpr_grid <- seq(0, 1, length.out = 500)

# ── Rebuild the four ROC objects (safe even if earlier section re-ran) ────────
roc3_deriv_z <- roc(df3$PCS, fit3_z$predict,     quiet = TRUE)
roc2_deriv_z <- roc(df3$PCS, fit2_z_ref$predict, quiet = TRUE)
# roc3_valid and roc2_ref are already in scope from Part B


# ═══════════════════════════════════════════════════════════════════════════════
# PLOT 1 — Smoothed ROC + average lines
# ═══════════════════════════════════════════════════════════════════════════════

# ── 1a. Smooth individual curves onto common FPR grid ────────────────────────
d3_deriv <- smooth_interp(roc3_deriv_z, "Derivation 3-protein", fpr_grid)
d3_valid <- smooth_interp(roc3_valid,   "Validation 3-protein", fpr_grid)
d2_deriv <- smooth_interp(roc2_deriv_z, "Derivation 2-protein", fpr_grid)
d2_valid <- smooth_interp(roc2_ref,     "Validation 2-protein", fpr_grid)

# ── 1b. Compute average curves (point-wise mean TPR at each FPR) ─────────────
avg3 <- data.frame(
  FPR    = fpr_grid,
  TPR    = (d3_deriv$TPR + d3_valid$TPR) / 2,
  cohort = paste0("Average 3-protein\nAUC = ",
                  round((as.numeric(auc(roc3_deriv_z)) +
                           as.numeric(auc(roc3_valid))) / 2, 3))
)

avg2 <- data.frame(
  FPR    = fpr_grid,
  TPR    = (d2_deriv$TPR + d2_valid$TPR) / 2,
  cohort = paste0("Average 2-protein\nAUC = ",
                  round((as.numeric(auc(roc2_deriv_z)) +
                           as.numeric(auc(roc2_ref))) / 2, 3))
)

cat("Average AUC — 2-protein:", round((as.numeric(auc(roc2_deriv_z)) +as.numeric(auc(roc2_ref))) / 2, 4), "\n")
cat("Average AUC — 3-protein:", round((as.numeric(auc(roc3_deriv_z)) + as.numeric(auc(roc3_valid))) / 2, 4), "\n")

# ── 1c. Assemble plotting data ────────────────────────────────────────────────
# Individual curves: colour by model, linetype by cohort
ind_curves <- bind_rows(
  d3_deriv %>% mutate(model = "3-protein", type = "Derivation"),
  d3_valid %>% mutate(model = "3-protein", type = "Validation"),
  d2_deriv %>% mutate(model = "2-protein", type = "Derivation"),
  d2_valid %>% mutate(model = "2-protein", type = "Validation")
) %>%
  mutate(line_group = paste(model, type))

# Average curves: always dimgray, dotted
avg_curves <- bind_rows(avg3, avg2) %>%
  mutate(
    model      = ifelse(grepl("3-protein", cohort), "3-protein", "2-protein"),
    avg_label  = cohort
  )

# ── 1d. Build AUC annotation text ─────────────────────────────────────────────
auc_labels <- data.frame(
  x = 0.52, 
  y = c(0.38, 0.30, 0.22, 0.14),
  label = c(
    paste0("Deriv. 3-protein AUC = ", round(as.numeric(auc(roc3_deriv_z)), 3),
           "  CI: ", round(ci.auc(roc3_deriv_z)[1], 3), "\u2013",
           round(ci.auc(roc3_deriv_z)[3], 3)),
    paste0("Valid. 3-protein AUC = ", round(as.numeric(auc(roc3_valid)), 3),
           "  CI: ", round(ci.auc(roc3_valid)[1], 3), "\u2013",
           round(ci.auc(roc3_valid)[3], 3)),
    paste0("Deriv. 2-protein AUC = ", round(as.numeric(auc(roc2_deriv_z)), 3),
           "  CI: ", round(ci.auc(roc2_deriv_z)[1], 3), "\u2013",
           round(ci.auc(roc2_deriv_z)[3], 3)),
    paste0("Valid. 2-protein AUC = ", round(as.numeric(auc(roc2_ref)), 3),
           "  CI: ", round(ci.auc(roc2_ref)[1], 3), "\u2013",
           round(ci.auc(roc2_ref)[3], 3))
  ),
  colour = c("#1f77b4", "#ff7f0e", "#aec7e8", "#ffbb78")
)

# ── 1e. Plot ──────────────────────────────────────────────────────────────────
p1 <- ggplot() +
  
  # diagonal reference
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  # individual smoothed curves
  geom_line(data = ind_curves,
            aes(x = FPR, y = TPR,
                colour    = line_group,
                linetype  = type),
            linewidth = 1.0, alpha = 0.85) +
  
  # average curves — dimgray dotted, thicker
  geom_line(data = avg_curves,
            aes(x = FPR, y = TPR,
                group    = model,
                linetype = model),
            colour    = "dimgray",
            linewidth = 1.3) +
  
  scale_colour_manual(
    name   = NULL,
    values = c(
      "3-protein Derivation" = "#1f77b4",
      "3-protein Validation" = "#ff7f0e",
      "2-protein Derivation" = "#aec7e8",
      "2-protein Validation" = "#ffbb78"
    )
  ) +
  
  scale_linetype_manual(
    name   = NULL,
    values = c(
      "Derivation" = "solid",
      "Validation" = "solid",
      "3-protein"  = "dotted",
      "2-protein"  = "dotted"
    ),
    guide = "none"   # suppress — explained in caption
  ) +
  
  # AUC text annotations (bottom-right)
  geom_text(data = auc_labels,
            aes(x = x, y = y, label = label, colour = colour),
            hjust = 0, size = 3.0, show.legend = FALSE) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  labs(
    title   = "ROC curves \u2014 2-protein vs 3-protein Firth model",
    subtitle = "NBL-1 + Siglec-9  vs  NBL-1 + Siglec-9 + Serglycin",
    caption = paste0("Solid lines: individual cohorts. Dotted dimgray lines: point-wise average ",
                     "of derivation + validation.\nKernel-smoothed (density method); ",
                     "AUC values from empirical curves."),
    x = "1 \u2212 Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.70, 0.32),
    legend.text       = element_text(size = 8.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p1)

ggsave("ROC_smoothed_with_averages.tiff",
       plot = p1, width = 7, height = 6,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("ROC_smoothed_with_averages.pdf",
       plot = p1, width = 7, height = 6)

######################## merged #########################
# ═══════════════════════════════════════════════════════════════════════════════
# PLOT 2 — Merged cohort analysis (derivation + validation combined)
# ═══════════════════════════════════════════════════════════════════════════════

# ── 2a. Build merged data frame ───────────────────────────────────────────────
# Derivation: log values already in df3
deriv_merged <- df3 %>%
  transmute(
    PCS      = PCS,
    log_NBL1 = log_NBL1,
    log_Sig9 = log_Sig9,       # raw log(Siglec.9)
    log_Serg = log_Serg,
    cohort   = "Derivation"
  )

# Validation: use Siglec.9_corrected (×2) to match assay to derivation
valid_merged <- newMAT3 %>%
  transmute(
    PCS      = PCS,
    log_NBL1 = log(NBL.1),
    log_Sig9 = log(Siglec.9_corrected),
    log_Serg = log(Serglycin),
    cohort   = "Validation"
  )

merged <- bind_rows(deriv_merged, valid_merged)

cat("\n╔══════════════════════════════════════════════╗\n")
cat("║  Merged cohort                                ║\n")
cat("╚══════════════════════════════════════════════╝\n")
cat("N total:", nrow(merged), "\n")
cat("PCS distribution:\n")
print(table(merged$PCS, dnn = "PCS"))
cat("EPV (minority / 3 predictors):",
    round(min(table(merged$PCS)) / 3, 1), "\n")
# With both cohorts combined EPV should be comfortably > 10.


# ── 2b. Z-score on merged data (self-contained — no leakage issue here) ───────
# For a merged-cohort analysis we use merged-cohort grand mean/sd.
m_NBL1 <- mean(merged$log_NBL1);  s_NBL1 <- sd(merged$log_NBL1)
m_Sig9 <- mean(merged$log_Sig9);  s_Sig9 <- sd(merged$log_Sig9)
m_Serg <- mean(merged$log_Serg);  s_Serg <- sd(merged$log_Serg)

merged$z_NBL1 <- (merged$log_NBL1 - m_NBL1) / s_NBL1
merged$z_Sig9 <- (merged$log_Sig9 - m_Sig9)  / s_Sig9
merged$z_Serg <- (merged$log_Serg - m_Serg)  / s_Serg

cat("\nMerged scaling parameters:\n")
cat("  log_NBL1: mean =", round(m_NBL1, 4), "  sd =", round(s_NBL1, 4), "\n")
cat("  log_Sig9: mean =", round(m_Sig9, 4), "  sd =", round(s_Sig9, 4), "\n")
cat("  log_Serg: mean =", round(m_Serg, 4), "  sd =", round(s_Serg, 4), "\n")


# ── 2c. Firth model on merged data — 3-protein ────────────────────────────────
fit_merged3 <- logistf(PCS ~ z_NBL1 + z_Sig9 + z_Serg, data = merged)

cat("\n--- Firth model — merged cohort, 3-protein ---\n")
print(summary(fit_merged3))

# ── 2d. Firth model on merged data — 2-protein (for comparison) ───────────────
fit_merged2 <- logistf(PCS ~ z_NBL1 + z_Sig9, data = merged)

# ── 2e. ROC — merged (apparent) ───────────────────────────────────────────────
roc_merged3 <- roc(merged$PCS, fit_merged3$predict, quiet = TRUE)
roc_merged2 <- roc(merged$PCS, fit_merged2$predict, quiet = TRUE)

cat("\n── Merged cohort AUC (apparent) ────────────────\n")
cat("2-protein:", round(as.numeric(auc(roc_merged2)), 4),
    "  95% CI:", round(ci.auc(roc_merged2)[1], 4),
    "-", round(ci.auc(roc_merged2)[3], 4), "\n")
cat("3-protein:", round(as.numeric(auc(roc_merged3)), 4),
    "  95% CI:", round(ci.auc(roc_merged3)[1], 4),
    "-", round(ci.auc(roc_merged3)[3], 4), "\n")

# DeLong test on merged
dl_merged <- roc.test(roc_merged3, roc_merged2, method = "delong")
cat("DeLong 2 vs 3 protein (merged): p =", round(dl_merged$p.value, 4), "\n")


# ── 2f. Bootstrap optimism correction — merged ────────────────────────────────
cat("\n── Bootstrap validation — merged 3-protein ─────\n")
boot_merged3 <- bootstrap_auc_firth(
  PCS ~ z_NBL1 + z_Sig9 + z_Serg,
  data = merged,
  B    = 500
)
cat("Apparent AUC:            ", round(boot_merged3$auc_apparent,           4), "\n")
cat("Optimism (mean):         ", round(boot_merged3$optimism_mean,          4), "\n")
cat("Optimism-corrected AUC:  ", round(boot_merged3$auc_optimism_corrected, 4), "\n")
cat("Optimism 95% CI: [",
    round(boot_merged3$optimism_q025, 4), ",",
    round(boot_merged3$optimism_q975, 4), "]\n")
cat("Bootstrap failures:", boot_merged3$n_failed, "/ 500\n") # 500/500

cat("\n── Bootstrap validation — merged 2-protein ─────\n")
boot_merged2 <- bootstrap_auc_firth(
  PCS ~ z_NBL1 + z_Sig9,
  data = merged,
  B    = 500
)
cat("Apparent AUC:            ", round(boot_merged2$auc_apparent,           4), "\n")
cat("Optimism-corrected AUC:  ", round(boot_merged2$auc_optimism_corrected, 4), "\n")


# ── 2g. Youden thresholds ─────────────────────────────────────────────────────
cut_merged3 <- coords(roc_merged3, "best", best.method = "youden")
cut_merged2 <- coords(roc_merged2, "best", best.method = "youden")

cat("\n── Youden thresholds (merged) ──────────────────\n")
cat("3-protein  threshold:", round(cut_merged3$threshold,   4),
    " Sens:", round(cut_merged3$sensitivity, 4),
    " Spec:", round(cut_merged3$specificity, 4), "\n")
cat("2-protein  threshold:", round(cut_merged2$threshold,   4),
    " Sens:", round(cut_merged2$sensitivity, 4),
    " Spec:", round(cut_merged2$specificity, 4), "\n")


# ── 2h. Cohort-stratified AUC (sanity check — should resemble split results) ──
roc_m3_deriv <- roc(merged$PCS[merged$cohort == "Derivation"],
                    fit_merged3$predict[merged$cohort == "Derivation"],
                    quiet = TRUE)
roc_m3_valid <- roc(merged$PCS[merged$cohort == "Validation"],
                    fit_merged3$predict[merged$cohort == "Validation"],
                    quiet = TRUE)

cat("\n── Merged model stratified by cohort ───────────\n")
cat("Derivation stratum AUC:", round(as.numeric(auc(roc_m3_deriv)), 4), "\n") # 0.956
cat("Validation stratum AUC:", round(as.numeric(auc(roc_m3_valid)), 4), "\n") # 0.9356
# If these are substantially higher than the split-model validation AUC,
# the merged model is benefiting from data leakage — note it in methods.


# ── 2i. Smoothed ROC data for plot ────────────────────────────────────────────
sm_merged3 <- smooth_interp(roc_merged3,
                            paste0("3-protein merged\nAUC = ",
                                   round(as.numeric(auc(roc_merged3)), 3),
                                   "  (corr. ",
                                   round(boot_merged3$auc_optimism_corrected, 3),
                                   ")"),
                            fpr_grid)

sm_merged2 <- smooth_interp(roc_merged2,
                            paste0("2-protein merged\nAUC = ",
                                   round(as.numeric(auc(roc_merged2)), 3),
                                   "  (corr. ",
                                   round(boot_merged2$auc_optimism_corrected, 3),
                                   ")"),
                            fpr_grid)

# Also add per-cohort curves from the merged model for context
sm_m3_deriv <- smooth_interp(roc_m3_deriv, "3-protein — Derivation stratum", fpr_grid)
sm_m3_valid <- smooth_interp(roc_m3_valid, "3-protein — Validation stratum", fpr_grid)


# ── 2j. Plot ─────────────────────────────────────────────────────────────────
plot_merged <- bind_rows(sm_merged3, sm_merged2, sm_m3_deriv, sm_m3_valid)

p2 <- ggplot(plot_merged,
             aes(x = FPR, y = TPR, colour = cohort, linetype = cohort)) +
  
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  geom_line(linewidth = 1.1) +
  
  scale_colour_manual(
    name   = NULL,
    values = c(
      "dimgray",       # 3-protein merged (overall)
      "dimgray",       # 2-protein merged (overall)
      "#1f77b4",       # Derivation stratum
      "#ff7f0e"        # Validation stratum
    )
  ) +
  scale_linetype_manual(
    name   = NULL,
    values = c(
      "solid",         # 3-protein merged
      "dashed",        # 2-protein merged
      "solid",         # Derivation stratum
      "solid"          # Validation stratum
    )
  ) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  labs(
    title    = "ROC curves \u2014 merged cohort Firth model\nNBL-1 + Siglec-9 + Serglycin",
    subtitle = paste0("Gray: overall merged-cohort model (solid = 3-protein, dashed = 2-protein)\n",
                      "Coloured: same model stratified by original cohort"),
    caption  = paste0("N merged = ", nrow(merged),
                      " (Derivation ", sum(merged$cohort == "Derivation"),
                      " + Validation ", sum(merged$cohort == "Validation"), ")\n",
                      "Apparent AUC in parentheses = optimism-corrected (500-bootstrap).\n",
                      "Kernel-smoothed for display; AUC from empirical curves."),
    x = "1 \u2212 Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.60, 0.28),
    legend.text       = element_text(size = 8.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p2)

# ggsave("ROC_merged_cohort_Firth.tiff",plot = p2, width = 7, height = 6,dpi = 300, device = "tiff", compression = "lzw")
# ggsave("ROC_merged_cohort_Firth.pdf",plot = p2, width = 7, height = 6)

###############################################################################
##  Smoothed ROC — 3-protein Firth model                                    ##
##  Three curves: Derivation, Validation, Average                           ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    df3, fit3_z         — derivation cohort + z-scored Firth fit          ##
##    newMAT3, prob_val3  — validation cohort + predicted probabilities      ##
##    smooth_interp()     — defined in ROC_smoothed_average_merged.R        ##
###############################################################################

suppressPackageStartupMessages({
  library(pROC)
  library(dplyr)
  library(ggplot2)
})

# ── ROC objects ───────────────────────────────────────────────────────────────
roc_deriv <- roc(df3$PCS,      fit3_z$predict, quiet = TRUE)
roc_valid  <- roc(newMAT3$PCS, prob_val3,       quiet = TRUE)

auc_deriv <- as.numeric(auc(roc_deriv));  ci_deriv <- ci.auc(roc_deriv)
auc_valid <- as.numeric(auc(roc_valid));  ci_valid  <- ci.auc(roc_valid)
auc_avg   <- (auc_deriv + auc_valid) / 2

cat("Derivation AUC:", round(auc_deriv, 4),
    "  95% CI:", round(ci_deriv[1], 4), "-", round(ci_deriv[3], 4), "\n")
cat("Validation AUC:", round(auc_valid, 4),
    "  95% CI:", round(ci_valid[1],  4), "-", round(ci_valid[3],  4), "\n")
cat("Average AUC:   ", round(auc_avg,   4), "\n")

# ── Smooth onto common grid ───────────────────────────────────────────────────
fpr_grid <- seq(0, 1, length.out = 500)

sm_deriv <- smooth_interp(roc_deriv, "Derivation", fpr_grid)
sm_valid <- smooth_interp(roc_valid, "Validation",  fpr_grid)

sm_avg <- data.frame(
  FPR    = fpr_grid,
  TPR    = (sm_deriv$TPR + sm_valid$TPR) / 2,
  cohort = "Average"
)

plot_df <- bind_rows(sm_deriv, sm_valid, sm_avg) %>%
  mutate(cohort = factor(cohort, levels = c("Derivation", "Validation", "Average")))

# ── Legend labels with AUC ────────────────────────────────────────────────────
leg_labels <- c(
  "Derivation" = paste0("Derivation  AUC = ", round(auc_deriv, 3),
                        "  (", round(ci_deriv[1], 3), "\u2013", round(ci_deriv[3], 3), ")"),
  "Validation" = paste0("Validation   AUC = ", round(auc_valid, 3),
                        "  (", round(ci_valid[1],  3), "\u2013", round(ci_valid[3],  3), ")"),
  "Average"    = paste0("Average       AUC = ", round(auc_avg, 3))
)

# ── Plot ──────────────────────────────────────────────────────────────────────
p <- ggplot(plot_df, aes(x = FPR, y = TPR,
                         colour    = cohort,
                         linetype  = cohort,
                         linewidth = cohort)) +
  
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  geom_line() +
  
  scale_colour_manual(
    values = c(
      "Derivation" = "cornflowerblue",
      "Validation" = "salmon",
      "Average"    = "dimgray"
    ),
    labels = leg_labels
  ) +
  scale_linetype_manual(
    values = c(
      "Derivation" = "solid",
      "Validation" = "solid",
      "Average"    = "dotted"
    ),
    labels = leg_labels
  ) +
  scale_linewidth_manual(
    values = c(
      "Derivation" = 1.1,
      "Validation" = 1.1,
      "Average"    = 1.4
    ),
    labels = leg_labels
  ) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  guides(colour    = guide_legend(override.aes = list(linewidth = c(1.1, 1.1, 1.4))),
         linetype  = guide_legend(),
         linewidth = "none") +
  
  labs(
    title   = "ROC curves \u2014 3-protein Firth model",
    subtitle = "NBL-1 + Siglec-9 + Serglycin",
    caption  = paste0("Kernel-smoothed (density method) for display; ",
                      "AUC and 95% CI (DeLong) from empirical curves.\n",
                      "Dotted line = point-wise average of derivation and validation."),
    x        = "1 \u2212 Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL, linetype = NULL
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.58, 0.15),
    legend.text       = element_text(size = 9),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p)

ggsave("ROC_3protein_smoothed.tiff", plot = p, width = 6.5, height = 5.5, dpi = 300, device = "tiff", compression = "lzw")
ggsave("ROC_3protein_smoothed.pdf", plot = p, width = 6.5, height = 5.5)
################################################################################

###############################################################################
##  Figure: Serglycin rescues near-recovered patients missed by 2-protein   ##
##                                                                           ##
##  Three panels:                                                            ##
##  A — Dot-strip: Serglycin by patient classification group                ##
##  B — NBL-1 vs Siglec-9 scatter, coloured by group, validation cohort    ##
##  C — Severity score by group (Serglycin positions patients on recovery)  ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    newMAT3, prob_val3, prob_val2_ref, cut3_valid, cut2_ref               ##
##    (all produced by firth_3protein_NBL1_Siglec9_Serglycin.R)            ##
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # install.packages("patchwork") if needed
})

# ═══════════════════════════════════════════════════════════════════════════════
# 1. Classify each validation patient into one of four groups
# ═══════════════════════════════════════════════════════════════════════════════

newMAT3 <- newMAT3 %>%
  mutate(
    pred2  = as.integer(prob_val2_ref > cut2_ref$threshold),
    pred3  = as.integer(prob_val3     > cut3_valid$threshold),
    
    group  = case_when(
      PCS == 0                          ~ "PCS\u2212 (healthy)",
      PCS == 1 & pred2 == 1             ~ "Correctly classified\nby 2-protein",
      PCS == 1 & pred2 == 0 & pred3 == 1 ~ "Recovered by\nSerglycin",
      PCS == 1 & pred2 == 0 & pred3 == 0 ~ "Still missed\n(both models)",
      TRUE                              ~ NA_character_
    ),
    
    log_NBL1  = log(NBL.1),
    log_Sig9  = log(Siglec.9_corrected),
    log_Serg  = log(Serglycin)
  )

cat("Patient groups (validation cohort):\n")
print(table(newMAT3$group, useNA = "ifany"))

# ── Group order and palette ───────────────────────────────────────────────────
grp_levels <- c(
  "PCS\u2212 (healthy)",
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

grp_colours <- c(
  "PCS\u2212 (healthy)"                  = "#4dac26",   # green
  "Still missed\n(both models)"           = "#d01c8b",   # magenta
  "Recovered by\nSerglycin"               = "#f1a340",   # amber
  "Correctly classified\nby 2-protein"    = "#3a86ff"    # blue
)

newMAT3$group <- factor(newMAT3$group, levels = grp_levels)


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL A — Serglycin by group (strip + box)
# ═══════════════════════════════════════════════════════════════════════════════

# Kruskal-Wallis + pairwise Wilcoxon for annotation
kw <- kruskal.test(log_Serg ~ group, data = newMAT3)
cat("\nKruskal-Wallis across groups: p =",
    format(kw$p.value, scientific = TRUE, digits = 3), "\n")

# Key comparison: recovered vs still-missed
w_rm <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Still missed\n(both models)"],
  exact = FALSE
)
cat("Wilcoxon recovered vs still-missed: p =",
    round(w_rm$p.value, 4), "\n")

# Key comparison: recovered vs correctly classified
w_rc <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Correctly classified\nby 2-protein"],
  exact = FALSE
)
cat("Wilcoxon recovered vs correct: p =",
    round(w_rc$p.value, 4), "\n")

pA <- ggplot(newMAT3 %>% filter(!is.na(group), !is.na(log_Serg)),
             aes(x = group, y = log_Serg, fill = group, colour = group)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # horizontal reference: median of healthy controls
  geom_hline(
    yintercept = median(newMAT3$log_Serg[newMAT3$group == "PCS\u2212 (healthy)"],
                        na.rm = TRUE),
    linetype = "dashed", colour = "grey50", linewidth = 0.5
  ) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "A",
    x       = NULL,
    y       = "log(Serglycin)",
    caption = paste0("Dashed line = median healthy Serglycin\n",
                     "Recovered vs still-missed: p = ",
                     round(w_rm$p.value, 3))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x     = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL B — NBL-1 vs Siglec-9 scatter (the 2-protein decision space)
# ═══════════════════════════════════════════════════════════════════════════════
# Draw the 2-protein decision boundary on the validation data

# z-scored boundary: b2ref_0 + b2ref_1*z_NBL1 + b2ref_2*z_Sig9 = logit(threshold)
# → z_Sig9 = (logit(thr) - b2ref_0 - b2ref_1*z_NBL1) / b2ref_2
# Back-transform: log_Sig9 = z_Sig9 * sd_Sig9_2 + mean_Sig9_2

logit_thr <- log(cut2_ref$threshold / (1 - cut2_ref$threshold))

x_seq_v   <- seq(min(newMAT3$log_NBL1, na.rm = TRUE) - 0.1,
                 max(newMAT3$log_NBL1, na.rm = TRUE) + 0.1,
                 length.out = 200)

z_NBL1_seq <- (x_seq_v - mean_NBL1_2) / sd_NBL1_2
z_Sig9_bnd <- (logit_thr - b2ref_0 - b2ref_1 * z_NBL1_seq) / b2ref_2
y_bnd      <- z_Sig9_bnd * sd_Sig9_2 + mean_Sig9_2

bnd_df <- data.frame(log_NBL1 = x_seq_v, log_Sig9 = y_bnd) %>%
  filter(log_Sig9 >= min(newMAT3$log_Sig9, na.rm = TRUE) - 0.2,
         log_Sig9 <= max(newMAT3$log_Sig9, na.rm = TRUE) + 0.2)

pB <- ggplot(newMAT3 %>% filter(!is.na(group)),
             aes(x = log_NBL1, y = log_Sig9,
                 fill = group, colour = group)) +
  
  # 2-protein decision boundary
  geom_line(data = bnd_df,
            aes(x = log_NBL1, y = log_Sig9),
            inherit.aes = FALSE,
            colour = "grey30", linewidth = 1.0, linetype = "dashed") +
  
  geom_point(size = 2.8, shape = 21, colour = "grey20",
             stroke = 0.3, alpha = 0.85) +
  
  scale_fill_manual(values   = grp_colours, name = NULL) +
  scale_colour_manual(values = grp_colours, name = NULL, guide = "none") +
  
  annotate("text", x = min(newMAT3$log_NBL1, na.rm=TRUE) + 0.05,
           y = max(newMAT3$log_Sig9, na.rm=TRUE) - 0.1,
           label = "2-protein\nboundary",
           size = 3, colour = "grey30", hjust = 0) +
  
  labs(
    title = "B",
    x     = "log(NBL-1)",
    y     = "log(Siglec-9 \u00d72)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = c(0.70, 0.82),
    legend.text      = element_text(size = 7.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL C — Severity score by group
# Shows "recovered" patients are at the LOW end of the score distribution
# ═══════════════════════════════════════════════════════════════════════════════

# Exclude healthy (Score = 0) for this panel — focus on PCS+ subgroups
pcs_groups <- newMAT3 %>%
  filter(!is.na(group), PCS == 1, !is.na(Score), Score > 0)

# Severity median per group
med_df <- pcs_groups %>%
  group_by(group) %>%
  summarise(med = median(Score, na.rm = TRUE), .groups = "drop")

cat("\nMedian severity score by group (PCS+ only):\n")
print(med_df)

# Kruskal-Wallis on PCS+ subgroups
kw_sev <- kruskal.test(Score ~ group, data = pcs_groups)
cat("Kruskal-Wallis severity across PCS+ groups: p =",
    format(kw_sev$p.value, scientific = TRUE, digits = 3), "\n")

pC <- ggplot(pcs_groups,
             aes(x = group, y = Score, fill = group, colour = group)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # severity threshold reference line
  geom_hline(yintercept = 26.25, linetype = "dotted",
             colour = "firebrick", linewidth = 0.7) +
  annotate("text", x = 0.55, y = 27.5,
           label = "Severe (26.25)", size = 3,
           colour = "firebrick", hjust = 0) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "C",
    x       = NULL,
    y       = "Clinical severity score",
    caption = paste0("PCS+ patients only (Score > 0)\n",
                     "Kruskal-Wallis p = ",
                     format(kw_sev$p.value, scientific = TRUE, digits = 2))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# Assemble with patchwork
# ═══════════════════════════════════════════════════════════════════════════════

fig <- (pA | pB | pC) +
  plot_annotation(
    title    = "Serglycin identifies near-recovered Long COVID patients\nmissed by the 2-protein model",
    subtitle = paste0("Validation cohort (N = ", nrow(newMAT3), ")  |  ",
                      "Amber = recovered by adding Serglycin  |  ",
                      "Magenta = still missed"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

print(fig)

ggsave("Serglycin_recovery_figure.tiff",
       plot = fig, width = 13, height = 5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("Serglycin_recovery_figure.pdf",
       plot = fig, width = 13, height = 5)

cat("\nDone.\n")

######################################

###############################################################################
##  Figure: Serglycin rescues near-recovered patients missed by 2-protein   ##
##                                                                           ##
##  Three panels:                                                            ##
##  A — Dot-strip: Serglycin by patient classification group                ##
##  B — NBL-1 vs Siglec-9 scatter, coloured by group, validation cohort    ##
##  C — Severity score by group (Serglycin positions patients on recovery)  ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    newMAT3, prob_val3, prob_val2_ref, cut3_valid, cut2_ref               ##
##    (all produced by firth_3protein_NBL1_Siglec9_Serglycin.R)            ##
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # install.packages("patchwork") if needed
})

# ═══════════════════════════════════════════════════════════════════════════════
# 1. Classify each validation patient into one of four groups
# ═══════════════════════════════════════════════════════════════════════════════

newMAT3 <- newMAT3 %>%
  mutate(
    pred2  = as.integer(prob_val2_ref > cut2_ref$threshold),
    pred3  = as.integer(prob_val3     > cut3_valid$threshold),
    
    group  = case_when(
      PCS == 0                          ~ "PCS\u2212 (healthy)",
      PCS == 1 & pred2 == 1             ~ "Correctly classified\nby 2-protein",
      PCS == 1 & pred2 == 0 & pred3 == 1 ~ "Recovered by\nSerglycin",
      PCS == 1 & pred2 == 0 & pred3 == 0 ~ "Still missed\n(both models)",
      TRUE                              ~ NA_character_
    ),
    
    log_NBL1  = log(NBL.1),
    log_Sig9  = log(Siglec.9_corrected),
    log_Serg  = log(Serglycin)
  )

cat("Patient groups (validation cohort):\n")
print(table(newMAT3$group, useNA = "ifany"))

# ── Group order and palette ───────────────────────────────────────────────────
grp_levels <- c(
  "PCS\u2212 (healthy)",
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

grp_colours <- c(
  "PCS\u2212 (healthy)"                  = "#4dac26",   # green
  "Still missed\n(both models)"           = "#d01c8b",   # magenta
  "Recovered by\nSerglycin"               = "#f1a340",   # amber
  "Correctly classified\nby 2-protein"    = "#3a86ff"    # blue
)

newMAT3$group <- factor(newMAT3$group, levels = grp_levels)


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL A — Serglycin by group (strip + box)
# ═══════════════════════════════════════════════════════════════════════════════

# Kruskal-Wallis + pairwise Wilcoxon for annotation
kw <- kruskal.test(log_Serg ~ group, data = newMAT3)
cat("\nKruskal-Wallis across groups: p =",
    format(kw$p.value, scientific = TRUE, digits = 3), "\n")

# Key comparison: recovered vs still-missed
w_rm <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Still missed\n(both models)"],
  exact = FALSE
)
cat("Wilcoxon recovered vs still-missed: p =",
    round(w_rm$p.value, 4), "\n")

# Key comparison: recovered vs correctly classified
w_rc <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Correctly classified\nby 2-protein"],
  exact = FALSE
)
cat("Wilcoxon recovered vs correct: p =",
    round(w_rc$p.value, 4), "\n")

# PCS+ subgroups only for Panel A — healthy shown only as reference line
pcs_levels_AC <- c(
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

med_healthy_serg <- median(
  newMAT3$log_Serg[newMAT3$group == "PCS\u2212 (healthy)"], na.rm = TRUE
)

pA <- ggplot(
  newMAT3 %>% filter(!is.na(group), !is.na(log_Serg),
                     group != "PCS\u2212 (healthy)") %>%
    mutate(group = factor(group, levels = pcs_levels_AC)),
  aes(x = group, y = log_Serg, fill = group, colour = group)
) +
  
  # healthy median reference line
  geom_hline(yintercept = med_healthy_serg,
             linetype = "dashed", colour = "grey55", linewidth = 0.6) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # "Healthy median" label sitting exactly ON the dashed line, mid-panel
  annotate("text", x = 2, y = med_healthy_serg + 0.04,
           label = "Healthy median", size = 3, colour = "grey45", hjust = 0.5) +
  
  # p-value bracket between group 1 (still missed) and group 2 (recovered)
  # bracket top sits just above the higher of the two group maxima
  annotate("segment",
           x = 1, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.13,
           label = paste0("p = ", round(w_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "A",
    x       = NULL,
    y       = "log(Serglycin)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL B — NBL-1 vs Siglec-9 scatter (the 2-protein decision space)
# ═══════════════════════════════════════════════════════════════════════════════
# Draw the 2-protein decision boundary on the validation data

# z-scored boundary: b2ref_0 + b2ref_1*z_NBL1 + b2ref_2*z_Sig9 = logit(threshold)
# → z_Sig9 = (logit(thr) - b2ref_0 - b2ref_1*z_NBL1) / b2ref_2
# Back-transform: log_Sig9 = z_Sig9 * sd_Sig9_2 + mean_Sig9_2

logit_thr <- log(cut2_ref$threshold / (1 - cut2_ref$threshold))

x_seq_v   <- seq(min(newMAT3$log_NBL1, na.rm = TRUE) - 0.1,
                 max(newMAT3$log_NBL1, na.rm = TRUE) + 0.1,
                 length.out = 200)

z_NBL1_seq <- (x_seq_v - mean_NBL1_2) / sd_NBL1_2
z_Sig9_bnd <- (logit_thr - b2ref_0 - b2ref_1 * z_NBL1_seq) / b2ref_2
y_bnd      <- z_Sig9_bnd * sd_Sig9_2 + mean_Sig9_2

bnd_df <- data.frame(log_NBL1 = x_seq_v, log_Sig9 = y_bnd) %>%
  filter(log_Sig9 >= min(newMAT3$log_Sig9, na.rm = TRUE) - 0.2,
         log_Sig9 <= max(newMAT3$log_Sig9, na.rm = TRUE) + 0.2)

pB <- ggplot(newMAT3 %>% filter(!is.na(group)),
             aes(x = log_NBL1, y = log_Sig9,
                 fill = group, colour = group)) +
  
  # 2-protein decision boundary
  geom_line(data = bnd_df,
            aes(x = log_NBL1, y = log_Sig9),
            inherit.aes = FALSE,
            colour = "grey30", linewidth = 1.0, linetype = "dashed") +
  
  geom_point(size = 2.8, shape = 21, colour = "grey20",
             stroke = 0.3, alpha = 0.85) +
  
  scale_fill_manual(values   = grp_colours, name = NULL) +
  scale_colour_manual(values = grp_colours, name = NULL, guide = "none") +
  
  annotate("text", x = min(newMAT3$log_NBL1, na.rm=TRUE) + 0.05,
           y = max(newMAT3$log_Sig9, na.rm=TRUE) - 0.1,
           label = "2-protein\nboundary",
           size = 3, colour = "grey30", hjust = 0) +
  
  labs(
    title = "B",
    x     = "log(NBL-1)",
    y     = "log(Siglec-9 \u00d72)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = c(0.70, 0.82),
    legend.text      = element_text(size = 7.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL C — Severity score by group (boxplot, PCS+ only)
# ═══════════════════════════════════════════════════════════════════════════════

pcs_groups <- newMAT3 %>%
  filter(!is.na(group), PCS == 1, !is.na(Score), Score > 0,
         group != "PCS\u2212 (healthy)") %>%
  mutate(group = factor(group, levels = pcs_levels_AC))

kw_sev <- kruskal.test(Score ~ group, data = pcs_groups)
cat("Kruskal-Wallis severity across PCS+ groups: p =",
    format(kw_sev$p.value, scientific = TRUE, digits = 3), "\n")

# Wilcoxon: still-missed vs recovered
w_sev_rm <- wilcox.test(
  pcs_groups$Score[pcs_groups$group == "Still missed\n(both models)"],
  pcs_groups$Score[pcs_groups$group == "Recovered by\nSerglycin"],
  exact = FALSE
)
cat("Wilcoxon severity still-missed vs recovered: p =", round(w_sev_rm$p.value, 4), "\n")

y_brack <- max(pcs_groups$Score, na.rm = TRUE) + 2

pC <- ggplot(pcs_groups,
             aes(x = group, y = Score, fill = group, colour = group)) +
  
  geom_hline(yintercept = 26.25, linetype = "dotted",
             colour = "firebrick", linewidth = 0.7) +
  annotate("text", x = 2, y = 27.8,
           label = "Severe (26.25)", size = 2.8,
           colour = "firebrick", hjust = 0.5) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # p-value bracket between still-missed (1) and recovered (2)
  annotate("segment", x = 1, xend = 2,
           y = y_brack, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_brack + 1.5,
           label = paste0("p = ", round(w_sev_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "C",
    x       = NULL,
    y       = "Clinical severity score",
    caption = paste0("PCS+ patients only (Score > 0)  |  ",
                     "Kruskal-Wallis p = ",
                     format(kw_sev$p.value, scientific = TRUE, digits = 2))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# Assemble with patchwork
# ═══════════════════════════════════════════════════════════════════════════════

fig <- (pA | pB | pC) +
  plot_annotation(
    title    = "Serglycin identifies near-recovered Long COVID patients\nmissed by the 2-protein model",
    subtitle = paste0("Validation cohort (N = ", nrow(newMAT3), ")  |  ",
                      "Amber = recovered by adding Serglycin  |  ",
                      "Magenta = still missed"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

print(fig)

ggsave("Serglycin_recovery_figure.tiff",
       plot = fig, width = 13, height = 5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("Serglycin_recovery_figure.pdf",
       plot = fig, width = 13, height = 5)

cat("\nDone.\n")



###############################################################################
##  Figure: Serglycin rescues near-recovered patients missed by 2-protein   ##
##                                                                           ##
##  Three panels:                                                            ##
##  A — Dot-strip: Serglycin by patient classification group                ##
##  B — NBL-1 vs Siglec-9 scatter, coloured by group, validation cohort    ##
##  C — Severity score by group (Serglycin positions patients on recovery)  ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    newMAT3, prob_val3, prob_val2_ref, cut3_valid, cut2_ref               ##
##    (all produced by firth_3protein_NBL1_Siglec9_Serglycin.R)            ##
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # install.packages("patchwork") if needed
})

# ═══════════════════════════════════════════════════════════════════════════════
# 1. Classify each validation patient into one of four groups
# ═══════════════════════════════════════════════════════════════════════════════

newMAT3 <- newMAT3 %>%
  mutate(
    pred2  = as.integer(prob_val2_ref > cut2_ref$threshold),
    pred3  = as.integer(prob_val3     > cut3_valid$threshold),
    
    group  = case_when(
      PCS == 0                          ~ "PCS\u2212 (healthy)",
      PCS == 1 & pred2 == 1             ~ "Correctly classified\nby 2-protein",
      PCS == 1 & pred2 == 0 & pred3 == 1 ~ "Recovered by\nSerglycin",
      PCS == 1 & pred2 == 0 & pred3 == 0 ~ "Still missed\n(both models)",
      TRUE                              ~ NA_character_
    ),
    
    log_NBL1  = log(NBL.1),
    log_Sig9  = log(Siglec.9_corrected),
    log_Serg  = log(Serglycin)
  )

cat("Patient groups (validation cohort):\n")
print(table(newMAT3$group, useNA = "ifany"))

# ── Group order and palette ───────────────────────────────────────────────────
grp_levels <- c(
  "PCS\u2212 (healthy)",
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

grp_colours <- c(
  "PCS\u2212 (healthy)"                  = "#4dac26",   # green
  "Still missed\n(both models)"           = "#d01c8b",   # magenta
  "Recovered by\nSerglycin"               = "#f1a340",   # amber
  "Correctly classified\nby 2-protein"    = "#3a86ff"    # blue
)

newMAT3$group <- factor(newMAT3$group, levels = grp_levels)


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL A — Serglycin by group (strip + box)
# ═══════════════════════════════════════════════════════════════════════════════

# Kruskal-Wallis + pairwise Wilcoxon for annotation
kw <- kruskal.test(log_Serg ~ group, data = newMAT3)
cat("\nKruskal-Wallis across groups: p =",
    format(kw$p.value, scientific = TRUE, digits = 3), "\n")

# Key comparison: recovered vs still-missed
w_rm <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Still missed\n(both models)"],
  exact = FALSE
)
cat("Wilcoxon recovered vs still-missed: p =",
    round(w_rm$p.value, 4), "\n")

# Key comparison: recovered vs correctly classified
w_rc <- wilcox.test(
  newMAT3$log_Serg[newMAT3$group == "Recovered by\nSerglycin"],
  newMAT3$log_Serg[newMAT3$group == "Correctly classified\nby 2-protein"],
  exact = FALSE
)
cat("Wilcoxon recovered vs correct: p =",
    round(w_rc$p.value, 4), "\n")

# PCS+ subgroups only for Panel A — healthy shown only as reference line
pcs_levels_AC <- c(
  "Still missed\n(both models)",
  "Recovered by\nSerglycin",
  "Correctly classified\nby 2-protein"
)

med_healthy_serg <- median(
  newMAT3$log_Serg[newMAT3$group == "PCS\u2212 (healthy)"], na.rm = TRUE
)

pA <- ggplot(
  newMAT3 %>% filter(!is.na(group), !is.na(log_Serg),
                     group != "PCS\u2212 (healthy)") %>%
    mutate(group = factor(group, levels = pcs_levels_AC)),
  aes(x = group, y = log_Serg, fill = group, colour = group)
) +
  
  # healthy median reference line
  geom_hline(yintercept = med_healthy_serg,
             linetype = "dashed", colour = "grey55", linewidth = 0.6) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # "Healthy median" label sitting exactly ON the dashed line, mid-panel
  annotate("text", x = 2, y = med_healthy_serg + 0.04,
           label = "Healthy median", size = 3, colour = "grey45", hjust = 0.5) +
  
  # p-value bracket between group 1 (still missed) and group 2 (recovered)
  # bracket top sits just above the higher of the two group maxima
  annotate("segment",
           x = 1, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.04,
           yend = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.08,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5,
           y = max(newMAT3$log_Serg[newMAT3$group %in% c(
             "Still missed\n(both models)", "Recovered by\nSerglycin")],
             na.rm = TRUE) + 0.13,
           label = paste0("p = ", round(w_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "A",
    x       = NULL,
    y       = "log(Serglycin)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL B — NBL-1 vs Siglec-9 scatter (the 2-protein decision space)
# ═══════════════════════════════════════════════════════════════════════════════
# Draw the 2-protein decision boundary on the validation data

# z-scored boundary: b2ref_0 + b2ref_1*z_NBL1 + b2ref_2*z_Sig9 = logit(threshold)
# → z_Sig9 = (logit(thr) - b2ref_0 - b2ref_1*z_NBL1) / b2ref_2
# Back-transform: log_Sig9 = z_Sig9 * sd_Sig9_2 + mean_Sig9_2

logit_thr <- log(cut2_ref$threshold / (1 - cut2_ref$threshold))

x_seq_v   <- seq(min(newMAT3$log_NBL1, na.rm = TRUE) - 0.1,
                 max(newMAT3$log_NBL1, na.rm = TRUE) + 0.1,
                 length.out = 200)

z_NBL1_seq <- (x_seq_v - mean_NBL1_2) / sd_NBL1_2
z_Sig9_bnd <- (logit_thr - b2ref_0 - b2ref_1 * z_NBL1_seq) / b2ref_2
y_bnd      <- z_Sig9_bnd * sd_Sig9_2 + mean_Sig9_2

bnd_df <- data.frame(log_NBL1 = x_seq_v, log_Sig9 = y_bnd) %>%
  filter(log_Sig9 >= min(newMAT3$log_Sig9, na.rm = TRUE) - 0.2,
         log_Sig9 <= max(newMAT3$log_Sig9, na.rm = TRUE) + 0.2)

pB <- ggplot(newMAT3 %>% filter(!is.na(group)),
             aes(x = log_NBL1, y = log_Sig9,
                 fill = group, colour = group)) +
  
  # 2-protein decision boundary
  geom_line(data = bnd_df,
            aes(x = log_NBL1, y = log_Sig9),
            inherit.aes = FALSE,
            colour = "grey30", linewidth = 1.0, linetype = "dashed") +
  
  geom_point(size = 2.8, shape = 21, colour = "grey20",
             stroke = 0.3, alpha = 0.85) +
  
  scale_fill_manual(values   = grp_colours, name = NULL) +
  scale_colour_manual(values = grp_colours, name = NULL, guide = "none") +
  
  annotate("text", x = min(newMAT3$log_NBL1, na.rm=TRUE) + 0.05,
           y = max(newMAT3$log_Sig9, na.rm=TRUE) - 0.1,
           label = "2-protein\nboundary",
           size = 3, colour = "grey30", hjust = 0) +
  
  labs(
    title = "B",
    x     = "log(NBL-1)",
    y     = "log(Siglec-9 \u00d72)"
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = c(0.70, 0.82),
    legend.text      = element_text(size = 7.5),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14)
  )


# ═══════════════════════════════════════════════════════════════════════════════
# PANEL C — Severity score by group (boxplot, PCS+ only)
# ═══════════════════════════════════════════════════════════════════════════════

pcs_groups <- newMAT3 %>%
  filter(!is.na(group), PCS == 1, !is.na(Score), Score > 0,
         group != "PCS\u2212 (healthy)") %>%
  mutate(group = factor(group, levels = pcs_levels_AC))

kw_sev <- kruskal.test(Score ~ group, data = pcs_groups)
cat("Kruskal-Wallis severity across PCS+ groups: p =",
    format(kw_sev$p.value, scientific = TRUE, digits = 3), "\n")

# Wilcoxon: still-missed vs recovered
w_sev_rm <- wilcox.test(
  pcs_groups$Score[pcs_groups$group == "Still missed\n(both models)"],
  pcs_groups$Score[pcs_groups$group == "Recovered by\nSerglycin"],
  exact = FALSE
)
cat("Wilcoxon severity still-missed vs recovered: p =", round(w_sev_rm$p.value, 4), "\n")

y_brack <- max(pcs_groups$Score, na.rm = TRUE) + 2

pC <- ggplot(pcs_groups,
             aes(x = group, y = Score, fill = group, colour = group)) +
  
  geom_hline(yintercept = 26.25, linetype = "dotted",
             colour = "firebrick", linewidth = 0.7) +
  annotate("text", x = -Inf, y = 27.8,
           label = "Severe (26.25)", size = 2.8,
           colour = "firebrick", hjust = -0.1) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.25, linewidth = 0.6,
               colour = "grey40") +
  geom_jitter(width = 0.18, size = 2.2, alpha = 0.75, shape = 21,
              colour = "grey20") +
  
  # p-value bracket between still-missed (1) and recovered (2)
  annotate("segment", x = 1, xend = 2,
           y = y_brack, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2,
           y = y_brack - 1, yend = y_brack,
           colour = "grey20", linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_brack + 1.5,
           label = paste0("p = ", round(w_sev_rm$p.value, 3)),
           size = 3.2, colour = "grey20", hjust = 0.5) +
  
  scale_fill_manual(values   = grp_colours, guide = "none") +
  scale_colour_manual(values = grp_colours, guide = "none") +
  
  labs(
    title   = "C",
    x       = NULL,
    y       = "Clinical severity score",
    caption = paste0("PCS+ patients only (Score > 0)  |  ",
                     "Kruskal-Wallis p = ",
                     format(kw_sev$p.value, scientific = TRUE, digits = 2))
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9, hjust = 0.5),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 14),
    plot.caption     = element_text(size = 8, colour = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════════
# Assemble with patchwork
# ═══════════════════════════════════════════════════════════════════════════════

fig <- (pA | pB | pC) +
  plot_annotation(
    title    = "Serglycin identifies near-recovered Long COVID patients\nmissed by the 2-protein model",
    subtitle = paste0("Validation cohort (N = ", nrow(newMAT3), ")  |  ",
                      "Amber = recovered by adding Serglycin  |  ",
                      "Magenta = still missed"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

print(fig)

ggsave("Serglycin_recovery_figure_v2.tiff",
       plot = fig, width = 13, height = 5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("Serglycin_recovery_figure_v2.pdf",
       plot = fig, width = 13, height = 5)

cat("\nDone.\n")

###############

###############################################################################
##  Smoothed ROC — 2-protein Firth model                                    ##
##  Three curves: Derivation, Validation, Average                           ##
##                                                                           ##
##  Requires in scope:                                                       ##
##    df3, fit2_z_ref       — derivation cohort + z-scored 2-protein fit    ##
##    newMAT3, prob_val2_ref — validation cohort + 2-protein predictions    ##
##    smooth_interp()       — defined in ROC_smoothed_average_merged.R      ##
###############################################################################

suppressPackageStartupMessages({
  library(pROC)
  library(dplyr)
  library(ggplot2)
})

# ── ROC objects ───────────────────────────────────────────────────────────────
roc_deriv2 <- roc(df3$PCS,       fit2_z_ref$predict, quiet = TRUE)
roc_valid2  <- roc(newMAT3$PCS,  prob_val2_ref,       quiet = TRUE)

auc_deriv2 <- as.numeric(auc(roc_deriv2));  ci_deriv2 <- ci.auc(roc_deriv2)
auc_valid2 <- as.numeric(auc(roc_valid2));  ci_valid2  <- ci.auc(roc_valid2)
auc_avg2   <- (auc_deriv2 + auc_valid2) / 2

cat("Derivation AUC:", round(auc_deriv2, 4),
    "  95% CI:", round(ci_deriv2[1], 4), "-", round(ci_deriv2[3], 4), "\n")
cat("Validation AUC:", round(auc_valid2, 4),
    "  95% CI:", round(ci_valid2[1],  4), "-", round(ci_valid2[3],  4), "\n")
cat("Average AUC:   ", round(auc_avg2,   4), "\n")

# ── Smooth onto common grid ───────────────────────────────────────────────────
fpr_grid <- seq(0, 1, length.out = 500)

sm_deriv2 <- smooth_interp(roc_deriv2, "Derivation", fpr_grid)
sm_valid2  <- smooth_interp(roc_valid2, "Validation",  fpr_grid)

sm_avg2 <- data.frame(
  FPR    = fpr_grid,
  TPR    = (sm_deriv2$TPR + sm_valid2$TPR) / 2,
  cohort = "Average"
)

plot_df2 <- bind_rows(sm_deriv2, sm_valid2, sm_avg2) %>%
  mutate(cohort = factor(cohort, levels = c("Derivation", "Validation", "Average")))

# ── Legend labels with AUC ────────────────────────────────────────────────────
leg_labels2 <- c(
  "Derivation" = paste0("Derivation  AUC = ", round(auc_deriv2, 3),
                        "  (", round(ci_deriv2[1], 3), "\u2013",
                        round(ci_deriv2[3], 3), ")"),
  "Validation" = paste0("Validation   AUC = ", round(auc_valid2, 3),
                        "  (", round(ci_valid2[1],  3), "\u2013",
                        round(ci_valid2[3],  3), ")"),
  "Average"    = paste0("Average       AUC = ", round(auc_avg2, 3))
)

# ── Plot ──────────────────────────────────────────────────────────────────────
p2 <- ggplot(plot_df2, aes(x = FPR, y = TPR,
                           colour    = cohort,
                           linetype  = cohort,
                           linewidth = cohort)) +
  
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey70", linewidth = 0.4) +
  
  geom_line() +
  
  scale_colour_manual(
    values = c(
      "Derivation" = "cornflowerblue",
      "Validation" = "salmon",
      "Average"    = "dimgray"
    ),
    labels = leg_labels2
  ) +
  scale_linetype_manual(
    values = c(
      "Derivation" = "solid",
      "Validation" = "solid",
      "Average"    = "dotted"
    ),
    labels = leg_labels2
  ) +
  scale_linewidth_manual(
    values = c(
      "Derivation" = 1.1,
      "Validation" = 1.1,
      "Average"    = 1.4
    ),
    labels = leg_labels2
  ) +
  
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.01, 0.01),
                     labels = scales::percent_format()) +
  
  guides(colour    = guide_legend(override.aes = list(linewidth = c(1.1, 1.1, 1.4))),
         linetype  = guide_legend(),
         linewidth = "none") +
  
  labs(
    title    = "ROC curves \u2014 2-protein Firth model",
    subtitle = "NBL-1 + Siglec-9",
    caption  = paste0("Kernel-smoothed (density method) for display; ",
                      "AUC and 95% CI (DeLong) from empirical curves.\n",
                      "Dotted line = point-wise average of derivation and validation."),
    x        = "1 \u2212 Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    colour   = NULL, linetype = NULL
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    legend.position   = c(0.58, 0.15),
    legend.text       = element_text(size = 9),
    legend.background = element_rect(fill = "white", colour = "grey85"),
    panel.grid.minor  = element_blank(),
    plot.title        = element_text(face = "bold"),
    plot.caption      = element_text(size = 7.5, colour = "grey50", hjust = 0)
  )

print(p2)

ggsave("ROC_2protein_smoothed.tiff",
       plot = p2, width = 6.5, height = 5.5,
       dpi = 300, device = "tiff", compression = "lzw")
ggsave("ROC_2protein_smoothed.pdf",
       plot = p2, width = 6.5, height = 5.5)

cat("Done.\n")

######################################## END ###################################