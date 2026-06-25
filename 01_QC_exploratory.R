###############################################################################
##  01_QC_exploratory.R                                                      ##
##                                                                           ##
##  Purpose : Data loading, quality control, and exploratory analyses        ##
##  Input   : dataset_2Long4COVID.csv                                        ##
##  Produces: tab, mat, clearMat (used by downstream scripts)                ##
##            QC boxplots (raw + log-scale), PCA per protein and per sample  ##
##            Single-protein GLMs (diagnosis + severity), FDR correction     ##
##                                                                           ##
##  Run order: 1 of 10                                                        ##
###############################################################################

library(dplyr)
library(tidyr)
library(car)
library(pROC)
library(ggplot2)

tab <- read.table("datasets/dataset_2Long4COVID.csv", sep="\t", header=TRUE,
                  na.strings = c("", "NA", "na"))
dim(tab) # 246 x 29
mat <- tab[,c(5:11)]
# Row names stay as default integers (1..246). 43 patients appear in both T1
# and T2 rows, so sample IDs are duplicated — setting them as row names would
# raise "duplicate row.names" errors. Use row index for all downstream lookups.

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

# VSP29
VSP29 <- tab[,c(3,5)]
dim(VSP29) # 246 x 2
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

Serglycin <- tab[,c(3,8)]
clean_Serglycin <- Serglycin %>% drop_na(PCS, Serglycin)
dim(clean_Serglycin) # 224 x 2
Mo <- glm(clean_Serglycin$PCS ~ log(clean_Serglycin$Serglycin), family = binomial)
summary(Mo)
dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.7360316
# Coefficients:
# Estimate Std. Error z value Pr(>|z|)
# (Intercept)                     -0.2011     0.4101  -0.490    0.624
# log(clean_Serglycin$Serglycin)  10.3935     1.8938   5.488 4.06e-08 ***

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
p.adjust(c(0.000308, 0.00203, 4.36e-08, 5.37e-08, 1.64e-06, 1.94e-05, 0.112), method="fdr")
# 4.312000e-04 2.368333e-03 1.879500e-07 1.879500e-07 3.826667e-06 3.395000e-05 1.120000e-01
# VSP29, CCL7, NBL.1, Serglycin, CD44, Siglec.9, LILRB2

############################### Best classifiers = NBL.1, Siglec-9, CD44, Serglycin #######################
## CD44 & Serglycin seems colinear

################### PROTEIN AND SCORING ##########################################
# VSP29
VSP29 <- tab[,c(4,5)]
clean_VSP29 <- VSP29 %>% drop_na(Score, VSP29)
dim(clean_VSP29) # 106 x 2
Mo <- lm(clean_VSP29$Score ~ log(clean_VSP29$VSP29))
summary(Mo)
# Coefficients:
# Estimate Std. Error t value Pr(>|t|)
# (Intercept)             -0.6713      9.3621  -0.072   0.943
# log(clean_VSP29$VSP29)   4.9119      1.8741   2.621   0.010 *
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1))
plot(log(clean_VSP29$VSP29), clean_VSP29$Score)
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.062 - weak predictor

# CCL7
CC7 <- tab[,c(4,6)]
clean_CCL7 <- CC7 %>% drop_na(Score, CCL7)
dim(clean_CCL7) # 106 x 2
Mo <- lm(clean_CCL7$Score ~ log(clean_CCL7$CCL7))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)
# (Intercept)            28.389      2.192  12.954  < 2e-16 ***
# log(clean_CCL7$CCL7)   10.119      3.932   2.574   0.012 *
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1))
plot(log(clean_CCL7$CCL7), clean_CCL7$Score)
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.060 - weak predictor

# NBL.1
NBL <- tab[,c(4,7)]
clean_NBL <- NBL %>% drop_na(Score, NBL.1)
dim(clean_NBL) # 106 x 2
Mo <- lm(clean_NBL$Score ~ log(clean_NBL$NBL.1))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)
# (Intercept)            6.260     38.506   0.163    0.871
# log(clean_NBL$NBL.1)   2.799      6.188   0.452    0.652  (NOT significant)
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1))
plot(log(clean_NBL$NBL.1), clean_NBL$Score)
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.002 — NBL.1 does NOT predict severity score.
# This is the correct result: NBL.1 is a DIAGNOSTIC marker (distinguishes
# PCS+ from controls) but does NOT titrate with severity within PCS+ patients.
# The old result (R²=0.16, p<0.001, negative slope) was an artefact of
# including healthy controls (Score=0, high NBL.1) in the same model as
# PCS+ patients (Score>0, low NBL.1), which created a spurious cross-group
# negative correlation. The current analysis, restricted to complete cases
# with non-NA Score and NBL.1, excludes that confound.

Serglycin <- tab[,c(4,8)]
clean_Serglycin <- Serglycin %>% drop_na(Score, Serglycin)
dim(clean_Serglycin) # 154 x 2
Mo <- lm(clean_Serglycin$Score ~ log(clean_Serglycin$Serglycin))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)
# (Intercept)                       3.139      1.964   1.599    0.112
# log(clean_Serglycin$Serglycin)   74.731      6.494  11.508   <2e-16 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1), mar=c(4.5,4.5,2,1))
plot(log(clean_Serglycin$Serglycin), clean_Serglycin$Score, ylab="score", xlab="log-scale elisa", main="Sergycin")
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.466 — Serglycin remains the best severity predictor

# CD44
CD44 <- tab[,c(4,9)]
clean_CD44 <- CD44 %>% drop_na(Score, CD44)
dim(clean_CD44) # 156 x 2
Mo <- lm(clean_CD44$Score ~ log(clean_CD44$CD44))
summary(Mo)
# Estimate Std. Error t value Pr(>|t|)
# (Intercept)            18.493      1.238  14.936   <2e-16 ***
# log(clean_CD44$CD44)   22.285      3.433   6.491 1.11e-09 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1), mar=c(4.5,4.5,2,1))
plot(log(clean_CD44$CD44), clean_CD44$Score, ylab="score", xlab="log-scale elisa", main="CD44")
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.215 - mild predictor

# Siglec.9
Siglec9 <- tab[,c(4,10)]
clean_Siglec <- Siglec9 %>% drop_na(Score, Siglec.9)
dim(clean_Siglec) # 156 x 2
Mo <- lm(clean_Siglec$Score ~ log(clean_Siglec$Siglec.9))
summary(Mo)
# (Intercept)                  32.731      1.350  24.239   <2e-16 ***
# log(clean_Siglec$Siglec.9)   21.148      2.561   8.258 6.28e-14 ***
par(mfrow=c(2,2))
plot(Mo)
par(mfrow=c(1,1), mar=c(4.5,4.5,2,1))
plot(log(clean_Siglec$Siglec.9), clean_Siglec$Score, ylab="score", xlab="log-scale elisa", main="Siglec.9")
abline(Mo, col="red", lwd=2)
# Multiple R-squared:  0.307 - mild predictor

################# The best severity marker = Serglycin (R² = 0.466) #################
# NBL.1 is NOT a severity marker (R² = 0.002, p = 0.652) — confirmed here.
# It is a diagnostic marker only (distinguishes PCS+ from controls by diagnosis).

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
# rownames(myPCA$x) are the original tab row indices (as character); convert to
# integer to look up PCSinTime directly without relying on unique sample IDs.
PCS <- tab[as.integer(rownames(myPCA$x)), 2]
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
PCS <- tab[as.integer(rownames(myPCA$x)), 2]
colors <- ifelse(PCS == 0, "dimgray", ifelse(PCS == 1, "salmon", "darkred"))
par(mar=c(4,4,1,1))
plot(myPCA$x[,1], myPCA$x[,2], xlab="PC1 [55.23 %]", ylab="PC2 [27.13 %]", col=colors, pch=15, main="157 samples - 4 proteins")
legend(x=0.6, y=-0.45, c("PCS-","PCS+ T1","PCS+ T2"), pch=15, col=c("dimgray","salmon","darkred"))
# PCA_pc1_pc2_elisa_4proteins
plot(myPCA$x[,2], myPCA$x[,3], xlab="PC2 [27.13 %]", ylab="PC3 [16.51 %]", col=colors, pch=15, main="NBL, Serglyc, Siglec9, CD44")
# PCA_pc2_pc3_4protein_NBL_Serglyc_Siglec9_CD44
