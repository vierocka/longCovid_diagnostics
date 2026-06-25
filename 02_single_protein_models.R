###############################################################################
##  02_single_protein_models.R                                               ##
##                                                                           ##
##  Purpose : Diagnostic phase — multicollinearity check, BioPCS severity    ##
##            clustering (Serglycin tertiles), and initial 2-protein         ##
##            logistic model (GLM before Firth correction)                   ##
##  Depends : Run 01_QC_exploratory.R first (needs: tab from dataset_2Long4COVID.csv) ##
##  Input   : dataset_2Long4COVID.csv (via tab loaded in 01)                 ##
##  Produces: mod_diag, df with BioPCS + prob columns, initial ROC plots     ##
##                                                                           ##
##  Run order: 2 of 10                                                        ##
###############################################################################

###################### DIAGNOSTIC PHASE ###########################
############ COMPLEX MODEL — 4-protein multicollinearity check #################
# Score (column 4) is deliberately excluded from the selection below.
# Controls have Score = NA in the current dataset; including Score in
# complete.cases() drops every control row, leaving only PCS = 1 observations.
# A logistic model with no variance in the outcome (null deviance = 0) is
# uninterpretable and gives inflated coefficients with massive SEs.
# The diagnostic GLM needs only PCS (outcome) and protein predictors — Score
# is a severity scale measured in PCS+ patients and irrelevant to the
# case-control comparison.
redtab <- tab[,c(3,7,8,9,10)]   # PCS, NBL.1, Serglycin, CD44, Siglec.9
clearMatRed <- redtab[complete.cases(redtab), ]
head(clearMatRed)
dim(clearMatRed) # re-run after fix; expect ~157 rows including controls

Mo <- glm(
  clearMatRed$PCS ~ log(clearMatRed$NBL.1) + log(clearMatRed$Serglycin) + log(clearMatRed$CD44) + log(clearMatRed$Siglec.9),
  family = binomial
)
summary(Mo)

# 4-protein GLM result (N=157, binomial):
# (Intercept)                  62.030     14.547   4.264 2.01e-05 ***
# log(clearMatRed$NBL.1)       -9.350      2.191  -4.268 1.97e-05 ***
# log(clearMatRed$Serglycin)    4.504      2.878   1.565    0.118    (ns)
# log(clearMatRed$CD44)         2.675      2.105   1.271    0.204    (ns)
# log(clearMatRed$Siglec.9)     3.090      1.258   2.457    0.014 *
# AIC: 57.443  |  Null deviance: 140.938  |  Residual deviance: 47.443
# NBL.1 and Siglec.9 are significant; Serglycin and CD44 drop out (collinear with NBL.1).
# This collinearity justifies reducing to the 2-protein model (NBL.1 + Siglec.9).

dispersion <- sum(residuals(Mo, type = "pearson")^2) / Mo$df.residual
dispersion # 0.4686 — slight underdispersion; no overdispersion concern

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
     main = "ROC Curve: NBL.1 & Siglec.9 with the interaction term",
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
# Serg_minimal  Serg_low  Serg_mid  Serg_high   <NA>
#           16        68        69         70     23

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

#               0   1
# Serg_minimal  8   8
# Serg_low     16  52
# Serg_mid      2  67
# Serg_high     0  70

chisq.test(table(tab$Serg_group_tertile, tab$PCS))
# X-squared = 46.518, df = 3, p-value = 4.401e-10

ggplot(tab %>% filter(!is.na(Serg_group_tertile), !is.na(Score)),
       aes(x = Serg_group_tertile, y = Score)) +
  geom_boxplot() +
  ggtitle("Score by Serglycin severity group")

# very clear trend: Serg_low < Serg_mid < Serg_high.

table(tab$Serg_group_tertile, tab$PCSinTime)

#               0   1   2
# Serg_minimal  8   0   8
# Serg_low     16  15  37
# Serg_mid      2  39  28
# Serg_high     0  49  21

# Serglycin tertiles are strongly associated with PCS status and time group.
chisq.test(table(tab$Serg_group_tertile, tab$PCSinTime))
# X-squared = 72.396, df = 6, p-value = 1.318e-13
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

# BioPCS0 BioPCS1 BioPCS2 BioPCS3   <NA>
#      16      68      69      70     23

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
# Coefficients:
#                      Estimate Std. Error z value Pr(>|z|)
# (Intercept)            -7.390      7.688  -0.961    0.336
# log_NBL1                1.154      1.228   0.939    0.347
# log_Siglec9           -23.216     16.153  -1.437    0.151
# log_NBL1:log_Siglec9    4.013      2.589   1.550    0.121
# Note: Siglec9 and interaction are no longer significant (previously were at p~0.015-0.02).
# This is expected: mod_bio predicts BioPCS3 (high Serglycin = severe) vs rest,
# not PCS vs control — NBL.1 and Siglec.9 are diagnostic, not severity markers.

# Predicted probability
df$prob_bioPCS3 <- predict(mod_bio, type = "response")

# ROC
roc_bio <- roc(df$BioCase, df$prob_bioPCS3)
auc(roc_bio)
# Area under the curve: 0.6897
ci.auc(roc_bio)
# 95% CI: 0.5966-0.7828 (DeLong)
# NBL.1 and Siglec-9 classify PCS vs non-PCS (AUC ~0.976 — see mod_diag below).
# They do NOT classify Serglycin severity tertiles (AUC ~0.690 here).
# Serglycin classifies severity, not diagnosis — confirmed.

plot(roc_bio, main = "ROC: Biomarker-defined Long COVID classifier", lwd = 3)

############### A two-protein diagnostic model ###############

mod_diag <- glm(PCS ~ log_NBL1 * log_Siglec9,
                data = df,
                family = binomial)
coef(mod_diag)
# (Intercept)             log_NBL1          log_Siglec9 log_NBL1:log_Siglec9
#   14.417430            -1.555378          -119.884606            19.501743

diagnostic_score <- function(NBL1, Siglec9, model = mod_diag) {
  newdata <- data.frame(
    log_NBL1    = log(NBL1),
    log_Siglec9 = log(Siglec9)
  )
  predict(model, newdata = newdata, type = "response")
}

diagnostic_score(NBL1 = 500, Siglec9 = 20)
# 0.9998299

roc_diag <- roc(df$PCS, predict(mod_diag, type = "response"))
cut <- coords(roc_diag, "best", best.method = "youden")
cut

# threshold specificity sensitivity
# 0.7423942      0.9200   0.9541985
# AUC = 0.9762 (95% CI: 0.9541-0.9983, DeLong)

# False negative rate (FNR) ≈ 4.6% (~1 in 22 PCS+ patients missed)
# False positive rate (FPR) ≈ 8.0% (~1 in 13 healthy patients incorrectly flagged)
# Note: this is the interaction GLM — script 03 replaces it with Firth penalised
# additive model to address near-complete separation and EPV concerns.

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
df$prob   <- predict(mod_diag, type = "response")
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
# Patients on the “Siglec-9 high / NBL.1 low” side of the red line
#   → predicted PCS+, probability ≥ 0.742
# Patients on the “Siglec-9 low / NBL.1 high” side of the red line
#   → predicted PCS−, probability < 0.742

###############################################################################
##  SCRIPT 02 — RESULTS OVERVIEW
##
##  4-protein collinearity check (N=157):
##    NBL.1 significant (p=2.0e-05), Siglec.9 significant (p=0.014)
##    Serglycin and CD44 not significant (p=0.118, p=0.204) — collinear with NBL.1
##    Dispersion: 0.469 — no overdispersion
##    → Reduce to 2-protein model
##
##  2-protein interaction GLM — NBL.1 × Siglec.9 (N=157):
##    AUC = 0.9762  (95% CI: 0.9541–0.9983, DeLong)
##    Youden threshold = 0.7424
##    Sensitivity = 0.954   (FNR ≈ 4.6%)
##    Specificity = 0.920   (FPR ≈ 8.0%)
##    Dispersion: 0.496 — adequate model fit
##    → Benchmark model; script 03 replaces it with Firth additive regression
##
##  Serglycin severity clustering (tertiles):
##    minimal=16 | low=68 | mid=69 | high=70 | NA=23
##    vs PCS:      χ²=46.518, df=3, p=4.401e-10
##    vs PCSinTime: χ²=72.396, df=6, p=1.318e-13
##
##  BioPCS3 severity classifier — NBL.1 × Siglec.9 → Serg_high (N=156):
##    AUC = 0.6897  (95% CI: 0.5966–0.7828, DeLong)
##    → NBL.1 and Siglec.9 are diagnostic markers, not severity markers
###############################################################################
