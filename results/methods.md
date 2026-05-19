# Methods

## Study cohorts

**Derivation cohort (2Long4COVID).** 240 patients were enrolled, of whom 157 had complete measurements across all seven proteins and were used for model development. Patients were classified as PCS+ (n = 131) or recovered controls (n = 26) based on clinical evaluation. Blood was drawn at two timepoints within the PCS+ group: T1 (within the first 6 months after acute infection) and T2 (6–18 months). Controls were sampled once (T0).

**Validation cohort (BEYOND study).** An independent real-world cohort of 155 patients (145 PCS+, 10 PCS−) from the German government BEYOND programme was used for external validation. Patients had comorbidities not present in the derivation cohort. Siglec-9 concentrations were multiplied by 2 before applying the derivation model to correct for a different quantification algorithm used by the BEYOND laboratory.

## Protein measurement

Seven candidate proteins were measured by ELISA: VSP29, CCL7, NBL-1, Serglycin, CD44, Siglec-9, and LILRB2. All concentrations were log-transformed prior to modelling to account for right-skewed distributions.

## Candidate selection and multicollinearity

Single-protein binomial GLMs were fitted for each of the seven proteins against PCS diagnosis and severity score. P-values were adjusted for multiple testing using the Benjamini–Hochberg (BH) false discovery rate (FDR) procedure. A four-protein multivariate GLM (NBL-1, Serglycin, CD44, Siglec-9) revealed that CD44 and Serglycin were collinear with NBL-1 and dropped out of the model. LILRB2 was not significant after FDR correction. The final candidate set was reduced to NBL-1 and Siglec-9.

## Diagnostic model

Firth penalised logistic regression (R package `logistf`) was used throughout to handle the class imbalance (26 controls vs 131 PCS+ cases). The additive formulation — `PCS ~ log(NBL-1) + log(Siglec-9)` — was preferred over the interaction model on Events Per Variable (EPV) grounds: EPV = 13 for the additive model vs 6.5 for the four-parameter interaction, below the conventional minimum of 10.

## Internal validation

Bootstrap optimism correction (B = 500 resamples) was applied to estimate overfitting. The `rms` package was used for calibration (slope, mean absolute error, Brier score). Apparent and optimism-corrected AUC were reported together with 95% DeLong confidence intervals from the `pROC` package.

## External validation

The derivation Firth model was applied to the BEYOND cohort after z-score normalisation using the mean and standard deviation of each protein from the derivation cohort. A three-protein extension (adding log(Serglycin)) was also evaluated.

## Severity analysis

Serglycin tertiles (based on log(Serglycin) quantiles) were used to define a biological severity classification (BioPCS0–3). Association with the continuous clinical severity score was quantified by linear regression (R²). Kruskal–Wallis tests compared protein levels across tertile groups, with BH/FDR correction.

## Symptom quality checks

Associations between 16 binary symptoms and PCS diagnosis, clinical severity, and disease duration were tested using Fisher's exact test (diagnosis), Spearman correlation (time), and t-test (severity score), with BH/FDR correction. Effect sizes were quantified by the Matthews Correlation Coefficient (MCC). Logistic regression models (`symptom ~ diagnosis + severity` and `symptom ~ time + severity`) were fitted to adjust for confounding.

Noise robustness was assessed by randomly flipping 5% and 10% of symptom labels (500 permutations each) and refitting Firth logistic regression `PCS ~ symptom` in each simulation. Results are summarised as the fraction of simulations in which the association remained significant (p < 0.05) and as median odds ratios with 2.5–97.5 percentile ranges. A LASSO bootstrap (n = 300 resamples, `lambda.1se`) assessed which symptoms were consistently selected in multivariable models.

To test whether the seven proteins are specifically associated with symptom patterns within PCS+ patients, logistic regression was fitted for each combination of 8 top symptoms and 7 proteins (`symptom ~ biomarker_z + time + severity`; 56 tests) restricted to PCS+ patients only. The same analysis was repeated at the symptom-cluster level (4 clusters; Firth logistic). All p-values were BH/FDR-corrected.

## Software

All analyses were performed in R. Key packages: `logistf` (Firth regression), `rms` (calibration), `pROC` (ROC analysis, DeLong CI), `car` (VIF), `glmnet` (LASSO), `mltools` (MCC), `dplyr`, `ggplot2`, `patchwork`.
