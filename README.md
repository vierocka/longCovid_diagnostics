# Distinct plasma protein signatures correlate with transient immune alterations in Post-COVID-19 Syndrome

**Sebastian J. Theobald**<sup>1,2,3,\*</sup>, **Lea Picard**<sup>1,2</sup>, **Viera Kovacova**<sup>4</sup>, **Debasish Mukherjee**<sup>5</sup>, **Elisabeth Pracht**<sup>1,2</sup>, **Tony A. Müller**<sup>1,2</sup>, **Melanie Ball**<sup>1,2</sup>, **Dinah Lange**<sup>1,2,3</sup>, **Sandra Winter**<sup>1,2</sup>, **Ute Sandaradura de Silva**<sup>1,2</sup>, **Max Augustin**<sup>1,2,3</sup>, **Björn Jensen**<sup>6</sup>, **Alexander Simonis**<sup>1,2,3</sup>, **Sebastian Kallabis**<sup>7</sup>, **Felix Meissner**<sup>8</sup>, **Marius Lemberg**<sup>5,9</sup>, **Julian Nüchel**<sup>2,9</sup>, **Henning Walczak**<sup>5,10,11</sup>, **Clara Lehmann**<sup>1,2,3,\*</sup>, **Jan Rybniker**<sup>1,2,3,\*,#</sup>, and the Beyond-COVID-19 study group

<sup>1</sup> Department I of Internal Medicine, Medical Faculty and University Hospital Cologne, University of Cologne, Cologne, Germany  
<sup>2</sup> Center for Molecular Medicine Cologne (CMMC), Medical Faculty and University Hospital Cologne, University of Cologne, Cologne, Germany  
<sup>3</sup> German Center for Infection Research (DZIF), Bonn-Cologne, Germany  
<sup>4</sup> Institute for Biological Physics, University of Cologne, Cologne, Germany  
<sup>5</sup> Cologne Excellence Cluster on Cellular Stress Responses in Aging-Associated Diseases (CECAD), University Hospital Cologne, University of Cologne, Cologne, Germany  
<sup>6</sup> Department of Gastroenterology, Hepatology and Infectious Diseases, Medical Faculty and University Hospital Düsseldorf, Heinrich Heine University, Düsseldorf, Germany  
<sup>7</sup> Core Facility Translational Proteomics, Medical Faculty, University Hospital Bonn, Bonn, Germany  
<sup>8</sup> Department of Systems Immunology and Proteomics, Institute of Innate Immunity, University Hospital Bonn, Bonn, Germany  
<sup>9</sup> Institute of Biochemistry II, Faculty of Medicine, University Hospital Cologne, University of Cologne, Cologne, Germany  
<sup>10</sup> Institute of Biochemistry I, Faculty of Medicine, University Hospital Cologne, University of Cologne, Cologne, Germany  
<sup>11</sup> Centre for Cell Death, Cancer, and Inflammation (CCCI), UCL Cancer Institute, University College London, London, UK

<sup>\*</sup> Corresponding authors &nbsp;|&nbsp; <sup>#</sup> Lead contact

Manuscript under editorial decision at *Nature Immunology*.

---

## Background and motivation

Long COVID (Post-COVID Syndrome, PCS) is diagnosed clinically — based on persistent symptoms lasting at least 12 weeks after acute infection. This approach is inherently subjective, resource-intensive, and does not capture the underlying biological state of the patient.

We asked whether a small panel of plasma proteins measured by ELISA can **objectively distinguish PCS patients from recovered individuals**, and whether the same proteins track disease severity. Starting from seven candidate proteins identified from proteomics and literature (VSP29, CCL7, NBL-1, Serglycin, CD44, Siglec-9, LILRB2), we searched for the **minimal diagnostically sufficient combination** that is biologically interpretable and generalises to an independent real-world cohort.

The study is designed around a two-stage biological model:
- **Stage 1 — Diagnosis**: NBL-1 and Siglec-9 are partially independent markers (Spearman ρ = −0.056, p = 0.49) reflecting distinct immune axes. Together they form a 2-protein classifier.
- **Stage 2 — Severity**: Serglycin is correlated with clinical severity score (R² = 0.51) and is elevated at early sampling (T1) compared to late (T2), consistent with a partial recovery trajectory. It stratifies severity among confirmed PCS+ patients but does not add diagnostic signal on its own.

---

## Key results

| Model | Cohort | AUC | Sensitivity | Specificity |
|---|---|---|---|---|
| NBL-1 alone | Derivation | 0.945 | — | — |
| NBL-1 + Siglec-9 (Firth) | Derivation | 0.968 | 0.947 | 0.923 |
| NBL-1 + Siglec-9 (Firth, optimism-corrected) | Derivation | 0.974 | — | — |
| NBL-1 + Siglec-9 (Firth, external) | BEYOND cohort | 0.888 | — | — |
| NBL-1 + Siglec-9 + Serglycin (Firth, external) | BEYOND cohort | 0.923 | — | — |

- CD44 and Serglycin are collinear with NBL-1 and drop out of multivariate models.
- LILRB2 is not significant after FDR correction.
- The 3-protein model (adds Serglycin) recovers most of the 33 PCS+ patients missed by the 2-protein model in external validation — those with a recovery-consistent profile (low Siglec-9, high NBL-1).

---

## Data

| File | Description |
|---|---|
**`datasets/` directory**

| File | Description |
|---|---|
| `datasets/dataset_2Long4COVID.csv` | Derivation cohort. 240 patients, 7 ELISA-measured proteins, PCS status, severity score, time group (T0 = controls, T1 = first 6 months, T2 = 6–18 months). 157 complete cases. |
| `datasets/longcovid_extended_table.csv` | Extended derivation cohort used for Firth models and internal validation. Includes 16 binary symptom variables. |
| `datasets/dataset_BEYONDcohort.csv` | Independent validation cohort (BEYOND study, German government programme). Real-world patients with comorbidities, n = 155 (10 PCS−, 145 PCS+). Note: Siglec-9 concentrations multiplied by 2 to correct for a different quantification algorithm used at that lab. |

**`results/` directory** — output tables from symptom analyses

| File | Description |
|---|---|
| `results/symptom_drivers_noise05.tsv` | Symptom–PCS association stability under 5% random label perturbation (500 Firth regressions per symptom). |
| `results/symptom_drivers_noise10.tsv` | Same analysis at 10% random perturbation. |
| `results/symptoms_proteins_statistics.csv` | Full results from 56 symptom × protein logistic regressions within PCS+ patients (OR, FDR q-value, 95% CI). |

---

## Symptom quality checks

Before interpreting the proteomic panel, we needed to confirm that clinical symptoms in this cohort are real, reproducible, and biologically meaningful — not just noise or artefacts of self-report. We also tested whether the proteins are independent proxies for symptom patterns (they are not).

### `07a_symptom_associations.R`
Univariate and multivariate associations between 16 symptoms and PCS diagnosis, severity, and disease duration.
- Spearman ρ (symptom vs time), Matthews Correlation Coefficient + Fisher's exact test (symptom vs PCS), t-test (symptom vs severity score); BH/FDR correction across all tests
- Logistic regression: `symptom ~ diagnosis + severity` (all samples) and `symptom ~ time + severity` (PCS+ only)
- Key finding: exhaustion (MCC ≈ 0.70), dyspnoea, sleep problems, limb aches, concentration loss, and headaches are strongly and reproducibly associated with PCS diagnosis

### `07b_symptom_noise_robustness.R`
Tests whether symptom–PCS associations survive measurement noise and relaxed assumptions about control symptom reporting.
- 500 simulations × 5% and 10% random symptom label flipping (Firth PCS ~ symptom); top symptoms remain significant in ≥98% of simulations
- False-positive control: 0–20% background symptom prevalence injected into controls; Spearman rank correlation of symptom scores across FP scenarios ≈ 1.0
- LASSO bootstrap selection frequency (n = 300 resamples): exhaustion, dyspnoea, sleep problems, limb aches, concentration loss, headaches, cough are the most consistently selected
- Collinearity: exhaustion ↔ sleep disturbance (Spearman ρ = 0.55, VIF ≈ 2.6); treated as one cluster downstream

### `08a_protein_symptom_screen.R`
Tests whether any of the 7 proteins is specifically associated with individual symptom patterns within PCS+ patients.
- Logistic regression screen (PCS+ only): `symptom ~ biomarker_z + time + severity`; 7 proteins × 8 top symptoms = 56 tests; BH/FDR correction
- Cluster-level analysis: symptoms grouped into 4 clusters (fatigue/sleep/cognition, respiratory, pain/somatic, other); Firth logistic for each cluster × protein
- FDR heatmap: all q-values > 0.5 for individual symptom × protein pairs; same null result holds at cluster level
- **Conclusion**: proteins are not proxies for symptom patterns — they reflect immune/inflammatory disease state independent of which symptoms a patient reports

### `08b_protein_independence.R`
Additional analyses demonstrating that the diagnostic signature reflects disease presence, not symptom heterogeneity or sampling time.
- Protein levels across symptom-burden tertiles (Kruskal-Wallis, FDR): no protein differs significantly across strata
- Protein levels across dominant symptom cluster: same null result
- Conditional AUC: adding symptom count to the 3-protein model changes AUC by only Δ ≈ 0.012
- Temporal stability: 3-protein Firth model separately for T1 (AUC = 0.995) and T2 (AUC = 0.959) — CIs overlap, no significant difference

---

## Diagnostic modelling

### `01_QC_exploratory.R`
Quality control and exploratory analysis of the derivation cohort.
- Boxplots (raw and log-scale) and PCA across proteins — detects collinearity (NBL-1 and VSP29 dominate PC1)
- PCA across samples coloured by PCS status and time group
- Single-protein binomial GLMs for PCS diagnosis and severity score
- FDR correction across seven proteins: significant markers are VSP29, CCL7, NBL-1, Serglycin, CD44, Siglec-9 (LILRB2 not significant)

### `02_single_protein_models.R`
Multicollinearity check and reduction to the final protein set.
- 4-protein multivariate GLM (NBL-1, Serglycin, CD44, Siglec-9): CD44 and Serglycin drop out, confirming collinearity
- 2-protein interaction model (NBL-1 × Siglec-9): AUC = 0.976 but interaction is statistically fragile (EPV = 6.5)
- Serglycin tertile analysis: defines a biological severity classification (BioPCS0–3) and shows Serglycin is a severity, not a diagnostic, marker

### `03_multivariate_Firth.R`
Final diagnostic model with rigorous internal validation.
- Firth penalised logistic regression on log(NBL-1) + log(Siglec-9) — additive model preferred because EPV = 13 for the additive vs 6.5 for the interaction formulation
- Bootstrap optimism correction (B = 500): apparent AUC = 0.968, optimism-corrected = 0.974; median optimism = 0.003
- Calibration via `rms`: slope corrected = 0.908, mean absolute error = 0.025, Brier score = 0.053
- Decision boundary plot in NBL-1 × Siglec-9 space with Firth probability contours

### `04_validation.R`
External validation on the BEYOND cohort.
- Applies derivation Firth model after z-score normalisation using derivation cohort parameters
- 2-protein external AUC = 0.888 (95% CI: 0.788–0.988); 33 PCS+ patients missed
- 3-protein model (adds log(Serglycin)): external AUC = 0.923, recovers most missed patients
- Merged cohort analysis and smoothed ROC comparisons

### `05_sensitivity.R`
Sensitivity and robustness analyses.
- Severity-based PCS redefinition (Score ≥ 26.25 = PCS+): NBL-1 loses signal when mild PCS+ patients are reclassified as controls — definition rejected; NBL-1 marks disease presence, not severity
- Two-stage clinical model: Stage 1 = NBL-1 + Siglec-9 for diagnosis; Stage 2 = Serglycin for severity stratification among confirmed PCS+
- Merged cohort analysis (derivation + BEYOND combined)

### `06_publication_figures.R`
Publication-quality figures combining derivation and validation results.
- Serglycin recovery figure (3-panel): Serglycin by patient group, NBL-1 vs Siglec-9 scatter in validation cohort, severity score by group
- Smoothed ROC curves for 2-protein and 3-protein models across derivation, validation, and averaged

---

## Figures

All figures are saved to the `figures/` directory in both TIFF (print) and PDF (vector) formats where applicable.

| File | Generated by | Description |
|---|---|---|
| `NBL1_Siglec9_Firth_additive.{tiff,pdf}` | `03_multivariate_Firth.R` | Decision boundary with Firth probability contours |
| `ROC_2protein_smoothed.{tiff,pdf}` | `06_publication_figures.R` | Smoothed ROC — 2-protein model |
| `ROC_3protein_smoothed.{tiff,pdf}` | `06_publication_figures.R` | Smoothed ROC — 3-protein model |
| `ROC_smoothed_with_averages.{tiff,pdf}` | `06_publication_figures.R` | Smoothed ROC with derivation / validation / average curves |
| `Serglycin_recovery_figure.{tiff,pdf}` | `06_publication_figures.R` | 3-panel Serglycin recovery figure |
| `Serglycin_recovery_figure_v2.{tiff,pdf}` | `06_publication_figures.R` | Revised Serglycin recovery figure |
| `symptom_protein_heatmap.tiff` | `08a_protein_symptom_screen.R` | 7 × 8 FDR heatmap — all q > 0.5 |
| `symptomCluster_biomarker_corr_heatmap.tiff` | `08a_protein_symptom_screen.R` | Cluster-level protein–symptom heatmap |

---

## Roadmap

Scripts are numbered in recommended execution order. Scripts 01–06 cover the diagnostic modelling pipeline and depend on each other in sequence. Scripts 07a–08b are symptom quality checks and are **independent of 01–06** — they only need `longcovid_extended_table.csv`.

```
01_QC_exploratory.R
    └─ 02_single_protein_models.R
           └─ 03_multivariate_Firth.R
                  └─ 04_validation.R
                         └─ 05_sensitivity.R
                                └─ 06_publication_figures.R

07a_symptom_associations.R          (independent; needs CSV only)
    └─ 07b_symptom_noise_robustness.R   (needs mat from 07a)

08a_protein_symptom_screen.R        (independent; needs CSV only)
    └─ 08b_protein_independence.R   (needs objects from 08a)
```

`diagnostics.R` is the original monolithic script retained for full traceability.

---

## Dependencies

```r
# CRAN
install.packages(c(
  "dplyr", "tidyr", "ggplot2", "pROC",
  "car", "logistf", "rms", "patchwork", "broom",
  "glmnet", "mltools"
))

# Bioconductor (used in 07a–08b)
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("FactoMineR", "mixOmics"))
```

R version: see session info in individual scripts. The diagnostic models (01–06) use CRAN packages only.

---

## Notes

- All protein concentrations are log-transformed before modelling (right-skewed ELISA distributions).
- The interaction model (NBL-1 × Siglec-9) is explored in `02_single_protein_models.R` but the **additive Firth model is the primary result** — it is more stable given the 26:131 class imbalance and EPV considerations.
- Time of sampling (T1 = within first 6 months, T2 = 6–18 months post-infection) is not used as a covariate in the diagnostic model because it is not known at the point of clinical testing. Its association with Serglycin is documented in `05_sensitivity.R` and `08b_protein_independence.R`.
- Siglec-9 concentrations in the BEYOND validation cohort are multiplied by 2 before applying the derivation model, correcting for a different quantification algorithm used by that laboratory.
