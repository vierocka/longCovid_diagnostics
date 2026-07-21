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

## Note on this repository vs. the submitted manuscript

The statistical analysis in this repository reflects a **more recent, refined version** of the
diagnostic-model validation. The numbers reported throughout this repository are the correct,
current ones. Any discrepancies with the manuscript text are unintentional; this repository is
intentionally maintained as the newer version, reflecting updated package versions and analysis
refinements. Readers are welcome to contact me — earlier versions of this analysis are also
available as GitHub forks.

## Documentation map

| File | Contents |
|---|---|
| `AIM.txt` | One-paragraph statement of the project's aim, byproduct, and validation checks |
| `ELISA.txt` | Why raw ELISA OD values differ between the two cohorts and how normalisation/correction was done |
| `ROADMAP.md` | Script-by-script input/output reference, verified against the actual code (not just header comments) |
| `MOTIVATION.md` | Narrative — why each script exists and what it found, with numbers cross-checked against the code |
| `INPUT_DESCRIPTION.md` | Full column/range/NA reference for both CSV datasets |
| `VERSION.txt` | R and package versions used |
| `LIMITATIONS.txt`, `RESULTS.txt` | Study limitations and full script-by-script results dump |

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
| NBL-1 + Siglec-9 (Firth, external) | BEYOND cohort | 0.901 | — | — |
| NBL-1 + Siglec-9 + Serglycin (Firth, external) | BEYOND cohort | 0.931 | — | — |

- CD44 and Serglycin are collinear with NBL-1 and drop out of multivariate models.
- LILRB2 is not significant after FDR correction.
- The 3-protein model (adds Serglycin) improves external AUC from 0.901 to 0.931; at the derivation-locked threshold, Serglycin rescues 4 extreme outliers (Serglycin z > +2). AUC is the primary metric because inter-cohort calibration differences prevent the derivation threshold from applying directly to BEYOND.

---

## Data

**`datasets/` directory** (excluded from git — patient privacy)

| File | Rows × Cols | Description |
|---|---|---|
| `datasets/dataset_2Long4COVID.csv` | 246 × 29 | Derivation cohort. 7 ELISA proteins, PCS status, severity score, time group (T0 = controls, T1 = ≤6 months, T2 = 6–18 months), Age, Sex, 16 binary symptoms. 43 patients are paired (T1 + T2). |
| `datasets/dataset_BEYONDcohort.csv` | 199 × 10 | External BEYOND validation cohort (German government programme). 7 proteins, severity score, Age, Sex. No symptom data. Siglec-9_corrected column = Siglec-9 × 2 (quantification algorithm correction). |

> `longcovid_extended_table.csv` (formerly 246 × 27) is **obsolete** — its content is fully absorbed into `dataset_2Long4COVID.csv`. All scripts read the new file.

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
- Spearman ρ (symptom vs time), Matthews Correlation Coefficient + Fisher's exact test (symptom vs PCS), t-test (symptom vs severity score); BH/FDR correction
- Logistic regression: `symptom ~ diagnosis + severity` (all samples) and `symptom ~ time + severity` (PCS+ only)
- **Mixed-effects extension**: `glmer(symptom ~ diagnosis + severity + (1|patient))` — corrects for T1/T2 non-independence in 43 paired patients
- **Subsampling validation**: 500 iterations randomly keeping one T1 or T2 row per paired patient → p-value distribution shows robustness
- Key finding: exhaustion (MCC ≈ 0.70), dyspnoea, sleep problems, limb aches, concentration loss, and headaches pass FDR; associations confirmed in mixed-effects model and across subsamples

### `07b_symptom_noise_robustness.R`
Tests whether symptom–PCS associations survive measurement noise and relaxed assumptions about control symptom reporting.
- 500 simulations × 5% and 10% random symptom label flipping (Firth PCS ~ symptom); top symptoms remain significant in ≥98% of simulations
- False-positive control: 0–20% background symptom prevalence injected into controls; Spearman rank correlation of symptom scores across FP scenarios ≈ 1.0
- LASSO bootstrap selection frequency (n = 300 resamples): exhaustion, dyspnoea, sleep problems, limb aches, concentration loss, headaches, cough are the most consistently selected
- Collinearity: exhaustion ↔ sleep disturbance (Spearman ρ = 0.597 on full dataset; within PCS+ only ρ = 0.29 from 08a_); VIF < 2.2 within PCS+, up to 11.25 in full dataset (controls all-zero inflate VIF); treated as one cluster downstream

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

## Cohort comparisons and demographic confounders

### `09_cohort_comparison.R`
Intra- and inter-cohort protein comparison.
- Within 2Long4COVID: paired Wilcoxon (T1 vs T2) for each protein in the 43 paired patients
- Between cohorts: raw OD boxplots (2Long4COVID T1, T2, BEYOND) and density plots — visualises systematic inter-batch offsets
- Z-scaling to derivation T1 mean/SD: the same μ/σ is applied to T2 and to BEYOND (no data leakage); z-scaled boxplots show residual offset after correction
- Wilcoxon rank-sum tests on z-scores: residual inter-batch offset after z-scaling
- Siglec-9 in BEYOND uses `Siglec-9_corrected` (= Siglec-9 × 2, stored in CSV)

### `10_sex_age_protein.R`
Demographic confounders: do protein levels co-vary with patient Sex and Age?
- Spearman correlation: each protein vs Age (T1 PCS+), BH-corrected
- Mann-Whitney U: protein by Sex
- Linear interaction model: `log(protein) ~ Age * Sex`
- Stratified within PCS+ and controls separately (checks diagnosis confounding)
- Partial Spearman correlation: protein ~ Age controlling for PCS diagnosis
- Focus proteins: NBL-1, Serglycin, Siglec-9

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
- Firth penalised logistic regression on log(NBL-1) + log(Siglec-9) — additive model preferred because EPV = 13 vs 6.5 for the interaction formulation
- Bootstrap optimism correction (B = 500): apparent AUC = 0.968, optimism-corrected = 0.974; median optimism = 0.003
- Calibration via `rms`: slope corrected = 0.908, mean absolute error = 0.025, Brier score = 0.053
- Decision boundary plot in NBL-1 × Siglec-9 space with Firth probability contours
- **3-option repeated-measures analysis** (Options A/B/C): T1 + controls only; T1+T2 mixed-effects (glmmTMB); one-row-per-patient with T1 preferred — tests robustness across independence assumptions

### `03b_model_robustness.R`
Comprehensive stress-test of the Firth diagnostic model (Option A: T1 + controls only). Self-contained — reads CSVs directly. Eight analysis sections:
1. **Replicate consistency**: biological replicates 6820265a/b and 6841755a/b plotted in log(NBL-1) × log(Siglec-9) space; Euclidean distance vs within-group spread quantifies measurement stability
2. **Decision boundary bootstrap** (B = 500): resample Option A, refit Firth model, overlay 500 P = 0.5 boundary lines to show the envelope of boundary uncertainty; coefficient scatter b1 vs b2
3. **Noise injection** (0/1/2/5/10% CV): multiplicative Gaussian noise on raw protein values before log-transform; 500 fits per level; AUC and coefficients recorded — assesses ELISA day-to-day imprecision impact
4. **Control sample size sensitivity**: k = 5–26 controls drawn from the available 26, 300 subsamples each — quantifies how much the model depends on the number of negative examples enrolled
5. **Leave-one-out influence**: ΔAUC and out-of-sample LOO prediction per observation; identifies any single data point that disproportionately drives the result
6. **Residual diagnostics**: Pearson, deviance, and IRLS working-response residuals; leverage (hat values) and Cook's distance via approximate hat matrix; OLS residuals for log(NBL-1) ~ PCS and log(Siglec-9) ~ PCS as independent protein-space outlier detection
7. **Permutation surrogate test** (300 shuffles): null AUC distribution under random PCS label permutation; empirical p-value
8. **BEYOND cohort robustness**: Siglec-9 correction factor sweep (1.5–2.5) on AUC; 500 × 80% BEYOND subsampling to quantify uncertainty in the external AUC estimate

### `03bb_Mahalanobis_test.R`
Honest stress tests that close two gaps left open by `03b_model_robustness.R`. Must be run **after** `03b_model_robustness.R` (reuses `df_A`, `auc_A`, `n_A`, `b1`, `b2`, `tab` from its environment; not self-contained).
1. **Class separation (Mahalanobis distance)**: quantifies the class margin between controls and PCS+ at D = 2.48 SD (partial, not near-total, overlap; 7.7%/12.7% of controls/PCS+ misplaced at the discriminant midpoint). Expresses noise displacement on the same scale — even 10% CV assay noise moves points only ~25% of the margin — so the flat AUC curve in Section 3 of `03b` is explained geometrically, not proven independently robust.
2. **Honest noise injection**: repeats the Section 3 noise test but scores each refit model on the *noised* patients (not clean `df_A`) — the operationally relevant question. Median AUC degrades gracefully from 0.977 (0% CV) to 0.960 (10% CV, 95% CI 0.931–0.979), confirming real but bounded noise sensitivity.
3. **Permutation with selection inside the loop** (1000 shuffles): re-derives the 7→2 protein reduction under the null each iteration (re-run single-protein screen on shuffled labels, take top-2 by |z|, refit) to test whether choosing NBL-1 + Siglec-9 out of 7 candidates was outcome-blind. Null AUC median = 0.624, 95th pct = 0.701; observed AUC 0.977 never approached (p < 0.001).

### `04_validation.R`
External validation on the BEYOND cohort.
- Applies derivation Firth model after z-score normalisation using derivation cohort parameters
- 2-protein external AUC = 0.901 (95% CI: 0.813–0.989)
- 3-protein model (adds log(Serglycin)): external AUC = 0.931 (95% CI: 0.862–1.000)
- **Threshold recalibration**: the derivation Youden threshold (0.7206/0.7614) gives only 29%/24% sensitivity in BEYOND because BEYOND Siglec-9 z-scores are systematically 2.1 SD below derivation — an inter-cohort calibration gap that z-scoring cannot remove. After recalibrating the threshold to BEYOND (standard IVD lab practice): 2-protein sensitivity = 76%, specificity = 92%; 3-protein sensitivity = 83%, specificity = 92%; Serglycin recovers 10 of 35 additionally missed patients. Both locked and recalibrated results are reported for transparency (see script section "THRESHOLD RECALIBRATION")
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
| `03b_control_representativeness.{pdf,tiff}` | `03b_model_robustness.R` | Control convex hull in log-log space; PCS+ count inside hull; BEYOND Score=0 overlay |
| `03b_replicate_consistency.{pdf,tiff}` | `03b_model_robustness.R` | Replicate pairs (a/b) in log(NBL-1) × log(Siglec-9) space with decision boundary |
| `03b_boundary_bootstrap.{pdf,tiff}` | `03b_model_robustness.R` | 500-bootstrap boundary envelope + coefficient scatter (b1 vs b2) |
| `03b_noise_injection.{pdf,tiff}` | `03b_model_robustness.R` | AUC and coefficient distributions across 0–10% CV noise levels |
| `03b_control_sample_size.{pdf,tiff}` | `03b_model_robustness.R` | AUC vs number of controls included (5–26) over 300 subsamples |
| `03b_LOO_influence.{pdf,tiff}` | `03b_model_robustness.R` | LOO ΔAUC per observation in model space; full vs LOO probability scatter |
| `03b_residual_diagnostics.{pdf,tiff}` | `03b_model_robustness.R` | 6-panel: Pearson, deviance, working-response, leverage/Cook's, OLS residuals |
| `03b_permutation_surrogate.{pdf,tiff}` | `03b_model_robustness.R` | Null AUC distribution (300 label shuffles) vs observed AUC |
| `03b_BEYOND_robustness.{pdf,tiff}` | `03b_model_robustness.R` | Siglec-9 correction factor sweep (1.5–2.5) + BEYOND 80%-subsample AUC distribution |
| `03b_class_separation_mahalanobis.{pdf,tiff}` | `03bb_Mahalanobis_test.R` | LDA-axis discriminant density plot; Mahalanobis D and midpoint overlap annotated |
| `03b_honest_stress.{pdf,tiff}` | `03bb_Mahalanobis_test.R` | 2-panel: AUC scored on noised data (A) + selection-inside permutation null vs observed AUC (B) |
| `ROC_smoothed_with_averages.{tiff,pdf}` | `04_validation.R` | Smoothed ROC — derivation, validation, and average curves |
| `ROC_merged_cohort_Firth.{tiff,pdf}` | `05_sensitivity.R` | Smoothed ROC — derivation + BEYOND merged cohort |
| `ROC_3protein_smoothed.{tiff,pdf}` | `06_publication_figures.R` | Smoothed ROC — 3-protein model |
| `ROC_2protein_smoothed.{tiff,pdf}` | `06_publication_figures.R` | Smoothed ROC — 2-protein model |
| `Serglycin_recovery_figure.{tiff,pdf}` | `06_publication_figures.R` | 3-panel Serglycin recovery figure (v1) |
| `Serglycin_recovery_figure_v2.{tiff,pdf}` | `06_publication_figures.R` | 3-panel Serglycin recovery figure (v2 — revised layout) |
| `Serglycin_recovery_figure_v3.{tiff,pdf}` | `06_publication_figures.R` | 3-panel Serglycin recovery figure (v3 — final) |
| `FDR_heatmap_symptoms_proteins.{png,pdf}` | `08a_protein_symptom_screen.R` | 7 × 8 FDR heatmap — all q > 0.5 |
| `symptom_diagnosis_OR_GLM_vs_GLMER.{pdf,tiff}` | `07a_symptom_associations.R` | GLM vs GLMER symptom ORs — side-by-side |
| `symptom_subsampling_pval_distribution.{pdf,tiff}` | `07a_symptom_associations.R` | p-value histograms across 500 independent subsamples |
| `T1_vs_T2_paired_change.{pdf,tiff}` | `09_cohort_comparison.R` | Within-patient T1→T2 protein trajectories (43 pairs) |
| `cohort_raw_OD_boxplots.{pdf,tiff}` | `09_cohort_comparison.R` | Raw protein OD distributions across three cohort groups |
| `cohort_zscaled_boxplots.{pdf,tiff}` | `09_cohort_comparison.R` | Z-scaled protein distributions (T1 reference) |
| `cohort_OD_range_overlap.{pdf,tiff}` | `09_cohort_comparison.R` | Density overlap before and after z-scaling |
| `protein_vs_age_scatter.{pdf,tiff}` | `10_sex_age_protein.R` | Protein vs patient Age scatter (T1) |
| `protein_vs_sex_boxplot.{pdf,tiff}` | `10_sex_age_protein.R` | Protein by Sex (violin + box, T1) |
| `protein_sex_age_interaction.{pdf,tiff}` | `10_sex_age_protein.R` | Sex × Age interaction for NBL-1, Serglycin, Siglec-9 |

---

## Roadmap

Scripts are numbered in recommended execution order. Scripts 01–06 cover the diagnostic modelling pipeline (sequential dependencies). Scripts 07a–10 are independent of 01–06 and need only the CSV files.

```
01_QC_exploratory.R
    └─ 02_single_protein_models.R
           └─ 03_multivariate_Firth.R
                  ├─ 03b_model_robustness.R  (self-contained; stress-tests Option A model)
                  │      └─ 03bb_Mahalanobis_test.R  (needs df_A, auc_A, n_A, b1, b2, tab from 03b)
                  └─ 04_validation.R
                         └─ 05_sensitivity.R
                                └─ 06_publication_figures.R

07a_symptom_associations.R          (independent; needs dataset_2Long4COVID.csv)
    └─ 07b_symptom_noise_robustness.R   (needs mat from 07a)

08a_protein_symptom_screen.R        (independent; needs dataset_2Long4COVID.csv)
    └─ 08b_protein_independence.R   (needs objects from 08a)

09_cohort_comparison.R              (independent; needs both CSVs)
10_sex_age_protein.R                (independent; needs dataset_2Long4COVID.csv)
```

---

## Dependencies

```r
# CRAN
install.packages(c(
  "dplyr", "tidyr", "ggplot2", "pROC",
  "car", "logistf", "rms", "patchwork", "broom",
  "glmnet", "mltools",
  "lme4",      # mixed-effects models (07a, 03 Option B via glmmTMB)
  "glmmTMB",   # mixed-effects logistic regression (03 Option B)
  "ppcor"      # partial correlations (10)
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
- Siglec-9 concentrations in the BEYOND validation cohort are multiplied by 2 before applying the derivation model, correcting for a different quantification algorithm. The corrected value is stored permanently as `Siglec-9_corrected` in `dataset_BEYONDcohort.csv`.
- **Z-scaling**: to compare protein levels across cohorts and timepoints without data leakage, all values are standardised to z = (x − μ_T1) / σ_T1, where μ and σ are the derivation cohort T1 (PCSinTime == 1) mean and standard deviation. The same parameters are applied to T2 and to the BEYOND cohort (see `09_cohort_comparison.R`).
- The repeated-measures structure (43 patients at both T1 and T2) is addressed in `03_multivariate_Firth.R` (3 model options including mixed-effects) and in `07a_symptom_associations.R` (mixed-effects + subsampling).
