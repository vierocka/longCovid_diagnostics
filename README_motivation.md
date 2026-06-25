# Analysis narrative — why each script exists

Post-COVID Syndrome (PCS) is diagnosed clinically, based on persistent symptoms 12+ weeks after infection. There is no objective blood test. This pipeline asks: **can a small plasma protein panel distinguish PCS patients from recovered individuals, and does it track disease severity?**

---

## Exploratory phase — what do the proteins look like and which are worth modelling?

### `01_QC_exploratory.R`
Before any modelling, we need to know whether the data is usable. This script loads the initial 7-protein ELISA dataset (240 patients), removes incomplete rows, and runs basic QC: log-scale boxplots and PCA across proteins and samples. Single-protein GLMs are run for each candidate, with FDR correction across seven tests.

**Why**: PCA reveals that NBL-1 and VSP29 dominate the first principal component. Single-protein results (LILRB2 not significant after FDR) narrow the candidate list before multivariate work begins.

---

### `02_single_protein_models.R`
With QC done, we test whether the proteins can work together. A 4-protein GLM (NBL-1, Serglycin, CD44, Siglec-9) is fit first to check multicollinearity. Then an initial 2-protein interaction GLM (NBL-1 × Siglec-9) is fit. Serglycin tertiles are used to construct a biological severity classification (BioPCS).

**Why**: CD44 and Serglycin drop out of the multivariate GLM — they are collinear with NBL-1. The 2-protein interaction GLM achieves AUC = 0.976 but has only 6.5 events per variable (EPV), making it statistically fragile. This motivates switching to Firth regression and the additive (not interaction) formulation. Serglycin is established here as a severity marker, not a diagnostic one.

---

## Main diagnostic model — Firth regression with bootstrap validation

### `03_multivariate_Firth.R`
Firth penalised logistic regression addresses near-complete separation in a 131 PCS+ vs 26 healthy control comparison. The additive model `PCS ~ log(NBL-1) + log(Siglec-9)` is chosen over the interaction model for EPV reasons (EPV = 13 vs 6.5). Internal validation uses bootstrap optimism correction (B = 500), and calibration is assessed via `rms`.

**Why**: Standard maximum-likelihood logistic regression produces inflated and unstable estimates when classes are nearly separable. Firth's method provides finite estimates with less bias. The bootstrap correction guards against overfit AUC (apparent = 0.968; corrected = 0.974 — minimal optimism). Decision boundary plots make the biological signal visible.

**On overdispersion**: overdispersion cannot arise in individual binary (Bernoulli) outcomes — each row is one patient with one 0/1 label, and the variance is fixed at μ(1 − μ) with no free dispersion parameter. Testing for overdispersion is not applicable here. The relevant concern is non-independence of repeated measures (43 patients at T1 and T2), which is addressed by Options A/B/C.

**On class imbalance (26 controls vs 131 PCS+)**: AUC is robust to class imbalance because it depends on rank order of predictions, not absolute probabilities. However, Firth's Jeffrey's-prior penalty biases predicted probabilities toward 0.5 rather than toward the true event rate; with a ~1:5 imbalance this calibration bias is measurable. The fix is FLIC (Firth's Logistic regression with Intercept Correction, available as `flic()` in the `logistf` package), which corrects only the intercept post-hoc while leaving predictor coefficients unchanged. FLIC comparison is included in `03b_model_robustness.R`. SMOTE and oversampling are not recommended: published research on clinical prediction models shows they worsen calibration without improving AUC (Dhiman et al. 2022, JAMIA).

**Why two proteins, not three**: NBL-1 and Siglec-9 are the primary diagnostic model (EPV = 13). Serglycin is a severity/recovery marker — it correlates with clinical score (R² ≈ 0.51) and declines from T1 to T2, but does not independently diagnose PCS in the derivation cohort. It improves external AUC from 0.901 to 0.931 in the BEYOND cohort, demonstrating independent cross-cohort diagnostic information. At the derivation-locked threshold, only 4 extreme Serglycin outliers (z > +2) are additionally recovered; AUC is the primary metric due to inter-cohort calibration differences. The 2-protein model is the primary diagnostic test; the 3-protein model is an extended test appropriate for patients presenting later in a post-COVID trajectory. Both are reported in scripts 04 and 06.

---

## Model robustness — how fragile or stable is the Firth model?

### `03b_model_robustness.R`
A model trained on 26 healthy controls vs 131 PCS+ patients with near-complete separation raises an immediate question: how much of the performance depends on the exact dataset, its imbalance, or the precise protein measurements? This script answers that question systematically.

**Replicate consistency**: the three patients measured in biological duplicate (a/b replicates) within T1 appear as paired points in log(NBL-1) × log(Siglec-9) space. The Euclidean distance of each replicate pair relative to within-group variance quantifies how much the model would change if one replicate were swapped for the other. If replicates cluster tightly, the proteins have low within-individual short-term variation and the model is not fragile to this source of noise.

**Decision boundary bootstrap**: resampling Option A 500 times and re-drawing the P = 0.5 decision boundary at each iteration produces a visual envelope. A narrow envelope means the boundary is stable; a wide one signals that the boundary position is heavily data-dependent. Coefficient scatter (b1 vs b2) reveals whether the model is fitting both proteins consistently or trading off between them in each resample.

**Noise injection**: ELISA measurements carry day-to-day imprecision (typically 5–10% CV). Injecting multiplicative Gaussian noise at 1%, 2%, 5%, and 10% CV before log-transformation and refitting the model tests whether the diagnostic signal survives typical assay variability. If AUC drops sharply at realistic noise levels, the protein panel would not be clinically deployable.

**Control sample size sensitivity**: with only 26 healthy controls enrolled, a fair question is whether the model is stable across possible enrolment outcomes. Drawing k = 5, 10, 15, 20, 25, 26 controls and refitting 300 times each quantifies the minimum negative group size required for a reliable model. Stability here is reassuring; strong dependence on k would motivate collecting more controls before deployment.

**Leave-one-out influence**: any individual observation that disproportionately shifts the AUC is a potential lever point — either a highly informative case or an outlier that happens to fall on the wrong side of the boundary. LOO ΔAUC flags these observations and the out-of-sample LOO prediction reveals whether they are correctly classified even when excluded from training.

**Residual diagnostics and least-squares connection**: logistic regression is solved via Iteratively Reweighted Least Squares (IRLS). At convergence the linearised outcome is z_i = η_i + (y_i − μ_i) / (μ_i(1−μ_i)) and the Pearson residual (y_i − μ_i) / √(μ_i(1−μ_i)) equals the weighted IRLS residual rescaled. This means ordinary least-squares diagnostics — leverage (hat values) from the weighted hat matrix, Cook's distance, working-response plots — remain interpretable for the Firth model. Separately, OLS residuals from `log(protein) ~ PCS` identify protein-space outliers regardless of label, revealing whether any patients have anomalous protein levels relative to the diagnosis group.

**Permutation surrogate test**: shuffling PCS labels 300 times and recording the resulting AUC distribution gives the null distribution achievable by chance with this dataset. An observed AUC far in the right tail (empirical p-value → 0) confirms the model captures real biological signal, not a statistical artefact of the class imbalance or Firth penalty.

**BEYOND cohort robustness**: the ×2 Siglec-9 correction factor for the BEYOND cohort is a practical working assumption, not a precisely measured constant. Sweeping the factor from 1.5 to 2.5 and recording the external AUC shows how sensitive validation performance is to this uncertainty. The 80%-subsampling analysis quantifies how stable the external AUC estimate itself is — important because the BEYOND cohort is not a purpose-designed validation sample and may have heterogeneous sub-populations.

---

## External validation — does the model generalise?

### `04_validation.R`
The derivation-trained model is applied to the BEYOND cohort (German government programme; real-world patients with comorbidities, N ≈ 155). Z-score normalisation parameters from the derivation cohort are applied to the validation cohort — no data leakage. A 3-protein model (adds log(Serglycin)) is also assessed. Siglec-9 concentrations in the BEYOND cohort are multiplied by 2 to correct for a different quantification algorithm.

**Why**: A model that validates only internally may be overfit. The external AUC of 0.901 (2-protein) and 0.931 (3-protein) confirms generalisation. AUC is the primary metric because inter-cohort calibration differences (different labs, reagent lots, algorithms) prevent the derivation threshold from applying directly to BEYOND; sensitivity at the locked threshold is ~29%. A recalibration step on a local reference sample would be required for clinical deployment.

---

## Sensitivity analyses — are the main results robust?

### `05_sensitivity.R`
Two alternative analyses test how sensitive the diagnostic framework is to modelling choices:
1. Severity-based PCS redefinition (Score ≥ 26.25 = PCS+): NBL-1 loses statistical significance when mild PCS+ patients are reclassified as controls.
2. Two-stage clinical model: Stage 1 = NBL-1 + Siglec-9 for diagnosis; Stage 2 = Serglycin for severity stratification among confirmed PCS+.
3. Merged cohort ROC (derivation + BEYOND combined).

**Why**: The severity-based redefinition result is important: it confirms that NBL-1 marks disease *presence* (not severity level). The two-stage model provides a clinically interpretable framework where Serglycin only acts after diagnosis is confirmed.

---

## Publication figures

### `06_publication_figures.R`
Assembles publication-quality figures from derivation and validation results: three-panel Serglycin recovery figure (patient groups, NBL-1 vs Siglec-9 scatter in validation, severity by group) and smoothed ROC curves for the 2-protein and 3-protein models. Three versions of the Serglycin panel are present (v1–v3) representing iterative layout revisions; v3 is the final.

**Why**: Separate from the analysis scripts so that figure aesthetics can be adjusted without touching statistical code. All figures saved to `figures/`.

---

## Symptom quality checks — are the symptoms real and are the proteins independent of them?

These four scripts are **independent of scripts 01–06** and need only `dataset_2Long4COVID.csv`.

### `07a_symptom_associations.R`
Tests whether the 16 self-reported symptoms are robustly associated with PCS diagnosis, severity score, and disease duration (time since infection). Univariate: Spearman ρ (symptom vs time), MCC + Fisher's exact (symptom vs PCS), t-test (symptom vs Score). BH/FDR correction. Because 43 patients were measured at both T1 and T2, two further analyses address non-independence: a mixed-effects logistic regression (`glmer` with patient random intercept) and a subsampling validation (500 iterations, one T1 or T2 row per paired patient per iteration).

**Why**: Before any downstream symptom-protein analysis, we must confirm symptoms are not noise. If symptoms were randomly distributed, any claim of protein independence would be trivially satisfied. Exhaustion (MCC ≈ 0.70), dyspnoea, sleep problems, limb aches, concentration loss, and headaches pass FDR correction. The mixed-effects model and subsampling confirm these associations are not inflated by repeated measures.

### `07b_symptom_noise_robustness.R`
Stress-tests the symptom associations: 500 simulations with 5% and 10% random label flipping (Firth PCS ~ symptom each time); false-positive control with injected background symptom prevalence in controls; LASSO bootstrap selection frequency; collinearity check (exhaustion ↔ sleep, Spearman ρ = 0.597 on full dataset including controls; within PCS+ ρ = 0.29 from 08a_; VIF < 2.2 within PCS+, up to 11.25 in full dataset due to controls being all-zero for all symptoms).

**Why**: Self-reported symptoms are noisy by nature. Showing that nine symptoms survive noise simulation in ≥98% of simulations and produce stable rank orders across scenarios adds credibility before they are used as covariates or reference variables.

### `08a_protein_symptom_screen.R`
Systematic GLM screen within PCS+ patients only: `symptom ~ biomarker_z + time + severity`, 7 proteins × 8 top symptoms = 56 tests with BH/FDR correction. Also a cluster-level analysis with 4 symptom clusters (28 tests, Firth regression).

**Why**: The key question for the diagnostic claim is whether proteins are proxies for symptom patterns. If NBL-1 simply tracked exhaustion, the panel would not be an independent biomarker. All q-values exceed 0.5 — proteins carry no symptom-specific signal.

### `08b_protein_independence.R`
Extends the independence argument: protein levels across symptom-burden tertiles (Kruskal-Wallis, FDR), protein levels across dominant symptom cluster, conditional AUC (adding symptom count to the 3-protein model changes AUC by only Δ ≈ 0.012), and temporal stability (T1 vs T2 Firth models, overlapping CIs).

**Why**: Multiple complementary analyses all pointing to the same conclusion (proteins are not symptom proxies, are temporally stable, and carry diagnostic signal independent of symptom burden) provide a robust negative control supporting the primary biomarker claim.

---

## Cohort-level comparisons — are the proteins consistent across populations and are they influenced by demographics?

These two scripts are **fully independent** and need only the two CSVs.

### `09_cohort_comparison.R`
Intra- and inter-cohort protein comparison. Within 2Long4COVID: paired Wilcoxon tests for T1 → T2 changes per protein (43 patient pairs). Between cohorts: raw OD boxplots and density plots comparing 2Long4COVID T1, T2, and BEYOND; z-scaled versions standardised to the T1 derivation mean and SD. Population-level Wilcoxon tests after z-scaling reveal residual inter-batch offsets. Siglec-9 in the BEYOND cohort uses the `Siglec-9_corrected` column (= raw × 2), already stored in `dataset_BEYONDcohort.csv`.

**Why**: A diagnostic model trained on one measurement batch and applied to another is only valid if the protein distributions are comparable (or if systematic offsets can be removed). Z-scaling to the T1 derivation mean/SD is the no-leakage approach: the same parameters are applied to T2 and to BEYOND. Residual significance after z-scaling points to non-linear or scale differences between batches that z-scoring cannot fully correct.

### `10_sex_age_protein.R`
Assesses whether protein concentrations co-vary with patient Sex and Age, independently of PCS diagnosis. Analyses: Spearman correlation with Age; Mann-Whitney U by Sex; linear interaction model `log(protein) ~ Age * Sex`; stratified analyses within PCS+ and controls separately; partial Spearman correlation with PCS diagnosis as covariate. Focus proteins: NBL-1, Serglycin, Siglec-9.

**Why**: If NBL-1 or Siglec-9 were strong proxies for Age or Sex, the diagnostic value of these proteins would be confounded — any cohort with a different age/sex profile would give a biased classifier. Confirming protein-demographic independence (or characterising any partial dependence) is essential for assessing the generalisability of the panel.
