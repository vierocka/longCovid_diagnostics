# Analysis narrative — why each script exists

Post-COVID Syndrome (PCS) is diagnosed clinically, based on persistent symptoms 12+ weeks after infection. There is no objective blood test. This pipeline asks: **can a small plasma protein panel distinguish PCS patients from recovered individuals, and does it track disease severity?** See `AIM.txt` for the one-paragraph statement of aim, byproduct, and validation checks.

> Numbers in this file were cross-checked against the actual code output (not just script header comments) and against the corresponding manuscript text. Where an older version of this file disagreed with what the code computes, the code/manuscript value is used here and the old figure is noted. See `ROADMAP.md` for script-by-script input/output detail and for code-level issues (broken dependencies, commented-out figure exports) that are out of scope for this narrative file.

---

## Candidate protein selection

Candidate proteins were selected *a priori* from previous proteomic analyses based on biological plausibility, complementary biological function, low pairwise correlation, and minimal collinearity — not by automated feature screening. This hypothesis-driven strategy limited the candidate panel to seven proteins (VSP29, CCL7, NBL-1, Serglycin, CD44, Siglec-9, LILRB2) and reduced the risk of overfitting associated with repeated variable selection.

Initial multivariable modelling (`02_single_protein_models.R`) showed that CD44 and Serglycin no longer remained independently associated with PCS after adjustment for NBL-1, whereas Siglec-9 retained an independent association. Pairwise correlation between the two final diagnostic proteins is negligible (Spearman's ρ = −0.056, p = 0.488), supporting their complementary contribution to the final model.

---

## Exploratory phase — what do the proteins look like and which are worth modelling?

### `01_QC_exploratory.R`
Before any modelling, we need to know whether the data is usable. This script loads the initial 7-protein ELISA dataset (246 patients), removes incomplete rows, and runs basic QC: log-scale boxplots and PCA across proteins and samples. Single-protein GLMs are run for each candidate, with FDR correction across seven tests.

**Why**: PCA reveals that NBL-1 and VSP29 dominate the first principal component. Single-protein results (LILRB2 not significant after FDR) narrow the candidate list before multivariate work begins.

---

### `02_single_protein_models.R`
With QC done, we test whether the proteins can work together. A 4-protein GLM (NBL-1, Serglycin, CD44, Siglec-9) is fit first to check multicollinearity. Then an initial 2-protein interaction GLM (NBL-1 × Siglec-9) is fit. Serglycin tertiles are used to construct a biological severity classification (BioPCS).

**Why**: CD44 and Serglycin drop out of the multivariate GLM — they are collinear with NBL-1. The 2-protein interaction GLM achieves AUC = 0.976 but has only 6.5 events per variable (EPV), making it statistically fragile. This motivates switching to Firth regression and the additive (not interaction) formulation. Serglycin is established here as a severity marker, not a diagnostic one.

---

## Main diagnostic model — Firth regression with bootstrap validation

### `03_multivariate_Firth.R`
Firth penalised logistic regression addresses near-complete separation in a 131 PCS+ vs 26 healthy control comparison. The additive model `PCS ~ log(NBL-1) + log(Siglec-9)` is chosen over the interaction model for EPV reasons (additive EPV = 26/3 ≈ 8.7 vs interaction EPV = 26/4 = 6.5, both counting the intercept as a parameter). Internal validation uses bootstrap optimism correction (B = 500), and calibration is assessed via `rms`.

**Model performance** (matches the values printed by the code and reported in the manuscript): apparent AUC = 0.968 (95% CI 0.940–0.996, DeLong); bootstrap optimism is negligible (mean optimism = −0.0005), giving an optimism-corrected AUC of 0.9676. Calibration remains excellent after correction: slope = 0.98, Brier score = 0.057, mean absolute error = 0.023. Permutation testing confirms discrimination substantially exceeds chance (empirical p < 0.0033). Leave-one-out analysis shows no single patient materially drives performance (maximum ΔAUC = 0.0097). The model stays robust to simulated ELISA measurement noise (median AUC reduction of only 0.0007 after injecting up to 10% CV noise, scored on the *original* clean patients — see `03bb_Mahalanobis_test.R` below for the complementary "honest" version of this test) and to reducing the number of controls from 26 down to 5.

**Why**: Standard maximum-likelihood logistic regression produces inflated and unstable estimates when classes are nearly separable. Firth's method provides finite estimates with less bias. Decision boundary plots make the biological signal visible.

**On overdispersion**: overdispersion cannot arise in individual binary (Bernoulli) outcomes — each row is one patient with one 0/1 label, and the variance is fixed at μ(1 − μ) with no free dispersion parameter. Testing for overdispersion is not applicable here. The relevant concern is non-independence of repeated measures (46 patients with both T1 and T2 samples — see `INPUT_DESCRIPTION.md`), which is addressed by Options A/B/C.

**On class imbalance (26 controls vs 131 PCS+)**: AUC is robust to class imbalance because it depends on rank order of predictions, not absolute probabilities. However, Firth's Jeffrey's-prior penalty biases predicted probabilities toward 0.5 rather than toward the true event rate; with a ~1:5 imbalance this calibration bias is measurable (Puhr et al. 2017, *Stat Med* 36:2302–2317). The fix is FLIC (Firth's Logistic regression with Intercept Correction, available as `flic()` in the `logistf` package), which corrects only the intercept post-hoc while leaving predictor coefficients unchanged. FLIC comparison is included in `03b_model_robustness.R`. SMOTE and oversampling are not recommended: published research on clinical prediction models shows they worsen calibration without improving AUC (Dhiman et al. 2022, *JAMIA* 29:1525–1534).

**Why two proteins, not three**: NBL-1 and Siglec-9 are the primary diagnostic model. Serglycin is a severity/recovery marker — it correlates with clinical score (Spearman's ρ = 0.603; linear model R² = 0.466) and declines from T1 to T2, but does not independently diagnose PCS in the derivation cohort. Serglycin alone has derivation AUC = 0.894 and validation AUC = 0.927 — good standalone discrimination — but its main value is complementary: it improves external AUC from 0.901 to 0.931 in the BEYOND cohort. At the derivation-locked threshold, Serglycin correctly reclassifies 10 additional PCS+ patients after threshold recalibration. AUC is the primary reported metric because inter-cohort calibration differences prevent the derivation threshold from applying directly to BEYOND. The 2-protein model is the primary diagnostic test; the 3-protein model is an extended test appropriate for patients presenting later in a post-COVID trajectory, and for severity stratification. Both are reported in scripts 04 and 06.

**Open question in this script**: `03_multivariate_Firth.R` contains two statements that disagree about whether the full-sample `df` (N = 157) or the Option A subset `df_A` (N = 105, T1 + controls) is what feeds scripts 04–06. See `ROADMAP.md` for exact line references — this is a code issue, not resolved by this documentation pass.

---

## Model robustness — how fragile or stable is the Firth model?

### `03b_model_robustness.R`
A model trained on 26 healthy controls vs 131 PCS+ patients with near-complete separation raises an immediate question: how much of the performance depends on the exact dataset, its imbalance, or the precise protein measurements? This script answers that question systematically.

**Replicate consistency**: the two patients measured in biological duplicate (a/b replicates) *within T1* appear as paired points in log(NBL-1) × log(Siglec-9) space. (A third replicate pair exists in the full dataset, `7024382a/b`, but it is a T2 pair and falls outside this T1-only Option A analysis — see `INPUT_DESCRIPTION.md`.) The Euclidean distance of each replicate pair relative to within-group variance quantifies how much the model would change if one replicate were swapped for the other. If replicates cluster tightly, the proteins have low within-individual short-term variation and the model is not fragile to this source of noise.

**Decision boundary bootstrap**: resampling Option A 500 times and re-drawing the P = 0.5 decision boundary at each iteration produces a visual envelope. A narrow envelope means the boundary is stable; a wide one signals that the boundary position is heavily data-dependent. Coefficient scatter (b1 vs b2) reveals whether the model is fitting both proteins consistently or trading off between them in each resample.

**Noise injection**: ELISA measurements carry day-to-day imprecision (typically 5–10% CV). Injecting multiplicative Gaussian noise at 1%, 2%, 5%, and 10% CV before log-transformation and refitting the model tests whether the diagnostic signal survives typical assay variability. If AUC drops sharply at realistic noise levels, the protein panel would not be clinically deployable. (This version of the test scores the refit model on the original, noise-free patients — see `03bb_Mahalanobis_test.R` for the "honest" version scored on the noised patients themselves.)

**Control sample size sensitivity**: with only 26 healthy controls enrolled, a fair question is whether the model is stable across possible enrolment outcomes. Drawing k = 5, 10, 15, 20, 25, 26 controls and refitting 300 times each quantifies the minimum negative group size required for a reliable model. Stability here is reassuring; strong dependence on k would motivate collecting more controls before deployment.

**Leave-one-out influence**: any individual observation that disproportionately shifts the AUC is a potential lever point — either a highly informative case or an outlier that happens to fall on the wrong side of the boundary. LOO ΔAUC flags these observations and the out-of-sample LOO prediction reveals whether they are correctly classified even when excluded from training.

**Residual diagnostics and least-squares connection**: logistic regression is solved via Iteratively Reweighted Least Squares (IRLS). At convergence the linearised outcome is z_i = η_i + (y_i − μ_i) / (μ_i(1−μ_i)) and the Pearson residual (y_i − μ_i) / √(μ_i(1−μ_i)) equals the weighted IRLS residual rescaled. This means ordinary least-squares diagnostics — leverage (hat values) from the weighted hat matrix, Cook's distance, working-response plots — remain interpretable for the Firth model (see Hilbe 2013 on overdispersion in binary logistic models, cited in the script, for the related overdispersion argument above). Separately, OLS residuals from `log(protein) ~ PCS` identify protein-space outliers regardless of label, revealing whether any patients have anomalous protein levels relative to the diagnosis group.

**Permutation surrogate test**: shuffling PCS labels 300 times and recording the resulting AUC distribution gives the null distribution achievable by chance with this dataset. An observed AUC far in the right tail (empirical p-value → 0) confirms the model captures real biological signal, not a statistical artefact of the class imbalance or Firth penalty.

**BEYOND cohort robustness**: the ×2 Siglec-9 correction factor for the BEYOND cohort is a practical working assumption, not a precisely measured constant — see `ELISA.txt` for why this correction is needed. Sweeping the factor from 1.5 to 2.5 and recording the external AUC shows how sensitive validation performance is to this uncertainty. The 80%-subsampling analysis quantifies how stable the external AUC estimate itself is — important because the BEYOND cohort is not a purpose-designed validation sample and may have heterogeneous sub-populations.

### `03bb_Mahalanobis_test.R`
The noise injection result in `03b_model_robustness.R` (AUC essentially flat from 0% to 10% CV, median reduction only 0.0007) is scored on *noise-free* data — noise perturbs the refitted coefficients, but the points being classified are always clean. With near-complete class separation, a wobbled boundary can easily still rank clean points identically, so a flat curve there does not by itself prove the model is robust to noisy patients; it could just as easily mean the test wasn't stressful enough. This script closes that gap with three checks that stand on their own without needing the objects most other 03b figures use.

**Class separation (Mahalanobis distance)**: computes the multivariate distance between control and PCS+ centroids (pooled within-class covariance) and projects onto the Fisher/LDA discriminant axis to get a directly interpretable overlap percentage. D = 2.48 SD indicates real but partial separation (7.7% of controls and 12.7% of PCS+ are misplaced at the discriminant midpoint) — not the near-total separation (D > 3) that would make any noise-robustness result a geometric certainty. Expressing the per-CV noise displacement on the same log-unit scale (10% CV ≈ 25% of the margin) shows *why* the flat curve in Section 3 of `03b` is expected, turning an assumption into a measured quantity.

**Honest noise injection**: re-runs the noise simulation but evaluates each refit model on the noised patients themselves, not on `df_A`. This is the operationally correct question — "if every future patient is measured with p% assay noise, how well does the model classify them?" — and it is where real degradation should show up if the model is fragile. AUC does decline (0.977 → 0.960 median at 10% CV, 95% CI down to 0.931), gracefully and boundedly, which is the honest counterpart to the flat Section 3 result and should be reported alongside it rather than the flat curve alone.

**Permutation with selection inside the loop**: the Section 7 permutation in `03b` always refits the same fixed 2 proteins under shuffled labels, so it cannot rule out that choosing NBL-1 + Siglec-9 out of 7 candidates was itself informed by the outcome (selection bias / "double dipping"). Re-deriving the single-protein screen and top-2 selection under the null on every one of 1000 shuffles puts any selection-driven optimism into the null distribution. The observed AUC (0.977) still sits far outside that null (median 0.624, 95th pct 0.701, p < 0.001), so the 7→2 reduction is outcome-blind.

---

## External validation — does the model generalise?

### `04_validation.R`
The derivation-trained model is applied to the BEYOND cohort — an independent German government programme cohort analysed in a separate laboratory, with real-world patients with comorbidities. The 2-protein-model analysis subset is N ≈ 159 (the raw CSV has 199 rows; some are dropped for missing protein values — see `INPUT_DESCRIPTION.md`). Z-score normalisation parameters from the derivation cohort are applied to the validation cohort — no data leakage. A 3-protein model (adds log(Serglycin)) is also assessed. Siglec-9 concentrations in the BEYOND cohort are multiplied by 2 to correct for a different quantification algorithm — see `ELISA.txt`.

**Why**: A model that validates only internally may be overfit. Because ELISA measurements differed systematically between the two laboratories, transportability was evaluated using derivation-based z-score normalisation together with both a derivation-locked and a recalibrated decision threshold. The external AUC of 0.901 (95% CI 0.813–0.989, 2-protein) and 0.931 (95% CI 0.862–1.000, 3-protein) confirms generalisation — the diagnostic information is preserved despite the shift in absolute signal intensity. AUC is the primary metric because inter-cohort calibration differences (different labs, reagent lots, algorithms) prevent the derivation threshold from applying directly to BEYOND; sensitivity at the locked threshold is ~29% (2-protein) / ~24% (3-protein). After recalibrating the threshold to BEYOND (standard IVD lab practice): 2-protein sensitivity = 76%, specificity = 92%; 3-protein sensitivity = 83%, specificity = 92%. A recalibration step on a local reference sample would be required for clinical deployment.

**Note**: the "merged cohort" analysis (derivation + BEYOND combined) described in some older documentation as part of this script is actually implemented entirely in `05_sensitivity.R` — see `ROADMAP.md`.

---

## Sensitivity analyses — are the main results robust?

### `05_sensitivity.R`
Three analyses test how sensitive the diagnostic framework is to modelling choices:
1. Severity-based PCS redefinition (Score ≥ 26.25 = PCS+): NBL-1 loses statistical significance when mild PCS+ patients are reclassified as controls.
2. Two-stage clinical model: Stage 1 = NBL-1 + Siglec-9 for diagnosis; Stage 2 = Serglycin for severity stratification among confirmed PCS+.
3. Merged cohort ROC (derivation + BEYOND combined) — this is the script that actually produces `figures/ROC_merged_cohort_Firth.{tiff,pdf}`.

**Why**: The severity-based redefinition result is important: it confirms that NBL-1 marks disease *presence* (not severity level). The two-stage model provides a clinically interpretable framework where Serglycin only acts after diagnosis is confirmed.

---

## Publication figures

### `06_publication_figures.R`
Assembles publication-quality figures from derivation and validation results: three-panel Serglycin recovery figure (patient groups, NBL-1 vs Siglec-9 scatter in validation, severity by group) and smoothed ROC curves for the 2-protein and 3-protein models. Three versions of the Serglycin panel are present (v1–v3) representing iterative layout revisions; v3 is the final.

**Why**: Separate from the analysis scripts so that figure aesthetics can be adjusted without touching statistical code. All figures saved to `figures/`.

**Currently broken**: this script references an object, `cut3_valid`, that is never created by `04_` or `05_` — see `ROADMAP.md`. Running it end-to-end as currently written will error out; treat the figures under `figures/` attributed to this script as outputs of a previous, working version of the code, not something the current script will reproduce until that reference is fixed.

---

## Symptom quality checks — are the symptoms real and are the proteins independent of them?

These four scripts are **independent of scripts 01–06** and need only `dataset_2Long4COVID.csv`.

### `07a_symptom_associations.R`
Tests whether the 16 self-reported symptoms are robustly associated with PCS diagnosis, severity score, and disease duration (time since infection). Univariate: Spearman ρ (symptom vs time), MCC + Fisher's exact (symptom vs PCS), t-test (symptom vs Score). BH/FDR correction. Because 46 patients were measured at both T1 and T2, two further analyses address non-independence: a mixed-effects logistic regression (`glmer` with patient random intercept) and a subsampling validation (500 iterations, one T1 or T2 row per paired patient per iteration).

**Why**: Before any downstream symptom-protein analysis, we must confirm symptoms are not noise. If symptoms were randomly distributed, any claim of protein independence would be trivially satisfied. Exhaustion (MCC ≈ 0.70), dyspnoea, sleep problems, limb aches (MCC ≈ 0.35), concentration loss, and headaches pass FDR correction. The mixed-effects model and subsampling confirm these associations are not inflated by repeated measures.

### `07b_symptom_noise_robustness.R`
Stress-tests the symptom associations: 500 simulations with 5% and 10% random label flipping (Firth PCS ~ symptom each time); false-positive control with injected background symptom prevalence in controls (0–20%); LASSO bootstrap selection frequency (n = 300); collinearity check (exhaustion ↔ sleep, Spearman ρ = 0.597 on full dataset including controls; within PCS+ ρ = 0.29 from 08a_; VIF < 2.2 within PCS+, up to 11.25 in full dataset due to controls being all-zero for all symptoms).

**Why**: Self-reported symptoms are noisy by nature. Symptom associations were evaluated with univariate Firth logistic regression and BH/FDR correction, followed by LASSO feature selection, simulated symptom misclassification (5–10%), and increased background symptom prevalence in controls (0–20%). Under the most stringent simulation, the number of FDR-significant symptoms decreased (from 13 at baseline to 7), but symptom *rankings* remained essentially unchanged (Spearman's ρ = 1.00 for AUC and odds-ratio rankings; ρ ≥ 0.997 for MCC rankings) — the identity of the top symptoms is stable even when the exact significance cutoff is not. Collinearity among the highest-ranked symptoms was modest within the PCS+ cohort, so it does not materially affect the interpretation of individual symptom-level associations.

### `08a_protein_symptom_screen.R`
Systematic GLM screen within PCS+ patients only: `symptom ~ biomarker_z + time + severity`, 7 proteins × 8 top symptoms = 56 tests with BH/FDR correction. Also a cluster-level analysis with 4 symptom clusters (28 tests, Firth regression).

**Why**: The key question for the diagnostic claim is whether proteins are proxies for symptom patterns. If NBL-1 simply tracked exhaustion, the panel would not be an independent biomarker. All q-values exceed 0.5 — proteins carry no symptom-specific signal.

### `08b_protein_independence.R`
Extends the independence argument: protein levels across symptom-burden tertiles (Kruskal-Wallis, FDR), protein levels across dominant symptom cluster, conditional AUC (adding symptom count to the **2-protein** model changes AUC by Δ ≈ 0.012, from 0.9671 to 0.9791; the 3-protein model's equivalent delta is smaller, Δ ≈ 0.0041, from 0.9759 to 0.9800), and temporal stability (T1 vs T2 Firth models, overlapping CIs).

**Why**: Multiple complementary analyses all pointing to the same conclusion (proteins are not symptom proxies, are temporally stable, and carry diagnostic signal independent of symptom burden) provide a robust negative control supporting the primary biomarker claim.

---

## Cohort-level comparisons — are the proteins consistent across populations and are they influenced by demographics?

These three scripts are **fully independent** and need only the two CSVs.

### `09_cohort_comparison.R`
Intra- and inter-cohort protein comparison. Within 2Long4COVID: paired Wilcoxon tests for T1 → T2 changes per protein (46 patient pairs — see `INPUT_DESCRIPTION.md`). Between cohorts: raw OD boxplots and density plots comparing 2Long4COVID T1, T2, and BEYOND; z-scaled versions standardised using parameters computed from the full derivation cohort. Population-level Wilcoxon tests after z-scaling reveal residual inter-batch offsets. Siglec-9 in the BEYOND cohort uses the `Siglec-9_corrected` column (= raw × 2), already stored in `dataset_BEYONDcohort.csv`. See `ELISA.txt` for the full explanation of why raw OD ranges differ between cohorts and how the correction was derived.

**Why**: A diagnostic model trained on one measurement batch and applied to another is only valid if the protein distributions are comparable (or if systematic offsets can be removed). Residual significance after z-scaling points to non-linear or scale differences between batches that z-scoring cannot fully correct — `09b_batch_vs_biology.R` (below) formally tests whether that residual offset is technical or biological in origin.

### `09b_batch_vs_biology.R`
A follow-on to `09_cohort_comparison.R` (must be run in the same session, immediately after it): tests directly whether the inter-cohort protein-level shift seen in `09_` is a technical (batch/assay) effect or a real biological difference between cohorts. Uses standardized per-protein shift magnitude, Q-Q slope comparison, a positive-control test on proteins *not* associated with PCS (if these "inert" proteins also shift between cohorts, that points to a technical rather than disease-related cause), and the residual Siglec-9 offset after z-scoring. See `ELISA.txt`.

### `10_sex_age_protein.R`
Assesses whether protein concentrations co-vary with patient Sex and Age, independently of PCS diagnosis. Analyses: Spearman correlation with Age (T1 only); Mann-Whitney U by Sex (T1 only); linear interaction model `log(protein) ~ Age * Sex` (T1 only); a partial Spearman correlation of protein with Age, controlling for sampling time (`PCSinTime`) — controlling for PCS diagnosis itself is not possible here, since healthy controls have no Age/Sex data recorded, so after complete-case filtering PCS status is constant. Focus proteins: NBL-1, Serglycin, Siglec-9.

**Why**: Potential demographic and clinical confounding was evaluated explicitly. If NBL-1 or Siglec-9 were strong proxies for Age or Sex, the diagnostic value of these proteins would be confounded — any cohort with a different age/sex profile would give a biased classifier. No evidence of clinically relevant confounding by age or sex was observed, supporting the generalisability of the panel across age and sex profiles.
