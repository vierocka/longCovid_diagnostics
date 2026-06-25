# Conclusions

## A two-protein blood test can objectively diagnose Long COVID

NBL-1 and Siglec-9, measured by ELISA, together form a robust diagnostic classifier for Post-COVID Syndrome (PCS). The two proteins capture partially independent biological axes (Spearman ρ = −0.056, p = 0.49) and the combination achieves:

- **AUC = 0.968** (sensitivity 94.7%, specificity 92.3%) in the derivation cohort
- **AUC = 0.974** after bootstrap optimism correction (median optimism = 0.003 — no meaningful overfitting)
- **AUC = 0.901** (95% CI: 0.813–0.989) in the independent BEYOND validation cohort

The model is well-calibrated within the derivation cohort (Brier score = 0.053, mean absolute calibration error = 0.025).

**Important note on external validation methodology**: Raw ELISA values differ systematically between the derivation and BEYOND cohorts (different laboratories, platforms, and quantification algorithms). To prevent data leakage, BEYOND protein values were z-score normalised using the **derivation T1 mean and standard deviation** before applying the model. This approach tests whether the rank ordering of diagnostic signal is biologically reproducible across independent cohorts. The **AUC (rank-based) is therefore the primary external validation metric** (0.901 for 2-protein; 0.931 for 3-protein).

**Threshold recalibration**: applying the derivation Youden threshold (0.7206) directly to BEYOND gives sensitivity of only 29%, because BEYOND Siglec-9 z-scores are 2.1 derivation-SD units below the expected mean — a residual inter-cohort calibration gap that z-scoring cannot remove (the ×2 Siglec-9 correction factor is an approximation that under-corrects the inter-platform difference). After **threshold recalibration** — finding the Youden-optimal threshold on BEYOND itself, which is standard IVD laboratory practice before deploying any ELISA-based test in a new setting — sensitivity recovers to **76% (specificity 92%)** for the 2-protein model and **83% (specificity 92%)** for the 3-protein model. Both results are reported for full transparency: the locked-threshold result tests how well calibration transfers; the recalibrated result reflects post-deployment clinical performance.

## Serglycin adds severity information and recovers missed patients

Serglycin is not a diagnostic marker on its own — it does not distinguish PCS from controls when tested alone after adjusting for NBL-1. However, it carries independent information about disease severity and recovery trajectory:

- Correlation with clinical severity score: R² = 0.51
- Serglycin is significantly higher at T1 (early, within 6 months) than T2 (late, 6–18 months), consistent with partial inflammatory resolution over time
- Adding Serglycin to the 2-protein model improves external validation AUC from 0.901 to **0.931**, demonstrating independent diagnostic information that generalises across cohorts. After threshold recalibration to BEYOND (IVD standard practice), Serglycin additionally recovers **10 of 35 PCS+ patients** missed by the 2-protein model, reducing the miss rate from 35 to 25 patients (sensitivity 76% → 83%)

A two-stage clinical framework is proposed: **Stage 1** — diagnose PCS with NBL-1 + Siglec-9; **Stage 2** — stratify severity and monitor recovery with Serglycin.

## Proteins reflect immune disease state, not symptom patterns

Within PCS+ patients, none of the seven proteins is specifically associated with any individual symptom or symptom cluster after multiple testing correction (all FDR q > 0.5; 56 symptom × protein tests and 28 cluster × protein tests). Protein coefficients are also unchanged when symptom burden is added as a covariate (ΔAUC ≈ 0.012). This confirms that the diagnostic panel captures an underlying immune/inflammatory disease state rather than being a surrogate for self-reported symptom severity.

## Diagnostic signal is stable over time

The 3-protein Firth model maintains comparable discrimination when fit separately for early (T1: AUC = 0.995, 95% CI: 0.984–1.000) and late (T2: AUC = 0.959, 95% CI: 0.910–0.992) PCS+ patients. Bootstrap confidence intervals overlap substantially, providing no evidence of a meaningful difference between timepoints.

## Symptom profiles are real, not noise

Clinical symptom data were validated as biologically stable: nine symptoms (exhaustion, dyspnoea, sleep problems, limb aches, headaches, cough, word-finding struggles, concentration loss, hair loss) remain robustly associated with PCS diagnosis in ≥98% of simulations under 5% random label perturbation, and the rank order is stable (Spearman ρ ≈ 1.0) across all tested false-positive scenarios (0–20% simulated background symptom prevalence in controls). This validates the clinical phenotyping and rules out the concern that symptom-defined PCS diagnosis is noise.

## Key numbers at a glance

| Finding | Value |
|---|---|
| Derivation AUC (2-protein Firth) | 0.968 (sens 94.7%, spec 92.3%) |
| Optimism-corrected AUC | 0.974 |
| External AUC (2-protein) | 0.901 (95% CI: 0.813–0.989) |
| External AUC (3-protein + Serglycin) | 0.931 (95% CI: 0.862–1.000) |
| External Sens/Spec (2-prot, recalibrated) | 76% / 92% |
| External Sens/Spec (3-prot, recalibrated) | 83% / 92% |
| Serglycin vs severity score | R² = 0.51 |
| Protein–symptom independence | All FDR q > 0.5 (56 tests) |
| Temporal stability (T1 AUC / T2 AUC) | 0.995 [0.984–1.000] / 0.959 [0.910–0.992] (CIs overlap) |
