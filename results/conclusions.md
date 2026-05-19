# Conclusions

## A two-protein blood test can objectively diagnose Long COVID

NBL-1 and Siglec-9, measured by ELISA, together form a robust diagnostic classifier for Post-COVID Syndrome (PCS). The two proteins capture partially independent biological axes (Spearman ρ = −0.056, p = 0.49) and their combination achieves:

- **AUC = 0.968** (sensitivity 94.7%, specificity 92.3%) in the derivation cohort
- **AUC = 0.974** after bootstrap optimism correction (median optimism = 0.003 — no meaningful overfitting)
- **AUC = 0.888** (95% CI: 0.788–0.988) in the independent BEYOND validation cohort

The model is well-calibrated (Brier score = 0.053, mean absolute calibration error = 0.025).

## Serglycin adds severity information and recovers missed patients

Serglycin is not a diagnostic marker on its own — it does not distinguish PCS from controls when tested alone after adjusting for NBL-1. However, it carries independent information about disease severity and recovery trajectory:

- Correlation with clinical severity score: R² = 0.51
- Serglycin is significantly higher at T1 (early, within 6 months) than T2 (late, 6–18 months), consistent with partial inflammatory resolution over time
- Adding Serglycin to the 2-protein model improves external validation AUC from 0.888 to **0.923**, recovering most of the 33 PCS+ patients missed by the 2-protein model (patients with a recovery-consistent profile: low Siglec-9, high NBL-1)

A two-stage clinical framework is proposed: **Stage 1** — diagnose PCS with NBL-1 + Siglec-9; **Stage 2** — stratify severity and monitor recovery with Serglycin.

## Proteins reflect immune disease state, not symptom patterns

Within PCS+ patients, none of the seven proteins is specifically associated with any individual symptom or symptom cluster after multiple testing correction (all FDR q > 0.5; 56 symptom × protein tests and 28 cluster × protein tests). Protein coefficients are also unchanged when symptom burden is added as a covariate (ΔAUC ≈ 0.012). This confirms that the diagnostic panel captures an underlying immune/inflammatory disease state rather than being a surrogate for self-reported symptom severity.

## Diagnostic signal is stable over time

The 3-protein Firth model maintains comparable discrimination when fit separately for early (T1: AUC = 0.995, 95% CI: 0.984–1.000) and late (T2: AUC = 0.959, 95% CI: 0.911–0.992) PCS+ patients. Bootstrap confidence intervals overlap substantially, providing no evidence of a meaningful difference between timepoints.

## Symptom profiles are real, not noise

Clinical symptom data were validated as biologically stable: six symptoms (exhaustion, dyspnoea, sleep problems, limb aches, concentration loss, headaches) remain robustly associated with PCS diagnosis in ≥98% of simulations under 5% random label perturbation, and their rank order is stable (Spearman ρ ≈ 1.0) across all tested false-positive scenarios (0–20% simulated background symptom prevalence in controls). This validates the clinical phenotyping and rules out the concern that symptom-defined PCS diagnosis is noise.

## Key numbers at a glance

| Finding | Value |
|---|---|
| Derivation AUC (2-protein Firth) | 0.968 (sens 94.7%, spec 92.3%) |
| Optimism-corrected AUC | 0.974 |
| External AUC (2-protein) | 0.888 (95% CI: 0.788–0.988) |
| External AUC (3-protein + Serglycin) | 0.923 |
| Serglycin vs severity score | R² = 0.51 |
| Protein–symptom independence | All FDR q > 0.5 (56 tests) |
| Temporal stability (T1 vs T2 AUC) | 0.995 vs 0.959 (CIs overlap) |
