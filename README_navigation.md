# Script navigation — inputs, outputs, dependencies

## Execution order

```
01_QC_exploratory.R
    └─ 02_single_protein_models.R
           └─ 03_multivariate_Firth.R
                  ├─ 03b_model_robustness.R  (self-contained; reads CSVs directly)
                  └─ 04_validation.R
                         └─ 05_sensitivity.R
                                └─ 06_publication_figures.R

07a_symptom_associations.R          (independent; only needs dataset_2Long4COVID.csv)
    └─ 07b_symptom_noise_robustness.R

08a_protein_symptom_screen.R        (independent; only needs dataset_2Long4COVID.csv)
    └─ 08b_protein_independence.R

09_cohort_comparison.R              (independent; needs both CSVs)
10_sex_age_protein.R                (independent; needs dataset_2Long4COVID.csv)
```

Scripts 07a–10 do **not** depend on scripts 01–06. They can be run in a separate R session with only the CSV files.

---

## Script I/O table

| Script | Reads from disk | Key objects in → environment | Key objects produced | Figures saved |
|---|---|---|---|---|
| `01_QC_exploratory.R` | `datasets/dataset_2Long4COVID.csv` | — | `tab` (246×29), `mat`, `clearMat` | none (base R plots to screen) |
| `02_single_protein_models.R` | (none — uses `tab` from 01) | `tab` | `mod_diag`, BioPCS columns on `tab` | none |
| `03_multivariate_Firth.R` | `datasets/dataset_2Long4COVID.csv` (overwrites `tab`) | `tab` from 01 | `df` (complete cases), `fit_add`, `fit_z`, `bootstrap_auc_firth()`; Options A/B/C diagnostic frames | `figures/NBL1_Siglec9_Firth_additive.{tiff,pdf}` `figures/Firth_model_option_comparison_coefficients.{pdf}` `figures/Firth_model_option_comparison_bootstrap_AUC.{pdf}` |
| `03b_model_robustness.R` | `datasets/dataset_2Long4COVID.csv` `datasets/dataset_BEYONDcohort.csv` | — | `df_A`, `fit_A`, `flic_A`, `loo_res`, `resid_df`, `noise_df`, `ctrl_df`, `perm_clean`, `cf_df`, `bey_clean` | `figures/03b_control_representativeness.{pdf,tiff}` `figures/03b_replicate_consistency.{pdf,tiff}` `figures/03b_boundary_bootstrap.{pdf,tiff}` `figures/03b_noise_injection.{pdf,tiff}` `figures/03b_control_sample_size.{pdf,tiff}` `figures/03b_LOO_influence.{pdf,tiff}` `figures/03b_residual_diagnostics.{pdf,tiff}` `figures/03b_permutation_surrogate.{pdf,tiff}` `figures/03b_BEYOND_robustness.{pdf,tiff}` |
| `04_validation.R` | `datasets/dataset_BEYONDcohort.csv` | `df`, `fit_add`, `fit_z`, `bootstrap_auc_firth()` from 03 | `newMAT`, `newMAT3`, `df3`, `fit3_z`, `fit2_z_ref`, `smooth_interp()`, `fpr_grid` | `figures/ROC_smoothed_with_averages.{tiff,pdf}` |
| `05_sensitivity.R` | (none — uses objects from 04) | everything from 04 | severity-reclassified data frames, merged cohort objects | `figures/ROC_merged_cohort_Firth.{tiff,pdf}` |
| `06_publication_figures.R` | (none — uses objects from 04/05) | `df3`, `newMAT3`, `fit3_z`, `fit2_z_ref`, `smooth_interp()` | publication figures | `figures/ROC_3protein_smoothed.{tiff,pdf}` `figures/ROC_2protein_smoothed.{tiff,pdf}` `figures/Serglycin_recovery_figure.{tiff,pdf}` (v1) `figures/Serglycin_recovery_figure_v2.{tiff,pdf}` `figures/Serglycin_recovery_figure_v3.{tiff,pdf}` |
| `07a_symptom_associations.R` | `datasets/dataset_2Long4COVID.csv` | — | `mat`, `symptom_cols`, `Overview`, `Counts2x2`, `me_results`, `subsamp_results`, `subsamp_summary` | `figures/symptom_diagnosis_OR_GLM_vs_GLMER.{pdf,tiff}` `figures/symptom_subsampling_pval_distribution.{pdf,tiff}` |
| `07b_symptom_noise_robustness.R` | `datasets/dataset_2Long4COVID.csv` (reloads) | `mat`, `symptom_cols` from 07a | `results/symptom_drivers_noise05.tsv` `results/symptom_drivers_noise10.tsv` | none (ggplots to screen) |
| `08a_protein_symptom_screen.R` | `datasets/dataset_2Long4COVID.csv` | — | `df_pcs`, `biomarker_names`, `top8`, `key_proteins`, `clusters` `results/symptoms_proteins_statistics.csv` | `figures/FDR_heatmap_symptoms_proteins.{png,pdf}` |
| `08b_protein_independence.R` | (none — uses objects from 08a) | `mat`, `df_pcs`, `biomarker_names`, `top8`, `key_proteins`, `clusters` from 08a | temporal stability results | `figures/boxplot_proteins_by_symptom_burden.{png,pdf}` `figures/boxplot_proteins_by_dominant_cluster.{png,pdf}` `figures/protein_homogeneity_combined.{png,pdf}` `figures/ROC_temporal_stability_T1_vs_T2_v2.pdf` `figures/coefficient_stability_T1_vs_T2.{png,pdf}` `figures/temporal_stability_combined.{png,pdf}` |
| `09_cohort_comparison.R` | `datasets/dataset_2Long4COVID.csv` `datasets/dataset_BEYONDcohort.csv` | — | `paired_test_df`, `cross_cohort_df`, `z_params`, `lc_z`, `bey_z` | `figures/T1_vs_T2_paired_change.{pdf,tiff}` `figures/cohort_raw_OD_boxplots.{pdf,tiff}` `figures/cohort_zscaled_boxplots.{pdf,tiff}` `figures/cohort_OD_range_overlap.{pdf,tiff}` |
| `10_sex_age_protein.R` | `datasets/dataset_2Long4COVID.csv` | — | `age_cor_df`, `sex_test_df`, `interact_df` | `figures/protein_vs_age_scatter.{pdf,tiff}` `figures/protein_vs_sex_boxplot.{pdf,tiff}` `figures/protein_sex_age_interaction.{pdf,tiff}` |

---

## Input dataset comparison

Two CSV files are actively used. Both are tab-separated with a header row and are stored in `datasets/` (excluded from git for patient privacy).

### `dataset_2Long4COVID.csv` — derivation cohort
- **246 rows × 29 columns**
- Used by: all scripts (01–03 via environment pass, 07a–10 directly from disk)
- Contains: 7 ELISA proteins + PCS status + severity score + sampling time + Age + Sex + 16 binary symptoms
- Key structure:
  - Rows: 45 healthy controls (PCSinTime = 0), 104 T1 PCS+ (≤6 months), 97 T2 PCS+ (6–18 months)
  - 43 PCS+ patients are measured at **both** T1 and T2 (paired longitudinal)
  - 3 replicate patients have a/b suffix in sample ID (6820265a/b, 6841755a/b) — biological replicates within the same timepoint
  - Age and Sex are present for T1 rows; propagated to T2 rows by patient ID match; controls have no Age/Sex
  - `sensibility_loss` has substantial missingness (approx. 133 NAs)
  - Sex encoding: F = female, M = male
- Column layout: `sample | PCSinTime | PCS | Score | VSP29 | CCL7 | NBL-1 | Serglycin | CD44 | Siglec-9 | LILRB2 | Age | Sex | fever | … | sleep_problems`
- R reads `NBL-1` → `NBL.1`, `Siglec-9` → `Siglec.9` (check.names=TRUE)
- Symptom columns are indices 13:28 in `mat = tab[, -1]`

### `dataset_BEYONDcohort.csv` — external BEYOND validation cohort
- **199 rows × 10 columns**
- Used by: `04_validation.R`, `09_cohort_comparison.R`
- Contains: 6 protein measurements + continuous severity score + Age + Sex + `Siglec-9_corrected`
- Key structural differences from derivation:
  - No `sample` character ID — `PCS+T1` column is a numeric patient identifier
  - No `PCSinTime`; **no `CD44`**; **no `LILRB2`**; no symptom data
  - **No binary `PCS` column** — derived as `Score > 0` in scripts
  - `Siglec-9_corrected` = `Siglec-9 × 2` — stored directly in CSV (different quantification algorithm in BEYOND)
  - `NBL.1` range: 40–1980 (39 NAs); numeric
  - Age range: 23–78 (no NAs); Sex: F/M
  - Score range extends to 55.5 (vs 49 in derivation)
- R reads `Siglec-9_corrected` → `Siglec.9_corrected` (check.names=TRUE)

> **Note on `longcovid_extended_table.csv`**: this file is **obsolete**. Its content (7 proteins + 16 symptoms) is fully contained in `dataset_2Long4COVID.csv`, which additionally includes Age and Sex. All scripts have been updated to read `dataset_2Long4COVID.csv` directly.

---

## Key environment objects passed between scripts

| Object | Created in | Consumed by | Description |
|---|---|---|---|
| `tab` | 01 (from `dataset_2Long4COVID.csv`) | 02 | 246×29 data frame |
| `tab` | 03 (overwritten from `dataset_2Long4COVID.csv`) | 03 | 246×29 data frame (re-read for Firth modelling) |
| `df` | 03 | 04, 05 | Complete-cases Firth modelling frame (NBL-1 + Siglec-9) |
| `fit_add`, `fit_z` | 03 | 04, 05, 06 | Firth model objects; `fit_z` uses z-scored predictors |
| `bootstrap_auc_firth()` | 03 | 04 | Bootstrap AUC function (hard dependency on 03) |
| `newMAT` | 04 | 04, 05 | BEYOND cohort — 2-protein rows |
| `newMAT3` | 04 | 04, 05, 06 | BEYOND cohort — 3-protein complete rows |
| `df3`, `fit3_z` | 04 | 05, 06 | Derivation 3-protein model |
| `fit2_z_ref` | 04 | 05, 06 | Derivation 2-protein z-scored model (reference) |
| `smooth_interp()` | 04 | 05, 06 | Smoother for ROC curves on a common FPR grid |
| `mat`, `symptom_cols` | 07a | 07b | 246×28 matrix + symptom column indices (13:28) |
| `Overview`, `Counts2x2` | 07a | — | Logistic regression and 2×2 count tables for all 16 symptoms |
| `me_results`, `subsamp_results` | 07a | — | Mixed-effects ORs and subsampling p-value distributions |
| `df_pcs`, `top8`, `key_proteins`, `clusters` | 08a | 08b | PCS+ subset, top symptom names, key protein names, cluster definitions |
