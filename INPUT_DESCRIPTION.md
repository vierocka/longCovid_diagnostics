# Data table reference

All datasets are tab-separated text files with a single header row. Files are stored in `datasets/` and excluded from git (patient privacy — sample IDs are randomized study codes with no name, birth date, or address; only country of origin, Germany for the BEYOND cohort, is recorded). Use `read.table("datasets/<file>.csv", sep="\t", header=TRUE, na.strings=c("","NA","na"))` in R.

> Every range/NA count below was re-verified directly against the current CSVs (not copied from an earlier draft of this file). See the note at the bottom for the one place this changed a previously documented number (Age).

---

## `dataset_2Long4COVID.csv` — derivation cohort

246 rows × 29 columns. Used by all scripts.

This is the main analysis dataset. It contains 7 ELISA protein measurements, clinical metadata (PCS status, severity score, sampling time, Age, Sex), and 16 binary symptom columns.

### Rows
| PCSinTime | Group | N rows |
|---|---|---|
| 0 | Healthy controls | 45 |
| 1 | PCS+ at T1 (≤6 months post-infection) | 104 |
| 2 | PCS+ at T2 (6–18 months post-infection) | 97 |

**46** PCS+ patients are measured at **both** T1 and T2 (paired longitudinal; verified by grouping on the sample ID with any `a`/`b` replicate suffix stripped, then checking each patient has at least one T1 and one T2 row). Three patients have an a/b replicate suffix, indicating a biological duplicate measurement at the same timepoint:
- `6820265a/b` — T1
- `6841755a/b` — T1 (the only one of the three pairs with complete NBL-1 + Siglec-9 data on both replicates; `6820265a` is missing NBL-1)
- `7024382a/b` — T2 (both replicates are missing NBL-1)

### Columns

| Column | R name | Type | Range / values | Notes |
|---|---|---|---|---|
| `sample` | `sample` | character | unique ID, e.g. `PCSneg_1` | Patient identifier. `PCSneg_` = healthy control; `PCSpos_` = PCS patient. Replicate pairs: `6820265a/b`, `6841755a/b`, `7024382a/b`. |
| `PCSinTime` | `PCSinTime` | integer | 0, 1, 2 | Sampling time group. 0 = healthy control; 1 = T1 (≤6 months post-infection); 2 = T2 (6–18 months post-infection). |
| `PCS` | `PCS` | integer | 0, 1 | Binary diagnosis. 0 = healthy recovered control; 1 = PCS+ (symptoms ≥ 12 weeks). |
| `Score` | `Score` | numeric | 0–49 (89 NAs) | Composite clinical severity score. Controls have Score=NA in the CSV (restored to 0 in scripts); 0 < Score ≤ 49 for PCS+. Additional NAs: PCS+ patients without symptom data at blood draw. |
| `VSP29` | `VSP29` | numeric (pg/mL) | 30–1030 (86 NAs) | ELISA-measured plasma concentration. High in PCS+, declines with recovery. |
| `CCL7` | `CCL7` | numeric (ng/mL) | 0.29–2.06 (86 NAs) | ELISA-measured plasma concentration. |
| `NBL-1` | `NBL.1` | numeric (pg/mL) | 230–1207 (86 NAs) | Primary diagnostic marker. **Elevated in healthy controls, low in PCS+.** |
| `Serglycin` | `Serglycin` | numeric (ng/mL) | 0.75–1.70 (22 NAs) | Severity marker. Correlates with Score (Spearman's ρ = 0.603; linear model R² = 0.466); higher at T1 than T2. Not diagnostic alone. |
| `CD44` | `CD44` | numeric | 0.57–2.43 (10 NAs) | Collinear with NBL-1; drops out of multivariate models. |
| `Siglec-9` | `Siglec.9` | numeric | 0.18–2.10 (10 NAs) | Co-primary diagnostic marker with NBL-1. Low in PCS+. |
| `LILRB2` | `LILRB2` | numeric | 0.54–4.66 (10 NAs) | Not significant after FDR correction; excluded from diagnostic models. |
| `Age` | `Age` | integer | **21–75** (112 NAs) | Patient age at blood draw. NAs are **not** limited to controls: all 45 controls, 13 of 104 T1 rows, and 54 of 97 T2 rows lack Age — i.e. Age propagation from T1 to T2 only reached the 46 paired patients, not every T2 row. |
| `Sex` | `Sex` | character | `F`, `M` | Biological sex. F = female, M = male. Same missingness pattern as Age (recorded/propagated together): all controls, 13 T1 rows, 54 T2 rows are NA. |

### Symptom columns (columns 14–29 in CSV; indices 13:28 in `mat = tab[, -1]`)

All binary: 0 = absent, 1 = present. In the CSV, all 45 control rows have NA for every symptom (restored to 0 in scripts via `tab[tab$PCS==0 & is.na(tab[,sc]), sc] <- 0`). Additional missingness: `sensibility_loss` (90 NAs including controls), `sleep_problems` (178 NAs — data only collected at T1; all 97 T2 PCS+ rows are NA).

| Column | R name | Notes |
|---|---|---|
| `fever` | `fever` | Acute-phase symptom |
| `cough` | `cough` | |
| `sore_throat` | `sore_throat` | |
| `rhinits` | `rhinits` | Rhinitis; typo in column name preserved for consistency |
| `limb_aches` | `limb_aches` | PCS association: MCC ≈ 0.35 after FDR |
| `headaches` | `headaches` | Strong PCS association |
| `diarrhea` | `diarrhea` | |
| `anosmia` | `anosmia` | Loss of smell |
| `ageusia` | `ageusia` | Loss of taste |
| `hair_loss` | `hair_loss` | |
| `exhaustion` | `exhaustion` | **Strongest PCS marker** (MCC ≈ 0.70 after FDR) |
| `dyspnoe` | `dyspnoe` | Dyspnoea; strong PCS association |
| `sensibility_loss` | `sensibility_loss` | High missingness (90 NAs) — collected in a subset only |
| `loss_of_concentration` | `loss_of_concentration` | Cognitive symptom; strong PCS association |
| `word_finding_struggles` | `word_finding_struggles` | Cognitive symptom |
| `sleep_problems` | `sleep_problems` | 178 NAs. Strong PCS association; collinear with exhaustion (Spearman ρ = 0.29 within PCS+; ρ = 0.60 in full dataset incl. controls). NA for all 45 controls + all 97 T2 PCS+ rows. |

**Note**: R reads `NBL-1` → `NBL.1` and `Siglec-9` → `Siglec.9` via `check.names = TRUE`. The 86 NAs in VSP29/CCL7/NBL-1 come from the same patient block (not measured in that subset). Serglycin and Siglec-9/CD44/LILRB2 missingness is independent.

> **Supersedes**: `longcovid_extended_table.csv` (formerly 246 × 27, no Age/Sex). That file is **obsolete** — all its content is contained here. All scripts have been updated to read `dataset_2Long4COVID.csv`.

---

## `dataset_BEYONDcohort.csv` — external BEYOND validation cohort

199 rows × 10 columns. Used by `04_validation.R`, `09_cohort_comparison.R`, and (transitively, via objects from `09_`) `09b_batch_vs_biology.R`.

External German government cohort (BEYOND programme), analysed in a different laboratory from the derivation cohort. Real-world PCS patients with comorbidities. Structurally different from the derivation dataset. See `ELISA.txt` for why the raw ELISA OD ranges differ from the derivation cohort and how that is corrected for.

| Column | R name | Type | Range / values | Notes |
|---|---|---|---|---|
| `PCS+T1` | `PCS.T1` | integer | 1–200 | Numeric patient ID (hyphens/plus → dots in R). Not a binary label. |
| `Score` | `Score` | numeric | 0–55.5 (0 NAs) | Severity score. PCS status derived as `Score > 0`. Range extends to 55.5 (vs 49 in derivation). |
| `VSP29` | `VSP29` | numeric (pg/mL) | 75–1140 (39 NAs) | Same protein as derivation. |
| `CCL7` | `CCL7` | numeric (ng/mL) | 0.37–68.3 (39 NAs) | Higher maximum (68.3 vs 2.06) — reflects comorbidity population. |
| `NBL-1` | `NBL.1` | numeric (pg/mL) | 40–1980 (39 NAs) | Wider range than derivation (230–1207). |
| `Serglycin` | `Serglycin` | numeric (ng/mL) | 0.66–2.44 (32 NAs) | Same protein as derivation. |
| `Siglec-9` | `Siglec.9` | numeric | 0.01–1.10 (32 NAs) | **Measured with a different quantification algorithm** — values are approximately half of the derivation cohort. Use `Siglec-9_corrected` for analysis. |
| `Siglec-9_corrected` | `Siglec.9_corrected` | numeric | 0.02–2.20 (32 NAs) | `Siglec-9 × 2`; stored permanently in CSV. Use this column for all model predictions and comparisons. |
| `Age` | `Age` | integer | 23–78 (0 NAs) | Patient age at blood draw. |
| `Sex` | `Sex` | character | `F`, `M` | Biological sex; F = female, M = male. |

**Columns absent from BEYOND but present in derivation**: `sample` (character ID), `PCSinTime` (time group), `PCS` (binary label — derived from Score), `CD44`, `LILRB2`, and all 16 symptom columns.

**Key preprocessing in `04_validation.R`** (2-protein model analysis subset: N ≈ 159 after dropping rows with missing NBL-1/Siglec-9, out of 199 raw rows):
1. Derive binary PCS: `Score > 0 → 1`
2. Use `Siglec.9_corrected` (already in CSV; `Siglec-9 × 2` correction for quantification algorithm — see `ELISA.txt`)
3. Z-score normalise using derivation cohort mean/SD (no data leakage from validation to training — see the note on the reference population below)
4. Rows with NA in model proteins are excluded from prediction

**Z-scaling reference population**: `09_cohort_comparison.R` computes its z-scaling parameters (`z_params`) from the **full, unfiltered** derivation cohort (controls + T1 + T2 combined), not from T1 alone, even though some of this project's earlier documentation described it as T1-referenced. This is flagged as an open question in `ROADMAP.md` — confirm the intended reference population with whoever maintains the script before relying on the exact μ/σ values.

---

## Corrections made in this revision

- **Paired patients**: corrected from 43 to **46**, verified directly against the CSV (grouping by sample ID with the a/b suffix stripped, requiring at least one T1 and one T2 row per patient).
- **Replicate pairs**: a third pair, `7024382a/b`, was previously omitted from this file; it exists in the data (T2, both replicates missing NBL-1).
- **Age range**: corrected from the previously documented "20–79" to the actual **21–75**, and the missingness note was expanded — NAs are not limited to controls.
- All other ranges/NA counts in this file (Score, VSP29, CCL7, NBL-1, Serglycin, CD44, Siglec-9, LILRB2, and the entire BEYOND table) were independently re-verified against the CSVs and matched the previous version of this file exactly — no changes needed there.
