# Code for Manuscript A

**Title:** Opposing maternal metabolic pathways and birth weight in extremely preterm infants: a four-group dual-pathway analysis with an internal cancellation control

Python 3.13. Dependencies: numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, openpyxl.

## Scripts that reproduce the reported results

| Script | What it produces |
|---|---|
| `dual_pathway_analysis.py` | Four-group means and contrasts; the "both conditions present" cancellation check; pathway contrast; additivity; E-value; gestational-age stratification |
| `sap_run_chnn_layer.py` | CHNN primary estimates (crude, batch-adjusted, fully adjusted) and the gestational-age-as-outcome analysis |
| `sap_run_mimic_layer.py` | MIMIC-III layer: complete case, adjusted, multiple imputation (M = 20), inverse-probability weighting |
| `sap_boundary_formal_test.py`, `sap_run_boundary_final.py` | Between-cohort standardised contrast (Δd) and the gestational-age interaction tests |
| `sap_interaction_test.py`, `sap_interaction_binary.py` | The two regression interaction formulations (continuous and binary) |
| `sap_power_calcs.py` | Power, minimum detectable effect, and the sample size required to exclude cancellation (167 co-exposed infants; ~3,400-infant cohort) |
| `sap_chnn_old_pooling.py`, `sap_chnn_pooled_effect.py` | Mergeability audit of the two recruitment batches and pooled effect |
| `mr_layer1_pipeline.py`, `mr_upgrade_pipeline.py`, `mr_fetal_vs_maternal.py`, `mr_diagnostics.py`, `mr_outlier_robust.py`, `mr_raps_robust_20261221.py` | Two-sample Mendelian randomisation (FinnGen gestational diabetes → EGG birth weight); maternal vs fetal genotype contrast; pleiotropy-robust MR-RAPS and Egger-intercept checks that remove no instrument; sensitivity analyses |
| `coloc_egg_fetal.py`, `coloc_egg_fetal2.py` | Colocalisation of the diabetes instrument with birth-weight loci |
| `clustering_and_unknown_exposure_A.py` | Maternal-cluster robust variance (349 clusters) and the unknown-exposure sensitivity analysis |
| `build_figures_A.py` | Figures 1–5 and Supplementary Figures S1–S2 (17 cm, 600 dpi, PNG + PDF) |

## Shared with the companion manuscript

Three scripts are common to both papers and appear in both code sets: `sap_run_mimic_layer.py` (MIMIC-III estimates), `dual_pathway_mimic_downarm_grade.py` (exposure ascertainment grading), and `sap_export_tables.py` (summary export).

## Data access

MIMIC-III v1.4 and MIMIC-IV v1.0 are available from PhysioNet under data use agreements and cannot be redistributed. The CHNN site-072 return is not publicly available and is available from the corresponding author on reasonable request and subject to local approval.

Variable definitions (item identifiers, DRG band definitions, code lists) are given in the scripts.
