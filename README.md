# Which resting-state connectivity alterations in depression generalize across cohorts?

Analysis code and aggregate results for Singh, Gunn, Calhoun & Sendi (manuscript submitted).
We compare depression-related functional network connectivity (NeuroMark 1.0, 53 components, 1,378 connections)
across UK Biobank, a clinical MDD cohort and the Human Connectome Project Young Adult study.

**No participant-level data are included.** UK Biobank and HCP-YA data are available from those resources under their
data-use agreements; the MDD cohort data cannot be shared because of IRB restrictions.

## Contents
- `matlab/` within-cohort edge and network models (UKBB, MDD cohort), UKBB BMI sensitivity, Table 1 demographics, data exports
- `python/` HCP-YA family (random-intercept) models, cross-cohort meta-analysis, permutation tests, supplementary data and figures
- `data_reference/sfnc_network_labels.csv` component-to-network labels for all 1,378 edges (i-major order)
- `supplementary_data/` Supplementary Data 1–14 (all model outputs reported in the paper; see its README)

## Order of operations
1. Within-cohort edge models (MATLAB): `ukbb_depression_definitions_vs_healthy.m`, `mdd_china_within_dataset_group_comparison.m`
2. Exports for Python: `export_hcp_ya_covariates.m`, `export_mdd_china.m`
3. HCP-YA family models (Python): `hcp_ya_family_bmi_models.py`, `hcp_ya_family_network_and_followups.py`, `hcp_ya_family_candidate_tests.py`
4. Network level (MATLAB): `network_level_ancova_all_datasets.m`; UKBB BMI sensitivity: `ukbb_bmi_sensitivity.m`; demographics: `paper_table1_demographics.m`
5. Cross-cohort: `make_candidate_edges.py`, `cross_cohort_meta_analysis.py`, `permutation_test_agreement.py`, `permutation_replication_test.py`
6. Outputs: `make_supplement.py` (Supplementary Data 1–14), `make_figs.py` (Figures 1–5, Supplementary Figures 1–3), `make_suppfig5.py`

Scripts expect to be run from a working folder that contains the (non-shared) data files; paths are relative.
MDD cohort files are expected in `data/MDD_cohort/`.

## Conventions
- Edges are indexed 1–1,378 in i-major order of the upper triangle: (1,2), (1,3), …, (52,53).
- Networks: SC 1–5, AUD 6–7, SM 8–16, VIS 17–25, CC 26–42, DM 43–49, CB 50–53.
- Group coded 1 = depressed, 0 = comparison; positive β = stronger connectivity in depression.
- UKBB: one row per participant (duplicate records removed); the 1,000-participant dFNC reference sample is excluded.
- Multiple comparisons: Benjamini–Hochberg FDR within each comparison (1,378 edges or 28 network pairs).
