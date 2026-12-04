# Supplementary Data 1-14

Singh, Gunn, Calhoun & Sendi. Which resting-state connectivity alterations in depression generalize across cohorts?

All files are comma-separated. Edges are indexed 1-1,378 in row-major order of the upper triangle of the 53 x 53 NeuroMark 1.0 matrix (IC_i < IC_j); IC numbers and labels are defined in Supplementary Data 2. beta is the adjusted group difference in FNC (depressed minus comparison); positive values mean stronger connectivity in depression. q_BH_FDR is the Benjamini-Hochberg adjusted p-value over the family stated for each file. se_derived columns are standard errors derived from beta and the two-sided p-value (SE = |beta| / t(p/2, df) with df = n - 8), as used in the meta-analysis.

| File | Rows | Contents |
|---|---|---|
| SupplementaryData1.csv | 12 | Sample size, age and sex for every comparison group, including all four UKBB definitions. |
| SupplementaryData2.csv | 53 | The 53 NeuroMark 1.0 components (IC1-IC53): functional domain, region, template ID and peak MNI coordinates. |
| SupplementaryData3.csv | 5,512 | Edge-level group differences in UKBB for all four depression definitions vs. controls (OLS; age, age^2, sex, site). BH-FDR across 1,378 edges within each comparison. |
| SupplementaryData4.csv | 1,378 | Edge-level group differences in the MDD cohort (OLS; age, age^2, sex, site). BH-FDR across 1,378 edges. |
| SupplementaryData5.csv | 8,268 | Edge-level group differences in HCP-YA for both definitions under three models (OLS; family random intercept; family random intercept + BMI). BH-FDR across 1,378 edges within each comparison and model. |
| SupplementaryData6.csv | 308 | Network-level (28 network-pair means) group differences for every comparison and model. BH-FDR across 28 pairs within each comparison and model. |
| SupplementaryData7.csv | 5 | Spearman correlation between cohort effect maps (1,378 edges; 28 network pairs) and permutation tests (1,000 permutations; labels permuted within site for the MDD cohort and by whole families within family-size blocks for HCP-YA). |
| SupplementaryData8.csv | 4,134 | Edge-level inverse-variance meta-analysis (DerSimonian-Laird random effects and fixed effects) for the primary set and two sensitivity sets, with each cohort's coefficient. BH-FDR across 1,378 edges within each set. |
| SupplementaryData9.csv | 84 | Network-level meta-analysis for the primary and sensitivity sets. BH-FDR across 28 pairs within each set. |
| SupplementaryData10.csv | 23 | The 23 edges selected in the MDD cohort + HCP-YA discovery meta-analysis and their estimates in UKBB (replication: same direction and FDR q < .05 across 1,378 edges). |
| SupplementaryData11.csv | 11 | Permutation test of the discovery-replication analysis: observed counts and null distribution summaries (1,000 permutations). |
| SupplementaryData12.csv | 1,380 | Targeted test in HCP-YA of the 230 candidate edges selected from UKBB and the MDD cohort, for three phenotypes and two models. BH-FDR across the 230 candidates. |
| SupplementaryData13.csv | 2,756 | UKBB primary comparison with and without BMI, fit to the 16,596 participants with BMI. BH-FDR across 1,378 edges within each model. |
| SupplementaryData14.csv | 56 | UKBB network-level results with and without BMI (same participants). BH-FDR across 28 pairs within each model. |
