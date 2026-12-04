"""Build the supplementary data files (CSV) for the depression connectivity paper.
Every file is a copy/reshaping of existing analysis output; no new statistics are computed
except standard errors for UKBB and MDD edges, which are derived from beta and the two-sided p
exactly as in the meta-analysis (SE = |beta| / z_(p/2)) and flagged as derived."""
import re, os
import numpy as np, pandas as pd
from scipy import stats

A = './'
OUT = 'supplementary_data/'
os.makedirs(OUT, exist_ok=True)
ORDER = ['SCN', 'ADN', 'SMN', 'VSN', 'CCN', 'DMN', 'CBN']  # internal labels from the analysis files; renamed on save
DOMAIN = {'SCN': 'subcortical', 'ADN': 'auditory', 'SMN': 'sensorimotor', 'VSN': 'visual',
          'CCN': 'cognitive control', 'DMN': 'default mode', 'CBN': 'cerebellar'}

# ---------- component table (as released in v7 Supplementary Data 2; unchanged by the UKBB fix) ----------
_inv = {'SC': 'SCN', 'AUD': 'ADN', 'SM': 'SMN', 'VIS': 'VSN', 'CC': 'CCN', 'DM': 'DMN', 'CB': 'CBN'}
comp = pd.read_csv('supplementary_data/SupplementaryData2.csv')
comp['domain'] = comp.domain.map(_inv)
assert len(comp) == 53
# ---------- edge labels ----------
lab = pd.read_csv(A + 'sfnc_network_labels.csv')
assert len(lab) == 1378
def pair(a, b):
    return f'{a}-{b}' if ORDER.index(a) <= ORDER.index(b) else f'{b}-{a}'
edges = pd.DataFrame({'edge_index': np.arange(1, 1379), 'IC_i': lab.comp_i, 'IC_j': lab.comp_j,
                      'domain_i': lab.net_i, 'domain_j': lab.net_j,
                      'region_i': comp.set_index('IC').region.loc[lab.comp_i].values,
                      'region_j': comp.set_index('IC').region.loc[lab.comp_j].values,
                      'network_pair': [pair(a, b) for a, b in zip(lab.net_i, lab.net_j)]})
# consistency check: domains in label file agree with the component table
assert (comp.set_index('IC').domain.loc[lab.comp_i].values == lab.net_i.values).all()
# SE from beta and the two-sided t-test p-value with the model's residual df (as in the meta-analysis):
# df = n - 8 (intercept, group, age, age^2, sex, site indicators).
se_from_p = lambda b, p, df: np.abs(b) / stats.t.isf(np.clip(p, 1e-300, 1) / 2, df)

files = {}
# Network abbreviations follow the NeuroMark figure used by the lab (SC, AUD, SM, VIS, CC, DM, CB).
ABBR = {'SCN': 'SC', 'ADN': 'AUD', 'SMN': 'SM', 'VSN': 'VIS', 'CCN': 'CC', 'DMN': 'DM', 'CBN': 'CB'}
_abbr_re = re.compile(r'\b(' + '|'.join(ABBR) + r')\b')
# Supplementary Data numbering follows the order of first citation in the manuscript.
NUMBER = {'Data_S2': 1, 'Data_S1': 2, 'Data_S3': 3, 'Data_S4': 4, 'Data_S5': 5, 'Data_S6': 6, 'Data_S12': 7,
          'Data_S9': 8, 'Data_S10': 9, 'Data_S11': 10, 'Data_S13': 11, 'Data_S14': 12, 'Data_S7': 13, 'Data_S8': 14}
def save(name, df, desc):
    df = df.copy()
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].map(lambda v: _abbr_re.sub(lambda m: ABBR[m.group(1)], v) if isinstance(v, str) else v)
    key = '_'.join(name.split('_')[:2])
    new = f'SupplementaryData{NUMBER[key]}.csv'
    df.to_csv(OUT + new, index=False, float_format='%.6g'); files[new] = (_abbr_re.sub(lambda m: ABBR[m.group(1)], desc), len(df))

save('Data_S1_component_labels.csv', comp,
     'The 53 NeuroMark 1.0 components (IC1-IC53): functional domain, region, template ID and peak MNI coordinates.')

# ---------- demographics ----------
d = pd.read_csv(A + 'paper_table1_demographics.csv')
names = {'Anhedonia_plus_Depmood': 'Anhedonia + depressed mood (primary)', 'Depmood_only': 'Depressed mood without anhedonia',
         'Anhedonia_only': 'Anhedonia without depressed mood', 'NoDEP_yesGP': 'Help-seeking without cardinal symptoms',
         'Healthy': 'Control', 'MDD': 'MDD', 'HC': 'Control', 'Lifetime MDE+': 'Lifetime MDE', 'Lifetime MDE-': 'No lifetime MDE',
         'ASR elevated (T>=70)': 'ASR T >= 70', 'ASR below 65': 'ASR T < 65', 'All': 'All eligible participants'}
def female(row):
    c = dict(kv.split(':') for kv in row.sex_code_counts.split('; '))
    key = {'UKBB': '0', 'MDD-China': '2', 'HCP-YA': 'F'}[row.dataset]
    return int(c[key])
d['n_female'] = d.apply(female, axis=1)
dem = pd.DataFrame({'cohort': d.dataset.replace({'MDD-China': 'MDD cohort'}), 'group': d.group.map(names), 'n': d.N,
                    'age_mean': d.age_mean.round(2), 'age_sd': d.age_sd.round(2), 'age_min': d.age_min.round(1), 'age_max': d.age_max.round(1),
                    'n_female': d.n_female, 'percent_female': (100 * d.n_female / d.N).round(1)})
save('Data_S2_demographics.csv', dem, 'Sample size, age and sex for every comparison group, including all four UKBB definitions.')

# ---------- within-cohort edge results ----------
uk = pd.read_csv(A + 'depression_definitions_vs_healthy_edgewise_stats.csv')
defs = {'Anhedonia_plus_Depmood': 'Anhedonia + depressed mood (primary)', 'Depmood_only': 'Depressed mood only',
        'Anhedonia_only': 'Anhedonia only', 'NoDEP_yesGP': 'Help-seeking without cardinal symptoms'}
UKN = {'Anhedonia_plus_Depmood': 4711, 'Depmood_only': 2171, 'Anhedonia_only': 133, 'NoDEP_yesGP': 1313}  # unique participants
parts = []
for k, v in defs.items():
    s = uk[uk.definition == k].sort_values('edge_idx').reset_index(drop=True)
    parts.append(edges.assign(comparison=v + ' vs. control', beta=s.beta_group_adj, se_derived=se_from_p(s.beta_group_adj, s.p_raw, UKN[k] + 14959 - 8),
                              p=s.p_raw, q_BH_FDR=s.p_fdr))
ukl = pd.concat(parts, ignore_index=True)
assert (ukl[ukl.comparison.str.startswith('Anhedonia + dep')].q_BH_FDR < .05).sum() == 321
save('Data_S3_edge_results_UKBB.csv', ukl,
     'Edge-level group differences in UKBB for all four depression definitions vs. controls (OLS; age, age^2, sex, site). BH-FDR across 1,378 edges within each comparison.')

md = pd.read_csv(A + 'mdd_china_within_dataset_edgewise_stats.csv').sort_values('edge_idx').reset_index(drop=True)
mdl = edges.assign(comparison='MDD vs. control', beta=md.beta_full, se_derived=se_from_p(md.beta_full, md.p_full, 539 - 8), p=md.p_full, q_BH_FDR=md.pfdr_full)
assert (mdl.q_BH_FDR < .05).sum() == 4
save('Data_S4_edge_results_MDD_cohort.csv', mdl,
     'Edge-level group differences in the MDD cohort (OLS; age, age^2, sex, site). BH-FDR across 1,378 edges.')

hc = pd.read_csv(A + 'hcp_ya_family_bmi/hcp_ya_family_bmi_edgewise.csv')
mnames = {'M0_OLS': 'OLS (no family term)', 'M1_LMM_family': 'Family random intercept (primary)', 'M2_LMM_family_BMI': 'Family random intercept + BMI'}
dnames = {'Lifetime_MDE': 'Lifetime MDE vs. no lifetime MDE', 'ASR_Clinical_Range': 'ASR T >= 70 vs. T < 65'}
parts = []
for (dd, mm), s in hc.groupby(['definition', 'model']):
    s = s.sort_values('edge_idx').reset_index(drop=True)
    parts.append(edges.assign(comparison=dnames[dd], model=mnames[mm], beta=s.beta, se=s.se, t=s.t, p=s.p, q_BH_FDR=s.q,
                              family_variance_ratio=s.lam))
hcl = pd.concat(parts, ignore_index=True)
assert (hcl[(hcl.comparison.str.startswith('Lifetime')) & (hcl.model.str.contains('primary'))].q_BH_FDR < .05).sum() == 2
save('Data_S5_edge_results_HCPYA.csv', hcl,
     'Edge-level group differences in HCP-YA for both definitions under three models (OLS; family random intercept; family random intercept + BMI). BH-FDR across 1,378 edges within each comparison and model.')

# ---------- network-level ----------
r = pd.read_csv(A + 'network_level_ancova_results.csv')
r = r[r.dataset != 'HCP-YA']
cm = {'Anhedonia_plus_Depmood vs Healthy': 'Anhedonia + depressed mood (primary) vs. control', 'Depmood_only vs Healthy': 'Depressed mood only vs. control',
      'Anhedonia_only vs Healthy': 'Anhedonia only vs. control', 'NoDEP_yesGP vs Healthy': 'Help-seeking without cardinal symptoms vs. control', 'MDD vs HC': 'MDD vs. control'}
net1 = pd.DataFrame({'cohort': r.dataset.replace({'MDD-China': 'MDD cohort'}), 'comparison': r.comparison.map(cm), 'model': 'OLS',
                     'network_pair': r.network_pair, 'n_edges': r.n_edges, 'beta': r.beta, 'se': r.se, 't': r.beta / r.se,
                     'ci95_low': r.ci_low, 'ci95_high': r.ci_high, 'p': r.p, 'q_BH_FDR_28pairs': r.p_fdr28})
hn = pd.read_csv(A + 'hcp_ya_family_bmi/hcp_ya_family_bmi_network_level.csv')
nedges = net1.drop_duplicates('network_pair').set_index('network_pair').n_edges
net2 = pd.DataFrame({'cohort': 'HCP-YA', 'comparison': hn.definition.map(dnames), 'model': hn.model.map(mnames), 'network_pair': hn.network_pair,
                     'n_edges': nedges.loc[hn.network_pair].values, 'beta': hn.beta, 'se': hn.se, 't': hn.t, 'ci95_low': hn.ci_low,
                     'ci95_high': hn.ci_high, 'p': hn.p, 'q_BH_FDR_28pairs': hn.q})
net = pd.concat([net1, net2], ignore_index=True)
assert (net[net.comparison.str.startswith('Anhedonia + dep')].q_BH_FDR_28pairs < .05).sum() == 11
save('Data_S6_network_results_all_cohorts.csv', net,
     'Network-level (28 network-pair means) group differences for every comparison and model. BH-FDR across 28 pairs within each comparison and model.')

# ---------- UKBB BMI sensitivity ----------
be = pd.read_csv(A + 'ukbb_bmi_sensitivity_edgewise.csv').sort_values(['model', 'edge_idx'])
bel = pd.concat([edges.assign(model=m, beta=s.beta.values, se=s.se.values, p=s.p.values, q_BH_FDR=s.q.values) for m, s in be.groupby('model', sort=False)], ignore_index=True)
bn = pd.read_csv(A + 'ukbb_bmi_sensitivity_network.csv')
bnl = bn.rename(columns={'q': 'q_BH_FDR_28pairs'}).assign(level='network')
save('Data_S7_UKBB_BMI_sensitivity_edges.csv', bel,
     'UKBB primary comparison with and without BMI, fit to the 16,596 participants with BMI. BH-FDR across 1,378 edges within each model.')
save('Data_S8_UKBB_BMI_sensitivity_networks.csv', bnl[['network_pair', 'model', 'beta', 'se', 'p', 'q_BH_FDR_28pairs']],
     'UKBB network-level results with and without BMI (same participants). BH-FDR across 28 pairs within each model.')

# ---------- meta-analysis ----------
sets = {'primary_UKBB_MDD_HCPmde': 'All three cohorts (HCP-YA lifetime MDE)', 'sens_HCPasr': 'All three cohorts (HCP-YA ASR)', 'sens_noUKBB': 'MDD cohort + HCP-YA lifetime MDE (discovery, UKBB excluded)'}
parts = []
for k, v in sets.items():
    m = pd.read_csv(A + f'cross_cohort_meta/meta_edges_{k}.csv').sort_values('edge_idx').reset_index(drop=True)
    cohort_cols = {c: c.replace('MDD-China', 'MDD_cohort').replace('HCP-YA MDE', 'HCPYA_MDE').replace('HCP-YA ASR', 'HCPYA_ASR').replace('beta_UKBB', 'beta_UKBB')
                   for c in m.columns if c.startswith('beta_') and c not in ('beta_fixed', 'beta_random')}
    m = m.rename(columns=cohort_cols)
    keep = ['beta_random', 'se_random', 'p_random', 'q_random', 'beta_fixed', 'se_fixed', 'p_fixed', 'q_fixed', 'tau2', 'Q', 'p_Q', 'I2', 'all_same_sign'] + list(cohort_cols.values())
    parts.append(pd.concat([edges.assign(meta_analysis=v), m[keep].rename(columns={'q_random': 'q_random_BH_FDR', 'q_fixed': 'q_fixed_BH_FDR'})], axis=1))
mel = pd.concat(parts, ignore_index=True)
assert (mel[mel.meta_analysis.str.startswith('MDD cohort')].q_random_BH_FDR < .05).sum() == 23
assert (mel[mel.meta_analysis.str.startswith('All three cohorts (HCP-YA lifetime')].q_random_BH_FDR < .05).sum() == 178
save('Data_S9_meta_analysis_edges.csv', mel,
     'Edge-level inverse-variance meta-analysis (DerSimonian-Laird random effects and fixed effects) for the primary set and two sensitivity sets, with each cohort\'s coefficient. BH-FDR across 1,378 edges within each set.')
parts = []
for k, v in sets.items():
    m = pd.read_csv(A + f'cross_cohort_meta/meta_network_{k}.csv')
    m.columns = [c.replace('MDD-China', 'MDD_cohort').replace('HCP-YA MDE', 'HCPYA_MDE').replace('HCP-YA ASR', 'HCPYA_ASR') for c in m.columns]
    m = m.rename(columns={'q_random': 'q_random_BH_FDR', 'q_fixed': 'q_fixed_BH_FDR'})
    parts.append(m.assign(meta_analysis=v))
mnl = pd.concat(parts, ignore_index=True)
mnl = mnl[['meta_analysis'] + [c for c in mnl.columns if c != 'meta_analysis']]
assert (mnl[mnl.meta_analysis.str.startswith('All three cohorts (HCP-YA lifetime')].q_random_BH_FDR < .05).sum() == 11
save('Data_S10_meta_analysis_networks.csv', mnl,
     'Network-level meta-analysis for the primary and sensitivity sets. BH-FDR across 28 pairs within each set.')

# ---------- discovery -> replication ----------
disc = mel[mel.meta_analysis.str.startswith('MDD cohort') & (mel.q_random_BH_FDR < .05)][list(edges.columns) + ['beta_random', 'se_random', 'q_random_BH_FDR', 'beta_MDD_cohort', 'beta_HCPYA_MDE']]
uprim = ukl[ukl.comparison.str.startswith('Anhedonia + dep')].set_index('edge_index')
disc = disc.assign(UKBB_beta=uprim.beta.loc[disc.edge_index].values, UKBB_se_derived=uprim.se_derived.loc[disc.edge_index].values,
                   UKBB_p=uprim.p.loc[disc.edge_index].values, UKBB_q_BH_FDR=uprim.q_BH_FDR.loc[disc.edge_index].values)
disc['UKBB_same_direction'] = np.sign(disc.beta_random) == np.sign(disc.UKBB_beta)
disc['UKBB_replicated'] = disc.UKBB_same_direction & (disc.UKBB_q_BH_FDR < .05)
assert disc.UKBB_same_direction.sum() == 19 and disc.UKBB_replicated.sum() == 11
disc = disc.rename(columns={'beta_random': 'discovery_beta_random', 'se_random': 'discovery_se_random', 'q_random_BH_FDR': 'discovery_q_BH_FDR'})
save('Data_S11_discovery_replication_23_edges.csv', disc.sort_values('discovery_q_BH_FDR'),
     'The 23 edges selected in the MDD cohort + HCP-YA discovery meta-analysis and their estimates in UKBB (replication: same direction and FDR q < .05 across 1,378 edges).')

# ---------- agreement and permutation ----------
pa = pd.read_csv(A + 'cross_cohort_meta/permutation_test_agreement.csv')
cc = pd.read_csv(A + 'hcp_ya_family_bmi/hcp_ya_family_bmi_concordance.csv')
agree = pd.DataFrame({'comparison': pa.comparison.str.replace('MDD-China', 'MDD cohort').str.replace('HCP-YA MDE', 'HCP-YA lifetime MDE'),
                      'cohort_permuted': pa.permuted.str.replace('MDD-China', 'MDD cohort').str.replace('HCP-YA MDE', 'HCP-YA lifetime MDE'),
                      'n_permutations': pa.nperm, 'spearman_r_edges': pa.rho_edge, 'p_perm_edges': pa.p_perm_edge,
                      'null_mean_edges': pa.null_mean_edge, 'null_95th_edges': pa.null95_edge,
                      'spearman_r_networks': pa.rho_network, 'p_perm_networks': pa.p_perm_network, 'null_95th_networks': pa.null95_network})
save('Data_S12_cross_cohort_agreement_permutation.csv', agree,
     'Spearman correlation between cohort effect maps (1,378 edges; 28 network pairs) and permutation tests (1,000 permutations; labels permuted within site for the MDD cohort and by whole families within family-size blocks for HCP-YA).')
pr = pd.read_csv(A + 'cross_cohort_meta/permutation_replication_test.csv'); pr.columns = ['quantity', 'value']
save('Data_S13_discovery_replication_permutation.csv', pr,
     'Permutation test of the discovery-replication analysis: observed counts and null distribution summaries (1,000 permutations).')

# ---------- HCP candidate tests ----------
ct = pd.read_csv(A + 'hcp_ya_family_bmi/hcp_ya_family_candidate_tests_edges.csv')
ctl = edges.set_index('edge_index').loc[ct.edge_idx].reset_index().assign(phenotype=ct.phenotype.values, model=ct.model.values, beta=ct.beta.values, se=ct.se.values,
                                                                        t=ct.t.values, p=ct.p.values, q_BH_FDR_candidates=ct.q_within_248.values)
save('Data_S14_HCPYA_candidate_edge_tests.csv', ctl,
     'Targeted test in HCP-YA of the 230 candidate edges selected from UKBB and the MDD cohort, for three phenotypes and two models. BH-FDR across the 230 candidates.')

# ---------- README ----------
with open(OUT + 'README.md', 'w') as f:
    f.write('# Supplementary Data 1-14\n\nSingh, Gunn, Calhoun & Sendi. Which resting-state connectivity alterations in depression generalize across cohorts?\n\n')
    f.write('All files are comma-separated. Edges are indexed 1-1,378 in row-major order of the upper triangle of the 53 x 53 NeuroMark 1.0 matrix (IC_i < IC_j); IC numbers and labels are defined in Supplementary Data 2. ')
    f.write('beta is the adjusted group difference in FNC (depressed minus comparison); positive values mean stronger connectivity in depression. ')
    f.write('q_BH_FDR is the Benjamini-Hochberg adjusted p-value over the family stated for each file. se_derived columns are standard errors derived from beta and the two-sided p-value (SE = |beta| / t(p/2, df) with df = n - 8), as used in the meta-analysis.\n\n')
    f.write('| File | Rows | Contents |\n|---|---|---|\n')
    for k, (desc, n) in sorted(files.items(), key=lambda kv: int(kv[0][17:-4])):
        f.write(f'| {k} | {n:,} | {desc} |\n')
print('\n'.join(f'{k}: {n}' for k, (d_, n) in files.items()))
