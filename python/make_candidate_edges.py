"""Rebuilds hcp_ya_candidate_edges_from_ukbb_mdd_overlap.csv: edges FDR-significant in UKBB
(anhedonia + depressed mood vs healthy) with the same sign in MDD-China (full sample). HCP-YA data are not used."""
import pandas as pd, numpy as np
uk=pd.read_csv('depression_definitions_vs_healthy_edgewise_stats.csv'); uk=uk[uk.definition=='Anhedonia_plus_Depmood'].set_index('edge_idx')
md=pd.read_csv('mdd_china_within_dataset_edgewise_stats.csv').set_index('edge_idx')
sel=(uk.p_fdr<.05)&(np.sign(uk.beta_group_adj)==np.sign(md.beta_full))
out=pd.DataFrame(dict(edge_idx=uk.index[sel],ukbb_beta=uk.beta_group_adj[sel].values,ukbb_p_fdr=uk.p_fdr[sel].values,mdd_beta=md.beta_full[sel].values,mdd_p_raw=md.p_full[sel].values))
out['tier']=np.where(out.mdd_p_raw<.05,'B_also_MDD_nominal_sig','A_same_sign')
print(len(out), (out.tier=='B_also_MDD_nominal_sig').sum())
out.to_csv('hcp_ya_candidate_edges_from_ukbb_mdd_overlap.csv',index=False)
