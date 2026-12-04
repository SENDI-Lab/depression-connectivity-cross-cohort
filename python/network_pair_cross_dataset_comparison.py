# Network-pair comparison of depression-vs-healthy sFNC results across UKBB, MDD-China, HCP-YA
# Outputs written to current working directory.
import pandas as pd, numpy as np
from scipy import stats
import os; A=os.path.dirname(os.path.abspath(__file__))+"/../"
B=A  # parent folder holds all three edgewise stats CSVs
lab=pd.read_csv(A+"sfnc_network_labels.csv"); lab['edge_idx']=np.arange(1,len(lab)+1)
order=['SCN','ADN','SMN','VSN','CCN','DMN','CBN']
def pair(r):
    a,b=sorted([r.net_i,r.net_j],key=order.index); return f"{a}-{b}"
lab['net_pair']=lab.apply(pair,axis=1)
uk=pd.read_csv(A+"depression_definitions_vs_healthy_edgewise_stats.csv")
uk=uk[uk.definition=='Anhedonia_plus_Depmood']
md=pd.read_csv(B+"mdd_china_within_dataset_edgewise_stats.csv")
hc=pd.read_csv(A+"hcp_ya_depression_definitions_vs_healthy_edgewise_stats.csv")
D={}
D['UKBB']=uk.rename(columns={'beta_group_adj':'beta','p_raw':'p','p_fdr':'pfdr'})[['edge_idx','beta','p','pfdr']]
D['MDD_China']=md.rename(columns={'beta_full':'beta','p_full':'p','pfdr_full':'pfdr'})[['edge_idx','beta','p','pfdr']]
for d,n in [('Lifetime_MDE','HCPYA_MDE'),('ASR_Clinical_Range','HCPYA_ASR')]:
    D[n]=hc[hc.definition==d].rename(columns={'beta_group_adj':'beta','p_raw':'p','p_fdr':'pfdr'})[['edge_idx','beta','p','pfdr']]
for k in D:
    D[k]=D[k].merge(lab[['edge_idx','comp_i','comp_j','net_i','net_j','net_pair']],on='edge_idx'); assert len(D[k])==1378
    print(k,'FDR sig',(D[k].pfdr<.05).sum(),'nominal',(D[k].p<.05).sum())

# 1. network-pair table
rows=[]
for k,df in D.items():
    for np_,g in df.groupby('net_pair'):
        s=g.pfdr<.05; nom=g.p<.05
        rows.append(dict(dataset=k,net_pair=np_,n_edges=len(g),
            fdr_sig=s.sum(),fdr_sig_pos=(s&(g.beta>0)).sum(),fdr_sig_neg=(s&(g.beta<0)).sum(),
            nominal_sig=nom.sum(),nominal_pos=(nom&(g.beta>0)).sum(),nominal_neg=(nom&(g.beta<0)).sum(),
            pct_nominal=100*nom.mean(),
            nominal_enrich_p=stats.binomtest(int(nom.sum()),len(g),0.05,alternative='greater').pvalue,
            mean_beta=g.beta.mean(),pct_edges_pos=100*(g.beta>0).mean()))
T=pd.DataFrame(rows)
T['enriched']=T.nominal_enrich_p<.05
T.to_csv('network_pair_by_dataset.csv',index=False)

# wide summary
W=T.pivot(index='net_pair',columns='dataset',values=['fdr_sig','nominal_sig','mean_beta','enriched'])
W.columns=[f"{b}_{a}" for a,b in W.columns]
W.insert(0,'n_edges',T.groupby('net_pair').n_edges.first())
W.to_csv('network_pair_wide.csv')

# 2. concordance
names=list(D)
conc=[]
for i in range(4):
    for j in range(i+1,4):
        a,b=D[names[i]].set_index('edge_idx').beta,D[names[j]].set_index('edge_idx').beta
        r_e,p_e=stats.spearmanr(a,b)
        ma=T[T.dataset==names[i]].set_index('net_pair').mean_beta; mb=T[T.dataset==names[j]].set_index('net_pair').mean_beta.loc[ma.index]
        r_n,p_n=stats.spearmanr(ma,mb)
        # sign agreement at UKBB/ref FDR-sig edges
        sa=D[names[i]].set_index('edge_idx'); sb=D[names[j]].set_index('edge_idx')
        conc.append(dict(a=names[i],b=names[j],edge_beta_spearman=r_e,edge_p=p_e,netpair_meanbeta_spearman=r_n,netpair_p=p_n,
                         sign_agree_all_edges=100*(np.sign(a)==np.sign(b)).mean()))
C=pd.DataFrame(conc); C.to_csv('cross_dataset_concordance.csv',index=False); print(C.round(4).to_string())

# 3. HCP-YA sig edges vs UKBB/MDD
out=[]
u=D['UKBB'].set_index('edge_idx'); m=D['MDD_China'].set_index('edge_idx')
for k in ['HCPYA_MDE','HCPYA_ASR']:
    s=D[k][D[k].pfdr<.05]
    for _,r in s.iterrows():
        e=r.edge_idx
        out.append(dict(hcp_def=k,edge_idx=e,nodes=f"{r.comp_i}-{r.comp_j}",net_pair=r.net_pair,hcp_beta=r.beta,
          ukbb_beta=u.beta[e],ukbb_pfdr=u.pfdr[e],ukbb_same_sign=np.sign(u.beta[e])==np.sign(r.beta),
          mdd_beta=m.beta[e],mdd_p=m.p[e],mdd_same_sign=np.sign(m.beta[e])==np.sign(r.beta)))
H=pd.DataFrame(out); H.to_csv('hcpya_sig_edges_vs_ukbb_mdd.csv',index=False); print(H.round(4).to_string())
# MDD sig edges
s=D['MDD_China'][D['MDD_China'].pfdr<.05]
print(s.assign(uk_beta=lambda x:u.beta[x.edge_idx].values,uk_pfdr=lambda x:u.pfdr[x.edge_idx].values).round(4).to_string())
import pickle; pickle.dump((D,T),open('state.pkl','wb'))
