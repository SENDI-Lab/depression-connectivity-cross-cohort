"""
Cross-cohort meta-analysis of depression-vs-control sFNC effects
(same approach as Hamilton et al. 2026: analyze each cohort separately, then meta-analyze).

Per edge (1,378; FDR across edges) and per network pair (28; FDR across pairs):
  - fixed-effect (inverse variance) and DerSimonian-Laird random-effects pooled beta
  - Cochran's Q, I^2 (heterogeneity)
Primary set: UKBB anhedonia+depressed mood, MDD-China, HCP-YA lifetime MDE (family LMM).
Sensitivity: (a) HCP-YA ASR instead of lifetime MDE; (b) leave UKBB out.
SEs for UKBB / MDD-China edges are back-calculated from beta and two-sided p (t with model df);
network-level and HCP-YA SEs come directly from the models. Betas are on the same scale
(difference in Pearson-r connectivity; identical covariates except site/family).
"""
import numpy as np, pandas as pd, os
from scipy import stats
H=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(H,'..')
def fdr(p):
    p=np.asarray(p); n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out
def se_from(beta,p,dof):
    p=np.clip(p,1e-300,1-1e-12); t=stats.t.isf(p/2,dof); return np.abs(beta)/t
lab=pd.read_csv(os.path.join(P,'sfnc_network_labels.csv')); order=['SCN','ADN','SMN','VSN','CCN','DMN','CBN']
pair=np.array(['-'.join(sorted([a,b],key=order.index)) for a,b in zip(lab.net_i,lab.net_j)])
# ---- edge-level inputs
uk=pd.read_csv(os.path.join(P,'depression_definitions_vs_healthy_edgewise_stats.csv')); uk=uk[uk.definition=='Anhedonia_plus_Depmood'].sort_values('edge_idx')
md=pd.read_csv(os.path.join(P,'mdd_china_within_dataset_edgewise_stats.csv')).sort_values('edge_idx')
hc=pd.read_csv(os.path.join(P,'hcp_ya_family_bmi','hcp_ya_family_bmi_edgewise.csv')); hc=hc[hc.model=='M1_LMM_family']
E={'UKBB':(uk.beta_group_adj.values,se_from(uk.beta_group_adj.values,uk.p_raw.values,(4893+15477)-8)),
   'MDD-China':(md.beta_full.values,se_from(md.beta_full.values,md.p_full.values,539-8)),
   'HCP-YA MDE':(hc[hc.definition=='Lifetime_MDE'].sort_values('edge_idx').beta.values,hc[hc.definition=='Lifetime_MDE'].sort_values('edge_idx').se.values),
   'HCP-YA ASR':(hc[hc.definition=='ASR_Clinical_Range'].sort_values('edge_idx').beta.values,hc[hc.definition=='ASR_Clinical_Range'].sort_values('edge_idx').se.values)}
# ---- network-level inputs
nw=pd.read_csv(os.path.join(P,'network_level_ancova_results.csv'))
hn=pd.read_csv(os.path.join(P,'hcp_ya_family_bmi','hcp_ya_family_bmi_network_level.csv')); hn=hn[hn.model=='M1_LMM_family']
pairs=hn[hn.definition=='Lifetime_MDE'].network_pair.values
g=lambda df,c: df[df.comparison==c].set_index('network_pair').loc[pairs]
Nw={'UKBB':(g(nw,'Anhedonia_plus_Depmood vs Healthy').beta.values,g(nw,'Anhedonia_plus_Depmood vs Healthy').se.values),
    'MDD-China':(g(nw,'MDD vs HC').beta.values,g(nw,'MDD vs HC').se.values),
    'HCP-YA MDE':tuple(hn[hn.definition=='Lifetime_MDE'].set_index('network_pair').loc[pairs][['beta','se']].values.T),
    'HCP-YA ASR':tuple(hn[hn.definition=='ASR_Clinical_Range'].set_index('network_pair').loc[pairs][['beta','se']].values.T)}
def meta(D,keys):
    B=np.stack([D[k][0] for k in keys]); S=np.stack([D[k][1] for k in keys]); W=1/S**2; k=len(keys)
    bf=(W*B).sum(0)/W.sum(0); sef=np.sqrt(1/W.sum(0)); pf=2*stats.norm.sf(np.abs(bf/sef))
    Q=(W*(B-bf)**2).sum(0); C=W.sum(0)-(W**2).sum(0)/W.sum(0); tau2=np.maximum(0,(Q-(k-1))/C)
    Wr=1/(S**2+tau2); br=(Wr*B).sum(0)/Wr.sum(0); ser=np.sqrt(1/Wr.sum(0)); pr=2*stats.norm.sf(np.abs(br/ser))
    I2=np.where(Q>0,np.maximum(0,(Q-(k-1))/Q),0)*100; pQ=stats.chi2.sf(Q,k-1)
    same=np.all(np.sign(B)==np.sign(B[0]),0)
    return pd.DataFrame(dict(beta_fixed=bf,se_fixed=sef,p_fixed=pf,q_fixed=fdr(pf),beta_random=br,se_random=ser,p_random=pr,q_random=fdr(pr),
                             tau2=tau2,Q=Q,p_Q=pQ,I2=I2,all_same_sign=same))
sets={'primary_UKBB_MDD_HCPmde':['UKBB','MDD-China','HCP-YA MDE'],'sens_HCPasr':['UKBB','MDD-China','HCP-YA ASR'],'sens_noUKBB':['MDD-China','HCP-YA MDE']}
summ=[]
for nm,keys in sets.items():
    me=meta(E,keys); me.insert(0,'edge_idx',np.arange(1,1379)); me.insert(1,'network_pair',pair)
    for k in keys: me['beta_'+k]=E[k][0]
    me.to_csv(os.path.join(H,f'meta_edges_{nm}.csv'),index=False)
    mn=meta(Nw,keys); mn.insert(0,'network_pair',pairs)
    for k in keys: mn['beta_'+k]=Nw[k][0]; mn['se_'+k]=Nw[k][1]
    mn.to_csv(os.path.join(H,f'meta_network_{nm}.csv'),index=False)
    summ.append(dict(set=nm,edges_q_fixed=int((me.q_fixed<.05).sum()),edges_q_random=int((me.q_random<.05).sum()),
        edges_q_random_samesign=int(((me.q_random<.05)&me.all_same_sign).sum()),edges_I2_gt50=int((me.I2>50).sum()),
        pairs_q_fixed=int((mn.q_fixed<.05).sum()),pairs_q_random=int((mn.q_random<.05).sum())))
    print('\n=====',nm); print(mn[mn.q_random<.05].sort_values('p_random')[['network_pair','beta_random','se_random','p_random','q_random','I2','all_same_sign']].round(4).to_string(index=False))
    print(mn.set_index('network_pair').loc[['SCN-SMN','SCN-VSN','SCN-CCN','CCN-DMN']][['beta_random','p_random','q_random','I2','p_Q']].round(4))
    print(me.set_index('edge_idx').loc[[207,208,209,1048]][['network_pair','beta_random','p_random','q_random','I2']].round(4))
S=pd.DataFrame(summ); S.to_csv(os.path.join(H,'meta_summary.csv'),index=False); print('\n',S.to_string(index=False))
