"""Network-level (28 pairs), cross-dataset concordance, 4 exploratory edges and
248-candidate test for HCP-YA under the family (M1) and family+BMI (M2) models.
Reuses fit() from hcp_ya_family_bmi_models.py."""
import numpy as np, pandas as pd, os, sys
from scipy import stats
HERE=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(HERE,'..'); sys.argv=['x']
src=open(os.path.join(HERE,'hcp_ya_family_bmi_models.py')).read().split("sex=(T.Sex")[0]; exec(src)
sex=(T.Sex.astype(str).str.upper().str[0]=='M').astype(float).values
age=T.Age_in_Yrs.values.astype(float); bmi=T.BMI.values.astype(float); fam=T.Family_ID.astype(str).values
lab=pd.read_csv(os.path.join(P,'sfnc_network_labels.csv')); order=['SCN','ADN','SMN','VSN','CCN','DMN','CBN']
pair=np.array(['-'.join(sorted([a,b],key=order.index)) for a,b in zip(lab.net_i,lab.net_j)]); pairs=sorted(set(pair),key=lambda s:(order.index(s.split('-')[0]),order.index(s.split('-')[1])))
Fn=np.stack([F[:,pair==p].mean(1) for p in pairs],1)
defs={'Lifetime_MDE':(T.SSAGA_Depressive_Ep.isin([1,5]).values,(T.SSAGA_Depressive_Ep==5).values.astype(float)),
      'ASR_Clinical_Range':(((T.DSM_Depr_T>=70)|(T.DSM_Depr_T<65)).values,(T.DSM_Depr_T>=70).values.astype(float))}
net=[]; 
for d,(mask,grp) in defs.items():
    m=mask&~np.isnan(bmi); a=age[m]-age[m].mean(); a2=a**2-(a**2).mean(); b=bmi[m]-bmi[m].mean()
    base=np.c_[np.ones(m.sum()),grp[m],a,a2,sex[m]]
    for name,X,l in [('M0_OLS',base,False),('M1_LMM_family',base,True),('M2_LMM_family_BMI',np.c_[base,b],True)]:
        r=fit(Fn[m],X,fam[m],l); dof=m.sum()-X.shape[1]; tc=stats.t.ppf(.975,dof)
        r['ci_low']=r.beta-tc*r.se; r['ci_high']=r.beta+tc*r.se
        r.insert(0,'network_pair',pairs); r.insert(0,'model',name); r.insert(0,'definition',d); net.append(r)
N=pd.concat(net); N.to_csv(os.path.join(HERE,'hcp_ya_family_bmi_network_level.csv'),index=False)
print(N[N.q<.05][['definition','model','network_pair','beta','ci_low','ci_high','p','q']].round(4).to_string(index=False))
k=N[N.network_pair.isin(['SCN-SMN','SCN-VSN','SCN-CCN','CCN-DMN'])&(N.model!='M0_OLS')]
print(k[['definition','model','network_pair','beta','ci_low','ci_high','p','q']].round(4).to_string(index=False))
# edge-level follow-ups
E=pd.read_csv(os.path.join(HERE,'hcp_ya_family_bmi_edgewise.csv'))
uk=pd.read_csv(os.path.join(P,'depression_definitions_vs_healthy_edgewise_stats.csv')); uk=uk[uk.definition=='Anhedonia_plus_Depmood'].set_index('edge_idx')
md=pd.read_csv(os.path.join(P,'mdd_china_within_dataset_edgewise_stats.csv')).set_index('edge_idx')
rows=[]
for d in defs:
  for mod in ['M0_OLS','M1_LMM_family','M2_LMM_family_BMI']:
    e=E[(E.definition==d)&(E.model==mod)].set_index('edge_idx')
    nb=pd.Series(e.beta.values,index=e.index).groupby(pair).mean()
    ukn=uk.beta_group_adj.groupby(pair).mean(); mdn=md.beta_full.groupby(pair).mean()
    rows.append(dict(definition=d,model=mod,edge_rho_UKBB=stats.spearmanr(e.beta,uk.beta_group_adj)[0],edge_rho_MDD=stats.spearmanr(e.beta,md.beta_full)[0],
      net_rho_UKBB=stats.spearmanr(nb,ukn.loc[nb.index])[0],net_rho_MDD=stats.spearmanr(nb,mdn.loc[nb.index])[0],
      sign_UKBB=100*(np.sign(e.beta)==np.sign(uk.beta_group_adj)).mean(),sign_MDD=100*(np.sign(e.beta)==np.sign(md.beta_full)).mean()))
C=pd.DataFrame(rows); C.to_csv(os.path.join(HERE,'hcp_ya_family_bmi_concordance.csv'),index=False); print(C.round(3).to_string(index=False))
# 4 edges
dof={'Lifetime_MDE':808-5,'ASR_Clinical_Range':796-5}
for mod in ['M1_LMM_family','M2_LMM_family_BMI']:
  for d in defs:
    e=E[(E.definition==d)&(E.model==mod)].set_index('edge_idx').loc[[207,208,209,1048]]
    tc=stats.t.ppf(.975,dof[d]-(1 if 'BMI' in mod else 0))
    print(mod,d,'; '.join(f"{i}: {r.beta:.3f} [{r.beta-tc*r.se:.3f}, {r.beta+tc*r.se:.3f}] q={r.q:.3f}" for i,r in e.iterrows()))
# 248 candidate test (Lifetime MDE only), FDR within candidates
cand=pd.read_csv(os.path.join(P,'hcp_ya_candidate_edges_from_ukbb_mdd_overlap.csv')).edge_idx.values
for mod in ['M0_OLS','M1_LMM_family','M2_LMM_family_BMI']:
    e=E[(E.definition=='Lifetime_MDE')&(E.model==mod)].set_index('edge_idx').loc[cand]
    q=fdr(e.p.values); print('248-candidate',mod,'sig:',int((q<.05).sum()),'same sign as UKBB:',int((np.sign(e.beta.values)==np.sign(uk.loc[cand].beta_group_adj.values)).sum()))
