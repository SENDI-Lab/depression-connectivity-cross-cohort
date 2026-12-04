"""Permutation version of the discovery-replication test: meta-analyze MDD-China + HCP-YA lifetime MDE
(random effects, FDR across 1,378 edges), then count how many selected edges have the same sign as, and are
FDR-significant in, UKBB. Null: pair the i-th MDD-China permutation with the i-th HCP-YA permutation
(labels permuted within site / by whole families), using the observed standard errors. This respects the
dependence among connections, which the binomial test does not."""
import numpy as np, pandas as pd, os
from scipy import stats
H=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(H,'..')
def fdr(p):
    n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out
obs=pd.read_csv(os.path.join(H,'meta_edges_sens_noUKBB.csv'))
md=pd.read_csv(os.path.join(P,'mdd_china_within_dataset_edgewise_stats.csv')).sort_values('edge_idx')
se_md=np.abs(md.beta_full.values)/stats.t.isf(np.clip(md.p_full.values,1e-300,1-1e-12)/2,531)
hc=pd.read_csv(os.path.join(P,'hcp_ya_family_bmi','hcp_ya_family_bmi_edgewise.csv')); hc=hc[(hc.model=='M1_LMM_family')&(hc.definition=='Lifetime_MDE')].sort_values('edge_idx')
se_hc=hc.se.values
uk=pd.read_csv(os.path.join(P,'depression_definitions_vs_healthy_edgewise_stats.csv')); uk=uk[uk.definition=='Anhedonia_plus_Depmood'].sort_values('edge_idx')
ukb=uk.beta_group_adj.values; ukq=uk.p_fdr.values
def meta2(b1,s1,b2,s2):
    B=np.stack([b1,b2]); S=np.stack([s1,s2]); W=1/S**2; bf=(W*B).sum(0)/W.sum(0); Q=(W*(B-bf)**2).sum(0); C=W.sum(0)-(W**2).sum(0)/W.sum(0)
    tau2=np.maximum(0,(Q-1)/C); Wr=1/(S**2+tau2); br=(Wr*B).sum(0)/Wr.sum(0); ser=np.sqrt(1/Wr.sum(0)); return br, fdr(2*stats.norm.sf(np.abs(br/ser)))
def stat(br,q):
    sel=q<.05; same=np.sign(br[sel])==np.sign(ukb[sel]); return sel.sum(), same.sum(), (same&(ukq[sel]<.05)).sum()
o_sel,o_same,o_rep=stat(obs.beta_random.values,obs.q_random.values)
Nm=np.load(os.path.join(H,'perm_nulls','MDD-China.npy')); Nh=np.concatenate([np.load(os.path.join(H,'perm_nulls',f'HCP-YA MDE_{s}.npy')) for s in range(1,5)])
null=np.array([stat(*meta2(Nm[i],se_md,Nh[i],se_hc)) for i in range(len(Nm))])
k=len(null)
res=dict(observed_selected=int(o_sel),observed_same_sign_UKBB=int(o_same),observed_replicated_FDR_UKBB=int(o_rep),
  null_mean_selected=null[:,0].mean(),p_selected=((null[:,0]>=o_sel).sum()+1)/(k+1),
  null_mean_replicated=null[:,2].mean(),null95_replicated=np.quantile(null[:,2],.95),p_replicated=((null[:,2]>=o_rep).sum()+1)/(k+1),
  null_mean_same=null[:,1].mean(),p_same=((null[:,1]>=o_same).sum()+1)/(k+1),
  pct_perms_with_any_selected=100*(null[:,0]>0).mean())
pd.Series(res).to_csv(os.path.join(H,'permutation_replication_test.csv')); print(pd.Series(res).round(4))
