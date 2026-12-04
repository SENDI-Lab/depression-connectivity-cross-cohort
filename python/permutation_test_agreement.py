"""
Permutation test of cross-cohort agreement (edge-level and network-level Spearman rho between
group-effect maps). For each comparison, group labels are permuted in ONE cohort while the other
cohort's effect map is held fixed; this keeps the dependence among connections intact.
 - MDD-China: Dx permuted within site; OLS with age, age^2, sex, site dummies.
 - HCP-YA:   labels permuted by whole families, within blocks of families of equal size
             (Winkler et al. 2015-style exchangeability); family random-intercept LMM.
One-sided p = (#null >= observed + 1) / (nperm + 1).
"""
import numpy as np, pandas as pd, os, sys, time
from scipy import stats
H=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(H,'..')
MODE=sys.argv[1]; NPERM=1000
SEED=int(sys.argv[3]) if len(sys.argv)>3 else 0
rng=np.random.default_rng(2026+SEED)
NULLDIR=os.path.join(H,'perm_nulls'); os.makedirs(NULLDIR,exist_ok=True)
lab=pd.read_csv(os.path.join(P,'sfnc_network_labels.csv')); order=['SCN','ADN','SMN','VSN','CCN','DMN','CBN']
pair=np.array(['-'.join(sorted([a,b],key=order.index)) for a,b in zip(lab.net_i,lab.net_j)]); up=np.unique(pair)
P_=np.stack([(pair==u) for u in up]).astype(float); P_/=P_.sum(1,keepdims=True)   # 28 x 1378 averaging matrix
def rho_e(a,b): return stats.spearmanr(a,b)[0]
def rho_n(a,b): return stats.spearmanr(P_@a,P_@b)[0]
# fixed maps
uk=pd.read_csv(os.path.join(P,'depression_definitions_vs_healthy_edgewise_stats.csv')); uk=uk[uk.definition=='Anhedonia_plus_Depmood'].sort_values('edge_idx').beta_group_adj.values
# ---- MDD-China participant data
d=pd.read_csv(os.path.join(P,'mdd_china_demo.csv')); X=np.loadtxt(os.path.join(P,'mdd_china_sfnc.csv'),delimiter=',')
v=d[['Age','Sex','Dx']].notna().all(1).values; d=d[v].reset_index(drop=True); Fm=X[v]
a=d.Age.values-d.Age.mean(); a2=a**2-(a**2).mean(); sd=pd.get_dummies(d.Site.astype(int),drop_first=True).values.astype(float)
Cm=np.c_[np.ones(len(d)),a,a2,d.Sex.values,sd]
def mdd_beta(g):
    Xf=np.c_[Cm[:,:1],g,Cm[:,1:]]; return np.linalg.lstsq(Xf,Fm,rcond=None)[0][1]
md_obs=mdd_beta(d.Dx.values.astype(float))
md_saved=pd.read_csv(os.path.join(P,'mdd_china_within_dataset_edgewise_stats.csv')).sort_values('edge_idx').beta_full.values
print('MDD-China recomputed vs saved beta: max abs diff %.2e'%np.abs(md_obs-md_saved).max())
site=d.Site.values
def perm_within_site(g):
    g=g.copy()
    for s in np.unique(site): i=np.where(site==s)[0]; g[i]=rng.permutation(g[i])
    return g
# ---- HCP-YA
src=open(os.path.join(P,'hcp_ya_family_bmi','hcp_ya_family_bmi_models.py')).read().split("sex=(T.Sex")[0]; exec(src)
sex=(T.Sex.astype(str).str.upper().str[0]=='M').astype(float).values; age=T.Age_in_Yrs.values.astype(float); bmi=T.BMI.values.astype(float); fam=T.Family_ID.astype(str).values
defs={'HCP-YA MDE':(T.SSAGA_Depressive_Ep.isin([1,5]).values,(T.SSAGA_Depressive_Ep==5).values.astype(float)),
      'HCP-YA ASR':(((T.DSM_Depr_T>=70)|(T.DSM_Depr_T<65)).values,(T.DSM_Depr_T>=70).values.astype(float))}
def fit_fast(Y,X,fm):   # same REML profile, coarser lambda grid for speed
    n,p=X.shape; codes,fid=np.unique(fm,return_inverse=True); nf=np.bincount(fid); best=None
    for lam in np.r_[0,np.logspace(-2,1,16)]:
        aa=1-1/np.sqrt(1+lam*nf)
        def Ht(A):
            mean=np.zeros((len(codes),A.shape[1])); np.add.at(mean,fid,A); mean/=nf[:,None]; return A-aa[fid][:,None]*mean[fid]
        Xs=Ht(X); Ys=Ht(Y); XtX=Xs.T@Xs; B=np.linalg.solve(XtX,Xs.T@Ys); s2=((Ys-Xs@B)**2).sum(0)/(n-p)
        reml=-0.5*((n-p)*np.log(s2)+np.log(1+lam*nf).sum()+np.linalg.slogdet(XtX)[1])
        if best is None: best=[reml,B[1].copy()]
        else: m=reml>best[0]; best[0]=np.where(m,reml,best[0]); best[1][m]=B[1][m]
    return best[1]
hcp={}
for nm,(mask,grp) in defs.items():
    m=mask&~np.isnan(bmi); aa=age[m]-age[m].mean(); aa2=aa**2-(aa**2).mean()
    C=np.c_[np.ones(m.sum()),aa,aa2,sex[m]]; fm=fam[m]; Y=F[m]; g=grp[m]
    codes,fid=np.unique(fm,return_inverse=True); members=[np.where(fid==k)[0] for k in range(len(codes))]
    sizes=np.array([len(x) for x in members])
    def perm(g=g,members=members,sizes=sizes):
        gp=np.empty_like(g)
        for s in np.unique(sizes):
            fams=np.where(sizes==s)[0]; src_=rng.permutation(fams)
            for dst,sr in zip(fams,src_): gp[members[dst]]=g[members[sr]]
        return gp
    beta=lambda gg,C=C,Y=Y,fm=fm: fit_fast(Y,np.c_[C[:,:1],gg,C[:,1:]],fm)
    hcp[nm]=dict(obs=beta(g),perm=perm,beta=beta,g=g)
    print(nm,'families',len(codes))

fixed={'UKBB':uk,'MDD-China':md_obs}
if MODE=='mdd':
    null=np.stack([mdd_beta(perm_within_site(d.Dx.values.astype(float))) for _ in range(NPERM)]); np.save(os.path.join(NULLDIR,'MDD-China.npy'),null)
elif MODE=='hcp':      # python permutation_test_agreement.py hcp "HCP-YA MDE" SEED NCHUNK
    nm=sys.argv[2]; n=int(sys.argv[4]); null=np.stack([hcp[nm]['beta'](hcp[nm]['perm']()) for _ in range(n)])
    np.save(os.path.join(NULLDIR,f'{nm}_{SEED}.npy'),null)
elif MODE=='summary':
    import glob
    nulls={'MDD-China':np.load(os.path.join(NULLDIR,'MDD-China.npy'))}
    for nm in hcp: nulls[nm]=np.concatenate([np.load(f) for f in [os.path.join(NULLDIR,f'{nm}_{s}.npy') for s in range(1,5)]])
    obsd={'MDD-China':md_obs,**{nm:hcp[nm]['obs'] for nm in hcp}}
    res=[]
    for A_,B_ in [('UKBB','MDD-China')]+[(a,b) for a in ['UKBB','MDD-China'] for b in hcp]:
        re=rho_e(fixed[A_],obsd[B_]); rn=rho_n(fixed[A_],obsd[B_]); N=nulls[B_]
        ne=np.array([rho_e(fixed[A_],x) for x in N]); nn=np.array([rho_n(fixed[A_],x) for x in N]); k=len(N)
        res.append(dict(comparison=f'{A_} vs {B_}',permuted=B_,nperm=k,rho_edge=re,p_perm_edge=((ne>=re).sum()+1)/(k+1),null_mean_edge=ne.mean(),null95_edge=np.quantile(ne,.95),
                        rho_network=rn,p_perm_network=((nn>=rn).sum()+1)/(k+1),null95_network=np.quantile(nn,.95)))
    R=pd.DataFrame(res); R.to_csv(os.path.join(H,'permutation_test_agreement.csv'),index=False); print(R.round(4).to_string(index=False))
