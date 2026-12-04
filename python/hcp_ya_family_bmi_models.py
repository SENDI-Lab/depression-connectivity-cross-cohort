"""
HCP-YA depression vs control sFNC with family structure (and BMI).

Models, per depression definition (Lifetime MDE; ASR clinical range):
  M0  OLS : edge ~ group + age + age^2 + sex                    (original, replication check)
  M1  LMM : edge ~ group + age + age^2 + sex + (1 | Family_ID)  (matches MDD-China covariates)
  M2  LMM : M1 + BMI                                            (main model, per Matt)
LMM = linear mixed model with a family random intercept, fit by REML.
REML is profiled over the variance ratio lambda = var(family)/var(residual)
on a grid, per edge (exact GLS given lambda; family-block transform).
Residual df = n - p (approximation). BH-FDR across 1,378 edges.
Inputs: MASTERDATABASE_HCP_YA_sFNC_DepressionOnly_with_Family_ID.mat (sFNC, read via h5py)
        hcp_ya_covariates_with_family.csv (exported from the same file's Table)
"""
import numpy as np, pandas as pd, h5py, os
from scipy import stats
HERE=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(HERE,'..')
T=pd.read_csv(os.path.join(P,'hcp_ya_covariates_with_family.csv'))
f=h5py.File(os.path.join(P,'MASTERDATABASE_HCP_YA_sFNC_DepressionOnly_with_Family_ID.mat'),'r')
g=f['MASTERDATABASE_HCP_YA_sFNC']
runs=np.stack([g[k][()] for k in ['sFNC1_LR','sFNC1_RL','sFNC2_LR','sFNC2_R']])  # 4 x 53 x 53 x N (h5 order)
M=np.nanmean(runs,axis=0)                      # 53 x 53 x N ; M[j,i,s] = MATLAB(s,i,j)
N=M.shape[2]; assert N==len(T)
iu=[(i,j) for i in range(52) for j in range(i+1,53)]   # i-major, same as project convention
F=np.stack([M[j,i,:] for i,j in iu],axis=1)            # N x 1378

def fdr(p):
    n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out

def fit(Y,X,fam,lmm=True):
    n,p=X.shape; lam_grid=np.r_[0,np.logspace(-3,1.5,70)] if lmm else np.r_[0.0]
    codes,fid=np.unique(fam,return_inverse=True); nf=np.bincount(fid)
    best=None
    for lam in lam_grid:
        a=1-1/np.sqrt(1+lam*nf)                       # per family shrink of the family mean
        def H(A):
            mean=np.zeros((len(codes),A.shape[1])); np.add.at(mean,fid,A); mean/=nf[:,None]
            return A-a[fid][:,None]*mean[fid]
        Xs=H(X); Ys=H(Y)
        XtX=Xs.T@Xs; XtXi=np.linalg.inv(XtX); B=XtXi@Xs.T@Ys
        rss=((Ys-Xs@B)**2).sum(0); s2=rss/(n-p)
        reml=-0.5*((n-p)*np.log(s2)+np.log(1+lam*nf).sum()+np.linalg.slogdet(XtX)[1])
        if best is None:
            best=dict(reml=reml,B=B,s2=s2,XtXi=np.repeat(XtXi[None],Y.shape[1],0),lam=np.full(Y.shape[1],lam))
        else:
            m=reml>best['reml']
            best['reml']=np.where(m,reml,best['reml']); best['B'][:,m]=B[:,m]; best['s2']=np.where(m,s2,best['s2'])
            best['XtXi'][m]=XtXi; best['lam'][m]=lam
    beta=best['B'][1]; se=np.sqrt(best['s2']*best['XtXi'][:,1,1]); dof=n-p
    t=beta/se; pv=2*stats.t.sf(np.abs(t),dof)
    return pd.DataFrame(dict(beta=beta,se=se,t=t,p=pv,q=fdr(pv),lam=best['lam']))

sex=(T.Sex.astype(str).str.upper().str[0]=='M').astype(float).values
age=T.Age_in_Yrs.values.astype(float); bmi=T.BMI.values.astype(float); fam=T.Family_ID.astype(str).values
defs={'Lifetime_MDE':(T.SSAGA_Depressive_Ep.isin([1,5]).values,(T.SSAGA_Depressive_Ep==5).values.astype(float)),
      'ASR_Clinical_Range':(((T.DSM_Depr_T>=70)|(T.DSM_Depr_T<65)).values,(T.DSM_Depr_T>=70).values.astype(float))}
out=[];summ=[]
for d,(mask,grp) in defs.items():
    m=mask & ~np.isnan(bmi) & ~np.isnan(age)
    a=age[m]-age[m].mean(); a2=a**2-(a**2).mean(); b=bmi[m]-bmi[m].mean()
    base=np.c_[np.ones(m.sum()),grp[m],a,a2,sex[m]]
    for name,X,l in [('M0_OLS',base,False),('M1_LMM_family',base,True),('M2_LMM_family_BMI',np.c_[base,b],True)]:
        r=fit(F[m],X,fam[m],l); r.insert(0,'edge_idx',np.arange(1,1379)); r.insert(0,'model',name); r.insert(0,'definition',d)
        out.append(r)
        summ.append(dict(definition=d,model=name,n=int(m.sum()),n_dep=int(grp[m].sum()),n_families=len(np.unique(fam[m])),
                         n_sig_fdr=int((r.q<.05).sum()),median_lambda=float(np.median(r.lam))))
R=pd.concat(out); R.to_csv(os.path.join(HERE,'hcp_ya_family_bmi_edgewise.csv'),index=False)
S=pd.DataFrame(summ); S.to_csv(os.path.join(HERE,'hcp_ya_family_bmi_summary.csv'),index=False); print(S.to_string(index=False))
