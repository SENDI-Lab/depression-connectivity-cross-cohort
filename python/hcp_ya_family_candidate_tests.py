"""248-candidate test (edges FDR-sig in UKBB and same sign in MDD-China) in HCP-YA, family LMM,
for lifetime MDE (binary), lifetime symptom count (continuous) and ASR DSM depression T (continuous).
FDR across the 248 candidates. Predictor is mean-centred; covariates age, age^2, sex (+ family random intercept)."""
import numpy as np, pandas as pd, os
H=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(H,'..')
src=open(os.path.join(H,'hcp_ya_family_bmi_models.py')).read().split("sex=(T.Sex")[0]; exec(src)
sex=(T.Sex.astype(str).str.upper().str[0]=='M').astype(float).values; age=T.Age_in_Yrs.values.astype(float); fam=T.Family_ID.astype(str).values
cand=pd.read_csv(os.path.join(P,'hcp_ya_candidate_edges_from_ukbb_mdd_overlap.csv')); ci=cand.edge_idx.values-1
uk=np.sign(cand.ukbb_beta.values)
preds={'SSAGA_Depressive_Ep (MDE yes vs no)':(T.SSAGA_Depressive_Ep.isin([1,5]).values,(T.SSAGA_Depressive_Ep==5).values.astype(float)),
       'SSAGA_Depressive_Sx (symptom count)':(T.SSAGA_Depressive_Sx.notna().values,T.SSAGA_Depressive_Sx.values.astype(float)),
       'DSM_Depr_T (ASR T-score)':(T.DSM_Depr_T.notna().values,T.DSM_Depr_T.values.astype(float))}
rows=[]; out=[]
for nm,(m,x) in preds.items():
    a=age[m]-age[m].mean(); a2=a**2-(a**2).mean(); xc=x[m]-x[m].mean()
    X=np.c_[np.ones(m.sum()),xc,a,a2,sex[m]]
    for model,l in [('OLS',False),('LMM_family',True)]:
        r=fit(F[m][:,ci],X,fam[m],l); q=fdr(r.p.values)
        rows.append(dict(phenotype=nm,model=model,n=int(m.sum()),n_sig_fdr_within_248=int((q<.05).sum()),n_nominal=int((r.p<.05).sum()),
                         same_sign_as_UKBB=int((np.sign(r.beta.values)==uk).sum())))
        out.append(r.assign(edge_idx=cand.edge_idx.values,q_within_248=q,phenotype=nm,model=model))
S=pd.DataFrame(rows); S.to_csv(os.path.join(H,'hcp_ya_family_candidate_tests_summary.csv'),index=False); print(S.to_string(index=False))
pd.concat(out).to_csv(os.path.join(H,'hcp_ya_family_candidate_tests_edges.csv'),index=False)
from scipy import stats
for _,r in S[S.model=='LMM_family'].iterrows(): print(r.phenotype,'sign binomial p=%.2g'%stats.binomtest(r.same_sign_as_UKBB,248,.5,alternative='greater').pvalue)
