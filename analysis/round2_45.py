import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import sys; sys.path.insert(0,BASE)
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm
BASE=BASE
y=meta["y"].values; g=meta["participant_id"].values; uq=np.unique(g)
MARK=[c for c in ["T_cell","B_cell","NK","Neutrophil","Erythroid","Platelet"] if c in meta.columns]

print("="*74); print("POINT 4: SHOW THE REDUNDANCY DIRECTLY"); print("="*74)
# how much of the ACS score is explained by composition?
Xc=sm.add_constant(meta[MARK])
r=sm.OLS(meta["acs_z"].values, Xc).fit()
print(f"\n  Regressing the ACS score on composition: R2 = {r.rsquared:.3f}")
print(f"  (adj R2 = {r.rsquared_adj:.3f}) -> composition explains {100*r.rsquared:.0f}% of signature variance")
print("\n  Partial correlation of each lineage with the ACS score:")
for c in MARK:
    rho,pv=stats.spearmanr(meta[c],meta["acs_z"])
    print(f"    {c:12s} rho={rho:+.3f}  p={pv:.2e}")

# does composition residualised on ACS retain association with outcome?
res = r.resid  # not needed; residualise composition instead
print("\n  Composition residualised on the ACS score, then tested against outcome:")
Rcols=[]
for c in MARK:
    rr=sm.OLS(meta[c].values, sm.add_constant(meta[["acs_z"]])).fit()
    meta[c+"_res"]=rr.resid; Rcols.append(c+"_res")
Br=sm.add_constant(meta[["acs_z"]+Rcols])
f=sm.Logit(y,Br).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
idx=[Br.columns.get_loc(c) for c in Rcols]
R=np.zeros((len(idx),Br.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
b,V=f.params.values,f.cov_params().values
W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
print(f"    joint Wald on residualised composition = {W:.2f} df={len(idx)} p={stats.chi2.sf(W,len(idx)):.4f}")
aonly=roc_auc_score(y,sm.Logit(y,sm.add_constant(meta[['acs_z']])).fit(disp=0).predict(sm.add_constant(meta[['acs_z']])))
ares=roc_auc_score(y,f.predict(Br))
print(f"    in-sample AUC: ACS {aonly:.4f} -> ACS + residualised composition {ares:.4f}")

print("\n"+"="*74); print("POINT 5: POWER ON AN INTERPRETABLE SCALE"); print("="*74)
def cv(cols,reps=10,seed=7):
    rng=np.random.default_rng(seed); out=[]
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=5); oof=np.full(len(y),np.nan)
        for tr,te in gk.split(meta,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=meta.iloc[tr][cols].values.astype(float); Xte=meta.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                oof[te]=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add"))
            except Exception: continue
        ok=~np.isnan(oof)
        if ok.sum()>50: out.append(roc_auc_score(y[ok],oof[ok]))
    return np.array(out)
base=cv(["acs_z"])
print(f"\n  base CV-AUC = {base.mean():.4f}")
print(f"  {'synthetic beta':>14} {'true in-sample dAUC':>20} {'detected CV dAUC':>18} {'detect rate':>12}")
rng=np.random.default_rng(5)
for eff in [0.0,0.1,0.2,0.3,0.4,0.6]:
    meta["_s"]=rng.normal(size=len(meta))+eff*y
    A=sm.add_constant(meta[["acs_z"]]); B2=sm.add_constant(meta[["acs_z","_s"]])
    ta=roc_auc_score(y,sm.Logit(y,A).fit(disp=0).predict(A))
    tb=roc_auc_score(y,sm.Logit(y,B2).fit(disp=0).predict(B2))
    a=cv(["acs_z","_s"]); n=min(len(a),len(base)); d=a[:n]-base[:n]
    print(f"  {eff:>14.1f} {tb-ta:>+20.4f} {d.mean():>+18.4f} {100*(d>0).mean():>11.0f}%")
print("\n  -> read the smallest TRUE dAUC the design reliably detects from this table")
