import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm

y=meta["y"].values; g=meta["participant_id"].values; uq=np.unique(g)
MARK=[c for c in ["T_cell","B_cell","NK","Neutrophil","Erythroid","Platelet"] if c in meta.columns]
tp=pd.to_numeric(meta['bin'],errors='coerce'); meta['_tp']=tp.fillna(tp.median())
INTER=[]
for c in MARK:
    meta[c+'_x_tp']=meta[c]*meta['_tp']; INTER.append(c+'_x_tp')

A=sm.add_constant(meta[['acs_z','_tp']+MARK])
B=sm.add_constant(meta[['acs_z','_tp']+MARK+INTER])

def wald(Bm, terms):
    f=sm.Logit(y,Bm).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
    idx=[Bm.columns.get_loc(t) for t in terms]
    R=np.zeros((len(idx),Bm.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    b=f.params.values; V=f.cov_params().values
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    return W, stats.chi2.sf(W,len(idx))

W_obs,p_obs = wald(B, INTER)
print(f"OBSERVED composition x timepoint: Wald={W_obs:.2f} df={len(INTER)} p={p_obs:.5f}\n")

# --- TEST 1: permutation null. Permute outcome at participant level, recompute the
#     SAME clustered Wald. If p=0.0014 is real, observed should be extreme in this null.
print("=== TEST 1: participant-level permutation null for the interaction Wald ===")
rng=np.random.default_rng(23); plab={p:y[g==p][0] for p in uq}
null=[]
for i in range(500):
    perm=rng.permutation(list(plab.values())); mp=dict(zip(uq,perm))
    yy=np.array([mp[p] for p in g])
    try:
        f=sm.Logit(yy,B).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
        idx=[B.columns.get_loc(t) for t in INTER]
        R=np.zeros((len(idx),B.shape[1]))
        for k,j in enumerate(idx): R[k,j]=1
        b=f.params.values; V=f.cov_params().values
        null.append(float(b@R.T@np.linalg.inv(R@V@R.T)@R@b))
    except Exception: continue
null=np.array(null)
emp_p=(null>=W_obs).mean()
print(f"  null Wald: mean={null.mean():.2f} 95th pct={np.percentile(null,95):.2f} (chi2_6 95th = {stats.chi2.ppf(.95,6):.2f})")
print(f"  EMPIRICAL p for observed Wald {W_obs:.2f} = {emp_p:.4f}  (n_perm={len(null)})")
if null.mean() > 9: print("  !! null mean far above df=6 -> the clustered Wald is itself miscalibrated here")

# --- TEST 2: does it predict out of sample? ---
print("\n=== TEST 2: out-of-sample value of the interaction ===")
def cv(cols, reps=20, folds=5):
    rng2=np.random.default_rng(5); out=[]
    for r in range(reps):
        order=rng2.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        grp=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=folds)
        oof=np.full(len(y),np.nan)
        for tr,te in gk.split(meta,y,groups=grp):
            if y[tr].sum()<5: continue
            try:
                Xtr=sm.add_constant(meta.iloc[tr][cols])
                Xte=sm.add_constant(meta.iloc[te][cols],has_constant='add')
                m=sm.Logit(y[tr],Xtr).fit(disp=0); oof[te]=m.predict(Xte)
            except Exception: continue
        ok=~np.isnan(oof)
        if ok.sum()>50 and y[ok].sum()>5: out.append(roc_auc_score(y[ok],oof[ok]))
    return np.array(out)
base=cv(['acs_z','_tp']+MARK); full=cv(['acs_z','_tp']+MARK+INTER)
n=min(len(base),len(full)); d=full[:n]-base[:n]
print(f"  CV-AUC without interaction = {base.mean():.4f}")
print(f"  CV-AUC with    interaction = {full.mean():.4f}")
print(f"  dAUC = {d.mean():+.4f}  95% CI [{np.percentile(d,2.5):+.4f}, {np.percentile(d,97.5):+.4f}]  helps {100*(d>0).mean():.0f}%")

# --- TEST 3: is it driven by a few participants? leave-one-participant-out on the Wald
print("\n=== TEST 3: stability (leave-one-participant-out influence on the Wald) ===")
ws=[]
for p in uq[:60]:
    keep=g!=p
    try:
        Bk=sm.add_constant(meta.loc[keep,['acs_z','_tp']+MARK+INTER])
        f=sm.Logit(y[keep],Bk).fit(cov_type="cluster",cov_kwds={"groups":g[keep]},disp=0)
        idx=[Bk.columns.get_loc(t) for t in INTER]
        R=np.zeros((len(idx),Bk.shape[1]))
        for k,j in enumerate(idx): R[k,j]=1
        b=f.params.values; V=f.cov_params().values
        ws.append(float(b@R.T@np.linalg.inv(R@V@R.T)@R@b))
    except Exception: continue
ws=np.array(ws)
print(f"  Wald over 60 leave-one-participant-out fits: min={ws.min():.2f} median={np.median(ws):.2f} max={ws.max():.2f}")
print(f"  fraction still significant (>chi2_6 95th={stats.chi2.ppf(.95,6):.2f}): {(ws>stats.chi2.ppf(.95,6)).mean():.2f}")
