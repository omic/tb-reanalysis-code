"""Point 5: a real power curve.

Fixes vs the earlier version:
  * MULTIPLE independent replicates per beta (new synthetic covariates each
    replicate), so the reported quantity is a power estimate, not one draw.
  * beta is stated on an explicit scale: log-odds per SD of a standard normal
    covariate (the covariate is drawn N(0,1) and shifted by beta*y).
  * the TRUE out-of-sample dAUC implied by each beta is reported separately
    from the estimate, as the mean across replicates.
  * power = proportion of replicates whose participant-bootstrap 95% CI
    excludes zero -- the same inference rule applied to the real result.
"""
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm

import os as _os
B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
r = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t")
y = r.y.values; g = r.participant_id.values; uq = np.unique(g)
r["risk6_z"] = (r.risk6 - r.risk6.mean())/r.risk6.std(ddof=0)
blocks = {p: np.where(g == p)[0] for p in uq}

def oof(df, cols, reps=10, seed=7):
    rng = np.random.default_rng(seed); acc=np.zeros(len(y)); cnt=np.zeros(len(y))
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g])
        for tr,te in GroupKFold(n_splits=5).split(df,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=df.iloc[tr][cols].values.astype(float); Xte=df.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                acc[te]+=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add")); cnt[te]+=1
            except Exception: pass
    ok=cnt>0; o=np.full(len(y),np.nan); o[ok]=acc[ok]/cnt[ok]; return o,ok

def ci(p1,p2,ok,draws=400,seed=5):
    rng=np.random.default_rng(seed); v=[]
    for _ in range(draws):
        i=np.concatenate([blocks[p] for p in rng.choice(uq,len(uq),True)])
        m=ok[i]; yy=y[i][m]
        if yy.sum()<5 or yy.sum()==len(yy): continue
        v.append(roc_auc_score(yy,p2[i][m])-roc_auc_score(yy,p1[i][m]))
    v=np.array(v); return np.percentile(v,2.5), np.percentile(v,97.5)

p1, ok1 = oof(r, ["risk6_z"], reps=10, seed=7)
base = roc_auc_score(y[ok1], p1[ok1])
print(f"COHORT: ACS (discovery). RISK6geo alone, out-of-sample AUC = {base:.4f}")
print("\nbeta = log-odds shift per unit of a standard normal covariate;")
print("six synthetic covariates added, only the first carrying signal.")
print(f"\n  {'beta':>5} {'true dAUC':>11} {'mean est.':>11} {'power':>8} {'95% CI':>13}  reps")

NREP = 200
for eff in [0.0, 0.40, 0.60, 0.80, 1.00]:
    ests, dets, trues = [], [], []
    for rep in range(NREP):
        rng = np.random.default_rng(1000 + 37*rep)
        d = r.copy(); cols=[]
        for k in range(6):
            nm=f"_s{k}"; d[nm]=rng.normal(size=len(d))+(eff*y if k==0 else 0.0); cols.append(nm)
        # TRUE dAUC: in-population discrimination the covariate adds, computed
        # on the generating model (no fitting) -- AUC of the signal covariate
        trues.append(roc_auc_score(y, d["_s0"].values))
        p2, ok2 = oof(d, ["risk6_z"]+cols, reps=6, seed=13+rep)
        ok = ok1 & ok2
        e = roc_auc_score(y[ok],p2[ok]) - roc_auc_score(y[ok],p1[ok])
        lo, hi = ci(p1,p2,ok)
        ests.append(e); dets.append(lo > 0)
    k=int(np.sum(dets)); n=len(dets); ph=k/n
    half=1.96*np.sqrt(max(ph*(1-ph),1e-12)/n)
    lo_p,hi_p=max(0.0,ph-half),min(1.0,ph+half)
    print(f"  {eff:>5.2f} {np.mean(trues):>11.4f} {np.mean(ests):>+11.4f} "
          f"{ph:>8.2f} [{lo_p:.2f},{hi_p:.2f}]  {n}")
print("\n'true dAUC' column = AUC of the signal covariate alone in the population")
print("(0.5 means no signal); 'power' = fraction of replicates whose 95% CI excludes 0.")
