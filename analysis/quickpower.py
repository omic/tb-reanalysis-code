"""Faster power estimate: the expensive part of power_risk6.py was averaging
40 CV repeats INSIDE each of 2000 bootstrap draws. The CV predictions are
fixed across draws, so bootstrap the mean out-of-fold prediction instead.
Same estimand, ~40x less work."""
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

def oof(cols, reps=20, seed=7):
    rng = np.random.default_rng(seed); acc = np.zeros(len(y)); cnt = np.zeros(len(y))
    for _ in range(reps):
        order = rng.permutation(len(uq)); pm = {p:i for i,p in enumerate(uq[order])}
        gr = np.array([pm[p] for p in g])
        for tr, te in GroupKFold(n_splits=5).split(r, y, groups=gr):
            if y[tr].sum() < 5: continue
            Xtr = r.iloc[tr][cols].values.astype(float); Xte = r.iloc[te][cols].values.astype(float)
            mu, sd = Xtr.mean(0), Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m = sm.Logit(y[tr], sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                acc[te] += m.predict(sm.add_constant((Xte-mu)/sd, has_constant="add")); cnt[te]+=1
            except Exception: pass
    ok = cnt > 0; out = np.full(len(y), np.nan); out[ok] = acc[ok]/cnt[ok]
    return out, ok

def ci(p1, p2, ok, draws=1500, seed=5):
    rng = np.random.default_rng(seed); v=[]
    for _ in range(draws):
        idx = np.concatenate([blocks[p] for p in rng.choice(uq, len(uq), True)])
        m = ok[idx]; yy = y[idx][m]
        if yy.sum() < 5 or yy.sum()==len(yy): continue
        v.append(roc_auc_score(yy,p2[idx][m]) - roc_auc_score(yy,p1[idx][m]))
    v=np.array(v); return np.percentile(v,2.5), np.percentile(v,97.5)

p1, ok1 = oof(["risk6_z"])
print(f"RISK6geo alone out-of-sample AUC = {roc_auc_score(y[ok1],p1[ok1]):.4f}\n")
print(f"  {'beta':>5} {'true OOS dAUC':>14} {'95% CI':>24} {'detected':>9}")
rng = np.random.default_rng(11); rows=[]
for eff in [0.0,0.15,0.30,0.45,0.60,0.80,1.00]:
    cols=[]
    for k in range(6):
        nm=f"_s{k}"; r[nm]=rng.normal(size=len(r))+(eff*y if k==0 else 0.0); cols.append(nm)
    p2, ok2 = oof(["risk6_z"]+cols)
    ok = ok1 & ok2
    d = roc_auc_score(y[ok],p2[ok]) - roc_auc_score(y[ok],p1[ok])
    lo,hi = ci(p1,p2,ok)
    rows.append((eff,d,lo,hi,lo>0))
    print(f"  {eff:>5.2f} {d:>+14.4f}  [{lo:>+7.4f},{hi:>+7.4f}] {str(lo>0):>12}")
ok=[x for x in rows if x[4]]
print("\nSmallest simulated effect whose interval excludes zero:")
print(f"  beta={ok[0][0]:.2f}, true OOS dAUC {ok[0][1]:+.4f}" if ok else "  NONE in range tested")
