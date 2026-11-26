import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np
from scipy import stats
import statsmodels.api as sm

print("\n================ SENSITIVITY ================")
# 1. GEE exchangeable, population-averaged
try:
    gee=sm.GEE(y,M2,groups=g,family=sm.families.Binomial(),
               cov_struct=sm.cov_struct.Exchangeable()).fit()
    idx=[M2.columns.get_loc(c) for c in CT]
    R=np.zeros((len(idx),M2.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    b=gee.params.values; V=gee.cov_params().values
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    print(f"GEE exchangeable  Wald chi2={W:.2f} df=6 p={stats.chi2.sf(W,6):.4f}")
except Exception as e: print("GEE failed:",e)

# 2. one-sample-per-participant (first sample), 500 random draws
rng=np.random.default_rng(7); ps=[]
import pandas as pd
for _ in range(500):
    keep=pd.Series(range(len(meta))).groupby(g).apply(lambda s: rng.choice(s.values)).values
    yy=y[keep]
    if yy.sum()<10: continue
    A=sm.add_constant(meta.iloc[keep][["acs_z"]]); B=sm.add_constant(meta.iloc[keep][["acs_z"]+CT])
    try:
        q1=sm.Logit(yy,A).fit(disp=0); q2=sm.Logit(yy,B).fit(disp=0)
        ps.append(stats.chi2.sf(2*(q2.llf-q1.llf),6))
    except Exception: continue
ps=np.array(ps)
print(f"one-per-participant LRT: n={len(ps)} median p={np.median(ps):.4f}  frac p<0.05 = {(ps<0.05).mean():.2f}")

# 3. permute labels WITHIN participant-preserving blocks to sanity-check the naive test's calibration
rng2=np.random.default_rng(11); null=[]
uq=np.unique(g)
# participant-level label (constant within participant)
plab={p:y[g==p][0] for p in uq}
for _ in range(400):
    perm=rng2.permutation(list(plab.values()))
    mp=dict(zip(uq,perm))
    yy=np.array([mp[p] for p in g])
    try:
        A=sm.add_constant(meta[["acs_z"]]); B=sm.add_constant(meta[["acs_z"]+CT])
        q1=sm.Logit(yy,A).fit(disp=0); q2=sm.Logit(yy,B).fit(disp=0)
        null.append(stats.chi2.sf(2*(q2.llf-q1.llf),6))
    except Exception: continue
null=np.array(null)
print(f"participant-permutation null: frac naive p<0.05 = {(null<0.05).mean():.3f} (nominal 0.05)")
print("  -> if >>0.05, the run-level LRT is anti-conservative, as claimed")
