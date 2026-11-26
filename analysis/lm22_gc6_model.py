"""Point 4: complete the reference grid -- LM22 in GC6-74, vs RISK6geo.
Same six-lineage collapse and same inference as the ACS LM22 row."""
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm

import os as _os
B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
s = pd.read_csv(f"{B}/risk6_gc6.tsv", sep="\t")
P = pd.read_csv(f"{B}/lm22_proportions_gc6.tsv", sep="\t", index_col=0).loc[s.run.values]
s["score"] = (s.risk6 - s.risk6.mean())/s.risk6.std(ddof=0)
y = s.y.values; g = s.subject.values; uq = np.unique(g)
blocks = {p: np.where(g==p)[0] for p in uq}

# collapse LM22's 22 types to the same six lineages + myeloid reference used in ACS
GRP = {"T":["T cells CD4 naive","T cells CD4 memory resting","T cells CD4 memory activated",
            "T cells follicular helper","T cells regulatory (Tregs)","T cells gamma delta",
            "T cells CD8"],
       "B":["B cells naive","B cells memory","Plasma cells"],
       "NK":["NK cells resting","NK cells activated"],
       "Neu":["Neutrophils"],
       "Eos":["Eosinophils"],
       "Mast":["Mast cells resting","Mast cells activated"],
       "My":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
             "Dendritic cells resting","Dendritic cells activated"]}
C = pd.DataFrame({k: P[[c for c in v if c in P.columns]].sum(axis=1) for k,v in GRP.items()})
C = C.div(C.sum(axis=1), axis=0)
CT = [c for c in C.columns if c != "My"]          # My = reference category
for c in C.columns: s[c] = C[c].values
print(f"GC6-74 LM22: {len(s)} samples / {len(uq)} subjects; composition df={len(CT)} ({CT})")

A  = sm.add_constant(s[["score"]])
Bm = sm.add_constant(s[["score"]+CT])
Co = sm.add_constant(s[CT])
a1 = roc_auc_score(y, sm.Logit(y,A).fit(disp=0).predict(A))
a2 = roc_auc_score(y, sm.Logit(y,Bm).fit(disp=0).predict(Bm))
ac = roc_auc_score(y, sm.Logit(y,Co).fit(disp=0).predict(Co))
print(f"  composition-only AUC = {ac:.4f}")
print(f"  RISK6geo alone       = {a1:.4f}")
print(f"  + LM22 composition   = {a2:.4f}   in-sample dAUC = {a2-a1:+.4f}")

f = sm.Logit(y,Bm).fit(cov_type="cluster", cov_kwds={"groups":g}, disp=0)
idx=[Bm.columns.get_loc(c) for c in CT]
R=np.zeros((len(idx),Bm.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
b,V=f.params.values,f.cov_params().values
W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
print(f"  clustered Wald = {W:.2f} df={len(idx)}  asymptotic p = {stats.chi2.sf(W,len(idx)):.4f}")

def oof(cols, reps=20, seed=3):
    rng=np.random.default_rng(seed); acc=np.zeros(len(y)); cnt=np.zeros(len(y))
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g])
        for tr,te in GroupKFold(n_splits=5).split(s,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=s.iloc[tr][cols].values.astype(float); Xte=s.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                acc[te]+=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add")); cnt[te]+=1
            except Exception: pass
    ok=cnt>0; o=np.full(len(y),np.nan); o[ok]=acc[ok]/cnt[ok]; return o, ok

p1,ok1 = oof(["score"]); p2,ok2 = oof(["score"]+CT); ok = ok1&ok2
d = roc_auc_score(y[ok],p2[ok]) - roc_auc_score(y[ok],p1[ok])
rng=np.random.default_rng(5); v=[]
for _ in range(2000):
    i=np.concatenate([blocks[p] for p in rng.choice(uq,len(uq),True)])
    m=ok[i]; yy=y[i][m]
    if yy.sum()<5 or yy.sum()==len(yy): continue
    v.append(roc_auc_score(yy,p2[i][m])-roc_auc_score(yy,p1[i][m]))
v=np.array(v)
print(f"  OUT-OF-SAMPLE dAUC = {d:+.4f}  95% CI [{np.percentile(v,2.5):+.4f},{np.percentile(v,97.5):+.4f}]")

# permutation Wald, matching the other rows
print("\n  permutation null for the Wald statistic (400 reps, composition permuted across subjects)...")
rng = np.random.default_rng(77)
null = []
for _ in range(400):
    order = rng.permutation(len(uq))
    sh = s[CT].copy()
    for dst, src in zip(uq, [uq[i] for i in order]):
        di, si = blocks[dst], blocks[src]
        sh.iloc[di] = s[CT].iloc[np.resize(si, len(di))].values
    s2 = s.copy()
    for c in CT: s2[c] = sh[c].values
    try:
        BB = sm.add_constant(s2[["score"]+CT])
        ff = sm.Logit(y, BB).fit(cov_type="cluster", cov_kwds={"groups": g}, disp=0)
        bb, VV = ff.params.values, ff.cov_params().values
        null.append(float(bb@R.T@np.linalg.inv(R@VV@R.T)@R@bb))
    except Exception: pass
null = np.array(null)
print(f"    null mean Wald = {null.mean():.2f} (nominal df={len(idx)}); "
      f"observed {W:.2f} -> PERMUTATION p = {(null>=W).mean():.4f}")

# site adjustment, matching the GC6 marker/TIL10 rows
site = pd.get_dummies(s.site, drop_first=True).astype(float)
Bs = sm.add_constant(pd.concat([s[["score"]+CT].reset_index(drop=True),
                                site.reset_index(drop=True)], axis=1))
fs = sm.Logit(y, Bs).fit(cov_type="cluster", cov_kwds={"groups": g}, disp=0)
ii = [Bs.columns.get_loc(c) for c in CT]
Rs = np.zeros((len(ii), Bs.shape[1]))
for i, j in enumerate(ii): Rs[i, j] = 1
bs, Vs = fs.params.values, fs.cov_params().values
Ws = float(bs@Rs.T@np.linalg.inv(Rs@Vs@Rs.T)@Rs@bs)
print(f"    site-adjusted Wald = {Ws:.2f} df={len(ii)}  p = {stats.chi2.sf(Ws,len(ii)):.4f}")
