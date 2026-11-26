import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

BASE=BASE
P = pd.read_csv(f"{BASE}/lm22_proportions.tsv", sep="\t", index_col=0).loc[meta["run"].tolist()]
grp = {"T_cell":[c for c in P.columns if c.startswith("T cells")],
       "B_cell":[c for c in P.columns if c.startswith("B cells")]+["Plasma cells"],
       "NK":[c for c in P.columns if c.startswith("NK")],
       "Monocyte":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
                   "Dendritic cells resting","Dendritic cells activated"],
       "Neutrophil":["Neutrophils"], "Eosinophil":["Eosinophils"],
       "Mast":[c for c in P.columns if c.startswith("Mast")]}
L = pd.DataFrame({k:P[v].sum(axis=1).values for k,v in grp.items()}, index=meta.index)
LCT=[c for c in L.columns if c!="Monocyte"]
for c in LCT: meta[c+"_lm"]=L[c].values

y=meta["y"].values; g=meta["participant_id"].values
uq=np.unique(g); rng=np.random.default_rng(7)

def cluster_ci_auc(cols, n=2000):
    """AUC with participant-level bootstrap CI."""
    X=sm.add_constant(meta[cols])
    fit=sm.Logit(y,X).fit(disp=0)
    point=roc_auc_score(y,fit.predict(X))
    bs=[]
    for _ in range(n):
        pick=rng.choice(uq,size=len(uq),replace=True)
        rows=np.concatenate([np.where(g==p)[0] for p in pick]); yy=y[rows]
        if yy.sum()<5 or (1-yy).sum()<5: continue
        try:
            XX=sm.add_constant(meta.iloc[rows][cols])
            q=sm.Logit(yy,XX).fit(disp=0)
            bs.append(roc_auc_score(yy,q.predict(XX)))
        except Exception: continue
    bs=np.array(bs)
    return point, np.percentile(bs,2.5), np.percentile(bs,97.5), len(bs)

MARK=[c for c in ["T_cell","B_cell","NK","Neutrophil","Erythroid","Platelet"] if c in meta.columns]
print("================ COMPOSITION ALONE ================")
for label, cols in [
    ("composition only (marker-based)", MARK),
    ("composition only (LM22)",         [c+"_lm" for c in LCT]),
    ("ACS signature only",              ["acs_z"]),
    ("ACS + composition (marker)",      ["acs_z"]+MARK),
    ("ACS + composition (LM22)",        ["acs_z"]+[c+"_lm" for c in LCT]),
]:
    pt,lo,hi,nb = cluster_ci_auc(cols)
    print(f"{label:34s} AUC={pt:.4f}  95% CI [{lo:.4f}, {hi:.4f}]   (n_boot={nb})")

print(f"\nn samples={len(meta)}  participants={len(uq)}  cases={y.sum()}  controls={(1-y).sum()}")

# ---- minimum detectable effect: what dAUC could we have found? ----
print("\n================ MINIMUM DETECTABLE EFFECT ================")
# null distribution of dAUC: permute outcome at participant level, refit both models
rng2=np.random.default_rng(11)
plab={p:y[g==p][0] for p in uq}
null=[]
A=sm.add_constant(meta[["acs_z"]]); B=sm.add_constant(meta[["acs_z"]]+0 if False else meta[["acs_z"]+MARK])
B=sm.add_constant(meta[["acs_z"]+MARK])
for _ in range(600):
    perm=rng2.permutation(list(plab.values())); mp=dict(zip(uq,perm))
    yy=np.array([mp[p] for p in g])
    try:
        q1=sm.Logit(yy,A).fit(disp=0); q2=sm.Logit(yy,B).fit(disp=0)
        null.append(roc_auc_score(yy,q2.predict(B))-roc_auc_score(yy,q1.predict(A)))
    except Exception: continue
null=np.array(null)
thr=np.percentile(null,95)
print(f"null dAUC (participant-permuted): mean={null.mean():+.4f} sd={null.std():.4f}")
print(f"95th percentile of null dAUC = {thr:+.4f}")
print(f"  -> a true dAUC must exceed ~{thr:.3f} to be detectable at alpha=0.05 in this design")
print(f"  observed dAUC (marker) = +0.0132 ; (LM22) = +0.0009")
