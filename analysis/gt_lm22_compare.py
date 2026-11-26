import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

BASE=BASE
P = pd.read_csv(f"{BASE}/lm22_proportions.tsv", sep="\t", index_col=0)
P = P.loc[meta["run"].tolist()]

# collapse 22 -> 6 lineages so df matches the marker-based model (monocyte = reference)
grp = {
 "T_cell":[c for c in P.columns if c.startswith("T cells")],
 "B_cell":[c for c in P.columns if c.startswith("B cells")]+["Plasma cells"],
 "NK":[c for c in P.columns if c.startswith("NK")],
 "Monocyte":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
             "Dendritic cells resting","Dendritic cells activated"],
 "Neutrophil":["Neutrophils"],
 "Eosinophil":["Eosinophils"],
 "Mast":[c for c in P.columns if c.startswith("Mast")],
}
L = pd.DataFrame({k:P[v].sum(axis=1).values for k,v in grp.items()}, index=meta.index)
LCT = [c for c in L.columns if c!="Monocyte"]   # 6 terms, same df as before
for c in LCT: meta[c+"_lm"] = L[c].values

y = meta["y"].values; g = meta["participant_id"].values
A = sm.add_constant(meta[["acs_z"]])
B = sm.add_constant(meta[["acs_z"]+[c+"_lm" for c in LCT]])

f1=sm.Logit(y,A).fit(disp=0); f2=sm.Logit(y,B).fit(disp=0)
lr=2*(f2.llf-f1.llf); df=B.shape[1]-A.shape[1]
a1=roc_auc_score(y,f1.predict(A)); a2=roc_auc_score(y,f2.predict(B))
print("================ LM22-BASED COMPOSITION ================")
print(f"AUC1={a1:.4f} AUC2={a2:.4f} dAUC={a2-a1:+.4f}")
print(f"naive LRT={lr:.2f} df={df} p={stats.chi2.sf(lr,df):.6f}")

f2c=sm.Logit(y,B).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
idx=[B.columns.get_loc(c+"_lm") for c in LCT]
R=np.zeros((len(idx),B.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
b=f2c.params.values; V=f2c.cov_params().values
W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
print(f"cluster-robust Wald chi2={W:.2f} df={len(idx)} p={stats.chi2.sf(W,len(idx)):.4f}")

# cluster bootstrap dAUC
rng=np.random.default_rng(42); uq=np.unique(g); d=[]
for _ in range(2000):
    pick=rng.choice(uq,size=len(uq),replace=True)
    rows=np.concatenate([np.where(g==p)[0] for p in pick]); yy=y[rows]
    if yy.sum()<5 or (1-yy).sum()<5: continue
    try:
        AA=sm.add_constant(meta.iloc[rows][["acs_z"]])
        BB=sm.add_constant(meta.iloc[rows][["acs_z"]+[c+"_lm" for c in LCT]])
        q1=sm.Logit(yy,AA).fit(disp=0); q2=sm.Logit(yy,BB).fit(disp=0)
        d.append(roc_auc_score(yy,q2.predict(BB))-roc_auc_score(yy,q1.predict(AA)))
    except Exception: continue
d=np.array(d)
print(f"cluster bootstrap dAUC: mean={d.mean():+.4f} CI=[{np.percentile(d,2.5):+.4f}, {np.percentile(d,97.5):+.4f}]")

# concordance between the two composition estimates
print("\n=== concordance: marker-based vs LM22 (Spearman, per cell type) ===")
for c in ["T_cell","B_cell","NK","Neutrophil"]:
    if c in meta.columns and c+"_lm" in meta.columns:
        r,p = stats.spearmanr(meta[c], meta[c+"_lm"])
        print(f"  {c:12s} rho={r:+.3f}  p={p:.2e}")
