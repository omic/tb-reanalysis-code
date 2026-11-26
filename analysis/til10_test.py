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

P = pd.read_csv(f"{BASE}/til10_proportions_acs.tsv", sep="\t", index_col=0).loc[meta["run"].tolist()]
# collapse to 6 df to match the published model (monocyte reference)
grp={"T_cell":["T.cells.CD4","T.cells.CD8","Tregs"], "B_cell":["B.cells"],
     "NK":["NK.cells"], "Monocyte":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"],
     "Neutrophil":["Neutrophils"]}
L=pd.DataFrame({k:P[v].sum(axis=1).values for k,v in grp.items()}, index=meta.index)
TCT=[c for c in L.columns if c!="Monocyte"]
for c in TCT: meta[c+"_t10"]=L[c].values
COLS=[c+"_t10" for c in TCT]

y=meta["y"].values; g=meta["participant_id"].values; uq=np.unique(g)
A=sm.add_constant(meta[["acs_z"]]); B=sm.add_constant(meta[["acs_z"]+COLS])
Conly=sm.add_constant(meta[COLS])
f1=sm.Logit(y,A).fit(disp=0); f2=sm.Logit(y,B).fit(disp=0); fc=sm.Logit(y,Conly).fit(disp=0)
a1=roc_auc_score(y,f1.predict(A)); a2=roc_auc_score(y,f2.predict(B)); ac=roc_auc_score(y,fc.predict(Conly))
print("="*72); print("ACS COHORT — TIL10 (RNA-seq-derived reference)"); print("="*72)
print(f"  composition only AUC = {ac:.4f}")
print(f"  ACS only         AUC = {a1:.4f}")
print(f"  ACS + TIL10 comp AUC = {a2:.4f}   in-sample dAUC = {a2-a1:+.4f}")
f2c=sm.Logit(y,B).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
idx=[B.columns.get_loc(c) for c in COLS]
R=np.zeros((len(idx),B.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
b,V=f2c.params.values,f2c.cov_params().values
W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
print(f"  clustered Wald = {W:.2f} df={len(idx)} p = {stats.chi2.sf(W,len(idx)):.4f}")

def cv(cols,reps=20,folds=5,seed=3):
    rng=np.random.default_rng(seed); out=[]
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=folds)
        oof=np.full(len(y),np.nan)
        for tr,te in gk.split(meta,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=meta.iloc[tr][cols].values.astype(float); Xte=meta.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                oof[te]=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add"))
            except Exception: continue
        ok=~np.isnan(oof)
        if ok.sum()>50 and y[ok].sum()>5: out.append(roc_auc_score(y[ok],oof[ok]))
    return np.array(out)
c1=cv(["acs_z"]); c2=cv(["acs_z"]+COLS); cc=cv(COLS)
n=min(len(c1),len(c2)); d=c2[:n]-c1[:n]
print(f"  OUT-OF-SAMPLE: composition only CV-AUC={cc.mean():.4f}")
print(f"                 ACS only         CV-AUC={c1.mean():.4f}")
print(f"                 ACS + TIL10      CV-AUC={c2.mean():.4f}")
print(f"                 dAUC={d.mean():+.4f} [{np.percentile(d,2.5):+.4f},{np.percentile(d,97.5):+.4f}] helps {100*(d>0).mean():.0f}%")

print("\n=== THREE REFERENCES, SAME QUESTION (ACS cohort) ===")
print(f"  {'reference':28s} {'comp-only AUC':>14s} {'out-of-sample dAUC':>20s} {'clustered p':>12s}")
print(f"  {'marker-based (7 markers)':28s} {0.710:>14.3f} {-0.0234:>+20.4f} {0.083:>12.3f}")
print(f"  {'LM22 (microarray)':28s} {0.652:>14.3f} {'-':>20s} {0.510:>12.3f}")
print(f"  {'TIL10 (RNA-seq)':28s} {ac:>14.3f} {d.mean():>+20.4f} {stats.chi2.sf(W,len(idx)):>12.3f}")
