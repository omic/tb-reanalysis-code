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

def cv_dauc(scorecol, cols_extra, reps=20, folds=5):
    rng=np.random.default_rng(3); out=[]
    for r in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        grp=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=folds)
        o1=np.full(len(y),np.nan); o2=np.full(len(y),np.nan)
        for tr,te in gk.split(meta,y,groups=grp):
            if y[tr].sum()<5: continue
            try:
                for cols,o in ((( [scorecol] ),o1), (([scorecol]+cols_extra),o2)):
                    Xtr=sm.add_constant(meta.iloc[tr][cols])
                    Xte=sm.add_constant(meta.iloc[te][cols],has_constant='add')
                    m=sm.Logit(y[tr],Xtr).fit(disp=0); o[te]=m.predict(Xte)
            except Exception: continue
        ok=~np.isnan(o1)&~np.isnan(o2)
        if ok.sum()>50 and y[ok].sum()>5:
            out.append(roc_auc_score(y[ok],o2[ok])-roc_auc_score(y[ok],o1[ok]))
    return np.array(out)

print("######## SENSITIVITY 1: ACS score construction ########")
# rebuild the score three ways from the same 16 genes
Xg = X.loc[[used[s] for s in used]].T          # samples x genes, log2 CPM
signs = np.array([ACS16[s] for s in used])

variants={}
# (a) z-score per gene then signed mean  [the one used in the paper]
z=(Xg-Xg.mean())/Xg.std(ddof=0); variants['z-score (paper)']=(z.values*signs).mean(axis=1)
# (b) rank-based: rank each gene across samples, scale to [0,1], signed mean
rk=Xg.rank(axis=0); rk=(rk-1)/(len(rk)-1); variants['rank']=(rk.values*signs).mean(axis=1)
# (c) first principal component of the signed, z-scored genes
zs=z.values*signs; zs=zs-zs.mean(0)
u,s_,vt=np.linalg.svd(zs, full_matrices=False)
pc=u[:,0]*s_[0]
if np.corrcoef(pc, variants['z-score (paper)'])[0,1]<0: pc=-pc
variants['PC1']=pc
# (d) simple signed mean of log2 CPM, no standardisation
variants['raw signed mean']=(Xg.values*signs).mean(axis=1)

for name,v in variants.items():
    meta['_sc']=(v-v.mean())/v.std(ddof=0)
    A=sm.add_constant(meta[['_sc']]); B=sm.add_constant(meta[['_sc']+MARK])
    f1=sm.Logit(y,A).fit(disp=0); f2=sm.Logit(y,B).fit(disp=0)
    a1=roc_auc_score(y,f1.predict(A)); a2=roc_auc_score(y,f2.predict(B))
    f2c=sm.Logit(y,B).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
    idx=[B.columns.get_loc(c) for c in MARK]
    R=np.zeros((len(idx),B.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    b=f2c.params.values; V=f2c.cov_params().values
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b); p=stats.chi2.sf(W,len(idx))
    d=cv_dauc('_sc',MARK)
    print(f"{name:20s} ACS-only AUC={a1:.4f} | in-sample dAUC={a2-a1:+.4f} | clustered p={p:.3f} | CV dAUC={d.mean():+.4f} [{np.percentile(d,2.5):+.4f},{np.percentile(d,97.5):+.4f}] | helps {100*(d>0).mean():.0f}%")

print("\n######## SENSITIVITY 2: timepoint as a continuous covariate ########")
meta['_sc']=meta['acs_z']
if 'bin' in meta.columns:
    tp = pd.to_numeric(meta['bin'], errors='coerce')
    print(f"timepoint bins present: {sorted(tp.dropna().unique())[:10]}  n_missing={tp.isna().sum()}")
    meta['_tp']=tp.fillna(tp.median())
    # does composition matter MORE closer to diagnosis? test composition x timepoint
    base=['acs_z','_tp']
    inter=[]
    for c in MARK:
        meta[c+'_x_tp']=meta[c]*meta['_tp']; inter.append(c+'_x_tp')
    A=sm.add_constant(meta[base+MARK]); B=sm.add_constant(meta[base+MARK+inter])
    f1=sm.Logit(y,A).fit(disp=0); f2=sm.Logit(y,B).fit(disp=0)
    f2c=sm.Logit(y,B).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
    idx=[B.columns.get_loc(c) for c in inter]
    R=np.zeros((len(idx),B.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    b=f2c.params.values; V=f2c.cov_params().values
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    print(f"composition x timepoint interaction: Wald chi2={W:.2f} df={len(idx)} p={stats.chi2.sf(W,len(idx)):.4f}")
    d=cv_dauc('acs_z',MARK)  # reference
    dt=cv_dauc('acs_z',['_tp']+MARK)
    print(f"CV dAUC adding composition alone      = {d.mean():+.4f}")
    print(f"CV dAUC adding timepoint + composition= {dt.mean():+.4f}")
else:
    print("no timepoint column available")
