"""Reviewer item 3b: does a small-sample cluster correction (CR2 /
Bell-McCaffrey style) fix the mild anti-conservatism, making the blanket
'always use permutation' recommendation unnecessary?

We implement a CR2-type bias reduction for the clustered sandwich and compare
its rejection rate under the null against the plain CR0 estimator.
"""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

B = _BASE
ss=pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv",sep="\t")
pm=pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv",sep="\t")
d=ss.merge(pm,on="run",how="inner")
# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set
d=analysis_set.apply(d,"participant_id",B)
r=pd.read_csv(f"{B}/risk6_acs.tsv",sep="\t")
d=d.merge(r[["run","risk6"]],on="run",how="inner")
L=pd.read_csv(f"{B}/til10_proportions_acs.tsv",sep="\t",index_col=0).loc[d.run.values]
d["score"]=(d.risk6-d.risk6.mean())/d.risk6.std(ddof=0)
d["y"]=d.group.str.contains("case").astype(int)
GRP={"T":["T.cells.CD4","T.cells.CD8","Tregs"],"B":["B.cells"],"NK":["NK.cells"],
     "Neu":["Neutrophils"],"My":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]}
C=pd.DataFrame({k:L[[c for c in v if c in L.columns]].sum(axis=1) for k,v in GRP.items()})
C=C.div(C.sum(axis=1),axis=0)
CT=[c for c in C.columns if c!="My"]
for c in C.columns: d[c]=C[c].values

y=d.y.values; g=d.participant_id.values; uq=np.unique(g)
Xd=sm.add_constant(d[["score"]+CT]); Xv=Xd.values
idx=[Xd.columns.get_loc(c) for c in CT]
R=np.zeros((len(idx),Xv.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
G=len(uq); K=Xv.shape[1]
blocks={p:np.where(g==p)[0] for p in uq}
print(f"clusters G={G}, params K={K}, tested q={len(idx)}")

def wald(yy, kind):
    """kind: 'CR0' plain sandwich; 'CR2' bias-reduced; returns p-value."""
    try: f=sm.Logit(yy,Xv).fit(disp=0)
    except Exception: return np.nan
    mu=f.predict(Xv); W=mu*(1-mu)
    bread=np.linalg.pinv((Xv*W[:,None]).T@Xv)
    u=(yy-mu)[:,None]*Xv
    meat=np.zeros((K,K))
    for p_ in uq:
        i=blocks[p_]; ui=u[i]
        if kind=="CR2":
            # CR2: adjust cluster residuals by (I - H_ii)^(-1/2), H = X A X'W
            Hi=(Xv[i]*W[i,None])@bread@Xv[i].T
            M=np.eye(len(i))-Hi
            try:
                ev,V_=np.linalg.eigh((M+M.T)/2)
                ev=np.clip(ev,1e-10,None)
                Ainv=V_@np.diag(ev**-0.5)@V_.T
                ui=Ainv@ui
            except Exception: pass
        sc=ui.sum(0)
        meat+=np.outer(sc,sc)
    V=bread@meat@bread
    if kind=="CR0":
        c=G/(G-1)*(len(yy)-1)/(len(yy)-K); V=V*c
    b=f.params if hasattr(f,"params") else None
    b=np.asarray(b)
    try:
        Wst=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    except Exception: return np.nan
    if kind=="CR2":
        # Bell-McCaffrey style: refer to F(q, dof) with Satterthwaite-ish dof ~ G-K
        dof=max(G-K,1)
        return stats.f.sf(Wst/len(idx), len(idx), dof)
    return stats.chi2.sf(Wst,len(idx))

print("\nOBSERVED (real outcome):")
for k in ["CR0","CR2"]:
    print(f"  {k}: p = {wald(y,k):.4f}")

print("\nNull rejection rates (2000 participant-level permutations):")
pt=d.groupby("participant_id")["y"].max()
rng=np.random.default_rng(909)
res={k:[0,0] for k in ["CR0","CR2"]}
for _ in range(2000):
    perm=rng.permutation(pt.values); m=dict(zip(pt.index.values,perm))
    yy=np.array([m[p] for p in g])
    if yy.sum()<5 or yy.sum()==len(yy): continue
    for k in ["CR0","CR2"]:
        p_=wald(yy,k)
        if not np.isnan(p_):
            res[k][1]+=1; res[k][0]+=(p_<0.05)
for k,(rej,n) in res.items():
    ph=rej/n; h=1.96*np.sqrt(ph*(1-ph)/n)
    print(f"  {k}: {100*ph:.1f}%  95% CI [{100*(ph-h):.1f},{100*(ph+h):.1f}]  (n={n})")
