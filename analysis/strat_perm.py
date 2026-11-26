"""Reviewer item 4: the outcome permutation should respect the design's
stratification. In ACS the stratum is `bin`. Permuting outcome WITHIN bin
preserves the case/control counts per stratum; permuting across all
participants does not.

Does it change the Finding-2 rejection rate?"""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

B = _BASE
ss=pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv",sep="\t")
pm=pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv",sep="\t")
d=ss.merge(pm,on="run",how="inner")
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
X=sm.add_constant(d[["score"]+CT]); idx=[X.columns.get_loc(c) for c in CT]
R=np.zeros((len(idx),X.shape[1]))
for i,j in enumerate(idx): R[i,j]=1

# participant-level table (outcome and bin are constant within participant)
pt=d.groupby("participant_id").agg(y=("y","max"),bin=("bin","first"))
print(f"ACS: {len(d)} runs / {len(uq)} participants; strata (bin) = {pt['bin'].nunique()}")

def run_lrt(yy):
    try:
        f2=sm.Logit(yy,X).fit(disp=0); f1=sm.Logit(yy,sm.add_constant(d[["score"]])).fit(disp=0)
        return stats.chi2.sf(2*(f2.llf-f1.llf),len(CT))
    except Exception: return np.nan

def clus(yy):
    try:
        f=sm.Logit(yy,X).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
        b,V=f.params.values,f.cov_params().values
        W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
        return stats.chi2.sf(W,len(idx))
    except Exception: return np.nan

NP=2000
for scheme in ["unstratified","within-bin"]:
    rng=np.random.default_rng(202)
    rr=rc=n=0
    for _ in range(NP):
        if scheme=="unstratified":
            perm=rng.permutation(pt.y.values)
            m=dict(zip(pt.index.values,perm))
        else:
            lab=pt.y.values.copy()
            for b in pt["bin"].unique():
                sel=np.where(pt["bin"].values==b)[0]
                lab[sel]=rng.permutation(lab[sel])     # permute WITHIN stratum
            m=dict(zip(pt.index.values,lab))
        yy=np.array([m[p] for p in g])
        if yy.sum()<5 or yy.sum()==len(yy): continue
        pr,pc=run_lrt(yy),clus(yy)
        if np.isnan(pr): continue
        n+=1; rr+=(pr<0.05); rc+=(pc<0.05)
    pr_, pc_ = rr/n, rc/n
    h1=1.96*np.sqrt(pr_*(1-pr_)/n); h2=1.96*np.sqrt(pc_*(1-pc_)/n)
    print(f"\n[{scheme}] {n} replicates")
    print(f"  RUN-LEVEL rejects   {100*pr_:.1f}%  95% CI [{100*(pr_-h1):.1f},{100*(pr_+h1):.1f}]")
    print(f"  CLUSTERED rejects   {100*pc_:.1f}%  95% CI [{100*(pc_-h2):.1f},{100*(pc_+h2):.1f}]")
