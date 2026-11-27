"""Two things an external reviewer asked for on 2026-11-19.

(1) Are any draws sequenced more than once? The study appendix carries a Draw column,
    so a repeated draw would be a technical replicate nested inside the biological
    repeats, and the paper should say how it is handled.

(2) A GEE with exchangeable working correlation and a random-intercept model, fitted
    alongside the cluster-robust logistic regression. A reviewer at a methods journal
    will ask why a repeated-measures binary outcome is handled only by adjusting
    standard errors rather than by modelling the correlation.

Run with TB_DATA_DIR pointing at a populated data directory, as the README beside this script
describes.
"""
import os as _os
import numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats
# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set
B=_os.environ.get("TB_DATA_DIR",".")

# ---- (1) are any draws sequenced more than once? ----
# resolved through analysis_set so there is one search path, not two
_MAP=analysis_set._find_map(B)
if _MAP is None:
    raise SystemExit("ABORT: participant_map_zak144.tsv not found; see the README beside this script")
z=pd.read_csv(_MAP,sep="\t")
print("committed map columns:",list(z.columns))
dup=z.groupby(["participant_id","draw"]).size()
print(f"rows {len(z)}  unique participant-draw pairs {len(dup)}")
print(f"participant-draw pairs with >1 row: {int((dup>1).sum())}")
if (dup>1).any():
    print(dup[dup>1].head(10).to_string())

# ---- (2) GEE and a random-intercept model alongside cluster-robust logistic ----
TIL={"T":["T.cells.CD4","T.cells.CD8","Tregs"],"B":["B.cells"],"NK":["NK.cells"],
     "Neu":["Neutrophils"],"My":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]}
r=pd.read_csv(f"{B}/risk6_acs.tsv",sep="\t")
r=analysis_set.apply(r,"participant_id",B,quiet=True)
P=pd.read_csv(f"{B}/til10_proportions_acs.tsv",sep="\t",index_col=0)
r=r[r.run.isin(P.index)].reset_index(drop=True); P=P.loc[r.run.values]
C=pd.DataFrame({k:P[[c for c in v if c in P.columns]].sum(axis=1).values for k,v in TIL.items()})
C=C.div(C.sum(axis=1),axis=0)
CT=[c for c in C.columns if c!="My"]
for c in C.columns: r[c]=C[c].values
r["score"]=(r.risk6-r.risk6.mean())/r.risk6.std(ddof=0)
y=r.y.values; g=r.participant_id.astype(str).values
X1=sm.add_constant(r[["score"]+CT])
idx=[X1.columns.get_loc(c) for c in CT]
R=np.zeros((len(idx),X1.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
def wald(params,cov,label):
    b=np.asarray(params); V=np.asarray(cov)
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    print(f"  {label:34s} chi2={W:6.2f}  p={stats.chi2.sf(W,len(idx)):.4f}")
print("\n=== ACS, RISK6geo + TIL10, four tested terms, 142 participants ===")
cl=sm.Logit(y,X1).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
wald(cl.params,cl.cov_params(),"logistic, cluster-robust (CR0)")
gee=sm.GEE(y,X1,groups=g,family=sm.families.Binomial(),cov_struct=sm.cov_struct.Exchangeable()).fit()
wald(gee.params,gee.cov_params(),"GEE, exchangeable")
print(f"    GEE estimated within-participant correlation: {gee.cov_struct.dep_params:.4f}")
try:
    import warnings; warnings.filterwarnings("ignore")
    gm=sm.BinomialBayesMixedGLM.from_formula(
        "y ~ score + " + " + ".join(CT), {"a":"0 + C(pid)"},
        r.assign(pid=g)).fit_vb(verbose=False)
    b=np.asarray(gm.fe_mean); V=np.diag(np.asarray(gm.fe_sd)**2)
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    print(f"  {'random intercept (variational)':34s} chi2={W:6.2f}  p={stats.chi2.sf(W,len(idx)):.4f}")
except Exception as e:
    print("  random intercept model FAILED:",str(e)[:120])
