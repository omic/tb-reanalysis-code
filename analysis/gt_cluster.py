import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import gzip, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

BASE=BASE
AC=f"{BASE}/acs_recount"

# ---- metadata ----
ss = pd.read_csv(f"{AC}/acs_samplesheet.tsv", sep="\t")
pm = pd.read_csv(f"{AC}/acs_participant_map.tsv", sep="\t")
meta = ss.merge(pm, on="run", how="inner")
meta["y"] = (meta["group"].str.contains("case")).astype(int)
print(f"samples={len(meta)} cases={meta.y.sum()} controls={(1-meta.y).sum()} participants={meta.participant_id.nunique()}")

# ---- expression: recount3 gene_sums ----
with gzip.open(f"{AC}/gene_sums.gz","rt") as fh:
    expr = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
expr.columns=[c.strip() for c in expr.columns]
print("expr matrix:", expr.shape)

# recount3 gene_sums are base-level coverage sums -> scale to CPM-like
lib = expr.sum(axis=0)
cpm = expr.divide(lib, axis=1)*1e6
lcpm = np.log2(cpm+1.0)
lcpm.index=[g.split('.')[0] for g in lcpm.index]

ACS16 = {  # Zak 2016 16-gene ACS signature, with sign
 "GBP5":1,"FCGR1A":1,"FCGR1B":1,"SERPING1":1,"TUBGCP6":1,"TRAFD1":1,"STAT1":1,
 "GBP1":1,"GBP2":1,"GBP4":1,"SCARF1":1,"BATF2":1,"ETV7":1,"TAP1":1,
 "SEPT4":1,"ANKRD22":1}
SYM2ENS = {
 "GBP5":"ENSG00000154451","FCGR1A":"ENSG00000150337","FCGR1B":"ENSG00000198019",
 "SERPING1":"ENSG00000088992","TUBGCP6":"ENSG00000128159","TRAFD1":"ENSG00000135148",
 "STAT1":"ENSG00000115415","GBP1":"ENSG00000117228","GBP2":"ENSG00000162645",
 "GBP4":"ENSG00000162654","SCARF1":"ENSG00000074660","BATF2":"ENSG00000168062",
 "ETV7":"ENSG00000010030","TAP1":"ENSG00000168394","ANKRD22":"ENSG00000152766",
 "SEPT4":"ENSG00000108387"}
MARK = {"T_cell":["ENSG00000010610","ENSG00000167286"],      # CD4, CD3D
        "B_cell":["ENSG00000177455","ENSG00000156738"],       # CD19, MS4A1
        "NK":["ENSG00000115308","ENSG00000149294"],           # no-op safe
        "Monocyte":["ENSG00000170458","ENSG00000203747"],     # CD14, FCGR3A
        "Neutrophil":["ENSG00000163563","ENSG00000197561"],   # MNDA, ELANE
        "Erythroid":["ENSG00000158578","ENSG00000244734"],    # ALAS2, HBB
        "Platelet":["ENSG00000163736","ENSG00000163737"]}     # PPBP, PF4

avail=set(lcpm.index)
used={s:e for s,e in SYM2ENS.items() if e in avail}
print(f"ACS genes mapped: {len(used)}/16  missing={sorted(set(SYM2ENS)-set(used))}")

cols=[c for c in meta["run"] if c in lcpm.columns]
if len(cols)<len(meta):
    print(f"WARNING only {len(cols)}/{len(meta)} runs present in matrix; sample of expr cols: {list(lcpm.columns)[:3]}")
meta=meta[meta["run"].isin(cols)].reset_index(drop=True)
X=lcpm[meta["run"].tolist()]

# ACS score: z-score each gene across samples, apply sign, average
z=X.loc[[used[s] for s in used]].T
z=(z-z.mean())/z.std(ddof=0)
signs=np.array([ACS16[s] for s in used])
meta["acs"]=(z.values*signs).mean(axis=1)
meta["acs_z"]=(meta["acs"]-meta["acs"].mean())/meta["acs"].std(ddof=0)

# composition: relative proportion of marker sums
comp={}
for ct,gl in MARK.items():
    gg=[g for g in gl if g in avail]
    if gg: comp[ct]=(2**X.loc[gg]-1).clip(lower=0).sum(axis=0)
C=pd.DataFrame(comp)
C=C.div(C.sum(axis=1),axis=0)
C.index=meta.index
CT=[c for c in C.columns if c!="Monocyte"]   # Monocyte = reference
for c in CT: meta[c]=C[c].values
print("cell types:", list(C.columns))

y=meta["y"].values
g=meta["participant_id"].values
M1=sm.add_constant(meta[["acs_z"]])
M2=sm.add_constant(meta[["acs_z"]+CT])

f1=sm.Logit(y,M1).fit(disp=0); f2=sm.Logit(y,M2).fit(disp=0)
lr=2*(f2.llf-f1.llf); df=M2.shape[1]-M1.shape[1]
from scipy import stats
p_naive=stats.chi2.sf(lr,df)
a1=roc_auc_score(y,f1.predict(M1)); a2=roc_auc_score(y,f2.predict(M2))
print(f"\n--- RUN-LEVEL (reproducing the platform) ---")
print(f"AUC1={a1:.4f} AUC2={a2:.4f} dAUC={a2-a1:+.4f}")
print(f"LRT={lr:.2f} df={df} p_naive={p_naive:.6f}")

# cluster-robust Wald on the 6 cell-type terms
f2c=sm.Logit(y,M2).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
idx=[M2.columns.get_loc(c) for c in CT]
R=np.zeros((len(idx),M2.shape[1]));
for i,j in enumerate(idx): R[i,j]=1
b=f2c.params.values; V=f2c.cov_params().values
W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
p_rob=stats.chi2.sf(W,len(idx))
print(f"\n--- CLUSTER-ROBUST (participant) ---")
print(f"n_clusters={len(np.unique(g))}")
print(f"Wald chi2={W:.2f} df={len(idx)} p_robust={p_rob:.6f}")
print(f"ACS beta robust={f2c.params['acs_z']:.3f} SE={f2c.bse['acs_z']:.3f}")

# cluster bootstrap for dAUC
rng=np.random.default_rng(42)
uq=np.unique(g); d=[]
for _ in range(2000):
    pick=rng.choice(uq,size=len(uq),replace=True)
    rows=np.concatenate([np.where(g==p)[0] for p in pick])
    yy=y[rows]
    if yy.sum()<5 or (1-yy).sum()<5: continue
    try:
        A=sm.add_constant(meta.iloc[rows][["acs_z"]])
        B=sm.add_constant(meta.iloc[rows][["acs_z"]+CT])
        q1=sm.Logit(yy,A).fit(disp=0); q2=sm.Logit(yy,B).fit(disp=0)
        d.append(roc_auc_score(yy,q2.predict(B))-roc_auc_score(yy,q1.predict(A)))
    except Exception: continue
d=np.array(d)
print(f"\ncluster bootstrap dAUC: n={len(d)} mean={d.mean():+.4f} CI=[{np.percentile(d,2.5):+.4f}, {np.percentile(d,97.5):+.4f}]")
print(f"\nVERDICT naive p={p_naive:.4f} -> robust p={p_rob:.4f}  (inflation x{p_rob/max(p_naive,1e-12):.0f})")
