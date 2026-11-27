"""Reviewer item 4: the outcome permutation should respect the design's
stratification. Permuting outcome WITHIN stratum preserves the case/control
counts per stratum; permuting across all participants does not.

Does it change the Finding-2 rejection rate?

WHICH FIELD IS THE STRATUM. [CORRECTED 2026-11-27.] This said "in ACS the
stratum is `bin`" and took `("bin", "first")` per participant. Both were wrong,
and the second was wrong silently:

  - the deposit's `bin`, carried in acs_samplesheet.tsv, is NOT constant within
    participant. It differs across a participant's own repeated samples for
    13 of 144 participants, so `first` resolved 13 participants by file order.
  - `zak_bin`, the Demographic Bin from Zak Supplementary Appendix 2 and carried
    in participant_map_zak144.tsv, IS constant within every participant. The two
    disagree on 15 of 355 rows.

So this script now uses `zak_bin` and verifies the constancy it depends on
instead of assuming it. `STRAT_FIELD=bin` selects the deposit's field for
comparison; it reports the inconsistency and refuses to resolve it by file
order. That the deposit's own stratum field does not survive contact with the
repeated sampling, while the appendix's does, is the paper's thesis in a third
place, and it is reported in Results rather than buried here.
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
X=sm.add_constant(d[["score"]+CT]); idx=[X.columns.get_loc(c) for c in CT]
R=np.zeros((len(idx),X.shape[1]))
for i,j in enumerate(idx): R[i,j]=1

# participant-level table. The outcome IS constant within participant by
# construction; the stratum is only constant for the appendix's field, so it is
# checked rather than assumed.
STRAT_FIELD=_os.environ.get("STRAT_FIELD","zak_bin")
if STRAT_FIELD=="zak_bin":
    _z=pd.read_csv(f"{B}/participant_map_zak144.tsv",sep="\t")
    _z["participant_id"]=_z["participant_id"].astype(str)
    _nc=_z.groupby("participant_id")["zak_bin"].nunique()
    if int((_nc>1).sum()):
        raise SystemExit(
            f"ABORT: zak_bin is not constant within participant for "
            f"{int((_nc>1).sum())} participant(s). It was when this was written. "
            f"Do not resolve this by taking the first value: find out why it moved.")
    _m=_z.drop_duplicates("participant_id").set_index("participant_id")["zak_bin"]
    d["_strat"]=d["participant_id"].astype(str).map(_m)
    if d["_strat"].isna().any():
        raise SystemExit(f"ABORT: {int(d['_strat'].isna().sum())} run(s) have no "
                         f"zak_bin. Refusing to permute with a partial stratum map.")
elif STRAT_FIELD=="bin":
    _nc=d.groupby("participant_id")["bin"].nunique()
    _bad=int((_nc>1).sum())
    if _bad:
        raise SystemExit(
            f"ABORT: the deposit's `bin` is not constant within participant for "
            f"{_bad} of {len(_nc)} participants, so there is no single stratum to "
            f"permute within. This is the finding, not an inconvenience: the "
            f"deposit's own design field disagrees with itself across a "
            f"participant's repeated samples. Use STRAT_FIELD=zak_bin, the "
            f"appendix's field, which is constant for every participant.")
    d["_strat"]=d["bin"]
else:
    raise SystemExit(f"ABORT: STRAT_FIELD={STRAT_FIELD!r}; expected zak_bin or bin")

pt=d.groupby("participant_id").agg(y=("y","max"),bin=("_strat","first"))
_chk=d.groupby("participant_id")["_strat"].nunique()
assert int((_chk>1).sum())==0, "stratum not constant within participant after mapping"
print(f"ACS: {len(d)} runs / {len(uq)} participants; "
      f"strata ({STRAT_FIELD}) = {pt['bin'].nunique()}")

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
