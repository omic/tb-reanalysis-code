"""Reviewer Issue 2: models are FIT on sample-level rows, so a participant with
2.44 samples has 2.44x the influence on the coefficients -- the very weighting
Part I warns about. Evaluation is already participant-level; fitting is not.

Three fitting strategies, same participant-grouped CV and participant-level
evaluation throughout:
  (a) unweighted sample-level fit        [what the paper currently does]
  (b) participant-balanced weights       [each participant totals weight 1]
  (c) participant-level aggregation      [one averaged row per participant]
"""
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))

import os as _os
B=_os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

def build(cohort, ref):
    if cohort=="acs":
        import analysis_set
        r=pd.read_csv(f"{B}/risk6_acs.tsv",sep="\t"); gid="participant_id"
        r=analysis_set.apply(r,gid,B)
        lf=f"{B}/til10_proportions_acs.tsv" if ref=="TIL10" else f"{B}/lm22_proportions.tsv"
    else:
        r=pd.read_csv(f"{B}/risk6_gc6.tsv",sep="\t"); gid="subject"
        lf=f"{B}/til10_proportions_gc6.tsv" if ref=="TIL10" else f"{B}/lm22_proportions_gc6.tsv"
    r["score"]=(r.risk6-r.risk6.mean())/r.risk6.std(ddof=0)
    L=pd.read_csv(lf,sep="\t",index_col=0).loc[r.run.values]
    if ref=="TIL10":
        G={"T":["T.cells.CD4","T.cells.CD8","Tregs"],"B":["B.cells"],"NK":["NK.cells"],
           "Neu":["Neutrophils"],"My":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]}
    else:
        G={"T":["T cells CD4 naive","T cells CD4 memory resting","T cells CD4 memory activated",
               "T cells follicular helper","T cells regulatory (Tregs)","T cells gamma delta","T cells CD8"],
           "B":["B cells naive","B cells memory","Plasma cells"],
           "NK":["NK cells resting","NK cells activated"],"Neu":["Neutrophils"],
           "Eos":["Eosinophils"],"Mast":["Mast cells resting","Mast cells activated"],
           "My":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
                 "Dendritic cells resting","Dendritic cells activated"]}
    C=pd.DataFrame({k:L[[c for c in v if c in L.columns]].sum(axis=1) for k,v in G.items()})
    C=C.div(C.sum(axis=1),axis=0)
    CT=[c for c in C.columns if c!="My"]
    for c in C.columns: r[c]=C[c].values
    return r, gid, CT

def fit_predict(Xtr, ytr, wtr, Xte, mode):
    mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
    A=sm.add_constant((Xtr-mu)/sd); Bv=sm.add_constant((Xte-mu)/sd, has_constant="add")
    if mode=="weighted":
        m=sm.GLM(ytr, A, family=sm.families.Binomial(), freq_weights=wtr).fit()
    else:
        m=sm.Logit(ytr, A).fit(disp=0)
    return m.predict(Bv)

def evaluate(cohort, ref, mode, reps=20, seed=7):
    r,gid,CT=build(cohort,ref)
    y=r.y.values; g=r[gid].values; uq=np.unique(g)
    nper=r.groupby(gid)[gid].transform("size").values
    w=1.0/nper                                   # each participant totals weight 1
    if mode=="aggregate":                        # one averaged row per participant
        agg=r.groupby(gid).agg({**{c:"mean" for c in ["score"]+CT}, "y":"max"}).reset_index()
        r2=agg; y2=r2.y.values; g2=r2[gid].values
    rng=np.random.default_rng(seed)
    out={}
    for cols,key in ((["score"],"base"),(["score"]+CT,"full")):
        if mode=="aggregate":
            acc=np.zeros(len(y2)); cnt=np.zeros(len(y2))
            uq2=np.unique(g2)
            for _ in range(reps):
                order=rng.permutation(len(uq2)); pm={p:i for i,p in enumerate(uq2[order])}
                gr=np.array([pm[p] for p in g2])
                for tr,te in GroupKFold(n_splits=5).split(r2,y2,groups=gr):
                    if y2[tr].sum()<5: continue
                    try:
                        acc[te]+=fit_predict(r2.iloc[tr][cols].values.astype(float), y2[tr], None,
                                             r2.iloc[te][cols].values.astype(float), "plain"); cnt[te]+=1
                    except Exception: pass
            ok=cnt>0; out[key]=(acc[ok]/cnt[ok], y2[ok])
        else:
            acc=np.zeros(len(y)); cnt=np.zeros(len(y))
            for _ in range(reps):
                order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
                gr=np.array([pm[p] for p in g])
                for tr,te in GroupKFold(n_splits=5).split(r,y,groups=gr):
                    if y[tr].sum()<5: continue
                    try:
                        acc[te]+=fit_predict(r.iloc[tr][cols].values.astype(float), y[tr],
                                             w[tr]*len(tr)/w[tr].sum() if mode=="weighted" else None,
                                             r.iloc[te][cols].values.astype(float), mode); cnt[te]+=1
                    except Exception: pass
            ok=cnt>0
            # participant-level collapse for evaluation
            dfm=pd.DataFrame({"g":g[ok],"y":y[ok],"p":acc[ok]/cnt[ok]})
            a=dfm.groupby("g").agg(y=("y","max"),p=("p","mean"))
            out[key]=(a.p.values, a.y.values)
    (pb,yb),(pf,yf)=out["base"],out["full"]
    return roc_auc_score(yf,pf)-roc_auc_score(yb,pb)

print("Participant-level dAUC under three FITTING strategies")
print("(evaluation is participant-level in all three)\n")
print(f"  {'cohort':>7} {'ref':<6} {'(a) unweighted':>15} {'(b) balanced wt':>16} {'(c) aggregated':>15}")
for coh in ["acs","gc6"]:
    for ref in ["TIL10","LM22"]:
        vals=[]
        for mode in ["plain","weighted","aggregate"]:
            try: vals.append(f"{evaluate(coh,ref,mode):+.4f}")
            except Exception as e: vals.append("ERR")
        print(f"  {coh:>7} {ref:<6} {vals[0]:>15} {vals[1]:>16} {vals[2]:>15}", flush=True)
