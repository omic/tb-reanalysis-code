"""Both reviewers: bootstrap the ENTIRE CV procedure, not fixed out-of-fold
predictions, for the headline comparisons. Refits models inside each draw, so
model-fitting variability is captured.

Also computes PARTICIPANT-LEVEL dAUC for all six cohort-by-reference
combinations (reviewer item 3).
"""
import numpy as np, pandas as pd, sys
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

def til10_cols(L):
    G={"T":["T.cells.CD4","T.cells.CD8","Tregs"],"B":["B.cells"],"NK":["NK.cells"],
       "Neu":["Neutrophils"],"My":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]}
    C=pd.DataFrame({k:L[[c for c in v if c in L.columns]].sum(axis=1) for k,v in G.items()})
    return C.div(C.sum(axis=1),axis=0), "My"

def lm22_cols(L):
    G={"T":["T cells CD4 naive","T cells CD4 memory resting","T cells CD4 memory activated",
           "T cells follicular helper","T cells regulatory (Tregs)","T cells gamma delta","T cells CD8"],
       "B":["B cells naive","B cells memory","Plasma cells"],
       "NK":["NK cells resting","NK cells activated"],"Neu":["Neutrophils"],
       "Eos":["Eosinophils"],"Mast":["Mast cells resting","Mast cells activated"],
       "My":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
             "Dendritic cells resting","Dendritic cells activated"]}
    C=pd.DataFrame({k:L[[c for c in v if c in L.columns]].sum(axis=1) for k,v in G.items()})
    return C.div(C.sum(axis=1),axis=0), "My"

MARK={"T_cell":["ENSG00000010610","ENSG00000167286"],"B_cell":["ENSG00000177455","ENSG00000156738"],
      "NK":["ENSG00000115308","ENSG00000149294"],"Monocyte":["ENSG00000170458","ENSG00000203747"],
      "Neutrophil":["ENSG00000163563","ENSG00000197561"],"Erythroid":["ENSG00000158578","ENSG00000244734"],
      "Platelet":["ENSG00000163736","ENSG00000163737"]}

def marker_cols(cohort, runs):
    import gzip
    gs=f"{B}/acs_recount/gene_sums.gz" if cohort=="acs" else f"{B}/gc6/gene_sums.gz"
    with gzip.open(gs,"rt") as fh:
        e=pd.read_csv(fh,sep="\t",comment="#",index_col=0)
    e.index=[i.split(".")[0] for i in e.index]
    lib=e.sum(axis=0); cpm=e.divide(lib,axis=1)*1e6
    X=np.log2(cpm+1.0)[list(runs)]
    av=set(X.index); d={}
    for ct,gl in MARK.items():
        gg=[g for g in gl if g in av]
        if gg: d[ct]=(2**X.loc[gg]-1).clip(lower=0).sum(axis=0)
    C=pd.DataFrame(d); C=C.div(C.sum(axis=1),axis=0)
    return C, "Monocyte"

def load(cohort):
    if cohort=="acs":
        import analysis_set
        r=pd.read_csv(f"{B}/risk6_acs.tsv",sep="\t"); gid="participant_id"
        r=analysis_set.apply(r,gid,B)
    else:
        r=pd.read_csv(f"{B}/risk6_gc6.tsv",sep="\t"); gid="subject"
    r["score"]=(r.risk6-r.risk6.mean())/r.risk6.std(ddof=0)
    return r, gid

def oof_refit(df, y, g, cols, reps, rng):
    """Out-of-fold predictions, refitting every model. Returns averaged preds."""
    uq=np.unique(g); acc=np.zeros(len(y)); cnt=np.zeros(len(y))
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g])
        for tr,te in GroupKFold(n_splits=5).split(df,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=df.iloc[tr][cols].values.astype(float); Xte=df.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                acc[te]+=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add")); cnt[te]+=1
            except Exception: pass
    ok=cnt>0; o=np.full(len(y),np.nan); o[ok]=acc[ok]/cnt[ok]
    return o, ok

def run(cohort, ref, DRAWS=300, REPS=4):
    r,gid=load(cohort)
    if ref=="TIL10":
        L=pd.read_csv(f"{B}/til10_proportions_{'acs' if cohort=='acs' else 'gc6'}.tsv",sep="\t",index_col=0).loc[r.run.values]
        C,refcat=til10_cols(L)
    elif ref=="LM22":
        f=f"{B}/lm22_proportions.tsv" if cohort=="acs" else f"{B}/lm22_proportions_gc6.tsv"
        L=pd.read_csv(f,sep="\t",index_col=0).loc[r.run.values]; C,refcat=lm22_cols(L)
    else:
        C,refcat=marker_cols(cohort, r.run.values)
    CT=[c for c in C.columns if c!=refcat]
    for c in C.columns: r[c]=C[c].values
    y=r.y.values; g=r[gid].values; uq=np.unique(g)
    blocks={p:np.where(g==p)[0] for p in uq}

    rng=np.random.default_rng(7)
    p1,ok1=oof_refit(r,y,g,["score"],20,rng)
    p2,ok2=oof_refit(r,y,g,["score"]+CT,20,rng)
    ok=ok1&ok2
    run_d=roc_auc_score(y[ok],p2[ok])-roc_auc_score(y[ok],p1[ok])

    # participant-level point estimate
    def plevel(pa,pb,mask):
        dfm=pd.DataFrame({"g":g[mask],"y":y[mask],"a":pa[mask],"b":pb[mask]})
        agg=dfm.groupby("g").agg(y=("y","max"),a=("a","mean"),b=("b","mean"))
        return roc_auc_score(agg.y,agg.b)-roc_auc_score(agg.y,agg.a), agg
    part_d,_=plevel(p1,p2,ok)

    # FULL bootstrap: resample participants, REFIT the whole CV inside each draw
    vals_run=[]; vals_part=[]
    for b in range(DRAWS):
        br=np.random.default_rng(1000+b)
        pick=br.choice(uq,len(uq),True)
        idx=np.concatenate([blocks[p] for p in pick])
        # relabel groups so resampled copies are distinct clusters
        gg=np.concatenate([[f"{p}_{k}"]*len(blocks[p]) for k,p in enumerate(pick)])
        rb=r.iloc[idx].reset_index(drop=True); yb=y[idx]
        if yb.sum()<8 or yb.sum()==len(yb): continue
        try:
            q1,o1=oof_refit(rb,yb,gg,["score"],REPS,br)
            q2,o2=oof_refit(rb,yb,gg,["score"]+CT,REPS,br)
            m=o1&o2
            if m.sum()<50 or yb[m].sum()<5: continue
            vals_run.append(roc_auc_score(yb[m],q2[m])-roc_auc_score(yb[m],q1[m]))
            dfm=pd.DataFrame({"g":gg[m],"y":yb[m],"a":q1[m],"b":q2[m]})
            ag=dfm.groupby("g").agg(y=("y","max"),a=("a","mean"),b=("b","mean"))
            if ag.y.nunique()>1:
                vals_part.append(roc_auc_score(ag.y,ag.b)-roc_auc_score(ag.y,ag.a))
        except Exception: continue
    vr=np.array(vals_run); vp=np.array(vals_part)
    print(f"{cohort:>7} {ref:<12} run {run_d:+.4f} [{np.percentile(vr,2.5):+.4f},{np.percentile(vr,97.5):+.4f}] "
          f"| part {part_d:+.4f} [{np.percentile(vp,2.5):+.4f},{np.percentile(vp,97.5):+.4f}]  (n={len(vr)})",
          flush=True)

print("FULL CV-inside-bootstrap (models refit in every draw); run-level and participant-level")
print(f"{'cohort':>7} {'reference':<12} {'run dAUC [95% CI]':<34} | participant dAUC [95% CI]", flush=True)
for coh in ["acs","gc6"]:
    for ref in ["Marker","TIL10","LM22"]:
        try: run(coh,ref)
        except Exception as e: print(f"{coh:>7} {ref:<12} FAILED: {e}", flush=True)
