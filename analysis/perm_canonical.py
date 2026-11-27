"""Null rejection rates for the ACS permutation arms, at 4000 permutations.

[CORRECTED 2026-11-27.] This docstring used to say "ONE canonical permutation run
per quantity, so every number in the paper traces to a single stated run". That
was false, and a false provenance claim in this paper of all papers is worse than
the gap it was covering. What this script reports is NOT what the manuscript
publishes for the controlled contrast:

                     run-level statistic   clustered scaling   seed   gives
  this script        likelihood ratio      scaled (cov_type)   31     39.5 / 6.7
  the manuscript     Wald, HC0             UNSCALED            909    38.5 / 7.0

Both reproduce exactly; they are different quantities. The published pair comes
from unit_vs_statistic.py via figure_inputs_item6.py, which holds the statistic
and the finite-sample scaling fixed across the two arms so that only the cluster
definition differs. That is the controlled contrast, and it is the one to cite.

What this script is still good for: an independent arm, on a different seed and a
different run-level statistic, that reaches the same conclusion. Cite it as that.

These are rejection rates under PERMUTED labels. They are not permutation
p-values for the observed data; nothing here compares an observed statistic to a
permuted distribution. For that, see permutation_pvalue.py.

Six-term = surrogate comparator + 6 marker-based composition terms.
Four-term = RISK6geo + 4 TIL10 terms.
Writes perm_canonical.json beside the data.
"""
import numpy as np, pandas as pd, gzip
from scipy import stats
import statsmodels.api as sm

import os as _os
B=_os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
NPERM=4000

ss=pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv",sep="\t")
pm=pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv",sep="\t")
d=ss.merge(pm,on="run",how="inner"); d["y"]=d.group.str.contains("case").astype(int)
# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set
d=analysis_set.apply(d,"participant_id",B)

with gzip.open(f"{B}/acs_recount/gene_sums.gz","rt") as fh:
    e=pd.read_csv(fh,sep="\t",comment="#",index_col=0)
e.index=[i.split(".")[0] for i in e.index]
lib=e.sum(axis=0); X=np.log2(e.divide(lib,axis=1)*1e6+1.0)[d.run.tolist()]
av=set(X.index)

# ---- six-term: surrogate score + 6 marker proportions ----
SYM={"GBP5":"ENSG00000154451","FCGR1A":"ENSG00000150337","FCGR1B":"ENSG00000198019",
 "SERPING1":"ENSG00000088992","TUBGCP6":"ENSG00000128159","TRAFD1":"ENSG00000135148",
 "STAT1":"ENSG00000115415","GBP1":"ENSG00000117228","GBP2":"ENSG00000162645",
 "GBP4":"ENSG00000162654","SCARF1":"ENSG00000074660","BATF2":"ENSG00000168062",
 "ETV7":"ENSG00000010030","TAP1":"ENSG00000168394","ANKRD22":"ENSG00000152766",
 "SEPT4":"ENSG00000108387"}
used={s:g for s,g in SYM.items() if g in av}
z=X.loc[[used[s] for s in used]].T; z=(z-z.mean())/z.std(ddof=0)
acs=z.values.mean(axis=1); d["acs_z"]=(acs-acs.mean())/acs.std(ddof=0)

MARK={"T_cell":["ENSG00000010610","ENSG00000167286"],"B_cell":["ENSG00000177455","ENSG00000156738"],
 "NK":["ENSG00000115308","ENSG00000149294"],"Monocyte":["ENSG00000170458","ENSG00000203747"],
 "Neutrophil":["ENSG00000163563","ENSG00000197561"],"Erythroid":["ENSG00000158578","ENSG00000244734"],
 "Platelet":["ENSG00000163736","ENSG00000163737"]}
cm={}
for ct,gl in MARK.items():
    gg=[g for g in gl if g in av]
    if gg: cm[ct]=(2**X.loc[gg]-1).clip(lower=0).sum(axis=0)
C=pd.DataFrame(cm); C=C.div(C.sum(axis=1),axis=0)
CT6=[c for c in C.columns if c!="Monocyte"]
for c in C.columns: d[c]=C[c].values

# ---- four-term: RISK6geo + 4 TIL10 terms ----
r6=pd.read_csv(f"{B}/risk6_acs.tsv",sep="\t")[["run","risk6"]]
d=d.merge(r6,on="run",how="inner")
d["score"]=(d.risk6-d.risk6.mean())/d.risk6.std(ddof=0)
L=pd.read_csv(f"{B}/til10_proportions_acs.tsv",sep="\t",index_col=0).loc[d.run.values]
G={"T":["T.cells.CD4","T.cells.CD8","Tregs"],"B":["B.cells"],"NK":["NK.cells"],
   "Neu":["Neutrophils"],"My":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]}
C4=pd.DataFrame({k:L[[c for c in v if c in L.columns]].sum(axis=1) for k,v in G.items()})
C4=C4.div(C4.sum(axis=1),axis=0)
CT4=[c for c in C4.columns if c!="My"]
for c in C4.columns: d[c]=C4[c].values

y=d.y.values; g=d.participant_id.values; uq=np.unique(g)
plab={p:y[g==p][0] for p in uq}
print(f"ACS {len(d)} runs / {len(uq)} participants; NPERM={NPERM}\n")

def rates(score, CT, label):
    A=sm.add_constant(d[[score]]); Bm=sm.add_constant(d[[score]+CT])
    idx=[Bm.columns.get_loc(c) for c in CT]
    R=np.zeros((len(idx),Bm.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    rng=np.random.default_rng(31)
    nr=nc=n=0
    for _ in range(NPERM):
        perm=rng.permutation(list(plab.values())); mp=dict(zip(uq,perm))
        yy=np.array([mp[p] for p in g])
        if yy.sum()<5 or yy.sum()==len(yy): continue
        try:
            q1=sm.Logit(yy,A).fit(disp=0); q2=sm.Logit(yy,Bm).fit(disp=0)
            pr=stats.chi2.sf(2*(q2.llf-q1.llf),len(CT))
            f=sm.Logit(yy,Bm).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
            b,V=f.params.values,f.cov_params().values
            W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
            pc=stats.chi2.sf(W,len(idx))
        except Exception: continue
        n+=1; nr+=(pr<0.05); nc+=(pc<0.05)
    out={}
    for nm,k in (("run-level",nr),("clustered",nc)):
        ph=k/n; h=1.96*np.sqrt(ph*(1-ph)/n)
        print(f"  [{label}] {nm:<10} {100*ph:5.1f}%  95% CI [{100*(ph-h):.1f},{100*(ph+h):.1f}]  (n={n})")
        out[nm]=dict(rate=ph, lo=ph-h, hi=ph+h, rejections=int(k), draws_used=int(n))
    return out

# Printing to stdout meant these rates lived only in a terminal, so the card's own
# rule that numbers come only from result files could not be met for them. The JSON
# below is that result file. It records the draws actually USED, which is not NPERM:
# a draw whose permuted labels give fewer than 5 cases is skipped.
RESULTS={"script":"perm_canonical.py","nperm_requested":NPERM,"seed":31,
         "cohort":"acs","n_runs":int(len(d)),"n_participants":int(len(uq)),
         "arms":{}}
RESULTS["arms"]["6-term surrogate"]=rates("acs_z", CT6, "6-term surrogate")
RESULTS["arms"]["4-term RISK6geo"]=rates("score", CT4, "4-term RISK6geo")

import json as _json
_out=f"{B}/perm_canonical.json"
with open(_out,"w",encoding="utf-8") as _fh:
    _json.dump(RESULTS,_fh,indent=1)
print("")
print(f"wrote {_out}")

# These are NULL REJECTION RATES under permuted labels. They are NOT permutation
# p-values for the observed data: nothing here compares an observed statistic to
# the permuted ones. Do not cite this file for the paper's permutation p.
print("NOTE: null rejection rates under permuted labels, not permutation p-values"
      " for the observed data.")
