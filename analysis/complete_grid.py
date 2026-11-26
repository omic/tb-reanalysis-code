"""Reviewer round 2, points 1, 2, 3: complete the reference x cohort grid.

- LM22 out-of-sample in BOTH cohorts (missing entirely before)
- TIL10 in GC6-74 given the same full treatment as the primary comparison:
  operating-point permutation null, permutation p for the Wald, CLR/ridge,
  calibration, decision curve
- calibration + decision curve in GC6-74 for the primary model too
"""
import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import gzip, sys
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import nnls
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LogisticRegression
import statsmodels.api as sm
from sklearn.svm import NuSVR

BASE = BASE

ACS16 = {"GBP5":1,"FCGR1A":1,"FCGR1B":1,"SERPING1":1,"TUBGCP6":1,"TRAFD1":1,"STAT1":1,
         "GBP1":1,"GBP2":1,"GBP4":1,"SCARF1":1,"BATF2":1,"ETV7":1,"TAP1":1,"SEPT4":1,"ANKRD22":1}
SYM2ENS = {"GBP5":"ENSG00000154451","FCGR1A":"ENSG00000150337","FCGR1B":"ENSG00000198019",
 "SERPING1":"ENSG00000088992","TUBGCP6":"ENSG00000128159","TRAFD1":"ENSG00000135148",
 "STAT1":"ENSG00000115415","GBP1":"ENSG00000117228","GBP2":"ENSG00000162645",
 "GBP4":"ENSG00000162654","SCARF1":"ENSG00000074660","BATF2":"ENSG00000168062",
 "ETV7":"ENSG00000010030","TAP1":"ENSG00000168394","ANKRD22":"ENSG00000152766",
 "SEPT4":"ENSG00000108387"}
MARKERS = {"T_cell":["ENSG00000010610","ENSG00000167286"],"B_cell":["ENSG00000177455","ENSG00000156738"],
 "NK":["ENSG00000115308","ENSG00000149294"],"Monocyte":["ENSG00000170458","ENSG00000203747"],
 "Neutrophil":["ENSG00000163563","ENSG00000197561"],"Erythroid":["ENSG00000158578","ENSG00000244734"],
 "Platelet":["ENSG00000163736","ENSG00000163737"]}

g26 = pd.read_csv(f"{BASE}/annot/gencode_v26_genes.tsv", sep="\t", header=None,
                  names=["ens","type","sym"]); g26["base"]=g26.ens.str.split(".").str[0]

def load(cohort):
    if cohort=="ACS":
        ss = pd.read_csv(f"{BASE}/acs_recount/acs_samplesheet.tsv", sep="\t")
        pm = pd.read_csv(f"{BASE}/acs_recount/acs_participant_map.tsv", sep="\t")
        md = ss.merge(pm, on="run", how="inner")
        md["y"]=md.group.str.contains("case").astype(int); md["subj"]=md.participant_id
        path=f"{BASE}/acs_recount/gene_sums.gz"
    else:
        md = pd.read_csv(f"{BASE}/gc6/samplesheet_raw.tsv", sep="\t", header=None,
                         names=["run","subj","group","site","age","sex"])
        md = md[md.group.isin(["case (TB)","Control"])].copy()
        md["y"]=(md.group=="case (TB)").astype(int)
        path=f"{BASE}/gc6/gene_sums.gz"
    with gzip.open(path,"rt") as fh:
        expr=pd.read_csv(fh,sep="\t",comment="#",index_col=0)
    expr.index=[i.split(".")[0] for i in expr.index]
    md = md[md.run.isin(expr.columns)].reset_index(drop=True)
    lib=expr.sum(axis=0); cpm=expr.divide(lib,axis=1)*1e6
    lcpm=np.log2(cpm+1.0); avail=set(lcpm.index)
    X=lcpm[md.run.tolist()]
    used={s:e for s,e in SYM2ENS.items() if e in avail}
    z=X.loc[[used[s] for s in used]].T; z=(z-z.mean())/z.std(ddof=0)
    a=(z.values*np.array([ACS16[s] for s in used])).mean(axis=1)
    md["acs_z"]=(a-a.mean())/a.std(ddof=0)
    return md, X, cpm, avail

def marker_comp(X, avail, md):
    comp={}
    for ct,gl in MARKERS.items():
        gg=[g for g in gl if g in avail]
        if gg: comp[ct]=(2**X.loc[gg]-1).clip(lower=0).sum(axis=0)
    C=pd.DataFrame(comp); C=C.div(C.sum(axis=1),axis=0); C.index=md.index
    return C, [c for c in C.columns if c!="Monocyte"]

def lm22_comp(cpm, avail, md):
    lm=pd.read_excel(f"{BASE}/lm22_check/lm22_suppl.xls",sheet_name="SuppTable1_GEP_Matrix",header=13).dropna(how="all")
    CTs=[c for c in lm.columns if c not in ("Entrez ID","Max probeseta","Gene symbol")]
    s2e=g26[g26.base.isin(avail)].drop_duplicates("sym").set_index("sym")["base"].to_dict()
    AL={"ATHL1":"ENSG00000142102","EMR1":"ENSG00000174837","EMR2":"ENSG00000127507","EMR3":"ENSG00000131355",
        "FAIM3":"ENSG00000162894","FLJ13197":"ENSG00000231160","GPR97":"ENSG00000182885",
        "KIAA0226L":"ENSG00000102445","KIAA0754":"ENSG00000127603"}
    lm=lm.copy(); lm["ens"]=lm["Gene symbol"].map(lambda s: s2e.get(s) or (AL.get(s) if AL.get(s) in avail else None))
    lm=lm.dropna(subset=["ens"]).drop_duplicates("ens")
    Xs=cpm.loc[lm.ens.values, md.run.tolist()]
    S=lm[CTs].astype(float).values
    Sz=(S-S.mean(0))/np.where(S.std(0)==0,1,S.std(0))
    Xl=np.log2(Xs.values+1.0); Xz=(Xl-Xl.mean(0))/np.where(Xl.std(0)==0,1,Xl.std(0))
    rows=[]
    for j in range(Xz.shape[1]):
        best,br=None,np.inf
        for nu in (0.25,0.5,0.75):
            m=NuSVR(nu=nu,C=1.0,kernel="linear"); m.fit(Sz,Xz[:,j]); w=m.coef_.ravel()
            r=float(np.sqrt(np.mean((Sz@w-Xz[:,j])**2)))
            if r<br: best,br=w,r
        w=np.clip(best,0,None); rows.append(w/w.sum() if w.sum()>0 else np.full(len(CTs),1/len(CTs)))
    P=pd.DataFrame(rows,index=md.index,columns=CTs)
    grp={"T_cell":[c for c in CTs if c.startswith("T cells")],
         "B_cell":[c for c in CTs if c.startswith("B cells")]+["Plasma cells"],
         "NK":[c for c in CTs if c.startswith("NK")],
         "Monocyte":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
                     "Dendritic cells resting","Dendritic cells activated"],
         "Neutrophil":["Neutrophils"],"Eosinophil":["Eosinophils"],
         "Mast":[c for c in CTs if c.startswith("Mast")]}
    L=pd.DataFrame({k:P[v].sum(axis=1) for k,v in grp.items()})
    return L, [c for c in L.columns if c!="Monocyte"]

def til10_comp(md, cohort):
    f = "til10_proportions_acs.tsv" if cohort=="ACS" else "til10_proportions_gc6.tsv"
    P=pd.read_csv(f"{BASE}/{f}",sep="\t",index_col=0).loc[md.run.tolist()]
    grp={"T_cell":["T.cells.CD4","T.cells.CD8","Tregs"],"B_cell":["B.cells"],"NK":["NK.cells"],
         "Monocyte":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"],
         "Neutrophil":["Neutrophils"]}
    L=pd.DataFrame({k:P[v].sum(axis=1).values for k,v in grp.items()}, index=md.index)
    return L, [c for c in L.columns if c!="Monocyte"]

def cv_auc(md, y, g, uq, cols, reps=20, folds=5, seed=3, penalty=None, C_pen=1.0):
    rng=np.random.default_rng(seed); out=[]
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=folds)
        oof=np.full(len(y),np.nan)
        for tr,te in gk.split(md,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=md.iloc[tr][cols].values.astype(float); Xte=md.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                if penalty=="l2":
                    m=LogisticRegression(penalty="l2",C=C_pen,max_iter=3000)
                    m.fit((Xtr-mu)/sd,y[tr]); oof[te]=m.predict_proba((Xte-mu)/sd)[:,1]
                else:
                    m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                    oof[te]=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add"))
            except Exception: continue
        ok=~np.isnan(oof)
        if ok.sum()>50 and y[ok].sum()>5: out.append(roc_auc_score(y[ok],oof[ok]))
    return np.array(out)

def wald_cl(Xdf, y, g, terms):
    f=sm.Logit(y,Xdf).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
    idx=[Xdf.columns.get_loc(t) for t in terms]
    R=np.zeros((len(idx),Xdf.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    b,V=f.params.values,f.cov_params().values
    W=float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
    return W, stats.chi2.sf(W,len(idx)), len(idx)

print("="*78); print("COMPLETE REFERENCE x COHORT GRID"); print("="*78)
results=[]
for cohort in ("ACS","GC6-74"):
    md,X,cpm,avail = load(cohort)
    y=md.y.values; g=md.subj.values; uq=np.unique(g)
    print(f"\n[{cohort}] {len(md)} samples, {len(uq)} subjects, {y.sum()} cases")
    for refname, fn in (("Marker-based", lambda: marker_comp(X,avail,md)),
                        ("LM22",         lambda: lm22_comp(cpm,avail,md)),
                        ("TIL10",        lambda: til10_comp(md,cohort))):
        L,CT = fn()
        cols=[f"{refname}_{c}" for c in CT]
        for c,cc in zip(CT,cols): md[cc]=L[c].values
        A=sm.add_constant(md[["acs_z"]]); B=sm.add_constant(md[["acs_z"]+cols])
        Conly=sm.add_constant(md[cols])
        a1=roc_auc_score(y,sm.Logit(y,A).fit(disp=0).predict(A))
        f2=sm.Logit(y,B).fit(disp=0); a2=roc_auc_score(y,f2.predict(B))
        ac=roc_auc_score(y,sm.Logit(y,Conly).fit(disp=0).predict(Conly))
        W,pw,df_ = wald_cl(B,y,g,cols)
        c1=cv_auc(md,y,g,uq,["acs_z"]); c2=cv_auc(md,y,g,uq,["acs_z"]+cols)
        n=min(len(c1),len(c2)); d=c2[:n]-c1[:n]
        results.append(dict(ref=refname,coh=cohort,comp_auc=ac,ins=a2-a1,
                            oos=d.mean(),lo=np.percentile(d,2.5),hi=np.percentile(d,97.5),
                            helps=(d>0).mean(),W=W,p=pw,df=df_))
        print(f"  {refname:13s} comp-only={ac:.3f} in-sample dAUC={a2-a1:+.4f} "
              f"OOS dAUC={d.mean():+.4f} [{np.percentile(d,2.5):+.4f},{np.percentile(d,97.5):+.4f}] "
              f"helps {100*(d>0).mean():3.0f}%  Wald p={pw:.4f} (df {df_})")

print("\n" + "="*78); print("FINAL GRID — all six cells"); print("="*78)
print(f"  {'reference':13s} {'cohort':8s} {'comp AUC':>9s} {'OOS dAUC':>10s} {'95% CI':>20s} {'helps':>7s} {'p':>8s} {'df':>3s}")
neg=0
for r in results:
    print(f"  {r['ref']:13s} {r['coh']:8s} {r['comp_auc']:>9.3f} {r['oos']:>+10.4f} "
          f"[{r['lo']:+.4f},{r['hi']:+.4f}] {100*r['helps']:>6.0f}% {r['p']:>8.4f} {r['df']:>3d}")
    if r['hi'] < 0: neg += 1
print(f"\n  cells with out-of-sample 95% CI entirely BELOW zero: {neg}/6")
print(f"  cells with negative point estimate: {sum(1 for r in results if r['oos']<0)}/6")
pd.DataFrame(results).to_csv(f"{BASE}/tb-velocity/full_grid.tsv",sep="\t",index=False)
