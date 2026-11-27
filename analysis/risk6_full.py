"""EVERY analysis against RISK6geo. One comparator throughout. No carried-over numbers."""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import sys; sys.path.insert(0,_BASE)
# The line above puts TB_DATA_DIR on sys.path, which finds a sibling module
# only because a copy of it happens to sit in the data tree. A fresh deposit
# checkout has data there and code here, so insert this script's own
# directory too, and after the line above so that it is searched first.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import gzip, numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LogisticRegression
import statsmodels.api as sm
BASE = _BASE
np.seterr(all="ignore")

GRP_T={"T_cell":["T.cells.CD4","T.cells.CD8","Tregs"],"B_cell":["B.cells"],"NK":["NK.cells"],
       "Monocyte":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"],"Neutrophil":["Neutrophils"]}
GRP_L={"T_cell":"T cells","B_cell":"B cells","NK":"NK"}

def load(coh):
    if coh=="ACS":
        import analysis_set
        d=pd.read_csv(f"{BASE}/risk6_acs.tsv",sep="\t")
        d=analysis_set.apply(d,"participant_id",BASE)
        d["subj"]=d.participant_id
        ss=pd.read_csv(f"{BASE}/acs_recount/acs_samplesheet.tsv",sep="\t")[["run","bin"]]
        d=d.merge(ss,on="run",how="left"); d["site"]="ACS"
        gs=f"{BASE}/acs_recount/gene_sums.gz"; til=f"{BASE}/til10_proportions_acs.tsv"
    else:
        d=pd.read_csv(f"{BASE}/risk6_gc6.tsv",sep="\t"); d["subj"]=d.subject; d["bin"]=np.nan
        gs=f"{BASE}/gc6/gene_sums.gz"; til=f"{BASE}/til10_proportions_gc6.tsv"
    d["score"]=(d.risk6-d.risk6.mean())/d.risk6.std(ddof=0)
    return d, gs, til

def markers(gs, runs, idx):
    MK={"T_cell":["ENSG00000010610","ENSG00000167286"],"B_cell":["ENSG00000177455","ENSG00000156738"],
        "NK":["ENSG00000115308","ENSG00000149294"],"Monocyte":["ENSG00000170458","ENSG00000203747"],
        "Neutrophil":["ENSG00000163563","ENSG00000197561"],"Erythroid":["ENSG00000158578","ENSG00000244734"],
        "Platelet":["ENSG00000163736","ENSG00000163737"]}
    with gzip.open(gs,"rt") as fh: e=pd.read_csv(fh,sep="\t",comment="#",index_col=0)
    e.index=[i.split(".")[0] for i in e.index]; av=set(e.index)
    lib=e.sum(0); cpm=e.divide(lib,axis=1)*1e6; L=np.log2(cpm+1.0)[list(runs)]
    comp={k:(2**L.loc[[g for g in v if g in av]]-1).clip(lower=0).sum(0) for k,v in MK.items()
          if any(g in av for g in v)}
    C=pd.DataFrame(comp); C=C.div(C.sum(1),axis=0); C.index=idx
    return C,[c for c in C.columns if c!="Monocyte"]

def til10(path,runs,idx):
    P=pd.read_csv(path,sep="\t",index_col=0).loc[list(runs)]
    L=pd.DataFrame({k:P[v].sum(1).values for k,v in GRP_T.items()},index=idx)
    return L,[c for c in L.columns if c!="Monocyte"]

def lm22(runs,idx):
    P=pd.read_csv(f"{BASE}/lm22_proportions.tsv",sep="\t",index_col=0).loc[list(runs)]
    g={"T_cell":[c for c in P.columns if c.startswith("T cells")],
       "B_cell":[c for c in P.columns if c.startswith("B cells")]+["Plasma cells"],
       "NK":[c for c in P.columns if c.startswith("NK")],
       "Monocyte":["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2","Dendritic cells resting","Dendritic cells activated"],
       "Neutrophil":["Neutrophils"],"Eosinophil":["Eosinophils"],"Mast":[c for c in P.columns if c.startswith("Mast")]}
    L=pd.DataFrame({k:P[v].sum(1).values for k,v in g.items()},index=idx)
    return L,[c for c in L.columns if c!="Monocyte"]

def oofp(d,y,g,uq,cols,reps=10,seed=3,pen=None,Cp=1.0):
    rng=np.random.default_rng(seed); acc=np.zeros(len(y)); cnt=np.zeros(len(y))
    for _ in range(reps):
        order=rng.permutation(len(uq)); pm={p:i for i,p in enumerate(uq[order])}
        gr=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=5)
        for tr,te in gk.split(d,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=d.iloc[tr][cols].values.astype(float); Xte=d.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                if pen=="l2":
                    m=LogisticRegression(penalty="l2",C=Cp,max_iter=3000); m.fit((Xtr-mu)/sd,y[tr])
                    acc[te]+=m.predict_proba((Xte-mu)/sd)[:,1]
                else:
                    m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                    acc[te]+=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add"))
                cnt[te]+=1
            except Exception: pass
    return acc/np.maximum(cnt,1)

def boot_ci(y,g,uq,p1,p2,n=2000,seed=17):
    rng=np.random.default_rng(seed); ib={p:np.where(g==p)[0] for p in uq}; out=[]
    for _ in range(n):
        pick=rng.choice(uq,size=len(uq),replace=True)
        rows=np.concatenate([ib[p] for p in pick]); yy=y[rows]
        if yy.sum()<5 or (1-yy).sum()<5: continue
        out.append(roc_auc_score(yy,p2[rows])-roc_auc_score(yy,p1[rows]))
    o=np.array(out); return o.mean(),np.percentile(o,2.5),np.percentile(o,97.5)

def wald(X,y,g,terms):
    f=sm.Logit(y,X).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
    idx=[X.columns.get_loc(t) for t in terms]
    R=np.zeros((len(idx),X.shape[1]))
    for i,j in enumerate(idx): R[i,j]=1
    b,V=f.params.values,f.cov_params().values
    return float(b@R.T@np.linalg.inv(R@V@R.T)@R@b),len(idx)

RES={}
for coh in ("ACS","GC6-74"):
    d,gs,til=load(coh); y=d.y.values; g=d.subj.values; uq=np.unique(g)
    refs={}
    Lm,Cm=markers(gs,d.run,d.index); refs["Marker-based"]=(Lm,Cm)
    Lt,Ct=til10(til,d.run,d.index);  refs["TIL10"]=(Lt,Ct)
    if coh=="ACS":
        Ll,Cl=lm22(d.run,d.index);   refs["LM22"]=(Ll,Cl)
    print(f"\n{'='*86}\n[{coh}] n={len(d)} samples / {len(uq)} participants / {y.sum()} cases"
          f"   RISK6geo alone AUC={roc_auc_score(y,d.score):.4f}\n{'='*86}")
    p1=oofp(d,y,g,uq,["score"])
    base_auc=roc_auc_score(y,p1)
    print(f"  RISK6geo alone, OUT-OF-SAMPLE AUC = {base_auc:.4f}")
    for name,(L,CT) in refs.items():
        dd=d.copy()
        for c in CT: dd[c]=L[c].values
        B=sm.add_constant(dd[["score"]+CT])
        a1=roc_auc_score(y,sm.Logit(y,sm.add_constant(dd[["score"]])).fit(disp=0).predict(sm.add_constant(dd[["score"]])))
        a2=roc_auc_score(y,sm.Logit(y,B).fit(disp=0).predict(B))
        W,df_=wald(B,y,g,CT); pw=stats.chi2.sf(W,df_)
        p2=oofp(dd,y,g,uq,["score"]+CT)
        m,lo,hi=boot_ci(y,g,uq,p1,p2)
        ca=roc_auc_score(y,sm.Logit(y,sm.add_constant(dd[CT])).fit(disp=0).predict(sm.add_constant(dd[CT])))
        print(f"  {name:13s} comp-only AUC={ca:.4f}  in-samp dAUC={a2-a1:+.4f}  "
              f"OOS dAUC={roc_auc_score(y,p2)-base_auc:+.4f} [{lo:+.4f},{hi:+.4f}]  Wald p={pw:.4f} (df {df_})")
        RES[(coh,name)]=dict(comp=ca,ins=a2-a1,oos=roc_auc_score(y,p2)-base_auc,lo=lo,hi=hi,p=pw,df=df_,
                             p1=p1,p2=p2,CT=CT,dd=dd)
    # calibration + DCA against RISK6geo, TIL10
    r=RES[(coh,"TIL10")]
    print(f"\n  CALIBRATION (RISK6geo, recomputed):")
    for nm,pr in (("RISK6geo alone",p1),("+ composition",r["p2"])):
        lp=np.log(np.clip(pr,1e-6,1-1e-6)/(1-np.clip(pr,1e-6,1-1e-6)))
        f=sm.Logit(y,sm.add_constant(lp)).fit(disp=0)
        print(f"    {nm:16s} intercept={f.params[0]:+.3f}  slope={f.params[1]:.3f}")
    print(f"  DECISION CURVE (RISK6geo):")
    for th in (0.10,0.20,0.30,0.40):
        nb=lambda pr: ((pr>=th)&(y==1)).sum()/len(y)-((pr>=th)&(y==0)).sum()/len(y)*(th/(1-th))
        print(f"    threshold {th:.2f}: alone {nb(p1):+.4f}  +comp {nb(r['p2']):+.4f}  diff {nb(r['p2'])-nb(p1):+.4f}")
import pickle; pickle.dump({k:{kk:vv for kk,vv in v.items() if kk not in ('p1','p2','dd')} for k,v in RES.items()}, open(f"{BASE}/risk6_full.pkl","wb"))
