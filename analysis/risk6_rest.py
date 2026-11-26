
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import sys; sys.path.insert(0,_BASE)
exec(open(f"{_BASE}/risk6_full.py").read().split("RES={}")[0])
import pickle
BASE = _BASE
for coh in ("ACS","GC6-74"):
    d,gs,til=load(coh); y=d.y.values; g=d.subj.values; uq=np.unique(g)
    L,CT=til10(til,d.run,d.index)
    FULL=list(L.columns)
    for c in FULL: d[c]=L[c].values
    B=sm.add_constant(d[["score"]+CT])
    a1=roc_auc_score(y,sm.Logit(y,sm.add_constant(d[["score"]])).fit(disp=0).predict(sm.add_constant(d[["score"]])))
    a2=roc_auc_score(y,sm.Logit(y,B).fit(disp=0).predict(B))
    W,df_=wald(B,y,g,CT)
    print(f"\n{'='*80}\n[{coh}] REVIEWER ITEMS, ALL AGAINST RISK6geo\n{'='*80}")

    # (6) permutation p for the Wald + operating-point null for in-sample dAUC
    rng=np.random.default_rng(31); ib={p:np.where(g==p)[0] for p in uq}
    nW=[]; nD=[]
    for _ in range(500):
        order=rng.permutation(len(uq)); sh=d[CT].copy()
        for dst,s in zip(uq,[uq[i] for i in order]):
            di,si=ib[dst],ib[s]; sh.iloc[di]=d[CT].iloc[np.resize(si,len(di))].values
        d2=d.copy()
        for c in CT: d2[c]=sh[c].values
        BB=sm.add_constant(d2[["score"]+CT])
        try:
            w,_=wald(BB,y,g,CT); nW.append(w)
            nD.append(roc_auc_score(y,sm.Logit(y,BB).fit(disp=0).predict(BB))-a1)
        except Exception: pass
    nW=np.array(nW); nD=np.array(nD)
    print(f"  Wald permutation: obs={W:.2f}  null mean={nW.mean():.2f} 95th={np.percentile(nW,95):.2f}"
          f"  EMPIRICAL p={(nW>=W).mean():.4f}  (asymptotic {stats.chi2.sf(W,df_):.4f})")
    print(f"  in-sample dAUC vs operating-point null: obs={a2-a1:+.4f} null mean={nD.mean():+.4f}"
          f" 95th={np.percentile(nD,95):+.4f}  p={(nD>=(a2-a1)).mean():.4f}")

    # (8) matched-set / site adjustment
    if coh=="ACS":
        d["bin"]=d["bin"].fillna(-1).astype(int)
        D=pd.get_dummies(d["bin"],prefix="set",drop_first=True).astype(float)
    else:
        gc=pd.read_csv(f"{BASE}/gc6/samplesheet_raw.tsv",sep="\t",header=None,
                       names=["run","subject","group","site","age","sex"])
        d=d.merge(gc[["run","site"]],on="run",how="left",suffixes=("","_x"))
        D=pd.get_dummies(d["site"],prefix="site",drop_first=True).astype(float)
    for c in D.columns: d[c]=D[c].values
    Ba=sm.add_constant(d[["score"]+list(D.columns)+CT])
    Wa,dfa=wald(Ba,y,g,CT)
    lbl = "matched-set adjusted" if coh=="ACS" else "site adjusted"
    print(f"  {lbl}: Wald={Wa:.2f} p={stats.chi2.sf(Wa,dfa):.4f}  (unadjusted {stats.chi2.sf(W,df_):.4f})")

    # (2) CLR / ridge against RISK6geo
    def clr(df,eps=1e-6):
        X=np.clip(df.values.astype(float),eps,None); X=X/X.sum(1,keepdims=True)
        Lg=np.log(X); return Lg-Lg.mean(1,keepdims=True)
    Cc=clr(d[FULL]); CL=[f"clr_{c}" for c in FULL[:-1]]
    for i,c in enumerate(CL): d[c]=Cc[:,i]
    p1=oofp(d,y,g,uq,["score"])
    print(f"  CLR / ridge (out-of-sample dAUC vs RISK6geo alone):")
    for nm,cols,pen,Cp in [("raw proportions",CT,None,1.0),("CLR",CL,None,1.0),
                           ("CLR + ridge C=0.1",CL,"l2",0.1),("raw + ridge C=0.1",CT,"l2",0.1)]:
        p2=oofp(d,y,g,uq,["score"]+cols,pen=pen,Cp=Cp)
        m,lo,hi=boot_ci(y,g,uq,p1,p2)
        print(f"    {nm:20s} {roc_auc_score(y,p2)-roc_auc_score(y,p1):+.4f} [{lo:+.4f},{hi:+.4f}]")

    # (9) MLR both cohorts
    P=pd.read_csv(til,sep="\t",index_col=0).loc[d.run.tolist()]
    mo=P[["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]].sum(1).values
    ly=P[["T.cells.CD4","T.cells.CD8","Tregs","B.cells","NK.cells"]].sum(1).values
    d["MLR"]=np.log((mo+1e-6)/(ly+1e-6))
    Xm=sm.add_constant(d[["MLR"]])
    print(f"  MLR alone AUC = {roc_auc_score(y,sm.Logit(y,Xm).fit(disp=0).predict(Xm)):.4f}"
          f"   (Spearman MLR vs outcome rho={stats.spearmanr(d.MLR,y)[0]:+.3f})")
    p2=oofp(d,y,g,uq,["score","MLR"]); m,lo,hi=boot_ci(y,g,uq,p1,p2)
    Bm=sm.add_constant(d[["score","MLR"]]); Wm,dm=wald(Bm,y,g,["MLR"])
    print(f"  + MLR (1 df): OOS dAUC={roc_auc_score(y,p2)-roc_auc_score(y,p1):+.4f} [{lo:+.4f},{hi:+.4f}]"
          f"  Wald p={stats.chi2.sf(Wm,dm):.4f}")
