import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import sys; sys.path.insert(0,BASE)
exec(open(f"{BASE}/validate_gc6.py").read().split("# ---------------------------------------------------------------- out-of-sample")[0])
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LogisticRegression
import statsmodels.api as sm
BASE=BASE

P=pd.read_csv(f"{BASE}/til10_proportions_gc6.tsv",sep="\t",index_col=0).loc[ss.run.tolist()]
grp={"T_cell":["T.cells.CD4","T.cells.CD8","Tregs"],"B_cell":["B.cells"],"NK":["NK.cells"],
     "Monocyte":["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"],"Neutrophil":["Neutrophils"]}
L=pd.DataFrame({k:P[v].sum(axis=1).values for k,v in grp.items()}, index=ss.index)
CTt=[c for c in L.columns if c!="Monocyte"]
for c in L.columns: ss[c+"_t"]=L[c].values
COLS=[c+"_t" for c in CTt]
A=sm.add_constant(ss[["acs_z"]]); B=sm.add_constant(ss[["acs_z"]+COLS])
a1=roc_auc_score(y,sm.Logit(y,A).fit(disp=0).predict(A))
a2=roc_auc_score(y,sm.Logit(y,B).fit(disp=0).predict(B))

print("="*74); print("TIL10 x GC6-74 — FULL TREATMENT (reviewer point 2)"); print("="*74)
print(f"\nDegrees of freedom: TIL10 resolves 5 lineages (no erythroid/platelet), so 4 terms")
print(f"  vs 6 for marker-based/LM22 which include erythroid and platelet.\n")

# 1. permutation p for the Wald (asymptotic is anti-conservative)
idx=[B.columns.get_loc(c) for c in COLS]
R=np.zeros((len(idx),B.shape[1]))
for i,j in enumerate(idx): R[i,j]=1
def waldstat(Xdf,yy,gg):
    f=sm.Logit(yy,Xdf).fit(cov_type="cluster",cov_kwds={"groups":gg},disp=0)
    b,V=f.params.values,f.cov_params().values
    return float(b@R.T@np.linalg.inv(R@V@R.T)@R@b)
W_obs=waldstat(B,y,g)
rng=np.random.default_rng(31); uq_=np.unique(g); blocks={p:np.where(g==p)[0] for p in uq_}
nullW=[]; nullD=[]
for _ in range(500):
    order=rng.permutation(len(uq_))
    sh=ss[COLS].copy()
    for dst,s in zip(uq_,[uq_[i] for i in order]):
        di,si=blocks[dst],blocks[s]
        sh.iloc[di]=ss[COLS].iloc[np.resize(si,len(di))].values
    s2=ss.copy()
    for c in COLS: s2[c]=sh[c].values
    BB=sm.add_constant(s2[["acs_z"]+COLS])
    try:
        nullW.append(waldstat(BB,y,g))
        nullD.append(roc_auc_score(y,sm.Logit(y,BB).fit(disp=0).predict(BB))-a1)
    except Exception: continue
nullW=np.array(nullW); nullD=np.array(nullD)
print(f"1. PERMUTATION p FOR THE WALD (asymptotic p was 0.0095)")
print(f"   null Wald: mean={nullW.mean():.2f} 95th={np.percentile(nullW,95):.2f} (chi2_4 95th={stats.chi2.ppf(.95,4):.2f})")
print(f"   observed W={W_obs:.2f} -> EMPIRICAL p = {(nullW>=W_obs).mean():.4f}")
print(f"\n2. OPERATING-POINT NULL FOR dAUC")
print(f"   null dAUC mean={nullD.mean():+.4f} 95th={np.percentile(nullD,95):+.4f}")
print(f"   observed {a2-a1:+.4f} -> empirical p = {(nullD>=(a2-a1)).mean():.4f} (pct {100*(nullD<(a2-a1)).mean():.0f})")

# 3. CLR + ridge
def clr(df,eps=1e-6):
    Xv=np.clip(df.values.astype(float),eps,None); Xv=Xv/Xv.sum(1,keepdims=True)
    Lg=np.log(Xv); return Lg-Lg.mean(1,keepdims=True)
FULL=[c+"_t" for c in L.columns]
Cc=clr(ss[FULL]); CLRC=[f"clr_{c}" for c in L.columns[:-1]]
for i,c in enumerate(CLRC): ss[c]=Cc[:,i]
def cv(cols,pen=None,Cp=1.0,reps=20,seed=3):
    rng2=np.random.default_rng(seed); out=[]
    for _ in range(reps):
        order=rng2.permutation(len(uq_)); pm={p:i for i,p in enumerate(uq_[order])}
        gr=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=5); oof=np.full(len(y),np.nan)
        for tr,te in gk.split(ss,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=ss.iloc[tr][cols].values.astype(float); Xte=ss.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                if pen=="l2":
                    m=LogisticRegression(penalty="l2",C=Cp,max_iter=3000); m.fit((Xtr-mu)/sd,y[tr])
                    oof[te]=m.predict_proba((Xte-mu)/sd)[:,1]
                else:
                    m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                    oof[te]=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add"))
            except Exception: continue
        ok=~np.isnan(oof)
        if ok.sum()>50: out.append(roc_auc_score(y[ok],oof[ok]))
    return np.array(out)
base=cv(["acs_z"])
print(f"\n3. CLR / RIDGE (GC6-74, TIL10)")
for nm,cols,pen,Cp in [("raw proportions",COLS,None,1.0),("CLR",CLRC,None,1.0),
                       ("CLR + ridge C=0.1",CLRC,"l2",0.1),("raw + ridge C=0.1",COLS,"l2",0.1)]:
    a=cv(cols if nm.startswith("raw") or nm.startswith("CLR") else cols, pen, Cp) if False else cv(["acs_z"]+cols,pen,Cp)
    n=min(len(a),len(base)); d=a[:n]-base[:n]
    print(f"   {nm:20s} dAUC={d.mean():+.4f} [{np.percentile(d,2.5):+.4f},{np.percentile(d,97.5):+.4f}] helps {100*(d>0).mean():3.0f}%")

# 4. calibration + decision curve, GC6-74
def oof_pred(cols,reps=20,seed=3):
    rng3=np.random.default_rng(seed); acc=np.zeros(len(y)); cnt=np.zeros(len(y))
    for _ in range(reps):
        order=rng3.permutation(len(uq_)); pm={p:i for i,p in enumerate(uq_[order])}
        gr=np.array([pm[p] for p in g]); gk=GroupKFold(n_splits=5)
        for tr,te in gk.split(ss,y,groups=gr):
            if y[tr].sum()<5: continue
            Xtr=ss.iloc[tr][cols].values.astype(float); Xte=ss.iloc[te][cols].values.astype(float)
            mu,sd=Xtr.mean(0),Xtr.std(0,ddof=0); sd[sd==0]=1
            try:
                m=sm.Logit(y[tr],sm.add_constant((Xtr-mu)/sd)).fit(disp=0)
                acc[te]+=m.predict(sm.add_constant((Xte-mu)/sd,has_constant="add")); cnt[te]+=1
            except Exception: continue
    return acc/np.maximum(cnt,1)
p1=oof_pred(["acs_z"]); p2=oof_pred(["acs_z"]+COLS)
print(f"\n4. CALIBRATION (GC6-74, out-of-sample)")
for nm,pr in (("ACS only",p1),("ACS + TIL10",p2)):
    lp=np.log(np.clip(pr,1e-6,1-1e-6)/(1-np.clip(pr,1e-6,1-1e-6)))
    f=sm.Logit(y,sm.add_constant(lp)).fit(disp=0)
    print(f"   {nm:14s} intercept={f.params[0]:+.3f} slope={f.params[1]:.3f}")
print(f"\n5. DECISION CURVE (GC6-74)")
print(f"   {'threshold':>10} {'ACS':>9} {'ACS+TIL10':>11} {'difference':>11}")
for th in [0.10,0.15,0.20,0.25,0.30,0.40]:
    def nb(pr):
        tp=((pr>=th)&(y==1)).sum(); fp=((pr>=th)&(y==0)).sum()
        return tp/len(y)-fp/len(y)*(th/(1-th))
    print(f"   {th:>10.2f} {nb(p1):>9.4f} {nb(p2):>11.4f} {nb(p2)-nb(p1):>+11.4f}")
