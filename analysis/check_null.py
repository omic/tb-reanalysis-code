import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

y=meta["y"].values; g=meta["participant_id"].values; uq=np.unique(g)
MARK=[c for c in ["T_cell","B_cell","NK","Neutrophil","Erythroid","Platelet"] if c in meta.columns]
A=sm.add_constant(meta[["acs_z"]]); B=sm.add_constant(meta[["acs_z"]+MARK])

print("=== IS THE REVIEWER RIGHT? ===")
print("Check 1: what is the BASE model AUC under the old (outcome-permuted) null?\n")
rng=np.random.default_rng(11); plab={p:y[g==p][0] for p in uq}
base_aucs=[]; old_null=[]
for _ in range(400):
    perm=rng.permutation(list(plab.values())); mp=dict(zip(uq,perm))
    yy=np.array([mp[p] for p in g])
    try:
        q1=sm.Logit(yy,A).fit(disp=0); q2=sm.Logit(yy,B).fit(disp=0)
        a1=roc_auc_score(yy,q1.predict(A)); a2=roc_auc_score(yy,q2.predict(B))
        base_aucs.append(a1); old_null.append(a2-a1)
    except Exception: continue
base_aucs=np.array(base_aucs); old_null=np.array(old_null)
print(f"  base (ACS-only) AUC under outcome permutation: mean={base_aucs.mean():.4f}")
print(f"  -> reviewer predicted ~0.5. OBSERVED: {base_aucs.mean():.4f}  => {'REVIEWER CORRECT' if base_aucs.mean()<0.62 else 'reviewer wrong'}")
print(f"  old null dAUC: mean={old_null.mean():+.4f} 95th={np.percentile(old_null,95):+.4f}")
print(f"  real base AUC = 0.8059, so the null was built at the WRONG operating point.\n")

print("Check 2: the CORRECT null — keep outcome and ACS fixed, permute composition across participants\n")
rng2=np.random.default_rng(29)
# participant-level blocks so composition travels with a participant
blocks={p:np.where(g==p)[0] for p in uq}
new_null=[]
for _ in range(800):
    order=rng2.permutation(len(uq))
    shuffled=meta[MARK].copy()
    src=[uq[i] for i in order]
    for dst,s in zip(uq,src):
        di,si=blocks[dst],blocks[s]
        take=np.resize(si,len(di))           # match lengths
        shuffled.iloc[di]=meta[MARK].iloc[take].values
    m2=meta.copy()
    for c in MARK: m2[c]=shuffled[c].values
    try:
        BB=sm.add_constant(m2[["acs_z"]+MARK])
        q1=sm.Logit(y,A).fit(disp=0); q2=sm.Logit(y,BB).fit(disp=0)
        new_null.append(roc_auc_score(y,q2.predict(BB))-roc_auc_score(y,q1.predict(A)))
    except Exception: continue
new_null=np.array(new_null)
obs=0.0132
print(f"  CORRECT null dAUC: mean={new_null.mean():+.4f} sd={new_null.std():.4f} 95th={np.percentile(new_null,95):+.4f}")
print(f"  observed +{obs:.4f} -> empirical p = {(new_null>=obs).mean():.4f}")
print(f"  percentile of observed = {100*(new_null<obs).mean():.1f}")
print()
print("  OLD claim: '+0.0132 sits at the 2.5th percentile, i.e. BELOW noise'")
print(f"  NEW result: observed is at the {100*(new_null<obs).mean():.0f}th percentile, p={(new_null>=obs).mean():.3f}")
