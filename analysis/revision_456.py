"""Reviewer points 4, 5, 6.

4. Compositional data handled properly (CLR), ridge-penalised model, and
   standardisation done INSIDE training folds (no leak).
5. Timepoint defined precisely; the interaction re-tested only where the
   variable is comparable across groups.
6. Calibration and decision-curve / net-benefit analysis.
"""
import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import sys
sys.path.insert(0, BASE)
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])

import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LogisticRegression
import statsmodels.api as sm

y = meta["y"].values
g = meta["participant_id"].values
uq = np.unique(g)
MARK = [c for c in ["T_cell","B_cell","NK","Neutrophil","Erythroid","Platelet","Monocyte"]
        if c in meta.columns]
print(f"composition columns available: {MARK}")

# ---------------------------------------------------------------- point 4a: CLR
def clr(df, eps=1e-6):
    """Centred log-ratio: the standard transform for closed compositional data."""
    X = df.values.astype(float)
    X = np.clip(X, eps, None)
    X = X / X.sum(axis=1, keepdims=True)
    L = np.log(X)
    return L - L.mean(axis=1, keepdims=True)

# full composition incl. monocyte (CLR needs the closed set, then drop one for rank)
COMPFULL = [c for c in ["T_cell","B_cell","NK","Monocyte","Neutrophil","Erythroid","Platelet"]
            if c in meta.columns]
C = clr(meta[COMPFULL])
CLRCOLS = [f"clr_{c}" for c in COMPFULL[:-1]]      # drop last: CLR is rank-deficient by 1
for i, c in enumerate(CLRCOLS):
    meta[c] = C[:, i]

print(f"\nCLR columns: {CLRCOLS}")
print("condition number, raw proportions :", f"{np.linalg.cond(meta[MARK[:6]].values):.1f}")
print("condition number, CLR             :", f"{np.linalg.cond(meta[CLRCOLS].values):.1f}")

# ------------------------------------------- point 4b: fold-internal standardisation
def cv_auc_clean(score_cols, extra_cols, penalty=None, C_pen=1.0, reps=20, folds=5, seed=3):
    """Participant-grouped CV. ALL standardisation happens inside the training fold."""
    rng = np.random.default_rng(seed)
    out = []
    for r in range(reps):
        order = rng.permutation(len(uq))
        pm = {p: i for i, p in enumerate(uq[order])}
        grp = np.array([pm[p] for p in g])
        gk = GroupKFold(n_splits=folds)
        oof = np.full(len(y), np.nan)
        for tr, te in gk.split(meta, y, groups=grp):
            if y[tr].sum() < 5:
                continue
            cols = score_cols + extra_cols
            Xtr_raw = meta.iloc[tr][cols].values.astype(float)
            Xte_raw = meta.iloc[te][cols].values.astype(float)
            mu, sd = Xtr_raw.mean(0), Xtr_raw.std(0, ddof=0)
            sd[sd == 0] = 1.0
            Xtr, Xte = (Xtr_raw - mu) / sd, (Xte_raw - mu) / sd
            try:
                if penalty == "l2":
                    m = LogisticRegression(penalty="l2", C=C_pen, max_iter=2000, solver="lbfgs")
                    m.fit(Xtr, y[tr]); oof[te] = m.predict_proba(Xte)[:, 1]
                else:
                    m = sm.Logit(y[tr], sm.add_constant(Xtr)).fit(disp=0)
                    oof[te] = m.predict(sm.add_constant(Xte, has_constant="add"))
            except Exception:
                continue
        ok = ~np.isnan(oof)
        if ok.sum() > 50 and y[ok].sum() > 5:
            out.append(roc_auc_score(y[ok], oof[ok]))
    return np.array(out)

# the raw ACS score, unstandardised across the whole set (standardised per fold instead)
meta["_acs_raw"] = meta["acs"].values

print("\n" + "="*72)
print("POINT 4: compositional transform, penalisation, no standardisation leak")
print("="*72)
rows = []
specs = [
    ("ACS only",                        ["_acs_raw"], [],        None, 1.0),
    ("ACS + proportions (as published)",["_acs_raw"], MARK[:6],  None, 1.0),
    ("ACS + CLR composition",           ["_acs_raw"], CLRCOLS,   None, 1.0),
    ("ACS + CLR, ridge C=1.0",          ["_acs_raw"], CLRCOLS,   "l2", 1.0),
    ("ACS + CLR, ridge C=0.1",          ["_acs_raw"], CLRCOLS,   "l2", 0.1),
    ("ACS + proportions, ridge C=0.1",  ["_acs_raw"], MARK[:6],  "l2", 0.1),
]
base = None
for name, sc, ex, pen, cp in specs:
    a = cv_auc_clean(sc, ex, penalty=pen, C_pen=cp)
    if base is None:
        base = a
    n = min(len(a), len(base))
    d = a[:n] - base[:n]
    rows.append((name, a.mean(), d.mean(), np.percentile(d, 2.5), np.percentile(d, 97.5), (d > 0).mean()))
    print(f"  {name:36s} CV-AUC={a.mean():.4f}  dAUC={d.mean():+.4f} "
          f"[{np.percentile(d,2.5):+.4f},{np.percentile(d,97.5):+.4f}]  helps {100*(d>0).mean():3.0f}%")

# ---------------------------------------------------------------- point 5: timepoint
print("\n" + "="*72)
print("POINT 5: what IS the timepoint variable?")
print("="*72)
tp = pd.to_numeric(meta["bin"], errors="coerce")
meta["_tp"] = tp
tab = pd.crosstab(meta["_tp"], meta["y"])
tab.columns = ["control", "case"]
print(tab.to_string())
both = tab[(tab["case"] > 0) & (tab["control"] > 0)].index.tolist()
only_ctrl = tab[(tab["case"] == 0) & (tab["control"] > 0)].index.tolist()
only_case = tab[(tab["case"] > 0) & (tab["control"] == 0)].index.tolist()
print(f"\n  bins with BOTH groups : {both}")
print(f"  bins with controls ONLY: {only_ctrl}")
print(f"  bins with cases ONLY   : {only_case}")
print(f"  -> {len(only_ctrl)+len(only_case)} of {len(tab)} bins are single-group:")
print("     'timepoint' is NOT on a common scale across groups, so a composition x timepoint")
print("     interaction fitted on all bins is partly confounded with outcome.")

keep = meta["_tp"].isin(both).values
print(f"\n  restricting to bins containing both groups: {keep.sum()}/{len(meta)} samples, "
      f"{len(np.unique(g[keep]))} participants")

INTER = []
for c in MARK[:6]:
    meta[c + "_x_tp"] = meta[c] * meta["_tp"]
    INTER.append(c + "_x_tp")

def wald_cluster(Xdf, yy, gg, terms):
    f = sm.Logit(yy, Xdf).fit(cov_type="cluster", cov_kwds={"groups": gg}, disp=0)
    idx = [Xdf.columns.get_loc(t) for t in terms]
    R = np.zeros((len(idx), Xdf.shape[1]))
    for i, j in enumerate(idx):
        R[i, j] = 1
    b, V = f.params.values, f.cov_params().values
    W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    return W, stats.chi2.sf(W, len(idx))

Ball = sm.add_constant(meta[["acs_z", "_tp"] + MARK[:6] + INTER])
W_all, p_all = wald_cluster(Ball, y, g, INTER)
sub = meta[keep]
Bsub = sm.add_constant(sub[["acs_z", "_tp"] + MARK[:6] + INTER])
W_sub, p_sub = wald_cluster(Bsub, y[keep], g[keep], INTER)
print(f"\n  interaction on ALL bins          : Wald={W_all:.2f} p={p_all:.4f}  (as published)")
print(f"  interaction on BOTH-GROUP bins   : Wald={W_sub:.2f} p={p_sub:.4f}")

# leave-one-participant-out on ALL 198, not 60
print("\n  leave-one-participant-out, all 198 participants:")
ws = []
for p in uq:
    k = g != p
    try:
        Bk = sm.add_constant(meta.loc[k, ["acs_z", "_tp"] + MARK[:6] + INTER])
        w, _ = wald_cluster(Bk, y[k], g[k], INTER)
        ws.append(w)
    except Exception:
        continue
ws = np.array(ws)
thr = stats.chi2.ppf(.95, 6)
print(f"    n={len(ws)}  Wald min={ws.min():.2f} median={np.median(ws):.2f} max={ws.max():.2f}")
print(f"    fraction above chi2_6 95th ({thr:.2f}): {(ws>thr).mean():.2f}")

# ---------------------------------------------------------------- point 6: calibration + DCA
print("\n" + "="*72)
print("POINT 6: calibration and net benefit")
print("="*72)

def oof_predictions(score_cols, extra_cols, reps=20, folds=5, seed=3):
    rng = np.random.default_rng(seed)
    acc = np.zeros(len(y)); cnt = np.zeros(len(y))
    for r in range(reps):
        order = rng.permutation(len(uq)); pm = {p: i for i, p in enumerate(uq[order])}
        grp = np.array([pm[p] for p in g]); gk = GroupKFold(n_splits=folds)
        for tr, te in gk.split(meta, y, groups=grp):
            if y[tr].sum() < 5: continue
            cols = score_cols + extra_cols
            Xtr_raw = meta.iloc[tr][cols].values.astype(float)
            Xte_raw = meta.iloc[te][cols].values.astype(float)
            mu, sd = Xtr_raw.mean(0), Xtr_raw.std(0, ddof=0); sd[sd==0]=1.0
            try:
                m = sm.Logit(y[tr], sm.add_constant((Xtr_raw-mu)/sd)).fit(disp=0)
                pr = m.predict(sm.add_constant((Xte_raw-mu)/sd, has_constant="add"))
                acc[te] += pr; cnt[te] += 1
            except Exception: continue
    return acc/np.maximum(cnt,1)

p1 = oof_predictions(["_acs_raw"], [])
p2 = oof_predictions(["_acs_raw"], MARK[:6])

def calib(pred, yy, name, nbins=5):
    qs = np.quantile(pred, np.linspace(0,1,nbins+1)); qs[0]-=1e-9
    idx = np.digitize(pred, qs[1:-1])
    print(f"\n  {name}")
    print(f"    {'bin':>4} {'n':>5} {'mean pred':>10} {'observed':>10}")
    for b in range(nbins):
        m = idx==b
        if m.sum()==0: continue
        print(f"    {b+1:>4} {m.sum():>5} {pred[m].mean():>10.3f} {yy[m].mean():>10.3f}")
    # calibration slope / intercept on the logit scale
    lp = np.log(np.clip(pred,1e-6,1-1e-6)/(1-np.clip(pred,1e-6,1-1e-6)))
    f = sm.Logit(yy, sm.add_constant(lp)).fit(disp=0)
    print(f"    calibration intercept={f.params[0]:+.3f}  slope={f.params[1]:.3f} (ideal 0, 1)")
    return f.params[1]

calib(p1, y, "Model 1: ACS only (out-of-sample)")
calib(p2, y, "Model 2: ACS + composition (out-of-sample)")

print("\n  Decision curve — net benefit at clinically plausible thresholds")
print(f"    {'threshold':>10} {'ACS only':>10} {'ACS+comp':>10} {'treat all':>10} {'difference':>11}")
prev = y.mean()
for th in [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]:
    def nb(pred):
        tp = ((pred>=th) & (y==1)).sum(); fp = ((pred>=th) & (y==0)).sum()
        return tp/len(y) - fp/len(y)*(th/(1-th))
    nb1, nb2 = nb(p1), nb(p2)
    nball = prev - (1-prev)*(th/(1-th))
    print(f"    {th:>10.2f} {nb1:>10.4f} {nb2:>10.4f} {nball:>10.4f} {nb2-nb1:>+11.4f}")
print("\n  (net benefit = TP/n - FP/n * threshold/(1-threshold); higher is better)")
