"""The gene-level surrogate's out-of-sample ΔAUC, at the primary analysis set.

Supplementary Appendix S2 compares two comparators: the published RISK6geo pair-ratio
score and the gene-level surrogate of the 16-gene signature. When the appendix was
recomputed on 2026-11-19 every cell of that table moved to the 142-participant analysis
set except the surrogate's out-of-sample ΔAUC, which had no script of its own. This is
that script.

It uses the estimator `figure_inputs.py` uses for the main text's out-of-sample table:
the point estimate is the mean over 20 shuffled participant-grouped 5-fold
cross-validation runs, and the interval comes from 300 bootstrap draws that resample
participants and refit every model inside each draw. The RISK6geo row of the same table
is produced the same way, so the two are comparable.

The two rows do differ in one further respect, which the appendix states: each uses the
composition reference its own analysis was specified with, TIL10 and four terms against
RISK6geo, marker-based and six terms against the surrogate.

Usage:  python surrogate_oos.py
"""
import os as _os

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set

BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
RNG = np.random.default_rng(101)

# gt_cluster.py builds the surrogate score and the marker composition. Take its
# prefix, the part before the cluster bootstrap, exactly as gt_compalone.py does.
_src = open(f"{BASE}/gt_cluster.py", encoding="utf-8").read().split("# cluster bootstrap")[0]
_ns = {"__name__": "__main__", "__file__": f"{BASE}/gt_cluster.py"}
exec(compile(_src, "gt_cluster.py", "exec"), _ns)
meta, CT = _ns["meta"], _ns["CT"]

meta = analysis_set.apply(meta, "participant_id", BASE)
y = meta["y"].values
grp = meta["participant_id"].astype(str).values
X0 = sm.add_constant(meta[["acs_z"]].reset_index(drop=True))
X1 = sm.add_constant(meta[["acs_z"] + CT].reset_index(drop=True))
print(f"surrogate comparator: n={len(y)} clusters={meta.participant_id.nunique()} "
      f"cases={int(y.sum())} tested terms={len(CT)}")


def participant_auc(yy, pred, g):
    df = pd.DataFrame({"y": yy, "p": pred, "g": g})
    a = df.groupby("g").agg(y=("y", "first"), p=("p", "mean"))
    return np.nan if a.y.nunique() < 2 else roc_auc_score(a.y, a.p)


def cv_once(yy, A, B, g, folds=5):
    uq = RNG.permutation(np.unique(g))
    fold = {q: i % folds for i, q in enumerate(uq)}
    f = np.array([fold[q] for q in g])
    p0 = np.full(len(yy), np.nan)
    p1 = np.full(len(yy), np.nan)
    for k in range(folds):
        tr, te = np.where(f != k)[0], np.where(f == k)[0]
        if len(te) == 0 or len(np.unique(yy[tr])) < 2:
            continue
        try:
            m0 = sm.Logit(yy[tr], A.iloc[tr]).fit(disp=0)
            m1 = sm.Logit(yy[tr], B.iloc[tr]).fit(disp=0)
        except Exception:
            continue
        p0[te] = m0.predict(A.iloc[te])
        p1[te] = m1.predict(B.iloc[te])
    ok = ~np.isnan(p0) & ~np.isnan(p1)
    if ok.sum() < 10:
        return np.nan, np.nan
    return participant_auc(yy[ok], p0[ok], g[ok]), participant_auc(yy[ok], p1[ok], g[ok])


pts = []
for _ in range(20):
    a0, a1 = cv_once(y, X0, X1, grp)
    if not (np.isnan(a0) or np.isnan(a1)):
        pts.append(a1 - a0)
pts = np.array(pts)

uq = np.unique(grp)
rows = {q: np.where(grp == q)[0] for q in uq}
draws = []
for _ in range(300):
    pick = RNG.choice(uq, size=len(uq), replace=True)
    idx = np.concatenate([rows[q] for q in pick])
    gb = np.concatenate([[f"{q}#{i}"] * len(rows[q]) for i, q in enumerate(pick)])
    a0, a1 = cv_once(y[idx], X0.iloc[idx], X1.iloc[idx], gb)
    if not (np.isnan(a0) or np.isnan(a1)):
        draws.append(a1 - a0)
draws = np.array(draws)

print(f"\nout-of-sample ΔAUC, surrogate + marker-based composition")
print(f"  point estimate (mean of {len(pts)} CV repeats): {pts.mean():+.4f}")
print(f"  95% CI from {len(draws)} participant-bootstrap draws: "
      f"[{np.percentile(draws, 2.5):+.4f}, {np.percentile(draws, 97.5):+.4f}]")
print(f"  repeats in which composition helps: {100*(pts > 0).mean():.0f}%")
