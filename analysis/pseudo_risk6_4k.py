"""Does the 43.5% false-positive inflation hold against RISK6geo too?

The manuscript asserts the inflation is a property of the repeated-sampling
correlation structure, not of which score is in the model. That is a claim,
so test it: rerun the participant-level outcome permutation with RISK6geo
as the base score instead of the surrogate.
"""
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set

r = pd.read_csv(f"{BASE}/risk6_acs.tsv", sep="\t")
r = analysis_set.apply(r, "participant_id", BASE)
L = pd.read_csv(f"{BASE}/til10_proportions_acs.tsv", sep="\t", index_col=0)
L = L.loc[r.run.values]
r["risk6_z"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)

# same 5-lineage collapse used throughout, myeloid = reference category
grp = {"T.cells.CD4":"T","T.cells.CD8":"T","Tregs":"T","B.cells":"B",
       "NK.cells":"NK","Neutrophils":"Neu",
       "Monocytes":"My","Macrophages.M1":"My","Macrophages.M2":"My","Dendritic.cells":"My"}
C = pd.DataFrame({k: L[[c for c in L.columns if grp.get(c)==k]].sum(axis=1)
                  for k in ["T","B","NK","Neu","My"]})
C = C.div(C.sum(axis=1), axis=0)
CT = ["T","B","NK","Neu"]          # My is reference
for c in CT:
    r[c] = C[c].values

y = r.y.values
g = r.participant_id.values
uq = np.unique(g)
print(f"ACS {len(r)} samples / {len(uq)} participants; composition df={len(CT)}")

X = sm.add_constant(r[["risk6_z"] + CT])
idx = [X.columns.get_loc(c) for c in CT]


def run_level_p(yy):
    """Naive test: all 355 runs treated as independent (LRT)."""
    try:
        f2 = sm.Logit(yy, X).fit(disp=0)
        f1 = sm.Logit(yy, sm.add_constant(r[["risk6_z"]])).fit(disp=0)
        lr = 2 * (f2.llf - f1.llf)
        return stats.chi2.sf(lr, len(CT))
    except Exception:
        return np.nan


def clustered_p(yy):
    try:
        f = sm.Logit(yy, X).fit(cov_type="cluster", cov_kwds={"groups": g}, disp=0)
        R = np.zeros((len(idx), X.shape[1]))
        for i, j in enumerate(idx):
            R[i, j] = 1
        b, V = f.params.values, f.cov_params().values
        W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
        return stats.chi2.sf(W, len(idx))
    except Exception:
        return np.nan


print(f"\nOBSERVED (real outcome), vs RISK6geo:")
print(f"  run-level LRT      p = {run_level_p(y):.6f}")
print(f"  participant-clust  p = {clustered_p(y):.6f}")

# participant-level permutation of OUTCOME: destroys association, keeps structure
print(f"\nPermuting progressor status at PARTICIPANT level (500 reps)...")
pout = {p: y[g == p][0] for p in uq}          # outcome is constant within participant
labels = np.array([pout[p] for p in uq])
rng = np.random.default_rng(101)
rej_run, rej_clu = 0, 0
n = 0
for _ in range(4000):
    perm = rng.permutation(labels)
    m = dict(zip(uq, perm))
    yy = np.array([m[p] for p in g])
    if yy.sum() < 5 or yy.sum() == len(yy):
        continue
    pr, pc = run_level_p(yy), clustered_p(yy)
    if not np.isnan(pr):
        n += 1
        rej_run += (pr < 0.05)
        rej_clu += (pc < 0.05)

print(f"\n  replicates: {n}")
print(f"  RUN-LEVEL test rejects at a=0.05 in  {100*rej_run/n:.1f}%   (nominal 5%)")
print(f"  CLUSTERED test rejects at a=0.05 in  {100*rej_clu/n:.1f}%   (nominal 5%)")
print(f"\n  inflation factor, run-level: {(rej_run/n)/0.05:.1f}x nominal")
