"""Discard the repeated sampling instead of modelling it.

The third way to handle repeated measures, after ignoring them and clustering on
them, is to throw them away: keep one run per participant and fit an ordinary
model. It corroborates the headline independently, because it shares no machinery
with the cluster-robust sandwich. If the composition block is not significant once
each participant contributes a single observation, the run-level significance was
an artefact of the repetition and not a property of the data.

It is computed with the SAME Wald statistic as the controlled contrast, on the
REAL outcome rather than a permuted one, over many random subsamples. Sharing the
statistic is the point: the archived version of this analysis used a likelihood
ratio test, so quoting it beside a Wald headline would reintroduce exactly the
confound this paper is about. At one run per participant every cluster is a
singleton, so the run-level and participant-level arms coincide and there is only
one p-value per draw.

Usage:
    python one_sample_per_participant.py <cohort> <ref> [ndraws] [--json PATH] [--spec surrogate6]
"""
import json
import os as _os
import sys

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.argv = [a for a in sys.argv]
# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))

import unit_vs_statistic as U   # reuses build(), the model matrix and the tested block

NDRAWS = 500
for i, a in enumerate(sys.argv):
    if a == "--ndraws":
        NDRAWS = int(sys.argv[i + 1])
OUT = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None

d, g, Xv, R, q = U.d, U.g, U.Xv, U.R, U.q
y = U.y
uq = np.unique(g)
blocks = {p: np.where(g == p)[0] for p in uq}
K = Xv.shape[1]

print(f"one sample per participant: {len(d)} runs, {len(uq)} participants, "
      f"q={q}, {NDRAWS} draws")

rng = np.random.default_rng(2026)
ps = []
for _ in range(NDRAWS):
    idx = np.sort(np.array([rng.choice(blocks[p]) for p in uq]))
    yy, X = y[idx], Xv[idx]
    if yy.sum() < 5 or yy.sum() == len(yy):
        continue
    try:
        f = sm.Logit(yy, X).fit(disp=0)
    except Exception:
        continue
    mu = f.predict(X)
    W = mu * (1 - mu)
    bread = np.linalg.pinv((X * W[:, None]).T @ X)
    u = (yy - mu)[:, None] * X
    V = bread @ (u.T @ u) @ bread      # singleton clusters: identical to clustering
    b = np.asarray(f.params)
    try:
        Wst = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    except Exception:
        continue
    ps.append(stats.chi2.sf(Wst, q))

ps = np.array(ps)
med = float(np.median(ps))
frac = float((ps < 0.05).mean())
lo, hi = (float(np.percentile(ps, 2.5)), float(np.percentile(ps, 97.5)))
print(f"  draws kept        : {len(ps)} of {NDRAWS}")
print(f"  median p          : {med:.4f}")
print(f"  2.5th to 97.5th   : {lo:.4f} to {hi:.4f}")
print(f"  fraction p < 0.05 : {100*frac:.1f}%")
print(f"  n per draw        : {len(uq)} runs, one per participant")

if OUT:
    json.dump({"cohort": U.COHORT, "ref": U.REF, "spec": U.SPEC, "ndraws": NDRAWS,
               "kept": len(ps), "median_p": med, "p2_5": lo, "p97_5": hi,
               "frac_sig": frac, "n_per_draw": int(len(uq)), "q": int(q),
               "draw_seed": 2026, "statistic": "Wald, singleton clusters, chi2(q)",
               "script": "one_sample_per_participant.py"}, open(OUT, "w"), indent=1)
    print(f"wrote {OUT}")
