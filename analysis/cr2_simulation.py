"""Does the CR2 correction reach nominal, and where does it stop?

The manuscript's Limitations say the CR2 implementation in `cr2_test.py` is ours, is
not a published estimator for logistic regression, and has been examined only against
the two cohorts' own cluster structures. That is why the manuscript makes no general
recommendation for it. This script is the simulation that limitation calls for.

It simulates the situation the paper is actually in, rather than a generic one:

- outcome is constant within a cluster, because progressor status is a property of the
  participant and not of the draw;
- the model operates away from chance, because a working signature is in the model and
  the tested block is added alongside it, which is the operating point section 2 uses;
- the tested block carries no association with outcome, so every rejection is a false
  positive;
- covariates are correlated within a cluster, because repeated draws from one person
  resemble each other.

Varying the cluster count and the size of the tested block then says where the
correction holds. The estimators are copied from `cr2_refs.py` without change, so the
answer is about the implementation the paper uses.

Usage:  python cr2_simulation.py [reps] [outfile.json]
"""
import json
import os as _os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUT = sys.argv[2] if len(sys.argv) > 2 else "cr2_simulation.json"

# ACS has 142 clusters and 351 samples; GC6-74 has 329 and 422. The grid brackets both.
CLUSTERS = [50, 100, 142, 250, 329, 500]
TERMS = [4, 6]

# The ACS design, measured rather than assumed: 142 participants, 38 of them cases,
# 351 samples, and a lumpy size distribution that a Poisson draw does not reproduce.
ACS_SIZES = [1] * 39 + [2] * 49 + [3] * 12 + [4] * 33 + [5] * 8 + [6] * 1
PREVALENCE = 38 / 142          # 0.268, case fraction among ACS PARTICIPANTS
SIG_BETA = 1.15                # signature-alone AUC near the paper's 0.788
RHO = 0.5                      # within-cluster correlation of the covariates


def draw_sizes(rng, G):
    """Cluster sizes resampled from the ACS distribution."""
    return rng.choice(ACS_SIZES, G, replace=True)


def simulate(rng, G, q):
    sizes = draw_sizes(rng, G)
    n = int(sizes.sum())
    cid = np.repeat(np.arange(G), sizes)

    # cluster-level outcome: a property of the participant, not of the draw
    y_cluster = (rng.random(G) < PREVALENCE).astype(int)
    y = y_cluster[cid]

    # signature: carries the outcome, with within-cluster correlation
    u = rng.normal(size=G)[cid]
    sig = (SIG_BETA * (y - PREVALENCE) + np.sqrt(RHO) * u
           + np.sqrt(1 - RHO) * rng.normal(size=n))
    sig = (sig - sig.mean()) / sig.std(ddof=0)

    # tested block: correlated within cluster, no association with outcome
    Z = np.empty((n, q))
    for j in range(q):
        v = rng.normal(size=G)[cid]
        Z[:, j] = np.sqrt(RHO) * v + np.sqrt(1 - RHO) * rng.normal(size=n)
    Z = (Z - Z.mean(0)) / Z.std(0, ddof=0)

    X = np.column_stack([np.ones(n), sig, Z])
    return y, X, cid, G


def wald(y, X, cid, G, kind):
    """CR0 and CR2 exactly as cr2_refs.py implements them."""
    K = X.shape[1]
    idx = list(range(2, K))                      # the tested block, after const and sig
    R = np.zeros((len(idx), K))
    for i, j in enumerate(idx):
        R[i, j] = 1
    try:
        f = sm.Logit(y, X).fit(disp=0)
    except Exception:
        return np.nan
    mu = f.predict(X)
    W = mu * (1 - mu)
    bread = np.linalg.pinv((X * W[:, None]).T @ X)
    u = (y - mu)[:, None] * X
    meat = np.zeros((K, K))
    for g in range(G):
        i = np.where(cid == g)[0]
        if not len(i):
            continue
        ui = u[i]
        if kind == "CR2":
            Hi = (X[i] * W[i, None]) @ bread @ X[i].T
            M = np.eye(len(i)) - Hi
            try:
                ev, V_ = np.linalg.eigh((M + M.T) / 2)
                ui = (V_ @ np.diag(np.clip(ev, 1e-10, None) ** -0.5) @ V_.T) @ ui
            except Exception:
                pass
        sc = ui.sum(0)
        meat += np.outer(sc, sc)
    V = bread @ meat @ bread
    if kind == "CR0":
        V = V * (G / (G - 1) * (len(y) - 1) / (len(y) - K))
    b = np.asarray(f.params)
    try:
        Wst = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    except Exception:
        return np.nan
    if kind == "CR2":
        return stats.f.sf(Wst / len(idx), len(idx), max(G - K, 1))
    return stats.chi2.sf(Wst, len(idx))


rows = []
print(f"CR2 simulation: {REPS} replicates per cell, outcome constant within cluster,\n"
      f"tested block carries no association, within-cluster covariate correlation "
      f"{RHO}.\n")
print(f"{'clusters':>9} {'terms':>6} {'n':>6} {'sigAUC':>7} | {'CR0':>18} | {'CR2':>18}")
print("-" * 70)
for G in CLUSTERS:
    for q in TERMS:
        rng = np.random.default_rng(20261119 + 1000 * G + q)
        rej = {"CR0": 0, "CR2": 0}
        kept = {"CR0": 0, "CR2": 0}
        ntot = 0
        aucs = []
        for _ in range(REPS):
            y, X, cid, Gi = simulate(rng, G, q)
            if y.sum() < 5 or y.sum() == len(y):
                continue
            ntot += len(y)
            aucs.append(roc_auc_score(y, X[:, 1]))
            for kind in ("CR0", "CR2"):
                p = wald(y, X, cid, Gi, kind)
                if not np.isnan(p):
                    kept[kind] += 1
                    rej[kind] += p < 0.05
        cell = {"clusters": G, "terms": q, "mean_n": round(ntot / max(kept["CR0"], 1), 1),
                "signature_auc": round(float(np.mean(aucs)), 3)}
        out = []
        for kind in ("CR0", "CR2"):
            ph = rej[kind] / kept[kind]
            h = 1.96 * np.sqrt(ph * (1 - ph) / kept[kind])
            cell[kind] = round(100 * ph, 2)
            cell[kind + "_ci"] = [round(100 * (ph - h), 2), round(100 * (ph + h), 2)]
            cell[kind + "_n"] = kept[kind]
            out.append(f"{100*ph:5.1f}% [{100*(ph-h):4.1f},{100*(ph+h):4.1f}]")
        rows.append(cell)
        print(f"{G:>9} {q:>6} {cell['mean_n']:>6} {cell['signature_auc']:>7} | "
              f"{out[0]:>18} | {out[1]:>18}", flush=True)

base = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
path = _os.path.join(base, OUT)
with open(path, "w") as fh:
    json.dump({"reps": REPS, "cluster_sizes": "resampled from the ACS distribution",
               "mean_cluster_size": round(sum(ACS_SIZES)/len(ACS_SIZES), 3), "prevalence": PREVALENCE,
               "within_cluster_rho": RHO, "signature_beta": SIG_BETA, "cells": rows},
              fh, indent=2)
print("\nwrote", path)
