"""CR2 small-sample cluster correction for BOTH cohorts (reviewer item 5).

Generalises cr2_test.py: the estimator is cohort-agnostic, taking the design
matrix, outcome and cluster vector. Reports the observed CR2 p-value and the
null rejection rate for each cohort x reference it is asked for.
"""
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

import os as _os
B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

def cr2_wald(yy, Xv, g, uq, blocks, R, q, kind="CR2"):
    """Cluster-robust Wald p-value. kind='CR0' plain sandwich, 'CR2' bias-reduced."""
    try:
        f = sm.Logit(yy, Xv).fit(disp=0)
    except Exception:
        return np.nan
    K = Xv.shape[1]; G = len(uq)
    mu = f.predict(Xv); W = mu * (1 - mu)
    bread = np.linalg.pinv((Xv * W[:, None]).T @ Xv)
    u = (yy - mu)[:, None] * Xv
    meat = np.zeros((K, K))
    for p_ in uq:
        i = blocks[p_]; ui = u[i]
        if kind == "CR2":
            Hi = (Xv[i] * W[i, None]) @ bread @ Xv[i].T
            M = np.eye(len(i)) - Hi
            try:
                ev, V_ = np.linalg.eigh((M + M.T) / 2)
                ev = np.clip(ev, 1e-10, None)
                ui = (V_ @ np.diag(ev ** -0.5) @ V_.T) @ ui
            except Exception:
                pass
        sc = ui.sum(0); meat += np.outer(sc, sc)
    V = bread @ meat @ bread
    if kind == "CR0":
        V = V * (G / (G - 1)) * ((len(yy) - 1) / (len(yy) - K))
    b = np.asarray(f.params)
    try:
        Wst = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    except Exception:
        return np.nan
    if kind == "CR2":
        return stats.f.sf(Wst / q, q, max(G - K, 1))
    return stats.chi2.sf(Wst, q)


def build(cohort, ref):
    if cohort == "acs":
        r = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t"); gid = "participant_id"
        lf = f"{B}/til10_proportions_acs.tsv" if ref == "TIL10" else f"{B}/lm22_proportions.tsv"
    else:
        r = pd.read_csv(f"{B}/risk6_gc6.tsv", sep="\t"); gid = "subject"
        lf = f"{B}/til10_proportions_gc6.tsv" if ref == "TIL10" else f"{B}/lm22_proportions_gc6.tsv"
    r["score"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)
    L = pd.read_csv(lf, sep="\t", index_col=0).loc[r.run.values]
    if ref == "TIL10":
        G = {"T": ["T.cells.CD4","T.cells.CD8","Tregs"], "B": ["B.cells"], "NK": ["NK.cells"],
             "Neu": ["Neutrophils"],
             "My": ["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"]}
    else:
        G = {"T": ["T cells CD4 naive","T cells CD4 memory resting","T cells CD4 memory activated",
                   "T cells follicular helper","T cells regulatory (Tregs)","T cells gamma delta","T cells CD8"],
             "B": ["B cells naive","B cells memory","Plasma cells"],
             "NK": ["NK cells resting","NK cells activated"], "Neu": ["Neutrophils"],
             "Eos": ["Eosinophils"], "Mast": ["Mast cells resting","Mast cells activated"],
             "My": ["Monocytes","Macrophages M0","Macrophages M1","Macrophages M2",
                    "Dendritic cells resting","Dendritic cells activated"]}
    C = pd.DataFrame({k: L[[c for c in v if c in L.columns]].sum(axis=1) for k, v in G.items()})
    C = C.div(C.sum(axis=1), axis=0)
    CT = [c for c in C.columns if c != "My"]
    for c in C.columns: r[c] = C[c].values
    Xd = sm.add_constant(r[["score"] + CT])
    idx = [Xd.columns.get_loc(c) for c in CT]
    R = np.zeros((len(idx), Xd.shape[1]))
    for i, j in enumerate(idx): R[i, j] = 1
    y = r.y.values; g = r[gid].values; uq = np.unique(g)
    return y, Xd.values, g, uq, {p: np.where(g == p)[0] for p in uq}, R, len(idx)


NPERM = 2000
print(f"CR2 vs CR0, both cohorts (null rejection from {NPERM} participant-level permutations)\n")
print(f"  {'cohort':>7} {'ref':<6} {'G':>5} {'q':>2}  {'observed CR0':>13} {'observed CR2':>13}"
      f"  {'null CR0':>16} {'null CR2':>16}")
for cohort in ["acs", "gc6"]:
    for ref in ["TIL10", "LM22"]:
        y, Xv, g, uq, blocks, R, q = build(cohort, ref)
        o0 = cr2_wald(y, Xv, g, uq, blocks, R, q, "CR0")
        o2 = cr2_wald(y, Xv, g, uq, blocks, R, q, "CR2")
        plab = {p: y[g == p][0] for p in uq}
        rng = np.random.default_rng(909)
        c0 = c2 = n = 0
        for _ in range(NPERM):
            perm = rng.permutation(list(plab.values())); m = dict(zip(uq, perm))
            yy = np.array([m[p] for p in g])
            if yy.sum() < 5 or yy.sum() == len(yy): continue
            p0 = cr2_wald(yy, Xv, g, uq, blocks, R, q, "CR0")
            p2 = cr2_wald(yy, Xv, g, uq, blocks, R, q, "CR2")
            if np.isnan(p0) or np.isnan(p2): continue
            n += 1; c0 += (p0 < 0.05); c2 += (p2 < 0.05)
        def ci(k):
            ph = k / n; h = 1.96 * np.sqrt(ph * (1 - ph) / n)
            return f"{100*ph:4.1f}% [{100*(ph-h):.1f},{100*(ph+h):.1f}]"
        print(f"  {cohort:>7} {ref:<6} {len(uq):>5} {q:>2}  {o0:>13.4f} {o2:>13.4f}"
              f"  {ci(c0):>16} {ci(c2):>16}", flush=True)
