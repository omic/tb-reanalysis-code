"""CR0 and CR2 null rejection rates for one cohort x deconvolution reference.

A parameterised form of cr2_test.py, which is hardwired to ACS and TIL10. The
CR2 estimator, the permutation scheme and the 2000-draw count are copied from
that script unchanged, so a row produced here is comparable with the rows it
produced.

Usage:  python -I cr2_refs.py <cohort:acs|gc6> <ref:TIL10|LM22|Marker> <set:144|142> [nperm]
"""
import os as _os
import sys

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

COHORT = sys.argv[1] if len(sys.argv) > 1 else "acs"
REF = sys.argv[2] if len(sys.argv) > 2 else "TIL10"
SET = sys.argv[3] if len(sys.argv) > 3 else "142"
NPERM = int(sys.argv[4]) if len(sys.argv) > 4 else 2000

TIL10_G = {"T": ["T.cells.CD4", "T.cells.CD8", "Tregs"], "B": ["B.cells"],
           "NK": ["NK.cells"], "Neu": ["Neutrophils"],
           "My": ["Monocytes", "Macrophages.M1", "Macrophages.M2", "Dendritic.cells"]}
LM22_G = {"T": ["T cells CD4 naive", "T cells CD4 memory resting", "T cells CD4 memory activated",
                "T cells follicular helper", "T cells regulatory (Tregs)", "T cells gamma delta",
                "T cells CD8"],
          "B": ["B cells naive", "B cells memory", "Plasma cells"],
          "NK": ["NK cells resting", "NK cells activated"], "Neu": ["Neutrophils"],
          "Eos": ["Eosinophils"], "Mast": ["Mast cells resting", "Mast cells activated"],
          "My": ["Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2",
                 "Dendritic cells resting", "Dendritic cells activated"]}
MARK = {"T_cell": ["ENSG00000010610", "ENSG00000167286"],
        "B_cell": ["ENSG00000177455", "ENSG00000156738"],
        "NK": ["ENSG00000115308", "ENSG00000149294"],
        "Monocyte": ["ENSG00000170458", "ENSG00000203747"],
        "Neutrophil": ["ENSG00000163563", "ENSG00000197561"],
        "Erythroid": ["ENSG00000158578", "ENSG00000244734"],
        "Platelet": ["ENSG00000163736", "ENSG00000163737"]}


# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set


def marker_props(cohort, runs):
    import gzip
    gs = f"{B}/acs_recount/gene_sums.gz" if cohort == "acs" else f"{B}/gc6/gene_sums.gz"
    with gzip.open(gs, "rt") as fh:
        e = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
    e.index = [i.split(".")[0] for i in e.index]
    lib = e.sum(axis=0)
    cpm = e.divide(lib, axis=1) * 1e6
    X = np.log2(cpm + 1.0)[list(runs)]
    av = set(X.index)
    d = {}
    for ct, gl in MARK.items():
        gg = [g for g in gl if g in av]
        if gg:
            d[ct] = (2 ** X.loc[gg] - 1).clip(lower=0).sum(axis=0)
    C = pd.DataFrame(d)
    return C.div(C.sum(axis=1), axis=0), "Monocyte"


def build():
    if COHORT == "acs":
        r = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t")
        gid = "participant_id"
        r = analysis_set.apply(r, gid, B)
    else:
        r = pd.read_csv(f"{B}/risk6_gc6.tsv", sep="\t")
        gid = "subject"
    if REF == "Marker":
        C, refcat = marker_props(COHORT, r.run.values)
        C = C.reset_index(drop=True)
    else:
        f = (f"{B}/til10_proportions_{'acs' if COHORT == 'acs' else 'gc6'}.tsv" if REF == "TIL10"
             else (f"{B}/lm22_proportions.tsv" if COHORT == "acs"
                   else f"{B}/lm22_proportions_gc6.tsv"))
        P = pd.read_csv(f, sep="\t", index_col=0)
        keep = r.run.isin(P.index)
        r = r[keep].reset_index(drop=True)
        P = P.loc[r.run.values]
        G = TIL10_G if REF == "TIL10" else LM22_G
        C = pd.DataFrame({k: P[[c for c in v if c in P.columns]].sum(axis=1).values
                          for k, v in G.items()})
        C = C.div(C.sum(axis=1), axis=0)
        refcat = "My"
    r["score"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)
    ct = [c for c in C.columns if c != refcat]
    for c in C.columns:
        r[c] = C[c].values
    return r, r[gid].astype(str).values, ct


d, g, CTcols = build()
y = d.y.values
uq = np.unique(g)
Xd = sm.add_constant(d[["score"] + CTcols])
Xv = Xd.values
idx = [Xd.columns.get_loc(c) for c in CTcols]
R = np.zeros((len(idx), Xv.shape[1]))
for i, j in enumerate(idx):
    R[i, j] = 1
G_ = len(uq)
K = Xv.shape[1]
blocks = {p: np.where(g == p)[0] for p in uq}
print(f"cohort={COHORT} ref={REF} set={SET}: n={len(y)} clusters G={G_} params K={K} "
      f"tested q={len(idx)} cases={int(y.sum())}")


def wald(yy, kind):
    try:
        f = sm.Logit(yy, Xv).fit(disp=0)
    except Exception:
        return np.nan
    mu = f.predict(Xv)
    W = mu * (1 - mu)
    bread = np.linalg.pinv((Xv * W[:, None]).T @ Xv)
    u = (yy - mu)[:, None] * Xv
    meat = np.zeros((K, K))
    for p_ in uq:
        i = blocks[p_]
        ui = u[i]
        if kind == "CR2":
            Hi = (Xv[i] * W[i, None]) @ bread @ Xv[i].T
            M = np.eye(len(i)) - Hi
            try:
                ev, V_ = np.linalg.eigh((M + M.T) / 2)
                ev = np.clip(ev, 1e-10, None)
                ui = (V_ @ np.diag(ev ** -0.5) @ V_.T) @ ui
            except Exception:
                pass
        sc = ui.sum(0)
        meat += np.outer(sc, sc)
    V = bread @ meat @ bread
    if kind == "CR0":
        V = V * (G_ / (G_ - 1) * (len(yy) - 1) / (len(yy) - K))
    b = np.asarray(f.params)
    try:
        Wst = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    except Exception:
        return np.nan
    if kind == "CR2":
        return stats.f.sf(Wst / len(idx), len(idx), max(G_ - K, 1))
    return stats.chi2.sf(Wst, len(idx))


print("\nOBSERVED (real outcome):")
for k in ["CR0", "CR2"]:
    print(f"  {k}: p = {wald(y, k):.4f}")

print(f"\nNull rejection rates ({NPERM} participant-level permutations):")
pt = d.groupby(g)["y"].max()
rng = np.random.default_rng(909)
res = {k: [0, 0] for k in ["CR0", "CR2"]}
for _ in range(NPERM):
    perm = rng.permutation(pt.values)
    m = dict(zip(pt.index.values, perm))
    yy = np.array([m[p] for p in g])
    if yy.sum() < 5 or yy.sum() == len(yy):
        continue
    for k in ["CR0", "CR2"]:
        p_ = wald(yy, k)
        if not np.isnan(p_):
            res[k][1] += 1
            res[k][0] += (p_ < 0.05)
for k, (rej, n) in res.items():
    ph = rej / n
    h = 1.96 * np.sqrt(ph * (1 - ph) / n)
    print(f"  {k}: {100*ph:.1f}%  95% CI [{100*(ph-h):.1f},{100*(ph+h):.1f}]  (n={n})")
