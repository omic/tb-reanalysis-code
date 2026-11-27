"""The participant-level analysis, and the bin correlation on the appendix's column.

Both asked for by an external reviewer on 2026-11-19.

(1) Progressor status is a property of the participant, not of the draw. When the
    outcome is constant within a cluster, the natural analysis is one row per
    participant, with the covariates averaged over that participant's samples. It
    avoids the two problems the reviewer identified in the alternatives we had added:
    an exchangeable GEE is near-degenerate when the within-cluster outcome correlation
    is 1, and a variational-Bayes mixed model gives no standard test. This does not
    replace the clustered analysis, which uses every sample; it is the check that does
    not depend on modelling the within-participant correlation at all.

(2) Section 3 reports Spearman(bin number, mean age) on the deposited GEO `bin` field.
    The paper tells readers to use the appendix's `Demographic Bin` column instead, so
    the correlation is reported on that column too.

Usage:  python participant_level.py
"""
import os as _os

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import roc_auc_score

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set

B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
# resolved through analysis_set so there is one search path, not two
MAP = analysis_set._find_map(B)
if MAP is None:
    raise SystemExit("ABORT: participant_map_zak144.tsv not found; see the README beside this script")

TIL10_G = {"T": ["T.cells.CD4", "T.cells.CD8", "Tregs"], "B": ["B.cells"],
           "NK": ["NK.cells"], "Neu": ["Neutrophils"],
           "My": ["Monocytes", "Macrophages.M1", "Macrophages.M2", "Dendritic.cells"]}

# ---------------- (1) participant-level ----------------
r = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t")
r = analysis_set.apply(r, "participant_id", B, quiet=True)
P = pd.read_csv(f"{B}/til10_proportions_acs.tsv", sep="\t", index_col=0)
r = r[r.run.isin(P.index)].reset_index(drop=True)
P = P.loc[r.run.values]
C = pd.DataFrame({k: P[[c for c in v if c in P.columns]].sum(axis=1).values
                  for k, v in TIL10_G.items()})
C = C.div(C.sum(axis=1), axis=0)
CT = [c for c in C.columns if c != "My"]
for c in C.columns:
    r[c] = C[c].values
r["score"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)

agg = r.groupby("participant_id").agg(
    {"y": "max", "score": "mean", **{c: "mean" for c in CT}}).reset_index()
y = agg.y.values
X0 = sm.add_constant(agg[["score"]])
X1 = sm.add_constant(agg[["score"] + CT])
idx = [X1.columns.get_loc(c) for c in CT]
R = np.zeros((len(idx), X1.shape[1]))
for i, j in enumerate(idx):
    R[i, j] = 1

f0 = sm.Logit(y, X0).fit(disp=0)
f1 = sm.Logit(y, X1).fit(disp=0)
b, V = f1.params.values, f1.cov_params().values
W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
pw = float(stats.chi2.sf(W, len(idx)))
plr = float(stats.chi2.sf(2 * (f1.llf - f0.llf), len(idx)))
a0 = roc_auc_score(y, f0.predict(X0))
a1 = roc_auc_score(y, f1.predict(X1))

print("=== participant-level, one row per participant, ACS ===")
print(f"  participants {len(agg)}  progressors {int(y.sum())}  tested terms {len(idx)}")
print(f"  signature alone, in-sample AUC      {a0:.4f}")
print(f"  + composition,   in-sample AUC      {a1:.4f}   dAUC {a1-a0:+.4f}")
print(f"  joint Wald on the composition block chi2={W:.2f}  p={pw:.4f}")
print(f"  likelihood ratio test               chi2={2*(f1.llf-f0.llf):.2f}  p={plr:.4f}")

# ---------------- (2) bin correlation on both fields ----------------
ss = pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv", sep="\t")
z = pd.read_csv(MAP, sep="\t")
pm = pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv", sep="\t")
d = ss.merge(pm[["run", "participant_id"]], on="run", how="inner")
gsm2 = z.set_index("participant_id")["zak_bin"].groupby(level=0).first()
part = d.groupby("participant_id").agg(geo_bin=("bin", "first"), age=("age", "first"))
part["zak_bin"] = part.index.map(gsm2)
part = part.dropna()

print("\n=== Spearman(bin number, mean age across participants in the bin) ===")
for field in ("geo_bin", "zak_bin"):
    bm = part.groupby(field)["age"].mean()
    rho, p = stats.spearmanr(bm.index.astype(float), bm.values)
    label = "GEO `bin` (deposited)" if field == "geo_bin" else "appendix `Demographic Bin`"
    print(f"  {label:34s} bins={len(bm):2d}  rho={rho:+.3f}  p={p:.3g}")
