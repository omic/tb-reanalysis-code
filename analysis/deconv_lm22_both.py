#!/usr/bin/env python3
"""
LM22 deconvolution of recount3 SRP071965 whole blood, CIBERSORT-style.

Method follows Newman et al. 2015: nu-SVR over the signature genes, sweeping
nu in {0.25, 0.5, 0.75} and keeping the fit with lowest RMSE; negative
coefficients clipped to zero; remaining coefficients renormalised to sum to 1.

LM22 is used, not redistributed. It is read from the freely available
Nature Methods Supplementary Table 1 (Newman 2015, doi:10.1038/nmeth.3337).

Outputs lm22_proportions.tsv (355 x 22).
"""
import gzip
import numpy as np
import pandas as pd
from sklearn.svm import NuSVR

import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

# ---------- LM22 ----------
lm = pd.read_excel(f"{BASE}/lm22_check/lm22_suppl.xls",
                   sheet_name="SuppTable1_GEP_Matrix", header=13).dropna(how="all")
CT = [c for c in lm.columns if c not in ("Entrez ID", "Max probeseta", "Gene symbol")]

# ---------- symbol -> ensembl, via GENCODE v26 + HGNC alias recovery ----------
g = pd.read_csv(f"{BASE}/annot/gencode_v26_genes.tsv", sep="\t", header=None,
                names=["ens", "type", "sym"])
g["base"] = g.ens.str.split(".").str[0]

import os as _o
COHORT = _o.environ.get("COHORT", "acs")
GS = f"{BASE}/acs_recount/gene_sums.gz" if COHORT=="acs" else f"{BASE}/gc6/gene_sums.gz"
OUTP = f"{BASE}/lm22_proportions.tsv" if COHORT=="acs" else f"{BASE}/lm22_proportions_gc6.tsv"
print(f"COHORT={COHORT}  ->  {OUTP}")
with gzip.open(GS, "rt") as fh:
    expr = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
expr.index = [i.split(".")[0] for i in expr.index]
present = set(expr.index)

sym2ens = g[g.base.isin(present)].drop_duplicates("sym").set_index("sym")["base"].to_dict()

ALIAS = {  # resolved from HGNC prev_symbol/alias_symbol; see mapping step
    "ATHL1": "ENSG00000142102", "EMR1": "ENSG00000174837", "EMR2": "ENSG00000127507",
    "EMR3": "ENSG00000131355", "FAIM3": "ENSG00000162894", "FLJ13197": "ENSG00000231160",
    "GPR97": "ENSG00000182885", "KIAA0226L": "ENSG00000102445", "KIAA0754": "ENSG00000127603",
}

def to_ens(sym):
    e = sym2ens.get(sym)
    if e:
        return e
    e = ALIAS.get(sym)
    return e if (e in present) else None

lm = lm.copy()
lm["ens"] = lm["Gene symbol"].map(to_ens)
dropped = lm[lm.ens.isna()]["Gene symbol"].tolist()
lm = lm.dropna(subset=["ens"]).drop_duplicates("ens")
print(f"LM22 genes usable: {len(lm)} / 547  (dropped {len(dropped)}: {dropped})")

if len(lm) < 400:
    raise SystemExit(
        f"ABORT: {len(lm)} of 547 LM22 signature genes mapped. A deconvolution over this "
        "few genes carries no information, and writing the table anyway is how a broken "
        "annotation reaches a published result: on 2026-11-19 this script mapped 9 of 547 "
        "and still emitted proportions that summed to 1. Check that "
        f"{BASE}/annot/gencode_v26_genes.tsv has the three columns the README's command "
        "produces (gene_id, gene_type, gene_name); a two-column file maps every symbol to "
        "nothing. The validated run of 2026-11-18 mapped 542."
    )

# ---------- expression -> TPM-like, matched to signature genes ----------
# recount3 gene_sums are base-level coverage sums; divide by library size -> CPM.
lib = expr.sum(axis=0)
cpm = expr.divide(lib, axis=1) * 1e6

X = cpm.loc[lm.ens.values]                 # signature genes x samples
S = lm[CT].astype(float).values            # signature genes x 22

# CIBERSORT standardises both sides (z-score across the signature genes)
def z(a, axis=0):
    mu = a.mean(axis=axis, keepdims=True)
    sd = a.std(axis=axis, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    return (a - mu) / sd

Sz = z(S, axis=0)
Xl = np.log2(X.values + 1.0)
Xz = z(Xl, axis=0)

# ---------- nu-SVR per sample ----------
rows = []
for j in range(Xz.shape[1]):
    y = Xz[:, j]
    best, best_rmse = None, np.inf
    for nu in (0.25, 0.5, 0.75):
        mdl = NuSVR(nu=nu, C=1.0, kernel="linear")
        mdl.fit(Sz, y)
        w = mdl.coef_.ravel()
        rmse = float(np.sqrt(np.mean((Sz @ w - y) ** 2)))
        if rmse < best_rmse:
            best, best_rmse = w, rmse
    w = np.clip(best, 0, None)
    w = w / w.sum() if w.sum() > 0 else np.full(len(CT), 1.0 / len(CT))
    rows.append(w)
    if (j + 1) % 50 == 0:
        print(f"  {j+1}/{Xz.shape[1]} samples")

P = pd.DataFrame(rows, index=X.columns, columns=CT)
P.to_csv(OUTP, sep="\t")
print(f"\nwrote {OUTP}  {P.shape}")
print("\nmean proportion by cell type (whole blood):")
print(P.mean().sort_values(ascending=False).head(12).to_string(float_format=lambda v: f"{v:.4f}"))
print(f"\nrow sums: min={P.sum(axis=1).min():.4f} max={P.sum(axis=1).max():.4f}")
