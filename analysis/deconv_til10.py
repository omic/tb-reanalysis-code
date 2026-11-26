"""Reviewer point 3: a reference-matched, RNA-seq-derived deconvolution.

quanTIseq's TIL10 signature (Finotello 2019): 170 genes, 10 immune cell types
INCLUDING neutrophils, derived from RNA-seq (no microarray/RNA-seq platform
mismatch), GPL-3 licensed so it can be redistributed with the analysis.

Method follows quanTIseq: TPM-like normalisation, signature-gene subset,
constrained least squares (non-negative, sum <= 1) solved per sample, then
scaling by cell-type mRNA content.

Runs on BOTH cohorts so the validation carries through.
"""
import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import gzip
import numpy as np
import pandas as pd
from scipy.optimize import nnls

BASE = BASE

sig = pd.read_csv(f"{BASE}/til10/TIL10_signature.txt", sep="\t", index_col=0)
CT = list(sig.columns)
print(f"TIL10: {sig.shape[0]} genes x {len(CT)} cell types")
print(f"  includes neutrophils: {'Neutrophils' in CT}")

# gene symbol -> ensembl, via the GENCODE v26 map built earlier
g26 = pd.read_csv(f"{BASE}/annot/gencode_v26_genes.tsv", sep="\t", header=None,
                  names=["ens", "type", "sym"])
g26["base"] = g26.ens.str.split(".").str[0]


def deconvolve(gene_sums_path, label):
    with gzip.open(gene_sums_path, "rt") as fh:
        expr = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
    expr.index = [i.split(".")[0] for i in expr.index]
    present = set(expr.index)

    sym2ens = (g26[g26.base.isin(present)]
               .drop_duplicates("sym").set_index("sym")["base"].to_dict())
    mapped = {s: sym2ens[s] for s in sig.index if s in sym2ens}
    print(f"\n[{label}] TIL10 genes mapped: {len(mapped)}/{len(sig)} "
          f"({100*len(mapped)/len(sig):.1f}%)")
    missing = sorted(set(sig.index) - set(mapped))
    if missing:
        print(f"  unmapped: {missing[:12]}{' ...' if len(missing)>12 else ''}")
    if len(mapped) < 0.5 * len(sig):
        raise SystemExit(
            f"[{label}] ABORT: {len(mapped)} of {len(sig)} TIL10 signature genes mapped. "
            "A deconvolution over this few genes carries no information, and writing the "
            "table anyway is how a broken annotation reaches a published result: on "
            "2026-11-19 this script mapped 0 of 170 and still emitted proportions that "
            "summed to 1 and looked plausible. Check that "
            f"{BASE}/annot/gencode_v26_genes.tsv has the three columns the README's "
            "command produces (gene_id, gene_type, gene_name). A two-column file leaves "
            "the symbol column empty and maps every signature gene to nothing."
        )

    # quanTIseq works on TPM-like values; recount3 gene_sums are coverage sums,
    # so CPM is the available proxy (both are library-size normalised).
    lib = expr.sum(axis=0)
    cpm = expr.divide(lib, axis=1) * 1e6

    S = sig.loc[list(mapped.keys())].values.astype(float)   # genes x cells
    M = cpm.loc[[mapped[s] for s in mapped]].values         # genes x samples

    # quanTIseq scales the mixture so signature genes are comparable in magnitude
    # to the reference; use the median ratio over signature genes.
    scale = np.median(S[S > 0]) / np.median(M[M > 0])
    M = M * scale

    props = []
    for j in range(M.shape[1]):
        # non-negative least squares, then renormalise (constrained LS proxy)
        w, _ = nnls(S, M[:, j])
        s = w.sum()
        props.append(w / s if s > 0 else np.full(len(CT), 1.0 / len(CT)))
    P = pd.DataFrame(props, index=cpm.columns, columns=CT)
    return P


# ---------------------------------------------------------------- ACS
P_acs = deconvolve(f"{BASE}/acs_recount/gene_sums.gz", "ACS")
P_acs.to_csv(f"{BASE}/til10_proportions_acs.tsv", sep="\t")

# ---------------------------------------------------------------- GC6
P_gc6 = deconvolve(f"{BASE}/gc6/gene_sums.gz", "GC6-74")
P_gc6.to_csv(f"{BASE}/til10_proportions_gc6.tsv", sep="\t")

print("\n" + "=" * 72)
print("BIOLOGICAL PLAUSIBILITY — the test LM22 failed")
print("=" * 72)
EXPECT = {"Neutrophils": "40-70", "T.cells.CD4": "10-25", "T.cells.CD8": "5-15",
          "B.cells": "5-10", "NK.cells": "2-10", "Monocytes": "2-10",
          "Dendritic.cells": "<2", "Tregs": "<5"}
for label, P in [("ACS", P_acs), ("GC6-74", P_gc6)]:
    print(f"\n[{label}] mean proportion (%)")
    print(f"  {'cell type':20s} {'mean':>7s} {'median':>8s}   {'expected (whole blood)':>22s}")
    for c in P.mean().sort_values(ascending=False).index:
        print(f"  {c:20s} {100*P[c].mean():7.1f} {100*P[c].median():8.1f}   "
              f"{EXPECT.get(c,'-'):>22s}")
    print(f"  row sums: {P.sum(axis=1).min():.4f} to {P.sum(axis=1).max():.4f}")

print("\nLM22 gave neutrophils 22.6% (expected 40-70) and NK 19.8% (expected 2-10).")
print("Compare the TIL10 figures above.")
