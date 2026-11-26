"""RISK6geo scoring (Penn-Nicholson et al., Sci Rep 2020;10:8629, doi:10.1038/s41598-020-65043-8).

RISK6 is an ensemble of 9 transcript pairs formed between three transcripts UPREGULATED
in progressors (GBP2, FCGR1B, SERPING1) and three DOWNREGULATED (TUBGCP6, TRMT2A,
SDR39U1). The pair-ratio approach takes the difference of log expression within each
pair, so per-sample normalisation factors cancel and no housekeeping genes are required.
RISK6geo is the variant the authors specify for microarray and RNA-seq input.

Score = mean over the 9 pairs of (log2 up_i - log2 down_j), then rescaled to [0,1] by
the empirical min-max across samples, following the published convention that the score
is reported on a 0-1 scale.

Unlike the gene-level surrogate used previously, every direction here is published.
"""
import gzip
import numpy as np
import pandas as pd

import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

UP = {"GBP2": "ENSG00000162645", "FCGR1B": "ENSG00000198019", "SERPING1": "ENSG00000088992"}
DOWN = {"TUBGCP6": "ENSG00000128159", "TRMT2A": "ENSG00000099899", "SDR39U1": "ENSG00000111843"}


def _resolve(symbols, avail):
    """Map symbols to Ensembl ids present in the matrix, via GENCODE v26 where needed."""
    out, missing = {}, []
    g26 = pd.read_csv(f"{BASE}/annot/gencode_v26_genes.tsv", sep="\t", header=None,
                      names=["ens", "type", "sym"])
    g26["base"] = g26.ens.str.split(".").str[0]
    sym2ens = g26[g26.base.isin(avail)].drop_duplicates("sym").set_index("sym")["base"].to_dict()
    for s, e in symbols.items():
        if e in avail:
            out[s] = e
        elif s in sym2ens:
            out[s] = sym2ens[s]
        else:
            missing.append(s)
    return out, missing


def risk6geo(gene_sums_path, runs, label=""):
    with gzip.open(gene_sums_path, "rt") as fh:
        expr = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
    expr.index = [i.split(".")[0] for i in expr.index]
    avail = set(expr.index)

    up, miss_u = _resolve(UP, avail)
    dn, miss_d = _resolve(DOWN, avail)
    if miss_u or miss_d:
        raise RuntimeError(f"[{label}] unmapped RISK6 transcripts: up={miss_u} down={miss_d}")
    print(f"[{label}] RISK6 transcripts mapped: {len(up)}/3 up, {len(dn)}/3 down")

    lib = expr.sum(axis=0)
    cpm = expr.divide(lib, axis=1) * 1e6
    L = np.log2(cpm + 1.0)[list(runs)]

    pairs = []
    for us, ue in up.items():
        for ds, de in dn.items():
            pairs.append((f"{us}/{ds}", L.loc[ue].values - L.loc[de].values))
    assert len(pairs) == 9, f"expected 9 pairs, got {len(pairs)}"

    M = np.vstack([v for _, v in pairs])          # 9 x n_samples
    raw = M.mean(axis=0)
    rng = raw.max() - raw.min()
    score = (raw - raw.min()) / rng if rng > 0 else np.zeros_like(raw)
    print(f"[{label}] 9 pairs; raw score range {raw.min():.3f} to {raw.max():.3f}")
    return pd.Series(score, index=list(runs)), pd.DataFrame(
        {n: v for n, v in pairs}, index=list(runs))


if __name__ == "__main__":
    from sklearn.metrics import roc_auc_score

    # ---- ACS ----
    ss = pd.read_csv(f"{BASE}/acs_recount/acs_samplesheet.tsv", sep="\t")
    pm = pd.read_csv(f"{BASE}/acs_recount/acs_participant_map.tsv", sep="\t")
    acs = ss.merge(pm, on="run", how="inner")
    acs["y"] = acs.group.str.contains("case").astype(int)
    s_acs, _ = risk6geo(f"{BASE}/acs_recount/gene_sums.gz", acs.run.tolist(), "ACS")
    acs["risk6"] = s_acs.values
    print(f"[ACS] RISK6geo AUC = {roc_auc_score(acs.y, acs.risk6):.4f}  (n={len(acs)})")
    acs[["run", "participant_id", "y", "risk6"]].to_csv(f"{BASE}/risk6_acs.tsv", sep="\t", index=False)

    # ---- GC6-74 ----
    gc = pd.read_csv(f"{BASE}/gc6/samplesheet_raw.tsv", sep="\t", header=None,
                     names=["run", "subject", "group", "site", "age", "sex"])
    gc = gc[gc.group.isin(["case (TB)", "Control"])].copy()
    gc["y"] = (gc.group == "case (TB)").astype(int)
    with gzip.open(f"{BASE}/gc6/gene_sums.gz", "rt") as fh:
        cols = pd.read_csv(fh, sep="\t", comment="#", index_col=0, nrows=1).columns
    gc = gc[gc.run.isin(cols)].reset_index(drop=True)
    s_gc, _ = risk6geo(f"{BASE}/gc6/gene_sums.gz", gc.run.tolist(), "GC6-74")
    gc["risk6"] = s_gc.values
    print(f"[GC6-74] RISK6geo AUC = {roc_auc_score(gc.y, gc.risk6):.4f}  (n={len(gc)})")
    gc[["run", "subject", "site", "y", "risk6"]].to_csv(f"{BASE}/risk6_gc6.tsv", sep="\t", index=False)
