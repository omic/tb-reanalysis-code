"""Reviewer item 6: separate the analysis unit from the test statistic.

The headline false-positive comparison in Results section 2 moves two things at
once. The run-level rate comes from a likelihood ratio test over the runs taken
as independent; the participant-level rate comes from a clustered Wald test. So
the ratio between them, the "roughly eightfold", carries both the change of
analysis unit and the change of test statistic, and the paper cannot attribute
it to the unit alone. Methods already concedes that a like-for-like contrast was
not computed. This script computes it.

The controlled contrast holds ONE formula and changes ONLY the grouping:

    V = bread @ ( sum over clusters c of s_c s_c^T ) @ bread,  s_c = sum of u_i over i in c

    run level          each run is its own cluster
    participant level  each participant (ACS) or subject (GC6-74) is a cluster

Everything else is shared by construction, not by arrangement: the same fitted
coefficients, the same bread, the same tested block R, the same chi-square(q)
reference, the same permutation draws from the same seed. The only moving part
is which rows are summed together before the outer product. Whatever separates
those two rates is the analysis unit and nothing else.

Reported per cell, over one permutation loop:

  LRT_run      nested-logit likelihood ratio, runs independent   [current headline]
  W_run_iid    Wald, model-based (inverse information) covariance
  W_run_hc0    Wald, sandwich, each run its own cluster          [controlled, run]
  W_clu_cr0    Wald, sandwich, participant clusters              [controlled, participant]
  W_clu_cr0s   as W_clu_cr0 with the finite-sample scaling       [Table 1 CR0 column]
  W_clu_cr2    CR2 residual adjustment, F(q, G-K) reference      [Table 1 CR2 column]

The last two exist to prove the harness is faithful: they must reproduce the
published Table 1 cells, because they are computed here from the same inputs,
the same estimator and the same seed as cr2_refs.py.

Usage:
    python -I unit_vs_statistic.py <cohort:acs|gc6> <ref:TIL10|LM22|Marker> [nperm] [--json PATH]

`TB_LABEL_TREATMENT` (geo | exclude_all | appendix) selects how the four
conflicted ACS participants are handled; see analysis_set.py. The executed
treatment is written into the result file, so the label-sensitivity table is
built from the files rather than from the commands that produced them.

The permutation scheme, the 909 seed, the 2000 default and the whole of build()
are taken from cr2_refs.py unchanged so that a cell produced here is comparable
with the cell it produced.
"""
import json
import os as _os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

args = [a for a in sys.argv[1:] if not a.startswith("--")]
COHORT = args[0] if len(args) > 0 else "acs"
REF = args[1] if len(args) > 1 else "TIL10"
NPERM = int(args[2]) if len(args) > 2 else 2000
OUT = None
if "--json" in sys.argv:
    OUT = sys.argv[sys.argv.index("--json") + 1]

# cr2_refs.py's seed by default, so the draws are the ones Table 1 used.
# Pass --seed 31 to reproduce perm_canonical.py, which produced the abstract's
# 39.4 / 51.8 / 6.4 / 8.0 figures.
SEED = int(sys.argv[sys.argv.index("--seed") + 1]) if "--seed" in sys.argv else 909

# --spec surrogate6 reproduces perm_canonical.py's six-term cell: the gene-level
# surrogate comparator in place of RISK6geo, with the marker-based composition
# terms. That cell is the source of the abstract's 51.8 and 8.0 per cent, and it
# is NOT one of Table 1's four, so the 2x2 grid does not reach it. ACS only,
# because perm_canonical defines the surrogate for ACS only.
SPEC = sys.argv[sys.argv.index("--spec") + 1] if "--spec" in sys.argv else "risk6"
if SPEC == "surrogate6":
    if COHORT != "acs":
        raise SystemExit("ABORT: --spec surrogate6 is defined for ACS only, as in "
                         "perm_canonical.py. Refusing to invent a GC6-74 surrogate.")
    REF = "Marker"

# --cap N keeps at most N runs per cluster, which walks the degree of repeated
# sampling down within one cohort instead of comparing two cohorts that differ in
# many other ways. The choice of which runs to keep is a seeded random draw, not
# file order, so it is reproducible without being an artefact of how the deposit
# happens to be sorted.
#
# --cap 1 is a CORRECTNESS CHECK, not a data point: with every cluster a
# singleton, the participant-clustered sandwich IS the run-level sandwich, so the
# two arms must return identical p-values and identical rates. If they do not,
# the harness is wrong.
CAP = int(sys.argv[sys.argv.index("--cap") + 1]) if "--cap" in sys.argv else 0
CAP_SEED = int(sys.argv[sys.argv.index("--cap-seed") + 1]) if "--cap-seed" in sys.argv else 7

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

# The 16 surrogate genes, copied verbatim from perm_canonical.py's SYM dict so
# that the reproduction stands or falls on matching its published rates rather
# than on a reading of how the prose describes the construction.
SYM = {"GBP5": "ENSG00000154451", "FCGR1A": "ENSG00000150337", "FCGR1B": "ENSG00000198019",
       "SERPING1": "ENSG00000088992", "TUBGCP6": "ENSG00000128159", "TRAFD1": "ENSG00000135148",
       "STAT1": "ENSG00000115415", "GBP1": "ENSG00000117228", "GBP2": "ENSG00000162645",
       "GBP4": "ENSG00000162654", "SCARF1": "ENSG00000074660", "BATF2": "ENSG00000168062",
       "ETV7": "ENSG00000010030", "TAP1": "ENSG00000168394", "ANKRD22": "ENSG00000152766",
       "SEPT4": "ENSG00000108387"}

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set


def surrogate_build():
    """perm_canonical.py's six-term data build, reproduced step for step.

    Starts from the samplesheet and the participant map rather than risk6_acs,
    exactly as perm_canonical does, then applies the analysis set, then merges
    risk6 (inner) only to hold the row set identical, then replaces the score
    with the surrogate. Returns the same triple as build().
    """
    import gzip
    ss = pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv", sep="\t")
    pm = pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv", sep="\t")
    d_ = ss.merge(pm, on="run", how="inner")
    d_["y"] = d_.group.str.contains("case").astype(int)
    d_ = analysis_set.apply(d_, "participant_id", B)
    with gzip.open(f"{B}/acs_recount/gene_sums.gz", "rt") as fh:
        e = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
    e.index = [i.split(".")[0] for i in e.index]
    lib = e.sum(axis=0)
    X = np.log2(e.divide(lib, axis=1) * 1e6 + 1.0)[d_.run.tolist()]
    av = set(X.index)
    used = {s: gg for s, gg in SYM.items() if gg in av}
    z = X.loc[[used[s] for s in used]].T
    z = (z - z.mean()) / z.std(ddof=0)
    acs = z.values.mean(axis=1)
    d_["score"] = (acs - acs.mean()) / acs.std(ddof=0)
    C, refcat = marker_props("acs", d_.run.values)
    C = C.reset_index(drop=True)
    ct = [c for c in C.columns if c != refcat]
    for c in C.columns:
        d_[c] = C[c].values
    # perm_canonical merges risk6 before building either specification, so the
    # row set it tests is the intersection. Hold that identical here.
    r6 = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t")[["run"]]
    d_ = d_.merge(r6, on="run", how="inner").reset_index(drop=True)
    print(f"[surrogate6] {len(used)} of {len(SYM)} surrogate genes mapped")
    return d_, d_["participant_id"].astype(str).values, ct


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


d, g, CTcols = surrogate_build() if SPEC == "surrogate6" else build()

if CAP:
    _rng = np.random.default_rng(CAP_SEED)
    _keep = []
    for _p in pd.unique(g):
        _i = np.where(g == _p)[0]
        _keep.extend(_i if len(_i) <= CAP
                     else _rng.choice(_i, size=CAP, replace=False))
    _keep = np.sort(np.asarray(_keep))
    _before = (len(d), len(np.unique(g)))
    d = d.iloc[_keep].reset_index(drop=True)
    g = g[_keep]
    print(f"[cap {CAP}] {_before[0]} runs / {_before[1]} clusters -> "
          f"{len(d)} runs / {len(np.unique(g))} clusters "
          f"({len(d)/len(np.unique(g)):.2f} runs per cluster), cap seed {CAP_SEED}")

y = d.y.values
uq = np.unique(g)
Xd = sm.add_constant(d[["score"] + CTcols])
Xv = Xd.values
Xred = sm.add_constant(d[["score"]]).values          # reduced model, for the LRT
idx = [Xd.columns.get_loc(c) for c in CTcols]
q = len(idx)
R = np.zeros((q, Xv.shape[1]))
for i, j in enumerate(idx):
    R[i, j] = 1
G_ = len(uq)
n = len(y)
K = Xv.shape[1]
blocks = [np.where(g == p)[0] for p in uq]

ARMS = ["LRT_run", "W_run_iid", "W_run_hc0", "W_clu_cr0", "W_clu_cr0s", "W_clu_cr2"]

# The treatment is reported from what analysis_set.apply() DID, not from the
# environment variable that asked for it, so a result file cannot be named after
# a treatment that failed to apply. GC6-74 has no analysis set, so apply() is
# never called on that arm and the record is absent by construction rather than
# by omission; the payload says which.
if COHORT == "acs":
    SET_RECORD = analysis_set.applied(B)
    SET_NOTE = None
else:
    SET_RECORD = None
    SET_NOTE = ("not applicable: the label conflicts are ACS participants and "
                "analysis_set.apply() is not called on the GC6-74 arm")

print(f"cohort={COHORT} ref={REF} spec={SPEC}: n={n} runs, clusters G={G_}, params K={K}, "
      f"tested q={q}, cases={int(y.sum())}")
if SET_RECORD:
    print(f"label treatment={SET_RECORD['treatment']} "
          f"excluded={SET_RECORD['excluded']} "
          f"relabelled={[f['participant'] for f in SET_RECORD['relabelled']]}")
print(f"seed={SEED} nperm={NPERM}")


def _wald_p(b, V, ref, df2=None):
    try:
        Wst = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    except Exception:
        return np.nan
    if ref == "F":
        return stats.f.sf(Wst / q, q, max(df2, 1))
    return stats.chi2.sf(Wst, q)


def all_arms(yy):
    """Every arm from ONE full fit plus one reduced fit. Returns dict of p-values."""
    out = {a: np.nan for a in ARMS}
    try:
        f = sm.Logit(yy, Xv).fit(disp=0)
    except Exception:
        return out
    b = np.asarray(f.params)
    mu = f.predict(Xv)
    W = mu * (1 - mu)
    bread = np.linalg.pinv((Xv * W[:, None]).T @ Xv)
    u = (yy - mu)[:, None] * Xv

    # --- arm 1: the current run-level statistic, a likelihood ratio test ---
    try:
        fr = sm.Logit(yy, Xred).fit(disp=0)
        out["LRT_run"] = stats.chi2.sf(2 * (f.llf - fr.llf), q)
    except Exception:
        pass

    # --- arm 2: run level, model-based covariance (what a plain logit reports) ---
    out["W_run_iid"] = _wald_p(b, bread, "chi2")

    # --- arm 3: run level, same sandwich formula, each run its own cluster ---
    # singleton clusters: sum over i of u_i u_i^T is exactly u.T @ u
    out["W_run_hc0"] = _wald_p(b, bread @ (u.T @ u) @ bread, "chi2")

    # --- arms 4-6: participant clusters, same sandwich formula ---
    meat0 = np.zeros((K, K))
    meat2 = np.zeros((K, K))
    for i in blocks:
        ui = u[i]
        sc = ui.sum(0)
        meat0 += np.outer(sc, sc)
        Hi = (Xv[i] * W[i, None]) @ bread @ Xv[i].T
        M = np.eye(len(i)) - Hi
        try:
            ev, V_ = np.linalg.eigh((M + M.T) / 2)
            ev = np.clip(ev, 1e-10, None)
            ui2 = (V_ @ np.diag(ev ** -0.5) @ V_.T) @ ui
        except Exception:
            ui2 = ui
        sc2 = ui2.sum(0)
        meat2 += np.outer(sc2, sc2)
    V0 = bread @ meat0 @ bread
    out["W_clu_cr0"] = _wald_p(b, V0, "chi2")
    out["W_clu_cr0s"] = _wald_p(b, V0 * (G_ / (G_ - 1) * (n - 1) / (n - K)), "chi2")
    out["W_clu_cr2"] = _wald_p(b, bread @ meat2 @ bread, "F", G_ - K)
    return out


print("\nOBSERVED (real outcome):")
obs = all_arms(y)
for a in ARMS:
    print(f"  {a:<11} p = {obs[a]:.6f}")

print(f"\nNull rejection rates, {NPERM} participant-level permutations, "
      f"identical draws across arms:")
pt = d.groupby(g)["y"].max()
rng = np.random.default_rng(SEED)
rej = {a: 0 for a in ARMS}
cnt = {a: 0 for a in ARMS}
t0 = time.time()
kept = 0
for it in range(NPERM):
    perm = rng.permutation(pt.values)
    m = dict(zip(pt.index.values, perm))
    yy = np.array([m[p] for p in g])
    if yy.sum() < 5 or yy.sum() == len(yy):
        continue
    kept += 1
    ps = all_arms(yy)
    for a in ARMS:
        if not np.isnan(ps[a]):
            cnt[a] += 1
            rej[a] += (ps[a] < 0.05)
    if kept % 200 == 0:
        el = time.time() - t0
        print(f"  ... {kept}/{NPERM} draws, {el:.0f}s elapsed, "
              f"{el / kept * (NPERM - kept):.0f}s remaining", flush=True)

res = {}
print()
for a in ARMS:
    ph = rej[a] / cnt[a]
    h = 1.96 * np.sqrt(ph * (1 - ph) / cnt[a])
    res[a] = {"rate": ph, "lo": ph - h, "hi": ph + h, "n": cnt[a],
              "observed_p": None if np.isnan(obs[a]) else float(obs[a])}
    print(f"  {a:<11} {100*ph:5.2f}%  95% CI [{100*(ph-h):5.2f},{100*(ph+h):5.2f}]  (n={cnt[a]})")

print(f"\nelapsed {time.time()-t0:.0f}s")
if OUT:
    payload = {"cohort": COHORT, "ref": REF, "spec": SPEC, "nperm": NPERM, "seed": SEED,
               "n_runs": int(n), "n_clusters": int(G_), "q": int(q), "K": int(K),
               "cases": int(y.sum()), "cap": CAP, "cap_seed": CAP_SEED,
               "runs_per_cluster": round(float(n) / float(G_), 4), "arms": res,
               "label_treatment": SET_RECORD, "label_treatment_note": SET_NOTE,
               "script": "unit_vs_statistic.py"}
    with open(OUT, "w") as fh:
        json.dump(payload, fh, indent=1)
    print(f"wrote {OUT}")
