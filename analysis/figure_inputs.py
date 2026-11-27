"""Compute every number the figures plot, from the analysis TSVs, to JSON.

make_figures.py used to carry its values as literals, so a corrected analysis did
not reach the figures: on 2026-11-17 it redrew the superseded 198-participant
numbers while reporting itself as regenerated. This script is the data path that
was missing. It reads only the primary TSVs, derives each plotted quantity, and
writes figures/figure_inputs.json. make_figures.py then reads that file and has
no literals of its own, so a missing input is a KeyError rather than a stale
number.

Coverage: all three deconvolution references (TIL10, LM22, marker-based) and both
cohorts. The LM22 rows read `lm22_proportions{,_gc6}.tsv`; the marker-based rows are
derived from the expression matrix, so they need `gene_sums.gz` present. A row whose
inputs are absent is omitted here and named in the figure caption.

The analysis set is made explicit here rather than inherited from whichever rows a
proportions file happens to carry. The manuscript's primary set drops the two
participants that carry both a case and a control label, and `_conflicted()` derives
them from the committed map. Before 2026-11-19 the exclusion happened only because
the TIL10 proportions file held 351 of the 355 runs, which is not a decision a reader
could see or a later run could rely on.

The TIL10 block below runs first and in its original order, so the figures published
from it are unchanged; the other references are appended after it.
"""
import os as _os, json, itertools
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
OUT = f"{BASE}/figures"
_os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(101)

LINEAGE = {"T.cells.CD4": "T", "T.cells.CD8": "T", "Tregs": "T", "B.cells": "B",
           "NK.cells": "NK", "Neutrophils": "Neu", "Monocytes": "My",
           "Macrophages.M1": "My", "Macrophages.M2": "My", "Dendritic.cells": "My"}
CT = ["T", "B", "NK", "Neu"]          # My is the reference category

# LM22's 22 types -> seven lineages -> six free columns, My the reference. Copied
# from full_boot.py so a row here is comparable with one from that script.
LM22_G = {"T": ["T cells CD4 naive", "T cells CD4 memory resting",
                "T cells CD4 memory activated", "T cells follicular helper",
                "T cells regulatory (Tregs)", "T cells gamma delta", "T cells CD8"],
          "B": ["B cells naive", "B cells memory", "Plasma cells"],
          "NK": ["NK cells resting", "NK cells activated"],
          "Neu": ["Neutrophils"], "Eos": ["Eosinophils"],
          "Mast": ["Mast cells resting", "Mast cells activated"],
          "My": ["Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2",
                 "Dendritic cells resting", "Dendritic cells activated"]}

# Canonical markers for the marker-based reference, Monocyte the reference category.
MARKER = {"T_cell": ["ENSG00000010610", "ENSG00000167286"],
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


def _conflicted():
    """The label-conflicted participants the manuscript excludes. One rule, in
    analysis_set.py, so this script and the permutation scripts cannot drift
    apart over which participants are in the analysis."""
    return analysis_set.conflicted(BASE)


def _marker_props(cohort, runs):
    """Marker-gene relative abundance for seven populations, from the counts."""
    import gzip
    gs = f"{BASE}/acs_recount/gene_sums.gz" if cohort == "acs" else f"{BASE}/gc6/gene_sums.gz"
    with gzip.open(gs, "rt") as fh:
        e = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
    e.index = [i.split(".")[0] for i in e.index]
    cpm = e.divide(e.sum(axis=0), axis=1) * 1e6
    X = np.log2(cpm + 1.0)[list(runs)]
    av = set(X.index)
    d = {}
    for ct, gl in MARKER.items():
        gg = [g for g in gl if g in av]
        if gg:
            d[ct] = (2 ** X.loc[gg] - 1).clip(lower=0).sum(axis=0)
    C = pd.DataFrame(d)
    return C.div(C.sum(axis=1), axis=0), "Monocyte"


def collapse(props):
    """TIL10's ten types -> five lineages -> four free columns."""
    C = pd.DataFrame({k: props[[c for c in props.columns if LINEAGE.get(c) == k]].sum(axis=1)
                      for k in ["T", "B", "NK", "Neu", "My"]})
    C = C.div(C.sum(axis=1), axis=0)
    return C[CT]


def load(cohort):
    """risk6 scores + composition + cluster ids for one cohort, or None."""
    rp = f"{BASE}/risk6_{cohort}.tsv"
    pp = f"{BASE}/til10_proportions_{cohort}.tsv"
    if not (_os.path.exists(rp) and _os.path.exists(pp)):
        return None
    r = pd.read_csv(rp, sep="\t")
    g = "participant_id" if "participant_id" in r.columns else "subject"
    if g == "participant_id":
        r = r[~r[g].isin(_conflicted())].reset_index(drop=True)
    P = pd.read_csv(pp, sep="\t", index_col=0)
    keep = r.run.isin(P.index)
    r = r[keep].reset_index(drop=True)
    C = collapse(P.loc[r.run.values]).reset_index(drop=True)
    r["risk6_z"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)
    return dict(y=r.y.values, grp=r[g].astype(str).values,
                X0=sm.add_constant(r[["risk6_z"]]),
                X1=sm.add_constant(pd.concat([r[["risk6_z"]], C], axis=1)),
                n=len(r), n_clusters=r[g].nunique(), ct=CT)


def load_ref(cohort, ref):
    """As load(), for any of the three deconvolution references."""
    if ref == "TIL10":
        return load(cohort)
    rp = f"{BASE}/risk6_{cohort}.tsv"
    if not _os.path.exists(rp):
        return None
    r = pd.read_csv(rp, sep="\t")
    g = "participant_id" if "participant_id" in r.columns else "subject"
    if g == "participant_id":
        r = r[~r[g].isin(_conflicted())].reset_index(drop=True)
    if ref == "LM22":
        pp = (f"{BASE}/lm22_proportions.tsv" if cohort == "acs"
              else f"{BASE}/lm22_proportions_gc6.tsv")
        if not _os.path.exists(pp):
            return None
        P = pd.read_csv(pp, sep="\t", index_col=0)
        r = r[r.run.isin(P.index)].reset_index(drop=True)
        P = P.loc[r.run.values]
        C = pd.DataFrame({k: P[[c for c in v if c in P.columns]].sum(axis=1).values
                          for k, v in LM22_G.items()})
        C = C.div(C.sum(axis=1), axis=0)
        refcat = "My"
    elif ref == "Marker":
        gs = (f"{BASE}/acs_recount/gene_sums.gz" if cohort == "acs"
              else f"{BASE}/gc6/gene_sums.gz")
        if not _os.path.exists(gs):
            return None
        C, refcat = _marker_props(cohort, r.run.values)
        C = C.reset_index(drop=True)
    else:
        raise ValueError(ref)
    ct = [c for c in C.columns if c != refcat]
    C = C[ct]
    r["risk6_z"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)
    return dict(y=r.y.values, grp=r[g].astype(str).values,
                X0=sm.add_constant(r[["risk6_z"]]),
                X1=sm.add_constant(pd.concat([r[["risk6_z"]], C], axis=1)),
                n=len(r), n_clusters=r[g].nunique(), ct=ct)


def auc_pair(d):
    f0 = sm.Logit(d["y"], d["X0"]).fit(disp=0)
    f1 = sm.Logit(d["y"], d["X1"]).fit(disp=0)
    return (roc_auc_score(d["y"], f0.predict(d["X0"])),
            roc_auc_score(d["y"], f1.predict(d["X1"])),
            f0, f1)


def clustered_p(d):
    f = sm.Logit(d["y"], d["X1"]).fit(cov_type="cluster",
                                      cov_kwds={"groups": d["grp"]}, disp=0)
    idx = [d["X1"].columns.get_loc(c) for c in d.get("ct", CT)]
    R = np.zeros((len(idx), d["X1"].shape[1]))
    for i, j in enumerate(idx):
        R[i, j] = 1
    b, V = f.params.values, f.cov_params().values
    W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    return float(stats.chi2.sf(W, len(idx)))


def runlevel_lrt(d):
    f0 = sm.Logit(d["y"], d["X0"]).fit(disp=0)
    f1 = sm.Logit(d["y"], d["X1"]).fit(disp=0)
    return float(stats.chi2.sf(2 * (f1.llf - f0.llf), len(d.get("ct", CT))))


def participant_auc(y, pred, grp):
    """One averaged prediction and one label per participant, as the manuscript
    specifies: progressors contribute more samples, so a run-level AUC would
    weight them more heavily."""
    df = pd.DataFrame({"y": y, "p": pred, "g": grp})
    a = df.groupby("g").agg(y=("y", "first"), p=("p", "mean"))
    if a.y.nunique() < 2:
        return np.nan
    return roc_auc_score(a.y, a.p)


def _cv_once(y, X0, X1, grp, folds, rng):
    """Participant-grouped CV. Folds are assigned over SHUFFLED participants --
    sklearn's GroupKFold is deterministic, so without this every repeat returns
    an identical split and the interval collapses to a point."""
    uq = rng.permutation(np.unique(grp))
    fold = {g: i % folds for i, g in enumerate(uq)}
    f = np.array([fold[g] for g in grp])
    p0 = np.full(len(y), np.nan); p1 = np.full(len(y), np.nan)
    for k in range(folds):
        tr, te = np.where(f != k)[0], np.where(f == k)[0]
        if len(te) == 0 or len(np.unique(y[tr])) < 2:
            continue
        try:
            m0 = sm.Logit(y[tr], X0.iloc[tr]).fit(disp=0)
            m1 = sm.Logit(y[tr], X1.iloc[tr]).fit(disp=0)
        except Exception:
            continue
        p0[te] = m0.predict(X0.iloc[te]); p1[te] = m1.predict(X1.iloc[te])
    ok = ~np.isnan(p0) & ~np.isnan(p1)
    if ok.sum() < 10:
        return np.nan, np.nan
    return (participant_auc(y[ok], p0[ok], grp[ok]),
            participant_auc(y[ok], p1[ok], grp[ok]))


def cv_dauc(d, folds=5, repeats=20, boot=300):
    """Point estimate from `repeats` shuffled grouped-CV runs; interval from a
    bootstrap that resamples PARTICIPANTS and refits every model inside each
    draw, which is what the manuscript's intervals describe."""
    pts = []
    for _ in range(repeats):
        a0, a1 = _cv_once(d["y"], d["X0"], d["X1"], d["grp"], folds, RNG)
        if not (np.isnan(a0) or np.isnan(a1)):
            pts.append(a1 - a0)
    pts = np.array(pts)

    uq = np.unique(d["grp"])
    rows_by_g = {g: np.where(d["grp"] == g)[0] for g in uq}
    draws = []
    for _ in range(boot):
        pick = RNG.choice(uq, size=len(uq), replace=True)
        idx = np.concatenate([rows_by_g[g] for g in pick])
        # relabel so resampled copies of one participant stay separate clusters
        grp_b = np.concatenate([[f"{g}#{i}"] * len(rows_by_g[g])
                                for i, g in enumerate(pick)])
        a0, a1 = _cv_once(d["y"][idx], d["X0"].iloc[idx], d["X1"].iloc[idx],
                          grp_b, folds, RNG)
        if not (np.isnan(a0) or np.isnan(a1)):
            draws.append(a1 - a0)
    draws = np.array(draws)
    return dict(dauc=float(pts.mean()),
                lo=float(np.percentile(draws, 2.5)),
                hi=float(np.percentile(draws, 97.5)),
                helps=float((pts > 0).mean()),
                n_repeats=int(len(pts)), n_boot=int(len(draws)),
                repeat_sd=float(pts.std(ddof=1)) if len(pts) > 1 else 0.0)


def perm_rates(d, nperm=4000):
    """Participant-level outcome permutation: run-level and clustered rejection."""
    uq = np.unique(d["grp"])
    pout = {p: d["y"][d["grp"] == p][0] for p in uq}
    labels = np.array([pout[p] for p in uq])
    rr = rc = n = 0
    for _ in range(nperm):
        m = dict(zip(uq, RNG.permutation(labels)))
        yy = np.array([m[p] for p in d["grp"]])
        if yy.sum() < 5 or yy.sum() == len(yy):
            continue
        dd = dict(d); dd["y"] = yy
        try:
            pr = runlevel_lrt(dd); pc = clustered_p(dd)
        except Exception:
            continue
        n += 1; rr += pr < 0.05; rc += pc < 0.05
    ci = lambda k: 1.96 * np.sqrt((k / n) * (1 - k / n) / n)
    return dict(n=n, run=rr / n, run_ci=float(ci(rr)),
                clustered=rc / n, clustered_ci=float(ci(rc)))


def one_per_participant(d, draws=500):
    ps = []
    for _ in range(draws):
        idx = [RNG.choice(np.where(d["grp"] == p)[0]) for p in np.unique(d["grp"])]
        dd = dict(d); dd["y"] = d["y"][idx]
        dd["X0"] = d["X0"].iloc[idx]; dd["X1"] = d["X1"].iloc[idx]
        try:
            ps.append(runlevel_lrt(dd))
        except Exception:
            pass
    ps = np.array(ps)
    return dict(median=float(np.median(ps)), frac_sig=float((ps < 0.05).mean()), n=len(ps))


out = {"_provenance": {"source": "figure_inputs.py", "reference": "TIL10",
                       "note": "computed from the TSVs; no literals"}}

acs, gc6 = load("acs"), load("gc6")

# ---- Figure 1: in-sample AUC against RISK6geo, both cohorts ----
fig1 = {}
for name, d in (("acs", acs), ("gc6", gc6)):
    if d is None:
        continue
    a0, a1, _, _ = auc_pair(d)
    fig1[name] = dict(auc_base=round(a0, 4), auc_full=round(a1, 4),
                      p_clustered=round(clustered_p(d), 4),
                      n=d["n"], n_clusters=d["n_clusters"])
out["fig1"] = fig1
print("fig1:", json.dumps(fig1, indent=2))

# ---- Figure 2: out-of-sample delta-AUC, per cohort x reference ----
fig2 = {}
for name, d in (("acs", acs), ("gc6", gc6)):
    if d is None:
        continue
    r = cv_dauc(d)
    fig2[f"{name}.TIL10"] = {k: round(v, 4) for k, v in r.items()}
    print(f"fig2 {name}.TIL10:", fig2[f"{name}.TIL10"])
out["fig2"] = fig2

# ---- Figure 3: what ignoring the clustering does (ACS, RISK6geo spec) ----
if acs is not None:
    f3 = dict(p_runlevel=round(runlevel_lrt(acs), 6),
              p_clustered=round(clustered_p(acs), 6),
              n=acs["n"], n_clusters=acs["n_clusters"])
    opp = one_per_participant(acs)
    f3["p_one_per_participant_median"] = round(opp["median"], 4)
    f3["one_per_participant_frac_sig"] = round(opp["frac_sig"], 4)
    f3["one_per_participant_draws"] = opp["n"]
    pr = perm_rates(acs)
    f3.update(perm_n=pr["n"],
              perm_runlevel=round(pr["run"], 4), perm_runlevel_ci=round(pr["run_ci"], 4),
              perm_clustered=round(pr["clustered"], 4),
              perm_clustered_ci=round(pr["clustered_ci"], 4))
    out["fig3"] = f3
    print("fig3:", json.dumps(f3, indent=2))

# ---- Figure 2, remaining references: appended so nothing above shifts ----
for ref in ("LM22", "Marker"):
    for name in ("acs", "gc6"):
        d = load_ref(name, ref)
        if d is None:
            print(f"fig2 {name}.{ref}: inputs absent, row omitted")
            continue
        r = cv_dauc(d)
        r["n"] = d["n"]
        r["n_clusters"] = d["n_clusters"]
        r["terms"] = len(d["ct"])
        out["fig2"][f"{name}.{ref}"] = {k: (round(v, 4) if isinstance(v, float) else v)
                                        for k, v in r.items()}
        print(f"fig2 {name}.{ref}:", out["fig2"][f"{name}.{ref}"], flush=True)

out["_provenance"]["reference"] = "TIL10, LM22 and marker-based"

p = f"{OUT}/figure_inputs.json"
with open(p, "w") as fh:
    json.dump(out, fh, indent=2)
print("\nwrote", p)
