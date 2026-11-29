#!/usr/bin/env python3
"""Permutation p-values for the OBSERVED data. Not rejection rates.

This is the script the paper was missing. The manuscript says its headline
inference "rests on a permutation p-value and not on an asymptotic one", and
until now no script in the repository computed one for the composition block: the
published 0.042, 0.088 and 0.030 trace to two prose records and to no result file,
and their producer could not be identified. See `perm_canonical.py`, which
computes rejection rates under permuted labels and is a DIFFERENT quantity.

  perm_canonical.py        how often a permuted null is rejected      -> a RATE
  permutation_pvalue.py    where the OBSERVED statistic sits in that  -> a P-VALUE
                           null

THE STATISTIC. The clustered Wald on the composition block, from the unscaled
sandwich, which is `W_clu_cr0` in unit_vs_statistic.py:

    V = bread @ ( sum over clusters c of s_c s_c^T ) @ bread
    W = b' R' (R V R')^-1 R b        referred to chi2(q)

That is the same arm as the manuscript's 7.0% rate and its p = 0.032, so the
permutation p and the Wald p describe the same test. The estimator is not merely
believed to match: `--selfcheck` asserts the observed p against the value stored
in the item6 result files, and the run aborts if it drifts.

WHAT IS PERMUTED. The outcome label, at participant level (ACS) or subject level
(GC6-74), so each cluster carries one label and the repeated-measures structure
is preserved. Two schemes are run for every cell:

  unstratified   labels permuted across all clusters
  stratified     labels permuted WITHIN strata, preserving each stratum's
                 case/control counts

THE STRATUM, and the asymmetry between cohorts, which is a property of the
deposits and not a choice:

  ACS       zak_bin, the Demographic Bin from Zak's Supplementary Appendix 2.
            32 strata, 22 with both cases and controls, 10^21.96 relabelings on
            the 142-participant analysis set. Over all 144, before the pair with
            contradictory deposit labels is excluded, it is 23 and 10^22.74; the
            figures quoted here before 2026-11-28 were those, which is why the
            supplement discloses them.
            NOT the deposit's own `bin` field: that one is non-constant within
            participant for 13 of 144 participants, and the two disagree on 15
            of 355 rows. The deposit's copy of its own design variable does not
            survive contact with the repeated sampling; the appendix's does.
  GC6-74    site. 3 values, all with cases and controls, constant within
            subject, 10^72.3 relabelings. This is a PROXY for the matched set,
            not the matched set: GC6-74 is a nested case-control design and no
            matched-set or stratum field is distributed with it at all. Its
            attributes are run, subject, group, site, age and sex.

THE P-VALUE.

    p = (1 + #{ W_b >= W_obs }) / (1 + B_used)

The add-one form, so p is never reported as zero and is a valid exact test. The
naive #{.}/B is recorded alongside, because the published figures were probably
computed that way and the two differ by about 1/B.

DRAWS AND SEED. 10000 draws, seed 20261127. A p near 0.04 needs more draws than
a rate near 0.07: at B = 10000 the Monte Carlo standard error on p = 0.042 is
0.0020. Draws leaving fewer than 5 cases are skipped and counted, and the count
is in the output, because B_used is the denominator and it is not B.

RESUME. Each cell's result is written the moment that cell finishes, to its own
file, so a run that dies at 55 minutes loses at most the cell in flight rather
than everything. Re-running skips any cell whose file already matches the current
seed, draw count and statistic, and prints what it skipped. This is the lesson
the clubSandwich and simulation reruns paid for twice: a long job that keeps its
state only in memory restarts from zero.

    cells/permutation_pvalue_<cohort>_<ref>.json   one per cell, written on completion
    permutation_pvalue.json                        the combined summary, assembled from
                                                   the cell files, never from one run
    permutation_pvalue_selfcheck.json              where --selfcheck writes, which is
                                                   NOT the path above

THE AGGREGATE IS ASSEMBLED FROM DISK, AND REFUSES TO BE INCOMPLETE. It is built
from every cell file, so a `--cell` run cannot narrow it and a `--selfcheck` run
cannot empty it, and the write is refused outright if any cell is missing or
carries no schemes. This is not hypothetical: `--selfcheck` used to write this
same path with `schemes: {}` for every cell, so the deposited file carried the
three withdrawn values and none of the published ones, while the real results sat
in cells/ where nothing cited them. A mode that computes no p-values should not be
able to address the file that holds them.

Usage:
    python -I permutation_pvalue.py                 # all four cells, both schemes
    python -I permutation_pvalue.py --selfcheck     # estimator check only, seconds
    python -I permutation_pvalue.py --cell acs:TIL10 --draws 500
    python -I permutation_pvalue.py --force         # ignore completed cells, redo all
"""
import argparse
import json
import math
import os as _os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

# -I (isolated) does not put the script's own directory on sys.path, and the repo's
# usage line runs these with -I, so make the sibling import work either way.
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import analysis_set

B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))

SEED = 20261127
DRAWS = 10000
STATISTIC = "unscaled participant-clustered Wald, W_clu_cr0, chi2(q)"

# groupings copied from unit_vs_statistic.py; --selfcheck is what proves they match
TIL10_G = {"T": ["T.cells.CD4", "T.cells.CD8", "Tregs"], "B": ["B.cells"],
           "NK": ["NK.cells"], "Neu": ["Neutrophils"],
           "My": ["Monocytes", "Macrophages.M1", "Macrophages.M2", "Dendritic.cells"]}
LM22_G = {"T": ["T cells CD4 naive", "T cells CD4 memory resting",
                "T cells CD4 memory activated", "T cells follicular helper",
                "T cells regulatory (Tregs)", "T cells gamma delta", "T cells CD8"],
          "B": ["B cells naive", "B cells memory", "Plasma cells"],
          "NK": ["NK cells resting", "NK cells activated"], "Neu": ["Neutrophils"],
          "Eos": ["Eosinophils"], "Mast": ["Mast cells resting", "Mast cells activated"],
          "My": ["Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2",
                 "Dendritic cells resting", "Dendritic cells activated"]}

# the three cells the paper reports a permutation p for, with the published value
# The fourth cell is the gene-level surrogate comparator of Appendix S2, added
# 2026-11-27. Its published 0.081 was the last number in that table with no stored
# run behind it, and it sat in the same column as the three we withdrew.
CELLS = [("acs", "TIL10", 0.042), ("gc6", "TIL10", 0.088), ("gc6", "LM22", 0.030),
         ("acs", "surrogate", 0.081)]


def build(cohort, ref):
    """unit_vs_statistic.py's build(), for the TIL10 and LM22 references.

    The surrogate branch is a different comparator AND a different composition
    reference: the gene-level surrogate score against the six raw marker
    proportions, which is what Appendix S2 specified that row with. It reuses
    gt_cluster.py's prefix exactly as surrogate_oos.py and gt_compalone.py do,
    so the three agree on the model by construction rather than by transcription.
    """
    if ref == "surrogate":
        if cohort != "acs":
            sys.exit("ABORT: the surrogate comparator is ACS-only in Appendix S2")
        src = open(f"{B}/gt_cluster.py", encoding="utf-8").read()
        src = src.split("# cluster bootstrap")[0]
        ns = {"__name__": "__main__", "__file__": f"{B}/gt_cluster.py"}
        exec(compile(src, "gt_cluster.py", "exec"), ns)
        r, ct = ns["meta"], list(ns["CT"])
        r = analysis_set.apply(r, "participant_id", B)
        r = r.reset_index(drop=True)
        r["score"] = r["acs_z"].values
        return r, r["participant_id"].astype(str).values, ct
    if cohort == "acs":
        r = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t")
        gid = "participant_id"
        r = analysis_set.apply(r, gid, B)
    else:
        r = pd.read_csv(f"{B}/risk6_gc6.tsv", sep="\t")
        gid = "subject"
    f = (f"{B}/til10_proportions_{'acs' if cohort == 'acs' else 'gc6'}.tsv" if ref == "TIL10"
         else (f"{B}/lm22_proportions.tsv" if cohort == "acs"
               else f"{B}/lm22_proportions_gc6.tsv"))
    P = pd.read_csv(f, sep="\t", index_col=0)
    r = r[r.run.isin(P.index)].reset_index(drop=True)
    P = P.loc[r.run.values]
    G = TIL10_G if ref == "TIL10" else LM22_G
    C = pd.DataFrame({k: P[[c for c in v if c in P.columns]].sum(axis=1).values
                      for k, v in G.items()})
    C = C.div(C.sum(axis=1), axis=0)
    r["score"] = (r.risk6 - r.risk6.mean()) / r.risk6.std(ddof=0)
    ct = [c for c in C.columns if c != "My"]
    for c in C.columns:
        r[c] = C[c].values
    return r, r[gid].astype(str).values, ct


def strata_for(cohort, d, g):
    """The stratum label per cluster, and where it came from. See the docstring."""
    if cohort == "acs":
        z = pd.read_csv(f"{B}/participant_map_zak144.tsv", sep="\t")
        nc = z.groupby("participant_id")["zak_bin"].nunique()
        if int((nc > 1).sum()):
            sys.exit("ABORT: zak_bin is not constant within participant for %d "
                     "participants. It was when this was written; do not silently "
                     "take the first value." % int((nc > 1).sum()))
        m = z.drop_duplicates("participant_id").set_index("participant_id")["zak_bin"]
        src = "zak_bin, Demographic Bin from Zak Supplementary Appendix 2"
    else:
        ss = pd.read_csv(f"{B}/gc6/samplesheet_raw.tsv", sep="\t", header=None,
                         names=["run", "subject", "group", "site", "age", "sex"])
        nc = ss.groupby("subject")["site"].nunique()
        if int((nc > 1).sum()):
            sys.exit("ABORT: site is not constant within subject for %d subjects."
                     % int((nc > 1).sum()))
        m = ss.drop_duplicates("subject").set_index("subject")["site"]
        src = "site, a PROXY for the undistributed matched set"
    m.index = m.index.astype(str)
    clusters = pd.unique(g)
    missing = [c for c in clusters if c not in m.index]
    if missing:
        sys.exit("ABORT: no stratum for %d cluster(s), e.g. %s"
                 % (len(missing), missing[:5]))
    return np.array([m[c] for c in clusters]), src


def harness(d, g, CTcols):
    """Everything the statistic needs, fixed across draws. Mirrors unit_vs_statistic."""
    uq = pd.unique(g)
    Xd = sm.add_constant(d[["score"] + CTcols])
    Xv = Xd.values
    idx = [Xd.columns.get_loc(c) for c in CTcols]
    q = len(idx)
    R = np.zeros((q, Xv.shape[1]))
    for i, j in enumerate(idx):
        R[i, j] = 1
    blocks = [np.where(g == p)[0] for p in uq]
    return Xv, R, q, blocks, uq


def wald_cr0(yy, Xv, R, q, blocks):
    """The unscaled participant-clustered Wald statistic. Returns (W, p)."""
    try:
        f = sm.Logit(yy, Xv).fit(disp=0)
    except Exception:
        return np.nan, np.nan
    b = np.asarray(f.params)
    mu = f.predict(Xv)
    w = mu * (1 - mu)
    bread = np.linalg.pinv((Xv * w[:, None]).T @ Xv)
    u = (yy - mu)[:, None] * Xv
    meat = np.zeros((Xv.shape[1], Xv.shape[1]))
    for i in blocks:
        sc = u[i].sum(0)
        meat += np.outer(sc, sc)
    V = bread @ meat @ bread
    try:
        W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
    except Exception:
        return np.nan, np.nan
    return W, float(stats.chi2.sf(W, q))


def stored_observed_p(cohort, ref):
    """What the published item6 run recorded for this cell's W_clu_cr0."""
    p = ("%s/../tb-reanalysis-crosscheck/item6/%s_%s_4000.json"
         % (B, "acs" if cohort == "acs" else "gc6", ref))
    try:
        with open(p) as fh:
            return float(json.load(fh)["arms"]["W_clu_cr0"]["observed_p"])
    except Exception:
        return None


def run_cell(cohort, ref, published, draws, selfcheck_only):
    d, g, CTcols = build(cohort, ref)
    Xv, R, q, blocks, uq = harness(d, g, CTcols)
    y = d.y.values if "y" in d else d.group.str.contains("case").astype(int).values
    d = d.assign(y=y)

    W_obs, p_obs = wald_cr0(y, Xv, R, q, blocks)
    stored = stored_observed_p(cohort, ref)
    print("  observed W = %.4f  (q=%d)  analytic p = %.6f" % (W_obs, q, p_obs))
    if stored is not None:
        delta = abs(p_obs - stored)
        print("  stored W_clu_cr0 observed_p = %.6f   |delta| = %.2e  %s"
              % (stored, delta, "OK" if delta < 5e-4 else "*** DRIFT ***"))
        if delta >= 5e-4:
            sys.exit("ABORT: the estimator here does not reproduce the published "
                     "arm for %s/%s. Fix that before trusting any p below."
                     % (cohort, ref))
    else:
        # No published run to check against, so check the estimator against
        # statsmodels instead. The unscaled sandwich and cov_type="cluster" are the
        # SAME sandwich up to G/(G-1)*(n-1)/(n-K), so if that ratio comes out exact
        # the fit, the design matrix and the contrast are all right and only the
        # scaling differs. An unverified arm is how the values we withdrew happened.
        print("  stored observed_p unavailable: no published run for this cell")
        fs = sm.Logit(y, Xv).fit(cov_type="cluster",
                                 cov_kwds={"groups": g}, disp=0)
        bs = np.asarray(fs.params)
        Vs = np.asarray(fs.cov_params())
        Ws = float(bs @ R.T @ np.linalg.inv(R @ Vs @ R.T) @ R @ bs)
        G = len(set(g))
        n, K = Xv.shape
        want = (G / (G - 1.0)) * ((n - 1.0) / (n - K))
        got = W_obs / Ws
        print("  scaled arm W = %.6f, p = %.6f;  W_unscaled/W_scaled = %.9f, "
              "G/(G-1)*(n-1)/(n-K) = %.9f  %s"
              % (Ws, float(stats.chi2.sf(Ws, q)), got, want,
                 "OK" if abs(got - want) < 1e-7 else "*** MISMATCH ***"))
        if abs(got - want) >= 1e-7:
            sys.exit("ABORT: the unscaled statistic is not statsmodels' clustered "
                     "sandwich up to the known scaling, so the model or the "
                     "contrast is wrong for %s/%s." % (cohort, ref))

    # cluster-level labels and strata
    pt = d.groupby(g)["y"].max()
    lab0 = pt.loc[list(uq)].values.astype(int)
    strata, src = strata_for(cohort, d, g)
    print("  clusters=%d  strata=%d (%s)" % (len(uq), len(set(strata)), src))
    sizes = pd.Series(1, index=range(len(strata))).groupby(strata).size()
    cas = pd.Series(lab0).groupby(strata).sum()
    free = int(((cas > 0) & (cas < sizes)).sum())
    logn = sum(math.lgamma(s + 1) - math.lgamma(c + 1) - math.lgamma(s - c + 1)
               for s, c in zip(sizes, cas))
    print("  strata with both cases and controls: %d of %d;  relabelings 10^%.1f"
          % (free, len(sizes), logn / math.log(10)))

    out = {"cohort": cohort, "ref": ref, "q": int(q), "n_runs": int(len(y)),
           "n_clusters": int(len(uq)), "cases": int(y.sum()),
           "observed_W": W_obs, "analytic_p_same_arm": p_obs,
           "stored_observed_p": stored, "published_permutation_p": published,
           "stratum_source": src, "n_strata": int(len(sizes)),
           "strata_with_both_labels": free,
           "log10_relabelings": round(logn / math.log(10), 2),
           "draws_requested": int(draws), "seed": SEED,
           "statistic": STATISTIC, "schemes": {}}
    if selfcheck_only:
        return out

    for scheme in ("unstratified", "stratified"):
        rng = np.random.default_rng(SEED)
        ge = 0
        used = 0
        skipped = 0
        t0 = time.time()
        for it in range(draws):
            if scheme == "unstratified":
                perm = rng.permutation(lab0)
            else:
                perm = lab0.copy()
                for s in np.unique(strata):
                    sel = np.where(strata == s)[0]
                    perm[sel] = rng.permutation(perm[sel])
            m = dict(zip(uq, perm))
            yy = np.array([m[c] for c in g])
            if yy.sum() < 5 or yy.sum() == len(yy):
                skipped += 1
                continue
            Wb, _ = wald_cr0(yy, Xv, R, q, blocks)
            if np.isnan(Wb):
                skipped += 1
                continue
            used += 1
            ge += (Wb >= W_obs)
            if used % 500 == 0:
                el = time.time() - t0
                print("    [%s] %d/%d used, %.0fs elapsed, %.0fs remaining"
                      % (scheme, used, draws, el, el / used * (draws - used)),
                      flush=True)
        p_add1 = (1 + ge) / (1 + used)
        p_naive = ge / used if used else float("nan")
        se = math.sqrt(p_add1 * (1 - p_add1) / used) if used else float("nan")
        out["schemes"][scheme] = {
            "p_add_one": p_add1, "p_naive": p_naive, "mc_se": se,
            "draws_used": used, "draws_skipped": skipped,
            "n_at_least_observed": int(ge), "seconds": round(time.time() - t0, 1)}
        print("    [%s] p = %.4f  (naive %.4f, MC SE %.4f, used %d, skipped %d)"
              % (scheme, p_add1, p_naive, se, used, skipped))
        # written after EACH scheme, not after the cell, so an interrupted cell
        # still leaves the scheme that finished. load_cell refuses a partial cell,
        # so this cannot be mistaken for a completed one.
        save_cell(out)
    return out


def cell_path(cohort, ref):
    return f"{B}/cells/permutation_pvalue_{cohort}_{ref}.json"


def load_cell(cohort, ref, draws):
    """A completed cell, only if it was computed the way this run would compute it."""
    try:
        with open(cell_path(cohort, ref)) as fh:
            c = json.load(fh)
    except Exception:
        return None
    if c.get("seed") != SEED or c.get("draws_requested") != int(draws):
        return None
    if c.get("statistic") != STATISTIC:
        return None
    if set(c.get("schemes", {})) != {"unstratified", "stratified"}:
        return None
    return c


def with_mc_ci(c):
    """A copy of a cell with each scheme's Monte Carlo 95% interval written out.

    The interval is what decides whether a p-value separates from 0.05, so the
    file that is cited as the source of these p-values has to carry it rather
    than leave a reader to recompute it from `mc_se`. Derived, not re-measured.
    """
    c = json.loads(json.dumps(c))
    for s in c.get("schemes", {}).values():
        if "p_add_one" in s and "mc_se" in s:
            s["mc_ci95"] = [round(s["p_add_one"] - 1.96 * s["mc_se"], 6),
                            round(s["p_add_one"] + 1.96 * s["mc_se"], 6)]
    return c


def assemble(draws):
    """The aggregate, built from every cell ON DISK rather than from this run.

    Three ways the old code could empty or narrow the aggregate, all of which
    actually happened or could have:

      --selfcheck computed no p-values, returned cells with `schemes: {}`, and
          wrote them to the aggregate's own path. The deposited file carried the
          three WITHDRAWN values and none of the published ones.
      --cell X    would write an aggregate containing only X, dropping the other
          three cells from the file that the supplement cites.
      a crash     between two cells left whatever had been collected so far.

    Building from disk makes the aggregate a function of the completed cells and
    nothing else, so no mode can shrink it. `load_cell` additionally refuses a
    cell computed at a different seed, draw count or statistic, so the aggregate
    cannot mix runs.
    """
    out, missing = [], []
    for cohort, ref, _published in CELLS:
        c = load_cell(cohort, ref, draws)
        if c is None:
            missing.append("%s/%s" % (cohort, ref))
        else:
            out.append(with_mc_ci(c))
    return out, missing


def save_cell(c):
    _os.makedirs(f"{B}/cells", exist_ok=True)
    with open(cell_path(c["cohort"], c["ref"]), "w", encoding="utf-8") as fh:
        json.dump(c, fh, indent=1)
    print("  wrote %s" % cell_path(c["cohort"], c["ref"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=DRAWS)
    ap.add_argument("--cell", action="append",
                    help="cohort:ref, repeatable; default is all three")
    ap.add_argument("--selfcheck", action="store_true",
                    help="verify the estimator against the stored arm and stop")
    ap.add_argument("--force", action="store_true",
                    help="recompute cells that already have a matching result file")
    a = ap.parse_args()

    cells = CELLS
    if a.cell:
        want = {c.lower() for c in a.cell}
        cells = [c for c in CELLS if ("%s:%s" % (c[0], c[1])).lower() in want]
        if not cells:
            sys.exit("no such cell; choices are %s"
                     % ", ".join("%s:%s" % (c[0], c[1]) for c in CELLS))

    print("permutation_pvalue.py  seed=%d  draws=%d%s"
          % (SEED, a.draws, "  SELFCHECK ONLY" if a.selfcheck else ""))
    print("statistic: unscaled participant-clustered Wald (W_clu_cr0), chi2(q)\n")

    results = []
    t0 = time.time()
    for cohort, ref, published in cells:
        print("=" * 70)
        print("%s / %s   (published permutation p = %s)" % (cohort, ref, published))
        done = None if (a.selfcheck or a.force) else load_cell(cohort, ref, a.draws)
        if done is not None:
            print("  SKIPPED: already complete at this seed, draw count and "
                  "statistic. --force to redo.")
            for sch, v in done["schemes"].items():
                print("    [%s] p = %.4f  (used %d)"
                      % (sch, v["p_add_one"], v["draws_used"]))
            results.append(done)
            print()
            continue
        results.append(run_cell(cohort, ref, published, a.draws, a.selfcheck))
        print()

    # A selfcheck computes no permutation p-values, so it must not be able to
    # address the file that holds them. It used to write the same path, and a
    # seconds-long selfcheck replaced a completed run's results with empty
    # `schemes` blocks; the deposited file then carried only the withdrawn values.
    # Separate filename, and the refusal below.
    if a.selfcheck:
        out = f"{B}/permutation_pvalue_selfcheck.json"
        cells_out = results
        print("\nSELFCHECK: writing the estimator check only, to a separate file. "
              "The aggregate at permutation_pvalue.json is not touched.")
    else:
        out = f"{B}/permutation_pvalue.json"
        cells_out, missing = assemble(a.draws)
        if missing:
            sys.exit(
                "ABORT: refusing to write %s.\n"
                "  These cells have no completed result file at seed %d and %d "
                "draws: %s.\n"
                "  Writing anyway would publish an aggregate that is missing the "
                "p-values the supplement cites it for, which is the defect this "
                "refusal exists to prevent. Run without --cell to complete them."
                % (out, SEED, a.draws, ", ".join(missing)))
        empty = ["%s/%s" % (c["cohort"], c["ref"]) for c in cells_out
                 if set(c.get("schemes", {})) != {"unstratified", "stratified"}]
        if empty:
            sys.exit("ABORT: refusing to write %s. These cells carry no "
                     "permutation p-values: %s." % (out, ", ".join(empty)))

    payload = {"script": "permutation_pvalue.py",
               "what": "permutation p-values for the observed statistic, NOT rejection rates",
               "statistic": "unscaled participant-clustered Wald, W_clu_cr0, chi2(q)",
               "p_definition": "(1 + #{W_b >= W_obs}) / (1 + B_used)",
               "seed": SEED, "draws_requested": int(a.draws),
               "selfcheck_only": bool(a.selfcheck),
               "assembled_from": ("this run only (selfcheck)" if a.selfcheck
                                  else "every completed cell file in cells/"),
               "elapsed_seconds": round(time.time() - t0, 1),
               "cells": cells_out}
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1)
    print("wrote %s" % out)
    results = cells_out

    print("\n%-14s %-7s %-12s %-12s %-10s" %
          ("cell", "q", "unstratified", "stratified", "published"))
    for r in results:
        s = r.get("schemes", {})
        print("%-14s %-7d %-12s %-12s %-10s" % (
            "%s/%s" % (r["cohort"], r["ref"]), r["q"],
            ("%.4f" % s["unstratified"]["p_add_one"]) if "unstratified" in s else "-",
            ("%.4f" % s["stratified"]["p_add_one"]) if "stratified" in s else "-",
            r["published_permutation_p"]))


if __name__ == "__main__":
    main()
