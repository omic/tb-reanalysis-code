"""Generate the paper's figures from figures/figure_inputs.json.

This file deliberately contains NO numeric literals from the analysis. Every
plotted value is read from the JSON that figure_inputs.py derives from the
analysis TSVs, so a missing input raises KeyError instead of silently plotting a
stale number.

That failure mode is why this script was rewritten: it previously carried its
values as literals, and on 2026-11-17 it redrew the superseded 198-participant
numbers while reporting itself as regenerated. Nothing downstream reads a figure,
so nothing could contradict it.
"""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import sys, os, json
sys.path.insert(0, _BASE)
import numpy as np
import matplotlib.pyplot as plt
from figspec import style, save, PALETTE

OUT = f"{_BASE}/figures"
SRC = f"{OUT}/figure_inputs.json"
if not os.path.exists(SRC):
    raise SystemExit(f"FATAL: {SRC} missing. Run figure_inputs.py first -- this "
                     f"script has no values of its own.")
D = json.load(open(SRC))
style()
B, G, R, O = PALETTE["blue"], PALETTE["grey"], PALETTE["red"], PALETTE["orange"]
pct = lambda x: f"{100*x:.1f}%"

# ---------------------------------------------------------------- Figure 1
f1 = D["fig1"]
coh = [c for c in ("acs", "gc6") if c in f1]
NAME = {"acs": "ACS (discovery)", "gc6": "GC6-74 (validation)"}
auc, labels, cols, xs = [], [], [], []
for i, c in enumerate(coh):
    auc += [f1[c]["auc_base"], f1[c]["auc_full"]]
    labels += ["RISK6geo\nalone", "RISK6geo +\ncomposition"]
    cols += [B, O]
    xs += [i * 2.6, i * 2.6 + 1]
xs = np.array(xs, dtype=float)

fig, ax = plt.subplots(figsize=(6.4, 3.8))
ax.bar(xs, auc, color=cols, width=0.72, zorder=3)
ax.axhline(0.5, color=G, ls="--", lw=1, zorder=2)
for x, v in zip(xs, auc):
    ax.text(x, v + 0.012, f"{v:.3f}", ha="center", fontsize=8.5, zorder=5)
for i, c in enumerate(coh):
    mid = i * 2.6 + 0.5
    ax.text(mid, 0.90, f"{NAME[c]}\nn = {f1[c]['n']} / {f1[c]['n_clusters']} participants",
            ha="center", fontsize=8.5)
    ax.text(mid, 0.455, f"clustered Wald p = {f1[c]['p_clustered']:.3f}",
            ha="center", fontsize=8, color=O, zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
ax.set_xticks(xs); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("In-sample AUC (fraction, 0–1)")
ax.set_ylim(0.44, 0.97)
ax.set_title("In-sample AUC rises in both cohorts, and the association is not consistent",
             fontsize=9.5, loc="left")
save(fig, "fig1_auc_comparison",
     caption=("In-sample discrimination of progressor status against the RISK6geo comparator, "
              "TIL10 reference, in both cohorts. Values and cluster counts are read from "
              "figure_inputs.json. In-sample AUC is inflated by the addition of covariates, so "
              "these values are not evidence of predictive gain; see Figure 2. Dashed line marks "
              "chance."),
     kind="bar",
     axes_desc=[{"title": "In-sample AUC rises in both cohorts, and the association is not consistent",
                 "x": "", "y": "In-sample AUC (fraction, 0-1)"}],
     n_per_group={f"{c}_{k}": f1[c][k] for c in coh for k in ("n", "n_clusters")},
     source_table="figure_inputs.py",
     marks=[{"colour": B, "shape": "bar"}, {"colour": O, "shape": "bar"},
            {"colour": G, "shape": "line --"}],
     outdir=OUT)

# ---------------------------------------------------------------- Figure 2
f2 = D["fig2"]
keys = sorted(f2)
PRETTY = {"acs": "ACS", "gc6": "GC6-74"}
rows = [f"{PRETTY.get(k.split('.')[0], k.split('.')[0])} · {k.split('.')[1]}" for k in keys]
est = [f2[k]["dauc"] for k in keys]
lo = [f2[k]["lo"] for k in keys]
hi = [f2[k]["hi"] for k in keys]

fig, ax = plt.subplots(figsize=(6.6, max(2.2, 0.62 * len(rows) + 1.4)))
ys = np.arange(len(rows))[::-1]
ax.axvline(0, color=R, ls="--", lw=1.2, zorder=2)
for yy, e, l, h in zip(ys, est, lo, hi):
    ax.plot([l, h], [yy, yy], color=B, lw=1.8, zorder=3)
    ax.plot([l, l], [yy - 0.12, yy + 0.12], color=B, lw=1.4, zorder=3)
    ax.plot([h, h], [yy - 0.12, yy + 0.12], color=B, lw=1.4, zorder=3)
    ax.plot([e], [yy], "o", color=B, ms=5.5, zorder=4)
    ax.text(h + 0.004, yy, f"{e:+.4f}", va="center", fontsize=8)
ax.set_yticks(ys); ax.set_yticklabels(rows, fontsize=8.5)
ax.set_xlabel("Participant-level change in out-of-sample AUC from adding composition")
pad = 0.02
ax.set_xlim(min(lo) - pad, max(hi) + pad * 2.5)
ax.set_title("No combination shows a gain whose interval excludes zero",
             fontsize=9.5, loc="left")
fig.tight_layout()
nb = f2[keys[0]]["n_boot"]
save(fig, "fig2_insample_vs_outofsample",
     caption=("Participant-level change in out-of-sample AUC from adding cell-type composition to "
              f"RISK6geo, under participant-grouped 5-fold cross-validation. One averaged "
              f"prediction and one label per participant, so participants contributing more "
              f"samples are not overweighted. Points are the mean over shuffled CV repeats; bars "
              f"are 95% intervals from a bootstrap that resamples participants and refits every "
              f"model inside each of {nb} draws. Only the combinations whose composition table "
              f"exists are plotted ({', '.join(rows)}); the marker-based and LM22 references are "
              f"derived from the expression matrix and are not yet emitted to a table."),
     kind="forest",
     axes_desc=[{"title": "No combination shows a gain whose interval excludes zero",
                 "x": "Change in out-of-sample AUC (unitless 0-1 scale)", "y": ""}],
     n_per_group={"bootstrap_draws": nb, "cv_folds": 5,
                  "cv_repeats": f2[keys[0]]["n_repeats"]},
     source_table="figure_inputs.py",
     marks=[{"colour": B, "shape": "line o"}, {"colour": R, "shape": "line --"}],
     outdir=OUT)

# ---------------------------------------------------------------- Figure 3
f3 = D["fig3"]
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.5))

ax = axes[0]
tests = [f"Run-level LRT\n({f3['n']} runs as\nindependent)",
         "One sample per\nparticipant (median)",
         "Participant-\nclustered Wald"]
pvals = [f3["p_runlevel"], f3["p_one_per_participant_median"], f3["p_clustered"]]
ys = np.arange(len(tests))[::-1]
ax.barh(ys, [-np.log10(p) for p in pvals], color=[R, B, B], height=0.55, zorder=3)
ax.axvline(-np.log10(0.05), color=G, ls="--", lw=1.2, zorder=4)
ax.text(-np.log10(0.05) + 0.06, ys[0] + 0.42, "p = 0.05", color=G, fontsize=7.5)
for p, yy in zip(pvals, ys):
    xp = -np.log10(p)
    off = 0.30 if abs(xp - (-np.log10(0.05))) < 0.45 else 0.06
    ax.text(xp + off, yy, f"p = {p:g}", va="center", fontsize=8)
ax.set_yticks(ys); ax.set_yticklabels(tests, fontsize=7.8)
ax.set_xlabel("−log10(p)")
ax.set_xlim(0, -np.log10(min(pvals)) * 1.25)
ax.set_title("A. The same data, three tests", fontsize=9.5, loc="left")

ax = axes[1]
ax.axhline(0.05, color=G, ls="--", lw=1.2, zorder=2)
vals = [f3["perm_runlevel"], f3["perm_clustered"], 0.05]
errs = [f3["perm_runlevel_ci"], f3["perm_clustered_ci"], 0.0]
labs = [pct(f3["perm_runlevel"]), pct(f3["perm_clustered"]), "5% (nominal)"]
cols3 = [R, B, G]
ax.bar(range(len(vals)), vals, color=cols3, width=0.6, zorder=3,
       yerr=errs, capsize=2.5, ecolor="#333333", error_kw={"lw": 0.9})
for i, (v, lab, col) in enumerate(zip(vals, labs, cols3)):
    ax.text(i, v + 0.018, lab, ha="center", fontsize=8 if i < 2 else 7, color=col)
ax.set_xticks(range(len(vals)))
ax.set_xticklabels(["Run-level", "Participant-\nclustered", "Nominal"], fontsize=7.6)
ax.set_ylabel("Rejection rate at α = 0.05 (fraction)")
ax.set_ylim(0, max(vals) * 1.25)
ax.set_title("B. False-positive rate when clustering is ignored", fontsize=9.5, loc="left")

fig.tight_layout()
save(fig, "fig3_clustering",
     caption=(f"A: the same comparison under three treatments of the repeated sampling, four-term "
              f"RISK6geo specification. Treating the {f3['n']} runs as independent gives "
              f"p = {f3['p_runlevel']:g}; taking one sample per participant gives a median "
              f"p = {f3['p_one_per_participant_median']:g} across "
              f"{f3['one_per_participant_draws']} draws; clustering by participant gives "
              f"p = {f3['p_clustered']:g}. B: with progressor status permuted at participant level "
              f"({f3['perm_n']} permutations), the run-level test rejects at alpha = 0.05 in "
              f"{pct(f3['perm_runlevel'])} of replicates against a nominal 5%, and the "
              f"participant-clustered test in {pct(f3['perm_clustered'])}. Error bars are Monte "
              f"Carlo 95% intervals. Panel A uses the four-term RISK6geo specification; the "
              f"six-term surrogate is derived from the expression matrix rather than a table."),
     kind="bar",
     axes_desc=[{"title": "A. The same data, three tests", "x": "-log10(p)", "y": ""},
                {"title": "B. False-positive rate when clustering is ignored",
                 "x": "", "y": "Rejection rate at alpha = 0.05 (fraction)"}],
     n_per_group={"samples": f3["n"], "participants": f3["n_clusters"],
                  "permutations": f3["perm_n"]},
     source_table="figure_inputs.py",
     marks=[{"colour": R, "shape": "bar"}, {"colour": B, "shape": "bar"},
            {"colour": G, "shape": "line --"}],
     outdir=OUT)

print("figures written to", OUT, "from", SRC)
for f in sorted(os.listdir(OUT)):
    print("  ", f, os.path.getsize(os.path.join(OUT, f)), "bytes")
