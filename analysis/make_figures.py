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
# The line above puts TB_DATA_DIR on sys.path, which finds a sibling module
# only because a copy of it happens to sit in the data tree. A fresh deposit
# checkout has data there and code here, so insert this script's own
# directory too, and after the line above so that it is searched first.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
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
# Figure 3, the old clustering figure, was removed on 2026-11-26 with the
# promotion of the rebuilt manuscript. Its panel A compared three treatments of
# one observed p-value and its panel B moved the test statistic and the analysis
# unit together; both are superseded by fig_unit_vs_statistic, which
# make_figure_unit.py draws. A clean checkout should not produce a figure the
# paper does not use.

print("figures written to", OUT, "from", SRC)
for f in sorted(os.listdir(OUT)):
    print("  ", f, os.path.getsize(os.path.join(OUT, f)), "bytes")
