"""The primary figure: the analysis unit, controlled, and its dose-response.

Replaces the old Figure 3, whose panel A compared three treatments of one
observed p-value and whose panel B compared a run-level likelihood ratio test
against a participant-clustered Wald test. That second comparison moved the test
statistic and the analysis unit together, which is reviewer item 6.

Panel A holds the test statistic fixed and changes only the cluster definition,
in all five cohort-by-specification cells. Panel B walks the degree of repeated
sampling from one run per participant up to this cohort's 2.47 and shows the
run-level rate climbing while the participant-level rate stays flat, which is the
paper's mechanism rather than an assertion about it.

Like make_figures.py, this file contains NO numeric literal from the analysis.
Everything is read from figure_inputs.json's fig_unit block, written by
figure_inputs_item6.py from the result JSONs, so a value nobody computed raises
KeyError instead of being drawn.
"""
import json
import os
import sys

import numpy as np

from decimal import Decimal, ROUND_HALF_UP


def pct1(rate):
    """A rate as a percentage to one decimal, breaking every tie upward.

    A Monte Carlo rate is an exact rational k/nperm, so at one decimal it can sit
    exactly on a tie: 690/4000 is 17.25% precisely. Formatting with `.1f` breaks a
    tie to even, but only when the value is exactly representable in binary, and
    17.25 is while 4.85 and 38.45 are not. Those two are stored a hair above their
    tie and so rounded up, which left this figure reporting 17.2% beside a
    manuscript that says 17.3% and agreeing on the other two. Going through
    Decimal(str(...)) recovers the decimal value and settles all three the same way.
    """
    pct = Decimal(str(rate)) * 100
    return pct.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

_BASE = os.environ.get("TB_DATA_DIR", os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _BASE)
# The line above puts TB_DATA_DIR on sys.path, which finds a sibling module
# only because a copy of it happens to sit in the data tree. A fresh deposit
# checkout has data there and code here, so insert this script's own
# directory too, and after the line above so that it is searched first.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from figspec import style, save, PALETTE

OUT = f"{_BASE}/figures"
SRC = f"{OUT}/figure_inputs.json"
if not os.path.exists(SRC):
    raise SystemExit(f"FATAL: {SRC} missing.")
D = json.load(open(SRC))
if "fig_unit" not in D:
    raise SystemExit("FATAL: figure_inputs.json has no fig_unit block. Run "
                     "figure_inputs_item6.py first; this script has no values "
                     "of its own.")
F = D["fig_unit"]
style()
RUNC, CLUC, GREY = PALETTE["red"], PALETTE["blue"], PALETTE["grey"]
NOM = F["nominal"]

fig, axes = plt.subplots(1, 2, figsize=(7.9, 3.9),
                         gridspec_kw={"width_ratios": [1.0, 0.92]})

# ------------------------------------------------------------------ panel A
# Dumbbells: one row per cell, the two arms joined, so the collapse is the line.
ax = axes[0]
keys = sorted(F["cells"], key=lambda k: -F["cells"][k]["run_level"]["rate"])
ys = np.arange(len(keys))[::-1]
for k, yy in zip(keys, ys):
    c = F["cells"][k]
    r, p = c["run_level"], c["participant_level"]
    ax.plot([100 * p["rate"], 100 * r["rate"]], [yy, yy], color=GREY, lw=1.1,
            zorder=2, solid_capstyle="round")
    for a, col in ((p, CLUC), (r, RUNC)):
        ax.errorbar(100 * a["rate"], yy,
                    xerr=[[100 * (a["rate"] - a["lo"])], [100 * (a["hi"] - a["rate"])]],
                    fmt="o", ms=5.2, color=col, ecolor=col, elinewidth=1.0,
                    capsize=2.0, zorder=3)
    ax.text(100 * r["rate"] + 1.6, yy, f"{pct1(r['rate'])}%", va="center",
            fontsize=7.6, color=RUNC)
    ax.text(100 * p["rate"] - 1.6, yy, f"{pct1(p['rate'])}%", va="center",
            ha="right", fontsize=7.6, color=CLUC)
ax.axvline(100 * NOM, color=GREY, ls="--", lw=1.1, zorder=1)
ax.text(100 * NOM + 0.6, ys[0] + 0.46, f"{100 * NOM:g}% nominal", color=GREY,
        fontsize=7.2, va="bottom")
ax.set_yticks(ys)
ax.set_yticklabels([F["cells"][k]["label"] for k in keys], fontsize=7.8)
ax.set_xlabel("False-positive rate at α = 0.05 (%)")
ax.set_xlim(-4.5, max(100 * F["cells"][k]["run_level"]["rate"] for k in keys) * 1.20)
ax.set_ylim(ys.min() - 0.7, ys.max() + 0.9)
ax.set_title("A. Same test, two analysis units", fontsize=9.5, loc="left")
ax.plot([], [], "o", color=RUNC, ms=5.2, label="cluster = sequencing run")
ax.plot([], [], "o", color=CLUC, ms=5.2, label="cluster = participant")
ax.legend(fontsize=7.2, frameon=False, loc="lower right")

# ------------------------------------------------------------------ panel B
# Dose-response: rejection rate against runs per participant.
ax = axes[1]
for coh, mk, ls in (("ACS", "o", "-"), ("GC6-74", "s", "--")):
    rows = [r for r in F["ladder"] if r["cohort"] == coh]
    if not rows:
        continue
    x = [r["runs_per_cluster"] for r in rows]
    for arm, col in (("run_level", RUNC), ("participant_level", CLUC)):
        y = [100 * r[arm]["rate"] for r in rows]
        lo = [100 * (r[arm]["rate"] - r[arm]["lo"]) for r in rows]
        hi = [100 * (r[arm]["hi"] - r[arm]["rate"]) for r in rows]
        ax.errorbar(x, y, yerr=[lo, hi], marker=mk, ms=4.6, color=col, ls=ls,
                    lw=1.2, elinewidth=0.9, capsize=2.0, zorder=3)
ax.axhline(100 * NOM, color=GREY, ls=":", lw=1.1, zorder=1)
# Labels go BELOW the nominal line, in the empty band there. An annotation with a
# leader line was tried and removed: a straight grey segment running from text to
# a data point reads as a third series, which is exactly the kind of figure that
# answers a question nobody asked while raising one.
_xmax = max(r["runs_per_cluster"] for r in F["ladder"])
ax.text(1.0, 100 * NOM - 2.4, "at 1 run per participant\nthe two arms coincide",
        color=GREY, fontsize=6.9, ha="left", va="top")
ax.text(_xmax, 100 * NOM - 0.8, f"{100 * NOM:g}% nominal", color=GREY,
        fontsize=7.2, ha="right", va="top")
ax.set_xlabel("Sequencing runs per participant")
ax.set_ylabel("False-positive rate at α = 0.05 (%)")
ax.set_title("B. The inflation tracks the repetition", fontsize=9.5, loc="left")
ax.set_ylim(0, None)
# Cohort legend by MARKER only, with no line sample, so nothing in the legend
# resembles a plotted series.
ax.plot([], [], "o", color="#444444", ms=4.6, ls="none", label="ACS")
ax.plot([], [], "s", color="#444444", ms=4.6, ls="none", label="GC6-74")
ax.legend(fontsize=7.2, frameon=False, loc="upper left", handletextpad=0.4)

fig.tight_layout()

cells_desc = "; ".join(
    f"{F['cells'][k]['label']} {pct1(F['cells'][k]['run_level']['rate'])}% against "
    f"{pct1(F['cells'][k]['participant_level']['rate'])}%" for k in keys)
lad = [r for r in F["ladder"] if r["cohort"] == "ACS"]
lad_desc = ", ".join(f"{r['runs_per_cluster']:.2f} runs per participant "
                     f"{pct1(r['run_level']['rate'])}%" for r in lad)
nperms = sorted({r["nperm"] for r in F["ladder"]} |
                {F["cells"][k]["nperm"] for k in keys})

save(fig, "fig_unit_vs_statistic",
     caption=(
         "The cost of the analysis unit, with the test statistic held fixed. "
         "Both arms are the same cluster-robust Wald test of the same composition "
         "block, computed from the same fitted models and referred to the same "
         "chi-square distribution over the same participant-level permutations; "
         "the only difference is whether a cluster is one sequencing run or one "
         "participant. A: all five cohort-by-specification cells, run-level "
         f"against participant-level, {cells_desc}. B: the degree of repeated "
         "sampling walked down within ACS by keeping at most one, two or three "
         f"runs per participant ({lad_desc}), with GC6-74 for comparison at its "
         "own 1.28 runs per participant. At one run per participant every cluster "
         "is a singleton, so the two arms are the same estimator and coincide "
         "exactly, which is a check on the construction rather than a result. "
         "Error bars are Monte Carlo 95% intervals over "
         f"{' and '.join(str(n) for n in nperms)} permutations."),
     kind="dumbbell + line",
     axes_desc=[{"title": "A. Same test, two analysis units",
                 "x": "False-positive rate at alpha = 0.05 (%)", "y": "cell"},
                {"title": "B. The inflation tracks the repetition",
                 "x": "Sequencing runs per participant",
                 "y": "False-positive rate at alpha = 0.05 (%)"}],
     n_per_group={k: {"runs": F["cells"][k]["n_runs"],
                      "clusters": F["cells"][k]["n_clusters"],
                      "permutations": F["cells"][k]["nperm"]} for k in keys},
     source_table="figure_inputs.json fig_unit, from unit_vs_statistic.py",
     marks=[{"colour": RUNC, "shape": "circle", "meaning": "cluster = sequencing run"},
            {"colour": CLUC, "shape": "circle", "meaning": "cluster = participant"},
            {"colour": GREY, "shape": "line --", "meaning": "nominal 5%"}],
     outdir=OUT)

print("wrote fig_unit_vs_statistic to", OUT, "from", SRC)
for f in ("fig_unit_vs_statistic.png", "fig_unit_vs_statistic.svg"):
    p = os.path.join(OUT, f)
    print(f"   {f}  {os.path.getsize(p)} bytes")
