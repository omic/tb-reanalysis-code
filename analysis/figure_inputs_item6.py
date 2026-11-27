"""Add the item 6 block to figure_inputs.json, from the result JSONs only.

Mirrors figure_inputs.py's contract: this script derives, the figure script
draws, and no numeric literal from the analysis lives in either. Every value
written here is read out of a file produced by unit_vs_statistic.py, so a cell
that was never run is absent rather than stale, and the figure script raises
KeyError rather than plotting a number nobody computed.

Usage:
    python -I figure_inputs_item6.py [--item6 DIR] [--out PATH]

Defaults: --item6 $TB_CROSSCHECK_DIR/item6 (or the sibling crosscheck tree),
--out $TB_DATA_DIR/figures/figure_inputs.json, updated in place.
"""
import os as _os
import glob
import json
import os
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

B = os.environ.get("TB_DATA_DIR", os.path.dirname(os.path.abspath(__file__)))
XC = os.environ.get("TB_CROSSCHECK_DIR",
                    _os.environ.get("TB_CROSSCHECK_DIR", _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))), "crosscheck")))

ITEM6 = (sys.argv[sys.argv.index("--item6") + 1] if "--item6" in sys.argv
         else os.path.join(XC, "item6"))
OUT = (sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv
       else os.path.join(B, "figures", "figure_inputs.json"))

# The run-level and participant-level arms of the controlled contrast. Both are
# the unscaled sandwich, so the ONLY difference between them is the grouping.
RUN, CLU = "W_run_hc0", "W_clu_cr0"
LRT = "LRT_run"

LABEL = {("acs", "TIL10"): "ACS, TIL10, 4 terms",
         ("acs", "LM22"): "ACS, LM22, 6 terms",
         ("acs", "Marker"): "ACS, surrogate, 6 terms",
         ("gc6", "TIL10"): "GC6-74, TIL10, 4 terms",
         ("gc6", "LM22"): "GC6-74, LM22, 6 terms"}
COHORT_NAME = {"acs": "ACS", "gc6": "GC6-74"}


def load(pattern):
    out = []
    for p in sorted(glob.glob(pattern)):
        with open(p) as fh:
            out.append((os.path.basename(p), json.load(fh)))
    return out


def arm(d, which):
    a = d["arms"][which]
    return {"rate": a["rate"], "lo": a["lo"], "hi": a["hi"], "n": a["n"]}


def rpc(d):
    """Runs per cluster. Derived rather than read, because the grid JSONs were
    written before unit_vs_statistic.py recorded the field."""
    v = d.get("runs_per_cluster")
    return float(v) if v else round(d["n_runs"] / d["n_clusters"], 4)


# ---- panel A: the controlled contrast, one entry per cell, highest nperm wins
cells = {}
for name, d in load(os.path.join(ITEM6, "*.json")):
    if d.get("cap"):
        continue
    key = (d["cohort"], d["ref"])
    # prefer the largest permutation count; break ties on the default seed 909
    rank = (d["nperm"], 1 if d["seed"] == 909 else 0)
    if key in cells and cells[key]["_rank"] >= rank:
        continue
    cells[key] = {"_rank": rank, "label": LABEL[key], "cohort": COHORT_NAME[d["cohort"]],
                  "reference": d["ref"], "q": d["q"], "n_runs": d["n_runs"],
                  "n_clusters": d["n_clusters"],
                  "runs_per_cluster": rpc(d),
                  "nperm": d["nperm"], "seed": d["seed"], "source_file": name,
                  "run_level": arm(d, RUN), "participant_level": arm(d, CLU),
                  "run_level_lrt": arm(d, LRT)}
if not cells:
    raise SystemExit(f"FATAL: no uncapped result JSONs in {ITEM6}. Run run_item6.sh first.")
for v in cells.values():
    del v["_rank"]

# ---- panel B: the replication ladder, capped runs per cluster plus the uncapped cells
ladder = []
for name, d in load(os.path.join(ITEM6, "ladder", "*.json")):
    ladder.append({"cohort": COHORT_NAME[d["cohort"]], "reference": d["ref"],
                   "cap": d["cap"], "cap_seed": d["cap_seed"],
                   "runs_per_cluster": rpc(d),
                   "n_runs": d["n_runs"], "n_clusters": d["n_clusters"],
                   "nperm": d["nperm"], "seed": d["seed"], "source_file": name,
                   "run_level": arm(d, RUN), "participant_level": arm(d, CLU)})
# the uncapped cells are the ladder's right-hand ends, one per cohort, TIL10 only
# so the ladder holds the specification fixed while the replication varies
for (coh, ref), v in cells.items():
    if ref != "TIL10":
        continue
    ladder.append({"cohort": COHORT_NAME[coh], "reference": ref, "cap": 0,
                   "cap_seed": None, "runs_per_cluster": v["runs_per_cluster"],
                   "n_runs": v["n_runs"], "n_clusters": v["n_clusters"],
                   "nperm": v["nperm"], "seed": v["seed"],
                   "source_file": v["source_file"],
                   "run_level": v["run_level"],
                   "participant_level": v["participant_level"]})
ladder.sort(key=lambda r: (r["cohort"], r["runs_per_cluster"]))

block = {
    "_provenance": {
        "source": "unit_vs_statistic.py via figure_inputs_item6.py",
        "arms": {"run_level": RUN, "participant_level": CLU, "run_level_lrt": LRT},
        "note": ("Both arms of the controlled contrast are the unscaled sandwich "
                 "bread @ (sum_c s_c s_c') @ bread from the same fit, so the only "
                 "difference between them is the cluster definition. run_level_lrt "
                 "is the paper's published run-level statistic, kept so the "
                 "decomposition can be drawn."),
        "cap_note": ("cap N keeps at most N runs per cluster by a seeded draw. "
                     "cap 1 is a correctness check: every cluster is a singleton, "
                     "so the two arms must coincide exactly."),
    },
    "cells": {f"{c}.{r}": v for (c, r), v in sorted(cells.items())},
    "ladder": ladder,
    "nominal": 0.05,
}

with open(OUT) as fh:
    D = json.load(fh)
D["fig_unit"] = block
with open(OUT, "w") as fh:
    json.dump(D, fh, indent=1)

print(f"wrote fig_unit into {OUT}")
print(f"  {len(cells)} cells, {len(ladder)} ladder points")
for k, v in block["cells"].items():
    print(f"  {k:<14} run {100*v['run_level']['rate']:5.2f}%  "
          f"participant {100*v['participant_level']['rate']:5.2f}%  "
          f"({v['nperm']} draws, seed {v['seed']}, from {v['source_file']})")
print("  ladder:")
for r in ladder:
    tag = f"cap {r['cap']}" if r["cap"] else "uncapped"
    print(f"    {r['cohort']:<7} {tag:<9} {r['runs_per_cluster']:.2f} runs/cluster  "
          f"run {100*r['run_level']['rate']:5.2f}%  "
          f"participant {100*r['participant_level']['rate']:5.2f}%")

# The cap-1 identity is the harness's own check. Assert it rather than trusting it.
for r in ladder:
    if r["cap"] == 1:
        a, b = r["run_level"]["rate"], r["participant_level"]["rate"]
        if a != b:
            raise SystemExit(
                f"FATAL: cap 1 for {r['cohort']} gives run-level {a} and "
                f"participant-level {b}. With every cluster a singleton these "
                f"must be identical; they are not, so the two arms differ by "
                f"something other than the grouping and the figure must not be "
                f"drawn.")
        print(f"  cap-1 identity holds for {r['cohort']}: both arms {100*a:.2f}%")
