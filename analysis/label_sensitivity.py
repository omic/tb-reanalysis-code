"""The label-sensitivity table: the three ACS cells under the three treatments.

Four ACS participants carry an outcome label that something contradicts, in two
classes that need different handling (`analysis_set.py` holds the
classification). Which handling to prefer is a judgement, so the manuscript
reports the headline contrast under all three rather than asserting that the
choice does not matter.

This script does no analysis. It reads the nine result files written by
`unit_vs_statistic.py` under `TB_LABEL_TREATMENT` and tabulates them, so the
supplementary table has a producer and every number in it is traceable to a file
recording the run that made it. Building such a table by hand from a terminal
scroll is what put an unsourced table in the supplement once already.

    TB_DATA_DIR=<data> python -I label_sensitivity.py [--dir D] [--out O]

Reads   D/acs_{TIL10,LM22,surr6}_4000_{geo,exclude_all,appendix}.json
Writes  O/label_sensitivity.tsv   one row per cell x treatment
        O/label_sensitivity.json  the same, plus each cell's provenance

WHAT THIS REFUSES TO DO. A sensitivity table whose cells came from runs that
differ in anything but the treatment is not a sensitivity table, so this script
checks rather than assumes, and exits non-zero on any of:

  - a missing cell, naming the file and the command that writes it;
  - a cell whose recorded treatment is not the treatment its filename claims,
    which is the only way to catch a run launched with the wrong environment
    variable;
  - seed, draw count, spec, ref or tested rank disagreeing across the three
    treatments of one cell;
  - a treatment whose participant, sample and relabel counts are not what that
    treatment is defined to produce.

The last check is the one that earns its place. `appendix` and `geo` both run at
142 participants and 351 samples and differ only in two outcome values, so a run
that silently skipped the relabelling would be indistinguishable from `geo` in
every field except its case count. That is asserted rather than hoped for.
"""
import json
import os
import sys

CELLS = [("TIL10", "ACS / TIL10", "risk6", "TIL10"),
         ("LM22", "ACS / LM22", "risk6", "LM22"),
         ("surr6", "ACS / surrogate", "surrogate6", "Marker")]
TREATMENTS = [("geo", "GEO labels (primary)"),
              ("exclude_all", "Exclude all four"),
              ("appendix", "Appendix labels")]

# What each treatment is DEFINED to produce on the ACS mapping. Derived in
# analysis_set.py from the committed files; restated here as an assertion so a
# run that drifted from its own definition cannot reach the table.
EXPECT = {"geo": {"n_participants": 142, "n_samples": 351, "relabelled": 0},
          "exclude_all": {"n_participants": 140, "n_samples": 349,
                          "relabelled": 0},
          "appendix": {"n_participants": 142, "n_samples": 351,
                       "relabelled": 2}}

ARMS = ["LRT_run", "W_run_hc0", "W_clu_cr0"]
ARM_LABEL = {"LRT_run": "run level, LRT",
             "W_run_hc0": "run level, Wald",
             "W_clu_cr0": "participant level, Wald"}

B = os.environ.get("TB_DATA_DIR", os.path.dirname(os.path.abspath(__file__)))
DIR = (sys.argv[sys.argv.index("--dir") + 1] if "--dir" in sys.argv
       else os.path.join(B, "label_sensitivity"))
OUTD = (sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else DIR)

fail = []
cells = {}
for tag, label, spec, ref in CELLS:
    for t, _tlabel in TREATMENTS:
        name = "acs_%s_4000_%s.json" % (tag, t)
        path = os.path.join(DIR, name)
        if not os.path.exists(path):
            fail.append(
                "MISSING %s -- write it with: TB_LABEL_TREATMENT=%s python -I "
                "unit_vs_statistic.py acs %s 4000%s --json %s"
                % (path, t, ref,
                   " --spec surrogate6" if spec == "surrogate6" else "", path))
            continue
        d = json.load(open(path))
        rec = d.get("label_treatment")
        if rec is None:
            fail.append(
                "%s carries no label_treatment block, so what it ran cannot be "
                "established. It was written by a unit_vs_statistic.py from "
                "before the treatment switch. Re-run it." % name)
            continue
        if rec.get("treatment") != t:
            fail.append(
                "%s records treatment=%r but its name claims %r, so the run was "
                "launched with the wrong TB_LABEL_TREATMENT."
                % (name, rec.get("treatment"), t))
            continue
        e = EXPECT[t]
        got = (rec.get("n_participants"), rec.get("n_samples"),
               len(rec.get("relabelled") or []))
        want = (e["n_participants"], e["n_samples"], e["relabelled"])
        if got != want:
            fail.append(
                "%s ran at (participants, samples, relabelled) = %r, but "
                "treatment %r is defined to produce %r." % (name, got, t, want))
            continue
        cells[(tag, t)] = d

# Everything except the treatment is held fixed across a cell's three runs.
for tag, label, spec, ref in CELLS:
    seen = {k: {} for k in ("seed", "nperm", "spec", "ref", "q")}
    for t, _ in TREATMENTS:
        d = cells.get((tag, t))
        if d is None:
            continue
        for k in seen:
            seen[k].setdefault(str(d.get(k)), []).append(t)
    for k, v in seen.items():
        if len(v) > 1:
            fail.append(
                "cell %s disagrees on %s across treatments: %r. The treatment is "
                "the only thing that may differ." % (tag, k, v))

if fail:
    print("ABORT: the label-sensitivity table was not written.\n",
          file=sys.stderr)
    for f in fail:
        print("  - %s\n" % f, file=sys.stderr)
    raise SystemExit(1)

rows = []
for tag, label, spec, ref in CELLS:
    base = cells[(tag, "geo")]
    for t, tlabel in TREATMENTS:
        d = cells[(tag, t)]
        rec = d["label_treatment"]
        r = {"cell": label, "tag": tag, "treatment": t,
             "treatment_label": tlabel,
             "n_participants": rec["n_participants"],
             "n_samples": rec["n_samples"],
             "n_cases": rec["n_cases"],
             "n_case_participants": rec["n_case_participants"],
             "excluded": rec["excluded"],
             "relabelled": [f["participant"] for f in rec["relabelled"]],
             "seed": d["seed"], "nperm": d["nperm"], "q": d["q"],
             "source_file": "acs_%s_4000_%s.json" % (tag, t)}
        for a in ARMS:
            r[a] = d["arms"][a]["rate"]
            r[a + "_lo"] = d["arms"][a]["lo"]
            r[a + "_hi"] = d["arms"][a]["hi"]
            r[a + "_observed_p"] = d["arms"][a]["observed_p"]
        # The quantity the table exists to show: how far each rate moves when
        # the treatment changes, in percentage points against the primary set.
        for a in ARMS:
            r[a + "_delta_vs_geo"] = round(
                100 * (d["arms"][a]["rate"] - base["arms"][a]["rate"]), 2)
        rows.append(r)

os.makedirs(OUTD, exist_ok=True)
cols = (["cell", "treatment", "treatment_label", "n_participants", "n_samples",
         "n_cases", "n_case_participants", "seed", "nperm", "q"]
        + [c for a in ARMS
           for c in (a, a + "_lo", a + "_hi", a + "_observed_p",
                     a + "_delta_vs_geo")]
        + ["excluded", "relabelled", "source_file"])

tsv = os.path.join(OUTD, "label_sensitivity.tsv")
with open(tsv, "w", encoding="utf-8") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(
            ("|".join(r[c]) if isinstance(r[c], list) else str(r[c]))
            for c in cols) + "\n")

js = os.path.join(OUTD, "label_sensitivity.json")
with open(js, "w", encoding="utf-8") as fh:
    json.dump({"rows": rows, "arms": ARMS, "arm_labels": ARM_LABEL,
               "script": "label_sensitivity.py",
               "note": ("Three ACS cells under three treatments of the four "
                        "conflicted participants. Seed and draw count are held "
                        "fixed across treatments; the treatment is the only "
                        "difference.")},
              fh, indent=1)

print("wrote %s" % tsv)
print("wrote %s" % js)
print()
hdr = ("%-17s %-22s %4s %5s %6s %6s %11s %11s %11s"
       % ("cell", "treatment", "G", "runs", "cases", "prog",
          "run LRT", "run Wald", "part Wald"))
print(hdr)
print("-" * len(hdr))
for r in rows:
    print("%-17s %-22s %4d %5d %6d %6d %10.2f%% %10.2f%% %10.2f%%"
          % (r["cell"], r["treatment_label"], r["n_participants"],
             r["n_samples"], r["n_cases"], r["n_case_participants"],
             100 * r["LRT_run"], 100 * r["W_run_hc0"], 100 * r["W_clu_cr0"]))
