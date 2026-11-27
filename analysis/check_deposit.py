#!/usr/bin/env python3
"""Checks a reader can run on this deposit, that FAIL rather than reassure.

Three times in one day a step here reported success while doing nothing: a PDF
built with no embedded fonts and a zero exit status, an audit table whose
coverage checker matched everything because its glob degenerated, and
`full_boot.py` printing `FAILED: No module named 'analysis_set'` for every ACS
cell and exiting 0. That last one is this deposit refusing to run its own
analysis, which is one level up from what the paper is about. So the class needs
something that can fail, and a reader needs to be able to run it.

    python -I check_deposit.py              # every check
    python -I check_deposit.py --fast       # skip the subprocess runs
    python -I check_deposit.py --only imports

Exits non-zero if any check fails, so it works as a gate.

CHECK 1, ISOLATED IMPORTS. `analysis/README.md` tells a reader to run these
scripts with `python -I`, which omits the script's own directory from `sys.path`,
so `import analysis_set` fails unless the script repairs the path itself. Four
scripts had no repair at all and three repaired it with `TB_DATA_DIR`, which
finds a sibling only because a copy of the module happens to sit in the data
tree; in a fresh checkout, where that directory holds downloaded data and no
code, those break too.

The check is static AND dynamic, because neither alone is enough. The static half
parses each file and requires a module-level insertion of the script's own
directory before any sibling import, which is complete and cannot be fooled by a
script that exits before reaching an import inside a function. The dynamic half
runs each script under `python -I` and fails on a sibling `ModuleNotFoundError`,
which catches a repair that is present but placed too late. A previous sweep of
this was a grep for one spelling of the repair, and it reported a correctly
guarded script as unguarded and missed four broken ones, so the static half here
matches by meaning: any `sys.path` insertion whose argument mentions `__file__`.

The dynamic half points `TB_DATA_DIR` at an empty directory and runs from a
temporary working directory, so a script that does reach its data reads fails
fast and writes nothing anywhere that matters. A script that fails on missing
data before reaching an import inside a function is reported as `not exercised`
rather than as a pass, because a check that quietly covers less than it claims is
the failure mode this file exists for.

CHECK 2, THE OUTCOME LABEL IN EVERY COPY. The ACS progressor label is carried in
up to three input files, and different specifications read different ones:
`risk6_acs.tsv`'s `y` for the signature specifications, the GEO `group` in
`acs_recount/acs_samplesheet.tsv` for the surrogate specification, and the `group`
in `participant_map_zak144.tsv` for the analysis set. They agree today. They were
not checked, and a label change that reached only one of them produced a result
bit-identical to the unchanged one, which was nearly reported as "this cell is
unaffected" when in fact the change had not arrived. Whichever copies are present
must agree run for run, and the check says how many it compared, because in a
fresh checkout only one of the three exists until the pipeline has been run.
"""
import argparse
import ast
import io
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.environ.get("TB_DATA_DIR", HERE)
RUN_TIMEOUT = 25


# --------------------------------------------------------------------------
# check 1: isolated imports
# --------------------------------------------------------------------------

def _siblings():
    return {f[:-3] for f in os.listdir(HERE) if f.endswith(".py")}


def _repairs_own_dir(node):
    """Is this statement a sys.path insertion naming the script's own file?

    Matched by meaning rather than by one spelling: any attribute call ending in
    `.path.insert` or `.path.append` whose arguments mention `__file__`. That
    covers `sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))` and
    the `_pathfix_s.path.insert(...)` form used elsewhere in this directory.
    """
    for n in ast.walk(node):
        if not isinstance(n, ast.Call):
            continue
        f = n.func
        if not (isinstance(f, ast.Attribute) and f.attr in ("insert", "append")):
            continue
        if not (isinstance(f.value, ast.Attribute) and f.value.attr == "path"):
            continue
        if any(isinstance(x, ast.Name) and x.id == "__file__"
               for a in n.args for x in ast.walk(a)):
            return True
    return False


def _static(path, sibs):
    """(sibling modules imported, first import line, repair line or None)."""
    src = io.open(path, encoding="utf-8", errors="replace").read()
    try:
        tree = ast.parse(src)
    except SyntaxError as e:
        return None, None, None, "SyntaxError: %s" % e
    found, first, repair = set(), None, None
    toplevel = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = ([a.name.split(".")[0] for a in node.names]
                     if isinstance(node, ast.Import)
                     else [(node.module or "").split(".")[0]])
            for nm in names:
                if nm in sibs and nm != os.path.basename(path)[:-3]:
                    found.add(nm)
                    if first is None or node.lineno < first:
                        first = node.lineno
    # which sibling imports run at import time, and which only when a function
    # is called: a data-less subprocess run reaches the first but not the second
    for node in tree.body:
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = ([a.name.split(".")[0] for a in node.names]
                     if isinstance(node, ast.Import)
                     else [(node.module or "").split(".")[0]])
            toplevel.update(n for n in names if n in sibs)
        if _repairs_own_dir(node) and repair is None:
            repair = node.lineno
    return sorted(found), first, repair, None, sorted(found) and not (
        set(found) & toplevel)


def check_imports(fast, deep):
    sibs = _siblings()
    rows = []
    for f in sorted(os.listdir(HERE)):
        if not f.endswith(".py") or f == os.path.basename(__file__):
            continue
        found, first, repair, err, lazy = _static(os.path.join(HERE, f), sibs)
        if err:
            rows.append(dict(f=f, found=[], verdict="PARSE", detail=err,
                             lazy=False, ran=None))
            continue
        if not found:
            continue
        if repair is None:
            verdict, detail = "FAIL", "no sys.path repair naming __file__"
        elif first is not None and repair > first:
            verdict, detail = ("FAIL", "repair at line %d is AFTER the sibling "
                               "import at line %d" % (repair, first))
        else:
            verdict, detail = "ok", "repair line %d" % repair
        rows.append(dict(f=f, found=found, verdict=verdict, detail=detail,
                         lazy=bool(lazy), ran=None))

    if not fast:
        # An empty TB_DATA_DIR and a temporary working directory, so a script
        # that does reach its data reads fails at once and writes nothing that
        # matters. --deep uses the real TB_DATA_DIR instead, which is what it
        # takes to reach a sibling import that sits inside a function, at the
        # cost of letting the script do real work for up to RUN_TIMEOUT.
        cwd = tempfile.mkdtemp(prefix="tbcheck_cwd_")
        shallow = dict(os.environ, TB_DATA_DIR=tempfile.mkdtemp(prefix="tbcheck_data_"))
        real = dict(os.environ, TB_DATA_DIR=B)
        for r in rows:
            if r["verdict"] == "PARSE":
                continue
            env = real if (deep and r["lazy"]) else shallow
            timed_out = False
            try:
                p = subprocess.run([sys.executable, "-I", os.path.join(HERE, r["f"])],
                                   capture_output=True, text=True, cwd=cwd,
                                   env=env, timeout=RUN_TIMEOUT)
                err = (p.stderr or "") + (p.stdout or "")
            except subprocess.TimeoutExpired as e:
                # Keep what it printed before the timeout. Discarding it threw
                # away the one line that matters: full_boot.py catches the
                # ImportError per cell and PRINTS it, so the evidence is in the
                # output of a run that never finishes.
                timed_out = True
                err = "".join(
                    s.decode("utf-8", "replace") if isinstance(s, bytes) else (s or "")
                    for s in (e.stderr, e.stdout))
            hit = [m for m in r["found"] if "No module named '%s'" % m in err]
            if hit:
                r["verdict"] = "FAIL"
                r["detail"] += "; RAN and could not import %s" % hit
            r["ran"] = "deep" if env is real else "shallow"
            r["timed_out"] = timed_out
            r["saw_output"] = bool(err.strip())

    print("CHECK 1: isolated imports (python -I)")
    print("  %-32s %-6s %-9s %s" % ("script", "status", "exercised", "siblings / detail"))
    bad = 0
    unexercised = 0
    for r in rows:
        if r["verdict"] != "ok":
            bad += 1
        if r["ran"] is None:
            ex = "static"
        elif r["lazy"] and r["ran"] != "deep":
            ex = "NO"
            unexercised += 1
        else:
            ex = "yes"
        print("  %-32s %-6s %-9s %s -- %s"
              % (r["f"], r["verdict"], ex, ",".join(r["found"]) or "-", r["detail"]))
    print("  %d scripts import a sibling; %d failed" % (len(rows), bad))
    if unexercised:
        print("  %d import a sibling only inside a function, so the data-less run\n"
              "  exits before reaching it. Those rest on the static check alone;\n"
              "  pass --deep to run them against TB_DATA_DIR and reach the import."
              % unexercised)
    return bad == 0


# --------------------------------------------------------------------------
# check 2: the outcome label in every copy
# --------------------------------------------------------------------------

def check_labels():
    import pandas as pd
    print("CHECK 2: every copy of the ACS outcome label agrees")
    copies = {}

    p = os.path.join(B, "risk6_acs.tsv")
    if os.path.exists(p):
        d = pd.read_csv(p, sep="\t")
        copies["risk6_acs.tsv:y"] = dict(zip(d.run, d.y.astype(int)))

    p = os.path.join(B, "acs_recount", "acs_samplesheet.tsv")
    if os.path.exists(p):
        d = pd.read_csv(p, sep="\t")
        copies["acs_samplesheet.tsv:group"] = dict(
            zip(d.run, d.group.str.contains("case").astype(int)))

    for p in (os.path.join(B, "participant_map_zak144.tsv"),
              os.path.join(HERE, "..", "data", "participant_map_zak144.tsv"),
              os.path.join(HERE, "..", "..", "review", "participant_map_zak144.tsv")):
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t")
            key = "gsm" if "gsm" in d.columns else d.columns[0]
            copies["participant_map_zak144.tsv:group"] = dict(
                zip(d[key], d.group.str.contains("case").astype(int)))
            break

    for name, m in copies.items():
        print("  found %-34s %d rows, %d cases"
              % (name, len(m), sum(m.values())))
    if len(copies) < 2:
        print("  only %d copy present, so there is nothing to compare. In a fresh\n"
              "  checkout the derived inputs do not exist until the pipeline has\n"
              "  been run; this is reported, not passed over in silence."
              % len(copies))
        return True

    # the participant map is keyed by GSM and the others by SRR, so it is
    # compared on its case COUNT rather than row by row
    keyed = {k: v for k, v in copies.items() if "participant_map" not in k}
    names = sorted(keyed)
    bad = 0
    for i in range(len(names) - 1):
        a, b = keyed[names[i]], keyed[names[i + 1]]
        shared = set(a) & set(b)
        diff = sorted(r for r in shared if a[r] != b[r])
        print("  %s vs %s: %d shared runs, %d disagree"
              % (names[i], names[i + 1], len(shared), len(diff)))
        if diff:
            bad += len(diff)
            print("    %r" % diff[:10])
    counts = {k: sum(v.values()) for k, v in copies.items()}
    if len(set(counts.values())) > 1:
        bad += 1
        print("  CASE COUNTS DISAGREE: %r" % counts)
    else:
        print("  all %d copies report %d cases"
              % (len(copies), list(counts.values())[0]))
    print("  %s" % ("ok" if bad == 0 else "FAIL: %d disagreements" % bad))
    return bad == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true",
                    help="static checks only, no subprocess runs")
    ap.add_argument("--deep", action="store_true",
                    help="run scripts whose sibling import is inside a function "
                         "against the real TB_DATA_DIR, so the import is reached")
    ap.add_argument("--only", choices=["imports", "labels"])
    a = ap.parse_args()
    print("check_deposit.py   analysis dir: %s\n   TB_DATA_DIR: %s\n" % (HERE, B))
    results = {}
    if a.only in (None, "imports"):
        results["imports"] = check_imports(a.fast, a.deep)
        print()
    if a.only in (None, "labels"):
        results["labels"] = check_labels()
        print()
    print("RESULT: %s" % ("  ".join("%s=%s" % (k, "PASS" if v else "FAIL")
                                    for k, v in results.items())))
    sys.exit(0 if all(results.values()) else 1)


if __name__ == "__main__":
    main()
