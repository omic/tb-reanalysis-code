#!/usr/bin/env python3
"""Derive each ACS participant's progressor status AS THE APPENDIX STATES IT.

Why this exists. The deposit's own outcome label (GEO `group`, carried into
`participant_map_zak144.tsv`) and the original study's Supplementary Appendix 2
do not agree about four participants. Two of them disagree with GEO *internally*,
carrying both a case and a control label across their own samples, and those two
are excluded from the analysis set. The other two do not: their GEO labels agree
with each other and disagree with the appendix, so a check that compares GEO
against itself cannot see them. That is the check `analysis_set.conflicted()`
used to perform, and the blind spot was the subject matter of this paper.

Closing it needs the appendix's own answer per participant, which is what this
script writes. It runs once, against the published appendix; the analysis then
reads the TSV and needs no spreadsheet reader.

TWO INDEPENDENT DERIVATIONS, AND WHY BOTH.

  A. Membership of `SupTab1_ACS_Progressors`, the appendix's roster of ACS
     progressors, which lists 46 participants.
  B. Carrying at least one numeric `PP time to diagnosis` in
     `SupTab6_RNASeqMetadata`. A non-progressor has no diagnosis date and the
     cell reads `---`.

The script asserts A and B agree on every mapped participant and aborts if they
do not. They are different columns of different tables, so agreement is evidence
the reading is right rather than a restatement of one assumption. Both currently
give the same 40 of the 144 mapped participants.

Participant identifiers are spelled `04-0718` in SupTab1 and `04_0718` in
SupTab6 and the map, and SupTab1 carries footnote markers on some rows, so both
are normalised before comparison. The normalisation strips only trailing
non-alphanumeric characters: an earlier version used `rstrip` with a character
set and ate trailing digits, turning `01_0782` into `01_078`.

Usage:
    TB_DATA_DIR=<dir with zak_mmc2.xlsx> python -I appendix_labels.py
    # writes $TB_DATA_DIR/appendix_labels.tsv

The appendix workbook is not redistributable. `analysis/README.md` gives the
curl command that fetches it from the publisher.
"""
import os as _os
import re
import sys

import pandas as pd

B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
XL = f"{B}/zak_mmc2.xlsx"
MAP = f"{B}/participant_map_zak144.tsv"
OUT = f"{B}/appendix_labels.tsv"

# SupTab1 lists ACS progressors; SupTab6 carries one row per sequencing run.
SHEET_ROSTER = "SupTab1_ACS_Progressors"
SHEET_RUNS = "SupTab6_RNASeqMetadata"
COL_ROSTER_ID = 2          # "Progressor Participant ID"
COL_RUN_SUBJECT = 0        # "Subject"
COL_RUN_PP_TTD = 3         # "PP time to diagnosis"
HEADER_ROWS = 3            # SupTab6's header occupies rows 1-3


def norm(v):
    """`04-0718` and `09_0644#` both become the map's spelling."""
    return re.sub(r"[^0-9A-Za-z_]+$", "", str(v).strip().replace("-", "_"))


def is_number(v):
    if v is None:
        return False
    if isinstance(v, (int, float)):
        return True
    try:
        float(str(v).strip())
        return True
    except ValueError:
        return False


def main():
    try:
        import openpyxl
    except ImportError:
        sys.exit("ABORT: openpyxl is required to read the appendix workbook. "
                 "pip install openpyxl")
    if not _os.path.exists(XL):
        sys.exit("ABORT: %s not found. The appendix workbook is not "
                 "redistributable; analysis/README.md gives the curl command "
                 "that fetches it from the publisher." % XL)
    if not _os.path.exists(MAP):
        sys.exit("ABORT: %s not found. It defines which participants exist, so "
                 "the comparison has no universe without it." % MAP)

    wb = openpyxl.load_workbook(XL, data_only=True, read_only=True)

    # --- derivation A: the roster ---
    roster = set()
    for row in wb[SHEET_ROSTER].iter_rows(values_only=True):
        v = row[COL_ROSTER_ID]
        if v is None:
            continue
        s = str(v).strip()
        # participant ids start with a digit and carry a site separator; the
        # sheet's title and section labels do not
        if s and s[0].isdigit() and ("-" in s or "_" in s):
            roster.add(norm(s))

    # --- derivation B: a numeric per-protocol time to diagnosis ---
    rows = [r for r in wb[SHEET_RUNS].iter_rows(values_only=True)]
    body = [r for r in rows[HEADER_ROWS:] if r[COL_RUN_SUBJECT] not in (None, "")]
    pp_counts = {}
    for r in body:
        p = norm(r[COL_RUN_SUBJECT])
        pp_counts[p] = pp_counts.get(p, 0) + (1 if is_number(r[COL_RUN_PP_TTD]) else 0)
    with_ttd = {p for p, n in pp_counts.items() if n > 0}

    mapped = sorted(set(pd.read_csv(MAP, sep="\t")["participant_id"].astype(str)))
    A = roster & set(mapped)
    B_ = with_ttd & set(mapped)

    print("appendix roster (SupTab1)                 : %d participants" % len(roster))
    print("SupTab6 sample rows                       : %d" % len(body))
    print("mapped participants (the universe)        : %d" % len(mapped))
    print("A. in the roster, and mapped              : %d" % len(A))
    print("B. >=1 numeric PP time to diagnosis       : %d" % len(B_))
    if A != B_:
        print("  in A not B: %r" % sorted(A - B_))
        print("  in B not A: %r" % sorted(B_ - A))
        sys.exit("ABORT: the appendix's two statements of progressor status "
                 "disagree. One of them is being read wrongly, and guessing "
                 "which is how an unattributable number enters a paper.")
    print("A == B                                    : yes, %d progressors" % len(A))
    not_sequenced = sorted(roster - set(mapped))
    print("roster entries with no sequencing run     : %d %r"
          % (len(not_sequenced), not_sequenced))

    out = pd.DataFrame({
        "participant_id": mapped,
        "appendix_progressor": [1 if p in A else 0 for p in mapped],
        "pp_ttd_numeric_samples": [pp_counts.get(p, 0) for p in mapped],
    })
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        fh.write("# Progressor status per ACS participant, AS THE ORIGINAL STUDY'S\n")
        fh.write("# Supplementary Appendix 2 states it. Not the deposit's label.\n")
        fh.write("# Written by analysis/appendix_labels.py from zak_mmc2.xlsx.\n")
        fh.write("# appendix_progressor:    1 if the participant is in "
                 "SupTab1_ACS_Progressors.\n")
        fh.write("# pp_ttd_numeric_samples: how many of that participant's rows in\n")
        fh.write("#                         SupTab6 carry a numeric `PP time to\n")
        fh.write("#                         diagnosis`. Zero for a non-progressor,\n")
        fh.write("#                         which has no diagnosis date.\n")
        fh.write("# The two agree on every row by assertion, so either can be read.\n")
        fh.write("# Roster entries with no sequencing run, and so absent here: %s\n"
                 % (", ".join(not_sequenced) or "none"))
        out.to_csv(fh, sep="\t", index=False)
    print("\nwrote %s  (%d rows, %d progressors)"
          % (OUT, len(out), int(out.appendix_progressor.sum())))


if __name__ == "__main__":
    main()
