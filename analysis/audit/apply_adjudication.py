#!/usr/bin/env python3
"""Regenerate the supplementary audit table from the ADJUDICATED classes.

`audit_table.py` emits the FIRST PASS: one reader, classified from full text by
cue matching. The adjudicated result is different, and the difference is not
derivable from the text: it came from two blinded second passes and a rereading
of the disagreements, recorded in `review/AUDIT-ADJUDICATION-2026-11-24.md`.

That record ends "the adjudicated classes above are the ones to carry into
supplementary_audit_table.csv, which has NOT yet been updated", and for a while
nobody did, so the distributed table said 29 reanalysing records where the paper
said 30 and still carried the misattributed independence row the paper states it
removed. This script is what carries them over, so that never again depends on
somebody remembering.

The adjudications below are DATA transcribed from that record, with each record's
basis, not a reclassification performed here. Re-running is idempotent: a record
already carrying its adjudicated class is left alone and still stamped.

    python code/analysis/audit/apply_adjudication.py            # writes the table
    python code/analysis/audit/apply_adjudication.py --check    # verify only

The counts the paper depends on are asserted before anything is written, so a
table that disagrees with the manuscript's headline cannot be produced.
"""
import argparse
import collections
import csv
import io
import pathlib
import sys

CARD = pathlib.Path(__file__).resolve().parents[3]
TABLE = CARD / "manuscript" / "supplementary_audit_table.csv"

NOT_STATED = "reanalyses data; analysis unit not stated"
WRONG_UNIT = "asserts a wrong analysis unit"
ONE_SAMPLE = "reduces to one sample per participant"
BY_SUBJECT = "groups by subject (CV or mixed model)"
INDEPENDENT = "states samples treated as independent"
NO_ACC = "accession not in full text"
NO_REUSE = "cites accession, no sample-level reuse"
DUPLICATE = "duplicate: author correction to a record already counted"
FALSE_POS = "false positive: accession-range match, unrelated subject"
ORIGINATING = "originating study"

# The seven first-pass / second-reader disagreements, as adjudicated by rereading.
DISAGREEMENTS = {
    "7248089": (NOT_STATED,
                "adjudicated: the first pass's own recorded passage describes identifying "
                "differentially expressed exon junctions in the RNA-seq data, so its class "
                "contradicted its own quote"),
    "7854984": (NOT_STATED,
                "adjudicated: its own passage downloads raw count tables for ACS and GC6-74 "
                "from GEO"),
    "8189907": (NOT_STATED,
                "adjudicated unchanged: the body lacks the accession but the dataset "
                "annotations are in Supplementary Table 2, which PMC does not serve"),
    "11328481": (NO_ACC,
                 "adjudicated: verified directly, zero occurrences of GSE79362 and zero of "
                 "'tubercul' in the served full text"),
    "7547102": (ONE_SAMPLE,
                "adjudicated: the independence sentence governs the GC6-74 and macaque "
                "time-since-exposure models; for the ACS deposit this paper uses the highest "
                "score per individual, which is one value per person. This empties the "
                "independence class"),
    "13370468": (ONE_SAMPLE,
                 "adjudicated: 'this effectively limited the number of samples for both TB "
                 "progressors and non-progressors to a single transcriptome'"),
    "5689825": (ORIGINATING,
                "adjudicated: Scriba et al. 2017 lists GSE79362 under its own Accession "
                "numbers. It generated these data rather than reanalysing the deposit, so it "
                "leaves the denominator"),
}

# A strict refinement of "not stated": these five assert a unit, and it is wrong.
# Every one was inside the first pass's "not stated", so the headline does not move.
REFINEMENTS = {
    "12101067": (WRONG_UNIT,
                 "refinement of 'not stated': files the deposit's 355 runs under 'Total "
                 "number of patients' and 'Number of patients enrolled', split 110 / 245"),
    "11063471": (WRONG_UNIT,
                 "refinement of 'not stated': labels the counts 'Samples' in Table 1 and "
                 "re-labels the same numbers '168 patients with LTBI, and 109 patients with "
                 "active TB' in the text"),
    "6478271": (WRONG_UNIT,
                "refinement of 'not stated': 'In total these datasets include 3,083 "
                "individuals', of 3,083 transcriptome profiles"),
    "13518882": (WRONG_UNIT,
                 "refinement of 'not stated': figure legend 'n = 76 / n = 99' against its own "
                 "methods' 40 and 104"),
    "7033432": (WRONG_UNIT,
                "refinement of 'not stated': 'Each data point represents the PSV from a "
                "single individual', where progressors contribute several points each"),
}

ADJUDICATED = dict(DISAGREEMENTS)
ADJUDICATED.update(REFINEMENTS)

# What the manuscript's headline asserts. Asserted, not hoped for.
REANALYSING = {NOT_STATED, WRONG_UNIT, ONE_SAMPLE, BY_SUBJECT, INDEPENDENT}
EXPECT = {
    "reanalysing records": 30,
    "not stated or misstated": 24,
    "stating an explicit unit": 6,
    "silent on the unit": 19,
    "asserting a wrong unit": 5,
    "in the independence class": 0,
    "rows in the table": 38,
}


def summarise(rows):
    k = collections.Counter(r["klass"] for r in rows)
    reanal = sum(v for kk, v in k.items() if kk in REANALYSING)
    return {
        "reanalysing records": reanal,
        "not stated or misstated": k[NOT_STATED] + k[WRONG_UNIT],
        "stating an explicit unit": k[ONE_SAMPLE] + k[BY_SUBJECT],
        "silent on the unit": k[NOT_STATED],
        "asserting a wrong unit": k[WRONG_UNIT],
        "in the independence class": k[INDEPENDENT],
        "rows in the table": len(rows),
    }, k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="verify the table on disk and write nothing")
    args = ap.parse_args()

    with io.open(TABLE, encoding="utf-8-sig", newline="") as fh:
        rdr = csv.DictReader(fh)
        rows = list(rdr)
        fields = list(rdr.fieldnames)

    before, _ = summarise(rows)

    if not args.check:
        if "adjudication" not in fields:
            fields.append("adjudication")
        seen = set()
        for r in rows:
            pmc = r["pmc"].strip()
            if pmc in ADJUDICATED:
                klass, basis = ADJUDICATED[pmc]
                r["klass"] = klass
                r["adjudication"] = basis
                seen.add(pmc)
            else:
                r.setdefault("adjudication", "")
                if not r["adjudication"]:
                    r["adjudication"] = "first pass unchanged; not among the disagreements"
        unseen = set(ADJUDICATED) - seen
        if unseen:
            sys.exit("ABORT: adjudicated records absent from the table: %s"
                     % sorted(unseen))

    after, classes = summarise(rows)

    print("%-28s %6s %6s %6s" % ("quantity", "before", "after", "expect"))
    bad = []
    for key, want in EXPECT.items():
        got = after[key]
        flag = "" if got == want else "   <-- MISMATCH"
        if got != want:
            bad.append((key, got, want))
        print("%-28s %6d %6d %6d%s" % (key, before[key], got, want, flag))

    print("\nclass counts in the %s table:" % ("current" if args.check else "regenerated"))
    for kk, v in sorted(classes.items(), key=lambda x: (-x[1], x[0])):
        print("  %3d  %s" % (v, kk))

    if bad:
        sys.exit("\nABORT: %d quantity/quantities disagree with the manuscript headline; "
                 "nothing written." % len(bad))

    if args.check:
        print("\nCHECK ONLY: table on disk agrees with the manuscript headline.")
        return

    with io.open(TABLE, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print("\nwrote %s" % TABLE)
    print("re-run with --check to verify, and re-stage the bundle with "
          "submission/bundle/make_manifest.py")


if __name__ == "__main__":
    main()
