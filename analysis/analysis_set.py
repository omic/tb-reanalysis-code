"""The analysis set, in one place.

The participant mapping resolves the 355 ACS runs to 144 participants. Four of
those carry an outcome label that something else contradicts, and they fall into
two classes that need different handling:

  GEO-INTERNAL (2: `07_0407`, `09_0529`). Their own samples carry both a case and
      a control label WITHIN GEO. No label can be chosen without preferring one
      of the deposit's own statements over the other, so both participants are
      EXCLUDED. That exclusion is what makes the manuscript's primary analysis
      set **142 participants and 351 samples**.

  GEO AGAINST THE APPENDIX (2: `07_0561`, `09_0569`). GEO labels them control,
      consistently across their samples. The original study's Supplementary
      Appendix 2 lists both as progressors, in its roster and in its
      time-to-diagnosis table. They are RETAINED, with GEO's label, because the
      deposit is this paper's subject: the analysis has to be the one a reader of
      the deposit would run. They are reported rather than silently kept, and the
      sensitivity of every headline result to both treatments is tabulated in the
      Supplementary Material.

Before 2026-11-19 the exclusion was not expressed anywhere in the code. It
happened, when it happened at all, because a proportions file held 351 of the 355
runs, so whether a script ran at 142 or at 144 depended on which derived table it
loaded. Section 2 of the manuscript was reporting rejection rates from scripts at
144 next to a table labelled 142. This module exists so the set is a decision a
reader can see and a later run cannot drift from.

Before 2026-11-27 the SECOND class was invisible, and that was a defect of the
same shape as the one this paper is about. `conflicted()` grouped by participant
and counted distinct GEO labels, which detects disagreement within GEO and is
structurally incapable of detecting disagreement between GEO and the appendix. It
reported two conflicts and the manuscript said "two"; there are four. This
docstring also described the two it did find as conflicting "between GEO and the
study's supplementary appendix", which is not their mechanism. The comparison now
runs against `appendix_labels.tsv`, written by `analysis/appendix_labels.py` from
the appendix itself, and every conflict is derived from committed files rather
than named by hand.

    import analysis_set
    r = analysis_set.apply(r, "participant_id", BASE)

Set `TB_ANALYSIS_SET=144` to keep the excluded pair, which is only useful for
showing what the exclusion changes. The default is the manuscript's primary set.
"""
import os as _os
import sys as _sys

import pandas as pd

_CACHE = {}
_ANNOUNCED = set()


def _announce(base, c):
    """Say what the appendix comparison found, once per process, on stderr.

    It goes to stderr and ignores `quiet` on purpose. `quiet=True` exists so a
    caller in a loop does not print the exclusion line hundreds of times, but a
    retained conflict that prints nowhere is the same invisibility this module
    was changed to remove. stderr keeps it out of any stdout a caller parses.
    """
    if base in _ANNOUNCED:
        return
    _ANNOUNCED.add(base)
    if c["appendix_source"] is None:
        print("[analysis set] appendix comparison %s" % c["appendix_status"],
              file=_sys.stderr)
    elif c["geo_vs_appendix"]:
        print("[analysis set] %d participant(s) retained with GEO's label and "
              "contradicted by the appendix: %s. Reported in the manuscript, not "
              "excluded; the deposit is the subject."
              % (len(c["geo_vs_appendix"]), c["geo_vs_appendix"]),
              file=_sys.stderr)


def label_conflicts(base):
    """Every participant whose outcome label something contradicts, classified.

    Returns a dict with:
      geo_internal     participants carrying both labels within GEO -> excluded
      geo_vs_appendix  GEO self-consistent but contradicting the appendix ->
                       retained with GEO's label, and reported
      appendix_source  the file the appendix arm was read from, or None
      appendix_status  why that arm did or did not run, in words

    The appendix arm fails OPEN: without `appendix_labels.tsv` the GEO-internal
    class is still returned and `appendix_status` says the comparison was not
    performed. It never fails silently, because a comparison that quietly does
    not happen is exactly how the second class stayed invisible.
    """
    if base in _CACHE:
        return _CACHE[base]
    path = _find_map(base)
    if path is None:
        raise SystemExit(
            "ABORT: participant_map_zak144.tsv not found. The analysis set cannot be "
            "determined without it, and guessing it is how a run at 144 participants "
            "ends up reported as a run at 142. It ships at data/ in the published "
            "deposit and at review/ in the research card, and _find_map looks in "
            "both; copy it into $TB_DATA_DIR if you have moved the data elsewhere."
        )
    z = pd.read_csv(path, sep="\t")
    z["y"] = z["group"].str.contains("case").astype(int)

    per = z.groupby("participant_id")["y"]
    nuniq = per.nunique()
    internal = sorted(str(p) for p in nuniq[nuniq > 1].index)

    out = {"geo_internal": internal, "geo_vs_appendix": [],
           "appendix_source": None, "appendix_status": None}

    app_path = _find_appendix(base)
    if app_path is None:
        out["appendix_status"] = (
            "NOT PERFORMED: appendix_labels.tsv was not found beside the "
            "participant map, so only GEO-internal conflicts are reported. That "
            "check cannot see a participant whose GEO labels agree with each "
            "other and disagree with the appendix. Run "
            "analysis/appendix_labels.py to write it.")
    else:
        a = pd.read_csv(app_path, sep="\t", comment="#")
        app = dict(zip(a["participant_id"].astype(str),
                       a["appendix_progressor"].astype(int)))
        geo = {str(p): int(v) for p, v in per.max().items()}
        absent = sorted(p for p in geo if p not in app)
        out["geo_vs_appendix"] = sorted(
            p for p, gy in geo.items()
            if p not in internal and p in app and gy != app[p])
        out["appendix_source"] = app_path
        out["appendix_status"] = (
            "performed against %d appendix rows%s"
            % (len(app),
               "" if not absent else
               "; %d mapped participants absent from it: %r"
               % (len(absent), absent[:6])))
    _CACHE[base] = out
    return out


def conflicted(base):
    """The participants EXCLUDED from the analysis set.

    This is the GEO-internal class only, and deliberately so: a participant whose
    label only the appendix contradicts is retained with GEO's label, because the
    deposit is what this paper is about. Call `label_conflicts()` for the full
    picture, which is what the manuscript reports.
    """
    return label_conflicts(base)["geo_internal"]


def _find_map(base):
    here = _os.path.dirname(_os.path.abspath(__file__))
    for p in (_os.path.join(base, "participant_map_zak144.tsv"),
              _os.path.join(here, "participant_map_zak144.tsv"),
              # the published deposit ships it here
              _os.path.join(here, "..", "data", "participant_map_zak144.tsv"),
              # the research repo keeps it here
              _os.path.join(here, "..", "..", "review", "participant_map_zak144.tsv")):
        if _os.path.exists(p):
            return p
    return None


def _find_appendix(base):
    """The appendix's own labels, looked for beside the map in both layouts."""
    here = _os.path.dirname(_os.path.abspath(__file__))
    for p in (_os.path.join(base, "appendix_labels.tsv"),
              _os.path.join(here, "appendix_labels.tsv"),
              _os.path.join(here, "..", "data", "appendix_labels.tsv"),
              _os.path.join(here, "..", "..", "review", "appendix_labels.tsv")):
        if _os.path.exists(p):
            return p
    return None


def apply(df, col, base, quiet=False):
    """Drop the GEO-internal label conflicts, unless TB_ANALYSIS_SET=144.

    The retained appendix conflicts are printed, not dropped. A run that keeps
    them says so on its own output rather than leaving it to the reader to know.
    """
    c = label_conflicts(base)
    _announce(base, c)
    if _os.environ.get("TB_ANALYSIS_SET", "142") == "144":
        if not quiet:
            print(f"[analysis set] TB_ANALYSIS_SET=144: keeping all "
                  f"{df[col].nunique()} participants, {len(df)} samples")
        return df.reset_index(drop=True)
    bad = c["geo_internal"]
    out = df[~df[col].astype(str).isin(bad)].reset_index(drop=True)
    if not quiet:
        print(f"[analysis set] excluded {len(bad)} label-conflicted participants "
              f"{bad}: {df[col].nunique()} -> {out[col].nunique()} participants, "
              f"{len(df)} -> {len(out)} samples")
    return out
