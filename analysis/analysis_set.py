"""The analysis set, in one place.

The participant mapping resolves the 355 ACS runs to 144 participants. Two of
those, `07_0407` and `09_0529`, carry both a case and a control label between GEO
and the study's supplementary appendix. The manuscript excludes them, which is
what makes its primary analysis set **142 participants and 351 samples**.

Before 2026-11-19 that exclusion was not expressed anywhere in the code. It
happened, when it happened at all, because a proportions file held 351 of the 355
runs, so whether a script ran at 142 or at 144 depended on which derived table it
loaded. Section 2 of the manuscript was reporting rejection rates from scripts at
144 next to a table labelled 142. This module exists so the set is a decision a
reader can see and a later run cannot drift from.

The two participants are derived from the committed map, never named by hand, so
the set follows the data rather than a literal in a script.

    import analysis_set
    r = analysis_set.apply(r, "participant_id", BASE)

Set `TB_ANALYSIS_SET=144` to keep them, which is only useful for showing what the
exclusion changes. The default is the manuscript's primary set.
"""
import os as _os

import pandas as pd

_CACHE = {}


def conflicted(base):
    """Participants carrying both a case and a control label."""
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
    n = z.groupby("participant_id")["y"].nunique()
    out = sorted(n[n > 1].index)
    _CACHE[base] = out
    return out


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


def apply(df, col, base, quiet=False):
    """Drop the label-conflicted participants, unless TB_ANALYSIS_SET=144."""
    if _os.environ.get("TB_ANALYSIS_SET", "142") == "144":
        if not quiet:
            print(f"[analysis set] TB_ANALYSIS_SET=144: keeping all "
                  f"{df[col].nunique()} participants, {len(df)} samples")
        return df.reset_index(drop=True)
    bad = conflicted(base)
    out = df[~df[col].isin(bad)].reset_index(drop=True)
    if not quiet:
        print(f"[analysis set] excluded {len(bad)} label-conflicted participants "
              f"{bad}: {df[col].nunique()} -> {out[col].nunique()} participants, "
              f"{len(df)} -> {len(out)} samples")
    return out
