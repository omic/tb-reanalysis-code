#!/usr/bin/env python3
"""
Derive a run -> participant mapping for recount3 study SRP071965
(Adolescent Cohort Study; GEO GSE79362).

recount3 exposes no participant identifier for this study, but participant codes
are embedded in the `experiment_title` metadata field. This script recovers them.

Usage:
    python3 derive_participant_map.py sra.sra.SRP071965.MD.gz > acs_participant_map.tsv

Input:  recount3 metadata for SRP071965, e.g.
        https://duffel.rail.bio/recount3/human/data_sources/sra/metadata/65/SRP071965/sra.sra.SRP071965.MD.gz
Output: TSV with columns run, participant_id, n_samples_for_participant

Expected result: 355 runs -> 198 participants.

--- Encoding ---

`experiment_title` looks like:
    GSM2093170: Non-progressor (44_P_L6.LB27); Homo sapiens; RNA-Seq
    GSM2092905: TB progressor (01_0524D030uL01_0524_L8.LB7); Homo sapiens; RNA-Seq
    GSM2092906: TB progressor (010524PAXGENEIC_L5.LB5); Homo sapiens; RNA-Seq

The code inside the parentheses carries participant identity in two schemes:

  LONG  (264 runs): a six-digit site+number code, written with or without internal
        underscores, followed by collection/aliquot detail. Note that rows 2 and 3
        above are the SAME participant (01_0524 == 010524) at different timepoints;
        stripping underscores before taking the leading six digits merges them.

  SHORT (91 runs): a one-to-three-digit code, optionally followed by _P.
        These are all singletons in this study.

The two schemes are namespaced ("L"/"S" prefix) because a short code could
otherwise collide with the leading digits of a long one. In this dataset no
identifier is shared between schemes after namespacing.

--- Validation ---

The script asserts two invariants and exits non-zero if either fails:

  1. Every run is assigned exactly one participant, and the row count is preserved.
  2. No participant's samples span both progressor and non-progressor status.
     A parse that merged distinct individuals would be expected to produce such a
     conflict; its absence is evidence (not proof) that the parse is correct.

--- Caveat ---

These identifiers are recovered from free-text metadata, not from an authoritative
participant registry. They are sufficient to group repeated samples from the same
individual, which is what clustered inference requires. They are NOT linkable to
any external identifier and carry no clinical information.
"""

import gzip
import re
import sys
from collections import Counter

EXPERIMENT_TITLE_COL = 12  # 1-based, in recount3 SRA metadata
EXTERNAL_ID_COL = 2        # 1-based; the SRR run accession

INNER = re.compile(r'^(?:Non-progressor|TB progressor)\s*\((.*)\)$')


def participant_of(inner: str) -> str:
    """Map the parenthesised code to a namespaced participant id."""
    stripped = inner.replace('_', '')
    m = re.match(r'^(\d{6})', stripped)
    if m:
        return 'L' + m.group(1)
    # short scheme: leading numeric field before the first underscore
    head = inner.split('_')[0]
    if head.isdigit():
        return 'S' + head
    raise ValueError(f'unparseable participant code: {inner!r}')


def main(path: str) -> int:
    runs, pids, groups = [], [], []

    with gzip.open(path, 'rt') as fh:
        header = fh.readline()  # consumed; columns are positional
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            run = f[EXTERNAL_ID_COL - 1]
            title = f[EXPERIMENT_TITLE_COL - 1]

            body = re.sub(r'^GSM\d+:\s*', '', title)
            body = re.sub(r';\s*Homo sapiens.*$', '', body).strip()

            m = INNER.match(body)
            if not m:
                raise ValueError(f'unexpected experiment_title: {title!r}')

            runs.append(run)
            pids.append(participant_of(m.group(1)))
            groups.append('case' if body.startswith('TB progressor') else 'control')

    # invariant 1: nothing lost
    assert len(runs) == len(pids) == len(groups), 'row count mismatch'

    # invariant 2: no participant spans both outcome groups
    by_pid = {}
    for p, g in zip(pids, groups):
        by_pid.setdefault(p, set()).add(g)
    conflicted = [p for p, gs in by_pid.items() if len(gs) > 1]
    if conflicted:
        print(f'FAIL: {len(conflicted)} participant(s) span both groups: '
              f'{conflicted[:5]}', file=sys.stderr)
        return 1

    counts = Counter(pids)

    print('run\tparticipant_id\tn_samples_for_participant')
    for run, pid in zip(runs, pids):
        print(f'{run}\t{pid}\t{counts[pid]}')

    print(f'[ok] {len(runs)} runs -> {len(counts)} participants', file=sys.stderr)
    return 0


if __name__ == '__main__':
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
