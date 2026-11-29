#!/usr/bin/env python3
"""Guard every number in a manuscript across a writing pass.

AGENTS.md requires that a writing pass changes no number, and that the paper's
reproduction is rerun around it. This card has no `headline_numbers.py`, unlike
rna-posevalid and zinc-apo, and its analysis cannot run in this harness: it needs the
recount3 count matrices and the non-redistributable LM22 signature. So the substitute
is an exact numeric-token comparison against a git revision.

    python code/analysis/numeric_guard.py manuscript/pseudoreplication-unstated-analysis-units.md
    python code/analysis/numeric_guard.py manuscript/pseudoreplication-unstated-analysis-units.md --baseline HEAD~1
    python code/analysis/numeric_guard.py manuscript/pseudoreplication-unstated-analysis-units.md manuscript/SUPPLEMENTARY-PartII.md

Exit status is 0 when every numeric token survives with the same multiplicity, 1 when
any was added, removed or changed. A changed count is as much a finding as a changed
value: deleting one of two mentions of a number is still a number moving.

This is a text guard, not a reproduction. It cannot tell you that a number is right,
only that the writing pass left it alone.
"""
from __future__ import annotations

import argparse
import collections
import pathlib
import re
import subprocess
import sys

# A numeric token: an optional sign, digits, optional decimals, optional exponent,
# optionally followed by a percent sign. Captures 0.785, -0.0146, 1.4e-05, 39.4%.
#
# The leading lookbehind drops digits that are part of a NAME rather than a
# measurement: recount3, LM22, TIL10, RISK6geo, CR0, GSE79362, SRP071965, GENCODE v26.
# Without it, a sentence that merely mentions a tool registers as a changed number.
#
# [FIXED 2026-11-29.] It used to be (?<![A-Za-z]), which inspects ONE character and
# so only blocked a name's FIRST digit. The regex engine then restarted inside the
# number: TIL10 yielded 0, LM22 yielded 2, GSE79362 yielded 9362 and GENCODE v26
# yielded 6, so four of the eight names this comment lists as excluded were not
# excluded at all, and the comment had been wrong since the file was written. The
# effect is noise in both directions, a name registering as a number and a name's
# value being reported truncated, and it appears whenever a NAME's occurrence count
# changes between two revisions. Blocking a preceding DIGIT as well as a preceding
# letter is what makes the lookbehind mean what the comment says.
#
# Version strings are deliberately still tokenised: "Python 3.12.11" yields 3.12 and
# 11, because they sit after a space and are real digits in the text. They are stable
# across a writing pass, so they are harmless, and suppressing them would need a
# vocabulary of tool names rather than a character class.
TOKEN = re.compile(r"(?<![A-Za-z0-9])[-+−]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?%?")

# Markdown and citation scaffolding that carries no scientific number.
TABLE_RULE = re.compile(r"^\s*\|?[\s|:-]+\|[\s|:-]*$")


def numbers(text: str) -> collections.Counter:
    """Every numeric token in the prose, as a multiset."""
    kept = []
    for line in text.splitlines():
        if TABLE_RULE.match(line):          # |---|---| separators
            continue
        kept.append(line)
    body = "\n".join(kept)
    # A minus sign may be ASCII or U+2212; normalise so a typographic swap is not a change.
    body = body.replace("−", "-")
    return collections.Counter(TOKEN.findall(body))


def at_revision(path: pathlib.Path, ref: str, repo: pathlib.Path) -> str | None:
    rel = path.resolve().relative_to(repo).as_posix()
    r = subprocess.run(["git", "-C", str(repo), "show", f"{ref}:{rel}"],
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    return r.stdout if r.returncode == 0 else None


def repo_root(start: pathlib.Path) -> pathlib.Path:
    r = subprocess.run(["git", "-C", str(start), "rev-parse", "--show-toplevel"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit("not inside a git repository")
    return pathlib.Path(r.stdout.strip())


def compare(path: pathlib.Path, ref: str, repo: pathlib.Path) -> int:
    now = path.read_text(encoding="utf-8", errors="replace")
    was = at_revision(path, ref, repo)
    if was is None:
        print(f"{path}: NOT IN {ref}, nothing to compare against")
        return 1

    a, b = numbers(was), numbers(now)
    removed = a - b
    added = b - a
    if not removed and not added:
        print(f"{path}: OK, {sum(b.values())} numeric tokens unchanged against {ref}")
        return 0

    print(f"{path}: {sum(removed.values())} lost, {sum(added.values())} new, against {ref}")
    for tok, n in sorted(removed.items()):
        print(f"  - {tok}" + (f"  (x{n})" if n > 1 else ""))
    for tok, n in sorted(added.items()):
        print(f"  + {tok}" + (f"  (x{n})" if n > 1 else ""))
    return 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--baseline", default="HEAD", help="git revision to compare against")
    a = ap.parse_args()

    here = pathlib.Path(a.files[0]).resolve().parent
    repo = repo_root(here)
    worst = 0
    for f in a.files:
        worst |= compare(pathlib.Path(f).resolve(), a.baseline, repo)
    if worst:
        print("\nA writing pass must not change any number. Restore these, or state in the "
              "commit why each one moved and what analysis record supports it.")
    return worst


if __name__ == "__main__":
    sys.exit(main())
