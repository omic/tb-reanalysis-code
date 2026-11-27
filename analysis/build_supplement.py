#!/usr/bin/env python3
"""Typeset the supplementary material to PDF.

The supplement carries 11 characters with no Latin-1 fallback (eight deltas, a
chi, a superscript-two and a <=), and until now it was never typeset, so those
were only ever correct in the source. The main build dropped exactly this class
of character silently for months. This script exists so the supplement's
characters are verified on a page rather than trusted in the markdown.

    TB_DATA_DIR=<card root> python code/analysis/build_supplement.py

CSS, including the vendored DejaVu faces, comes from pdf_style so there is one
definition shared with build_pdf.py.
"""
import os as _os
import pathlib, re, sys

import markdown

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from pdf_style import CSS, for_xhtml2pdf

BASE = pathlib.Path(_os.environ.get(
    "TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__))))
# Defaults are this card's supplement. TB_SUPP_SRC / TB_SUPP_OUT let the same
# build and the same character guard typeset another card's supplement, which is
# why the guard below derives its character set from the source rather than from
# a fixed list.
SRC = BASE / _os.environ.get("TB_SUPP_SRC", "manuscript/SUPPLEMENTARY-PartII.md")
OUT = BASE / _os.environ.get("TB_SUPP_OUT", "manuscript/SUPPLEMENTARY-PartII.pdf")

if not SRC.exists():
    sys.exit(f"ABORT: {SRC} not found. Set TB_DATA_DIR to the card root.")

text = SRC.read_text(encoding="utf-8")

# Internal blocks must never reach a PDF anyone is sent. The main build learned
# this the hard way; the same two anchors are checked here.
cut = text.find("## Notes for internal review")
if cut > 0:
    text = text[:cut].rstrip()
_start = text.find("**Status:**")
if _start >= 0:
    _rule = re.search(r"^---\s*$", text[_start:], flags=re.M)
    if not _rule:
        sys.exit("ABORT: a **Status:** block with no closing '---' rule. Refusing "
                 "to guess where it ends and risk printing internal notes.")
    text = text[:_start] + text[_start + _rule.end():].lstrip("\n")

# Same superscript convention as the manuscript: markdown has no syntax for it.
text, n_sup = re.subn(r"\^([−+-]?\w{1,3})\^", r"<sup>\1</sup>", text)

html_body = markdown.markdown(text, extensions=["tables", "sane_lists"])

if re.search(r"\^[−+-]?\w{1,3}\^", html_body):
    sys.exit("ABORT: literal '^x^' markup survived into the HTML and would be "
             "typeset as carets. Do not ship this PDF.")
if "`" in html_body:
    sys.exit("ABORT: a literal backtick reached the HTML, so a code span is "
             "being typeset with its backticks showing. Do not ship this PDF.")

doc = (f"<html><head><meta charset='utf-8'><style>{for_xhtml2pdf(CSS)}</style>"
       f"</head><body>{html_body}</body></html>")

from xhtml2pdf import pisa
from pdf_style import font_cwd

# xhtml2pdf reads resources ONLY from the process working directory; see font_cwd().
_os.chdir(font_cwd())
with open(OUT, "wb") as fh:
    status = pisa.CreatePDF(doc, dest=fh, encoding="utf-8",
                            path=str(BASE) + _os.sep)
if status.err:
    sys.exit(f"ABORT: xhtml2pdf reported {status.err} error(s); {OUT} is not "
             "trustworthy.")

print("wrote", OUT, OUT.stat().st_size, "bytes")
print("superscript markers converted:", n_sup)

# The character check below passes on a font-blocked build, because the fallback
# keeps the codepoints and loses only the glyphs. Assert the embedding first.
from pdf_style import assert_fonts_embedded
assert_fonts_embedded(str(OUT))

# The whole point of this script: prove the characters are on the page. A build
# that cannot be verified is the state this card was already in.
try:
    import pypdf
except ImportError:
    print("character check: NOT VERIFIED (pypdf is not installed)")
    raise SystemExit(0)

got = "\n".join((p.extract_text() or "")
                for p in pypdf.PdfReader(str(OUT)).pages)
missing = []
for ch in sorted(set(c for c in text if ord(c) > 127)):
    want, have = text.count(ch), got.count(ch)
    if have < want:
        missing.append("U+%04X %r source=%d pdf=%d" % (ord(ch), ch, want, have))
if missing:
    sys.exit("ABORT: characters did not reach the page:\n  " + "\n  ".join(missing)
             + "\nThis is the defect this script exists to catch. Do not ship.")
n = sum(1 for c in text if ord(c) > 127)
print(f"character check: all {n} non-ASCII characters verified on the page")
