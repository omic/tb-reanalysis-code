"""The one definition of this card's print CSS, imported by both builds.

It lives here because the supplement is typeset too, and a second copy of the
@font-face block would be a second thing to forget to update. See build_pdf.py
for why the absorber rule exists; in short, xhtml2pdf discards the rule after
@page and that rule would otherwise be `body`.
"""
import os as _os
import re

def _find_root():
    """The directory holding manuscript/fonts, found by walking up from here.

    This file lives at code/analysis/pdf_style.py in the research card and at
    analysis/pdf_style.py in the published deposit, so a fixed number of
    dirname() calls is right in one tree and wrong in the other. Counting
    levels is how a script ends up looking where its own deposit does not put
    things, which is the defect this paper is about. Walk instead, and when
    nothing is found return the card-layout guess so font_cwd() reports the
    absent files by name rather than this function failing at import.
    """
    here = _os.path.dirname(_os.path.abspath(__file__))
    d = here
    for _ in range(5):
        if _os.path.isdir(_os.path.join(d, "manuscript", "fonts")):
            return d
        parent = _os.path.dirname(d)
        if parent == d:
            break
        d = parent
    return _os.path.dirname(_os.path.dirname(here))


_ROOT = _find_root()
_FONTDIR = _os.path.join(_ROOT, "manuscript", "fonts")

CSS = """
/* Unicode coverage. The base-14 PDF fonts this build had been using (Helvetica,
   Courier) cover Latin-1 and nothing else, so every character outside it was
   dropped from the page WITHOUT a warning: six deltas, four chi, three rho, two
   alpha, two nu, four superscript-two, two multiplication signs and one
   element-of, 24 in all. A reader saw "in-sample  AUC" and "Spearman  = +0.985".
   DejaVu covers all of them. The files are VENDORED into manuscript/fonts/ so the
   build is reproducible on a machine that has no DejaVu installed.

   THESE URLS STAY RELATIVE, AND THE BUILD CHDIRS. [FIXED 2026-11-27.]
   This comment used to claim xhtml2pdf resolves them against the path= argument
   both builds pass. It does not. xhtml2pdf confines a document to reading ONE
   directory and takes it from the process working directory, so running the same
   build from code/analysis instead of the card root dropped all three DejaVu
   faces and set the page in unembedded base-14 Helvetica: 367,720 bytes against
   426,091, status.err still 0, and a text layer that extracted correctly because
   the fallback keeps the codepoints and loses only the glyphs. Absolutising these
   URLs does NOT help; the policy refuses an absolute path too. See font_cwd(),
   which every build must chdir to, and assert_fonts_embedded(), which reads the
   written file back and refuses to ship a PDF that lost them.

   These @font-face rules go FIRST, before @page, because of the parser bug the
   absorber below deals with. */
@font-face { font-family: "DJVSerif"; src: url("manuscript/fonts/DejaVuSerif.ttf"); }
@font-face { font-family: "DJVSerif"; src: url("manuscript/fonts/DejaVuSerif-Bold.ttf"); font-weight: bold; }
@font-face { font-family: "DJVSerif"; src: url("manuscript/fonts/DejaVuSerif-Italic.ttf"); font-style: italic; }
@font-face { font-family: "DJVSans"; src: url("manuscript/fonts/DejaVuSans.ttf"); }
@font-face { font-family: "DJVSans"; src: url("manuscript/fonts/DejaVuSans-Bold.ttf"); font-weight: bold; }
@font-face { font-family: "DJVMono"; src: url("manuscript/fonts/DejaVuSansMono.ttf"); }
@page { size: letter; margin: 22mm 20mm 20mm 20mm;
        @bottom-center { content: counter(page); font-size: 8.5pt; color: #555; } }
.xhtml2pdf-parser-bug-absorber { color: #000; }
body { font-family: "DJVSerif"; font-size: 10.2pt; line-height: 1.48;
       color: #111; hyphens: auto; text-align: justify; }
h1 { font-size: 17pt; line-height: 1.26; margin: 0 0 4mm 0; text-align: left;
     font-weight: 600; }
h2 { font-size: 12pt; margin: 7mm 0 2.5mm 0; text-align: left; font-weight: 600;
     border-bottom: 0.6pt solid #bbb; padding-bottom: 1mm; }
h3 { font-size: 10.6pt; margin: 5mm 0 2mm 0; text-align: left; font-weight: 600;
     font-style: italic; }
p { margin: 0 0 2.6mm 0; }
hr { border: none; border-top: 0.5pt solid #ccc; margin: 6mm 0; }
table { border-collapse: collapse; width: 100%; margin: 3.5mm 0 4.5mm 0;
        font-size: 9.1pt; page-break-inside: avoid; }
th { border-bottom: 1pt solid #333; border-top: 1pt solid #333; padding: 1.6mm 2mm;
     text-align: left; font-weight: 600; }
td { border-bottom: 0.4pt solid #ddd; padding: 1.5mm 2mm; text-align: left; }
tr:last-child td { border-bottom: 1pt solid #333; }
/* Each figure starts a new page. Without this all three landed on the page the
   Figures section began on, which already carried a full page of text, and
   xhtml2pdf drew them past the bottom margin: the images were in the file and in
   the page's resources, and counting them proved nothing, because none of them was
   visible. Width is absolute rather than a percentage, which xhtml2pdf sizes
   unreliably, and the height cap keeps the tallest figure inside one page. */
figure.fig { margin: 0 0 6mm 0; page-break-before: always; page-break-inside: avoid;
             text-align: center; }
figure.fig img { width: 160mm; height: auto; max-height: 195mm; }
figcaption, p.figcap { font-size: 8.6pt; line-height: 1.36; text-align: justify;
             margin-top: 2mm; color: #222; }
/* p.figcap carries the legend as a SIBLING of figure.fig instead of a
   <figcaption> inside it. Measured 2026-11-26: with the caption inside the
   figure, xhtml2pdf mis-measures the first text fragment after the <img> and
   breaks after one word, so every legend typeset as "Figure" alone with "1."
   beginning the next line. Reproduced with the image present and clean without
   it, which is what identifies the image as the cause; a non-breaking space only
   moves the break to after "1.". page-break-inside: avoid keeps the legend with
   its figure now that it is no longer nested inside it. */
p.figcap { page-break-inside: avoid; margin: 2mm 0 6mm 0; }
code { font-family: "DJVMono"; font-size: 8.8pt;
       background: #f4f4f4; padding: 0 0.6mm; }
ol, ul { margin: 0 0 2.6mm 0; padding-left: 6mm; }
li { margin-bottom: 1.2mm; }
strong { font-weight: 600; }
"""


def _font_files():
    """The vendored faces this card typesets with, as absolute paths."""
    return [_os.path.join(_FONTDIR, n) for n in (
        "DejaVuSerif.ttf", "DejaVuSerif-Bold.ttf", "DejaVuSerif-Italic.ttf",
        "DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSansMono.ttf")]


def font_cwd():
    """The directory a build MUST run from. Returns it; chdir to the result.

    [ESTABLISHED BY EXPERIMENT 2026-11-27, four url() spellings against this
    xhtml2pdf.] It confines every resource a document may read to ONE directory
    and takes that directory from the PROCESS WORKING DIRECTORY, not from the
    path= argument both builds pass. From the wrong cwd, relative, absolute
    drive path, file:/// and backslashed spellings were all refused with
    "Blocked by the resource policy: ... is outside the directories this
    document may read", after which the family is dropped silently.

    Two reasons this went unnoticed. The refusal does not set status.err, which
    stays 0, so `if status.err` passed. And the fallback keeps the codepoints
    while losing only the glyphs, so text extraction and the supplement
    character check both passed on a page a reader sees gaps in. Only the
    embedded-font list of the written file shows it.
    """
    missing = [p for p in _font_files() if not _os.path.isfile(p)]
    if missing:
        raise SystemExit("ABORT: vendored font(s) absent, the build would fall "
                         "back to unembedded base-14 faces: " + "; ".join(missing))
    return _ROOT


EXPECTED_EMBEDDED = ("DejaVuSerif", "DejaVuSerif-Bold", "DejaVuSerif-Italic")


def assert_fonts_embedded(pdf_path, expected=EXPECTED_EMBEDDED):
    """Refuse to ship a PDF whose text is set in unembedded base-14 faces.

    Text extraction does NOT catch this: the codepoints survive the fallback and
    only the glyphs are lost, so a character check reads as a pass on a page a
    reader sees gaps in. The embedded font list is the thing to assert.
    """
    from pypdf import PdfReader
    found = {}
    for page in PdfReader(pdf_path).pages:
        res = page.get("/Resources") or {}
        for _k, ref in (res.get("/Font") or {}).items():
            f = ref.get_object()
            desc = f.get("/FontDescriptor")
            desc = desc.get_object() if desc is not None else {}
            emb = any(k in desc for k in ("/FontFile", "/FontFile2", "/FontFile3"))
            found[str(f.get("/BaseFont")).lstrip("/")] = emb
    absent = [e for e in expected
              if not any(e in b and v for b, v in found.items())]
    if absent:
        raise SystemExit(
            "ABORT: %s not embedded in %s. Faces present: %s. "
            "This is the cwd-dependent @font-face failure; it is not a styling "
            "choice and the PDF must not ship." % (", ".join(absent), pdf_path,
                                                   ", ".join(sorted(found))))
    print("fonts: %s embedded as subsets" % ", ".join(
        b for b, v in sorted(found.items()) if v))


def for_xhtml2pdf(css=CSS):
    """Drop the rules xhtml2pdf cannot parse, as build_pdf.py has always done.

    The page size here is the operative one: this replacement discards the @page
    rule above, so changing that rule alone leaves the output unchanged. Both say
    `letter` because bioRxiv requires US Letter, 8.5 x 11 in (216 x 279 mm). The
    builds produced A4 until 2026-11-25.

    This rewrite is also what creates the stray brace the absorber absorbs:
    [^}]* stops at the brace closing the nested @bottom-center, so the
    replacement leaves the outer one behind.
    """
    out = re.sub(r"@page\s*\{[^}]*\}", "@page { size: letter; margin: 20mm; }", css)
    out = re.sub(r"page-break-inside:[^;]*;", "", out)
    out = re.sub(r"page-break-before:[^;]*;", "", out)
    return out
