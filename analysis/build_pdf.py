import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
#!/usr/bin/env python3
"""Typeset the manuscript to PDF: markdown -> HTML -> WeasyPrint.

Strips the internal-review notes, places the three figures at their callouts,
and renders tables in a journal style.
"""
import pathlib, re, base64, sys
# `python -I` omits both the script's directory and the cwd from sys.path, so the
# sibling `pdf_style` import below fails without this. build_supplement.py has
# carried the same line since it was written; this one did not, and the asymmetry
# meant the supplement built under -I and the manuscript did not.
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import markdown

# WeasyPrint gives the better typesetting, but it needs native GTK/Pango, which is
# absent on a plain Windows install: importing it there raises and the PDF simply
# never got built. xhtml2pdf is pure Python and needs nothing outside pip, so it
# stands in. The fallback is a worse-looking PDF, not a different manuscript, and
# the script says which engine produced the file.
try:
    from weasyprint import HTML as _WeasyHTML
    ENGINE = "weasyprint"
except Exception as _weasy_error:          # noqa: BLE001 - any import failure
    _WeasyHTML = None
    ENGINE = "xhtml2pdf"
    _WEASY_WHY = str(_weasy_error).splitlines()[0][:200]

BASE = pathlib.Path(BASE)
FIGS = BASE / "figures/generated"

# SRC, OUT and FILES are overridable so a draft can be typeset WITHOUT touching the
# live manuscript or its PDF. The defaults are the live pair, so an unset environment
# builds exactly what it always built. Added 2026-11-26 for the rebuild draft, in
# preference to copying this script: a previous copy of its three page-size regexes
# diverged the moment one side was edited, which is the note under the xhtml2pdf
# override below.
#
#   TB_MANUSCRIPT_SRC    path to the Markdown to typeset
#   TB_MANUSCRIPT_OUT    path to write the PDF to
#   TB_MANUSCRIPT_FIGS   "1=a.png,2=b.png" mapping figure number to a file in FIGS
#
# FILES must match the manuscript being built, because the verification at the end
# aborts unless the written PDF carries exactly len(FILES) images. That check is why a
# draft with a different figure count cannot silently reuse the live mapping.
SRC = (pathlib.Path(_os.environ["TB_MANUSCRIPT_SRC"]) if _os.environ.get("TB_MANUSCRIPT_SRC")
       else BASE / "manuscript/pseudoreplication-unstated-analysis-units.md")
OUT = (pathlib.Path(_os.environ["TB_MANUSCRIPT_OUT"]) if _os.environ.get("TB_MANUSCRIPT_OUT")
       else BASE / "manuscript/pseudoreplication-unstated-analysis-units.pdf")

# encoding is explicit: the manuscript carries rho, Delta and minus signs, and on
# Windows the default is cp1252, which fails on them.
text = SRC.read_text(encoding="utf-8")

# --- strip everything from the internal-review heading onward -----------------
cut = text.find("## Notes for internal review")
if cut > 0:
    text = text[:cut].rstrip()
    text = re.sub(r"\n---\s*$", "", text).rstrip()

# --- strip the draft status block --------------------------------------------
# The status block is internal and must never reach a PDF anyone is sent. It has
# grown twice: first past one line, then past one paragraph. Anchoring on a blank
# line stripped only the first paragraph and printed the rest on page 1, which is
# how a PDF carrying "No [RECOMPUTE] cell remains" was nearly sent to co-authors on
# 2026-11-19. Anchor on the horizontal rule that closes the block instead, and then
# check, because a silent miss here is worse than a crash.
_start = text.find("**Status:**")
if _start >= 0:
    _rule = re.search(r"^---\s*$", text[_start:], flags=re.M)
    if not _rule:
        raise SystemExit(
            "ABORT: found a **Status:** block with no closing '---' rule. The stripper "
            "cannot tell where it ends, and guessing risks printing internal notes in a "
            "PDF meant for other people. Put a '---' line after the status block."
        )
    text = text[:_start] + text[_start + _rule.end():].lstrip("\n")

# Only markers that cannot occur in finished prose. The body legitimately cites the
# card's own review records and legitimately uses the word "superseded" when
# contrasting a corrected figure with the one it replaced, so neither is a leak.
_leaked = [m for m in ("**Status:**", "[RECOMPUTE]") if m in text]
if _leaked:
    raise SystemExit(
        "ABORT: internal draft markers survived the strip and would have been typeset: "
        + ", ".join(_leaked)
        + ". Fix the stripper or move the note out of the manuscript; do not ship this PDF."
    )

# --- pull the figure legends out of the Figures section ----------------------
# The legends are parsed out and re-emitted as a <figcaption> under each image, so the
# Figures section becomes the images themselves, in numeric order, where that section
# already sits. An earlier version dissolved the section and dropped each image at its
# first in-text callout instead. That had two faults and both of them shipped. The
# callout pattern required a parenthesised "(Figure N)", so Figure 2, which the body
# only ever cites as "stated in Figure 2", was never placed and its legend went with
# the dissolved section; and because the body cites Figure 3 before Figure 1, the two
# figures that did survive were typeset out of order. Placing them in the section keeps
# them numbered in order and makes a dropped figure impossible rather than silent.
#
# The section is bounded by the NEXT '## ' heading, not by a named one. It used to end
# at "## Data and code availability", but "## Supplementary material" sits between the
# two, so the captured block ran across it. Two things followed from that. The last
# legend's body, which extends to the end of the block, swallowed the whole
# Supplementary material section, and it was emitted inside a <figcaption> after
# markdown had already run, so it was typeset as raw "##" and "**" markup. And the
# block was then removed from the body, so the section disappeared from where it
# belonged. Bounding on the next heading keeps each legend to its own figure.
legends = {}
figsec = re.search(r"## Figures\n(.*?)(?=\n## )", text, re.S)
if not figsec:
    raise SystemExit(
        "ABORT: no '## Figures' section found, or no '## ' heading after it to bound it. "
        "The figures are placed from that section, so without it the PDF would be "
        "typeset with no figures at all. Do not ship this PDF."
    )
for m in re.finditer(r"\*\*Figure (\d)\.(.*?)\*\*(.*?)(?=\n\n\*\*Figure |\Z)",
                     figsec.group(1), re.S):
    legends[m.group(1)] = (m.group(2).strip(), m.group(3).strip())

# A legend that has swallowed a neighbouring section is the failure above, and it is
# invisible in the output: the overrun text is typeset, just in the wrong place and
# without its formatting. Refuse to build rather than ship that again.
for _n, (_t, _b) in sorted(legends.items()):
    _bad = [mk for mk in ("## ", "**Supplementary", "**Table ") if mk in _b or mk in _t]
    if _bad:
        raise SystemExit(
            f"ABORT: the legend for figure {_n} contains {', '.join(repr(x) for x in _bad)}, "
            "so it has run past the end of that figure's legend and into the next section. "
            "The Figures section boundary is wrong. Do not ship this PDF."
        )

# The live manuscript's two figures, as of the 2026-11-26 promotion. The
# superseded 29-page version had three, with the in-sample AUC comparison as
# figure 1 and the unit contrast as figure 3; fig1_auc_comparison.png is still
# generated by make_figures.py and is kept, but no live figure calls it out.
FILES = {"1": "fig_unit_vs_statistic.png",
         "2": "fig2_insample_vs_outofsample.png"}
if _os.environ.get("TB_MANUSCRIPT_FIGS"):
    FILES = dict(kv.split("=", 1) for kv in
                 _os.environ["TB_MANUSCRIPT_FIGS"].split(",") if kv.strip())
    _missing = [f for f in FILES.values() if not (FIGS / f).is_file()]
    if _missing:
        raise SystemExit(f"ABORT: TB_MANUSCRIPT_FIGS names {_missing}, absent from {FIGS}.")

# A figure the manuscript calls out but FILES does not carry would be dropped silently,
# and a FILES entry the manuscript never calls out would be typeset with an empty
# legend. Both have happened on this card. Check the two agree before rendering.
_called = set(re.findall(r"\(Figure (\d)", text)) | set(legends)
if set(FILES) != _called:
    raise SystemExit(
        f"ABORT: {SRC.name} calls out figures {sorted(_called)} but FILES carries "
        f"{sorted(FILES)}. Set TB_MANUSCRIPT_FIGS to match the manuscript being built.")

def _caption_markup(t):
    """Render the inline markdown a legend carries, rather than printing it.

    The legends are lifted out of the Markdown as raw text and dropped straight into a
    <figcaption>, so they never pass through the markdown converter the body does. Code
    spans were therefore typeset with their backticks showing, and the PDF read
    "generated from `figure_inputs.json`". Only the inline forms the legends actually
    use are handled, so the field names keep the monospace they have in the body.
    """
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"(?<!\*)\*([^*\n]+)\*(?!\*)", r"<em>\1</em>", t)
    return t


def fig_html(n, first=False):
    title, body = (_caption_markup(x) for x in legends.get(n, ("", "")))
    data = base64.b64encode((FIGS / FILES[n]).read_bytes()).decode()
    # xhtml2pdf honours "page-break-before: always" on a <figure> only sometimes: with
    # the CSS alone, two of the three figures still shared a page and were drawn past
    # the bottom margin. Its own <pdf:nextpage /> directive is unconditional, so the
    # break is forced here for that engine and left to the stylesheet for WeasyPrint.
    #
    # NOT before the first figure. The Figures heading immediately precedes it, so an
    # unconditional break left that heading alone at the foot of its page and the
    # reader met a heading followed by a blank page. The heading already opens the
    # figure sequence; the break belongs between figures, not before the first.
    brk = "<pdf:nextpage />" if (ENGINE == "xhtml2pdf" and not first) else ""
    # The legend is a SIBLING of the figure, not a <figcaption> inside it. See the
    # p.figcap note in pdf_style.py: nested after an <img>, xhtml2pdf broke the line
    # after the first word and printed "Figure" alone above "1. ...".
    return (f'{brk}<figure class="fig"><img src="data:image/png;base64,{data}"/>'
            f'</figure><p class="figcap"><strong>Figure {n}. {title}</strong> '
            f'{body}</p>')

# --- replace the Figures section body with the images, in numeric order ------
_missing = sorted(n for n in FILES if n not in legends)
if _missing:
    raise SystemExit(
        "ABORT: no legend parsed for figure(s) " + ", ".join(_missing)
        + ". Each figure needs a '**Figure N. Title**' paragraph in the Figures section; "
        "without one the figure would be dropped from the PDF with no warning."
    )
text = text.replace(
    "## Figures\n" + figsec.group(1),
    "## Figures\n\n" + "\n\n".join("@@FIG" + n + "@@" for n in sorted(FILES)))

# Python-Markdown has no superscript support in the extensions loaded here, so the
# byline's affiliation markers were typeset literally: page 1 read "Olamide Isreal
# Odesanya^1^" and the affiliation line began "^1^Omic Inc.". Convert them to <sup>,
# which markdown passes through as inline HTML. The manuscript uses this form for the
# four affiliation markers, the affiliation line itself, and the signed exponents in
# scientific notation. Those exponents are written this way because the superscript
# Unicode characters do not survive typesetting: Helvetica, the only font this PDF
# embeds, has no glyph for U+207B or U+2074, so a p-value written with them was
# typeset with boxes in place of the sign and one digit and the reader saw a wrong
# exponent. An optional leading sign is therefore allowed in the marker.
text, _n_sup = re.subn(r"\^([\u2212+-]?\w{1,3})\^", r"<sup>\1</sup>", text)

html_body = markdown.markdown(text, extensions=["tables", "sane_lists"])
if re.search(r"\^[\u2212+-]?\w{1,3}\^", html_body):
    raise SystemExit(
        "ABORT: literal '^x^' markup survived into the HTML and would be typeset as "
        "carets rather than a superscript. Do not ship this PDF."
    )
for _i, n in enumerate(sorted(FILES)):
    marker = "<p>@@FIG" + n + "@@</p>"
    if marker not in html_body:
        raise SystemExit(
            f"ABORT: the placeholder for figure {n} did not survive markdown rendering, "
            "so that figure would be missing from the PDF. Do not ship this PDF."
        )
    html_body = html_body.replace(marker, fig_html(n, first=(_i == 0)))

# The old self-check counted the string "Figure N." in the HTML, which the body's own
# prose satisfies on its own. It printed "figures embedded: 3" for a document that
# carried two images, and it would have printed the same for one that carried none.
# Count the image tags that are actually in the document instead.
_imgs = html_body.count("<img ")
if _imgs != len(FILES):
    raise SystemExit(
        f"ABORT: {_imgs} image tag(s) in the rendered HTML, expected {len(FILES)}. "
        "Do not ship this PDF."
    )
if "`" in html_body:
    raise SystemExit(
        "ABORT: a literal backtick reached the HTML. A code span somewhere is being "
        "typeset with its backticks showing, which is how the figure legends printed "
        "'`figure_inputs.json`' in the PDF. Fix the markup, do not ship this PDF.")
if "@@FIG" in html_body:
    raise SystemExit(
        "ABORT: an unreplaced @@FIG marker would be typeset as literal text.")

from pdf_style import CSS, for_xhtml2pdf

html = f"<html><head><meta charset='utf-8'><style>{CSS}</style></head><body>{html_body}</body></html>"

if ENGINE == "weasyprint":
    _WeasyHTML(string=html, base_url=str(BASE)).write_pdf(OUT)
else:
    print(f"weasyprint unavailable ({_WEASY_WHY}); using xhtml2pdf", file=sys.stderr)
    from xhtml2pdf import pisa
    # xhtml2pdf understands a smaller CSS subset than WeasyPrint. pdf_style's
    # for_xhtml2pdf drops the rules it cannot parse, including page-break-before:
    # the break is forced by <pdf:nextpage /> in fig_html for this engine, and
    # leaving the CSS rule in as well gives a blank page before each figure.
    #
    # This used to be three regexes copied here from pdf_style, identical to the
    # ones in for_xhtml2pdf. The copy is why changing the page size in pdf_style on
    # 2026-11-25 moved the supplement to US Letter and left this build on A4: one
    # copy was edited and the other was not. Call the shared function.
    simple = for_xhtml2pdf(CSS)
    doc = (f"<html><head><meta charset='utf-8'><style>{simple}</style></head>"
           f"<body>{html_body}</body></html>")
    # xhtml2pdf reads resources ONLY from the process working directory, so the
    # vendored @font-face files are unreadable from anywhere else and the page
    # falls back to unembedded base-14 faces with status.err still 0. font_cwd()
    # carries the experiment that established this.
    from pdf_style import font_cwd
    _os.chdir(font_cwd())
    with open(OUT, "wb") as fh:
        status = pisa.CreatePDF(doc, dest=fh, encoding="utf-8",
                                path=str(BASE) + _os.sep)
    if status.err:
        sys.exit(f"xhtml2pdf reported {status.err} error(s); {OUT} is not trustworthy")

print("wrote", OUT, OUT.stat().st_size, "bytes")
print("engine:", ENGINE)

# The size of this file is a tell, and it was read too late once: 367,720 bytes
# against 426,091 was the whole DejaVu subset missing. Assert the embedding, not
# the size, because only one of the two says why.
from pdf_style import assert_fonts_embedded
assert_fonts_embedded(str(OUT))
print("figure images in the rendered HTML:", _imgs)
print("superscript markers converted:", _n_sup)

# Three <img> tags in the HTML do not prove the engine embedded three images. Read the
# written file back and count what the PDF actually carries. This is the check that
# would have caught the missing figure from the output side rather than the input side.
try:
    from pypdf import PdfReader
    _r = PdfReader(str(OUT))
    _pp = [(i, len(list(p.images))) for i, p in enumerate(_r.pages, 1)]
    _n = sum(c for _, c in _pp)
    print("pages:", len(_r.pages))
    print("images embedded in the PDF:", _n,
          "on page(s)", ", ".join(str(i) for i, c in _pp if c) or "none")
    if _n != len(FILES):
        sys.exit(f"ABORT: the written PDF carries {_n} image(s), expected {len(FILES)}. "
                 "Do not ship this PDF.")
    # Counting images is not enough, and it has been wrong twice. pypdf's page.images
    # lists the page's XObject RESOURCES, which says nothing about whether anything was
    # painted or where. Walk each page's content stream, track the graphics state, and
    # compute where each image is actually drawn, so an image placed past the margin
    # fails the build instead of reaching a reader as a blank space.
    def _placements(page):
        def mul(m, n):
            a, b, c, d, e, f = m
            A, B, C, D, E, F = n
            return (a*A + b*C, a*B + b*D, c*A + d*C, c*B + d*D,
                    e*A + f*C + E, e*B + f*D + F)
        tok = re.compile(r"(-?[\d.]+(?:\s+-?[\d.]+){5})\s+cm|(\bq\b)|(\bQ\b)"
                         r"|/([A-Za-z0-9._]+)\s+Do")
        ctm, stack, found = (1, 0, 0, 1, 0, 0), [], []
        for mt in tok.finditer(page.get_contents().get_data().decode("latin-1")):
            if mt.group(1):
                ctm = mul(tuple(float(x) for x in mt.group(1).split()), ctm)
            elif mt.group(2):
                stack.append(ctm)
            elif mt.group(3):
                ctm = stack.pop() if stack else ctm
            elif mt.group(4):
                a, _b, _c, d, e, f = ctm
                found.append((e, f, e + a, f + d))
        return found

    _drawn, _off = 0, []
    for _i, _p in enumerate(_r.pages, 1):
        _W, _H = float(_p.mediabox.width), float(_p.mediabox.height)
        for (_x0, _y0, _x1, _y1) in _placements(_p):
            _drawn += 1
            if not (_x0 >= -1 and _y0 >= -1 and _x1 <= _W + 1 and _y1 <= _H + 1):
                _off.append(f"page {_i} at x {_x0:.0f}..{_x1:.0f} y {_y0:.0f}..{_y1:.0f}"
                            f" (page {_W:.0f}x{_H:.0f})")
    print("images actually painted:", _drawn)
    if _drawn != len(FILES):
        sys.exit(f"ABORT: {_drawn} image(s) are painted by a content stream, expected "
                 f"{len(FILES)}. An image can sit in a page's resources without ever "
                 "being drawn, which is invisible to a reader. Do not ship this PDF.")
    if _off:
        sys.exit("ABORT: image(s) drawn outside the page box: " + "; ".join(_off)
                 + ". A reader sees a blank space. Do not ship this PDF.")
except ImportError:
    print("images embedded in the PDF: NOT VERIFIED (pypdf is not installed)")
