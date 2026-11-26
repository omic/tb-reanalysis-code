"""Figure standard for the TB composition paper.

Adopted from the platform's pubfig.py convention (see platform-artifacts/FIGURE-SPEC.md):
every figure is saved twice — PNG at 300 dpi and SVG whose text stays text — beside a
figure_meta.json recording caption, kind, axis titles, size, n per group, source table
and the colour/shape of each mark. Palette is Okabe-Ito, distinguishable under the
common forms of colour blindness.

Standard library + matplotlib only.
"""
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Okabe-Ito
PALETTE = {
    "blue":   "#0072B2",
    "orange": "#E69F00",
    "green":  "#009E73",
    "red":    "#D55E00",
    "purple": "#CC79A7",
    "sky":    "#56B4E9",
    "yellow": "#F0E442",
    "grey":   "#808080",
    "black":  "#000000",
}

_META = {}


def style():
    plt.rcParams.update({
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
        "savefig.facecolor": "#FFFFFF",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.fonttype": "none",      # text stays text in the SVG
        # Without a hashsalt, matplotlib names SVG glyph ids from object
        # identity, so an unchanged figure re-saves with different ids and
        # every rebuild shows a diff. A fixed salt makes the SVG reproducible,
        # so a figure diff means the data changed.
        "svg.hashsalt": "tb-reanalysis",
        "figure.dpi": 150,
    })


def save(fig, name, caption, kind, axes_desc, n_per_group, source_table, marks, outdir):
    """Write PNG (300 dpi) + SVG (live text) + record metadata."""
    os.makedirs(outdir, exist_ok=True)
    png = os.path.join(outdir, f"{name}.png")
    svg = os.path.join(outdir, f"{name}.svg")
    fig.savefig(png, dpi=300, bbox_inches="tight")
    # Date=None omits the <dc:date> stamp, which would otherwise change on
    # every save and defeat the hashsalt above.
    fig.savefig(svg, bbox_inches="tight", metadata={"Date": None})
    w, h = fig.get_size_inches()
    _META[f"{name}.png"] = {
        "file": f"{name}.png",
        "caption": caption,
        "kind": kind,
        "axes": axes_desc,
        "background": "#FFFFFF",
        "dpi": 300,
        "width_in": round(float(w), 2),
        "height_in": round(float(h), 2),
        "n_per_group": n_per_group,
        "source_table": source_table,
        "marks": marks,
    }
    with open(os.path.join(outdir, "figure_meta.json"), "w") as fh:
        json.dump(_META, fh, indent=2, sort_keys=True)
    plt.close(fig)
    return png, svg
