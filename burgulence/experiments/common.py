"""Shared paths, loaders and plotting conventions of the experiment scripts."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import burgulence as bg  # noqa: E402

RAW = ROOT / "results" / "raw"
PROC = ROOT / "results" / "processed"
FIG = ROOT / "paper" / "figures"
GEN = ROOT / "paper" / "generated"

T0, T1 = 100.0, 200.0  # averaging window of the statistics
N_DNS, N_LES = 8192, 512
MODELS = ("none", "smag", "dsmag", "dwl", "tke", "dgrad")
SWEEP_N = (64, 128, 256, 512, 1024, 2048)
SEEDS = (1, 2, 3, 4)


# ---------------------------------------------------------------------------
# input / output
# ---------------------------------------------------------------------------
def have(name) -> bool:
    return (RAW / f"{name}.npz").exists()


def load(name, snapshots=True):
    """Load a raw result; returns ``None`` when the run has not been done."""
    path = RAW / f"{name}.npz"
    if not path.exists():
        return None
    return bg.Result.load(path, snapshots=snapshots)


def save_npz(name, **arrays):
    PROC.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(PROC / f"{name}.npz", **arrays)


def load_npz(name):
    path = PROC / f"{name}.npz"
    if not path.exists():
        return None
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def _plain(obj):
    if isinstance(obj, dict):
        return {str(k): _plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_plain(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def save_json(name, obj):
    PROC.mkdir(parents=True, exist_ok=True)
    (PROC / f"{name}.json").write_text(json.dumps(_plain(obj), indent=1, sort_keys=True))


def load_json(name):
    path = PROC / f"{name}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text())


def seed_tag(seed):
    return "" if seed == 1 else f"_s{seed}"


# ---------------------------------------------------------------------------
# plotting conventions
# ---------------------------------------------------------------------------
# The figures follow the look of the plots in Batistic, Castrillo & Cardiff,
# J. Comput. Phys. 563 (2026) 115056: 8 pt Helvetica-type lettering, a thin box
# with inward ticks on all four sides, a dotted grid, saturated series colours
# with filled and open markers, a frameless key with the sample after the text
# (outside the plot where there is room), and a roman sub-caption under every
# panel.  Line art is vector; raster parts are written at 300 dpi.
BLACK, GREY = "#000000", "#808080"
RED, BLUE, VIOLET, ORANGE = "#ff0000", "#0000ff", "#ee82ee", "#ffa500"   # the series colours of the reference
TEAL, MAROON, NAVY, GREEN = "#008b8b", "#800000", "#000080", "#228b22"  # further series, separable from the first four
FILL = "#e6e6e6"       # light grey of shaded regions
INK = BLACK            # text, axes, reference curves
INK2 = BLACK           # annotations and guide lines
GRID = BLACK

FONT = 8.0             # lettering of the plots (pt)
CAPTION = 9.0          # sub-captions (pt)
LW = 0.7               # data lines (pt)
LW_REF = 0.9           # reference curves and guide lines
MS = 3.2               # markers (pt)
ROMAN = ["STIXGeneral"]            # sub-captions: a Times roman, as in the text of the manuscript
DASH = (0, (4.0, 3.0))
DOT = (0, (1.0, 2.0))

# One colour and one marker per closure, fixed throughout the paper.
STYLE = {
    "none":  dict(color=RED,    marker="o", ms=MS,        ls="-", label="No closure"),
    "smag":  dict(color=BLUE,   marker="s", ms=MS - 0.3,  ls="-", label="Smagorinsky"),
    "dsmag": dict(color=VIOLET, marker="^", ms=MS + 0.4,  ls="-", label="Dynamic Smagorinsky"),
    "dwl":   dict(color=ORANGE, marker="v", ms=MS + 0.4,  ls="-", label="Dynamic Wong\u2013Lilly"),
    "tke":   dict(color=TEAL,   marker="D", ms=MS - 0.5,  ls="-", label="Deardorff"),
    "dgrad": dict(color=MAROON, marker="p", ms=MS + 0.6,  ls="-", label="Dynamic mixed"),
    "grad":  dict(color=GREEN,  marker="X", ms=MS + 0.6,  ls="-", label="Gradient"),
    "weno5": dict(color=NAVY,   marker="*", ms=MS + 1.8,  ls=DASH, label="WENO5 (implicit LES)"),
}
SHORT = {"none": "None", "smag": "Smag", "dsmag": "DSmag", "dwl": "DWL", "tke": "TKE", "dgrad": "DMix",
         "grad": "Grad", "weno5": "WENO5"}
# ordered quantities (order of a moment, separation, ...) take the series colours in turn
SEQUENCE = (RED, BLUE, VIOLET, ORANGE, TEAL, MAROON, NAVY, GREEN)

# colour map of the reference's contour plots (sampled from its colour bars), low to high
MAP = ("#d3e8fa", "#8ec1ea", "#53a0d9", "#287fc1", "#15548e", "#1d415c", "#135638", "#136926", "#2b7f25",
       "#6ba049", "#9abb68", "#e3d897", "#e7c183", "#ce7655", "#b05037", "#8e2c1d", "#730200")


def setup_matplotlib():
    import logging

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for noisy in ("matplotlib.font_manager", "fontTools"):  # font look-up and subsetting chatter
        logging.getLogger(noisy).setLevel(logging.ERROR)
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "standard",
        "font.family": "sans-serif",
        # TrueType Helvetica look-alikes first, so that the fonts are embedded as such in the PDF files
        "font.sans-serif": ["FreeSans", "Helvetica", "Arial", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "sans",
        "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold",
        "mathtext.sf": "sans",
        "mathtext.fallback": "stixsans",
        "font.size": FONT,
        "axes.labelsize": FONT,
        "axes.titlesize": FONT,
        "axes.titleweight": "normal",
        "axes.titlepad": 3.0,
        "legend.fontsize": FONT,
        "xtick.labelsize": FONT,
        "ytick.labelsize": FONT,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.5,
        "axes.labelpad": 3.0,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.3,
        "grid.linestyle": (0, (0.6, 6.4)),
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.5,
        "ytick.minor.size": 1.5,
        "xtick.major.pad": 3.0,
        "ytick.major.pad": 3.0,
        "lines.linewidth": LW,
        "lines.markersize": MS,
        "lines.markeredgewidth": 0.5,
        "lines.dashed_pattern": (4.0, 3.0),
        "lines.dotted_pattern": (1.0, 2.0),
        "legend.frameon": False,
        "legend.handlelength": 2.4,
        "legend.handletextpad": 0.6,
        "legend.borderaxespad": 0.2,
        "legend.borderpad": 0.2,
        "legend.labelspacing": 0.28,
        "legend.columnspacing": 1.2,
        "hatch.linewidth": 0.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    return plt


def figure(nrows=1, ncols=2, height=1.8, width=6.85, **kw):
    """Figure at its final size: ``width`` is the text width of the manuscript in inches."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(nrows, ncols, figsize=(width, height), layout="constrained", **kw)
    fig.get_layout_engine().set(w_pad=0.025, h_pad=0.03, wspace=0.035, hspace=0.05)
    return fig, axes


def savefig(fig, name):
    """Write a figure as PDF (vector, raster parts at 300 dpi) for LaTeX and as a 300 dpi PNG."""
    import matplotlib.pyplot as plt

    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=300)
    plt.close(fig)


def subcaption(ax, text, x=0.5, pad=None, span=False):
    """Roman sub-caption centred under a panel, as LaTeX sets it under a sub-figure.

    The caption hangs below the label of the x-axis (which has to be set
    first); without a label it hangs below the axes.  With ``span`` the
    caption belongs to a row of panels: it is centred at ``x`` (in units of
    the width of ``ax``) and takes no part in the horizontal layout.
    """
    label = ax.xaxis.label
    if label.get_text() and label.get_visible():
        coords, pad = ("axes fraction", label), (5.0 if pad is None else pad)
    else:
        coords, pad = "axes fraction", (6.0 if pad is None else pad)
    opts = dict(xycoords=coords, textcoords="offset points", ha="center", va="top", fontsize=CAPTION, fontfamily=ROMAN,
                math_fontfamily="stix", annotation_clip=False)
    if span:  # an invisible stand-in keeps the height in the layout
        ax.annotate("(a)", xy=(0.5, 0.0), xytext=(0.0, -pad), alpha=0.0, **opts)
    note = ax.annotate(text, xy=(x, 0.0), xytext=(0.0, -pad), **opts)
    note.set_in_layout(not span)
    return note


def align_subcaptions(fig, notes):
    """Put the sub-captions of one row of panels on a common baseline.

    A sub-caption hangs below the label of its x-axis, so that a label with
    sub- and superscripts pushes it lower than its neighbours; all captions
    are moved down to the lowest one.
    """
    fig.canvas.draw()
    tops = [note.get_window_extent().y1 for note in notes]
    for note, top in zip(notes, tops):
        dx, dy = note.xyann
        note.xyann = (dx, dy - (top - min(tops)) * 72.0 / fig.dpi)


def key(ax, *args, outside=True, **kw):
    """Key in the manner of the reference: no frame, the sample after the right-aligned text."""
    opts = dict(markerfirst=False)
    if outside:
        opts.update(loc="center left", bbox_to_anchor=(1.03, 0.5), borderaxespad=0.0)
    else:  # inside the axes: an opaque backing keeps the grid lines out of the lettering
        opts.update(frameon=True, framealpha=1.0, facecolor="white", edgecolor="none", borderpad=0.2)
    opts.update(kw)
    return _right_aligned(ax.legend(*args, **opts))


def _right_aligned(leg):
    for text in leg.get_texts():
        text.set_multialignment("right")
    if leg.get_title().get_text():
        leg.get_title().set_fontsize(FONT)
        leg._legend_box.align = "right"
    return leg


def figkey(fig, handles, labels=None, **kw):
    """One key for all panels of a figure, in the right margin."""
    opts = dict(loc="outside right center", markerfirst=False, borderaxespad=0.0)
    opts.update(kw)
    if labels is None:
        return _right_aligned(fig.legend(handles=handles, **opts))
    return _right_aligned(fig.legend(handles, labels, **opts))


def mk(style, fill=True, line=True, **kw):
    """Plot keywords of a series: thin line and a filled (or open) marker in the series colour."""
    st = STYLE[style] if isinstance(style, str) else style
    opts = dict(color=st["color"], marker=st["marker"], ms=st.get("ms", MS), mec=st["color"], mew=0.5,
                mfc=st["color"] if fill else "white", ls=st.get("ls", "-") if line else "none", lw=LW)
    opts.update(kw)
    return opts


def model_line(ax, x, y, model, markevery=None, **kw):
    """Plot a curve with the fixed style of a closure."""
    opts = mk(model, label=STYLE[model]["label"])
    if markevery is None:
        opts.update(marker="none")
    else:
        opts.update(markevery=markevery)
    opts.update(kw)
    return ax.plot(x, y, **opts)
