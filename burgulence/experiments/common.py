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
INK = "#191919"        # primary ink: text, reference (DNS) curves
INK2 = "#666666"       # secondary ink: axis labels, reference lines
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

# One colour per closure, fixed throughout the paper (colour follows the
# entity).  Marker and dash pattern repeat the identity for greyscale print.
STYLE = {
    "none":  dict(color="#257de0", marker="o", ls="-",              label="No model"),
    "smag":  dict(color="#f47230", marker="s", ls=(0, (5, 1.5)),    label="Smagorinsky"),
    "dsmag": dict(color="#00b894", marker="^", ls="-",              label="Dynamic Smagorinsky"),
    "dwl":   dict(color="#f2a600", marker="D", ls=(0, (3, 1, 1, 1)), label="Dynamic Wong\u2013Lilly"),
    "tke":   dict(color="#ee7fac", marker="v", ls=(0, (1, 1)),      label="Deardorff TKE"),
    "dgrad": dict(color="#008a17", marker="P", ls=(0, (6, 1.5, 1, 1.5, 1, 1.5)), label="Dynamic mixed"),
    "grad":  dict(color="#6a4ce2", marker="X", ls=(0, (2, 2)),      label="Gradient"),
    "weno5": dict(color="#ec4647", marker="*", ls=(0, (4, 1, 1, 1, 1, 1)), label="WENO5 (implicit LES)"),
}
SHORT = {"none": "None", "smag": "Smag", "dsmag": "DSmag", "dwl": "DWL", "tke": "TKE", "dgrad": "DMix",
         "grad": "Grad", "weno5": "WENO5"}
# sequential (single-hue) ramp for ordered quantities such as resolution or time
BLUES = ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e")
ORANGES = ("#f9b48f", "#f47230", "#b8501c")


def setup_matplotlib():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": 8.0,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "legend.fontsize": 7.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "grid.linestyle": "-",
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.5,
        "ytick.minor.size": 1.5,
        "lines.linewidth": 1.3,
        "lines.markersize": 4.5,
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
        "legend.frameon": False,
        "legend.handlelength": 2.6,
        "legend.borderaxespad": 0.3,
        "legend.labelspacing": 0.35,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    return plt


def savefig(fig, name):
    """Write a figure as vector PDF (for LaTeX) and PNG (for quick inspection)."""
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=200)
    import matplotlib.pyplot as plt

    plt.close(fig)


def panel_label(ax, text, x=0.0, y=1.03):
    """Panel tag such as '(a)' above the top-left corner of an axes."""
    ax.text(x, y, text, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.5, fontweight="bold", color=INK)


def model_line(ax, x, y, model, markevery=None, **kw):
    """Plot a curve with the fixed style of a closure."""
    st = STYLE[model]
    opts = dict(color=st["color"], ls=st["ls"], label=st["label"])
    if markevery is not None:
        opts.update(marker=st["marker"], markevery=markevery, markeredgecolor="white", markeredgewidth=0.6)
    opts.update(kw)
    return ax.plot(x, y, **opts)
