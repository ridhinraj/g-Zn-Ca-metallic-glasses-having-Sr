"""Matplotlib style for Journal of Non-Crystalline Solids (Elsevier) artwork.

Elsevier artwork specification implemented here
-----------------------------------------------
Column widths (Elsevier "Artwork sizing"):
    minimal       30 mm  ( 85 pt)
    single column 90 mm  (255 pt)
    1.5 column   140 mm  (397 pt)
    double column190 mm  (539 pt)
Resolution (Elsevier "Artwork types" / artwork FAQ):
    line art            1000 dpi
    combination art      500 dpi
    halftone             300 dpi
Line width: recommended minimum 0.25 pt (absolute minimum 0.1 pt).
Colour mode: RGB preferred.
Fonts: a sans-serif face at a finished size of about 7 pt, never below 6 pt
for subscripts. Arial is Elsevier's usual recommendation; Liberation Sans is
metrically identical to Arial and is what is installed here.

Figures are written twice: a vector PDF (preferred by the JNCS guide for
vector drawings) and a PNG at the resolution for its artwork class.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MM = 1.0 / 25.4
W_MIN, W_SINGLE, W_1P5, W_DOUBLE = 30 * MM, 90 * MM, 140 * MM, 190 * MM
DPI_LINE, DPI_COMBI, DPI_HALFTONE = 1000, 500, 300

FONT = "Liberation Sans"          # Arial-metric substitute
BASE_PT = 7.0                     # finished text size
LW = 0.5                          # data lines (>= 0.25 pt minimum)
AXLW = 0.4                        # axes/spines/ticks

# Colour-blind-safe sequence; every series also gets a distinct marker and
# dash pattern so the figures survive greyscale printing.
COLORS = ["#000000", "#0072B2", "#D55E00", "#009E73",
          "#CC79A7", "#56B4E9", "#E69F00"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
DASHES = [(), (4, 1.5), (1, 1.2), (5, 1.2, 1, 1.2),
          (3, 1, 3, 1), (6, 1.5), (1.5, 1.5)]


def apply():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [FONT, "DejaVu Sans"],
        "font.size": BASE_PT,
        "axes.labelsize": BASE_PT,
        "axes.titlesize": BASE_PT,
        "xtick.labelsize": BASE_PT - 0.5,
        "ytick.labelsize": BASE_PT - 0.5,
        "legend.fontsize": BASE_PT - 0.5,
        "axes.linewidth": AXLW,
        "lines.linewidth": LW,
        "lines.markersize": 2.6,
        "lines.markeredgewidth": 0.4,
        "patch.linewidth": AXLW,
        "grid.linewidth": 0.3,
        "xtick.major.width": AXLW, "ytick.major.width": AXLW,
        "xtick.minor.width": 0.3, "ytick.minor.width": 0.3,
        "xtick.major.size": 2.0, "ytick.major.size": 2.0,
        "xtick.minor.size": 1.1, "ytick.minor.size": 1.1,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "axes.grid": False,
        "legend.frameon": False,
        "legend.handlelength": 2.0,
        "legend.labelspacing": 0.25,
        "legend.borderpad": 0.2,
        "legend.handletextpad": 0.5,
        "errorbar.capsize": 1.3,
        "savefig.bbox": "standard",   # keep the exact canvas size
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "pdf.fonttype": 42,      # embed TrueType, keeps text editable
        "ps.fonttype": 42,
        "pdf.compression": 9,
    })


def figure(width=W_SINGLE, height=None, **kw):
    if height is None:
        height = width * 0.72
    return plt.subplots(figsize=(width, height), **kw)


def panel_label(ax, text, dx=0.025, dy=0.975, **kw):
    """Panel letter drawn INSIDE the axes, so nothing is clipped when the
    figure is written at its exact physical width (no tight bbox)."""
    ax.text(dx, dy, text, transform=ax.transAxes,
            fontsize=BASE_PT + 0.5, fontweight="bold",
            va="top", ha="left", zorder=10, **kw)


def save(fig, stem, kind="line", outdir="/home/claude/out"):
    """Write <stem>.pdf (vector) and <stem>.png at the Elsevier dpi for `kind`."""
    dpi = {"line": DPI_LINE, "combination": DPI_COMBI,
           "halftone": DPI_HALFTONE}[kind]
    # bbox_inches is left unset so the written file is exactly the figure's
    # physical size (90 / 140 / 190 mm) at the Elsevier dpi for its class.
    fig.savefig(f"{outdir}/{stem}.pdf", bbox_inches=None)
    fig.savefig(f"{outdir}/{stem}.png", dpi=dpi, bbox_inches=None)
    plt.close(fig)
    return dpi
