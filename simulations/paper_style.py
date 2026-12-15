"""One style for every figure of the paper (J. Appl. Cryst.).

Widths follow the journal: one column 88 mm; a full page width of two columns is taken as 180 mm. Figures are drawn
at their printed width, so that text prints at the size set here: 8 pt for labels and titles, 7 pt for legends,
annotations and ticks, bold 9 pt panel letters. Bitmaps are saved at 600 dpi, as the journal asks.

Colours have fixed roles across all figures:
  MEASURED   sites measured at the level shown          SKIPPED  sites of the level left unmeasured
  EARLIER    sites measured at an earlier level         INK      text, outlines, sites in a plain design
  LEVELS     nesting levels 1, 2, 3 (light to dark)     MISSED   a feature missed
  CAT        two to five compared series (Okabe-Ito, safe for colour-blind readers; used with markers or labels)
  RAMP(n)    an ordered series, such as dimensions or confidence levels (light end dark enough to read on white)
"""
import matplotlib as mpl

MM = 1 / 25.4
COL1 = 88 * MM            # one column
COL2 = 180 * MM           # full page width

INK = "#222222"
GREY = "#6B6B6B"          # annotations, reference lines
MEASURED = "#D55E00"
EARLIER = "#7A7A7A"
SKIPPED = "#CFCFCF"
MISSED = "#B8B8B8"
LEVELS = ["#D6E4F2", "#93B5DA", "#3B6FB6"]
HIT = LEVELS[2]
CAT = {"blue": "#0072B2", "orange": "#E69F00", "vermillion": "#D55E00", "grey": "#6B6B6B", "green": "#009E73",
       "sky": "#56B4E9"}


def RAMP(n):
    """n colours from a single-hue blue ramp whose light end still reaches about 3:1 on white."""
    cmap = mpl.colormaps["Blues"]
    return [cmap(0.45 + 0.55 * i / max(1, n - 1)) for i in range(n)]


def apply():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
        "mathtext.bf": "Liberation Sans:bold",
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7, "legend.title_fontsize": 7,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.titleweight": "regular", "axes.titlelocation": "left", "axes.titlepad": 3,
        "axes.linewidth": 0.6, "axes.edgecolor": INK, "axes.labelcolor": INK, "axes.labelpad": 2,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.color": INK, "ytick.color": INK, "text.color": INK,
        "lines.linewidth": 1.2, "lines.markersize": 3.5,
        "legend.frameon": False, "legend.handlelength": 1.6, "legend.borderaxespad": 0.2,
        "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def letter(ax, s, dx=-0.02, dy=1.0, fig=None):
    """Bold panel letter at the top-left corner, outside the axes (in figure-relative offset from the axes box)."""
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")


def frame_box(ax, color="#888888", lw=0.5):
    """Map or schematic panel: thin grey box, no ticks."""
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(lw); s.set_color(color)
