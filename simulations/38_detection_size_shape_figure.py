"""An intuitive view of the detection limit: size and shape against the chance of being found.

a  A patch of a Poisson-disk design (spacing r) with a disc and a thin bent tube of the same area (1.5 r^2).
b  Chance of being found against area in units of r^2 for compact (disc) and thin (random-walk tube) shapes, from
   script 36 (simulation points, matched-binomial lines); the 90 % line and the areas at which each crosses it.
c  The pistachio strong-aromatic pieces (scripts 33 and 35) on the same axes: area expressed in units of the effective
   spacing of the stage that searches them, r_eff = sqrt(0.684 / lam_S), binned by area; share of 50 shifted
   replicates in which a piece was found. Pieces are split by the gap to the nearest other strong-aromatic pixel:
   isolated (6 pixels, about two spacings, or more) against crowded (under 3 pixels), since the search densifies
   around every piece it finds and so reaches close neighbours at a finer spacing. For the isolated pieces the mean
   prediction of their own size and shape (matched binomial, times the parent's probability) is drawn as well.

Reads results/shape_series_hit_curves.csv, results/shape_series_detection_limits.csv, results/ir_pistachio_lignin_levels.npz,
results/ir_pistachio_hiposa_components.csv and results/ir_pistachio_hiposa_components_summary.csv.
Writes detection_size_shape.csv (the numbers quoted with the figure) and detection_size_shape.png in the current
directory.

Usage: python simulations/38_detection_size_shape_figure.py
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle
from scipy.spatial import cKDTree

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
S = pd.read_csv(RES / "shape_series_hit_curves.csv"); D = pd.read_csv(RES / "shape_series_detection_limits.csv")
C = pd.read_csv(RES / "ir_pistachio_hiposa_components.csv"); Q = pd.read_csv(RES / "ir_pistachio_hiposa_components_summary.csv").iloc[0]
RHO = 0.6836                                         # sites per r^2 of the maximal design (script 36)
rng = np.random.default_rng(3)

# a: a small maximal Poisson-disk patch by dart throwing
pts = np.empty((0, 2))
for _ in range(60):
    c = rng.random((4000, 2)) * 9
    for p in c:
        if not len(pts) or cKDTree(pts).query(p)[0] >= 1.0: pts = np.vstack([pts, p])
area = 1.5; rd = np.sqrt(area / np.pi)
n = int(round((area - np.pi * 0.06 ** 2) / (2 * 0.06 * 0.06))) + 1
ang = np.cumsum(rng.normal(0, 0.25, n - 1)) + 0.3
tube = np.vstack([[0, 0], np.cumsum(0.06 * np.stack([np.cos(ang), np.sin(ang)], 1), 0)]); tube = tube - tube.mean(0)

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300,
                     "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False})
# Methods:
# 1. a: maximal Poisson-disk patch (minimum distance r = 1) with a disc and a thin bent tube of equal area 1.5 r^2.
# 2. b: simulated chance of at least one site in a disc or a thin random-walk tube against area/r^2 (script 36),
#    with matched-binomial lines and the areas at which each reaches 0.9.
# 3. c: pistachio strong-aromatic pieces, area in units of the effective spacing of their search stage, split by
#    the gap to the nearest other piece (isolated >= 6 px, crowded < 3 px), binned by area; share found over 50
#    replicates, and for isolated pieces the mean predicted share from their own size and shape.
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[0.85, 1, 1], wspace=0.35))
a.scatter(pts[:, 0], pts[:, 1], s=7, c="#444444", lw=0)
a.add_patch(Circle((2.6, 6.4), rd, color="#4c78a8", alpha=0.85, lw=0))
a.plot(tube[:, 0] + 6.2, tube[:, 1] + 2.6, color="#e45756", lw=2.2, solid_capstyle="round")
a.plot([0.6, 1.6], [0.35, 0.35], color="k", lw=1); a.text(1.1, 0.5, "$r_P$", ha="center", va="bottom", fontsize=8)
a.set_xlim(0, 9); a.set_ylim(0, 9); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
for sp in a.spines.values(): sp.set_visible(True); sp.set_color("#bbbbbb")
a.set_title("Sites at spacing $r_P$; blob and\nstreak of equal area", fontsize=8.5)

col = {"disc": "#4c78a8", "spaghetti": "#e45756"}; lab = {"disc": "round blob", "spaghetti": "thin streak"}
for fam in ("disc", "spaghetti"):
    g = S[S.family == fam]; x = g.area
    b.plot(x, g.predicted, "-", color=col[fam], lw=1.3, label=lab[fam])
    b.plot(x, g.simulated, "o", color=col[fam], ms=3, mfc="white", mew=0.9)
    lim = D[(D.family == fam) & (D.P == 0.9)].iloc[0].mu_sim / RHO
    b.plot([lim, lim], [0, 0.9], ":", color=col[fam], lw=1)
    b.text(lim, 0.03, f"{lim:.1f}", color=col[fam], ha="center", fontsize=7.5,
           bbox=dict(fc="white", ec="none", pad=0.5))
b.axhline(0.9, color="#888888", lw=0.7, ls="--"); b.text(0.11, 0.915, "90 %", fontsize=7, color="#666666")
b.set_xscale("log"); b.set_xlim(0.1, 20); b.set_ylim(0, 1.02)
b.set_xlabel("area of the feature (in $r_P^2$)"); b.set_ylabel("chance of being found")
b.set_title("A streak needs more area", fontsize=8.5); b.legend(loc="center right", bbox_to_anchor=(1.0, 0.38))

from scipy import ndimage as ndi  # noqa: E402
r_eff2 = RHO / Q.lam_strong                       # effective spacing squared, pixels
L3 = np.load(RES / "ir_pistachio_lignin_levels.npz")["L3"]; lab, n3 = ndi.label(L3)
g3 = C[C.level == 3].reset_index(drop=True).assign(ar=lambda d: d.area / r_eff2)
assert n3 == len(g3)
gap = np.array([ndi.distance_transform_edt(~((lab > 0) & (lab != k)))[lab == k].min() for k in range(1, n3 + 1)])
g3["gap"] = gap
edges = np.geomspace(g3.ar.min() * 0.99, g3.ar.max() * 1.01, 9)


def binned(h, col_):
    idx = np.digitize(h.ar, edges); xs, ys = [], []
    for k in np.unique(idx):
        m = h[idx == k]
        if len(m) >= 3: xs.append(np.exp(np.log(m.ar).mean())); ys.append(m[col_].mean())
    return xs, ys


iso, crowd = g3[g3.gap >= 6], g3[g3.gap < 3]
x, y = binned(crowd, "observed"); c.plot(x, y, "s-", color="#f58518", ms=3.5, lw=0.8, label=f"crowded, found ({len(crowd)})")
x, y = binned(iso, "observed"); c.plot(x, y, "o-", color="#4c78a8", ms=4, lw=0.8, label=f"isolated, found ({len(iso)})")
x, y = binned(iso, "predicted_isolated"); c.plot(x, y, "--", color="#4c78a8", lw=1.2, label="isolated, predicted")
print("isolated pieces:", len(iso), "found", round(iso.observed.mean(), 3), "predicted", round(iso.predicted_isolated.mean(), 3),
      "; crowded:", len(crowd), "found", round(crowd.observed.mean(), 3), "predicted", round(crowd.predicted_isolated.mean(), 3))
for fam in ("disc", "spaghetti"):
    g = S[S.family == fam]; c.plot(g.area, g.predicted, "-", color=col[fam], lw=0.8, alpha=0.35,
                                   label="curves of (b)" if fam == "disc" else None)
c.axhline(0.9, color="#888888", lw=0.7, ls="--")
c.set_xscale("log"); c.set_xlim(0.1, 20); c.set_ylim(0, 1.02)
c.set_xlabel(f"area of the piece (in $r_{{eff}}^2$, $r_{{eff}}$ = {np.sqrt(r_eff2) * 10:.0f} µm)")
c.set_title("Pistachio lignin pieces", fontsize=8.5); c.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7)
for ax_, l_ in ((a, "a"), (b, "b"), (c, "c")):
    ax_.text(-0.02 if ax_ is a else -0.16, 1.30 if ax_ is a else 1.04, l_, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig("detection_size_shape.png"); plt.close(fig)
lim = {f: D[(D.family == f) & (D.P == 0.9)].iloc[0].mu_sim / RHO for f in ("disc", "spaghetti")}
pd.DataFrame([dict(effective_spacing_px=np.sqrt(r_eff2), area90_disc_r2=lim["disc"], area90_thin_r2=lim["spaghetti"],
                   isolated_pieces=len(iso), isolated_found=iso.observed.mean(), isolated_predicted=iso.predicted_isolated.mean(),
                   crowded_pieces=len(crowd), crowded_found=crowd.observed.mean(), crowded_predicted=crowd.predicted_isolated.mean(),
                   largest_gap_shape_series=(S.predicted - S.simulated).abs().max())]).to_csv("detection_size_shape.csv", index=False)
print("effective spacing of the strong-aromatic stage:", round(np.sqrt(r_eff2), 2), "px")
