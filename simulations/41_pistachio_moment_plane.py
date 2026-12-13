"""The pistachio pieces on the detection-limit plane of script 40.

Every piece of the aromatic (level 2) and strong-aromatic (level 3) sets of the pistachio map (scripts 37 and 39) is
placed at its pair term G and its mean number of sites mu = lam a, with lam the density of the design levels that
search it (lam_A for level 2, lam_S for level 3). The closed-form limits mu_P(G) = (1 - (1 - P)^(1 - G)) / (1 - G)
for P = 0.5, 0.9 and 0.99 divide the plane: a piece above the curve for P is found with probability at least P when
it stands alone (for a level-3 piece, once its parent is found). Each point is coloured by the share of the 50
shifted replicates in which the piece was found.

Reads results/ir_pistachio_hiposa_components.csv and results/ir_pistachio_hiposa_components_summary.csv.
Writes pistachio_moment_plane.csv (counts per region) and pistachio_moment_plane.png in the current directory.

Usage: python simulations/41_pistachio_moment_plane.py
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
C = pd.read_csv(RES / "ir_pistachio_hiposa_components.csv")
Q = pd.read_csv(RES / "ir_pistachio_hiposa_components_summary.csv").iloc[0]
LAM = {2: Q.lam_aromatic, 3: Q.lam_strong}
mu_P = lambda P, G: (1 - (1 - P) ** (1 - G)) / (1 - G)

rows = []
for lev in (2, 3):
    g = C[C.level == lev].copy(); g["mu"] = LAM[lev] * g.area
    # for level 3 compare with the find rate given the parent: divide out the parent's predicted probability
    for P in (0.5, 0.9, 0.99):
        above = g.mu >= mu_P(P, np.minimum(g.shape_G, 0.999))
        rows.append(dict(level=lev, P=P, pieces=len(g), pieces_above=int(above.sum()),
                         area_share_above=g.area[above].sum() / g.area.sum(),
                         found_above_mean=g.observed[above].mean() if above.any() else np.nan,
                         found_above_min=g.observed[above].min() if above.any() else np.nan,
                         found_below_mean=g.observed[~above].mean()))
T = pd.DataFrame(rows); T.to_csv("pistachio_moment_plane.csv", index=False)
print(T.round(3).to_string(index=False))

# Methods:
# 1. Pieces: 4-connected components of the aromatic and strong-aromatic levels of the pistachio map.
# 2. mu = lam * area with lam the density of the design levels that search the piece; G = mean design pair
#    correlation over pairs of points in the piece (script 39).
# 3. Curves: closed-form sites needed for find probability P = 0.5, 0.9, 0.99 (script 40).
# 4. Colour: share of 50 shifted replicates of the staged search in which the piece was found.
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300,
                     "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False})
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.5), sharey=True, gridspec_kw=dict(wspace=0.08))
Gx = np.linspace(0, 0.995, 300)
for ax, lev, title in ((axs[0], 2, "Aromatic"), (axs[1], 3, "Strong aromatic")):
    g = C[C.level == lev].sort_values("observed"); mu = LAM[lev] * g.area
    ax.fill_between(Gx, mu_P(0.9, Gx), 200, color="#e8f1e4", lw=0)
    for P, ls in ((0.5, ":"), (0.9, "--"), (0.99, "-")):
        ax.plot(Gx, mu_P(P, Gx), ls, color="#333333", lw=0.9, label=f"P = {P}")
    sc = ax.scatter(np.minimum(g.shape_G, 0.995), mu, c=g.observed, cmap="viridis", vmin=0, vmax=1,
                    s=6 + 30 * np.sqrt(g.area / g.area.max()), edgecolors="none", alpha=0.9)
    ax.set_yscale("log"); ax.set_xlim(-0.02, 1.0); ax.set_ylim(0.005, 200)
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("pair term G (0 compact, → 1 long or bent)")
    t9 = T[(T.level == lev) & (T.P == 0.9)].iloc[0]
    ax.set_title(f"{title}: {int(t9.pieces_above)} of {int(t9.pieces)} above 0.9")
axs[0].set_ylabel("expected sites in the piece, μ = λa")
axs[0].legend(loc="upper left", title="detection limit", title_fontsize=8)
axs[0].text(0.5, 60, "found with P ≥ 0.9 if alone", ha="center", fontsize=7, color="#4c7a3d")
cb = fig.colorbar(sc, ax=axs, fraction=0.03, pad=0.02); cb.set_label("share of replicates found")
fig.savefig("pistachio_moment_plane.png"); plt.close(fig)
