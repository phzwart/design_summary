"""Figure 2: hit probability of a ball against its radius, maximal Poisson-disk designs, d = 1 to 6.

Reads results/pfind_approximations_hardcore.csv (d = 1 to 3, script 01) and
results/highdim_pfind_approximations.csv (d = 4 to 6, script 04); writes hit_curves_by_dimension.png
and hit_curves_by_dimension.csv in the current directory.

Usage: python simulations/17_hit_curves_figure.py [results_dir]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RES = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / "results"

lo = pd.read_csv(RES / "pfind_approximations_hardcore.csv")
hi = pd.read_csv(RES / "highdim_pfind_approximations.csv")
lo = lo[np.isclose(lo.f, 1.0)][["d", "r", "truth"]]          # every site inside the ball is detected
hi = hi[np.isclose(hi.q, 1.0)][["d", "r", "truth"]]
curves = pd.concat([lo, hi]).rename(columns={"truth": "hit_probability"}).sort_values(["d", "r"])
curves.to_csv("hit_curves_by_dimension.csv", index=False)

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
                     "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(figsize=(3.5, 2.7))
ramp = plt.cm.Blues(np.linspace(0.35, 0.95, 6))             # one hue, light to dark with dimension
for d, col in zip(range(1, 7), ramp):
    g = curves[curves.d == d]
    ax.plot(g.r, g.hit_probability, "-o", color=col, lw=1.2, ms=2.5, label=f"$d={d}$")
for x, lab in ((0.5, r"$r_{\mathrm{P}}/2$"), (1 / np.sqrt(3), r"$0.577\,r_{\mathrm{P}}$")):
    ax.axvline(x, color="0.6", lw=0.6, ls=":", zorder=0)
    ax.text(x, 1.03, lab, ha="right" if x == 0.5 else "left", va="bottom", fontsize=7, color="0.35")
ax.set_xlim(0.05, 1.15); ax.set_ylim(0, 1.02); ax.margins(0.04)
ax.set_xlabel(r"ball radius, in units of $r_{\mathrm{P}}$"); ax.set_ylabel("hit probability")
ax.legend(loc="lower right", ncol=1, handlelength=1.4, labelspacing=0.25, borderaxespad=0.3)

# Methods:
# 1. Maximal Poisson-disk designs with minimum site distance r_P are generated on periodic boxes in one to six dimensions.
# 2. A ball of given radius is placed uniformly at random; a hit is a ball that holds at least one site.
# 3. The hit probability is the share of placements with a hit, over the designs and placements of the simulation.
# 4. Dotted lines mark the radii up to which the one-term and two-term forms are exact.
fig.savefig("hit_curves_by_dimension.png")
