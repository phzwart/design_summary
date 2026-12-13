"""One staged search on the pistachio aromatic-ring (lignin) levels with a periodic HiPoSa design.

Design: hierarchical Poisson-disk sampling (HiPoSa, PoissonTiler) on a periodic tile of 92 by 92 pixels (920
micrometres), repeated three by three over the 274 by 276 pixel map. Minimum distances 22.6 pixels (226 micrometres) down to 1 pixel by 1/sqrt(2): ten levels.
The coarsest level is set so that at least 40 of its sites fall on the map (a 32 pixel start gave 36).

Levels of the sample come from script 33 (results/ir_pistachio_lignin_levels.npz): 1 tissue, 2 aromatic, 3 strong
aromatic; every label is read from the pixel a site falls in.

Search: all coarsest-level sites are measured. At each finer design level the newly available sites that are Delaunay
neighbours of a measured site at or above the triggering level are measured, and the front grows until no new site
lies at or above that level. Triggering level by design level: tissue for levels 1-3 (spacing 16-8 pixels), aromatic
for 4-6 (5.7-2.8), strong aromatic for 7-9 (2-1).

Writes ir_pistachio_hiposa_single.csv (per design level), ir_pistachio_hiposa_single_summary.csv and
ir_pistachio_hiposa_single.png in the current directory.

Usage: python simulations/34_ir_pistachio_hiposa_single.py <folder holding the hiposa package> [seed]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy.spatial import Delaunay

sys.path.insert(0, sys.argv[1])
from hiposa import PoissonTiler  # noqa: E402

SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 7
SPACINGS = [32.0 / np.sqrt(2) ** (j + 1) for j in range(10)]
T_LEVEL = [0, 1, 1, 1, 2, 2, 2, 3, 3, 3]
z = np.load(pathlib.Path(__file__).resolve().parents[1] / "results" / "ir_pistachio_lignin_levels.npz")
L1, L2, L3 = z["L1"], z["L2"], z["L3"]
NY, NX = L1.shape
DEPTH = L1.astype(int) + L2 + L3

np.random.seed(SEED)
tiler = PoissonTiler(tile_size=92.0, spacings=SPACINGS)
pts, lvl = tiler.get_points_in_region([(0, 276), (0, 276)], add_corners=False, n_processes=1)
lvl = lvl.astype(int)
keep = (pts[:, 0] < NX) & (pts[:, 1] < NY) & (pts[:, 0] >= 0) & (pts[:, 1] >= 0)
pts, lvl = pts[keep], lvl[keep]
order = np.argsort(lvl, kind="stable"); pts, lvl = pts[order], lvl[order]
nlev = [int((lvl <= l).sum()) for l in range(len(SPACINGS))]
print("sites per design level:", np.bincount(lvl).tolist(), "; coarsest level on the map:", nlev[0])
assert nlev[0] >= 40, "coarsest level has fewer than 40 sites on the map"

depth = DEPTH[np.clip(pts[:, 1].astype(int), 0, NY - 1), np.clip(pts[:, 0].astype(int), 0, NX - 1)]
meas = np.zeros(len(pts), bool); meas[:nlev[0]] = True
rows = [dict(design_level=0, spacing_px=SPACINGS[0], trigger_level=0, sites_available=nlev[0],
             sites_added=nlev[0], added_inside_trigger=int((depth[:nlev[0]] >= 1).sum()))]
for l in range(1, len(SPACINGS)):
    t = T_LEVEL[l]
    ip, ind = Delaunay(pts[:nlev[l]]).vertex_neighbor_vertices
    before = meas.copy()
    front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
    while len(front):
        cand = np.unique(np.concatenate([ind[ip[i]:ip[i + 1]] for i in front])); new = cand[~meas[cand]]
        meas[new] = True; front = new[depth[new] >= t]
    newly = meas & ~before
    rows.append(dict(design_level=l, spacing_px=SPACINGS[l], trigger_level=t, sites_available=nlev[l] - nlev[l - 1],
                     sites_added=int(newly.sum()), added_inside_trigger=int((newly & (depth >= t)).sum())))
R = pd.DataFrame(rows); R.to_csv("ir_pistachio_hiposa_single.csv", index=False)
print(R.round(2).to_string(index=False))

S = dict(seed=SEED, sites_full_design=len(pts), sites_measured=int(meas.sum()),
         share_measured=meas.mean(), map_pixels=NX * NY)
for k in (1, 2, 3):
    sel = depth >= k
    S[f"level{k}_sites"] = int(sel.sum()); S[f"level{k}_recall"] = (sel & meas).sum() / max(sel.sum(), 1)
lab = {}
from scipy import ndimage as ndi  # noqa: E402
lab3, n3 = ndi.label(L3)
hit = np.unique(lab3[np.clip(pts[meas, 1].astype(int), 0, NY - 1), np.clip(pts[meas, 0].astype(int), 0, NX - 1)])
sizes = ndi.sum(L3, lab3, range(1, n3 + 1))
found = np.isin(np.arange(1, n3 + 1), hit)
S["level3_pieces"] = int(n3); S["level3_pieces_found"] = int(found.sum())
S["level3_area_in_found_pieces"] = float(sizes[found].sum() / sizes.sum())
pd.DataFrame([S]).to_csv("ir_pistachio_hiposa_single_summary.csv", index=False)
for k, v in S.items(): print(f"{k:30s} {v:.3f}" if isinstance(v, float) else f"{k:30s} {v}")

# Methods:
# 1. Levels: tissue, aromatic ring (upper 40 % of tissue) and strong aromatic (upper 30 % of that), per pixel.
# 2. One periodic HiPoSa design (92 pixel tile), ten levels from 22.6 down to 1 pixel (10 micrometre pixels), cropped to the map.
# 3. Staged search: coarsest level measured everywhere; finer levels added only as Delaunay neighbours of measured
#    sites at or above the triggering level, front grown until no new site qualifies.
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "savefig.dpi": 300,
                     "savefig.bbox": "tight", "legend.frameon": False, "legend.fontsize": 8})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 4.0), gridspec_kw=dict(wspace=0.08))
cm = ListedColormap(["#f4f4f4", "#c6dbef", "#6baed6", "#08306b"])
for ax_, sel, title in ((a, np.ones(len(pts), bool), f"Full design: {len(pts)} sites"),
                        (b, meas, f"Staged search: {int(meas.sum())} sites")):
    ax_.imshow(DEPTH, cmap=cm, vmin=-0.5, vmax=3.5, interpolation="nearest")
    ax_.scatter(pts[sel, 0], pts[sel, 1], s=0.3, c="#d62728", lw=0)
    ax_.scatter(pts[:nlev[0], 0], pts[:nlev[0], 1], s=8, facecolors="none", edgecolors="k", lw=0.6)
    ax_.set_xticks([]); ax_.set_yticks([]); ax_.set_title(title)
handles = [plt.Line2D([], [], marker="s", ls="", ms=6, mfc=c, mec="#888888", mew=0.3, label=t_)
           for c, t_ in zip(["#f4f4f4", "#c6dbef", "#6baed6", "#08306b"],
                            ["background", "tissue", "aromatic", "strong aromatic"])]
handles.append(plt.Line2D([], [], marker="o", ls="", ms=4, mfc="none", mec="k", label=f"coarsest level ({nlev[0]})"))
fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02), handletextpad=0.3)
fig.savefig("ir_pistachio_hiposa_single.png"); plt.close(fig)
