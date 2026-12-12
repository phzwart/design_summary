"""Replay of a staged search on a measured infrared map with three nested levels defined in advance.

Map: infrared map of a microbialite, 29 by 42 pixels of 1 micrometre. The two band maps that define the levels
(total integrated absorbance and amide II height) are stored in results/ir_map_band_maps.npz; with the path of the
apparent-absorbance cube (BP-area.npz) as argument they are recomputed from the spectra and written again.
Levels, fixed before the replay:
  level 1  total integrated absorbance over 900-1850 cm-1 in the upper 60 % of all pixels (foreground);
  level 2  amide II height (maximum over 1500-1580 cm-1 above a straight baseline between 1480 and 1800 cm-1)
           in the upper 40 % of level 1;
  level 3  amide II height in the upper 30 % of level 2.
Design: nested maximal Poisson-disk levels with minimum distances 6.8 micrometres down to 0.85 by 1/sqrt(2) (seven
levels), drawn on a periodic 42 by 42 box and cropped to the map; a site reads the class of the pixel it falls in.
Schedule, fixed before the replay: design level 0 is measured in full; levels 1-2 are measured at the contact
(Delaunay) neighbours of sites inside level 1, levels 3-4 at the neighbours of sites inside level 2, levels 5-6 at
the neighbours of sites inside level 3, each repeated within the level until no new site inside appears.

Recorded per design: sites measured per level and in total, against all sites of the finest level; the share of the
finest-level sites inside level 3 that were measured; and two predictions for the number of sites: the leading
term (new sites of each level expected inside its region, from the areas) and the same plus a rim term
0.80 x perimeter / minimum distance, with the constant taken from the nested-disc sweep (script 21), unfitted here.
A third value replaces 0.80 by rho (1 - 1/k^2) = 0.342, the site density times the share of sites that are new at
a level of a sqrt(2) ladder; this form was written down after the replay had been seen.

Writes ir_map_levels.csv, ir_map_staged_replay.csv, ir_map_staged_replay_summary.csv, ir_map_staged_replay.png.

Usage: python simulations/24_ir_map_staged_replay.py [/path/to/BP-area.npz]
"""
import pathlib
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy import ndimage as ndi
from scipy.spatial import cKDTree, Delaunay

rng = np.random.default_rng(20261211)
RADII = [6.8 / np.sqrt(2) ** j for j in range(7)]
T_LEVEL = [0, 1, 1, 2, 2, 3, 3]            # nested level whose sites trigger refinement at each design level
C_RIM = 0.80                                # rim constant from the nested-disc sweep
C_NEW = 0.684 * (1 - 1 / 2)                 # site density times the share of new sites per level, sqrt(2) ladder
NDES = 200
LBOX = 42.0

# ---------------------------------------------------------------- levels from the map
BANDS = pathlib.Path(__file__).resolve().parents[1] / "results" / "ir_map_band_maps.npz"
if len(sys.argv) > 1:
    z = np.load(sys.argv[1])
    cube = np.asarray(z["data_cube"], float); wn = np.asarray(z["wavenumbers"], float)
    order = np.argsort(wn); wn = wn[order]; A = np.moveaxis(cube, 0, -1)[..., order]
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    m = (wn >= 900) & (wn <= 1850)
    total = trap(A[..., m], wn[m], axis=-1)
    mb = (wn >= 1500) & (wn <= 1580)
    y0 = A[..., np.abs(wn - 1480) <= 8].mean(-1); y1 = A[..., np.abs(wn - 1800) <= 8].mean(-1)
    amide2 = (A[..., mb] - (y0[..., None] + (y1 - y0)[..., None] * (wn[mb] - 1480) / 320)).max(-1)
    np.savez_compressed("ir_map_band_maps.npz", total_integrated_absorbance=total, amide2_height=amide2)
else:
    zb = np.load(BANDS)
    total, amide2 = zb["total_integrated_absorbance"], zb["amide2_height"]
NY, NX = total.shape
t1 = np.quantile(total, 0.40); L1 = total >= t1
t2 = np.quantile(amide2[L1], 0.60); L2 = L1 & (amide2 >= t2)
t3 = np.quantile(amide2[L2], 0.70); L3 = L2 & (amide2 >= t3)
DEPTH = L1.astype(int) + L2 + L3
V = float(NY * NX)


def perimeter(mask):
    """Boundary length in micrometres: pixel edges between inside and outside, times pi/4 (Crofton correction)."""
    p = np.pad(mask, 1).astype(int)
    return (np.abs(np.diff(p, axis=0)).sum() + np.abs(np.diff(p, axis=1)).sum()) * np.pi / 4


lev_rows = []
for k, (mask, rule, thr) in enumerate([(L1, "total integrated absorbance, upper 60 % of the map", t1),
                                        (L2, "amide II height, upper 40 % of level 1", t2),
                                        (L3, "amide II height, upper 30 % of level 2", t3)], start=1):
    lab, n = ndi.label(mask)
    sizes = np.sort(ndi.sum(mask, lab, range(1, n + 1)))[::-1].astype(int)
    parent = [np.ones_like(L1), L1, L2][k - 1]
    lev_rows.append(dict(level=k, rule=rule, threshold=thr, pixels=int(mask.sum()), share_of_map=mask.mean(),
                         area_ratio_to_parent=parent.sum() / mask.sum(), perimeter_um=perimeter(mask),
                         components=n, largest_component=int(sizes[0])))
LEV = pd.DataFrame(lev_rows); LEV.to_csv("ir_map_levels.csv", index=False)
print(LEV.round(3).to_string(index=False))
AREA = {0: V, 1: float(L1.sum()), 2: float(L2.sum()), 3: float(L3.sum())}
PERI = {1: perimeter(L1), 2: perimeter(L2), 3: perimeter(L3)}


# ---------------------------------------------------------------- design and search
def pd_add(pts, L, r, rng, nbatch=25, gpd=16):
    n = L / r; bs = int(20 * n * n)
    for b in range(nbatch):
        c = rng.random((bs, 2)) * L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=r); c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(r, output_type="ndarray"); nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c]) if len(pts) else c
        if len(c) == 0 and b > 3: break
    mg = int(np.ceil(n * gpd)); ax = (np.arange(mg) + 0.5) * L / mg
    Gd = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=r)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U - u); dl = np.minimum(dl, L - dl); U = U[(dl ** 2).sum(1) > r * r]
    return np.vstack([pts, np.array(add)]) if add else pts


def neighbours(pts):
    ip, ind = Delaunay(pts).vertex_neighbor_vertices
    return [ind[ip[i]:ip[i + 1]] for i in range(len(pts))]


recs = []; example = None
for ides in range(NDES):
    pts = np.empty((0, 2)); lvl = np.empty(0, int)
    for l, r in enumerate(RADII):
        new = pd_add(pts, LBOX, r, rng); lvl = np.r_[lvl, np.full(len(new) - len(pts), l)]; pts = new
    keep = pts[:, 1] < NY                                    # crop the periodic box to the map (x 0-42, y 0-29)
    pts, lvl = pts[keep], lvl[keep]
    nlev = [int((lvl <= l).sum()) for l in range(len(RADII))]     # points are stored in order of level
    depth = DEPTH[np.clip(pts[:, 1].astype(int), 0, NY - 1), np.clip(pts[:, 0].astype(int), 0, NX - 1)]
    meas = np.zeros(len(pts), bool); meas[:nlev[0]] = True
    added = [nlev[0]]; inside_added = [int((depth[:nlev[0]] >= 1).sum())]
    for l in range(1, len(RADII)):
        t = T_LEVEL[l]; nb = neighbours(pts[:nlev[l]]); before = meas.copy()
        front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
        while len(front):
            cand = np.unique(np.concatenate([nb[i] for i in front])); new = cand[~meas[cand]]; meas[new] = True
            front = new[depth[new] >= t]
        newly = meas & ~before
        added.append(int(newly.sum())); inside_added.append(int((newly & (depth >= t)).sum()))
    lead = nlev[0] + sum((nlev[l] - nlev[l - 1]) * AREA[T_LEVEL[l]] / V for l in range(1, len(RADII)))
    rim = sum(C_RIM * PERI[T_LEVEL[l]] / RADII[l] for l in range(1, len(RADII)))
    in3 = depth == 3
    recs.append(dict(design=ides, sites_finest_level=nlev[-1], sites_measured=int(meas.sum()),
                     **{f"added_level_{l}": added[l] for l in range(len(RADII))},
                     **{f"inside_level_{l}": inside_added[l] for l in range(len(RADII))},
                     level3_sites=int(in3.sum()), level3_sites_measured=int((in3 & meas).sum()),
                     level2_sites_upto4=int(((depth >= 2) & (lvl <= 4)).sum()), level2_sites_upto4_measured=int(((depth >= 2) & (lvl <= 4) & meas).sum()),
                     level0_hits_level3=bool((depth[:nlev[0]] == 3).any()), law_leading=lead, law_with_rim=lead + rim,
                     law_with_rim_new_sites=lead + rim * C_NEW / C_RIM))
    if ides == 0: example = (pts.copy(), lvl.copy(), meas.copy(), depth.copy())
R = pd.DataFrame(recs); R.to_csv("ir_map_staged_replay.csv", index=False)

rim_meas = sum(R[f"added_level_{l}"] - R[f"inside_level_{l}"] for l in range(1, len(RADII)))
S = dict(designs=len(R), sites_finest_level=R.sites_finest_level.mean(), sites_measured=R.sites_measured.mean(),
         sites_measured_sd=R.sites_measured.std(), share_of_finest=(R.sites_measured / R.sites_finest_level).mean(),
         speed_up=(R.sites_finest_level / R.sites_measured).mean(),
         level3_recall=(R.level3_sites_measured / R.level3_sites).mean(), level3_recall_min=(R.level3_sites_measured / R.level3_sites).min(),
         level2_recall_upto4=(R.level2_sites_upto4_measured / R.level2_sites_upto4).mean(),
         level0_hits_level3=R.level0_hits_level3.mean(), law_leading=R.law_leading.mean(), law_with_rim=R.law_with_rim.mean(),
         measured_over_leading=(R.sites_measured / R.law_leading).mean(), measured_over_law_with_rim=(R.sites_measured / R.law_with_rim).mean(),
         rim_sites=rim_meas.mean(), rim_share=(rim_meas / R.sites_measured).mean(),
         rim_predicted=sum(C_RIM * PERI[T_LEVEL[l]] / RADII[l] for l in range(1, len(RADII))),
         rim_predicted_new_sites=sum(C_NEW * PERI[T_LEVEL[l]] / RADII[l] for l in range(1, len(RADII))),
         inside_sites=(R.sites_measured - rim_meas).mean(), inside_over_leading=((R.sites_measured - rim_meas) / R.law_leading).mean())
pd.DataFrame([S]).to_csv("ir_map_staged_replay_summary.csv", index=False)
for k, v in S.items(): print(f"{k:28s} {v:.3f}" if isinstance(v, float) else f"{k:28s} {v}")
print("sites added per design level (mean):", [round(R[f'added_level_{l}'].mean(), 1) for l in range(len(RADII))])
print("of which inside the triggering level:", [round(R[f'inside_level_{l}'].mean(), 1) for l in range(len(RADII))])

# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
                     "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
pts, lvl, meas, depth = example
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.75), gridspec_kw=dict(wspace=0.12))
cm = ListedColormap(["#f4f4f4", "#c6dbef", "#6baed6", "#2171b5"])
for ax_, sel, title in ((a, np.ones(len(pts), bool), f"All sites of the finest level: {len(pts)}"),
                        (b, meas, f"Staged search: {int(meas.sum())} sites")):
    ax_.imshow(DEPTH, cmap=cm, extent=(0, NX, NY, 0), vmin=-0.5, vmax=3.5, interpolation="nearest")
    ax_.scatter(pts[sel, 0], pts[sel, 1], s=1.6, c="#222222", lw=0)
    ax_.set_xlim(0, NX); ax_.set_ylim(NY, 0); ax_.set_xticks([0, 20, 40]); ax_.set_yticks([0, 10, 20]); ax_.set_title(title)
    ax_.set_xlabel("x (µm)")
a.set_ylabel("y (µm)"); b.set_yticklabels([])
handles = [plt.Line2D([], [], marker="s", ls="", ms=6, mfc=c, mec="#888888", mew=0.3, label=lab_)
           for c, lab_ in zip(["#f4f4f4", "#c6dbef", "#6baed6", "#2171b5"], ["background", "level 1", "level 2", "level 3"])]
fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.08), handletextpad=0.3, columnspacing=1.2)
fig.savefig("ir_map_staged_replay.png"); plt.close(fig)
