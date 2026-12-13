"""Predicted against observed detection of connected components: staged search with a periodic HiPoSa design on the
pistachio aromatic-ring (lignin) levels.

Design: one HiPoSa tile (PoissonTiler, periodic, 92 by 92 pixels of 10 micrometres), minimum distances 32 pixels down
to 1 pixel by 1/sqrt(2), eleven levels. The tile is built once (cached in hiposa_tile_32px.npz); each replicate shifts
it by a uniform random offset and repeats it over the 274 by 276 pixel map, which makes the design stationary.

Levels of the sample (script 33): 1 tissue, 2 aromatic, 3 strong aromatic, each read from its own pixel. Components are
4-connected pieces of each level.

Search: all coarsest-level sites measured; at each finer design level, Delaunay neighbours of measured sites at or
above the triggering level are measured and the front grows. Triggering level: tissue for design levels 1-4 (22.6-8
pixels), aromatic for 5-7 (5.7-2.8), strong aromatic for 8-10 (2-1).

Prediction, fixed before any measurement by the design alone:
  an aromatic piece is searched at the density lam_A of design levels 0-4 (every such site inside the tissue is
  measured); a strong-aromatic piece at the density lam_S of levels 0-7, and only inside an aromatic piece that was
  found. For a piece of area a the expected number of sites is lam a, so its find probability is min(1, lam a)
  (exact for pieces small against the spacing, an upper bound otherwise):
      P(aromatic piece found)        = min(1, lam_A a)
      P(strong piece found)          = P(parent aromatic piece found) * min(1, lam_S a)
  Detection limits: pieces with a < 1/lam are found with probability below one; 1/lam_A and 1/lam_S are reported.
A piece counts as found when a measured site falls in it.
Pieces closer than one mean Delaunay edge (1.33 times the spacing) are linked by the growing front, so the prediction
is applied to clusters at the scale of the search: aromatic pieces linked at the first aromatic-stage spacing (5.66 px),
strong pieces at the first strong-stage spacing (2 px), by dilating each level with a disc of half that edge length.
Each piece then takes the probability of its cluster, with the cluster area in place of the piece area.
Shape: for an isolated piece of irregular shape, min(1, lam a) is the area-only term and an upper bound on the hit
probability. The shape enters through the matched binomial of Section 3.1.2,
      P = 1 - (1 - mu (1 - G))^(1 / (1 - G)),   mu = lam a,   G = mean of g(|u - v|) over pairs u, v in the piece,
with g the pair correlation of the design levels that search the piece, measured on the periodic tile, and u, v drawn
uniformly over the piece's pixels. Elongated pieces have large G and a lower P than compact pieces of the same area.

Writes ir_pistachio_hiposa_components.csv (one row per piece: level, area, prediction, observed find rate),
ir_pistachio_hiposa_components_bins.csv, ir_pistachio_hiposa_components_summary.csv and
ir_pistachio_hiposa_components.png in the current directory.

Usage: python simulations/35_ir_pistachio_hiposa_components.py <folder holding the hiposa package> [replicates]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import Delaunay

NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 50
SPACINGS = [32.0 / np.sqrt(2) ** j for j in range(11)]
T_LEVEL = [0, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3]
TILE = 92.0
z = np.load(pathlib.Path(__file__).resolve().parents[1] / "results" / "ir_pistachio_lignin_levels.npz")
L1, L2, L3 = z["L1"], z["L2"], z["L3"]
NY, NX = L1.shape
DEPTH = L1.astype(int) + L2 + L3

cache = pathlib.Path("hiposa_tile_32px.npz")
if cache.exists():
    c = np.load(cache); tp, tl = c["points"], c["levels"]
else:
    sys.path.insert(0, sys.argv[1])
    from hiposa import PoissonTiler
    np.random.seed(7)
    tiler = PoissonTiler(tile_size=TILE, spacings=SPACINGS)
    tp, tl = tiler.tile_points, tiler.tile_labels.astype(int)
    np.savez(cache, points=tp, levels=tl, spacings=SPACINGS, tile=TILE)
print("tile sites per level:", np.bincount(tl).tolist())

# pieces, their areas and parents
lab2, n2 = ndi.label(L2); lab3, n3 = ndi.label(L3)
area2 = ndi.sum(L2, lab2, range(1, n2 + 1)); area3 = ndi.sum(L3, lab3, range(1, n3 + 1))
parent3 = np.array([np.bincount(lab2[lab3 == k]).argmax() for k in range(1, n3 + 1)])   # aromatic piece holding it

# densities of the design, per pixel, from the tile
lam = np.array([(tl <= l).sum() for l in range(len(SPACINGS))]) / TILE ** 2
lam_A, lam_S = lam[4], lam[7]
pred2_area = np.minimum(1, lam_A * area2)


def pair_corr(levels_upto, rmax=40.0, dr=0.05):
    p = tp[tl <= levels_upto]; n = len(p)
    from scipy.spatial import cKDTree
    pr = cKDTree(p, boxsize=TILE).query_pairs(rmax, output_type="ndarray")
    dl = np.abs(p[pr[:, 0]] - p[pr[:, 1]]); dl = np.minimum(dl, TILE - dl); h = np.sqrt((dl ** 2).sum(1))
    e = np.arange(0, rmax + dr / 2, dr); cnt = np.histogram(h, e)[0]
    g = 2 * cnt / (n * (n / TILE ** 2) * np.pi * (e[1:] ** 2 - e[:-1] ** 2)); mid = (e[1:] + e[:-1]) / 2
    return lambda d: np.where(d < rmax, np.interp(d, mid, g), 1.0)


def shape_G(lab, n, gfun, rng, npairs=4000):
    out = np.zeros(n); ys, xs = np.nonzero(lab); ids = lab[ys, xs]; o = np.argsort(ids, kind="stable")
    ys, xs, ids = ys[o], xs[o], ids[o]; starts = np.searchsorted(ids, np.arange(1, n + 2))
    for k in range(n):
        yy, xx = ys[starts[k]:starts[k + 1]], xs[starts[k]:starts[k + 1]]
        i = rng.integers(len(yy), size=(2, npairs)); u = rng.random((2, npairs, 2))
        d = np.hypot(yy[i[0]] + u[0, :, 0] - yy[i[1]] - u[1, :, 0], xx[i[0]] + u[0, :, 1] - xx[i[1]] - u[1, :, 1])
        out[k] = gfun(d).mean()
    return out


def binom(mu, G):
    G = np.minimum(G, 0.999999); return 1 - np.clip(1 - mu * (1 - G), 0, None) ** (1 / (1 - G))


rg = np.random.default_rng(5)
G2 = shape_G(lab2, n2, pair_corr(4), rg); G3 = shape_G(lab3, n3, pair_corr(7), rg)
pred2_iso = binom(lam_A * area2, G2)


def clusters(mask, r):
    rad = 0.5 * 1.33 * r; k = int(np.ceil(rad))
    yy, xx = np.mgrid[-k:k + 1, -k:k + 1]; disc = yy ** 2 + xx ** 2 <= rad ** 2
    cl, _ = ndi.label(ndi.binary_dilation(mask, disc)); return cl


cl2 = clusters(L2, SPACINGS[5]); cl3 = clusters(L3, SPACINGS[8])
c2_of = np.array([cl2[lab2 == k][0] for k in range(1, n2 + 1)]); c3_of = np.array([cl3[lab3 == k][0] for k in range(1, n3 + 1)])
c2_area = {c: area2[c2_of == c].sum() for c in np.unique(c2_of)}; c3_area = {c: area3[c3_of == c].sum() for c in np.unique(c3_of)}
pred2 = np.array([min(1, lam_A * c2_area[c]) for c in c2_of])


def staged(rng):
    off = rng.random(2) * TILE
    reps = [tp + off + np.array([i, j]) * TILE for i in range(-1, 4) for j in range(-1, 4)]
    pts = np.vstack(reps); lvl = np.tile(tl, len(reps))
    keep = (pts[:, 0] >= 0) & (pts[:, 0] < NX) & (pts[:, 1] >= 0) & (pts[:, 1] < NY)
    pts, lvl = pts[keep], lvl[keep]
    o = np.argsort(lvl, kind="stable"); pts, lvl = pts[o], lvl[o]
    nlev = [int((lvl <= l).sum()) for l in range(len(SPACINGS))]
    pix = (np.clip(pts[:, 1].astype(int), 0, NY - 1), np.clip(pts[:, 0].astype(int), 0, NX - 1))
    depth = DEPTH[pix]
    meas = np.zeros(len(pts), bool); meas[:nlev[0]] = True
    for l in range(1, len(SPACINGS)):
        t = T_LEVEL[l]; ip, ind = Delaunay(pts[:nlev[l]]).vertex_neighbor_vertices
        front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
        while len(front):
            cand = np.unique(np.concatenate([ind[ip[i]:ip[i + 1]] for i in front])); new = cand[~meas[cand]]
            meas[new] = True; front = new[depth[new] >= t]
    f2 = np.zeros(n2 + 1, bool); f2[np.unique(lab2[pix][meas])] = True
    f3 = np.zeros(n3 + 1, bool); f3[np.unique(lab3[pix][meas])] = True
    return f2[1:], f3[1:], int(meas.sum()), nlev[0], len(pts), (pts, lvl, meas)


rng = np.random.default_rng(20261212)
F2 = np.zeros(n2); F3 = np.zeros(n3); P3 = np.zeros(n3); costs = []
for r in range(NREP):
    f2, f3, nm, n0, nall, ex = staged(rng)
    if r == 0: example = ex
    F2 += f2; F3 += f3; P3 += f2[parent3 - 1] * np.minimum(1, lam_S * area3); costs.append((nm, n0, nall))
F2 /= NREP; F3 /= NREP
pred3_area = pred2_area[parent3 - 1] * np.minimum(1, lam_S * area3)
pred3_iso = pred2_iso[parent3 - 1] * binom(lam_S * area3, G3)
pred3 = pred2[parent3 - 1] * np.array([min(1, lam_S * c3_area[c]) for c in c3_of])   # cluster-scale prediction
cond3 = P3 / NREP                                                     # with the observed parent finds

rows = [dict(level=2, piece=k + 1, area=area2[k], cluster_area=c2_area[c2_of[k]], predicted=pred2[k],
             predicted_isolated=pred2_iso[k], predicted_area_only=pred2_area[k], shape_G=G2[k], observed=F2[k]) for k in range(n2)]
rows += [dict(level=3, piece=k + 1, area=area3[k], cluster_area=c3_area[c3_of[k]], predicted=pred3[k],
              predicted_isolated=pred3_iso[k], predicted_area_only=pred3_area[k], shape_G=G3[k], observed=F3[k]) for k in range(n3)]
C = pd.DataFrame(rows); C.to_csv("ir_pistachio_hiposa_components.csv", index=False)

edges = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1e9]
B = []
for lev, g in C.groupby("level"):
    g = g.assign(bin=pd.cut(g.area, edges, right=False))
    for b, h in g.groupby("bin", observed=True):
        B.append(dict(level=lev, area_from=b.left, area_to=b.right, pieces=len(h), pixels=h.area.sum(),
                      predicted=h.predicted.mean(), predicted_isolated=h.predicted_isolated.mean(),
                      predicted_area_only=h.predicted_area_only.mean(), shape_G=h.shape_G.mean(),
                      observed=h.observed.mean()))
B = pd.DataFrame(B); B.to_csv("ir_pistachio_hiposa_components_bins.csv", index=False)
print(B.round(3).to_string(index=False))

cost = np.array(costs)
S = dict(replicates=NREP, coarsest_sites_on_map_mean=cost[:, 1].mean(), coarsest_sites_on_map_min=int(cost[:, 1].min()),
         sites_full_design=cost[:, 2].mean(), sites_measured=cost[:, 0].mean(), share_measured=(cost[:, 0] / cost[:, 2]).mean(),
         lam_aromatic=lam_A, limit_area_aromatic_px=1 / lam_A, lam_strong=lam_S, limit_area_strong_px=1 / lam_S,
         aromatic_pieces=n2, aromatic_clusters=len(c2_area), aromatic_found_predicted_area_only=pred2_area.sum(), aromatic_found_predicted_isolated=pred2_iso.sum(), aromatic_found_predicted=pred2.sum(), aromatic_found_observed=F2.sum(),
         aromatic_area_found_predicted=(pred2 * area2).sum() / area2.sum(), aromatic_area_found_observed=(F2 * area2).sum() / area2.sum(),
         strong_pieces=n3, strong_clusters=len(c3_area), strong_found_predicted_area_only=pred3_area.sum(), strong_found_predicted_isolated=pred3_iso.sum(),
         strong_area_found_predicted_area_only=(pred3_area * area3).sum() / area3.sum(),
         strong_area_found_predicted_isolated=(pred3_iso * area3).sum() / area3.sum(), strong_found_predicted=pred3.sum(), strong_found_observed=F3.sum(),
         strong_area_found_predicted=(pred3 * area3).sum() / area3.sum(), strong_area_found_observed=(F3 * area3).sum() / area3.sum(),
         strong_pieces_above_limit=int((area3 >= 1 / lam_S).sum()), strong_area_above_limit=area3[area3 >= 1 / lam_S].sum() / area3.sum())
pd.DataFrame([S]).to_csv("ir_pistachio_hiposa_components_summary.csv", index=False)
for k, v in S.items(): print(f"{k:34s} {v:.3f}" if isinstance(v, float) else f"{k:34s} {v}")

# Methods:
# 1. Aromatic and strong-aromatic pieces: 4-connected components of levels 2 and 3 (script 33), areas in pixels.
# 2. One periodic HiPoSa tile (92 px, spacings 32 to 1 px), shifted at random and repeated over the map; 50 replicates.
# 3. Staged search as in script 34; a piece is found when a measured site falls in it.
# 4. Prediction from the design densities alone: min(1, lam*area), times the parent's probability for strong pieces;
#    dotted: area only; solid: matched binomial with the piece's own pair-distance term G and the design's g(r).
# 5. Map: measured sites of one replicate coloured and sized by stage (the level that triggered them).
# 6. Curves: pieces binned by area (doubling bins); dashed lines mark the detection limits 1/lam.
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300,
                     "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False})
from matplotlib.colors import ListedColormap  # noqa: E402
fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.32, wspace=0.08)
am = fig.add_subplot(gs[0, :]); axs = [fig.add_subplot(gs[1, 0])]; axs.append(fig.add_subplot(gs[1, 1], sharey=axs[0]))
pts, lvl, meas = example
am.imshow(DEPTH, cmap=ListedColormap(["#f4f4f4", "#e3e3e3", "#bdbdbd", "#7f7f7f"]), vmin=-0.5, vmax=3.5,
          interpolation="nearest")
stage = np.array([0 if l == 0 else T_LEVEL[l] for l in lvl])
STAGES = [(0, "#000000", 14, "stage 0: coarsest level, 32 px"), (1, "#4c78a8", 3.0, "stage 1: around tissue, 22.6-8 px"),
          (2, "#f58518", 1.0, "stage 2: around aromatic, 5.7-2.8 px"), (3, "#e45756", 0.35, "stage 3: around strong aromatic, 2-1 px")]
for st, col, sz, lab_ in STAGES:
    sel = meas & (stage == st)
    am.scatter(pts[sel, 0], pts[sel, 1], s=sz, c=col, lw=0, label=f"{lab_} ({int(sel.sum())})")
am.set_xticks([]); am.set_yticks([])
am.set_title(f"One replicate: {int(meas.sum())} of {len(pts)} design sites measured; grey shades: tissue, aromatic, strong")
am.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), markerscale=2.5, handletextpad=0.2)
for ax, lev, limit, title in ((axs[0], 2, 1 / lam_A, "Aromatic pieces"), (axs[1], 3, 1 / lam_S, "Strong-aromatic pieces")):
    g = B[B.level == lev]; xm = np.sqrt(g.area_from * np.minimum(g.area_to, 2 * g.area_from))
    ax.plot(xm, g.predicted_area_only, ":", color="#4c78a8", label="area only, min(1, λa)")
    ax.plot(xm, g.predicted_isolated, "-", color="#4c78a8", label="shape: matched binomial")
    ax.plot(xm, g.observed, "o", color="#e45756", ms=4, label="observed")
    ax.axvline(limit, color="#888888", ls="--", lw=0.8); ax.set_xscale("log")
    ax.set_xlabel("piece area (pixels of 10 µm)"); ax.set_title(f"{title}: limit {limit:.0f} px")
    ax.set_ylim(0, 1.05)
axs[0].set_ylabel("share of pieces found"); plt.setp(axs[1].get_yticklabels(), visible=False)
axs[1].legend(loc="lower right")
fig.savefig("ir_pistachio_hiposa_components.png"); plt.close(fig)
