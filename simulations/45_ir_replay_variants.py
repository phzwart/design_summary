"""Variants of the staged-search replay on the two measured infrared maps (scripts 24 and 30).

For the microbialite and the colony map, with the levels of scripts 24 and 30:
  baseline     the ladder of script 24 (6.8 down to 0.85 in steps of sqrt(2)), with the share of level-3 pieces
               found (a piece is found when a measured site lies in it) next to the share of level-3 sites measured;
  spot         a ladder that stops at 2.4 micrometres (four levels, 6.8 to 2.4), near the size of an infrared spot,
               triggering on levels 1, 2 and 3 in turn;
  quantiles    (microbialite) each of the three level quantiles moved by 10 % of its value up and down
               (0.40, 0.60, 0.70 to 0.36/0.44, 0.54/0.66, 0.63/0.77), one at a time.
100 designs per variant.

Writes ir_replay_variants.csv in the current directory.

Usage: python simulations/45_ir_replay_variants.py
"""
import pathlib
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree, Delaunay

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
rng = np.random.default_rng(20261213)
NDES = 100


def levels(npz, q=(0.40, 0.60, 0.70)):
    z = np.load(RES / npz)
    total, amide2 = z["total_integrated_absorbance"], z["amide2_height"]
    L1 = total >= np.quantile(total, q[0])
    L2 = L1 & (amide2 >= np.quantile(amide2[L1], q[1]))
    L3 = L2 & (amide2 >= np.quantile(amide2[L2], q[2]))
    return L1.astype(int) + L2 + L3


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


def replay(DEPTH, LBOX, radii, tlev):
    NY, NX = DEPTH.shape
    lab3, n3 = ndi.label(DEPTH == 3)
    res = []
    for ides in range(NDES):
        pts = np.empty((0, 2)); lvl = np.empty(0, int)
        for l, r in enumerate(radii):
            new = pd_add(pts, LBOX, r, rng); lvl = np.r_[lvl, np.full(len(new) - len(pts), l)]; pts = new
        keep = (pts[:, 1] < NY) & (pts[:, 0] < NX)
        pts, lvl = pts[keep], lvl[keep]
        nlev = [int((lvl <= l).sum()) for l in range(len(radii))]
        pix = (np.clip(pts[:, 1].astype(int), 0, NY - 1), np.clip(pts[:, 0].astype(int), 0, NX - 1))
        depth = DEPTH[pix]
        meas = np.zeros(len(pts), bool); meas[:nlev[0]] = True
        for l in range(1, len(radii)):
            t = tlev[l]; nb = neighbours(pts[:nlev[l]])
            front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
            while len(front):
                cand = np.unique(np.concatenate([nb[i] for i in front])); new = cand[~meas[cand]]; meas[new] = True
                front = new[depth[new] >= t]
        found = np.unique(lab3[pix][meas & (depth == 3)])
        found = found[found > 0]
        in3 = depth == 3
        res.append(dict(sites_finest=nlev[-1], measured=int(meas.sum()),
                        recall_sites=(in3 & meas).sum() / max(in3.sum(), 1), pieces=n3, pieces_found=len(found)))
    R = pd.DataFrame(res)
    return dict(sites_finest=R.sites_finest.mean(), measured=R.measured.mean(), saving=(R.sites_finest / R.measured).mean(),
                recall_sites=R.recall_sites.mean(), pieces=n3, piece_recall=(R.pieces_found / R.pieces).mean())


RADII = [6.8 / np.sqrt(2) ** j for j in range(7)]
T_LEVEL = [0, 1, 1, 2, 2, 3, 3]
SPOT = RADII[:4]
T_SPOT = [0, 1, 2, 3]
rows = []
for name, npz, lbox in (("microbialite", "ir_map_band_maps.npz", 42.0), ("colonies", "ir_colony_band_maps.npz", 47.0)):
    DEP = levels(npz)
    rows.append(dict(map=name, variant="baseline", **replay(DEP, lbox, RADII, T_LEVEL)))
    rows.append(dict(map=name, variant="spot 2.4", **replay(DEP, lbox, SPOT, T_SPOT)))
    print(pd.DataFrame(rows).round(3).to_string(index=False), flush=True)
base = (0.40, 0.60, 0.70)
for i in range(3):
    for f in (0.9, 1.1):
        q = list(base); q[i] = base[i] * f
        rows.append(dict(map="microbialite", variant=f"quantile {i + 1} x {f}",
                         **replay(levels("ir_map_band_maps.npz", tuple(q)), 42.0, RADII, T_LEVEL)))
        print(rows[-1], flush=True)
T = pd.DataFrame(rows)
T.to_csv("ir_replay_variants.csv", index=False)
print(T.round(3).to_string(index=False))
q = T[T.variant.str.startswith("quantile")]
print(f"quantile variants: saving {q.saving.min():.2f} to {q.saving.max():.2f}; site recall {q.recall_sites.min():.3f} to {q.recall_sites.max():.3f}")
