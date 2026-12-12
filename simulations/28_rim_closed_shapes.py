"""Rim band around closed convex shapes: test of the per-shape (curvature) term, d = 2.

A rim site lies outside the feature and has a contact (Delaunay) neighbour inside it. Along a straight boundary the
outside sites with a neighbour inside number (3 / pi) rho e / r per unit length (script 26), the content of a band of
width w = (3 / pi) e. For a closed convex shape of perimeter P the parallel band of width w has area w P + pi w^2
(Steiner formula), so the expected count is

    N_out = rho (w P + pi w^2) / r^2,

as long as the smallest radius of curvature of the shape exceeds w. Below that the shape is smaller than its own
band, and the count is set by the sites inside the shape and their neighbours.

Discs of radius a and ellipses with semi-axes a and a / 3 are placed uniformly at random on maximal Poisson-disk
designs of minimum distance r = 1 (box of side 30, placements kept at least 9 from the edge so that the Delaunay
neighbourhood is complete), 12 designs, 400 placements per shape and design. Only placements that hold at least one
site count. Recorded: the mean number of sites inside, the mean number of outside sites with a neighbour inside, and
both predictions (the perimeter term alone and the perimeter plus pi w^2).

Writes rim_closed_shapes.csv in the current directory.

Usage: python simulations/28_rim_closed_shapes.py
"""
import pathlib
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, Delaunay

src = pathlib.Path(__file__).with_name("22_null_scan_by_number_present.py").read_text()
ns = {}
exec(src[src.index("def pd_maximal"):src.index("def disjoint_centres")], {"np": np, "cKDTree": cKDTree, "defaultdict": defaultdict}, ns)
pd_maximal = ns["pd_maximal"]

rng = np.random.default_rng(20261214)
L, NDES, NPLACE, MARGIN = 30.0, 12, 400, 9.0
DISC_A = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]
ELL_A = [1.5, 3.0, 6.0, 9.0]


def ellipse_perimeter(a, b):
    h = ((a - b) / (a + b)) ** 2
    return np.pi * (a + b) * (1 + 3 * h / (10 + np.sqrt(4 - 3 * h)))


shapes = [("disc", a, a) for a in DISC_A] + [("ellipse 3:1", a, a / 3) for a in ELL_A]
rows = []
for ides in range(NDES):
    P = pd_maximal(L, rng)
    tri = Delaunay(P)
    ip, ind = tri.vertex_neighbor_vertices
    e = np.unique(np.sort(np.vstack([tri.simplices[:, [0, 1]], tri.simplices[:, [1, 2]], tri.simplices[:, [0, 2]]]), 1), axis=0)
    mid = ((P[e[:, 0]] > MARGIN) & (P[e[:, 0]] < L - MARGIN) & (P[e[:, 1]] > MARGIN) & (P[e[:, 1]] < L - MARGIN)).all(1)
    ebar = np.linalg.norm(P[e[mid, 0]] - P[e[mid, 1]], axis=1).mean()
    win = ((P > MARGIN) & (P < L - MARGIN)).all(1)
    rho = win.sum() / (L - 2 * MARGIN) ** 2
    tree = cKDTree(P)
    for kind, a, b in shapes:
        lo, hi = MARGIN, L - MARGIN
        if hi - lo < 2 * a:
            continue
        cen = rng.uniform(lo, hi, (NPLACE, 2))
        ang = rng.uniform(0, np.pi, NPLACE)
        kin, kout = [], []
        for c, t in zip(cen, ang):
            cand = np.array(tree.query_ball_point(c, a), dtype=int)
            if len(cand) == 0:
                kin.append(0); kout.append(0); continue
            d = P[cand] - c
            u = d[:, 0] * np.cos(t) + d[:, 1] * np.sin(t)
            v = -d[:, 0] * np.sin(t) + d[:, 1] * np.cos(t)
            inside = cand[(u / a) ** 2 + (v / b) ** 2 < 1]
            if len(inside) == 0:
                kin.append(0); kout.append(0); continue
            nb = np.unique(np.concatenate([ind[ip[i]:ip[i + 1]] for i in inside]))
            out = np.setdiff1d(nb, inside)
            kin.append(len(inside)); kout.append(len(out))
        kin, kout = np.array(kin), np.array(kout)
        hit = kin > 0
        w = 3 / np.pi * ebar
        per = 2 * np.pi * a if kind == "disc" else ellipse_perimeter(a, b)
        rows.append(dict(design=ides, shape=kind, a=a, b=b, min_curv_radius=b * b / a, perimeter=per, rho=rho, mean_edge=ebar, band_width=w,
                         hit_share=hit.mean(), inside_mean=kin[hit].mean(), outside_mean=kout[hit].mean(),
                         pred_perimeter=rho * w * per, pred_steiner=rho * (w * per + np.pi * w * w)))
    print("design", ides, len(P), flush=True)
T = pd.DataFrame(rows)
g = T.groupby(["shape", "a"])
S = g.agg(b=("b", "first"), min_curv_radius=("min_curv_radius", "first"), perimeter=("perimeter", "first"), hit_share=("hit_share", "mean"),
          inside=("inside_mean", "mean"), outside=("outside_mean", "mean"), outside_se=("outside_mean", lambda v: v.std(ddof=1) / np.sqrt(len(v))),
          pred_perimeter=("pred_perimeter", "mean"), pred_steiner=("pred_steiner", "mean"), band_width=("band_width", "mean"), rho=("rho", "mean")).reset_index()
S["ratio_perimeter"] = S.outside / S.pred_perimeter
S["ratio_steiner"] = S.outside / S.pred_steiner
S["excess_over_perimeter"] = S.outside - S.pred_perimeter
S["pi_w2_rho"] = S.rho * np.pi * S.band_width ** 2
S.to_csv("rim_closed_shapes.csv", index=False)
pd.set_option("display.width", 250)
print(S.round(3).to_string(index=False))
