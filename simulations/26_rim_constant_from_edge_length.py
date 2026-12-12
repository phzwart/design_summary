"""Rim constant of the staged search from the Delaunay edge length of the design, d = 2.

A rim site of the staged search is a site outside the foreground with a contact (Delaunay) neighbour inside it.
Along a straight boundary the triangles cut by the boundary form a strip; every further triangle of the strip adds
one cut edge and one site, so the sites of the strip number as many as the cut edges and half of them lie on each
side. The number of edges of an isotropic planar network cut per unit length of a line is 2/pi times the edge
length per unit area (Cauchy-Crofton). With three edges per site, mean edge length e and site density rho / r^2:

    sites outside with a neighbour inside, per unit length  =  (3 / pi) rho (e / r) / r,

so that the rim constant is c = (3 / pi) rho (e / r) times the share of sites that are new at the level, and the
width of the rim band, in minimum distances, is w = (3 / pi) (e / r).

Tested on the nested maximal Poisson-disk designs of script 25 (level ratio 2 and sqrt(2), minimum distance 0.1 to
0.1/16, six designs each, generator imported from that script's source): mean Delaunay edge length, edge length per
area, and a direct count along 26 straight lines per level (13 horizontal, 13 vertical, between 0.2 and 0.8), with
sites and edges taken in the central window [0.1, 0.9]^2 to keep clear of the hull.

Writes rim_constant_from_edge_length.csv in the current directory.

Usage: python simulations/26_rim_constant_from_edge_length.py
"""
import ast
import pathlib
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, Delaunay

src = pathlib.Path(__file__).with_name("25_rim_sine_benchmark.py").read_text()
fn = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "pd_add"][0]
exec(compile(ast.Module([fn], []), "pd_add", "exec"))

rng = np.random.default_rng(20261212)
L, R0, HALVINGS, NDES = 1.0, 0.1, 4, 6
LO, HI = 0.1, 0.9
LINES = np.linspace(0.2, 0.8, 13)
rows = []
for lname, per in {"ratio 2": 1, "ratio sqrt(2)": 2}.items():
    k = 2.0 ** (1 / per)
    radii = [R0 * 2.0 ** (-j / per) for j in range(per * HALVINGS + 1)]
    for ides in range(NDES):
        pts = np.empty((0, 2))
        nlev = []
        for r in radii:
            pts = pd_add(pts, L, r, rng)
            nlev.append(len(pts))
        for l in range(1, len(radii)):
            r, P = radii[l], pts[:nlev[l]]
            tri = Delaunay(P)
            e = np.unique(np.sort(np.vstack([tri.simplices[:, [0, 1]], tri.simplices[:, [1, 2]], tri.simplices[:, [0, 2]]]), 1), axis=0)
            d = np.linalg.norm(P[e[:, 0]] - P[e[:, 1]], axis=1)
            inwin = lambda X: ((X > LO) & (X < HI)).all(1)
            both = inwin(P[e[:, 0]]) & inwin(P[e[:, 1]])
            one = inwin(P[e[:, 0]]) | inwin(P[e[:, 1]])
            n_in = inwin(P).sum()
            area = (HI - LO) ** 2
            # edge length per area: edges with both ends inside count whole, with one end inside count half
            LA = (d[both].sum() + 0.5 * d[one & ~both].sum()) / area
            isnew = np.arange(nlev[l]) >= nlev[l - 1]
            cnt_all = cnt_new = cuts = 0
            for axis in (0, 1):
                o = 1 - axis
                for y0 in LINES:
                    below = P[:, axis] < y0
                    cut = below[e[:, 0]] != below[e[:, 1]]
                    mid = 0.5 * (P[e[:, 0], o] + P[e[:, 1], o])
                    cuts += (cut & (mid > LO) & (mid < HI)).sum()
                    out_ends = np.unique(np.where(below[e[cut, 0]], e[cut, 1], e[cut, 0]))      # ends above the line
                    out_ends = out_ends[(P[out_ends, o] > LO) & (P[out_ends, o] < HI)]
                    cnt_all += len(out_ends)
                    cnt_new += isnew[out_ends].sum()
            length = 2 * len(LINES) * (HI - LO)
            rows.append(dict(ladder=lname, level_ratio=k, design=ides, level=l, min_distance=r,
                             density_rho=n_in / area * r * r, mean_edge_over_r=d[both].mean() / r,
                             edges_per_site=(both.sum() + 0.5 * (one & ~both).sum()) / n_in,
                             cut_edges_times_r=cuts / length * r, cut_edges_crofton=2 / np.pi * LA * r,
                             outside_sites_times_r=cnt_all / length * r, outside_sites_predicted=LA * r / np.pi,
                             share_new_among_rim=cnt_new / cnt_all, share_new_all=1 - nlev[l - 1] / nlev[l],
                             rim_constant_direct=cnt_new / length * r))
    print("done:", lname, flush=True)
T = pd.DataFrame(rows)
T["band_width_direct"] = T.outside_sites_times_r / T.density_rho
T["band_width_formula"] = 3 / np.pi * T.mean_edge_over_r
T["rim_constant_formula"] = 3 / np.pi * T.density_rho * T.mean_edge_over_r * (1 - 1 / T.level_ratio ** 2)
T.to_csv("rim_constant_from_edge_length.csv", index=False)
pd.set_option("display.width", 250)
g = T.groupby("ladder")[["density_rho", "mean_edge_over_r", "edges_per_site", "cut_edges_times_r", "cut_edges_crofton",
                         "outside_sites_times_r", "outside_sites_predicted", "band_width_direct", "band_width_formula",
                         "share_new_among_rim", "share_new_all", "rim_constant_direct", "rim_constant_formula"]]
print(g.mean().round(3).T.to_string())
print("standard deviation over designs and levels:")
print(g.std().round(3)[["mean_edge_over_r", "band_width_direct", "rim_constant_direct"]].to_string())
print("by level, ratio 2:")
print(T[T.ladder == "ratio 2"].groupby("level")[["mean_edge_over_r", "band_width_direct", "share_new_among_rim", "share_new_all", "rim_constant_direct"]].mean().round(3).to_string())
print(f"3/pi = {3 / np.pi:.4f}")
