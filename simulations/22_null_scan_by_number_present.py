"""Share of scans without a hit against the number of small features present, d = 2.

Disjoint discs of radius 0.3 minimum distances (the "small: exact" class of the overview figure) are placed at random
on maximal Poisson-disk designs, all sites measured, point probe. For n = 1 .. 24 discs present, the share of
campaigns in which no disc is hit is recorded and compared with (1 - p)^n, p being the hit probability of one disc.
The largest n whose share stays at or above 5 % is the number that a scan without a hit leaves possible at 95 %
confidence.

Writes null_scan_by_number_present.csv in the current directory.

Usage: python simulations/22_null_scan_by_number_present.py
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

rng = np.random.default_rng(20261211)
L, R, NMAX, NDES, NCAMP = 30.0, 0.3, 24, 6, 5000


def pd_maximal(L, rng, nbatch=40, gpd=16):
    bs = int(20 * L * L)
    pts = np.empty((0, 2))
    for b in range(nbatch):
        c = rng.random((bs, 2)) * L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=1.0)
            c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(1.0, output_type="ndarray")
            nb = defaultdict(list)
            for i, j in pairs:
                nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]):
                    acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c])
    m = int(np.ceil(L * gpd))
    ax = (np.arange(m) + 0.5) * L / m
    Gd = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0)
    U = Gd[np.isinf(dist)]
    add = []
    while len(U):
        u = U[rng.integers(len(U))]
        add.append(u)
        dl = np.abs(U - u)
        dl = np.minimum(dl, L - dl)
        U = U[(dl ** 2).sum(1) > 1.0]
    return np.vstack([pts, np.array(add)]) if add else pts


def disjoint_centres(n):
    out = np.empty((0, 2))
    while len(out) < n:
        c = rng.random(2) * L
        if len(out):
            d = np.abs(out - c)
            d = np.minimum(d, L - d)
            if (np.hypot(d[:, 0], d[:, 1]) < 2 * R).any():
                continue
        out = np.vstack([out, c])
    return out


first_hit = []                      # per campaign: index of the first disc that is hit (NMAX if none)
single = []
p_design = []                       # exact hit probability on each design: sites times disc area over box area
for ides in range(NDES):
    pts = pd_maximal(L, rng)
    p_design.append(len(pts) * np.pi * R ** 2 / L ** 2)
    tree = cKDTree(pts, boxsize=L)
    for _ in range(NCAMP):
        d1, _ = tree.query(disjoint_centres(NMAX), k=1)
        hit = d1 <= R
        single.append(hit.mean())
        first_hit.append(int(np.argmax(hit)) if hit.any() else NMAX)
first_hit = np.array(first_hit)
p = float(np.mean(single))
rows = []
for n in range(1, NMAX + 1):
    obs = (first_hit >= n).mean()
    exp = (1 - p) ** n
    exp_d = float(np.mean((1 - np.array(p_design)) ** n))      # (1 - p)^n with the exact p of each design, averaged
    rows.append(dict(n_present=n, campaigns=len(first_hit), null_share=obs, se=np.sqrt(obs * (1 - obs) / len(first_hit)),
                     binomial=exp, excess_se=(obs - exp) / np.sqrt(exp * (1 - exp) / len(first_hit)),
                     binomial_per_design=exp_d, excess_per_design_se=(obs - exp_d) / np.sqrt(exp_d * (1 - exp_d) / len(first_hit))))
T = pd.DataFrame(rows)
T["p_hit"] = p
T.to_csv("null_scan_by_number_present.csv", index=False)
print(T.round(4).to_string(index=False))
print(f"hit probability of one disc: {p:.4f}; campaigns: {len(first_hit)}")
print(f"largest number present with a null share of at least 0.05: simulated {int(T[T.null_share >= 0.05].n_present.max())}, "
      f"from (1 - p)^n {int(np.floor(np.log(0.05) / np.log(1 - p)))}; 3 / p = {3 / p:.1f}")
print(f"largest excess of the simulated null share over (1 - p)^n: {T.excess_se.max():.2f} standard errors")
print(f"exact hit probability per design: {np.round(p_design, 4).tolist()}; mean {np.mean(p_design):.4f}")
print(f"against (1 - p)^n with the exact p of each design: largest excess {T.excess_per_design_se.max():.2f} standard errors; "
      f"null share above it for {int((T.excess_per_design_se > 0).sum())} of {len(T)} values of n")
