"""Share of scans without a hit against the number of features present, with a new design for every campaign set.

Repeats the study of script 22 with independent designs: 400 maximal Poisson-disk designs in a periodic box of
30 by 30 minimum distances, and for each design and each number n = 1 .. 24 of discs present a fresh set of
campaigns (disc positions drawn anew for every n). Standard errors are clustered by design. Discs of radius 0.3
minimum distances, all sites measured, point probe.

Two placements of the n discs are compared:
  disjoint     discs at least two radii apart (the setting of the limit after a scan without a hit);
  independent  discs placed independently and allowed to overlap.

For each design the exact hit probability of one disc is p_D = N_D * pi * r^2 / L^2 (radius inside the exact range),
so that the reference (1 - p)^n can be formed with the mean p and, per design, with p_D.

Writes null_scan_independent_designs.csv in the current directory.

Usage: python simulations/39_null_scan_independent_designs.py
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

rng = np.random.default_rng(20261213)
L, R, NMAX, NDES, NCAMP = 30.0, 0.3, 24, 400, 120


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


rows = []
for ides in range(NDES):
    pts = pd_maximal(L, rng)
    pD = len(pts) * np.pi * R ** 2 / L ** 2
    tree = cKDTree(pts, boxsize=L)
    for n in range(1, NMAX + 1):
        nd = ni = 0
        for _ in range(NCAMP):
            d1, _ = tree.query(disjoint_centres(n), k=1)
            nd += not (d1 <= R).any()
            d2, _ = tree.query(rng.random((n, 2)) * L, k=1)
            ni += not (d2 <= R).any()
        rows.append(dict(design=ides, n_sites=len(pts), p_design=pD, n_present=n,
                         null_disjoint=nd / NCAMP, null_independent=ni / NCAMP))
    if ides % 50 == 0:
        print(f"design {ides}: {len(pts)} sites, p = {pD:.4f}", flush=True)

D = pd.DataFrame(rows)
p = D.groupby("design").p_design.first().mean()
out = []
for n, g in D.groupby("n_present"):
    k = len(g)
    ref = (1 - p) ** n
    ref_d = ((1 - g.p_design) ** n).mean()
    rec = dict(n_present=n, designs=k, campaigns=k * NCAMP, binomial=ref, binomial_per_design=ref_d)
    for col in ("null_disjoint", "null_independent"):
        m = g[col].mean()
        se = g[col].std(ddof=1) / np.sqrt(k)               # standard error clustered by design
        rec[col] = m
        rec[col + "_se"] = se
        rec[col + "_rel"] = m / ref - 1
        rec[col + "_z"] = (m - ref) / se if se > 0 else 0.0
    out.append(rec)
T = pd.DataFrame(out)
T["p_hit"] = p
T.to_csv("null_scan_independent_designs.csv", index=False)
print(T.round(4).to_string(index=False))
print(f"mean hit probability of one disc {p:.4f}; designs {NDES}; campaigns per design and n {NCAMP}")
for col in ("null_disjoint", "null_independent"):
    print(f"{col}: relative excess over (1-p)^n from {T[col + '_rel'].min():.4f} to {T[col + '_rel'].max():.4f}; "
          f"z from {T[col + '_z'].min():.2f} to {T[col + '_z'].max():.2f}; above for {(T[col + '_rel'] > 0).sum()} of {len(T)} n")
print(f"largest n with a disjoint null share of at least 0.05: {int(T[T.null_disjoint >= 0.05].n_present.max())}; "
      f"from (1-p)^n {int(np.floor(np.log(0.05) / np.log(1 - p)))}")
