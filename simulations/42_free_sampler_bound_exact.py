"""Bound for free placement with exactly computed covered area (repeats Part A of script 20).

The hit probability of a disc of radius 0.3 at a uniform random position in a periodic box of area 144 is the
covered share of the box, the union of the discs of radius 0.3 around the first N sites. Script 20 estimated it from
100 000 sampled disc positions; here it is computed on a raster of 2400 by 2400 pixel centres, and the bound N|S|/V
uses the raster areas of the same discs, so that the union bound holds exactly and the ratio of covered share
to bound carries no sampling error. Same four placements and 30 sequences each.

Writes free_sampler_bound_exact.csv in the current directory.

Usage: python simulations/42_free_sampler_bound_exact.py
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

rng = np.random.default_rng(20261213)
L = 12.0
V = L * L


def pd_add(pts, L, r, rng, nbatch=25, gpd=16):
    """Add sites to pts until the set is a maximal Poisson-disk design at minimum distance r (periodic box)."""
    n = L / r
    bs = int(20 * n * n)
    for b in range(nbatch):
        c = rng.random((bs, 2)) * L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=r)
            c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(r, output_type="ndarray")
            nb = defaultdict(list)
            for i, j in pairs:
                nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]):
                    acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c]) if len(pts) else c
        if len(c) == 0 and b > 3:
            break
    m = int(np.ceil(n * gpd))
    ax = (np.arange(m) + 0.5) * L / m
    Gd = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=r)
    U = Gd[np.isinf(dist)]
    add = []
    while len(U):
        u = U[rng.integers(len(U))]
        add.append(u)
        dl = np.abs(U - u)
        dl = np.minimum(dl, L - dl)
        U = U[(dl ** 2).sum(1) > r * r]
    return np.vstack([pts, np.array(add)]) if add else pts


# ------------------------------------------------------------------ Part A
R_DISC = 0.3
NMAX = 700
NREP = 30
NCEN = 100_000
AREA = np.pi * R_DISC ** 2


def seq_uniform():
    return rng.random((NMAX, 2)) * L


GRID_M = 240
gax = (np.arange(GRID_M) + 0.5) * L / GRID_M
GRID = np.stack(np.meshgrid(gax, gax, indexing="ij"), -1).reshape(-1, 2)


def seq_farthest():
    near = np.full(len(GRID), np.inf)
    out = np.empty((NMAX, 2))
    j = rng.integers(len(GRID))
    for i in range(NMAX):
        out[i] = GRID[j]
        d = np.abs(GRID - GRID[j])
        d = np.minimum(d, L - d)
        near = np.minimum(near, np.hypot(d[:, 0], d[:, 1]))
        top = np.flatnonzero(near >= near.max() - 1e-12)
        j = top[rng.integers(len(top))]
    return out


def seq_ladder():
    pts = np.empty((0, 2))
    out = []
    for jlev in range(8):                                # minimum distance 4 down to 0.354, ratio sqrt(2)
        new = pd_add(pts, L, 4.0 * 2 ** (-jlev / 2), rng)
        fresh = new[len(pts):]
        out.append(fresh[rng.permutation(len(fresh))])   # level by level, random order inside a level
        pts = new
    return np.vstack(out)[:NMAX]


def seq_walk():
    ang = rng.random(NMAX) * 2 * np.pi
    steps = R_DISC * np.c_[np.cos(ang), np.sin(ang)]
    return (rng.random(2) * L + np.cumsum(steps, 0)) % L


HPIX = 2400                                          # raster of the periodic box, pixel side L / 2400 = R_DISC / 60
PAX = (np.arange(HPIX) + 0.5) * L / HPIX
W = int(np.ceil(R_DISC / (L / HPIX))) + 1
OFF = np.arange(-W, W + 1)


def first_hit(sites):
    """Index of the first site within R_DISC of every pixel centre of the box (len(sites) if none): the covered
    area is computed on the raster, without sampled disc positions."""
    first = np.full((HPIX, HPIX), len(sites), dtype=np.int32)
    own = np.zeros(len(sites))
    for i, (x, y) in enumerate(sites):
        ix = (int(x / L * HPIX) + OFF) % HPIX
        iy = (int(y / L * HPIX) + OFF) % HPIX
        dx = np.abs(PAX[ix] - x); dx = np.minimum(dx, L - dx)
        dy = np.abs(PAX[iy] - y); dy = np.minimum(dy, L - dy)
        m = dx[:, None] ** 2 + dy[None, :] ** 2 <= R_DISC ** 2
        own[i] = m.sum() / HPIX ** 2
        sub = first[np.ix_(ix, iy)]
        first[np.ix_(ix, iy)] = np.where(m & (sub > i), i, sub)
    return first.ravel(), np.cumsum(own)



STRATS = {"uniform random": seq_uniform, "farthest point": seq_farthest,
          "Poisson-disk ladder": seq_ladder, "random walk": seq_walk}
NS = np.unique(np.round(np.geomspace(1, NMAX, 60)).astype(int))
A_GRID = np.pi * R_DISC ** 2
rows = []
for name, fn in STRATS.items():
    hit, ratio = [], []
    for _ in range(NREP):
        f, cum = first_hit(fn())
        h = np.array([(f < n).mean() for n in NS])
        b = np.minimum(1.0, cum[NS - 1])                 # sum of the raster areas of the first n discs, over V
        hit.append(h); ratio.append(h / b)
    hit, ratio = np.array(hit), np.array(ratio)
    for k, n in enumerate(NS):
        bound = min(1.0, n * A_GRID / V)
        rows.append(dict(strategy=name, n=n, hit_mean=hit[:, k].mean(), hit_max=hit[:, k].max(), bound=bound,
                         ratio_mean=ratio[:, k].mean(), ratio_max=ratio[:, k].max()))
    print(name, "done", flush=True)
A = pd.DataFrame(rows)
A.to_csv("free_sampler_bound_exact.csv", index=False)
for name, g in A.groupby("strategy", sort=False):
    print(f"{name:20s} largest covered share over bound {g.ratio_max.max():.4f}; mean ratio at N = 10: "
          f"{g[g.n == 10].ratio_mean.iloc[0]:.3f}, at N = 700: {g[g.n == 700].ratio_mean.iloc[0]:.3f}")
lad = A[(A.strategy == "Poisson-disk ladder") & (A.n <= 150)]
print(f"ladder, N <= 150: covered share over bound between {lad.ratio_mean.min():.4f} and {lad.ratio_mean.max():.4f}")
