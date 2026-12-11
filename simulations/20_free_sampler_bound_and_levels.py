"""Two geometric checks in d = 2.

Part A. Bound for a sampler free to place its sites anywhere. A disc of radius r is hidden at a uniform random
position in a periodic box of area V. A sequence of N point measurements hits it with probability equal to the
covered share of the box, the union of N discs of radius r around the sites, which is at most N pi r^2 / V. Before
the first hit every measurement returns nothing, so a strategy that reacts to its measurements follows one fixed
sequence up to that point; sequences therefore cover adaptive strategies. Four ways of placing sites are compared:
uniform random; farthest point (each site at the largest gap); a nested Poisson-disk ladder measured level by
level; and a random walk with steps of one disc radius.

Part B. What a scan without a hit excludes, level by level. A nested Poisson-disk ladder with level ratio sqrt(2)
runs from minimum distance 1 to 1/4. For each level the hit probability p of a disc against its radius is measured
and turned into the largest number of disjoint discs that a null scan leaves at 95 % confidence,
floor(ln 0.05 / ln(1 - p)). The level curves are compared with the single-design curve of script 01 rescaled to
the level's minimum distance.

Writes free_sampler_bound.csv, exclusion_by_level.csv and free_sampler_bound_and_levels.png in the current directory.

Usage: python simulations/20_free_sampler_bound_and_levels.py [results_dir]
"""
import pathlib
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

RES = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / "results"
rng = np.random.default_rng(20261211)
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


def first_hit(sites):
    """Index of the first site within R_DISC of each of NCEN random disc centres (len(sites) if none)."""
    cen = rng.random((NCEN, 2)) * L
    tree = cKDTree(cen, boxsize=L)
    first = np.full(NCEN, len(sites))
    for i, idx in enumerate(tree.query_ball_point(sites, R_DISC)):
        idx = np.asarray(idx, dtype=int)
        if len(idx):
            first[idx] = np.minimum(first[idx], i)
    return first


STRATS = {"uniform random": seq_uniform, "farthest point": seq_farthest,
          "Poisson-disk ladder": seq_ladder, "random walk": seq_walk}
NS = np.unique(np.round(np.geomspace(1, NMAX, 60)).astype(int))
rowsA = []
for name, fn in STRATS.items():
    hit = []
    nsites = []
    for _ in range(NREP):
        s = fn()
        nsites.append(len(s))
        f = first_hit(s)
        hit.append([(f < n).mean() if n <= len(s) else np.nan for n in NS])
    hit = np.array(hit)
    for k, n in enumerate(NS):
        col = hit[:, k]
        if np.isnan(col).any():
            continue
        bound = min(1.0, n * AREA / V)
        se = np.sqrt(max(bound * (1 - bound), 1e-12) / NCEN)
        rowsA.append(dict(strategy=name, n=n, hit_mean=col.mean(), hit_max=col.max(), bound=bound,
                          largest_excess_se=(col.max() - bound) / se))
    print(f"{name}: sites per sequence {min(nsites)}-{max(nsites)}")
A = pd.DataFrame(rowsA)
A.to_csv("free_sampler_bound.csv", index=False)
print(f"disc radius {R_DISC}, box area {V:.0f}, bound reaches 1 at N = {V / AREA:.0f}")
for name in STRATS:
    g = A[A.strategy == name]
    sel = g[g.n.isin([10, 50, 99, 197, 392, 700])]
    print(name, "| largest excess over the bound:", f"{g.largest_excess_se.max():.2f} se |",
          "hit/bound at N =", dict(zip(sel.n, (sel.hit_mean / sel.bound).round(3))))
small = A[(A.strategy == "Poisson-disk ladder") & (A.n <= 150)]
print(f"ladder, N <= 150 (minimum distance at least two disc radii): hit/bound between "
      f"{(small.hit_mean / small.bound).min():.4f} and {(small.hit_mean / small.bound).max():.4f}")

# ------------------------------------------------------------------ Part B
NDES = 6
LEVELS = [2 ** (-j / 2) for j in range(5)]              # minimum distance 1 down to 1/4
RADII = np.round(np.arange(0.02, 1.101, 0.02), 2)       # in units of the coarsest minimum distance
ALPHA = 0.05
pl = np.zeros((NDES, len(LEVELS), len(RADII)))
counts = np.zeros((NDES, len(LEVELS)))
for ides in range(NDES):
    pts = np.empty((0, 2))
    cen = rng.random((200_000, 2)) * L
    for k, rp in enumerate(LEVELS):
        pts = pd_add(pts, L, rp, rng)
        counts[ides, k] = len(pts)
        d1, _ = cKDTree(pts, boxsize=L).query(cen, k=1)
        pl[ides, k] = [(d1 <= r).mean() for r in RADII]
p_mean = pl.mean(0)
h = pd.read_csv(RES / "hit_curves_by_dimension.csv")
h = h[h.d == 2].sort_values("r")


def n_upper(p):
    return 0 if p >= 1 else int(np.floor(np.log(ALPHA) / np.log(1 - p) + 1e-9))


rowsB = []
for k, rp in enumerate(LEVELS):
    for i, r in enumerate(RADII):
        scaled = np.interp(r / rp, h.r, h.hit_probability) if 0.1 <= r / rp <= 1.1 else np.nan
        rowsB.append(dict(level=k, min_distance=rp, sites=counts[:, k].mean(), radius=r, hit_probability=p_mean[k, i],
                          hit_single_design_rescaled=scaled, n_upper_95=n_upper(p_mean[k, i])))
B = pd.DataFrame(rowsB)
B.to_csv("exclusion_by_level.csv", index=False)
print("sites per level:", counts.mean(0).round(0).tolist())
print("hit probability never falls from one level to the next, in every design:", bool((np.diff(pl, axis=1) >= 0).all()))
d = (B.hit_probability - B.hit_single_design_rescaled).abs()
print(f"largest difference between a level curve and the rescaled single-design curve: {d.max():.3f} "
      f"(level {int(B.loc[d.idxmax(), 'level'])}, radius {B.loc[d.idxmax(), 'radius']})")
piv = B.pivot(index="radius", columns="level", values="n_upper_95")
print(piv.loc[[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]].to_string())
print("smallest radius at which a null scan excludes a single disc, by level:",
      {k: float(min(r for r in RADII if all(piv.loc[q, k] == 0 for q in RADII if q >= r))) for k in range(len(LEVELS))})

# ------------------------------------------------------------------ figure
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.38))
nn = np.geomspace(1, NMAX, 200)
a.plot(nn, np.minimum(1, nn * AREA / V), color="k", lw=1.0, ls="--", label=r"bound, $N|S|/V$")
styles = {"Poisson-disk ladder": ("#08306b", "-"), "farthest point": ("#4292c6", "-"),
          "uniform random": ("0.45", "-"), "random walk": ("#b2182b", "-")}
for name, (col, ls) in styles.items():
    g = A[A.strategy == name]
    a.plot(g.n, g.hit_mean, color=col, ls=ls, lw=1.2, label=name)
a.set_xscale("log"); a.set_yscale("log")
a.set_xticks([1, 10, 100, 700]); a.set_xticklabels(["1", "10", "100", "700"])
a.set_yticks([0.001, 0.01, 0.1, 1]); a.set_yticklabels(["0.001", "0.01", "0.1", "1"]); a.minorticks_off()
a.set_xlabel("measurements, N"); a.set_ylabel("probability that the disc is hit")
a.legend(loc="lower right", handlelength=1.6, labelspacing=0.25)
ramp = plt.cm.Blues(np.linspace(0.35, 1.0, len(LEVELS)))
rr = np.linspace(RADII.min(), RADII.max(), 400)
for k, rp in enumerate(LEVELS):
    pp = np.clip(np.interp(rr, RADII, p_mean[k]), 0, 1 - 1e-12)
    cont = np.where(np.interp(rr, RADII, p_mean[k]) < 1, np.log(ALPHA) / np.log(1 - pp), np.nan)
    b.plot(rr, cont, color=ramp[k], lw=1.2, label=f"{rp:.2f}")
b.axhline(1, color="0.6", lw=0.6, ls=":", zorder=0)
b.set_yscale("log"); b.set_ylim(0.5, 3000); b.set_xlim(0, 1.1)
b.set_yticks([1, 10, 100, 1000]); b.set_yticklabels(["1", "10", "100", "1k"]); b.minorticks_off()
b.set_xlabel("disc radius, in units of the coarsest minimum distance")
b.set_ylabel("largest number of discs\nleft by a null scan (95 %)")
b.legend(title="minimum distance\nof the level", loc="upper right", handlelength=1.4, labelspacing=0.25)
for ax_, letter in ((a, "a"), (b, "b")):
    ax_.text(-0.2, 1.03, letter, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig("free_sampler_bound_and_levels.png")
plt.close(fig)
