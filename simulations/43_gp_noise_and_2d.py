"""Sites of greatest posterior variance: dependence on the noise term (1D) and a two-dimensional Matern run.

Part A, one dimension, as script 18 (squared-exponential kernel, length scale 1/16, 1000 grid points on [0, 1]):
the step at which a site is first measured twice and the nearest-site distance at that step, for white-noise
variances 1e-6 to 1e-2, 30 campaigns each, 200 steps.

Part B, two dimensions: Matern kernel with smoothness 5/2, length scale 1/8, unit variance, noise 1e-4, on a
64 by 64 grid of the unit square (not periodic). Each of 20 campaigns starts at a random grid point and measures
the grid point of largest posterior variance. For the first n = 25, 50 and 100 sites the ratio of the smallest
pairwise distance to the covering radius (largest distance from a grid point to its nearest site) is recorded,
together with the coefficient of variation of nearest-neighbour distances. The same quantities are recorded for
uniform random sites and for a maximal Poisson-disk pattern with the same number of sites (random sequential
addition on the same grid, minimum distance lowered until n sites fit).

Writes gp_noise_first_repeat.csv and gp_2d_matern_pattern.csv in the current directory.

Usage: python simulations/43_gp_noise_and_2d.py
"""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

rng = np.random.default_rng(20261213)

# ---------------------------------------------------------------- Part A
NG, ELL, NIT = 1000, 1 / 16, 200
xg = np.linspace(0, 1, NG)
K1 = np.exp(-0.5 * (xg[:, None] - xg[None, :]) ** 2 / ELL ** 2)
rows = []
for noise in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
    for c in range(30):
        C = np.asfortranarray(K1.copy())
        var = np.ones(NG)
        seen = np.zeros(NG, bool)
        j = rng.integers(NG)
        rep = None
        chosen = []
        for it in range(NIT):
            if seen[j]:
                rep = it
                break
            seen[j] = True
            chosen.append(xg[j])
            cj = C[:, j].copy()
            C -= np.outer(cj, cj) / (cj[j] + noise)
            var = np.diag(C).copy()
            top = np.flatnonzero(var >= var.max() - 1e-12)
            j = top[rng.integers(len(top))]
        s = np.sort(chosen)
        rows.append(dict(noise=noise, campaign=c, first_repeat=rep if rep is not None else np.nan,
                         spacing_at_repeat=np.diff(s).mean() / ELL))
A = pd.DataFrame(rows)
SA = A.groupby("noise").agg(first_repeat_median=("first_repeat", "median"), first_repeat_min=("first_repeat", "min"),
                            first_repeat_max=("first_repeat", "max"), spacing_over_ell=("spacing_at_repeat", "median")).reset_index()
SA.to_csv("gp_noise_first_repeat.csv", index=False)
print(SA.to_string(index=False))

# ---------------------------------------------------------------- Part B
M, ELL2, NOISE2, NSITE = 64, 1 / 8, 1e-4, 100
ax = (np.arange(M) + 0.5) / M
G = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
D = np.sqrt(((G[:, None, :] - G[None, :, :]) ** 2).sum(-1))
a = np.sqrt(5) * D / ELL2
K2 = (1 + a + a ** 2 / 3) * np.exp(-a)
del D, a
gtree = cKDTree(G)


def stats(P):
    dmin = pdist(P).min()
    cover = cKDTree(P).query(G)[0].max()
    nn = cKDTree(P).query(P, k=2)[0][:, 1]
    return dmin / cover, nn.std() / nn.mean()


def rsa(n):
    r = 1.2 / np.sqrt(n)
    while True:
        order = rng.permutation(len(G))
        pts = []
        for i in order:
            p = G[i]
            if all(np.hypot(*(p - q)) >= r for q in pts):
                pts.append(p)
        if len(pts) >= n:
            return np.array(pts[:n])
        r *= 0.97


rows = []
for c in range(20):
    C = K2.copy()
    j = rng.integers(len(G))
    sites = []
    for it in range(NSITE):
        sites.append(G[j])
        cj = C[:, j].copy()
        C -= np.outer(cj, cj) / (cj[j] + NOISE2)
        var = np.diag(C)
        top = np.flatnonzero(var >= var.max() - 1e-12)
        j = top[rng.integers(len(top))]
    sites = np.array(sites)
    for n in (25, 50, 100):
        for kind, P in (("max variance", sites[:n]), ("uniform random", rng.random((n, 2))), ("Poisson-disk", rsa(n))):
            q, cv = stats(P)
            rows.append(dict(campaign=c, n=n, placement=kind, mindist_over_cover=q, nn_cv=cv))
B = pd.DataFrame(rows)
SB = B.groupby(["n", "placement"]).agg(mindist_over_cover=("mindist_over_cover", "mean"), nn_cv=("nn_cv", "mean")).reset_index()
SB.to_csv("gp_2d_matern_pattern.csv", index=False)
print(SB.round(3).to_string(index=False))
