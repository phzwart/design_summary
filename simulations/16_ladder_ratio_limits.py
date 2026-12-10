"""How fine can the ladder of a nested Poisson-disk design be? d = 2.
Nested maximal designs are built from minimum distance 1 down to 1/4 with level ratios 2, sqrt(2), 2^(1/4) and 2^(1/8),
and compared at the common finest level with a design generated directly at 1/4: number of sites, share of sites added by
the last level, hit probability of discs of radius 0.5 and 0.7 minimum distances, and the largest empty disc.
Writes ladder_ratio_limits.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree
rng = np.random.default_rng(20261226)

def pd_add(pts, L, r, rng, nbatch=25, gpd=16):
    n = L/r; bs = int(20*n*n)
    for b in range(nbatch):
        c = rng.random((bs, 2))*L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=r); c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(r, output_type='ndarray'); nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c]) if len(pts) else c
        if len(c) == 0 and b > 3: break
    m = int(np.ceil(n*gpd)); ax = (np.arange(m)+0.5)*L/m
    Gd = np.stack(np.meshgrid(ax, ax, indexing='ij'), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=r)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U-u); dl = np.minimum(dl, L-dl); U = U[(dl**2).sum(1) > r*r]
    return np.vstack([pts, np.array(add)]) if add else pts

L, RF = 12.0, 0.25; rows = []
LAD = {"direct": 0, "ratio 2": 2, "ratio sqrt(2)": 4, "ratio 2^(1/4)": 8, "ratio 2^(1/8)": 16}
for ides in range(6):
    for name, k in LAD.items():
        pts = np.empty((0, 2)); counts = []
        radii = [RF] if k == 0 else [4.0**(-j/k) for j in range(k + 1)]
        for r in radii: pts = pd_add(pts, L, r, rng); counts.append(len(pts))
        tree = cKDTree(pts, boxsize=L); c = rng.random((200000, 2))*L; d1, _ = tree.query(c, k=1)
        growth = np.array(counts[1:])/np.array(counts[:-1]) if len(counts) > 1 else np.array([np.nan])
        rows.append(dict(design=ides, ladder=name, levels=len(radii), sites=len(pts), packing=len(pts)*np.pi*(RF/2)**2/L**2,
                         share_added_by_last_level=(counts[-1] - counts[-2])/counts[-1] if len(counts) > 1 else 1.0,
                         growth_per_level_mean=np.nanmean(growth), growth_per_level_min=np.nanmin(growth),
                         hit_r050=(d1 <= 0.5*RF).mean(), hit_r070=(d1 <= 0.7*RF).mean(), hit_r085=(d1 <= 0.85*RF).mean(), largest_empty_disc=d1.max()/RF))
R = pd.DataFrame(rows); R.to_csv("ladder_ratio_limits.csv", index=False)
S = R.groupby("ladder").mean(numeric_only=True).drop(columns="design").reindex(list(LAD)); S["se_hit_r070"] = R.groupby("ladder").hit_r070.std(ddof=1)/np.sqrt(6)
pd.set_option("display.width", 250); print(S.round(4).to_string())
