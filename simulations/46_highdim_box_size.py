"""Box-size check for the hard-core designs in four and six dimensions (script 04).

Script 04 drew its designs in periodic boxes of side 8.3 (d = 4) and 4.6 (d = 6) minimum distances. Here the same
dart throwing (batches of 20 000 candidates, number of batches proportional to the box volume) is repeated in the
original box and in a box of side 11.0 (d = 4) or 5.8 (d = 6), two designs each, and the site density, the largest
empty ball found among sampled points and the hit probability of a ball of radius 0.5, 0.75 and 1.0 are compared.

Writes highdim_box_size.csv in the current directory.

Usage: python simulations/46_highdim_box_size.py
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

rng = np.random.default_rng(20261213)
M = 50000


def rsa(d, L, rng, nbatch, bs=20000):
    pts = np.empty((0, d))
    for b in range(nbatch):
        c = rng.random((bs, d)) * L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=1.0, workers=-1)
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
    return pts


rows = []
for d, L0, L1 in ((4, 8.3, 11.0), (6, 4.6, 5.8)):
    for L in (L0, L1):
        nb = int(round(150 * (L / L0) ** d))
        for it in range(2):
            pts = rsa(d, L, rng, nb)
            tree = cKDTree(pts, boxsize=L)
            ctr = rng.random((M, d)) * L
            dist, _ = tree.query(ctr, k=1, workers=-1)
            rec = dict(d=d, side=L, design=it, sites=len(pts), density=len(pts) / L ** d, largest_empty=dist.max())
            for r in (0.5, 0.75, 1.0):
                rec[f"hit_{r}"] = (dist <= r).mean()
            rows.append(rec)
            print(rec, flush=True)
T = pd.DataFrame(rows)
T.to_csv("highdim_box_size.csv", index=False)
S = T.groupby(["d", "side"]).mean(numeric_only=True).reset_index()
print(S.round(4).to_string(index=False))
for d, g in S.groupby("d"):
    a, b = g.iloc[0], g.iloc[1]
    print(f"d = {d}: density {a.density:.4f} vs {b.density:.4f}; largest change in hit probability "
          f"{max(abs(a[f'hit_{r}'] - b[f'hit_{r}']) for r in (0.5, 0.75, 1.0)):.4f}")
