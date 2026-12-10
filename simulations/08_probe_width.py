"""Probe of finite width: a square probe of side a centred on each design site, disc inclusions of radius r, d = 2.
A probe detects the inclusion when the two overlap. The claim tested: this equals a point probe on the inclusion
dilated by the reflected probe, so the hit probability in the exact regime is lambda times the dilated area
(Steiner: pi r^2 + 4 a r + a^2), and K counted on the dilated shape obeys the two-term identity.
Writes probe_width_checks.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree
rng = np.random.default_rng(20261217)

def pd_maximal(L, rng, nbatch=40, gpd=16, d=2):
    bs = int(20*L*L); pts = np.empty((0, d))
    for b in range(nbatch):
        c = rng.random((bs, d))*L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=1.0); c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(1.0, output_type='ndarray'); nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c])
    m = int(np.ceil(L*gpd)); ax = (np.arange(m)+0.5)*L/m
    Gd = np.stack(np.meshgrid(ax, ax, indexing='ij'), -1).reshape(-1, d)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U-u); dl = np.minimum(dl, L-dl); U = U[(dl**2).sum(1) > 1.0]
    return np.vstack([pts, np.array(add)]) if add else pts

L, NDES, M, KMAX = 30.0, 40, 200_000, 8
CASES = [(0.10, 0.10), (0.20, 0.20), (0.15, 0.40), (0.30, 0.10), (0.05, 0.50), (0.30, 0.30), (0.40, 0.20), (0.35, 0.40)]   # (r, a)
acc = {c: [] for c in CASES}
for it in range(NDES):
    pts = pd_maximal(L, rng); N = len(pts); lam = N/L**2; tree = cKDTree(pts, boxsize=L)
    # pair distances of the design, for b2 of the dilated shape
    pr = tree.query_pairs(1.6, output_type='ndarray'); dv = pts[pr[:, 0]] - pts[pr[:, 1]]; dv -= L*np.round(dv/L)
    ctr = rng.random((M, 2))*L
    for (r, a) in CASES:
        reach = r + a/np.sqrt(2)
        dist, idx = tree.query(ctr, k=KMAX, distance_upper_bound=reach)
        ok = np.isfinite(dist); K = np.zeros(M, int)
        for k in range(KMAX):
            m = ok[:, k]
            if not m.any(): break
            dl = pts[idx[m, k]] - ctr[m]; dl -= L*np.round(dl/L)
            # square probe centred on the site overlaps the disc: distance from disc centre to the square <= r
            gap = np.maximum(np.abs(dl) - a/2, 0); K[m] += (gap**2).sum(1) <= r*r
        # b2 of the dilated shape T = disc + square (rounded square): covariogram by Monte Carlo over T
        u = (rng.random((400_000, 2)) - 0.5)*(2*r + a); g = np.maximum(np.abs(u) - a/2, 0); u = u[(g**2).sum(1) <= r*r]
        areaT = np.pi*r*r + 4*a*r + a*a
        hs = dv[(dv**2).sum(1) < (2*r + a*np.sqrt(2))**2]; b2 = 0.0
        if len(hs):
            sel = hs[rng.integers(len(hs), size=1500)]; sub = u[:1500]
            v = sub[None, :, :] + sel[:, None, :]; g = np.maximum(np.abs(v) - a/2, 0)
            # sum over unordered design pairs of |T ∩ (T + h)| / V
            b2 = ((g**2).sum(-1) <= r*r).mean()*areaT*len(hs)/L**2
        acc[(r, a)].append((lam, (K >= 1).mean(), K.mean(), (K*(K-1)/2).mean(), K.max(), b2))
rows = []
for (r, a), v in acc.items():
    v = np.array(v); n = len(v); lam = v[:, 0].mean(); areaT = np.pi*r*r + 4*a*r + a*a
    hit, se = v[:, 1].mean(), v[:, 1].std(ddof=1)/np.sqrt(n); diam = 2*r + a*np.sqrt(2)
    two = v[:, 2] - v[:, 3]; d2 = v[:, 1] - two
    rows.append(dict(r=r, a=a, dilated_diameter=diam, lam=lam, mu_formula=lam*areaT, mean_K=v[:, 2].mean(), P_hit=hit, se=se,
                     z_one_term=(hit - lam*areaT)/se if diam <= 1 else np.nan, maxK=int(v[:, 4].max()),
                     b2_counted=v[:, 3].mean(), b2_from_design_pairs=v[:, 5].mean(), two_term=two.mean(),
                     z_two_term=d2.mean()/(d2.std(ddof=1)/np.sqrt(n)) if v[:, 4].max() <= 2 and d2.std() > 0 else np.nan))
R = pd.DataFrame(rows); R.to_csv('probe_width_checks.csv', index=False)
pd.set_option('display.width', 250); print(R.round(4).to_string(index=False))
