"""Number found among n inclusions against the binomial law, d = 2.
Writes found_count_campaigns.csv and found_count_vs_binomial.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, time, os, pickle
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.special import betainc
from scipy.stats import binom, betabinom
rng = np.random.default_rng(20261211)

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

def place(n, sep, L, rng):
    m = 5*n
    while True:
        c = rng.random((m, 2))*L; dl = np.abs(c[:, None]-c[None]); dl = np.minimum(dl, L-dl); D2 = (dl**2).sum(-1); kept = []
        for i in range(m):
            if not kept or (D2[i, kept] >= sep*sep).all():
                kept.append(i)
                if len(kept) == n: return c[kept]


rng = np.random.default_rng(20261212)
RS = [0.4, 0.6, 0.8]; FSS = [0.2, 0.5]; recs = []; t0 = time.time()
for L, ndes, n in [(14.0, 250, 20), (27.75, 90, 50)]:
    for it in range(ndes):
        pts = pd_maximal(L, rng, nbatch=25); N = len(pts)
        for f in FSS:
            for mode in ('bern', 'fixed'):
                for rep in range(6):
                    meas = pts[rng.random(N) < f] if mode == 'bern' else pts[rng.choice(N, int(round(f*N)), replace=False)]
                    tree = cKDTree(meas, boxsize=L)
                    for r in RS:
                        xd = (tree.query(place(n, 2*r, L, rng), k=1)[0] <= r).sum()
                        xo = (tree.query(rng.random((n, 2))*L, k=1)[0] <= r).sum()
                        recs.append((L, it, N, n, f, mode, r, xd, xo))
    print(L, 'done', round(time.time()-t0), 's', flush=True)
C = pd.DataFrame(recs, columns=['L', 'des', 'N', 'n', 'f', 'mode', 'r', 'X_disjoint', 'X_overlap_ok'])
C.to_csv('found_count_campaigns.csv', index=False)
res = []
for (L, f, mode, r), g in C.groupby(['L', 'f', 'mode', 'r']):
    n = g.n.iloc[0]; row = dict(N=round(g.N.mean()), n=n, f=f, mode=mode, r=r, campaigns=len(g))
    p = g.X_overlap_ok.mean()/n; row['p'] = p
    for k in ('X_disjoint', 'X_overlap_ok'):
        X = g[k]; ph = X.mean()/n; xs = max(int(binom.ppf(0.05, n, ph)) - 1, 0)
        row[k+'_mean/n'] = ph; row[k+'_varratio'] = X.var(ddof=1)/(n*ph*(1-ph))
        row[k+'_x'] = xs; row[k+'_tail_obs'] = (X <= xs).mean(); row[k+'_tail_binom'] = binom.cdf(xs, n, ph)
    res.append(row)
Rz = pd.DataFrame(res); Rz.to_csv('found_count_vs_binomial.csv', index=False)
pd.set_option('display.width', 250)
print(Rz.round(3).to_string(index=False))
print("\nmean variance ratio, by N and mode:"); print(Rz.groupby(['N', 'mode'])[['X_disjoint_varratio', 'X_overlap_ok_varratio']].mean().round(3).to_string())
print("share of cells where observed lower tail exceeds the binomial tail by more than 2 se:")
se = np.sqrt(Rz.X_disjoint_tail_binom*(1-Rz.X_disjoint_tail_binom)/Rz.campaigns)
print('disjoint', ((Rz.X_disjoint_tail_obs - Rz.X_disjoint_tail_binom) > 2*se).mean(), ' overlap-allowed', ((Rz.X_overlap_ok_tail_obs - Rz.X_overlap_ok_tail_binom) > 2*se).mean())
