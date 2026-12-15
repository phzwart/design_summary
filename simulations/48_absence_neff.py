"""Effective number of independent features for the limit after a scan without a hit, on fixed Poisson-disk designs.

The limit n_max = floor(ln a / ln(1 - p)) assumes P(no hit | n features) <= (1 - p)^n, proved for independent uniform
sites. On a Poisson-disk design the misses of nearby features are correlated (pair-miss table, script 27). Here the
design is held fixed and the features are placed at random, and the share of placements with no hit estimates
P(no hit | n, design) directly. The effective number

    n_eff = ln P_hat / ln(1 - p)

equals n when misses are independent and falls below n when they cluster. Three arrangements of n disjoint discs of
radius R are placed with a uniform random position and orientation on the periodic box:
  random   - disjoint discs at independent uniform positions (as script 22);
  chain    - a straight chain at the spacing of largest joint-miss excess (script 27: 1.175, 1.225, 1.325 r_P for
             R = 0.3, 0.4, 0.5), the arrangement least favourable to the limit among those measured;
  cluster  - a hexagonal patch at that spacing.
p is the single-disc hit probability on the same designs. The confidence band comes from a bootstrap over designs
(resampling whole designs, so that it carries the variation between designs). The empirical limit is the largest n
whose upper 95 % bootstrap bound of P_hat stays at or above 0.05.

Designs: the generator of script 22 (maximal Poisson-disk, box side 30 r_P), copied unchanged. Point probe, all sites
measured. Units r_P = 1.

Writes absence_neff.csv (per arrangement, radius and n) and absence_neff_limits.csv.
Run from the folder that should receive the output tables.
"""
import ast, os, time
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261215
rng = np.random.default_rng(SEED)
L = 30.0
RADII = {0.3: 1.175, 0.4: 1.225, 0.5: 1.325}           # radius: spacing of largest joint-miss excess (script 27)
NMAX, NDES, NPLACE, NBOOT, ALPHA = 24, 20, 4000, 2000, 0.05

src = open(os.path.join(HERE, '22_null_scan_by_number_present.py')).read()
mod = ast.parse(src)
ns = dict(np=np, cKDTree=cKDTree, defaultdict=defaultdict)
exec(compile(ast.Module(body=[n for n in mod.body if isinstance(n, ast.FunctionDef) and n.name == 'pd_maximal'],
                        type_ignores=[]), '22_null_scan_by_number_present.py', 'exec'), ns)
pd_maximal = ns['pd_maximal']


def arrangement(kind, n, R, s):
    """Centres of n disjoint discs, before a random shift and rotation."""
    if kind == 'chain':
        return np.column_stack([np.arange(n) * s, np.zeros(n)])
    if kind == 'cluster':
        k = int(np.ceil(np.sqrt(n))) + 2
        g = np.array([(i + 0.5 * (j % 2), j * np.sqrt(3) / 2) for j in range(k) for i in range(k)]) * s
        g -= g.mean(0)
        return g[np.argsort(np.hypot(g[:, 0], g[:, 1]))[:n]]
    out = np.empty((0, 2))                                 # random disjoint, as script 22
    while len(out) < n:
        c = rng.random(2) * L
        if len(out):
            d = np.abs(out - c); d = np.minimum(d, L - d)
            if (np.hypot(d[:, 0], d[:, 1]) < 2 * R).any():
                continue
        out = np.vstack([out, c])
    return out


t0 = time.time()
designs = [pd_maximal(L, rng) for _ in range(NDES)]
print(f"{NDES} designs, density {np.mean([len(p) for p in designs]) / L**2:.4f}  [{time.time()-t0:.0f}s]", flush=True)
rows = []
for R, s in RADII.items():
    for kind in ('random', 'chain', 'cluster'):
        nohit = np.zeros((NDES, NMAX))                     # per design: share of placements with no hit among first n
        single = np.zeros(NDES)
        for i, pts in enumerate(designs):
            tree = cKDTree(pts, boxsize=L)
            single[i] = (tree.query(rng.random((20000, 2)) * L, k=1)[0] <= R).mean()
            first = np.full(NPLACE, NMAX)
            for j in range(NPLACE):
                c = arrangement(kind, NMAX, R, s)
                if kind != 'random':
                    th = rng.uniform(0, 2 * np.pi); Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
                    c = c @ Rm.T + rng.random(2) * L
                hit = tree.query(c % L, k=1)[0] <= R
                if hit.any(): first[j] = int(np.argmax(hit))
            nohit[i] = [(first >= n).mean() for n in range(1, NMAX + 1)]
        p = single.mean()
        B = rng.integers(NDES, size=(NBOOT, NDES))
        boot = nohit[B].mean(1)                            # (NBOOT, NMAX)
        bp = single[B].mean(1)
        for n in range(1, NMAX + 1):
            P = nohit[:, n - 1].mean()
            with np.errstate(divide='ignore'):
                neff = np.log(P) / np.log(1 - p) if P > 0 else np.inf
                nb = np.log(np.maximum(boot[:, n - 1], 1e-300)) / np.log(1 - bp)
            rows.append(dict(R=R, spacing=s if kind != 'random' else np.nan, arrangement=kind, n=n, p=p,
                             P_nohit=P, P_nohit_lo=np.quantile(boot[:, n - 1], 0.025),
                             P_nohit_hi=np.quantile(boot[:, n - 1], 0.975), binomial=(1 - p) ** n,
                             n_eff=neff, n_eff_lo=np.quantile(nb, 0.025), n_eff_hi=np.quantile(nb, 0.975)))
        print(f"R={R} {kind}: p={p:.4f}  [{time.time()-t0:.0f}s]", flush=True)

df = pd.DataFrame(rows)
lim = []
for (R, kind), g in df.groupby(['R', 'arrangement']):
    p = g.p.iloc[0]
    lim.append(dict(R=R, arrangement=kind, p=p, n_max_binomial=int(np.floor(np.log(ALPHA) / np.log(1 - p))),
                    n_max_observed=int(g[g.P_nohit >= ALPHA].n.max()) if (g.P_nohit >= ALPHA).any() else 0,
                    n_max_upper95=int(g[g.P_nohit_hi >= ALPHA].n.max()) if (g.P_nohit_hi >= ALPHA).any() else 0,
                    neff_over_n_at_limit=float((g.n_eff / g.n)[g.n == max(1, int(np.floor(np.log(ALPHA) / np.log(1 - p))))].iloc[0])))
lim = pd.DataFrame(lim)
df.to_csv('absence_neff.csv', index=False); lim.to_csv('absence_neff_limits.csv', index=False)
print(lim.to_string(index=False))
