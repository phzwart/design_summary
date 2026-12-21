"""Hit rates of six-dimensional designs on the mirror-alignment landscapes, against the prediction from size and shape.

The regions of script 52 (at least 0.5, 0.7 or 0.9 of the largest flux of a mirror pair) are the features. A periodic
design of N sites in the unit cube is shifted at random, 40 shifts per mirror pair, and the flux is evaluated at every
site. A region is hit if a site lies in it. Designs: hard-core patterns by random sequential addition (generator of
script 04, box edges 2.6 to 4.6 minimum distances), scrambled Sobol nets and uniform random sites, at equal N.

The prediction uses the volume |S| and the pair term G of each region alone: the matched binomial of the paper with
mu = N |S| and G the pair correlation of the hard-core design averaged over pairs of points drawn from the region.
For regions of level 0.9 in two pieces or more, the share of scans that find both of the two largest pieces is compared
with the share that hit the region at all; a hit belongs to the piece of the nearest stored point.

Reads mirror_family.csv and mirror_family.npz. Writes mirror_hit_rates.csv, mirror_hit_summary.csv,
mirror_two_pieces.csv and mirror_budgets.csv.

Run from the folder that holds the tables of script 52.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys, time, ast
import numpy as np, pandas as pd
from multiprocessing import Pool
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kb_optics as KB

SEED = 20261221
SHIFTS, N_DESIGN, LEVELS = 40, 4, (0.5, 0.7, 0.9)
EDGES = (2.6, 3.2, 3.9, 4.6)                                 # box edge in minimum distances
src = open(os.path.join(HERE, '04_balls_d4_to_6.py')).read()  # the generator of script 04, copied without running the study
ns = dict(np=np, cKDTree=cKDTree, defaultdict=defaultdict)
exec(compile(ast.Module(body=[n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'rsa'], type_ignores=[]), 'rsa', 'exec'), ns)
rsa = ns['rsa']
RB = np.linspace(0, 2.0, 41)                                 # bins of the pair correlation, in minimum distances


def torus(a):
    a = np.abs(a); return np.sqrt((np.minimum(a, 1 - a)**2).sum(-1))


def build(L):
    """Designs at one box edge (scaled to the unit cube) and their pair correlation g; g = 1 beyond 2 minimum distances."""
    rng = np.random.default_rng([SEED, int(10*L)]); D = [rsa(6, L, rng, 150)/L for _ in range(N_DESIGN)]
    ref = np.histogram(torus(rng.random((20_000_000, 6)))*L, RB)[0]/2e7
    cnt = sum(np.diff(cKDTree(p, boxsize=1.0).count_neighbors(cKDTree(p, boxsize=1.0), RB/L)) for p in D)/2
    exp = sum(len(p)**2/2 for p in D)*ref
    return D, np.divide(cnt, exp, out=np.zeros(len(ref)), where=ref > 1e-6)


def pair_term(P, L, g):
    """G: the mean of g over pairs of points of a region."""
    i, j = np.triu_indices(len(P), 1); t = torus(P[i] - P[j])*L; k = np.floor(t/RB[1]).astype(int)
    return np.where(k < len(g), g[np.minimum(k, len(g) - 1)], 1.0).mean()


def matched_binomial(mu, G):
    G = min(G, 1 - 1e-9); p = mu*(1 - G)
    return 1.0 if p >= 1 else 1 - (1 - p)**(1/(1 - G))


FAM = pd.read_csv('mirror_family.csv').fillna({'support': ''})
with np.load('mirror_family.npz') as z: Z = {k: z[k] for k in z.files}
DES = None


def study(i):
    row = FAM.iloc[i]; mem = dict(hh=Z['height_h'][i], hv=Z['height_v'][i], act=dict(gain=Z['gain'][i], offset=Z['offset'][i]))
    f = KB.Flux(mem); peak = row.peak_flux; rng = np.random.default_rng([SEED, i]); out, two = [], []
    P = {c: Z[f'points_{c}'][i].astype(float) for c in LEVELS}; P = {c: v[~np.isnan(v[:, 0])] for c, v in P.items()}
    tr = [cKDTree(q[~np.isnan(q[:, 0])]) if (~np.isnan(q[:, 0])).any() else None for q in Z['piece_points'][i].astype(float)]
    for L, (D, g) in DES.items():
        G = {c: pair_term(P[c], L, g) for c in LEVELS}
        for kind in ('hard core', 'Sobol', 'uniform'):
            K = np.zeros((SHIFTS, len(LEVELS)), int); both = np.zeros(SHIFTS, bool); n = np.zeros(SHIFTS, int)
            for s in range(SHIFTS):
                base = D[s % N_DESIGN]; n[s] = len(base)
                if kind == 'Sobol': base = qmc.Sobol(6, scramble=True, seed=rng).random_base2(13)[:len(base)]
                if kind == 'uniform': x = rng.random(base.shape)
                else: x = (base + rng.random(6)) % 1.0
                y = f(x); K[s] = [(y >= c*peak).sum() for c in LEVELS]
                if row.split and K[s, -1]:
                    q = x[y >= 0.9*peak]; d = np.stack([t.query(q)[0] for t in tr]); own = d.argmin(0); both[s] = len(set(own)) == 2
            for j, c in enumerate(LEVELS):
                mu = n.mean()*row[f'volume_{c}']
                out.append(dict(family=row.family, member=row.member, design=kind, box_edge=L, N=n.mean(), level=c, volume=row[f'volume_{c}'],
                                mu=mu, mean_count=K[:, j].mean(), G=G[c], hit=(K[:, j] > 0).mean(), matched_binomial=matched_binomial(mu, G[c]),
                                poisson=1 - np.exp(-mu), bound=min(1, mu)))
            if row.split: two.append(dict(family=row.family, member=row.member, design=kind, N=n.mean(), mu=out[-1]['mu'], hit=(K[:, -1] > 0).mean(), both=both.mean()))
    return out, two


if __name__ == '__main__':
    t0 = time.time(); DES = {L: build(L) for L in EDGES}
    for L, (D, g) in DES.items():
        print('box edge %.1f: N %s, density %.3f, g just beyond contact %.2f' % (L, [len(p) for p in D], np.mean([len(p) for p in D])/L**6, g[20]), flush=True)
    out, two = [], []
    with Pool(2) as pool:                                    # the workers inherit the designs
        for i, (a, b) in enumerate(pool.imap(study, range(len(FAM)))):
            out += a; two += b
            if i % 15 == 14: print(i + 1, 'members', round(time.time() - t0), 's', flush=True)
    H = pd.DataFrame(out); T = pd.DataFrame(two)
    H.to_csv('mirror_hit_rates.csv', index=False, float_format='%.5g'); T.to_csv('mirror_two_pieces.csv', index=False, float_format='%.5g')
    H['N'] = H.N.round()
    S = H.groupby(['design', 'level', 'N'], sort=False).agg(members=('hit', 'size'), median_mu=('mu', 'median'), mean_G=('G', 'mean'), hit=('hit', 'mean'),
        matched_binomial=('matched_binomial', 'mean'), poisson=('poisson', 'mean'), bound=('bound', 'mean')).reset_index()
    S['se'] = np.sqrt(H.assign(v=H.hit*(1 - H.hit)/SHIFTS).groupby(['design', 'level', 'N'], sort=False).v.sum().values)/S.members
    S.to_csv('mirror_hit_summary.csv', index=False, float_format='%.5g')
    pd.set_option('display.width', 200); print(S.round(4).to_string(index=False))
    h = H[H.design == 'hard core']; e = h.assign(b=pd.cut(h.matched_binomial, [0, .05, .2, .4, .6, .8, .95, 1.001]))
    print('\nhard core: simulated hit rate against prediction, all regions'); print(e.groupby('b', observed=True)[['matched_binomial', 'hit', 'poisson']].agg('mean').assign(n=e.groupby('b', observed=True).size()).round(3).to_string())
    print('largest deviation of a mean over one level and N: %.3f' % (S[S.design == 'hard core'].hit - S[S.design == 'hard core'].matched_binomial).abs().max())
    chi = ((h.hit - h.matched_binomial)**2*SHIFTS/(h.matched_binomial*(1 - h.matched_binomial)).clip(lower=1e-3))[(h.matched_binomial > .05) & (h.matched_binomial < .95)]
    print('mean squared deviation over binomial variance: %.2f over %d regions' % (chi.mean(), len(chi)))
    print('mean count over N|S|, all regions: %.4f' % (h.mean_count.sum()/h.mu.sum()))
    B = []                                                   # sites for a hit rate of 0.9 from ln(10)/|S|, the safe choice of the paper
    for (fam, c), d in ((k, FAM[FAM.family == k[0]]) for k in ((a, b) for a in FAM.family.unique() for b in LEVELS)):
        v = np.log(10)/d[f'volume_{c}']; B.append(dict(family=fam, level=c, sites_q10=v.quantile(.1), sites_median=v.median(), sites_q90=v.quantile(.9)))
    B = pd.DataFrame(B); B.to_csv('mirror_budgets.csv', index=False, float_format='%.5g'); print('\nsites for a hit rate of 0.9'); print(B.round({k: 0 for k in ('sites_q10', 'sites_median', 'sites_q90')}).to_string(index=False))
    T['N'] = T.N.round(); print('\nregions in pieces, level 0.9'); print(T.groupby(['design', 'N'])[['mu', 'hit', 'both']].mean().round(3).to_string())
    print(round(time.time() - t0), 's')
