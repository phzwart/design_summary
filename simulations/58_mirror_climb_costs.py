"""From mapping to searching: starts and measurements until a hill climb ends at the top of a mirror-alignment landscape.

The feature to hit is the set of settings from which a climb ends within 5 % of the largest flux (the region of attraction
of the top). Its share b of the domain is the chance of one random start, and n random starts reach the top with
probability 1 - (1 - b)^n. Two plans are compared on every mirror pair:
  climbs   n climbs from uniform random settings
  screen   N points of a scrambled Sobol sequence are measured and one climb starts from the best of them
Measurements are counted as flux evaluations. A climb (script 54) needs the flux and its gradient at every step; the
gradient is counted as six further evaluations (finite differences). The steps are counted until the flux is within 1 %
of the end of that climb, since a real climb stops when it no longer gains.

Per mirror pair: 512 random starts, and 64 Sobol sequences. Reads mirror_family.csv, mirror_family.npz and
mirror_ascent_levels.csv. Writes mirror_climb_costs.csv.

Run from the folder that holds these tables.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import importlib, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import qmc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kb_optics as KB
AS = importlib.import_module('54_mirror_ascent_levels')

SEED = 20261226
STARTS, SCANS, TOL, PER_STEP = 512, 64, 0.05, 7
SCREEN = tuple(2**k for k in range(0, 11))
FAM, Z = AS.FAM, AS.Z
LEV = pd.read_csv('mirror_ascent_levels.csv')


def study(i):
    f = KB.Flux(dict(hh=Z['height_h'][i], hv=Z['height_v'][i], act=dict(gain=Z['gain'][i], offset=Z['offset'][i]))); best = LEV.largest_flux[i]
    rng = np.random.default_rng([SEED, i]); u = rng.random((STARTS, 6)); s = []
    for _ in range(SCANS):
        x = qmc.Sobol(6, scramble=True, seed=rng).random_base2(10); y = f(x); s += [x[y[:n].argmax()] for n in SCREEN]
    X = np.vstack([u, s]); tr = []; end = AS.climb(f, X, best, trace=tr)[1]; steps = np.full(len(X), len(tr) + 1); y0 = f(X)/best
    steps[y0 >= 0.99*end] = 0
    for t, (k, y) in enumerate(tr, 1): j = k[y >= 0.99*end[k]]; steps[j] = np.minimum(steps[j], t)
    ok = end >= 1 - TOL; cost = PER_STEP*(steps + 1); a, b = ok[STARTS:].reshape(SCANS, -1), cost[STARTS:].reshape(SCANS, -1)
    r = dict(family=FAM.family[i], member=FAM.member[i], b=ok[:STARTS].mean(), climb_cost=cost[:STARTS].mean(), climb_cost_median=np.median(cost[:STARTS]))
    for n, p, c in zip(SCREEN, a.mean(0), b.mean(0)): r[f'reached_{n}'] = p; r[f'cost_{n}'] = c
    return r


if __name__ == '__main__':
    t0 = time.time()
    with Pool(2) as pool: D = pd.DataFrame(pool.map(study, range(len(FAM)), 1))
    D.to_csv('mirror_climb_costs.csv', index=False, float_format='%.6g'); pd.set_option('display.width', 200)
    print('share of random starts that reach the top, and measurements per climb'); print(D.groupby('family', sort=False)[['b', 'climb_cost', 'climb_cost_median']].mean().round(3).to_string())
    n9 = np.ceil(np.log(.1)/np.log1p(-D.b.clip(1/1024, 1 - 1e-9))).clip(lower=1); print('\nclimbs for a chance of 0.9, per mirror pair: median and largest'); print(n9.groupby(D.family, sort=False).agg(['median', 'max']).to_string())
    for name, d in [('all pairs', D)] + list(D.groupby('family', sort=False)):
        print('\n' + name); print(pd.DataFrame([dict(plan=f'{n} random climbs', reached=(1 - (1 - d.b)**n).mean(), measurements=n*d.climb_cost.mean()) for n in (1, 2, 3, 4, 6, 8, 12, 16)]
            + [dict(plan=f'best of {n}, one climb', reached=d[f'reached_{n}'].mean(), measurements=n + d[f'cost_{n}'].mean()) for n in SCREEN]).round(3).to_string(index=False))
    print(round(time.time() - t0), 's')
