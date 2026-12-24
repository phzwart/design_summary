"""Which maximum the points of an initial Sobol set climb to, on the mirror-alignment landscapes.

From every point of 16 scrambled Sobol sets of 64 points per mirror pair a climb is run (script 54). Ends that a straight
line links without a dip of 0.002 of the largest flux are one maximum. The region of attraction of a maximum is a feature
in the sense of the paper: its share b of the domain gives the mean number N b of the N points that climb to it, and
1 - (1 - b)^N the chance that at least one does, for independent points. The top is any maximum within 5 % of the
largest flux.

Reads mirror_family.csv, mirror_family.npz and mirror_ascent_levels.csv. Writes mirror_basins_sobol.csv.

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

SEED = 20261227
SETS, N, TOL = 16, 64, 0.05
FIRST = (2, 4, 8, 16, 32, 64)
FAM, Z = AS.FAM, AS.Z
LEV = pd.read_csv('mirror_ascent_levels.csv')


def study(i):
    f = KB.Flux(dict(hh=Z['height_h'][i], hv=Z['height_v'][i], act=dict(gain=Z['gain'][i], offset=Z['offset'][i]))); best = LEV.largest_flux[i]
    rng = np.random.default_rng([SEED, i]); X = np.vstack([qmc.Sobol(6, scramble=True, seed=rng).random(N) for _ in range(SETS)])
    x, y, _ = AS.climb(f, X, best); own = np.zeros(len(X), int); P = []
    for k in np.argsort(-y):                                 # ends from high to low, joined to a maximum if a line links them
        for m, p in enumerate(P):
            if np.abs(x[k] - p[0]).max() < 0.02 or AS.joined(f, x[k], p[0], y[k] - 2e-3, best): own[k] = m; break
        else: own[k] = len(P); P.append((x[k], y[k]))
    top = (y >= 1 - TOL).reshape(SETS, N); own = own.reshape(SETS, N); share = np.bincount(own.ravel())/own.size; c = top.sum(1)
    r = dict(family=FAM.family[i], member=FAM.member[i], b=top.mean(), count=c.mean(), count_low=c.min(), count_high=c.max(), count_var=c.var(ddof=1),
             highest=share[0], largest=share.max(), largest_flux=P[share.argmax()][1], top_maxima=sum(p[1] >= 1 - TOL for p in P),
             maxima_per_set=np.mean([len(set(o)) for o in own]), same=(share**2).sum())
    for n in FIRST: r[f'hit_{n}'] = top[:, :n].any(1).mean(); r[f'independent_{n}'] = 1 - (1 - top.mean())**n
    return r


if __name__ == '__main__':
    t0 = time.time()
    with Pool(2) as pool: D = pd.DataFrame(pool.map(study, range(len(FAM)), 1))
    D.to_csv('mirror_basins_sobol.csv', index=False, float_format='%.6g'); pd.set_option('display.width', 200); pd.set_option('display.max_columns', 30)
    D['var_over_binomial'] = D.count_var/(N*D.b*(1 - D.b)).where(D.b.between(.02, .98))
    c = ['count', 'highest', 'largest', 'top_maxima', 'maxima_per_set', 'same', 'var_over_binomial']
    print(f'of {N} Sobol points, mean over the mirror pairs'); print(pd.concat([D.groupby('family', sort=False)[c].mean(), D[c].mean().to_frame('all pairs').T]).round(3).to_string())
    print('\ncount that climbs to the top, quantiles over the pairs'); print(D.groupby('family', sort=False)['count'].quantile([0, .1, .5, .9, 1]).unstack().round(1).to_string())
    print('\nchance that at least one of the first n points climbs to the top, Sobol and independent'); print(D[[f'{a}_{n}' for n in FIRST for a in ('hit', 'independent')]].mean().round(3).to_string())
    print('\npairs whose most common maximum is at the top:', int((D.largest_flux >= 1 - TOL).sum()), 'of', len(D)); print(round(time.time() - t0), 's')
