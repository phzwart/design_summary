"""Search until a climb is safe: staged search and single design on the mirror-alignment landscapes, then a hill climb.

The target is the region of flux at or above the sure level of script 54: the largest region around the highest peak that
holds no other peak, so that its number of pieces (zeroth Betti number) is one and a climb from any site in it ends at
the highest peak. Peaks within 5 % of the largest flux count as highest, since many mirror pairs have twin peaks.

Per mirror pair, 24 scrambled Sobol sequences with levels of 128, 1024 and 8192 points. The staged search is that of
script 55 (all of the first level, then refinement around hits of level 0.5 and of level 0.7 within c site spacings),
also stopped after the second level. Two outcomes are recorded for the sites of each search and for the first n points
of the sequence as a single design:
  safe      a measured site lies in the target
  climbed   a climb with exact gradients (script 54) from the best measured site ends within 5 % of the largest flux
The second can succeed where the first fails, since a climb from below the sure level can still end at the top.

Reads mirror_family.csv, mirror_family.npz and mirror_ascent_levels.csv. Writes mirror_search_then_climb.csv.

Run from the folder that holds these tables.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import importlib, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.spatial import cKDTree
from scipy.stats import qmc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kb_optics as KB
AS = importlib.import_module('54_mirror_ascent_levels'); refine = importlib.import_module('55_mirror_staged_search').refine

SEED = 20261225
SCANS, N, TOL = 24, (128, 1024, 8192), 0.05
SINGLE = tuple(2**k for k in range(3, 14))
FAM, Z = AS.FAM, AS.Z
LEV = pd.read_csv('mirror_ascent_levels.csv')


def study(i):
    f = KB.Flux(dict(hh=Z['height_h'][i], hv=Z['height_v'][i], act=dict(gain=Z['gain'][i], offset=Z['offset'][i]))); row = LEV.iloc[i]
    assert (row.family, row.member) == (FAM.family[i], FAM.member[i])
    rng = np.random.default_rng([SEED, i]); best, sure = row.largest_flux, row[f'sure_level_{TOL}']; out, start = [], []
    for s in range(SCANS):
        x = qmc.Sobol(6, scramble=True, seed=rng).random_base2(13); y = f(x)/best; depth = (y >= 0.5).astype(int) + (y >= 0.7)
        hit = np.flatnonzero(y >= sure); first = hit[0] + 1 if len(hit) else np.inf

        def note(name, c, meas):
            k = np.flatnonzero(meas); b = k[y[k].argmax()]; start.append(x[b])
            out.append(dict(scan=s, search=name, c=c, sites=len(k), safe=(y[k] >= sure).any(), best=y[b], first=first))
        for n in SINGLE: note(f'single {n}', 0, np.arange(len(x)) < n)
        for c in (1.1, 1.25):
            meas = np.arange(len(x)) < N[0]
            for l, n in enumerate(N[1:], 1):
                h = np.flatnonzero(depth[:n] >= l)
                if len(h):
                    e = cKDTree(x[h]).sparse_distance_matrix(cKDTree(x[:n]), c*n**(-1/6), output_type='ndarray'); refine(meas, depth, n, l, h[e['i']], e['j'])
                note(f'staged to {n}', c, meas)
    X, inv = np.unique(np.array(start), axis=0, return_inverse=True); end = AS.climb(f, X, best)[1][inv.ravel()]
    D = pd.DataFrame(out); D['climbed'] = end >= 1 - TOL; D['violation'] = D.safe & ~D.climbed
    return D.assign(family=row.family, member=row.member, sure_level=sure, volume=row[f'volume_{TOL}'])


if __name__ == '__main__':
    t0 = time.time(); out = []
    with Pool(2) as pool:
        for i, d in enumerate(pool.imap(study, range(0, len(FAM), int(sys.argv[1]) if len(sys.argv) > 1 else 1))):
            out.append(d)
            if i % 15 == 14: print(i + 1, 'members', round(time.time() - t0), 's', flush=True)
    D = pd.concat(out, ignore_index=True)
    D.groupby(['family', 'member', 'search', 'c'], sort=False).agg(sites=('sites', 'mean'), safe=('safe', 'mean'), climbed=('climbed', 'mean'), violations=('violation', 'sum'),
        sure_level=('sure_level', 'first'), volume=('volume', 'first')).reset_index().to_csv('mirror_search_then_climb.csv', index=False, float_format='%.6g')
    pd.set_option('display.width', 200)
    for name, d in [('all pairs', D)] + list(D.groupby('family', sort=False)):
        S = d.groupby(['search', 'c'], sort=False)[['sites', 'safe', 'climbed']].mean(); one = S[S.index.get_level_values(0).str.startswith('single')]
        w = np.sort(d[d.search == 'single 8'].groupby(['family', 'member', 'scan'])['first'].first().values)
        S['single_safe'] = [w[max(int(np.ceil(q*len(w) - 1e-9)) - 1, 0)] for q in S.safe]                    # sites of a single design, same rate of a safe site
        S['single_climbed'] = np.exp(np.interp(S.climbed, np.maximum.accumulate(one.climbed), np.log(one.sites)))   # the same for the climb from the best site
        S['fold_safe'] = S.single_safe/S.sites; S['fold_climbed'] = S.single_climbed/S.sites; print('\n' + name); print(S.round(3).to_string())
    print('\nclimbs that started in the target and ended low:', int(D.violation.sum()), 'of', int(D.safe.sum()))
    print(round(time.time() - t0), 's')
