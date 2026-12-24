"""Staged search in six dimensions on the mirror-alignment landscapes.

The regions of script 52 (at least 0.5, 0.7 and 0.9 of the largest flux) are the nested shapes S_1, S_2, S_3. Two
hierarchical designs with four nested levels D_0 to D_3, each level about eight times the one before:
  Sobol     the first 2^7, 2^10, 2^13 and 2^16 points of one scrambled Sobol sequence, a new scrambling per scan
  product   the outer product of two independent Poisson-disk patterns of three dimensions, one per mirror, each with
            nested levels of 11, 32, 90 and 256 settings; a new random shift of each pattern per scan
The length of a level is s_l = N_l^(-1/6), the edge of the cube that holds one site on average.

All of D_0 is measured. At level l the sites of D_l within c s_l of a measured hit are measured, repeated within the
level until no new hit appears; a KD-tree supplies the sites. The radius takes the place of the contact (Delaunay)
neighbours of the paper. The variant "one pass" measures the sites of D_l within s_(l-1) of the hits known when the
level starts, and does not repeat. Neighbours do not reach across the faces of the actuator range.

Strategies, by the shape whose hits are refined at levels 1, 2 (and 3):
  matched      S_1, S_2           finest level D_2
  matched+     S_1, S_2, S_2      finest level D_3
  slack        S_1, S_1, S_2      finest level D_3
A campaign succeeds when a measured site lies in S_3. Hits are decided against the largest flux of the mirror pair,
which a real campaign does not know.

Reads mirror_family.csv and mirror_family.npz. Writes mirror_staged_search.csv (one row per mirror pair and variant) and
mirror_first_hit.csv (per pair and scan, the number of points of the Sobol sequence up to the first one in S_3).

Run from the folder that holds the tables of script 52.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kb_optics as KB

SEED = 20261223
SHIFTS, N_PATTERN = 24, 8
SOBOL, PRODUCT = (7, 10, 13, 16), (11, 32, 90, 256)
RADII = (1.1, 1.25, 1.5, 2.0)
STRATEGIES = {'matched': (1, 2), 'matched+': (1, 2, 2), 'slack': (1, 1, 2)}
LEVELS = (0.5, 0.7, 0.9)


def disk3(rng):
    """Poisson-disk pattern in the periodic unit cube of three dimensions: levels nested, filled until PRODUCT[l] sites stand."""
    p = np.empty((0, 3)); r = 0.5
    for n in PRODUCT:
        while len(p) < n:                                    # the distance falls by 1 % whenever 4000 trials find no room
            c = rng.random((4000, 3)); d = np.ones(len(c), bool)
            if len(p): d = cKDTree(p, boxsize=1.0).query(c)[0] >= r
            if d.any(): p = np.vstack([p, c[d.argmax()]])
            else: r *= 0.99
    return p


def product(a, b):
    """Outer product of two nested patterns, ordered by level: the level of a pair is the larger of the two."""
    i, j = np.divmod(np.arange(len(a)*len(b)), len(b)); lev = lambda k: np.searchsorted(PRODUCT, k, side='right')
    o = np.argsort(np.maximum(lev(i), lev(j)), kind='stable'); return i[o], j[o]


PAT = IJ = FAM = Z = None


def refine(meas, depth, n, t, I, J, repeat=True):
    """Measure the sites J that are neighbours of hits I, starting from the measured hits; I, J index sites of the level."""
    hit = depth[:n] >= t; seed = np.flatnonzero(meas[:n] & hit)
    if not len(seed): return
    if repeat:
        k = hit[J]; lab = connected_components(coo_matrix((np.ones(k.sum(), bool), (I[k], J[k])), shape=(n, n)), directed=False)[1]
        on = np.zeros(n, bool); on[lab[seed]] = True; act = on[lab] & hit
    else: act = np.zeros(n, bool); act[seed] = True
    meas[J[act[I]]] = True


def study(i):
    row = FAM.iloc[i]; f = KB.Flux(dict(hh=Z['height_h'][i], hv=Z['height_v'][i], act=dict(gain=Z['gain'][i], offset=Z['offset'][i])))
    rng = np.random.default_rng([SEED, 1000 + i]); out, first = [], []
    tr = [cKDTree(q[~np.isnan(q[:, 0])]) for q in Z['piece_points'][i].astype(float)] if row.split else None

    def note(name, rule, c, meas, depth, lev, x, **kw):
        s = np.flatnonzero(meas & (depth == 3)); both = np.nan
        if tr: both = len(set(np.stack([t.query(x[s])[0] for t in tr]).argmin(0))) == 2 if len(s) else False
        out.append(dict(**kw, variant=name, rule=rule, c=c, sites=meas.sum(), found=len(s) > 0, found_07=(depth[meas] >= 2).any(), found_05=(depth[meas] >= 1).any(),
                        both=both, **{f'sites_{l}': (meas & (lev == l)).sum() for l in range(4)}, in_S1=(meas & (depth >= 1)).sum(), in_S2=(meas & (depth >= 2)).sum()))
    for s in range(SHIFTS):
      for kind in ('Sobol', 'product'):
        if kind == 'Sobol': n = [2**m for m in SOBOL]; x = qmc.Sobol(6, scramble=True, seed=rng).random_base2(SOBOL[-1])
        else:
            i1, i2 = rng.choice(N_PATTERN, 2, replace=False); n = [m*m for m in PRODUCT]
            x = np.hstack([((PAT[i1] + rng.random(3)) % 1.0)[IJ[0]], ((PAT[i2] + rng.random(3)) % 1.0)[IJ[1]]])
        y = f(x)/row.peak_flux; S = np.array(n)**(-1/6)
        depth = sum((y >= c).astype(int) for c in LEVELS); lev = np.searchsorted(n, np.arange(len(x)), side='right')
        for l in range(4): m = np.zeros(len(x), bool); m[:n[l]] = True; note(f'all of D{l}', 'full', np.nan, m, depth, lev, x, design=kind)
        if kind == 'Sobol': first.append(np.argmax(depth == 3) + 1 if (depth == 3).any() else np.inf)
        E = {}
        for l, t in ((1, 1), (2, 1), (3, 2)):                # sites of D_l near the hits of D_l, from a KD-tree
            h = np.flatnonzero(depth[:n[l]] >= t)
            if not len(h): E[l] = (np.zeros(0, int), np.zeros(0, int), np.zeros(0)); continue
            e = cKDTree(x[h]).sparse_distance_matrix(cKDTree(x[:n[l]]), max(RADII)*S[l], output_type='ndarray'); E[l] = (h[e['i']], e['j'], e['v']/S[l])
        for name, st in STRATEGIES.items():
            for rule, c in [('radius', c) for c in RADII] + [('one pass', np.sqrt(2))]:
                meas = np.zeros(len(x), bool); meas[:n[0]] = True
                for l, t in enumerate(st, 1):
                    I, J, v = E[l]; w = v <= c; refine(meas, depth, n[l], t, I[w], J[w], rule != 'one pass')
                note(name, rule, c, meas, depth, lev, x, design=kind)
    D = pd.DataFrame(out); D['both'] = D.both.astype(float)
    g = D.groupby(['design', 'variant', 'rule', 'c'], sort=False, dropna=False); T = g.mean(); T['sites_sd'] = g.sites.std(); T.insert(0, 'scans', g.size())
    T = T.reset_index(); T.insert(0, 'member', row.member); T.insert(0, 'family', row.family)
    return T.assign(**{'volume_0.5': row['volume_0.5'], 'volume_0.7': row['volume_0.7'], 'volume_0.9': row['volume_0.9'], 'split': row.split}), first


if __name__ == '__main__':
    t0 = time.time(); FAM = pd.read_csv('mirror_family.csv').fillna({'support': ''})
    with np.load('mirror_family.npz') as z: Z = {k: z[k] for k in z.files}
    if len(sys.argv) > 1: FAM = FAM.iloc[::int(sys.argv[1])].reset_index(); Z = {k: v[::int(sys.argv[1])] for k, v in Z.items()}
    PAT = [disk3(np.random.default_rng([SEED, k])) for k in range(N_PATTERN)]; IJ = product(PAT[0], PAT[0])
    print('patterns of three dimensions: smallest distance per level', np.round([np.mean([cKDTree(p[:n], boxsize=1.0).query(p[:n], k=2)[0][:, 1].min() for p in PAT]) for n in PRODUCT], 3), round(time.time() - t0), 's', flush=True)
    out, first = [], []
    with Pool(2) as pool:
        for i, a in enumerate(pool.imap(study, range(len(FAM)))):
            out.append(a[0]); first.append(a[1])
            if i % 15 == 14: print(i + 1, 'members', round(time.time() - t0), 's', flush=True)
    T = pd.concat(out, ignore_index=True); F = np.array(first); pd.DataFrame(F).assign(family=FAM.family, member=FAM.member).to_csv('mirror_first_hit.csv', index=False)
    T.to_csv('mirror_staged_search.csv', index=False, float_format='%.6g')
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30); M = T.fillna({'c': 0})
    key = ['variant', 'rule', 'c']
    for kind, K in M.groupby('design', sort=False):
        full = K[K.rule == 'full'].groupby('variant')[['sites', 'found', 'both']].mean()
        for name, d in [('all pairs', K)] + list(K.groupby('family', sort=False)):
            S = d.groupby(key, sort=False)[['sites', 'sites_1', 'sites_2', 'sites_3', 'in_S1', 'in_S2', 'found_07', 'found', 'both']].mean()
            S['same_sites'] = d.assign(e=1 - np.exp(-d.sites*d['volume_0.9'])).groupby(key, sort=False).e.mean()       # a random single design with the same number of sites, pair by pair
            f = np.sort(F[(FAM.family == name).values | (name == 'all pairs')].ravel())                                  # one number of Sobol sites for all pairs, same mean find rate
            S['single_sites'] = [f[max(int(np.ceil(q*len(f) - 1e-9)) - 1, 0)] for q in S.found]
            S['saving'] = S.single_sites/S.sites; print(f'\n{kind}, {name}'); print(S.round(3).to_string())
    print(round(time.time() - t0), 's')
