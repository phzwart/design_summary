"""Mirror-alignment landscapes in six dimensions: size, shape and number of pieces of the region of high flux.

A pair of focusing mirrors with six actuators (kb_optics.py) is aligned on the flux through a pinhole. A site is one
setting of the six actuators, scaled to the unit cube, and the feature is the set of settings that reach a stated share
(0.5, 0.7 or 0.9) of the largest flux that the mirror pair can deliver; the three sets are nested. Three families of 45
mirror pairs: polishing error alone (slope error 1 to 30 times the specification), mount and heat load alone from the
beam model with polishing at specification, and the sum of both with metrology error.

Per member: the largest flux (Nelder-Mead from ten starts), the volume share of each set from four pairs of scrambled
Sobol banks (2048 settings per mirror, all pairs), points drawn from each set and from its two largest pieces, and the connected pieces of the 0.9 set
on two lattices, where two lattice settings are neighbours if they differ by one step in one or two actuators. A set
counts as split if both lattices give two or more pieces that each hold at least 1 % of it.

Writes mirror_family.csv, mirror_family.npz and mirror_pieces.csv.

Run from the folder that should receive the output tables.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys, time, itertools
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import qmc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kb_optics as KB

SEED = 31                                                   # the seed of the family in the original package
N_MEM, LEVELS, N_BANK, BANK, N_PTS = 45, (0.5, 0.7, 0.9), 4, 2048, 400
FAMILIES = {'polishing': ('figure',), 'mount and heat': ('fea',), 'all sources': ('figure', 'fea', 'metrology')}
LATTICES = {'coarse': (31, 11, 31), 'fine': (41, 13, 41)}   # steps in pitch, defocus, coma of each mirror


def members():
    out = []
    for fam, src in FAMILIES.items():
        rng = np.random.default_rng(SEED)
        for m in range(N_MEM):
            out.append((fam, m, KB.draw_member(rng, slope_mult=1.0 if src == ('fea',) else None, sources=src)))
    return out


def pieces(f, cut, steps):
    """Volume shares of the connected pieces of {flux >= cut} on a lattice, largest first, with a setting from each."""
    ax = [np.linspace(0, 1, n) for n in steps]
    U = np.stack([a.ravel() for a in np.meshgrid(*ax, indexing='ij')], 1); n3 = len(U)
    Ih = f.profile(0, U) @ f.W; Iv = f.profile(1, U)
    flat = np.concatenate([np.flatnonzero((Ih[i:i+1000] @ Iv.T).ravel() >= cut) + i*n3 for i in range(0, n3, 1000)])
    shape = steps + steps; n = len(flat)
    index = np.full(n3*n3, -1, np.int32); index[flat] = np.arange(n)
    c = np.array(np.unravel_index(flat, shape)); stride = np.array([int(np.prod(shape[k+1:])) for k in range(6)])
    moves = [[(k, 1)] for k in range(6)] + [[(a, 1), (b, s)] for a, b in itertools.combinations(range(6), 2) for s in (1, -1)]
    I, J = [], []
    for mv in moves:
        ok = np.ones(n, bool); off = 0
        for k, s in mv:
            ok &= (c[k] + s >= 0) & (c[k] + s < shape[k]); off += s*int(stride[k])
        a = np.flatnonzero(ok); b = index[flat[a] + off]; hit = b >= 0; I.append(a[hit]); J.append(b[hit])
    I, J = np.concatenate(I), np.concatenate(J)
    _, lab = connected_components(coo_matrix((np.ones(len(I), np.int8), (I, J)), shape=(n, n)), directed=False)
    cnt = np.bincount(lab); order = np.argsort(-cnt)
    where = [np.array([ax[k % 3][c[k, np.flatnonzero(lab == o)[0]]] for k in range(6)]) for o in order[:5]]
    rank = np.empty(len(cnt), int); rank[order] = np.arange(len(cnt))
    r2 = np.random.default_rng(SEED); pp = np.full((2, 200, 6), np.nan)
    for k, o in enumerate(order[:2]):
        q = np.flatnonzero(lab == o); q = r2.choice(q, min(len(q), 200), replace=False)
        pp[k, :len(q)] = np.stack([ax[j % 3][c[j, q]] for j in range(6)], 1)
    return cnt[order]/n, where, n, pp


def study(job):
    fam, m, mem = job; f = KB.Flux(mem); t0 = time.time()
    banks = [(qmc.Sobol(3, scramble=True, seed=1000*m + 2*b).random(BANK), qmc.Sobol(3, scramble=True, seed=1000*m + 2*b + 1).random(BANK))
             for b in range(N_BANK)]
    T = [f.table(h, v) for h, v in banks]
    cand = []
    for (h, v), t in zip(banks, T):
        for k in np.argsort(-t.ravel())[:3000:30]:
            cand.append((t.ravel()[k], np.r_[h[k // BANK], v[k % BANK]]))
    cand.sort(key=lambda a: -a[0]); starts = []
    for val, u in cand:
        if all(np.abs(u - s).max() > 0.1 for s in starts): starts.append(u)
        if len(starts) == 10: break
    best, arg = cand[0]
    for s in starts:
        r = minimize(lambda x: -float(f(np.clip(x, 0, 1))[0]), s, method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6, maxiter=1500, maxfev=1500))
        if -r.fun > best: best, arg = -r.fun, np.clip(r.x, 0, 1)
    row = dict(family=fam, member=m, slope_multiple=mem['slope_mult'], support=mem['support'] if 'fea' in mem['sources'] else '', peak_flux=best,
               peak_on_face=bool((np.minimum(arg, 1 - arg) < 1e-3).any()), **{f'peak_u{k+1}': arg[k] for k in range(6)})
    pts = {}; rng = np.random.default_rng([SEED, m])
    for c in LEVELS:
        share = np.array([(t >= c*best).mean() for t in T]); row[f'volume_{c}'] = share.mean(); row[f'volume_se_{c}'] = share.std(ddof=1)/np.sqrt(N_BANK)
        P = []
        for (h, v), t in zip(banks, T):
            k = np.flatnonzero(t.ravel() >= c*best); k = rng.choice(k, min(len(k), N_PTS//N_BANK), replace=False)
            P.append(np.hstack([h[k // BANK], v[k % BANK]]))
        P = np.vstack(P); pts[c] = P
        row.update({f'sd{k+1}_{c}': P[:, k].std() for k in range(6)})
    pr = []
    for name, steps in LATTICES.items():
        sh, where, n, piece_pts = pieces(f, 0.9*best, steps); big = sh >= 0.01
        row[f'pieces_{name}'] = int(big.sum()); row[f'largest_piece_{name}'] = sh[0]; row[f'lattice_volume_{name}'] = n/np.prod(steps)**2
        for k in range(min(5, int(big.sum()))):
            pr.append(dict(family=fam, member=m, lattice=name, piece=k+1, share=sh[k], **{f'u{j+1}': where[k][j] for j in range(6)}))
    pts['pieces'] = piece_pts                               # from the fine lattice, the last one
    row['split'] = row['pieces_coarse'] >= 2 and row['pieces_fine'] >= 2
    return row, pts, pr, time.time() - t0


if __name__ == '__main__':
    ok, tab = KB.selftest_geometry(); assert ok
    print('design table of the mirror pair: largest relative deviation %.3f over %d entries' % (max(r[4] for r in tab), len(tab)))
    ok, best, want = KB.selftest_beam(); assert ok
    print('least sag at supports %.4f L from the centre, theory %.4f L' % (best, want))
    M = members(); rng = np.random.default_rng(1); dev = 0                     # fast flux against the original evaluation
    for _, _, mem in M[::27]:
        f = KB.Flux(mem); u = rng.random((40, 6)); s = []
        for ax, k in ((KB.SRX_H, slice(0, 3)), (KB.SRX_V, slice(3, 6))):
            hw = np.array([KB.PITCH_HALF, KB.DEFOCUS_DOF*ax.depth_of_focus(KB.SRX_ENERGY_KEV), KB.COMA_HALF[ax.name]])
            s.append(((2*u[:, k] - 1)*mem['act']['gain'] + mem['act']['offset'])*hw)
        y, p = KB.build_landscape_states(s[0], s[1], mem['hh'], mem['hv'])
        dev = max(dev, np.abs(y.reshape(40, 40)*p - f.table(u[:, :3], u[:, 3:])).max()/p)
    print('fast flux against the original evaluation: largest deviation %.4f of the largest flux' % dev, flush=True)
    PP = np.full((len(M), 2, 200, 6), np.nan); rows, pcs, P = [], [], {c: np.full((len(M), N_PTS, 6), np.nan, np.float32) for c in LEVELS}
    with Pool(2) as pool:
        for i, (r, pts, pr, dt) in enumerate(pool.imap(study, M)):
            rows.append(r); pcs += pr; PP[i] = pts['pieces']
            for c in LEVELS: P[c][i, :len(pts[c])] = pts[c]
            print(i, r['family'], r['member'], 'peak %.3f volumes %.4f %.4f %.6f pieces %d %d %.0f s' % (
                  r['peak_flux'], r['volume_0.5'], r['volume_0.7'], r['volume_0.9'], r['pieces_coarse'], r['pieces_fine'], dt), flush=True)
    D = pd.DataFrame(rows); D.to_csv('mirror_family.csv', index=False, float_format='%.6g')
    pd.DataFrame(pcs).to_csv('mirror_pieces.csv', index=False, float_format='%.5g')
    np.savez_compressed('mirror_family.npz', family=np.array([a for a, _, _ in M]), member=np.array([b for _, b, _ in M]),
                        height_h=np.array([c['hh'] for *_, c in M], np.float32), height_v=np.array([c['hv'] for *_, c in M], np.float32),
                        gain=np.array([c['act']['gain'] for *_, c in M]), offset=np.array([c['act']['offset'] for *_, c in M]),
                        piece_points=PP.astype(np.float16), **{f'points_{c}': P[c].astype(np.float16) for c in LEVELS})
    g = D.groupby('family', sort=False)
    print('\nmedians'); print(g[['peak_flux', 'volume_0.5', 'volume_0.7', 'volume_0.9']].median().to_string())
    print('\nsmallest and largest volume at 0.9'); print(g['volume_0.9'].agg(['min', 'max']).to_string())
    print('\nlargest relative standard error of a volume', {c: round(float((D[f'volume_se_{c}']/D[f'volume_{c}']).max()), 3) for c in LEVELS})
    print('\nspread per actuator (standard deviation in the unit cube, median), level 0.9; a uniform spread gives 0.289')
    print(g[[f'sd{k+1}_0.9' for k in range(6)]].median().round(3).to_string())
    print('\nsplit 0.9 sets'); print(g['split'].agg(['sum', 'size']).to_string())
    print('\npieces, coarse against fine lattice'); print(pd.crosstab(D.pieces_coarse, D.pieces_fine).to_string())
    print('\nlargest flux on a face of the cube'); print(g['peak_on_face'].sum().to_string())
