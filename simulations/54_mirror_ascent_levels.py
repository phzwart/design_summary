"""Level of the mirror-alignment landscapes above which a hill climb reaches the largest flux.

For a continuous climb that never goes down, the start and the end lie in one connected piece of {flux >= start}. A
start above the height of the second-highest peak therefore ends at the highest one, whatever the climb. This level is
the sure level. If an end within a share e of the largest flux is enough, the sure level is the height of the highest
end of a climb below (1 - e) times the largest flux; every end counts, however shallow the peak that holds it. As a
check, the level from one half of the climbs is tested on the other half. The highest saddle that joins the main peak to another peak is a weaker
statement: above it the piece that holds the main peak has no other peak, but a site can lie in another piece.

Per mirror pair of script 52: (1) merge tree of the flux on the coarse lattice of script 52 down to 0.5 of the largest
flux (54_merge_tree.c), for candidate peaks and saddles; (2) climbs with exact gradients from the lattice peaks, from
256 uniform random settings and from 48 settings in each of five bands of flux; ends that
a line links without a dip of 0.002 are counted as one peak; (3) the
sure levels, the volume above them, and the share of the climbs of each band that end near the largest flux.
The sure level is set to 0.01 of the largest flux at least: below it the flux is flat and peaks are not resolved.
A climb is a quasi-Newton ascent with steps of at most 0.03 per actuator (unit cube) that never lowers the flux.

Reads mirror_family.csv and mirror_family.npz. Writes mirror_peaks.csv, mirror_ascent_levels.csv, mirror_climbs.csv and
mirror_climb_ends.npz.

Run from the folder that holds the tables of script 52.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys, time, ctypes, subprocess, tempfile
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kb_optics as KB

SEED = 20261222
STEPS, FLOOR, PROM, DARK = (31, 11, 31), 0.5, 0.01, 0.01
BANDS = ((0.1, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 1.0)); N_BAND, N_UNIFORM = 48, 256
TOL = (0.01, 0.05, 0.10)                                     # share of the largest flux given up at the end of a climb
FAM = pd.read_csv('mirror_family.csv').fillna({'support': ''})
with np.load('mirror_family.npz') as z: Z = {k: z[k] for k in z.files}
LIB = None


def value_grad(f, u):
    """Flux and its exact gradient at settings u, shape (n, 6)."""
    I, dI = [], []
    for m in (0, 1):
        B = f.B[m]; ph = u[:, 3*m:3*m+3].astype(np.float32) @ B + f.phase[m]; z = np.empty(ph.shape, np.complex64)
        np.cos(ph, out=z.real); np.sin(ph, out=z.imag)
        U, R = f.U[m], f.R[m]; e = (z @ U) @ R; I.append(e.real**2 + e.imag**2); d = []
        for k in range(3):
            g = 1j*((z @ (B[k][:, None]*U).astype(np.complex64)) @ R); d.append(2*(e.real*g.real + e.imag*g.imag))
        dI.append(d)
    a = I[0] @ f.W; b = I[1] @ f.W.T
    G = [(d*b).sum(1) for d in dI[0]] + [(d*a).sum(1) for d in dI[1]]
    return (a*I[1]).sum(1, dtype=float), np.stack(G, 1).astype(float)


def climb(f, x, peak, iters=1500, step=0.03, trace=None):
    """Ascent from many starts at once, inside the cube; the flux of a climb never falls. Returns ends and values.
    A list given as trace receives the running climbs and their flux after every step."""
    x = x.astype(float).copy(); n = len(x); y, g = value_grad(f, x); y /= peak; g /= peak
    H = np.tile(np.eye(6)*0.01, (n, 1, 1)); live = np.ones(n, bool); calm = np.zeros(n, int); trust = np.full(n, step)
    for _ in range(iters):
        k = np.flatnonzero(live)
        if not len(k): break
        free = ~(((x[k] <= 0) & (g[k] < 0)) | ((x[k] >= 1) & (g[k] > 0))); gk = g[k]*free
        d = np.einsum('nij,nj->ni', H[k], gk)*free; bad = (d*gk).sum(1) <= 0; d[bad] = 0.01*gk[bad]
        d *= np.minimum(1, trust[k]/np.maximum(np.abs(d).max(1), 1e-12))[:, None]
        xn = np.clip(x[k] + d, 0, 1); yn, gn = value_grad(f, xn); yn /= peak; gn /= peak
        up = yn > y[k]; j = k[up]; s = xn[up] - x[j]; t = g[j] - gn[up]      # curvature pair of the function -flux
        st = (s*t).sum(1); ok = st > 1e-10*np.sqrt((s*s).sum(1)*(t*t).sum(1)) + 1e-18
        r = 1/np.where(ok, st, 1); A = np.eye(6) - r[:, None, None]*s[:, :, None]*t[:, None, :]
        Hn = A @ H[j] @ A.transpose(0, 2, 1) + r[:, None, None]*s[:, :, None]*s[:, None, :]; H[j[ok]] = Hn[ok]
        gain = yn[up] - y[j]; x[j] = xn[up]; y[j] = yn[up]; g[j] = gn[up]
        trust[j] = np.minimum(step, trust[j]*2); w = k[~up]; trust[w] = np.maximum(np.abs(d[~up]).max(1), 1e-9)/4; H[w] = np.eye(6)*0.01
        calm[j] = np.where(gain < 1e-7, calm[j] + 1, 0); live[k] = (calm[k] < 5) & (trust[k] > 1e-6)
        if trace is not None: trace.append((k, y[k].copy()))
    return x, y, live


def joined(f, a, b, lo, peak):
    """True if the straight line between two settings stays above lo."""
    t = np.linspace(0, 1, 41)[:, None]; return bool((f(a + t*(b - a))/peak >= lo).all())


def study(i):
    t0 = time.time(); row = FAM.iloc[i]; rng = np.random.default_rng([SEED, i])
    f = KB.Flux(dict(hh=Z['height_h'][i], hv=Z['height_v'][i], act=dict(gain=Z['gain'][i], offset=Z['offset'][i]))); peak = row.peak_flux
    ax = [np.linspace(0, 1, n) for n in STEPS]; U = np.stack([a.ravel() for a in np.meshgrid(*ax, indexing='ij')], 1)
    T = np.ascontiguousarray((f.profile(0, U) @ f.W) @ f.profile(1, U).T, np.float32)/np.float32(peak)
    P, h, s, hs = np.zeros(4000, np.int32), np.zeros(4000, np.float32), np.zeros(4000, np.float32), ctypes.c_float()
    pt = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    m = LIB.merge_tree(pt(T), pt(np.array(STEPS + STEPS, np.int32)), ctypes.c_float(FLOOR), ctypes.c_float(PROM), 4000, pt(P), pt(h), pt(s), ctypes.byref(hs))
    lat = np.hstack([U[P[:m] // len(U)], U[P[:m] % len(U)]]); vol_lat = [(T >= c).mean() for c in (0.5, 0.9)]; del T
    q = np.vstack([qmc.Sobol(6, scramble=True, seed=1000*i + b).random(65536) for b in range(8)]); v = f(q)/peak
    starts, band = [lat, rng.random((N_UNIFORM, 6))], [np.full(m, -2), np.full(N_UNIFORM, -1)]
    for b, (lo, hi) in enumerate(BANDS):
        k = np.flatnonzero((v >= lo) & (v < hi)); k = rng.choice(k, min(len(k), N_BAND), replace=False); starts.append(q[k]); band.append(np.full(len(k), b))
    starts, band = np.vstack(starts), np.concatenate(band); y0 = f(starts)/peak
    x, y, live = climb(f, starts, peak); y /= (best := max(1.0, y.max()))*1.0; y0 = y0/best; v = v/best
    held = (band >= -1) & (rng.random(len(band)) < 0.5)
    peaks = []                                               # ends from high to low, joined to a peak if a line links them
    for k in np.argsort(-y):
        for p in peaks:
            if np.abs(x[k] - p[0]).max() < 0.02 or joined(f, x[k], p[0], (y[k] - 2e-3)*best, peak): p[2] += 1; break
        else: peaks.append([x[k], y[k], 1])
    H = np.array([p[1] for p in peaks]); out = dict(family=row.family, member=row.member, largest_flux=peak*best, gain_over_script_52=best - 1, lattice_peaks=m,
        peaks=len(H), unfinished=int(live.sum()), second_peak=H[1] if len(H) > 1 else 0.0, highest_saddle=hs.value/best)
    for e in TOL:
        low = y < 1 - e; level = lambda k: max(DARK, y[low & k].max() if (low & k).any() else 0.0)
        c = level(np.ones(len(y), bool)); out[f'sure_level_{e}'] = c; out[f'volume_{e}'] = (v >= c).mean()
        c = level(~held); ok = held & (y0 > c); out[f'half_level_{e}'] = c      # level from one half, tested on the other
        out[f'violations_{e}'] = int(low[ok].sum()); out[f'starts_above_{e}'] = int(ok.sum())
    cl = []
    for b in range(-1, len(BANDS)):
        k = band == b
        if k.any(): cl.append(dict(family=row.family, member=row.member, band='uniform' if b < 0 else '%.1f-%.1f' % BANDS[b], starts=int(k.sum()),
                                   volume=1.0 if b < 0 else (v >= BANDS[b][0]).mean(), **{f'reached_{e}': (y[k] >= 1 - e).mean() for e in TOL}))
    ends = np.column_stack([np.full(len(y), i), band, held, y0, y])
    pk = [dict(family=row.family, member=row.member, peak=j+1, height=p[1], ends=p[2], **{f'u{a+1}': p[0][a] for a in range(6)}) for j, p in enumerate(peaks[:20])]
    return out, cl, pk, ends, time.time() - t0


if __name__ == '__main__':
    so = os.path.join(tempfile.mkdtemp(), 'mt.so'); subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', so, os.path.join(HERE, '54_merge_tree.c')], check=True)
    LIB = ctypes.CDLL(so); sel = range(len(FAM)) if len(sys.argv) < 2 else [int(a) for a in sys.argv[1:]]
    r = FAM.iloc[0]; f = KB.Flux(dict(hh=Z['height_h'][0], hv=Z['height_v'][0], act=dict(gain=Z['gain'][0], offset=Z['offset'][0])))
    u = np.random.default_rng(3).random((50, 6)); _, g = value_grad(f, u); e = 2e-3
    num = np.stack([(f(u + e*np.eye(6)[k]) - f(u - e*np.eye(6)[k]))/(2*e) for k in range(6)], 1)
    print('gradient against finite differences: relative deviation %.4f' % (np.linalg.norm(num - g)/np.linalg.norm(g)), flush=True)
    A, C, P, E = [], [], [], []; t0 = time.time()
    with Pool(2) as pool:
        for a, c, p, q, dt in pool.imap(study, sel):
            A.append(a); C += c; P += p; E.append(q)
            print(a['family'], a['member'], 'peaks %d lattice %d second %.3f saddle %.3f sure(5%%) %.3f volume %.5f unfinished %d violations %d gain %.4f %.0f s' % (a['peaks'], a['lattice_peaks'],
                  a['second_peak'], a['highest_saddle'], a['sure_level_0.05'], a['volume_0.05'], a['unfinished'], a['violations_0.05'], a['gain_over_script_52'], dt), flush=True)
    A, C, P = pd.DataFrame(A), pd.DataFrame(C), pd.DataFrame(P)
    if len(sys.argv) < 2:
        for n, t in (('mirror_ascent_levels', A), ('mirror_climbs', C), ('mirror_peaks', P)): t.to_csv(n + '.csv', index=False, float_format='%.6g')
        np.savez_compressed('mirror_climb_ends.npz', ends=np.vstack(E).astype(np.float32), columns=np.array(['mirror', 'band', 'held', 'flux_start', 'flux_end']))
    fam = lambda t: t.groupby('family', sort=False); pd.set_option('display.width', 200)
    for q in (.1, .5, .9): print('\nquantile', q); print(fam(A)[['peaks', 'second_peak', 'highest_saddle'] + [f'sure_level_{e}' for e in TOL]].quantile(q).round(3).to_string())
    print('\nmirror pairs with no second peak above 0.01'); print(A.assign(one=A.second_peak < DARK).groupby('family', sort=False).one.sum().to_string())
    print('\nsites for a hit rate of 0.9 above the sure level, median')
    print(pd.DataFrame({e: (np.log(10)/A[f'volume_{e}'].clip(lower=1e-7)).groupby(A.family, sort=False).median() for e in TOL}).round(0).to_string())
    print('\nshare of climbs that end within 1, 5, 10 % of the largest flux, by flux at the start'); print(C.groupby(['family', 'band'], sort=False)[[f'reached_{e}' for e in TOL]].mean().round(3).to_string())
    print('\nheld-out starts above the level of the other half, and those that end low', {e: (int(A[f'starts_above_{e}'].sum()), int(A[f'violations_{e}'].sum())) for e in TOL})
    u = C[C.band == 'uniform']; print('\nclimbs from random settings for a chance of 0.9 to end near the largest flux: median, 90 % quantile, largest')
    for e in TOL:
        k = np.ceil(np.log(.1)/np.log(1 - u[f'reached_{e}'].clip(1/512, 1 - 1e-9))).clip(lower=1).groupby(u.family, sort=False); print(e, pd.DataFrame(dict(median=k.median(), q90=k.quantile(.9), largest=k.max())).round(0).to_dict('index'))
    print('\nsure level over all mirror pairs', {e: [round(float(A[f'sure_level_{e}'].quantile(q)), 3) for q in (.5, .9, 1)] for e in TOL}, '(median, 90 %, largest)')
    print('unfinished climbs', int(A.unfinished.sum()), 'largest gain over script 52 %.4f' % A.gain_over_script_52.max(), round(time.time() - t0), 's')
