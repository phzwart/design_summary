"""Coverage radius of the designs used in the paper: the radius of the largest ball that holds no site.

The largest empty ball of a point set is centred on a vertex of its Voronoi diagram, the circumcentre of a
Delaunay simplex, and its radius is that simplex's circumradius. On the periodic box this is exact: the
triangulation is computed on the sites plus their periodic images within a margin, and the largest circumradius
among simplices whose circumcentre lies in the box is the coverage radius. Each value is checked by querying the
nearest site to that centre. For d = 1 the coverage radius is half the largest gap. In six dimensions the padded
triangulation does not fit in memory; there the value is a lower bound, the largest local maximum of the distance to
the nearest site found by Nelder-Mead from the 300 most distant of 400 000 random points (checked against the exact
value on one four-dimensional design).

The designs are drawn with the generators of the studies, copied unchanged from their scripts:
  pd_maximal (script 01, d = 2 and 3), rsa (script 04, d = 4 to 6), pd_add (script 12, the four-level hierarchy).
No gap filling is added. Units: minimum site distance r_P = 1 (for the hierarchy, each level's own distance).

Writes coverage_radius.csv (one row per design and level) and coverage_radius_summary.csv.
Run from the folder that should receive the output tables.
"""
import ast, os, sys, time, itertools
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree, Delaunay
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261214
rng = np.random.default_rng(SEED)


def load_defs(script, names):
    """Copy the named top-level functions from a study script without running the study."""
    src = open(os.path.join(HERE, script)).read()
    mod = ast.parse(src); keep = [n for n in mod.body if isinstance(n, ast.FunctionDef) and n.name in names]
    ns = dict(np=np, cKDTree=cKDTree, Delaunay=Delaunay, defaultdict=defaultdict)
    exec(compile(ast.Module(body=keep, type_ignores=[]), script, 'exec'), ns)
    return [ns[n] for n in names]


pd_maximal, = load_defs('01_balls_d1_to_3.py', ['pd_maximal'])
rsa_1d, = load_defs('01_balls_d1_to_3.py', ['rsa_1d'])
rsa, = load_defs('04_balls_d4_to_6.py', ['rsa'])
pd_add, = load_defs('12_staged_nested_search.py', ['pd_add'])


def coverage_radius(pts, L, pad):
    """Exact largest empty ball of pts on the periodic box [0, L)^d; returns (radius, centre)."""
    n, d = pts.shape
    if d == 1:
        x = np.sort(pts[:, 0]); gaps = np.diff(np.concatenate([x, [x[0] + L]]))
        i = gaps.argmax(); return gaps[i]/2, np.array([(x[i] + gaps[i]/2) % L])
    imgs = [pts]
    for s in itertools.product((-1, 0, 1), repeat=d):
        if not any(s): continue
        q = pts + L*np.array(s); k = ((q > -pad) & (q < L + pad)).all(1)
        imgs.append(q[k])
    P = np.vstack(imgs); tri = Delaunay(P)
    S = P[tri.simplices]                                   # (m, d+1, d)
    A = 2*(S[:, 1:] - S[:, :1]); b = (S[:, 1:]**2).sum(2) - (S[:, :1]**2).sum(2)
    ok = np.abs(np.linalg.det(A)) > 1e-12
    C = np.full((len(S), d), np.nan); C[ok] = np.linalg.solve(A[ok], b[ok][..., None])[..., 0]
    R = np.linalg.norm(C - S[:, 0], axis=1)
    inside = ok & (C >= 0).all(1) & (C < L).all(1)
    j = np.nanargmax(np.where(inside, R, -1.0)); r, c = R[j], C[j]
    nn = cKDTree(pts, boxsize=L).query(c % L, k=1)[0]       # check: the ball is empty and touches a site
    assert abs(nn - r) < 1e-7 and r < pad, (nn, r, pad)
    return r, c


def coverage_radius_search(pts, L, rng, n_probe=400000, n_start=300):
    """Lower bound on the largest empty ball where the triangulation does not fit in memory (d = 6):
    local maxima of the distance to the nearest site, found by Nelder-Mead from the most distant probe points."""
    tree = cKDTree(pts, boxsize=L); d = pts.shape[1]
    P = rng.random((n_probe, d))*L; dist = tree.query(P, k=1, workers=-1)[0]
    best = 0.0
    for x0 in P[np.argsort(dist)[-n_start:]]:
        f = lambda x: -tree.query(x % L, k=1)[0]
        r = minimize(f, x0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-9, maxiter=4000))
        best = max(best, -r.fun)
    return best


rows = []; t0 = time.time()
cfg = {1: dict(L=3000., nreal=20), 2: dict(L=80., nreal=10, nbatch=200, gpd=16), 3: dict(L=16., nreal=6, nbatch=300, gpd=12),
       4: dict(L=8.3, nreal=3), 5: dict(L=5.25, nreal=3), 6: dict(L=4.6, nreal=3)}
dims = [int(a) for a in sys.argv[1:]] or list(cfg)
for d in dims:
    c = cfg[d]
    for it in range(c['nreal']):
        if d == 1: pts = rsa_1d(c['L'], rng); gen = 'rsa_1d (script 01)'
        elif d <= 3: pts, _ = pd_maximal(d, c['L'], rng, c['nbatch'], gpd=c['gpd']); gen = 'pd_maximal (script 01)'
        else: pts = rsa(d, c['L'], rng, 150); gen = 'rsa (script 04)'
        if d <= 5: r, _ = coverage_radius(pts, c['L'], pad=1.6); method = 'exact (Delaunay)'
        else: r = coverage_radius_search(pts, c['L'], rng); method = 'lower bound (local search)'
        if d == 4 and it == 0:                             # check of the local search against the exact value
            rs = coverage_radius_search(pts, c['L'], rng)
            print(f"  check d=4: local search {rs:.4f} against exact {r:.4f}", flush=True)
            rows.append(dict(design='check, d=4', generator=gen, d=d, level=0, replicate=it, L=c['L'], N=len(pts),
                             density=len(pts)/c['L']**d, coverage_radius=rs, method='lower bound (local search)'))
        rows.append(dict(design=f'single, d={d}', generator=gen, d=d, level=0, replicate=it, L=c['L'], N=len(pts),
                         density=len(pts)/c['L']**d, coverage_radius=r, method=method))
        print(f"d={d} rep {it}: N={len(pts)} density={len(pts)/c['L']**d:.4f} coverage radius={r:.4f}  [{time.time()-t0:.0f}s]", flush=True)

if not sys.argv[1:]:
    L12, RADII = 12.0, [1.0, 0.5, 0.25, 0.125]
    for it in range(8):                                   # script 12 uses 8 hierarchical designs
        pts = np.empty((0, 2))
        for lv, r in enumerate(RADII):
            pts = pd_add(pts, L12, r, rng)
            cr, _ = coverage_radius(pts, L12, pad=1.6*r)
            rows.append(dict(design='hierarchy, d=2', generator='pd_add (script 12)', d=2, level=lv, replicate=it, L=L12,
                             N=len(pts), density=len(pts)*r*r/L12**2, coverage_radius=cr/r, method='exact (Delaunay)'))
        print(f"hierarchy rep {it}: coverage radius by level " +
              " ".join(f"{x['coverage_radius']:.4f}" for x in rows[-4:]) + f"  [{time.time()-t0:.0f}s]", flush=True)

df = pd.DataFrame(rows)
summ = (df.groupby(['design', 'generator', 'method', 'level'])
          .agg(n_designs=('coverage_radius', 'size'), density_mean=('density', 'mean'),
               coverage_radius_mean=('coverage_radius', 'mean'), coverage_radius_sd=('coverage_radius', 'std'),
               coverage_radius_max=('coverage_radius', 'max')).reset_index())
tag = '' if not sys.argv[1:] else '_d' + ''.join(sys.argv[1:])
df.to_csv(f'coverage_radius{tag}.csv', index=False); summ.to_csv(f'coverage_radius_summary{tag}.csv', index=False)
print(summ.to_string(index=False))
