"""Unions of equal discs (chains and clusters), d = 2. Writes disc_union_shapes.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, time, os
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.optimize import brentq
rng = np.random.default_rng(20261214)

def pd_maximal(L, rng, nbatch=200, bs=20000, gpd=16, d=2):
    pts = np.empty((0, d))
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
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0, workers=-1)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U-u); dl = np.minimum(dl, L-dl); U = U[(dl**2).sum(1) > 1.0]
    return np.vstack([pts, np.array(add)]) if add else pts

omega_of = lambda u: (2/np.pi)*(np.arccos(u) - u*np.sqrt(1-u*u))          # overlap fraction of two equal discs, u = t/(2 rho)
def spacing(om, rho): return 2*rho*(1.0 if om <= 0 else brentq(lambda u: omega_of(u)-om, 0, 1))

def make(kind, m, rho, om):
    t = spacing(om, rho)
    if kind == 'chain': c = np.stack([np.arange(m)*t, np.zeros(m)], 1)
    elif kind == 'triangle': c = t/np.sqrt(3)*np.array([[np.cos(a), np.sin(a)] for a in 2*np.pi*np.arange(3)/3])
    elif kind == 'hex7': c = np.vstack([[0, 0], t*np.array([[np.cos(a), np.sin(a)] for a in 2*np.pi*np.arange(6)/6])])
    c = c - c.mean(0); return dict(kind=kind, m=len(c), rho=rho, om=om, t=t, c=c)

def inside(p, c, rho): return (((p[:, None, :]-c[None])**2).sum(-1).min(1) <= rho*rho)
def shape_fns(sh, rng, nbox=600000, nh=140):
    c, rho = sh['c'], sh['rho']; lo, hi = c.min(0)-rho, c.max(0)+rho
    p = lo + (hi-lo)*rng.random((nbox, 2)); ins = inside(p, c, rho); area = ins.mean()*np.prod(hi-lo); u = p[ins][:80000]
    from scipy.spatial.distance import pdist
    diam = (pdist(c).max() if len(c) > 1 else 0) + 2*rho
    hg = np.linspace(0, diam, nh); ang = rng.random(len(u))*2*np.pi; e = np.stack([np.cos(ang), np.sin(ang)], 1)
    gbar = np.array([area*inside(u + h*e, c, rho).mean() for h in hg]); gbar[0] = area
    return area, diam, hg, gbar

def count_K(sh, pts, tree, L, lam, rng, M=40000, chunk=8000):
    c, rho = sh['c'], sh['rho']; N = len(pts); Rc = np.sqrt((c**2).sum(1)).max() + rho
    k = int(min(N, 1.7*lam*np.pi*Rc*Rc + 14)); Ks = []
    ext = np.vstack([pts, [[1e9, 1e9]]])
    for s in range(0, M, chunk):
        ctr = rng.random((chunk, 2))*L; th = rng.random(chunk)*2*np.pi
        Rm = np.stack([np.stack([np.cos(th), -np.sin(th)], -1), np.stack([np.sin(th), np.cos(th)], -1)], -2)
        cen = np.einsum('nij,mj->nmi', Rm, c)
        dist, idx = tree.query(ctr, k=k, distance_upper_bound=Rc+1e-9)
        if k == 1: idx = idx[:, None]; dist = dist[:, None]
        assert np.isinf(dist[:, -1]).all() or k == N, 'neighbour list truncated'
        rel = ext[idx] - ctr[:, None, :]; rel -= L*np.round(rel/L)
        d2 = ((rel[:, :, None, :] - cen[:, None, :, :])**2).sum(-1).min(-1)
        Ks.append(((d2 <= rho*rho) & np.isfinite(dist)).sum(1))
    return np.concatenate(Ks)

shapes = []
for rho in (0.25, 0.4):
    shapes.append(make('chain', 1, rho, 0.0))
    for om in (0.0, 0.25, 0.5, 0.75):
        for m in (2, 3, 5, 8): shapes.append(make('chain', m, rho, om))
        if om in (0.25, 0.5): shapes += [make('triangle', 3, rho, om), make('hex7', 7, rho, om)]
t0 = time.time()
for sh in shapes: sh['area'], sh['diam'], sh['hg'], sh['gbar'] = shape_fns(sh, rng)
nmain = len(shapes)
for sh in list(shapes):                       # equal-area discs as comparison shapes
    if sh['m'] > 1:
        e = make('chain', 1, np.sqrt(sh['area']/np.pi), 0.0); e['area'], e['diam'], e['hg'], e['gbar'] = shape_fns(e, rng, nh=60); sh['eq'] = e; shapes.append(e)
print('shape functions', round(time.time()-t0), 's', flush=True)
L = 80.0; NDES = 3; KM = 48
for sh in shapes: sh['hist'] = np.zeros(KM+1); sh['mu'] = 0; sh['b2'] = 0; sh['zs'] = []
for it in range(NDES):
    pts = pd_maximal(L, rng); N = len(pts); lam = N/L**2; tree = cKDTree(pts, boxsize=L)
    pr = tree.query_pairs(max(s['diam'] for s in shapes), output_type='ndarray'); dl = np.abs(pts[pr[:, 0]]-pts[pr[:, 1]]); dl = np.minimum(dl, L-dl); pdst = np.sqrt((dl**2).sum(1))
    for sh in shapes:
        K = count_K(sh, pts, tree, L, lam, rng); h = np.bincount(K, minlength=KM+1)[:KM+1]; sh['hist'] += h
        mu = lam*sh['area']; b2 = np.interp(pdst[pdst < sh['diam']], sh['hg'], sh['gbar']).sum()/L**2; sh['mu'] += mu/NDES; sh['b2'] += b2/NDES
        p0 = h[0]/len(K); sh['zs'].append(((p0 - (1-mu+b2))/np.sqrt(max(p0*(1-p0), 1e-12)/len(K)), K.max(), (K.mean()-mu)/np.sqrt(K.var()/len(K))))
    print('design', it, N, round(time.time()-t0), 's', flush=True)
ks = np.arange(KM+1); rows = []
def pf(sh, q): return 1 - (sh['hist']/sh['hist'].sum()*(1-q)**ks).sum()
for sh in shapes[:nmain]:
    mu, b2 = sh['mu'], sh['b2']; c2 = 2*b2 - mu*mu; p = min(max(-c2/mu, 1e-12), 1.0); n = mu/p; zs = np.array(sh['zs']); maxK = int(zs[:, 1].max())
    tri_free = sh['kind'] == 'chain' and (sh['m'] < 3 or sh['t'] >= sh['rho'])
    for q in (0.2, 0.5, 1.0):
        rows.append(dict(kind=sh['kind'], m=sh['m'], rho=sh['rho'], om=sh['om'], t=sh['t'], area_rel=sh['area']/(np.pi*sh['rho']**2),
            area_formula=(sh['m']-(sh['m']-1)*sh['om']) if tri_free else np.nan, diam=sh['diam'], mu=mu, vmr=1+c2/mu, maxK=maxK,
            z_mean=np.abs(zs[:, 2]).max(), z_identity=np.abs(zs[:, 0]).max() if maxK <= 2 else np.nan, q=q, truth=pf(sh, q),
            poisson=1-np.exp(-q*mu), series2=q*mu-q*q*b2, binom=1-(1-q*p)**n, eqdisc=pf(sh['eq'], q) if 'eq' in sh else pf(sh, q),
            r_eq=np.sqrt(sh['area']/np.pi)))
R = pd.DataFrame(rows); R.to_csv('disc_union_shapes.csv', index=False)
pd.set_option('display.width', 260); pd.set_option('display.max_rows', 200)
H = R[R.q == 1.0]
print(H[['kind', 'm', 'rho', 'om', 'area_rel', 'area_formula', 'diam', 'r_eq', 'mu', 'vmr', 'maxK', 'z_mean', 'z_identity', 'truth', 'poisson', 'series2', 'binom', 'eqdisc']].round(3).to_string(index=False))
cols = ['poisson', 'series2', 'binom', 'eqdisc']; E = R.assign(**{c: (R[c]-R.truth).abs() for c in cols}); E['elong'] = E.diam/(2*E.r_eq)
print("\nmax abs error over shapes, by q"); print(E.groupby('q')[cols].max().round(4).to_string())
print("by kind (all q)"); print(E.groupby('kind')[cols].max().round(4).to_string())
print("hard-core regime (diam <= 1): max |P_hit - mu|:", (H[H.diam <= 1.0].truth - H[H.diam <= 1.0].mu).abs().max().round(4), ' n shapes', (H.diam <= 1.0).sum())
print("shapes with maxK <= 2:", (H.maxK <= 2).sum(), ' max |z| of identity', H.z_identity.max().round(2))
print("area formula max rel err:", ((H.area_rel-H.area_formula).abs()/H.area_rel).max().round(4))
print("\nequal-area-disc error at q=1 against elongation (diam / equal-area diameter):")
print(E[E.q == 1][['kind', 'm', 'rho', 'om', 'elong', 'mu', 'truth', 'eqdisc', 'binom']].sort_values('elong').round(3).to_string(index=False))
