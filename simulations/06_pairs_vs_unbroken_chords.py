"""All-pairs distance distribution against unbroken chords as shape descriptor. Writes pairs_vs_unbroken_chords.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, time
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist
from scipy.optimize import brentq
rng = np.random.default_rng(20261215)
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
omega_of = lambda u: (2/np.pi)*(np.arccos(u) - u*np.sqrt(1-u*u))
def spacing(om, rho): return 2*rho*(1.0 if om <= 0 else brentq(lambda u: omega_of(u)-om, 0, 1))
def chain(m, rho, om): t = spacing(om, rho); return np.stack([np.arange(m)*t, np.zeros(m)], 1)
def vchain(m, rho, om, ang):       # two arms meeting at an angle
    t = spacing(om, rho); k = m//2; a = np.deg2rad(ang)
    return np.vstack([[[i*t, 0] for i in range(k, 0, -1)], [[0, 0]], [[i*t*np.cos(a), i*t*np.sin(a)] for i in range(1, k+1)]])
def ring(n, rho, R, keep=None):
    a = 2*np.pi*np.arange(n)/n; c = R*np.stack([np.cos(a), np.sin(a)], 1); return c[:keep] if keep else c
S = {'disc r=0.40': (chain(1, .4, 0), .4), 'dumbbell, 2 touching discs r=0.35': (chain(2, .35, 0), .35),
     'chain 5, r=0.25, touching': (chain(5, .25, 0), .25), 'chain 5, r=0.25, overlap 0.25': (chain(5, .25, .25), .25),
     'chain 8, r=0.25, overlap 0.25': (chain(8, .25, .25), .25), 'V 7 discs, 60 deg, r=0.25, overlap 0.25': (vchain(7, .25, .25, 60), .25),
     'V 7 discs, 30 deg, r=0.25, overlap 0.25': (vchain(7, .25, .25, 30), .25),
     'ring 12 discs r=0.20 on R=0.60': (ring(12, .2, .6), .2), 'horseshoe 9 of 12, r=0.20, R=0.60': (ring(12, .2, .6, 9), .2),
     'ring 16 discs r=0.20 on R=0.90': (ring(16, .2, .9), .2)}
def inside(p, c, rho): return (((p[..., None, :]-c)**2).sum(-1).min(-1) <= rho*rho)
shapes = []; t0 = time.time()
for name, (c, rho) in S.items():
    c = c - c.mean(0); lo, hi = c.min(0)-rho, c.max(0)+rho
    p = lo + (hi-lo)*rng.random((500000, 2)); ins = inside(p, c, rho); area = ins.mean()*np.prod(hi-lo); u = p[ins][:20000]
    diam = (pdist(c).max() if len(c) > 1 else 0) + 2*rho; hg = np.linspace(0, diam, 72)
    ang = rng.random(len(u))*2*np.pi; e = np.stack([np.cos(ang), np.sin(ang)], 1); s = np.linspace(0, 1, 15)[1:]
    g_all = np.zeros(len(hg)); g_ch = np.zeros(len(hg))
    for i, h in enumerate(hg):
        seg = inside(u[:, None, :] + (h*s)[None, :, None]*e[:, None, :], c, rho)       # (n, 14)
        g_all[i] = area*seg[:, -1].mean(); g_ch[i] = area*seg.all(1).mean()
    g_all[0] = g_ch[0] = area
    shapes.append(dict(name=name, c=c, rho=rho, area=area, diam=diam, hg=hg, g_all=g_all, g_ch=g_ch, hist=np.zeros(40), mu=0, b_all=0, b_ch=0, z=[]))
print('shape functions', round(time.time()-t0), 's', flush=True)
def count_K(sh, pts, tree, L, lam, rng, M=50000, chunk=10000):
    c, rho = sh['c'], sh['rho']; N = len(pts); Rc = np.sqrt((c**2).sum(1)).max() + rho
    k = int(min(N, 1.7*lam*np.pi*Rc*Rc + 14)); Ks = []; ext = np.vstack([pts, [[1e9, 1e9]]])
    for s in range(0, M, chunk):
        ctr = rng.random((chunk, 2))*L; th = rng.random(chunk)*2*np.pi
        Rm = np.stack([np.stack([np.cos(th), -np.sin(th)], -1), np.stack([np.sin(th), np.cos(th)], -1)], -2)
        cen = np.einsum('nij,mj->nmi', Rm, c); dist, idx = tree.query(ctr, k=k, distance_upper_bound=Rc+1e-9)
        assert np.isinf(dist[:, -1]).all()
        rel = ext[idx] - ctr[:, None, :]; rel -= L*np.round(rel/L)
        d2 = ((rel[:, :, None, :] - cen[:, None, :, :])**2).sum(-1).min(-1)
        Ks.append(((d2 <= rho*rho) & np.isfinite(dist)).sum(1))
    return np.concatenate(Ks)
L = 80.0; NDES = 3
for it in range(NDES):
    pts = pd_maximal(L, rng); N = len(pts); lam = N/L**2; tree = cKDTree(pts, boxsize=L)
    pr = tree.query_pairs(max(s['diam'] for s in shapes), output_type='ndarray'); dl = np.abs(pts[pr[:, 0]]-pts[pr[:, 1]]); dl = np.minimum(dl, L-dl); pdst = np.sqrt((dl**2).sum(1))
    for sh in shapes:
        K = count_K(sh, pts, tree, L, lam, rng); h = np.bincount(K, minlength=40)[:40]; sh['hist'] += h
        mu = lam*sh['area']; sel = pdst[pdst < sh['diam']]
        ba = np.interp(sel, sh['hg'], sh['g_all']).sum()/L**2; bc = np.interp(sel, sh['hg'], sh['g_ch']).sum()/L**2
        sh['mu'] += mu/NDES; sh['b_all'] += ba/NDES; sh['b_ch'] += bc/NDES
        sh['z'].append((h[0]/len(K) - (1-mu+ba), np.sqrt(max(h[0]/len(K)*(1-h[0]/len(K)), 1e-12)/len(K)), K.max(), (K*(K-1)/2).mean(), ba, bc))
    print('design', it, N, round(time.time()-t0), 's', flush=True)
ks = np.arange(40); rows = []
for sh in shapes:
    mu = sh['mu']; hh = sh['hist']/sh['hist'].sum(); z = np.array(sh['z']); b2_sim = z[:, 3].mean(); se_b2 = z[:, 3].std(ddof=1)/np.sqrt(NDES)
    for q in (0.5, 1.0):
        t = 1 - (hh*(1-q)**ks).sum(); r = dict(shape=sh['name'], q=q, mu=mu, maxK=int(z[:, 2].max()), b2_counted=b2_sim, b2_allpairs=sh['b_all'], b2_chords=sh['b_ch'],
                                              G_allpairs=2*sh['b_all']/mu**2, G_chords=2*sh['b_ch']/mu**2, truth=t)
        for tag, b in (('all', sh['b_all']), ('ch', sh['b_ch'])):
            Gv = 2*b/mu**2; p = mu*(1-Gv); r[f'series2_{tag}'] = q*mu - q*q*b; r[f'binom_{tag}'] = 1-(1-q*p)**(mu/p) if p > 0 else np.nan
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv('pairs_vs_unbroken_chords.csv', index=False)
pd.set_option('display.width', 260)
H = R[R.q == 1.0]
print(H[['shape', 'mu', 'maxK', 'b2_counted', 'b2_allpairs', 'b2_chords', 'G_allpairs', 'G_chords']].round(4).to_string(index=False))
print(H[['shape', 'truth', 'series2_all', 'series2_ch', 'binom_all', 'binom_ch']].round(4).to_string(index=False))
print('q = 0.5'); print(R[R.q == 0.5][['shape', 'truth', 'series2_all', 'series2_ch', 'binom_all', 'binom_ch']].round(4).to_string(index=False))
