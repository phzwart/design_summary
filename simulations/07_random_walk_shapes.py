"""Random-walk chains of discs. Writes random_walk_shapes.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, time
from collections import defaultdict
from scipy.spatial import cKDTree
rng = np.random.default_rng(20261216)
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
def walks(n, m, tbar, law, rng):
    t = np.full((n, m-1), tbar) if law == 'fixed' else rng.gamma(2.0, tbar/2, (n, m-1))
    a = rng.random((n, m-1))*2*np.pi; st = np.stack([t*np.cos(a), t*np.sin(a)], -1)
    c = np.concatenate([np.zeros((n, 1, 2)), np.cumsum(st, 1)], 1); return c - c.mean(1, keepdims=True)
L = 80.0; NDES = 3; t0 = time.time(); RHO = 0.2
designs = [pd_maximal(L, rng) for _ in range(NDES)]; lam = np.mean([len(p) for p in designs])/L**2
# pair correlation of the designs
edges = np.arange(0, 14.0001, 0.02); cnt = np.zeros(len(edges)-1)
for p in designs:
    pr = cKDTree(p, boxsize=L).query_pairs(14.0, output_type='ndarray'); dl = np.abs(p[pr[:, 0]]-p[pr[:, 1]]); dl = np.minimum(dl, L-dl)
    cnt += np.histogram(np.sqrt((dl**2).sum(1)), edges)[0]/(len(p)*(len(p)/L**2)*np.pi*(edges[1:]**2-edges[:-1]**2)/2)
gr = cnt/NDES; rmid = (edges[1:]+edges[:-1])/2
gfun = lambda h: np.where(h < 14, np.interp(h, rmid, gr), 1.0)*(h >= 1.0)
print('designs + g(r)', round(time.time()-t0), 's; g at 1.01, 1.1, 1.5, 2.0:', np.round(np.interp([1.01, 1.1, 1.5, 2.0], rmid, gr), 3), flush=True)
fams = [(m, tb, law) for law in ('fixed', 'gamma') for tb in (0.2, 0.4) for m in (5, 10, 20, 40)]
rows = []; shp = []
for m, tb, law in fams:
    # direct simulation: a fresh walk for every placement
    hist = np.zeros(60); M = 40000
    for p in designs:
        c = walks(M, m, tb, law, rng); ctr = rng.random((M, 1, 2))*L; dc = ((c + ctr) % L).reshape(-1, 2)
        sm = cKDTree(p, boxsize=L).sparse_distance_matrix(cKDTree(dc, boxsize=L), RHO, output_type='coo_matrix')
        key = np.unique(sm.row.astype(np.int64)*M + (sm.col//m)); K = np.bincount(key % M, minlength=M); hist += np.bincount(K, minlength=60)[:60]
    hist /= hist.sum(); ks = np.arange(60)
    # per-shape descriptors on a sample of shapes
    NS = 150; cs = walks(NS, m, tb, law, rng); rec = []
    for c in cs:
        lo, hi = c.min(0)-RHO, c.max(0)+RHO; pp = lo + (hi-lo)*rng.random((12000, 2))
        ins = (((pp[:, None, :]-c[None])**2).sum(-1).min(1) <= RHO*RHO); area = ins.mean()*np.prod(hi-lo); u = pp[ins]
        i, j = rng.integers(len(u), size=(2, 4000)); H = np.sqrt(((u[i]-u[j])**2).sum(1))
        rec.append((area, gfun(H).mean(), (H >= 1.0).mean(), np.sqrt((c**2).sum(1).mean()), H.max()))
    rec = np.array(rec); mu = lam*rec[:, 0]; Gs = rec[:, 1]
    def binom(mu, G, q):
        G = np.minimum(G, 0.999999); return 1 - (1 - q*mu*(1-G))**(1/(1-G))
    for q in (0.5, 1.0):
        rows.append(dict(m=m, step=tb, law=law, q=q, area_per_disc=rec[:, 0].mean()/(m*np.pi*RHO**2), mu=mu.mean(), mu_sd=mu.std(), Rg=rec[:, 3].mean(),
            share_diam_le_rP=(rec[:, 4] <= 1.0).mean(), G=np.average(Gs, weights=mu**2), G_step=np.average(rec[:, 2], weights=mu**2),
            mu_sim=(hist*ks).sum(), truth=1-(hist*(1-q)**ks).sum(), pred_per_shape=binom(mu, Gs, q).mean(), pred_per_shape_stepG=binom(mu, rec[:, 2], q).mean(),
            pred_pooled=float(binom(mu.mean(), np.average(Gs, weights=mu**2)*np.mean(mu**2)/mu.mean()**2 if False else np.average(Gs, weights=mu**2), q)),
            poisson_per_shape=(1-np.exp(-q*mu)).mean(), sd_p_across_shapes=binom(mu, Gs, q).std()))
    print(m, tb, law, round(time.time()-t0), 's', flush=True)
R = pd.DataFrame(rows); R.to_csv('random_walk_shapes.csv', index=False)
pd.set_option('display.width', 280)
H = R[R.q == 1.0]
print(H[['law', 'step', 'm', 'area_per_disc', 'mu', 'mu_sim', 'mu_sd', 'Rg', 'share_diam_le_rP', 'G', 'G_step']].round(3).to_string(index=False))
print(H[['law', 'step', 'm', 'truth', 'pred_per_shape', 'pred_per_shape_stepG', 'pred_pooled', 'poisson_per_shape', 'sd_p_across_shapes']].round(3).to_string(index=False))
cols = ['pred_per_shape', 'pred_per_shape_stepG', 'pred_pooled', 'poisson_per_shape']
E = R.assign(**{c: (R[c]-R.truth).abs() for c in cols}); print('max abs error by q'); print(E.groupby('q')[cols].max().round(4).to_string())
print('mean signed error by q'); print(R.assign(**{c: (R[c]-R.truth) for c in cols}).groupby('q')[cols].mean().round(4).to_string())
