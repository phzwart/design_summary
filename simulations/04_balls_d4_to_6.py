"""Balls in d = 4, 5, 6 on dart-throwing hard-core designs.
Writes highdim_design_summary.csv and highdim_pfind_approximations.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, time, os, pickle
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.special import betainc, gamma as G_
rng = np.random.default_rng(20261213)
vd = lambda d: np.pi**(d/2)/G_(d/2+1)
def gamma_ball(t, r, d):
    return vd(d)*r**d*betainc((d+1)/2, 0.5, np.clip(1 - np.asarray(t, float)**2/(4*r*r), 0, 1))
def rsa(d, L, rng, nbatch, bs=20000):
    pts = np.empty((0, d))
    for b in range(nbatch):
        c = rng.random((bs, d))*L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=1.0, workers=-1); c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(1.0, output_type='ndarray'); nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c])
    return pts
RAD = np.array([0.3, 0.4, 0.5, 0.525, 0.55, 0.575, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0])
FS = [0.04, 0.1, 0.2, 0.5, 1.0]; KMAX = 40; M = 50000
cfg = {4: 8.3, 5: 5.25, 6: 4.6}; NREAL = 3; rows = []; summ = []; t0 = time.time()
for d, L in cfg.items():
    V = L**d; hist = np.zeros((len(RAD), KMAX+1)); mu = np.zeros(len(RAD)); b2p = np.zeros(len(RAD)); zmax = 0; zhc = []; info = []; nn_all = []
    for it in range(NREAL):
        pts = rsa(d, L, rng, 150); N = len(pts); lam = N/V; tree = cKDTree(pts, boxsize=L)
        ctr = rng.random((M, d))*L
        dist, _ = tree.query(ctr, k=KMAX, distance_upper_bound=1.0000001, workers=-1)
        nn_all.append(tree.query(ctr[:20000], k=1, workers=-1)[0])
        pr = tree.query_pairs(1.5, output_type='ndarray'); dl = np.abs(pts[pr[:, 0]] - pts[pr[:, 1]]); dl = np.minimum(dl, L-dl); pdist = np.sqrt((dl**2).sum(1))
        for i, r in enumerate(RAD):
            K = (dist <= r).sum(1); h = np.bincount(K, minlength=KMAX+1)[:KMAX+1]; hist[i] += h
            m_i = lam*vd(d)*r**d; mu[i] += m_i; p0 = h[0]/M
            if r <= 0.75:
                b2_i = gamma_ball(pdist, r, d).sum()/V; b2p[i] += b2_i
                if r < 0.577:
                    se = np.sqrt(max(p0*(1-p0), 1e-12)/M); zmax = max(zmax, abs(p0 - (1 - m_i + b2_i))/se)
        info.append((N, lam, pdist.min(), lam*vd(d)*0.5**d, nn_all[-1].max()))
    hist /= hist.sum(1, keepdims=True); mu /= NREAL; b2p /= NREAL; info = np.array(info); ks = np.arange(KMAX+1); lam = info[:, 1].mean()
    summ.append(dict(d=d, N=info[:, 0].mean(), lamDd=lam, min_dist=info[:, 2].min(), packing=info[:, 3].mean(), largest_empty=info[:, 4].max(), identity_zmax=zmax,
                     **{f's{q}': np.quantile(np.concatenate(nn_all), q)*lam**(1/d) for q in (0.5, 0.9, 0.99)},
                     **{f'uni_s{q}': (-np.log(1-q)/vd(d))**(1/d) for q in (0.5, 0.9, 0.99)}))
    for i, r in enumerate(RAD):
        h = hist[i]; b2c = (h*ks*(ks-1)/2).sum(); b2 = b2p[i] if r <= 0.75 else b2c
        c2 = 2*b2 - mu[i]**2; p = min(max(-c2/mu[i], 1e-12), 1.0); n = mu[i]/p; kmx = int(np.nonzero(h)[0].max())
        bj = [(h*np.array([np.prod([(k-a) for a in range(j)])/np.prod(range(1, j+1)) for k in ks])).sum() for j in range(1, d+2)]
        for q in FS:
            t = 1 - (h*(1-q)**ks).sum()
            rows.append(dict(d=d, r=r, q=q, mu=mu[i], vmr=1 + c2/mu[i], maxK=kmx, truth=t, poisson=1-np.exp(-q*mu[i]), series2=q*mu[i]-q*q*b2,
                             cum2=1-np.exp(-q*mu[i]+q*q*c2/2), binom=1-(1-q*p)**n,
                             series_d1=sum((-1)**(j+1)*q**j*bj[j-1] for j in range(1, d+2))))
    print('d', d, 'done', round(time.time()-t0), 's', flush=True)
S = pd.DataFrame(summ); A = pd.DataFrame(rows); S.to_csv('highdim_design_summary.csv', index=False); A.to_csv('highdim_pfind_approximations.csv', index=False)
pd.set_option('display.width', 250)
print(S.round(4).to_string(index=False))
cols = ['poisson', 'cum2', 'binom', 'series2', 'series_d1']; E = A.assign(**{c: (A[c]-A.truth).abs() for c in cols})
print("\nmax abs error, all r and q"); print(E.groupby('d')[cols].max().round(4).to_string())
print("q <= 0.2"); print(E[E.q <= 0.2].groupby('d')[cols].max().round(4).to_string())
print("r < 0.577 (exact regime for series2)"); print(E[E.r < 0.577].groupby('d')[cols].max().round(4).to_string())
print("r < 0.707 (exact regime for series of d+1 terms; b_j from counts)"); print(E[E.r < 0.707].groupby('d')[cols].max().round(4).to_string())
H = A[A.q == 1]
print("\nhit probability"); print(H.pivot(index='d', columns='r', values='truth').round(3).to_string())
print("largest K seen"); print(H.pivot(index='d', columns='r', values='maxK').to_string())
print("mean count"); print(H.pivot(index='d', columns='r', values='mu').round(2)[[0.5, 0.7, 1.0]].to_string())
print("variance/mean"); print(H.pivot(index='d', columns='r', values='vmr').round(3)[[0.5, 0.7, 1.0]].to_string())
print("binom error at q=1 by r"); print(E[E.q == 1].pivot(index='d', columns='r', values='binom').round(3).to_string())
