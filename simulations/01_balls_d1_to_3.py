"""Balls in d = 1, 2, 3: maximal Poisson-disk designs, exact regimes, 1D closed form, lattice, jitter, Sobol, approximations to P_find, detection sizes.
Writes formula_checks.csv, detection_sizes_by_design.csv, pfind_approximations_hardcore.csv and .cache/hardcore_out.pkl.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, time, json
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.special import betainc, gamma as G_, exp1
from scipy.integrate import quad
from scipy.stats import qmc

SEED = 20261210
rng = np.random.default_rng(SEED)
vd = lambda d: np.pi**(d/2)/G_(d/2+1)

def gamma_ball(t, r, d):
    """Intersection volume of two d-balls of radius r at distance t (set covariance of the ball)."""
    t = np.asarray(t, float); x = np.clip(1 - t**2/(4*r*r), 0, 1)
    return vd(d)*r**d*betainc((d+1)/2, 0.5, x)

# ---------- designs (units: hard-core distance D = 1, periodic box of side L) ----------
def rsa_1d(L, rng):
    cars = [0.0]; stack = [(1.0, L)]
    while stack:
        a, b = stack.pop()
        if b - a >= 1:
            x = a + rng.random()*(b - a - 1); cars.append(x); stack += [(a, x), (x+1, b)]
    return (np.sort(np.array(cars)) + 0.5)[:, None] % L

def pd_maximal(d, L, rng, nbatch, bs=20000, gpd=12):
    pts = np.empty((0, d))
    for b in range(nbatch):
        c = rng.random((bs, d))*L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=1.0)
            c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(1.0, output_type='ndarray')
            nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c])
    n_dart = len(pts)
    m = int(np.ceil(L*gpd)); ax = (np.arange(m)+0.5)*L/m
    Gd = np.stack(np.meshgrid(*[ax]*d, indexing='ij'), -1).reshape(-1, d)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0, workers=-1)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U - u); dl = np.minimum(dl, L - dl); U = U[(dl**2).sum(1) > 1.0]
    if add: pts = np.vstack([pts, np.array(add)])
    return pts, n_dart

RAD = np.round(np.concatenate([np.arange(0.10, 1.1001, 0.05), [0.525, 0.575]]), 3); RAD.sort()
FS = [0.04, 0.1, 0.2, 0.5, 1.0]
cfg = {1: dict(L=3000., nreal=20, M=200000), 2: dict(L=80., nreal=10, M=200000, nbatch=200, gpd=16),
       3: dict(L=16., nreal=6, M=200000, nbatch=300, gpd=12)}
KMAX = 24
out = {}
t0 = time.time()
for d, c in cfg.items():
    L = c['L']; V = L**d
    hist = np.zeros((len(RAD), KMAX+1)); mu = np.zeros(len(RAD)); b2 = np.zeros(len(RAD))
    zmax = 0; nn_all = []; summ = []; p0_real = []
    for it in range(c['nreal']):
        if d == 1: pts = rsa_1d(L, rng); nd = len(pts)
        else: pts, nd = pd_maximal(d, L, rng, c['nbatch'], gpd=c['gpd'])
        N = len(pts); lam = N/V; tree = cKDTree(pts, boxsize=L)
        dmin = tree.query(pts, k=2)[0][:, 1].min()
        ctr = rng.random((c['M'], d))*L
        dist, _ = tree.query(ctr, k=KMAX, distance_upper_bound=1.16, workers=-1)
        nn_all.append(dist[:, 0])
        pr = tree.query_pairs(2.3, output_type='ndarray')
        dl = np.abs(pts[pr[:, 0]] - pts[pr[:, 1]]); dl = np.minimum(dl, L - dl); pd_ = np.sqrt((dl**2).sum(1))
        p0r = []
        for i, r in enumerate(RAD):
            K = (dist <= r).sum(1); h = np.bincount(K, minlength=KMAX+1)[:KMAX+1]; hist[i] += h
            m_i = lam*vd(d)*r**d; b2_i = gamma_ball(pd_, r, d).sum()/V
            mu[i] += m_i; b2[i] += b2_i
            p0 = h[0]/c['M']; p0r.append(p0)
            lim = 1.0 if d == 1 else 1/np.sqrt(3)
            if r < lim - 1e-9:       # K <= 2 regime: P0 = 1 - mu + b2 exactly
                se = np.sqrt(max(p0*(1-p0), 1e-12)/c['M']); zmax = max(zmax, abs(p0 - (1 - m_i + b2_i))/se)
        p0_real.append(p0r)
        summ.append((N, lam, dmin, lam*vd(d)*0.5**d, nd, dist[:, 0].max()))
    nr = c['nreal']; hist /= hist.sum(1, keepdims=True); mu /= nr; b2 /= nr
    summ = np.array(summ); lam = summ[:, 1].mean()
    out[d] = dict(hist=hist, mu=mu, b2=b2, zmax=zmax, summ=summ, nn=np.concatenate(nn_all), lam=lam,
                  p0_real=np.array(p0_real))
    print(f"d={d}: N={summ[:,0].mean():.0f} lam*D^d={lam:.4f} min dist={summ[:,2].min():.4f} "
          f"packing fraction={summ[:,3].mean():.4f}±{summ[:,3].std(ddof=1)/np.sqrt(nr):.4f} "
          f"dart-phase share={(summ[:,4]/summ[:,0]).mean():.4f} max empty-ball radius seen={summ[:,5].max():.3f}D "
          f"| K<=2-regime identity max|z|={zmax:.2f}  [{time.time()-t0:.0f}s]")
import pickle, os
os.makedirs(os.environ.get('CS_WORKDIR', '.') + '/.cache', exist_ok=True)
pickle.dump(out, open(os.environ.get('CS_WORKDIR', '.') + '/.cache/hardcore_out.pkl', 'wb'))

EG = 0.5772156649015329
rows = []
# ---------- 1D: exact saturated-RSA hit curve vs simulation ----------
F = lambda t: np.exp(-2*(exp1(t) + np.log(t) + EG)) if t > 0 else 1.0
theta = quad(F, 0, np.inf, limit=400)[0]
def p0_rsa1d(r):
    a = 2*r - 1
    if a <= 0: return 1 - theta*2*r
    f = lambda t: 2*F(t)*np.exp(-a*t)*(1 - np.exp(-(1-a)*t)*(1 + (1-a)*t))/t
    return quad(f, 0, 50, limit=400)[0] + quad(f, 50, np.inf, limit=400)[0]
o = out[1]; print(f"1D: Renyi constant from quadrature {theta:.5f}; simulated lam*D {o['lam']:.5f}")
print(" r/D   P_hit exact   P_hit sim (se)       z")
z1 = []
for i, r in enumerate(RAD):
    if 0.5 <= r <= 1.0:
        ex = 1 - p0_rsa1d(r); pr = 1 - o['p0_real'][:, i]; m, se = pr.mean(), pr.std(ddof=1)/np.sqrt(len(pr))
        z = (m-ex)/se if se > 0 else 0.0; z1.append(abs(z)); print(f" {r:.3f}  {ex:.5f}     {m:.5f} ({se:.5f})  {z:+.2f}")
        rows.append(dict(check='1D RSA exact hit curve', d=1, r=r, formula=ex, sim=m, se=se))


def c2_step(r, d, lam):
    t = np.linspace(0, min(1.0, 2*r), 4001)
    return -lam**2*d*vd(d)*np.trapezoid(t**(d-1)*gamma_ball(t, r, d), t)
ks = np.arange(KMAX+1); apx = []
for d in (1, 2, 3):
    o = out[d]; lam = o['lam']
    for i, r in enumerate(RAD):
        mu, b2 = o['mu'][i], o['b2'][i]; c2 = 2*b2 - mu*mu; c2s = c2_step(r, d, lam)
        for f in FS:
            truth = 1 - (o['hist'][i]*(1-f)**ks).sum()
            def binom(c):
                p = min(max(-c/mu, 1e-12), 1.0); return 1 - (1 - f*p)**(mu/p)
            apx.append(dict(d=d, r=r, f=f, mu=mu, b2=b2, c2=c2, c2_step=c2s, truth=truth, maxK=int(np.nonzero(o['hist'][i])[0].max()),
                 poisson=1-np.exp(-f*mu), series2=f*mu - f*f*b2,
                 cum2=1-np.exp(-f*mu + f*f*c2/2), cum2_step=1-np.exp(-f*mu + f*f*c2s/2),
                 binom=binom(c2), binom_step=binom(c2s)))
A = pd.DataFrame(apx); A.to_csv('pfind_approximations_hardcore.csv', index=False)
cols = ['poisson', 'series2', 'cum2', 'cum2_step', 'binom', 'binom_step']
print("max |approx - simulated P_find| over r/D in [0.1, 1.1] and f in", FS)
E = A.assign(**{c: (A[c]-A.truth).abs() for c in cols})
print(E.groupby('d')[cols].max().round(4).to_string())
print("same, f <= 0.2 only"); print(E[E.f <= 0.2].groupby('d')[cols].max().round(4).to_string())
print("same, f = 1 (hit probability), all r"); print(E[(E.f == 1)].groupby('d')[cols].max().round(4).to_string())
print("same, f = 1, r/D <= 0.75"); print(E[(E.f == 1) & (E.r <= 0.75)].groupby('d')[cols].max().round(4).to_string())
print("\nlargest K seen by r/D (d=1,2,3):")
print(A[A.f == 1].pivot(index='r', columns='d', values='maxK').T.to_string())
print("\nhit probability at selected radii:")
print(A[(A.f == 1) & A.r.isin([0.5, 0.575, 0.7, 0.85, 1.0])].pivot(index='r', columns='d', values='truth').round(4).T.to_string())
print("mean count and variance/mean at r = D/2, D:")
B = A[(A.f == 1) & A.r.isin([0.5, 1.0])].assign(vmr=lambda x: 1 + x.c2/x.mu, vmr_step=lambda x: 1 + x.c2_step/x.mu)
print(B[['d', 'r', 'mu', 'vmr', 'vmr_step']].round(3).to_string(index=False))

print("\ncubic lattice, P_hit = mu*(1 - d*I) for G/2 <= r <= G/sqrt2")
for d in (2, 3):
    u = rng.random((2_000_000, d)); nnl = np.sqrt(((u - np.round(u))**2).sum(1))
    for r in (0.55, 0.6, 0.65, 0.7):
        ex = vd(d)*r**d*(1 - d*betainc((d+1)/2, 0.5, 1 - 1/(4*r*r))); m = (nnl <= r).mean(); se = np.sqrt(m*(1-m)/len(u))
        print(f" d={d} r/G={r}: formula {ex:.5f}  sim {m:.5f} ({se:.5f}) z={(m-ex)/se:+.2f}")
        rows.append(dict(check='cubic lattice lens formula', d=d, r=r, formula=ex, sim=m, se=se))

def nn_design(name, d, rng, M=100000):
    n = round(4096**(1/d)); N = n**d
    if name == 'JIT':
        idx = np.stack(np.meshgrid(*[np.arange(n)]*d, indexing='ij'), -1).reshape(-1, d)
        pts = (idx + rng.random((N, d)))/n; pts = np.minimum(pts, np.nextafter(1.0, 0)); tree = cKDTree(pts, boxsize=1.0); ctr = rng.random((M, d))
    elif name == 'SOB':
        pts = qmc.Sobol(d, scramble=True, seed=rng).random_base2(12); tree = cKDTree(pts); ctr = 0.1 + 0.8*rng.random((M, d))
    elif name == 'UNI':
        pts = rng.random((N, d)); tree = cKDTree(pts, boxsize=1.0); ctr = rng.random((M, d))
    return tree.query(ctr, k=1, workers=-1)[0]*N**(1/d), pts
Q = [0.5, 0.9, 0.99]; ds = []
for d in (1, 2, 3):
    o = out[d]; s = o['nn']*o['lam']**(1/d)
    ds.append(dict(d=d, design='PD-M', **{f's{q}': np.quantile(s, q) for q in Q}, s_max_seen=s.max()))
    u = rng.random((2_000_000, d)); s = np.sqrt(((u - np.round(u))**2).sum(1))
    ds.append(dict(d=d, design='cubic', **{f's{q}': np.quantile(s, q) for q in Q}, s_max_seen=np.sqrt(d)/2))
    for name in ('JIT', 'SOB', 'UNI'):
        if name == 'SOB' and d == 1: continue
        s = np.concatenate([nn_design(name, d, rng)[0] for _ in range(20)])
        ds.append(dict(d=d, design=name, **{f's{q}': np.quantile(s, q) for q in Q}, s_max_seen=s.max()))
        if name == 'JIT' and d == 1:
            print("\njitter 1D closed form (a = interval length / cell):")
            for a in (0.5, 1.0, 1.5):
                ex = a - a**3/6 if a <= 1 else 1 - (2-a)**3/6; m = (s <= a/2).mean(); se = np.sqrt(m*(1-m)/len(s))
                print(f" a={a}: formula {ex:.5f} sim {m:.5f} ({se:.5f}) z={(m-ex)/se:+.2f}")
                rows.append(dict(check='jitter 1D closed form', d=1, r=a/2, formula=ex, sim=m, se=se))
        if name == 'UNI':
            print(f" UNI d={d} quantiles: formula", [round((-np.log(1-q)/vd(d))**(1/d), 3) for q in Q], "sim", [round(np.quantile(s, q), 3) for q in Q])
DS = pd.DataFrame(ds); DS.to_csv('detection_sizes_by_design.csv', index=False)
print("\ndetection sizes s = r*lam^(1/d) at which P_hit reaches 0.5 / 0.9 / 0.99, and largest empty radius seen")
print(DS.round(3).to_string(index=False))

print("\nSobol (scipy, scramble=True), N=4096: min points per aligned dyadic cube of side 2^-j over 20 scrambles")
for d, js in ((2, (6, 5)), (3, (4, 3)), (4, (3, 2)), (5, (2,)), (6, (2, 1))):
    for j in js:
        mn = 10**9
        for _ in range(20):
            p = qmc.Sobol(d, scramble=True, seed=rng).random_base2(12)
            cidx = np.minimum(np.floor(p*2**j).astype(int), 2**j-1); flat = np.ravel_multi_index(cidx.T, (2**j,)*d)
            mn = min(mn, np.bincount(flat, minlength=2**(j*d)).min())
        print(f" d={d} side 2^-{j} ({2**(j*d)} cubes, {4096/2**(j*d):g} expected): min {mn}; ball radius sqrt(d)*2^-j = {np.sqrt(d)*2.0**-j:.4f} (s = {np.sqrt(d)*2.0**-j*4096**(1/d):.3f})")
pd.DataFrame(rows).to_csv('formula_checks.csv', index=False)

for c in ['cum2','binom','binom_step','poisson']:
    for d in (1,2,3):
        s = E[E.d==d]; j = s[c].idxmax(); print(c, d, 'r=',s.r[j], 'f=',s.f[j], round(s[c][j],4))
print(E[(E.f<=0.2)&(E.r<=0.75)].groupby('d')['series2'].max().round(5).to_string())
print(E[(E.r<0.577)].groupby('d')['series2'].max().round(5).to_string())
B = A[A.f==1].assign(vs=lambda x: 1+x.c2_step/x.mu); print(B[B.vs<0].groupby('d').r.min().to_string())
