"""Nested shapes: an M-level hierarchy in which each shape contains the next, smaller one (M = 3 here).
Each level is a union of equal discs on random-walk centres, kept inside the level above. d = 2, Poisson-disk designs.
Point probe: level m is hit when a site lies inside it; hits are nested, so the deepest level reached D obeys
P(D >= m) = P_hit(S_m), and each level is predicted from its own area and pair moment.
Finite probe (disc of radius 0.2 r_P, graded overlap response): each level is predicted from its own weight field.
Writes nested_shapes_levels.csv and nested_shapes_summary.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
rng = np.random.default_rng(20261221)

WPROBE, H = 0.2, 0.01
a1, a2 = -np.log(0.75), -np.log(0.10); KW = np.log(a2/a1)/np.log(5.0); O0 = 0.10/a1**(1/KW)
phi = lambda o: -np.expm1(-(np.maximum(o, 0)/O0)**KW)
LEVELS = [(14, 0.42, 0.42), (8, 0.18, 0.18), (5, 0.07, 0.07)]        # (discs, radius, step) per level, outermost first

def pd_maximal(L, rng, nbatch=40, gpd=16, d=2):
    bs = int(20*L*L); pts = np.empty((0, d))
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
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U-u); dl = np.minimum(dl, L-dl); U = U[(dl**2).sum(1) > 1.0]
    return np.vstack([pts, np.array(add)]) if add else pts

def hierarchy(rng):
    """List of disc arrays (x, y, r), one per level; every disc of level m+1 lies inside a disc of level m."""
    n, rho, step = LEVELS[0]; ang = rng.uniform(0, 2*np.pi, n - 1)
    p = np.vstack([[0, 0], np.cumsum(step*np.stack([np.cos(ang), np.sin(ang)], 1), 0)]); p -= p.mean(0)
    out = [np.column_stack([p, np.full(n, rho)])]
    for (n, rho, step) in LEVELS[1:]:
        par = out[-1]; inside = lambda c: (np.hypot(par[:, 0] - c[0], par[:, 1] - c[1]) <= par[:, 2] - rho).any()
        while True:
            c = par[rng.integers(len(par)), :2].copy(); cs = [c]
            while len(cs) < n:
                for _ in range(60):
                    t = rng.uniform(0, 2*np.pi); q = cs[-1] + step*np.array([np.cos(t), np.sin(t)])
                    if inside(q): cs.append(q); break
                else: break
            if len(cs) == n: break
        out.append(np.column_stack([np.array(cs), np.full(n, rho)]))
    return out

def radial_autocorr(F, rmax):
    """Rotation-averaged autocorrelation of the field F on the grid, as a function of distance."""
    n = F.shape[0]; A = np.fft.irfft2(np.abs(np.fft.rfft2(F, s=(2*n, 2*n)))**2, s=(2*n, 2*n))*H*H
    ii = np.fft.fftfreq(2*n, 1/(2*n)); R = np.hypot(*np.meshgrid(ii, ii, indexing="ij"))*H
    b = np.minimum((R/H + 0.5).astype(int), int(rmax/H) + 1)
    return np.bincount(b.ravel(), A.ravel())/np.maximum(np.bincount(b.ravel()), 1)       # value at distance k*H

NDES, NHIER, NPLACE, L = 10, 100, 400, 30.0
DES = []
for _ in range(NDES):
    p = pd_maximal(L, rng); t = cKDTree(p, boxsize=L); pr = t.query_pairs(7.5, output_type="ndarray")
    dv = p[pr[:, 0]] - p[pr[:, 1]]; dv -= L*np.round(dv/L)
    DES.append((p, t, np.bincount((np.hypot(dv[:, 0], dv[:, 1])/H + 0.5).astype(int), minlength=int(7.5/H) + 3)/L**2))
LAM = np.mean([len(p) for p, _, _ in DES])/L**2; PAIRS = np.mean([h for _, _, h in DES], 0)     # pairs per area per distance bin
kk = np.arange(-WPROBE, WPROBE + H/2, H); KX, KY = np.meshgrid(kk, kk); kern = (KX**2 + KY**2 <= WPROBE**2).astype(float); kern /= kern.sum()

rows = []
for ih in range(NHIER):
    lev = hierarchy(rng); reach = (np.hypot(lev[0][:, 0], lev[0][:, 1]) + lev[0][:, 2]).max() + WPROBE + 2*H
    ax = np.arange(-reach, reach + H/2, H); X, Y = np.meshgrid(ax, ax, indexing="ij"); fields = {}
    for m, discs in enumerate(lev):
        mask = np.zeros_like(X, bool)
        for (x, y, r) in discs: mask |= (X - x)**2 + (Y - y)**2 <= r*r
        fields[("point", m)] = mask.astype(float); fields[("finite", m)] = phi(fftconvolve(mask.astype(float), kern, mode="same"))
    assert all((fields[("point", m + 1)] <= fields[("point", m)]).all() for m in range(len(lev) - 1))
    miss = {k: [] for k in fields}; deepest = []
    for pts, tree, _ in DES:
        c = rng.random((NPLACE, 2))*L; th = rng.uniform(0, 2*np.pi, NPLACE)
        nbr = tree.query_ball_point(c, reach*np.sqrt(2)); cnt = np.array([len(v) for v in nbr]); row = np.repeat(np.arange(NPLACE), cnt)
        dl = pts[np.concatenate([np.asarray(v, int) for v in nbr])] - c[row]; dl -= L*np.round(dl/L)
        u = np.cos(th[row])*dl[:, 0] + np.sin(th[row])*dl[:, 1]; v = -np.sin(th[row])*dl[:, 0] + np.cos(th[row])*dl[:, 1]
        hit = np.zeros((len(lev), NPLACE), bool)
        for (probe, m), F in fields.items():
            wv = map_coordinates(F, [(u + reach)/H, (v + reach)/H], order=0 if probe == "point" else 1, mode="constant", cval=0.0)
            lq = np.zeros(NPLACE); np.add.at(lq, row, np.log1p(-np.clip(wv, 0, 1 - 1e-12))); miss[(probe, m)].append(np.exp(lq))
            if probe == "point": hit[m] = np.exp(lq) < 0.5
        deepest.append(hit.sum(0))                                            # hits are nested, so the count is the deepest level
    deepest = np.concatenate(deepest)
    for (probe, m), F in fields.items():
        pm = np.concatenate(miss[(probe, m)]); V = F.sum()*H*H; mu = LAM*V
        G = radial_autocorr(F, 2*reach*np.sqrt(2)); nb = min(len(G), len(PAIRS)); b2 = float((PAIRS[:nb]*G[:nb]).sum())
        p = max(mu - 2*b2/mu, 1e-12); binom = 1 - (1 - min(p, 1.0))**(mu/p)
        ext = np.argwhere(F > 1e-9); diam = np.hypot(*(ext.max(0) - ext.min(0)))*H
        rows.append(dict(hierarchy=ih, probe=probe, level=m + 1, volume=V, extent=diam, mu=mu, b2=b2, P_find=1 - pm.mean(), se=pm.std(ddof=1)/np.sqrt(len(pm)),
                         one_term=mu, two_term=mu - b2, matched_binomial=binom,
                         P_deepest_is_level=(deepest == m + 1).mean() if probe == "point" else np.nan,
                         P_inner_given_this=((deepest >= m + 2).sum()/max((deepest >= m + 1).sum(), 1)) if probe == "point" and m + 1 < len(lev) else np.nan))
R = pd.DataFrame(rows); R.to_csv("nested_shapes_levels.csv", index=False)
R["best"] = np.where(R.b2 < 0.25, R.two_term, R.matched_binomial)
for c in ("one_term", "two_term", "matched_binomial", "best"): R["e_" + c] = R[c] - R.P_find
S = R.groupby(["probe", "level"]).agg(volume=("volume", "mean"), extent=("extent", "mean"), mu=("mu", "mean"), b2=("b2", "mean"), P_find=("P_find", "mean"),
        two_term=("two_term", "mean"), matched_binomial=("matched_binomial", "mean"), best=("best", "mean"),
        rms_err_best=("e_best", lambda x: np.sqrt((x**2).mean())), max_err_best=("e_best", lambda x: x.abs().max()), mean_se=("se", "mean"),
        P_deepest=("P_deepest_is_level", "mean"), P_inner_given_this=("P_inner_given_this", "mean")).reset_index()
S.to_csv("nested_shapes_summary.csv", index=False)
pd.set_option("display.width", 250); print(f"lambda = {LAM:.4f}; {NHIER} hierarchies, {NDES*NPLACE} placements each"); print(S.round(4).to_string(index=False))
P = R[R.probe == "point"].pivot(index="hierarchy", columns="level", values="P_find")
print("point probe: P(D = 0) =", round(1 - P[1].mean(), 4), " telescoped P(D = m):", [(round(P[m].mean() - (P[m + 1].mean() if m + 1 in P else 0), 4)) for m in P.columns])
