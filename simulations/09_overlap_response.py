"""Detection probability as a monotone function of the overlapped share of the probe.
Disc probe of radius w on each design site, disc inclusion of radius r, d = 2, Poisson-disk designs (r_P = 1).
A site whose probe overlaps the inclusion by a share o of the probe area flags with probability q*phi(o),
phi(o) = 1 - exp(-(o/o0)^k), phi(0) = 0. Limits: o0 -> 0 any overlap (dilation); k -> infinity a threshold at o0.
Tests: mean weight against lambda*V_phi, pair moment against the design pair distances, one- and two-term forms,
and the matched binomial.
Writes overlap_response_checks.csv and overlap_response_effective_radius.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.interpolate import interp1d
rng = np.random.default_rng(20261218)

def fit_weibull(o1, p1, o2, p2):
    """k, o0 of phi through two points (o1, p1), (o2, p2)."""
    a1, a2 = -np.log(1 - p1), -np.log(1 - p2); k = np.log(a2/a1)/np.log(o2/o1); return k, o1/a1**(1/k)
def phi(o, k, o0): return -np.expm1(-(np.maximum(o, 0)/o0)**k)
def lens(t, r, w):
    """Area shared by discs of radius r and w at centre distance t."""
    t = np.asarray(t, float); out = np.zeros_like(t); lo, hi = abs(r - w), r + w
    out[t <= lo] = np.pi*min(r, w)**2; m = (t > lo) & (t < hi); tt = t[m]
    a = np.arccos(np.clip((tt*tt + r*r - w*w)/(2*tt*r), -1, 1)); b = np.arccos(np.clip((tt*tt + w*w - r*r)/(2*tt*w), -1, 1))
    out[m] = r*r*(a - np.sin(2*a)/2) + w*w*(b - np.sin(2*b)/2); return out
def weight_profile(r, w, k, o0, n=4001):
    t = np.linspace(0, r + w, n); return t, phi(lens(t, r, w)/(np.pi*w*w), k, o0)
def v_eff(r, w, k, o0):
    t, wt = weight_profile(r, w, k, o0); return np.trapezoid(2*np.pi*t*wt, t)
def gamma_w(r, w, k, o0, h=0.01):
    """Radial autocorrelation of the weight function, by FFT on a grid."""
    R = r + w; n = int(np.ceil(2*R/h))*2 + 1; ax = (np.arange(n) - n//2)*h; X, Y = np.meshgrid(ax, ax, indexing='ij')
    t, wt = weight_profile(r, w, k, o0); W = np.interp(np.hypot(X, Y), t, wt, right=0.0)
    F = np.fft.rfft2(W, s=(2*n, 2*n)); ac = np.fft.irfft2(np.abs(F)**2, s=(2*n, 2*n))[0, :n]*h*h
    return interp1d(np.arange(n)*h, ac, bounds_error=False, fill_value=0.0)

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

K_EX, O0_EX = fit_weibull(0.10, 0.25, 0.50, 0.90)
print(f"example response through (0.10, 0.25) and (0.50, 0.90): k = {K_EX:.4f}, o0 = {O0_EX:.4f}, phi(1) = {phi(1.0, K_EX, O0_EX):.4f}")
RESP = {'any overlap': (1.0, 1e-9), 'example': (K_EX, O0_EX), 'steep, half at 0.5': (8.0, 0.5/np.log(2)**(1/8))}

# ---- effective radius, no simulation needed
er = []
for name, (k, o0) in RESP.items():
    for w in (0.1, 0.2, 0.3):
        for ratio in (0.25, 0.5, 1.0, 2.0, 4.0):
            r = ratio*w; V = v_eff(r, w, k, o0)
            er.append(dict(response=name, w=w, r=r, r_over_w=ratio, max_overlap=min(1, ratio**2), phi_at_centre=phi(min(1, ratio**2), k, o0),
                           V_eff=V, r_eff=np.sqrt(V/np.pi), r_eff_over_w=np.sqrt(V/np.pi)/w, r_plus_w=r + w))
ER = pd.DataFrame(er); ER.to_csv('overlap_response_effective_radius.csv', index=False)
pd.set_option('display.width', 250)
print(ER[ER.w == 0.2].round(4).to_string(index=False))

# ---- simulation
L, NDES, M, KMAX = 30.0, 30, 200_000, 12
CASES = [(r, w) for w in (0.1, 0.2, 0.3) for r in (0.1, 0.2, 0.3, 0.4, 0.6)]
QS = [0.2, 0.5, 1.0]; acc = defaultdict(list)
G = {(name, r, w): gamma_w(r, w, *RESP[name]) for name in RESP for (r, w) in CASES}
for it in range(NDES):
    pts = pd_maximal(L, rng); N = len(pts); lam = N/L**2; tree = cKDTree(pts, boxsize=L)
    pr = tree.query_pairs(1.85, output_type='ndarray'); dv = pts[pr[:, 0]] - pts[pr[:, 1]]; dv -= L*np.round(dv/L); dp = np.hypot(dv[:, 0], dv[:, 1])
    ctr = rng.random((M, 2))*L
    for (r, w) in CASES:
        dist, _ = tree.query(ctr, k=KMAX, distance_upper_bound=r + w); ok = np.isfinite(dist)
        ov = np.zeros_like(dist); ov[ok] = lens(dist[ok], r, w)/(np.pi*w*w)
        for name, (k, o0) in RESP.items():
            wt = np.where(ok, phi(ov, k, o0), 0.0); s1 = wt.sum(1); b2 = ((s1**2 - (wt**2).sum(1))/2).mean()
            pf = [1 - np.prod(1 - q*wt, axis=1).mean() for q in QS]
            acc[(name, r, w)].append([lam, s1.mean(), b2, G[(name, r, w)](dp).sum()/L**2, ok.sum(1).max()] + pf)
rows = []
for (name, r, w), v in acc.items():
    v = np.array(v); n = len(v); lam = v[:, 0].mean(); k, o0 = RESP[name]; V = v_eff(r, w, k, o0); mu = lam*V; b2 = v[:, 3].mean()
    reff = np.sqrt(V/np.pi)
    for qi, q in enumerate(QS):
        pf = v[:, 5+qi]; m, se = pf.mean(), pf.std(ddof=1)/np.sqrt(n)
        p = max(mu - 2*b2/mu, 1e-12); binom = 1 - (1 - q*min(p, 1.0))**(mu/p)
        rows.append(dict(response=name, r=r, w=w, q=q, support_diameter=2*(r + w), maxK=int(v[:, 4].max()), lam=lam, V_eff=V, r_eff=reff,
                         mu_formula=mu, mu_sim=v[:, 1].mean(), b2_design_pairs=b2, b2_sim=v[:, 2].mean(), P_find=m, se=se,
                         one_term=q*mu, two_term=q*mu - q*q*b2, matched_binomial=binom,
                         z_one_term=(m - q*mu)/se if 2*(r + w) <= 1 else np.nan,
                         z_two_term=(m - q*mu + q*q*b2)/se if v[:, 4].max() <= 2 else np.nan))
R = pd.DataFrame(rows); R.to_csv('overlap_response_checks.csv', index=False)
R['err_binom'] = (R.matched_binomial - R.P_find).abs(); R['rel_mu'] = (R.mu_sim/R.mu_formula - 1).abs(); R['d_b2'] = (R.b2_sim - R.b2_design_pairs).abs()
print("\nmax |z| one-term (support diameter <= r_P):", R.z_one_term.abs().max().round(2), " cases:", R.z_one_term.notna().sum())
print("max |z| two-term (K <= 2):", R.z_two_term.abs().max().round(2), " cases:", R.z_two_term.notna().sum())
print("max relative error of mu:", R.rel_mu.max().round(5), "  max |b2 sim - b2 from pairs|:", R.d_b2.max().round(5), " largest b2:", R.b2_sim.max().round(4))
print("max |matched binomial - P_find| by response:"); print(R.groupby('response').err_binom.max().round(4).to_string())
print(R[(R.q == 1.0) & (R.response == 'example')][['r', 'w', 'r_eff', 'maxK', 'mu_formula', 'b2_sim', 'P_find', 'se', 'one_term', 'two_term', 'matched_binomial']].round(4).to_string(index=False))
