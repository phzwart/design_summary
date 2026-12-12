"""Staged search with a capped detection probability: the graded response of script 13 times a ceiling c, d = 2.

Same nested shapes, hierarchical Poisson-disk design, probes (point, w = 0.05 and 0.2) and refinement rules as
script 13. A measured site that overlaps level m by a share o_m reports it when U < c * phi(o_m), so even a probe that
lies wholly inside the shape detects it with probability c at most. Ceilings c = 1 (script 13), 0.5 and 0.25. One
uniform U per site, shared across ceilings, so the runs differ only in the ceiling.

Recorded per probe, ceiling and strategy: sites measured, find probability of the innermost shape, probability that
the outer shape is reported, and the same for the full finest level.

For the point probe the number K of finest-level sites inside the innermost shape is recorded per campaign, and the
find probability of the full finest level is compared with the formula of Appendix A, 1 - E[(1 - c)^K], and with the
matched binomial built from the first two factorial moments of K.

Writes staged_search_capped_detection.csv and capped_detection_formula_check.csv in the current directory.

Usage: python simulations/31_staged_search_capped_detection.py
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree, Delaunay
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
rng = np.random.default_rng(20261223)

L, RADII = 12.0, [1.0, 0.5, 0.25, 0.125]
LEVELS = [(14, 0.42, 0.42), (8, 0.18, 0.18), (5, 0.07, 0.07)]        # nested shapes: (discs, radius, step), outermost first

def pd_add(pts, L, r, rng, nbatch=25, gpd=16):
    """Extend pts (which respects distance r) to a maximal Poisson-disk design of minimum distance r on a periodic box."""
    n = L/r; bs = int(20*n*n)
    for b in range(nbatch):
        c = rng.random((bs, 2))*L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=r); c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(r, output_type='ndarray'); nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c]) if len(pts) else c
        if len(c) == 0 and b > 3: break
    m = int(np.ceil(n*gpd)); ax = (np.arange(m)+0.5)*L/m
    Gd = np.stack(np.meshgrid(ax, ax, indexing='ij'), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=r)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U-u); dl = np.minimum(dl, L-dl); U = U[(dl**2).sum(1) > r*r]
    return np.vstack([pts, np.array(add)]) if add else pts

def periodic_neighbours(pts, L, pad):
    """Delaunay neighbour lists of pts on the periodic box, from a triangulation padded with image points."""
    img = [pts]; idx = [np.arange(len(pts))]
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            if sx == 0 and sy == 0: continue
            q = pts + np.array([sx*L, sy*L]); k = (q[:, 0] > -pad) & (q[:, 0] < L + pad) & (q[:, 1] > -pad) & (q[:, 1] < L + pad)
            img.append(q[k]); idx.append(np.nonzero(k)[0])
    P = np.vstack(img); I = np.concatenate(idx); ip, ind = Delaunay(P).vertex_neighbor_vertices
    return [np.unique(I[ind[ip[i]:ip[i + 1]]]) for i in range(len(pts))]

def hierarchy(rng):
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


a1, a2 = -np.log(0.75), -np.log(0.10); KW = np.log(a2/a1)/np.log(5.0); O0 = 0.10/a1**(1/KW)
phi = lambda o: -np.expm1(-(np.maximum(o, 0)/O0)**KW)

def overlap_share(discs, w, xy, h):
    """Share of a disc probe of radius w, centred at each row of xy, that lies inside the union of discs."""
    lo = (discs[:, :2] - discs[:, 2:3]).min(0) - w - 3*h; hi = (discs[:, :2] + discs[:, 2:3]).max(0) + w + 3*h
    ax = np.arange(lo[0], hi[0] + h/2, h); ay = np.arange(lo[1], hi[1] + h/2, h); X, Y = np.meshgrid(ax, ay, indexing="ij"); m = np.zeros_like(X, bool)
    for (x, y, r) in discs: m |= (X - x)**2 + (Y - y)**2 <= r*r
    kk = np.arange(-w, w + h/2, h); KX, KY = np.meshgrid(kk, kk, indexing="ij"); kern = (KX**2 + KY**2 <= w*w).astype(float); kern /= kern.sum()
    F = np.clip(fftconvolve(m.astype(float), kern, mode="same"), 0, 1)
    return map_coordinates(F, [(xy[:, 0] - lo[0])/h, (xy[:, 1] - lo[1])/h], order=1, mode="constant", cval=0.0), F.sum()*h*h, phi(F).sum()*h*h

STRATEGIES = {"each shape refined one level finer than its index": (3, lambda l: max(1, l - 1)),
              "outer shape refined at every level": (3, lambda l: 1)}
PROBES = [0.0, 0.05, 0.2]; CAPS = [1.0, 0.5, 0.25]; NDES, NPLACE, M = 6, 170, len(LEVELS)
recs = []
for ides in range(NDES):
    pts = np.empty((0, 2)); nlev = []
    for r in RADII: pts = pd_add(pts, L, r, rng); nlev.append(len(pts))
    nbrs = [periodic_neighbours(pts[:n], L, 3*r) for n, r in zip(nlev, RADII)]
    tree = cKDTree(pts, boxsize=L)
    for ip in range(NPLACE):
        lev = hierarchy(rng); c = rng.random(2)*L; th = rng.uniform(0, 2*np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        reach = (np.hypot(lev[0][:, 0], lev[0][:, 1]) + lev[0][:, 2]).max()
        near = np.array(tree.query_ball_point(c, reach + max(PROBES) + 0.05), int); dl = pts[near] - c; dl -= L*np.round(dl/L); dl = dl @ R
        U = rng.random(len(near))
        for w, cap in [(w_, c_) for w_ in PROBES for c_ in CAPS]:
            depth = np.zeros(len(pts), int); p_prev = np.ones(len(near)); veff3 = np.nan; K3 = np.nan
            for m, discs in enumerate(lev):
                if w == 0:
                    p_m = ((dl[:, None, 0] - discs[None, :, 0])**2 + (dl[:, None, 1] - discs[None, :, 1])**2 <= discs[None, :, 2]**2).any(1).astype(float)
                    if m == M - 1: K3 = int(p_m[near < nlev[3]].sum())
                else:
                    o, _, vphi = overlap_share(discs, w, dl, 0.02 if m == 0 else 0.01); p_m = phi(o)
                    if m == M - 1: veff3 = vphi
                p_m = np.minimum(cap * p_m, p_prev); p_prev = p_m; depth[near[U < p_m]] = m + 1
            rec = dict(design=ides, w=w, cap=cap, K3=K3, V_eff_innermost=veff3, N_full=nlev[3], full_finds=bool((depth[:nlev[3]] == M).any()))
            for name, (lmax, thr) in STRATEGIES.items():
                meas = np.zeros(len(pts), bool); meas[:nlev[0]] = True
                for l in range(1, lmax + 1):
                    t = thr(l); front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
                    while len(front):
                        cand = np.unique(np.concatenate([nbrs[l][i] for i in front])); new = cand[~meas[cand]]; meas[new] = True
                        front = new[depth[new] >= t]
                rec[name + "|N"] = int(meas.sum()); rec[name + "|finds"] = bool((depth[meas] == M).any()); rec[name + "|outer"] = bool((depth[meas] >= 1).any())
            recs.append(rec)
    print(f"design {ides}: points per level {nlev}", flush=True)
C = pd.DataFrame(recs); V = L*L; rows = []
for (w, cap), g in C.groupby(["w", "cap"]):
    pf = g.full_finds.mean(); v3 = cap * (0.0420 if w == 0 else g.V_eff_innermost.mean())
    rows.append(dict(probe_radius=w, cap=cap, strategy="all of level 3 measured", sites=g.N_full.mean(), P_find=pf, se=np.sqrt(pf*(1-pf)/len(g))))
    for name in STRATEGIES:
        p = g[name + "|finds"].mean(); n = g[name + "|N"].mean()
        rows.append(dict(probe_radius=w, cap=cap, strategy=name, sites=n, sites_sd=g[name + "|N"].std(), P_find=p, se=np.sqrt(p*(1-p)/len(g)), P_outer_found=g[name + "|outer"].mean(),
                         sites_saved_factor=g.N_full.mean()/n, P_relative_to_full=p/pf, V_eff_innermost=v3, P_single_design_equal_budget=min(1.0, n/V*v3), gain_at_equal_budget=p/min(1.0, n/V*v3)))
S = pd.DataFrame(rows); S.to_csv("staged_search_capped_detection.csv", index=False)
pd.set_option("display.width", 250); print(f"{len(C)//(len(PROBES)*len(CAPS))} campaigns per probe and ceiling"); print(S.round(3).to_string(index=False))

# ---------------------------------------------------------------- formula check, point probe, full finest level
K = C[(C.w == 0) & (C.cap == 1.0)].K3.to_numpy(float)
mu, b2 = K.mean(), (K * (K - 1) / 2).mean()
p_mb = mu - 2 * b2 / mu; n_mb = mu / p_mb
chk = []
for cap, g in C[C.w == 0].groupby("cap"):
    sim = g.full_finds.mean()
    chk.append(dict(cap=cap, simulated=sim, se=np.sqrt(sim * (1 - sim) / len(g)), formula=np.mean(1 - (1 - cap) ** K),
                    matched_binomial=1 - (1 - cap * p_mb) ** n_mb, poisson=1 - np.exp(-cap * mu)))
F = pd.DataFrame(chk); F["formula_minus_sim_in_se"] = (F.formula - F.simulated) / F.se
F.to_csv("capped_detection_formula_check.csv", index=False)
print(f"K: mean {mu:.3f}, pair moment {b2:.3f}, matched p {p_mb:.3f}, n {n_mb:.3f}; share K = 0: {(K == 0).mean():.4f}")
print(F.round(4).to_string(index=False))
