"""Staged search for nested shapes on a hierarchical Poisson-disk design, d = 2.
Design levels D_0 in D_1 in D_2 in D_3 have minimum distances 1, 1/2, 1/4, 1/8 (units of the coarsest r_P).
All of D_0 is measured. At grid level l >= 1 the sites interrogated are the unmeasured points of D_l that are
contact (Delaunay) neighbours in D_l of a hit, repeated within the level until no new hit appears.
A hit at grid level l is a measured site of depth >= t(l), the depth being the deepest shape that contains the site.
Strategies differ in t(l). Compared with measuring all of the finest level, and with one design of equal budget.
Writes staged_nested_search.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree, Delaunay
rng = np.random.default_rng(20261222)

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

# strategies: finest grid level used, and the depth a site needs at grid level l to trigger refinement
STRATEGIES = {"matched: level l refines inside shape l": (2, lambda l: l),
              "one level of slack": (3, lambda l: max(1, l - 1)),
              "refine all of the outer shape": (2, lambda l: 1),
              "refine all of the outer shape, finer": (3, lambda l: 1)}
NDES, NPLACE, M = 8, 250, len(LEVELS)
recs = []; areas = []
for ides in range(NDES):
    pts = np.empty((0, 2)); nlev = []
    for r in RADII: pts = pd_add(pts, L, r, rng); nlev.append(len(pts))          # points are stored in order of level
    nbrs = [periodic_neighbours(pts[:n], L, 3*r) for n, r in zip(nlev, RADII)]
    tree = cKDTree(pts, boxsize=L)
    for ip in range(NPLACE):
        lev = hierarchy(rng); c = rng.random(2)*L; th = rng.uniform(0, 2*np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        reach = (np.hypot(lev[0][:, 0], lev[0][:, 1]) + lev[0][:, 2]).max()
        near = np.array(tree.query_ball_point(c, reach), int); depth = np.zeros(len(pts), int)
        dl = pts[near] - c; dl -= L*np.round(dl/L); dl = dl @ R                    # site positions in the frame of the shape
        for m, discs in enumerate(lev):
            ins = ((dl[:, None, 0] - discs[None, :, 0])**2 + (dl[:, None, 1] - discs[None, :, 1])**2 <= discs[None, :, 2]**2).any(1)
            depth[near[ins]] = m + 1
        rec = dict(design=ides, **{f"full_D{l}_finds": bool((depth[:nlev[l]] == M).any()) for l in range(len(RADII))}, **{f"N_D{l}": nlev[l] for l in range(len(RADII))})
        for name, (lmax, thr) in STRATEGIES.items():
            meas = np.zeros(len(pts), bool); meas[:nlev[0]] = True
            for l in range(1, lmax + 1):
                t = thr(l); front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
                while len(front):
                    cand = np.unique(np.concatenate([nbrs[l][i] for i in front])); new = cand[~meas[cand]]; meas[new] = True
                    front = new[depth[new] >= t]
            rec[name + "|N"] = int(meas.sum()); rec[name + "|finds"] = bool((depth[meas] == M).any()); rec[name + "|finds_level2"] = bool((depth[meas] >= 2).any())
        recs.append(rec)
    print(f"design {ides}: points per level {nlev}", flush=True)
C = pd.DataFrame(recs); V = L*L
# area of the innermost shape, by Monte Carlo over hierarchies
a3 = []
for _ in range(300):
    d = hierarchy(rng)[-1]; lo = d[:, :2].min(0) - d[0, 2]; hi = d[:, :2].max(0) + d[0, 2]; u = lo + rng.random((20000, 2))*(hi - lo)
    a3.append((((u[:, None, 0] - d[None, :, 0])**2 + (u[:, None, 1] - d[None, :, 1])**2 <= d[None, :, 2]**2).any(1)).mean()*np.prod(hi - lo))
A3 = float(np.mean(a3))
rows = []
for l in (2, 3):
    p = C[f"full_D{l}_finds"].mean(); rows.append(dict(strategy=f"all of level {l} measured", finest_level=l, sites=C[f"N_D{l}"].mean(), P_find=p, se=np.sqrt(p*(1-p)/len(C))))
for name, (lmax, _) in STRATEGIES.items():
    p = C[name + "|finds"].mean(); n = C[name + "|N"].mean(); pf = C[f"full_D{lmax}_finds"].mean()
    rows.append(dict(strategy=name, finest_level=lmax, sites=n, sites_sd=C[name + "|N"].std(), P_find=p, se=np.sqrt(p*(1-p)/len(C)),
                     P_find_level2=C[name + "|finds_level2"].mean(), sites_saved_factor=C[f"N_D{lmax}"].mean()/n, P_relative_to_full=p/pf,
                     P_single_design_equal_budget=min(1.0, n/V*A3), gain_at_equal_budget=p/min(1.0, n/V*A3)))
S = pd.DataFrame(rows); S.to_csv("staged_nested_search.csv", index=False)
pd.set_option("display.width", 250); print(f"domain {V:.0f} r_P^2, innermost area {A3:.4f}, {len(C)} campaigns"); print(S.round(3).to_string(index=False))
