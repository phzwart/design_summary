"""Raising the stake only on a miss: stop-on-hit refinement on nested Poisson-disk designs, d = 2.
Part A. One disc of radius r_f; the design is refined level by level and the search stops at the first level
        whose sites hit the disc. Expected sites until the hit for distance ratios 2^(1/4), sqrt(2) and 2 per level,
        averaged over the position of the ladder relative to the disc size, against going straight to the level
        that guarantees a hit. Unit: sites of a design whose minimum distance equals the disc diameter.
Part B. Three-level nested shapes: at each level the search refines at the contact neighbours of the sites of the
        deepest shape found so far, and stops when the innermost shape is hit. A level at which nothing has been
        found is measured in full. Ladders with ratio sqrt(2) and 2 on the same hierarchical design.
Writes stop_on_hit_disc.csv and stop_on_hit_nested.csv.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree, Delaunay
rng = np.random.default_rng(20261225)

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


# ---------------- Part A
LA, NQ = 10.0, 13; RQ = [2.0**(-l/4) for l in range(NQ + 1)]                    # quarter-octave ladder, 1 down to 0.105
rowsA = []
for ides in range(10):
    pts = np.empty((0, 2)); nlev = []
    for r in RQ: pts = pd_add(pts, LA, r, rng); nlev.append(len(pts))
    nlev = np.array(nlev); level_of = np.searchsorted(nlev, np.arange(len(pts)), side="right")      # level at which each site appears
    tree = cKDTree(pts, boxsize=LA); n_pl = 3000
    c = rng.random((n_pl, 2))*LA; rf = 0.125*2.0**rng.random(n_pl)               # disc radius, log-uniform over one octave
    first = np.array([level_of[v].min() if len(v) else NQ + 1 for v in tree.query_ball_point(c, rf)])
    dens = nlev[-1]*RQ[-1]**2                                                     # sites times r^2, about 0.685 times the area
    unit = dens/(2*rf)**2                                                         # sites of a design with r_P equal to the disc diameter
    for name, step in (("ratio 2^(1/4)", 1), ("ratio sqrt(2)", 2), ("ratio 2", 4)):
        for off in range(step):
            lad = np.arange(off, NQ + 1, step)
            stop = lad[np.minimum(np.searchsorted(lad, first), len(lad) - 1)]      # first ladder level at or after the first hit
            ok = first <= lad[-1]
            cert = lad[np.minimum(np.searchsorted(-np.array(RQ)[lad], -rf), len(lad) - 1)]   # first ladder level with r_P <= r_f
            rowsA.append(dict(design=ides, ladder=name, offset=off, found=ok.mean(), sites_stop_on_hit=(nlev[stop]/unit)[ok].mean(),
                              rounds=(np.searchsorted(lad, stop) + 1)[ok].mean(), sites_straight_to_certainty=(nlev[cert]/unit).mean()))
    rowsA.append(dict(design=ides, ladder="oracle: design with r_P equal to r_f", offset=0, found=1.0, sites_stop_on_hit=np.nan, rounds=1, sites_straight_to_certainty=float(np.mean(dens/rf**2/unit))))
A = pd.DataFrame(rowsA); A.to_csv("stop_on_hit_disc.csv", index=False)
SA = A.groupby("ladder").agg(found=("found", "mean"), sites_stop_on_hit=("sites_stop_on_hit", "mean"), se=("sites_stop_on_hit", lambda x: x.std(ddof=1)/np.sqrt(len(x))),
                             rounds=("rounds", "mean"), sites_straight_to_certainty=("sites_straight_to_certainty", "mean")).reset_index()
pd.set_option("display.width", 250); print("Part A, unit = sites of a design with r_P equal to the disc diameter"); print(SA.round(3).to_string(index=False))

# ---------------- Part B
L = 12.0; RB = [2.0**(-l/2) for l in range(7)]; M = len(LEVELS)                 # 1, 0.707, ..., 0.125
LADDERS = {"ratio sqrt(2)": list(range(7)), "ratio 2": [0, 2, 4, 6]}
recs = []
for ides in range(8):
    pts = np.empty((0, 2)); nlev = []
    for r in RB: pts = pd_add(pts, L, r, rng); nlev.append(len(pts))
    nbrs = [periodic_neighbours(pts[:n], L, 3*r) for n, r in zip(nlev, RB)]; tree = cKDTree(pts, boxsize=L)
    for ip in range(250):
        lev = hierarchy(rng); c = rng.random(2)*L; th = rng.uniform(0, 2*np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        reach = (np.hypot(lev[0][:, 0], lev[0][:, 1]) + lev[0][:, 2]).max()
        near = np.array(tree.query_ball_point(c, reach), int); depth = np.zeros(len(pts), int); dl = pts[near] - c; dl -= L*np.round(dl/L); dl = dl @ R
        for m, discs in enumerate(lev):
            ins = ((dl[:, None, 0] - discs[None, :, 0])**2 + (dl[:, None, 1] - discs[None, :, 1])**2 <= discs[None, :, 2]**2).any(1); depth[near[ins]] = m + 1
        rec = dict(design=ides, N_finest=nlev[-1], full_finds=bool((depth == M).any()))
        for name, lad in LADDERS.items():
            meas = np.zeros(len(pts), bool); meas[:nlev[lad[0]]] = True; rounds = 1
            for l in lad[1:]:
                if (depth[meas] == M).any(): break
                t = depth[meas].max(); rounds += 1
                if t == 0: meas[:nlev[l]] = True; continue
                front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= t))[0]
                while len(front):
                    cand = np.unique(np.concatenate([nbrs[l][i] for i in front])); new = cand[~meas[cand]]; meas[new] = True
                    front = new[depth[new] >= t]
            rec[name + "|N"] = int(meas.sum()); rec[name + "|finds"] = bool((depth[meas] == M).any()); rec[name + "|rounds"] = rounds
        recs.append(rec)
    print(f"design {ides}: points per level {nlev}", flush=True)
C = pd.DataFrame(recs); C.to_csv("stop_on_hit_nested_campaigns.csv", index=False); rowsB = []
pf = C.full_finds.mean(); rowsB.append(dict(strategy="all of the finest level measured", sites=C.N_finest.mean(), P_find=pf, rounds=1))
for name in LADDERS:
    p = C[name + "|finds"].mean(); n = C[name + "|N"]
    rowsB.append(dict(strategy="deepest shape found is refined, stop on hit, " + name, sites=n.mean(), sites_sd=n.std(), sites_median=n.median(), P_find=p, se=np.sqrt(p*(1-p)/len(C)),
                      rounds=C[name + "|rounds"].mean(), sites_saved_factor=C.N_finest.mean()/n.mean()))
d = C["ratio 2|N"] - C["ratio sqrt(2)|N"]; print("paired difference in sites, ratio 2 minus ratio sqrt(2):", round(d.mean(), 2), "+/-", round(d.std(ddof=1)/np.sqrt(len(d)), 2))
B = pd.DataFrame(rowsB); B.to_csv("stop_on_hit_nested.csv", index=False); print(f"Part B, {len(C)} campaigns"); print(B.round(3).to_string(index=False))
