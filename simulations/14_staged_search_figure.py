"""Figure of one staged search: a three-level nested shape on a hierarchical Poisson-disk design, point probe.
Each panel shows one grid level: the sites measured at that level, the sites of that level left unmeasured,
and the sites measured earlier. Rule: each shape is refined one level finer than its index.
Writes staged_search_example.png into the current folder.
"""
import numpy as np, pandas as pd
from collections import defaultdict
from scipy.spatial import cKDTree, Delaunay
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
rng = np.random.default_rng(20261224)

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


plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "legend.fontsize": 8, "savefig.dpi": 400, "savefig.bbox": "tight", "legend.frameon": False, "axes.titlelocation": "left"})
thr = lambda l: max(1, l - 1); M = len(LEVELS)
pts = np.empty((0, 2)); nlev = []
for r in RADII: pts = pd_add(pts, L, r, rng); nlev.append(len(pts))
nbrs = [periodic_neighbours(pts[:n], L, 3*r) for n, r in zip(nlev, RADII)]
while True:                                              # a campaign that reaches the innermost shape, away from the box edge
    lev = hierarchy(rng); c = np.array([L/2, L/2]) + rng.uniform(-1, 1, 2); th = rng.uniform(0, 2*np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    world = [np.column_stack([d[:, :2] @ R.T + c, d[:, 2]]) for d in lev]; depth = np.zeros(len(pts), int)
    for m, discs in enumerate(world):
        depth[((pts[:, None, 0] - discs[None, :, 0])**2 + (pts[:, None, 1] - discs[None, :, 1])**2 <= discs[None, :, 2]**2).any(1)] = m + 1
    meas_at = np.full(len(pts), -1); meas_at[:nlev[0]] = 0
    for l in range(1, 4):
        front = np.nonzero((meas_at[:nlev[l]] >= 0) & (depth[:nlev[l]] >= thr(l)))[0]
        while len(front):
            cand = np.unique(np.concatenate([nbrs[l][i] for i in front])); new = cand[meas_at[cand] < 0]; meas_at[new] = l
            front = new[depth[new] >= thr(l)]
    ext = np.abs(world[0][:, :2] - c).max() + world[0][0, 2]
    if (depth[meas_at >= 0] == M).any() and ext < 2.3: break
HALF = 2.6; INK, OLD, SKIP, NEW = "#222222", "#8C8C8C", "#D0D0D0", "#C8501E"; SHAPE = ["#DCE6F2", "#A9C1DE", "#3B6FB6"]
fig, axes = plt.subplots(2, 2, figsize=(6.5, 6.5), gridspec_kw=dict(wspace=0.04, hspace=0.14, left=0.01, right=0.99, top=0.95, bottom=0.07))
RULE = ["all sites of the coarsest level", "neighbours of hits in the outer shape", "neighbours of hits in the outer shape", "neighbours of hits in the middle shape"]
for l, ax in enumerate(axes.ravel()):
    for m, discs in enumerate(world):
        for (x, y, r) in discs: ax.add_patch(Circle((x, y), r, fc=SHAPE[m], ec="none", zorder=1 + m))
    lvl = np.arange(len(pts)) < nlev[l]; sz = [16, 11, 7, 4][l]
    k = lvl & (meas_at < 0); ax.scatter(*pts[k].T, s=sz*0.55, c=SKIP, lw=0, zorder=5)
    k = (meas_at >= 0) & (meas_at < l); ax.scatter(*pts[k].T, s=sz, c=OLD, lw=0, zorder=6)
    k = meas_at == l; ax.scatter(*pts[k].T, s=sz*1.5, c=NEW, ec=INK, lw=0.3, zorder=7)
    ax.set_xlim(c[0] - HALF, c[0] + HALF); ax.set_ylim(c[1] - HALF, c[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(0.5); s.set_color("#888888")
    n_new = int((meas_at == l).sum()); n_tot = int(((meas_at >= 0) & (meas_at <= l)).sum())
    ax.set_title(f"Level {l}: {RULE[l]}", fontsize=9)
    ax.text(0.985, 0.02, f"{n_new} new, {n_tot} of {nlev[l]} measured", transform=ax.transAxes, ha="right", va="bottom", fontsize=7, zorder=9, bbox=dict(fc="white", ec="#888888", lw=0.4, pad=1.6, alpha=0.92))
ax = axes[0, 0]; ax.plot([c[0] - HALF + 0.2, c[0] - HALF + 1.2], [c[1] - HALF + 0.22]*2, color=INK, lw=1.5, solid_capstyle="butt", zorder=9)
ax.text(c[0] - HALF + 1.3, c[1] - HALF + 0.22, "coarsest r$_P$", va="center", fontsize=8, zorder=9, bbox=dict(fc="white", ec="none", pad=0.6, alpha=1.0))
mk = lambda **k: plt.Line2D([], [], ls="", **k)
h = [mk(marker="o", ms=5, mfc=NEW, mec=INK, mew=0.3, label="measured at this level"), mk(marker="s", ms=7, mfc=SHAPE[0], mec="none", label="outer shape"),
     mk(marker="o", ms=4, mfc=OLD, mec="none", label="measured earlier"), mk(marker="s", ms=7, mfc=SHAPE[1], mec="none", label="middle shape"),
     mk(marker="o", ms=3.5, mfc=SKIP, mec="none", label="site of this level, left unmeasured"), mk(marker="s", ms=7, mfc=SHAPE[2], mec="none", label="innermost shape")]
fig.legend(handles=h, loc="lower center", ncol=3, fontsize=8, handletextpad=0.3, columnspacing=1.4, bbox_to_anchor=(0.5, 0.0))
# Sites of each level in this campaign: measured, hits (inside the shape that triggers refinement) and rim (measured, no hit).
import csv
with open("staged_search_example_counts.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["level", "sites_in_level", "measured", "hits", "rim", "rim_share"])
    for l in range(4):
        m = meas_at == l; t = thr(l) if l else 1; hits = int((m & (depth >= t)).sum()); n = int(m.sum())
        w.writerow([l, nlev[l] - (nlev[l - 1] if l else 0), n, hits, n - hits, round((n - hits) / n, 4)])
print("sites measured per level:", [int((meas_at == l).sum()) for l in range(4)], "of", nlev, "| whole domain; innermost found:", bool((depth[meas_at >= 0] == M).any()))

# Methods:
# 1. One hierarchical Poisson-disk design is generated on a periodic box of side 12, with minimum distances 1, 1/2, 1/4 and 1/8.
# 2. One three-level nested shape (unions of 14, 8 and 5 discs of radius 0.42, 0.18 and 0.07) is placed near the centre; a campaign that reaches the innermost shape is shown.
# 3. All sites of level 0 are measured; at each finer level the Delaunay neighbours of the hits are measured, repeated until no new hit appears.
# 4. A hit is a measured site inside the outer shape at levels 1 and 2, and inside the middle shape at level 3.
# 5. Each panel shows a window of 5.2 by 5.2 around the shape; counts in the panels refer to the whole domain.
fig.savefig("staged_search_example.png")
