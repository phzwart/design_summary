"""Overview figure for the report: a Poisson-disk design with inclusions of three sizes (columns),
for a point probe, a probe of finite width with a graded overlap response, and complex shapes (rows).
Each panel carries the probability that one inclusion of its kind goes undetected (all sites measured, no false
negatives), estimated by simulation on separate designs.
Writes design_overview.png and design_overview_miss_probabilities.csv into the current folder.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "savefig.dpi": 400, "savefig.bbox": "tight",
                     "legend.frameon": False, "axes.titleweight": "regular", "axes.titlelocation": "left"})
rng = np.random.default_rng(20261219)

def pd_maximal(L, rng, nbatch=40, gpd=16):
    bs = int(20*L*L); pts = np.empty((0, 2))
    for b in range(nbatch):
        c = rng.random((bs, 2))*L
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
    Gd = np.stack(np.meshgrid(ax, ax, indexing='ij'), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U-u); dl = np.minimum(dl, L-dl); U = U[(dl**2).sum(1) > 1.0]
    return np.vstack([pts, np.array(add)]) if add else pts

# response through (0.10, 0.25) and (0.50, 0.90), as in the report
a1, a2 = -np.log(0.75), -np.log(0.10); K = np.log(a2/a1)/np.log(5.0); O0 = 0.10/a1**(1/K)
phi = lambda o: -np.expm1(-(np.maximum(o, 0)/O0)**K)

W, H, PAD, WPROBE, HGRID = 6.4, 4.4, 1.6, 0.2, 0.02
sites = pd_maximal(12.0, rng) - np.array([(12 - W)/2, (12 - H)/2])
tree = cKDTree(sites)
gx = np.arange(-PAD, W + PAD, HGRID); gy = np.arange(-PAD, H + PAD, HGRID); GX, GY = np.meshgrid(gx, gy)
kk = np.arange(-WPROBE, WPROBE + HGRID/2, HGRID); KX, KY = np.meshgrid(kk, kk); kern = (KX**2 + KY**2 <= WPROBE**2).astype(float); kern /= kern.sum()

def place(shapes_fn, n, clear, want_hits, tries=4000):
    """n shapes with centres at least `clear` apart; keep the layout whose number of point-probe hits equals want_hits."""
    for _ in range(tries):
        out = []
        for _ in range(400):
            c = np.array([rng.uniform(clear/2 + 0.1, W - clear/2 - 0.1), rng.uniform(clear/2 + 0.1, H - clear/2 - 0.1)])
            if c[0] > W - 2.75 - clear/2 and c[1] < 0.62 + clear/2: continue          # keep the corner of the inset free
            if all(np.hypot(*(c - o[0])) >= clear for o in out): out.append((c, shapes_fn(c)))
            if len(out) == n: break
        if len(out) < n: continue
        hits = sum(any(np.hypot(*(sites - d[:2]).T).min() <= d[2] for d in discs) for _, discs in out)
        if hits == want_hits: return [d for _, d in out]
    raise RuntimeError("no layout found")

def ball(r): return lambda c: [np.array([c[0], c[1], r])]
def walk(m, rho, step):
    def f(c):
        ang = rng.uniform(0, 2*np.pi, m - 1); st = step*np.stack([np.cos(ang), np.sin(ang)], 1)
        p = np.vstack([[0, 0], np.cumsum(st, 0)]); p = p - p.mean(0) + c
        return [np.array([x, y, rho]) for x, y in p]
    return f

SIZES = [("Large: always hit", 1.0), ("Middle: approximate", 0.7), ("Small: exact", 0.3)]
LAYOUT = {  # (generator, number of inclusions, clearance, hits by a point probe)
    (0, 0): (ball(1.0), 2, 2.9, 2), (0, 1): (ball(0.7), 3, 2.0, 2), (0, 2): (ball(0.3), 6, 1.3, 1),
    (1, 0): (ball(1.0), 2, 2.9, 2), (1, 1): (ball(0.7), 3, 2.0, 2), (1, 2): (ball(0.3), 6, 1.3, 1),
    (2, 0): (walk(14, 0.42, 0.42), 2, 3.0, 2), (2, 1): (walk(5, 0.30, 0.38), 3, 2.1, 2), (2, 2): (walk(3, 0.14, 0.16), 6, 1.3, 1)}
ROWS_PLAIN = ["point probe", "finite probe, graded response", "complex shapes, same probe"]
# ---- probability that one inclusion of each kind goes undetected, by simulation on separate designs
def miss_probability(gen, finite, n_shapes, n_place, designs, rs):
    h = 0.01 if not finite else 0.02; prod_all = []
    kk_ = np.arange(-WPROBE, WPROBE + h/2, h); KX_, KY_ = np.meshgrid(kk_, kk_); kern_ = (KX_**2 + KY_**2 <= WPROBE**2).astype(float); kern_ /= kern_.sum()
    for _ in range(n_shapes):
        discs = np.array(gen(np.zeros(2))); reach = (np.hypot(discs[:, 0], discs[:, 1]) + discs[:, 2]).max() + (WPROBE if finite else 0) + 2*h
        ax_ = np.arange(-reach, reach + h/2, h); X_, Y_ = np.meshgrid(ax_, ax_, indexing="ij"); m_ = np.zeros_like(X_, bool)
        for (x, y, r) in discs: m_ |= (X_ - x)**2 + (Y_ - y)**2 <= r*r
        field = phi(fftconvolve(m_.astype(float), kern_, mode="same")) if finite else m_.astype(float)
        for pts_, tree_, L_ in designs:
            c = rs.random((n_place, 2))*L_; th = rs.uniform(0, 2*np.pi, n_place)
            nbr = tree_.query_ball_point(c, reach*np.sqrt(2)); cnt = np.array([len(v) for v in nbr]); row = np.repeat(np.arange(n_place), cnt)
            if cnt.sum() == 0: prod_all.append(np.ones(n_place)); continue
            dl = pts_[np.concatenate([np.asarray(v, int) for v in nbr])] - c[row]; dl -= L_*np.round(dl/L_)
            u = np.cos(th[row])*dl[:, 0] + np.sin(th[row])*dl[:, 1]; v = -np.sin(th[row])*dl[:, 0] + np.cos(th[row])*dl[:, 1]
            wv = map_coordinates(field, [(u + reach)/h, (v + reach)/h], order=1 if finite else 0, mode="constant", cval=0.0)
            logq = np.zeros(n_place); np.add.at(logq, row, np.log1p(-np.clip(wv, 0, 1 - 1e-12))); prod_all.append(np.exp(logq))
    pr = np.concatenate(prod_all); return pr.mean(), pr.std(ddof=1)/np.sqrt(len(pr))
layout_state = rng.bit_generator.state   # the miss-probability runs must leave the layout unchanged
rs = np.random.default_rng(20261220); DES = []
for _ in range(10):
    p_ = pd_maximal(30.0, rs); DES.append((p_, cKDTree(p_, boxsize=30.0), 30.0))
MISS_P = {}
for (i_, j_), (gen_, _, _, _) in LAYOUT.items():
    MISS_P[(i_, j_)] = miss_probability(gen_, i_ > 0, 1 if i_ < 2 else 150, 20000 if i_ < 2 else 150, DES, rs)
import csv
with open("design_overview_miss_probabilities.csv", "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["row", "column", "P_miss", "se"])
    for (i_, j_), (m_, se_) in MISS_P.items(): wr.writerow([ROWS_PLAIN[i_], SIZES[j_][0], f"{m_:.5f}", f"{se_:.5f}"]); print(ROWS_PLAIN[i_], "|", SIZES[j_][0], f"| P_miss = {m_:.4f} ({se_:.4f})")
rng.bit_generator.state = layout_state
def fmt(m): return "P(miss) < 0.001" if m < 0.001 else f"P(miss) = {m:.2f}" if m >= 0.095 else f"P(miss) = {m:.3f}"
INK, MISS, HIT = "#222222", "#B8B8B8", "#3B6FB6"
cmap = LinearSegmentedColormap.from_list("resp", ["#FFF3E0", "#F4A259", "#B5400B"])

fig, axes = plt.subplots(3, 3, figsize=(5.2, 3.95), gridspec_kw=dict(wspace=0.05, hspace=0.05, left=0.10, right=0.99, top=0.95, bottom=0.15))
ROWS = ["Point probe", "Finite probe,\ngraded response", "Complex shapes,\nsame probe"]
im = None
for i in range(3):
    for j in range(3):
        ax = axes[i, j]; gen, n, clear, want = LAYOUT[(i, j)]
        if i == 1: shapes = keep[j]                      # row 2 reuses the inclusions of row 1
        else: shapes = place(gen, n, clear, want)
        if i == 0: keep = keep + [shapes] if j else [shapes]
        mask = np.zeros_like(GX, bool)
        for discs in shapes:
            for (x, y, r) in discs: mask |= (GX - x)**2 + (GY - y)**2 <= r*r
        if i == 0:
            for discs in shapes:
                hit = any(np.hypot(*(sites - d[:2]).T).min() <= d[2] for d in discs)
                for (x, y, r) in discs: ax.add_patch(Circle((x, y), r, fc=HIT if hit else MISS, ec="none", alpha=0.45 if hit else 0.55, zorder=1))
            inside = mask[np.clip(((sites[:, 1] + PAD)/HGRID).round().astype(int), 0, len(gy) - 1), np.clip(((sites[:, 0] + PAD)/HGRID).round().astype(int), 0, len(gx) - 1)]
            ax.scatter(*sites[~inside].T, s=5, c=INK, lw=0, zorder=3)
            ax.scatter(*sites[inside].T, s=22, c=HIT, ec=INK, lw=0.6, zorder=4)
        else:
            wfield = phi(fftconvolve(mask.astype(float), kern, mode="same"))
            im = ax.imshow(np.ma.masked_less(wfield, 0.004), extent=(gx[0] - HGRID/2, gx[-1] + HGRID/2, gy[0] - HGRID/2, gy[-1] + HGRID/2),
                           origin="lower", cmap=cmap, vmin=0, vmax=1, zorder=1, interpolation="bilinear")
            ax.contour(GX, GY, mask.astype(float), levels=[0.5], colors=INK, linewidths=0.7, zorder=2)
            wi = wfield[np.clip(((sites[:, 1] + PAD)/HGRID).round().astype(int), 0, len(gy) - 1), np.clip(((sites[:, 0] + PAD)/HGRID).round().astype(int), 0, len(gx) - 1)]
            for (x, y), w_ in zip(sites, wi):
                ax.add_patch(Circle((x, y), WPROBE, fc="none", ec=INK if w_ > 0.004 else "#9A9A9A", lw=0.9 if w_ > 0.004 else 0.4, zorder=3))
            ax.scatter(*sites.T, s=3, c=INK, lw=0, zorder=4)
        ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(True); s.set_linewidth(0.5); s.set_color("#888888")
        ax.text(0.985, 0.03, fmt(MISS_P[(i, j)][0]), transform=ax.transAxes, ha="right", va="bottom", fontsize=7, zorder=8, bbox=dict(fc="white", ec="#888888", lw=0.4, pad=1.6, alpha=0.92))
        if i == 0: ax.set_title(SIZES[j][0], fontsize=9, loc="left")
        if j == 0: ax.set_ylabel(ROWS[i], fontsize=9)
# scale bar: the minimum site distance
ax = axes[0, 0]; ax.plot([0.25, 1.25], [0.28, 0.28], color=INK, lw=1.5, solid_capstyle="butt", zorder=6)
ax.text(1.38, 0.28, "r$_P$", va="center", ha="left", fontsize=8, zorder=6, bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
# keys
h1 = plt.Line2D([], [], marker="o", ls="", ms=5.5, mfc=HIT, mec=INK, mew=0.6, label="site inside inclusion")
h2 = plt.Line2D([], [], marker="s", ls="", ms=7, mfc=HIT, mec="none", alpha=0.45, label="inclusion hit")
h3 = plt.Line2D([], [], marker="s", ls="", ms=7, mfc=MISS, mec="none", alpha=0.55, label="inclusion missed")
h4 = plt.Line2D([], [], marker="o", ls="", ms=7, mfc="none", mec=INK, mew=0.9, label="probe overlapping inclusion")
fig.legend(handles=[h1, h2, h3, h4], loc="lower left", bbox_to_anchor=(0.06, 0.012), ncol=2, fontsize=8, handletextpad=0.4, columnspacing=0.8, borderaxespad=0)
cax = fig.add_axes([0.74, 0.04, 0.22, 0.02]); cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_ticks([0, 0.5, 1]); cb.outline.set_linewidth(0.4)
cb.ax.tick_params(labelsize=7, length=2); cb.set_label("detection probability,\nprobe centred here", fontsize=8, labelpad=5)
cb.ax.xaxis.set_label_position("top")

# Methods:
# 1. One maximal Poisson-disk design (minimum site distance r_P) is generated by dart throwing with gap filling; a 6.4 by 4.4 r_P window is shown in all panels.
# 2. Columns hold inclusions of radius 1.0, 0.7 and 0.3 r_P; positions are drawn at random and a layout is kept that shows both hits and misses where both occur.
# 3. Top row: a point probe; an inclusion is hit when a site lies inside it.
# 4. Middle row: the same inclusions under a disc probe of radius 0.2 r_P; shading gives the detection probability of a probe centred at each position, from the overlapped share of the probe through the response fixed by 25 % at 10 % overlap and 90 % at 50 %.
# 5. Bottom row: unions of equal discs on random-walk centres, under the same probe and response.
# 6. The number in each panel is the probability that one inclusion of that kind is missed, from 200 000 random placements on ten further designs (1 500 on each of 150 shapes in the bottom row), with all sites measured and no false negatives.
fig.savefig("design_overview.png")
