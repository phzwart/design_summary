"""Hit probability against area for a series of shapes from disc to spaghetti: matched-binomial prediction against
direct simulation on maximal Poisson-disk designs (minimum distance r_P = 1).

Families, each over areas a = 0.1 to 16 (units of r_P squared):
  disc; ellipses of aspect ratio 4, 16 and 64; and tubes of width 0.2 (union of discs of radius 0.1 every 0.1 along a
  centre line) bent as a C (circular arc of 270 degrees), as an S (two opposite half circles) and as spaghetti (a
  persistent random walk, turning angle drawn from a normal of 0.35 rad).
Each placement draws a uniform position and orientation (and a fresh walk for spaghetti); a hit is a design site
inside the shape. 4000 placements per family and area, on each of three designs of a periodic 60 by 60 box.

Prediction (Section 3.1.2): P = 1 - (1 - mu (1 - G))^(1/(1 - G)), mu = lam a, G the mean of the design pair
correlation g(|u - v|) over pairs of points u, v uniform in the shape; g measured on the same designs. G is averaged
over 200 sampled walks for spaghetti.

Detection limit against shape: setting the matched binomial equal to a target P gives the mean number of sites a shape
needs, in closed form,
      mu_P(G) = (1 - (1 - P)^(1 - G)) / (1 - G),
which rises monotonically with G from mu_P = P at G = 0 (at most one site fits: the hard-core limit) to
mu_P = -ln(1 - P) as G -> 1 (the Poisson limit). The detection limit therefore moves to larger area as a shape
stretches or bends, and is bounded on both sides. The simulated counterpart is the mu at which each family's simulated
hit probability reaches P (log-linear interpolation), plotted against that family's G at the same mu.

Writes shape_series_hit_curves.csv, shape_series_detection_limits.csv and shape_series_hit_curves.png in the current
directory.

Usage: python simulations/36_shape_series_hit_curves.py
"""
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse
from scipy.spatial import cKDTree

rng = np.random.default_rng(20261212)
L = 60.0; NDES = 3; M = 4000; TUBE = 0.1; STEP = 0.1; TURN = 0.35


def pd_maximal(L, rng, nbatch=200, bs=20000, gpd=16):
    pts = np.empty((0, 2))
    for b in range(nbatch):
        c = rng.random((bs, 2)) * L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=1.0); c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(1.0, output_type="ndarray"); nb = defaultdict(list)
            for i, j in pairs: nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]): acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c])
    m = int(np.ceil(L * gpd)); ax = (np.arange(m) + 0.5) * L / m
    Gd = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=1.0)
    U = Gd[np.isinf(dist)]; add = []
    while len(U):
        u = U[rng.integers(len(U))]; add.append(u)
        dl = np.abs(U - u); dl = np.minimum(dl, L - dl); U = U[(dl ** 2).sum(1) > 1.0]
    return np.vstack([pts, np.array(add)]) if add else pts


designs = [pd_maximal(L, rng) for _ in range(NDES)]; trees = [cKDTree(p, boxsize=L) for p in designs]
lam = np.mean([len(p) for p in designs]) / L ** 2
edges = np.arange(0, 25.0001, 0.02); cnt = np.zeros(len(edges) - 1)
for p in designs:
    pr = cKDTree(p, boxsize=L).query_pairs(25.0, output_type="ndarray"); dl = np.abs(p[pr[:, 0]] - p[pr[:, 1]])
    dl = np.minimum(dl, L - dl)
    cnt += 2 * np.histogram(np.sqrt((dl ** 2).sum(1)), edges)[0] / (len(p) * (len(p) / L ** 2) * np.pi * (edges[1:] ** 2 - edges[:-1] ** 2))
mid = (edges[1:] + edges[:-1]) / 2; gr = cnt / NDES
gfun = lambda h: np.where(h < 25, np.interp(h, mid, gr), 1.0)
print(f"site density lam = {lam:.4f} per r_P^2", flush=True)


def walk(area):
    """Centres of a tube of radius TUBE whose area is close to `area` (union of discs every STEP)."""
    n = max(2, int(round((area - np.pi * TUBE ** 2) / (2 * TUBE * STEP))) + 1)
    ang = np.cumsum(rng.normal(0, TURN, n - 1)) + rng.random() * 2 * np.pi
    c = np.vstack([[0, 0], np.cumsum(STEP * np.stack([np.cos(ang), np.sin(ang)], 1), 0)])
    return c - c.mean(0)


def arc_line(area, kind):
    """Centre line of a C (270 degree arc) or S (two opposite half circles) whose tube has about `area`."""
    n = max(2, int(round((area - np.pi * TUBE ** 2) / (2 * TUBE * STEP))) + 1); length = (n - 1) * STEP
    if kind == "C":
        R = length / (1.5 * np.pi); t = np.linspace(0, 1.5 * np.pi, n); c = R * np.stack([np.cos(t), np.sin(t)], 1)
    else:
        R = length / (2 * np.pi); h = n // 2; t1 = np.linspace(np.pi, 0, h); t2 = np.linspace(np.pi, 2 * np.pi, n - h)
        c = np.vstack([R * np.stack([np.cos(t1) + 1, np.sin(t1)], 1), R * np.stack([np.cos(t2) + 3, np.sin(t2)], 1)])
    return c - c.mean(0)


def inside(fam, par, xy):
    if fam in ("spaghetti", "C", "S"):
        return cKDTree(par).query(xy, k=1, distance_upper_bound=TUBE)[0] <= TUBE
    A, B = par
    return (xy[:, 0] / A) ** 2 + (xy[:, 1] / B) ** 2 <= 1.0


def make(fam, k, area):
    if fam == "spaghetti":
        c = walk(area); return c, np.sqrt((c ** 2).sum(1)).max() + TUBE
    if fam in ("C", "S"):
        c = arc_line(area, fam); return c, np.sqrt((c ** 2).sum(1)).max() + TUBE
    A, B = np.sqrt(area * k / np.pi), np.sqrt(area / (np.pi * k)); return (A, B), A


def area_and_G(fam, par, R, npts=20000, npairs=6000):
    u = (rng.random((npts, 2)) * 2 - 1) * R; ins = inside(fam, par, u); a = ins.mean() * (2 * R) ** 2; v = u[ins]
    i, j = rng.integers(len(v), size=(2, npairs)); return a, gfun(np.sqrt(((v[i] - v[j]) ** 2).sum(1))).mean()


def binom(mu, G):
    G = min(G, 0.999999); return 1 - max(1 - mu * (1 - G), 0) ** (1 / (1 - G))


FAMS = [("disc", 1), ("ellipse", 4), ("ellipse", 16), ("ellipse", 64), ("C", None), ("S", None), ("spaghetti", None)]
NAME = lambda fam, k: "disc" if fam == "disc" else (f"ellipse 1:{k}" if fam == "ellipse" else (f"{fam}-curve" if fam in ("C", "S") else "spaghetti"))
AREAS = np.geomspace(0.1, 16, 12)
rows = []
for fam, k in FAMS:
    name = NAME(fam, k)
    for area in AREAS:
        # prediction (shape descriptors from sampled shapes)
        nsh = 200 if fam == "spaghetti" else 1; A_, G_ = [], []
        for _ in range(nsh):
            par, R = make("ellipse" if fam == "disc" else fam, k or 1, area); a, G = area_and_G("ellipse" if fam == "disc" else fam, par, R)
            A_.append(a); G_.append(G)
        A_, G_ = np.array(A_), np.array(G_)
        pred = np.mean([binom(lam * a, g) for a, g in zip(A_, G_)])
        # direct simulation
        hits = 0; tot = 0
        for p, tr in zip(designs, trees):
            for _ in range(M):
                par, R = make("ellipse" if fam == "disc" else fam, k or 1, area)
                ctr = rng.random(2) * L; th = rng.random() * 2 * np.pi
                idx = tr.query_ball_point(ctr, R + 1e-9)
                if idx:
                    d = p[idx] - ctr; d -= L * np.round(d / L)
                    rot = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]]); hits += inside("ellipse" if fam == "disc" else fam, par, d @ rot.T).any()
                tot += 1
        rows.append(dict(family=name, area=A_.mean(), lam_a=lam * A_.mean(), G=G_.mean(), predicted=pred,
                         area_only=min(1, lam * A_.mean()), simulated=hits / tot, se=np.sqrt(hits / tot * (1 - hits / tot) / tot)))
        print(name, f"a={A_.mean():.2f} G={G_.mean():.3f} pred={pred:.3f} sim={hits / tot:.3f}", flush=True)
R = pd.DataFrame(rows); R.to_csv("shape_series_hit_curves.csv", index=False)
R["z"] = (R.simulated - R.predicted) / np.sqrt(np.maximum(R.predicted * (1 - R.predicted), 1e-12) / (NDES * M))
print("largest |predicted - simulated|:", round((R.predicted - R.simulated).abs().max(), 3),
      "; largest |z|:", round(R.z.abs().max(), 1))

# Methods:
# 1. Three maximal Poisson-disk designs (minimum distance 1) on a periodic 60 x 60 box; pair correlation g from them.
# 2. Shapes of given area: disc, ellipses 1:4, 1:16, 1:64, and tubes of width 0.2 bent as C, S and random walk.
# 3. Simulated: share of 12,000 random placements (position, orientation) holding at least one site.
# 4. Predicted: matched binomial with mu = lam a and G = mean g over pairs of points in the shape; the left panel
#    left panel: mu needed for P = 0.5, 0.9, 0.99 against G, closed form, with the simulated crossing of each family.
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300,
                     "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False})
cols = ["#1b1b1b", "#4c78a8", "#72b7b2", "#54a24b", "#b279a2", "#f58518", "#e45756"]
fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[0.55, 3], hspace=0.12, wspace=0.28)
ai = fig.add_subplot(gs[0, :]); am = fig.add_subplot(gs[1, 0]); ax = fig.add_subplot(gs[1, 1])
W = 2.0; S = 0.13
ai.set_xlim(0, W * len(FAMS)); ai.set_ylim(-0.45, 0.45); ai.set_aspect("equal"); ai.axis("off")
for i, ((fam, k), col) in enumerate(zip(FAMS, cols)):
    x0 = W * (i + 0.5)
    if fam in ("spaghetti", "C", "S"):
        c = (walk(2.0) if fam == "spaghetti" else arc_line(2.0, fam)) * S
        ai.plot(c[:, 0] + x0, c[:, 1], color=col, lw=1.0, solid_capstyle="round")
    else:
        A, B = np.sqrt(2.0 * k / np.pi), np.sqrt(2.0 / (np.pi * k))
        ai.add_patch(Ellipse((x0, 0), 2 * A * S, 2 * B * S, color=col, lw=0))
    ai.text(x0, -0.42, NAME(fam, k), ha="center", va="top", fontsize=7)
ai.set_title("Equal area (2 r_P²), from disc to spaghetti", pad=2)
# detection limit against G
Gx = np.linspace(0, 0.995, 300); LIM = []
for P, ls in ((0.5, ":"), (0.9, "--"), (0.99, "-")):
    am.plot(Gx, (1 - (1 - P) ** (1 - Gx)) / (1 - Gx), ls, color="#333333", lw=1, label=f"P = {P}")
    am.axhline(-np.log(1 - P), color="#bbbbbb", lw=0.6, ls=ls); am.axhline(P, color="#bbbbbb", lw=0.6, ls=ls)
    for (fam, k), col in zip(FAMS, cols):
        g = R[R.family == NAME(fam, k)].sort_values("lam_a"); y = g.simulated.values
        j = np.nonzero((y[:-1] < P) & (y[1:] >= P))[0]
        if len(j):
            j = j[0]; t = (P - y[j]) / (y[j + 1] - y[j])
            mu = np.exp(np.log(g.lam_a.values[j]) + t * (np.log(g.lam_a.values[j + 1]) - np.log(g.lam_a.values[j])))
            Gm = g.G.values[j] + t * (g.G.values[j + 1] - g.G.values[j])
            am.scatter(Gm, mu, s=22, c=col, edgecolors="white", linewidths=0.5, zorder=3)
            LIM.append(dict(P=P, family=NAME(fam, k), mu_sim=mu, G=Gm, mu_pred=(1 - (1 - P) ** (1 - Gm)) / (1 - Gm)))
am.set_yscale("log"); am.set_xlim(0, 1); am.set_ylim(0.4, 6)
am.set_yticks([0.5, 1, 2, 4]); am.set_yticklabels(["0.5", "1", "2", "4"]); am.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
am.text(0.99, 4.62, "Poisson limit, −ln(1−P)", ha="right", va="bottom", fontsize=7, color="#777777")
am.text(0.01, 1.03, "hard core, P = 0.99", ha="left", va="bottom", fontsize=7, color="#777777")
am.set_xlabel("pair term G (0 compact, → 1 long or bent)"); am.set_ylabel("sites needed, μ = λa")
am.set_title("Detection limit rises with G")
am.legend(loc="upper left", fontsize=7, title="lines: prediction; dots: simulation", title_fontsize=7)
pd.DataFrame(LIM).to_csv("shape_series_detection_limits.csv", index=False)
L_ = pd.DataFrame(LIM); print("detection limit, largest |mu_sim/mu_pred - 1|:", round((L_.mu_sim / L_.mu_pred - 1).abs().max(), 3))
for (fam, k), col in zip(FAMS, cols):
    g = R[R.family == NAME(fam, k)]
    ax.plot(g.lam_a, g.predicted, "-", color=col, lw=1.2, label=NAME(fam, k))
    ax.plot(g.lam_a, g.simulated, "o", color=col, ms=3.2, mfc="white", mew=0.9)
ax.plot(R[R.family == "disc"].lam_a, R[R.family == "disc"].area_only, ":", color="#888888", lw=1, label="area only")
ax.set_xscale("log"); ax.set_ylim(0, 1.03); ax.set_xlim(0.05, 12)
ax.set_xlabel("mean sites in the shape, μ = λa"); ax.set_ylabel("hit probability")
ax.set_title("Lines: prediction; circles: simulation")
ax.legend(loc="lower right", fontsize=7, handlelength=1.4)
fig.savefig("shape_series_hit_curves.png"); plt.close(fig)
