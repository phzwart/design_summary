"""Search for small discs inside a large disc that has been found: number found against sites spent, d = 2.

A large disc of radius 1 holds m disjoint small discs of radius r at random positions. The inside of the large disc
is refined on a nested Poisson-disk ladder, every site of a level measured, the earlier sites kept. Three ladders
are compared, with minimum-distance ratios of 2, sqrt(2) and 2^(1/4) between levels, each running from a minimum
distance of 1 down to 1/32. For every level the number of small discs hit is recorded, which gives the distribution
of the number found (none, at least one, at least two, ...) against the sites spent inside the large disc.

A campaign that stops at the first level with at least k discs found spends the sites of that level; the mean and
quantiles of that count are recorded for k = 1, 2, 3 and each ladder. The number found is compared with a binomial
count with m trials and the single-disc hit probability at the level's minimum distance (script 01).

Sweep: m = 1, 2, 4, 8, 16, 32 and r = 0.02, 0.04, 0.08.

Writes small_discs_levels.csv (per ladder, m, r, level), small_discs_pmf.csv (distribution of the number found),
small_discs_stopping.csv (sites to the first level with at least k found) and small_discs_in_large_disc.png.

Usage: python simulations/23_small_discs_in_large_disc.py [results_dir]
"""
import pathlib
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import binom

RES = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / "results"
rng = np.random.default_rng(20261211)
L, RBIG = 3.0, 1.0
CEN = np.array([L / 2, L / 2])
MS, RS = [1, 2, 4, 8, 16, 32], [0.02, 0.04, 0.08]
LADDERS = {"ratio 2": 1, "ratio sqrt(2)": 2, "ratio 2^(1/4)": 4}      # levels per halving of the minimum distance
HALVINGS = 5
NDES, NPLACE = 20, 200
KS = [1, 2, 3]


def pd_add(pts, L, r, rng, nbatch=25, gpd=16):
    """Add sites to pts until the set is a maximal Poisson-disk design at minimum distance r (periodic box)."""
    n = L / r
    bs = int(20 * n * n)
    for b in range(nbatch):
        c = rng.random((bs, 2)) * L
        if len(pts):
            dist, _ = cKDTree(pts, boxsize=L).query(c, k=1, distance_upper_bound=r)
            c = c[np.isinf(dist)]
        if len(c) > 1:
            pairs = cKDTree(c, boxsize=L).query_pairs(r, output_type="ndarray")
            nb = defaultdict(list)
            for i, j in pairs:
                nb[max(i, j)].append(min(i, j))
            acc = np.ones(len(c), bool)
            for j in sorted(nb):
                if any(acc[i] for i in nb[j]):
                    acc[j] = False
            c = c[acc]
        pts = np.vstack([pts, c]) if len(pts) else c
        if len(c) == 0 and b > 3:
            break
    m = int(np.ceil(n * gpd))
    ax = (np.arange(m) + 0.5) * L / m
    Gd = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
    dist, _ = cKDTree(pts, boxsize=L).query(Gd, k=1, distance_upper_bound=r)
    U = Gd[np.isinf(dist)]
    add = []
    while len(U):
        u = U[rng.integers(len(U))]
        add.append(u)
        dl = np.abs(U - u)
        dl = np.minimum(dl, L - dl)
        U = U[(dl ** 2).sum(1) > r * r]
    return np.vstack([pts, np.array(add)]) if add else pts


def small_discs(m, r):
    out = np.empty((0, 2))
    while len(out) < m:
        rad = (RBIG - r) * np.sqrt(rng.random())
        th = rng.uniform(0, 2 * np.pi)
        c = CEN + rad * np.array([np.cos(th), np.sin(th)])
        if len(out) and (np.hypot(*(out - c).T) < 2 * r).any():
            continue
        out = np.vstack([out, c])
    return out


# the same placements of small discs are used for every ladder
PLACE = {(m, r): np.array([[small_discs(m, r) for _ in range(NPLACE)] for _ in range(NDES)]) for m in MS for r in RS}

found = {}          # (ladder, m, r) -> array (campaign, level) of the number of small discs hit
spent = {}          # ladder -> array (design, level) of sites inside the large disc
spacings = {}
for lname, per in LADDERS.items():
    sp = [2.0 ** (-j / per) for j in range(per * HALVINGS + 1)]
    spacings[lname] = sp
    spent[lname] = np.zeros((NDES, len(sp)))
    for key in PLACE:
        found[(lname, *key)] = np.zeros((NDES * NPLACE, len(sp)), int)
    for ides in range(NDES):
        pts = np.empty((0, 2))
        for l, s in enumerate(sp):
            pts = pd_add(pts, L, s, rng)
            spent[lname][ides, l] = (np.hypot(*(pts - CEN).T) <= RBIG).sum()
            tree = cKDTree(pts)
            for (m, r), P in PLACE.items():
                d1, _ = tree.query(P[ides].reshape(-1, 2), k=1)
                found[(lname, m, r)][ides * NPLACE:(ides + 1) * NPLACE, l] = (d1 <= r).reshape(NPLACE, m).sum(1)
    print(f"done: ladder {lname}, {len(sp)} levels, sites inside the large disc at the finest level {spent[lname][:, -1].mean():.0f}", flush=True)

h = pd.read_csv(RES / "hit_curves_by_dimension.csv")
h = h[h.d == 2].sort_values("r")
RHO = float((h.hit_probability / (np.pi * h.r ** 2))[h.r <= 0.5].mean())


def p_single(x):
    """Hit probability of a disc of radius x minimum distances on a maximal Poisson-disk design."""
    x = np.asarray(x, float)
    return np.where(x < h.r.min(), RHO * np.pi * x ** 2, np.interp(x, h.r, h.hit_probability, right=1.0))


lev_rows, pmf_rows, stop_rows = [], [], []
for (lname, m, r), X in found.items():
    sp = np.array(spacings[lname])
    sites = spent[lname].mean(0)
    p = p_single(r / sp)
    for l in range(len(sp)):
        x = X[:, l]
        row = dict(ladder=lname, m=m, r=r, level=l, min_distance=sp[l], sites=sites[l], mean_found=x.mean(), p_single=p[l])
        for k in KS:
            row[f"P_at_least_{k}"] = (x >= k).mean()
            row[f"binomial_at_least_{k}"] = binom.sf(k - 1, m, p[l])
        lev_rows.append(row)
        for kf in range(m + 1):
            pmf_rows.append(dict(ladder=lname, m=m, r=r, level=l, found=kf, share=(x == kf).mean(), binomial=binom.pmf(kf, m, p[l])))
    site_by_campaign = np.repeat(spent[lname], NPLACE, axis=0)                      # sites of each level for the campaign's design
    for k in KS:
        if k > m:
            continue
        ok = X >= k
        reached = ok.any(1)
        first = np.where(reached, ok.argmax(1), len(sp) - 1)
        n = site_by_campaign[np.arange(len(first)), first]
        stop_rows.append(dict(ladder=lname, m=m, r=r, k=k, reached=reached.mean(), sites_mean=n.mean(), sites_median=np.median(n),
                              sites_q90=np.quantile(n, 0.9), min_distance_median=np.median(sp[first]) ))
LEV, PMF, STOP = pd.DataFrame(lev_rows), pd.DataFrame(pmf_rows), pd.DataFrame(stop_rows)
LEV.to_csv("small_discs_levels.csv", index=False)
PMF.to_csv("small_discs_pmf.csv", index=False)
STOP.to_csv("small_discs_stopping.csv", index=False)

pd.set_option("display.width", 250)
print(f"campaigns per combination: {NDES * NPLACE}; site density rho = {RHO:.3f}")
for k in KS:
    d = (LEV[f"P_at_least_{k}"] - LEV[f"binomial_at_least_{k}"])
    print(f"at least {k}: simulated minus binomial between {d.min():+.3f} and {d.max():+.3f}")
print("mean sites to the first level with at least one disc found:")
print(STOP[STOP.k == 1].pivot_table(index=["r", "m"], columns="ladder", values="sites_mean")[list(LADDERS)].round(1).to_string())
piv = STOP.pivot_table(index=["k", "r", "m"], columns="ladder", values="sites_mean")[list(LADDERS)]
rel = piv.div(piv["ratio 2^(1/4)"], axis=0)
print("sites relative to the ladder with ratio 2^(1/4), mean over the sweep, by k:")
print(rel.groupby("k").mean().round(2).to_string())
one = STOP[(STOP.k == 1) & (STOP.ladder == "ratio 2^(1/4)")].copy()
one["sites_times_area_share"] = one.sites_mean * one.m * one.r ** 2
print("ladder 2^(1/4), k = 1: mean sites times the area share of the small discs (m r^2):")
print(one.pivot(index="m", columns="r", values="sites_times_area_share").round(2).to_string())
print("share of campaigns that reached k by the finest level, lowest value:", STOP.reached.min())

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.36))
g = LEV[(LEV.ladder == "ratio 2^(1/4)") & (LEV.m == 8) & (LEV.r == 0.04)]
for k, col in zip(KS, ["#08306b", "#4292c6", "#9ecae1"]):
    a.plot(g.sites, g[f"binomial_at_least_{k}"], color=col, lw=1.1)
    a.plot(g.sites, g[f"P_at_least_{k}"], "o", ms=3, color=col, label=f"at least {k}")
a.set_xscale("log"); a.set_xticks([10, 100, 1000]); a.set_xticklabels(["10", "100", "1k"]); a.minorticks_off()
a.set_xlabel("sites inside the large disc"); a.set_ylabel("share of campaigns")
a.set_title("8 small discs of radius 0.04: number found"); a.legend(loc="upper left", title="points: simulation\nlines: binomial", title_fontsize=7)
r_show = 0.04
for lname, col, mk in zip(LADDERS, ["0.45", "#4292c6", "#08306b"], ["^", "s", "o"]):
    s1 = STOP[(STOP.k == 1) & (STOP.r == r_show) & (STOP.ladder == lname)]
    b.plot(s1.m, s1.sites_mean, "-" + mk, color=col, ms=3.5, lw=1.1, label=lname.replace("sqrt(2)", "√2").replace("2^(1/4)", "2$^{1/4}$"))
b.set_xscale("log"); b.set_yscale("log"); b.set_xticks(MS); b.set_xticklabels([str(v) for v in MS])
b.set_yticks([10, 30, 100, 300, 1000]); b.set_yticklabels(["10", "30", "100", "300", "1k"]); b.minorticks_off()
b.set_xlabel("small discs present"); b.set_ylabel("mean sites to the first hit")
b.set_title("Radius 0.04: cost by level ratio"); b.legend(loc="upper right", title="ladder")
for ax_, letter in ((a, "a"), (b, "b")):
    ax_.text(-0.2, 1.05, letter, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig("small_discs_in_large_disc.png")
plt.close(fig)
