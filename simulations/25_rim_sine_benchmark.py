"""Rim cost of a staged search against the length of the boundary: a sine-curve benchmark, d = 2.

The unit square is split by the curve y = 0.5 + A sin(2 pi f x); the part below the curve is the foreground. Its
area is one half for every amplitude A and frequency f, so the area term of the staged search is constant and only
the boundary changes, with a length given by the arc length of the sine.

Design: nested maximal Poisson-disk levels from a minimum distance of 0.1 down to 0.1/16, with a level ratio of 2
(five levels) or sqrt(2) (nine levels). Level 0 is measured in full. At every further level the unmeasured sites
that are contact (Delaunay) neighbours of a measured foreground site are measured, repeated within the level until
no new foreground site appears. Sites measured outside the foreground are the rim.

Recorded per ladder, curve and level: sites added inside and outside the foreground, the boundary length P, and the
rim constant c = rim sites x minimum distance / P. Expected for a band one minimum distance wide: c = rho times the
share of sites that are new at the level, 1 - 1/k^2 for a level ratio k, with rho the site density of a maximal
design in units of its minimum distance.

Sweep: f = 1 .. 64 by factors of 2, A = 0.05, 0.1, 0.2.

Writes rim_sine_levels.csv, rim_sine_summary.csv and rim_sine_benchmark.png in the current directory.

Usage: python simulations/25_rim_sine_benchmark.py
"""
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, Delaunay

rng = np.random.default_rng(20261211)
L = 1.0
R0, HALVINGS = 0.1, 4
LADDERS = {"ratio 2": 1, "ratio sqrt(2)": 2}
FREQS = [1, 2, 4, 8, 16, 32, 64]
AMPS = [0.05, 0.1, 0.2]
NDES = 6
RHO = 0.684                                  # sites of a maximal design per minimum distance squared (script 01)


def pd_add(pts, L, r, rng, nbatch=25, gpd=16):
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


def neighbours(pts):
    ip, ind = Delaunay(pts).vertex_neighbor_vertices
    return [ind[ip[i]:ip[i + 1]] for i in range(len(pts))]


def arc_length(A, f, n=200_001):
    x = np.linspace(0, 1, n)
    return float(np.trapezoid(np.sqrt(1 + (2 * np.pi * f * A * np.cos(2 * np.pi * f * x)) ** 2), x)) if hasattr(np, "trapezoid") \
        else float(np.trapz(np.sqrt(1 + (2 * np.pi * f * A * np.cos(2 * np.pi * f * x)) ** 2), x))


PERIM = {(A, f): arc_length(A, f) for A in AMPS for f in FREQS}
rows = []
example = None
for lname, per in LADDERS.items():
    radii = [R0 * 2.0 ** (-j / per) for j in range(per * HALVINGS + 1)]
    k_ratio = 2.0 ** (1 / per)
    for ides in range(NDES):
        pts = np.empty((0, 2))
        nlev = []
        for r in radii:
            pts = pd_add(pts, L, r, rng)
            nlev.append(len(pts))
        nbrs = [None] + [neighbours(pts[:nlev[l]]) for l in range(1, len(radii))]
        for A in AMPS:
            for f in FREQS:
                fg = pts[:, 1] < 0.5 + A * np.sin(2 * np.pi * f * pts[:, 0])
                meas = np.zeros(len(pts), bool)
                meas[:nlev[0]] = True
                for l in range(1, len(radii)):
                    before = meas.copy()
                    front = np.nonzero(meas[:nlev[l]] & fg[:nlev[l]])[0]
                    while len(front):
                        cand = np.unique(np.concatenate([nbrs[l][i] for i in front]))
                        new = cand[~meas[cand]]
                        meas[new] = True
                        front = new[fg[new]]
                    newly = meas & ~before
                    rows.append(dict(ladder=lname, level_ratio=k_ratio, design=ides, amplitude=A, frequency=f, level=l,
                                     min_distance=radii[l], perimeter=PERIM[(A, f)], wavelength_over_distance=1 / (f * radii[l]),
                                     new_sites_at_level=nlev[l] - nlev[l - 1], added_inside=int((newly & fg).sum()),
                                     added_rim=int((newly & ~fg).sum()), foreground_sites_missed=int((fg[:nlev[l]] & ~meas[:nlev[l]]).sum()),
                                     measured_total=int(meas.sum()), sites_at_level=nlev[l]))
                if example is None and lname == "ratio sqrt(2)" and A == 0.1 and f == 4:
                    example = (pts.copy(), meas.copy(), fg.copy())
    print(f"done: {lname}, levels {len(radii)}, sites at the finest level {nlev[-1]}", flush=True)
T = pd.DataFrame(rows)
T["rim_constant"] = T.added_rim * T.min_distance / T.perimeter
T["rim_expected"] = RHO * (1 - 1 / T.level_ratio ** 2)
G = T.groupby(["ladder", "level_ratio", "amplitude", "frequency", "level"], as_index=False).mean(numeric_only=True).drop(columns="design")
G.to_csv("rim_sine_levels.csv", index=False)

pd.set_option("display.width", 250)
res = G[G.wavelength_over_distance >= 8]
print("rim constant where the wavelength is at least 8 minimum distances (mean, sd over curves and levels), against rho (1 - 1/k^2):")
print(res.groupby("ladder").agg(rim_constant=("rim_constant", "mean"), sd=("rim_constant", "std"), expected=("rim_expected", "mean"),
                                 cases=("rim_constant", "size")).round(3).to_string())
bins = [0, 1, 2, 4, 8, 16, 1e9]
G["wl_bin"] = pd.cut(G.wavelength_over_distance, bins, labels=["<1", "1-2", "2-4", "4-8", "8-16", ">16"])
rc = res.groupby("ladder").rim_constant.mean()
print(f"ratio of the two rim constants, sqrt(2) ladder over ratio-2 ladder: {rc['ratio sqrt(2)'] / rc['ratio 2']:.3f}; expected from the share of new sites {0.5 / 0.75:.3f}")
print(f"band width implied, in minimum distances: {(res.rim_constant / res.rim_expected).groupby(res.ladder).mean().round(2).to_dict()}")
print("rim constant by wavelength over minimum distance:")
print(G.pivot_table(index="wl_bin", columns="ladder", values="rim_constant", aggfunc="mean", observed=True).round(3).to_string())
tot = T.groupby(["ladder", "amplitude", "frequency", "design"]).agg(rim=("added_rim", "sum"), measured=("measured_total", "max"),
                                                                         full=("sites_at_level", "max"), missed=("foreground_sites_missed", "last")).reset_index()
S = tot.groupby(["ladder", "amplitude", "frequency"], as_index=False).mean(numeric_only=True).drop(columns="design")
S["perimeter"] = [PERIM[(a, f)] for a, f in zip(S.amplitude, S.frequency)]
S["share_measured"] = S.measured / S.full
S["rim_share_of_measured"] = S.rim / S.measured
S.to_csv("rim_sine_summary.csv", index=False)
print("totals at amplitude 0.1:")
print(S[S.amplitude == 0.1].round(3).to_string(index=False))
print(f"foreground sites of the finest level left unmeasured, largest mean over all cases: {S.missed.max():.2f}")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.55, width_ratios=[1, 1.15, 1.15]))
pts, meas, fg = example
xx = np.linspace(0, 1, 800)
a.fill_between(xx, 0, 0.5 + 0.1 * np.sin(2 * np.pi * 4 * xx), color="#c6dbef", lw=0)
a.scatter(pts[meas & fg, 0], pts[meas & fg, 1], s=0.5, c="#08306b", lw=0)
a.scatter(pts[meas & ~fg, 0], pts[meas & ~fg, 1], s=0.5, c="#b2182b", lw=0)
a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
for s in a.spines.values(): s.set_visible(True); s.set_linewidth(0.5); s.set_color("#888888")
a.set_title("Sites measured")
a.text(0.04, 0.96, "rim sites", color="#b2182b", fontsize=8, va="top", transform=a.transAxes, bbox=dict(fc="white", ec="none", pad=1.0))
cols = {"ratio 2": "0.45", "ratio sqrt(2)": "#08306b"}
labs = {"ratio 2": "2", "ratio sqrt(2)": "√2"}
for lname in LADDERS:
    g = G[G.ladder == lname]
    b.plot(g.wavelength_over_distance, g.rim_constant, "o", ms=2.6, color=cols[lname], alpha=0.75, mec="none", label=labs[lname])
    b.axhline(g.rim_expected.iloc[0], color=cols[lname], lw=0.8, ls="--")
b.set_xscale("log"); b.set_xticks([1, 10, 100]); b.set_xticklabels(["1", "10", "100"]); b.minorticks_off()
b.set_xlabel("wavelength / minimum distance"); b.set_ylabel("rim constant")
b.set_ylim(0, 0.9); b.set_title("Rim constant")
b.legend(loc="upper left", title="level ratio", title_fontsize=8, handletextpad=0.2, borderaxespad=0.1)
for lname in LADDERS:
    s = S[(S.ladder == lname) & (S.amplitude == 0.1)]
    c.plot(s.perimeter, s.share_measured, "-o", ms=3, color=cols[lname], label=labs[lname])
c.axhline(0.5, color="0.6", lw=0.7, ls=":"); c.text(27, 0.503, "foreground area", fontsize=7, color="0.4", ha="right")
c.set_xscale("log"); c.set_xticks([1, 3, 10, 30]); c.set_xticklabels(["1", "3", "10", "30"]); c.minorticks_off()
c.set_ylim(0.48, 0.62)
c.set_xlabel("boundary length"); c.set_ylabel("share of sites measured")
c.set_title("Cost of the search"); c.legend(loc="upper left", title="level ratio", title_fontsize=8, borderaxespad=0.1)
for ax_, letter, dx in ((a, "a", -0.08), (b, "b", -0.3), (c, "c", -0.34)):
    ax_.text(dx, 1.05, letter, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig("rim_sine_benchmark.png")
plt.close(fig)
