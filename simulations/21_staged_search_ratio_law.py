"""Cost of the staged search against the area ratios of the nested shapes, d = 2.

Nested discs S_1 > S_2 > ... > S_M with radii R_1 > ... > R_M are placed at random in a periodic box of area V, each
disc at a uniform position inside its parent. The design is a nested Poisson-disk ladder D_0 < D_1 < ... < D_{M-1}
whose minimum distance at level l equals R_{l+1}, the radius of the next shape to be found; a maximal design at that
distance puts at least one site in every disc of that radius. All of D_0 is measured. At level l >= 1 the unmeasured
sites of D_l that are contact (Delaunay) neighbours in D_l of a site inside S_l are measured, repeated until no new
site inside S_l appears. The search succeeds when a measured site lies in S_M.

Ratio law under test, with rho the site density of a maximal design in units of its minimum distance squared and
a_l = |S_l| / |S_{l+1}| the area ratio of successive shapes:

    sites  ~  rho V / R_1^2  +  sum_{l=1}^{M-1} [ rho pi a_l  +  c 2 pi sqrt(a_l) ]

The first term is the coarsest level, the second the sites of level l inside S_l, the third the rim of S_l, with one
constant c fitted over all configurations. A single design at the finest distance costs rho V / R_M^2.

Three sweeps at R_1 = 1.5, V = 144: number of levels at overall area ratio 256 with equal ratios; split of the
overall ratio 256 over two stages; overall ratio 16, 64, 256 with two equal stages.

Writes staged_search_ratio_law.csv and staged_search_ratio_law.png in the current directory.

Usage: python simulations/21_staged_search_ratio_law.py
"""
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, Delaunay

rng = np.random.default_rng(20261211)
L = 12.0
V = L * L
R1 = 1.5
NDES, NPLACE = 4, 200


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


def periodic_neighbours(pts, L, pad):
    """Delaunay neighbour lists of pts on the periodic box, from a triangulation padded with image points."""
    img = [pts]
    idx = [np.arange(len(pts))]
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            if sx == 0 and sy == 0:
                continue
            q = pts + np.array([sx * L, sy * L])
            k = (q[:, 0] > -pad) & (q[:, 0] < L + pad) & (q[:, 1] > -pad) & (q[:, 1] < L + pad)
            img.append(q[k])
            idx.append(np.nonzero(k)[0])
    P = np.vstack(img)
    I = np.concatenate(idx)
    ip, ind = Delaunay(P).vertex_neighbor_vertices
    return [np.unique(I[ind[ip[i]:ip[i + 1]]]) for i in range(len(pts))]


def nested_centres(radii):
    c = [rng.random(2) * L]
    for Rp, Rc in zip(radii[:-1], radii[1:]):
        rad = (Rp - Rc) * np.sqrt(rng.random())
        th = rng.uniform(0, 2 * np.pi)
        c.append(c[-1] + rad * np.array([np.cos(th), np.sin(th)]))
    return np.array(c)


def run(label, sweep, ratios):
    """ratios: area ratios a_1 .. a_{M-1}, outermost first."""
    radii = [R1]
    for a in ratios:
        radii.append(radii[-1] / np.sqrt(a))
    M = len(radii)
    spacing = radii                                   # D_l has minimum distance R_{l+1}, l = 0 .. M-1
    recs = []
    for ides in range(NDES):
        pts = np.empty((0, 2))
        nlev = []
        for r in spacing:
            pts = pd_add(pts, L, r, rng)
            nlev.append(len(pts))
        nbrs = [None] + [periodic_neighbours(pts[:nlev[l]], L, 3 * spacing[l]) for l in range(1, M)]
        tree = cKDTree(pts, boxsize=L)
        for _ in range(NPLACE):
            cen = nested_centres(radii)
            near = np.array(tree.query_ball_point(cen[0] % L, radii[0]), int)
            depth = np.zeros(len(pts), int)
            for m in range(M):
                d = pts[near] - cen[m]
                d -= L * np.round(d / L)
                depth[near[np.hypot(d[:, 0], d[:, 1]) <= radii[m]]] = m + 1
            meas = np.zeros(len(pts), bool)
            meas[:nlev[0]] = True
            per_level = [nlev[0]]
            for l in range(1, M):
                before = meas.sum()
                front = np.nonzero(meas[:nlev[l]] & (depth[:nlev[l]] >= l))[0]
                while len(front):
                    cand = np.unique(np.concatenate([nbrs[l][i] for i in front]))
                    new = cand[~meas[cand]]
                    meas[new] = True
                    front = new[depth[new] >= l]
                per_level.append(meas.sum() - before)
            recs.append(dict(design=ides, sites=int(meas.sum()), found=bool((depth[meas] == M).any()),
                             full=nlev[-1], n0=nlev[0], rho0=nlev[0] * spacing[0] ** 2 / V,
                             **{f"added_level_{l}": per_level[l] for l in range(1, M)}))
    C = pd.DataFrame(recs)
    rho = np.mean([C.full.mean() * spacing[-1] ** 2 / V, C.rho0.mean()])
    return dict(sweep=sweep, config=label, levels=M, overall_ratio=float(np.prod(ratios)),
                ratios=" x ".join(f"{a:g}" for a in ratios), campaigns=len(C), sites=C.sites.mean(), sites_sd=C.sites.std(),
                found=C.found.mean(), full_grid_sites=C.full.mean(), speed_up=C.full.mean() / C.sites.mean(),
                coarsest_level_sites=C.n0.mean(), sum_area_ratios=float(np.sum(ratios)),
                sum_sqrt_ratios=float(np.sum(np.sqrt(ratios))), rho=rho)


configs = []
for M in (2, 3, 4, 5):                                  # stages: 1 .. 4, equal ratios, overall 256
    k = M - 1
    configs.append((f"{k} stage" + ("s" if k > 1 else ""), "number of stages, overall ratio 256", [256 ** (1 / k)] * k))
for split in ([4, 64], [64, 4]):
    configs.append((f"{split[0]} then {split[1]}", "split of overall ratio 256 over two stages", split))
for overall in (16, 64):
    configs.append((f"overall {overall}", "overall ratio, two equal stages", [np.sqrt(overall)] * 2))

rows = []
for label, sweep, ratios in configs:
    rows.append(run(label, sweep, ratios))
    print(f"done: {label}", flush=True)
T = pd.DataFrame(rows)
RHO = T.rho.mean()
lead = RHO * V / R1 ** 2 + RHO * np.pi * T.sum_area_ratios
c_rim = float(np.sum((T.sites - lead) * 2 * np.pi * T.sum_sqrt_ratios) / np.sum((2 * np.pi * T.sum_sqrt_ratios) ** 2))
T["law_leading"] = lead
T["law_with_rim"] = lead + c_rim * 2 * np.pi * T.sum_sqrt_ratios
T["ratio_to_law"] = T.sites / T.law_with_rim
T.to_csv("staged_search_ratio_law.csv", index=False)
pd.set_option("display.width", 250)
print(f"site density rho = {RHO:.3f} per minimum distance squared; rim constant c = {c_rim:.3f}")
print(T[["sweep", "config", "ratios", "sites", "sites_sd", "found", "full_grid_sites", "speed_up", "law_leading",
         "law_with_rim", "ratio_to_law"]].round(3).to_string(index=False))
print(f"measured sites over the law with rim: {T.ratio_to_law.min():.3f} to {T.ratio_to_law.max():.3f}")
print(f"found in every campaign: {bool((T.found == 1).all())}; lowest share found {T.found.min():.4f}")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight",
                     "font.family": "DejaVu Sans"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.4))
lo, hi = 0.8 * min(T.sites.min(), T.law_with_rim.min()), 1.25 * max(T.sites.max(), T.law_with_rim.max())
a.plot([lo, hi], [lo, hi], color="0.5", lw=0.8, ls=":")
marks = {"number of stages, overall ratio 256": ("o", "#08306b"), "split of overall ratio 256 over two stages": ("s", "#4292c6"),
         "overall ratio, two equal stages": ("^", "0.4")}
for sweep, (mk, col) in marks.items():
    g = T[T.sweep == sweep]
    a.plot(g.law_with_rim, g.sites, mk, color=col, ms=5, label=sweep)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lo, hi); a.set_ylim(lo, hi)
a.set_xticks([50, 100, 200, 500, 1000]); a.set_xticklabels(["50", "100", "200", "500", "1k"])
a.set_yticks([50, 100, 200, 500, 1000]); a.set_yticklabels(["50", "100", "200", "500", "1k"]); a.minorticks_off()
a.set_xlabel("sites from the ratio law"); a.set_ylabel("sites measured, staged search")
a.legend(loc="upper left", handletextpad=0.3, labelspacing=0.3, fontsize=7)
g = T[T.sweep == "number of stages, overall ratio 256"]
b.plot(g.levels - 1, g.sites, "-o", color="#08306b", ms=4, label="staged search")
b.plot(g.levels - 1, g.law_with_rim, "--", color="#4292c6", lw=1, label="ratio law")
b.axhline(g.full_grid_sites.mean(), color="0.4", lw=0.8, ls=":")
b.text(4, g.full_grid_sites.mean() * 0.72, "single design at the finest distance", ha="right", fontsize=7, color="0.35")
b.set_yscale("log"); b.set_yticks([100, 1000, 10000]); b.set_yticklabels(["100", "1k", "10k"]); b.minorticks_off()
b.set_xticks([1, 2, 3, 4]); b.set_xlabel("stages over an overall area ratio of 256"); b.set_ylabel("sites measured")
b.legend(loc="center right")
for ax_, letter in ((a, "a"), (b, "b")):
    ax_.text(-0.2, 1.03, letter, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig("staged_search_ratio_law.png")
plt.close(fig)
