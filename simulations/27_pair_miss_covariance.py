"""Test of the product bound for two discs: P(both missed) against (1 - p)^2 as a function of their separation, d = 2.

The limit after a scan without a hit uses P(no hit among n disjoint features) <= (1 - p)^n. For sites drawn
independently and uniformly with a fixed number, the counts in disjoint sets are negatively associated and the bound
is a theorem (Joag-Dev & Proschan, 1983). A Poisson-disk design is not covered by that theorem: beyond the minimum
distance its pair correlation exceeds one, so two features about one minimum distance apart can be hit together more
often than independent features. This script measures the size of that effect.

For each maximal Poisson-disk design (periodic box of side 30 minimum distances) and each disc radius R, the field
m(x) = 1 if a disc of radius R centred at x holds no site is evaluated on a grid of spacing 0.01, and its
autocovariance C(s) = E[m(x) m(x + s)] - (1 - p)^2 is obtained by fast Fourier transform and averaged over direction.
C(s) > 0 at a separation s >= 2R means that two disjoint discs at that separation are missed together more often than
the product (1 - p)^2. The same is done for uniform random designs with the same number of sites as a control, for
which C(s) <= 0 is expected at s >= 2R.

For n discs placed at random and disjoint in a domain of area V, the first-order correction to (1 - p)^n is the
factor 1 + n (n - 1) / 2 * J / V with J = integral over s >= 2R of C(s) / (1 - p)^2 * 2 pi s ds, reported per radius.

Writes pair_miss_covariance.csv (per design type, radius and separation) and pair_miss_summary.csv.

Usage: python simulations/27_pair_miss_covariance.py
"""
import importlib.util
import pathlib

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

src = pathlib.Path(__file__).with_name("22_null_scan_by_number_present.py").read_text()
ns = {}
exec(src[src.index("def pd_maximal"):src.index("def disjoint_centres")], {"np": np, "cKDTree": cKDTree, "defaultdict": __import__("collections").defaultdict}, ns)
pd_maximal = ns["pd_maximal"]

rng = np.random.default_rng(20261213)
L, H, NDES = 30.0, 0.01, 24
RADII = [0.2, 0.3, 0.4, 0.5]
SMAX = 4.0
M = int(round(L / H))
ax = (np.arange(M) + 0.5) * H
kx = np.fft.fftfreq(M, d=H)
# radial bins of the separation, from the lag grid
lag = np.minimum(np.arange(M), M - np.arange(M)) * H
LX, LY = np.meshgrid(lag, lag, indexing="ij")
SEP = np.hypot(LX, LY)
keep = SEP <= SMAX
edges = np.arange(0, SMAX + 1e-9, 0.05)
which = np.digitize(SEP[keep], edges) - 1
counts = np.bincount(which, minlength=len(edges) - 1)[:len(edges) - 1]
G = np.stack(np.meshgrid(ax, ax, indexing="ij"), -1).reshape(-1, 2)
rows = []
for kind in ("Poisson disk", "uniform random"):
    for ides in range(NDES):
        pts = pd_maximal(L, rng) if kind == "Poisson disk" else None
        if kind == "uniform random":
            pts = rng.random((NSITES[ides], 2)) * L
        dist, _ = cKDTree(pts, boxsize=L).query(G, k=1, workers=-1)
        dist = dist.reshape(M, M)
        for R in RADII:
            m = (dist >= R).astype(np.float32)
            q = float(m.mean())                                   # 1 - p for this design
            F = np.fft.rfft2(m)
            ac = np.fft.irfft2(F * np.conj(F), s=(M, M)) / (M * M)  # E[m(x) m(x + s)]
            prof = np.bincount(which, weights=ac[keep], minlength=len(edges) - 1)[:len(edges) - 1] / counts
            for b in range(len(edges) - 1):
                rows.append(dict(design=kind, i=ides, R=R, s=0.5 * (edges[b] + edges[b + 1]), both_missed=prof[b], miss=q, sites=len(pts)))
        print(kind, ides, len(pts), flush=True)
    if kind == "Poisson disk":
        NSITES = [r["sites"] for r in rows if r["R"] == RADII[0] and r["s"] == rows[0]["s"]]
T = pd.DataFrame(rows)
T["excess"] = T.both_missed - T.miss ** 2
T["excess_rel"] = T.excess / T.miss ** 2
g = T.groupby(["design", "R", "s"])
P = g.agg(miss=("miss", "mean"), both_missed=("both_missed", "mean"), excess=("excess", "mean"),
          excess_se=("excess", lambda v: v.std(ddof=1) / np.sqrt(len(v))), excess_rel=("excess_rel", "mean"),
          excess_rel_se=("excess_rel", lambda v: v.std(ddof=1) / np.sqrt(len(v)))).reset_index()
P.to_csv("pair_miss_covariance.csv", index=False)
out = []
for (kind, R), d in T.groupby(["design", "R"]):
    dd = d[d.s >= 2 * R]
    per = dd.assign(w=dd.excess_rel * 2 * np.pi * dd.s * 0.05).groupby("i").w.sum()
    pk = P[(P.design == kind) & (P.R == R) & (P.s >= 2 * R)]
    k = pk.excess_rel.idxmax()
    out.append(dict(design=kind, R=R, p_hit=1 - d.miss.mean(), largest_excess_rel=pk.excess_rel[k], largest_excess_rel_se=pk.excess_rel_se[k],
                    at_separation=pk.s[k], smallest_excess_rel=pk.excess_rel.min(), J=per.mean(), J_se=per.std(ddof=1) / np.sqrt(len(per)),
                    correction_n24_V900=24 * 23 / 2 * per.mean() / 900))
S = pd.DataFrame(out)
S.to_csv("pair_miss_summary.csv", index=False)
pd.set_option("display.width", 250)
print(S.round(5).to_string(index=False))
print("Poisson disk, R = 0.3, relative excess of P(both missed) over (1 - p)^2 by separation:")
print(P[(P.design == "Poisson disk") & (P.R == 0.3) & (P.s >= 0.6) & (P.s <= 2.6)][["s", "excess_rel", "excess_rel_se"]].round(5).to_string(index=False))
