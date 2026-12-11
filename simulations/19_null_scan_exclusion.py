"""What a scan without a hit excludes: upper limits on the number of features after a null result, d = 2.

For n disjoint features that are each hit with probability p, the chance that a design hits none is at most
(1 - p)^n when the number found is at least binomial in distribution (script 03). A scan without a hit then
excludes, at confidence 1 - alpha, every n with (1 - p)^n < alpha: the upper limit is the largest n with
(1 - p)^n >= alpha, about 3 / p at 95 % (the rule of three).

Two parts, both from tables already in results/:
  1. Check on the campaigns of script 03 (maximal Poisson-disk designs, 20 or 40 disjoint discs per campaign):
     the share of campaigns that find none against (1 - p)^n, with p the observed find probability of one disc.
  2. Exclusion curve for discs on a maximal Poisson-disk design from the hit probabilities of script 01:
     upper limit on the number of discs present against the disc radius, at 90, 95 and 99 % confidence,
     and the matching limit on the covered share of the area, in units of 1/N.

Writes null_scan_check.csv, null_scan_exclusion.csv and null_scan_exclusion.png in the current directory.

Usage: python simulations/19_null_scan_exclusion.py [results_dir]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RES = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1] / "results"
ALPHAS = [0.10, 0.05, 0.01]

# 1. null campaigns against the binomial value
c = pd.read_csv(RES / "found_count_campaigns.csv")
rows = []
for (n, f, mode, r), g in c.groupby(["n", "f", "mode", "r"]):
    p = g.X_disjoint.mean() / n                      # find probability of one disc, pooled over campaigns
    p0 = (1 - p) ** n
    obs = (g.X_disjoint == 0).mean()
    se = np.sqrt(p0 * (1 - p0) / len(g))
    rows.append(dict(n=n, measured_share=f, mode=mode, radius=r, campaigns=len(g), p_find=p,
                     null_observed=obs, null_binomial=p0, excess_se=(obs - p0) / se if se > 0 else np.nan))
check = pd.DataFrame(rows)
check.to_csv("null_scan_check.csv", index=False)
print(check.round(4).to_string(index=False))
print(f"combinations: {len(check)}; observed null share at or below the binomial value in {(check.excess_se <= 0).sum()}; "
      f"largest excess {check.excess_se.max():.2f} standard errors")

# 2. exclusion curve for discs, d = 2
h = pd.read_csv(RES / "hit_curves_by_dimension.csv")
h = h[h.d == 2].sort_values("r")
rho = (h.hit_probability / (np.pi * h.r ** 2))[h.r <= 0.5].mean()      # sites per r_P^2, from the exact range
print(f"site density from the exact range: {rho:.4f} per r_P^2")
rows = []
for r, p in zip(h.r, h.hit_probability):
    row = dict(radius=r, hit_probability=p)
    for a in ALPHAS:
        if p >= 1:
            n_up = 0
        else:
            n_up = int(np.floor(np.log(a) / np.log(1 - p) + 1e-9))     # largest n with (1 - p)^n >= alpha
        row[f"n_upper_{int(round(100 * (1 - a)))}"] = n_up
        row[f"share_upper_{int(round(100 * (1 - a)))}_times_N"] = n_up * np.pi * r ** 2 * rho   # n |S| / V in units of 1/N
    rows.append(row)
ex = pd.DataFrame(rows)
ex.to_csv("null_scan_exclusion.csv", index=False)
print(ex.round(3).to_string(index=False))
print(f"-ln(alpha): {[round(-np.log(a), 3) for a in ALPHAS]}")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight",
                     "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(figsize=(3.5, 2.7))
rr = np.linspace(0.05, 1.1, 400)
pp = np.interp(rr, h.r, h.hit_probability)
for a, col in zip(ALPHAS, plt.cm.Blues([0.45, 0.7, 0.95])):
    with np.errstate(divide="ignore", invalid="ignore"):
        n_cont = np.where(pp < 1, np.log(a) / np.log(1 - np.clip(pp, 0, 1 - 1e-12)), 0)
    ax.plot(rr, n_cont, color=col, lw=1.2, label=f"{int(round(100 * (1 - a)))} %")
ax.axhline(1, color="0.6", lw=0.6, ls=":", zorder=0)
ax.text(0.07, 1.12, "one disc", fontsize=7, color="0.35", va="bottom")
ax.set_yscale("log"); ax.set_ylim(0.3, 600)
ax.set_yticks([1, 10, 100]); ax.set_yticklabels(["1", "10", "100"]); ax.minorticks_off()
ax.set_xlim(0.05, 1.1)
ax.set_xlabel(r"disc radius, in units of $r_{\mathrm{P}}$")
ax.set_ylabel("largest number of discs\nnot excluded by a null scan")
ax.legend(title="confidence", loc="upper right", handlelength=1.4, labelspacing=0.25)
fig.savefig("null_scan_exclusion.png")
plt.close(fig)
