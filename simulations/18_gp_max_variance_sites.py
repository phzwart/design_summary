"""Site patterns of a Gaussian-process campaign that always measures the point of largest uncertainty, in one dimension.

A Gaussian process on [0, 1] with a squared-exponential kernel (unit variance) and a white-noise term is evaluated
on a regular grid. Each campaign starts at a random grid point; every later site is the grid point of largest
posterior variance, ties broken at random. The posterior variance depends on the positions alone, so no measured
values and no target function enter. No distance constraint is imposed and sites may repeat.

Two things are recorded:
  1. for each new site, its distance to the nearest site chosen before it (a repeated site counts as zero);
  2. for the first n measurements, the structure factor S(k) = |sum_j exp(-2 pi i k x_j)|^2 / n at integer k,
     repeats included, and the standard deviation of the gaps between sorted sites divided by their mean.
     Uniform random sites give S = 1 and a gap ratio of 1; a regular lattice gives a gap ratio of 0.

Writes into the current directory:
  gp_maxvar_runs.npz                  site index P and nearest-earlier-site distance D, campaign by iteration
  gp_maxvar_mean_distance.csv         per iteration: mean and sd of the distance, share of campaigns repeating a site
  gp_maxvar_structure_factor.csv      S(k) for n = 10, 20, 40, 80, 160, 320, mean over campaigns
  gp_maxvar_transition_summary.csv    per n: mean S over k <= n/2, gap ratio, share of repeated measurements
  gp_maxvar_mean_distance.png, gp_maxvar_transition.png

Usage: python simulations/18_gp_max_variance_sites.py [--nsim 100] [--runs gp_maxvar_runs.npz]
  --runs reuses stored campaigns and skips the simulation (about 7 s per campaign on one core).
"""
import argparse
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

NG = 1000            # grid points on [0, 1]
ELL = 1 / 16         # kernel length scale
NOISE = 1e-4         # white-noise variance
NIT = 1000           # measurements per campaign
SEED = 20261211
N_SPECTRA = [10, 20, 40, 80, 160, 320]

xg = np.linspace(0, 1, NG)


def campaign(rng):
    """One campaign: site indices and, for each site, the distance to the nearest earlier site."""
    C = np.asfortranarray(np.exp(-0.5 * (xg[:, None] - xg[None, :]) ** 2 / ELL ** 2))   # posterior covariance on the grid
    var = np.ones(NG)
    near = np.full(NG, np.inf)                       # distance from each grid point to the nearest chosen site
    d_new = np.empty(NIT)
    pos = np.empty(NIT, dtype=int)
    for it in range(NIT):
        if it == 0:
            j = int(rng.integers(NG))                # random first site
        else:
            top = np.flatnonzero(var >= var.max() - 1e-12)
            j = int(top[rng.integers(len(top))]) if len(top) > 1 else int(top[0])        # ties broken at random
        d_new[it] = near[j]
        pos[it] = j
        c = C[:, j].copy()
        C -= np.outer(c, c) / (c[j] + NOISE)         # rank-one update for a measurement with noise
        var = np.clip(np.diag(C), 0, None)
        near = np.minimum(near, np.abs(xg - xg[j]))
    return d_new, pos


def simulate(nsim):
    rng = np.random.default_rng(SEED)
    D = np.empty((nsim, NIT))
    P = np.empty((nsim, NIT), dtype=int)
    t0 = time.time()
    for s in range(nsim):
        D[s], P[s] = campaign(rng)
    print(f"{nsim} campaigns in {time.time() - t0:.0f} s")
    return D, P


def structure_factor(P, n, kmax):
    k = np.arange(1, kmax + 1)
    S = np.zeros(kmax)
    for p in P:
        S += np.abs(np.exp(-2j * np.pi * np.outer(k, xg[p[:n]])).sum(1)) ** 2 / n
    return k, S / len(P)


def analyse(D, P):
    Dm = D[:, 1:]                                    # the first site has no earlier site
    per_it = pd.DataFrame(dict(iteration=np.arange(2, NIT + 1), mean_dist=Dm.mean(0), sd_dist=Dm.std(0, ddof=1),
                               share_repeat=(Dm == 0).mean(0)))
    per_it.to_csv("gp_maxvar_mean_distance.csv", index=False)

    spec, rows = {}, []
    for n in N_SPECTRA:
        k, S = structure_factor(P, n, min(2 * n, NG // 2 - 1))
        spec[n] = (k, S)
        rows += [dict(n=n, k=int(a), k_over_n=a / n, S=b) for a, b in zip(k, S)]
    pd.DataFrame(rows).to_csv("gp_maxvar_structure_factor.csv", index=False)

    summ = []
    for n in np.unique(np.round(np.geomspace(6, NIT, 40)).astype(int)):
        _, S = structure_factor(P, n, min(max(n // 2, 2), NG // 2 - 1))
        cv, rep = [], []
        for p in P:
            g = np.diff(np.sort(xg[p[:n]]))
            cv.append(g.std() / g.mean())
            rep.append(1 - len(np.unique(p[:n])) / n)
        summ.append(dict(n=n, low_k_power=S.mean(), gap_cv=np.mean(cv), share_repeats=np.mean(rep)))
    summ = pd.DataFrame(summ)
    summ.to_csv("gp_maxvar_transition_summary.csv", index=False)

    first_rep = np.array([np.flatnonzero(r == 0)[0] + 2 if (r == 0).any() else np.nan for r in Dm])
    distinct = np.array([len(np.unique(p)) for p in P])
    sim_means = Dm.mean(1)
    print(f"grid step {1 / (NG - 1):.5f}; length scale {ELL:.4f}; noise variance {NOISE:g}; campaigns {len(P)}")
    print(per_it.set_index("iteration").loc[[2, 3, 5, 9, 17, 33, 50, 65, 100, 200, 500, 1000]].round(5).to_string())
    print(f"mean distance over iterations 2..{NIT}: {sim_means.mean():.5f} (sd across campaigns {sim_means.std(ddof=1):.5f})")
    for a, b in [(2, 32), (65, NIT)]:
        m = Dm[:, a - 2:b - 1].mean(1)
        print(f"mean distance, iterations {a}..{b}: {m.mean():.5f} (sd {m.std(ddof=1):.5f})")
    print(f"first repeated site at iteration: median {np.nanmedian(first_rep):.0f}, "
          f"range {np.nanmin(first_rep):.0f}-{np.nanmax(first_rep):.0f}")
    print(f"distinct sites after {NIT} iterations: mean {distinct.mean():.1f}, range {distinct.min()}-{distinct.max()}")
    print(summ.round(3).to_string(index=False))
    return per_it, spec, summ


def figures(per_it, spec, summ):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                         "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
                         "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight",
                         "font.family": "DejaVu Sans"})
    blue = "#1f4e79"

    fig, ax = plt.subplots(figsize=(3.5, 2.7))
    ax.plot(per_it.iteration, per_it.mean_dist, color=blue, lw=1.2, label=f"mean of {NSIM_LABEL} campaigns")
    ax.plot(per_it.iteration, 1 / per_it.iteration, ":", color="0.4", lw=1, label="even spacing, 1/n")
    ax.axhline(ELL, color="0.6", lw=0.8, ls="--", label="length scale, 1/16")
    ax.axhline(1 / (NG - 1), color="#b2182b", lw=0.8, ls="-.", label="grid step")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks([2, 10, 100, 1000]); ax.set_xticklabels(["2", "10", "100", "1k"])
    ax.set_yticks([0.001, 0.01, 0.1, 1]); ax.set_yticklabels(["0.001", "0.01", "0.1", "1"]); ax.minorticks_off()
    ax.set_xlabel("iteration n"); ax.set_ylabel("distance to nearest earlier site")
    ax.set_title("Spacing follows 1/n for about 40 sites")
    ax.legend(loc="lower left"); ax.margins(0.04)
    fig.savefig("gp_maxvar_mean_distance.png"); plt.close(fig)

    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=1.0))
    for c, n in zip(plt.cm.Blues(np.linspace(0.35, 1.0, len(N_SPECTRA))), N_SPECTRA):
        k, S = spec[n]
        a.plot(k / n, S, color=c, lw=1.1, label=f"n = {n}")
    a.axhline(1, color="0.4", ls=":", lw=1, label="random")
    a.set_yscale("log"); a.set_yticks([0.1, 1, 10]); a.set_yticklabels(["0.1", "1", "10"]); a.minorticks_off()
    a.set_xlabel("frequency × mean spacing, k/n"); a.set_ylabel("structure factor S(k)")
    a.set_title("Low-frequency gap closes after n ≈ 40"); a.margins(0.03)
    a.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    b.plot(summ.n, summ.low_k_power, "-o", ms=3, color=blue, label="low-frequency power (k ≤ n/2)")
    b.plot(summ.n, summ.gap_cv, "--s", ms=3, color="0.45", label="gap variation (sd / mean)")
    b.axhline(1, color="0.4", ls=":", lw=1)
    b.set_xscale("log"); b.set_xticks([10, 100, 1000]); b.set_xticklabels(["10", "100", "1k"])
    b.set_yscale("log"); b.set_yticks([0.2, 0.5, 1, 2, 5]); b.set_yticklabels(["0.2", "0.5", "1", "2", "5"]); b.minorticks_off()
    b.set_ylim(0.12, 20)
    b.set_xlabel("sites measured, n"); b.set_ylabel("value (random sites = 1)")
    b.set_title("Ordered, random, clustered"); b.legend(loc="upper left"); b.margins(x=0.04)
    for ax_, letter in ((a, "a"), (b, "b")):
        ax_.text(-0.18, 1.02, letter, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig("gp_maxvar_transition.png"); plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nsim", type=int, default=100)
    ap.add_argument("--runs", default=None, help="stored campaigns to reuse in place of a new simulation")
    args = ap.parse_args()
    if args.runs:
        z = np.load(args.runs)
        D, P = z["D"], z["P"]
    else:
        D, P = simulate(args.nsim)
        np.savez_compressed("gp_maxvar_runs.npz", D=D, P=P)
    NSIM_LABEL = len(P)
    figures(*analyse(D, P))
