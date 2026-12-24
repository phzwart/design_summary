"""The figures of the paper, drawn in one style (paper_style.py) from the result tables of the study scripts.

Each figure is a function; run without arguments to draw all, or name figures to draw some:
    python simulations/50_paper_figures.py [curves cost gp levels_si ...]
Run from the folder that should receive the PNG files (the paper keeps them in jsr-paper/figures/).
Tables are read from results/. Illustrations that show one design (the overview grid, the staged search, the measured
maps) regenerate that design with the generators of the study scripts, copied unchanged at run time.
"""
import ast, pathlib, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
sys.path.insert(0, str(HERE))
import paper_style as ps
ps.apply()


def load_defs(script, names, extra=None):
    """Top-level functions and assignments of a study script, without running the study."""
    src = (HERE / script).read_text()
    mod = ast.parse(src)
    keep = [n for n in mod.body if (isinstance(n, ast.FunctionDef) and n.name in names)]
    ns = dict(np=np, pd=pd, **(extra or {}))
    exec(compile(ast.Module(body=keep, type_ignores=[]), script, "exec"), ns)
    return ns


def log_ticks(ax, axis, values, labels=None):
    loc = FixedLocator(values)
    a = ax.yaxis if axis == "y" else ax.xaxis
    a.set_major_locator(loc); a.set_minor_locator(NullLocator())
    (ax.set_yticklabels if axis == "y" else ax.set_xticklabels)(labels or [f"{v:g}" for v in values])


# ---------------------------------------------------------------------------------------------------------------
def curves():
    """Fig. 2: hit probability of a ball by dimension (a), and the limit after a scan without a hit (b)."""
    h = pd.read_csv(RES / "hit_curves_by_dimension.csv")
    e = pd.read_csv(RES / "null_scan_exclusion.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(ps.COL2, 2.35), gridspec_kw=dict(wspace=0.38))
    cols = ps.RAMP(6)
    a.axvspan(h.r.min() - 0.03, 0.577, color="#EFEFEF", lw=0, zorder=0)
    a.text(0.08, 0.97, "exact for\n$d \\geq 2$", color=ps.GREY, fontsize=7, va="top")
    for d in range(1, 7):
        g = h[h.d == d]
        a.plot(g.r, g.hit_probability, "-o", color=cols[d - 1], ms=2.2, lw=1.0, label=f"{d}")
    a.legend(title="dimension $d$", loc="lower right", handlelength=1.2)
    a.set_xlim(0.05, 1.12); a.set_ylim(-0.02, 1.09)
    a.set_xlabel("ball radius, in units of $r_\\mathrm{P}$"); a.set_ylabel("probability that the ball holds a site")
    a.set_title("Reaching a ball, one to six dimensions")
    ps.letter(a, "a", dx=-0.17, dy=1.03)
    conf = [("90", 0), ("95", 1), ("99", 2)]
    cb = ps.RAMP(3)
    for c, (lab, k) in zip(cb, conf):
        g = e[e[f"n_upper_{lab}"] >= 1]
        b.plot(g.radius, g[f"n_upper_{lab}"], color=c, lw=1.1, label=f"{lab} %")
    b.legend(title="confidence", loc="upper right")
    b.axhline(1, color=ps.GREY, lw=0.6, ls=":")
    b.text(0.06, 1.1, "one disc", color=ps.GREY, fontsize=7, ha="left", va="bottom")
    b.set_yscale("log"); b.set_ylim(0.8, 400); log_ticks(b, "y", [1, 10, 100])
    b.set_xlim(0.05, 1.05)
    b.set_xlabel("disc radius, in units of $r_\\mathrm{P}$")
    b.set_ylabel("discs a scan without a hit leaves possible")
    b.set_title("What a scan without a hit rules out (2D)")
    ps.letter(b, "b", dx=-0.2, dy=1.03)
    fig.savefig("hit_curves_and_exclusion.png")
    return fig


def cost():
    """Fig. 5: cost of a staged search: site law (a), stages (b), rim constant (c), share measured (d)."""
    t = pd.read_csv(RES / "staged_search_ratio_law.csv")
    rl = pd.read_csv(RES / "rim_sine_levels.csv"); rs = pd.read_csv(RES / "rim_sine_summary.csv")
    fig, axs = plt.subplots(1, 4, figsize=(ps.COL2, 2.2), gridspec_kw=dict(wspace=0.55))
    a, b, c, d = axs
    sweeps = list(dict.fromkeys(t.sweep))
    mk = ["o", "s", "^"]; cc = [ps.CAT["blue"], ps.CAT["orange"], ps.CAT["grey"]]
    lim = [50, 1000]
    a.plot(lim, lim, color=ps.GREY, lw=0.6, ls=":")
    labs = ["number of stages", "split over two", "two equal stages"]
    for s, m, c_, lab_ in zip(sweeps, mk, cc, labs):
        g = t[t.sweep == s]
        a.plot(g.law_with_rim, g.sites, m, color=c_, ms=4, mec="white", mew=0.4, label=lab_)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(*lim); a.set_ylim(*lim)
    log_ticks(a, "x", [100, 300, 1000], ["100", "300", "1000"]); log_ticks(a, "y", [100, 300, 1000], ["100", "300", "1000"])
    a.set_xlabel("sites from the site law"); a.set_ylabel("sites measured")
    a.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.0)
    a.set_title("Site law"); ps.letter(a, "a", dx=-0.3, dy=1.08)
    g = t[t.sweep == sweeps[0]].sort_values("levels")
    st = g.levels.values - 1
    b.plot(st, g.sites, "-o", color=ps.CAT["blue"], ms=3.5, label="measured")
    b.plot(st, g.law_with_rim, "--", color=ps.INK, lw=0.8, label="site law")
    full = g.full_grid_sites.mean()
    b.text(st.max() + 0.25, 1050, f"full design {full/1000:.0f}k", fontsize=7, color=ps.GREY, ha="right", va="bottom")
    b.set_yscale("log"); b.set_ylim(80, 1300); log_ticks(b, "y", [100, 300, 1000], ["100", "300", "1000"])
    b.set_xticks(st); b.set_xlim(st.min() - 0.3, st.max() + 0.3)
    b.set_xlabel("stages over an area ratio of 256"); b.set_ylabel("sites measured")
    b.legend(loc="center right", handletextpad=0.3)
    b.set_title("Stages"); ps.letter(b, "b", dx=-0.3, dy=1.08)
    for lr, lab, c_, m in ((2.0, "2", ps.CAT["grey"], "o"), (np.sqrt(2), "√2", ps.CAT["blue"], "s")):
        g = rl[np.isclose(rl.level_ratio, lr)]
        c.plot(g.wavelength_over_distance, g.rim_constant, m, color=c_, ms=2.2, alpha=0.7, mew=0, label=f"ratio {lab}")
        c.axhline(g.rim_expected.iloc[0], color=c_, lw=0.8, ls="--")
    c.set_xscale("log"); log_ticks(c, "x", [1, 10, 100])
    c.set_ylim(0, 0.85); c.set_xlabel("period of the edge, in $r_\\mathrm{P}$"); c.set_ylabel("rim constant")
    c.legend(loc="lower right", handletextpad=0.1, markerscale=1.6)
    c.set_title("Rim along a sine edge"); ps.letter(c, "c", dx=-0.3, dy=1.08)
    for lad, lab, c_, m in (("ratio 2", "2", ps.CAT["grey"], "o"), ("ratio sqrt(2)", "√2", ps.CAT["blue"], "s")):
        g = rs[(rs.ladder == lad) & np.isclose(rs.amplitude, 0.1)].sort_values("perimeter")
        d.plot(g.perimeter, g.share_measured, "-" + m, color=c_, ms=3, label=f"ratio {lab}")
    d.axhline(0.5, color=ps.GREY, lw=0.6, ls=":")
    d.text(1.05, 0.503, "foreground area", color=ps.GREY, fontsize=7, va="bottom")
    d.set_xscale("log"); log_ticks(d, "x", [1, 3, 10, 30])
    d.set_ylim(0.49, 0.6); d.set_xlabel("boundary length"); d.set_ylabel("share of finest sites measured")
    d.set_title("Cost grows with the edge"); ps.letter(d, "d", dx=-0.3, dy=1.08)
    fig.savefig("staged_search_cost.png")
    return fig


def gp():
    """Fig. 6: sites chosen by posterior variance (a, b) and free placement against the bound (c)."""
    md = pd.read_csv(RES / "gp_maxvar_mean_distance.csv")
    tr = pd.read_csv(RES / "gp_maxvar_transition_summary.csv")
    fs = pd.read_csv(RES / "free_sampler_bound.csv")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(ps.COL2, 2.25), gridspec_kw=dict(wspace=0.55))
    a.plot(tr.n, tr.low_k_power, "-", color=ps.CAT["blue"], lw=1.1)
    a.axhline(1, color=ps.GREY, lw=0.6, ls=":"); a.text(tr.n.min(), 1.08, "uniform random", color=ps.GREY, fontsize=7, ha="left", va="bottom")
    a.set_xscale("log"); a.set_yscale("log")
    log_ticks(a, "x", [10, 100, 1000]); log_ticks(a, "y", [0.2, 0.5, 1, 2, 5])
    a.set_xlabel("sites placed"); a.set_ylabel("$S(k)$ at low wavenumber")
    a.set_title("Variance places blue noise first"); ps.letter(a, "a", dx=-0.3, dy=1.06)
    b.plot(tr.n, tr.share_repeats, "-", color=ps.CAT["vermillion"], lw=1.1)
    b.set_xscale("log"); b.set_ylim(-0.02, 1.02); log_ticks(b, "x", [10, 100, 1000])
    b.set_xlabel("sites placed"); b.set_ylabel("share of runs that repeat a site")
    b.set_title("Until sites repeat"); ps.letter(b, "b", dx=-0.3, dy=1.06)
    order = [("Poisson-disk ladder", ps.CAT["blue"], "-"), ("farthest point", ps.CAT["sky"], "--"),
             ("uniform random", ps.CAT["grey"], "-"), ("random walk", ps.CAT["vermillion"], "-")]
    bd = fs.groupby("n").bound.first()
    c.plot(bd.index, np.minimum(bd.values, 1), color=ps.INK, lw=0.9, ls=(0, (2, 1.5)), label="bound")
    for s, col, ls in order:
        g = fs[fs.strategy == s]
        c.plot(g.n, g.hit_mean, ls, color=col, lw=1.1, label=s)
    c.set_xscale("log"); c.set_yscale("log"); log_ticks(c, "x", [1, 10, 100, 700])
    log_ticks(c, "y", [0.001, 0.01, 0.1, 1], ["0.001", "0.01", "0.1", "1"])
    c.set_xlabel("measurements, $N$"); c.set_ylabel("probability that a disc is hit")
    c.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.04), handlelength=1.6, handletextpad=0.4, labelspacing=0.25, fontsize=7)
    c.set_title("Placement against the bound"); ps.letter(c, "c", dx=-0.3, dy=1.06)
    fig.savefig("variance_and_free_placement.png")
    return fig


def levels_si():
    """SI figure: limit after a scan without a hit for each level of a nested design."""
    e = pd.read_csv(RES / "exclusion_by_level.csv")
    fig, ax = plt.subplots(figsize=(ps.COL1, 2.3))
    lv = sorted(e.level.unique()); cols = ps.RAMP(len(lv))[::-1]
    for l, c in zip(lv, cols):
        g = e[e.level == l]
        g = g[g.n_upper_95 >= 1]
        ax.plot(g.radius, g.n_upper_95, color=c, lw=1.1, label=f"{g.min_distance.iloc[0]:.2f}")
    ax.axhline(1, color=ps.GREY, lw=0.6, ls=":")
    ax.set_yscale("log"); ax.set_ylim(0.8, 4000); log_ticks(ax, "y", [1, 10, 100, 1000], ["1", "10", "100", "1000"])
    ax.set_xlabel("disc radius, in units of the coarsest minimum distance")
    ax.set_ylabel("discs left possible (95 %)")
    ax.legend(title="minimum distance\nof the level", loc="upper right")
    fig.savefig("exclusion_by_level.png")
    return fig


def dimension():
    """Staged search on nested balls by dimension: sites against the overlap-volume prediction (a), saving (b)."""
    t = pd.read_csv(RES / "staged_balls_by_dimension.csv"); t = t[np.isclose(t.c, 1.25)]
    fig, (a, b) = plt.subplots(1, 2, figsize=(ps.COL1, 1.95), gridspec_kw=dict(left=0.14, right=0.99, top=0.9, bottom=0.19, wspace=0.42))
    a.axhline(176, color=ps.GREY, lw=0.8, ls="--", label="volumes alone")
    a.plot(t.d, t.predicted_sites, "-", color=ps.INK, lw=1, label="with the rim")
    a.errorbar(t.d, t.sites, yerr=1.96*t.sites_se, fmt="o", color=ps.CAT["blue"], ms=3.8, lw=0.8, label="simulated")
    a.set_ylim(0, 690); a.set_yticks([0, 200, 400, 600]); a.set_ylabel("sites measured"); a.legend(loc="upper left", handletextpad=0.5, labelspacing=0.2)
    b.plot(t.d, t.saving_by_volume_alone, "--", color=ps.GREY, lw=0.8)
    b.errorbar(t.d, t.saving, yerr=[t.saving - t.saving_low, t.saving_high - t.saving], fmt="o", color=ps.CAT["blue"], ms=3.8, lw=0.8)
    b.set_ylim(0, 45); b.set_yticks([0, 10, 20, 30, 40]); b.set_ylabel("saving, fold")
    for q, l in zip((a, b), "ab"): q.set_xticks(range(2, 7)); q.set_xlim(1.6, 6.4); q.set_xlabel("dimension $d$"); ps.letter(q, l, dx=-0.3, dy=1.03)
    fig.savefig("staged_search_dimension.png")
    return fig


def mirror():
    """Alignment of a mirror pair in six dimensions: one split landscape, volumes, hit rates, scans that find both pieces."""
    import kb_optics as KB
    fam = pd.read_csv(RES / "mirror_family.csv"); hit = pd.read_csv(RES / "mirror_hit_rates.csv"); two = pd.read_csv(RES / "mirror_two_pieces.csv")
    with np.load(RES / "mirror_family.npz") as z: Z = {k: z[k] for k in ("height_h", "height_v", "gain", "offset")}
    names = {"polishing": "polish-\ning", "mount and heat": "mount,\nheat", "all sources": "all\nsources"}
    fig, (a, b, c, d) = plt.subplots(1, 4, figsize=(ps.COL2, 1.9), gridspec_kw=dict(left=0.055, right=0.995, top=0.86, bottom=0.2, wspace=0.5, width_ratios=[1, 1.25, 1, 1]))
    i = int(np.flatnonzero((fam.family == "mount and heat") & (fam.member == 23))[0]); r = fam.iloc[i]          # one landscape
    f = KB.Flux(dict(hh=Z["height_h"][i], hv=Z["height_v"][i], act=dict(gain=Z["gain"][i], offset=Z["offset"][i])))
    g = np.linspace(0, 1, 161); X, Y = np.meshgrid(g, g); U = np.tile([r[f"peak_u{k}"] for k in range(1, 7)], (X.size, 1))
    U[:, 3], U[:, 5] = X.ravel(), Y.ravel(); F = f(U).reshape(X.shape) / r.peak_flux
    a.contourf(X, Y, F, levels=[0.5, 0.7, 0.9, 1.01], colors=ps.LEVELS)
    a.contour(X, Y, F, levels=[0.5, 0.7, 0.9], colors=ps.INK, linewidths=0.4)
    a.set(xlim=(0, 1), ylim=(0, 1), xlabel="pitch, second mirror", ylabel="bending, second mirror"); a.set_xticks([0, .5, 1]); a.set_yticks([0, .5, 1])
    for sp in ("top", "right"): a.spines[sp].set_visible(True)
    a.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=k, ec=ps.INK, lw=0.4) for k in ps.LEVELS], labels=["0.5", "0.7", "0.9"], title="level", loc="lower center", bbox_to_anchor=(0.5, 1.0),
             ncol=3, columnspacing=0.8, handletextpad=0.4, handlelength=0.9, handleheight=0.9, borderaxespad=0.1)
    rng = np.random.default_rng(0)                                                                               # volumes
    for x, n in enumerate(names):
        for k, lev in enumerate((0.5, 0.7, 0.9)):
            v = fam.loc[fam.family == n, f"volume_{lev}"].values; xs = x + (k - 1)*0.27
            b.plot(xs + rng.uniform(-.09, .09, len(v)), v, "o", ms=1.6, mew=0.2, mec=ps.INK, color=ps.LEVELS[k], zorder=2)
            b.plot([xs - .12, xs + .12], [np.median(v)]*2, color=ps.INK, lw=1.4, zorder=3)
    b.set_yscale("log"); b.set_ylim(2e-6, 0.4); log_ticks(b, "y", [1e-5, 1e-4, 1e-3, 1e-2, 1e-1], ["$10^{-5}$", "$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "$10^{-1}$"])
    b.set_xticks(range(3)); b.set_xticklabels(names.values()); b.set_ylabel("share of the domain"); b.set_xlim(-.5, 2.5)
    h = hit[(hit.design == "hard core") & (hit.level == 0.9)]                                                    # hit rates
    for (n, col, mk) in zip(names, (ps.CAT["blue"], ps.CAT["vermillion"], ps.CAT["green"]), "os^"):
        m = h[h.family == n].groupby("box_edge")[["N", "hit", "matched_binomial"]].mean()
        c.plot(m.N, m.matched_binomial, color=col, lw=1); c.plot(m.N, m.hit, mk, color=col, ms=3.8, label=n)
    c.legend(loc="lower right", bbox_to_anchor=(1.04, 0), handlelength=0.8, handletextpad=0.3, labelspacing=0.2, borderaxespad=0); c.set_ylabel("hit rate, level 0.9")
    t = two[two.design == "hard core"].groupby(two.N.round())[["hit", "both"]].mean()                            # pieces
    d.plot(t.index, t.hit, "o-", color=ps.INK, label="region hit"); d.plot(t.index, t.both, "s--", color=ps.CAT["vermillion"], label="both pieces hit")
    d.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), handlelength=1.6, labelspacing=0.15, borderaxespad=0.1); d.set_ylabel("share of scans")
    for q in (c, d):
        q.set_xscale("log"); q.set_xlim(240, 11000); q.set_ylim(0, 1.03); q.set_yticks([0, .25, .5, .75, 1]); log_ticks(q, "x", [300, 1000, 3000, 8000], ["300", "1000", "3000", "8000"]); q.set_xlabel("sites")
    for q, l in zip((a, b, c, d), "abcd"): ps.letter(q, l, dx=-0.14, dy=1.04)
    fig.savefig("mirror_alignment.png")
    return fig


FIGS = {"curves": curves, "cost": cost, "dimension": dimension, "gp": gp, "levels_si": levels_si}


# ---------------------------------------------------------------------------------------------------------------
def _script_part(script, start, stop):
    """Source lines of a study script from the first line that starts with `start` up to the line that starts with `stop`."""
    lines = (HERE / script).read_text().split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith(start))
    j = next(k for k, l in enumerate(lines) if l.startswith(stop) and k > i)
    return "\n".join(lines[i:j])


def overview():
    """Fig. 1: reaching a feature (a), the rim of a staged search (b), what a scan without a hit leaves (c).
    The design, layout and seeds are those of script 10; miss probabilities are read from its table."""
    from collections import defaultdict
    from scipy.spatial import cKDTree, Delaunay
    from scipy.signal import fftconvolve
    from matplotlib.patches import Circle
    from matplotlib.colors import LinearSegmentedColormap
    ns = dict(np=np, pd=pd, cKDTree=cKDTree, defaultdict=defaultdict, sys=sys, pathlib=pathlib,
              __file__=str(HERE / "10_overview_figure.py"))
    exec(_script_part("10_overview_figure.py", "rng = np.random.default_rng", "# ---- probability that one inclusion"), ns)
    exec(_script_part("10_overview_figure.py", "def pd_add(", "fs = pd.read_csv"), ns)
    mp = pd.read_csv(RES / "design_overview_miss_probabilities.csv")
    rows = ["point probe", "finite probe, graded response", "complex shapes, same probe"]
    sizes = [s for s, _ in ns["SIZES"]]
    MISS_P = {(i, j): float(mp[(mp.row == rows[i]) & (mp.column == sizes[j])].P_miss.iloc[0]) for i in range(3) for j in range(3)}
    fmt = lambda m: "P(miss) < 0.001" if m < 0.001 else f"P(miss) = {m:.2f}" if m >= 0.095 else f"P(miss) = {m:.3f}"
    W, H, PAD, HGRID, WPROBE = ns["W"], ns["H"], ns["PAD"], ns["HGRID"], ns["WPROBE"]
    sites, GX, GY, gx, gy, kern, phi, place, LAYOUT = (ns[k] for k in ("sites", "GX", "GY", "gx", "gy", "kern", "phi", "place", "LAYOUT"))
    cmap = LinearSegmentedColormap.from_list("resp", ["#F3EFF8", "#9E9AC8", "#54278F"])
    fig = plt.figure(figsize=(ps.COL2, 4.25))
    gsa = fig.add_gridspec(3, 3, left=0.075, right=0.665, top=0.92, bottom=0.2, wspace=0.04, hspace=0.04)
    axes = np.array([[fig.add_subplot(gsa[i, j]) for j in range(3)] for i in range(3)])
    titles = ["Large: always hit", "Middle: up to three sites", "Small: at most one site"]
    rowlab = ["Point probe", "Finite probe,\ngraded response", "Complex shapes,\nsame probe"]
    im = None; keep = []
    for i in range(3):
        for j in range(3):
            ax = axes[i, j]; gen, n, clear, want = LAYOUT[(i, j)]
            if i == 1: shapes = keep[j]
            else: shapes = place(gen, n, clear, want)
            if i == 0: keep.append(shapes)
            mask = np.zeros_like(GX, bool)
            for discs in shapes:
                for (x, y, r) in discs: mask |= (GX - x)**2 + (GY - y)**2 <= r*r
            idx = (np.clip(((sites[:, 1] + PAD)/HGRID).round().astype(int), 0, len(gy) - 1),
                   np.clip(((sites[:, 0] + PAD)/HGRID).round().astype(int), 0, len(gx) - 1))
            if i == 0:
                for discs in shapes:
                    hit = any(np.hypot(*(sites - d[:2]).T).min() <= d[2] for d in discs)
                    for (x, y, r) in discs:
                        ax.add_patch(Circle((x, y), r, fc=ps.LEVELS[1] if hit else ps.MISSED, ec="none", alpha=0.8, zorder=1))
                inside = mask[idx]
                ax.scatter(*sites[~inside].T, s=3, c=ps.INK, lw=0, zorder=3)
                ax.scatter(*sites[inside].T, s=14, c=ps.HIT, ec=ps.INK, lw=0.5, zorder=4)
            else:
                wf = phi(fftconvolve(mask.astype(float), kern, mode="same"))
                im = ax.imshow(np.ma.masked_less(wf, 0.004), extent=(gx[0] - HGRID/2, gx[-1] + HGRID/2, gy[0] - HGRID/2, gy[-1] + HGRID/2),
                               origin="lower", cmap=cmap, vmin=0, vmax=1, zorder=1, interpolation="bilinear")
                ax.contour(GX, GY, mask.astype(float), levels=[0.5], colors=ps.INK, linewidths=0.5, zorder=2)
                wi = wf[idx]
                for (x, y), w_ in zip(sites, wi):
                    on = w_ > 0.004
                    ax.add_patch(Circle((x, y), WPROBE, fc="none", ec=ps.INK if on else "#A0A0A0", lw=0.7 if on else 0.3, zorder=3))
                ax.scatter(*sites.T, s=1.5, c=ps.INK, lw=0, zorder=4)
            ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ps.frame_box(ax)
            ax.text(0.98, 0.03, fmt(MISS_P[(i, j)]), transform=ax.transAxes, ha="right", va="bottom", fontsize=7, zorder=8,
                    bbox=dict(fc="white", ec="none", pad=1.0, alpha=0.9))
            if i == 0: ax.set_title(titles[j])
            if j == 0: ax.set_ylabel(rowlab[i], labelpad=3)
    ax = axes[0, 0]; ax.plot([0.25, 1.25], [0.3, 0.3], color=ps.INK, lw=1.4, solid_capstyle="butt", zorder=6)
    ax.text(1.35, 0.3, "$r_\\mathrm{P}$", va="center", ha="left", fontsize=7, zorder=6)
    ps.letter(axes[0, 0], "a", dx=-0.04, dy=1.1)
    mk = lambda **k: plt.Line2D([], [], ls="", **k)
    h = [mk(marker="o", ms=4.5, mfc=ps.HIT, mec=ps.INK, mew=0.5, label="site inside a feature"),
         mk(marker="s", ms=6, mfc=ps.LEVELS[1], mec="none", label="feature hit"),
         mk(marker="s", ms=6, mfc=ps.MISSED, mec="none", label="feature missed"),
         mk(marker="o", ms=6, mfc="none", mec=ps.INK, mew=0.7, label="probe overlapping a feature")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.07, 0.185), ncol=2, handletextpad=0.3, columnspacing=1.0)
    cax = fig.add_axes([0.5, 0.115, 0.16, 0.022])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_ticks([0, 0.5, 1]); cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=7, length=2); cb.set_label("detection probability of a\nprobe centred here", fontsize=7, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    # (b) rim of a staged search, as in script 10 part (b)
    re_ = np.random.default_rng(20261223); pd_add = ns["pd_add"]
    LE, WIN0, WIN1 = 10.0, 2.0, 8.0
    pe = pd_add(np.empty((0, 2)), LE, 1.0, re_); n0 = len(pe); pe = pd_add(pe, LE, 0.5, re_)
    cen = np.array([[4.3, 5.4], [5.6, 4.4], [5.2, 5.9]]); rad = np.array([1.55, 1.35, 1.0])
    inside = lambda X: (np.hypot(X[:, None, 0] - cen[None, :, 0], X[:, None, 1] - cen[None, :, 1]) < rad[None]).any(1)
    fg = inside(pe); ip, ind = Delaunay(pe).vertex_neighbor_vertices
    meas = np.zeros(len(pe), bool); meas[:n0] = True; front = np.flatnonzero(meas & fg)
    while len(front):
        cand = np.unique(np.concatenate([ind[ip[i]:ip[i + 1]] for i in front])); new = cand[~meas[cand]]; meas[new] = True; front = new[fg[new]]
    XR, WR = 0.745, 0.234                         # right column: left edge and width, shared by (b) and (c)
    axb = fig.add_axes([XR, 0.92 - WR * ps.COL2 / 4.25, WR, WR * ps.COL2 / 4.25])   # square, top on the grid top
    g_ = np.linspace(WIN0, WIN1, 400); G = np.stack(np.meshgrid(g_, g_), -1).reshape(-1, 2)
    axb.contourf(g_, g_, inside(G).reshape(400, 400).astype(float), levels=[0.5, 1.5], colors=[ps.LEVELS[0]], zorder=1)
    axb.contour(g_, g_, inside(G).reshape(400, 400).astype(float), levels=[0.5], colors=[ps.LEVELS[2]], linewidths=0.6, zorder=1)
    fine = np.arange(len(pe)) >= n0
    axb.scatter(*pe[fine & ~meas].T, s=2, c=ps.SKIPPED, lw=0, zorder=2)
    axb.scatter(*pe[~fine].T, s=7, c=ps.EARLIER, lw=0, zorder=3)
    axb.scatter(*pe[fine & meas].T, s=7, c=ps.MEASURED, ec=ps.INK, lw=0.2, zorder=4)
    axb.set_xlim(WIN0, WIN1); axb.set_ylim(WIN0, WIN1); axb.set_aspect("equal"); ps.frame_box(axb)
    axb.set_title("Sites spent along the edge")
    hk = [mk(marker="o", ms=3.5, mfc=c_, mec="none", label=l_) for c_, l_ in
          ((ps.EARLIER, "coarse level"), (ps.MEASURED, "fine level, measured"), (ps.SKIPPED, "fine level, skipped"))]
    axb.legend(handles=hk, loc="upper left", bbox_to_anchor=(-0.02, -0.01), handletextpad=0.1, labelspacing=0.2, borderaxespad=0)
    ps.letter(axb, "b", dx=-0.29, dy=1.08)
    # (c) share of scans without a hit, from script 22's table
    nsx = pd.read_csv(RES / "null_scan_by_number_present.csv")
    p_hit = nsx.p_hit.iloc[0]; n_left = int(nsx[nsx.null_share >= 0.05].n_present.max())
    axc = fig.add_axes([XR, 0.2, WR, 0.17])   # bottom on the grid bottom
    axc.axvspan(n_left + 0.5, nsx.n_present.max() + 0.8, color="#EDEDED", lw=0, zorder=0)
    axc.axhline(0.05, color=ps.GREY, lw=0.6, ls=":")
    axc.plot(nsx.n_present, (1 - p_hit)**nsx.n_present, color=ps.HIT, lw=1.1, label="$(1-p)^n$", zorder=2)
    axc.plot(nsx.n_present, nsx.null_share, "o", ms=2.2, color=ps.INK, label="simulation", zorder=3)
    axc.set_yscale("log"); axc.set_ylim(0.004, 1.3); log_ticks(axc, "y", [0.01, 0.1, 1], ["0.01", "0.1", "1"])
    axc.set_xlim(0.2, nsx.n_present.max() + 0.8); axc.set_xticks([1, 10, 20])
    axc.text(n_left + 1, 0.4, "ruled out\nat 95 %", fontsize=7, color=ps.GREY, va="center")
    axc.text(1, 0.058, "5 %", fontsize=7, color=ps.GREY, va="bottom")
    axc.set_xlabel("features present, $n$"); axc.set_ylabel("scans without a hit")
    axc.legend(loc="lower left", bbox_to_anchor=(-0.02, -0.04), handletextpad=0.3, labelspacing=0.15)
    axc.set_title(f"At most {n_left} left")
    ps.letter(axc, "c", dx=-0.29, dy=1.12)
    fig.savefig("design_overview.png")
    return fig


FIGS["overview"] = overview



# ---------------------------------------------------------------------------------------------------------------
def _replay_example(script, stop_marker="R = pd.DataFrame(recs)"):
    """Run the study script's replay for its first design only (same seed); its tables go to a scratch folder."""
    import tempfile, types, os
    src = (HERE / script).read_text().split("\n")
    i = next(k for k, l in enumerate(src) if l.startswith("rng = np.random"))
    j = next(k for k, l in enumerate(src) if l.startswith(stop_marker))
    code = "\n".join(l for l in src[i:j] if not l.lstrip().startswith("print(")).replace("NDES = 200", "NDES = 1")
    from collections import defaultdict
    from scipy.spatial import cKDTree, Delaunay
    from scipy import ndimage as ndi
    ns = dict(np=np, pd=pd, defaultdict=defaultdict, cKDTree=cKDTree, Delaunay=Delaunay, ndi=ndi, pathlib=pathlib,
              sys=types.SimpleNamespace(argv=[script]), __file__=str(HERE / script))
    here = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        try: exec(code, ns)
        finally: os.chdir(here)
    return ns


def staged():
    """Fig. 4: one staged search on a hierarchical design (design and seed of script 14)."""
    from collections import defaultdict
    from scipy.spatial import cKDTree, Delaunay
    from matplotlib.patches import Circle
    ns = dict(np=np, pd=pd, defaultdict=defaultdict, cKDTree=cKDTree, Delaunay=Delaunay)
    exec(_script_part("14_staged_search_figure.py", "rng = np.random", "plt.rcParams.update"), ns)
    code = _script_part("14_staged_search_figure.py", "thr = lambda", "HALF = 2.6")
    exec(code, ns)
    pts, nlev, meas_at, world, c = (ns[k] for k in ("pts", "nlev", "meas_at", "world", "c"))
    HALF = 2.6
    fig, axes = plt.subplots(1, 4, figsize=(ps.COL2, 2.25), gridspec_kw=dict(wspace=0.05, left=0.01, right=0.99, top=0.84, bottom=0.2))
    RULE = ["Level 0: all sites", "Level 1: neighbours of hits\nin the outer shape", "Level 2: neighbours of hits\nin the outer shape",
            "Level 3: neighbours of hits\nin the middle shape"]
    for l, ax in enumerate(axes):
        for m, discs in enumerate(world):
            for (x, y, r) in discs: ax.add_patch(Circle((x, y), r, fc=ps.LEVELS[m], ec="none", zorder=1 + m))
        lvl = np.arange(len(pts)) < nlev[l]; sz = [12, 8, 5, 2.6][l]
        k = lvl & (meas_at < 0); ax.scatter(*pts[k].T, s=sz*0.5, c=ps.SKIPPED, lw=0, zorder=5)
        k = (meas_at >= 0) & (meas_at < l); ax.scatter(*pts[k].T, s=sz, c=ps.EARLIER, lw=0, zorder=6)
        k = meas_at == l; ax.scatter(*pts[k].T, s=sz*1.5, c=ps.MEASURED, ec=ps.INK, lw=0.2, zorder=7)
        ax.set_xlim(c[0] - HALF, c[0] + HALF); ax.set_ylim(c[1] - HALF, c[1] + HALF); ax.set_aspect("equal"); ps.frame_box(ax)
        n_new = int((meas_at == l).sum()); n_tot = int(((meas_at >= 0) & (meas_at <= l)).sum())
        ax.set_title(RULE[l], fontsize=7, linespacing=1.0)
        ax.text(0.5, -0.04, f"{n_new} new; {n_tot} of {nlev[l]} measured", transform=ax.transAxes, ha="center", va="top", fontsize=7)
    ax = axes[0]; ax.plot([c[0] - HALF + 0.2, c[0] - HALF + 1.2], [c[1] + HALF - 0.3]*2, color=ps.INK, lw=1.2, solid_capstyle="butt", zorder=9)
    ax.text(c[0] - HALF + 1.3, c[1] + HALF - 0.3, "$r_\\mathrm{P}$, level 0", va="center", fontsize=7, zorder=9)
    mk = lambda **k: plt.Line2D([], [], ls="", **k)
    h = [mk(marker="o", ms=4, mfc=ps.MEASURED, mec=ps.INK, mew=0.2, label="measured at this level"),
         mk(marker="o", ms=3.5, mfc=ps.EARLIER, mec="none", label="measured earlier"),
         mk(marker="o", ms=3, mfc=ps.SKIPPED, mec="none", label="left unmeasured"),
         mk(marker="s", ms=6, mfc=ps.LEVELS[0], mec="none", label="outer shape"),
         mk(marker="s", ms=6, mfc=ps.LEVELS[1], mec="none", label="middle shape"),
         mk(marker="s", ms=6, mfc=ps.LEVELS[2], mec="none", label="innermost shape")]
    fig.legend(handles=h, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.02), handletextpad=0.2, columnspacing=1.0)
    fig.savefig("staged_search_example.png")
    return fig


def sizeshape():
    """Fig. 3: sites at spacing r_P with a blob and a streak of equal area (a); chance of being found against area (b)."""
    from scipy.spatial import cKDTree
    from matplotlib.patches import Circle
    ns = dict(np=np, pd=pd, cKDTree=cKDTree, pathlib=pathlib, __file__=str(HERE / "38_detection_size_shape_figure.py"))
    exec(_script_part("38_detection_size_shape_figure.py", "RES = pathlib", "plt.rcParams.update"), ns)
    S, D, RHO, pts, rd, tube = (ns[k] for k in ("S", "D", "RHO", "pts", "rd", "tube"))
    W, H, AH, B0 = ps.COL1, 1.95, 1.4, 0.42       # inches: figure, axes height, axes bottom; (a) square, (b) as tall
    fig = plt.figure(figsize=(W, H))
    X0 = 0.045                                       # room for letter a
    a = fig.add_axes([X0, B0 / H, AH / W, AH / H])
    b = fig.add_axes([(X0 * W + AH + 0.62) / W, B0 / H, (W - X0 * W - AH - 0.62 - 0.03) / W, AH / H])
    a.scatter(pts[:, 0], pts[:, 1], s=3, c=ps.INK, lw=0)
    a.add_patch(Circle((2.6, 6.4), rd, color=ps.CAT["blue"], lw=0, alpha=0.9))
    a.plot(tube[:, 0] + 6.2, tube[:, 1] + 2.6, color=ps.CAT["vermillion"], lw=1.8, solid_capstyle="round")
    a.plot([0.6, 1.6], [0.45, 0.45], color=ps.INK, lw=1.2, solid_capstyle="butt"); a.text(1.75, 0.45, "$r_\\mathrm{P}$", va="center", fontsize=7)
    a.text(2.6, 6.4 + rd + 0.25, "blob", color=ps.CAT["blue"], ha="center", va="bottom", fontsize=7,
           bbox=dict(fc="white", ec="none", pad=0.3))
    a.text(5.4, 6.9, "streak", color=ps.CAT["vermillion"], ha="right", va="center", fontsize=7, bbox=dict(fc="white", ec="none", pad=0.3))
    a.set_xlim(0, 9); a.set_ylim(0, 9); a.set_aspect("equal"); ps.frame_box(a)
    a.text(0.5, -0.04, "objects of equal area", transform=a.transAxes, ha="center", va="top")
    col = {"disc": ps.CAT["blue"], "spaghetti": ps.CAT["vermillion"]}; lab = {"disc": "blob", "spaghetti": "streak"}
    mk = {"disc": "o", "spaghetti": "s"}
    for fam in ("disc", "spaghetti"):
        g = S[S.family == fam]
        b.plot(g.area, g.predicted, "-", color=col[fam], lw=1.0)
        b.plot(g.area, g.simulated, mk[fam], color=col[fam], ms=2.6, mfc="white", mew=0.7, label=lab[fam])
        lim = D[(D.family == fam) & (D.P == 0.9)].iloc[0].mu_sim / RHO
        b.plot([lim, lim], [0, 0.9], ":", color=col[fam], lw=0.8)
        b.text(lim * (0.93 if fam == "disc" else 1.07), 0.04, f"{lim:.1f}", color=col[fam], ha="right" if fam == "disc" else "left", fontsize=7)
    b.axhline(0.9, color=ps.GREY, lw=0.6, ls="--"); b.text(0.11, 0.92, "90 %", fontsize=7, color=ps.GREY, va="bottom")
    b.set_xscale("log"); b.set_xlim(0.1, 20); b.set_ylim(0, 1.03); log_ticks(b, "x", [0.1, 1, 10], ["0.1", "1", "10"])
    b.set_xlabel("area of the feature, in $r_\\mathrm{P}^2$"); b.set_ylabel("chance of being found")
    # colours name blob and streak as in (a); the key says what symbols and lines are
    hl = [plt.Line2D([], [], ls="", marker="o", ms=2.6, mfc="white", mec=ps.GREY, mew=0.7, label="simulation"),
          plt.Line2D([], [], color=ps.GREY, lw=1.0, label="binomial")]
    b.legend(handles=hl, loc="lower right", bbox_to_anchor=(1.03, 0.1), handletextpad=0.3, handlelength=1.2, labelspacing=0.2,
             frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, borderpad=0.2)
    b.set_title("A streak needs more area")
    ytop = (B0 + AH) / H + 0.035                     # both letters on one line, level with the titles
    for ax_, s_, x_ in ((a, "a", a.get_position().x0 - 0.012), (b, "b", b.get_position().x0 - 0.012)):
        fig.text(x_, ytop, s_, fontsize=9, fontweight="bold", ha="right", va="bottom")
    fig.savefig("detection_size_shape.png")
    return fig


from matplotlib.colors import LinearSegmentedColormap as _LSC
SITE_RAMP = _LSC.from_list("sites", ["#7F2704", "#D55E00", "#FDAE6B"])   # coarse (dark) to fine (light) measured sites
ISO = ["#6BAED6", "#2171B5", "#08306B"]                                   # isolines of levels 1, 2, 3


def _pist_found(ax, lev, B, lim, title):
    """Share of pistachio pieces of one level found, against area, with the stored predictions (script 35's bins)."""
    g = B[B.level == lev]; xm = np.sqrt(g.area_from * np.minimum(g.area_to, 2 * g.area_from))
    # band between the prediction for an isolated piece (floor) and for a piece linked to its neighbours (ceiling);
    # at the aromatic stage every aromatic piece links into one cluster, so that ceiling is 1 and is not drawn
    if lev == 3:
        ax.fill_between(xm, g.predicted_isolated, g.predicted, color=ps.CAT["blue"], alpha=0.15, lw=0)
        ax.plot(xm, g.predicted, "--", color=ps.CAT["blue"], lw=1.0, label="predicted: linked")
    ax.plot(xm, g.predicted_isolated, "-", color=ps.CAT["blue"], lw=1.0, label="predicted: isolated")
    ax.plot(xm, g.observed, "o", color=ps.MEASURED, ms=3, label="found")
    ax.axvline(lim[lev], color=ps.GREY, ls="--", lw=0.6)
    ax.text(lim[lev] * 1.08, 0.04, f"limit {lim[lev]:.0f}", color=ps.GREY, fontsize=7)
    ax.set_xscale("log"); ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel("piece area, in pixels of 10 µm"); ax.set_title(title)


def pistachio_aromatic_si():
    """Fig. S2: share of aromatic (level 2) pistachio pieces found against area, with the isolated-piece prediction."""
    B = pd.read_csv(RES / "ir_pistachio_hiposa_components_bins.csv"); Q = pd.read_csv(RES / "ir_pistachio_hiposa_components_summary.csv").iloc[0]
    lim = {2: Q.limit_area_aromatic_px, 3: Q.limit_area_strong_px}
    fig, ax = plt.subplots(figsize=(ps.COL1, 2.3))
    _pist_found(ax, 2, B, lim, "Pistachio stem: aromatic pieces (level 2)")
    ax.set_ylabel("share of pieces found"); ax.legend(loc="upper left", handletextpad=0.3, fontsize=7)
    fig.savefig("pistachio_aromatic_found.png")
    return fig


def maps():
    """Fig. 7: staged search on three measured maps (a-c) and the pistachio pieces it finds (d-f)."""
    from matplotlib.colors import ListedColormap
    from scipy import ndimage as ndi
    from scipy.spatial import Delaunay
    import types
    cm = ListedColormap(["#F2F2F2"] + ps.LEVELS)
    # one design per map, as the first design of each study script
    ex = []
    for script, title, bar in (("24_ir_map_staged_replay.py", "Microbialite", (10, "10 µm")),
                               ("30_ir_colony_staged_replay.py", "Colonies", (10, "50 µm"))):   # colony pixels are 5 µm
        ns = _replay_example(script)
        pts, lvl, meas, depth = ns["example"]
        ex.append(dict(title=title, D=ns["DEPTH"], pts=pts, meas=meas, stage=np.asarray(ns["T_LEVEL"])[np.asarray(lvl)], s0=7.0, s1=1.2, bar=bar))
    src = (HERE / "35_ir_pistachio_hiposa_components.py").read_text().split("\n")
    i = next(q for q, l in enumerate(src) if l.startswith("SPACINGS")); j = next(q for q, l in enumerate(src) if l.startswith("pred2_area"))
    code = "\n".join(l for l in src[i:j] if not l.lstrip().startswith("print(")).replace(
        'cache = pathlib.Path("hiposa_tile_32px.npz")', 'cache = RES / "hiposa_tile_32px.npz"')
    code += "\n" + _script_part("35_ir_pistachio_hiposa_components.py", "def staged(", "rng = np.random")
    ns = dict(np=np, pd=pd, ndi=ndi, Delaunay=Delaunay, sys=types.SimpleNamespace(argv=["35"]), pathlib=pathlib, RES=RES,
              __file__=str(HERE / "35_ir_pistachio_hiposa_components.py"))
    exec(code, ns)
    _, _, _, _, _, (pts, lvl, meas) = ns["staged"](np.random.default_rng(20261212))
    T = ns["T_LEVEL"]; stage = np.array([T[l] for l in lvl])
    ex.append(dict(title="Pistachio stem", D=ns["DEPTH"], pts=pts, meas=meas, stage=stage, s0=3.0, s1=0.06, bar=(50, "500 µm")))
    ratios = [e["D"].shape[1] / e["D"].shape[0] for e in ex]

    fig = plt.figure(figsize=(ps.COL2, 5.2))
    top = fig.add_gridspec(1, 3, left=0.01, right=0.93, top=0.88, bottom=0.535, width_ratios=ratios, wspace=0.3)
    bot = fig.add_gridspec(1, 2, left=0.14, right=0.86, top=0.36, bottom=0.075, wspace=0.12)
    # (a-c) the band that sets the levels in grey, the level boundaries as coloured isolines, and the measured sites
    zm = np.load(RES / "ir_map_band_maps.npz"); zc = np.load(RES / "ir_colony_band_maps.npz"); zp = np.load(RES / "ir_pistachio_band_maps.npz")
    arom = np.where(zp["valid"], zp["aromatic"], np.nan)
    BANDS_ = ((zm["amide2_height"], "amide II, 1500–1580 cm$^{-1}$"), (zc["amide2_height"], "amide II, 1500–1580 cm$^{-1}$"),
              (arom, "lignin, 1500–1520 cm$^{-1}$"))
    grey = _LSC.from_list("band", ["#FFFFFF", "#5A5A5A"]); grey.set_bad("#FFFFFF")
    for k, e in enumerate(ex):
        B_, band_ = BANDS_[k]; D = e["D"]; NY, NX = D.shape
        ax = fig.add_subplot(top[0, k])
        lo_, hi_ = np.nanpercentile(B_, [1, 99])
        im = ax.imshow(B_, cmap=grey, extent=(0, NX, NY, 0), vmin=lo_, vmax=hi_, interpolation="nearest")
        xc, yc = np.arange(NX) + 0.5, np.arange(NY) + 0.5
        lw0 = 0.45 if k == 2 else 0.9
        for lev in (1, 2, 3):
            ax.contour(xc, yc, (D >= lev).astype(float), levels=[0.5], colors=[ISO[lev - 1]], linewidths=lw0 * (0.8 + 0.2 * lev), zorder=2)
        p, m = e["pts"], e["meas"]
        for st in range(4):
            f_ = st / 3
            sel = m & (e["stage"] == st)
            ax.scatter(*p[sel].T, s=e["s0"] * (e["s1"] / e["s0"]) ** f_, c=[SITE_RAMP(f_)], lw=0, zorder=7 - st)
        ax.set_xlim(0, NX); ax.set_ylim(NY, 0); ax.set_aspect("equal"); ps.frame_box(ax)
        L_, lb_ = e["bar"]; x1 = NX - 0.04 * NX; y = NY - (0.12 if k == 2 else 0.05) * NY   # stem map: above the empty rows
        ax.plot([x1 - L_, x1], [y, y], color=ps.INK, lw=1.4, solid_capstyle="butt", zorder=9)
        ax.text(x1 - L_ / 2, y - 0.02 * NY, lb_, ha="center", va="bottom", fontsize=7, zorder=9,
                bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
        ax.set_title(f"{e['title']}\n{band_}\n{int(m.sum())} of {len(p)} sites measured", linespacing=1.1)
        cax = ax.inset_axes([1.03, 0.0, 0.05, 1.0]); cb = fig.colorbar(im, cax=cax)
        cb.ax.tick_params(labelsize=6.5, length=2); cb.outline.set_linewidth(0.4); cb.locator = matplotlib.ticker.MaxNLocator(3); cb.update_ticks()
        ps.letter(ax, "abc"[k], dx=-0.01, dy=1.02)
    mk = lambda **k: plt.Line2D([], [], ls="", **k)
    hh = [plt.Line2D([], [], color=ISO[i_], lw=0.9 * (0.8 + 0.2 * (i_ + 1)), label=f"level {i_ + 1}") for i_ in range(3)]
    for f_, ms_, l_ in ((0.0, 4.2, "measured: coarse stage"), (1 / 3, 3.4, "around level 1"), (2 / 3, 2.6, "around level 2"), (1.0, 1.9, "around level 3")):
        hh.append(mk(marker="o", ms=ms_, mfc=SITE_RAMP(f_), mec="none", label=l_))
    fig.legend(handles=hh, loc="upper center", ncol=7, bbox_to_anchor=(0.5, 0.515), columnspacing=0.9, handletextpad=0.3, handlelength=1.4)

    # (d, e) share of pistachio pieces found, from script 35's bins; (f) strong-aromatic pieces by crowding (script 38)
    B = pd.read_csv(RES / "ir_pistachio_hiposa_components_bins.csv"); Q = pd.read_csv(RES / "ir_pistachio_hiposa_components_summary.csv").iloc[0]
    lim = {2: Q.limit_area_aromatic_px, 3: Q.limit_area_strong_px}
    axe = fig.add_subplot(bot[0, 0]); axf = fig.add_subplot(bot[0, 1], sharey=axe)
    _pist_found(axe, 3, B, lim, "Strong-aromatic pieces (level 3)")
    ps.letter(axe, "d", dx=-0.16, dy=1.04); axe.set_ylabel("share of pieces found")
    axe.legend(loc="center right", bbox_to_anchor=(1.02, 0.42), handletextpad=0.3, fontsize=7)
    ns38 = dict(np=np, pd=pd, pathlib=pathlib, __file__=str(HERE / "38_detection_size_shape_figure.py"))
    exec(_script_part("38_detection_size_shape_figure.py", "RES = pathlib", "rng = np.random"), ns38)
    C, RHO = ns38["C"], ns38["RHO"]; r_eff2 = RHO / Q.lam_strong
    L3 = np.load(RES / "ir_pistachio_lignin_levels.npz")["L3"]; lab, n3 = ndi.label(L3)
    g3 = C[C.level == 3].reset_index(drop=True).assign(ar=lambda d: d.area / r_eff2)
    g3["gap"] = np.array([ndi.distance_transform_edt(~((lab > 0) & (lab != k)))[lab == k].min() for k in range(1, n3 + 1)])
    edges = np.geomspace(g3.ar.min() * 0.99, g3.ar.max() * 1.01, 9)
    def binned(h, col_):
        idx = np.digitize(h.ar, edges); xs, ys = [], []
        for kk in np.unique(idx):
            m = h[idx == kk]
            if len(m) >= 3: xs.append(np.exp(np.log(m.ar).mean())); ys.append(m[col_].mean())
        return xs, ys
    iso, crowd = g3[g3.gap >= 6], g3[g3.gap < 3]
    x, y = binned(crowd, "observed"); axf.plot(x, y, "s-", color=ps.CAT["orange"], ms=3, lw=0.8, label=f"crowded, found ({len(crowd)})")
    x, y = binned(iso, "observed"); axf.plot(x, y, "o-", color=ps.CAT["blue"], ms=3, lw=0.8, label=f"isolated, found ({len(iso)})")
    x, y = binned(iso, "predicted_isolated"); axf.plot(x, y, ":", color=ps.CAT["blue"], lw=1.2, label="isolated, predicted")
    axf.set_xscale("log"); axf.set_xlim(0.1, 20); log_ticks(axf, "x", [0.1, 1, 10], ["0.1", "1", "10"])
    axf.set_xlabel(f"area, in $r_\\mathrm{{eff}}^2$ ($r_\\mathrm{{eff}}$ = {np.sqrt(r_eff2) * 10:.0f} µm)")
    plt.setp(axf.get_yticklabels(), visible=False)
    axf.legend(loc="lower right", bbox_to_anchor=(1.03, 0.0), handletextpad=0.3, fontsize=7)
    axf.set_title("Level 3: crowded pieces found more often")
    fig.text(0.5, 0.44, "Pistachio stem (c): share of lignin pieces found, over 50 shifted designs",
             ha="center", va="center", fontsize=8, fontweight="bold"); ps.letter(axf, "e", dx=-0.04, dy=1.04)
    fig.savefig("measured_maps.png")
    return fig


FIGS.update(staged=staged, sizeshape=sizeshape, maps=maps, mirror=mirror, pistachio_aromatic_si=pistachio_aromatic_si)

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(FIGS)):
        plt.close(FIGS[name]())
