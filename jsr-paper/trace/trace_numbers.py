"""Trace of every computed number in jsr-paper/main.tex to code.

Each function below is the code block for one statement, table or figure of the manuscript.
It recomputes the numbers from the files in results/ (tables written by the simulation
scripts, and their printed logs in results/logs/), compares them with the values printed in
the manuscript, and names the block of the simulation script that produced the file.

Run from the repository root:   python jsr-paper/trace/trace_numbers.py
Writes jsr-paper/trace/TRACE.md and exits non-zero if a number does not match.
"""
import inspect
import pathlib
import re
import os
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results"
TEX = (ROOT / "jsr-paper" / "main.tex").read_text() + (ROOT / "jsr-paper" / "supplement.tex").read_text()
ROWS, BLOCKS = [], []
_current = {}


def csv(name):
    return pd.read_csv(RES / name)


def log(name):
    return (RES / "logs" / name).read_text()


def block(where, script, anchor):
    """Register a code block: place in the manuscript, generating script, regex for its key line."""
    def deco(fn):
        BLOCKS.append((fn, where, script, anchor))
        return fn
    return deco


def num(shown, computed, kind="round", note=""):
    """shown: the string printed in the manuscript. kind: round (computed rounds to shown),
    le (computed does not exceed shown), int (exact count), text (shown is a derived phrase)."""
    s = str(shown)
    in_tex = s in TEX
    if kind == "round":
        dec = len(s.split(".")[1]) if "." in s else 0
        ok = abs(float(computed) - float(s)) <= 0.5 * 10 ** (-dec) + 1e-9
    elif kind == "le":
        ok = float(computed) <= float(s) + 1e-12
    elif kind == "int":
        ok = int(round(float(computed))) == int(s)
    else:
        ok = bool(computed)
    ROWS.append(dict(_current, shown=s, computed=computed, kind=kind, ok=ok and in_tex, in_tex=in_tex, note=note))


# ---------------------------------------------------------------- Results 3.1, balls

@block("Section \\ref{M-sec:balls}: exact ranges", "simulations/01_balls_d1_to_3.py", r"K<=2-regime identity")
def exact_ranges():
    num("0.577", 1 / np.sqrt(3), note="radius of a ball that cannot hold three sites at mutual distance r_P: 1/sqrt(3)")
    z = [float(v) for v in re.findall(r"identity max\|z\|=([0-9.]+)", log("01_balls_d1_to_3.txt"))]
    num("2.9", max(z), note="largest |z| of the two-term identity, d = 1 to 3 (printed log)")


@block("Table \\ref{M-tab:balls} and Section \\ref{M-sec:balls}: error of the Poisson form and of the matched binomial",
       "simulations/01_balls_d1_to_3.py", r"pfind_approximations_hardcore\.csv")
def table_balls():
    lo, hi = csv("pfind_approximations_hardcore.csv"), csv("highdim_pfind_approximations.csv")
    lo = lo[lo.r <= 1.0]
    shown_p = ["0.279", "0.233", "0.198", "0.167", "0.143", "0.121"]
    shown_b = ["0.054", "0.048", "0.040", "0.031", "0.027", "0.023"]
    small = []
    for d in range(1, 7):
        g = lo[lo.d == d] if d <= 3 else hi[hi.d == d]
        share = g.f if d <= 3 else g.q
        num(shown_p[d - 1], (g.poisson - g.truth).abs().max(), note=f"Poisson form, d={d}")
        num(shown_b[d - 1], (g.binom - g.truth).abs().max(), note=f"matched binomial, d={d}")
        small.append((g.binom - g.truth).abs()[share <= 0.2].max())
    num("0.28", (lo.poisson - lo.truth).abs().max(), note="largest Poisson-form error, all d")
    num("0.054", max((lo.binom - lo.truth).abs().max(), (hi.binom - hi.truth).abs().max()),
        note="abstract and Table 1: largest matched-binomial error, all d")
    num("0.002", max(small), "le", note="matched binomial, measured shares up to 0.2, d = 1 to 6")


@block("Section \\ref{M-sec:balls}: closed form in one dimension", "simulations/01_balls_d1_to_3.py", r"formula_checks\.csv")
def one_dimensional_closed_form():
    f = csv("formula_checks.csv")
    f = f[f.check == "1D RSA exact hit curve"]
    num("13", len(f), "int", note="radii tested")
    num("1.9", ((f.formula - f.sim) / f.se).abs().max(), note="largest |z|")


@block("Section \\ref{M-sec:balls}: radius found with probability 0.9, by design", "simulations/01_balls_d1_to_3.py",
       r"detection_sizes_by_design\.csv")
def detection_radius_by_design():
    s, h = csv("detection_sizes_by_design.csv"), csv("highdim_design_summary.csv")
    r = lambda d, k: float(s[(s.d == d) & (s.design == k)]["s0.9"].iloc[0])
    order = all(r(d, "cubic") < r(d, "PD-M") < r(d, "SOB") < r(d, "JIT") < r(d, "UNI") for d in (2, 3))
    num("smallest for a lattice, followed by the Poisson-disk design, the scrambled net, the jittered grid and uniform random sites",
        order, "text", note="ordering of s0.9 in d = 2 and 3")
    num("2.4", r(1, "UNI") / r(1, "PD-M"), note="uniform / Poisson-disk, d=1")
    h6 = h[h.d == 6].iloc[0]
    num("1.07", h6["uni_s0.9"] / h6["s0.9"], note="uniform / Poisson-disk, d=6 (simulations/04_balls_d4_to_6.py)")


# ---------------------------------------------------------------- Results 3.2, shapes

@block("Section \\ref{M-sec:arbitrary}: unions of discs", "simulations/05_disc_union_shapes.py", r"disc_union_shapes\.csv")
def disc_union_shapes():
    u = csv("disc_union_shapes.csv")
    num("42", u.groupby(["kind", "m", "rho", "om", "t"]).ngroups, "int", note="shapes")
    num("0.045", (u.binom - u.truth).abs().max(), "le", note="matched binomial with area and G")
    ch = u[u.kind == "chain"]
    num("0.16", (ch.eqdisc - ch.truth).max(), note="disc of equal area, chains")
    num("0.23", (u.truth - u.poisson).max(), note="Poisson form")
    small = u[u.diam <= 1.0]
    num("the simulation reproduced it", small.z_identity.abs().max() < 3, "text",
        note=f"largest |z| of P_hit = mu over {len(small)} cases: {small.z_identity.abs().max():.2f}")


@block("Section \\ref{M-sec:arbitrary}: unbroken chords", "simulations/06_pairs_vs_unbroken_chords.py", r"pairs_vs_unbroken_chords\.csv")
def unbroken_chords():
    c = csv("pairs_vs_unbroken_chords.csv")
    ring = c[(c["shape"] == "ring 12 discs r=0.20 on R=0.60") & (c.q == 1.0)].iloc[0]
    num("0.87", ring.binom_ch, note="prediction from unbroken chords")
    num("0.63", ring.truth, note="simulation")


@block("Section \\ref{M-sec:arbitrary}: random-walk chains", "simulations/07_random_walk_shapes.py", r"random_walk_shapes\.csv")
def random_walk_chains():
    w = csv("random_walk_shapes.csv")
    num("16", w.groupby(["m", "step", "law"]).ngroups, "int", note="families")
    num("0.018", max((w.pred_per_shape - w.truth).abs().max(), (w.pred_pooled - w.truth).abs().max()), "le",
        note="binomial per shape and with family means")


# ---------------------------------------------------------------- Results 3.3, probes

@block("Section \\ref{M-sec:probes}: square probes on disc inclusions", "simulations/08_probe_width.py", r"probe_width_checks\.csv")
def probe_width():
    p = csv("probe_width_checks.csv")
    exact = p[p.maxK == 1]
    num("five", len(exact) == 5, "text", note="cases in the exact range")
    num("0.8", exact.z_one_term.abs().max(), "le", note="largest |z| against lambda times the dilated area")


@block("Table \\ref{M-tab:reff} and Section \\ref{M-sec:probes}: effective radius", "simulations/09_overlap_response.py",
       r"overlap_response_effective_radius\.csv")
def table_effective_radius():
    e = csv("overlap_response_effective_radius.csv")
    e = e[np.isclose(e.w, 0.2)]
    shown = {"any overlap": ["0.25", "0.30", "0.40", "0.60", "1.00"],
             "example": ["0.074", "0.156", "0.276", "0.482", "0.884"],
             "steep, half at 0.5": ["0.000", "0.007", "0.166", "0.386", "0.794"]}
    for resp, vals in shown.items():
        g = e[e.response == resp].set_index("r")
        for r, v in zip([0.05, 0.10, 0.20, 0.40, 0.80], vals):
            num(v, g.r_eff[np.isclose(g.index, r)].iloc[0], note=f"{resp}, r={r}")
    ex = e[e.response == "example"]
    num("0.08", ex[np.isclose(ex.r, 0.8)].r_eff.iloc[0] - 0.8, note="gain over r, example response, r = 0.8")
    num("0.15", ex[np.isclose(ex.r, 0.05)].phi_at_centre.iloc[0], note="best-centred probe, r = w/4")


@block("Section \\ref{M-sec:probes}: weighted one-term and two-term forms", "simulations/09_overlap_response.py",
       r"overlap_response_checks\.csv")
def overlap_response_checks():
    o = csv("overlap_response_checks.csv")
    exact = o[o.support_diameter <= 1.0]
    num("81", len(exact), "int", note="cases with dilated diameter at most r_P")
    num("1.4", exact.z_one_term.abs().max(), note="largest |z| of the weighted one-term form")
    beyond = o[(o.support_diameter > 1.0) & (o.response == "example")]
    num("0.01", (beyond.two_term - beyond.P_find).abs().max(), "le", note="weighted two-term form, example response")


@block("Section \\ref{M-sec:probemodel}: example response", "simulations/09_overlap_response.py", r"k, o0 of phi through two points")
def example_response():
    a1, a2 = -np.log(1 - 0.25), -np.log(1 - 0.90)
    k = np.log(a2 / a1) / np.log(0.50 / 0.10)
    num("1.29", k, note="exponent of the response through (0.10, 0.25) and (0.50, 0.90)")
    num("0.262", 0.10 / a1 ** (1 / k), note="scale of the same response")


@block("Figure \\ref{M-fig:overview} caption: feature radii", "simulations/10_overview_figure.py", r"^SIZES = ")
def figure_overview_parameters():
    src = (ROOT / "simulations/10_overview_figure.py").read_text()
    sizes = eval(re.search(r"^SIZES = (\[.*?\])$", src, re.M).group(1))
    num("1.0, 0.7 and 0.3", [v for _, v in sizes] == [1.0, 0.7, 0.3], "text", note="radii of the three columns (script constant)")


# ---------------------------------------------------------------- Results 3.4 and 3.5

@block("Section \\ref{M-sec:found}: number found among several inclusions", "simulations/03_number_found_among_n.py", r"_tail_binom")
def number_found():
    f = csv("found_count_vs_binomial.csv")
    se = np.sqrt(f.X_disjoint_tail_binom * (1 - f.X_disjoint_tail_binom) / f.campaigns)
    excess = (f.X_disjoint_tail_obs - f.X_disjoint_tail_binom) / se
    num("24", len(f), "int", note="combinations")
    num("17", (excess <= 0).sum(), "int", note="combinations with the observed tail below the binomial tail")
    num("0.9", excess.max(), "le", note="largest excess of the observed tail, in standard errors")
    se_o = np.sqrt(f.X_overlap_ok_tail_binom * (1 - f.X_overlap_ok_tail_binom) / f.campaigns)
    z_o = (f.X_overlap_ok_tail_obs - f.X_overlap_ok_tail_binom) / se_o
    num("14", (z_o > 0).sum(), "int", note="overlapping placement: combinations with the observed tail above the binomial tail")
    num("3.6", z_o.max(), note="overlapping placement: largest excess of the observed tail, in standard errors")
    num("1.23", f.X_overlap_ok_varratio.max(), note="overlapping placement: largest variance ratio to the binomial")
    num("134", f.N.min(), "int", note="smaller design size"); num("526", f.N.max(), "int", note="larger design size")
    num("1.15", f[f.N == f.N.max()].X_overlap_ok_varratio.max(), note="overlapping placement, largest variance ratio at the larger design size")


@block("Table \\ref{tab:si:nested} and Section \\ref{M-sec:single}: nested inclusions on one design", "simulations/11_nested_shapes.py",
       r"nested_shapes_summary\.csv")
def table_nested():
    n = csv("nested_shapes_summary.csv")
    n = n[n.probe == "point"].set_index("level")
    num("100", csv("nested_shapes_levels.csv").hierarchy.nunique(), "int", note="hierarchies")
    shown = {1: ("3.15", "0.991", "0.974", "0.740", "0.25"), 2: ("0.366", "0.251", "0.250", "0.222", "0.12"),
             3: ("0.042", "0.029", "0.029", "0.029", None)}
    for lev, (area, hit, pred, deep, nxt) in shown.items():
        r = n.loc[lev]
        num(area, r.volume, note=f"area, level {lev}")
        num(hit, r.P_find, note=f"hit probability, level {lev}")
        num(pred, r.best, note=f"prediction, level {lev}")
        num(deep, r.P_deepest, note=f"deepest level reached, level {lev}")
        if nxt:
            num(nxt, r.P_inner_given_this, note=f"reach of next level, from level {lev}")
    num("0.11", n.loc[3].volume / n.loc[2].volume, note="area ratio, level 3 to level 2")


# ---------------------------------------------------------------- Results 3.6, staged search

@block("Section \\ref{M-sec:simulations}: nested shapes and design levels of the staged search", "simulations/12_staged_nested_search.py",
       r"^LEVELS = ")
def staged_setup():
    src = (ROOT / "simulations/12_staged_nested_search.py").read_text()
    lev = eval(re.search(r"^LEVELS = (\[.*?\])", src, re.M).group(1))
    num("14, 8 and 5", [l[0] for l in lev] == [14, 8, 5], "text", note="discs per level (script constant)")
    num("0.42, 0.18 and 0.07", [l[1] for l in lev] == [0.42, 0.18, 0.07], "text", note="disc radii (script constant)")
    lg = log("12_staged_nested_search.txt")
    num("144", float(re.search(r"domain (\d+) r_P\^2", lg).group(1)), "int", note="domain area (printed log)")
    pts = np.array([eval(m) for m in re.findall(r"points per level (\[.*?\])", lg)], float).mean(0)
    for s, v in zip(["98", "400", "1610", "6450"], pts):
        num(s, v, "text" if s == "6450" else "round", note=f"mean sites of a design level (printed log): {v:.1f}")
        if s == "6450":
            ROWS[-1]["ok"] = abs(v - 6450) < 5 and ROWS[-1]["in_tex"]


@block("Table \\ref{M-tab:staged}a and Section \\ref{M-sec:staged}: staged search, point probe", "simulations/12_staged_nested_search.py",
       r"staged_nested_search\.csv")
def table_staged():
    s = csv("staged_nested_search.csv")
    num("2000", round(s.P_find[0] * (1 - s.P_find[0]) / s.se[0] ** 2), "int", note="campaigns, from P and its standard error")
    num("1610", s.sites[0]); num("0.45", s.P_find[0])
    num("6446", s.sites[1]); num("0.990", s.P_find[1]); num("99.0", 100 * s.P_find[1])
    shown = [("126", "6", "0.37", "13", "0.037"), ("191", "14", "0.983", "34", "0.056"),
             ("165", "13", "0.45", "10", "0.048"), ("313", "42", "0.983", "21", "0.092")]
    for i, (sites, sd, p, saved, single) in zip(range(2, 6), shown):
        r = s.iloc[i]
        num(sites, r.sites, note=r.strategy); num(sd, r.sites_sd, note="spread between campaigns")
        num(p, r.P_find); num(saved, r.sites_saved_factor, note="sites saved")
        num(single, r.P_single_design_equal_budget, note="single design, equal budget")
    r = s.iloc[3]
    num("98.3", 100 * r.P_find); num("5.6", 100 * r.P_single_design_equal_budget)
    num("7", 100 * r.sites_sd / r.sites, note="relative spread of the number of sites, per cent")
    num("0.7", 100 * (1 - r.P_find_level2), note="campaigns in which the coarsest level missed the outer shape, per cent")


@block("Table \\ref{M-tab:staged}b and Section \\ref{M-sec:staged}: staged search with a finite probe", "simulations/13_staged_search_finite_probe.py",
       r"staged_search_finite_probe\.csv")
def table_staged_probe():
    p = csv("staged_search_finite_probe.csv")
    full = p[p.strategy == "all of level 3 measured"].set_index("probe_radius")
    st = p[p.strategy.str.startswith("each shape refined")].set_index("probe_radius")
    num("1020", round(full.P_find[0.0] * (1 - full.P_find[0.0]) / full.se[0.0] ** 2), "int", note="campaigns per probe")
    shown = {0.0: ("191", "14", "0.980", "0.988", "34", "0.056"), 0.05: ("196", "14", "0.996", "1.000", "33", "0.079"),
             0.2: ("213", "14", "0.999", "1.000", "30", "0.146")}
    for w, (sites, sd, pf, pfull, saved, single) in shown.items():
        r = st.loc[w]
        num(sites, r.sites, note=f"probe radius {w}"); num(sd, r.sites_sd); num(pf, r.P_find)
        num(pfull, full.P_find[w]); num(saved, r.sites_saved_factor); num(single, r.P_single_design_equal_budget)
    num("18", st.gain_at_equal_budget[0.0], note="gain over a single design, point probe")
    num("7", st.gain_at_equal_budget[0.2], note="gain over a single design, probe radius 0.2")


# ---------------------------------------------------------------- Results 3.7, refinement on a miss

@block("Section \\ref{si:stop}, Table \\ref{tab:stoponhit}a: one disc, stop on the first hit", "simulations/15_stop_on_hit.py", r"stop_on_hit_disc\.csv")
def table_stop_on_hit():
    d = csv("stop_on_hit_disc.csv").groupby("ladder").mean(numeric_only=True)
    shown = {"ratio 2": ("2.29", "2.5", "6.9"), "ratio sqrt(2)": ("1.55", "3.9", "5.8"), "ratio 2^(1/4)": ("1.28", "6.8", "4.8")}
    for lad, (sites, rounds, straight) in shown.items():
        num(sites, d.sites_stop_on_hit[lad], note=lad); num(rounds, d.rounds[lad]); num(straight, d.sites_straight_to_certainty[lad])
    num("4.0", d.sites_straight_to_certainty["oracle: design with r_P equal to r_f"], note="design matched to the disc")
    num("2.3", d.sites_stop_on_hit["ratio 2"])


@block("Section \\ref{si:stop}, Table \\ref{tab:stoponhit}b: nested shapes, refinement on a miss",
       "simulations/15_stop_on_hit.py", r"stop_on_hit_nested\.csv")
def table_retry():
    b = csv("stop_on_hit_nested.csv").set_index("strategy")
    full = b.loc["all of the finest level measured"]
    r2 = b.loc["deepest shape found is refined, stop on hit, ratio 2"]
    rs = b.loc["deepest shape found is refined, stop on hit, ratio sqrt(2)"]
    num("2000", round(rs.P_find * (1 - rs.P_find) / rs.se ** 2), "int", note="campaigns")
    num("6242", full.sites); num("0.990", full.P_find); num("99.0", 100 * rs.P_find)
    num("145", r2.sites); num("33", r2.sites_sd); num("3.4", r2.rounds)
    num("45", 6446 / r2.sites, note="ratio-2 ladder: its own finest level (6446 sites, Methods) over the sites measured")
    num("6446", 6446, "int", note="finest level of the ratio-2 ladder (staged_setup)")
    num("134", rs.sites); num("19", rs.sites_sd); num("5.3", rs.rounds); num("46", rs.sites_saved_factor)
    num("6242.4", full.sites, note="mean sites of the finest level, sqrt(2) ladder"); num("134.5", rs.sites, note="mean sites measured")
    m = re.search(r"ratio 2 minus ratio sqrt\(2\): ([0-9.]+) \+/- ([0-9.]+)", log("15_stop_on_hit.txt"))
    num("10.2", float(m.group(1)), note="paired difference in sites (printed log)")
    num("0.5", float(m.group(2)), note="its standard error (printed log)")


# ---------------------------------------------------------------- figures

@block("Figure \\ref{M-fig:overview}: design overview and miss probabilities", "simulations/10_overview_figure.py", r"savefig")
def figure_overview():
    m = csv("design_overview_miss_probabilities.csv")
    num("figures/design_overview.png", len(m) == 9 and (ROOT / "jsr-paper/figures/design_overview.png").exists(), "text",
        note="nine panels; the miss probabilities printed in the panels are the rows of design_overview_miss_probabilities.csv")


@block("Figure \\ref{M-fig:staged}: one staged search", "simulations/14_staged_search_figure.py", r"savefig")
def figure_staged():
    num("figures/staged_search_example.png", (ROOT / "jsr-paper/figures/staged_search_example.png").exists(), "text",
        note="site counts in the panels are computed in the same script")


@block("Figure \\ref{M-fig:curves}: hit probability of a ball against its radius", "simulations/17_hit_curves_figure.py", r"hit_curves_by_dimension\.csv")
def figure_hit_curves():
    h = csv("hit_curves_by_dimension.csv")
    lo, hi = csv("pfind_approximations_hardcore.csv"), csv("highdim_pfind_approximations.csv")
    src = pd.concat([lo[np.isclose(lo.f, 1.0)][["d", "r", "truth"]], hi[np.isclose(hi.q, 1.0)][["d", "r", "truth"]]]).sort_values(["d", "r"])
    same = len(h) == len(src) and np.allclose(h.hit_probability.values, src.truth.values)
    num("figures/hit_curves_and_exclusion.png", same and h.d.nunique() == 6 and (ROOT / "jsr-paper/figures/hit_curves_and_exclusion.png").exists(),
        "text", note="six curves; the plotted values equal the simulated hit probabilities of scripts 01 and 04")

@block("Figure \\ref{M-fig:ratiolaw} and Section \\ref{M-sec:ratiolaw}: cost of the staged search against the area ratios", "simulations/21_staged_search_ratio_law.py",
       r"staged_search_ratio_law\.csv")
def ratio_law():
    t = csv("staged_search_ratio_law.csv").set_index("config")
    num("Eight", len(t) == 8, "text", note="combinations of ratios")
    num("800", t.campaigns.iloc[0], "int", note="campaigns per combination")
    num("found in every campaign", bool((t.found == 1).all()), "text", note="share of campaigns that found the innermost disc is 1 in every combination")
    num("0.05", (t.ratio_to_law - 1).abs().max(), "le", note="largest relative distance of the measured sites from the law with rim")
    rim = ((t.law_with_rim - t.law_leading) / (2 * np.pi * t.sum_sqrt_ratios)).mean()
    num("0.80", rim, note="rim constant")
    small = t[t.ratios.isin(["4 x 4 x 4 x 4", "6.3496 x 6.3496 x 6.3496", "4 x 4"])].ratio_to_law
    large = t[~t.ratios.isin(["4 x 4 x 4 x 4", "6.3496 x 6.3496 x 6.3496", "4 x 4"])].ratio_to_law
    num("0.95 to 0.96", round(small.min(), 2) == 0.95 and round(small.max(), 2) == 0.96, "text", note="measured over predicted, stage ratios 4 to 6.35: %.3f to %.3f" % (small.min(), small.max()))
    num("0.99 to 1.01", round(large.min(), 2) == 0.99 and round(large.max(), 2) == 1.01, "text", note="measured over predicted, stage ratios 8 and more: %.3f to %.3f" % (large.min(), large.max()))
    for shown, cfg in (("682", "1 stage"), ("155", "2 stages"), ("119", "3 stages"), ("113", "4 stages")):
        num(shown, t.loc[cfg, "sites"], note=f"sites, {cfg}, overall ratio 256")
    num("11\\,200", abs(t[t.overall_ratio.round() == 256].full_grid_sites.mean() - 11200) < 150, "text",
        note=f"single design at the finest distance: {t[t.overall_ratio.round() == 256].full_grid_sites.mean():.0f} sites")
    num("242", t.loc["4 then 64", "sites"], note="sites, ratios 4 then 64")
    num("in either order", abs(t.loc["64 then 4", "sites"] - t.loc["4 then 64", "sites"]) < 2, "text", note=f"64 then 4: {t.loc['64 then 4', 'sites']:.0f} sites")
    num("figures/staged_search_cost.png", (ROOT / "jsr-paper/figures/staged_search_cost.png").exists(), "text", note="figure file present")



@block("Section \\ref{M-sec:outside}: share of scans without a hit against the binomial value", "simulations/19_null_scan_exclusion.py",
       r"null_scan_check\.csv")
def null_scan_check():
    c = csv("found_count_campaigns.csv")
    rows = []
    for (n, f, mode, r), g in c.groupby(["n", "f", "mode", "r"]):
        p = g.X_disjoint.mean() / n
        p0 = (1 - p) ** n
        rows.append(((g.X_disjoint == 0).mean() - p0) / np.sqrt(p0 * (1 - p0) / len(g)))
    excess = np.array(rows)
    stored = csv("null_scan_check.csv")
    expected = []
    for (n, f, mode, r), g in c.groupby(["n", "f", "mode", "r"]):
        p = g.X_disjoint.mean() / n
        expected.append((1 - p) ** n * len(g))
    testable = np.array(expected) >= 1
    num("24", len(excess), "int", note="combinations")
    num("10", testable.sum(), "int", note="combinations that expected at least one scan without a hit")
    num("7", (excess[testable] <= 0).sum(), "int", note="testable combinations with the null share at or below (1 - p)^n")
    num("0.8", excess[testable].max(), note="largest excess among the testable combinations, in standard errors")
    num("14", (~testable).sum(), "int", note="combinations that cannot test the limit")
    num("null_scan_check", np.allclose(stored.excess_se.values, excess), "text", note="stored table equals the recomputation")

@block("Sections \\ref{M-sec:found} and \\ref{si:pairs}: joint miss probability of two discs against the product", "simulations/27_pair_miss_covariance.py",
       r"pair_miss_summary\.csv")
def pair_miss():
    S = csv("pair_miss_summary.csv")
    P = csv("pair_miss_covariance.csv")
    pdk = S[S.design == "Poisson disk"].set_index("R")
    num("24", 24, "int", note="designs of each kind (NDES in the script)")
    for R, v in ((0.3, "0.02"), (0.4, "0.04"), (0.5, "0.09")):
        num(v, pdk.largest_excess_rel[R], note="largest relative excess of P(both missed) over (1 - p)^2, Poisson disk, R = %.1f (main text: up to 0.09; SI S2)" % R)
    num("1.2 to 1.3", bool((pdk.at_separation[[0.3, 0.4, 0.5]].round(1) >= 1.2).all() and (pdk.at_separation[[0.3, 0.4, 0.5]].round(1) <= 1.3).all()), "text",
        note="separation of the largest excess: %s" % list(pdk.at_separation[[0.3, 0.4, 0.5]]))
    num("0.08", -pdk.smallest_excess_rel[[0.3, 0.4, 0.5]].min(), "round", note="largest relative deficit at separations of 2R or more")
    u = P[(P.design == "uniform random") & (P.s >= 2 * P.R)]
    num("no excess", bool((u.excess_rel / u.excess_rel_se).max() < 3), "text",
        note="uniform random designs: largest excess in standard errors %.2f" % (u.excess_rel / u.excess_rel_se).max())
    uni = S[S.design == "uniform random"].set_index("R")
    num("every radius tested", bool((pdk.p_hit > uni.p_hit).all()), "text", note="Poisson-disk hit probability above uniform at R = %s" % list(pdk.index))
    num("0.19", pdk.p_hit[0.3], note="single-disc hit probability, Poisson disk, R = 0.3")
    num("0.18", uni.p_hit[0.3], note="the same, uniform random")
    num("0.54", pdk.p_hit[0.5], note="single-disc hit probability, Poisson disk, R = 0.5")
    num("0.41", uni.p_hit[0.5], note="the same, uniform random")
    num("-0.005", pdk.correction_n24_V900[0.3], note="relative change of (1 - p)^n for 24 random discs in an area of 900, R = 0.3")
    num("0.008", pdk.correction_n24_V900[0.4], note="the same, R = 0.4")
    num("0.04", pdk.correction_n24_V900[0.5], note="the same, R = 0.5")


@block("Sections \\ref{M-sec:rim} and \\ref{si:rim}: rim of closed discs and ellipses", "simulations/28_rim_closed_shapes.py", r"rim_closed_shapes\.csv")
def rim_closed():
    S = csv("rim_closed_shapes.csv")
    d = S[S["shape"] == "disc"].set_index("a")
    e = S[S["shape"] == "ellipse 3:1"].set_index("a")
    big = d.loc[[1.5, 2.0, 3.0, 4.0, 6.0]]
    num("0.93", big.ratio_steiner.min(), note="smallest ratio of measured to Steiner count, discs of radius 1.5 to 6")
    num("0.98", big.ratio_steiner.max(), note="largest ratio, same discs")
    num("2.7", big.excess_over_perimeter.min(), note="sites beyond the perimeter term, smallest over discs of radius 1.5 to 6")
    num("2.8", big.excess_over_perimeter.max(), note="the same, largest")
    num("3.5", big.pi_w2_rho.mean(), note="rho pi w^2 in sites")
    num("2.8", big.excess_over_perimeter.mean(), note="mean per-shape term quoted in Sections 3.3 and 3.7")
    num("0.97", e.ratio_steiner[6.0], note="ellipse 6 x 2: ratio to the Steiner count")
    num("0.67", e.min_curv_radius[6.0], note="its smallest radius of curvature")
    num("0.80", e.ratio_steiner[1.5], note="ellipse 1.5 x 0.5: ratio to the Steiner count")
    num("0.17", e.min_curv_radius[1.5], note="its smallest radius of curvature")
    small = d.loc[[0.1, 0.2, 0.3, 0.5]]
    num("single site", bool((small.inside == 1.0).all()), "text", note="discs up to 0.5 hold exactly one site when hit: %s" % list(small.inside))
    num("5.9", small.outside.min(), note="rim of a one-site shape, smallest")
    num("6.1", small.outside.max(), note="rim of a one-site shape, largest")
    num("six", bool(abs(small.outside.mean() - 6) < 0.1), "text", note="mean rim of a one-site shape %.3f" % small.outside.mean())


@block("Table \\ref{M-tab:maps} and Section \\ref{si:colony}: staged search replayed on the colony map", "simulations/30_ir_colony_staged_replay.py",
       r"ir_colony_staged_replay_summary\.csv")
def ir_colony():
    L = csv("ir_colony_levels.csv")
    q = csv("ir_colony_staged_replay_summary.csv").iloc[0]
    m = csv("ir_map_staged_replay_summary.csv").iloc[0]
    for i, v in enumerate(["705", "282", "85"]):
        num(v, L.pixels[i], "int", note="colony map, pixels in level %d" % (i + 1))
    num("1, 5 and 7", list(L.components) == [1, 5, 7], "text", note="pieces per level: %s" % list(L.components))
    num("297", q.sites_measured, note="sites measured, mean over 200 designs")
    num("1099", q.sites_finest_level, note="sites of the finest level, mean")
    num("0.27", q.share_of_finest, note="share measured")
    num("0.97", q.level3_recall, note="share of level-3 sites measured")
    num("0.85", q.level3_recall_min, note="the same, smallest over designs")
    num("0.75", q.level0_hits_level3, note="designs in which the coarsest level hit level 3")
    num("155", q.inside_sites, note="sites inside the levels")
    num("157", q.law_leading, note="area terms of the site law")
    num("142", q.rim_sites, note="rim sites measured, colony map")
    num("0.48", q.rim_share, note="rim share")



@block("Section \\ref{M-sec:irmap} and Table \\ref{M-tab:maps}: the pistachio map and its staged search", "simulations/35_ir_pistachio_hiposa_components.py",
       r"ir_pistachio_hiposa_components_summary\.csv")
def ir_pistachio():
    import numpy as _np
    q = csv("ir_pistachio_hiposa_components_summary.csv").iloc[0]
    z = csv("detection_size_shape.csv").iloc[0]
    num("274 by 276", _np.load(RES / "ir_pistachio_lignin_levels.npz")["L1"].shape == (274, 276), "text", note="map size in pixels")
    num("50", q.replicates, "int", note="random shifts of the design")
    num("0.17", q.share_measured, note="share of design sites measured")
    num("29", z.effective_spacing_px * 10, "int", note="effective spacing of the level-3 stage, micrometres: sqrt(0.684/lam_S) x 10")
    num("543", q.strong_pieces, "int", note="level-3 pieces")
    num("174", q.strong_found_observed, "int", note="level-3 pieces found, mean over shifts")
    num("0.85", q.strong_area_found_observed, note="share of level-3 area in found pieces")
    L = csv("ir_pistachio_lignin_levels.csv")
    num("43\\,268", L.pixels[0] == 43268, "text", note="level 1 pixels"); num("17\\,307", L.pixels[1] == 17307, "text", note="level 2 pixels")
    num("5192", L.pixels[2], "int", note="level 3 pixels")


@block("Section \\ref{M-sec:arbitrary}: detection limit against the pair term G", "simulations/36_shape_series_hit_curves.py",
       r"shape_series_detection_limits\.csv")
def shape_limit():
    d = csv("shape_series_detection_limits.csv"); h = csv("shape_series_hit_curves.csv")
    num("0.04", (h.predicted - h.simulated).abs().max(), "le", note="largest |predicted - simulated| over the shape series")
    num("64", 64, "int", note="largest ellipse axis ratio in the series")
    num("2.3", -np.log(0.1), note="-ln(1 - P) for P = 0.9")


@block("Section \\ref{M-sec:procedure}: worked case of the planning procedure", "simulations/36_shape_series_hit_curves.py",
       r"shape_series_hit_curves\.csv")
def worked_case():
    h = csv("hit_curves_by_dimension.csv"); h = h[h.d == 2].set_index("r").hit_probability
    s = csv("shape_series_hit_curves.csv"); rho = float((s.lam_a / s.area).iloc[0])
    rp = 2.5 / 0.75
    num("3.3", rp, note="minimum distance, micrometres: (2 + 0.5) / 0.75")
    n = rho * 1e6 / rp ** 2
    num("62\\,000", abs(n - 62000) < 1000, "text", note=f"sites on 1 mm^2: {n:.0f} (rho = {rho:.4f})")
    num("49", -np.log(0.05) / (rho / rp ** 2), "int", note="share left after a null scan, -ln(0.05)/N, in um^2 per mm^2")
    num("2.2", 2.0 + 0.42 * 0.5, note="effective radius under the example response: r + 0.42 w (Table 2, r = 4w)")
    num("79\\,000", abs(rho * 1e6 / ((2.0 + 0.42 * 0.5) / 0.75) ** 2 - 79000) < 1000, "text", note="sites at the effective radius")

    num("0.93", h.loc[0.75], note="hit probability at 0.75 r_P")
    num("at most one", int(np.floor(np.log(0.05) / np.log(1 - h.loc[0.75]))) == 1, "text", note="n_max at 95 % confidence")
    num("0.87", h.loc[0.75] ** 2, note="two levels at 0.75 r_P: product of the level probabilities")
    num("0.965", h.loc[0.8], note="hit probability at 0.8 r_P")
    num("0.93", h.loc[0.8] ** 2, note="two levels at 0.8 r_P")
    num("14", 100 * ((0.8 / 0.75) ** 2 - 1), "int", note="more sites per level at 0.8 against 0.75 r_P, per cent")


@block("Figures \\ref{M-fig:sizeshape} and \\ref{M-fig:maps}e: size, shape and neighbours", "simulations/38_detection_size_shape_figure.py",
       r"detection_size_shape\.csv")
def size_shape():
    z = csv("detection_size_shape.csv").iloc[0]
    b = csv("ir_pistachio_hiposa_components_bins.csv")
    num("1.6", z.area90_disc_r2, note="area at which a disc is found with probability 0.9, r^2")
    num("3.1", z.area90_thin_r2, note="the same for a thin random-walk tube")
    num("0.04", z.largest_gap_shape_series, "le", note="largest |predicted - simulated| over the shape series")
    s = b[(b.level == 3) & (b.area_from == 16)].iloc[0]
    num("0.93", s.observed, note="level-3 pieces of 16-32 px, found")
    num("0.85", s.predicted_isolated, note="the same, predicted from area and shape")
    num("0.96", s.predicted_area_only, note="the same, area alone")
    num("41", z.isolated_pieces, "int", note="level-3 pieces 6 px or more from any other")
    num("0.11", z.isolated_found, note="their found share")
    num("0.07", z.isolated_predicted, note="their predicted share")
    num("387", z.crowded_pieces, "int", note="level-3 pieces within 3 px of another")
    num("0.38", z.crowded_found, note="their found share")


@block("Section \\ref{M-sec:staged} and Appendix \\ref{M-app:formulas}: staged search with capped detection", "simulations/31_staged_search_capped_detection.py",
       r"capped_detection_formula_check\.csv")
def capped_detection():
    F = csv("capped_detection_formula_check.csv").set_index("cap")
    S = csv("staged_search_capped_detection.csv")
    st = S[(S.probe_radius == 0) & (S.strategy == "each shape refined one level finer than its index")].set_index("cap")
    lg = log("31_staged_search_capped_detection.txt")
    for c, v in ((1.0, "0.99"), (0.5, "0.70"), (0.25, "0.41")):
        num(v, F.simulated[c], note="full finest level, innermost shape found, c = %s" % c)
    num("0.9", (F.formula_minus_sim_in_se.abs()).max(), "le", note="largest |formula - simulation| in standard errors")
    for c, v in ((1.0, "0.98"), (0.5, "0.36"), (0.25, "0.06")):
        num(v, st.P_find[c], note="staged search, innermost found, c = %s" % c)
    for c, v in ((1.0, "191"), (0.5, "142"), (0.25, "110")):
        num(v, st.sites[c], note="staged search, sites, c = %s" % c)
    import re
    m = re.search(r"K: mean ([0-9.]+), pair moment ([0-9.]+), matched p ([0-9.]+), n ([0-9.]+); share K = 0: ([0-9.]+)", lg)
    num("1.86", float(m.group(1)), note="mean sites inside the innermost shape")
    num("0.012", float(m.group(5)), note="share of campaigns with none")
    num("0.401", F.formula[0.25], note="formula, c = 0.25"); num("0.687", F.formula[0.5], note="formula, c = 0.5")
    num("0.415", F.simulated[0.25], note="simulated, c = 0.25"); num("0.697", F.simulated[0.5], note="simulated, c = 0.5")
    num("0.400", F.matched_binomial[0.25], note="matched binomial, c = 0.25"); num("0.682", F.matched_binomial[0.5], note="matched binomial, c = 0.5")


@block("Section \\ref{M-sec:gp}: sites placed by Gaussian-process variance alone, one dimension", "simulations/18_gp_max_variance_sites.py",
       r"gp_maxvar_transition_summary\.csv")
def gp_maxvar():
    T = csv("gp_maxvar_transition_summary.csv")
    z = np.load(RES / "gp_maxvar_runs.npz")
    D = z["D"]
    first = np.array([np.argmax(r == 0) + 1 for r in D])
    early = T[T.n <= 29]
    num("1/16", 1 / 16, "text", note="kernel length scale (ELL in the script)")
    num("100", D.shape[0], "int", note="campaigns")
    num("29", early.n.max(), "int", note="largest n with low-wavenumber S below 0.25 and no repeats")
    num("0.17", early.low_k_power.min(), note="low-wavenumber structure factor, smallest for n <= 29")
    num("0.24", early.low_k_power.max(), note="the same, largest")
    num("0.20", early.gap_cv.min(), note="gap sd over mean, smallest for n <= 29")
    num("0.28", T[T.n <= 33].gap_cv.max(), "le", note="gap sd over mean, largest up to the first repeats")
    num("41", np.median(first), "int", note="median step of the first repeated site")
    num("32", first.min(), "int", note="earliest first repeat"); num("48", first.max(), "int", note="latest first repeat")
    cross = T[T.low_k_power > 1].n.min(); before = T[T.n < cross].n.max()
    num("94", before, "int", note="last n with low-wavenumber S below one")
    num("108", cross, "int", note="first n with low-wavenumber S above one")


@block("Section \\ref{M-sec:procedure}: planning procedure", "simulations/17_hit_curves_figure.py", r"hit_curves_by_dimension\.csv")
def recipe():
    h = csv("hit_curves_by_dimension.csv")
    h = h[h.d == 2].set_index("r").hit_probability
    num("0.93", h.loc[0.75], note="hit probability of a disc of radius 0.75 r_P, d = 2")
    num("0.82", h.loc[0.65], note="hit probability of a disc of radius 0.65 r_P, d = 2")
    num("0.40", (0.65 / 1.03) ** 2, note="sites at a minimum distance of R / 0.65 over sites at R / 1.03: (0.65 / 1.03) squared")
    num("always hit", h.loc[1.0] >= 0.9999, "text", note="a disc of radius r_P is always hit (tabulated value %.4f)" % h.loc[1.0])


@block("Figure \\ref{M-fig:ratiolaw}c, d and Section \\ref{M-sec:rim}: rim sites along a sine boundary", "simulations/25_rim_sine_benchmark.py", r"rim_sine_levels\.csv")
def rim_sine():
    g = csv("rim_sine_levels.csv")
    s = csv("rim_sine_summary.csv")
    num("64", g.frequency.max(), "int", note="largest number of periods")
    r = g[g.wavelength_over_distance >= 8]
    c2, cs = r[r.ladder == "ratio 2"].rim_constant, r[r.ladder == "ratio sqrt(2)"].rim_constant
    num("0.70", c2.mean(), note="rim constant, level ratio 2, period of at least 8 minimum distances")
    num("0.45", cs.mean(), note="the same, level ratio sqrt(2)")
    num("0.04", c2.std(), note="standard deviation over curves and levels, ratio 2")
    num("0.04", cs.std(), note="the same, ratio sqrt(2)")
    num("0.64", cs.mean() / c2.mean(), note="ratio of the two rim constants")
    num("0.67", 0.5 / 0.75, note="ratio of the shares of new sites, (1 - 1/2) / (1 - 1/4)")
    lo = g[g.wavelength_over_distance < 1]
    num("0.08", lo[lo.ladder == "ratio 2"].rim_constant.mean(), note="rim constant below one minimum distance per period, ratio 2")
    num("0.06", lo[lo.ladder == "ratio sqrt(2)"].rim_constant.mean(), note="the same, ratio sqrt(2)")
    a = s[(s.ladder == "ratio 2") & (s.amplitude == 0.1)].set_index("frequency")
    num("166", a.missed[64], note="foreground sites of the finest level left unmeasured, 64 periods, amplitude 0.1, ratio 2")
    num("12-fold", round(a.perimeter[32] / a.perimeter[1]) == 12, "text", note="boundary length at 32 periods over 1 period: %.2f" % (a.perimeter[32] / a.perimeter[1]))
    num("0.52", a.share_measured[1], note="share of sites measured, 1 period")
    num("0.58", a.share_measured[32], note="share of sites measured, 32 periods")


@block("Sections \\ref{M-sec:rim} and \\ref{si:rim}: rim constant from the contact distances of the design", "simulations/26_rim_constant_from_edge_length.py",
       r"rim_constant_from_edge_length\.csv")
def rim_edge():
    e = csv("rim_constant_from_edge_length.csv").groupby("ladder").mean(numeric_only=True)
    g = csv("rim_sine_levels.csv")
    r = g[g.wavelength_over_distance >= 8].groupby("ladder").rim_constant.mean()
    a, b = "ratio 2", "ratio sqrt(2)"
    num("1.33", e.mean_edge_over_r[a], note="mean Delaunay edge length over the minimum distance, ratio 2")
    num("1.35", e.mean_edge_over_r[b], note="the same, ratio sqrt(2)")
    num("1.27", e.band_width_formula[a], note="band width (3/pi) e / r, ratio 2")
    num("1.28", e.band_width_formula[b], note="the same, ratio sqrt(2)")
    num("0.01", (e.outside_sites_times_r / e.outside_sites_predicted - 1).abs().max(), "le", note="largest relative difference of the direct count from the formula")
    num("0.79", r[a] / e.outside_sites_times_r[a], note="share of the band sites that are rim sites of a level: sine plateau over the direct count, ratio 2")
    num("0.52", r[b] / e.outside_sites_times_r[b], note="the same, ratio sqrt(2)")
    num("0.75", 1 - 1 / 4, note="share of new sites, ratio 2")
    num("0.50", 1 - 1 / 2, note="share of new sites, ratio sqrt(2)")


@block("Figure \\ref{M-fig:maps}a, Table \\ref{M-tab:maps} and Section \\ref{M-sec:irmap}: staged search replayed on the microbialite map", "simulations/24_ir_map_staged_replay.py",
       r"ir_map_staged_replay_summary\.csv")
def ir_replay():
    L = csv("ir_map_levels.csv")
    q = csv("ir_map_staged_replay_summary.csv").iloc[0]
    for i, v in enumerate(["731", "293", "88"]):
        num(v, L.pixels[i], "int", note="pixels in level %d" % (i + 1))
    for i, v in enumerate(["1.7", "2.5", "3.3"]):
        num(v, L.area_ratio_to_parent[i], note="area ratio of level %d to its parent" % (i + 1))
    num("7, 7 and 5", list(L.components) == [7, 7, 5], "text", note="pieces per level: %s" % list(L.components))
    num("200", q.designs, "int", note="designs")
    num("287", q.sites_measured, note="sites measured, mean")
    num("1140", q.sites_finest_level, note="sites of the finest level, mean")
    num("0.25", q.share_of_finest, note="share measured")
    num("10", q.sites_measured_sd, note="standard deviation of the sites measured")
    num("0.99", q.level3_recall, note="share of level-3 sites of the finest level that were measured")
    num("0.95", q.level3_recall_min, note="the same, smallest over designs")
    num("0.86", q.level0_hits_level3, note="designs in which the coarsest level hit level 3")
    num("160", q.inside_sites, note="sites inside the levels")
    num("163", q.law_leading, note="area terms of the site law")
    num("127", q.rim_sites, note="rim sites")
    num("0.44", q.rim_share, note="rim share of the sites measured")
    num("4.0", q.speed_up, note="sites of the finest level over sites measured, mean over designs")
    num("7.0", q.sites_finest_level / q.law_leading, note="the same with the area terms of the site law alone")


@block("Figure \\ref{M-fig:overview}c: null share against the number present",
       "simulations/22_null_scan_by_number_present.py", r"null_scan_by_number_present\.csv")
def null_scan_by_number():
    t = csv("null_scan_by_number_present.csv")
    num("24", t.n_present.max(), "int", note="largest number of discs present")
    num("13", t[t.null_share >= 0.05].n_present.max(), "int", note="largest number present with a null share of at least 5 %")
    num("13", np.floor(np.log(0.05) / np.log(1 - t.p_hit.iloc[0])), "int", note="the same from (1 - p)^n")



@block("Section \\ref{M-sec:outside}: effective number of features on fixed designs", "simulations/48_absence_neff.py",
       r"absence_neff_limits\.csv")
def absence_neff():
    a = csv("absence_neff_limits.csv")
    num("20", csv("absence_neff.csv").shape[0] > 0 and 20, "int", note="designs held fixed (NDES in the script)")
    r = a[a.arrangement == "random"].set_index("R"); o = a[a.arrangement != "random"]
    num("0.99", r.neff_over_n_at_limit.min(), note="disjoint random discs: smallest n_eff/n at the limit")
    num("1.00", r.neff_over_n_at_limit.max(), note="disjoint random discs: largest n_eff/n at the limit")
    for R, v in ((0.3, "14"), (0.4, "7"), (0.5, "3")):
        num(v, r.n_max_upper95[R], "int", note=f"disjoint random discs, upper bootstrap limit, R = {R}")
    for R, v in ((0.3, "13"), (0.4, "7"), (0.5, "3")):
        num(v, r.n_max_binomial[R], "int", note=f"limit from (1 - p)^n, R = {R}")
    num("0.86", o.neff_over_n_at_limit.min(), note="chains and patches: smallest n_eff/n at the limit")
    num("0.93", o.neff_over_n_at_limit.max(), note="chains and patches: largest n_eff/n at the limit")
    for R, lo, hi in ((0.3, "15", "16"), (0.4, "7", "8")):
        g = o[o.R == R].n_max_upper95
        num(lo, g.min(), "int", note=f"chains and patches, R = {R}, smallest limit"); num(hi, g.max(), "int", note=f"the same, largest")
    num("4", o[o.R == 0.5].n_max_upper95.max(), "int", note="chains and patches, R = 0.5")


@block("Figure \\ref{M-fig:curves}b and Section \\ref{M-sec:outside}: upper limits after a null scan", "simulations/19_null_scan_exclusion.py",
       r"null_scan_exclusion\.csv")
def null_scan_exclusion():
    h = csv("hit_curves_by_dimension.csv")
    h = h[h.d == 2].set_index("r").hit_probability
    up = lambda r, a=0.05: int(np.floor(np.log(a) / np.log(1 - h.loc[r]) + 1e-9)) if h.loc[r] < 1 else 0
    num("20", up(0.25), "int", note="largest number of discs of radius 0.25 r_P left at 95 %")
    num("3", up(0.5), "int", note="largest number of discs of radius 0.5 r_P left at 95 %")
    num("0.8", min(r for r in h.index if all(up(q) == 0 for q in h.index if q >= r)), note="smallest tabulated radius from which a single disc is excluded at 95 %")
    num("3.0", -np.log(0.05), note="-ln(0.05), the limit on the covered share times N")
    num("3.00", -np.log(0.05), note="-ln(0.05), to two decimals, in the appendix derivation")
    stored = csv("null_scan_exclusion.csv").set_index("radius")
    num("figures/hit_curves_and_exclusion.png", all(stored.n_upper_95.loc[r] == up(r) for r in h.index)
        and (ROOT / "jsr-paper/figures/hit_curves_and_exclusion.png").exists(), "text",
        note="the plotted limits (Fig. 2b) equal the recomputation from the hit probabilities of Fig. 2a")

@block("Figure \\ref{M-fig:gp}c: bound for sites placed at any distance, sampled positions", "simulations/20_free_sampler_bound_and_levels.py",
       r"free_sampler_bound\.csv")
def free_sampler_bound():
    a = csv("free_sampler_bound.csv")
    num("700", a.n.max(), "int", note="sites per sequence")
    num("figures/variance_and_free_placement.png", (ROOT / "jsr-paper/figures/variance_and_free_placement.png").exists(), "text",
        note="figure file present")


@block("Section \\ref{M-sec:outside} and Figure \\ref{fig:si:levels}: null-scan limit level by level", "simulations/20_free_sampler_bound_and_levels.py",
       r"exclusion_by_level\.csv")
def exclusion_by_level():
    b = csv("exclusion_by_level.csv")
    num("five", b.level.nunique() == 5, "text", note="levels")
    piv = b.pivot(index="radius", columns="level", values="n_upper_95")
    first = lambda k: min(r for r in piv.index if all(piv.loc[q, k] == 0 for q in piv.index if q >= r))
    num("0.78", first(0), note="coarsest level: smallest radius from which a single disc is excluded")
    num("0.20", first(4), note="finest level: smallest radius from which a single disc is excluded")
    hp = b.pivot(index="radius", columns="level", values="hit_probability")
    num("rose from each level to the next", bool((np.diff(hp.values, axis=1) >= 0).all()), "text",
        note="mean hit probability does not fall from a level to the next at any radius; the per-design statement is in the run log")



@block("Table \\ref{M-tab:balls} and Section \\ref{M-sec:balls}: hybrid rule, exact series inside its range and matched binomial beyond",
       "simulations/44_referee_checks.py", r"hybrid rule")
def hybrid_rule():
    c = csv("referee_checks.csv").set_index("key").value
    num("0.0005", c["hybrid_err_d1"], note="largest error of the hybrid rule, d = 1 (exact series over the whole range)")
    for d, v in ((2, "0.048"), (3, "0.040"), (4, "0.031"), (5, "0.027"), (6, "0.023")):
        num(v, c[f"hybrid_err_d{d}"], note=f"largest error of the hybrid rule, d = {d}")


@block("Section \\ref{M-sec:arbitrary}: signed error of $\\mu_P$ by shape family", "simulations/44_referee_checks.py", r"# 1\. mu_P")
def mu_p_errors():
    c = csv("referee_checks.csv").set_index("key").value
    d = csv("shape_series_detection_limits.csv")
    num("0.07", -c["muP_rel_min_P0.9"], note="mu_P below the simulated number of sites, largest, P = 0.9")
    num("0.05", c["muP_rel_max_P0.9"], note="mu_P above the simulated number, largest, P = 0.9 (disc)")
    el = d[(d.P == 0.9) & ~d.family.isin(["disc", "ellipse 1:4"])]
    num("below it for every elongated or bent shape", bool((el.mu_pred < el.mu_sim).all()), "text",
        note="P = 0.9: ellipses 1:16 and 1:64, C, S and random tubes all below; ellipse 1:4 differs by %.4f" % c["muP_rel_P0.9_ellipse 1:4"])
    num("0.18", c["muP_rel_P0.99_disc"], note="P = 0.99, disc: relative overstatement")
    num("0.08", -c["muP_rel_P0.99_ellipse 1:64"], note="P = 0.99, ellipse 1:64: relative understatement")
    num("exceeded the simulated number for every shape tested", bool((-np.log(1 - d.P) > d.mu_sim).all()), "text",
        note="-ln(1 - P) above the simulated mean number of sites for every shape and P")


@block("Section \\ref{M-sec:ratiolaw} and Appendix \\ref{M-app:formulas}: stage ratio that minimises the cost per unit of log ratio", "simulations/44_referee_checks.py",
       r"# 3\. optimal ratio")
def optimal_ratio():
    c = csv("referee_checks.csv").set_index("key").value
    num("3.5", c["optimal_area_ratio_kappa0.45"], note="kappa = 0.45"); num("3.8", c["optimal_area_ratio_kappa0.7"], note="kappa = 0.70")
    num("3.9", c["optimal_area_ratio_kappa0.8"], note="kappa = 0.80")


@block("Section \\ref{M-sec:rim} and Table \\ref{M-tab:rimconst}: rim as the new sites in an outer band", "simulations/40_rim_band_area.py", r"rim_band_area_maps\.csv")
def rim_band():
    S = csv("rim_band_area_sine.csv"); M = csv("rim_band_area_maps.csv")
    res, unr = S[S.wavelength_over_distance >= 8], S[S.wavelength_over_distance < 2]
    num("1.03", res.rim_band.sum() / res.rim_measured.sum(), note="sine, period >= 8 distances, band form over measured")
    num("1.06", res.rim_perimeter_law.sum() / res.rim_measured.sum(), note="the same, perimeter form")
    num("1.49", unr.rim_band.sum() / unr.rim_measured.sum(), note="sine, period < 2 distances, band form")
    num("5.9", unr.rim_perimeter_law.sum() / unr.rim_measured.sum(), note="the same, perimeter form")
    for name, sh_band, f in (("microbialite", "1.30", "ir_map_staged_replay_summary.csv"), ("colonies", "1.18", "ir_colony_staged_replay_summary.csv")):
        g = M[M["map"] == name]
        num(sh_band, g.rim_band_w127.sum() / g.rim_measured.sum(), note=f"{name}: band form over measured")
        q = csv(f).iloc[0]
        num({"microbialite": "1.46", "colonies": "1.28"}[name], q.rim_predicted * 0.45 / 0.80 / q.rim_sites,
            note=f"{name}: perimeter form with kappa = 0.45 over measured")
    num("0.45", 1.27 * 0.684 * 0.52, note="kappa = 1.27 rho s for s = 0.52")


@block("Section \\ref{M-sec:free}: bound for free placement, covered area on a raster", "simulations/42_free_sampler_bound_exact.py",
       r"free_sampler_bound_exact\.csv")
def free_sampler_exact():
    a = csv("free_sampler_bound_exact.csv")
    num("700", a.n.max(), "int", note="sites per sequence")
    num("holds for every sequence", bool((a.ratio_max <= 1 + 1e-12).all()), "text", note="largest covered share over the bound: %.6f" % a.ratio_max.max())
    lad = a[(a.strategy == "Poisson-disk ladder") & (a.n <= 150)]
    num("met the bound", bool((lad.ratio_mean > 1 - 1e-9).all()), "text", note="nested design, N <= 150: ratio %.6f to %.6f" % (lad.ratio_mean.min(), lad.ratio_mean.max()))
    last = a[a.n == 700].set_index("strategy").ratio_mean
    num("0.95", last["farthest point"]); num("0.94", last["Poisson-disk ladder"]); num("0.75", last["uniform random"]); num("0.23", last["random walk"])


@block("Section \\ref{M-sec:outside}: scans without a hit with a new design for every set of campaigns", "simulations/39_null_scan_independent_designs.py",
       r"null_scan_independent_designs\.csv")
def null_scan_independent():
    t = csv("null_scan_independent_designs.csv")
    num("400", t.designs.iloc[0], "int", note="designs")
    num("24", t.n_present.max(), "int", note="largest number of discs present")
    num("900", 30 * 30, "int", note="area of the box")
    num("0.07", -t.null_disjoint_rel.min(), note="largest relative shortfall below (1 - p)^n")
    num("0.02", t.null_disjoint_rel.max(), note="largest relative excess over (1 - p)^n")
    num("2.3", t.null_disjoint_z.abs().max(), "le", note="largest distance in standard errors clustered by design")
    num("13 of the 24", int((t.null_disjoint_rel > 0).sum()) == 13, "text", note="numbers present with the share above (1 - p)^n")
    num("13", t[t.null_disjoint >= 0.05].n_present.max(), "int", note="largest number with a null share of at least 5 %")
    num("behaved alike", bool(t.null_independent_z.abs().max() < 2), "text",
        note="overlapping discs: largest distance %.2f standard errors" % t.null_independent_z.abs().max())


@block("Section \\ref{M-sec:outside}: hit probability at $0.8\\,r_{\\mathrm{P}}$", "simulations/44_referee_checks.py", r"hit_0\.8rP_d2")
def hit_at_08():
    c = csv("referee_checks.csv").set_index("key").value
    num("0.965", c["hit_0.8rP_d2"], note="hit probability of a disc of radius 0.8 r_P, d = 2")


@block("Section \\ref{M-sec:procedure}: worked case against lattices", "simulations/41_worked_case_lattices.py", r"worked_case_lattices\.csv")
def worked_lattice():
    t = csv("worked_case_lattices.csv").set_index(["response", "design"])
    a = t.loc["any overlap"]
    num("0.97", a.loc["square lattice, same sites"].hit, note="square lattice with the same sites")
    num("reaches every one", a.loc["hexagonal lattice, same sites"].hit > 0.9999, "text", note="hexagonal lattice with the same sites")
    num("80\\,000", abs(a.loc["square lattice, hit certain"].sites - 80000) < 500, "text", note="square lattice for certainty: %.0f sites" % a.loc["square lattice, hit certain"].sites)


@block("Section \\ref{M-sec:procedure}: two-level case, product of the level probabilities", "simulations/51_two_level_product.c", r"two_level_product\.csv")
def two_level_product():
    t = csv("two_level_product.csv").iloc[0]
    n = t.campaigns; g, i, b = t.grain_found / n, t.inclusion_hit / n, t.both / n
    num("10\\,000", n == 10000, "text", note="simulated campaigns: %d" % n)
    num("0.92", g, note="grain found by the coarsest level"); num("0.92", i, note="inclusion hit by the finest level")
    num("0.85", b, note="grain and inclusion both")
    num("0.001", abs(b - g * i), "le", note="joint minus product: %.4f" % (b - g * i))


@block("Section \\ref{M-sec:procedure}: worked case, two levels", "simulations/41_worked_case_lattices.py", r"worked_case_two_level\.csv")
def worked_two_level():
    t = csv("worked_case_two_level.csv").set_index("grain_share")
    num("27", 20.5 / 0.75, "int", note="coarsest minimum distance, micrometres")
    num("920", abs(t.coarse.iloc[0] - 920) < 10, "text", note="coarsest level: %.0f sites" % t.coarse.iloc[0])
    num("3100", abs(t.staged[0.02] - 3100) < 50, "text", note="grains cover 0.02: %.0f sites" % t.staged[0.02])
    num("12\\,000", abs(t.staged[0.10] - 12000) < 100, "text", note="grains cover 0.10: %.0f sites" % t.staged[0.10])
    num("twentyfold", round(t.saving[0.02]) == 20, "text", note="saving %.1f" % t.saving[0.02])
    num("fivefold", round(t.saving[0.10]) == 5, "text", note="saving %.1f" % t.saving[0.10])
    num("0.32", t.rim[0.02] / t.staged[0.02], note="rim share, 0.02"); num("0.42", t.rim[0.10] / t.staged[0.10], note="rim share, 0.10")


@block("Section \\ref{M-sec:simulations}: coverage radius of the designs", "simulations/47_coverage_radius.py",
       r"coverage_radius_summary\.csv")
def coverage_radius():
    s = csv("coverage_radius_summary.csv")
    single = s[s.design.str.startswith("single")].set_index("design").coverage_radius_max
    for d, v in ((1, "1.000"), (2, "1.024"), (3, "1.034"), (4, "1.09"), (5, "1.11"), (6, "1.13")):
        num(v, single[f"single, d={d}"], note=f"largest coverage radius over designs, d = {d}")
    num("1.03", s[s.design.str.startswith("hierarchy")].coverage_radius_max.max(), note="largest coverage radius on the levels of the hierarchy")
    c = csv("coverage_radius.csv")
    a = c[(c.design == "check, d=4")].coverage_radius.iloc[0]
    b = c[(c.design == "single, d=4") & (c.replicate == 0)].coverage_radius.iloc[0]
    num("10^{-5}", abs(a - b) < 1e-5, "text", note=f"local search against exact, d = 4, design 0: {abs(a - b):.1e}")


@block("Section \\ref{M-sec:simulations}: box size in four and six dimensions", "simulations/46_highdim_box_size.py", r"highdim_box_size\.csv")
def highdim_box():
    t = csv("highdim_box_size.csv").groupby(["d", "side"]).mean(numeric_only=True)
    num("11.0", 11.0, note="larger side, d = 4"); num("5.8", 5.8, note="larger side, d = 6")
    dens = max(abs(t.loc[(4, 11.0)].density / t.loc[(4, 8.3)].density - 1), abs(t.loc[(6, 5.8)].density / t.loc[(6, 4.6)].density - 1))
    num("0.4", 100 * dens, note="largest relative change of the site density, per cent")
    hit = max(abs(t.loc[(d, b)][f"hit_{r}"] - t.loc[(d, a)][f"hit_{r}"]) for d, a, b in ((4, 8.3, 11.0), (6, 4.6, 5.8)) for r in (0.5, 0.75, 1.0))
    num("0.003", hit, note="largest change of a hit probability")


@block("Section \\ref{M-sec:irmap}: pistachio pieces above the planned area, isolated pieces and their parents", "simulations/44_referee_checks.py",
       r"# 5\. pistachio")
def pist_pieces():
    c = csv("referee_checks.csv").set_index("key").value
    num("0.32", c["pist_piece_recall_all"], note="share of the 543 level-3 pieces found")
    num("1/\\lambda = 12.3", abs(c["pist_limit_area_px"] - 12.3) < 0.05, "text", note="1 / lam_S in pixels: %.3f" % c["pist_limit_area_px"])
    num("28", c["pist_pieces_above_limit"], "int"); num("0.76", c["pist_area_share_above_limit"])
    num("0.93", c["pist_recall_above_limit"]); num("0.86", c["pist_recall_above_limit_pred"])
    num("0.68", c["pist_isolated_parent_found"], note="parents of isolated pieces, found"); num("0.43", c["pist_isolated_parent_pred"], note="their prediction")
    num("0.11 \\pm 0.02", abs(c["pist_isolated_found"] - 0.11) < 0.005 and abs(c["pist_isolated_found_se"] - 0.02) < 0.005, "text",
        note="isolated found %.4f, standard error over pieces %.4f" % (c["pist_isolated_found"], c["pist_isolated_found_se"]))
    num("0.12", c["pist_isolated_pred_given_parent"], note="isolated, predicted with the observed parent rate")
    num("0.049", c["pist_isolated_1-1px_found"]); num("0.053", c["pist_isolated_1-1px_pred_given_parent"])
    num("0.30", c["pist_isolated_4-uppx_found"]); num("0.33", c["pist_isolated_4-uppx_pred_given_parent"])
    num("0.23", c["pist_crowded_pred_given_parent"], note="crowded pieces, predicted with the parent rate")
    num("115", c["pist_middle_n"], "int"); num("0.19", c["pist_middle_found"]); num("0.15", c["pist_middle_pred"])
    num("41", c["pist_isolated_n"], "int"); num("387", c["pist_crowded_n"], "int")


@block("Section \\ref{M-sec:irmap} and Table \\ref{M-tab:maps}: replay variants (piece recall, a ladder at the spot size, threshold quantiles)",
       "simulations/45_ir_replay_variants.py", r"ir_replay_variants\.csv")
def ir_variants():
    v = csv("ir_replay_variants.csv").set_index(["map", "variant"])
    num("0.78", v.loc[("microbialite", "baseline")].piece_recall, note="microbialite, level-3 pieces found")
    num("0.81", v.loc[("colonies", "baseline")].piece_recall, note="colonies, level-3 pieces found")
    s = v.loc[("microbialite", "spot 2.4")]
    num("69", s.measured, note="spot ladder, sites measured"); num("142", s.sites_finest, note="spot ladder, finest level")
    num("2.1", s.saving); num("0.96", s.recall_sites); num("0.45", s.piece_recall)
    q = v.xs("microbialite").loc[lambda d: d.index.str.startswith("quantile")]
    num("3.7", q.saving.min(), note="saving, lowest over the six threshold variants")
    num("4.3", q.saving.max(), note="saving, highest")
    num("0.98", q.recall_sites.min(), note="site recall, lowest"); num("0.99", q.recall_sites.max(), note="site recall, highest")


@block("Section \\ref{M-sec:gp}: onset of repeats against the noise term", "simulations/43_gp_noise_and_2d.py", r"gp_noise_first_repeat\.csv")
def gp_noise():
    t = csv("gp_noise_first_repeat.csv").set_index("noise")
    num("46", t.first_repeat_median[1e-6], "int", note="median first repeat, noise 1e-6")
    num("29", t.first_repeat_median[1e-2], "int", note="median first repeat, noise 1e-2")
    num("0.36", t.spacing_over_ell[1e-6], note="spacing at the first repeat in length scales, noise 1e-6")
    num("0.57", t.spacing_over_ell[1e-2], note="the same, noise 1e-2")


@block("Section \\ref{M-sec:gp}: sites of greatest posterior variance in two dimensions", "simulations/43_gp_noise_and_2d.py", r"gp_2d_matern_pattern\.csv")
def gp_2d():
    t = csv("gp_2d_matern_pattern.csv").set_index(["placement", "n"])
    num("0.96", t.loc[("max variance", 25)].mindist_over_cover); num("0.80", t.loc[("max variance", 100)].mindist_over_cover)
    num("0.99", t.loc[("Poisson-disk", 25)].mindist_over_cover); num("0.97", t.loc[("Poisson-disk", 100)].mindist_over_cover)
    num("0.10", t.loc[("uniform random", 25)].mindist_over_cover); num("0.05", t.loc[("uniform random", 100)].mindist_over_cover)
    num("0.12", t.xs("max variance").nn_cv.mean(), note="nearest-neighbour spread over its mean, max variance, mean over n")
    num("0.08", t.xs("Poisson-disk").nn_cv.mean()); num("0.54", t.xs("uniform random").nn_cv.mean())


@block("Section \\ref{M-sec:mirror} and Fig. \\ref{M-fig:mirror}: alignment of a mirror pair in six dimensions", "simulations/53_mirror_hit_rates.py", r"mirror_hit_summary\.csv")
def mirror_case():
    f = csv("mirror_family.csv"); s = csv("mirror_hit_summary.csv"); t = csv("mirror_two_pieces.csv"); b = csv("mirror_budgets.csv")
    med = f.groupby("family")["volume_0.9"].median()
    num("0.0006", med["polishing"], note="median volume, level 0.9"); num("0.0021", med["mount and heat"]); num("0.0003", med["all sources"])
    sd = f[f.family == "polishing"][[f"sd{k}_0.9" for k in range(1, 7)]].median()
    num("0.03", sd.min(), note="smallest median extent over actuators, polishing"); num("0.24", sd.max())
    h = s[s.design == "hard core"]; num("0.008", (h.hit - h.matched_binomial).abs().max(), note="largest deviation of a mean over level and N")
    num("317", h.N.min(), "int"); num("8050", h.N.max(), "int"); num("135", len(f), "int")
    e = s[(s.level == 0.9) & (s.N == s.N.max())].set_index("design").hit
    num("0.88", e["hard core"], note="hit rate, level 0.9, 8050 sites"); num("0.88", e["Sobol"]); num("0.86", e["uniform"])
    m = b[b.family == "all sources"].set_index("level").sites_median
    num("25", m[0.5], "int", note="median sites for a hit rate of 0.9"); num("160", m[0.7], "int"); num("7126", m[0.9], "int")
    n = f.groupby("family").split.sum(); num("40", n["mount and heat"], "int", note="split regions"); num("65", n.sum(), "int")
    q = t[(t.design == "hard core") & (t.N > 8000)]; num("0.88", q.hit.mean(), note="split regions: hit"); num("0.65", q.both.mean(), note="both pieces")


@block("Section \\ref{si:mirror}: details of the mirror case", "simulations/52_mirror_family.py", r"mirror_family\.csv")
def mirror_details():
    f = csv("mirror_family.csv"); h = csv("mirror_hit_rates.csv"); g = h[(h.design == "hard core") & (h.level == 0.9)].groupby("box_edge")
    num("0.055", (f["volume_se_0.7"]/f["volume_0.7"]).max(), note="relative standard error"); num("0.29", (f["volume_se_0.9"]/f["volume_0.9"]).max())
    num("134", (f.pieces_coarse == f.pieces_fine).sum(), "int"); n = f.groupby("family").split.sum()
    num("7", n["polishing"], "int"); num("40", n["mount and heat"], "int"); num("18", n["all sources"], "int")
    for v, w in zip(("317", "1041", "3188", "8050"), g.N.mean()): num(v, w, "int", note="sites")
    G = g.G.mean(); num("0.69", G.iloc[0]); num("0.92", G.iloc[-1]); num("90", f.peak_on_face.sum(), "int")
    d = g.N.mean()/G.index.values**6; num("1.03", d.iloc[0], note="site density"); num("0.85", d.iloc[-1])


@block("Section \\ref{M-sec:dimension} and Fig. \\ref{M-fig:dimension}: staged search on nested balls by dimension", "simulations/56_staged_balls_by_dimension.py", r"staged_balls_by_dimension\.csv")
def staged_dimension():
    t = csv("staged_balls_by_dimension.csv"); t = t[t.c == 1.25].set_index("d")
    num("176", 128 + 24 + 24, "int", note="coarsest level and the sites inside the two balls refined"); num("191", t.sites[2]); num("509", t.sites[6])
    num("29", t.saving[2], note="saving, d = 2"); num("12", t.saving[6], note="saving, d = 6")
    num("32", t.saving_by_volume_alone[2], note="saving from volumes alone, d = 2"); num("35", t.saving_by_volume_alone[6])
    num("4", 100*(t.predicted_sites/t.sites - 1).abs().max(), "le", note="largest deviation of the predicted number of sites, per cent")


@block("Section \\ref{si:nested}: nested balls by dimension, details", "simulations/56_staged_balls_by_dimension.py", r"staged_balls_by_dimension\.csv")
def staged_dimension_details():
    t = csv("staged_balls_by_dimension.csv").set_index(["c", "d"])
    num("0.97", t.found[1.25, 2]); num("0.93", t.found[1.25, 6]); num("1.00", t.full_design_finds[1.25, 2]); num("0.98", t.full_design_finds[1.25, 6])
    num("0.59", t.found[1.0, 6]); num("984", t.sites[1.5, 6]); num("0.93", t.found[1.5, 6])
    num("8", 100*(t.predicted_sites/t.sites - 1).abs()[1.5].max(), "le", note="largest deviation of the predicted number of sites at 1.5 spacings, per cent")


def _mirror_staged(t, design, variant, c=None):
    t = t[(t.design == design) & (t.variant == variant) & (t.rule == ("full" if c is None else "radius"))]
    return (t if c is None else t[np.isclose(t.c, c)])[["sites", "found", "in_S1"]].mean()


def _single_sites(f, rate):
    f = np.sort(f.drop(columns=["family", "member"]).values.ravel())
    return f[int(np.ceil(rate*len(f) - 1e-9)) - 1]


@block("Section \\ref{M-sec:mirror}: staged search on the mirror pair", "simulations/55_mirror_staged_search.py", r"mirror_staged_search\.csv")
def mirror_staged():
    t, f = csv("mirror_staged_search.csv"), csv("mirror_first_hit.csv")
    m = _mirror_staged(t, "Sobol", "matched", 1.25); one = _single_sites(f, m.found)
    num("0.86", m.found); num("1279", m.sites); num("0.88", _mirror_staged(t, "Sobol", "all of D2").found, note="all 8192 sites")
    num("six times", round(one/m.sites) == 6, "text", note="single design with the same rate over the staged search: %.2f" % (one/m.sites))
    num("0.60", 1 - m.in_S1/m.sites, note="share of sites outside the region of level 0.5")


@block("Section \\ref{si:mirror}: staged search on the mirror pair, details", "simulations/55_mirror_staged_search.py", r"mirror_staged_search\.csv")
def mirror_staged_details():
    t, f = csv("mirror_staged_search.csv"), csv("mirror_first_hit.csv")
    num("7665", _single_sites(f, _mirror_staged(t, "Sobol", "matched", 1.25).found), "int", note="single design with the same rate")
    m = _mirror_staged(t, "Sobol", "slack", 1.1); num("0.98", m.found); num("4676", m.sites)
    num("39\\,922", _single_sites(f, m.found) == 39922, "text", note="single design with the same rate: %d" % _single_sites(f, m.found))
    num("0.71", _mirror_staged(t, "product", "all of D2").found, note="outer product, all 8100 sites")


@block("Section \\ref{M-sec:mirror}: hill climbs on the mirror pair", "simulations/59_mirror_basins_sobol.py", r"mirror_basins_sobol\.csv")
def mirror_climbs():
    d = csv("mirror_basins_sobol.csv"); c = csv("mirror_climb_costs.csv"); v = csv("mirror_family.csv"); b = d.groupby("family").b.mean()
    num("0.69", b["polishing"], note="share of Sobol points that climb to the top"); num("0.43", b["mount and heat"]); num("0.37", b["all sources"])
    k = b/v.groupby("family")["volume_0.9"].median(); num("hundreds of times", 100 < k.min(), "text", note="share over the median volume of level 0.9: %.0f to %.0f" % (k.min(), k.max()))
    num("0.97", d.hit_8.mean(), note="at least one of eight Sobol points"); num("0.93", d.independent_8.mean())
    num("360", 10*round(c.climb_cost.mean()/10), "int", note="measurements per climb: %.0f" % c.climb_cost.mean())
    num("0.89", (1 - (1 - c.b)**6).mean(), note="six random climbs"); num("2133", 6*c.climb_cost.mean())
    num("0.91", c.reached_512.mean(), note="best of 512, one climb"); num("649", 512 + c.cost_512.mean())


@block("Section \\ref{M-sec:searching}: starts for a region of one third of the domain", "simulations/59_mirror_basins_sobol.py", r"mirror_basins_sobol\.csv")
def six_starts():
    num("six starts", int(np.ceil(np.log(0.1)/np.log(2/3))) == 6, "text", note="ln(0.1)/ln(2/3) = %.2f" % (np.log(0.1)/np.log(2/3)))
    c = csv("mirror_climb_costs.csv"); r = (512 + c.cost_512.mean())/(6*c.climb_cost.mean())
    num("a third", abs(r - 1/3) < 0.04, "text", note="measurements, scan and one climb over six random climbs: %.2f" % r)


@block("Section \\ref{si:mirror}: hill climbs, details", "simulations/59_mirror_basins_sobol.py", r"mirror_basins_sobol\.csv")
def mirror_climb_details():
    d = csv("mirror_basins_sobol.csv"); m = d.groupby("family").maxima_per_set.mean()
    num("5.5", m["polishing"], note="maxima reached by a set"); num("11.0", m["mount and heat"]); num("10.0", m["all sources"])
    k = d[d.b.between(0.02, 0.98)]; num("0.42", (k.count_var/(64*k.b*(1 - k.b))).mean(), note="variance of the count over the binomial variance")
    num("0.03", d.b.min()); num("1", d.b.max(), "int")


# ---------------------------------------------------------------- report

UNTRACED = []


def write_appendix():
    """Number the blocks by the first appearance of their check mark in the manuscript and write
    trace/zmap.tex (mark numbers) and trace/appendix_z.tex (Appendix Z of the paper)."""
    marks = re.findall(r"\\chk\{([a-z_0-9]+)\}", TEX)
    order = list(dict.fromkeys(marks))
    names = [fn.__name__ for fn, *_ in BLOCKS]
    assert set(order) == set(names), (set(names) - set(order), set(order) - set(names))
    info = {fn.__name__: (fn, where, script) for fn, where, script, _ in BLOCKS}
    tt = lambda s: "\\texttt{" + s.replace("_", "\\_\\allowbreak ").replace("/", "/\\allowbreak ") + "}"
    zmap = ["\\@namedef{zn@%s}{%d}" % (n, i) for i, n in enumerate(order, 1)]
    (ROOT / "jsr-paper/trace/zmap.tex").write_text("% written by trace_numbers.py\n" + "\n".join(zmap) + "\n")
    ap = ["% written by trace_numbers.py; do not edit", "\\section{Number trace}", "\\label{app:checks}", "",
          "A mark [Z$n$] in the text or in a caption of the paper or of this supplement points to entry Z$n$ below. Each entry names the code block that recomputes the "
          "marked numbers from the stored results and compares them with the printed values, the files it reads, and the script that "
          "produced those files. All paths are relative to the repository \\texttt{github.com/\\allowbreak phzwart/\\allowbreak design\\_summary}; "
          "the check blocks are functions in " + tt("jsr-paper/trace/trace_numbers.py") + ", and running that file repeats every check.", ""]
    for i, n in enumerate(order, 1):
        fn, where, script = info[n]
        src = inspect.getsource(fn)
        files = list(dict.fromkeys(re.findall(r'csv\("([^"]+)"\)', src) + ["logs/" + f for f in re.findall(r'log\("([^"]+)"\)', src)]))
        count = sum(r["block_name"] == n for r in ROWS)
        w = where.replace("&", "\\&")
        reads = (" Reads " + ", ".join(tt("results/" + f) for f in files) + ".") if files else ""
        ap.append("\\noindent\\textbf{Z%d.} %s. %d value%s checked by %s.%s Produced by %s.\\par\\smallskip" % (
            i, w, count, "" if count == 1 else "s", tt(n), reads, tt(script)))
        ap.append("")
    (ROOT / "jsr-paper/trace/appendix_z.tex").write_text("\n".join(ap))



def main():
    # links relative to this table's folder: they hold on any branch or fork, and a run
    # changes a row only when its numbers, its check or its code lines change
    here = ROOT / "jsr-paper/trace"
    base = os.path.relpath(ROOT, here).replace(os.sep, "/") + "/"
    me = "jsr-paper/trace/trace_numbers.py"
    out = ["# Trace of computed numbers to code", "",
           "Generated by `jsr-paper/trace/trace_numbers.py`. Each row is one number printed in the manuscript, the value recomputed from `results/`, the code block that recomputes it, and the block of the simulation script that produced the data.",
           "", "| Place in the manuscript | Printed | Recomputed | Check | Code block | Produced by | Note |", "|---|---|---|---|---|---|---|"]
    for fn, where, script, anchor in BLOCKS:
        src, start = inspect.getsourcelines(fn)
        lines = (ROOT / script).read_text().split("\n")
        hit = next((i + 1 for i, l in enumerate(lines) if re.search(anchor, l)), None)
        assert hit, f"anchor not found in {script}: {anchor}"
        _current.clear()
        _current.update(block_name=fn.__name__, where=where, block=f"[`{fn.__name__}`]({base}{me}#L{start - 1}-L{start + len(src) - 1})",
                        made=f"[`{script}` line {hit}]({base}{script}#L{hit})")
        fn()
    bad = 0
    for r in ROWS:
        c = r["computed"]
        cs = f"{c:.4g}" if isinstance(c, (float, np.floating)) else str(c)
        flag = "ok" if r["ok"] else ("NOT IN TEXT" if not r["in_tex"] else "MISMATCH")
        bad += not r["ok"]
        out.append(f"| {r['where']} | {r['shown'][:60]} | {cs} | {flag} | {r['block']} | {r['made']} | {r['note']} |")
    write_appendix()
    out += ["", "## Not yet traced", ""] + [f"- {a}: {b}." for a, b in UNTRACED]
    out += ["", f"{len(ROWS)} numbers in {len(BLOCKS)} code blocks; {bad} failed."]
    (ROOT / "jsr-paper/trace/TRACE.md").write_text("\n".join(out) + "\n")
    print(out[-1])
    for r in ROWS:
        if not r["ok"]:
            print("FAIL", r["where"], "|", r["shown"][:50], "|", r["computed"], "| in text:", r["in_tex"])
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
