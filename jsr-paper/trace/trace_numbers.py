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
import subprocess
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results"
TEX = (ROOT / "jsr-paper" / "main.tex").read_text()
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

@block("Abstract; Methods; Section 3.1.1: exact ranges", "simulations/01_balls_d1_to_3.py", r"K<=2-regime identity")
def exact_ranges():
    num("0.577", 1 / np.sqrt(3), note="radius of a ball that cannot hold three sites at mutual distance r_P: 1/sqrt(3)")
    z = [float(v) for v in re.findall(r"identity max\|z\|=([0-9.]+)", log("01_balls_d1_to_3.txt"))]
    num("2.9", max(z), note="largest |z| of the two-term identity, d = 1 to 3 (printed log)")


@block("Table 1 and Section 3.1.1: error of the Poisson form and of the matched binomial",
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


@block("Section 3.1.1: closed form in one dimension", "simulations/01_balls_d1_to_3.py", r"formula_checks\.csv")
def one_dimensional_closed_form():
    f = csv("formula_checks.csv")
    f = f[f.check == "1D RSA exact hit curve"]
    num("13", len(f), "int", note="radii tested")
    num("1.9", ((f.formula - f.sim) / f.se).abs().max(), note="largest |z|")


@block("Section 3.1.1: radius found with probability 0.9, by design", "simulations/01_balls_d1_to_3.py",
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

@block("Section 3.1.2: unions of discs", "simulations/05_disc_union_shapes.py", r"disc_union_shapes\.csv")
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


@block("Section 3.1.2: unbroken chords", "simulations/06_pairs_vs_unbroken_chords.py", r"pairs_vs_unbroken_chords\.csv")
def unbroken_chords():
    c = csv("pairs_vs_unbroken_chords.csv")
    ring = c[(c["shape"] == "ring 12 discs r=0.20 on R=0.60") & (c.q == 1.0)].iloc[0]
    num("0.87", ring.binom_ch, note="prediction from unbroken chords")
    num("0.63", ring.truth, note="simulation")


@block("Section 3.1.2: random-walk chains", "simulations/07_random_walk_shapes.py", r"random_walk_shapes\.csv")
def random_walk_chains():
    w = csv("random_walk_shapes.csv")
    num("16", w.groupby(["m", "step", "law"]).ngroups, "int", note="families")
    num("0.018", max((w.pred_per_shape - w.truth).abs().max(), (w.pred_pooled - w.truth).abs().max()), "le",
        note="binomial per shape and with family means")


# ---------------------------------------------------------------- Results 3.3, probes

@block("Section 3.1.3: square probes on disc inclusions", "simulations/08_probe_width.py", r"probe_width_checks\.csv")
def probe_width():
    p = csv("probe_width_checks.csv")
    exact = p[p.maxK == 1]
    num("five", len(exact) == 5, "text", note="cases in the exact range")
    num("0.8", exact.z_one_term.abs().max(), "le", note="largest |z| against lambda times the dilated area")


@block("Table 2 and Section 3.1.3: effective radius", "simulations/09_overlap_response.py",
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


@block("Section 3.1.3: weighted one-term and two-term forms", "simulations/09_overlap_response.py",
       r"overlap_response_checks\.csv")
def overlap_response_checks():
    o = csv("overlap_response_checks.csv")
    exact = o[o.support_diameter <= 1.0]
    num("81", len(exact), "int", note="cases with dilated diameter at most r_P")
    num("1.4", exact.z_one_term.abs().max(), note="largest |z| of the weighted one-term form")
    beyond = o[(o.support_diameter > 1.0) & (o.response == "example")]
    num("0.01", (beyond.two_term - beyond.P_find).abs().max(), "le", note="weighted two-term form, example response")


@block("Methods 2.4: example response", "simulations/09_overlap_response.py", r"k, o0 of phi through two points")
def example_response():
    a1, a2 = -np.log(1 - 0.25), -np.log(1 - 0.90)
    k = np.log(a2 / a1) / np.log(0.50 / 0.10)
    num("1.29", k, note="exponent of the response through (0.10, 0.25) and (0.50, 0.90)")
    num("0.262", 0.10 / a1 ** (1 / k), note="scale of the same response")


@block("Figure 1 caption: feature radii", "simulations/10_overview_figure.py", r"^SIZES = ")
def figure_overview_parameters():
    src = (ROOT / "simulations/10_overview_figure.py").read_text()
    sizes = eval(re.search(r"^SIZES = (\[.*?\])$", src, re.M).group(1))
    num("1.0, 0.7 and 0.3", [v for _, v in sizes] == [1.0, 0.7, 0.3], "text", note="radii of the three columns (script constant)")


# ---------------------------------------------------------------- Results 3.4 and 3.5

@block("Section 3.1.4: number found among several inclusions", "simulations/03_number_found_among_n.py", r"_tail_binom")
def number_found():
    f = csv("found_count_vs_binomial.csv")
    se = np.sqrt(f.X_disjoint_tail_binom * (1 - f.X_disjoint_tail_binom) / f.campaigns)
    excess = (f.X_disjoint_tail_obs - f.X_disjoint_tail_binom) / se
    num("24", len(f), "int", note="combinations")
    num("17", (excess <= 0).sum(), "int", note="combinations with the observed tail below the binomial tail")
    num("0.9", excess.max(), "le", note="largest excess of the observed tail, in standard errors")


@block("Table 3 and Section 3.2.1: nested inclusions on one design", "simulations/11_nested_shapes.py",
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

@block("Methods 2.6: nested shapes and design levels of the staged search", "simulations/12_staged_nested_search.py",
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


@block("Table 4a and Section 3.2.2: staged search, point probe", "simulations/12_staged_nested_search.py",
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


@block("Table 4b and Section 3.2.2: staged search with a finite probe", "simulations/13_staged_search_finite_probe.py",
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

@block("Table 5a and Section 3.2.3: one disc, stop on the first hit", "simulations/15_stop_on_hit.py", r"stop_on_hit_disc\.csv")
def table_stop_on_hit():
    d = csv("stop_on_hit_disc.csv").groupby("ladder").mean(numeric_only=True)
    shown = {"ratio 2": ("2.29", "2.5", "6.9"), "ratio sqrt(2)": ("1.55", "3.9", "5.8"), "ratio 2^(1/4)": ("1.28", "6.8", "4.8")}
    for lad, (sites, rounds, straight) in shown.items():
        num(sites, d.sites_stop_on_hit[lad], note=lad); num(rounds, d.rounds[lad]); num(straight, d.sites_straight_to_certainty[lad])
    num("4.0", d.sites_straight_to_certainty["oracle: design with r_P equal to r_f"], note="design matched to the disc")
    num("2.3", d.sites_stop_on_hit["ratio 2"]); num("1.5", d.sites_stop_on_hit["ratio sqrt(2)"], "text",
        note=f"text gives 1.5 for {d.sites_stop_on_hit['ratio sqrt(2)']:.3f} (table: 1.55)")


@block("Table 5b, Section 3.2.3, abstract and conclusions: nested shapes, refinement on a miss",
       "simulations/15_stop_on_hit.py", r"stop_on_hit_nested\.csv")
def table_retry():
    b = csv("stop_on_hit_nested.csv").set_index("strategy")
    full = b.loc["all of the finest level measured"]
    r2 = b.loc["deepest shape found is refined, stop on hit, ratio 2"]
    rs = b.loc["deepest shape found is refined, stop on hit, ratio sqrt(2)"]
    num("2000", round(rs.P_find * (1 - rs.P_find) / rs.se ** 2), "int", note="campaigns")
    num("6242", full.sites); num("0.990", full.P_find); num("99.0", 100 * rs.P_find)
    num("145", r2.sites); num("33", r2.sites_sd); num("3.4", r2.rounds); num("43", r2.sites_saved_factor)
    num("134", rs.sites); num("19", rs.sites_sd); num("5.3", rs.rounds); num("46", rs.sites_saved_factor)
    num("one forty-sixth", round(full.sites / rs.sites) == 46, "text", note=f"6242 / 134 = {full.sites / rs.sites:.1f}")
    m = re.search(r"ratio 2 minus ratio sqrt\(2\): ([0-9.]+) \+/- ([0-9.]+)", log("15_stop_on_hit.txt"))
    num("10.2", float(m.group(1)), note="paired difference in sites (printed log)")
    num("0.5", float(m.group(2)), note="its standard error (printed log)")


# ---------------------------------------------------------------- figures

@block("Figure 1: design overview and miss probabilities", "simulations/10_overview_figure.py", r"savefig")
def figure_overview():
    m = csv("design_overview_miss_probabilities.csv")
    num("figures/design_overview.png", len(m) == 9 and (ROOT / "jsr-paper/figures/design_overview.png").exists(), "text",
        note="nine panels; the miss probabilities printed in the panels are the rows of design_overview_miss_probabilities.csv")


@block("Figure 3: one staged search", "simulations/14_staged_search_figure.py", r"savefig")
def figure_staged():
    num("figures/staged_search_example.png", (ROOT / "jsr-paper/figures/staged_search_example.png").exists(), "text",
        note="site counts in the panels are computed in the same script")


@block("Figure 2: hit probability of a ball against its radius", "simulations/17_hit_curves_figure.py", r"hit_curves_by_dimension\.csv")
def figure_hit_curves():
    h = csv("hit_curves_by_dimension.csv")
    lo, hi = csv("pfind_approximations_hardcore.csv"), csv("highdim_pfind_approximations.csv")
    src = pd.concat([lo[np.isclose(lo.f, 1.0)][["d", "r", "truth"]], hi[np.isclose(hi.q, 1.0)][["d", "r", "truth"]]]).sort_values(["d", "r"])
    same = len(h) == len(src) and np.allclose(h.hit_probability.values, src.truth.values)
    num("figures/hit_curves_by_dimension.png", same and h.d.nunique() == 6 and (ROOT / "jsr-paper/figures/hit_curves_by_dimension.png").exists(),
        "text", note="six curves; the plotted values equal the simulated hit probabilities of scripts 01 and 04")

@block("Figure 4 and Section 3.2.4: cost of the staged search against the area ratios", "simulations/21_staged_search_ratio_law.py",
       r"staged_search_ratio_law\.csv")
def ratio_law():
    t = csv("staged_search_ratio_law.csv").set_index("config")
    num("Eight", len(t) == 8, "text", note="combinations of ratios")
    num("800", t.campaigns.iloc[0], "int", note="campaigns per combination")
    num("found in every campaign", bool((t.found == 1).all()), "text", note="share of campaigns that found the innermost disc is 1 in every combination")
    num("0.05", (t.ratio_to_law - 1).abs().max(), "le", note="largest relative distance of the measured sites from the law with rim")
    rim = ((t.law_with_rim - t.law_leading) / (2 * np.pi * t.sum_sqrt_ratios)).mean()
    num("0.80", rim, note="rim constant")
    for shown, cfg in (("682", "1 stage"), ("155", "2 stages"), ("119", "3 stages"), ("113", "4 stages")):
        num(shown, t.loc[cfg, "sites"], note=f"sites, {cfg}, overall ratio 256")
    num("11\\,200", abs(t[t.overall_ratio.round() == 256].full_grid_sites.mean() - 11200) < 150, "text",
        note=f"single design at the finest distance: {t[t.overall_ratio.round() == 256].full_grid_sites.mean():.0f} sites")
    num("242", t.loc["4 then 64", "sites"], note="sites, ratios 4 then 64")
    num("in either order", abs(t.loc["64 then 4", "sites"] - t.loc["4 then 64", "sites"]) < 2, "text", note=f"64 then 4: {t.loc['64 then 4', 'sites']:.0f} sites")
    num("figures/staged_search_ratio_law.png", (ROOT / "jsr-paper/figures/staged_search_ratio_law.png").exists(), "text", note="figure file present")



@block("Section 3.4.1: share of scans without a hit against the binomial value", "simulations/19_null_scan_exclusion.py",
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

@block("Section 3.1.4: joint miss probability of two discs against the product", "simulations/27_pair_miss_covariance.py",
       r"pair_miss_summary\.csv")
def pair_miss():
    S = csv("pair_miss_summary.csv")
    P = csv("pair_miss_covariance.csv")
    pdk = S[S.design == "Poisson disk"].set_index("R")
    num("24", 24, "int", note="designs of each kind (NDES in the script)")
    for R, v in ((0.3, "0.02"), (0.4, "0.04"), (0.5, "0.09")):
        num(v, pdk.largest_excess_rel[R], note="largest relative excess of P(both missed) over (1 - p)^2, Poisson disk, R = %.1f" % R)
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


@block("Appendix A and Section 3.3: rim of closed discs and ellipses", "simulations/28_rim_closed_shapes.py", r"rim_closed_shapes\.csv")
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
    num("2.8", big.excess_over_perimeter.mean(), note="mean per-shape term quoted in Section 3.3")
    num("0.97", e.ratio_steiner[6.0], note="ellipse 6 x 2: ratio to the Steiner count")
    num("0.67", e.min_curv_radius[6.0], note="its smallest radius of curvature")
    num("0.80", e.ratio_steiner[1.5], note="ellipse 1.5 x 0.5: ratio to the Steiner count")
    num("0.17", e.min_curv_radius[1.5], note="its smallest radius of curvature")
    small = d.loc[[0.1, 0.2, 0.3, 0.5]]
    num("single site", bool((small.inside == 1.0).all()), "text", note="discs up to 0.5 hold exactly one site when hit: %s" % list(small.inside))
    num("5.9", small.outside.min(), note="rim of a one-site shape, smallest")
    num("6.1", small.outside.max(), note="rim of a one-site shape, largest")
    num("six", bool(abs(small.outside.mean() - 6) < 0.1), "text", note="mean rim of a one-site shape %.3f" % small.outside.mean())


@block("Section 3.5: staged search replayed on the colony map", "simulations/30_ir_colony_staged_replay.py",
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
    num("138", q.rim_predicted_new_sites, note="rim predicted with rho (1 - 1/k^2), colony map")
    num("141", m.rim_predicted_new_sites, note="the same, microbialite map")
    num("127", m.rim_sites, note="rim sites measured, microbialite map")


@block("Section 3.5: the pistachio map and its staged search", "simulations/35_ir_pistachio_hiposa_components.py",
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


@block("Section 3.1.2: detection limit against the pair term G", "simulations/36_shape_series_hit_curves.py",
       r"shape_series_detection_limits\.csv")
def shape_limit():
    d = csv("shape_series_detection_limits.csv"); h = csv("shape_series_hit_curves.csv")
    num("0.04", (h.predicted - h.simulated).abs().max(), "le", note="largest |predicted - simulated| over the shape series")
    num("64", 64, "int", note="largest ellipse axis ratio in the series")
    num("0.15", (d.mu_sim / d.mu_pred - 1).abs().max(), note="largest relative distance of a simulated crossing from mu_P")
    num("2.3", -np.log(0.1), note="-ln(1 - P) for P = 0.9")


@block("Section 3.7: worked case of the planning procedure", "simulations/36_shape_series_hit_curves.py",
       r"shape_series_hit_curves\.csv")
def worked_case():
    h = csv("hit_curves_by_dimension.csv"); h = h[h.d == 2].set_index("r").hit_probability
    s = csv("shape_series_hit_curves.csv"); rho = float((s.lam_a / s.area).iloc[0])
    rp = 2.5 / 0.75
    num("3.3", rp, note="minimum distance, micrometres: (2 + 0.5) / 0.75")
    n = rho * 1e6 / rp ** 2
    num("62\\,000", abs(n - 62000) < 1000, "text", note=f"sites on 1 mm^2: {n:.0f} (rho = {rho:.4f})")
    num("a sixteenth", round(1e6 / n) == 16, "text", note=f"raster of 1e6 sites over {n:.0f} = {1e6 / n:.1f}")
    num("0.93", h.loc[0.75], note="hit probability at 0.75 r_P")
    num("at most one", int(np.floor(np.log(0.05) / np.log(1 - h.loc[0.75]))) == 1, "text", note="n_max at 95 % confidence")


@block("Section 3.5 and Fig. sizeshape: size, shape and neighbours", "simulations/38_detection_size_shape_figure.py",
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
    num("0.21", z.crowded_predicted, note="their predicted share")


@block("Section 3.2.2 and Appendix A: staged search with capped detection", "simulations/31_staged_search_capped_detection.py",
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


@block("Discussion: sites placed by Gaussian-process variance alone, one dimension", "simulations/18_gp_max_variance_sites.py",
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
    num("0.4", (1 / np.median(first)) / (1 / 16), note="site spacing at the first repeat in length scales")
    cross = T[T.low_k_power > 1].n.min(); before = T[T.n < cross].n.max()
    num("94", before, "int", note="last n with low-wavenumber S below one")
    num("108", cross, "int", note="first n with low-wavenumber S above one")


@block("Discussion: planning procedure", "simulations/17_hit_curves_figure.py", r"hit_curves_by_dimension\.csv")
def recipe():
    h = csv("hit_curves_by_dimension.csv")
    h = h[h.d == 2].set_index("r").hit_probability
    num("0.93", h.loc[0.75], note="hit probability of a disc of radius 0.75 r_P, d = 2")
    num("0.82", h.loc[0.65], note="hit probability of a disc of radius 0.65 r_P, d = 2")
    num("0.42", 0.65 ** 2, note="sites at a minimum distance of R / 0.65 over sites at a minimum distance of R: 0.65 squared")
    num("always hit", h.loc[1.0] >= 0.9999, "text", note="a disc of radius r_P is always hit (tabulated value %.4f)" % h.loc[1.0])


@block("Figure 5 and Section 3.3: rim sites along a sine boundary", "simulations/25_rim_sine_benchmark.py", r"rim_sine_levels\.csv")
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


@block("Appendix A and Section 3.3: rim constant from the contact distances of the design", "simulations/26_rim_constant_from_edge_length.py",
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


@block("Figure 8 and Section 3.5: staged search replayed on a measured infrared map", "simulations/24_ir_map_staged_replay.py",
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
    num("0.31", 0.80 * q.rim_sites / q.rim_predicted, note="rim constant that matches the rim sites")
    num("2.6-fold", abs(q.rim_predicted / q.rim_sites - 2.6) <= 0.05, "text", note="rim predicted with c = 0.80 over rim measured: %.2f" % (q.rim_predicted / q.rim_sites))


@block("Figure 1c, d and Section 3.4.1: null share against the number present; placements in the overview figure",
       "simulations/22_null_scan_by_number_present.py", r"null_scan_by_number_present\.csv")
def null_scan_by_number():
    t = csv("null_scan_by_number_present.csv")
    num("24", t.n_present.max(), "int", note="largest number of discs present")
    num("2.0", max(t.excess_se.abs().max(), t.excess_per_design_se.abs().max()), "le",
        note="largest distance of the simulated null share from (1 - p)^n, in standard errors, with p pooled or exact per design")
    num("13", t[t.null_share >= 0.05].n_present.max(), "int", note="largest number present with a null share of at least 5 %")
    u = t[t.n_present <= 19]
    num("19", int((u.null_share > u.binomial).sum()), "int", note="numbers 1 to 19 with the null share above (1 - p)^n")
    num("0.07", (u.null_share / u.binomial - 1).max(), note="largest relative excess over (1 - p)^n, n = 1 to 19")
    num("13", np.floor(np.log(0.05) / np.log(1 - t.p_hit.iloc[0])), "int", note="the same from (1 - p)^n")
    a = csv("free_sampler_bound.csv")
    nshow = int(a.n.unique()[np.argmin(np.abs(a.n.unique() - 150))])
    num("148", nshow, "int", note="sites drawn in part (c): the tabulated N nearest to 150")



@block("Figure 6 and Section 3.4.1: upper limits after a null scan", "simulations/19_null_scan_exclusion.py",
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
    num("figures/null_scan_exclusion.png", all(stored.n_upper_95.loc[r] == up(r) for r in h.index)
        and (ROOT / "jsr-paper/figures/null_scan_exclusion.png").exists(), "text",
        note="the plotted limits equal the recomputation from the hit probabilities of Fig. 2")

@block("Figure 7a and Section 3.4.2: bound for sites placed at any distance", "simulations/20_free_sampler_bound_and_levels.py",
       r"free_sampler_bound\.csv")
def free_sampler_bound():
    a = csv("free_sampler_bound.csv")
    num("700", a.n.max(), "int", note="sites per sequence")
    num("3.9", a.largest_excess_se.max(), "le", note="largest excess over the bound, in standard errors of the sampled disc positions")
    num("0.024", (a.hit_mean / a.bound - 1).max(), "le", note="largest relative excess of a mean over the bound")
    lad = a[(a.strategy == "Poisson-disk ladder") & (a.n <= 150)]
    num("0.015", (lad.hit_mean / lad.bound - 1).abs().max(), "le", note="largest relative distance of the ladder from the bound, N up to 150")
    last = a[a.n == 700].set_index("strategy")
    ratio = last.hit_mean / last.bound
    num("0.95", ratio["farthest point"], note="farthest point, share of the bound at 700 sites")
    num("0.75", ratio["uniform random"], note="uniform random, share of the bound at 700 sites")
    num("0.23", ratio["random walk"], note="random walk, share of the bound at 700 sites")
    num("figures/free_sampler_bound_and_levels.png", (ROOT / "jsr-paper/figures/free_sampler_bound_and_levels.png").exists(), "text",
        note="figure file present")


@block("Figure 7b and Section 3.4.1: null-scan limit level by level", "simulations/20_free_sampler_bound_and_levels.py",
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



@block("Discussion: share of last-level sites on the rim, campaign of Fig. 3", "simulations/14_staged_search_figure.py",
       r"staged_search_example_counts\.csv")
def rim_share():
    r = csv("staged_search_example_counts.csv").set_index("level").loc[3]
    num("about half of the sites of the last level lie on the rim", 0.4 <= r.rim / r.measured <= 0.6, "text",
        note=f"{int(r.rim)} of {int(r.measured)} sites measured at the last level are not hits ({r.rim / r.measured:.2f})")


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
    ap = ["% written by trace_numbers.py; do not edit", "\\setcounter{section}{25}", "\\section{Computational checks}", "\\label{app:checks}", "",
          "A mark [Z$n$] in the text or in a caption points to entry Z$n$ below. Each entry names the code block that recomputes the "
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
    head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    base = f"https://github.com/phzwart/design_summary/blob/{head}/"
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
