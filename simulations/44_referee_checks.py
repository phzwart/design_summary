"""Checks computed from stored results, for the second round of review.

1. Signed relative error of mu_P (the matched-binomial number of sites for a target P) against the simulated
   crossing, by shape family (script 36).
2. Largest error of the hybrid rule for a ball: the exact truncated series where it holds (two terms up to r_P in one
   dimension, up to 0.577 r_P otherwise), the matched binomial beyond (scripts 01 and 04).
3. Area ratio per stage that minimises the site law per unit of log area ratio,
   (rho pi a + 2 pi kappa sqrt(a)) / ln a, for the rim constants in use.
4. Hit probability of a disc of radius 0.8 r_P on a maximal Poisson-disk design (script 01).
5. Pistachio map (scripts 33, 35, 38): recall of level-3 pieces above the planned detection area; isolated pieces by
   size; isolated pieces predicted with the observed find rate of their parent level-2 piece in place of its
   prediction; pieces between 3 and 6 pixels from a neighbour.
6. Microbialite replay (script 24): the site budget split into coarse level, area terms and rim.

Writes referee_checks.csv (one row per number) in the current directory.

Usage: python simulations/44_referee_checks.py
"""
import pathlib

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
RHO = 0.684
out = []


def put(key, value, note=""):
    out.append(dict(key=key, value=float(value), note=note))
    print(f"{key:45s} {value:10.4f}  {note}")


# 1. mu_P
D = pd.read_csv(RES / "shape_series_detection_limits.csv")
D["rel"] = D.mu_pred / D.mu_sim - 1
for P in sorted(D.P.unique()):
    for fam, g in D[D.P == P].groupby("family"):
        put(f"muP_rel_P{P}_{fam}", g.rel.iloc[0], "mu_P / simulated - 1")
for P in sorted(D.P.unique()):
    g = D[D.P == P]
    put(f"muP_rel_min_P{P}", g.rel.min()); put(f"muP_rel_max_P{P}", g.rel.max())

# 2. hybrid rule
lo = pd.read_csv(RES / "pfind_approximations_hardcore.csv"); hi = pd.read_csv(RES / "highdim_pfind_approximations.csv")
lo = lo[lo.r <= 1.0]
for d in range(1, 7):
    g = lo[lo.d == d] if d <= 3 else hi[hi.d == d]
    rex = 1.0 if d == 1 else 1 / np.sqrt(3)
    ex = g[g.r <= rex + 1e-9]
    be = g[g.r > rex + 1e-9]
    e_ex = (ex.series2 - ex.truth).abs().max() if len(ex) else 0.0
    e_be = (be.binom - be.truth).abs().max() if len(be) else 0.0
    put(f"hybrid_err_d{d}", max(e_ex, e_be), f"exact part {e_ex:.4f}, binomial part {e_be:.4f}")

# 3. optimal ratio per stage
a = np.linspace(1.2, 40, 20000)
for kappa in (0.45, 0.70, 0.80):
    f = (RHO * np.pi * a + 2 * np.pi * kappa * np.sqrt(a)) / np.log(a)
    put(f"optimal_area_ratio_kappa{kappa}", a[np.argmin(f)])

# 4. hit probability at 0.8 r_P, d = 2
H = pd.read_csv(RES / "hit_curves_by_dimension.csv"); h2 = H[H.d == 2]
put("hit_0.8rP_d2", np.interp(0.8, h2.r, h2.hit_probability))
put("hit_0.75rP_d2", np.interp(0.75, h2.r, h2.hit_probability))

# 5. pistachio
C = pd.read_csv(RES / "ir_pistachio_hiposa_components.csv"); Q = pd.read_csv(RES / "ir_pistachio_hiposa_components_summary.csv").iloc[0]
z = np.load(RES / "ir_pistachio_lignin_levels.npz"); L2, L3 = z["L2"], z["L3"]
lab2, n2 = ndi.label(L2); lab3, n3 = ndi.label(L3)
parent = np.array([np.bincount(lab2[lab3 == k]).argmax() for k in range(1, n3 + 1)])
c2 = C[C.level == 2].reset_index(drop=True); c3 = C[C.level == 3].reset_index(drop=True)
assert len(c2) == n2 and len(c3) == n3
gap = np.array([ndi.distance_transform_edt(~((lab3 > 0) & (lab3 != k)))[lab3 == k].min() for k in range(1, n3 + 1)])


def binom(mu, G):
    G = np.minimum(G, 0.999999)
    return 1 - np.clip(1 - mu * (1 - G), 0, None) ** (1 / (1 - G))


own = binom(Q.lam_strong * c3.area.values, c3.shape_G.values)
c3["pred_given_parent"] = c2.observed.values[parent - 1] * own
c3["gap"] = gap
lim = Q.limit_area_strong_px
big = c3[c3.area >= lim]
put("pist_limit_area_px", lim); put("pist_pieces_above_limit", len(big))
put("pist_recall_above_limit", big.observed.mean()); put("pist_recall_above_limit_pred", big.predicted_isolated.mean())
put("pist_area_share_above_limit", big.area.sum() / c3.area.sum())
put("pist_piece_recall_all", c3.observed.mean())
iso = c3[c3.gap >= 6]; mid = c3[(c3.gap >= 3) & (c3.gap < 6)]; crowd = c3[c3.gap < 3]
put("pist_isolated_n", len(iso)); put("pist_middle_n", len(mid)); put("pist_crowded_n", len(crowd))
put("pist_middle_found", mid.observed.mean()); put("pist_middle_pred", mid.predicted_isolated.mean())
put("pist_isolated_found", iso.observed.mean()); put("pist_isolated_found_se", iso.observed.std(ddof=1) / np.sqrt(len(iso)))
put("pist_isolated_pred", iso.predicted_isolated.mean()); put("pist_isolated_pred_given_parent", iso.pred_given_parent.mean())
put("pist_crowded_found", crowd.observed.mean()); put("pist_crowded_pred", crowd.predicted_isolated.mean())
put("pist_crowded_pred_given_parent", crowd.pred_given_parent.mean())
par = c2.loc[parent[iso.index] - 1]
put("pist_isolated_parent_found", par.observed.mean()); put("pist_isolated_parent_pred", par.predicted_isolated.mean())
for lo_, hi_ in ((1, 1), (2, 3), (4, 1e9)):
    g = iso[(iso.area >= lo_) & (iso.area <= hi_)]
    if len(g):
        tag = f"{lo_}-{int(hi_) if hi_ < 1e8 else 'up'}px"
        put(f"pist_isolated_{tag}_n", len(g)); put(f"pist_isolated_{tag}_found", g.observed.mean())
        put(f"pist_isolated_{tag}_pred", g.predicted_isolated.mean()); put(f"pist_isolated_{tag}_pred_given_parent", g.pred_given_parent.mean())

# 6. microbialite budget
R = pd.read_csv(RES / "ir_map_staged_replay.csv"); S = pd.read_csv(RES / "ir_map_staged_replay_summary.csv").iloc[0]
put("mb_coarse_sites", R.added_level_0.mean()); put("mb_finest_sites", S.sites_finest_level)
put("mb_area_terms", S.law_leading); put("mb_rim_sites", S.rim_sites); put("mb_measured", S.sites_measured)
put("mb_saving", S.speed_up); put("mb_saving_without_rim", S.sites_finest_level / S.law_leading)
L = pd.read_csv(RES / "ir_map_levels.csv")
for _, r in L.iterrows():
    put(f"mb_level{int(r.level)}_share", r.share_of_map)
pd.DataFrame(out).to_csv("referee_checks.csv", index=False)
