"""Rim of a staged search as the area of an outer band around the shape, tested on the sine benchmark and two maps.

The rim sites of design level l are predicted as the new sites of that level that fall in the outer parallel band
of width w around the triggering shape S:

    N_rim,l = s * rho / r_l^2 * |(S + B_w) \\ S|,   w = 1.27 r_l,

with rho = 0.684 the site density of a maximal design in units of its minimum distance, s the share of band sites
that are new at the level (0.79 for a level ratio of 2 and 0.52 for sqrt(2), from the sine benchmark), and
|(S + B_w) \\ S| the band area measured on the shape itself, by a distance transform at 1/8 of a pixel (maps) or on a
fine grid (sine). For a smooth convex shape the band area is w P + pi w^2 (Steiner), so the form contains the
perimeter term and the term per closed shape. A second variant uses w = r_l and the share of new sites 1 - 1/k^2.

Measured rim sites come from the replays (scripts 24 and 30, design levels 1-6) and from the sine benchmark
(script 25). The band is clipped to the map (maps) or to the unit square (sine).

Writes rim_band_area_maps.csv and rim_band_area_sine.csv in the current directory.

Usage: python simulations/40_rim_band_area.py
"""
import pathlib

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
RHO = 0.684
S_SHARE = {2.0: 0.79, np.sqrt(2): 0.52}
W_FACTOR = 1.27
SUB = 8


def band_area(mask, w, sub=SUB):
    """Area (in pixels^2) of the outer band of width w (pixels) around mask, clipped to the map."""
    m = np.kron(mask.astype(np.uint8), np.ones((sub, sub), np.uint8)).astype(bool)
    d = ndi.distance_transform_edt(~m) / sub
    return float(((d > 0) & (d <= w)).sum()) / sub ** 2


def levels(npz):
    z = np.load(RES / npz)
    total, amide2 = z["total_integrated_absorbance"], z["amide2_height"]
    L1 = total >= np.quantile(total, 0.40)
    L2 = L1 & (amide2 >= np.quantile(amide2[L1], 0.60))
    L3 = L2 & (amide2 >= np.quantile(amide2[L2], 0.70))
    return {1: L1, 2: L2, 3: L3}


RADII = [6.8 / np.sqrt(2) ** j for j in range(7)]
T_LEVEL = [0, 1, 1, 2, 2, 3, 3]
k = np.sqrt(2)
rows = []
for name, npz, rep in (("microbialite", "ir_map_band_maps.npz", "ir_map_staged_replay.csv"),
                       ("colonies", "ir_colony_band_maps.npz", "ir_colony_staged_replay.csv")):
    LV = levels(npz)
    R = pd.read_csv(RES / rep)
    for l in range(1, 7):
        S = LV[T_LEVEL[l]]
        r = RADII[l]
        meas = (R[f"added_level_{l}"] - R[f"inside_level_{l}"]).mean()
        a127 = band_area(S, W_FACTOR * r)
        a100 = band_area(S, r)
        rows.append(dict(map=name, design_level=l, trigger_level=T_LEVEL[l], min_distance=r, rim_measured=meas,
                         band_area_w127=a127, band_area_w100=a100,
                         rim_band_w127=S_SHARE[k] * RHO / r ** 2 * a127,
                         rim_band_w100=(1 - 1 / k ** 2) * RHO / r ** 2 * a100))
M = pd.DataFrame(rows)
M.to_csv("rim_band_area_maps.csv", index=False)
print(M.round(2).to_string(index=False))
for name, g in M.groupby("map"):
    print(f"{name}: rim measured {g.rim_measured.sum():.1f}; band w=1.27r {g.rim_band_w127.sum():.1f} "
          f"({g.rim_band_w127.sum() / g.rim_measured.sum():.3f}); band w=r {g.rim_band_w100.sum():.1f} "
          f"({g.rim_band_w100.sum() / g.rim_measured.sum():.3f})")

# ---------------------------------------------------------------- sine benchmark
SL = pd.read_csv(RES / "rim_sine_levels.csv")
NG = 4000
x = (np.arange(NG) + 0.5) / NG
srows = []
cache = {}
for (amp, f), g in SL.groupby(["amplitude", "frequency"]):
    yb = 0.5 + amp * np.sin(2 * np.pi * f * x)
    fg = (x[:, None] <= yb[None, :])   # shape (y, x)
    d = ndi.distance_transform_edt(~fg) / NG
    for _, row in g.iterrows():
        r = row.min_distance
        kk = row.level_ratio
        a = float(((d > 0) & (d <= W_FACTOR * r)).sum()) / NG ** 2
        srows.append(dict(ladder=row.ladder, level_ratio=kk, amplitude=amp, frequency=f, level=row.level, min_distance=r,
                          wavelength_over_distance=row.wavelength_over_distance, rim_measured=row.added_rim,
                          perimeter=row.perimeter, rim_perimeter_law=S_SHARE[min(S_SHARE, key=lambda q: abs(q - kk))] * RHO * W_FACTOR * row.perimeter / r,
                          rim_band=S_SHARE[min(S_SHARE, key=lambda q: abs(q - kk))] * RHO / r ** 2 * a))
SS = pd.DataFrame(srows)
SS.to_csv("rim_band_area_sine.csv", index=False)
for lab, sel in (("resolved (period >= 8 distances)", SS.wavelength_over_distance >= 8),
                 ("unresolved (period < 2 distances)", SS.wavelength_over_distance < 2)):
    g = SS[sel]
    print(f"sine, {lab}: measured {g.rim_measured.sum():.0f}; perimeter law {g.rim_perimeter_law.sum():.0f} "
          f"({g.rim_perimeter_law.sum() / g.rim_measured.sum():.2f}); band {g.rim_band.sum():.0f} "
          f"({g.rim_band.sum() / g.rim_measured.sum():.2f})")
g = SS
print(f"sine, all levels: median ratio band/measured {np.median(g.rim_band / g.rim_measured.clip(lower=0.5)):.2f}; "
      f"perimeter law/measured {np.median(g.rim_perimeter_law / g.rim_measured.clip(lower=0.5)):.2f}")
