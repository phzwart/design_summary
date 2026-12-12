"""Lipid-rich nested levels of the TRA0001029 area 2 infrared map (mouse ear), for a replay of the staged search.

Same map as script 32 (75 by 156 pixels of 5 micrometres). Level 1 is the tissue as in scripts 24, 29 and 32; the inner
levels follow lipid bands in place of amide II:
  CH2 stretch height: maximum over 2915-2930 cm-1 (asymmetric CH2 stretch) above a straight baseline between the means
                      within 8 cm-1 of 2780 and of 3010 cm-1;
  ester carbonyl height: maximum over 1730-1750 cm-1 above a straight baseline between the means within 6 cm-1 of
                      1710 and of 1780 cm-1.
Levels:
  level 1  total integrated absorbance (900-1850 cm-1) in the upper 60 % of all pixels;
  level 2  CH2 stretch height in the upper 40 % of level 1;
  level 3  ester carbonyl height in the upper 30 % of level 2.

The spectral cube stays private; the band maps derived from it are stored in results/ir_tra0001029_lipid_band_maps.npz.
With the path of the HDF5 file as argument they are recomputed from the spectra and written again.

Writes ir_tra0001029_lipid_band_maps.npz (only when recomputed), ir_tra0001029_lipid_levels.csv,
ir_tra0001029_lipid_levels.png.

Usage: python simulations/34_ir_tra0001029_lipid_levels.py [/path/to/TRA0001029_area2.map.h5]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage as ndi

BANDS = pathlib.Path(__file__).resolve().parents[1] / "results" / "ir_tra0001029_lipid_band_maps.npz"


def peak_above_line(A, wn, lo, hi, b0, b1, half):
    """Largest value over lo-hi above the straight line through the means within +-half of b0 and of b1."""
    y0 = np.nanmean(A[..., np.abs(wn - b0) <= half], -1); y1 = np.nanmean(A[..., np.abs(wn - b1) <= half], -1)
    m = (wn >= lo) & (wn <= hi)
    return np.nanmax(A[..., m] - (y0[..., None] + (y1 - y0)[..., None] * (wn[m] - b0) / (b1 - b0)), -1)


if len(sys.argv) > 1:
    import h5py
    with h5py.File(sys.argv[1], "r") as f:
        g = f[list(f.keys())[0]]["data"]
        spectra = np.asarray(g["spectra"], float); wn = np.asarray(g["wavenumbers"], float)
        rc = np.asarray(g["image/ind_rc_map"]); ny, nx = g["image/image_mask"].shape
    assert (rc[:, 0] == np.arange(len(rc))).all() and (rc[:, 1] * nx + rc[:, 2] == rc[:, 0]).all()
    order = np.argsort(wn); wn = wn[order]; A = spectra[:, order].reshape(ny, nx, -1)
    m = (wn >= 900) & (wn <= 1850)
    w = np.gradient(wn[m]); w[0] /= 2; w[-1] /= 2
    total = np.where(np.isfinite(A[..., m]), A[..., m], 0.0) @ w
    ch2 = peak_above_line(A, wn, 2915, 2930, 2780, 3010, 8)
    ester = peak_above_line(A, wn, 1730, 1750, 1710, 1780, 6)
    np.savez_compressed("ir_tra0001029_lipid_band_maps.npz", total_integrated_absorbance=total, ch2_stretch_height=ch2,
                        ester_carbonyl_height=ester)
else:
    zb = np.load(BANDS)
    total, ch2, ester = zb["total_integrated_absorbance"], zb["ch2_stretch_height"], zb["ester_carbonyl_height"]

t1 = np.quantile(total, 0.40); L1 = total >= t1
t2 = np.quantile(ch2[L1], 0.60); L2 = L1 & (ch2 >= t2)
t3 = np.quantile(ester[L2], 0.70); L3 = L2 & (ester >= t3)
DEPTH = L1.astype(int) + L2 + L3


def perimeter(mask):
    p = np.pad(mask, 1).astype(int)
    return (np.abs(np.diff(p, axis=0)).sum() + np.abs(np.diff(p, axis=1)).sum()) * np.pi / 4


rows, parent = [], np.ones_like(L1)
for k, (mask, rule, thr) in enumerate([(L1, "total integrated absorbance, upper 60 % of the map", t1),
                                       (L2, "CH2 stretch height, upper 40 % of level 1", t2),
                                       (L3, "ester carbonyl height, upper 30 % of level 2", t3)], start=1):
    lab, n = ndi.label(mask)
    rows.append(dict(level=k, rule=rule, threshold=thr, pixels=int(mask.sum()), share_of_map=mask.mean(),
                     area_ratio_to_parent=parent.sum() / mask.sum(), perimeter_px=perimeter(mask),
                     components=n, largest_component=int(np.bincount(lab.ravel())[1:].max())))
    parent = mask
LEV = pd.DataFrame(rows); LEV.to_csv("ir_tra0001029_lipid_levels.csv", index=False)
print(LEV.drop(columns="rule").to_string(index=False))
print("correlation CH2 stretch vs ester carbonyl over level 1: %.3f" % np.corrcoef(ch2[L1], ester[L1])[0, 1])

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(4, 1, figsize=(7.2, 8.4))
for a, (v, t, cm) in zip(ax, [(total, "Integrated absorbance, 900-1850 cm$^{-1}$", "viridis"),
                              (ch2, "CH$_2$ stretch height, 2915-2930 cm$^{-1}$", "viridis"),
                              (ester, "Ester carbonyl height, 1730-1750 cm$^{-1}$", "viridis"),
                              (DEPTH, "Nested levels 0-3 (tissue, CH$_2$, ester)", plt.get_cmap("viridis", 4))]):
    im = a.imshow(v, cmap=cm, interpolation="nearest"); a.set_title(t); a.set_xticks([]); a.set_yticks([])
    cb = fig.colorbar(im, ax=a, shrink=0.8)
    if v is DEPTH:
        cb.set_ticks([0.375, 1.125, 1.875, 2.625]); cb.set_ticklabels(["0", "1", "2", "3"])
fig.savefig("ir_tra0001029_lipid_levels.png"); plt.close(fig)
