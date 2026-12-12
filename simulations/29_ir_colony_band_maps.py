"""Band maps and nested levels of a second measured infrared map (microbial colonies), for a replay of the staged search.

Map: infrared map 20180216r_S4_R_area2_a_microbial_colonies, 47 by 25 pixels, 1738 channels from 650 to 4000 cm-1.
The spectral cube stays in the private repository; the two band maps derived from it (total integrated absorbance
and amide II height) are stored in results/ir_colony_band_maps.npz. With the path of the HDF5 file as argument they
are recomputed from the spectra and written again.

The HDF5 file records no usable pixel size (its x coordinate is constant and its y coordinate steps by about 17750 in
unstated units), so lengths here are in pixels. The replay itself (as in script 24) waits on the pixel size, which
sets the minimum distances of the design ladder.

Band maps, defined as in script 24:
  total integrated absorbance over 900-1850 cm-1 (trapezoid);
  amide II height, maximum over 1500-1580 cm-1 above a straight baseline between the means within 8 cm-1 of
  1480 and of 1800 cm-1.
Levels, the same rules as script 24:
  level 1  total integrated absorbance in the upper 60 % of all pixels;
  level 2  amide II height in the upper 40 % of level 1;
  level 3  amide II height in the upper 30 % of level 2.
Nine pixels each lack one channel; channels missing from a pixel are left out of its integrals and maxima.

Writes ir_colony_band_maps.npz (only when recomputed), ir_colony_levels.csv, ir_colony_levels.png.

Usage: python simulations/29_ir_colony_band_maps.py [/path/to/20180216r_S4_R_area2_a_microbial_colonies.h5]
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage as ndi

BANDS = pathlib.Path(__file__).resolve().parents[1] / "results" / "ir_colony_band_maps.npz"
if len(sys.argv) > 1:
    import h5py
    with h5py.File(sys.argv[1], "r") as f:
        g = f[list(f.keys())[0]]["data"]
        spectra = np.asarray(g["spectra"], float)
        wn = np.asarray(g["wavenumbers"], float)
        rc = np.asarray(g["image/ind_rc_map"])
        ny, nx = g["image/image_mask"].shape
    assert (rc[:, 0] == np.arange(len(rc))).all() and (rc[:, 1] * nx + rc[:, 2] == rc[:, 0]).all()
    order = np.argsort(wn); wn = wn[order]; A = spectra[:, order].reshape(ny, nx, -1)
    m = (wn >= 900) & (wn <= 1850)
    good = np.isfinite(A[..., m])
    w = np.gradient(wn[m])                                   # trapezoid weights on the uniform grid
    w[0] /= 2; w[-1] /= 2
    total = np.where(good, A[..., m], 0.0) @ w
    mb = (wn >= 1500) & (wn <= 1580)
    y0 = np.nanmean(A[..., np.abs(wn - 1480) <= 8], -1); y1 = np.nanmean(A[..., np.abs(wn - 1800) <= 8], -1)
    amide2 = np.nanmax(A[..., mb] - (y0[..., None] + (y1 - y0)[..., None] * (wn[mb] - 1480) / 320), -1)
    np.savez_compressed("ir_colony_band_maps.npz", total_integrated_absorbance=total, amide2_height=amide2)
else:
    zb = np.load(BANDS)
    total, amide2 = zb["total_integrated_absorbance"], zb["amide2_height"]
NY, NX = total.shape
t1 = np.quantile(total, 0.40); L1 = total >= t1
t2 = np.quantile(amide2[L1], 0.60); L2 = L1 & (amide2 >= t2)
t3 = np.quantile(amide2[L2], 0.70); L3 = L2 & (amide2 >= t3)
DEPTH = L1.astype(int) + L2 + L3


def perimeter(mask):
    """Boundary length in pixels: pixel edges between inside and outside, times pi/4 (Crofton correction)."""
    p = np.pad(mask, 1).astype(int)
    return (np.abs(np.diff(p, axis=0)).sum() + np.abs(np.diff(p, axis=1)).sum()) * np.pi / 4


rows, parent = [], np.ones_like(L1)
for k, (mask, rule, thr) in enumerate([(L1, "total integrated absorbance, upper 60 % of the map", t1),
                                       (L2, "amide II height, upper 40 % of level 1", t2),
                                       (L3, "amide II height, upper 30 % of level 2", t3)], start=1):
    lab, n = ndi.label(mask)
    rows.append(dict(level=k, rule=rule, threshold=thr, pixels=int(mask.sum()), share_of_map=mask.mean(),
                     area_ratio_to_parent=parent.sum() / mask.sum(), perimeter_px=perimeter(mask),
                     components=n, largest_component=int(np.bincount(lab.ravel())[1:].max())))
    parent = mask
LEV = pd.DataFrame(rows); LEV.to_csv("ir_colony_levels.csv", index=False)
print(LEV.drop(columns="rule").to_string(index=False))

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 4.2))
for a, (v, t, cm) in zip(ax, [(total, "Integrated absorbance", "viridis"), (amide2, "Amide II height", "viridis"),
                              (DEPTH, "Nested levels 0-3", plt.get_cmap("viridis", 4))]):
    im = a.imshow(v, cmap=cm, interpolation="nearest"); a.set_title(t); a.set_xticks([]); a.set_yticks([])
    cb = fig.colorbar(im, ax=a, shrink=0.7)
    if v is DEPTH:
        cb.set_ticks([0.375, 1.125, 1.875, 2.625]); cb.set_ticklabels(["0", "1", "2", "3"])
fig.savefig("ir_colony_levels.png"); plt.close(fig)
