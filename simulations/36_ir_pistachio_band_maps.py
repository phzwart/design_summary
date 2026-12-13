"""Band maps and clean-cell levels from the pistachio stem infrared map (control section, 10 micrometre steps).

Input: the HDF5 file with group main/ (mcadata: 75,624 pixels by 3,319 channels of percent transmittance,
xdata: wavenumbers 800-4000 per cm). The file stores no image shape; 274 rows by 276 columns is the only factorisation
for which neighbouring rows and neighbouring columns are equally correlated (0.974 and 0.973).

Steps:
  1. Absorbance A = -log10(T/100), T clipped at 0.1 %.
  2. Pixels holding fill values (|T| > 1000; 14 rows) are masked.
  3. No scattering correction: each band sits on its own straight local baseline, which removes the slowly varying
     scattering offset under the band.
  4. Band areas above a straight baseline: carbohydrate C-O 1000-1100 (baseline 950/1185),
     aromatic ring 1500-1520 (1480/1545), amide II 1520-1570 (1480/1600), ester C=O 1725-1750 (1700/1780),
     CH2 stretch 2915-2930 (2780/3010); mean absorbance 800-4000.
  5. Levels for a clean-cell pass (local statistics over a 15 by 15 pixel window, 150 micrometres, inside the tissue):
       L1 tissue          carbohydrate area above 8 (the valley of its bimodal histogram; the outer halo sits near 0),
                          holes filled, largest connected piece
       L2 medium          local mean carbohydrate between its 10th and 75th percentile in L1, and local mean aromatic
                          ring (lignin) below its 75th percentile in L1 (drops the lignified rim and the weak patches)
       L3 clean cells     upper 30 % of the local standard deviation inside L2: resolved wall-lumen contrast

Writes ir_pistachio_band_maps.npz, ir_pistachio_levels.csv and ir_pistachio_levels.png in the current directory.

Usage: python simulations/36_ir_pistachio_band_maps.py <HDF5 file>
"""
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy import ndimage as ndi

H, W = 274, 276
f = h5py.File(sys.argv[1], "r")
x = f["main/xdata"][:].astype(float); M = f["main/mcadata"]; n = M.shape[0]
dx = float(np.mean(np.diff(x)))
BANDS = {"carbohydrate": (1000, 1100, 950, 1185), "aromatic": (1500, 1520, 1480, 1545),
         "amide2": (1520, 1570, 1480, 1600), "ester": (1725, 1750, 1700, 1780), "ch2": (2915, 2930, 2780, 3010)}
OUTER = 2000

# fill-value mask and mean absorbance
bad = np.zeros(n, bool); raw_mean = np.empty(n)
for i in range(0, n, OUTER):
    T = M[i:i + OUTER]
    bad[i:i + OUTER] = ~np.isfinite(T).all(1) | (np.abs(T).max(1) > 1e3)
    A = -np.log10(np.clip(T, 0.1, None) / 100)
    raw_mean[i:i + OUTER] = A.mean(1)
print("masked pixels", int(bad.sum()), flush=True)

out = {k: np.full(n, np.nan) for k in BANDS}
for i in range(0, n, OUTER):
    C = -np.log10(np.clip(M[i:i + OUTER], 0.1, None) / 100)
    for k, (lo, hi, b1, b2) in BANDS.items():
        sel = (x >= lo) & (x <= hi); i1 = np.argmin(abs(x - b1)); i2 = np.argmin(abs(x - b2))
        base = C[:, [i1]] + (C[:, [i2]] - C[:, [i1]]) * (x[sel] - x[i1]) / (x[i2] - x[i1])
        out[k][i:i + OUTER] = (C[:, sel] - base).sum(1) * dx
for k in out: out[k][bad] = np.nan

maps = {k: v.reshape(H, W) for k, v in out.items()}
maps["mean_raw"] = np.where(bad, np.nan, raw_mean).reshape(H, W)
valid = ~bad.reshape(H, W)

L1 = valid & (np.nan_to_num(maps["carbohydrate"]) > 8.0)
lab, nc = ndi.label(L1); L1 = lab == (1 + np.argmax(ndi.sum(L1, lab, range(1, nc + 1))))
L1 = ndi.binary_fill_holes(L1) & valid
carb = np.nan_to_num(maps["carbohydrate"]); w = L1.astype(float)


def local_mean(a, size=15):
    return ndi.uniform_filter(a * w, size) / np.maximum(ndi.uniform_filter(w, size), 1e-9)


mu = local_mean(carb); sd = np.sqrt(np.maximum(local_mean(carb ** 2) - mu ** 2, 0.0))
lo2, hi2 = np.quantile(mu[L1], [0.10, 0.75])
lig = local_mean(np.nan_to_num(maps["aromatic"])); hl = np.quantile(lig[L1], 0.75)
L2 = L1 & (mu >= lo2) & (mu <= hi2) & (lig <= hl)
t3 = np.quantile(sd[L2], 0.70); L3 = L2 & (sd >= t3)
print(f"thresholds: local mean {lo2:.2f}-{hi2:.2f}, lignin below {hl:.3f}, local sd {t3:.2f}")


def perimeter(mask):
    p = np.pad(mask, 1).astype(int)
    return (np.abs(np.diff(p, axis=0)).sum() + np.abs(np.diff(p, axis=1)).sum()) * np.pi / 4


rows = []
for k, (m, rule) in enumerate([(L1, "carbohydrate above 8, holes filled, largest piece"),
                               (L2, "local mean carbohydrate 10th-75th percentile and local lignin below 75th percentile, in level 1"),
                               (L3, "upper 30 % of the local standard deviation inside level 2")], start=1):
    lab, nc = ndi.label(m); sizes = np.sort(ndi.sum(m, lab, range(1, nc + 1)))[::-1].astype(int)
    parent = [np.ones_like(L1), L1, L2][k - 1]
    rows.append(dict(level=k, rule=rule, pixels=int(m.sum()), share_of_map=m.mean(),
                     area_ratio_to_parent=parent.sum() / m.sum(), perimeter_px=perimeter(m),
                     perimeter_over_area=perimeter(m) / m.sum(), components=nc, largest_component=int(sizes[0])))
LEV = pd.DataFrame(rows); LEV.to_csv("ir_pistachio_levels.csv", index=False)
print(LEV.round(3).to_string(index=False))
np.savez_compressed("ir_pistachio_band_maps.npz", valid=valid, local_mean=mu, local_sd=sd, L1=L1, L2=L2, L3=L3,
                    **{k: v.astype(np.float32) for k, v in maps.items()})

# Methods:
# 1. Read the pistachio stem FTIR map (274 by 276 pixels of 10 micrometres); convert percent transmittance to absorbance.
# 2. Mask 14 rows whose spectra hold fill values.
# 3. Carbohydrate band area 1000-1100 per cm above a straight baseline (950/1185 per cm); no scattering correction.
# 4. Level 1: carbohydrate above 8, holes filled, largest piece.
# 5. Level 2: 15 by 15 pixel local mean of carbohydrate between its 10th and 75th percentile, and of the aromatic
#    (lignin) band below its 75th percentile, within level 1.
# 6. Level 3: upper 30 % of the 15 by 15 pixel local standard deviation within level 2 (clean cells).
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "savefig.dpi": 300,
                     "savefig.bbox": "tight"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.7))
lo, hi = np.nanpercentile(maps["carbohydrate"][L1], [1, 99])
a.imshow(np.where(L1, maps["carbohydrate"], np.nan), cmap="viridis", vmin=lo, vmax=hi)
a.set_title("Carbohydrate band, 1000-1100 per cm")
depth = L1.astype(int) + L2 + L3
a.contour(L3, [0.5], colors="#d62728", linewidths=0.6)
b.imshow(depth, cmap=ListedColormap(["#f4f4f4", "#c6dbef", "#6baed6", "#08306b"]), vmin=-0.5, vmax=3.5,
         interpolation="nearest"); b.set_title("Levels: tissue, medium, clean cells")
for ax_ in (a, b): ax_.set_xticks([]); ax_.set_yticks([])
fig.savefig("ir_pistachio_levels.png"); plt.close(fig)
