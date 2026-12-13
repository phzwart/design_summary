"""Aromatic-ring (lignin) levels on the pistachio stem infrared map, every label read from its own pixel.

Input: results/ir_pistachio_band_maps.npz from script 36 (band areas on the raw absorbance, each above a straight
local baseline; tissue mask L1).

Levels:
  L1 tissue            carbohydrate area above 8, holes filled, largest piece (as script 36)
  L2 aromatic          aromatic-ring band 1500-1520 per cm (baseline 1480/1545), upper 40 % of L1
  L3 strong aromatic   upper 30 % of L2

Writes ir_pistachio_lignin_levels.npz (L1, L2, L3), ir_pistachio_lignin_levels.csv and ir_pistachio_lignin_levels.png
in the current directory.

Usage: python simulations/37_ir_pistachio_lignin_levels.py
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy import ndimage as ndi

z = np.load(pathlib.Path(__file__).resolve().parents[1] / "results" / "ir_pistachio_band_maps.npz")
L1 = z["L1"]; aro = np.nan_to_num(z["aromatic"])
t2 = np.quantile(aro[L1], 0.60); L2 = L1 & (aro >= t2)
t3 = np.quantile(aro[L2], 0.70); L3 = L2 & (aro >= t3)


def perimeter(mask):
    p = np.pad(mask, 1).astype(int)
    return (np.abs(np.diff(p, axis=0)).sum() + np.abs(np.diff(p, axis=1)).sum()) * np.pi / 4


rows = []
for k, (m, rule, thr) in enumerate([(L1, "tissue: carbohydrate above 8, holes filled", 8.0),
                                    (L2, "aromatic ring 1500-1520, upper 40 % of level 1", t2),
                                    (L3, "aromatic ring, upper 30 % of level 2", t3)], start=1):
    lab, nc = ndi.label(m); sizes = np.sort(ndi.sum(m, lab, range(1, nc + 1)))[::-1].astype(int)
    parent = [np.ones_like(L1), L1, L2][k - 1]
    rows.append(dict(level=k, rule=rule, threshold=thr, pixels=int(m.sum()), share_of_map=m.mean(),
                     area_ratio_to_parent=parent.sum() / m.sum(), perimeter_px=perimeter(m),
                     perimeter_over_area=perimeter(m) / m.sum(), components=nc, largest_component=int(sizes[0])))
LEV = pd.DataFrame(rows); LEV.to_csv("ir_pistachio_lignin_levels.csv", index=False)
print(LEV.round(3).to_string(index=False))
np.savez_compressed("ir_pistachio_lignin_levels.npz", L1=L1, L2=L2, L3=L3)

# Methods:
# 1. Aromatic-ring band area 1500-1520 per cm above a straight baseline (1480/1545 per cm) on raw absorbance.
# 2. Level 1: tissue (carbohydrate above 8, holes filled); level 2: upper 40 % of the aromatic band in level 1;
#    level 3: upper 30 % of level 2. Every label comes from its own pixel.
# 3. Colour limits at the 1st and 99th percentile within the tissue.
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "savefig.dpi": 300,
                     "savefig.bbox": "tight"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.7))
lo, hi = np.percentile(aro[L1], [1, 99])
a.imshow(np.where(L1, aro, np.nan), cmap="viridis", vmin=lo, vmax=hi); a.set_title("Aromatic ring band, 1500-1520 per cm")
b.imshow(L1.astype(int) + L2 + L3, cmap=ListedColormap(["#f4f4f4", "#c6dbef", "#6baed6", "#08306b"]), vmin=-0.5,
         vmax=3.5, interpolation="nearest"); b.set_title("Levels: tissue, aromatic, strong aromatic")
for ax_ in (a, b): ax_.set_xticks([]); ax_.set_yticks([])
fig.savefig("ir_pistachio_lignin_levels.png"); plt.close(fig)
