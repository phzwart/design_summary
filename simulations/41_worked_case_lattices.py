"""Worked planning case: Poisson-disk design against square and hexagonal lattices, and a two-level search.

Field 1 mm^2; beam radius 0.5 um; compact inclusions of radius 2 um, found under detection by any overlap
(dilated radius 2.5 um) or under the example graded response (effective radius from Table 2 of the paper, a gain of
0.42 beam radii for an inclusion four beam radii across: 2.21 um).

For each design the hit probability of one inclusion at a uniformly random position is the share of the field within
the dilated radius of a site. For lattices it is computed on a fine grid over one unit cell; for the maximal
Poisson-disk design it is read from the simulated hit curve of a ball in two dimensions (script 01) at R / r_P.

Two-level case: the inclusions sit in host grains of radius 20 um that cover a share phi of the field. Level 0 finds
the grains (dilated radius 20.5 um at 0.75 r_P); levels at ratio sqrt(2) refine inside the grains found down to the
spacing of the single design. Its cost follows the site law: the coarse level, the new sites inside the grains, and
the rim as new sites in an outer band of width 1.27 r_l around each grain (Steiner: w P + pi w^2).

Writes worked_case_lattices.csv and worked_case_two_level.csv in the current directory.

Usage: python simulations/41_worked_case_lattices.py
"""
import pathlib

import numpy as np
import pandas as pd

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
V = 1.0e6                    # um^2
RHO = 0.684                  # sites of a maximal Poisson-disk design per r_P^2
FRAC = 0.75                  # dilated radius as a share of r_P


def lattice_hit(R, a, kind, ng=1200):
    """Share of the plane within R of a site of a square or hexagonal lattice of nearest-neighbour distance a."""
    if kind == "square":
        b1, b2 = np.array([a, 0.0]), np.array([0.0, a])
    else:
        b1, b2 = np.array([a, 0.0]), np.array([a / 2, a * np.sqrt(3) / 2])
    u = (np.arange(ng) + 0.5) / ng
    U, W = np.meshgrid(u, u, indexing="ij")
    P = U[..., None] * b1 + W[..., None] * b2
    d = np.full(U.shape, np.inf)
    for i in (-1, 0, 1, 2):
        for j in (-1, 0, 1, 2):
            c = i * b1 + j * b2
            d = np.minimum(d, np.hypot(P[..., 0] - c[0], P[..., 1] - c[1]))
    return float((d <= R).mean())


def lattice_density(a, kind):
    return 1 / a ** 2 if kind == "square" else 2 / (np.sqrt(3) * a ** 2)


# hit curve of a ball on a maximal Poisson-disk design, d = 2
H = pd.read_csv(RES / "hit_curves_by_dimension.csv")
print(H.columns.tolist())
h2 = H[H.d == 2].sort_values("r")
pcol = [c for c in H.columns if c not in ("d", "r")][0]


def pd_hit(x):
    return float(np.interp(x, h2.r, h2[pcol]))


rows = []
for label, R in (("any overlap", 2.5), ("example response", 2.0 + 0.42 * 0.5)):
    rP = R / FRAC
    N = RHO * V / rP ** 2
    rows.append(dict(response=label, design="Poisson-disk, 0.75 r_P", sites=N, spacing=rP, hit=pd_hit(FRAC)))
    for kind in ("square", "hexagonal"):
        a = np.sqrt(1 / (N / V)) if kind == "square" else np.sqrt(2 / (np.sqrt(3) * N / V))
        rows.append(dict(response=label, design=f"{kind} lattice, same sites", sites=N, spacing=a, hit=lattice_hit(R, a, kind)))
        a_full = R * np.sqrt(2) if kind == "square" else R * np.sqrt(3)       # covering radius equal to R
        rows.append(dict(response=label, design=f"{kind} lattice, hit certain", sites=V * lattice_density(a_full, kind),
                         spacing=a_full, hit=lattice_hit(R, a_full * 0.9999, kind)))
    rows.append(dict(response=label, design="Poisson-disk, r_P = R (hit certain)", sites=RHO * V / R ** 2, spacing=R, hit=1.0))
T = pd.DataFrame(rows)
T.to_csv("worked_case_lattices.csv", index=False)
print(T.round(4).to_string(index=False))

# ---------------------------------------------------------------- two-level search
RG, R_INC = 20.0 + 0.5, 2.5
single = RHO * V / (R_INC / FRAC) ** 2                          # single level that finds an inclusion with pd_hit(FRAC)
out = []
for frac in (FRAC, 0.80):                                       # dilated radius over the minimum distance, at both levels
    r0, rf = RG / frac, R_INC / frac
    nlev = int(np.ceil(2 * np.log(r0 / rf) / np.log(2)))
    radii = [r0 / np.sqrt(2) ** j for j in range(nlev + 1)]
    radii[-1] = rf
    for phi in (0.02, 0.05, 0.1, 0.2):
        G = phi * V / (np.pi * 20.0 ** 2)
        n0 = RHO * V / r0 ** 2
        inside = phi * RHO * V / rf ** 2 - phi * n0               # new sites inside the grains, levels 1 .. last
        rim = 0.0
        for j in range(1, len(radii)):
            r = radii[j]
            dens_new = RHO * (1 / r ** 2 - 1 / radii[j - 1] ** 2)
            w = 1.27 * r
            rim += G * 1.04 * dens_new * (w * 2 * np.pi * 20.0 + np.pi * w ** 2)  # s / (1 - 1/k^2) = 0.52 / 0.50
        total = n0 + inside + rim
        out.append(dict(radius_over_distance=frac, grain_share=phi, grains=G, levels=len(radii), coarse=n0, inside=inside, rim=rim,
                        staged=total, single=single, saving=single / total, hit_grain=pd_hit(frac), hit_inclusion_given_grain=pd_hit(frac)))
T2 = pd.DataFrame(out)
T2.to_csv("worked_case_two_level.csv", index=False)
print(T2.round(3).to_string(index=False))
print(f"null result in physical units: -ln(0.05)/N for N = {single:.0f}: "
      f"{-np.log(0.05) * V / single:.1f} um^2 per mm^2 of field")
