# design_summary

Hit rates of space-filling designs for inclusions of arbitrary shape: the report, the literature position, the simulation scripts and their result tables.

Purpose: a survey of detection probabilities for probe-based methods. A campaign that measures at discrete sites needs to know, before the first measurement, which inclusions it can find. The material here gives the probability that a design places a site inside an inclusion, for balls in one to six dimensions and for shapes assembled from overlapping discs, for probes from a point to a footprint of finite width, and a guarantee on the number found among several inclusions.

The report is AI-assisted: derivations, simulation code, literature search and drafting were produced with Claude (Anthropic) under the direction of the author.

![Detection regimes on a Poisson-disk design](report/figures/design_overview.png)

## Contents

| Folder | Holds |
| --- | --- |
| `jsr-paper/` | Working directory for the manuscript aimed at Journal of Applied Crystallography (directory name kept from the earlier target): LaTeX source, bibliography, supporting information, PDFs |
| `report/` | AI-assisted technical report: PDF, its LaTeX source, a Markdown copy for reading here, and the figure |
| `papers/` | Place for the source PDFs |
| `docs/` | DOI list of the sources (`sources-to-download.md`) and the literature position: prior work in hot-spot sampling, point-process statistics and space-filling design, with the status of each source |
| `simulations/` | Forty-six scripts, one per study, and the session notebook with the printed output of each run |
| `results/` | The tables the scripts write, as used in the report |

## Main results

| Result | Scope | Status |
| --- | --- | --- |
| P_find = qμ | Any shape of diameter ≤ r_P, any dimension | Exact |
| P_find = qμ − q²b₂ | Balls to 0.577 r_P; shapes that cannot hold three sites | Exact |
| Closed-form hit curve | Saturated design, d = 1 | Exact |
| Binomial matched to μ and b₂ | All other cases tested | Within 0.054 (balls), 0.044 (42 disc unions), 0.017 (16 random-walk families) |
| Shape enters through area and G | Any union of discs | Exact at second order |
| Finite probe = point probe on the inclusion dilated by the probe footprint | Any inclusion, footprint and dimension | Exact; tested with square probes on discs |
| P_find = qλV_φ, with V_φ the overlap response integrated over probe positions | Overlap-dependent detection, dilated inclusion of diameter ≤ r_P | Exact; 81 cells within 1.4 standard errors |
| Nested shapes: P(deepest level ≥ m) equals the hit probability of level m alone | Any hierarchy of nested inclusions, one design | Exact by nesting; three-level simulation |
| Staged search at contact neighbours of hits on a hierarchical design | Three-level nested shapes, one inclusion per domain | Simulation: 34 times fewer sites for 99.3 % of the detection of the full finest level |
| P(X ≥ x) ≥ binomial tail | Number found among n disjoint inclusions | Guarantee; conservative in all 24 cells tested |

μ is the expected number of design sites in the inclusion, q the chance that a site inside it is measured and flags it, b₂ the expected number of site pairs inside it, r_P the minimum distance between sites, and G the pair correlation of the design averaged over the distances between two random points of the shape.

## Simulations

| Script | Study | Tables written |
| --- | --- | --- |
| `01_balls_d1_to_3.py` | Balls on maximal Poisson-disk designs, d = 1 to 3; lattice, jitter, Sobol and uniform designs | `formula_checks.csv`, `detection_sizes_by_design.csv`, `pfind_approximations_hardcore.csv` |
| `02_third_and_fourth_moment_terms.py` | Higher-moment terms between 0.577 r_P and r_P | printed only; reads the cache written by script 01 |
| `03_number_found_among_n.py` | Number found among n inclusions against the binomial law | `found_count_campaigns.csv`, `found_count_vs_binomial.csv` |
| `04_balls_d4_to_6.py` | Balls on hard-core designs, d = 4 to 6 | `highdim_design_summary.csv`, `highdim_pfind_approximations.csv` |
| `05_disc_union_shapes.py` | Chains and clusters of equal discs | `disc_union_shapes.csv` |
| `06_pairs_vs_unbroken_chords.py` | All-pairs distances against unbroken chords as shape descriptor | `pairs_vs_unbroken_chords.csv` |
| `07_random_walk_shapes.py` | Random-walk chains of discs | `random_walk_shapes.csv` |
| `08_probe_width.py` | Square probes of finite width on disc inclusions: dilation identity, Steiner area, pair moment | `probe_width_checks.csv` |
| `09_overlap_response.py` | Detection probability as a monotone function of the overlapped share of the probe: effective radius, weighted one- and two-term forms, matched binomial | `overlap_response_effective_radius.csv`, `overlap_response_checks.csv` |
| `10_overview_figure.py` | Overview figure of the report: design, probes and inclusions in three size classes | `design_overview.png`, `design_overview_miss_probabilities.csv` |
| `11_nested_shapes.py` | Three-level nested shapes: per-level detection, deepest level reached, conditional reach, point and finite probe | `nested_shapes_levels.csv`, `nested_shapes_summary.csv` |
| `12_staged_nested_search.py` | Staged tree search for nested shapes on a hierarchical Poisson-disk design: refinement at contact neighbours of hits, sites used, detection of the innermost shape | `staged_nested_search.csv` |
| `13_staged_search_finite_probe.py` | Staged search with a probe of finite width and graded overlap response | `staged_search_finite_probe.csv` |
| `14_staged_search_figure.py` | Figure of one staged search, level by level | `staged_search_example.png` |
| `15_stop_on_hit.py` | Refinement on a miss: stop-on-hit search for a disc under three level ratios, and nested shapes with refinement at the deepest shape found | `stop_on_hit_disc.csv`, `stop_on_hit_nested.csv` |
| `16_ladder_ratio_limits.py` | Nested Poisson-disk ladders with level ratios from 2 down to 2^(1/8): density, share of sites added per level and hit probability at a common finest level | `ladder_ratio_limits.csv` |
| `17_hit_curves_figure.py` | Figure 2 of the manuscript: hit probability of a ball against its radius for d = 1 to 6, drawn from the tables of scripts 01 and 04 |
| `18_gp_max_variance_sites.py` | Gaussian-process campaigns in one dimension that always measure the point of largest uncertainty: distance of each new site to its nearest earlier site, structure factor and gap variation as sites accumulate (not used in the manuscript) | `gp_maxvar_runs.npz`, `gp_maxvar_mean_distance.csv`, `gp_maxvar_structure_factor.csv`, `gp_maxvar_transition_summary.csv`, `gp_maxvar_mean_distance.png`, `gp_maxvar_transition.png` |
| `19_null_scan_exclusion.py` | What a scan without a hit excludes: share of null campaigns against the binomial value (campaigns of script 03) and upper limits on the number of discs after a null scan (hit probabilities of script 01) | `null_scan_check.csv`, `null_scan_exclusion.csv`, `null_scan_exclusion.png` |
| `20_free_sampler_bound_and_levels.py` | Bound for sites placed at any distance (uniform random, farthest point, nested Poisson-disk ladder, random walk against N times the area share) and the null-scan limit level by level on a nested ladder | `free_sampler_bound.csv`, `exclusion_by_level.csv`, `free_sampler_bound_and_levels.png` |
| `21_staged_search_ratio_law.py` | Cost of the staged search against the area ratios of nested discs: number of stages, split of the overall ratio, overall ratio; comparison with the ratio law and with a single design at the finest distance | `staged_search_ratio_law.csv`, `staged_search_ratio_law.png` |
| `22_null_scan_by_number_present.py` | Share of scans without a hit against the number of small discs present, compared with (1 - p)^n; read by script 10 for part (b) of the overview figure | `null_scan_by_number_present.csv` |
| `23_small_discs_in_large_disc.py` | Small discs inside a large disc that has been found: distribution of the number found per level and sites to the first one, two or three hits, for level ratios 2, sqrt(2) and 2^(1/4), over the number and size of the small discs (not used in the manuscript) | `small_discs_levels.csv`, `small_discs_pmf.csv`, `small_discs_stopping.csv`, `small_discs_in_large_disc.png` |
| `24_ir_map_staged_replay.py` | Replay of the staged search on a measured infrared map (29 x 42 pixels of 1 um): three nested levels from thresholds on total integrated absorbance and amide II height, 200 designs; sites measured, recall per level, rim sites against the site law | `ir_map_band_maps.npz` (the two band maps per pixel, derived from the spectra), `ir_map_levels.csv`, `ir_map_staged_replay.csv`, `ir_map_staged_replay_summary.csv`, `ir_map_staged_replay.png` |
| `25_rim_sine_benchmark.py` | Rim benchmark: foreground below a sine curve in the unit square, frequency 1 to 64 and three amplitudes, level ratios 2 and sqrt(2); rim sites per boundary length and site distance against the wavelength | `rim_sine_levels.csv`, `rim_sine_summary.csv`, `rim_sine_benchmark.png` |
| `26_rim_constant_from_edge_length.py` | Rim constant from the mean Delaunay edge length of the design (Cauchy-Crofton count of cut edges), against a direct count of sites outside a straight boundary with a neighbour inside, on the nested designs of script 25 | `rim_constant_from_edge_length.csv` |
| `27_pair_miss_covariance.py` | Joint miss probability of two discs against the product (1 - p)^2 as a function of their separation, from the autocovariance of the miss field on 24 Poisson-disk and 24 uniform random designs; first-order correction to (1 - p)^n for random placement | `pair_miss_covariance.csv`, `pair_miss_summary.csv` |
| `28_rim_closed_shapes.py` | Rim of closed discs (radius 0.1 to 6 minimum distances) and 3:1 ellipses on maximal Poisson-disk designs: outside sites with a contact neighbour inside, against the perimeter term and the Steiner count with the per-shape curvature term | `rim_closed_shapes.csv` |
| `29_ir_colony_band_maps.py` | Second measured infrared map (microbial colonies, 47 x 25 pixels; pixel size not recorded in the file): band maps and three nested levels by the rules of script 24, ahead of a staged-search replay; the spectral cube stays private | `ir_colony_band_maps.npz` (the two band maps per pixel, derived from the spectra), `ir_colony_levels.csv`, `ir_colony_levels.png` |
| `30_ir_colony_staged_replay.py` | Staged search replayed on the colony map (levels from script 29), design ladder of script 24 read in pixels, 200 designs; sites measured, recall per level, rim sites against the site law | `ir_colony_staged_replay.csv`, `ir_colony_staged_replay_summary.csv`, `ir_colony_staged_replay.png` |
| `31_staged_search_capped_detection.py` | Staged search of script 13 with the detection probability capped at 1, 0.5 and 0.25 (graded response times a ceiling), point probe and probes of radius 0.05 and 0.2; find probability and sites against the full finest level | `staged_search_capped_detection.csv`, `capped_detection_formula_check.csv` |
| `32_ir_pistachio_band_maps.py` | Band maps of a pistachio stem infrared map (raw absorbance, straight local baselines) and a clean-cell level set | `ir_pistachio_band_maps.npz`, `ir_pistachio_levels.csv`, `ir_pistachio_levels.png` |
| `33_ir_pistachio_lignin_levels.py` | Tissue, aromatic and strong-aromatic levels, each read from its own pixel | `ir_pistachio_lignin_levels.npz`, `ir_pistachio_lignin_levels.csv`, `ir_pistachio_lignin_levels.png` |
| `34_ir_pistachio_hiposa_single.py` | One staged search with a periodic HiPoSa design on those levels | `ir_pistachio_hiposa_single.csv`, `ir_pistachio_hiposa_single_summary.csv`, `ir_pistachio_hiposa_single.png` |
| `35_ir_pistachio_hiposa_components.py` | Detection limits fixed by the design, and predicted against observed find rates of connected pieces over 50 shifted replicates | `ir_pistachio_hiposa_components.csv`, `ir_pistachio_hiposa_components_bins.csv`, `ir_pistachio_hiposa_components_summary.csv`, `ir_pistachio_hiposa_components.png` |
| `36_shape_series_hit_curves.py` | Hit probability against expected sites for a disc, ellipses of aspect 1:4 to 1:64 and thin tubes bent as C, S and random walk: matched-binomial prediction against simulation, and the closed-form detection limit mu_P(G) against simulated crossings | `shape_series_hit_curves.csv`, `shape_series_detection_limits.csv`, `shape_series_hit_curves.png` |
| `37_pistachio_moment_plane.py` | Pistachio pieces placed on the detection-limit plane (pair term G, expected sites) and coloured by their find rate | `pistachio_moment_plane.csv`, `pistachio_moment_plane.png` |
| `38_detection_size_shape_figure.py` | Size and shape against the chance of being found: blob and streak on a design, hit curves, and the pistachio pieces on the same axes | `detection_size_shape.png` |
| `39_null_scan_independent_designs.py` | Scans without a hit against the number of discs present, a new design for every set of campaigns, disjoint and overlapping discs | `null_scan_independent_designs.csv` |
| `40_rim_band_area.py` | Rim as the new sites in an outer band around the shape, against the sine benchmark and two maps | `rim_band_area_sine.csv`, `rim_band_area_maps.csv` |
| `41_worked_case_lattices.py` | Worked planning case: Poisson-disk design against square and hexagonal lattices, and a two-level search | `worked_case_lattices.csv`, `worked_case_two_level.csv` |
| `42_free_sampler_bound_exact.py` | Bound for free placement with the covered area computed on a raster | `free_sampler_bound_exact.csv` |
| `43_gp_noise_and_2d.py` | Sites of greatest posterior variance: onset of repeats against the noise term, and a two-dimensional Matern run | `gp_noise_first_repeat.csv`, `gp_2d_matern_pattern.csv` |
| `44_referee_checks.py` | Checks from stored results: signed error of mu_P, hybrid rule, optimal stage ratio, pistachio pieces and parents, microbialite budget | `referee_checks.csv` |
| `45_ir_replay_variants.py` | Replay variants on the two infrared maps: piece recall, a ladder at the spot size, threshold quantiles | `ir_replay_variants.csv` |
| `46_highdim_box_size.py` | Box-size check for the designs in four and six dimensions | `highdim_box_size.csv` |
| `52_mirror_family.py` | Practical case in six dimensions: alignment of a focusing-mirror pair with six actuators, over three families of 45 mirror surfaces (polishing error, mount and heat load from a beam model, both); volume, extent and connected pieces of the regions above 0.5, 0.7 and 0.9 of the largest flux | `mirror_family.csv`, `mirror_family.npz` (surfaces, actuator errors, points of the regions), `mirror_pieces.csv` |
| `53_mirror_hit_rates.py` | Hit rates of hard-core, Sobol and uniform designs of about 320 to 8050 sites on those regions, against the matched binomial from volume and pair term; scans that find both of two pieces; sites for a hit rate of 0.9; reads the tables of script 52 | `mirror_hit_rates.csv`, `mirror_hit_summary.csv`, `mirror_two_pieces.csv`, `mirror_budgets.csv` |
| `54_mirror_ascent_levels.py` | Level of flux above which a hill climb reaches the largest flux of a mirror pair: merge tree on a lattice (`54_merge_tree.c`, compiled by the script with gcc), climbs with exact gradients from about 500 starts per mirror pair, second-highest peak, highest saddle, and the held-out check of the level; reads the tables of script 52 | `mirror_ascent_levels.csv`, `mirror_climbs.csv`, `mirror_peaks.csv`, `mirror_climb_ends.npz` |
| `55_mirror_staged_search.py` | Staged search in six dimensions on the regions of script 52, with a KD-tree per level, on nested Sobol levels of 128 to 65536 sites and on outer products of two independent Poisson-disk patterns of three dimensions; sites spent, find rate and both pieces, against a single Sobol design; reads the tables of script 52 | `mirror_staged_search.csv`, `mirror_first_hit.csv` |
| `56_staged_balls_by_dimension.py` | Saving of a staged search on nested balls of equal volumes in two to six dimensions, Sobol levels, against the saving from the volume ratios alone and the number of sites predicted from the overlap volume of two balls | `staged_balls_by_dimension.csv` |
| `57_mirror_search_then_climb.py` | Sites until a hill climb is safe on the mirror pairs: staged search and single Sobol design against the largest region around the highest peak that holds no other peak (script 54), and climbs from the best measured site; reads the tables of scripts 52 and 54; not a study of the paper | `mirror_search_then_climb.csv` |
| `58_mirror_climb_costs.py` | Hill climbs on the mirror pairs: share of random starts that reach the top, flux evaluations per climb, climbs from random starts against one climb from the best point of a Sobol scan; reads the tables of scripts 52 and 54; not a study of the paper | `mirror_climb_costs.csv` |
| `59_mirror_basins_sobol.py` | Climbs from every point of initial Sobol sets of 64 points on the mirror pairs: regions of attraction of the maxima and their shares of the domain, points needed to have one in each; reads the tables of scripts 52 and 54 | `mirror_basins_sobol.csv`, `mirror_basin_shares.csv` |

Scripts 52 to 54 import `kb_optics.py`, the optics and the beam model of the mirror pair. They take about 5, 20 and 80 minutes on two cores.

Each script writes into the current folder, so run it from the folder that should receive the tables:

```
mkdir run && cd run
python ../simulations/01_balls_d1_to_3.py
python ../simulations/02_third_and_fourth_moment_terms.py
```

Requirements: Python 3 with NumPy 2, SciPy and pandas. Seeds are fixed in each script. The longest script takes about a minute and a half on one machine.

The scripts are the cells of the working session, joined per study and otherwise unchanged; they are a record of the checks, not a library.

## Building the report

```
cd report
xelatex report.tex
xelatex report.tex
```

The source needs the TeX Gyre Termes font, which ships with TeX Live.

## Status

Draft. The report carries no LBNL report number. Three sources that bear on novelty have not been read in full (Niederreiter 1988, Torquato, Lu and Rubinstein 1990, ASTM D6982-22); the report and `docs/literature-position.md` mark each source with how it was read.
