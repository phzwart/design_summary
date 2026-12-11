# Hit rates of space-filling designs for inclusions of arbitrary shape

AI-assisted technical report · Petrus H. Zwart · Molecular Biophysics and Integrated Bioimaging Division, Lawrence Berkeley National Laboratory · 10 December 2026

## Summary

The probability that a space-filling design places a site inside an inclusion follows from the mean count and one pair-correlation average, exactly for small inclusions and within 0.055 for all others tested. The statement holds for balls in one to six dimensions, for shapes assembled from overlapping discs, and for random-walk shapes, on Poisson-disk designs; lattices, jittered grids and scrambled nets have their own exact pieces. A probe of finite width enters as a dilation of the inclusion by the probe footprint, so every result applies to probes of any width.

| Result                           | Scope                                                   | Status                | Agreement with simulation                                                                            |
|:---------------------------------|:--------------------------------------------------------|:----------------------|:-----------------------------------------------------------------------------------------------------|
| P_find = qμ                      | Any shape of diameter ≤ r_P, any dimension              | Exact                 | Hit probability at r_P/2 equals the packing fraction in d = 1 to 6                                   |
| P_find = qμ − q²b₂               | Balls to 0.577 r_P; shapes that cannot hold three sites | Exact                 | Largest deviation 2.9 standard errors over several hundred tests                                     |
| Closed-form hit curve            | Saturated design, d = 1                                 | Exact                 | 13 radii, all within 1.9 standard errors                                                             |
| Matched binomial from μ and b₂   | Everything else                                         | Approximate           | Error ≤ 0.054 for balls (0.023 at d = 6), ≤ 0.045 for 42 shapes, ≤ 0.018 for 16 random-walk families |
| Shape enters through area and G  | Any union of discs                                      | Exact at second order | b₂ counted in simulation matches the all-pairs value in every shape                                  |
| Finite probe = dilated inclusion | Any inclusion and probe footprint, any dimension        | Exact                 | Square probes on discs within 0.8 standard errors; overlap response within 1.4                       |
| P(X ≥ x) ≥ binomial tail         | Number found among n disjoint inclusions                | Guarantee             | Observed tail below the binomial tail in 17 of 24 cells; above it by at most 0.9 standard errors in the other 7                                                                  |

Symbols: μ is the expected number of design sites in the inclusion, q the chance that a site inside it is measured and flags it, b₂ the expected number of site pairs inside it, r_P the minimum distance between sites, and G the pair correlation of the design averaged over the distances between two random points of the shape.

## Purpose and scope

Probe-based methods measure at discrete sites: a beam, a tip, a core or a sampled well interrogates a small footprint, and the space between sites stays unseen. Planning such a campaign calls for the probability that a feature of given size and shape is detected by a given arrangement of sites.

This report surveys those detection probabilities. It covers space-filling designs (Poisson-disk, lattice, jittered grid, scrambled net, uniform random) in one to six dimensions, inclusions from balls to arbitrary unions of discs, probes from a point to a footprint of finite width, incomplete measurement, false negatives, and the number found among several inclusions. Each statement is given with its range of validity and with the simulation that tests it.

The intended use is the design of measurement campaigns, including campaigns that assemble datasets for foundation models, where the detection probability of a rare feature sets how well that feature is represented.

Figure 1 summarises what is treated. Its columns are the three regimes of inclusion size met throughout: large inclusions that a design always hits, small ones whose detection probability is exact, and the range between, served by an approximation. Its rows are the three levels of the analysis: a point probe, a probe of finite width whose response rises with overlap, and inclusions of complex shape.

<figure>
<img src="figures/design_overview.png" style="width:80.0%" alt="Detection on one Poisson-disk design for inclusions of radius 1.0, 0.7 and 0.3 r_P (columns). Top: point probe; an inclusion is hit when a site lies inside it. Middle: disc probe of radius 0.2 r_P; shading gives the detection probability of a probe centred at that position. Bottom: unions of discs under the same probe; column labels denote size class. Each panel gives the probability that one inclusion of its kind is missed, with all sites measured and no false negatives, from simulation on ten further designs; the shapes in the bottom row are smaller in area than the discs above them. The bar marks r_P." />
<figcaption aria-hidden="true">Detection on one Poisson-disk design for inclusions of radius 1.0, 0.7 and 0.3 r_P (columns). Top: point probe; an inclusion is hit when a site lies inside it. Middle: disc probe of radius 0.2 r_P; shading gives the detection probability of a probe centred at that position. Bottom: unions of discs under the same probe; column labels denote size class. Each panel gives the probability that one inclusion of its kind is missed, with all sites measured and no false negatives, from simulation on ten further designs; the shapes in the bottom row are smaller in area than the discs above them. The bar marks r_P.</figcaption>
</figure>

An accountable experiment states before the campaign what it will deliver, and holds itself to that statement. Two parts enter such a statement. The statistical part bounds the error of decisions taken on measured data, such as the share of sites skipped in error. The geometric part, treated here, concerns what the sites can reach at all. An inclusion that no probe touches leaves no trace in the data, so no model, classifier or analysis applied afterwards can recover it.

The probabilities in this report are therefore limits of capability. Under the stated assumptions (sites fixed before measurement, inclusions placed independently of the sites, a known probe footprint) the hit probability of the dilated inclusion bounds from above the detection probability of any system that works from those measurements, whatever its steering model or analysis. The find probability is the value reached when the probe response is as stated. Both numbers are geometric, available before the first measurement, and can be reported per level of a staged design next to the statistical guarantees of the campaign.

**Preparation.** The report was prepared with the assistance of Claude (Anthropic). Derivations, simulation code, literature search and drafting were produced by the model under the direction of the author; each formula in the appendix marked as tested was checked by the simulations listed, and the Sources table states how far each reference was read.

## Problem and definitions

A campaign that measures at the sites of a design needs to know, before the first measurement, which inclusions it can find. An inclusion is a bounded region that differs from its surroundings: a second phase, a defect, a rare feature of the sampled space.

- **Design.** N sites at density λ in a d-dimensional domain. For a Poisson-disk design r_P is the smallest distance between two sites.

- **Probe.** The region interrogated by one measurement, a footprint B centred on the site. A point probe is the case B = {0}; it is assumed until the section on probes of finite width.

- **Count.** K is the number of design sites inside the inclusion, for an inclusion placed uniformly at random with uniform orientation.

- **Hit.** The event K ≥ 1. Measurement plays no part in it.

- **Found.** At least one site inside the inclusion is measured and flags it. With a share f of the sites measured independently and a false-negative rate η per measured site, q = f(1 − η), and the find probability is 1 − E\[(1 − q)^K\]. At q = 1 it equals the hit probability.

- **Mean count.** μ = λ × volume of the inclusion, for every design and shape.

- **Pair moment.** b₂ = E\[K(K − 1)/2\], the expected number of pairs of design sites that both lie inside the inclusion.

- **Sizes.** Radii are given in units of r_P for Poisson-disk designs, and as s = r·λ^(1/d) when designs are compared at equal density.

All formulas are collected in the appendix.

## Prior work

The single-inclusion calculation is established for regular grids in two dimensions, and the theory behind the exact regimes is established in hard-sphere physics. No source located joins the two for space-filling designs, dimension above two, general shapes, partial measurement or a guarantee on the number found.

### Grid search for hidden targets

The probability that a regular grid of sample points hits a target of given size and shape has been tabulated since the 1960s, for mineral exploration and later for contaminated sites. The tables of Singer and Wickman (1969; no DOI) (not read in full) for elliptical targets became the ELIPGRID program, checked by Monte Carlo in [Davidson 1995](https://doi.org/10.2172/52637) (not read in full) and used to choose drilling patterns in [Drew 1979](https://doi.org/10.1007/bf01028966) (not read in full). Archaeological survey treats the same quantity as site-discovery probability ([Krakker 1983](https://doi.org/10.1179/009346983791504147); [Kintigh 1988](https://doi.org/10.2307/281113)) (both not read in full). A standard practice now gives the risk of missing a hot spot of specified size and shape for a chosen grid ([ASTM D6982-22](https://doi.org/10.1520/D6982-22)) (not read in full).

The closest antecedent is [Sego 2007](https://doi.org/10.2172/946674). It writes the detection probability of a circular hot spot, with false-negative rate η, as a sum over the number k of grid nodes inside it: the share of positions with k nodes, times 1 − η^k. That is the distribution of K used here, for rectangular and triangular grids, circles, two dimensions and one hot spot. The count-based formula is therefore established; its use beyond grids is the subject of this document. The random-search law of [Koopman 1956](https://doi.org/10.1287/opre.4.5.503) (not read in full) supplies the Poisson baseline.

### Void statistics of hard-core point processes

Void and nearest-neighbour probabilities of hard-sphere systems are written as series in the n-particle correlation functions in any dimension ([Torquato 1990](https://doi.org/10.1103/physreva.41.2059)) (not read in full). The probability of exactly n particles in a region is treated in [Truskett 1998](https://doi.org/10.1103/physreve.58.7369) (not read in full), and a finite number of n-point functions is reported to suffice for pseudo-hard-sphere systems in [Middlemas 2020](https://doi.org/10.1088/1742-5468/abb8cb) (not read in full). The packing thresholds that end the series are those of [Rankin 1955](https://doi.org/10.1017/s2040618500033219) (not read in full); the number variance of a window is given in [Torquato 2003](https://doi.org/10.1103/physreve.68.041113) (not read in full), and the second-order form of the void probability in [White 1979](https://doi.org/10.1093/mnras/186.2.145) (not read in full).

A maximal Poisson-disk design is a saturated random sequential addition packing. For that process [Torquato 2006](https://doi.org/10.1103/physreve.74.061308) report a saturation law for d = 2 to 6, a logarithmic singularity of the pair correlation at contact in every dimension, and correlations that weaken as dimension grows. The one-dimensional gap density is attributed to [Bonnier 1994](https://doi.org/10.1088/0305-4470/27/11/017) (not read in full). For shapes, the pair-distance distribution and the covariogram are classical, and their relation to chord lengths outside the convex case is treated in [Mazzolo 2003](https://doi.org/10.1063/1.1622446) (not read in full).

### Worst-case coverage

Design theory states coverage as a worst case. Minimax distance designs minimise the largest distance from any point to its nearest site ([Johnson 1990](https://doi.org/10.1016/0378-3758%2890%2990122-b)) (not read in full); the same quantity is studied as dispersion for low-discrepancy sequences ([Niederreiter 1988](https://doi.org/10.1016/0022-314x%2888%2990025-x)) (not read in full), with recent bounds on the largest empty box of digital nets ([Kritzinger 2021](https://doi.org/10.1007/s00605-021-01525-9)) (not read in full). Maximal Poisson-disk sampling carries the guarantee by construction ([Ebeida 2012](https://doi.org/10.1111/j.1467-8659.2012.03059.x)) (not read in full). These sources bound the largest empty region; the detection curve below that size is the contribution here.

### Sample design for machine learning

[Kailkhura 2018](https://doi.org/10.48550/arxiv.1712.06028) build space-filling designs by prescribing the pair correlation function and evaluate them by reconstruction and regression error in two to six dimensions; the remark that a good design finds all sufficiently large features carries no probability. A companion analysis expresses the generalisation gap through the power spectrum of the design and reports nothing on voids or rare regions (Kailkhura et al. 2020, NeurIPS; no DOI). Both use the descriptor that governs detection here, for a different target.

## Simulations

Every number in this document comes from seeded simulation on periodic domains, so that no wall effect enters. Each test places inclusions at uniform random positions and orientations and counts the design sites inside.

| Study                | Design                                                               | d       | Realisations × sites           | Placements                            | Seed     |
|:---------------------|:---------------------------------------------------------------------|:--------|:-------------------------------|:--------------------------------------|:---------|
| Balls, low d         | Saturated sequential (d = 1); dart throwing with gap fill (d = 2, 3) | 1, 2, 3 | 20 × 2244; 10 × 4387; 6 × 2875 | 2·10⁵ per realisation, 23 radii       | 20261210 |
| Balls, high d        | Dart throwing                                                        | 4, 5, 6 | 3 × 3341; 3 × 3113; 3 × 8032   | 5·10⁴ per realisation, 15 radii       | 20261213 |
| Other designs        | Cubic lattice, jittered grid, scrambled Sobol, uniform               | 1, 2, 3 | 20 × 4096                      | 10⁵ per realisation                   | 20261210 |
| Disc unions          | Near-maximal Poisson-disk                                            | 2       | 3 × 4400                       | 4·10⁴ per shape and design, 42 shapes | 20261214 |
| Pairs against chords | Near-maximal Poisson-disk                                            | 2       | 3 × 4400                       | 5·10⁴ per shape and design, 10 shapes | 20261215 |
| Random walks         | Near-maximal Poisson-disk                                            | 2       | 3 × 4400                       | 1.2·10⁵ per family, 16 families       | 20261216 |
| Number found         | Near-maximal Poisson-disk                                            | 2       | 250 × 134; 90 × 526            | 1500 and 540 campaigns per cell       | 20261212 |

The Poisson-disk designs were generated by dart throwing, with a fill of remaining gaps on a fine grid in d = 2 and 3. Packing fractions are 0.748, 0.538 and 0.368 in d = 1, 2, 3, and 0.217, 0.128 and 0.068 in d = 4, 5, 6. The d = 1 value matches Rényi's constant; the others lie below saturation, by about 2 % and 6 % in d = 2 and 3 and by 15 % to 28 % in d = 4 to 6 against the fitted law of Torquato 2006. The exact-regime results do not depend on saturation. In every design fewer than 0.05 % of random centres lay farther than r_P from a site.

## Balls in one to six dimensions

A hard core makes the detection of small balls exact in every dimension, and moves the useful range of radii upward as dimension grows.

<figure>
<img src="figures/hit_curves_by_dimension.png" style="width:100.0%" alt="Simulation in this study · hard-core designs by dart throwing on periodic domains · 2·10⁵ (d = 1 to 3) and 5·10⁴ (d = 4 to 6) placements per realisation · seeds 20261210 and 20261213" />
<figcaption aria-hidden="true">Simulation in this study · hard-core designs by dart throwing on periodic domains · 2·10⁵ (d = 1 to 3) and 5·10⁴ (d = 4 to 6) placements per realisation · seeds 20261210 and 20261213</figcaption>
</figure>

All six curves reach 1 at r_P, where a maximal design leaves no empty ball. The value at r_P/2 is the packing fraction of the design, which falls with dimension, so the whole rise takes place within a factor two of radius and steepens as d grows.

### Exact regimes

A ball of radius up to r_P/2 holds at most one site, so its find probability is qμ. Between r_P/2 and r_P/√3 it holds at most two, and the find probability is qμ − q²b₂, with b₂ obtained from the pair distances of the design alone. Both statements follow from the packing thresholds of Rankin 1955 and the series of Torquato 1990. Up to r_P/√2 a ball holds at most d + 1 sites and the series has d + 1 terms.

| Check                                                  | d = 1 | d = 2 | d = 3 | d = 4 | d = 5 | d = 6 |
|:-------------------------------------------------------|:------|:------|:------|:------|:------|:------|
| Hit probability at r_P/2                               | 0.748 | 0.538 | 0.368 | 0.217 | 0.128 | 0.068 |
| Packing fraction of the design                         | 0.748 | 0.538 | 0.368 | 0.217 | 0.128 | 0.068 |
| Two-term identity, largest deviation (standard errors) | 2.9   | 2.6   | 1.9   | 2.6   | 1.3   | 1.1   |
| Largest K seen below 0.577 r_P                         | 2     | 2     | 2     | 2     | 2     | 2     |
| Largest K seen at r_P                                  | 2     | 5     | 7     | 8     | 9     | 11    |

In one dimension the two-term form is exact for every radius below r_P, and for a saturated design the whole hit curve is a single integral over the known gap density (appendix). It agrees with simulation at all 13 radii between 0.5 and 1.0 r_P, the largest deviation being 1.9 standard errors.

### Beyond the exact regimes

A binomial law matched to the mean and variance of K reproduces the find probability between 0.577 r_P and r_P. It is exact in the hard-core regime and needs μ and b₂ only. Largest absolute error in P_find over all radii and f = 0.04, 0.1, 0.2, 0.5, 1:

| Approximation              | d = 1  | d = 2  | d = 3  | d = 4  | d = 5 | d = 6 |
|:---------------------------|:-------|:-------|:-------|:-------|:------|:------|
| Poisson                    | 0.279  | 0.233  | 0.198  | 0.167  | 0.143 | 0.121 |
| Second-order cumulant form | 0.158  | 0.124  | 0.100  | 0.076  | 0.064 | 0.048 |
| Matched binomial           | 0.054  | 0.048  | 0.040  | 0.031  | 0.027 | 0.023 |
| Matched binomial, f ≤ 0.2  | 0.0003 | 0.0004 | 0.0006 | 0.0002 | 0.001 | 0.002 |

The largest errors sit at f = 1 and radii between 0.7 and 0.85 r_P, where the third moment of K matters. Adding the third and fourth binomial moments, taken here from the simulated counts, brings the error at f = 1 below 0.0005 up to 0.85 r_P and below 0.0003 up to r_P in d = 2. Counts at r_P stay strongly under-dispersed in every dimension (variance over mean 0.17 to 0.43), so the Poisson law remains a poor model there.

### Designs at equal density

Size s = r·λ^(1/d) at which the hit probability reaches 0.9:

| Design          | d = 1 | d = 2 | d = 3 |
|:----------------|:------|:------|:------|
| Lattice (cubic) | 0.450 | 0.557 | 0.653 |
| Poisson-disk    | 0.488 | 0.592 | 0.660 |
| Scrambled Sobol |       | 0.668 | 0.724 |
| Jittered grid   | 0.578 | 0.684 | 0.743 |
| Uniform random  | 1.152 | 0.855 | 0.820 |

The order of designs is the same in each dimension and the spread narrows: the uniform design needs 2.6, 1.5 and 1.3 times the radius of the best design in d = 1, 2, 3, and 1.15, 1.10 and 1.07 times that of the Poisson-disk design in d = 4, 5, 6. Exact forms exist for the lattice up to 0.707 of the cell and for the jittered grid in one dimension (appendix); both agree with simulation within 2.0 standard errors. For scrambled Sobol points at N = 4096 every aligned cube of side N^(−1/d) held one point in d = 2, 3 and 4, which guarantees a hit for balls of radius √d·N^(−1/d); the largest empty ball seen was smaller, 1.14 and 1.18 in those units for d = 2 and 3.

## Shapes

An inclusion of arbitrary outline enters the detection formulas through two numbers: its area, and the pair correlation of the design averaged over the distances between two random points of the shape, written G. With these, every result for balls carries over.

### Area and G

The pair moment of any shape S is b₂ = μ²G/2. G = 0 when no two points of the shape are farther apart than r_P, which is the hard-core regime; G tends to 1 for shapes much larger than r_P, where the Poisson law is recovered. The distribution of distances between two random points is the pair-distance function of small-angle scattering, and for a convex shape it is equivalent to the chord-length distribution.

| Condition on the shape                        | Find probability                                  | Status      |
|:----------------------------------------------|:--------------------------------------------------|:------------|
| Diameter ≤ r_P                                | qμ                                                | Exact       |
| Cannot hold three points pairwise ≥ r_P apart | qμ − q²μ²G/2                                      | Exact       |
| Any other shape                               | Matched binomial with p = μ(1 − G), n = 1/(1 − G) | Approximate |
| Contains a ball of radius r_P, maximal design | Hit probability 1                                 | Exact       |

For elongated shapes the approximate regime is wide: a thin chain leaves the exact regimes once it can hold three sites, and never contains a ball of radius r_P.

### Chains and clusters of equal discs

Shapes were built from m discs of radius ρ with neighbours sharing a fraction ω of a disc area. For a straight chain the area is πρ²\[m − (m − 1)ω\] for every ω, because the lens shared by two non-adjacent discs lies inside the discs between them. Forty-two shapes were tested: chains of 1, 2, 3, 5 and 8 discs, triangles of 3 and hexagonal clusters of 7, with ρ = 0.25 and 0.40 r_P and ω = 0, 0.25, 0.5, 0.75.

| Check                                     | Result                                                    |
|:------------------------------------------|:----------------------------------------------------------|
| Chain area formula against numerical area | Within 0.17 %                                             |
| Diameter ≤ r_P: hit probability against μ | 13 shapes, largest difference 0.003                       |
| Two-term form where K ≤ 2                 | 27 shapes, largest deviation 2.8 standard errors          |
| Matched binomial                          | Largest error 0.044; 0.015 for chains; 0.006 for f ≤ 0.5  |
| Disc of equal area as a stand-in          | Within 0.011 for clusters; up to 0.16 too high for chains |
| Poisson with the true area                | Up to 0.23 too low                                        |

Elongation lowers detection at fixed area. In all 42 shapes the hit probability lay between the Poisson value and that of the equal-area disc, to within simulation error. A chain of eight touching discs of radius 0.25 r_P (μ = 1.08) is hit with probability 0.74, against 0.89 for the equal-area disc and 0.66 for Poisson.

### All pairs, including those across a gap

Two design sites inside a shape form a pair whatever lies between them. The pair moment therefore uses every pair of points of the shape; restricting it to pairs joined by a segment inside the shape (unbroken chords) understates it for outlines with necks, bends or holes.

| Shape (sizes in r_P)                       | b₂ counted | b₂, all pairs | b₂, unbroken chords | Hit probability | Binomial, all pairs | Binomial, unbroken chords |
|:-------------------------------------------|:-----------|:--------------|:--------------------|:----------------|:--------------------|:--------------------------|
| Chain of 5, ρ = 0.25, ω = 0.25             | 0.048      | 0.048         | 0.045               | 0.492           | 0.487               | 0.490                     |
| Chain of 8, ρ = 0.25, ω = 0.25             | 0.188      | 0.197         | 0.183               | 0.661           | 0.651               | 0.661                     |
| Two touching discs, ρ = 0.35               | 0.028      | 0.028         | 0.015               | 0.501           | 0.497               | 0.511                     |
| Chain of 5, ρ = 0.25, touching             | 0.118      | 0.117         | 0.040               | 0.560           | 0.557               | 0.625                     |
| V of 7 discs at 60°                        | 0.081      | 0.081         | 0.042               | 0.642           | 0.629               | 0.667                     |
| Horseshoe, 9 discs ρ = 0.20 on radius 0.60 | 0.155      | 0.152         | 0.011               | 0.541           | 0.548               | 0.676                     |
| Ring, 12 discs ρ = 0.20 on radius 0.60     | 0.291      | 0.290         | 0.023               | 0.631           | 0.653               | 0.873                     |

### Random-walk shapes

A population of shapes is handled by the same two numbers, per shape or as population means. Sixteen families were generated as m discs of radius 0.2 r_P on the steps of a planar random walk, with fixed or gamma-distributed step lengths of mean 0.2 or 0.4 r_P and m = 5 to 40.

| Prediction of the hit probability                       | Largest error over 16 families |
|:--------------------------------------------------------|:-------------------------------|
| Matched binomial per shape, averaged over shapes        | 0.017                          |
| Matched binomial from the family's mean area and mean G | 0.015                          |
| G replaced by the share of point pairs beyond r_P       | 0.063, too high                |
| Poisson with the true area                              | 0.15, too low                  |

Area fixes μ; self-overlap reduces it to between 0.31 and 0.87 of m·πρ². The radius of gyration of the walk relative to r_P largely sets G, which runs from 0 at 0.17 r_P through about 0.5 at 0.5 r_P to 0.8 at 1.3 r_P. The measured pair correlation of the design is needed for G: just beyond contact it is well above 1 (4.6 at 1.01 r_P and 2.2 at 1.1 r_P here), consistent with the contact singularity reported in Torquato 2006, so counting only the share of pairs beyond r_P understates G by a factor 1.3 to 2.

## Probes of finite width

A measurement interrogates a footprint of finite width, so an inclusion is detected when the footprint of a probe overlaps it, with the site itself possibly outside. One identity reduces this case to the point probe.

A probe with footprint B centred on site x overlaps the inclusion S exactly when x lies in the dilation of S by the reflected footprint, the Minkowski sum S ⊕ (−B) ([Chiu et al. 2013](https://doi.org/10.1002/9781118658222)) (not read in full); the two-line argument is in the appendix. The count K, the hit event and the find probability of a finite probe on S therefore equal those of a point probe on the dilated inclusion, for every design, shape, footprint and dimension. All results of the preceding sections apply with S replaced by S ⊕ (−B).

- **Ball and ball.** A ball of radius r probed with a ball of radius w acts as a ball of radius r + w. The find probability is qμ up to r + w = r_P/2 and qμ − q²b₂ up to r + w = 0.577 r_P, and the tables for balls are read at r + w.

- **Unions of discs.** Discs of radius ρ probed with a disc of radius w give discs of radius ρ + w on the same centres. The dilated shape stays within the class treated above; the chain area formula holds with ρ + w and the overlap fraction recomputed at that radius.

- **Convex inclusion and probe.** The dilated volume follows from the Steiner formula ([Schneider 2013](https://doi.org/10.1017/CBO9781139003858)) (not read in full). In two dimensions a disc probe of radius w adds w times the perimeter plus πw² to the area.

- **Floor on detection.** An inclusion much smaller than the probe is detected with probability qλ\|B\|, the footprint volume times the site density, however small it is.

- **Design consequence.** The radius at which a design reaches a set hit probability is lowered by w. A design chosen for point probes at radius r serves inclusions of radius r − w.

The identity was tested with a probe that is no ball: squares of side a centred on the sites of Poisson-disk designs in d = 2, with disc inclusions of radius r and overlap decided by the distance from the disc centre to the square.

| r    | a    | Dilated diameter | λ × dilated area | Hit probability | Deviation (standard errors) | Largest K |
|:-----|:-----|:-----------------|:-----------------|:----------------|:----------------------------|:----------|
| 0.10 | 0.10 | 0.34             | 0.0557           | 0.0556          | −0.7                        | 1         |
| 0.20 | 0.20 | 0.68             | 0.2228           | 0.2227          | −0.2                        | 1         |
| 0.15 | 0.40 | 0.87             | 0.3220           | 0.3218          | −0.4                        | 1         |
| 0.30 | 0.10 | 0.74             | 0.2824           | 0.2822          | −0.4                        | 1         |
| 0.05 | 0.50 | 0.81             | 0.2448           | 0.2447          | −0.3                        | 1         |

Lengths are in units of r_P; 40 designs, 2·10<sup>5</sup> placements each. In three further cases with dilated diameter 1.02 to 1.27 r_P the pair moment counted in simulation matched the value computed from the pair distances of the design and the dilated shape (0.0017 against 0.0017, 0.0306 against 0.0307), and the two-term form held within 1.5 standard errors where K stayed at or below 2.

### Detection that depends on overlap

A probe that barely touches an inclusion seldom flags it, so a response is needed that rises with the overlapped share o of the footprint. Let a measured site flag with probability q·φ(o), φ monotone with φ(0) = 0. The indicator of the dilated inclusion is then replaced by the weight φ(o) of each site, and the earlier results keep their form with two weighted quantities: the effective volume V_φ, the integral of φ(o) over probe positions, and the weighted pair moment (appendix).

- **Exact regime.** When the dilated inclusion has diameter at most r_P, the find probability is qλV_φ. In terms of detection the inclusion acts as a ball of the effective radius r_eff that has volume V_φ.

- **Larger inclusions.** The two-term form uses the weighted pair moment, computed from the pair distances of the design. The matched binomial applies with the weighted mean and pair moment.

- **Tunable response.** φ(o) = 1 − exp(−(o/o₀)<sup>k</sup>) starts at zero and has two parameters, fixed by two stated points. It contains both limits: o₀ → 0 gives detection by any overlap, and large k a threshold at o₀. The points φ(0.10) = 0.25 and φ(0.50) = 0.90 give k = 1.29 and o₀ = 0.262.

Effective radius of a disc inclusion of radius r under a disc probe of radius w = 0.2 r_P, in units of r_P:

| r    | r / w | Any overlap (r + w) | Example response | Threshold near o = 0.5 | Example response at full centring |
|:-----|:------|:--------------------|:-----------------|:-----------------------|-----------------------------------|
| 0.05 | 0.25  | 0.25                | 0.074            | 0.000                  | 0.15                              |
| 0.10 | 0.5   | 0.30                | 0.156            | 0.007                  | 0.61                              |
| 0.20 | 1     | 0.40                | 0.276            | 0.166                  | 1.00                              |
| 0.40 | 2     | 0.60                | 0.482            | 0.386                  | 1.00                              |
| 0.80 | 4     | 1.00                | 0.884            | 0.794                  | 1.00                              |

The last column is φ at the largest overlap the inclusion can reach, (r/w)² when r \< w.

Three statements follow. A graded response removes more than half of the widening: with the example response the gain over r is 0.08 r_P at large r, against w = 0.2 r_P for detection by any overlap. A threshold at half overlap removes the widening, and r_eff falls slightly below r. An inclusion smaller than the probe is diluted: at r = w/4 the best-centred probe flags it with probability 0.15, and the effective radius is a third of r + w.

Simulation on Poisson-disk designs in d = 2 (30 designs, 2·10<sup>5</sup> placements each; r = 0.1 to 0.6, w = 0.1 to 0.3, q = 0.2, 0.5, 1; three responses) gave the following.

| Check                                              | Result                                            |
|:---------------------------------------------------|:--------------------------------------------------|
| qλV_φ where the dilated diameter is at most r_P    | 81 cells, largest deviation 1.4 standard errors   |
| Mean weight against λV_φ                           | Within 0.4 % in all 135 cells                     |
| Weighted pair moment, counted against design pairs | Within 0.003 (values up to 0.88)                  |
| Matched binomial, largest error                    | 0.047 any overlap, 0.039 example, 0.010 threshold |

For the example response at q = 1 and r = 0.6 r_P, where up to four probes overlap the inclusion, the two-term form stays closer than the binomial (errors 0.000, 0.002 and 0.009 against 0.022, 0.032 and 0.039 for w = 0.1, 0.2, 0.3), so the two-term form is preferred while the weighted pair moment stays below about 0.25.

The response was taken as a function of overlapped footprint share only, for disc probes and disc inclusions. A response that weights the footprint unevenly, such as a beam profile, enters the same formulas through its own weight function and was not run.

## Nested shapes

Many targets are hierarchical: a region of interest holds a smaller feature, which holds a smaller one again. Let S_1 ⊃ S_2 ⊃ … ⊃ S_M be such a hierarchy and D the deepest level that a design reaches, D = 0 when the outermost shape is missed.

- **One design.** A site inside S_m lies inside every outer level, so hits are nested and P(D ≥ m) equals the hit probability of S_m alone. Each level is computed from its own area and G by the results above, and P(D = m) follows by subtraction. The hierarchy adds no term of its own.

- **Conditional reach.** Given that level m is reached, the chance that the same design reaches level m + 1 is the ratio of the two hit probabilities, close to the area ratio \|S_m+1\|/\|S_m\| once S_m holds one site at most. With one design the innermost level is found with probability near λ\|S_M\|, as if the outer levels were absent.

- **Finite probe.** Each level is treated with its own weight function, as in the section on probes.

Simulation: 100 hierarchies of three levels on Poisson-disk designs in d = 2, 4000 placements each. Every level is a union of equal discs on random-walk centres kept inside the level above (14, 8 and 5 discs of radius 0.42, 0.18 and 0.07 r_P). Areas are in units of r_P², and the prediction is the two-term form where the pair moment is below 0.25 and the matched binomial otherwise.

| Level | Area  | Hit probability | Prediction | P(D = level) | Reach of next level, given this one | Find, probe w = 0.2 r_P |
|:------|:------|:----------------|:-----------|:-------------|:------------------------------------|:------------------------|
| 1     | 3.15  | 0.991           | 0.974      | 0.740        | 0.25                                | 0.998                   |
| 2     | 0.366 | 0.251           | 0.250      | 0.222        | 0.12                                | 0.392                   |
| 3     | 0.042 | 0.029           | 0.029      | 0.029        |                                     | 0.068                   |

The outermost shape is missed in 0.9 % of placements. Levels 2 and 3 agree with the prediction within simulation noise (root-mean-square difference per hierarchy 0.006 and 0.003, at standard errors 0.007 and 0.003); for level 1, near certain detection, the binomial is low by 0.02. The conditional reach 0.12 of level 3 compares with the area ratio 0.11. The finite probe with the graded response of the previous section raises the innermost level from 0.029 to 0.068, predicted 0.068 by the one-term form.

### Staged search on a hierarchical design

A budget is best spent where a hit has already shown something to be present. A hierarchical design D_0 ⊂ D_1 ⊂ D_2 ⊂ D_3, with the minimum distance halved at each level, allows this as a tree search. All sites of D_0 are measured. At each finer level the sites interrogated are the contact neighbours, in the design of that level, of the hits so far, repeated within the level until no new hit appears. A hit at grid level l is a measured site that lies at least as deep in the hierarchy of shapes as the rule requires.

The second statement above gives the expected saving. A single design that finds the innermost level needs of order V/\|S_M\| sites in a domain of volume V; the staged search needs of order V/\|S_1\| + \|S_1\|/\|S_2\| + … + \|S_M−1\|/\|S_M\|, a sum of ratios in place of their product.

Simulation: 2000 campaigns, one three-level hierarchy as above placed in a periodic domain of 144 r_P² (about 98, 400, 1610 and 6450 sites at the four levels), on eight hierarchical Poisson-disk designs. The equal-budget column is the one-term value for a single design with the same number of sites.

| Strategy                           | Finest level | Sites measured | Innermost found | Sites saved | Single design, equal budget |
|:-----------------------------------|:-------------|:---------------|:----------------|:------------|-----------------------------|
| All of level 2 measured            | 2            | 1610           | 0.45            |             |                             |
| All of level 3 measured            | 3            | 6446           | 0.990           |             |                             |
| Level l refined inside shape l     | 2            | 126 ± 6        | 0.37            | 13 ×        | 0.037                       |
| As above, one level finer          | 3            | 191 ± 14       | 0.983           | 34 ×        | 0.056                       |
| Outer shape refined at every level | 2            | 165 ± 13       | 0.45            | 10 ×        | 0.048                       |
| Outer shape refined at every level | 3            | 313 ± 42       | 0.983           | 21 ×        | 0.092                       |

Refining each shape one level finer than its own index finds the innermost shape in 98.3 % of campaigns with 191 sites, against 99.0 % with the 6446 sites of the full finest level: 34 times fewer sites for 99.3 % of the detection. A single design of 191 sites would find it in 5.6 % of campaigns, a gain of 18 in probability at equal budget. The number of sites varies by 7 % between campaigns, so the budget is close to fixed in advance: the coarse level is its constant part, and the refinement scales with the size of what is found.

Figure 3 follows one campaign level by level under the rule of the fourth row.

<figure>
<img src="figures/staged_search_example.png" style="width:92.0%" alt="One staged search on a hierarchical Poisson-disk design, point probe. Each panel shows one grid level in a window around a three-level nested shape. Level 0 is measured in full; at each finer level only the contact neighbours of the hits are measured. Hits are sites inside the outer shape at levels 1 and 2 and inside the middle shape at level 3. Counts refer to the whole domain: 201 of 6434 sites are measured, and the innermost shape is reached." />
<figcaption aria-hidden="true">One staged search on a hierarchical Poisson-disk design, point probe. Each panel shows one grid level in a window around a three-level nested shape. Level 0 is measured in full; at each finer level only the contact neighbours of the hits are measured. Hits are sites inside the outer shape at levels 1 and 2 and inside the middle shape at level 3. Counts refer to the whole domain: 201 of 6434 sites are measured, and the innermost shape is reached.</figcaption>
</figure>

The loss against the full design has one source, a miss at a coarser level: the outer shape is missed by D_0 in 0.7 % of campaigns. The detection probability of the staged search is thus bounded by the hit probabilities of each shape at the level where it must first be hit, which the earlier sections supply.

A probe of finite width fits the same rule. Each measurement reports the deepest level it detects, with the graded response of the section on probes applied to the share of the probe that overlaps each level, and the reported depth drives the refinement. For 1020 campaigns per probe, under the rule of the fourth row:

| Probe radius (coarsest r_P) | Sites measured | Innermost found | Full level 3 | Sites saved | Single design, equal budget |
|:----------------------------|:---------------|:----------------|:-------------|:------------|-----------------------------|
| Point probe                 | 191 ± 14       | 0.980           | 0.988        | 34 ×        | 0.056                       |
| 0.05                        | 196 ± 14       | 0.996           | 1.000        | 33 ×        | 0.079                       |
| 0.20                        | 213 ± 14       | 0.999           | 1.000        | 30 ×        | 0.146                       |

A wider probe raises the detection at every stage, so fewer campaigns are lost at the coarse level, at the cost of some further sites around the dilated shapes. The saving in sites stays near thirty. The gain over a single design of equal budget falls from 18 to 7, since the wider probe helps the single design as well.

The parts of this search are established. Measuring the neighbours of a unit that meets a condition is adaptive cluster sampling ([Thompson 1990](https://doi.org/10.1080/01621459.1990.10474975)) (not read in full), where the sites spent on the rim of a cluster are known as edge units ([Brown, Salehi, Moradi 2008](https://doi.org/10.1007/s10144-008-0089-1)) (not read in full). Gains of sequential refinement over any fixed sample are proven for sparse signals in noise ([Haupt, Castro, Nowak 2011](https://doi.org/10.1109/TIT.2011.2162269)) (not read in full), and tree searches over a hierarchy are analysed in [Davenport and Arias-Castro 2012](https://doi.org/10.1109/isit.2012.6283595), [Wang, Cohen, Zhao 2021](https://doi.org/10.1109/tit.2020.3041780) and [Meinshausen, Bickel, Rice 2009](https://doi.org/10.1214/08-AOAS180) (none read in full). Those studies aim at unbiased population estimates or at noise limits. The combination treated here, nested shapes as targets on a hierarchical space-filling design with the detection probability of each stage taken from geometry, was not found in a first search.

## Number found among n inclusions

A campaign needs a statement of the form: at least x of n inclusions are found with probability 1 − δ. Disjoint inclusions share no sites, so with each site measured independently their detections are independent given the design and the positions, and the number found X is a sum of independent indicators.

- **Any placement.** If every inclusion holds at least k design sites, P(X ≥ x) ≥ P(Bin(n, 1 − (1 − q)^k) ≥ x). For a maximal Poisson-disk design k = 1 holds for every ball of radius ≥ r_P.

- **Random placement.** P(X ≥ x) ≥ P(Bin(n, p_low) ≥ x) with p_low = qμ − q²b₂, a lower bound on the find probability that is exact below 0.577 r_P.

A sum of independent indicators with unequal probabilities is no more dispersed than the binomial with the same mean ([Hoeffding 1956](https://doi.org/10.1214/aoms/1177728178)) (not read in full), so unequal counts across inclusions, or a population of shapes, leave the statement intact. For a fixed number of sites drawn without replacement the indicators are negatively associated and the usual tail bounds remain valid ([Hoeffding 1963](https://doi.org/10.1080/01621459.1963.10500830); [Joag-Dev 1983](https://doi.org/10.1214/aos/1176346079)) (both not read in full).

Simulation on Poisson-disk designs with about 134 and 526 sites, radii 0.4, 0.6 and 0.8 r_P, f = 0.2 and 0.5, n = 20 and 50:

| Placement       | Measurement                       | Variance of X relative to binomial | Cells with a heavier lower tail |
|:----------------|:----------------------------------|:-----------------------------------|:--------------------------------|
| Disjoint        | Independent, share f              | 0.95 to 1.00                       | 0 of 12                         |
| Disjoint        | Fixed number, without replacement | 0.90 to 0.93                       | 0 of 12                         |
| Overlap allowed | Independent, share f              | 1.02 to 1.13                       | 3 of 12                         |
| Overlap allowed | Fixed number, without replacement | 0.97 to 1.00                       | 0 of 12                         |

For disjoint inclusions the observed tail lay below the binomial tail in 17 of 24 cells and above it by at most 0.9 standard errors in the other 7. Overlapping inclusions share sites; at 134 sites their count was over-dispersed by up to 23 % in variance, and the binomial tail was then too optimistic.

## Limits and open items

The results rest on simulation with designs generated for this study, and several statements await a primary source or a further test.

- **Designs.** All Poisson-disk designs came from dart throwing written for this study. The hierarchical designs of the hiposa package, whose levels have a different pair correlation, were not tested. Designs in d = 2 to 6 fall short of saturation; hit probabilities close to r_P should be repeated on a certified maximal design.

- **Periodic interior only.** Faces, edges and corners were not treated. At fixed N the number of sites per axis falls quickly with d, so boundary effects dominate in high dimension.

- **Shapes.** Unions of equal discs in d = 2 only; mixed radii and d ≥ 3 follow from the same two numbers and were not run. The ordering between the Poisson value and the equal-area disc is an observation with no proof.

- **Probe response.** The overlap response was tested for disc probes on disc inclusions in d = 2 with one family of response functions. Uneven footprints, other shapes and d ≥ 3 follow the same formulas and were not run. Beyond the exact regime the weighted forms are approximations whose error was measured only in these cases.

- **Nested shapes and staged search.** One family of three-level hierarchies, one domain size and one hierarchical design were run, with all selected sites measured and no false negatives beyond the probe response. One inclusion per domain was assumed; several inclusions add their refinement costs.

- **Higher moments.** The third and fourth binomial moments were read from simulated counts. Computing them from the design needs triple and quadruple overlaps of balls.

- **Number found.** The simulation tested the binomial shape at the observed mean; the tail with p_low inserted was not tested separately. p_low loosens above about 0.75 r_P at high f.

- **Closed forms.** None is given for the pair correlation of Poisson-disk designs in d ≥ 2, for the area or G of a random walk, or for the saturation density per dimension, which is quoted from a fitted law.

- **Sources.** Most references are cited from their records and abstracts. The net guarantee, the terminating series and the scope of the hot-spot standard need their primary sources read before novelty is claimed or disclaimed for them.

- **Search.** The literature search was targeted, so the absence of a prior assembly of these results is weaker evidence than a systematic review would give.

## Appendix: formulas

Find probability, with K the number of design sites in the inclusion and b_j = E\[C(K, j)\] its binomial moments:

$$
P_{\mathrm{find}}(f,\eta) = 1 - E\left[(1-q)^K\right] = \sum_{j\ge 1} (-1)^{j+1}\,q^j\,b_j
$$

$$
q = f(1-\eta)
$$

Pair moment of a ball of radius r, with g the pair correlation of the design:

$$
b_2 = \frac{\lambda^2}{2}\int_{\mathbb{R}^d} g(t)\,\gamma_B(t)\,dt
$$

$$
\gamma_B(t) = v_d\,r^d\; I_{1 - t^2/4r^2}\!\left(\tfrac{d+1}{2},\tfrac{1}{2}\right)
$$

$$
t < 2r
$$

Pair moment of a shape S, with H the distance between two independent uniform points of S:

$$
b_2(S) = \tfrac{1}{2}\,\mu_S^2\,G
$$

$$
G = E\left[g(H)\right]
$$

Packing thresholds: k sites at mutual distance at least r_P fit in a ball of radius r only if

$$
r \ge r_P\sqrt{\frac{k-1}{2k}} \quad (k \le d+1)
$$

$$
r \ge \frac{r_P}{\sqrt{2}} \quad (d+2 \le k \le 2d)
$$

Matched binomial:

$$
P_{\mathrm{find}} \approx 1 - (1 - qp)^{n}
$$

$$
p = \mu - \frac{2b_2}{\mu} = \mu(1-G)
$$

$$
n = \frac{\mu}{p}
$$

Second-order cumulant form:

$$
P_{\mathrm{find}} \approx 1 - \exp\left(-q\mu + \tfrac{1}{2}q^2\left(2b_2 - \mu^2\right)\right)
$$

Saturated Poisson-disk design in one dimension, for r_P/2 ≤ r ≤ r_P and a = 2r/r_P − 1:

$$
P_{\mathrm{hit}}(r) = 1 - 2\int_0^\infty F(t)\, e^{-at}\; \frac{1 - e^{-(1-a)t}\left(1 + (1-a)t\right)}{t}\, dt
$$

$$
F(t) = \exp\left(-2\int_0^t \frac{1 - e^{-u}}{u}\, du\right)
$$

$$
\lambda r_P = \int_0^\infty F(t)\,dt = 0.7476
$$

Jittered grid in one dimension, with a the interval length in cells:

$$
P_{\mathrm{hit}} = a - \tfrac{1}{6}a^3 \quad (a \le 1)
$$

$$
P_{\mathrm{hit}} = 1 - \tfrac{1}{6}(2-a)^3 \quad (1 \le a \le 2)
$$

Cubic lattice of cell G with a random shift, for G/2 ≤ r ≤ G/√2:

$$
P_{\mathrm{hit}} = \mu\left[1 - d\; I_{1 - G^2/4r^2}\!\left(\tfrac{d+1}{2},\tfrac{1}{2}\right)\right]
$$

Net guarantee for a (t, m, d)-net in base b with N = b^m points, d dividing m − t:

$$
r \ge \sqrt{d}\,\left(b^{t}/N\right)^{1/d} \;\Longrightarrow\; K \ge 1
$$

Overlap fraction ω of two equal discs of radius ρ at centre spacing t, and the area of a straight chain of m discs:

$$
\omega = \frac{2}{\pi}\left[\arccos u - u\sqrt{1-u^2}\right]
$$

$$
u = \frac{t}{2\rho}
$$

$$
|S| = \pi\rho^2\left[m - (m-1)\,\omega\right]
$$

Probe of footprint B centred on site x, inclusion S:

$$
(x + B) \cap S \neq \emptyset \iff x \in S \oplus (-B)
$$

If the two sets share a point, then x + b = s for some b in B and s in S, so x = s − b lies in S ⊕ (−B); the converse reads the same line backwards.

Area of a convex S dilated by a disc of radius w, in two dimensions, with L(S) the perimeter:

$$
|S \oplus B_w| = |S| + w\,L(S) + \pi w^2
$$

Disc of radius r dilated by a square of side a:

$$
|S \oplus B| = \pi r^2 + 4ar + a^2
$$

Response that depends on the overlapped share of the footprint, o(x) = \|(x + B) ∩ S\| / \|B\|, with weight φ(o(x)) for a site at x:

$$
P_{\mathrm{find}} = 1 - E\Big[\prod_i \big(1 - q\,\varphi(o(x_i))\big)\Big]
$$

$$
V_\varphi = \int \varphi(o(x))\,dx
$$

$$
\mu_\varphi = \lambda V_\varphi
$$

$$
b_{2,\varphi} = \frac{\lambda^2}{2}\iint g(x-y)\,\varphi(o(x))\,\varphi(o(y))\,dx\,dy
$$

$$
P_{\mathrm{find}} = q\mu_\varphi - q^2 b_{2,\varphi} + \dots
$$

$$
\varphi(o) = 1 - \exp\left(-(o/o_0)^k\right)
$$

The series is the expansion of the probability generating functional of the design (Chiu et al. 2013) and ends after the first term when the dilated inclusion holds one site at most.

Number found among n disjoint inclusions each holding at least k sites:

$$
\Pr(X \ge x) \;\ge\; \Pr\left(\mathrm{Bin}\left(n,\; 1-(1-q)^{k}\right) \ge x\right)
$$

The one-dimensional hit curve, the lattice form, the jitter form, the chain area and the net guarantee were derived for this study and checked by the simulations listed above; the gap density behind the first is attributed to Bonnier 1994, which has not been read.

## Sources

"Read" means the full text was read through an automatic summary of it, so an exact number should be checked against the paper before reuse; "record" means title and abstract only.

| Source                                                                                                                         | Used for                                                    | Status       |
|:-------------------------------------------------------------------------------------------------------------------------------|:------------------------------------------------------------|:-------------|
| [Sego and Wilson 2007, PNNL-16812](https://doi.org/10.2172/946674)                                                             | Count-based detection with false negatives on grids         | Read         |
| [Kailkhura et al. 2018](https://doi.org/10.48550/arxiv.1712.06028)                                                             | Space-filling designs from the pair correlation function    | Read         |
| Kailkhura et al. 2020, NeurIPS, A statistical mechanics framework for task-agnostic sample design in machine learning (no DOI) | Generalisation gap from the design's spectrum               | Read         |
| [Torquato, Uche, Stillinger 2006](https://doi.org/10.1103/physreve.74.061308)                                                  | Saturation law, contact singularity, weakening correlations | Read in part |
| Singer and Wickman 1969, Penn State Mineral Sciences Experiment Station Special Publication 1-69 (no DOI)                      | Probability tables for elliptical targets on point nets     | Record       |
| [Davidson 1995](https://doi.org/10.2172/52637)                                                                                 | Monte Carlo test of ELIPGRID                                | Record       |
| [Drew 1979](https://doi.org/10.1007/bf01028966)                                                                                | Pattern drilling for elliptical targets                     | Record       |
| [Krakker, Shott, Welch 1983](https://doi.org/10.1179/009346983791504147)                                                       | Shovel-test survey design                                   | Record       |
| [Kintigh 1988](https://doi.org/10.2307/281113)                                                                                 | Subsurface testing by simulation                            | Record       |
| [ASTM D6982-22](https://doi.org/10.1520/D6982-22)                                                                              | Standard practice for hot-spot grids                        | Record       |
| [Koopman 1956](https://doi.org/10.1287/opre.4.5.503)                                                                           | Random-search law                                           | Record       |
| [Torquato, Lu, Rubinstein 1990](https://doi.org/10.1103/physreva.41.2059)                                                      | Void and nearest-neighbour functions as series              | Record       |
| [Truskett, Torquato, Debenedetti 1998](https://doi.org/10.1103/physreve.58.7369)                                               | Probability of n particles in a region                      | Record       |
| [Middlemas and Torquato 2020](https://doi.org/10.1088/1742-5468/abb8cb)                                                        | Finite number of n-point functions                          | Record       |
| [Rankin 1955](https://doi.org/10.1017/s2040618500033219)                                                                       | Packing thresholds                                          | Record       |
| [Torquato and Stillinger 2003](https://doi.org/10.1103/physreve.68.041113)                                                     | Number variance of a window                                 | Record       |
| [White 1979](https://doi.org/10.1093/mnras/186.2.145)                                                                          | Void probability from correlation functions                 | Record       |
| [Bonnier, Boyer, Viot 1994](https://doi.org/10.1088/0305-4470/27/11/017)                                                       | Pair correlation and gaps in one dimension                  | Record       |
| [Mazzolo, Roesslinger, Gille 2003](https://doi.org/10.1063/1.1622446)                                                          | Chord lengths of non-convex bodies                          | Record       |
| [Johnson, Moore, Ylvisaker 1990](https://doi.org/10.1016/0378-3758%2890%2990122-b)                                             | Minimax and maximin distance designs                        | Record       |
| [Niederreiter 1988](https://doi.org/10.1016/0022-314x%2888%2990025-x)                                                          | Dispersion of low-discrepancy sequences                     | Record       |
| [Kritzinger 2021](https://doi.org/10.1007/s00605-021-01525-9)                                                                  | Largest empty box of digital nets                           | Record       |
| [Ebeida et al. 2012](https://doi.org/10.1111/j.1467-8659.2012.03059.x)                                                         | Maximal Poisson-disk sampling                               | Record       |
| [Hoeffding 1956](https://doi.org/10.1214/aoms/1177728178)                                                                      | Sums of unequal independent indicators                      | Record       |
| [Hoeffding 1963](https://doi.org/10.1080/01621459.1963.10500830)                                                               | Tail bounds, sampling without replacement                   | Record       |
| [Joag-Dev and Proschan 1983](https://doi.org/10.1214/aos/1176346079)                                                           | Negative association                                        | Record       |
| [Chiu, Stoyan, Kendall, Mecke 2013](https://doi.org/10.1002/9781118658222)                                                     | Dilation and the Minkowski sum                              | Record       |
| [Schneider 2013](https://doi.org/10.1017/CBO9781139003858)                                                                     | Steiner formula                                             | Record       |
| [Thompson 1990](https://doi.org/10.1080/01621459.1990.10474975)                                                                | Adaptive cluster sampling                                   | Abstract     |
| [Brown, Salehi, Moradi 2008](https://doi.org/10.1007/s10144-008-0089-1)                                                        | Edge units in adaptive designs                              | Abstract     |
| [Haupt, Castro, Nowak 2011](https://doi.org/10.1109/TIT.2011.2162269)                                                          | Gain of sequential refinement                               | Abstract     |
| [Davenport and Arias-Castro 2012](https://doi.org/10.1109/isit.2012.6283595)                                                   | Adaptive binary search                                      | Abstract     |
| [Wang, Cohen, Zhao 2021](https://doi.org/10.1109/tit.2020.3041780)                                                             | Search on a hierarchy                                       | Abstract     |
| [Meinshausen, Bickel, Rice 2009](https://doi.org/10.1214/08-AOAS180)                                                           | Coarse-to-fine search                                       | Abstract     |

Three of the record-only sources decide what may be claimed as new: Niederreiter 1988 for the net guarantee, Torquato, Lu and Rubinstein 1990 for the terminating series, and ASTM D6982-22 for the scope of the hot-spot standard.
