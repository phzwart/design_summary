# Citations of the paper

Written by `build_citations.py`; do not edit. One row per cited work, then every citing sentence ([`main.tex` at the quoted version](https://raw.githubusercontent.com/phzwart/design_summary/0768b520db6df97316fde435806547610a9c2825/jsr-paper/main.tex)).

57 works: 20 quoted, 4 with a passage to confirm, 33 open.

## Quoted

| Work | What it has to say | Passage | Lines |
|---|---|---|---|
| agustsson2024 | Photoemission mapped over a sample, with sites chosen by a model. | "we implement a protocol to autonomously search both k- and real space" ([source](https://arxiv.org/pdf/2403.13815v1)) | 78, 80 |
| davenport2012 | A tree search for a sparse signal. | "a recursive bisection method which we dub the compressive binary search" ([source](https://arxiv.org/pdf/1202.0937)) | 419 |
| gjorup2026 | A coarse overview, then a fine raster in the region found; time saved follows the area left out. | "reduction in required measurement time was nearly proportional to the reduction in scanned area" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC13636037/)) Not reached: The overview raster and its segmentation, which the paper describes in its introduction. | 80, 419 |
| haupt2011 | Refinement in stages finds weaker sparse signals than a fixed design. | "can detect and localize far weaker signals than possible from non-adaptive measurements" ([source](https://arxiv.org/pdf/1001.5311)) | 84 |
| holman2020 | Autonomous choice of sites in infrared spectromicroscopy. | "this grid-less adaptive sampling approach outperformed standard uniform grid sampling" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC7676237/)) | 78, 80 |
| kailkhura2018 | Poisson-disk patterns as space-filling designs. | "no two samples are closer than a given minimum distance" ([source](https://arxiv.org/pdf/1712.06028)) | 84 |
| kandel2023 | Choice of the next site in scanning microscopy. | "computes the candidate points to be measured next" ([source](https://arxiv.org/pdf/2301.05286v1)) | 80 |
| koepp2025 | A tool that chooses where to measure next at synchrotrons. | "enabling efficient decision-making and adaptive data acquisition" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC13614438/)) | 80 |
| kusne2020 | A space of compositions divided into regions of one phase. | "Structural phase maps, which describe the dependence of materials structure on composition" ([source](https://arxiv.org/pdf/2006.06141v2)) | 78 |
| lin2024 | Steering of the scan in X-ray ptychography. | "offers automated guidance for the scan trajectory along an object’s boundary" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10833418/)) | 78, 80 |
| lisi2021 | An area of uniform twist angle inside a device. | "large areas with homogeneous twist angle that support a flat band" ([source](https://arxiv.org/pdf/2002.02289v1)) | 78 |
| meinshausen2009 | A search over a hierarchy of resolutions. | "a hierarchical search is to start at a coarse resolution level" ([source](https://arxiv.org/pdf/0712.1663v4)) | 419 |
| nazaretski2022 | The design parameters of the mirror pair that the simulation uses. | "The key instrument parameters for the developed nano-KB system are summarized in Table 1" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC9455213/)) | 365 |
| richardson2026 | The infrared map of a control section of pistachio stem. | "Two sections, one control and one from the salinity treated sample" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC13662981/)) | 331, 358 |
| santin2017 | Greedy selection at the largest posterior variance (the power function) spreads the sites evenly. | "the points selected by the algorithm are asymptotically uniformly distributed" ([source](https://arxiv.org/pdf/1612.02672v1)) | 80 |
| schloz2023 | Choice of the next scan position in ptychography. | "The scan positions are predicted sequentially during the experiment" ([source](https://arxiv.org/pdf/2203.15413v1)) | 80 |
| torquato2006 | Voids of hard-core patterns; the jamming limit of random sequential addition. | "the space exterior to the union of the exclusion spheres of radius D" ([source](https://arxiv.org/pdf/cond-mat/0608402)) Not reached: The jamming (saturation) limit, which the paper reports for one to six dimensions. | 84, 173 |
| valdespino2018 | Calcite at lipid- and protein-rich sites inside a carbohydrate layer; source of the microbialite map. | "spatially converges with sites rich in lipids and protein amides II" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC5891642/)) Not reached: The use as source of the map: the author confirms the study, and the published map has another size and step. | 78, 327 |
| wang2021 | A tree search for rare events. | "information-directed random walk (IRW) on the tree-structured observation hierarchy" ([source](https://arxiv.org/pdf/1612.09067)) | 419 |
| wenzel2021 | The same for a wider class of greedy selection rules. | "combining the first two results we prove that the selected points are asymptotically uniform" ([source](https://arxiv.org/pdf/1911.04352v1)) | 80 |

## To confirm

| Work | What it has to say | Passage | Lines |
|---|---|---|---|
| demarchi2005 | Greedy selection at the largest posterior variance spreads the sites evenly. | "produces well-distributed point sets" ([source](https://num.math.uni-goettingen.de/schaback/research/papers/ODIPLfRBFI.pdf)) | 80 |
| noack2021 | The result that the claim reads as geometry. Self-avoidance under variance steering is older and rests on santin2017, wenzel2021 and johnson1990. | "the latter tends to form measurement-point clusters, whereas GP sampling is inherently self-avoiding" ([source](https://escholarship.org/content/qt4z5380qs/qt4z5380qs.pdf)) | 80, 415 |
| rasmussen2006 | The posterior variance depends on the measured positions and not on the measured values. | "does not depend on the observed targets, but only on the inputs" ([source](https://research.cs.wisc.edu/areas/ai/airg/gpchap2.pdf)) | 382 |
| sacks1989 | A covariance fixed in advance as the assumption about the response. | "the correlation R(w, x) has to be specified" ([source](https://www.academia.edu/1102035/Design_and_analysis_of_computer_experiments)) | 413 |

## Open

| Work | What it has to say | Passage | Lines |
|---|---|---|---|
| astm2022 | The same, as a standard practice. |  | 84 |
| barbour1992 | Binomial approximation with two matched moments. |  | 155, 454 |
| bellman1957 | The curse of dimensionality. |  | 293 |
| brown2008 | The name and role of edge units. |  | 419 |
| carr2003 | The tree of nested components over the levels of a function (join tree, merge tree). |  | 375 |
| chiu2013 | The hit probability of a set as the capacity functional, its expansion in factorial moments, and the dilation by a footprint. |  | 84, 155, 157, 163, 182, 444, 449 |
| cook1986 | The spectrum of a Poisson-disk pattern, and aliasing turned into noise. |  | 151, 151 |
| davidson1995 | The same, for grids. |  | 84 |
| dippe1985 | Aliasing turned into broadband noise by irregular sampling. |  | 151 |
| donoho2006 | Sparsity as the assumption of compressed sensing. |  | 413 |
| drew1979 | The probability that a regular grid hits an elliptical target. |  | 84 |
| ebeida2012 | A Poisson-disk pattern whose gaps are all filled. |  | 84, 151 |
| ehm1991 | The binomial approximation with an error bound. |  | 155, 454 |
| hall1988 | The same, for coverage processes. |  | 84 |
| hanley1983 | The rule of three for a zero count. |  | 316 |
| joagdev1983 | Counts of independent sites in disjoint sets are negatively associated, so that joint misses are at most the product. |  | 316, 472 |
| johnson1990 | The link between kernel-optimal and maximin designs. |  | 382 |
| koopman1956 | The detection bound of a search before its first detection. |  | 84, 230 |
| matheron1975 | The hit probability of a set as the capacity functional. |  | 84 |
| rankin1955 | The bound on the number of points at a mutual distance that a ball can hold. |  | 155, 459 |
| renyi1958 | The jamming limit of random sequential addition. |  | 173 |
| rinnooykan1987 | The region of attraction of a maximum. |  | 425 |
| schneider2013 | The Steiner formula for the volume of a dilated convex body. |  | 84, 163 |
| sego2007 | The same, with missed detections. |  | 84 |
| shannon1949 | Band limitation in the sampling theorem. |  | 413 |
| sobol1967 | The Sobol sequence. |  | 291 |
| soon1996 | The same for dependent indicators, with matched mean and variance. |  | 155, 454 |
| stone1975 | The same bound, in the general theory of search. |  | 84, 230 |
| thibault2009 | The artefact of a regular grid in ptychography, and non-periodic positions as the remedy. |  | 151 |
| thompson1990 | A sample that grows by the neighbours of units that meet a condition. |  | 84 |
| torquato1990 | The pair moment as an integral of the pair correlation over a region. |  | 84, 157, 449 |
| torquato2002 | The voids of hard-core point patterns. |  | 84 |
| zwart2026accountable | A conformal rule that fixes thresholds before the map exists. Own paper, in preparation; quote it once a preprint exists. |  | 325 |

## Citing sentences

Line 78: holman2020 (quoted), agustsson2024 (quoted), lin2024 (quoted)

```latex
Example applications include recording an infrared spectrum in synchrotron infrared spectromicroscopy \cite{holman2020}, capturing an energy and momentum distribution in spatially resolved angle-resolved photoemission \cite{agustsson2024}, and obtaining a diffraction pattern in scanning X-ray diffraction and ptychography \cite{lin2024}.
```

Line 78: valdespino2018 (quoted), lisi2021 (quoted)

```latex
In a microbialite, infrared spectromicroscopy finds calcite at lipid- and protein-rich sites inside a carbohydrate layer \cite{valdespino2018}; in photoemission, an area of uniform twist angle lies inside a twisted bilayer inside a stacked device \cite{lisi2021}.
```

Line 78: kusne2020 (quoted)

```latex
The same task arises in a space of compositions or process conditions, where a scattering pattern is recorded for each mixture and the region of one phase takes the place of a spatial feature \cite{kusne2020}.
```

Line 80: holman2020 (quoted), agustsson2024 (quoted), noack2021 (to confirm), koepp2025 (quoted), lin2024 (quoted), schloz2023 (quoted), kandel2023 (quoted), gjorup2026 (quoted)

```latex
Tools that choose where to measure next are spreading through synchrotron science \cite{holman2020,agustsson2024,noack2021,koepp2025,lin2024,schloz2023,kandel2023}, and coarse-to-fine rastering is in routine use: an overview raster is segmented and a fine raster is run inside the region found \cite{gjorup2026}.
```

Line 80: demarchi2005 (to confirm), santin2017 (quoted), wenzel2021 (quoted)

```latex
With little known about the sample, the predicted uncertainty is largest in the widest gaps, and greedy selection by posterior variance spreads the sites quasi-uniformly \cite{demarchi2005,santin2017,wenzel2021}.
```

Line 84: drew1979 (open), davidson1995 (open), sego2007 (open), astm2022 (open), koopman1956 (open), stone1975 (open)

```latex
Environmental and geological sampling give the probability that a regular grid hits a circular or elliptical target \cite{drew1979,davidson1995,sego2007,astm2022}, and search theory treats detection under repeated looks \cite{koopman1956,stone1975}.
```

Line 84: matheron1975 (open), hall1988 (open), chiu2013 (open), schneider2013 (open)

```latex
Stochastic geometry gives the hit probability of a set as the capacity functional of a point pattern \cite{matheron1975,hall1988,chiu2013}, and integral geometry the volume of a set dilated by a probe \cite{schneider2013}.
```

Line 84: torquato1990 (open), torquato2002 (open), torquato2006 (quoted), ebeida2012 (open), kailkhura2018 (quoted)

```latex
Statistical physics describes the voids of hard-core point patterns \cite{torquato1990,torquato2002,torquato2006}, and design studies use Poisson-disk patterns as space-filling designs \cite{ebeida2012,kailkhura2018}.
```

Line 84: thompson1990 (open), haupt2011 (quoted)

```latex
Adaptive cluster sampling grows a sample by adding the neighbours of any unit that meets a condition \cite{thompson1990}, and sequential refinement chooses sites in stages to outperform non-adaptive designs for sparse signals \cite{haupt2011}.
```

Line 151: ebeida2012 (open)

```latex
The reference design is a Poisson-disk pattern: no two sites are closer than $\rP$, and gaps that could take a further site are filled \cite{ebeida2012}.
```

Line 151: cook1986 (open)

```latex
Such a pattern is blue noise: a point pattern whose power spectrum is flat except near the origin, where it vanishes, so the normalised variance of the Fourier components of the site density lies below one \cite{cook1986}.
```

Line 151: dippe1985 (open), cook1986 (open), thibault2009 (open)

```latex
A regular raster aliases periodic structure of the sample onto its grid, and sampling with such a spectrum turns that aliasing into broadband noise \cite{dippe1985,cook1986}; in ptychography the same artefact of a regular grid led to non-periodic scan positions \cite{thibault2009}.
```

Line 155: chiu2013 (open)

```latex
The find probability is the complement of the probability generating function of $K$ at $1-q$, and expands in the factorial moments of $K$ \cite{chiu2013} (Appendix~\ref{app:formulas}).
```

Line 155: rankin1955 (open)

```latex
The number of sites at mutual distance $\rP$ or more that a ball can hold follows from an inequality on the moment of inertia of the sites \cite{rankin1955} (Appendix~\ref{app:formulas}).
```

Line 155: ehm1991 (open), soon1996 (open), barbour1992 (open)

```latex
The approximation of a count by a binomial of matched mean and variance is classical, with error bounds for an integer number of trials \cite{ehm1991,soon1996,barbour1992}; here the number of trials is not an integer, and the form serves as an interpolation guided by those results.
```

Line 157: torquato1990 (open), chiu2013 (open)

```latex
The pair moment is the integral of the pair correlation $g$ of the design against the set covariogram of the inclusion \cite{torquato1990,chiu2013}.
```

Line 163: chiu2013 (open)

```latex
The probe overlaps the inclusion exactly when the site lies in the dilation of $S$ by the reflected footprint, the Minkowski sum $S \oplus (-B)$ \cite{chiu2013}.
```

Line 163: schneider2013 (open)

```latex
Detection by any overlap is therefore the point-probe problem on the dilated inclusion, whose volume for convex sets follows from the Steiner formula \cite{schneider2013}.
```

Line 173: renyi1958 (open), torquato2006 (quoted)

```latex
Poisson-disk patterns were generated by dart throwing in batches followed by filling of every gap that remained on a grid of spacing $\rP/16$ ($\rP/12$ in three dimensions), which brings a pattern close to the jamming limit of random sequential addition \cite{renyi1958,torquato2006}.
```

Line 182: chiu2013 (open)

```latex
Figure~\ref{fig:curves} shows the hit probability of a ball against its radius, the spherical contact distribution of the design \cite{chiu2013}, for Poisson-disk designs.
```

Line 230: koopman1956 (open), stone1975 (open)

```latex
A sampler that is free to place its sites at any distance needs a limit as well, and the product of the number of measurements and the volume share of the feature supplies it, the classical bound of a search before its first detection \cite{koopman1956,stone1975}.
```

Line 291: sobol1967 (open)

```latex
Three nested balls, each one eighth of the volume of the ball before it, were searched in two to six dimensions on nested levels of 128, 1024 and 8192 sites of a Sobol sequence \cite{sobol1967}.
```

Line 293: bellman1957 (open)

```latex
The volume ratios thus set the ideal saving, and the rim takes a share that grows with $d$, one form of the curse of dimensionality \cite{bellman1957}.
```

Line 316: joagdev1983 (open)

```latex
With $p$ the find probability of a single feature, the chance that none of $n$ features is found is at most $(1-p)^n$ for sites drawn independently and uniformly and for features whose dilations by the probe footprint are disjoint, since the counts in disjoint sets are then negatively associated \cite{joagdev1983} (Appendix~\ref{app:formulas}).
```

Line 316: hanley1983 (open)

```latex
The largest number that remains is $\ln\alpha/\ln(1-p)$, at most $3/p$ at 95\,\% confidence, the rule of three for a zero count \cite{hanley1983}, an upper confidence limit obtained by inverting a test.
```

Line 325: zwart2026accountable (open)

```latex
A campaign has to fix such thresholds before the map exists, for instance by a conformal rule \cite{zwart2026accountable}.
```

Line 327: valdespino2018 (quoted)

```latex
An infrared absorbance map of a microbialite sample from the study of \citeasnoun{valdespino2018}, 29 by 42 pixels of 1~\textmu m, was divided into three nested levels by thresholds on two bands.
```

Line 331: richardson2026 (quoted)

```latex
A cross-section of pistachio stem \cite{richardson2026}, 274 by 276 pixels of 10~\textmu m, carries the aromatic ring band of lignin near 1510~cm$^{-1}$ along its rim, in compact patches and in streaks along cell walls.
```

Line 358: richardson2026 (quoted)

```latex
Dots: the sites measured by the staged search, shaded and sized by stage: the coarse stage over the whole map (large, dark), then the refinement around level 1, level 2 and level 3 (smaller, lighter): microbialite and colonies, one of 200 designs; pistachio stem \cite{richardson2026}, one of 50 shifted designs.
```

Line 365: nazaretski2022 (quoted)

```latex
The geometry follows the published design of a nanofocusing pair \cite{nazaretski2022}, to which benders are added.
```

Line 375: carr2003 (open)

```latex
The way such pieces nest and join as the level is lowered is known as the merge tree of the response \cite{carr2003}; it fixes which pieces a staged search can reach from a hit at an outer level.
```

Line 382: rasmussen2006 (to confirm)

```latex
Steering by a Gaussian process with a fixed kernel places sites by geometry before the model has resolved the sample, since the posterior variance then depends on the measured positions alone \cite{rasmussen2006}.
```

Line 382: johnson1990 (open)

```latex
Acquisition by variance alone thus places sites close to a hard-core pattern, as the link between kernel-optimal and maximin designs leads one to expect \cite{johnson1990}, until the spacing reaches a fraction of the length scale that the noise term fixes (supporting information, Section S12)\chk{gp_noise}.
```

Line 413: shannon1949 (open), donoho2006 (open), sacks1989 (to confirm)

```latex
The measured quantity supplies such information where it varies smoothly, as on the response surface of an optimisation; elsewhere an assumption about the sample supplies it: band limitation in the sampling theorem \cite{shannon1949}, sparsity in compressed sensing \cite{donoho2006}, a covariance kernel in Gaussian-process acquisition \cite{sacks1989}.
```

Line 415: noack2021 (to confirm)

```latex
The early stage of the Gaussian-process campaigns at synchrotron and neutron sources reviewed by \citeasnoun{noack2021} shows the geometry of Section~\ref{sec:gp}: points spread over empty space and then fill the gaps, and the advantage over random sampling on the microbialite map used here was attributed to the clusters that random points form (Section~\ref{sec:inside}).
```

Line 419: gjorup2026 (quoted), brown2008 (open)

```latex
In its two-level form the time saved follows the area left out \cite{gjorup2026}, which is the area term of the site law, and the sites spent on the rim of a cluster are known as edge units in adaptive cluster sampling \cite{brown2008}.
```

Line 419: davenport2012 (quoted), wang2021 (quoted), meinshausen2009 (quoted)

```latex
Tree searches over a hierarchy are analysed for rare events and for sparse signals in noise \cite{davenport2012,wang2021,meinshausen2009}, with population estimates and noise limits as their aim.
```

Line 425: rinnooykan1987 (open)

```latex
The same geometry applies to a search for the best setting, where the feature to hit is the region of attraction of a maximum, the set of settings from which a hill climb ends there \cite{rinnooykan1987}, and a family of simulated landscapes gives the number of sites that places one in each region (supporting information, Section S14).
```

Line 444: chiu2013 (open)

```latex
\paragraph{Find probability.} The find probability expands in the factorial moments $b_j = E\binom{K}{j}$ of the count \cite{chiu2013}:
```

Line 449: torquato1990 (open), chiu2013 (open)

```latex
\paragraph{Moments.} The mean and the pair moment for an inclusion $S$ with set covariogram $\gamma_S$ and pair correlation $g$ of the design \cite{torquato1990,chiu2013}:
```

Line 454: ehm1991 (open), soon1996 (open), barbour1992 (open)

```latex
\paragraph{Matched binomial.} The form follows the classical two-moment approximation \cite{ehm1991,soon1996,barbour1992}, tested in the supporting information, Section S8.
```

Line 459: rankin1955 (open)

```latex
\paragraph{Sites in a ball.} The number of sites of a hard-core design that a ball can hold \cite{rankin1955}: a ball with $r < \rP\sqrt{(h-1)/(2h)}$ holds at most $h-1$ sites, in any dimension.
```

Line 472: joagdev1983 (open)

```latex
For independent uniform sites the counts in disjoint sets are negatively associated \cite{joagdev1983}, which gives
```
