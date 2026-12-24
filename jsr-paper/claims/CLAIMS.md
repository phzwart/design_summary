# Claims of the paper

Written by `build_claims.py` from `claims.yaml`; do not edit. Quotes are verbatim from the LaTeX source of the paper ([`main.tex` at the quoted version](https://raw.githubusercontent.com/phzwart/design_summary/82e95a96da8e6a22047627c90823c397d4d560e1/jsr-paper/main.tex), SHA-256 `c3adf390985abfd9…`).

## Main claim

### main

The geometry of the measurement sites and of the features sought sets what a mapping or search campaign can find, what it costs and what it can rule out, and this can be computed before the first measurement.

*Known by:* proven, simulated, measured.

> **Quote**, Introduction, line 90:
>
> ```latex
> The geometry of the measured sites and of the features sought sets what a campaign finds, what it spends and what it can rule out. Each of these numbers is available before the first measurement, so that a campaign can be planned and budgeted from them.
> ```

> **Quote**, Conclusions, line 506:
>
> ```latex
> Geometry thus plays a large part in mapping and search campaigns, and its effect can be computed before a campaign starts and read from its outcome.
> ```

Backed by number checks `figure_overview`.

## Main argument

### hit

The chance that a set of sites reaches a feature follows from the site density, the minimum site distance and two numbers for the feature, its volume and its pair correlation average.

*Known by:* proven, simulated. *Supports:* main.

> **Quote**, Conclusions, line 506:
>
> ```latex
> The probability that a set of measurement sites reaches a feature can be stated before the measurement, from the site density, the minimum site distance and two numbers for the feature, its area and its pair correlation average.
> ```

> **Caveat**, Context and scope, line 499:
>
> ```latex
> The pair correlation was taken from the simulated designs, and a closed form for $G$ is available only in limiting cases.
> ```

Backed by number checks `exact_ranges`, `table_balls`, `disc_union_shapes`; references chiu2013, torquato1990, rankin1955.

### probe

A probe of finite width acts as an enlarged feature, and a graded response as a weight on it.

*Known by:* proven, simulated. *Supports:* hit.

> **Quote**, Conclusions, line 506:
>
> ```latex
> A finite probe enters as a dilation of the feature and a graded response as a weight.
> ```

> **Caveat**, Context and scope, line 498:
>
> ```latex
> The probe response was set by two stated points and tested for disc probes on disc inclusions in two dimensions.
> ```

Backed by number checks `probe_width`, `table_effective_radius`; references chiu2013, schneider2013.

### staged

For nested features, a staged search around hits keeps the detection probability of the finest level at a small share of its sites, one thirty-fourth in the synthetic case.

*Known by:* simulated. *Supports:* main.

> **Quote**, Conclusions, line 506:
>
> ```latex
> For nested features a staged search at the contact neighbours of hits on a hierarchical design kept the detection probability of the full finest level at one thirty-fourth of its sites in the synthetic case
> ```

> **Quote**, Nested features and staged search, line 269:
>
> ```latex
> Refining each shape one level finer than its index found the innermost shape in 98.3\,\% of campaigns with 191 sites, against 99.0\,\% with all 6446 sites of the finest level.
> ```

> **Caveat**, Context and scope, line 500:
>
> ```latex
> The staged search on synthetic inclusions was run for one family of hierarchies in the plane and for nested balls in two to six dimensions, with one domain size and one inclusion per domain, and with every selected site measured.
> ```

Backed by number checks `table_staged`, `staged_setup`.

### cost

The cost of a staged search follows from the area ratios of the nested levels and a band of rim sites along each boundary.

*Known by:* simulated. *Supports:* main.

> **Quote**, Conclusions, line 506:
>
> ```latex
> its cost follows from the area ratios of the nesting and from a band of rim sites around each shape
> ```

> **Quote**, Nested features and staged search, line 319:
>
> ```latex
> the measured number of sites lay within 0.05 of the law in relative terms, with one rim constant, 0.80, fitted to all eight combinations together
> ```

> **Caveat**, Conclusions, line 506:
>
> ```latex
> On measured maps, these laws predicted the cost only in terms of area, as the band form overpredicted the rim by 1.30 and 1.18
> ```

Backed by number checks `ratio_law`, `rim_sine`, `rim_band`.

### absence

A scan without a hit bounds the number of features that can remain, at three divided by the hit probability for 95 % confidence.

*Known by:* proven, simulated. *Supports:* main.

> **Quote**, Conclusions, line 506:
>
> ```latex
> A scan without a hit bounds the number of features that remain, at three divided by the hit probability for 95\,\% confidence.
> ```

> **Caveat**, A scan without a hit, line 375:
>
> ```latex
> For features that may cluster, which a Poisson-disk design misses together more often, the limit is read from the chance of no hit measured on the design
> ```

Backed by number checks `null_scan_by_number`, `null_scan_independent`, `null_scan_exclusion`, `absence_neff`; references hanley1983, joagdev1983.

### plan

Feature sizes and a target probability can be turned into a design, a number of sites and a budget.

*Known by:* simulated. *Supports:* main.

> **Quote**, A planning procedure, line 450:
>
> ```latex
> They combine into a procedure whose inputs are the sizes of the features sought, nested or single, the probability with which each is to be found, the probe radius, and the expected number of pieces and kind of boundary at each level; its output is a design and its budget.
> ```

> **Caveat**, Context and scope, line 496:
>
> ```latex
> The minimum distance of a design and the ladder of a staged search are set for a feature scale known in advance, from earlier measurements, a survey scan or knowledge of the sample.
> ```

Backed by number checks `recipe`, `worked_case`, `worked_two_level`.

## Evidence

### maps

Replayed on three measured infrared maps, the staged search measured a quarter of the sites or fewer and reached nearly all sites of the innermost level on the two maps where this was scored.

*Known by:* measured, simulated. *Supports:* staged.

> **Quote**, A measured map, line 382:
>
> ```latex
> it measured a quarter of the sites of its finest level and reached 0.99 of the sites that lie in level 3 and 0.78 of its five pieces, the pieces missed being a few pixels across
> ```

> **Caveat**, A measured map, line 380:
>
> ```latex
> The replays therefore test the geometry of the search with detection at a site taken as certain, and the area ratios of the levels follow from the chosen quantiles.
> ```

Backed by number checks `ir_replay`, `ir_variants`, `ir_colony`, `ir_pistachio`; references richardson2026.

### mirror

In a simulated mirror alignment with six actuators, the predicted hit rates agree with the simulated ones within 0.008 as a mean over 135 mirror pairs.

*Known by:* simulated. *Supports:* hit.

> **Quote**, A case in six dimensions, line 428:
>
> ```latex
> The matched binomial, given the volume and $G$ of each region, returned the simulated hit rate within 0.008 as a mean over the 135 pairs at every level and number of sites
> ```

> **Caveat**, A case in six dimensions, line 420:
>
> ```latex
> Three families of 45 simulated pairs give the spread of their sizes: polishing error, mount and heat load from a beam model, and the sum of both with metrology error
> ```

Backed by number checks `mirror_case`; references nazaretski2022.

### mirror-staged

In the simulated mirror alignment, a staged search in six dimensions hits the region of high flux as often as a single Sobol design of six times as many sites.

*Known by:* simulated. *Supports:* staged.

> **Quote**, A case in six dimensions, line 432:
>
> ```latex
> It hit the region of level 0.9 in 0.86 of the scans with 1279 sites on average, against 0.88 for all 8192 sites, and a single Sobol design needs six times as many sites for the same rate.
> ```

> **Caveat**, A case in six dimensions, line 432:
>
> ```latex
> The largest flux, which defines the levels, was taken as known; a campaign has to estimate it, from a model of the mirrors or from the scan itself
> ```

Backed by number checks `mirror_staged`.

## Side arguments

### prior

Until its first hit no strategy reaches a feature more often than the share of the domain its sites cover, so a saving below that limit rests on a prior about the sample.

*Known by:* proven. *Supports:* main.

> **Quote**, Reaching a feature, line 256:
>
> ```latex
> Until the first hit every measurement returns nothing, so that a strategy which reacts to its measurements follows one fixed sequence of sites up to that point, and the covered share of the domain cannot exceed $\min(1, N|S|/V)$.
> ```

> **Quote**, What geometry guarantees and what a model adds, line 470:
>
> ```latex
> Every saving below the coverage limit is thus paid for by a prior, as a consequence of the bound for free placement.
> ```

> **Caveat**, Context and scope, line 501:
>
> ```latex
> The bound for free placement was tested on fixed sequences of sites; a sampler steered by measured values was not simulated
> ```

Backed by number checks `free_sampler_exact`, `free_sampler_bound`; references koopman1956, stone1975.

### variance

Steering by the posterior variance of a Gaussian process with a fixed kernel amounts to a design fixed in advance, with sites spread nearly as in a hard-core pattern.

*Known by:* simulated, cited. *Supports:* main, prior. *Reads in a new light:* noack2021.

> **Quote**, What geometry guarantees and what a model adds, line 472:
>
> ```latex
> A campaign steered by posterior variance under a fixed kernel is a design fixed in advance
> ```

> **Quote**, Sites chosen by posterior variance, line 439:
>
> ```latex
> Acquisition by variance alone thus places sites close to a hard-core pattern
> ```

> **Caveat**, What geometry guarantees and what a model adds, line 474:
>
> ```latex
> These results hold for a fixed kernel, with the length scale taken as known.
> ```

Backed by number checks `gp_maxvar`, `gp_2d`, `gp_noise`; references rasmussen2006, santin2017, wenzel2021, johnson1990.

### detection

A staged search pays only where the levels that trigger refinement detect almost surely.

*Known by:* simulated. *Limits:* staged.

> **Quote**, Nested features and staged search, line 314:
>
> ```latex
> A staged search therefore pays only where the triggering levels detect almost surely, and the dwell at those levels has to be set for that.
> ```

Backed by number checks `capped_detection`.

### outer-level

The saving of a staged search shrinks when the outer level covers much of the field.

*Known by:* measured, simulated. *Limits:* staged.

> **Quote**, Conclusions, line 506:
>
> ```latex
> a level that covers much of the field reduced the saving to about fourfold
> ```

> **Quote**, A measured map, line 384:
>
> ```latex
> Level 1 covers 0.60 of the map and the area ratios are small, 1.7 to 3.3, so that the area terms alone allow a saving of 7.0; the rim, 0.44 of the sites measured, halves it again
> ```

Backed by number checks `ir_replay`.

### searching

A search that ends with a hill climb follows the same geometry as a map, with the region of attraction of the maximum as the feature; its share of the domain sets the number of starts.

*Known by:* proven, simulated. *Supports:* main.

> **Quote**, From mapping to searching, line 479:
>
> ```latex
> In a search that ends with a hill climb the feature is the region of attraction of the maximum, and a site has to land on its slopes.
> ```

> **Quote**, A case in six dimensions, line 434:
>
> ```latex
> Among the first eight points of a set at least one reached the top in 0.97 of the sets, against 0.93 predicted for independent points of the same share.
> ```

> **Caveat**, From mapping to searching, line 481:
>
> ```latex
> These climbs followed a response free of noise; with counting noise the slopes that can be followed shrink, and $b$ with them.
> ```

Backed by number checks `mirror_climbs`, `six_starts`.

### dimension

The volume ratios of the nested shapes set the ideal saving of a staged search, and the rim takes a share of it that grows with the dimension of the domain.

*Known by:* simulated. *Limits:* staged.

> **Quote**, Nested features and staged search, line 332:
>
> ```latex
> The volume ratios thus set the ideal saving, and the rim takes a share that grows with $d$, one form of the curse of dimensionality \cite{bellman1957}.
> ```

> **Quote**, Nested features and staged search, line 332:
>
> ```latex
> This overlap volume predicts the number of sites within 4\,\% in every dimension, with no fitted constant
> ```

> **Caveat**, Context and scope, line 500:
>
> ```latex
> The staged search on synthetic inclusions was run for one family of hierarchies in the plane and for nested balls in two to six dimensions, with one domain size and one inclusion per domain, and with every selected site measured.
> ```

Backed by number checks `staged_dimension`.

## Side observations

### lattice

For a single level, a randomly offset lattice needs fewer sites than a Poisson-disk design.

*Known by:* proven, simulated. *Limits:* plan.

> **Quote**, A planning procedure, line 459:
>
> ```latex
> for a single level a randomly offset lattice is the more economical design
> ```

> **Caveat**, A planning procedure, line 459:
>
> ```latex
> The Poisson-disk design earns its place where levels nest at a ratio of the campaign's choosing, where a periodic structure of the sample could alias with a lattice, and where the randomisation behind the limit after a scan without a hit is to come from the design.
> ```

Backed by number checks `worked_lattice`.

### streak

A thin bent streak needs about twice the area of a disc to be found with probability 0.9.

*Known by:* simulated. *Supports:* hit.

> **Quote**, Reaching a feature, line 217:
>
> ```latex
> a disc is found with probability 0.9 once its area reaches 1.6\,$\rP^2$, a thin tube bent at random only at 3.1\,$\rP^2$
> ```

Backed by number checks `size_shape`.

### ratio-four

The cheapest step between levels is an area ratio near 4, a halving of the minimum distance.

*Known by:* proven, simulated. *Supports:* plan.

> **Quote**, Nested features and staged search, line 319:
>
> ```latex
> the cost per unit of logarithmic ratio is lowest near an area ratio of 4 per stage, a halving of the minimum distance
> ```

Backed by number checks `optimal_ratio`.

### ragged

A ragged boundary costs fewer rim sites than its length suggests.

*Known by:* simulated, measured. *Limits:* cost.

> **Quote**, The rim, line 350:
>
> ```latex
> A boundary that turns or is ragged within a few minimum distances bounds less band than its length implies, and both forms then overstate the rim
> ```

Backed by number checks `rim_band`.

### crowding

Small pieces with neighbours are found more often than isolated pieces of the same area.

*Known by:* measured, simulated. *Supports:* staged.

> **Quote**, A measured map, line 386:
>
> ```latex
> Smaller pieces were found more often than an isolated piece of the same area, since the search refines around every piece it finds
> ```

Backed by number checks `pist_pieces`.

### volume

For the elongated regions of the six-dimensional case the volume sets the hit rate, and the arrangement of the sites adds little.

*Known by:* simulated. *Supports:* hit.

> **Quote**, A case in six dimensions, line 428:
>
> ```latex
> For regions this elongated $G$ lies near one, so that the volume sets the hit rate and the arrangement of the sites adds little
> ```

Backed by number checks `mirror_case`.

### pieces

A hit on a region does not show that all its pieces were found.

*Known by:* simulated. *Limits:* plan.

> **Quote**, A case in six dimensions, line 430:
>
> ```latex
> On these, 8050 sites hit the region in 0.88 of the scans and both of its two largest pieces in 0.65
> ```

Backed by number checks `mirror_case`.

### merge-tree

The merge tree of the response fixes how pieces nest over the levels, and with it which pieces a staged search can reach from a hit further out.

*Known by:* cited. *Supports:* pieces.

> **Quote**, A case in six dimensions, line 430:
>
> ```latex
> The way such pieces nest and join as the level is lowered is known as the merge tree of the response
> ```

> **Quote**, A case in six dimensions, line 430:
>
> ```latex
> it fixes which pieces a staged search can reach from a hit at an outer level, and above the second-highest peak a single piece remains, with a single maximum
> ```

Backed by references carr2003.

## Papers on which a claim is built

| Paper | Claim | What it has to say | Passage |
|---|---|---|---|
| santin2017 | variance | Greedy selection at the largest posterior variance (the power function) spreads the sites evenly. | "the points selected by the algorithm are asymptotically uniformly distributed" ([source](https://arxiv.org/pdf/1612.02672v1)) |
| wenzel2021 | variance | The same for a wider class of greedy selection rules. | "combining the first two results we prove that the selected points are asymptotically uniform" ([source](https://arxiv.org/pdf/1911.04352v1)) |
| nazaretski2022 | mirror | The design parameters of the mirror pair that the simulation uses. | "The key instrument parameters for the developed nano-KB system are summarized in Table 1" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC9455213/)) |
| richardson2026 | maps | The infrared map of a control section of pistachio stem. | "Two sections, one control and one from the salinity treated sample" ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC13662981/)) |
| chiu2013 | hit, probe | The hit probability of a set as the capacity functional, its expansion in factorial moments, and the dilation by a footprint. | open |
| torquato1990 | hit | The pair moment as an integral of the pair correlation over a region. | open |
| rankin1955 | hit | The bound on the number of points at a mutual distance that a ball can hold. | open |
| schneider2013 | probe | The Steiner formula for the volume of a dilated convex body. | open |
| hanley1983 | absence | The rule of three for a zero count. | open |
| joagdev1983 | absence | Counts of independent sites in disjoint sets are negatively associated, so that joint misses are at most the product. | open |
| koopman1956 | prior | The detection bound of a search before its first detection. | open |
| stone1975 | prior | The same bound, in the general theory of search. | open |
| rasmussen2006 | variance | The posterior variance depends on the measured positions and not on the measured values. | open |
| johnson1990 | variance | The link between kernel-optimal and maximin designs. | open |
| noack2021 | variance (reframed) | The result that the claim reads as geometry. Self-avoidance under variance steering is older and rests on santin2017, wenzel2021 and johnson1990. Result: On the infrared map used here, sites chosen by posterior variance gave a lower reconstruction error than random or grid sampling, which the review puts down to the clusters that random points form. | to confirm: "the latter tends to form measurement-point clusters, whereas GP sampling is inherently self-avoiding" ([source](https://escholarship.org/content/qt4z5380qs/qt4z5380qs.pdf)) |
| carr2003 | merge-tree | The tree of nested components over the levels of a function (join tree, merge tree). | open |
