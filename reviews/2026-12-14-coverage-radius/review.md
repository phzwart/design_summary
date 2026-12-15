## Summary
The mock review found that the simulated Poisson-disk designs are not maximal (F1 there). The author chose to measure the coverage radius of the designs actually used, with no gap filling, and to state it. This branch adds that measurement (simulations/47) and will carry the measured radii into the paper. It also records the author's decisions on the absence limit and on the bounds that point the wrong way (mock-review F2 to F4), which are follow-up work not yet done here.

## Action items
- [ ] `jsr-paper/main.tex:99` **State the measured coverage radius in place of "no further site can be added".** The designs are not maximal; the largest empty ball exceeds r_P. (C1)
- [ ] `jsr-paper/main.tex:128` **Replace "A ball of radius r_P always holds a site of a maximal design" with the measured radius.** Not true of the designs used. (C1)
- [ ] `jsr-paper/main.tex:399` **Give the measured radius in planning step 1.** "A disc of radius r_P is always hit" does not hold for the designs used. (C1)
- [ ] `general` **Follow-up: compute n_eff for the absence limit on the existing designs.** The 3/p limit is proved only for independent sites; author asked for this to be followed up. (C2)
- [ ] `jsr-paper/main.tex:504` **Follow-up: restate the capped-detection bound with the union bound.** Author's choice; see the note on direction below. (C3)
- [ ] `jsr-paper/main.tex:339` **Follow-up: one guarantee for a staged campaign, with the error budget split over stages by the union bound.** Per-level absence statements do not hold once refinement follows hits. (C4)

## Feedback

### C1 Coverage radius
Exact method: the largest empty ball is centred on a Voronoi vertex, so its radius is the largest circumradius of a Delaunay simplex whose circumcentre lies in the periodic box; each value is checked by a nearest-site query. Values are filled in below when the run finishes.

### C2 n_eff for the absence limit (follow-up)
Plan, as agreed in the session, adapted to the quantity the paper bounds (the number n of features left after a scan without a hit):
1. Hold each design fixed (the designs of scripts 01 and 19). Place n disjoint inclusions at random positions, and also in adversarial arrangements (chains and clusters at the separation of largest joint-miss excess, 1.325 r_P for radius 0.5 r_P).
2. Count the share of placements in which no inclusion is hit: an estimate of P(no hit | n, design).
3. Effective number: n_eff = ln P̂ / ln(1 − p), with p the single-inclusion hit probability; n_eff < n means misses cluster.
4. Bootstrap over placements and over designs for a confidence band, and report n_eff (and the resulting limit, ln α / ln(1 − p) applied to n_eff) as a curve against radius.
5. In the text: the 3/p limit as proved for independent uniform sites (negative association), and the empirical limit with its band for Poisson-disk designs.

### C3, C4 Union bound (follow-up)
The author chose the union bound. Note on direction, for the author to settle before the text is written: the sentence at line 504 claims an upper bound on the chance of reaching the innermost level. The union bound gives a lower bound on the chance that every triggering level detects, P(all detect) ≥ 1 − Σ_l P(level l misses), which is the conservative statement a plan needs; the valid upper bound is the minimum over levels. For the staged campaign, the same union bound with per-stage shares α_l summing to α gives one campaign-wide statement.
