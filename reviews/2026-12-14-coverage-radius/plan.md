# Plan: answering the mock review

The finding numbers (F1 to F25) are those of `reviews/2026-12-14-mock-review/findings.json`. Each change to the paper is made on a review branch, one commit per finding, for the author to accept or reject in proef. Work runs in four phases, cheapest first. Nothing in phases 1 to 3 waits for phase 4.

## Phase 1: text fixes that need no new computation (Claude, one sitting)
- F6: `(1-q_D)^n` becomes `(1-c_D)^n`, and the second-order term is corrected.
- F16: the Conclusions say where the saving shrinks, in line with the Results (about fourfold on the microbialite).
- F24: fix "with with" and "A outer level", and set the J. Appl. Cryst. code.
- F5: state what the convex order proves (the zero-count bound and Chernoff-type tails), and present the comparison of the binomial distribution function as empirical, with the overlapping-placement runs that exceed it.
- F19: one meaning per symbol. Define P_hit and P_find in Methods, give the per-site cap its own symbol or fold it into q explicitly, rename the effective spacing, define κ at first use, and write S(k) for the point-pattern structure factor.
- F10: recast with numbers already in the results. The spot-matched 2.4 µm ladder (saving 2.1, piece recall 0.45) leads the microbialite result, and the pistachio piece recall of 0.32 goes into the abstract.
- F14: call the site law an empirical cost model, and give the per-shape rim term as the SI measures it.

## Phase 2: new computations (Claude; each one a script, a result table and a trace block)
1. F1, coverage radius. Running now (script 47). The measured radii replace "always holds a site" at main.tex:99, 128 and 399. No gap filling (author, 18:10).
2. F2, n_eff for the absence limit. Hold each design fixed and place n inclusions at random and in worst-case chains (1.325 r_P apart). Read n_eff off the joint-miss rate, bootstrap over placements and designs, and report the limit as a curve against radius. The text then gives 3/p as proved for independent sites and the measured limit for Poisson-disk designs.
3. F3 and F4, union bound (author's choice). For capped detection, P(all triggering levels detect) ≥ 1 − Σ P(level l misses). For a staged campaign, one statement with the error budget split over the stages. Check both bounds against the existing capped-detection and staged-search runs.
4. F15, standard errors clustered by design. Recompute from per-design results where they are saved, and otherwise rerun with more designs (staged search, capped detection, pistachio shifts).
5. F13, nested lattices: dropped by the author (18:27). The reason, aliasing, goes into Methods (main.tex:99) as the reason Poisson-disk designs are the reference, cited to the sampling literature on blue noise against aliasing (each citation checked before use). The single-level lattice result stays where it is (main.tex:407).
6. F9, replays with thresholds fixed in advance. Calibrate the thresholds on the coarsest level, add noise taken from a flat region of each map, and report recall together with the cost of false triggers.
7. F21, planning procedure. Per-level targets multiply to the overall target, add a dwell rule, and redo the nested worked case.
8. F7, optional: replay variance-only Gaussian-process acquisition with a fixed kernel on the microbialite map, against Poisson-disk, farthest-point and random designs at equal N.

## Phase 3: structure and length (Claude drafts, author edits in his voice)
- F17: an abstract of about 200 words built on the descriptive message, with one or two numbers, and a synopsis recast to match.
- F18: move findings out of the Introduction and Discussion. The time model goes to Methods or the SI with its own symbol for stages, and the d-dimensional rim scaling is marked as conjecture.
- F20: merge Fig. 1d into Fig. 8a and Fig. 8b into Fig. 7, renumber in order of citation, and move the listed sections to the SI. Cite SI S4 or drop it.
- F8: say in the abstract that the account covers point-by-point acquisition. Evaluate the time inequality for two or three regimes, and add a fly-scan paragraph to the Discussion.
- F23 and F25: clean the bibliography, and check each suggested reference against OpenAlex or Crossref before citing it.

## Phase 4: only the author can do these
- F11: source, beamline, instrument and acknowledgement for the microbialite and colony maps, and the colony pixel size (or drop that map).
- F12: read the flagged sources (Torquato, Lu & Rubinstein 1990; ASTM D6982; Thompson 1990; Niederreiter 1988), adjust the novelty claims, then delete the reading-status section and the `\nr` marks.
- F7: for each of the four campaigns in Noack et al. (2021), the kernel, whether the hyperparameters were refit, and the acquisition function. Note the co-authorship.
- F22: an archived DOI (Zenodo) for code and tables, and the access terms for each map.
- F9: the conformal rule. Deposit a preprint of the accountable-mapping paper, or describe the quantile thresholds as an idealisation.

## Decisions for the author (all four accepted as proposed, 18:25)
1. Capped detection: the sentence at main.tex:504 claims an upper bound. The union bound gives the conservative lower bound that a plan needs. Proposal: state the lower bound and drop the upper one.
2. Lattices: superseded (18:27). No nested-lattice runs. Poisson-disk designs are used to avoid aliasing, and the text says so up front.
3. Scope: limit the paper to step scans, or extend the cost model to fly scans. Proposal: limit it, with one Discussion paragraph on fly scans.
4. Gaussian-process paragraph: narrow it to the campaigns that qualify, or add the replay of step 8. Proposal: narrow it first.

## Order
Phase 1 and step 1 of phase 2 first, on this branch. Then steps 2 and 3 (the guarantees the referees attack hardest), then 4 to 7, then phase 3. Phase 4 runs in parallel, on the author's side.
