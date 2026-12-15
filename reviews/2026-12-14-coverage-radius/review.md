## Summary
This branch answers the mock review (review/2026-12-14-mock-review) on top of the preflight fixes, following the plan in `plan.md` and the author's decisions in the session. Twenty-four commits change the paper, one finding per commit, seven of them agreed in the session and seventeen proposed only. Two new studies back them: the exact coverage radius of every design family used (script 47) and the effective number of features behind the limit after a scan without a hit (script 48). The paper compiles (46 pages, supplement 15) and the trace script checks 483 numbers with none failing. Open: the author's items (map credits, reading the flagged sources, the Gaussian-process campaign details, a Zenodo DOI), and three computations listed below.

## Action items
- [x] `jsr-paper/main.tex:99` **F1: Coverage radius measured exactly (script 47) and stated in Methods, Section 3.1.1 and planning step 1; no gap filling.** Commits e2939a0, d282277.
- [x] `jsr-paper/main.tex:339` **F2: n_eff measured on 20 fixed designs (script 48): 0.99-1.00 for independent discs, 0.86-0.93 for chains and patches; limit at 0.5 r_P rises from 3 to 4 for clustering features.** Commits a19c4fe.
- [x] `jsr-paper/main.tex:504` **F3: Union (Boole) lower bound replaces the product; condition stated. Numerical check against per-position K_l is open.** Commits b2817f0.
- [x] `jsr-paper/main.tex:339` **F4: One campaign statement by the union bound over stages; per-level curves only where levels are measured in full (SI S4).** Commits 27147de, 631b8f7.
- [x] `jsr-paper/main.tex:494` **F5: Convex order scoped; overlapping-placement tails reported (14 of 24 above, up to 3.6 SE, variance ratio 1.23).** Commits e1df0c5.
- [x] `jsr-paper/main.tex:494` **F6: (1-c_D)^n and the second-order term corrected.** Commits 6dc199e.
- [x] `jsr-paper/main.tex:417` **F7: Narrowed to acquisition by variance with a fixed kernel; co-authorship noted; neutron example and farthest-point claim dropped. Campaign-by-campaign details remain with the author.** Commits d4026cd, 4e5b4ec.
- [x] `jsr-paper/main.tex:95` **F8: Fly scans stated out of scope (author, 18:29).** Commits 63add84.
- [x] `jsr-paper/main.tex:350` **F9: Text part only: area ratios set by the quantiles. Replay with thresholds fixed in advance and with noise is open; conformal preprint is the author's call.** Commits 929ef27.
- [x] `jsr-paper/main.tex:65` **F10: Spot-matched ladder leads the microbialite result and the abstract. Pistachio piece recall stays in Table 3 and the text.** Commits 07b04e2, 4e5b4ec.
- [ ] `jsr-paper/main.tex:352` **F11: Author: map credits, beamline, colony pixel size.**
- [ ] `jsr-paper/supplement.tex:129` **F12: Author: read the flagged sources, then remove the reading-status section and the \nr marks.**
- [x] `jsr-paper/main.tex:407` **F13: No nested-lattice runs (author, 18:27); aliasing stated as the reason, with three checked citations.** Commits d579507.
- [x] `jsr-paper/main.tex:300` **F14: Site law called an empirical cost model; stage drift and the per-shape term against the band form reported.** Commits 923d588.
- [x] `jsr-paper/main.tex:232` **F15: Scope of the standard errors stated. Cluster-robust rerun is open (scripts must record the design of each campaign).** Commits e641472.
- [x] `jsr-paper/main.tex:445` **F16: Conclusions aligned.** Commits 6fb93c4.
- [x] `jsr-paper/main.tex:65` **F17: Abstract about 215 words, one number; synopsis recast.** Commits 4e5b4ec.
- [x] `jsr-paper/main.tex:424` **F18: Stage symbol n_s, Introduction forward pointer, d-dimensional extension marked as conjecture.** Commits c6c0828.
- [x] `jsr-paper/main.tex:277` **F19: P_hit defined, S(k), cap tied to q. r_eff kept because Fig. 3c uses it.** Commits 45455a4.
- [ ] `jsr-paper/main.tex:87` **F20: SI S4 now cited. Merging Fig. 1d with Fig. 8a and Fig. 7 with Fig. 8b needs the figures redrawn: open.** Commits 631b8f7.
- [x] `jsr-paper/main.tex:409` **F21: Per-level targets compose; nested worked case redone at 0.8 r_P (0.93 overall).** Commits 938265e.
- [ ] `jsr-paper/main.tex:523` **F22: Author: Zenodo DOI and access terms for the maps.**
- [x] `jsr-paper/references.bib:142` **F23: Flagged entries fixed; uncited entries left (bibtex does not print them).** Commits a05f86d.
- [x] `jsr-paper/main.tex:65` **F24: Typos and journal code fixed.** Commits 4140071, bcd0ebf, 1812e07.
- [ ] `jsr-paper/main.tex:79` **F25: Drew (1979) and Davidson (1995) cited. Other suggested imaging references to be read by the author before citing.** Commits 9ba8395.
- [ ] `general` **Open computation: replay the maps with thresholds fixed from the coarse level and with noise added.** F9; the text now states the idealisation.
- [ ] `general` **Open computation: cluster-robust errors by design.** F15; scripts 12, 31 and 34 must record the design of each campaign.
- [ ] `general` **Open computation: check the union bound for capped detection per position.** F3; script 31 must write K_l per position.
- [ ] `general` **Open: merge duplicated figure panels (Fig. 1d with 8a, Fig. 7 with 8b).** F20; needs the figures redrawn.
- [ ] `jsr-paper/main.pdf` **Rebuild and commit the PDF after merging.** The committed one predates the build fix.

## Feedback

### Coverage radius (F1)
Exact largest empty ball from Delaunay circumradii on the periodic box, generators of scripts 01, 04 and 12 copied unchanged by the script, no gap filling. The earlier 1.010 in log 01 came from random probes and understated the 2D value (1.024). In six dimensions the padded triangulation ran out of memory (7 GB); a Nelder-Mead search from the most distant of 400 000 probes gives a lower bound that matched the exact value to 1e-6 on a 4D design. The designs of d = 4-6 come from dart throwing without gap filling (script 04), which explains their larger radius.

### n_eff (F2)
Plan of the session carried out with one adaptation: the paper bounds the number of features, so n_eff is read from the joint miss of n discs on a fixed design rather than from n sites. Worst case among the arrangements tried: hexagonal patches at the spacing of largest joint miss. Adversarial arrangements beyond chains and patches were not searched.

### Union bound (F3, F4)
Direction as discussed: the text gives the conservative lower bound and drops the product. The bound needs the search to measure every triggering-level site inside a shape once entered; the text states that condition.

### Not changed
Uncited .bib entries, the name r_eff (used in Fig. 3c), the Table 3 rows (sub-spot ladder) and the 'reading status' section (author's item).
