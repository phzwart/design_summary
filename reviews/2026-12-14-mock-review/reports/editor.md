# Co-editor's assessment: "The geometry of mapping and search in probe-based imaging" (P. H. Zwart)

## Decision: return for revision before review

The paper is within the scope of J. Appl. Cryst. It collects the geometry of measurement sites (hit probability, the cost of staged refinement, what an empty scan rules out) and turns it into a planning procedure for scanning-probe campaigns at large facilities. The journal published the non-rectangular scanning work it builds on (Gjørup *et al.*, 2026). The simulation evidence is extensive and every number is traced to the code that produced it, which is unusual and welcome. The manuscript is not yet in a state to send to referees, for four reasons:

1. Draft markers are printed in the PDF: `[TODO: …]` appears in the main text and again in the SI.
2. The SI contains a "draft only" section stating that nearly all cited works were taken from their bibliographic records rather than read. The sources that bear on novelty are among them.
3. A key method step rests on an "in preparation" self-citation.
4. The data availability statement names no repository and gives no access route for the measured maps.

Structural problems are also cheaper to fix now than after review:

- figures are cited out of order;
- some results sit in the Introduction, Methods and Discussion;
- the Results and Conclusions contradict each other on where the staged-search saving ends;
- one symbol has two names, and several symbols have two meanings.

The intended message is that geometry has a large, computable effect, presented descriptively rather than led by hard limits. The title, the end of the Introduction (main.tex:83) and the last sentence of the Conclusions state it well. The abstract and synopsis bury it under numerical bounds. At about 1200 words of Introduction, 6000 of Results, 1650 of Discussion and a 43-page preprint, the paper is long for its message, and some material can move to the SI (item 12). I expect to send the revised version to two referees: one from stochastic geometry or experimental design, one from scanning X-ray or infrared practice.

## Items (most important first)

1. **main.tex:352** — `\todo{reference and acknowledgement for the infrared map}`; also **supplement.tex:103** — `\todo{reference and acknowledgement for the colony map}`.
   - Problem: the macro prints "[TODO: …]" in the PDF. More importantly, the microbialite and colony maps have no source citation, no beamline, no acknowledgement of who recorded them, and (for the colonies) no pixel size (main.tex:369, `Pixel size & 1~\textmu m & not recorded`).
   - Suggestion: cite the publication or dataset for each map and name the instrument and beamline. Acknowledge the people who recorded the data. State the pixel size, or explain why the scale-free replay makes it irrelevant.

2. **supplement.tex:129** — `Torquato, Lu and Rubinstein (1990) on nearest-neighbour`, in the section `Reading status of the references (draft only)` (supplement.tex:127). This connects to the empty `\nr` marks on 23 lines of main.tex (macro defined at main.tex:18).
   - Problem: the SI tells referees that, apart from two sources, every reference was cited from its bibliographic record or abstract. The unread ones include the sources that decide novelty: Torquato *et al.* 1990, ASTM D6982-22 and Thompson 1990. Niederreiter 1988 is named as relevant but not cited. Some unread works carry specific claims. For example, main.tex:419 (`is practised at a microdiffraction beamline`) attributes a time-saving rule to Gjørup *et al.* (2026).
   - Combined with the AI-assistance statement (item 20), a referee would reasonably doubt the positioning.
   - Suggestion: read the flagged sources and adjust the novelty claims in main.tex:79–81 and main.tex:419. Delete the "draft only" section and the `\nr` macros before submission.

3. **references.bib:142** — `note={In preparation}` (zwart2026accountable). It is cited at main.tex:350, main.tex:426 and main.tex:436.
   - Problem: the procedure that makes the measured-map replays realistic (fixing level thresholds in advance with a stated error rate) is deferred to unavailable work. main.tex:350 reads `which assigns the levels with a stated error rate \cite{zwart2026accountable}`.
   - Suggestion: deposit a preprint and cite it, or drop the claim and describe the quantile thresholds as an idealisation. The limitations list (main.tex:436) already does the latter.

4. **main.tex:523** — `The repository provides:`
   - Problem: the statement lists what the code does but names no repository, archive or DOI. That information appears only in the SI (supplement.tex:35). The statement is also silent on whether the three measured spectral maps, or the derived band maps, are available. The project README says the colony cube is private.
   - Suggestion: give an archived DOI (for example Zenodo) for code and result tables. For each measured map, state what is deposited and on what terms. Keep listing functionality rather than module names, as now.

5. **main.tex:400** — `They do not end it`, against **main.tex:445** — `showed where the saving ends`.
   - Problem: the planning procedure says a large outer level and small area ratios shrink the saving but do not end it. The Conclusions say the microbialite map "showed where the saving ends". A fourfold saving was in fact observed on that map.
   - Suggestion: align the Conclusions with the Results, for example "a level that covers much of the field reduced the saving to about fourfold".

6. **main.tex:65** (abstract) — `for Poisson-disk designs this probability is exact up to 0.577 of the minimum site distance`.
   - Problem: the abstract is about 310 words, long for the journal. It reads as a list of bounds (0.577, 0.048, 3/p, 0.99, a quarter) more than as the descriptive message of main.tex:83 and main.tex:445. Its last sentence, `Every number reported is traced to the code that produced it.`, belongs in the data availability statement. The 55-word synopsis (main.tex:62) is a catalogue of relations and omits what they mean.
   - Suggestion: aim for about 200 words built on three to four sentences:
     - geometry sets what a campaign can reach;
     - area sets the chance of reaching a feature, the boundary sets the cost of staged refinement, and an empty scan bounds what remains;
     - what this means for planning and for reading model-steered campaigns.
   - Keep one or two numbers at most, and recast the synopsis around the message.

7. **main.tex:407** — `For a single level a randomly offset lattice is the more economical design`; see also main.tex:153.
   - Problem: Poisson-disk designs are the reference throughout, yet the paper's own results show that a lattice beats them for single-level detection. This appears only in the worked case near the end. Referees will ask "why Poisson-disk?" on page 3.
   - Suggestion: state in Methods (main.tex:99) why the Poisson-disk design is the reference: nesting at any ratio, robustness to aliasing, and randomisation for the null-scan limit. Mention the lattice result where designs are compared (main.tex:153).

8. **main.tex:75** — `The pattern is close to that of Poisson-disk sampling`; also **main.tex:77** — `draws on a prior, and the gap measures how much the prior contributes`.
   - Problem: the Introduction states results of Section 3.7 and the interpretive conclusion of the Discussion. main.tex:77 also works the N|S|/V calculation in the Introduction.
   - Suggestion: open these paragraphs on the need (sites must be placed before a feature is known), cite the kernel-interpolation literature for quasi-uniform greedy sites, and defer the paper's own findings to Results.

9. **main.tex:424** — `Over $K$ stages it saves time`.
   - Problem: the Discussion introduces a new cost model (dwell, move and latency times, and an inequality) that is not tested anywhere. It also reuses K, the site count in the inclusion from main.tex:95.
   - Suggestion: move the model to Methods or the SI with a new symbol for the number of stages, and keep one sentence on dwell-dominated measurements in the Discussion. In the same way, move the box-size check in Methods (main.tex:119, `changed the site density by at most 0.4`) to SI Section S1.

10. **main.tex:119** — `All statements were tested on simulated designs`, against **main.tex:430** — `beyond the hit probabilities they were not simulated`.
    - Problem: the blanket claim is contradicted by the untested higher-dimensional extensions of the site law and rim (main.tex:430), the time model (item 9), and the steered sampler (main.tex:440).
    - Suggestion: write "The results of Section 3 were tested…".

11. **main.tex:204** — `(Fig.~\ref{fig:free}a)`; see also **main.tex:87** — `Fig.~\ref{fig:free}a follows these placements to 700 sites`.
    - Problem: Fig. 8 is first cited in Fig. 1 and Section 3.1.5, before Figs. 4–7, so figures are not numbered in citation order. Fig. 1(d) and Fig. 8(a) show the same comparison at two budgets. Fig. 7 and Fig. 8(b) are both exclusion curves.
    - Suggestion: merge Fig. 8(a) into Fig. 1(d) (or drop 1d), merge Fig. 8(b) into Fig. 7 as extra curves, and renumber in citation order.

12. **Length.** Main text about 11 000 words with 9 figures and 6 tables; preprint PDF of 43 pages.
    - Candidates for the SI:
      - the unbroken-chord test (main.tex:159);
      - Table 1 (its key numbers are already in the text at main.tex:136);
      - the pair-miss detail (main.tex:197–199);
      - Table 3 and Section 3.2.1, reduced to two sentences;
      - the crowding and parent-rate analysis of the pistachio pieces (main.tex:358), into SI Section S6;
      - the second worked case (main.tex:409), or else shortened.
    - The weak-signal paragraph (main.tex:277) and the Gaussian-process section (main.tex:392) serve the message and should stay, shortened.
    - SI Section S4, "Refinement on a miss" (supplement.tex:62), is never cited from the main text: cite it or remove it.

13. **main.tex:494** — `is $(1-q_D)^n$, with $c_D$ the covered share`.
    - Problem: q_D is used where c_D is defined. In the main text (main.tex:197) the same quantity is c.
    - Suggestion: write `(1-c_D)^n` and check the Jensen step that follows.

14. **main.tex:277** — `A detector that reports a feature at a site with probability at most $q$`.
    - Problem: q is defined at main.tex:95 as f(1−η), the measured share times the detection efficiency. Here and at main.tex:500 ("Detection capped at q") it becomes a ceiling on per-site detection with all sites measured.
    - Suggestion: use one meaning, or introduce a separate symbol for the cap.

15. **main.tex:65** — `at most $3/p$ features of hit probability $p$`, against **main.tex:197** — `with $p$ the single-inclusion find probability`.
    - Problem: p is called a hit probability in the abstract and Fig. 1(c) but a find probability in the text. The paper carefully separates hit (geometric) from find (with q). main.tex:157 (`so that $P_{\mathrm{hit}} = \mu$ holds exactly`) uses P_hit, which is never defined; main.tex:95 defines P(K ≥ 1).
    - Suggestion: define P_hit and P_find once in Methods and use them consistently, saying "find probability p" wherever q < 1 is allowed.

16. **main.tex:356** — `an effective spacing $r_{\mathrm{eff}} = (\rho/\lambda)^{1/2}$`.
    - Problem: "effective" names two different things. The effective radius of a feature under a graded probe (main.tex:173, Table 2) has no symbol, while the effective spacing of a design is r_eff. Fig. 3(c) uses r_eff before it is defined.
    - Suggestion: rename one of them (for example the spacing as r_λ) and define it in Methods.

17. **main.tex:242** — `probe radius in units of the coarsest $\rP$`.
    - Problem: r_P is the single minimum distance of one design, but in hierarchical settings it silently means the coarsest level. Elsewhere levels have r_l (main.tex:282, 300) and nested discs have R_l. R_1 appears in the main text at main.tex:422 (`$\rho V/R_1^2$`) but is defined only in the appendix. The subscript P is never explained.
    - Suggestion: define r_P as the minimum distance of the coarsest level D_0 in hierarchical designs, and r_l for level l. Define R_l in Section 3.2.3, where the site law is stated.

18. **main.tex:282** — `(3.5 to 3.9 for the rim constants of Section~\ref{sec:rim})`.
    - Problem: the rim constant is used (0.80, fitted) before it is defined (main.tex:293). Its symbol κ first appears at main.tex:300, and the values 0.45, 0.70 and 0.80 are reconciled only there.
    - Suggestion: put the rim section before the site law, or define κ at its first use with a forward pointer.
    - Related: supplement.tex:51 (`width $w = (3/\pi)\,\bar e$`) uses bare w for the band width, which clashes with the probe radius w of main.tex:171. Use w_rim throughout.

19. **main.tex:99** — `Such a pattern is blue noise: its structure factor`.
    - Problem: for crystallographers, "structure factor" means F(h). The point-pattern S(k) needs to be flagged.
    - Suggestion: write "the structure factor S(k) of the point pattern (not the crystallographic structure factor)" and use S(k) in Section 3.7.

20. **main.tex:517** — `Derivations, simulation code, literature search and drafting were produced by the model`.
    - Problem: the disclosure is compliant in form. Given item 2, referees will want to know how the derivations and citations were verified.
    - Suggestion: add one sentence saying that the author checked each derivation (by simulation, as listed in SI Section S7) and read each cited source.

21. **main.tex:417** — `Four campaigns of Gaussian-process-driven acquisition`.
    - Problem: the paragraph reinterprets results in Noack *et al.* (2021), on which the author is a co-author, and refers to "the microbialite used here" without saying whether it is the same dataset. It is also the only `\paragraph{Reported gains of adaptive mapping.}` heading in the Discussion.
    - Suggestion:
      - note the co-authorship;
      - point to the specific figures or sections of that review for each of the four campaigns;
      - state whether the map is the same;
      - drop the lone paragraph heading.

22. **main.tex:519** — `The Advanced Light Source is supported by the Director`.
    - Problem: the ALS facility statement appears, but no ALS measurement is described.
    - Suggestion: name the beamline that recorded each map, or remove the sentence. Add grant numbers where the funding programmes have them.

23. **main.tex:407** — `with the dilated inclusion area being 19.6`.
    - Problem: the worked case mixes the inclusion area (12.6 µm², the "one inclusion" left) with the dilated area. It also gives no bound from −ln α/N, because p = 0.93 lies outside the exact range. Readers will try to reproduce 12.6.
    - Suggestion: state explicitly that n_max = 1 at p = 0.93, so the area left is one undilated inclusion, 12.6 µm².

24. **main.tex:362** — `for the first two maps from a separate run of 100 designs`.
    - Problem: the "Designs" row of Table 6 says 200, but the piece recall comes from 100 designs.
    - Suggestion: give that run its own row or footnote. Similarly, main.tex:232 (`for four choices of the threshold $t(l)$`) introduces a table with six rows, two of which are baselines; say so.

25. **main.tex:306** — `band form (equation~\ref{eq:rimband})`, against **main.tex:401** — `equation~(\ref{eq:rimband})`.
    - Problem: equation references are inconsistent in form.
    - Suggestion: use Eq. (n) throughout. main.tex:211 (`the known underestimate of the matched binomial`) also calls something "known" that was not shown earlier: cite where it was shown, or drop "known".

26. **references.bib** problems:
    - line 64, `@article{koepp2025` — the key says 2025 but the entry has year 2026, and the title contains hard line breaks;
    - line 75, `howpublished={arXiv:1712.06028}` — key kailkhura2018 but year 2017; check for a journal version;
    - line 42, `Convex Bodies The Brunn-MinkowskiTheory` — missing colon and space; give the edition (2nd);
    - line 40, `journal={Wiley Series in Probability and Statistics}` — the book entry uses a journal field; use series and give the edition (3rd);
    - line 23, `<i>n</i>` — HTML in the title;
    - line 147, `journal = {Rev. Mod. Phys.},` — abbreviated where every other journal is spelled out.
    - Twelve entries are never cited (davidson1995, drew1979, johnson1990, niederreiter1988, hoeffding1956, kelly1956, bleuet2008, liebi2015, mazzolo2003, middlemas2020, truskett1998, torquato2003). Several are relevant prior art and should be cited where they belong:
      - Drew 1979 and the ELIPGRID report (Davidson 1995) on grid search for elliptical targets, at main.tex:79;
      - Johnson *et al.* 1990 on minimax designs, at main.tex:153 or 407;
      - Niederreiter 1988 on dispersion.
    - Delete the rest from the .bib file. No cited key is missing from the bibliography.

27. **Small text errors:**
    - main.tex:65, `with with the level` — doubled word;
    - main.tex:71, `A probe stops at each site to record a spectrum` — a fragment; it needs "Where a probe stops…";
    - main.tex:400, `A outer level` — should be "An outer level";
    - main.tex:8, `%\journalcode{S}` — the commented code is the JSR code; set the J. Appl. Cryst. code or remove the line.

28. **Style** (examples only; not a line edit):
    - Antithesis and negation pairs:
      - main.tex:400 `They do not end it`;
      - main.tex:354 `reached 0.96 of the level-3 sites but 0.45 of the level-3 pieces`;
      - main.tex:302 `grew 12-fold in length while the share of sites measured rose only`;
      - main.tex:460 `an interpolation between binomials rather than a probability generating function`.
    - Word echoes:
      - main.tex:73 `The feature that carries the scientific question is then small against the mapped area` repeats main.tex:71 almost word for word;
      - main.tex:71 has `time and dose grow with the number of sites` followed by `so that its cost grows with the length of the strips` in the same sentence;
      - main.tex:83 `Together the results describe what the geometry` repeats the abstract's closing phrase, and "results" occurs three times in that paragraph;
      - "a prior" closes main.tex:77, main.tex:415 and main.tex:445 in nearly the same words.
    - Paragraph openings mostly start on a need, as intended. Exceptions are main.tex:273 and main.tex:422, which open on a finding.

## Compliance summary

| Item | Status |
| --- | --- |
| Code or module names in the main text | None found (good). They appear only in the SI. |
| Data availability | Present, but no repository or DOI and no statement on the measured maps (item 4). |
| AI-assistance statement | Present (main.tex:517); add how it was verified (item 20). |
| Funding | Present; beamline and grant numbers needed (item 22). |
| Conflicts of interest | Declared none; note the co-authorship of the reinterpreted work (item 21). |
| Draft artefacts | `\todo` (2), the "draft only" SI section, `\nr` macros: must be removed (items 1–2). |
