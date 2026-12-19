## Summary
The Results and the Simulations paragraph were cut back to their headline findings, as the author's to-dos asked; every number taken out moved verbatim to the supporting information, in new Sections S7 to S13 and in the existing S3 and S6. Each Results subsection now keeps its claim, one or two numbers and a pointer to its figure or table, and the subsubsection headings are run-in paragraph headings. The Results went from 8380 to 5328 words (captions and tables included), and the paper from 19 to 15 pages; the supplement grew from 14 to 19. No number, citation or result changed: the number trace passes (490 numbers, 0 failed) after every commit. The Discussion was then tightened at the author's request, from 1892 to 1369 words, short of the 1100 aimed at. The Figure 1 caption was rewritten at the author's request. Three smaller items (pixel size, "the present author", an affiliation typo) were then fixed at the author's request. A last pass for repetition removed six repeats (F18 to F23); two more, between sentences the author added this morning, were taken out on the author's rule of no repeats (F24, F25). The body went from 13654 to 9784 words. Compiled with `make` in jsr-paper (plus one more `pdflatex supplement.tex`), no errors or undefined references.

## Action items
- [x] `jsr-paper/main.tex:188` **Cut Section 3.1 to its headline results; move checks to SI S8; make the subsubsection headings run-in.** Done in a1fc7f3 (F2); references to its parts now resolve to Section 3.1.
- [x] `jsr-paper/main.tex:272` **Cut Section 3.2; move the nested table and details to SI S9.** Done in b27dc7c (F3).
- [x] `jsr-paper/main.tex:355` **Cut the rim section to the constant and the band form; move the benchmark to SI S3.** Done in 3606d4d (F4).
- [x] `jsr-paper/main.tex:385` **Cut the no-hit section; move n_eff and the per-level argument to SI S10.** Done in 557d3f4 (F5).
- [x] `jsr-paper/main.tex:394` **Cut the map section to one headline per map; details to SI S6 and S11.** Done in ea05835 (F6).
- [x] `jsr-paper/main.tex:436` **Cut the posterior-variance section; parameters to SI S12.** Done in 3f3e7ca (F7).
- [x] `jsr-paper/main.tex:448` **Cut the planning procedure to its steps and two worked cases; side numbers to SI S13.** Done in e387043 (F8).
- [x] `jsr-paper/main.tex:182` **Move box sizes and coverage radii out of the Methods to SI S7.** Done in 22aa145 (F1).
- [x] `jsr-paper/main.tex:586` **Point Data availability at the number trace, now S14.** Done in 7259dc1 (F9).
- [x] `jsr-paper/main.tex:484` **Drop two Discussion paragraphs that restate the Results.** Done in f2f6623 (F14).
- [x] `jsr-paper/main.tex:477` **Shorten the Gaussian-process paragraph and merge the rim-to-mapping paragraph.** Done in 3ed3c0f (F15).
- [x] `jsr-paper/main.tex:486` **Drop the repeated path-readout scope.** Done in 2ace3be (F16).
- [x] `jsr-paper/main.tex:502` **Trim the scope list.** Done in 845100d (F17).
- [x] `jsr-paper/main.tex:416` **Settle the colony pixel size.** 5 micrometres, as the author confirmed; done in ae4e85a (F10). The table says "not recorded", the supplement says 5 micrometres (F10).
- [x] `jsr-paper/main.tex:475` **Replace "the present author".** Now cites Noack et al. (2021) by name; done in e4a298d (F11). There are five authors now (F11).
- [x] `jsr-paper/main.tex:59` **Fix "Marthematics" in the CAMERA affiliation.** Done in 7a9b2e9 (F12). Typo (F12).
- [x] `jsr-paper/main.tex:92` **Rewrite the Figure 1 caption around what the paper does and how its numbers are obtained.** Done in b2a541f (F13).

- [x] `jsr-paper/main.tex:156` **Define it once, in the hit-and-find subsection; give mu = lambda|S| there.** Done in cdfbd21 (F18).
- [x] `jsr-paper/main.tex:178` **Keep the Methods definition.** Done in 53b6e62 (F19).
- [x] `jsr-paper/main.tex:388` **Refer back.** Done in 80947a3 (F20).
- [x] `jsr-paper/main.tex:475` **Refer back.** Done in 35fa206 (F21).
- [x] `jsr-paper/main.tex:481` **Keep only what the Discussion adds.** Done in 72a1829 (F22).
- [x] `jsr-paper/main.tex:460` **Remove the planning note.** Done in 6bc8d30 (F23).
- [x] `jsr-paper/main.tex:78` **Keep one; the Introduction could open on the second paragraph (small features, limited beam time).** The first Introduction paragraph and the opening of the hit-and-find subsection both say that the Poisson form ignores the minimum distance and that planning needs better approximations. Both were added this morning, so neither was cut. The Introduction also opens on what is done wrong, not on a need. Done in 2c57a79 (F24).
- [x] `jsr-paper/main.tex:72` **Keep the last, most concrete statement.** The abstract states the aim three times (explores how geometry affects planning; links spacing to features reached and measurements required; turns feature sizes and a target probability into spacing, number of sites and cost). Done in fa888dd (F25).

## Feedback
### What moved
Moved text is the author's own wording; only the bridging sentences left in the main text are new, and citations in the supplement are written out as author and year, as the supplement already does. The trace entry for the nested-inclusion table now points at its new place in the supplement.

### Not done
The to-dos on the pair moment and on k = 2 (main.tex:156, 160) were not edited: k = 2 holds for the synthetic staged search (levels of about 98, 400, 1610 and 6450 sites), while the maps, the rim benchmark, the per-level limit and the worked case use root 2. The tracked main.pdf and supplement.pdf were not rebuilt.
