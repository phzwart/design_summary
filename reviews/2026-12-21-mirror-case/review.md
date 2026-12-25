## Summary
A practical case in six dimensions was added to the repository at the author's request: alignment of a focusing-mirror pair with six actuators, over 135 simulated mirror surfaces from polishing error, a beam model of mount and heat load, or both. The features are the nested regions above 0.5, 0.7 and 0.9 of the largest flux. Their hit rates under designs of about 320 to 8050 sites follow the matched binomial from volume and pair term within 0.008 as a mean per level and design size. The beam model splits the 0.9 region in 40 of 45 surfaces. Code, tables, logs and the study table changed. On 2026-12-22 the case was written into the Results as Section 3.6 with one figure (42de935), with details in Section S14, and the rest of the paper was brought in line with it (812e2da). The climb levels of F7 stay out of the paper.

## Action items
- [x] `jsr-paper/main.tex:451` **Add the six-dimensional case, code and data.** Done in e80582c (F1).
- [x] `jsr-paper/main.tex:451` **Write the case into the Results, with one figure.** The author wants the six actuators and the beam model in the main text (F1).
- [x] `jsr-paper/main.tex:217` **State that volume, more than the arrangement of the sites, sets the hit rate here.** The three designs differ by 0.014 at 8050 sites (F3).
- [x] `general` **Use the split regions as the example of a hit that does not find every piece.** 0.88 against 0.65 (F4).
- [x] `jsr-paper/main.tex:451` **Keep the sentence for the site law and the rim.** The staged search was not run in six dimensions (F5).
- [x] `jsr-paper/si/study_table.tex:52` **Regenerate the study table.** Done in 5a906bb (F2).
- [x] `general` **Correct the reference of the mirror design table.** Done in e80582c (F6).
- [x] `general` **Decide where the climb levels belong.** Computed in 3a03b87; they concern optimisation more than reaching a feature (F7).
- [x] `jsr-paper/main.tex:72` **Mention the case once in the abstract, Introduction, Discussion, scope and Conclusions.** Done in 812e2da (F8); worded by the agent, to be read by the author.
- [x] `general` **Name the merge tree in one sentence, and take script 54 out of the study table.** Done in 025c811 and d609055 (F9, F7).
- [x] `general` **State the main claim for the sites and the features.** Done in 2716ce3 (F10).
- [ ] `general` **Read the claims in `jsr-paper/claims/CLAIMS.md`.** Wording, role and basis were set by the agent; built in 2db7766 (F11).
- [ ] `general` **Supply the 12 cited papers still open in `jsr-paper/claims/sources.yaml`.** A claim built on a paper needs its passage (F11).
- [x] `jsr-paper/main.tex:80` **Cite the kernel papers alone for the spread of variance-selected sites.** The review stays as an example of use at synchrotrons; done in 2a373ba (F12).
- [ ] `jsr-paper/main.tex:438` **Choose an original source for the covariance kernel as a prior.** The sentence cites the review for it. Candidate: Sacks et al. (1989), not yet checked; left for a pygrits session (F13).
- [ ] `general` **Check every citation of an idea against its original paper, in a pygrits session.** The author's rule is to cite original ideas from original papers; only the citations of Noack et al. (2021) were checked (F14).
- [x] `jsr-paper/main.tex:451` **Replace the conjecture on staged search in higher dimensions by the new result.** Section 3.2, Fig. 6 and Appendix A; done in e614c92 (F15).
- [x] `general` **Add the staged search in six dimensions to the mirror case.** Sections 3.6 and S14; done in c1a0a47 (F16).
- [x] `general` **Name the staged search and its saving in the abstract.** Done in baba6c7 (F17).
- [ ] `general` **Decide where the search-then-climb result belongs.** Computed in 8786ace, not in the paper (F18).
- [x] `general` **Turn the mapping argument into a searching argument.** Section 4.2 and S14, later shortened (F20); first done in 82e95a9 (F19).
- [ ] `general` **Trace the origin of starting a climb from the best points of a sample.** Rinnooy Kan and Timmer (1987) credit Becker and Lago (1970); the paper makes no claim on it, and the source was not seen (F14).
- [x] `general` **Limit the searching argument to its geometry.** Section 4.2 shortened, climbs removed from Section 3.6; done in 4235708 (F20).
- [x] `jsr-paper/main.tex:49` **Take search out of the title.** Done in 96699be, with the short title, the supporting information and the paper README (F21).
- [x] `general` **Cut the searching section to two sentences.** Done in d2f737e (F22).
- [x] `general` **Cut Fig. 5 to two panels.** Done in 1af9e88 (F23).
- [ ] `general` **Decide on the other figure panels.** Proposed: drop 8d and 9b, move 7b and 7e to the supporting information, move the scale bar in Fig. 4, show the staged search in Fig. 8.
- [x] `general` **Say once in the introduction and once in the conclusions that the numbers precede the measurement.** Done in 48713fc (F24).
- [x] `general` **Prior: cut from the introduction, shortened in the discussion.** Done in 945f9a1 (F25).
- [x] `general` **Limit after a scan without a hit: cut from the discussion.** Done in 6b6912a (F26).
- [x] `general` **Steering by variance as a fixed design: said once, in Section 3.7.** Done in 3ad2440 (F27).
- [x] `general` **Several features missed together: merged into Section 3.4.** Done in 544b905 (F28).
- [x] `general` **Earlier literature: overlap between introduction and discussion removed.** Done in 034cf61 (F29).
- [x] `general` **Accuracy of a Gaussian-process map and steering to a threshold: removed.** Done in d076676 (F30).
- [x] `general` **Conformal thresholds: reduced to a pointer.** Done in 7e75c07 (F31).
- [x] `general` **Merge tree: the statement on a single maximum removed.** Done in 04c2425 (F32).
- [x] `general` **Higher dimensions in the discussion: one sentence.** Done in b15c68b (F33).
- [x] `general` **Time of a staged search: formula moved to Appendix A.** Done in 0393f0f (F34).
- [x] `general` **Table of approximation errors moved to Section S8.** Done in 7bf3d65 (F35).
- [x] `general` **Staged search with a finite probe: table moved to Section S9.** Done in 9f27aa6 (F36).
- [x] `general` **Rim forms against measured rims: table moved to Section S3.** Done in 904b315 (F37).
- [x] `general` **Nested worked case: only the plan that meets the target.** Done in 70f35d1 (F38).
- [x] `general` **Scope: four assumptions in place of seven.** Done in 3933240 (F39).
- [x] `general` **Level ratio stated for each study.** Done in afb16c9 (F40).
- [ ] `general` **Symbols that Table 1 lists and the main text does not use.** Appendix only: c_D, n_max, N_full, N_staged, t_d, t_f, t_m, t_r, n_s. Supporting information only: alpha_l, n_eff.
- [ ] `general` **Reference and acknowledgement for the microbialite map.** A note still prints in Section 3.5.

## Feedback
### Level for a sure climb
Above the highest saddle of the main peak the piece that holds it has no other peak, but a site can lie in another piece; the sure level is therefore the height of the highest competing peak. The level is by construction at most 1 minus the accepted loss. In 41 of 45 pairs of the beam-model family the second peak is within 1 % of the first, which reflects the symmetry of the surfaces. The climbs are free of noise, use exact gradients and know the largest flux; a campaign has none of these. Peaks missed by about 500 climbs per pair remain possible.
### Origin of the code
kb_optics.py holds the optics and the beam model copied from the first author's package accbo (commit 6a0887a, private repository). This repository is public, so the branch makes that part public; nothing on stopping rules was taken over.
### Limits of the case
The surfaces are simulated, and the inputs of the beam model (clamp load, absorbed power) are central guesses. The published description of the mirrors mentions no bender. The largest flux lies on a face of the actuator range for 90 of 135 surfaces, so that the range cuts those regions. Features keep their orientation; the random shift of the design supplies the randomness. The smallest box is 2.6 minimum distances wide, where the periodic edge raises the site density to 1.03 against 0.85 in the largest. Volumes of the smallest regions carry a standard error of up to 29 %.
### Checks
The geometry reproduces twelve entries of the published table within 2 %; the fast flux agrees with the original evaluation within 0.5 % of the largest flux; the number of pieces agrees on two lattices for 134 of 135 surfaces, and the count of sites in the regions agrees with N|S| within 0.01 %. After the run of script 53, the print of the budget table was changed (rounding of the level column) and that block of the log printed again from the table.
### Compilation
main.tex (16 pages) and supplement.tex (22 pages) compile with latexmk -pdf in a copy; the number trace passes (562 numbers, 0 failed); the tracked PDFs were not rebuilt.
