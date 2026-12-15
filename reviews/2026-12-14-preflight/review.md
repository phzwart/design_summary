## Summary
A pre-flight check before the paper goes to colleagues: does it build, and do the three items left open this afternoon still stand. The newest `main` (613cee7) did not compile: voice edit 0c4f5ed closed the abstract with `\end{abstract>`. Two "Repeat: «054» → «048»" commits carried the abstract's new value into Results and Table 1, where the matched binomial's own error in d = 1 is 0.054 by the result table. Three commits fix these and a dangling symbol; the branch compiles with `latexmk -pdf main.tex` (43 pages, no errors, no undefined references, figures present). The two data-credit TODOs, the stale committed PDF and the paper README remain for the author.

## Action items
- [x] `jsr-paper/main.tex:66` **Close the abstract with `\end{abstract}`.** The `>` stops the build. Commit f77a2df (F1).
- [x] `jsr-paper/main.tex:136` **Restore 0.054 for the matched binomial, here and in Table 1, d = 1 (line 147).** The result table gives 0.0544; only the abstract's hybrid-rule value is 0.048. Commit e0aacb7 (F2).
- [ ] `jsr-paper/main.tex:352` **Give the source and acknowledgement of the microbialite map.** The `\todo` prints in bold. (F4)
- [ ] `jsr-paper/supplement.tex:103` **Give the source and acknowledgement of the colony map.** Same. (F5)
- [x] `jsr-paper/main.tex:437` **Drop `$c$` from "would tie φ, η and c".** The cap is now q, and c is the covered share at line 197. Commit 7f9b758 (F3).
- [ ] `general` **Rebuild and commit `jsr-paper/main.pdf` after merging.** The committed PDF (13:16) has no figures. (F6)
- [ ] `general` **Update `jsr-paper/README.md`.** Old title, old journal, open items that are done. (F7)

## Feedback

### Compile
Base commit 613cee7: fatal at the abstract, no PDF. This branch: `latexmk -pdf main.tex`, 43 pages, 0 errors, 0 undefined references; supplement 15 pages, 0 errors.

### 0.054 against 0.048
Commit 0c4f5ed asked for the value "that actually applies beyond" the exact ranges in the abstract; 0.048 is the hybrid rule's largest error (two dimensions), so the abstract is right. The repeats then changed line 136 ("Applied over all radii and measured shares its largest error was …") and the Table 1 cell for the matched binomial in d = 1, both of which describe the matched binomial alone. Recomputed from `results/pfind_approximations_hardcore.csv`: 0.0544, 0.0482, 0.0401 for d = 1, 2, 3. The top-level README still says "Within 0.054 (balls)", which matches.

### Suggested text for `jsr-paper/README.md`
- Line 3: Working directory for the manuscript "The geometry of mapping and search in probe-based imaging", aimed at Journal of Applied Crystallography.
- Line 18: The three measured maps (microbialite, colonies, pistachio stem) are replayed with the level of each pixel taken as known; all other results are simulated.
- Line 24: delete (done).
- Line 28: "option `s` for JSR" becomes "option `a` for J. Appl. Cryst., with `pdf` for pdflatex".

### Not done
No change to `main.pdf` or the README: AGENTS.md keeps changes to the paper sources and this folder.
