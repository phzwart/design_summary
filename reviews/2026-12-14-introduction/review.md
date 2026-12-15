## Summary
On request, a radical rewrite of the Introduction (main.tex:68-82 on main 9185194), proposed as one commit (e3efc97). The old text split the need over two paragraphs, buried the opportunity in a long paragraph on tools, put the motivating calculation after it with results mixed in, and closed on a roadmap that restated the Results; one sentence was broken. The new text runs need, opportunity, what geometry gives before the first measurement, the scattered sources, and this work, in 706 words against 1213. All 31 citations are kept and none added; no numbers, results or figures change. The paper compiles with latexmk -pdf main.tex (44 pages, 0 errors), and the trace script checks 483 numbers with none failing.

## Action items
- [x] `jsr-paper/main.tex:70` **Read the rewritten Introduction and accept or reject it as a whole.** One commit, e3efc97, so it can be taken or left in one step.
- [x] `jsr-paper/main.tex:74` **Check that dropping 'agents built on super intelligence' is right.** It read as a transcription slip; the rewrite names the cited tools instead (e3efc97).
- [ ] `jsr-paper/main.tex:70` **Check the voice of the new text against the Zwart & Perryman template.** The sentences are short and impersonal, but the wording is new throughout.

## Feedback

### Shape of the new Introduction
1. Need: beam time and dose against features that are small and often nested (microbialite, twisted bilayer), the cost of a raster, and composition spaces.
2. Opportunity: coarse-to-fine rasters and the early stage of model-driven acquisition are both governed by geometry until a site reaches a feature.
3. The case for the work: the one-line N|S|/V, the edge cost of a staged search and the meaning of a scan without a hit can be computed before the first measurement; a model that does better draws on a prior, and the difference measures it.
4. The relations exist in separate fields (same citations, a clause each); a scanned probe adds a footprint, a graded response, nesting and edge cost.
5. This work, with a roadmap of one clause per stage of a campaign.

### What moved or went
The sentence on spaced sites and free samplers (old paragraph 4) and the long roadmap are shortened; their content is in Methods and Results. The sentence with 'super intelligence' is dropped (F2).
