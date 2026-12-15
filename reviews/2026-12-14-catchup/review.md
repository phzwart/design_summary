## Summary
Main took 19 of the review branch's changes; ten paper commits did not arrive, although the merge note says all were kept. This branch replays them onto the current main unchanged (cherry-pick -x keeps the original hashes in each message), so that the paper equals the reviewed branch head 082d8d1. It compiles (45 pages, supplement 15) and the trace checks 483 numbers with none failing.

## Action items
- [x] `jsr-paper/main.tex` **(1-c_D)^n and second-order term (F6).** Missing on main.
- [x] `jsr-paper/main.tex` **Convex order scoped, overlapping placement reported (F5).** Missing on main.
- [x] `jsr-paper/main.tex` **Scope of the standard errors (F15).** Missing on main.
- [x] `jsr-paper/main.tex` **Stage symbol, Introduction pointer, conjecture (F18).** Missing on main.
- [x] `jsr-paper/main.tex` **Drew (1979) and Davidson (1995) cited (F25).** Missing on main.
- [x] `jsr-paper/main.tex` **SI Section S4 cited (F4, F20).** Missing on main.
- [x] `jsr-paper/main.tex` **Measured coverage radius in place of maximality (F1), with script 47 and its tables.** Missing on main; main still says a disc of radius r_P is always hit.
- [x] `jsr-paper/supplement.tex` **Unread marks and reading-status section removed (F12).** Missing on main.
- [x] `jsr-paper/main.tex` **Gaussian-process paragraph, final one-sentence version (F7).** Main holds the earlier version that the author corrected.

## Feedback
No new edits; each commit is the reviewed one, replayed in order. The mixed commit d282277 (script draft plus review folder) was skipped; its script is superseded by e2939a0.
