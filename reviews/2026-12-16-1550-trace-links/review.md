## Summary
The trace table (jsr-paper/trace/TRACE.md) was rewritten in full by every regeneration: each of its 482 rows linked its code through a GitHub permalink that carries the current commit hash, so every run changed every row while no number or check changed. The script now writes links relative to the table, which hold on any branch. The trace files are marked as generated in .gitattributes, so GitHub collapses their diffs and proef can take them without asking. The table was regenerated once: 482 numbers in 57 code blocks, 0 failed; a second run changes nothing. Not compiled: no TeX source changed.

## Action items
- [x] `jsr-paper/trace/trace_numbers.py:933` **Write links relative to the table, not permalinks to one commit.** Every run rewrote all rows; now a row changes only when its numbers, check or code lines change. Done in fbb802d2.
- [x] `general` **Mark TRACE.md, appendix_z.tex and zmap.tex as generated in .gitattributes.** They are written by the script; their changes need no approval. Done in 103ea569.

## Feedback
### What changed in the two regenerations on review/2026-12-15-figure-edits
In both, a word diff of TRACE.md shows only the commit hash inside the links changing (a7783c6a to 4f94c52f); the values, the checks and the code blocks were the same, and no row failed.

### After this branch
The last regeneration commit here still rewrites all rows once (permalinks become relative links). From then on, regenerations touch only rows that really change.
