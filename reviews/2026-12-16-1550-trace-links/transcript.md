### 15:50 author
Says the "Regenerate the trace table" changes become very large and asks whether they need approving.
### 15:50 agent
Checked the two regenerations on review/2026-12-15-figure-edits: all 482 rows of TRACE.md change, and the only difference is the commit hash in each row's GitHub permalink (trace_numbers.py line 933 builds the links from `git rev-parse HEAD`). Proposed: relative links in the script, and marking the generated trace files in .gitattributes so proef takes them without approval.
### 15:50 author
"yes." Agreed to both.
### 15:50 agent
Changed the links to be relative to the table (fbb802d, F1); marked TRACE.md, appendix_z.tex and zmap.tex as generated in .gitattributes (103ea56, F2); regenerated the table once: 482 numbers, 0 failed; a second run changes nothing.
