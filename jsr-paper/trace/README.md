# trace

Every computed number in `../main.tex` is tied to a Python code block.

- `trace_numbers.py`: one function per statement, table or figure of the manuscript. Each recomputes the numbers from `results/` (tables and printed logs of the simulation scripts), compares them with the values printed in the manuscript, checks that the printed value is present in `main.tex`, and names the line of the simulation script that wrote the data.
- `TRACE.md`: the generated table, one row per number, with links to both code blocks.

Run from the repository root after any change to the manuscript or the results:

```
python jsr-paper/trace/trace_numbers.py
```

The script exits non-zero when a number does not match. The links in `TRACE.md` point at the commit that was checked out when the script ran.

- `zmap.tex` and `appendix_z.tex`: written by the same script. Each code block has a check mark in `main.tex` (`\chk{block name}`, printed as [Zn]); the script numbers the marks in order of first appearance and writes Appendix Z of the paper, one entry per block with the files it reads and the script that produced them. The script stops if a block has no mark or a mark has no block.
