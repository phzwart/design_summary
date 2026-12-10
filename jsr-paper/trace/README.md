# trace

Every computed number in `../main.tex` is tied to a Python code block.

- `trace_numbers.py`: one function per statement, table or figure of the manuscript. Each recomputes the numbers from `results/` (tables and printed logs of the simulation scripts), compares them with the values printed in the manuscript, checks that the printed value is present in `main.tex`, and names the line of the simulation script that wrote the data.
- `TRACE.md`: the generated table, one row per number, with links to both code blocks.

Run from the repository root after any change to the manuscript or the results:

```
python jsr-paper/trace/trace_numbers.py
```

The script exits non-zero when a number does not match. The links in `TRACE.md` point at the commit that was checked out when the script ran.
