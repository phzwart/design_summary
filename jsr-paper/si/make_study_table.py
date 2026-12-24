"""Write jsr-paper/si/study_table.tex: one row per simulation script with its purpose, seed and output tables.

Run from the repository root:   python jsr-paper/si/make_study_table.py
"""
import ast
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]


def tt(x):
    return "\\texttt{" + x.replace("_", "\\_\\allowbreak ") + "}"


def esc(x):
    x = x.replace("%", "\\%").replace("&", "\\&").replace("_", "\\_").replace("#", "\\#")
    x = re.sub(r"\^(\S+)", r"$^{\1}$", x)
    return x


SKIP = {"54_mirror_ascent_levels.py",          # kept in the repository for later work, not a study of this paper
        "55_mirror_staged_search.py", "56_staged_balls_by_dimension.py"}   # not yet in the text (finding F15)
rows = []
for f in sorted((ROOT / "simulations").glob("[0-9][0-9]_*.py")):
    if f.name in SKIP: continue
    src = f.read_text()
    doc = ast.get_docstring(ast.parse(src)) or ""
    first = " ".join(doc.split("\n\n")[0].split())
    seeds = sorted(set(re.findall(r"default_rng\((\d+)\)", src)) | set(re.findall(r"SEED\s*=\s*(\d+)", src)))
    outs = sorted(set(re.findall(r"([A-Za-z0-9_]+)\.(?:csv|npz)", doc)))
    m = re.search(r"Writes (.*?)(?:\n\n|$)", doc, re.S)
    if m:
        outs = sorted(set(re.findall(r"([A-Za-z0-9_]+)\.(?:csv|npz|png)", m.group(1))))
    rows.append((f.name, esc(first), ", ".join(seeds) or "--", ", ".join(tt(o) for o in outs) or "printed"))

lines = ["% written by make_study_table.py; do not edit",
         "{\\small\\begin{longtable}{>{\\raggedright\\arraybackslash}p{0.22\\textwidth}>{\\raggedright\\arraybackslash}p{0.43\\textwidth}"
         ">{\\raggedright\\arraybackslash}p{0.09\\textwidth}>{\\raggedright\\arraybackslash}p{0.2\\textwidth}}",
         "\\toprule", "Script & Study & Seed & Tables written \\\\", "\\midrule", "\\endhead"]
for name, first, seed, outs in rows:
    lines.append(f"{tt(name)} & {first} & {seed} & {outs} \\\\")
lines += ["\\bottomrule", "\\end{longtable}}"]
(ROOT / "jsr-paper" / "si" / "study_table.tex").write_text("\n".join(lines) + "\n")
print(len(rows), "scripts")
