## Summary
All eleven figures were read as images and against their captions and citations. The content is strong and every figure carries a result the text needs, but the set reads as eleven separate plots: two font families, colours that change meaning from figure to figure, three measured maps in three layouts, and a Figure 1 whose small panels preview later figures instead of making one claim. The review proposes eight main figures along hook, mechanism, evidence and application, one new figure for Section 3.6 from tables already in results/, and one style for all. Nothing was changed; no compile needed.

## Action items
- [x] `jsr-paper/main.tex:82` **Enlarge panel a.** Fig. 1 is the hook but reads as a contents page. (F1, major)
- [x] `jsr-paper/main.tex:435` **One measured-maps figure: a row per map (all sites | staged sites, same colours, scale bar in um or pixels as recorded), then the pistachio found-share panels with Fig. 3c..** The three measured maps sit in three figures with different layouts (landscape, portrait, a busy two-row panel), units (um, pixels, pixels of 10 um) and colours. (F2, major)
- [x] `jsr-paper/main.tex:182` **Merge as Fig. 2a,b.** Fig. 2 and Fig. 7 are cause and consequence (Fig. 7 is computed from Fig. 2) but sit five figures apart. (F3, major)
- [x] `jsr-paper/main.tex:393` **New figure: variance-driven spacing or S(k) against step (results/gp_maxvar_*.csv) beside Fig. 8a.** Section 3.6 (sites chosen by posterior variance) has no figure although its result tables exist. (F4, minor)
- [x] `jsr-paper/main.tex:336` **Fig. 5c,d from Fig. 6b,c.** Figs 5 and 6 together state the cost of a staged search but are separate. (F5, minor)
- [x] `jsr-paper/main.tex:286` **Redraw all figures with one style file at final width (single 8.4 cm or double 17.1 cm column, to be confirmed for J. Appl. Cryst.), one font, 7-8 pt labels, panel letters bold 9 pt..** Two font families across the set. (F6, major)
- [x] `jsr-paper/main.tex:82` **One palette with fixed roles: measured-at-this-level, measured earlier, skipped, rim, nesting levels (one sequential ramp), and two categorical colours for comparisons..** Colour carries different meanings across figures. (F7, major)
- [x] `jsr-paper/main.tex:385` **Use the paper's terms in axis labels and captions: 'scan without a hit', 'period', 'Poisson-disk designs'..** The figures say 'null scan' (Figs 7, 8b y-axes) where the text says 'scan without a hit'. (F8, minor)
- [x] `jsr-paper/main.tex:336` **Move the legend to the empty lower right.** Fig. 5a legend overprints the top data point ('stages' over the 700-site marker). (F9, minor)
- [x] `jsr-paper/main.tex:372` **Start the axis at the foreground share 0.50 with a note, or show excess over the foreground.** Fig. 6c y-range 0.48-0.62 makes a change of a few per cent look steep. (F10, minor)
- [x] `jsr-paper/main.tex:448` **Shorten labels (stage and spacing), enlarge markers, drop the title, share the found-share style with Fig. 3c..** Fig. 11 is busy. (F11, minor)
- [x] `jsr-paper/main.tex:215` **Legend inside c.** Fig. 3. (F12, minor)
- [x] `jsr-paper/main.tex:442` **Show the mean counts in the panel titles or drop counts from titles..** Fig. 9 titles give one design's counts (1159, 291) while the text gives means (1140, 287). (F13, note)

Status after the redesign: all thirteen findings acted on in their own commits (trailer Proef-Finding). F1 was done in part (panel d removed, panel a enlarged; no new row of numeric panels). F13 kept as is: the panel titles give the counts of the drawn design, which match the stored tables, and the caption says the text gives means. The paper now has seven main figures; the level-by-level limit is Fig. S1 of the supplement. Figures are drawn by simulations/50_paper_figures.py with simulations/paper_style.py at 88 or 180 mm, 600 dpi.

## Feedback

### Proposed arc
1. Fig. 1 (fig:overview): Geometry sets reach, edge cost and the meaning of an empty scan (hook)
2. Fig. 2 (fig:curves) + Fig. 7 (fig:exclusion): Hit probability by radius and dimension, and the limit it implies after a scan without a hit (mechanism)
3. Fig. 3 (fig:sizeshape): Shape matters beyond area (mechanism)
4. Fig. 4 (fig:staged): How a staged search spends its sites (mechanism)
5. Fig. 5 (fig:ratiolaw) + Fig. 6 (fig:rimsine) b,c: Cost of a staged search: area ratios plus the rim (evidence)
6. New: sites chosen by posterior variance + Fig. 8a: Variance-driven sites and free placement against the bound (evidence)
7. Fig. 9 + Fig. 10 + Fig. 11 (measured maps): Three measured maps replayed, with pieces found against area (application)
8. Fig. 8b (levels): Limit after a scan without a hit for each level of a nested design (supplement)

### Figure 1
Panel a carries the paper on its own and is the strongest image in the set. Panels b-d are small, use other colours for the same ideas, and d repeats Fig. 8a, so the figure reads as a contents page rather than one claim. Suggested: Panel a enlarged, with one row of three panels below that each carry a number: the hit curve with the exact range, a staged search with its saving, and the limit after a scan without a hit. Claim for it: "Before the first measurement, the geometry of the sites fixes the chance of reaching a feature, the sites a staged search spends on its edge, and how many features a scan without a hit leaves possible."

### One style for all figures
- One font (Inter or the journal's Helvetica-like sans), drawn at final size: 7-8 pt for labels and ticks, bold 9 pt panel letters, no titles inside panels where the caption says it.
- Final widths: single or double column of J. Appl. Cryst., drawn at that width so that print size equals design size.
- Fixed colour roles: one sequential ramp for nesting levels and dimensions (with a dark enough light end), one colour for 'measured at this level', grey for 'measured earlier', light grey for 'skipped', red for rim, and two categorical colours for comparisons (blob/streak, crowded/isolated).
- Plain tick labels (100, 1000), 'r_P' with roman P everywhere, the paper's terms in axis labels.

### What each figure needs, in brief
- Fig. 1: enlarge (a), replace (b)-(d) by a numeric strip; (d) repeats Fig. 8a.
- Fig. 2: merge with Fig. 7; darker light end; label the exact range.
- Fig. 3: legend inside (c); roman 'eff'; (c) moves to the measured-maps figure.
- Fig. 4: keep; adopt the shared colours; it is the clearest mechanism figure.
- Figs 5 and 6: one cost figure; legend off the data in 5a; tighter y-range in 5b; 6a as a zoom or to the SI; label the dashed lines in 6b.
- Fig. 7: into Fig. 2; 'scan without a hit', not 'null scan'.
- Fig. 8: (a) to a new Section 3.6 figure with the variance-driven sites; (b) to the SI.
- Figs 9-11: one measured-maps figure, a row per map, same colours and scale bars, then the found-share panels.

### Before redrawing
The figures are drawn by the study scripts in simulations/. Redrawing means one shared style module and edits to those scripts, then rerunning the plotting parts from the saved tables. The journal column widths and the author's choice of arc decide the layout, so they come first.
