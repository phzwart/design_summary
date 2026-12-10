# jsr-paper

Working directory for the manuscript "Detection limits and staged search for nested features in probe-based imaging", aimed at Journal of Synchrotron Radiation.

| File | Holds |
| --- | --- |
| `main.tex` | Manuscript source |
| `references.bib` | Bibliography, built from Crossref records |
| `supplement.tex` | Supporting information: studies S1 to S14 and the reading status of the references |
| `figures/` | The three figures |
| `Makefile` | `make` builds both PDFs |

## Status

- The source compiles with a generic article class. The IUCr class (`iucrjournals.cls`, `iucr.bst`, from `latextemplate.zip` on the IUCr Journals site) is not in this directory yet; once it is added, the preamble, title block, synopsis and bibliography style are to be moved to its macros.
- A dagger after a citation marks a source cited from its record or abstract. The macro `\nr` in the preamble removes the marks.
- All results are simulated. A replay on measured beamline data and a sinogram-space simulation for scattering tomography are open.

## To do before submission

1. Apply the IUCr template.
2. Read the marked sources in full; first Thompson (1990), Torquato, Lu and Rubinstein (1990), ASTM D6982-22 and Niederreiter (1988).
3. Add a demonstration on measured data.
4. Rework the prose in the author's voice.
