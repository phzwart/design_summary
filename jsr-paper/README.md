# jsr-paper

Working directory for the manuscript "Detection limits and staged search for nested features in probe-based imaging", aimed at Journal of Synchrotron Radiation.

| File | Holds |
| --- | --- |
| `main.tex` | Manuscript source |
| `references.bib` | Bibliography, built from Crossref records |
| `supplement.tex` | Supporting information: studies S1 to S14 and the reading status of the references |
| `figures/` | The three figures |
| `iucrjournals.cls`, `iucr.bst`, `harvard.sty` | IUCr journals template files |
| `Makefile` | `make` builds both PDFs |

## Status

- The source uses the IUCr journals class (`iucrjournals.cls`, with `iucr.bst` and `harvard.sty`, from the template package of IUCr Journals), which sets line numbers, spacing, the synopsis and the reference style.
- Funding, the conflict-of-interest statement and the ORCID are placeholders for the author to fill in.
- Dagger marks are switched off (`\nr` is empty in the preamble). Which sources have been read in full is tracked in `papers/INDEX.md`.
- All results are simulated. A replay on measured beamline data and a sinogram-space simulation for scattering tomography are open.

## To do before submission

1. Fill in funding, conflict-of-interest statement and ORCID.
2. Read the marked sources in full; first Thompson (1990), Torquato, Lu and Rubinstein (1990), ASTM D6982-22 and Niederreiter (1988).
3. Add a demonstration on measured data.
4. Rework the prose in the author's voice.

- `main-twocolumn.tex` and `main-twocolumn.pdf`: the same text in the older IUCr class (`iucr.cls`, option `s` for JSR, no `preprint` option), which gives the two-column journal layout. Generated from `main.tex` by `make_twocolumn.py`; edit `main.tex` only and regenerate. The class and the preamble fixes come from the Selling-closure manuscript in phzwart/agentsg.
