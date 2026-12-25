# jsr-paper

Working directory for the manuscript "The geometry of mapping in probe-based imaging", aimed at Journal of Applied Crystallography (directory name kept from the earlier target).

| File | Holds |
| --- | --- |
| `main.tex` | Manuscript source |
| `references.bib` | Bibliography, built from Crossref records |
| `supplement.tex` | Supporting information: studies S1 to S14 and the reading status of the references |
| `figures/` | The three figures |
| `iucr.cls`, `iucr.bst`, `harvard.sty` | IUCr class and bibliography style files |
| `Makefile` | `make` builds both PDFs |

## Status

- Funding, the conflict-of-interest statement and the ORCID are placeholders for the author to fill in.
- All cited sources have been read (author, 2026-12-14); the unread marks and the reading-status section are removed.
- All results are simulated. A replay on measured beamline data and a sinogram-space simulation for scattering tomography are open.

## To do before submission

1. Fill in funding, conflict-of-interest statement and ORCID.
2. Read the marked sources in full; first Thompson (1990), Torquato, Lu and Rubinstein (1990), ASTM D6982-22 and Niederreiter (1988).
3. Add a demonstration on measured data.
4. Rework the prose in the author's voice.


- Template: `main.tex` uses the IUCr class `iucr.cls` (option `s` for JSR), with the `preprint` option and line numbers, so `main.pdf` is in the single-column referee format; remove the option and the `\linenumbers` line for the two-column journal layout. The class, `harvard.sty` and the preamble fixes (full-width tables and figures, section spacing) follow the Selling-closure manuscript in phzwart/agentsg (`manuscript/submission/`). The earlier single-column version in `iucrjournals.cls` is in the git history (commit d7822c3 and before).
