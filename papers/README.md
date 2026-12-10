# papers

Drop the PDFs of the cited sources here, named `<bibkey>.pdf` as listed in `INDEX.md`.

- `INDEX.md`: every reference of the manuscript with its DOI link, file name and reading status.
- `*.pdf`: kept local. PDFs in this folder are ignored by git, since the repository is public and most publisher licences do not allow redistribution. Remove the rule in `.gitignore` for open-access papers you want to commit.
- `snaps/`: reserved for pygrits evidence records, one JSON-LD file per source, that tie each claim made about a source in the manuscript to a short quoted passage and its DOI. These can be part of a release without the PDFs.
