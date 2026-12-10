# snaps

pygrits evidence records, one JSON-LD graph per source (`<bibkey>.jsonld`). Each graph holds a short exact quote from the source (with the URI and SHA-256 of the copy read), the claim the manuscript or report makes about the source, and a `support` activity that links the two.

- `PLAN.md`: the procedure followed; its SHA-256 is the `prompt_digest` of every graph.
- `build_snaps.py`: writes the graphs, checks that each quote occurs verbatim in the PDF text, and validates with pygrits (github.com/phzwart/pygrits, v0.6.2).
- `context.jsonld`: the pygrits term map, copied so the graphs resolve on their own.

Built so far: the seven sources with an arXiv copy. The other open copies sit on hosts this build environment could not reach; drop their PDFs into `papers/`, add an entry to `SNAPS` in the build script, and run it again.
