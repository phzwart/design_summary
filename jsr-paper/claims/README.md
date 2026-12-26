# Machine-readable claims

The argument of the paper as data: 22 claims, each with a verbatim quote from the paper, its caveats, the data and code behind its numbers, and the claims it supports or limits.

| File | Content |
|---|---|
| `claims.yaml` | The claims, written by hand. Edit this one. |
| `sources.yaml` | The papers on which a claim is built, with the passage that carries it, or marked open. |
| `CLAIMS.md` | Everything in readable form. Generated. |
| `claims.mp.jsonld` | The argument as a [micropublication](http://purl.org/mp): claims, support, qualifiers, data, methods. Generated. |
| `claims.grits.jsonld` | The evidence as a [pygrits](https://github.com/phzwart/pygrits) bundle: every quote with its place in the source and the hash of the file. Generated. |
| `background.yaml` | The other cited papers, with the passage that carries the citation, or marked open. Same rules as `sources.yaml`. |
| `CITATIONS.md` | Every citing sentence with the passage behind it, and the list of works still open. Generated. |
| `citations.grits.jsonld` | The same as a pygrits bundle. Generated. |

Both graphs use the same identifiers (`claim:`, `evi:`, `data:`, `script:`) and join when loaded together as RDF.

Rebuild after a change to the paper, with `main.tex` committed: `python jsr-paper/claims/build_claims.py`. With `--check` it only compares. A quote that no longer occurs word for word in `main.tex` stops the build.

A claim that limits another is written as `mp:qualifies`, and so is a claim that reads the result of a cited paper in a new light (`reframes`); such a paper does not count as support. No claim of the paper disputes a cited result, so `mp:challenges` is not used. Two properties are added to the vocabulary, `gms:role` (main, step, evidence, side, observation) and `gms:basis` (proven, simulated, measured, cited, conjectured). The plain wording of each claim restates its quotes and is not part of the paper. In the pygrits plan, `prompt_digest` is the hash of `claims.yaml` and `schema_digest` that of the pygrits schema.

Every citation in the paper is linked to a passage of the cited work by `python jsr-paper/claims/build_citations.py`, also with `--check`. A work cited in `main.tex` without an entry stops the build.

Copies of the cited papers go in `sources/` as `<key>.pdf` or `<key>.txt`. They stay out of git; only the short quote, the address and the hash are stored. arXiv can regenerate a PDF, which changes its hash.
