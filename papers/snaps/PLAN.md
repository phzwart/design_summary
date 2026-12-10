# Plan: source snaps for the manuscript

For each source cited in `jsr-paper/main.tex` (or in the technical report) whose PDF is in `papers/`:

1. State, in one sentence, what the manuscript or report says about the source (the claim).
2. Find one passage in the source that supports the claim and quote it exactly, in fewer than 15 words.
3. Emit a pygrits graph with three nodes: the quote (`how: quote`, source URI and SHA-256 of the PDF read, `oa:TextQuoteSelector`), the claim (`how: derived`, with a rationale), and a `support` activity that uses both.
4. Check that the quote occurs verbatim in the text extracted from the PDF, and validate the graph with pygrits.

A claim that the source does not support is reworded in the manuscript first; the snap records the reworded claim.
