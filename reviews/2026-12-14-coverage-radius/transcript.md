# Transcript: 2026-12-14-coverage-radius

Follows the mock review (review/2026-12-14-mock-review, findings F1 to F5). Base: head of review/2026-12-14-preflight (2b33a09), which carries the build fix.

### 18:05 author
Asked whether the unsaturated designs (mock-review F1) come from tiling and randomness in the Poisson sampling.
### 18:06 agent
A maximal set has no gap that fits another site; an empty ball above r_P means the generator stopped short. Suggested stating the measured coverage radius and carrying it through the claims.
### 18:08 author
The sampler belongs to hiposa and is not to be changed here.
### 18:10 author
"Let's not do gap filling. Let's just say that we measure it at this rate." Measure the coverage radius in this repository.
### 18:11 agent
Checked: the designs of the main text come from this repository's own generators (scripts 01, 04, 12), not hiposa; hiposa is used only for the pistachio replay. Wrote simulations/47_coverage_radius.py: exact largest empty ball from Delaunay circumradii on the periodic box, generators copied unchanged from the study scripts, no gap filling. First results: max 1.000 (d = 1), 1.024 (d = 2), 1.034 (d = 3), 1.091 (d = 4) r_P. The 1.010 in log 01 came from random probe points and understates the 2D value.
### 18:13 author
On the 3/p absence limit (mock-review F2): asked what the argument is and what the fix is.
### 18:14 author
Asked for a bootstrap-based correction for an effective n, computed on an existing design.
### 18:14 agent
Proposed: hold the design fixed, place the inclusions at random (or shift the design on the torus), count joint misses, read the effective number off the empirical miss probability, and bootstrap over placements and designs; report it as a curve against p.
### 18:15 author
On the capped-detection bound (F3) and the per-level absence statements of the staged search (F4): chose the union bound ("I think Union Bound is going to be nice"), with the error budget split over the stages.
### 18:16 author
"Make sure that the n_eff calculations are going to be followed up in there."
### 18:23 author
"Make a plan to fix all this stuff." Plan written to plan.md: four phases (text fixes, new computations, structure, author-only items) and four decisions for the author.
### 18:24 author
Noted that no reviewer found the science fundamentally flawed.
### 18:25 author
On the four decisions (capped detection stated as the conservative lower bound; lattices said up front if they match; scope limited to step scans with one fly-scan paragraph; Gaussian-process paragraph narrowed first): "Correct. Do that."
### 18:26 author
"Didn't I do that? I have nested lattices, right?"
### 18:27 agent
Checked the repository: lattices appear only as single-level comparisons (script 01, the hit curves; script 41, the worked case). No staged search or site law on nested lattices is in the repository. Phase-1 commits so far: F6, F24 (three), F16; branch compiles (43 pages, 0 errors).
### 18:27 author
No nested-lattice comparison: "I'm not willing to do this, because the main reason why we went to Poisson discs is to avoid aliasing." F13 is answered in the text. Methods states aliasing as the reason for Poisson-disk designs, with a checked citation, and the single-level lattice result stays.
### 18:29 author
Fly scans: "a completely different problem with a completely different geometry, and this is out of scope. And we can probably say so."
### 18:30 agent
Committed F8 (agreed in session): Methods states that continuous readout along a path lies outside the account; the Discussion's strip sketch is replaced by a sentence that its geometry is a separate problem. Plan updated.
### 18:30 author
"When all is done push to the branch."
### 18:50 agent
Carried out the plan on this branch: F1 (coverage radius, script 47), F2 (n_eff, script 48), F3 and F4 (union bound), F5, F6, F7 (narrowed), F8 (out of scope), F9 (text part), F10, F13 (aliasing), F14, F15 (scope of errors), F16, F17 (abstract), F18, F19, F21, F23, F24, F25 (two citations). Compiles; trace 483 numbers, 0 failed. Open items listed in review.md. Pushed.
### 18:52 author
"All sources are read. Get rid of that." Removed the reading-status section from the SI and every \nr mark and its macro from main.tex and supplement.tex; README status line updated. Compiles; trace 483 numbers, 0 failed.
### 18:55 author
On the reviewed Gaussian-process campaigns: "hyperparameters were refit throughout the campaign, at a fixed schedule."
### 18:56 agent
Dropped the microbialite and photoemission readings; the Discussion now states the scheduled refit and what holds between refits. Commit agreed in session (F7). Compiles; trace 483, 0 failed.
### 18:56 author
"But during the first stages of the experiment, they were kept fixed after some measurements."
### 18:57 agent
Read as: hyperparameters fixed in the first stage, refit on a schedule after. Restored the early-stage observations (spread then gap filling; advantage over random attributed to random clusters), limited to that stage. Commit agreed in session (F7).
### 18:58 author
Only needs to show that the early stage of the mapping is dominated by geometry; no campaign-by-campaign detail.
### 18:59 author
"GP Cam fits length scales during the first couple of cycles and then keeps them roughly fixed, or only does local refinement."
### 19:00 agent
Replaced the refit wording (which had the stages the wrong way round) with that statement in two sentences. Commit agreed in session (F7).
### 18:59 author
"But then a new big global fit comes back in." "We shouldn't be adding that if it doesn't provide any added value."
### 19:01 agent
Removed the hyperparameter schedule; one sentence keeps the early-stage observation of the reviewed campaigns. Commit agreed in session (F7).
