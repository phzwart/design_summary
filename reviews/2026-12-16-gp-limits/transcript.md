### 20:50 author
Asked whether the paper explains what is possible and what is not, and why Gaussian-process (GP) campaigns work.
### 20:51 agent
Answered: the limits (coverage bound before the first hit, coarsest-level floor, null-scan limit, "every saving below the coverage limit is paid for by a prior") are in the paper but scattered, and absent from the abstract. The GP section explains the early, variance-driven stage as geometry, but not what a GP adds once measured values enter. Proposed four edits: abstract sentence, one Discussion place that collects the limits, a kernel-to-spacing statement in the GP section, and wording of the prior claim as following from the bound.
### 20:53 author
"Yes, and make it more proper in terms of what the GP brings later on, cite only standard results. Make it easily findable as part of discussion or whatever is best."
### 20:55 agent
Branch review/2026-12-16-gp-limits from main eabfd1c. Citations checked in OpenAlex: Rasmussen & Williams (2006), Wendland (2004), Srinivas et al. (2012), Kanagawa et al. (2018). A level-set-estimation paper (Gotovos et al., IJCAI 2013) has no DOI and is left out.
### 21:10 agent
Committed F1 abstract (2f134c2), F2 Discussion subsection with four new bibliography entries (16a0c0f), F3 GP section (2a266d5), F4 scope (0202920). The class's harvard citations take no page argument; F2 fix commit a33e50d drops the section pointers from the citations (they are in the receipts). Compiled: main 18 pages, supplement 14, 0 undefined; trace 482 numbers, 0 failed.
