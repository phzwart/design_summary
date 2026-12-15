## Summary
On request, a table of symbols as Table 1, placed at the head of Methods (Setting and definitions), with one sentence pointing to it. It lists 37 symbols in six groups that follow a campaign, each meaning taken from the place where the paper defines the symbol. Nothing is renamed and no number is added. The paper compiles with latexmk -pdf main.tex (18 pages in the journal layout, table on page 4, 0 errors), and the trace script checks 483 numbers with none failing.

## Action items
- [x] `jsr-paper/main.tex:90` **Read Table 1 and accept or reject it.** One commit, 5a78a57.
- [ ] `jsr-paper/main.tex:295` **Consider spelling out 's the share above' where s is defined.** The table already does: the share of band sites not measured at a coarser level.

## Feedback

### What is in the table
Domain and design (d, V, N, lambda, r_P, rho, g, D_l, r_l, k, r_eff); feature and count (S, |S|, K, mu, b_2, G, c_D); probe and detection (B, f, eta, q, o, phi, o_0, beta, P_hit, P_find, p); staged search and rim (t(l), w_rim, s, N_rim,l, L, kappa); scan without a hit (n, n_max, alpha, alpha_l, n_eff); time (N_full, N_staged, t_d, t_f, t_m, t_r, n_s).

### Numbering
The table is the first float in the paper and takes number 1; the other tables move up by one through their labels, with no reference changed by hand.
