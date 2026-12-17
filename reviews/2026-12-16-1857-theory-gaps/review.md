## Summary
A hunt for places where the theory and the simulations or maps part ways and the paper does not say why. Four are salient. The rim per unit length falls where a boundary curves on the scale of a few site distances, and that one effect accounts for three results now reported apart: the site law's trend, which follows the area ratio per stage and not the number of stages; the per-shape rim below the band form; and the band form's overprediction on the measured maps. The matched binomial's largest errors are all underestimates near saturation, with every site measured, and no mechanism is given. The planning procedure multiplies level probabilities while the appendix says the product is no bound. The claim that the loss of the staged search has one source does not hold for one of the strategies in the same table. Smaller items follow. No text was changed: these are findings for the author.

## Action items
- [ ] `jsr-paper/main.tex:340` **Explain the rim's dependence on curvature: it accounts for the site-law trend, the per-shape rim and the map overprediction.** (major, F1)
- [ ] `jsr-paper/main.tex:194` **Give the mechanism of the matched binomial's underestimate near saturation (0.65 to about 1 r_P, every site measured).** (major, F2)
- [ ] `jsr-paper/main.tex:446` **Reconcile the product of level probabilities in the planning procedure with the appendix's 'no bound'; simulate or argue the worked two-level case.** (major, F3)
- [ ] `jsr-paper/main.tex:331` **Restrict 'the loss has one source' to the refine-one-finer strategy and name the connectivity loss of t(l) = l (0.37 against 0.45).** (minor, F4)
- [ ] `jsr-paper/main.tex:219` **State that -ln(1-P) is safe only while G <= 1, as for every shape tested.** (minor, F5)
- [ ] `jsr-paper/main.tex:257` **Replace 'has no proof' with the argument the paper's own forms give.** (minor, F6)
- [ ] `jsr-paper/main.tex:335` **Predict, or say plainly that nothing predicts, the staged find probability under weak detection (0.36, 0.06).** (minor, F7)
- [ ] `jsr-paper/main.tex:211` **Give the reason the Poisson-disk advantage narrows with dimension.** (note, F8)
- [ ] `jsr-paper/main.tex:257` **Connect the 1.23 variance excess to design size and the Jensen term, so it no longer reads against line 383.** (note, F9)
- [ ] `jsr-paper/main.tex:445` **Fix 0.42 (0.40 against 1.03 r_P) and 'maximal' in the caption of Fig. 2.** (minor, F10)
- [ ] `jsr-paper/main.tex:353` **Explain why the measured share of new rim sites lies above 1 - 1/k^2.** (note, F11)

## Feedback
### The rim and curvature (F1)
Effective rim constant per stage, from the site-law runs: 0.68 to 0.71 at area ratios 4 to 6.35, 0.79 to 0.85 at 8 to 256. Two stages of ratio 4 give 0.962 of the law, as low as four stages of ratio 4 (0.953), so the trend belongs to the ratio. At a ratio a the shape is sqrt(a) site distances in radius; the closed-shape benchmark shows the band form overstating the rim most for discs of radius 0.5 to 1 site distance (measured over predicted 0.87 to 0.96) and for a tight 3:1 ellipse (0.80). The map levels with the largest overprediction (1.46, 1.38 on the microbialite) are those built of small pieces. A rim constant that depends on the curvature radius in site distances would join these, and the optimal stage ratio should be rechecked with it.

### The matched binomial near saturation (F2)
All errors above 0.02 are underestimates at f = 1, at 0.65 to 0.95 r_P in two dimensions (largest 0.048 at 0.80 r_P). The binomial cannot represent a design that covers the domain; thinning removes the covering, which is why the error falls below 0.002 for f <= 0.2.

### Products of level probabilities (F3)
The worked two-level case gives 0.87 from 0.93 x 0.93. The appendix denies that such a product is a bound. One simulation of the worked case, or an association argument, would settle which way the product errs.

### Weak detection in the staged search (F7)
Gate by gate, the outer shape is found in 0.746 and 0.434 of campaigns (q = 0.5, 0.25) and the later gates pass in about 0.49 and 0.14 of those. A product over triggering levels of 1 - E[(1-q)^K_l] is a natural predictor to test against 0.36 and 0.06.

### Not checked
Section 3.6 (sites chosen by posterior variance) and the pistachio piece analysis read as consistent and were not tested further. The paper was not compiled; no TeX source changed.
