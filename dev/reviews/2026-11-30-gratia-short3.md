# Short check 3: lane gratia, fix round 2

Previous reviews: `2026-11-30-gratia-short.md` (FIX) and
`2026-11-30-gratia-short2.md` (FIX). This round changed only text. I
checked the diff of `NEWS.md`, `R/curve.R`, `R/curve-cov.R` and
`man/frm_curve.Rd` against my measured cases
(`gratia-short2-cases.txt`) and against gratia's code. I ran one new
probe, `gratia-short3-gm.R`, because the contrast-section number had
not been measured on gratia 0.12.1.

## Verdict: SHIP

Each sentence that changed is now either measured or read directly from
gratia's code. No sentence claims more than the evidence shows, and no
sentence claims less than it shows.

## Sentence by sentence

- "For a smooth with a centering constraint ... the smooth plus the
  uncertainty in the overall mean, every other column of the smooth's
  own linear predictor at its column mean, divided by the SE of that
  same quantity." The design built from the column means matches
  gratia's `.se` exactly (se_rel 0) on all five centered fits. It is
  within 2.0 sqrt(2) mcse of gratia's critical value on each of them:
  two smooths, `0 + fac + s(x)`, `0 + s(x)`, a factor `by` and an
  offset. "The smooth's own linear predictor" agrees with gratia's
  `lss_eta_index()` restriction in `smooth_uncertainty_design()`, which
  I read but did not measure.
- "A smooth without a centering constraint ... gets no mean term, and
  gratia then draws the smooth alone." Numeric `by`: gratia gives
  2.8493 and the smooth alone gives 2.8452 (z -0.5, se_rel 0). This
  matches the `n_cons > 0` condition in gratia's code.
- "On a fit of an intercept and one centered smooth ... the two agree."
  On the fixture, `frm_curve()` gives 2.9635 and gratia gives 2.9603 or
  2.9625. With an offset, intercept and one smooth, z is -1.0. The word
  "centered" is needed, and it is correct.
- "With other terms they can differ" and "for a factor no `newdata`
  gives gratia's column means". "Can" is right: on two smooths the gap
  is -15.4, at fac = "b" it is -11.5, and with an offset it is -1.0, so
  some terms cause a difference and others do not.
- "They differ for a smooth without a centering constraint on a fit
  with an intercept, which this function keeps." Numeric `by`: the
  whole predictor gives 2.9803 against gratia's 2.8493 (z +20.8). The
  cause is structural: `frm_curve()` adds the intercept's variance and
  gratia does not. So "differ" is correct without "can".
- "gratia 0.11.2 and earlier divided the deviation of the smooth alone
  by the standard error of the smooth plus the mean term." The 0.11.2
  source (`R/smooth-estimates.R`, lines 350 to 363) builds its `.se`
  from the same `cmX` design under the same `n_cons > 0` condition. So
  "the smooth plus the mean term" is that version's SE. The 7 percent is
  A/C = 0.926 on the fixture, which is "one fit of an intercept and one
  smooth".
- Contrast section: "On one factor-by fit it is 0.52 away." I measured
  this on gratia 0.12.1 with the `test-curve-difference.R` fixture
  (`gratia-short3-gm.txt`). The largest gap between
  `group_means = TRUE` and `group_means = FALSE` is 0.5219, and that
  equals |coef(facB)|. This agrees with the sentence before it, which
  says that the default sets the parametric group columns to zero.
- `man/frm_curve.Rd` names no test file now. The `curve_sim_crit()`
  block is `@noRd`, so its mention of `test-curve-gratia.R` is correct
  for a reader of the source. The changed lines have no em dashes and no
  line over 80 columns.

## Note, not a finding

When a smooth carries `smooth$meanL1`, `smooth_uncertainty_design()`
divides the column means by it. "Held at its column mean" is then off by
that scale. None of the six fits I measured carries `meanL1`, and I know
of no ordinary `s()` term that sets it. The text does not need to cover
it.
