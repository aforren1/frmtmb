# Short check 2: lane gratia, fix round 1

Previous review: `dev/reviews/2026-11-30-gratia-short.md` (FIX). Scripts
and logs: `dev/reviews/gratia-short2-*`. I installed gratia 0.11.2 again
into `dev/gratia-rev-lib/` and deleted it after the runs. Neither
`dev/gratia-rev-lib/` nor `dev/gratia-0112-lib/` exists now.

## Verdict: FIX (one clause of text)

The five fixes are in place, and the new factor test is sound. One
sentence of the new text is still false, and I measured it. That
sentence is in the NEWS bullet, in the `frm_curve()` roxygen and in the
`curve_sim_crit()` roxygen. No code or test change is necessary. After
the fix, render the Rd again. Do not run the suites again.

## What I confirmed

- I tested the new description of gratia 0.12.1 ("the smooth plus the
  uncertainty in the overall mean, every other column at its column
  mean") on six fits beyond the fixture, with nsim 100000
  (`gratia-short2-cases.txt`). `z` is (frmtmb - gratia) / (sqrt(2)
  mcse). `se_rel` is the largest relative difference between gratia's
  `.se` and the SE of that design.

  | fit | nCons | text design | smooth alone | whole predictor |
  |---|---|---|---|---|
  | `s(x) + s(z)` | 1 | z = -1.4, se_rel 0 | +1.6 | -15.4 (z = 0.5) |
  | `0 + fac + s(x)` | 1 | -0.5, se_rel 0 | +0.2 | -2.3 |
  | `0 + s(x)` | 1 | -0.9, se_rel 0 | -0.9 | -0.9 |
  | `s(x, by = fac)`, `s(x):faca` | 1 | -2.0, se_rel 0 | -0.7 | -2.8 |
  | `s(x) + offset(log(o))` | 1 | -1.0, se_rel 0 | +1.4 | -1.0 |
  | `s(x, by = w)`, numeric `w` | **0** | **+20.8**, se_rel 0.42 | **-0.5**, se_rel 0 | **+20.8** |

  The text is right for centered smooths. That includes intercept-free
  fits, two smooths (the other smooth's column means are 2e-16),
  factor-by smooths and offsets. An offset has no column, so it leaves
  the critical value unchanged.
- The factor test is stable. The lane's 20-seed sweep gives z_cm from
  -1.85 to 2.12 and z_b from 10.83 to 14.38, against a bound of 4. Both
  assertions fail on all 20 seeds on 0.11.2. The test has
  `skip_on_cran()`. With `NOT_CRAN=false` on 0.12.1 the file gives
  pass=10, skip=2 ("On CRAN") and fail=0. It skips both 1e5-draw tests
  and nothing else.
- `label =` carries the note (`gratia-short2-tests.txt`). On 0.11.2 the
  file gives 13/4, and each of the four failures reads, for example,
  "Expected |whole - gratia| (needs gratia >= 0.12.1) < `tol`". On
  0.12.1 it gives 17/0. testthat 3.3.2's `expect_lt()` formals are
  `object expected label expected.label`, so `info =` is not available,
  as the lane says.
- No other doc states the old relation. A grep of R/, man/, vignettes/,
  tests/, the extensions' R/ and vignettes, and NEWS.md for
  "smooth-only", "whole predictor" and "full predictor" finds only the
  new text and lines that are not about gratia. `spline-history.Rmd` is
  frozen history, which is correct. The stale `test-difference.R` name
  is fixed. The changed lines have no em dashes and no line over 80
  columns.

## Findings

1. MEDIUM. The text says "on a fit of an intercept and one smooth that
   is the whole linear predictor, and this simulation reproduces
   gratia's critical value". This is false for a smooth without a
   centering constraint. `smooth_uncertainty_design()` adds the column
   means only when `attr(smooth, "nCons") > 0`. A smooth with
   `nCons = 0`, such as `s(x, by = w)` with a numeric `w`, gets no mean
   term, so gratia draws the smooth alone over the smooth's own SE.
   Measured on `yw ~ s(x, by = w, k = 10)` (an intercept and one smooth):
   gratia gives 2.8493. The smooth alone gives 2.8452 (z = -0.5). The
   whole predictor, which is also the design that the text describes,
   gives 2.9803 (z = +20.8).

   The same sentence is in `NEWS.md` ("On a fit of an intercept and one
   smooth this is the whole linear predictor ... agree"), in `R/curve.R`
   and so `man/frm_curve.Rd`, and in `R/curve-cov.R` ("that is the
   whole predictor only on a fit of an intercept and one smooth").

   Fix: qualify the smooth as centered. For example, after "the
   uncertainty in the overall mean", add: "for a smooth with a centering
   constraint. A smooth without one, such as `s(x, by = w)` with a
   numeric `w`, gets no mean term, and gratia then draws the smooth
   alone."

2. LOW, optional. "Every other column of the model" is true only for a
   single-predictor family. For a multi-predictor mgcv family, such as
   `gaulss()`, gratia keeps only the columns of the smooth's own linear
   predictor (`lss_eta_index()`). I did not measure this case. To be
   exact, write "every other column of that linear predictor".

3. LOW, optional. In `man/frm_curve.Rd`, the last sentence of the gratia
   paragraph ("divided the smooth's deviation alone by that standard
   error") has no antecedent for "that standard error" in the paragraph.
   Write "by the standard error of the whole predictor". The sentence
   also names `test-curve-gratia.R`, which is not installed with the
   package. "On the test fit" is enough, as in NEWS.
