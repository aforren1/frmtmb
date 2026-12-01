# Short check: lane gratia (round of 2026-11-22)

Worktree `frmtmb-wt-gratia`, branch `wt-r85-gratia`, base 00c68f48.
Reviewer scripts and logs: `dev/reviews/gratia-short-*`. gratia 0.11.2
was installed from `dev/gratia-src/gratia_0.11.2.tar.gz` into
`dev/gratia-rev-lib/` (`lib =` explicit) and that library was deleted
after the runs.

## Verdict: FIX (text only)

The diagnosis, the decision not to change code, and the new test are
correct. I reproduced each of them. One user-facing claim is false
outside the test fixture: the NEWS bullet and the two roxygen blocks say
that gratia 0.12.1 draws "the whole linear predictor", and that
`frm_curve()` and gratia now agree. That is true only when the smooth is
the only term besides the intercept. Fix the text. No code change and no
new run of the suites is necessary.

## What I confirmed

- Claim 1, at the code level (`gratia-short-dump.txt`). In 0.12.1,
  `confint.gam()` calls `smooth_estimates(interval = "simultaneous",
  overall_uncertainty = TRUE)`. Then `add_smooth_intervals()` calls
  `smooth_uncertainty_design()`, which starts from `model$cmX` (the
  column means) and replaces the smooth's columns with `PredictMat()`.
  Then `simultaneous_intervals()` divides `X b` by `.se`. In the 0.11.2
  source, `sim_interval()` computes `Cg %*% t(buDiff[, para.seq])` over
  `data[[".se"]]`. Also, `.se` equals the design's own SE to 6.7e-16 on
  a factor fit, so the construction is self-standardized.
- Claim 2, at the code level (`gratia-short-probe-0121.txt`,
  `gratia-short-probe-0112.txt`, fixture, nsim 100000). gratia 0.12.1
  gives 2.9603 and 2.9625 (seeds 1 and 2), and 0.11.2 gives 2.7374 and
  2.7420. Arm C (whole predictor over its own SE) gives 2.9568, arm A
  (old construction) 2.7376 and arm B 2.9746. In both runs, every
  package except gratia came from the same library.
- Claim 3. `frm_curve()` `.crit_sim` = 2.96346 on the fixture. The only
  caller of `curve_sim_crit()` is `curve_assemble()`, which passes the
  same `Sigma` and `se` for the value, the derivative and the contrast
  paths. A derivative and a difference have no intercept, so the change
  in gratia does not apply to them. No test compares a simultaneous
  derivative or difference band with gratia.
- Claim 4. `curve_se()` clamps the coefficient part and `extra_var`
  separately and sets the lost and nonestimable rows to NaN and NA.
  `Sigma` is the unclamped `C V C' + E`. So `div` is not always
  `sqrt(diag(Sigma))`, and the new rationale is correct.
- Claim 5 (`gratia-short-tests.txt`). On 0.12.1, `test-curve-gratia.R`
  gives 14/0. On 0.11.2, it gives 12/2 (both new assertions fail).
  `test-curve-difference.R` gives 71/0, `test-curve-deriv.R` 48/0 and
  `test-codemeta.R` 4/0 on 0.12.1. `test-curve-difference.R` also gives
  71/0 on 0.11.2. The negative assertion has a margin of about 8.6 times
  its tolerance (0.22 against 0.0257). The tolerance of
  4 sqrt(2) mcse is a 4-sigma bound on the difference of two
  independent quantile estimates.
- The 0.12.1 formals: `derivatives.gam(eps = NULL)` (0.11.2: `1e-07`),
  and `difference_smooths.gam(group_means = FALSE)` in both versions.
  The rewritten eps comments are correct.
- codemeta.json. The new `"version": ">= 0.12.1"` has the same key order
  and form as the drmTMB, posterior and testthat entries that codemetar
  wrote. `test-codemeta.R` passes.
- The changed lines have no em dashes, no British spellings and no line
  over 80 columns. The NEWS bullet has no lane names, no `dev/` paths
  and no frmtmb version numbers.
- No code needs version gating. frmtmb's R/ code does not call gratia.
  frmtmb.sample registers a method only on
  `gratia::posterior_samples()`, whose signature did not change.

I did not run the full suites, the three-order sessions or R CMD check
(claim 7) again. The change touches no code path, so the files I ran
again are the ones that can move.

## Findings

1. MEDIUM. The NEWS bullet and the docs say "whole linear predictor"
   and that the two critical values "now agree". This is false for a fit
   with any other term. gratia 0.12.1 keeps every column except the
   smooth's at its column mean, `model$cmX`. `frm_curve()` evaluates the
   predictor at the covariates in `newdata`. Measured on
   `y ~ fac + s(x, k = 10)`, with `fac` 80/20 ("b" has a column mean of
   0.2125) and nsim 100000 (`gratia-short-probe-0121.txt`):

   ```
   FAC column-mean design crit=3.00551 gratia=3.00086 diff_in_sqrt2mcse=0.7
   FAC newdata fac=a whole-predictor crit=2.98659 gratia=3.00086 diff_in_sqrt2mcse=-2.2
   FAC newdata fac=b whole-predictor crit=2.92102 gratia=3.00086 diff_in_sqrt2mcse=-11.5
   FRM factor fit fac=b crit_sim=2.92315 gratia=3.00086
   ```

   For a factor, no `newdata` reproduces gratia's design, because a
   column mean of 0.2125 is not a level. The kind of construction is the
   same (one covariance, intercept included, each draw divided by its own
   SE), but the numbers agree only on a fit whose only other term is the
   intercept. Affected text:
   - `NEWS.md`: "It now draws the deviation of the whole linear
     predictor, intercept included" and "so the two simultaneous
     critical values now agree".
   - `R/curve.R` (`man/frm_curve.Rd`): "this simulation reproduces
     gratia's critical value inside its Monte Carlo error". This was
     already too general before the lane, but the lane rewrote it.
   - `R/curve-cov.R`, `curve_sim_crit()` roxygen: "from the whole
     predictor's deviation and standard error".

   Recommended fix: say that gratia draws the smooth plus the
   uncertainty in the overall mean, with the other columns at their
   means. Say that on a fit of an intercept and one smooth this is the
   whole predictor, so the two critical values agree there.

2. LOW. NEWS: "The tests that compare with gratia need gratia 0.12.1 or
   later". Only "the max-deviation simulation is gratia's" needs it.
   `test-curve-difference.R` passes 71/0 on 0.11.2, and the derivative
   test sets `eps = 1e-7` itself. Also, "about 7 percent smaller" is a
   number from the test fit (A/C = 0.926), but the bullet does not say
   so. Recommended: "on the test fit".

3. LOW. If gratia is older than 0.12.1, the test fails with
   `abs(mine$crit - theirs) < tol` and does not say that gratia is too
   old. A skip with `minimum_version` is not the right fix: testthat's
   "Installed gratia is version ..." skip does not match
   `.github/scripts/skip-gate.sh`, so it could hide the test on CI. Add
   `info = "needs gratia >= 0.12.1"` to the two `expect_*()` calls. The
   Suggests floor already makes R CMD check refuse an old gratia.

4. LOW. The positive assertion passes for arm B (smooth-only deviation
   over its own SE, 2.9746): |B - gratia| = 0.012 to 0.014, which is
   less than the tolerance of 0.026. The lane records this limit in its
   findings. The test comment says that "the comparison above can tell
   the two constructions apart", but it does not say that the two are A
   and C, and not B. Add one clause.

5. LOW, from before the lane but in a paragraph about gratia that the
   brief asked the lane to check. `R/curve.R:96` (and so
   `man/frm_curve.Rd`) says "On the fixture `test-difference.R` uses it
   is 0.52 away". The file is `test-curve-difference.R`. The lane
   corrected the same stale-name defect in two test comments.

## Not findings

- `extensions/frmtmb.survival/vignettes/articles/spline-history.Rmd`
  says that gratia standardizes a smooth-only deviation. The article
  holds the NEWS of frmtmb.spline 0.10.2 unchanged, as history, and the
  statement was true of gratia at that time. Leaving it as it is is
  correct.
- The `R/curve-deriv.R` header and the renamed test titles are accurate
  for both versions.
