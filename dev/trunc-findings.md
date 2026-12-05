# Lane trunc, round of 2026-12-03 (match brms 2.24.0)

Brief: `round-briefs/r087-trunc.md`, brms 2.24.0 items #1956, #1903,
#1899. Base: 51f65ffe, frmtmb 0.86.0. Logs are under `dev/trunc-out/`
(gitignored); every number below is pasted from them. Arms
(`dev/trunc-common.R`): `lane` = this worktree's build in
`wt-trunc-lib` with brms 2.24.0; `base` = rellib-r25 (0.86.0) with
brms 2.24.0.

## The truncation-bound convention (for lanes ppout and compois)

`trunc(lb = , ub = )` on a discrete response is the window
`lb <= Y <= ub`. Both bounds are INCLUSIVE. The normalizer is

    P(lb <= Y <= ub) = F(ub) - F(lb - 1)

and `trunc(lb = )` alone is `P(Y >= lb) = S(lb - 1)`. A bound `lb <= 0`
on a count is no truncation. A bound that is not a whole number is
refused by `frm()` ("a bound must be a whole number; got 0.2"). This is
`trunc_edges()` in `R/objective.R`. The fitted objective and the
pointwise log density that `log_lik()` of draws reads are one function,
`row_lpdf()`, so they cannot differ. On a continuous response the window
is `lb < Y <= ub`, `F(ub) - F(lb)`, the same number.

So for ppout: the epred and predict lower bound that matches the
likelihood is INCLUSIVE, `E[Y | lb <= Y <= ub]`, and a draw may equal
`lb`.

## Item 2 (#1903): ALREADY MATCHED

frmtmb has normalized by `P(lb <= Y <= ub)` on the tape and in
`log_lik()` since 0.72.0; brms's Stan code always did; brms 2.24.0's
`log_lik()` now does too. No change.

Evidence: `dev/trunc-1903.R`, seed 20261203, 120 rows, `y ~ x`, at
frmtmb's estimates; log `dev/trunc-out/1903-base.txt` (frmtmb 0.86.0,
brms 2.24.0). Each column is the difference from the hand-built
`sum log f(y) - sum log(F(ub) - F(lb - 1))` with stats' (or brms's)
p-functions. `tape` is `logLik(fit)`, `rows` frmtmb's pointwise
`row_lpdf(exact = TRUE)` summed, `stan` brms's Stan program's
`log_prob` at the same point (flat priors), `bll` the sum of
`brms::log_lik()` of a Fixed_param fit at that point. `P(Y>lb) form`
is what the exclusive normalizer (brms 2.23.0's `log_lik()`) would
have given.

    poisson          trunc(lb = 2)          P(Y>lb) form 4.693e+01 | tape 2.842e-14 | rows 0.000e+00 | stan 0.000e+00 | bll 0.000e+00
    poisson          trunc(lb = 2, ub = 8)  P(Y>lb) form 4.991e+01 | tape -2.842e-14 | rows 0.000e+00 | stan -2.842e-14 | bll 0.000e+00
    negbinomial      trunc(lb = 2)          P(Y>lb) form 4.693e+01 | tape -5.684e-14 | rows -2.842e-14 | stan -2.274e-13 | bll 0.000e+00
    negbinomial      trunc(lb = 2, ub = 8)  P(Y>lb) form 3.879e+01 | tape 2.274e-13 | rows 1.705e-13 | stan -5.684e-14 | bll 0.000e+00
    geometric        trunc(lb = 2)          P(Y>lb) form 4.084e+01 | tape 1.421e-13 | rows 5.684e-14 | stan 5.684e-14 | bll 0.000e+00
    geometric        trunc(lb = 2, ub = 8)  P(Y>lb) form 4.719e+01 | tape 1.421e-13 | rows 8.527e-14 | stan 1.137e-13 | bll 2.842e-14
    binomial         trunc(lb = 2)          P(Y>lb) form 2.148e+00 | tape -1.421e-13 | rows 0.000e+00 | stan 2.558e-13 | bll 0.000e+00
    binomial         trunc(lb = 2, ub = 8)  P(Y>lb) form 2.946e+00 | tape -2.558e-13 | rows -2.842e-14 | stan 2.558e-13 | bll 0.000e+00
    beta_binomial    trunc(lb = 2)          P(Y>lb) form 5.257e+00 | tape 1.705e-13 | rows 2.274e-13 | stan 5.684e-13 | bll 0.000e+00
    beta_binomial    trunc(lb = 2, ub = 8)  P(Y>lb) form 1.467e+01 | tape -5.684e-14 | rows -8.527e-14 | stan 2.274e-13 | bll 0.000e+00
    discrete_weibull trunc(lb = 2)          P(Y>lb) form 6.524e+01 | tape 2.842e-14 | rows 0.000e+00 | stan 5.684e-14 | bll 2.842e-14
    discrete_weibull trunc(lb = 2, ub = 8)  P(Y>lb) form 6.229e+01 | tape 0.000e+00 | rows 0.000e+00 | stan 0.000e+00 | bll -2.842e-14

The first discrete_weibull run showed 144.6; that was my hand
reference (an `ifelse()` whose length was the bound's, one, not the
rows'), fixed in the script and confirmed with `dev/trunc-dwcheck.R`.
The brms 2.23.0 arm (`TRUNC_ARM=b223`) was not run: brms 2.23.0's
`log_lik()` convention is quoted from its source, not measured.

## Item 1 (#1956): FIXED (frmtmb differed, silently)

### What was wrong

`log_window_two()` (`R/objective.R`) formed a window's mass in the
LARGE tail at the lower edge: `S(lo) - S(hi)` where `S(lo) >= 1/2`,
`F(hi) - F(lo)` otherwise, relying on a log near zero holding its
complement's digits. That fails twice:

1. Past about `1e-308` the small tail's complement rounds the large
   tail's log to exactly 0, and `log1m_exp_ad(0)` is its floor
   `log(1e-300)`: the log mass was -690.8 with a zero gradient, for
   EVERY family with `cdf_log`, in both tails.
2. A family whose log near zero is only absolutely accurate lost it
   much sooner: student's `lbody` is `log1p(exp(lS_ibeta)) - log(2)`,
   which rounds to 0 at `z = 1e6`, `nu = 4`, where the tail is 1e-24.

And five families had no `cdf_log` at all (exponential, weibull,
frechet, gen_extreme_value, discrete_weibull), so `row_lpdf_prob()`
formed their windows as `log(F(hi) - F(lo))` on the probability scale:
`-Inf` with a `NaN` gradient once both edges passed `F = 1 - 1e-16`
(and `F = 1e-16` from below for exponential and weibull, whose `F` was
`1 - exp(.)`). A `mixture()` had no `cdf_log` either.

### The fix

- `log_window_two()` takes the SMALL tail at the lower edge, brms
  2.24.0's rule: `S(lo) - S(hi)` where `S(lo) < 1/2`, `F(hi) - F(lo)`
  otherwise (one sign flipped, `sign_pos(log(0.5) - lSl)`). This is the
  rule `sim_trunc_inverse()` already used.
- `cdf_log` for the five families, from a closed form in `w`
  (`gumbel_tails_log()`: `lF = -exp(-w)`, `lS = log(1 - exp(-exp(-w)))`
  through the existing `exp_neg_capped()` and `log_surv_exp_neg_ad()`,
  exact path on doubles for a reader; `swap_tails()` for the three
  whose survivor is `exp(-exp(v))`; `positive_pair()` for the edge at
  0). Their `cdf`/`lccdf` slots are now derived from the pair.
  `positive_cdf_q()` lost its last caller and was removed.
- `mixture()` declares `cdf_log` when every component has one
  (`mixture_cdf_log()`): log-sums of the components' weighted tails.
  On the tape the sum starts at -1e300, because `logspace_add(-Inf,
  -Inf)` is `NaN` on the tape; on doubles it is Stan's `log_sum_exp()`.

### Measurements

`dev/trunc-tails.R` (and `dev/trunc-tails2.R`, the same with a
2000-bit central-difference gradient reference and the shifted
lognormal's lower windows moved off its shift): one row per case,
fixed natural dpars, windows `up 1` / `lo 1` with the small tail about
`e^-50` and `up 2` / `lo 2` past `e^-700`; `trunc` is
`y | trunc(lb, ub)` and `int` is `cens(2)` on `(lo, hi]`. Reference:
2000-bit Rmpfr closed forms in the small tail, sums of masses, or
300-bit Romberg (skew_normal). Columns: relative error
`|v - ref| / max(1, |ref|)` of frmtmb's `row_lpdf()` and of brms
2.24.0's `log_lik_<family>()` on a hand-built prep, and the taped
gradient's relative error.

Per family, the worst over its rows (`dev/trunc-tails2.R`, logs
`dev/trunc-out/tails2-base.txt` and `tails2-lane.txt`, 204 rows each;
"nonfinite" counts rows that were `Inf`/`NaN`; a gradient error of -1
means no finite or no free gradient; generated with awk from the logs):

    == base (frmtmb 0.86.0, brms 2.24.0)
    gaussian           rows 8 | frm max 6.9e+00, nonfinite 0 | grad max 8.4e+01, nonfinite 0
    student            rows 8 | frm max 4.4e+01, nonfinite 0 | grad max 7.8e+159, nonfinite 0
    lognormal          rows 8 | frm max 4.0e+00, nonfinite 0 | grad max 1.1e+02, nonfinite 0
    shifted_lognormal  rows 8 | frm max 4.0e+00, nonfinite 0 | grad max 1.1e+02, nonfinite 0
    exgaussian         rows 8 | frm max 8.4e+01, nonfinite 0 | grad max 1.0e+300, nonfinite 0
    weibull            rows 8 | frm max -1.0e+00, nonfinite 8 | grad max -1.0e+00, nonfinite 8
    exponential        rows 8 | frm max -1.0e+00, nonfinite 8 | grad max -1.0e+00, nonfinite 8
    frechet            rows 8 | frm max 7.3e-15, nonfinite 6 | grad max 2.0e-15, nonfinite 6
    gen_extreme_value  rows 8 | frm max 2.9e-15, nonfinite 6 | grad max 6.8e-15, nonfinite 6
    inverse.gaussian   rows 8 | frm max 1.6e+02, nonfinite 0 | grad max 7.3e+04, nonfinite 0
    asym_laplace       rows 8 | frm max 7.9e+01, nonfinite 0 | grad max 7.0e+299, nonfinite 0
    Gamma              rows 8 | frm max 4.7e+01, nonfinite 0 | grad max 1.8e+161, nonfinite 0
    Beta               rows 6 | frm max 1.2e-01, nonfinite 0 | (no free dpar)
    skew_normal        rows 8 | frm max 2.3e-13, nonfinite 0 | grad max 6.1e-09, nonfinite 0
    poisson            rows 8 | frm max 7.7e+00, nonfinite 0 | grad max 5.0e+01, nonfinite 0
    negbinomial        rows 8 | frm max 2.9e+01, nonfinite 0 | grad max 2.3e+02, nonfinite 0
    geometric          rows 4 | frm max 6.2e+01, nonfinite 0 | grad max 1.2e+03, nonfinite 0
    binomial           rows 8 | frm max 4.0e+01, nonfinite 0 | grad max 9.8e+01, nonfinite 0
    beta_binomial      rows 8 | frm max 2.0e+02, nonfinite 0 | grad max 1.7e+02, nonfinite 0
    discrete_weibull   rows 4 | frm max -1.0e+00, nonfinite 4 | grad max -1.0e+00, nonfinite 4
    the zero-inflated and hurdle families: as their base (worst
    zero_inflated_asym_laplace, 6.4e+02)
    == lane
    every family       frm max 2.8e-11 (inverse.gaussian up 2 trunc,
                       which brms shares), nonfinite 0 in 204 rows;
                       grad at most 3.0e-07 (gen_extreme_value up 1
                       trunc; student up 1 and lo 1 trunc 1.4e-07)
                       except one row below

(Corrected after review: this line first said "grad max 1.4e-07
(student)", which missed the gen_extreme_value `up 1 trunc` row at
3.0e-7, `dev/trunc-out/tails2-lane.txt:71`.)

The one gradient row above 1e-6 on the lane, gen_extreme_value
`up 2 trunc` at 2.3e-5, is rounding in a cancellation, not an error:
its `sigma` component is `5 - 5`, true value 1.08e-64, taped
-2.34e-13, and the metric floors the reference at 1e-8
(`dev/trunc-gevgrad.R`, log `dev/trunc-out/gevgrad-lane.txt`; the
density's and the window's gradients each agree with 2000-bit
differences to 4e-14). The first run's numDeriv reference had
mislabeled two more such rows (`dev/trunc-graddbg.R`).

### brms 2.24.0 on the same rows (filed, not frmtmb's)

brms's NEWS says "families whose CDF is not itself accurate on the log
scale are not yet covered". Its `log_lik()` is infinite at
weibull `lo 2` (both kinds), asym_laplace `up 2 trunc` and
`lo 2 trunc`, skew_normal `up 2` (both kinds), beta_binomial `up 2`
(both kinds; also zero_inflated_beta_binomial), discrete_weibull
`up 2 trunc`, and is off by 4.4e-6 (frechet `up 2 trunc`), 7.8e-7
(gen_extreme_value `up 2 trunc`) and 7.3e-6 (skew_normal `lo 2 trunc`).
On the hand-built prep it is also infinite on every `lo` row of
hurdle_lognormal, hurdle_gamma and zero_inflated_beta (4 each), and on
5 rows of zero_inflated_asym_laplace; those were not confirmed on a
brmsfit. Filed as one entry in `dev/upstream-bugs.md`.

## Item 3 (#1899): FIXED (cdfs) and FIXED (log_lik warning)

- The CDFs and survivors brms moved to the log scale: frechet,
  gen_extreme_value, discrete_weibull now have `cdf_log` (item 1);
  asym_laplace, inverse.gaussian, exgaussian and the zero-inflated and
  hurdle families already had it, and lost accuracy only through the
  window rule of item 1. All are in the tables above.
- inverse.gaussian: brms 2.24.0's `inv_gaussian_lccdf()` is now
  `log1m_exp(inv_gaussian_lcdf())`, which fixes brms-33 (the sign of
  one term). The gated `test-brms-lik-cdfs.R` now includes the
  right-censored rows it left out, and weibull, exponential, frechet,
  discrete_weibull with all four codes and a two-sided weibull window:
  gated pass=83 fail=0 err=0 skip=0 warn=0
  (`dev/trunc-out/fix-brms-lik-cdfs-gated.txt`). gen_extreme_value was
  never on that list at the base (`git show
  51f65ffe:tests/testthat/test-brms-lik-cdfs.R`); this lane added it and
  took it out again: brms 2.24.0 deprecates the family with a warning
  and its program samples a `tmp_xi` the translator does not map (the
  driver's run errored there, `gated.log`). No coverage is lost:
  `test-families-extreme.R` still holds the GEV CDF, censored rows and
  survivor against closed forms, and `test-trunc-tails.R` adds two far
  GEV windows. (Corrected after review: this said "dropped".)
- The brms floor: the gated `test-brms-lik-cdfs.R` needs brms >= 2.24.0
  for its right-censored inverse.gaussian rows (brms-33). Those rows
  are now their own block with `skip_if_not_installed("brms",
  "2.24.0")`; the rest of the file runs on either version. The
  ungated tests need no brms floor.
- The equivalence survey's 14 pairs that use `cens()` or `trunc()`
  (`p008` to `p012`, `p112`, `p118`, `p122`, `p126`, `p127`, `p148`,
  `p152`, `p154`, `p157`) were not remeasured. The review's sweep of
  888 ordinary-window rows (39 families and mixtures, 23 shapes)
  bounds the change there at 1.04e-15 relative
  (`dev/reviews/trunc-rv-out/compare.txt`), so no verdict of the record
  can move.
- `log_lik()` and `-Inf`: frmtmb.sample's `loo()`, `waic()`, `psis()`
  already stopped with class `frmtmb_loglik_not_finite`; `log_lik()`
  itself said nothing. brms 2.24.0, run on a case
  (`dev/trunc-brms-warn.R`, log `dev/trunc-out/brms-warn.txt`: a
  Fixed_param fit of `y | trunc(lb = 3000, ub = 3010) ~ 1`,
  asym_laplace, draws moved to mu 0, sigma 1, quantile 0.3):
  `log_lik()` warns "Infinite values were found in the log-likelihood.
  Most commonly this happens in truncated or censored models when the
  bounds contain no probability mass under some posterior draws." and
  returns the cells; `loo()` gives the same warning and then the loo
  package's error "All input values must be finite or -Inf". (frmtmb
  gives that row -2.65290362338, the reference -2.6529036.) Now
  `log_lik.frmtmb_draws()` gives brms's warning, class
  `frmtmb_loglik_infinite`, once per call (`draws_warn_infinite()`).
  brms's NA warning is not copied: its text is about `mi()` and
  `newdata`, both of which frmtmb's `log_lik()` refuses.

## Item 4 (#1899): FIXED

`nl_stan_funs` (`R/ad-env.R`) formed every log-space name through
`0 * x`: on doubles that is `NaN` at an infinite `x`, so
`log_sum_exp(-Inf, 2)` was `NaN`; on the tape a data column at `-Inf`
beside a parameter made the result `NaN`. Probe `dev/trunc-logspace.R`
against Stan's math library (generated quantities of a compiled
program) and brms 2.24.0's R functions; logs
`dev/trunc-out/logspace-base.txt` and `logspace-lane.txt`:

    log_sum_exp  x: -Inf -Inf  Inf  Inf -Inf  3  0  NaN -Inf  2
                 y: -Inf    2  Inf    1  Inf -Inf 0    1  NaN  2
      Stan     : -Inf 2 Inf Inf Inf 3 0.693147 NaN NaN 2.693147
      brms R   : -Inf 2 NaN NaN NaN 3 0.693147 NaN NaN 2.693147
      base dbl :  NaN NaN NaN NaN NaN NaN 0.693147 NaN NaN 2.693147
      lane dbl : -Inf 2 Inf Inf Inf 3 0.693147 NaN NaN 2.693147
    log1m_exp(0): Stan -Inf, brms R NaN, base -Inf, lane -Inf
    log1m_exp(-Inf): Stan 0, base dbl NaN, lane 0
    log_diff_exp(1, -Inf): Stan 1, base dbl NaN, lane 1

Fix: on doubles each name is Stan's definition (`stan_log_sum_exp()`,
`stan_log_diff_exp()`, `stan_log1m_exp()`, `stan_log1p_exp()`,
`plogis(log.p = TRUE)`); on the tape a double beside a parameter is
broadcast with zeros (`nl_zero()`), not `0 * x`. Now every double
matches Stan at every edge of the grid, and the tape with a data
argument too, except where BOTH arguments are infinite on the tape
(`log_sum_exp(-Inf, -Inf)` and `log_diff_exp(-Inf, -Inf)` with both on
the tape, `log_sum_exp(Inf, Inf)`): still `NaN` where Stan's are
infinite, because a comparison cannot go on the tape. Filed (LOW).

brms 2.24.0's R `log1m_exp(0)` is `NaN` where Stan's is `-Inf`, and its
`log_sum_exp()` is `NaN` with an `Inf` argument where Stan's is `Inf`
(its own comment says so). frmtmb follows Stan, which is what a body
means in brms's Stan program. Filed.

## Lane compois's two questions (verdicts)

1. A right-censored row under an upper bound: frmtmb scores
   `P(y < Y <= ub) / Z`, brms `P(Y > y) / Z`. brms 2.24.0's Stan code
   is unchanged (`stan_log_lik_cens()` writes `lccdf(Y) + tr`), and so
   is its `log_lik_censor()`: brms-34 stands. brms's quantity is not a
   probability (it can exceed one), so by the project tiebreaker frmtmb
   keeps its composition, which `frm_compat()`'s `cens() x trunc()` row
   states. No change; brms-34 updated with "seen again 2.24.0".
2. A non-integer lower bound on a count: `frm()` refuses it by name
   (`dev/trunc-lbfrac.R`, log `dev/trunc-out/lbfrac.txt`: "cens() and
   trunc() on a discrete family read every bound as a count, so a bound
   must be a whole number; got 0.2"). brms 2.24.0 cannot fit it either:
   its Stan program declares `array[N] int lb` while its standata holds
   0.2. Only its R-side `log_lik()` reads it, as `ceiling(lb) - 1`
   (-1.56690446968 at `y = 3`, `mu = 2`, equal to the ceiling
   reference). frmtmb's `log_lik()` refuses `newdata`, so no frmtmb
   path reaches a non-integer bound; lane compois's adapter calls
   `row_lpdf()` directly, below the refusal. No change.

## Not done, and why

- The brms 2.23.0 arm of the #1903 probe was not run (the 2.23.0
  convention is read from its source).
- `com_poisson`'s CDF is lane compois's; it rides on the window rule
  fixed here (its `lF` mirrors its survivor, which stays exact).
- frmtmb.eam's Wiener families and frmtmb.survival's Cox family keep
  `row_lpdf_prob()` (no `cdf_log`); not changed.

## Tests (lane arm unless named)

- `test-trunc-tails.R` (new): lane pass=26 fail=0 err=0 skip=0 warn=0;
  base pass=0 fail=21 err=1 (`dev/trunc-out/test-trunc-tails-base.txt`:
  -690.8 for -804.6, -54.2, -866.8; `-Inf` for -900.0, -690.8, -907.9,
  -782.0, -738.1, -865.2, -736.9, -874.8; the gaussian gradient 0.0
  for 40.0; the mixture had no `cdf_log`).
- `test-nl-stan-funs.R`: lane ungated pass=139 skip=2; lane gated
  pass=191 fail=0 skip=0 (Stan's own values at the edges); base
  ungated pass=123 fail=16.
- `test-brms-lik-cdfs.R` gated: pass=83 fail=0 err=0 skip=0 warn=0
  after gen_extreme_value was dropped (item 3).
- frmtmb.sample `test-loo.R` and `test-loo-newdata-fitted.R`: the final
  pass found three escaped warnings, the new `log_lik()` warning on
  fake draws (sigma 0, every cell -Inf) and on the GEV case; both now
  wrap it in `allow_warnings(require = )`: pass=140 skip=2 warn=0 and
  pass=80 warn=0 (`dev/trunc-out/fix-test-loo*.txt`).

## Final pass

`dev/trunc-driver.sh`, log `dev/trunc-out/driver.log`, 15:19 to 22:23.

- Ungated, every suite, one file per process: `UNGATED ran 565 of 565`,
  pass=38076 fail=13 err=0 skip=294 warn=3 (`ungated.log`). The 13
  failures are other lanes': test-brms-likelihood.R row 22c (2,
  ordinal), test-guardrail1.R (1, ordbeta), test-pooled-anova.R (3,
  misc), frmtmb.sample test-draws-spellings.R (1, ppout),
  frmtmb.survival test-cox-bhaz.R (6, cox). The 3 warnings were mine
  (above), fixed and rerun.
- Gated, core files with cens, trunc or a nonlinear body:
  `GATED ran 14 of 14`; failures: test-brms-likelihood.R row 22c (2,
  ordinal) and the gen_extreme_value error of test-brms-lik-cdfs.R
  (mine, fixed and rerun, above); skips: test-drmtmb-agreement.R 13
  (drmTMB, as at the base).
- Sessions (forward, reverse, preload): frmtmb files=352/365
  pass=28538/28706/28812 fail=6 err=0 skip=244/244/246 warn=0, the 6
  the other lanes' above; frmtmb.sample files=87/92 pass=4289 fail=1
  (ppout's) skip=18 warn=3 (mine, fixed). Every LEAK line is tagged
  `[with load of ...]`.
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32, test-trunc-tails,
  test-nl-stan-funs, test-cens-windows, test-cdfs, test-cens-trunc,
  test-cens-lccdf, test-families-extreme and frmtmb.sample's
  test-loo-newdata-fitted: 8 of 8 each, fail=0 err=0, the one warning
  the one fixed above. `dev/ciharden-out/` deleted.
- R CMD check --as-cran (`dev/trunc-out/check.txt`): core
  "Status: 1 ERROR, 1 NOTE": the ERROR is the tests, whose 4 failures
  are test-guardrail1.R:170 (ordbeta) and test-pooled-anova.R:57, 59,
  68 (misc), `[ FAIL 4 | WARN 0 | SKIP 636 | PASS 22331 ]`; the NOTE is
  the V8 math rendering. frmtmb.sample "Status: 1 NOTE" (V8),
  `[ FAIL 0 | WARN 0 | SKIP 125 | PASS 1167 ]`.

## Consolidation

Merge notes from the review (`dev/reviews/2026-12-03-trunc.md`, LOW 7),
for the overlap with lane ppout in frmtmb.sample:

- `extensions/frmtmb.sample/R/loo.R`: this lane's hunks are the
  `@return` of `log_lik()` (about line 372), the two
  `draws_warn_infinite()` calls in `log_lik.frmtmb_draws()` (about 511
  and 515), the new `draws_warn_infinite()` after it (about 530 to 545)
  and the `loo()` details paragraph (about 658 to 662). ppout's are all
  in `bayes_R2()` (about 1264 to 1500), which does not call
  `log_lik()`. No textual or semantic conflict.
- `extensions/frmtmb.sample/tests/testthat/test-loo.R`: this lane at
  about 433 to 443, ppout at about 380 to 400 and 934 to 970. Separate
  hunks.
- `extensions/frmtmb.sample/NEWS.md`: both lanes insert a
  `# frmtmb.sample (development version)` heading at line 1. Keep one
  heading and both bullets.
- Semantic: ppout's new `R/pp-output.R` calls `log_window()` and reads
  `fam[["cdf_log"]]` (its lines 134, 204, 390, 405-406). After the
  merge its `"probability"`, `"pit"` and `"density"` outputs for
  exponential, weibull, frechet, gen_extreme_value, discrete_weibull and
  every `mixture()` take the new log-pair path instead of
  `cdf`/`lccdf`. Values agree to rounding, but ppout's 1e-12 parity
  checks against brms were measured on the old path: rerun ppout's
  pp-output tests on the merged tree.
- Core `NEWS.md`: every lane adds a `# frmtmb (development version)`
  heading; keep one.
