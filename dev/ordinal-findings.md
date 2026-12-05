# Lane ordinal, round of 2026-12-03: brms 2.24.0's ordinal fixes

Base: 51f65ffe (frmtmb 0.86.0), branch `wt-r87-ordinal`, uncommitted.
Brief: `round-briefs/r087-ordinal.md` (brms 2.24.0 #1962, #1192,
#1951, #1952, and the CI failure of row 22c). Reference: brms 2.24.0
from `uplib-r87`, its source in `dev/brms-suite/brms-2.24.0/`, and a
256-bit Rmpfr evaluation. "Before" is rellib-r25 (0.86.0) with brms
2.24.0; "after" is the lane library. Logs are in `dev/ordinal-r87-out/`
(gitignored); every number below is pasted from them.

## Fix round 2 (short check after fix round 1)

The answers are in `dev/reviews/2026-12-03-ordinal-fix.md`, section
"Fix round 2". In short:

- Ordinal cauchit is now read through `atan2()`: pi F(x) =
  atan2(1, -x), pi (1 - F(x)) = atan2(1, x), and a category between
  two thresholds is atan2(g s, s + (a s) b) / pi with g the threshold
  gap and s = 1 / (1 + |g|). Value error 2.04e-16 or less at every
  point and pair tested, |x| from 1e-300 to 1e300, 1 + a b at 0 and
  below it, one ulp apart at 1e16, and |a b| past 1.8e308
  (`fx2-cauchy.txt`). The derivative of each tail is within 1e-12
  relative at every point below |x| = 1e160 (0 included), and of the
  gap within 3.1e-16 at every pair whose true derivative is above
  1e-145. Past 1e160 it is 0 where the true value is 1e-145 or less.
  The tape costs 14.3 operations per row against 0.86.0's 16.9
  (`fx2-ctime.txt`), and the
  short check's fits with `(1 | grp)` take 1.01x (acat) to 1.14x
  (sratio) of base, means of two interleaved runs each
  (`fx2b/cauchit-*.txt`). Form A (4.5x on the tape, 10x to 12x on
  these fits) is gone.
- The unscaled gap, atan2(g, 1 + a b), was exact on the first list of
  pairs but is `-Inf` once |a b| passes 1.8e308 (true -369.56 at
  a = 1e160, b = 5e159; -689.72 at 1e300, 1e299), with a NaN
  derivative there. It also reads the derivative as 0 where x^2 + y^2
  overflows inside atan2(): 0.393 and 0.723 when one threshold is near
  and the other 1e300 away, 9.9e-99 at a = 1e100, b = 9.9e99
  (`fx2-cauchy-unscaled.txt`). The scale s fixes all of these; it
  costs 3.2 operations per row.
- The scale does not hold a category whose probability is below the
  double range (short check round 2, MEDIUM D). With an ordinary gap,
  `(a s) b` overflows once |a b| passes about 1.8e308 / s, the angle is
  atan2(finite, Inf) = 0, and the category is `-Inf`. The review's
  `dev/reviews/ordinal-rv-out/atan2.txt`, `cumulative("cauchit")` with
  thresholds (-1, 0.5, 2): categories 2 and 3 are -709.94 at
  |eta| = 1e154 and `-Inf` at 1e160, 1e200 and 1e300, where the true
  log probabilities are about -737, -921 and -1382. My pairs did not
  reach it: their categories near 1e160 and 1e300 have large gaps and
  probabilities of 1e-160 and 1e-300. No angle form holds a
  probability below about 1e-308, and form A and 0.86.0 were `-Inf`
  there too. NEWS now names it as an exception, and the backlog has
  the fix route (the asymptotic log g - log|a| - log|b| - log(pi)).
  Tails, sratio, cratio and acat are finite to 1e300 (0 of 60
  non-finite each, same file).
- Driver 5 found one failure: test-ordinal-tails.R, "every ordinal
  density is finite where its log probability is", cumulative cauchit
  one-step value 4.25e-9 off the data path (tolerance 1e-12). The
  one-step density still read cauchit through the log odds, which
  holds an interior category to 1.5e-8 of tau - eta at |eta| = 1e8;
  the data path now reads the exact gap. `ord_cumulative_osa()` now
  takes the link and, for a link with `ord_log_gap`, reads the data
  path's pieces: `ord_lF`, `ord_l1mF`, and the gap with its sign as
  the signed term (|g| + 1e-300 for the touch, as the log-odds form
  adds 1e-300). Driver 5's probe shows the same thing at 1e16: the
  one-step density -70.564 where the data path is -74.4220.
  The probe's own "error" of 3.88e-3 for cumulative cauchit at
  |eta| = 1e16 is its reference, not the density: it forms tau - eta
  in doubles, where 0.5 - 1e16 and 2 - 1e16 are 2 apart, and the
  lane uses the thresholds' own gap 1.5. log(1.5) - 2 log(1e16) -
  log(pi) = -74.42199 is the value for the stated tau and eta; the
  reference's -74.13431 is log(2) in its place.
- Recorded, not fixed (short check round 2, LOW F): `ord_log_gap()` is
  `NaN` when a threshold is infinite, `ord_log_gap(Inf, 0, Inf)` and
  `ord_log_gap(0, -Inf, Inf)`, through Inf * 0 in the scaled
  arguments. A threshold is infinite only when a raw threshold
  increment passes about 709, through `exp()`. The tails are right
  at +-Inf: `ord_lF(Inf) = 0`, `ord_l1mF(Inf) = -Inf`.
- NEWS: the first sentence is split, the one-ulp exception now names
  softit only, a cauchit interior category past about |eta| = 2e154 is
  a third exception, a tail keeps every digit to |eta| = 1e300 and an
  interior category while its probability is a double, and the cost
  sentence says a cauchit fit takes about as long as before.
- The stale acat("cloglog") backlog item is closed, and the matching
  sentences are out of the fix document and these findings.
- Recorded, not fixed: `ord_cumulative_osa()` on doubles is `NaN` on
  every row of a call when a `cs()` crossing the row does not observe
  is wider than about 709 on the log-odds scale. That category's
  log term holds expm1() of the log-odds gap, which overflows to Inf.
  Its shifted exponent is then Inf - Inf, NaN, and its 0 selector
  does not remove a NaN (the review's `ordinal-rv-out/osa3.txt`,
  cs_2 = -1000: osa NaN on all four rows under logit and probit, where
  the data path is finite on three). On doubles at an observed crossed
  row it also warns "NaNs produced". `residuals(type = "osa")` reads
  the tape, which is finite on those rows (same file, "osa tape").
- Recorded, not fixed (short check round 3, LOW G): on plain doubles
  the cauchit one-step density is NaN for every category from about
  |eta| = 2e154. The interior angle underflows, its log is -Inf, and
  the combine step forms -Inf + Inf. The tape is finite there and
  equals the data path.

The answers, with every number, are in
`dev/reviews/2026-12-03-ordinal-fix.md`. In short:

- HIGH 1: the cumulative one-step density with `cs()` lost every row
  (300 of 300 residuals) through `0 * NaN` from a crossed category it
  did not observe. Each category's term is now a signed probability on
  a scale shifted to the observed category (`ord_cumulative_osa()`),
  finite in every case, so the fit loses only its two crossed rows,
  as 0.86.0 does. Two new tests, seen failing on the first build's
  one-step code (6 of 12 and 1 of 2; 300 of 300).
- MEDIUM 2: the per-row density was already cheaper; the cost was in
  the link fields that every binomial-type fit reads. The new forms
  are a separate field, `ord_logit_eta`, read only by the ordinal
  families (`ord_q()`). `logit_eta` is 0.86.0's for probit and cloglog
  and absent for cauchit, so the binomial-type densities are 0.86.0's
  tape. Ordinal fits run 0.63x to 1.16x of base (the review's
  `ordinal-rv-perf.R`, interleaved). The exception was ordinal
  cauchit, 4.5x on its tape: no exact form tried was cheaper, and the
  cheaper form proposed is not exact in its derivative (NaN at x = 0).
  Fix round 2 replaced it with the atan2() forms (above).
- LOW 3: the cloglog ordinal clamp is at 500, with finite derivatives
  where 0.86.0 was Inf and the first build NaN. NEWS names both places
  where a representable log probability is not formed: one-ulp
  threshold gaps and the cloglog stand-in below -1.4e217. The probit's
  derivative at exactly |eta| = 1000 had the wrong sign through
  abs()'s taped derivative at 0, and is fixed.
- LOW 4: dirichlet's value error at phi = e^12 is now 7.3e-12, below
  base's 5.1e-11.
- LOW 5 to 9: NEWS marks the probit BREAKING. The dead branches are
  removed (backlog closed). Item 2's log_lik() with two categories and
  one draw is already matched (the review's ll.txt).
  test-ordinal-tails.R runs in 25 s. Provenance is out of the
  comments.

Item 2's verdict on log_lik() with two categories and with a single
draw (#1192): already matched. The review's `ordinal-rv-ll.R`
(frmtmb.sample, lane core): cumulative("probit"), sratio("cloglog"),
acat("cauchit") and cumulative() with 2 and 3 categories. `log_lik()`
gives 100 x 120 and is finite; `ndraws = 1` gives 1 x 120 and is
finite; `posterior_epred(ndraws = 1)` gives 1 x 120 x K.

The sections below are the first pass. Where fix round 1 changed a
statement, the fix document says so. The cauchit and cloglog forms
described in item 2 are now `ord_logit_eta`. The probit continuation
keeps the series' log term, not four terms of it. The cumulative
one-step density is the signed form, not the gap floor.

## Verdicts

| Item | Verdict |
|---|---|
| 1. #1962 softit and nonlinear cauchit compile | brms fixed; frmtmb had no defect. Row 22c rewritten as the identity check; softit rows added to 12h and 22c, logit rows to 16h; nonlinear cauchit rows added to test-nl-brms.R |
| 2. #1962, #1192 log-scale ordinal densities | FIXED: frmtmb had the defect, on other links and in other places than brms |
| 3. #1951 log_softmax() | categorical, multinomial densities already matched; FIXED the dirichlet pair's density and the multinomial simulator, which underflowed or overflowed |
| 4. #1952 hurdle_cumulative logit | brms fixed; frmtmb fits both shapes; logit rows added (16h, test-ordinal-mixture-brms.R) |

## Item 2: where frmtmb's ordinal densities were not finite

`dev/ordinal-r87-probe.R` scores every family x link x category at
eta in {+-1e16, +-1e8, +-1e4, +-1000, +-200, +-60, +-40, +-20, 0} with
thresholds (-1, 0.5, 2) and disc 1: frmtmb's density on doubles (what
`logLik()` and `log_lik()` of draws read), its one-step (OSA) density,
the taped density and its derivative in eta, and brms 2.24.0's R-side
`log_lik_<family>()` on a hand-built prep, against the Rmpfr reference
read at the same doubles `tau - eta`. "nf" counts points where the
reference is a double and the path is not; "max" is the largest
relative error (absolute where |ref| < 1). 2006 points, 1924 with a
representable reference. Totals (`probe-before.txt`, `probe-after.txt`):

    before: TOTAL nf_frm 87 nf_osa 1125 nf_tape 37 nf_grad 73 nf_brms 6
    after:  TOTAL nf_frm 6 nf_osa 491 nf_tape 6 nf_grad 6 nf_brms 6

The OSA counts include every hurdle_cumulative point (83 or 72 per
link), because the hurdle has no one-step density on either build: its
`pmax(y, 1)` stops on the osa object. One tape over all categories at
one eta (`MULTI` lines):

    before: MULTI points 476 all-representable 434 non-finite value 10 non-finite gradient 10 max grad rel err 0.000116
    after:  MULTI points 476 all-representable 434 non-finite value 0 non-finite gradient 0 max grad rel err 4.7e-09

The defects found on 0.86.0, by cause:

1. cauchit had no log-odds form, so its categories were differences of
   `0.5 + atan(eta) / pi`, which keeps only 0.5's absolute precision:
   `-Inf` from |eta| = 1e8 (cumulative cauchit y = 2 at eta = -1e8:
   ref -37.5806, frmtmb -Inf, brms 2.24.0 -37.5806), and 2.25e-2
   relative off at y = 3. Fix: `logit_eta` for cauchit,
   `log(atan(exp(asinh(x)))) - log(atan(exp(-asinh(x))))`, each tail
   read directly as brms 2.24.0's `log_inv_cauchit()` reads it through
   `atan2()`.
2. cloglog's log-odds overflowed to `Inf` past x = 709.78, and the
   derivative of log F (0 there) was `0 * Inf = NaN`: cumulative
   cloglog y = 1 at eta = -1000 had value NaN on doubles and gradient
   NaN on the tape, where the log probability is 0. Fix: read at 709.78
   and continued with slope 1 (exact wherever exp(x) is a double); the
   upper clamp is taken twice (at 1000, then at 709.78) and the lower
   once more, because a clamp lands within half an ulp of the input of
   its bound, and that ulp exceeds the margin past 1e14.
3. Masked terms: every category's term was evaluated on every row and
   multiplied by a 0 on the rows outside it. Where the masked term was
   not finite (two thresholds that round to one double at |eta| = 1e16;
   the cloglog overflow of 2) the doubles were `0 * -Inf = NaN`, and on
   the tape RTMB's `logspace_sub()` passed its NaN partial through the
   folded mask into the gradient (`dev/ordinal-r87-dbg1.R`: `0 *
   logspace_sub(-b, -a)` at a == b has value 0 and gradient NaN; a plain
   `0 * log(x - 1)` does not, `dev/ordinal-r87-tapemask.R`). Fix: each
   category on its own rows (`ord_cumulative_logpmf_cs()` for every
   cumulative model, `ord_log_hazard_sum()` and `thres_lpdf_seq()` by
   `which()`, `thres_lpdf_cumulative()`'s end categories, and
   `hurdle_cum_combine()`, which replaces the zero rows rather than
   masking them).
4. `acat()` off the logit summed `log(1 - F)` over every threshold and
   added `log F - log(1 - F)` back one threshold at a time; once one
   `log(1 - F)` was `-Inf` (cloglog, 2) every category was `-Inf + Inf`.
   Fix: brms's log-linear form with x_j read through the link's log
   odds, `E_k = sum_{j<k} q(x_j)`, which is the same model exactly, and
   each category as minus the log-sum of the partial sums between it
   and the others, folded from its own term (`acat_general_lp()`).
5. probit's log odds past |eta| = 1000 kept only the tail's leading
   term: 2.3 off at 1e4 (4.61e-08 relative), derivative 1e-6 off at
   1000 and 1.16e-04 at 1e16 (the last from the tape's derivative of
   the clamp, 2e-17 rather than 0, times the huge tail;
   `dev/ordinal-r87-dbg2.R`). Fix: the asymptotic series (four terms,
   exact past 1000), switched by `sign(eta)`. Unchanged bit for bit
   inside 1000. After: max derivative error 4.44e-11, the RTMB
   `pnorm(log.p = TRUE)` derivative near 1000 that lane optima recorded.
6. The OSA densities were differences of CDF values on the probability
   scale: `-Inf` or NaN at eta = 40 (logit) and 20 (probit, cloglog).
   Fix: the same log-space category values, selected by the Lagrange
   indicators; an interior category at a threshold tie takes the
   mixture's gap floor so that its 0 indicator does not meet `-Inf`.

What is left (after):

- 6 points, all at |eta| = 1e16 where the gap 1.5 between two
  thresholds is one ulp of tau - eta: cumulative cauchit y = 3 (ref
  -74.13), cumulative softit y = 3 (ref -72.99) and the hurdle's same
  two. brms 2.24.0's `log_lik()` is `-Inf` at all 6 (nf_brms 6): no
  log-scale form recovers a probability that lives in the last ulp. Its
  OSA value there is the gap floor's (relative error 1.38).
- probit_approx against brms's R side (max_brms 1.00): brms-8, brms's
  R side reads pnorm(), its Stan program Phi_approx(); frmtmb follows
  the Stan program (unchanged, recorded).

The test is `tests/testthat/test-ordinal-tails.R`: the same grid
without |eta| = 1e16, the plain and grouped (`thres(gr = )`) densities,
one tape over every representable point with a common shift of eta, each
point's derivative, the OSA density, brms 2.24.0's own new test values
("ordinal log_lik is finite for improbable categories"), and brms
2.24.0's `log_lik_<family>()` far out. Before (`t-tails-before.txt`):
`RESULT test-ordinal-tails.R pass=385 fail=109 error=0 skip=0` (an
earlier revision of the file; the final one is rerun on the base build
by the driver, phase 0); after: `RESULT test-ordinal-tails.R pass=494
fail=0 error=0 skip=0 warn=0` (`targeted.log`).

Targeted batch, after, one file per process (`targeted.log`): 32 of 32
files ran, fail 0, error 0, warn 0; skips only in the three gated
files (test-ordinal-mixture-brms.R 3, test-refcat-brms.R 6,
test-simplex-brms.R 6), which the driver's gated phase runs.
Base build, before: test-softmax-tails.R pass=22 fail=6 error=1;
test-numerical-robustness.R pass=781 fail=10 error=1 (the probit tail,
cauchit and cloglog tests); after 32/0/0 and 797/0/0.

## Item 3: softmax

`dev/ordinal-r87-softmax.R`, predictors (0, m, m + 0.5, -m) with m in
{1, 10, 100, 700, 710, 800, 1e4, 1e6}:

    before: SOFTMAX representable 56 non-finite frm 10 non-finite tape 10 non-finite grad or sim 14 max rel err Inf
    after:  SOFTMAX representable 56 non-finite frm 0 non-finite tape 0 non-finite grad or sim 0 max rel err 3.73e-11

frmtmb has no `log_softmax()` function (the brief names one in
`R/ad-env.R`; that file only records that brms's `softmax()` and
`log_softmax()` take a vector and so no nonlinear body can call them).
Its categorical and multinomial densities already folded the
denominator with `logspace_add()` and matched brms 2.24.0 to rounding
(3.73e-11 relative at m = 1e6 is an ulp of the predictor, on both
builds). Two paths did not:

- `dirichlet()` and `dirichlet_multinomial()` formed the concentration
  `phi exp(lp)`, which is 0 once the category's softmax underflows (a
  predictor gap of about 745), and `lgamma(0) = Inf`: -Inf at m = 700
  where the reference is -2097.59 (dirichlet) and -2105.70
  (dirichlet_multinomial). Fix: `lgamma(a)` as `lgamma(1 + a) - log a`
  with `log a` from the log probability, and `lgamma(y + a) -
  lgamma(a)` through `a + 1` less `log1p(y / a)` in log form.
- `multinomial()`'s simulator summed `exp()` of the predictors: NaN
  probabilities from 710, and `rmultinom()` stopped. Fix: the mean's
  max-shifted probabilities.

brms 2.24.0's own dirichlet log density at m = 800 is also not finite
(`dcategorical()` then `ddirichlet()` on a 0 concentration); frmtmb's
is, which is better than brms, not a divergence from a correct brms.

## Items 1 and 4: brms's programs

`dev/ordinal-r87-stanc.R` (stanc only) under brms 2.23.0 and 2.24.0
(`stanc-223.txt`, `stanc-224.txt`):

| program | 2.23.0 | 2.24.0 |
|---|---|---|
| bernoulli, cumulative, acat, hurdle_cumulative softit | STANC ERROR (`-p / (p - 1)`) | OK |
| nonlinear cumulative, hurdle_cumulative, acat cauchit | STANC ERROR (`inv_cauchit()` on a real) | OK |
| nonlinear sratio, cratio cauchit | OK | OK |
| hurdle_cumulative logit with disc ~ 0 + z, with cs(x) | compiles, tests `y == nthres + 2` | tests `y == nthres + 1` |
| cumulative logit sum_to_zero (brms-16) | STANC ERROR | STANC ERROR |

Rows: row 22c is now the softit identity (bernoulli, cumulative with
and without disc, hurdle_cumulative); row 12h adds acat("softit") with
disc; row 16h is the logit hurdle with disc and with cs();
test-ordinal-mixture-brms.R adds the logit to its thres(gr = ) + disc
and cs() + disc hurdle checks; test-nl-brms.R adds the nonlinear
cauchit cumulative, acat and hurdle_cumulative. Gated results
(`gated.log`, `FRMTMB_BRMS_FIT_TESTS=true`, after, brms 2.24.0): 18 of
18 files, fail 0, error 0, warn 0; test-brms-likelihood.R pass=565
(8323 s), test-nl-brms.R pass=97, test-ordinal-mixture-brms.R pass=28,
test-brms-methods.R pass=1016, test-latres-brms.R pass=281. The only
skips are test-drmtmb-agreement.R's 13, behind its own gate; with
`FRMTMB_DRMTMB_FIT_TESTS=true` it passes 131/0 (`drm.log`).

Rerun under both brms (`brms15-*.txt`, `brms20-*.txt`):

    brms-15 2.23.0: BRMS15 seed=20260930 logLik=-441.1943809182 lp-logLik=0 nan_grad=4 of 6 max|finite grad|=6.69e-05
    brms-15 2.24.0: BRMS15 seed=20260930 logLik=-441.1943809182 lp-logLik=0 nan_grad=0 of 6 max|finite grad|=0.000189
    brms-20 2.23.0: GRAD case=acat_probit max|grad brms at frmtmb opt|=NaN npar=9
    brms-20 2.24.0: GRAD case=acat_probit max|grad brms at frmtmb opt|=0.000279 npar=9

Both are fixed in brms 2.24.0 (#1962). Row 12e now runs
cratio("cloglog") on its common seed 20260930. That check is the one
the brms-15 script made (lp - logLik 0 < 1e-6 * 441, gradient 1.89e-4
< 1e-3), so the edited row was not rerun as a whole file.

Bin2 ledger row `distributions:238/cumulative-equivalent`
(`d238-before.txt`, `d238-after.txt`, brms 2.24.0's helpers):
"cumulative equivalent holds in 16 of 32 iterations" on both builds.
The verdict and count do not move. The note's "categories 1 and 2 are
NaN" may now read only the crossed category, since a category no
longer reads another's masked term.

## Every file, one process each (`full.log`)

566 of 566 files of core and the eight extensions ran (after): pass
38535, fail 11, error 0, warn 1, skips 296 (gates and platform
skips). The 11 failures are the four CI failures that other lanes own,
none in this lane's code:

- test-guardrail1.R (1): brms's family list has `ordbeta`. Lane ordbeta.
- test-pooled-anova.R (3): D1, D2 against mice 3.20.0. Lane misc.
- frmtmb.sample test-draws-spellings.R (1): `posterior_predict(output
  = )`. Lane ppout.
- frmtmb.survival test-cox-bhaz.R (6): Cox knots. Lane cox.

The escaped warning was this lane's: test-nonfinite-gradient.R's
three-component ordinal mixture ends on its degenerate component at
logLik -539.2458847796 on the lane build and -539.2459171436 on the
base, and on the lane build also names two flat thresholds ("Standard
errors are not available for 2 of 14 parameters"; `mix3-before.txt`,
`mix3-after.txt`). Both are the valid degenerate end the test accepts;
the test now allows that warning too and passes 5/0/0, warn 0
(`fix.log`).

## Files

R: `R/links.R` (cauchit `logit_eta`; cloglog upper clamp; probit
asymptotic tail), `R/families.R` (`ord_cumulative_logpmf()`, new
`ord_cum_cat_lp()`, `ord_cumulative_logpmf_cs()`, the cumulative OSA
density, new `hurdle_cum_combine()` and the two hurdle densities,
`ord_seq_lpdf_ad()`, `ord_log_hazard_sum()`, `acat_general_E()`, new
`acat_general_lp()`, `acat_general_lpdf()`, the dirichlet_multinomial
density and the multinomial simulator), `R/thres.R`
(`thres_lpdf_cumulative()`, `thres_lpdf_seq()`,
`thres_lpdf_acat_general()`), `R/families-simplex.R` (the dirichlet
density). `man/frmtmb-links.Rd` (roxygen). `NEWS.md`.

Tests: new `test-ordinal-tails.R`, `test-softmax-tails.R`; changed
`test-brms-likelihood.R` (rows 12e, 12h, the 16g comment, new 16h,
22c), `test-ordinal-mixture-brms.R`, `test-nl-brms.R`,
`test-numerical-robustness.R`, `test-nonfinite-gradient.R`.

dev: this file, `dev/upstream-bugs.md` (status of brms-1, -2, -8, -15,
-16, -20), `dev/test-backlog.md`, and the scripts `dev/ordinal-r87-*`.

## Not done, and why

- frmtmb's dead plain-difference branches (`q` NULL) in the ordinal
  densities are kept: every ordinal link now has a log-odds form, so
  they are unreachable through `ord_link()`, but removing them is not
  this lane's change and would widen the diff.
- The tie at |eta| = 1e16 (above): brms has the same limit.

## Needs the user

Nothing. The floor: this lane's gated rows need brms (>= 2.24.0): row
22c, 12h's softit, 16h, the logit hurdle checks, the nonlinear cauchit
checks, row 12e's seed, and the brms `log_lik()` comparison in
test-ordinal-tails.R. No version switch was written.

## OpenBLAS, sessions, R CMD check

OpenBLAS with LAPACK (`dev/ciharden-openblas.sh <ver> lapack`, 4
threads), 14 files (`blas0.3.26.log`, `blas0.3.32.log`): 14 of 14 ran
under each version, fail 0 and error 0 under each. One escaped warning
under both, in test-ordinal-mixture.R, "simulate() draws from the
fitted category distribution": the fit ends on its degenerate
component, and the standard-error check also names a collapsed
threshold. That is a rounding-decided branch on 0.86.0 too. Under
OpenBLAS 0.3.26 with x moved by k * 2e-15 relative, k = 0..19
(`dev/ordinal-r87-omx.R`, `omx-before-ob26.txt`, `omx-after-ob26.txt`),
7 of 20 fits on 0.86.0 and 3 of 20 on the lane build give that warning.
All 40 name the degenerate component, and all end at logLik -380.1897
(from -380.18985662 to -380.18972993). The unmoved data happen not to
give it on 0.86.0 (`t-mix-before-0.3.26.txt`, `-0.3.32.txt`: warn 0).
The test now allows it, and passes 155/0/0, warn 0, under 0.3.26,
0.3.32 and the reference BLAS (`t-mix-after-*.txt`).
`dev/ciharden-out/` was deleted afterwards.

Sessions (`r87sess.log`, the lane's copy of run-sessions.sh with
brms 2.24.0): 27 of 27 sessions ran. Every failure is in one of the four
other lanes' files above (core 4 per order, frmtmb.sample 1,
frmtmb.survival 6); err 0 and warn 0 in all 27. Core counts 353 of 366
files and frmtmb.sample 87 of 92. The missing files are brms-gated
files that skip at file level and so leave no row (test-brms-suite-*,
test-latres-newrow-brms.R, test-linpred-layers-brms.R,
test-me-newdata-brms.R). 70 LEAK lines, every one tagged "with load
of" or "extension session state"; none is untagged.

R CMD check --as-cran of core (`dev/ordinal-check/core/check.log`,
R_LIBS lane library, uplib-r87, rellib-r25, user library):
`Status: 1 ERROR, 1 NOTE`. The NOTE is the HTML manual's. The ERROR is
the tests, `[ FAIL 4 | WARN 0 | SKIP 640 | PASS 22343 ]`, whose four
failures are test-guardrail1.R:170:3 (ordbeta) and
test-pooled-anova.R:57:3, :59:3 and :68:3 (misc). Row 22c is gated and
skips under the check; it passes in the gated run. The check ran
before the test-ordinal-mixture.R edit, which only widens that test's
allowed warnings.

# Lane ordinal: disc, threshold structures and acat links

Base: 57c25589 (frmtmb 0.66.0), branch `wt-ordinal`, uncommitted.
Reference: brms 2.23.0, read from its source (`dev/ordinal-brms-read.R`,
`-read2.R`, `-read3.R`, `-grep.R`) and from its generated Stan code and
data (`dev/ordinal-brms-code.R`); outputs are the matching
`dev/ordinal-log-brms-*.txt`.

## Punch round 1 (review `dev/reviews/2026-09-30-ordinal.md`)

Verdict of round 0: NOT MERGEABLE, three blockers and seven minors.
What changed, with the evidence. The earlier sections are round 0's
record; where this section withdraws one of them, that section says so.

**B1. Loop closures in `draws_ordinal_cols()` (frmtmb.sample).** The
maps read `K` and `dd` from the loop frame, so every block took the
last block's. Fixed by building each block in `draws_ordinal_block()`,
whose closures own their values. New test: two ordinal responses of
different families and threshold counts (5 and 3 categories), under
flexible, equidistant, and equidistant beside sum_to_zero;
`posterior_epred()` at the first and last draw against brms's R-side
density at the stored columns, and each stored `delta_<resp>` against
the stored spacing. On the round-0 lane build it fails
(`dev/ordinal-p1-log-ts-draws-before.txt`: pass=32 fail=3 err=1; the
flexible epred is off by 0.121, `delta_y` by 0.791, the mixed model
stops in sampling). After the fix: pass=44 fail=0
(`dev/ordinal-p1-log-ts-draws-after.txt`). The review's own scripts on
the fixed build: `dev/ordinal-p1-log-mvsilent.txt` (max |delta_y -
spacing| = 0, was 1.48) and `dev/ordinal-p1-log-mvdraws-lane.txt` (all
four shapes give `posterior_epred()`).

**B2. The family-default `disc` is hidden.** `ord_family_tail()` sets
`fam$hidden_fixed_dpars <- "disc"` for all five families.
`lp_hidden_fixed()` is TRUE for a constant linear predictor whose dpar
the family hides and whose value is the family's own default; such a
predictor is left out of the `Links:` string (`family_link_str(fam,
shown =)`, with `lp_shown_dpars()` naming a modeled disc), the
`Fixed dpar:` block and `summary()$fixed_dpars`, the summary's
coefficient blocks, `fixef(flatten = TRUE)` (and so `frm_bootstrap()`'s
default statistic and `allFit`'s table) and `coef()`. The mapped
coefficient stays in the objective. A disc the user fixes at another
value (`bf(disc = 2)`) still shows. `test-thres-refit.R` is back to the
base file; `test-ordinal.R` and `test-xbeta-zibb-hurdle-cum.R` pin the
hidden forms.

Against rellib-r4, `dev/ordinal-p1-bitwise.R` (the review's 26-model
script, copied; data seed 20261002) and
`dev/ordinal-p1-bitwise-compare.R`, log
`dev/ordinal-p1-log-bitwise-compare.txt`: 570 of 581 outputs
`identical()`. `summary()`, `print()`, `fixef()`, `fixef(flatten =
TRUE)`, `coef()`, `vcov()` and `confint()` are identical on every
flexible ordinal model (cumulative logit, probit with `(1 | g)`,
cloglog with `thres(gr = )`, ordered factor, sratio with `cs()`,
sratio cauchit, cratio cloglog with `(1 | g)`, cratio probit_approx,
acat with `cs()`, acat with `thres(gr = )`, the ordinal-gaussian
multivariate model) and on the hurdle with disc modeled. The 11 that
differ, each intended:

- `default_prior()` of the two `thres(gr = )` models: the per-level
  `Intercept` rows of m7.
- the hurdle with disc at 1 (9 outputs): `summary()` and `print()` lose
  `disc = log` and `Fixed dpar: disc = 1`, `fixef(flatten = TRUE)`,
  `coef()` and the bootstrap lose the constant `disc_(Intercept)`
  (B2 for the hurdle, which on the base showed them); the draws carry
  `b_Intercept[k]` where the base had `tau_raw_k` (round 0's hurdle
  map), so `variables()`, the draws matrix and the draws summary
  differ by name, and `posterior_epred()` of the draws by at most
  1.1e-16, from the round trip through the stored thresholds; the
  sampled columns they share are identical.

So the coordinator's "identical on the hurdle" holds for every output
but the ones B2 asks to change there.

**B3. sum_to_zero with one threshold per vector.** The refusal is gone:
`thres_structure_check()` now refuses equidistant alone. A response
whose every threshold vector has one threshold holds them all at 0 and
has an empty `tau_raw`. That needed empty-block safety where names were
built with `paste0(cp, "_", seq_along(v))`, which recycles an empty
index to one name (`R/par-template.R`, `R/confint.R`,
`R/brms-names.R`, `R/interop.R`, `R/priors.R`, frmtmb.sample's
`draws-brms.R` and `methods-draws.R`, now `recycle0 = TRUE`), and the
empty block now reports its thresholds (`b_Intercept[a,1] = 0`) as brms
does. `dev/ordinal-p1-stz1.R` (seed 20261001,
`dev/ordinal-p1-log-stz1.txt`): with every `thres(gr = g)` level at two
categories and `disc ~ 0 + z`, cumulative, sratio and acat fit, the
logLik is brms's density at thresholds 0 to at most 7.7e-16 relative,
`fitted()` to 1.7e-16, `summary()`, `simulate()` and `predict(newdata
=)` run; the ungrouped two-category model equals
`glm(y == 1 ~ 0 + I(-x))` to 4.6e-16. New tests pin both.

**m1. Disc at a fixed point, and the inverse map.** New ungated tests:
each density (4 families, 2 links each, ungrouped and under `thres(gr
= g)`) is evaluated with `obj$fn()` at the fit's parameters with the
disc coefficient set to 0.7, against brms's R-side density there; the
threshold maps are inverted for every structure, ordered and not, on a
three-group layout; and frmtmb.sample's sum-to-zero `posterior_epred()`
is checked against brms at the stored columns. The review's four
escaping mutants, rebuilt from the current source by
`dev/ordinal-p1-mutants.R` into `dev/ordinal-p1-mutlib/` (removed after
the runs; the script rebuilds them), now fail ungated
(`dev/ordinal-p1-log-mut-*.txt`):

| mutant | test-ordinal-disc-thres.R | frmtmb.sample draws test |
|---|---|---|
| M2 acat logit data path, no disc | fail=1 | |
| M2b grouped sequential, no disc | fail=4 | |
| M2c cratio, no disc | fail=2 | |
| M3b sum-to-zero inverse, unordered | fail=1 | fail=4 |

**m2. Grouped flexible thresholds are bitwise again.** Their reported
thresholds go through the per-slice `ord_tau_from_raw()` map of the base
again; the running sum of `thres_tau()` rounded differently. In the
comparison above `cum_cloglog_gr` and `acat_gr` differ only by m7's
prior rows (their summaries and `vcov()` are identical).

**m3.** The comment in `test-brms-likelihood.R` now says the cratio
cloglog NaN depends on the data (a row with `disc * (mu - thres_k)`
above about 6.6 below its category), and a gated cratio cloglog row
with disc runs on seed 20260931, whose largest such value is 4.70:
identity to 5.7e-14 absolute (1.3e-16 relative), brms's gradient 1.6e-4
(`dev/ordinal-p1-cloglog.R`, `dev/ordinal-p1-log-cloglog.txt`; seed
20260930 has 8.75).

**m4.** brms defect 4 is wider than round 0 recorded: a multivariate
model with ONE equidistant response also fails ("delta_y not in
scope"), and so does an equidistant mixture (review log
`dev/ordinal-rev-log-defects.txt`). The hurdle logit `nthres + 2`
defect the review found is brms-1 of `dev/upstream-bugs.md` (on main
and in this tree); round 0's defects 1 to 5 are not in that file yet.

**m5.** NEWS says what changed on every output (the hidden disc, the
hurdle's hidden disc, the per-level prior rows) and replaces the
"unchanged to the bit" claim with the 570 of 581 comparison. The
multivariate `coef()` change the review saw is gone with B2.

**m6.** The disc-intercept warning also fires when the design has no
intercept column but spans one (`disc ~ 0 + h`), naming the columns
and advising to leave one out or hold them with a class `"b"` prior;
a prior on them silences it. Tested both ways.

**m7.** `default_prior()` shows `lb = 0` on `delta` for cumulative and
the hurdle (not for the unordered families, where brms has none), and
lists one `Intercept` row per level of `thres(gr = )`. Tested.

**New tests seen to fail on the round-0 lane build** (the review's
scratch install of it, `mut:` arm of `dev/ordinal-runtest.R`, logs
`dev/ordinal-p1-log-prepunch-*.txt`): core
`test-ordinal-disc-thres.R` pass=143 fail=10 err=2 (B2, B3, m6, m7),
`test-ordinal.R` fail=1 err=1, `test-thres-refit.R` fail=5,
`test-xbeta-zibb-hurdle-cum.R` fail=3, frmtmb.sample
`test-ordinal-disc-thres-draws.R` fail=3 err=1 (B1).

**Every suite again**, `dev/ordinal-run-par.sh` over all 329 files with
every gate set, logs `dev/ordinal-suite-p1all/`, totals
`dev/ordinal-p1-log-suite-sum.txt` (every log loads frmtmb from the
lane library):

    pkg files  pass fail err skip warn
    frmtmb   194 16058    8   0    0    0
    frmtmb.coupling    11   542    0   0    5    0
    frmtmb.eam    29  1743    0   0    3    0
    frmtmb.latent    10   359    0   0    2    0
    frmtmb.learn    15   500    0   0    2    0
    frmtmb.ode    11   547    0   0    1    0
    frmtmb.sample    44  2472    1   0    1    0
    frmtmb.spline    15   553    0   0    1    0

The 9 failures are the same 9 stale "now HOLDS" rows; every skip is a
`test-scale.R`. The gated `test-brms-likelihood.R`: pass=543 fail=0.

**R CMD check --as-cran** (`dev/ordinal-check.ps1`, built with vignettes
and manual from the final source): frmtmb `Status: 1 NOTE`, the
environmental V8 math-rendering note; frmtmb.sample `Status: OK`.

## What brms does

Read from brms 2.23.0, not recalled.

- **disc.** `cumulative()`, `sratio()`, `cratio()`, `acat()` and
  `hurdle_cumulative()` all list `dpars = c("mu", "disc")` (plus `hu`)
  and take `link_disc = "log"`; `links_dpars("disc")` is `log`,
  `identity`, `softplus`, `squareplus`. `brmsterms.brmsformula()` sets
  `pfix$disc <- 1` for every disc parameter nobody wrote, and Stan data
  then carries `disc = 1` (`real disc = 1` in transformed parameters).
  The density reads `disc * (thres - mu)` for cumulative and sratio and
  `disc * (mu - thres)` for cratio and acat
  (`brms:::stan_ordinal_lpmf()`, `dcumulative()` and kin), with `cs()`
  subtracted from the thresholds first (`Intercept - transpose(mucs)`).
  With `disc ~ z`, the Stan program declares `Intercept_disc` and
  `b_disc`, centers `X_disc` and reports `b_disc_Intercept`; its
  default prior is `normal(0, 1)` on `Intercept_disc` under every link
  but the identity, where it is `lognormal(0, 1)`
  (`brms:::def_dpar_prior()`). disc works with `cs()`, with
  `thres(gr = )` (`*_merged_lpmf` passes it) and with mixtures
  (`disc1`, `disc2`).
- **equidistant.** Parameters `first_Intercept` and `delta`;
  `Intercept[k] = first_Intercept + (k - 1) * delta`. `delta` has
  `lb = 0` for the ordered families (`prior_thres()`, `lb <-
  str_if(has_ordered_thres(bframe), "0")`) and no bound otherwise. The
  design is centered as for flexible thresholds. Class `Intercept`'s
  prior is on `first_Intercept`; no per-coef Intercept rows exist
  (`validate_prior(prior(..., class = Intercept, coef = 1))` fails:
  "do not correspond to any model parameter"). Default: `delta` flat.
  Under `thres(gr = )`: `first_Intercept_<k>` and `delta_<k>` per level
  (numbered, not named), prior rows `delta` plus one per level.
- **sum_to_zero.** `Intercept` declared as usual (ordered for the two
  ordered families), `Intercept_stz = Intercept - mean(Intercept)` used
  in the likelihood, `b_Intercept = Intercept_stz`, and the design is
  NOT centered (`stan_center_X()` is FALSE under sum_to_zero). The
  common location of `Intercept` is a direction the likelihood does not
  see; brms's default `student_t(3, 0, 2.5)` on class `Intercept`
  places it.
- **Refusals.** The constructor `match.arg`s `threshold` against the
  three names. `Cannot use equidistant and fixed thresholds at the
  same time` applies to mixtures only. Every structure's Stan data
  declares `int<lower=2> nthres` ungrouped and `int<lower=1>` per group
  under `thres(gr = )`, so brms cannot run an ungrouped two-category
  ordinal model at all.
- **acat off the logit.** `brms:::inv_link_acat()` and the generated
  `acat_<link>_lpmf` use `prod_{j<k} F(x_j) * prod_{j>=k} (1 - F(x_j))`,
  normalized, with `x_j = disc * (mu - thres_j)`.
- **fitted(scale = "linear").** `posterior_epred()` returns `mu` (plus
  `cs()` per threshold); `incl_thres = TRUE` of `posterior_linpred()`
  is the only per-threshold `disc * (thres - mu)` output. frmtmb's
  `fitted(scale = "linear")` already returned `eta`, or `eta + cs_k`
  per threshold under `cs()`, and disc does not enter either.

## What changed

Core (`R/families.R`, `R/thres.R`, `R/priors.R`, `R/confint.R`,
`R/methods-fit.R`, `R/frame.R`, `R/links.R`, `R/sampling-api.R`):

1. `cumulative()`, `sratio()`, `cratio()`, `acat()` take
   `link_disc = "log"` and `threshold = "flexible"` in brms's order and
   have dpars `mu`, `disc`, with `fixed_dpars = list(disc = 1)`, the
   route `hurdle_cumulative()` already used. Every density branch reads
   disc: the data path, the one-step (OSA) path, the grouped
   `thres(gr = )` densities, `ord_cat_probs()` and the simulators.
   `fam_sratio()` and `fam_cratio()` became one `fam_sequential()`.
2. The disc-intercept warning (`hurdle_cum_fit_check()`, now
   `ord_fit_check()`) runs for every ordinal family and names it.
3. `threshold = "equidistant"` and `"sum_to_zero"` on all five
   families. `thres_finalizer()` builds the structure once the count is
   known, from two factories every constructor leaves on the family
   (`ord_lpdf_make`, `ord_sim_make`, set by `ord_family_tail()`).
   `thres_layout()` carries the internal-parameter slice of each vector
   (`rstart`, `rend`) beside the threshold slice; `thres_tau()` maps
   the internal vector to the thresholds (taped and plain),
   `thres_raw_from_tau()` is its inverse, `thres_start()` gives start
   values. Internal parameters: equidistant `(tau_1, log delta)` for
   the ordered families and `(tau_1, delta)` otherwise; sum_to_zero the
   `K - 2` log increments of a centered ordered vector, or the first
   `K - 2` thresholds with the last minus their sum.
4. Consumers that read the threshold count off the internal vector now
   read `fam$thres$nthres`: `thres_ncat()`, the `cs()` coefficient
   length in `frame.R`, the refit pin `thres_pin_of_fit()`.
5. Priors: class `"delta"` (frmtmb's class list, brms's direct
   classes, resp-keyed), placed on delta with the log-Jacobian for the
   ordered families (the `"sd"` placement) and on the internal value
   otherwise; `group` selects a level of `thres(gr = )`. Under
   equidistant, class `"Intercept"` is the first threshold only, with
   the centering offset. Under sum_to_zero, class `"Intercept"` is
   refused with the reason (below). `default_prior()` lists `delta`
   (once, and once per level under `thres(gr = )`) and no `Intercept`
   under sum_to_zero.
6. Names: `variables()`, `hypothesis()` and `summary()$spec_pars`
   report `delta` (`delta_<k>`, `delta_<resp>`) through
   `ord_delta_info()`; `summary()` gives its Wald interval on the log
   scale, mapped back. `b_Intercept[k]` comes from the family's map.
7. `acat()` takes brms's six links; off the logit the density is
   `acat_general_E()` (data, OSA, grouped and probability paths).
8. `hurdle_cumulative()` declares its inverse threshold map, so its
   draws carry `b_Intercept[k]`.

frmtmb.sample (`R/draws-brms.R`, `R/sample.R`, `R/methods-draws.R`):

9. An ordinal draws block may report more names than it has internal
   parameters. The first `R` replace the internal columns in place and
   the rest (the thresholds past `R`, and `delta`) are appended before
   `lp__`, the mixture-weight pattern; the inverse drops them.
10. Default prior `normal(0, 1)` on the intercept of `disc` under every
    link but the identity; the identity case is named in the
    disclosure.
11. `posterior_linpred(incl_thres = TRUE)` is still refused, with a
    reason that no longer misstates brms (below).

Tests: `test-ordinal-disc-thres.R` (new), rows 12e to 12h of
`test-brms-likelihood.R` (gated), frmtmb.sample's
`test-ordinal-disc-thres-draws.R` (new); `helper-brms.R` translates
`first_Intercept`, `delta`, `Intercept_<k>` and the uncentered
sum-to-zero `Intercept`; `helper-brms-suite.R` (and its frmtmb.sample
copy) views a constant dpar as brms's data slot, the family's threshold
count as `nthres`, and brms's `Z_<id>[_<dpar>]_<k>`. Adjusted:
`test-ordinal.R` (the link string, acat links), `test-brms-families.R`
(acat links), `test-mv-gaps.R` and frmtmb.sample's
`test-ordinal-draws-names.R` (hand-built parameter vectors that must
now drop the mapped disc coefficient), `test-thres-refit.R`
(`fixef(flatten = TRUE)` carries `disc_(Intercept)`),
`test-xbeta-zibb-hurdle-cum.R` (the lifted refusal).

## Measurements

### The flexible model is unchanged to the bit

`dev/ordinal-bitwise.R` (seed 20260930, n = 300), base against lane,
`identical()` on `opt$par`, `logLik`, `fitted()` and the OSA residuals
(`dev/ordinal-log-bitwise-compare.txt`):

    cumulative                 par TRUE  logLik TRUE  fitted TRUE  osa TRUE
    cumulative_probit          par TRUE  logLik TRUE  fitted TRUE  osa TRUE
    sratio_cs                  par TRUE  logLik TRUE  fitted TRUE  osa TRUE
    cratio_cloglog             par TRUE  logLik TRUE  fitted TRUE  osa TRUE
    acat_cs                    par TRUE  logLik TRUE  fitted TRUE  osa TRUE
    cumulative_thres_gr        par TRUE  logLik TRUE  fitted TRUE  osa TRUE
    hurdle                     par TRUE  logLik TRUE  fitted TRUE  osa TRUE

### Against brms's compiled Stan program

`dev/ordinal-lpcheck.R` runs the suite's own `brms_lp_check()`
(flat priors; check A value, check B brms's gradient at frmtmb's
optimum) at seed 20260930, n = 300, fits to `grad_tol = 1e-6`. Output
`dev/ordinal-log-lpcheck.txt`, summarized by
`dev/ordinal-lpcheck-sum.R` into `dev/ordinal-log-lpcheck-sum.txt`:

    rows run: 31
    identities held (LPCHECK lines): 28
    rows that stopped with an error: 3
    largest |const| / max(1, |logLik|): 2.6e-16
    largest brms gradient at frmtmb's optimum: 0.000229

The 28 cover disc on all four families (cumulative under the logit
and the probit, sratio and acat under the logit, cratio under the
probit), disc beside `cs()`, `link_disc = "softplus"`, equidistant and
sum_to_zero on all four families and the hurdle, both structures and
disc under `thres(gr = )`, and acat under probit, cloglog, cauchit and
probit_approx. The same shapes are rows 12e to 12h of
`test-brms-likelihood.R`. The three errors are brms's (next section).

### brms 2.23.0 defects met (recorded, not filed)

`dev/ordinal-brms-defects.R`, output `dev/ordinal-log-brms-defects.txt`:

1. `cratio("cloglog")` with a modeled disc: brms's `log_prob` at
   frmtmb's optimum equals frmtmb's logLik (-441.1943809182 both), but
   its gradient is NaN in four of six entries, while frmtmb's own
   gradient there is 1.9e-4. At other points (disc slope 0; x slope
   halved) brms's gradient is finite. brms's line is `q[k] =
   log1m_exp(-exp(disc * (mu - thres[k])))`. The Stan identity row uses
   cratio probit instead; cratio cloglog without disc is row 12.
2. `cumulative(threshold = "sum_to_zero")`, logit, disc at 1: brms
   emits `ordered_logistic_glm_lpmf(Y | X, b, 0)`, the literal 0 as the
   thresholds, and stanc refuses it. The probit link and a modeled disc
   take other paths and compile; both are rows.
3. `acat("softit")`: brms's `softit()` helper divides a vector by a
   vector with `/`, which the installed stanc refuses, so no softit
   model compiles. acat softit is checked on brms's R side
   (`brms:::dacat()`) instead.
4. A multivariate or mixture model with equidistant thresholds declares
   `delta` twice (`stan_thres()` suffixes the prior with the group only)
   while the transformed parameters use `delta_y`, `delta_mu1`; stanc
   refuses it (`dev/ordinal-mv.R`, `dev/ordinal-log-brms-code.txt`).
   frmtmb names them as brms's transformed-parameter code does,
   `delta_y` and `delta_y2`.
5. brms's R side reads `probit_approx` as the exact `pnorm()`
   (`brms:::inv_link()`), its Stan program as `Phi_approx`. frmtmb
   follows the likelihood; `test-ordinal-disc-thres.R` checks its
   probit_approx acat against brms's formula with `Phi_approx`.

### Against brms's R-side densities

`test-ordinal-disc-thres.R` compares frmtmb's `fitted()` probabilities,
its simulator's `ord_cat_probs()` and its logLik with
`brms:::dcumulative()`, `dsratio()`, `dcratio()`, `dacat()` at frmtmb's
estimates, for 4 families x 3 structures with `disc ~ 0 + z`, grouped
acat, the hurdle and the five non-logit acat links: probabilities to
`1e3 * .Machine$double.eps`, logLik to 1e-12 relative. The OSA branch
of every density against its data branch, all rows kept
(`dev/ordinal-osa2.R`, `dev/ordinal-log-osa2.txt`): at most 1.43e-15
relative (cumulative equidistant).

### The base build refuses what the lane fits

`dev/ordinal-base-behavior.R` (seed 20260930), outputs
`dev/ordinal-log-base-behavior-{base,lane}.txt`: on the base,
`bf(y ~ x, disc ~ 0 + z)` with `cumulative()` stops "dpar(s) not
available", `hurdle_cumulative(threshold = "equidistant")` and
`"sum_to_zero"` stop "is not implemented", `acat("probit")` stops, and
`brmsfamily("sratio", threshold = "equidistant")` stops "has no
argument"; the lane fits all five. The new tests on the base:
`dev/ordinal-log-t-disc-thres-base.txt` (pass=1 err=10: nine blocks stop
at the missing `threshold` argument and the disc block behaviorally,
"dpar(s) not available") and
`dev/ordinal-log-ts-disc-thres-base.txt` (pass=0 fail=3 err=3: the
hurdle's draws are `tau_raw_k`, and the disc intercept has no default).

### Other

- Multivariate (`dev/ordinal-mv.R`, `dev/ordinal-log-mv.txt`): two
  ordinal responses, equidistant each, disc on one: `variables()`
  gives `delta_y`, `delta_y2`, and the joint logLik is the sum of the
  univariate fits' to 7.54e-12 relative. That is a measurement at two
  separately converged optima, not an identity at a shared point.
- frmtmb.sample (`dev/ordinal-sample-smoke.R`,
  `dev/ordinal-log-sample-smoke.txt`, seed 20260930, sampler seed 3):
  sum-to-zero draws sum to zero to 1.11e-16; equidistant draws carry
  `b_Intercept[1..4]` and `delta`. The round-trip lines in that log
  compare the wrong pair of matrices and are superseded by
  `test-ordinal-disc-thres-draws.R`, which maps the internal matrix
  forward and compares with the stored columns.
- With `disc ~ z` and the thresholds flat (frmtmb.sample's standing
  policy), the smoke's equidistant posterior was wide (thresholds from
  about -60 to 79 in the 95% intervals, `Intercept_disc` -2.3): only the
  `normal(0, 1)` on the disc intercept places the common scale, and
  flat thresholds reward large ones through their volume. brms's
  `student_t(3, 0, 2.5)` on the thresholds is what keeps brms's version
  sensible. `disc ~ 0 + z` is the spelling to use.

## Every suite, one file per process

`dev/ordinal-run-par.sh` over `dev/ordinal-jobs-all.txt` (all 329 test
files of frmtmb and its seven extensions, lane library first, the base
build behind it for the six extensions this lane did not change;
`NOT_CRAN`, `FRMTMB_BRMS_FIT_TESTS`, `FRMTMB_DRMTMB_FIT_TESTS` and
`FRMTMB_FUZZ` all set), then the 11 files changed or fixed after that
run again (`dev/ordinal-jobs-rerun.txt`). Logs in
`dev/ordinal-suite-all/` and `dev/ordinal-suite-rerun/`, totals from
`dev/ordinal-suite-sum.R` (`dev/ordinal-log-suite-sum.txt`):

    first run: 329 files; rerun: 11 files
                 pkg files  pass fail err skip warn
              frmtmb   194 15993    8   0    0    0
     frmtmb.coupling    11   542    0   0    5    0
          frmtmb.eam    29  1743    0   0    3    0
       frmtmb.latent    10   359    0   0    2    0
        frmtmb.learn    15   500    0   0    2    0
          frmtmb.ode    11   547    0   0    1    0
       frmtmb.sample    44  2443    1   0    1    0
       frmtmb.spline    15   553    0   0    1    0

The 9 failures are the 9 ported rows below, failing as "now HOLDS"
against their recorded verdicts. Every skip is a `test-scale.R`.
Four files failed on the first run because of this change and were
fixed in the tests, not the package: `test-mv-gaps.R` and
`test-ordinal-draws-names.R` hand-build a parameter vector from the
template and now drop the mapped disc coefficient;
`test-thres-refit.R` expects `fixef(flatten = TRUE)` to carry
`disc_(Intercept)`; `test-xbeta-zibb-hurdle-cum.R` asserted the old
refusal of `threshold = "equidistant"`.

## R CMD check --as-cran

`dev/ordinal-check.ps1`, built with vignettes and the manual inside
`dev/ordinal-check/<pkg>/`, `R_LIBS` = lane library, base build, user
library, `_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`:

- frmtmb: `Status: 1 NOTE`, the environmental "Skipping checking math
  rendering: package 'V8' unavailable" on the HTML manual. The tarball
  predates one comment-only edit (the log-space note moved into
  `ord_cumulative_logpmf()`) and the helper edit below; neither is
  code a check runs.
- frmtmb.sample: first run `Status: 1 WARNING`, "'::' or ':::'
  import not declared from: 'Matrix'": the `Z` view in the shared
  brms-suite helper called `Matrix::rowSums()`, and frmtmb.sample runs
  a copy of that helper without declaring Matrix. The view now uses a
  matrix product; the second run is `Status: OK`, and the six standata
  rows still hold after the change (`dev/ordinal-log-g-test-brms-suite-standata.R.txt`).

## Ported brms-suite rows that now hold

Gated runs on the lane build (`dev/ordinal-log-g-*.txt`, and the full
suite above). The verdict file is not edited; these rows fail as stale
"now HOLDS" until consolidation:

| row | package | recorded | now |
|---|---|---|---|
| priors:14 | frmtmb | cannot transfer | holds |
| standata:724 | frmtmb | cannot transfer | holds (constant dpar as a data slot) |
| standata:725 | frmtmb | cannot transfer | holds |
| standata:738 | frmtmb | cannot transfer | holds |
| standata:739 | frmtmb | cannot transfer | holds (Z view) |
| standata:740 | frmtmb | cannot transfer | holds (Z view present, so not hollow) |
| standata:745 | frmtmb | cannot transfer | holds (Z view) |
| families:37 | frmtmb | divergence | holds |
| families:37 | frmtmb.sample | divergence | holds |

standata:724 and :745 are outside this lane's families: they flip
because the standata view now carries constant dpars and brms's `Z`
columns, which :725, :739 and :740 needed.

## Decided, and why

- **sum_to_zero estimates `K - 2` directions**, not brms's `K - 1`
  parameters with a flat direction: under maximum likelihood a flat
  direction is a singular Hessian. The reported thresholds are the
  same function of the likelihood's parameters as brms's
  `b_Intercept`. The price is brms's class `Intercept` prior, which is
  about the uncentered vector; frmtmb has no such parameter and refuses
  the class there, naming `prior = list(tau_raw = )` for the free
  directions. A prior on the centered thresholds would be a different
  prior under the same name.
- **Two-threshold minimum, for equidistant only.** Equidistant on a
  single threshold is refused: `delta` has nothing to measure. WITHDRAWN
  in punch round 1 for sum_to_zero: round 0 also refused a response
  whose every threshold vector has one threshold, and said brms refuses
  it, which is false under `thres(gr = )` (brms declares the grouped
  count `int<lower=1>`). A single zero-sum threshold is 0, a vector with
  no parameter; it is fitted now, grouped and ungrouped (see Punch
  round 1, B3).
- **`Fixed dpar: disc = 1` printed on every ordinal summary** in round
  0, with `disc = log` on the `Links:` line and `disc_(Intercept)` in
  `fixef(flatten = TRUE)`. WITHDRAWN in punch round 1: the project rule
  is to match brms, which shows none of it, so a disc held at its
  family default is now hidden everywhere it showed, the hurdle's
  included (see Punch round 1, B2).
- **The disc constant is a mapped coefficient** (the existing
  `fixed_dpars` route), so every ordinal fit's `betad` gains one mapped
  entry. `opt$par` is unchanged; code that hand-builds a parameter
  vector from `parList()` must drop `frame$betad_fixed_idx`, which is
  what `test-mv-gaps.R` needed.

## Not done, and why

- **Ordinal mixtures** stay refused (unchanged): brms allows them with
  `disc1`, `disc2` and fixed thresholds across components, and its
  equidistant mixture does not compile (defect 4).
- **`thres(gr = )` and `cs()` for `hurdle_cumulative()`** stay refused
  (unchanged); brms fits both.
- **`posterior_linpred(incl_thres = TRUE)`** in frmtmb.sample stays
  refused; brms returns `disc * (thres - mu)` per threshold for any
  ordinal family. Its refusal text said brms supports it "for
  cumulative families alone", which brms 2.23.0 does not
  (`posterior_epred.brmsprep()` tests `is_ordinal()`); the text and the
  argument's documentation now say what brms does.
- **The scale tier** (`test-scale.R` of the extensions,
  `FRMTMB_SCALE_TESTS`) was not run: it times the extensions' own
  objectives, which no ordinal family reaches. Those files report
  skips in the run below.
- **A fixed disc in `variables()`.** brms lists `disc` (a transformed
  parameter, 1) on every ordinal fit; frmtmb lists no fixed dpar
  anywhere (pre-existing, all families).
- **Class `"Intercept"` with `coef` on ordinal thresholds** stays
  unaddressable (pre-existing); brms lists per-threshold rows under
  flexible and sum_to_zero.
- **`confint()`** names ordinal internal parameters `tau_raw_k`
  (pre-existing); under equidistant `tau_raw_2` is `log(delta)`.
- **The compat table** (`R/compat.R`) gained no rows for the
  structures or disc; frmtmb.eam's tests read that table.
