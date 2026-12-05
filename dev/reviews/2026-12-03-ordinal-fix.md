# Fix round 1: lane ordinal, round of 2026-12-03

Answers to `dev/reviews/2026-12-03-ordinal.md`, finding by finding.
Builds: base `rellib-r25` (0.86.0), lane `wt-ordinal-lib`, both with
brms 2.24.0 from `uplib-r87`. My logs are in `dev/ordinal-r87-out/`
(`fx/` from driver 3, `fx4/` from driver 4); the review's scripts were
rerun unchanged except where noted.

## HIGH 1. OSA residuals of cumulative() with cs(): fixed

The one-step density cannot select the observed category by indexing,
because its response is on the tape, so each category's term is still
multiplied by its indicator. The term is now a finite number in every
case: the category's signed probability on a scale shifted to the
observed category (`ord_cumulative_osa()`, R/families.R). With
`L_k = log |P_k|`, `s_k = sign(P_k)` and `m = sum_k sel_k L_k`, the
density is `m + log(sum_k sel_k s_k exp(min(L_k - m, 0)))`. A non-observed
category contributes 0 times a finite number. The observed category
gives its log probability, NaN when its pair crosses, and `-Inf` when
the pair touches, as the data path does.

The review's script (`fx/rv-osa-lane.txt`):

    OSA cs logit    data: -2.2200908013 -1.3132616875 -0.9740769842 | osa: -2.2200908013 -1.3132616875 -0.9740769842
    OSA cs probit   data: -1.897905061 -1.841021645 -1.175911762 | osa: -1.897905061 -1.841021645 -1.175911762
    OSA cs cauchit  data: -2.278708595 -1.386294361 -1.042941898 | osa: -2.278708595 -1.386294361 -1.042941898
    OSA WARNING 2 of 300 one-step-ahead residuals are not finite

That is base's 2 of 300; the first lane build gave 300 of 300.

New tests, `tests/testthat/test-ordinal-tails.R`:

- "a crossed cs() category leaves the other rows' one-step density":
  the review's three rows under logit, probit and cauchit. The OSA
  density equals the data path where the observed category does not
  cross. A row that takes the crossed category is NaN on both paths.
- "a cs() fit with two crossed rows keeps its other residuals": the
  review's n 300 fit. Every residual off the crossed rows is finite.

Seen failing with the first lane build's one-step code, put back into
the fixed namespace by `dev/ordinal-r87-fx-v1osa.R`
(`fx-v1osa-v1.txt`, `fx-v1osa-fixed.txt`):

    V1OSA v1 [a crossed cs() category ...] nb=12 failed=6
    V1OSA v1 [a cs() fit with two crossed rows ...] nb=2 failed=1
    V1OSA v1 residuals not finite: 300 of 300
    V1OSA fixed [...] nb=12 failed=0;  [...] nb=2 failed=0
    V1OSA fixed residuals not finite: 2 of 300

Other places that sum indicator times log term:

- sratio/cratio OSA (`ord_seq_lpdf_ad()`): log hazards of stopping
  and going on, finite for a finite log odds.
- acat OSA (`acat_general_lp()`): partial sums of finite log odds.
- Categorical OSA: linear terms.
- Every data path selects by row: `ord_cumulative_logpmf()`,
  `ord_log_hazard_sum()`, `acat_general_lpdf()`, the grouped
  densities, and the hurdle, which overwrites its zero rows.
- Grouped thresholds, the hurdle and ordinal mixtures refuse OSA by
  name. The fitted objective and the mixtures read the data paths.

## MEDIUM 2. Fit time: profiled, then cut

Profile (`dev/ordinal-r87-fx-prof2.R`): operations per row on a 50-row
tape, and 50 x (fn + jac) on a 5000-row tape, min of 2
(`fx-prof2-before.txt`, `fx-prof2-after.txt` for the first lane build,
`fx-prof2-after2.txt` for this one):

| tape | base ops/row | first build | this build | base s | first s | this s |
|---|---|---|---|---|---|---|
| bernoulli logit | 13 | 13 | 13 | 0.06 | 0.07 | 0.06 |
| bernoulli probit | 41 | 70 | 41 | 0.18 | 0.22 | base's tape |
| bernoulli cloglog | 29 | 58 | 29 | 0.14 | 0.16 | 0.14 |
| bernoulli cauchit | 13 | 21 | 13 | 0.02 | 0.14 | 0.02 |
| cumulative logit | 28.0 | 13.0 | 13.0 | 0.16 | 0.06 | 0.06 |
| cumulative probit | 160.0 | 107.3 | 70.8 | 0.78 | 0.26 | 0.23 |
| cumulative cloglog | 96.3 | 76.2 | 51.0 | 0.28 | 0.16 | 0.16 |
| cumulative cauchit | 16.9 | 24.8 | 24.8 | 0.01 | 0.07 | 0.13 |

Where the time went: the per-row density was already cheaper on the
first lane build. Each category is formed only on its own rows, so a
row evaluates one or two log odds where the masked form evaluated
four. The cost was in the link fields, which every bernoulli and
binomial fit evaluates on every row: probit's tail series, cloglog's
three clamps, and cauchit's tails, which put the binomial cauchit fits
on the robust path. In the random-effect probit objective
(`dev/ordinal-r87-fx-prof3.R`), swapping in the old probit log odds
made the first lane build's gr equal to base's: 0.063 and 0.050 s
against 0.064 and 0.058 s (`fx-prof3-after.txt`, `fx-prof3-before.txt`).

Fix: every new form is a separate field, `ord_logit_eta`, which only
the ordinal families read (`ord_q()`). `logit_eta` is the 0.86.0 form
bit for bit for probit and cloglog, and absent for cauchit as before.
So the binomial-type densities are 0.86.0's tape.

- probit `ord_logit_eta`: the quadratic and the tail's log term,
  `log1p(|d| / 1000)`. It leaves out the series remainder (under
  1e-6, 2e-12 relative), and the probit is unchanged inside 1000.
- cloglog `ord_logit_eta`: one upper clamp, at 500 (finding 3).
- cauchit `ord_logit_eta`: `log(atan(v)) - log(atan(1 / v))` with
  `v = exp(asinh(x))`. Its cost is below.

### The review's timings, base and lane interleaved, two runs each

`dev/reviews/ordinal-rv-perf.R` (n 5000, 5 categories), order base,
lane, lane, base; fit = min of 2 fits per run (`fx/time-perf-*.txt`):

| case | base fit | lane fit | base fn+gr | lane fn+gr |
|---|---|---|---|---|
| cumulative logit (1\|grp) | 1.91, 1.84 | 1.89, 2.01 | 0.0195, 0.0190 | 0.0195, 0.0195 |
| cumulative probit (1\|grp) | 12.09, 11.44 | 10.62, 11.64 | 0.1125, 0.1190 | 0.1020, 0.1245 |
| cumulative logit cs (1\|grp) | 2.97, 2.78 | 3.42, 3.25 | 0.0210, 0.0300 | 0.0335, 0.0190 |
| cumulative logit gr (1\|grp) | 2.95, 3.21 | 3.33, 3.42 | 0.0325, 0.0335 | 0.0210, 0.0320 |
| sratio logit (1\|grp) | 4.13, 4.11 | 3.83, 3.65 | 0.0400, 0.0375 | 0.0295, 0.0395 |
| acat probit (1\|grp) | 46.81, 39.75 | 27.47, 27.08 | 0.4380, 0.4275 | 0.2870, 0.2980 |
| cumulative logit fixed | 0.14, 0.17 | 0.20, 0.12 | 0.0030, 0.0030 | 0.0015, 0.0030 |
| cratio cloglog disc | 0.61, 0.67 | 0.62, 0.61 | 0.0050, 0.0040 | 0.0040, 0.0055 |

These are driver 3's lane, whose ordinal log odds are those of this
build; the probit's `|d|` was formed with abs() there and with sign()
here (finding 3's note), one operation either way. The ordinal fits
are within 0.94x to 1.03x of base, and acat probit takes 0.63x. The
cs() fit is 1.16x (3.25 to 3.42 s against 2.78 to 2.97 s). Its fn + gr
is within the noise of the 10 ms clock (0.019 to 0.034 s on both
builds), so the difference is in the optimizer path, which moves when
the gradient moves by an ulp. logLik is equal to 10 digits in every
case, and to 1e-10 for cumulative probit (-7430.3679463525 against
...3524).

`dev/reviews/ordinal-rv-probit2.R` (bernoulli with (1 | grp), n 2e4,
min of 2 fits per run) and `ordinal-rv-probit.R` (the log odds alone,
n 1e5, 50 x (fn + jac)) on this build, order base, lane, lane, base
(`fx4/time-*.txt`). The binomial-type densities read `logit_eta`,
which is 0.86.0's code, so the two builds record the same tape; the
spread is the machine's:

| case | base | lane | review's first-build ratio |
|---|---|---|---|
| bernoulli probit fit | 17.03, 15.72 s | 16.36, 17.47 s | 1.28 |
| bernoulli cloglog fit | 9.03, 7.42 s | 9.11, 9.22 s | 1.34 |
| bernoulli cauchit fit | 1.14, 1.02 s | 1.02, 0.98 s | 9.4 |
| probit log odds, tape | 3.84, 3.81 s | 3.74, 3.64 s | 1.25 |
| cloglog log odds, tape | 1.59, 1.51 s | 1.53, 1.47 s | 1.70 |
| logit log odds, tape | 1.04, 0.95 s | 1.01, 1.14 s | |

logLik is the same to all 10 digits printed in every fit
(-11373.6783757005, -11403.3865756844, -11431.5697942850). Base's own
two passes differ by up to 1.22x (cloglog 9.03 against 7.42 s).

### Ordinal cauchit: why it stays above 1.15x

Superseded by "Fix round 2" at the end: the atan2() forms are exact
and cost no more than 0.86.0's form.

The review's coordinator proposed the small tail as `atan(1 / |x|) /
pi` and the large tail as 1 minus that: two atan and two log. I
compared it and two other exact candidates with the current form,
against a 256-bit Rmpfr reference that reads each tail directly, over
|x| from 1e-300 to 1e300 and at 0, on doubles and on the tape
(`dev/ordinal-r87-fx-cauchy.R`, `fx-cauchy.txt`):

| form | value max error | derivative max rel (abs x < 1e150) | derivative at 0 (true 1.27324) |
|---|---|---|---|
| A current: exp(asinh), 2 atan, 2 log | 2.1e-16 | 2.6e-16 | 1.273240 |
| A2: A with one log of the ratio | 2.2e-16 | 3.0e-16 | 1.273240 |
| B proposed: sign(x), atan(1 / abs(x)), 2 log | 2.0e-16 | NaN at 0; 0 for 0 < abs(x) <= 1e-160 | NaN |
| D: sign-free, 2 atan, 2 log, clamps | 2.0e-16 | 1 (0 for abs(x) >= 1e10) | 1.273240 |

B is exact in value but not in derivative. x = tau - eta = 0 happens
whenever a linear predictor sits on a threshold, and there B's
derivative is NaN. For 0 < |x| <= 1e-160 it is 0, because q is an odd
function written as sign(x) times g(|x|), whose taped derivative at 0
is sign(0) = 0, and 1 / x^2 overflows near 0. D avoids the sign, but
its clamp `x / max(|x|, 1)` has a derivative that cancels only to
rounding, and that rounding swamps the small tail's derivative from
|x| = 1e10.

Cost, `dev/ordinal-r87-fx-ctime.R`: cumulative("cauchit"), 5000 rows,
500 x (fn + jac), min of 3, two interleaved passes (`fx-ctime.txt`):

    CTIME before ops/row 16.9  0.170 s   0.170 s
    CTIME A      ops/row 27.2  0.780 s   0.750 s
    CTIME A2     ops/row 25.7  0.740 s   0.770 s
    CTIME B      ops/row 30.3  0.780 s   0.820 s

B is no cheaper than A, and A2 not measurably. The cost is the
transcendental operations. 0.86.0 forms a category from two atan and
one log. Every exact form forms each log odds from at least two atan
and two log (A: six transcendental operations; B: three plus a sign),
and the log space difference adds two logspace operations. So A stays,
at 4.5x base on this tape and about 10x on the random-effect gradient
(`fx/time-prof3-*.txt`: gr 0.0025 to 0.0035 s base, 0.0285 to 0.032 s
lane). The plain form it replaces lost a category from |eta| = 1e8
(2.25e-2 relative there, `probe-before.txt`). Ordinal cauchit models
pay this; no other family does.

## LOW 3. cloglog NaN gradient below 709.78: fixed, and the claim made exact

The ordinal clamp is at 500, not 709.78. The review's
`ordinal-rv-cll.R` on this build (`fx/rv-cll-lane.txt`): every value
and derivative from x = 600 to 709.78 is finite. log(1 - F) is
-1.404e+217, the stand-in, with derivative 1 (cumulative y = 4);
log F is -x with derivative -1 (y = 1). Base gave Inf there and the
first lane build NaN. The clamp lands on the multiple of eta's ulp
nearest its bound. From 500 that multiple is below 709.78 for every
eta; from 700 it is 768 near eta = 2^60. The test covers 2^60 + 2^9
and 2^62 + 2^11. log(1 - F) = -exp(x) is exact down to -1.4e217 and a
finite stand-in below. NEWS now names both exceptions to "finite
where a double": a category between thresholds one ulp apart in
tau - eta (as in brms 2.24.0), and the cloglog stand-in below -1.4e217.

While checking switch points I also found the tape's derivative of
`abs()` at 0 to be 1. At exactly eta = -1000, the probit's derivative
came out -1000.001 for +1000.001. It is now formed through sign(eta)
times (eta - e), and the test asserts the derivative at +-1000
(`fx4/rv-switch-lane.txt`).

## LOW 4. dirichlet at large phi: fixed

`a <- phi * exp(lp)` again, with `log(phi) + lp` used only for log(a).
The review's `ordinal-rv-dm.R` (`fx/rv-dm-lane.txt` against the
review's `dm-base.txt`), value error against Rmpfr:

| phi | dirichlet base | first lane | this build |
|---|---|---|---|
| e^12 | 5.09e-11 | 1.22e-09 | 7.28e-12 |
| e^20 | 1.58e-06 | 4.20e-06 | 1.10e-06 |
| e^30 | 7.96e-02 | 2.70e-01 | 4.83e-02 |

dirichlet_multinomial at e^12: 4.97e-14 (base), 7.82e-14 (this). The
d/dlog(phi) errors are 4.5e-15 to 1.9e-14 (this) and 2.5e-16 to
1.1e-14 (base) for dirichlet; for dirichlet_multinomial they equal
base's to the digit at e^12 and e^20 (7.05e-12, 1.25e-08).

## LOW 5. BREAKING marks: done

The probit bullet is BREAKING: an ordinal fit past |eta| = 1000 moves.
The binomial-type densities no longer change under any link, so the
cauchit binomial bullet is removed.

## LOW 6. Dead branches: removed

Removed: the `is.null(q)` branches of `ord_cumulative_logpmf()`, the
cumulative OSA, `fam_sequential()`, `ord_seq_lpdf_ad()`,
`acat_general_E()`, `acat_general_lpdf()`, `thres_lpdf()`,
`thres_lpdf_cumulative()` and `thres_lpdf_acat_general()`, together
with `ord_gap_floor()` and `ord_cumulative_logpmf_cs()`, which merged
into `ord_cumulative_logpmf()`. The backlog item is closed.

## LOW 7. log_lik() with two categories and one draw: already matched

Recorded in the findings, with the review's `ll.txt`.
cumulative("probit"), sratio("cloglog"), acat("cauchit") and
cumulative() with 2 and 3 categories: `log_lik()` is 100 x 120 and
finite; `ndraws = 1` gives 1 x 120, finite; and
`posterior_epred(ndraws = 1)` gives 1 x 120 x K.

## LOW 8. test-ordinal-tails.R time: 25 s

From 103 s (`dev/ordinal-r87-fx-slow.R`, per test: 41.1, 0.1, 0.3,
59.9, 0.0, 1.7 s) to 25.0 s (22.1, 0.1, 0.3, 0.6, 0.0, 1.9 s):

- The grid is 8 values of eta. It keeps 1e8 (cauchit), 1e4 and 1000
  (past probit's switch and cloglog's clamp), and 40 (logit
  saturation).
- There is one tape per family and link. Its Jacobian also asserts
  that no row reads another.
- The reference derivative is a forward difference at 256 bits.
- The grouped test checks each group against the ungrouped density,
  which the first test holds to the referee, rather than calling the
  referee again.

## LOW 9. Provenance in comments: removed

"through 0.86.0", "on 0.86.0" and "the build of 2026-12-03" are out of
R/ and the tests. The two warning allowances now state the valid ends
they accept. test-nonfinite-gradient.R names three measured ends
(-539.24592 with no flat threshold; -539.24588 and -539.24636 with
two; `fx/mix3-*.txt`). test-ordinal-mixture.R states the ulp-moved
counts: 7 and 3 of 20 under OpenBLAS 0.3.26, on two builds that differ
in the density's rounding (`fx/omx-*-ob26.txt`: 7 of 20 on 0.86.0, 3
of 20 on this build).

## Reruns

Driver 4 (`dev/ordinal-r87-driver4.sh`, log `driver4.txt`), after the
last change (probit's tail term to `ord_logit_eta`, its derivative at
+-1000, one test comment):

- 88 of 88 files, one process each: driver 3's 69 ordinal, link,
  numeric and simplex files of core and frmtmb.sample, and every core
  file that names the probit (`fx4-tests.log`). pass 8622, fail 0,
  error 0, warn 0, skip 101. The skips are gated files only:
  test-brms-likelihood 59, the bcm files 12, latres-brms 5,
  ordinal-mixture-brms 3, refcat-brms 6, simplex-brms 6, and
  frmtmb.sample's fitting files 10.
- The gated tests this lane touched, each run alone by description on
  driver 3's build (`fx/gated.txt`), with 0 failed, 0 skipped and 0
  warnings each: row 12e (18 expectations), 12h (12), 16g (2), 16h
  (4), 22c (8), the nonlinear cauchit block (6), and the logit hurdle
  block (10). The last change does not reach them: it only moves
  probit's tail term, past |eta| = 1000.
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32, 16 files each
  (`fx4-blas0.3.26.log`, `fx4-blas0.3.32.log`): 16 of 16 ran under
  each, with fail 0, error 0, skip 0 and warn 0 in every file.
- The review's `ordinal-rv-switch.R` (`fx4/rv-switch-lane.txt`) reads
  `logit_eta`, which is now 0.86.0's. The ordinal form's value and
  derivative at +-1000 and past it are asserted in
  test-numerical-robustness.R (the test of probit's ordinal log odds
  past 1000).
- R CMD check --as-cran of core (`dev/ordinal-check/core/check.log`):
  `Status: 1 ERROR, 1 NOTE`. The NOTE is the HTML manual's. The ERROR
  is `[ FAIL 4 | WARN 0 | SKIP 640 | PASS 22500 ]`: test-guardrail1.R:170
  (lane ordbeta) and test-pooled-anova.R:57, :59 and :68 (lane misc).
- Base build on the new tests (`fx-base.log`): test-ordinal-tails
  429/79/0, test-softmax-tails 22/6/1, test-numerical-robustness
  775/2/2 (pass/fail/error).

# Fix round 2: the short check's findings

The user's rule: an exact cauchit form within about 1.5x of base with
`(1 | grp)` ships; otherwise ordinal cauchit goes back to 0.86.0's
form and the exact form to the backlog. An exact form within that
bound was found, so it ships. Logs: `dev/ordinal-r87-out/fx2-*.txt`,
`fx2b/`, and driver 5 (`driver5.txt`, `fx5*`).

## MEDIUM A. Ordinal cauchit cost: a cheaper exact form

The forms, in `frmtmb_links$cauchit` (R/links.R), read only by the
ordinal families:

    ord_lF(x)          = log(atan2(1, -x)) - log(pi)
    ord_l1mF(x)        = log(atan2(1, x)) - log(pi)
    ord_logit_eta(x)   = log(atan2(1, -x)) - log(atan2(1, x))
    ord_log_gap(a, b, g), s = 1 / (1 + |g|):
                         log(atan2(g s, s + (a s) b)) - log(pi)

pi F(x) is the angle of (-x, 1), so each tail is one atan2 with no
cancellation, and its derivative 1 / ((1 + x^2) pi F) holds at 0. The
category between two thresholds is the angle between (-b, 1) and
(-a, 1), atan2(a - b, 1 + a b), with g formed from the thresholds
themselves (`dk * (th(k) - th(k - 1))`), so a one-ulp gap at 1e16 is
exact. atan2() takes the branch where 1 + a b < 0. The scale s keeps
1 + a b from overflowing; atan2() is unchanged by it.
`ord_cum_pieces()` (R/families.R) gives cumulative, hurdle_cumulative
and `thres_lpdf()` these pieces; sratio and cratio read `ord_lF` and
`ord_l1mF` per hazard (`ord_log_cdf_pair()`); acat reads
`ord_logit_eta`, two atan2 and two log per threshold, as the
log-linear form needs the log odds.

Accuracy against a 256-bit Rmpfr reference
(`dev/ordinal-r87-fx2-cauchy.R`, `fx2-cauchy.txt`), doubles and tape:

| piece | points | value max error | derivative |
|---|---|---|---|
| ord_lF, ord_l1mF | 65, abs(x) 1e-300 to 1e300 and 0 | 2.04e-16 | within 1e-12 rel below 1e160; 0 at and past 1e160 (true <= 1e-160); 0.636620 at 0 (true 0.636620) |
| ord_logit_eta | same | 2.04e-16 | same; 1.273240 at 0 |
| ord_log_gap | 32 pairs | 1.2e-16 | max 3.1e-16 rel where the true value is above 1e-145; 0 at 1e160 pairs (true 1e-160, 4e-160, 1.1e-145, 1.1e-301) |

The pairs: 1 + a b = 0 (1, -1; 10, -0.1; 3, -1/3; 1e8, -1e-8), below
0 (1e8, -1e8; 1e200, -1e200; 1e300, -1e300), one ulp apart at 1, 1e10
and 1e16 (-74.13430568 at 1e16, exact), far in one tail (1e8, 1e150,
1e160, 1e300), one near and one 1e300 away (0.5, -1e300; -0.5, -1e300;
1e300, 0.5), and a tie (5, 5), `-Inf` with derivative NaN, the
undefined point `ord_touch_nan()` already marks. The one absolute
error above rounding is a category of probability near 1: at
(1e8, -1e8), log P = -6.366197744e-09 is -6.366197791e-09, 4.7e-17
off, the ulp of an angle near pi.

The unscaled gap, atan2(g, 1 + a b), was my first form
(`fx2-cauchy-unscaled.txt`, `Rscript dev/ordinal-r87-fx2-cauchy.R
unscaled`). It is `-Inf` once |a b| passes 1.8e308 (true -369.56 at
1e160, 5e159; -689.72 at 1e300, 1e299; -404.16 at 1e160, 1e160 -
1e145), with derivative NaN. It reads the derivative as 0 where
x^2 + y^2 overflows in atan2()'s partials: 0.393228 at (0.5, -1e300),
0.722577 at (-0.5, -1e300), 0.63662 at (1e-300, -1e300), 9.9e-99 at
(1e100, 9.9e99). The scaled form is exact on all of these. A new test
in test-numerical-robustness.R ("cauchit's ordinal category is one
atan2() angle at any scale") asserts five of the pairs, value and
taped derivative.

Cost, cumulative("cauchit"), 5000 rows, 500 x (fn + jac), min of 3,
interleaved (`dev/ordinal-r87-fx-ctime.R`, `fx2-ctime.txt`):

| build | ops/row | time |
|---|---|---|
| before (0.86.0) | 16.9 | 0.170 s, 0.170 s |
| lane, scaled gap | 14.3 | 0.160 s, 0.160 s |
| lane, unscaled gap (`fx2-ctime-unscaled.txt`) | 11.1 | 0.110 s, 0.090 s |
| fix round 1's form A (`fx-ctime.txt`) | 27.2 | 0.780 s, 0.750 s |

The short check's fits (`dev/reviews/ordinal-rv-cauchit.R`, unchanged;
5000 rows, 100 groups), base and lane interleaved base, lane, lane,
base (`fx2b/cauchit-{1-base,2-lane,3-lane,4-base}.txt`). Fit time is
the min of two fits per run; fn + gr is per call:

| model | base fit | lane fit | ratio | base fn+gr | lane fn+gr |
|---|---|---|---|---|---|
| cumulative, fixed | 0.06, 0.06 s | 0.07, 0.05 s | 1.00x | 0.0000 s | 0.0000 s |
| cumulative (1\|grp) | 0.41, 0.43 s | 0.43, 0.45 s | 1.05x | 0.0020, 0.0020 s | 0.0015, 0.0015 s |
| sratio (1\|grp) | 1.14, 1.03 s | 1.33, 1.14 s | 1.14x | 0.0045, 0.0055 s | 0.0040, 0.0030 s |
| acat (1\|grp) | 12.16, 12.07 s | 12.05, 12.50 s | 1.01x | 0.0785, 0.0750 s | 0.0805, 0.0755 s |

The logLik values agree to 10 decimals (cumulative fixed:
-7635.8341314179 base, -7635.8341314178 lane). The short check
measured form A at 10x to 12x (cumulative) and 7x to 9x (sratio) on
these fits. The sratio fit ratio is run-to-run spread: its fn + gr is
0.7x of base, and one lane run (1.14 s) equals a base run. A first
interleaved set with the unscaled gap (`fx2/cauchit-*.txt`) gave
0.97x, 1.13x and 1.08x for the three `(1 | grp)` fits.

acat cauchit with `(1 | grp)` takes 12 s on both builds. That is the
cost of acat's general form under any link off the logit, not of this
lane; it is unchanged.

NEWS now says: "An ordinal `cauchit` fit takes about as long as
before."

## LOW B. Stale acat("cloglog") backlog item: closed

`dev/test-backlog.md`, the item filed in this round on acat("cloglog")
near -Inf: closed with the measurement that answers it (the cloglog
clamp at 500, the review's osa2.txt with 0 non-finite to eta = 1e8).
The matching sentences are out of this document and of
`dev/ordinal-findings.md`.

## LOW C. Doubles-only OSA NaN: recorded

In `dev/ordinal-findings.md`, "Fix round 2". `ord_cumulative_osa()`
on doubles is `NaN` on every row of a call when a `cs()` crossing the
row does not observe is wider than about 709 on the log-odds scale:
that category's `expm1()` overflows, its shifted exponent is
Inf - Inf, and its 0 selector keeps the NaN. The tape, which
`residuals(type = "osa")` reads, is finite on those rows (the review's
`osa3.txt`). Not fixed, since the tape is the path the residuals use.

## NEWS

The first bullet's first sentence (40 words) is now two sentences of
23 and 16 words. The one-ulp exception names softit only, because
cauchit's category is now exact there. The cost sentence is the one
above. Lines removed from 0.86.0's NEWS: none (`diff` against
`git show HEAD:NEWS.md`).

## Short check round 2: text edits

- MEDIUM D: NEWS no longer says a category keeps every digit out to
  1e300. A tail does; a category between two thresholds does while
  its probability is a double (|eta| up to about 2e154). A third
  exception names the `-Inf` category past that (about -737 at 1e160).
  Backlog: a new LOW item under "From lane ordinal" with the fix
  route, the asymptotic log g - log|a| - log|b| - log(pi).
- LOW E: the one-ulp backlog item names softit only, with cauchit's
  exact value at 1e16 as the reason.
- LOW F: recorded in `dev/ordinal-findings.md`, "Fix round 2":
  `ord_log_gap()` is NaN at an infinite threshold.

## One code change after driver 5: the cauchit one-step density

Driver 5 failed one expectation: test-ordinal-tails.R, "every ordinal
density is finite where its log probability is", cumulative cauchit
one-step value, 4.25e-9 off the data path against a tolerance of
1e-12 (`fx5-tests.log`, and the same under both OpenBLAS builds).
The one-step density still read cauchit through the log odds, which
holds an interior category only to the conditioning of tau - eta
(1.5e-8 at |eta| = 1e8), while the data path now reads the exact gap.
At |eta| = 1e16 driver 5's probe has the one-step density at -70.564
where the data path is -74.4220.

`ord_cumulative_osa()` (R/families.R) now takes the link. For a link
with `ord_log_gap` it reads the data path's pieces: `ord_lF` and
`ord_l1mF` for the end categories, and for an interior category
`ord_log_gap(x_k, x_(k-1), |g| + 1e-300)` with sign(g) as the signed
term's sign. The 1e-300 keeps an unobserved touch finite, as the
log-odds form's `+ 1e-300` does. The shared tail of the density is
now `ord_osa_combine()`; the other links' path is unchanged.

The probe's "error" of 3.88e-3 for cumulative cauchit at
|eta| = 1e16 (`fx5/probe-after.txt`, `fx6/probe-after.txt`) is its
reference: it forms tau - eta in doubles, where 0.5 - 1e16 and
2 - 1e16 are 2 apart. The lane uses the thresholds' gap, 1.5, so
-74.42199 = log(1.5) - 2 log(1e16) - log(pi) is the value for the
stated tau and eta; the reference's -74.13431 has log(2) in its place.

## Reruns

Driver 5 (`dev/ordinal-r87-driver5.sh`, log `driver5.txt`), before
the one-step change:

- 88 of 88 files (`fx5-tests.log`): pass 8625, fail 1, error 0, warn
  0, skip 101. The failure is the one above.
- Probe (`fx5/probe-after.txt`): TOTAL nf_frm 2, nf_osa 489, nf_tape 2,
  nf_grad 2, nf_brms 6.
- Gated tests that fit cauchit, each alone by description
  (`fx5/gated.txt`), 0 failed, 0 skipped, 0 warnings each: row 12 (32
  expectations), 12e (18), 12h (12), 22c (8), and the nonlinear
  cauchit block of test-nl-brms.R (6). They do not reach the one-step
  density, so driver 6 did not rerun them.
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK, 16 files each: pass 2489,
  fail 1 (the same expectation), error 0, skip 0, warn 0.

Driver 6 (`dev/ordinal-r87-driver6.sh`, log `driver6.txt`), after it:

- 88 of 88 files (`fx6-tests.log`): pass 8626, fail 0, error 0, warn 0,
  skip 101. The skips are gated files only: test-brms-likelihood 59,
  the bcm files 12, refcat-brms 6, simplex-brms 6,
  default-priors-fit 6, latres-brms 5, ordinal-mixture-brms 3, loo 2,
  loo-predict 1, sampling-ported 1. test-ordinal-tails 508/0/0,
  test-numerical-robustness 834/0/0, test-softmax-tails 32/0/0,
  test-cumulative-cs 54/0/0 (pass/fail/error).
- Probe (`fx6/probe-after.txt`): TOTAL nf_frm 2, nf_osa 488, nf_tape 2,
  nf_grad 2, nf_brms 6. Cumulative cauchit's one-step density is now
  -74.4220 at |eta| = 1e16, equal to the data path, with 0 non-finite
  (1 before). The remaining nf_osa are the hurdle rows, which have no
  one-step density (487 over the six links), and softit's one-ulp category.
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK, 16 files each
  (`fx6-blas0.3.26.log`, `fx6-blas0.3.32.log`): 16 of 16 ran, pass
  2490, fail 0, error 0, skip 0, warn 0 under each.
- R CMD check was not rerun this round.
