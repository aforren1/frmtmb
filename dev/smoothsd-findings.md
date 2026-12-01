# Lane smoothsd: a refit per smooth sd to reach the boundary maximum

Round of 2026-11-22, base 00c68f48 (frmtmb 0.84.0). Item 5923 of
`dev/test-backlog.md` (MEDIUM, silent-wrong). User decision of
2026-11-22: the cost of a refit per smooth sd is accepted.

Status: fix round 3 DONE (2026-11-30; short review 2
`dev/reviews/2026-11-30-smoothsd-short2.md`, SHIP, finding 1 fixed).
Fix round 2 DONE (2026-11-30; short review
`dev/reviews/2026-11-24-smoothsd-short.md`). One core test,
test-curve-gratia.R, fails on the base and on this build alike since
the user library was restored with gratia 0.12.1 (filed MEDIUM). Fix
round 1 DONE (2026-11-24; review
`dev/reviews/2026-11-24-smoothsd.md`, verdict FIX). Sections 1 to 6
describe the first build; "Fix round 1" at the end supersedes them where
they differ (the rule, the cost, the no-move counts). Bump: minor (a
BREAKING behavior change of every fit with a smooth); no new dependency
or version floor.

## What changed

- `R/fit-smooth-sd.R` (new): `smooth_sd_refit()` and `smooth_sd_theta()`.
- `R/fit.R`, `fit_assembled()`: one hunk, the call of
  `smooth_sd_refit()` directly before `sd_up_escape()`, with
  `newton_polish()` on a kept run, as `sd_up_escape()` has.
- `tests/testthat/test-smooth-sd-refit.R` (new).
- `NEWS.md`: one bullet under `# frmtmb (development version)`,
  `## Fitting`.
- `dev/test-backlog.md`: the CLOSED line under item 5923, and one LOW
  item filed under "Filed in the round of 2026-11-22", "From lane
  smoothsd" (`se_sd_scale()` on a block in `sigma`'s predictor).
- Scripts `dev/smoothsd-*.R`, `dev/smoothsd-*.sh` (logs in
  `dev/smoothsd-out/` and the `-out/` directories beside them, all
  gitignored).

### The rule

For each smooth sd (every theta of a block whose covstruct is `smooth`:
`s()`, `t2()` with one sd per penalty, `s(by =)` with one per level,
`ps()`), in theta order, from the best point so far:

1. Skip the sd when its log value is already below
   `log(se_sd_escape_frac * scale)` (0.01 of `se_sd_scale()`), the same
   line under which `sd_up_escape()` calls an sd near zero. This is a
   fact of the fit, not a special case: at such a stop the boundary is
   where the fit already is.
2. Otherwise run `optimize_obj()` (the fit's own optimizer, bounds,
   units, restarts) from the stop with that log sd moved to
   `log(scale) - se_sd_far` (10 below the term's scale), or to its lower
   bound if a prior gives a higher one.
3. Keep the run when its objective is lower by more than `grad_tol`.

A kept run gets `newton_polish()` (as after `sd_up_escape()`), new
estimates and a fresh cache; `opt$smooth_sd_refit` records the gain and
the names of the sds whose runs were kept. The records of the escapes
before it (`stationary_escape`, `mo_search`) are carried over, and
`nonfinite_trials` and `evals` total every run, as `mixture_starts()`
does. No message and no warning: a kept run is the maximum, and a run
that ends worse is dropped with the objective's state restored
(`obj_settle()`). `verbose` says the gain.

### Decisions

- **From the stop, not from the tape's start.** The brief says "refit
  from the start". Measured both on ten designs, 20 seeds each
  (`dev/smoothsd-probe2.R`, summary `dev/smoothsd-sum-probe2.R`, logs
  `dev/smoothsd-out/probe2-*.txt`, on rellib-r23): every run that gained
  more than 1e-3 from one start gained the same from the other, to 1e-6,
  and from the stop the median run took 0.03 to 0.14 s against 0.04 to
  0.31 s. The cases where the two starts differ by more than 1e-3 are
  all runs that lose from both (for example f11 seed 15, sd of `s(x2)`:
  from the tape's start the run ends in a third, lower mode, -0.648).

  ```
  design    fits sds asked | gain>tol stop tape | median fit, run stop, run tape
  add4        20  80  56   |   1   1            | 0.41s 0.130s 0.160s
  binom       20  40  25   |   1   1            | 0.31s 0.110s 0.250s
  byfac       20  60  39   |   0   0            | 0.08s 0.030s 0.040s
  f11         20  40   8   |   3   3            | 0.22s 0.050s 0.135s
  f11prof     20  40   9   |   4   4            | 0.19s 0.050s 0.110s
  f11reml     20  40  22   |   5   5            | 0.18s 0.040s 0.080s
  gamshape    20  40  21   |   0   0            | 0.33s 0.140s 0.310s
  hetsig      20  40  24   |   1   1            | 0.20s 0.060s 0.175s
  pois2       20  40  40   |   0   0            | 0.13s 0.100s 0.140s
  t2          20  60  16   |   0   0            | 0.19s 0.030s 0.085s
  ```

  "asked" counts the sds above the near-zero line. The designs are in
  `dev/smoothsd-designs.R`: f11 is the item's; f11reml and f11prof the
  same with `REML = TRUE` and `profile = TRUE`; add4 gaussian with four
  `s()` (gamSim 1); pois2 poisson with two; t2 a `t2(x, z)` (gamSim 2);
  hetsig `bf(y ~ s(x0), sigma ~ s(x1))` on a log-linear sigma; byfac
  `s(x2, by = fac)` (gamSim 4); binom bernoulli with two `s()`;
  gamshape Gamma `bf(y ~ s(x1), shape ~ s(x2))`.

  Starting from the stop also keeps the meaning of a caller's `start`
  and of a refit's template: they still decide where the fit starts,
  and the run reads only where that fit stopped.
- **Which fits.** Every fit with a smooth sd above the near-zero line,
  on every route that maximizes: the user's call, `refit()`,
  `influence()`'s deletion refits, `anova()`'s ML refit, `frm_allfit()`
  (nlminb only), the bootstrap and the autoscale pre-fit. A short stop
  is as wrong in a deletion refit or a bootstrap replicate as in the
  user's fit, and an estimator that the refits compute differently from
  the fit would make those methods describe another estimator. The gate
  is the one `sd_up_escape()` has: not under `importance` (its
  diagnostics belong to its own optimum), nor where the caller chose
  another optimizer, a function, or an `optCtrl` that stops earlier
  (`optctrl_stops_earlier()`). Quadrature cannot carry a smooth (a
  smooth block is not a dimension-1 block), so the quadrature route is
  not asked.
- **REML and `profile = TRUE` run it.** Both are maxima a short stop
  makes wrong in the same way, and both stop short on these data: f11reml
  4 of 20 and f11prof 4 of 20 (table below). Under `profile = TRUE` seed
  15 stopped in a mode 0.648 below the ML fit's, which the plain fit
  reaches; with the run both end at the ML fit's value (-586.405966).
- **Threshold `grad_tol`.** A run that gains less is within the
  convergence check's own tolerance, and keeping it would move a fit
  that is at its maximum to within that tolerance by noise.
- **Order among the fit-end steps.** After `escape_stationary()`,
  `mo_search()`, the quadrature settle and `newton_polish()`, and after
  `prior_conflict_escape()`, `gp_second_descent()` and
  `nl_basis_descent()` (all of which run before the fit object exists).
  Before `sd_up_escape()`, which then asks of the point the run left (a
  boundary stop is where it looks up), and before `mixture_starts()`.
  The record of `prior_conflict_escape()` is put back by
  `fit_assembled()` as before (the run climbs from the restart's point).
  `cold_start` is not read: the run is not a search past the first
  optimum from a cold start, it is the boundary of the parameter the fit
  stopped on.
- **The boundary value.** `se_sd_scale()` is what `sd_up_escape()`
  places its grid on. For a smooth in `sigma`'s predictor it returns the
  response's residual sd, not 1 on the log link; so the near-zero line
  for that sd is log(0.01 * 4.5) = -3.1 instead of -4.6 on f11. Not
  changed here (the function is shared with the SE check); it moves the
  line, not the result: every short stop found sits at -0.8 or above.
  WITHDRAWN in fix round 1: the claim "not the result" was wrong. The
  line moves with y's units, and at y * 100 the refit skipped the stops
  of item 5923 (review finding 1). See "Fix round 1".

## 1. Reproduction and the 20-seed table, before and after

`dev/smoothsd-f11.R 1:20` (data of `dev/nlstop2-f11.R`), reference =
the best of the default fit and refits from each log sd, and every log
sd, at -10. Before: rellib-r23 (`f11-before.txt`); after: the lane's
build (`f11-after.txt`).

```
seed  before ll    gap       | after ll     gap        refit kept
 1   -583.586267  -0.000000  | -583.586267  -0.000000  -
 2   -588.803241  -0.000000  | -588.803241  -0.000000  -
 3   -572.541839  -0.000000  | -572.541839  -0.000000  -
 4   -591.415210  -0.000000  | -591.415210  -0.000000  -
 5   -616.317391  -0.532335  | -615.785058  -0.000002  0.5323 sigma: s(x2)
 6   -601.549184  -0.000000  | -601.549184  -0.000000  -
 7   -611.657088   0.000000  | -611.657088   0.000000  -
 8   -589.023726  -0.141838  | -588.881889  -0.000001  0.1418 sigma: s(x2)
 9   -588.100143  -0.000000  | -588.100143  -0.000000  -
10   -592.007250  -0.000000  | -592.007250  -0.000000  -
11   -610.199576  -0.000000  | -610.199576  -0.000000  -
12   -599.138846  -0.000000  | -599.138846  -0.000000  -
13   -596.620410  -0.000000  | -596.620410  -0.000000  -
14   -608.421908  -0.589451  | -607.832459  -0.000002  0.5894 sigma: s(x2)
15   -586.405966  -0.000000  | -586.405966  -0.000000  -
16   -595.868530  -0.000000  | -595.868530  -0.000000  -
17   -587.350995  -0.000000  | -587.350995  -0.000000  -
18   -599.908244  -0.000000  | -599.908244  -0.000000  -
19   -616.884064  -0.000000  | -616.884064  -0.000000  -
20   -599.282360  -0.000000  | -599.282360  -0.000000  -
```

Every fit code 0, no warning, no message, in both arms. The before
column reproduces the triage rerun (0.532335, 0.141838, 0.589451). The
after gaps of 1e-6 to 2e-6 are the flat boundary: the reference's run
from -10 and the kept run end at different points of it (log sd -8.35
and -10.0 on seed 5).

## 2. No move on fits at their maximum

`dev/smoothsd-nomove.R` on the lane's build, ONE process per half, each
design and seed fitted with `smooth_sd_refit()` replaced by a function
returning NULL and with it, in alternating order; "identical" compares
`opt$par`, `opt$objective`, `estimates`, `sqrt(diag(vcov()))` and the
warning classes with `identical()`. Logs `nomove-a.txt`, `nomove-b.txt`,
summary `dev/smoothsd-sum-nomove.R` (`nomove-sum.txt`):

```
design     fits moved identical |   med0  p90_0 |   med1  p90_1
f11          20     3   17 of 17 |  0.210  0.244 |  0.210  0.301
add4         20     1   19 of 19 |  0.395  0.450 |  0.805  0.922
pois2        20     0   20 of 20 |  0.130  0.160 |  0.345  0.380
t2           20     0   20 of 20 |  0.210  0.250 |  0.240  0.313
hetsig       20     1   19 of 19 |  0.205  0.241 |  0.280  0.443
f11reml      20     4   16 of 16 |  0.195  0.220 |  0.220  0.252
f11prof      20     4   16 of 16 |  0.215  0.241 |  0.220  0.270
byfac        20     0   20 of 20 |  0.100  0.110 |  0.165  0.193
binom        20     1   19 of 19 |  0.310  0.360 |  0.415  0.521
gamshape     20     0   20 of 20 |  0.320  0.351 |  0.470  0.570
ALL         200    14  186 of 186 |  0.210  0.360 |  0.280  0.617
moved and identical: 0; unmoved and not identical: 0
```

The 14 moved fits, each a stop short of the boundary maximum (gain,
sd moved):

```
f11 seed 5        0.532334  sigma: s(x2)
f11 seed 8        0.141837  sigma: s(x2)
f11 seed 14       0.589449  sigma: s(x2)
add4 seed 15      0.005925  s(x1)
hetsig seed 20    1.180520  sigma: s(x1)
f11reml seed 5    0.531702  sigma: s(x2)
f11reml seed 7    0.161879  s(x1)
f11reml seed 8    0.020759  sigma: s(x2)
f11reml seed 14   0.619908  sigma: s(x2)
f11prof seed 5    0.532482  sigma: s(x2)
f11prof seed 8    0.141875  sigma: s(x2)
f11prof seed 14   0.589545  sigma: s(x2)
f11prof seed 15   0.647991  s(x1)
binom seed 1      0.001599  s(x0)
```

Every moved fit is code 0 with no warning before and after.

## 3. Cost

Time per fit in seconds, `proc.time()` (10 ms ticks; fits of 0.1 to
0.9 s), the two arms interleaved in one process (section 2's table):
median 0.210 before and 0.280 after over the 200 fits, 90th percentile
0.360 and 0.617. The largest ratio is add4 (four smooths, 56 of 80 sds
asked): median 0.395 to 0.805.

### The smooth test files

The 72 core test files that write `s(` or `t2(`
(`dev/smoothsd-out/smooth-files.lst`), one file per process, each with
every outermost `fit_assembled()` call timed
(`dev/smoothsd-timed-tests.R`, driver `dev/smoothsd-timed.sh`,
`NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`), before (rellib-r23) and
after (the lane's build), the two arms run at the same time. Summaries
`dev/smoothsd-sum-timed.R` (`timed-sum.txt`) and
`dev/smoothsd-sum-timed2.R` (`timed-sum2.txt`, the 722 fits with a
smooth outside the lane's own test file):

```
before: smooth fits 722, time median 0.040 p90 0.110 mean 0.0693 s; in the refit median 0.000 p90 0.000 max 0.000 s
after: smooth fits 722, time median 0.070 p90 0.140 mean 0.1183 s; in the refit median 0.020 p90 0.060 max 2.710 s
```

The largest: test-smooths.R fit 7, 0.70 s before and 3.44 s after, 2.71
s of it in the refit (no run kept); test-v12.R fit 1, 0.90 to 2.84 s;
test-latres-newrow.R fit 28, 1.48 to 3.30 s.

All 4559 fits of the before arm are matched in order in the after arm;
the after arm has 7 more, the lane's test file running to its end. The
log-likelihood differs (by more than 1e-8 relative) on 6 fits, each one
the refit moved:

```
test-sandwich.R 8          -143.3440 -> -143.3257  +0.0183  (y ~ s(x) + (1 | school), linear truth)
test-smooth-sd-refit.R 1   -616.3174 -> -615.7851  +0.5323
test-smooth-sd-refit.R 3   -589.0237 -> -588.8819  +0.1418
test-smooth-sd-refit.R 5   -608.4219 -> -607.8325  +0.5894
test-smooth-sd-refit.R 7   -614.0173 -> -613.4856  +0.5317
test-smooth-sd-refit.R 9   -587.0540 -> -586.4060  +0.6480
```

test-sandwich.R's fit is a smooth of a linear truth stopped with its sd
inside, 0.0183 below the boundary; that test asserts a refusal of
`vcov_cluster()`, which it still gives. Every other fit has the same
log-likelihood. The RESULT lines of the 71 other files are the same in
both arms (test-autoscale.R reads fail=1 in BOTH arms under this
instrumented runner; see the suite section for the plain runner).

### The equivalence-survey pairs with a smooth

The 16 pairs of `dev/equiv-data/results.tsv` with feature `s()`, `t2()`
or `smooth` (p042 p043 p044 p047 p048 p062 p063 p067 p076 p090 p098
p105 p106 p110 p143 p148), through `dev/equiv-measure.R` with every fit
timed (`dev/smoothsd-equiv-wrap.R`, driver `dev/smoothsd-equiv.sh`, the
arms interleaved pair by pair, `--force`, into
`dev/smoothsd-equiv-{before,after}-out/`, never `RECORD=1`). Summary
`dev/smoothsd-sum-equiv.R` (`equiv-sum.txt`):

```
p042 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p043 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p044 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p047 record equivalent      before equivalent      after equivalent      fits 4/4 smooth 4 moved 0 ll differs 0
p048 record equivalent      before equivalent      after equivalent      fits 4/4 smooth 4 moved 0 ll differs 0
p062 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p063 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p067 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p076 record equivalent      before equivalent      after equivalent      fits 4/4 smooth 4 moved 0 ll differs 0
p090 record cannot measure  before cannot measure  after cannot measure  fits 1/1 smooth 1 moved 0 ll differs 0
p098 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p105 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p106 record equivalent      before equivalent      after equivalent      fits 4/4 smooth 4 moved 0 ll differs 0
p110 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p143 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
p148 record equivalent      before equivalent      after equivalent      fits 3/3 smooth 3 moved 0 ll differs 0
fits with a smooth 50: before median 0.100 p90 0.800 s; after median 0.125 p90 0.866 s; in the refit median 0.000 p90 0.060 max 0.190 s
```

No verdict changes against the record; no fit moved; every
log-likelihood is the same (within 1e-8 relative).

### Cost table

```
set                         fits   before median  p90    after median  p90
ten designs (one process)    200   0.210          0.360  0.280         0.617
smooth test files            722   0.040          0.110  0.070         0.140
survey pairs with a smooth    50   0.100          0.800  0.125         0.866
```

Seconds per fit, `proc.time()` (10 ms ticks). The ten designs are the
cleanest measurement (arms interleaved in one process); the other two
run the arms in separate processes at the same time (test files) or
pair by pair (survey).

## 4. Tests

`tests/testthat/test-smooth-sd-refit.R`, two tests:

1. Seeds 5, 8, 14 (ML), 5 (REML) and 15 (`profile = TRUE`): the fit's
   log-likelihood is at least the reference's minus `grad_tol`, at code
   0; with `smooth_sd_refit()` mocked to NULL each stop is short (so the
   data still give the case).
2. Seed 11: the sd of `s(x2)` stops inside at its maximum (0.058 above
   the boundary), the refit is asked (the sd is above the near-zero
   line), returns NULL, and the fit is identical to the one with the
   refit mocked off (par, objective, estimates, SEs).

Seen failing on rellib-r23 (`dev/release/run-tests.R`,
`t-ssr-before.txt`):

```
DETAIL FAIL [...] Expected seed 5  >= `ref - tol`. | Actual comparison: -616.32 < -615.79 | Difference: -0.53 < 0
DETAIL FAIL [...] Expected seed 8  >= `ref - tol`. | Actual comparison: -589.02 < -588.88 | Difference: -0.14 < 0
DETAIL FAIL [...] Expected seed 14  >= `ref - tol`. | Actual comparison: -608.42 < -607.83 | Difference: -0.59 < 0
DETAIL FAIL [...] Expected seed 5 REML >= `ref - tol`. | Actual comparison: -614.02 < -613.49 | Difference: -0.53 < 0
DETAIL FAIL [...] Expected seed 15 control >= `ref - tol`. | Actual comparison: -587.05 < -586.41 | Difference: -0.65 < 0
DETAIL ERROR [...] Can't find binding for `smooth_sd_refit`
DETAIL ERROR [...] object 'smooth_sd_refit' not found
RESULT test-smooth-sd-refit.R pass=5 fail=5 err=2 skip=0 warn=0
```

After (`t-ssr-after.txt`): `pass=21 fail=0 err=0 skip=0 warn=0`.

Rounding (`dev/smoothsd-ulp.R 0:20`, `ulp-after.txt`): y times
(1 + 2e-15 k), k = 0 to 20, for each of the five cases of test 1, the
fit with the refit off and on in one process:

```
CASE seed 5 ML: 21 draws, assertion fails 0, off short 21
CASE seed 8 ML: 21 draws, assertion fails 0, off short 21
CASE seed 14 ML: 21 draws, assertion fails 0, off short 21
CASE seed 5 REML: 21 draws, assertion fails 0, off short 21
CASE seed 15 control: 21 draws, assertion fails 0, off short 21
```

No warning on any of the 210 fits.

## 5. Suites

One file per process, `dev/release/run-par.sh smoothsd-suite
dev/smoothsd-out/suite.jobs 2` with `NOT_CRAN=true
FRMTMB_BRMS_FIT_TESTS=true FRMTMB_RELLIB=<lane lib>`: core and all
eight extensions from the worktree's tests, every extension loading the
lane's core (`lib:` lines: 354 core files read the lane's frmtmb; each
extension file reads its extension from rellib-r23 and frmtmb from the
lane's library). `dev/release/smoothsd-suite.log`: `SMOOTHSD-SUITE ran
554 of 554`.

```
frmtmb          354 files pass=29864 fail=0 err=0 skip=15 warn=0
frmtmb.coupling  11 files pass=551   fail=0 err=0 skip=5  warn=0
frmtmb.eam       33 files pass=1861  fail=0 err=0 skip=3  warn=0
frmtmb.latent    13 files pass=700   fail=0 err=0 skip=2  warn=0
frmtmb.learn     16 files pass=545   fail=0 err=0 skip=2  warn=0
frmtmb.ode       11 files pass=549   fail=0 err=0 skip=1  warn=0
frmtmb.sample    92 files pass=4651  fail=0 err=0 skip=1  warn=0
frmtmb.spatial    8 files pass=634   fail=0 err=0 skip=0  warn=0
frmtmb.survival  16 files pass=575   fail=0 err=0 skip=0  warn=0
```

The 29 skips are other tiers' gates: 15 "set FRMTMB_SCALE_TESTS=true"
(test-curve-scale.R and each extension's test-scale.R), 13 "set
FRMTMB_DRMTMB_FIT_TESTS=true" (test-drmtmb-agreement.R), 1 "set
FRMTMB_FUZZ=true" (test-fuzz.R). The two core files of those with
smooths were rerun with their gates on: test-drmtmb-agreement.R
pass=131 fail=0 err=0 skip=0 warn=0, test-curve-scale.R pass=2 fail=0
err=0 skip=0 warn=0 (`t-drmtmb.txt`, `t-curvescale.txt`).

test-autoscale.R, which read fail=1 in both arms under the instrumented
runner of section 3, passes under the plain runner. The failure is the
instrument's (it fails on rellib-r23 under it too); which assertion it
breaks was not traced.

### Sessions

`bash dev/release/run-sessions.sh smoothsd-suite-sess 2` (same
environment), 27 sessions, `dev/release/smoothsd-suite-sess.log`:
`SMOOTHSD-SUITE-SESS ran 27 of 27`. Every extension session (8 packages,
3 orders) fail=0 err=0 warn=0, with the per-file run's pass counts.
Core: reverse `pass=30027 fail=0 err=1 skip=15 warn=0`, preload
`pass=30138 fail=0 err=0 skip=17 warn=0` (the 2 extra skips are the
preload session's own: "isNamespaceLoaded(...) is TRUE"). No LEAK line
without a `[with load of ...]` or `[extension session state]` tag.

The machine's disk filled while core's forward session ran (C: had 77
GB free after, the shared `AppData/Local/Temp/2` held 92 GB; bash
reported "fork: retry: Resource temporarily unavailable"): forward read
`pass=29432 fail=0 err=32 skip=15 warn=35`, every error and warning in
test-brms-methods.R and test-brms-priors.R ("No space left on device"
from `writeLines()` and `ld`, then "invalid connection" and DLLs that
would not load) and one "restarting interrupted promise evaluation" in
test-osa-cdf.R. Reverse's one error is `std::bad_alloc` in
test-quadrature-defects.R ("quadrature survives non-gaussian
families"), a quadrature fit, which never reaches the refit
(`smooth_sd_refit()` is not called when `integrate` is set). Both were
rerun with 137 GB free: core forward, `run-session.R frmtmb forward`
(`frmtmb--forward2.txt`), `SESSION frmtmb forward files=354/354
pass=29864 fail=0 err=0 skip=15 warn=0`, no untagged LEAK line;
test-quadrature-defects.R one file alone (`t-quaddef.txt`) `pass=89
fail=0 err=0 skip=0 warn=0`.

### OpenBLAS

`dev/ciharden-openblas.sh 0.3.26 lapack` and `0.3.32 lapack` (each build
check printed its dgemm, dpotrf and dgesv timings and R 4.6.1's
copy path; logs `ob-build-0326.txt`, `ob-build-0332.txt`),
`OPENBLAS_NUM_THREADS=4`, the lane's library:

```
0.3.26 test-smooth-sd-refit.R pass=21 fail=0 err=0 skip=0 warn=0
0.3.26 test-sandwich.R        pass=58 fail=0 err=0 skip=0 warn=0
0.3.26 test-smooths.R         pass=60 fail=0 err=0 skip=0 warn=0
0.3.26 dev/smoothsd-ulp.R 0:20: 5 cases x 21 draws, assertion fails 0, off short 21 each, no warning on 210 fits
0.3.26 dev/smoothsd-nomove.R (200 fits): moved 14 (the same 14, same gains to 1e-6), unmoved 186 of 186 identical
0.3.32 test-smooth-sd-refit.R pass=21 fail=0 err=0 skip=0 warn=0
0.3.32 test-sandwich.R        pass=58 fail=0 err=0 skip=0 warn=0
0.3.32 test-smooths.R         pass=60 fail=0 err=0 skip=0 warn=0
0.3.32 dev/smoothsd-ulp.R 0:20: 5 cases x 21 draws, assertion fails 0, off short 21 each, no warning on 210 fits
```

Logs `ob0326-*.txt`, `ob0332-*.txt`. `dev/ciharden-out/` deleted.

## 6. R CMD check

`R CMD build` (with vignettes) and `R CMD check --as-cran` of core in
`dev/smoothsd-check/`, `R_LIBS` = the lane's library, rellib-r23, the
user library, `_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`, `NOT_CRAN=true`,
pandoc and TinyTeX on PATH (`check-00check.log`): tests [48m] OK,
vignettes [361s] OK, PDF manual OK, `Status: 1 NOTE`, the expected
"Skipping checking math rendering: package 'V8' unavailable". No
extension changed, so none was checked. `dev/smoothsd-check/` deleted.

## Defects found, not fixed

- `se_sd_scale()` reads the response's residual sd for a block in
  `sigma`'s predictor (filed LOW, see "Decisions"). Raised to HIGH and
  fixed in fix round 1.
- The instrumented runner of section 3 makes test-autoscale.R fail one
  assertion on both builds; not traced (the instrument's, not the
  package's).

## Not done

- No `frmtmb_control()` switch to turn the runs off. The brief does not
  ask for one; `optCtrl` with a looser tolerance, or another optimizer,
  turns them off as it turns off `sd_up_escape()`. Added in fix round 1
  by the user's decision.
- No run with every smooth sd at its boundary at once (the triage's
  "all" start); one per sd reached every gain found.

## Fix round 1

Review `dev/reviews/2026-11-24-smoothsd.md`, verdict FIX. The
coordinator's instructions: findings 1, 2 and 4 fixed; finding 5 by the
tests of 1 and 2; finding 3 (no `frmtmb_control()` switch) NOT acted on,
the user decides; the cost re-measured. The start-from-the-stop rule is
kept (the review measured it better than the brief's rule: two competing
smooths, 0 short against 3). Then USER DECISION (2026-11-24): add
`frmtmb_control(smooth_sd_refit = TRUE)`; FALSE turns off only this
lane's runs.

### What changed in fix round 1

- `R/se-check.R`: `se_sd_scale()` returns the median residual sd only
  for a term in one of the response's location predictors (the
  response's `primary_dpars`: `mu`, a mixture's `mu<k>`, and the
  nonlinear parameters a location body reaches) on the identity link;
  for any other term, 1 on its own predictor scale. New helper
  `se_sd_on_y_scale()`. A first spelling compared `lp$link` with
  "identity", but the link is stored as a list with `$name`, so every
  term read 1 (`dev/smoothsd-fx1-dbg.R` printed "scales 1 1" on f11);
  caught before any recorded run, fixed to read `$name` ("scales
  5.259446 1").
- `R/fit-smooth-sd.R`: no skip. Every smooth sd gets one run from the
  stop: down to `log(scale) - se_sd_far` (or its lower bound) when it
  stopped at or above `log(se_sd_escape_frac * scale)`, else up to
  `log(scale)` (or its upper bound). The line now chooses the direction
  only. Docs updated.
- `R/fit.R` (the lane's own hunk only): a kept run goes through
  `check_map_unbounded()` and `nonfinite_not_converged()` before
  `newton_polish()`, as the quadrature restart's kept path does (finding
  4). `sd_up_escape()`'s kept path is outside the lane's hunk and needs
  more than one line there, so it is filed (LOW, "From lane smoothsd").
- `tests/testthat/test-smooth-sd-refit.R`: three more cases in test 1
  (f11 seed 5 at y * 100, seed 8 at y * 10, seed 46, whose sd stops at
  the boundary below a maximum inside); test 2's seed 11 now also has
  the sd of `s(x1)` at the boundary, whose run up must lose.
- `dev/test-backlog.md`: the lane's LOW item rewritten as HIGH and
  closed by this fix; a LOW item for `sd_up_escape()`'s kept path; the
  5923 CLOSED line names the across-the-boundary rule and y's units.
- `NEWS.md`: the bullet rewritten for the two directions and the new
  cost; one bullet for the scale; one for the new option.
- `frmtmb_control(smooth_sd_refit = TRUE)` (user decision): `R/fit.R`
  `frmtmb_control()` (argument, `check_flag()`, list entry, each on its
  own line; `@param` after `nl_starts`, with what it does, its cost, and
  that FALSE can leave a fit short in silence and keeps
  `sd_up_escape()` and `newton_polish()`), the lane's hunk in
  `fit_assembled()` (`if (!isFALSE(ctl_opt$smooth_sd_refit))`, so a
  control list built before the option existed still runs it, as
  `mo_search` does), `man/frmtmb_control.Rd` regenerated. Two tests:
  the flag (TRUE by default, FALSE kept, "no" and NA refused), and on
  seeds 5 and 46 FALSE gives the fit identical (`opt$par`, objective,
  estimates) to the one with `smooth_sd_refit()` mocked to NULL and
  short of TRUE's by more than `grad_tol`, while TRUE gives the
  default's fit. No compat row: `nl_starts` and `mo_search` have none
  either. The cost and no-move runs of this section ran on the build
  before the option; with the default TRUE the code path is the same
  (`!isFALSE(TRUE)`).

### Findings 1 and 2: the short stops reached

The review's scripts rerun unchanged on the fixed build:
`smoothsd-review-repro.R "c(5,8,14,11)" 100` and `10`
(`fx1-repro-y100.txt`, `fx1-repro-y10.txt`), `smoothsd-review-s46.R`
(`fx1-s46.txt`), `smoothsd-review-designs.R smre 20`
(`fx1-smre20.txt`); "ref" is the review's many-start reference:

```
yscale 100 seed 5 ll -1536.819093 code 0 warn - theta -2.543 -10.000 ref -1536.819093 (lo1) gap -0.000000 refit 0.53233506932429        sigma: s(x2) sd(wiggle)
yscale 100 seed 8 ll -1509.915926 code 0 warn - theta -3.036 -10.000 ref -1509.915925 (lo1) gap -0.000000 refit 0.141837832864894       sigma: s(x2) sd(wiggle)
yscale 100 seed 14 ll -1528.866495 code 0 warn - theta -2.857 -10.000 ref -1528.866495 (lo1) gap -0.000000 refit 0.589450637296522       sigma: s(x2) sd(wiggle)
yscale 100 seed 11 ll -1531.233613 code 0 warn - theta -2.985 0.314 ref -1531.233613 (lo1.2) gap -0.000000 refit -
yscale 10 seed 5 ll -1076.302075 code 0 warn - theta -5.293 -10.000 ref -1076.302075 (lo1.2) gap -0.000000 refit 0.532335088502577       sigma: s(x2) sd(wiggle)
yscale 10 seed 8 ll -1049.398907 code 0 warn - theta -5.367 -10.000 ref -1049.398907 (lo1.2) gap -0.000000 refit 0.141837830107988       sigma: s(x2) sd(wiggle)
yscale 10 seed 14 ll -1068.349476 code 0 warn - theta -5.119 -10.000 ref -1068.349476 (lo1.2) gap -0.000000 refit 0.589450641357416       sigma: s(x2) sd(wiggle)
yscale 10 seed 11 ll -1070.716595 code 0 warn - theta -5.307 0.314 ref -1070.716595 (lo1.2) gap -0.000000 refit -
f11 seed 46: ll -597.492207 theta -38.984 -1.099 refit 0.1095869
  (scales: theta 1 4.701, theta 2 1.000)
design smre seed 20 ll -190.406922 code 0 warn - theta -11.126 0.346 ref -190.406922 (r4) gap -0.000000 refit 0.0921671690582002 s(x) sd(wiggle)
```

Against the review's logs of the first build: y * 100 seeds 5, 8, 14
were -0.532335, -0.141838, -0.589451 short; seed 46 -0.109587; smre 20
-0.092167. Each is now at its reference, code 0, no warning.

### The tests

`tests/testthat/test-smooth-sd-refit.R` through `dev/release/run-tests.R`:

- rellib-r23 (`fx1-t-ssr-base.txt`, with the option's two tests):
  `pass=8 fail=9 err=4 skip=0 warn=0`; 8 failures are each case's
  behavioral one, the ninth `expect_true(frmtmb_control()$smooth_sd_refit)`
  on NULL, for example
  "Expected seed 5  y * 100 >= `ref - tol`. | Actual comparison:
  -1537.35 < -1536.82" and "Expected seed 46  y * 1 >= `ref - tol`. |
  Actual comparison: -597.60 < -597.49"; the 4 errors are the missing
  symbol (2) and "unused argument (smooth_sd_refit = ...)" (2). On the
  first lane build the new cases fail the same way (the
  review's `-repro-after-y100.log` and `-repro-after-y1-21to100.log`
  give those fits short on it); that build is no longer installed.
- fixed build with the option (`fx1-t-ssr-after.txt`): `pass=50 fail=0
  err=0 skip=0 warn=0` (before the option's tests: 30 of 30).

Rounding, `dev/smoothsd-ulp2.R 0:20` (`fx1-ulp2.txt`), y * s * (1 + 2e-15
k), refit off and on in one process:

```
CASE seed 5 y*100: 21 draws, assertion fails 0, off short 21
CASE seed 8 y*10: 21 draws, assertion fails 0, off short 21
CASE seed 46 y*1: 21 draws, assertion fails 0, off short 21
CASE seed 11 no-move: 21 draws, identical 21
```

No warning on the 126 fits of the first three cases.

### No move (refit off and on, ten designs)

`dev/smoothsd-nomove.R` on the fixed build (`fx1-nomove-a.txt`,
`fx1-nomove-b.txt`; summary `fx1-nomove-sum.txt`):

```
design     fits moved identical |   med0  p90_0 |   med1  p90_1
f11          20     3   17 of 17 |  0.235  0.273 |  0.490  0.615
add4         20     1   19 of 19 |  0.500  0.530 |  1.185  1.360
pois2        20     0   20 of 20 |  0.140  0.160 |  0.365  0.411
t2           20     0   20 of 20 |  0.240  0.270 |  0.470  0.552
hetsig       20     1   19 of 19 |  0.220  0.262 |  0.460  0.540
f11reml      20     6   14 of 14 |  0.205  0.271 |  0.385  0.500
f11prof      20     4   16 of 16 |  0.255  0.281 |  0.460  0.536
byfac        20     0   20 of 20 |  0.110  0.143 |  0.250  0.283
binom        20     1   19 of 19 |  0.335  0.440 |  0.725  0.851
gamshape     20     0   20 of 20 |  0.380  0.422 |  0.830  0.893
ALL         200    16  184 of 184 |  0.240  0.451 |  0.480  0.971
moved and identical: 0; unmoved and not identical: 0
```

The 14 moves of the first build, with the same gains to 1e-6, and two
new ones: f11reml seeds 2 and 3, kept runs up from the sd of `s(x1)` at
the boundary (gains 0.013398 and 0.001139 in the REML objective), whose
log-likelihood differs from the refit-off fit's by 1.38e-11 and
5.57e-10. With the refit off, `sd_up_escape()` reaches the same point
(its record reads 0.0134 and 0.001139 in both arms of
`fx1-scale-b.txt`); with it on, the run gets there first. Same maximum,
another route.

### What the scale change moves beside the refit

`dev/smoothsd-scale-probe.R` on the fixed build, refit off in both
arms, `se_sd_scale()` as on 0.84.0 against the new one, alternating, in
one process (`fx1-scale-a.txt`, `fx1-scale-b.txt`). Designs with a term
outside the location: `sigma ~ (1 | g)` with true sd 0 (sig0), 0.3
(sig3), sig0 at y * 100, a gaussian log-link location with `(1 | g)`
(loglink), and f11, hetsig, gamshape, f11reml; seeds 1:20 each. Compared
with `identical()`: `opt$par`, objective, warnings and messages (text),
standard errors and the printed `diagnose()`.

```
fits 160, identical 160
messages: 127 fits none in either arm, 33 fits one in both (16 sig0, 16 sig0y100, 1 sig3)
sd_escape record: 2 fits (f11reml seeds 2 and 3), the same in both arms
```

And the 97 core test files that have a smooth, or a group term in a
distributional parameter's formula (`fx1-files.lst`: the 72 smooth files
and 25 more), before (rellib-r23) against the fixed build, every
outermost fit timed (`dev/smoothsd-timed.sh` with `SMOOTHSD_TAG=-fx1`;
summary `dev/smoothsd-sum-timed-fx1.R`, `fx1-timed-sum.txt`):

```
before: files 97, fits 4908; with a smooth (not test-smooth-sd-refit.R) 722: median 0.050 p90 0.110 s; in the refit median 0.000 p90 0.000 max 0.000 s; moved 0
after: files 97, fits 4918; with a smooth (not test-smooth-sd-refit.R) 722: median 0.080 p90 0.179 s; in the refit median 0.030 p90 0.080 max 3.120 s; moved 2
fits matched 4908 (before 4908, after 4918); log-likelihood differs on 10: 10 moved by the refit, 0 not
        test-sandwich.R  8     TRUE  -143.3440  -143.3257 0.01832294 0.0183229
         test-se-conv.R 17     TRUE  -109.3401  -109.3200 0.02007363 0.0200736
 test-smooth-sd-refit.R  (8 fits, the test's own cases)
```

Every RESULT line is the same in both arms except the lane's own file.
No log-likelihood changes other than by a kept run, so the scale change
moved none of the 4908 fits. The new move, test-se-conv.R fit 17, is
the reference fit of "an alias under a prior is not taken as flat"
(`y ~ x + s(x)` under normal(0, 1e4) priors): a run up from the
smooth's sd at the boundary gains 0.0201; that test compares other fits
with it and still passes.

### Cost after fix round 1

The 16 survey pairs with a smooth, rerun on the fixed build
(`SMOOTHSD_TAG=-fx1 bash dev/smoothsd-equiv.sh`, summary
`dev/smoothsd-sum-equiv.R -fx1`, `fx1-equiv-sum.txt`): every verdict as
in the record (15 equivalent, p090 cannot measure), 50 fits with a
smooth, none moved, no log-likelihood differs; "fits with a smooth 50:
before median 0.110 p90 0.833 s; after median 0.135 p90 0.923 s; in the
refit median 0.000 p90 0.062 max 0.380 s".

The review's cost script, unchanged,
`smoothsd-review-cost.R <design> 3` (refit off and on in one process;
`fx1-cost-*.txt`; "smooth_sds a/b" is the review's count of sds above
the line, which now get the run down; the other b - a get the run up).
No run was kept in these 12 fits:

```
add8 seed 1 t_off 5.39 t_on 23.98 ssr_t 18.90 smooth_sds 1/8
add8 seed 2 t_off 4.88 t_on 24.48 ssr_t 19.71 smooth_sds 2/8
add8 seed 3 t_off 4.59 t_on 23.86 ssr_t 19.12 smooth_sds 2/8
t2by seed 1 t_off 1.22 t_on 3.94 ssr_t 3.37 smooth_sds 4/9
t2by seed 2 t_off 0.85 t_on 4.92 ssr_t 4.04 smooth_sds 3/9
t2by seed 3 t_off 0.64 t_on 4.78 ssr_t 4.07 smooth_sds 4/9
n1e4 seed 1 t_off 2.66 t_on 2.69 ssr_t 0.48 smooth_sds 1/1
n1e4 seed 2 t_off 2.24 t_on 2.90 ssr_t 0.60 smooth_sds 1/1
n1e4 seed 3 t_off 2.58 t_on 3.19 ssr_t 0.80 smooth_sds 1/1
f11n1e4 seed 1 t_off 14.59 t_on 24.72 ssr_t 12.26 smooth_sds 1/2
f11n1e4 seed 2 t_off 13.25 t_on 29.39 ssr_t 15.17 smooth_sds 1/2
f11n1e4 seed 3 t_off 12.31 t_on 27.00 ssr_t 14.13 smooth_sds 1/2
```

Against the first build (the review's `-cost-*.log`): add8 t_on 5.4 to
8.2 s, now 23.9 to 24.5 s (4.4 to 5.3 times the fit off); t2by 1.7 to
2.1 s, now 3.9 to 4.9 s (3.2 to 7.5 times); n1e4 the same (one sd,
asked down either way); f11n1e4 17.4 to 19.9 s, now 24.7 to 29.4 s (1.7
to 2.2 times). The run up from an sd at the boundary is about one
re-optimization of the whole model, like the run down; add8 has 6 or 7
such sds. Ten designs: median fit 0.240 s off, 0.480 s on; 90th
percentile 0.451 and 0.971 (table above). The 722 smooth fits of the
test files: median 0.050 to 0.080 s, 90th percentile 0.110 to 0.179 s.

Finding 3: with one run per smooth sd in both directions, a fit with
many smooth sds at the boundary pays one optimization per sd. The user
decided (2026-11-24) for `frmtmb_control(smooth_sd_refit = TRUE)`, added
above. A run up that started nearer the boundary would be cheaper but
needs its reach measured again; not tried.

### Suites and sessions after fix round 1 (with the option)

`dev/release/run-par.sh smoothsd-suite-fx1 dev/smoothsd-out/suite.jobs
2`, `NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`, the lane's library
(`dev/release/smoothsd-suite-fx1.log`, `SMOOTHSD-SUITE-FX1 ran 554 of
554`; every `lib:` line reads frmtmb from the lane's library):

```
frmtmb          354 files pass=29893 fail=0 err=0 skip=15 warn=0
frmtmb.coupling  11 files pass=551   fail=0 err=0 skip=5  warn=0
frmtmb.eam       33 files pass=1861  fail=0 err=0 skip=3  warn=0
frmtmb.latent    13 files pass=700   fail=0 err=0 skip=2  warn=0
frmtmb.learn     16 files pass=545   fail=0 err=0 skip=2  warn=0
frmtmb.ode       11 files pass=549   fail=0 err=0 skip=1  warn=0
frmtmb.sample    92 files pass=4651  fail=0 err=0 skip=1  warn=0
frmtmb.spatial    8 files pass=634   fail=0 err=0 skip=0  warn=0
frmtmb.survival  16 files pass=575   fail=0 err=0 skip=0  warn=0
```

Core's 29893 is the first build's 29864 plus the 29 new assertions of
the lane's file (50 against 21). The skips are the same other-tier gates
as before; with their gates on, test-drmtmb-agreement.R pass=131 fail=0
err=0 skip=0 warn=0 and test-curve-scale.R pass=2 fail=0 err=0 skip=0
warn=0 (`fx1-t-drmtmb.txt`, `fx1-t-curvescale.txt`).

A first start of this suite ran on the build before the option and was
stopped by the lane (its own processes, matched on the worktree path)
when the user's decision arrived, so that the library could be
reinstalled; its partial output was overwritten by the run above.

`dev/release/run-sessions.sh smoothsd-suite-fx1sess 2`
(`dev/release/smoothsd-suite-fx1sess.log`, `SMOOTHSD-SUITE-FX1SESS ran
27 of 27`): every session fail=0 err=0 warn=0; core forward
pass=29893 skip=15, reverse pass=30061 skip=15, preload pass=30167
skip=17; each extension as in the per-file run, all three orders. No
LEAK line without a `[with load of ...]` or `[extension session state]`
tag. The disk had 128 to 146 GB free throughout.

### OpenBLAS after fix round 1

`dev/ciharden-openblas.sh 0.3.26 lapack` and `0.3.32 lapack`
(`fx1-ob-build-0326.txt`, `fx1-ob-build-0332.txt`), driver
`dev/smoothsd-fx1-ob.sh <version>`, `OPENBLAS_NUM_THREADS=4`, the
lane's library with the option. The lane's file, the SE-check files
the scale change reaches, and the files with a moved fit:

```
file                      0.3.26                               0.3.32
test-smooth-sd-refit.R    pass=50  fail=0 err=0 skip=0 warn=0  pass=50  fail=0 err=0 skip=0 warn=0
test-se-check.R           pass=134 fail=0 err=0 skip=0 warn=0  pass=134 fail=0 err=0 skip=0 warn=0
test-se-tier.R            pass=114 fail=0 err=0 skip=0 warn=0  pass=114 fail=0 err=0 skip=0 warn=0
test-se-conv.R            pass=55  fail=0 err=0 skip=0 warn=0  pass=55  fail=0 err=0 skip=0 warn=0
test-sandwich.R           pass=58  fail=0 err=0 skip=0 warn=0  pass=58  fail=0 err=0 skip=0 warn=0
test-smooths.R            pass=60  fail=0 err=0 skip=0 warn=0  pass=60  fail=0 err=0 skip=0 warn=0
```

Rounding, `dev/smoothsd-ulp.R 0:20` and `dev/smoothsd-ulp2.R 0:20`,
under each version (`fx1-ob<ver>-ulp.txt`, `fx1-ob<ver>-ulp2.txt`):
every one of the 8 cases "21 draws, assertion fails 0, off short 21",
and "CASE seed 11 no-move: 21 draws, identical 21", on both versions;
no warning on any of the 168 fits counted (105 and 63 lines "warn
-/-").

No move, `dev/smoothsd-nomove.R` under 0.3.26
(`fx1-ob0326-nomove-sum.txt`): "ALL 200 16 184 of 184", "moved and
identical: 0; unmoved and not identical: 0", the same 16 moves with the
same gains to 1e-6 as on the reference BLAS. `dev/ciharden-out/`
deleted.

### R CMD check after fix round 1

As in section 6, on the build with the option (`fx1-check-00check.log`):
tests [58m] OK, vignettes [375s] OK, `Status: 1 NOTE`, the expected
"Skipping checking math rendering: package 'V8' unavailable".
`dev/smoothsd-check/` deleted.

### Shared areas touched in fix round 1

- `R/se-check.R`: `se_sd_scale()` (one line in its body, its doc block)
  and the new `se_sd_on_y_scale()` beside it. The review found no other
  lane editing `se_sd_scale()`; slopecenter edits `se_sd_gain_up()` and
  `sd_up_start()`, which call it.
- `R/fit.R` `frmtmb_control()`: one `@param` block after `nl_starts`,
  and the argument, its `check_flag()` and its list entry each on a line
  of its own; `man/frmtmb_control.Rd` regenerated.

### Not done in fix round 1

- `sd_up_escape()`'s kept path still skips `check_map_unbounded()` and
  `nonfinite_not_converged()` (filed LOW; not constructed).
- No run up from nearer the boundary, which would be cheaper.
- n = 1e5 cost not measured (the review stopped it at a 5.06 GB working
  set, above the 4 GB cap).

## Fix round 2

Short review `dev/reviews/2026-11-24-smoothsd-short.md`, verdict FIX
(small): the direction of each sd's one run was still chosen by a line
on `se_sd_scale()`, which reads y's units for a nonlinear parameter on
another scale (`y ~ exp(B)`, B ~ s(x): 496.8 at y * 1000) and 1 for a
mixture's location at any units. Run-up start kept at log(scale), as
the review measured (nearer loses reach, saves no time).

STATUS: DONE (2026-11-30). It was BLOCKED on 2026-11-29 after the code,
the tests and the 200-fit no-move set ("Blocked" below) and resumed when
the user library was restored ("Resumed").

### What changed in fix round 2

- `R/fit-smooth-sd.R`: new `smooth_sd_start()`. The run-down start is
  the stop with the log sd at `log(scale) - se_sd_far` (not above the
  stop, not below its lower bound). The objective is evaluated there
  once; if it is within `grad_tol` of the stop's (or not finite), the
  likelihood is already flat in that sd, which is at the boundary, and
  the run starts up at `log(scale)` (or `se_sd_far` above the stop when
  that is not above it); otherwise the run starts down. The evaluation
  is counted in `tally$evals`. `se_sd_scale()` now gives only the
  starting points.
- `R/se-check.R`: `se_sd_scale()` reads a mixture component's own
  `sigma<k>` for `mu<k>` (it read `sigma`, absent, so 1); doc block
  rewritten (it says the scale is still a guess for a nonlinear
  parameter a location body reaches and for count families).
- `NEWS.md`: the first bullet says the side is read off the likelihood
  at one point; the scale bullet says what it is now, mixtures
  included, and that a nonlinear parameter a location body reaches is
  still read in the response's units.
- `tests/testthat/test-smooth-sd-refit.R`: helper `ssr_dirs()` (records
  the direction of each run from its start against the stop, by
  mocking `optimize_obj()` inside `smooth_sd_refit()`), and the test
  "the direction of each run does not depend on y's units": exp(B) at
  y * 1 and y * 1000 and gaussian(log) at both must run the same way;
  the mixture at y * 1e-4, started at the y * 1 fit carried to those
  units (the default start stops elsewhere there), must run both sds
  as at y * 1.

### Seen failing, then passing

On the fix-round-1 build (`fx2-t-ssr-fx1build.txt`):

```
DETAIL FAIL [the direction of each run does not depend on y's units] Expected `c(nl(1000))` to be identical to `ref`. | Differences: | `actual`:   "up"   | `expected`: "down" |
DETAIL FAIL [the direction of each run does not depend on y's units] Expected `c(mix(1e-04, st))` to be identical to `c(m1)`. | Differences: | `actual`:   "up"   "up"   | `expected`: "down" "down" |
RESULT test-smooth-sd-refit.R pass=54 fail=2 err=0 skip=0 warn=0
```

A first spelling of the mixture case used the default start at y *
1e-4; it passed on the fix-round-1 build because that stop is not the
y * 1 fit's (`dev/smoothsd-fx2-mix.R`: the default stop there was 420.5
short, and the fix-round-1 refit's run down reached the maximum), so the
carried start was added. On the fix-round-2 build
(`fx2-t-ssr-after.txt`): `pass=56 fail=0 err=0 skip=0 warn=0`.

### Directions across y's units

`dev/smoothsd-fx2-dirs.R` (`fx2-dirs.txt`): the review's designs with
the same noise at y * 1, 1000, 1e-3, 1e-4. "df" is the objective at
the run-down start minus the stop's. Every design whose stop is the
same fit in other units (log-likelihood shifted by n log c, checked
for each) runs each sd the same way at every c: gauss(log) and exp(B)
down (df 5153, and 2488 at 1000); A * exp(B * z) down at 1, 1e-3, 1e-4;
mvbind down; f11 seed 5 up for s(x1) (df -4e-8 to -2e-7) and down for
sigma's s(x2) (df 15.86); poisson(identity) at mean 1000 down (df
8850). Where the stop differs: A * exp(B * z) at c = 1000 stopped with
B's log sd at -21.2, 62.75 short, and the run up (df 0) reached the
maximum (ll -2405.573633, the c = 1 fit's -333.247049 shifted by 300
log 1000); the mixture at c = 1e-3 and 1e-4 stopped with a log sd at 0
(convergence 1, max|grad| 5.5e12, `dev/smoothsd-fx2-mixdbg.R`), 371.6
short at 1e-3; df -22.6, so the run down, which gained 341.6, and then
`sd_up_escape()` 30.1 reached the maximum (ll 1629.347637, the c = 1
fit shifted). `fit$opt$smooth_sd_refit` is not carried past a kept
`sd_up_escape()` run, so such a fit shows no record of the refit
(seen in `fx2-dirs.txt`, "kept -" on those rows); not changed (it is
`sd_up_escape()`'s kept path).

### No move, 200 fits

`dev/smoothsd-nomove.R` on the fix-round-2 build (`fx2-nomove-a.txt`,
`fx2-nomove-b.txt`, `fx2-nomove-sum.txt`): "ALL 200 16 184 of 184",
"moved and identical: 0; unmoved and not identical: 0", the same 16
moves with the same gains to 1e-6 as fix round 1. Median fit 0.240 s
off, 0.490 s on; 90th percentile 0.440 and 0.950.

### Blocked

The machine was shut down on the user's request on 2026-11-24, which
voided the 97-file timed run (before and after arms) that was in flight.
On resuming (2026-11-29) no R process loads frmtmb: "package or
namespace load failed for 'frmtmb' ... there is no package called
'generics'". The user library `C:/Users/adf44/AppData/Local/R/win-library/4.6`
holds 218 package directories that are EMPTY, all dated
2026-11-29 05:50 (generics, Matrix, RTMB, TMB, mgcv, testthat among
them); no install process was running. That library is read-only to a
lane, so nothing was repaired. The lane's own library holds the
fix-round-2 build (its install finished with "DONE"); rellib-r23 holds
10 packages, intact as far as listed.

Not run, waiting for the user library: the 4908-fit test-file set
(before and after), the mixture rows of `dev/smoothsd-scale-probe.R`
(designs mixre0, mixre0y100, mixsm, added for the `sigma<k>` change),
the cost table, the ulp draws, OpenBLAS 0.3.26 and 0.3.32, the suites,
the sessions and R CMD check.

### Resumed (2026-11-29)

The coordinator restored the user library (218 of 218 hollow packages
reinstalled as CRAN binaries on the user's OK, drmTMB 0.7.0 back in
rellib-r23, verified by a fit). Check before resuming:
`dev/smoothsd-out/libcheck.R` loads frmtmb from the lane's library and
finds the installed `smooth_sd_start()` identical to the source's;
test-smooth-sd-refit.R `pass=56 fail=0 err=0 skip=0 warn=0`
(`fx2-t-ssr-after2.txt`). R now warns "package 'testthat' was built
under R version 4.6.2" at the end of a run: the restored binaries are
built under 4.6.2; it is outside the tests' counts.

### The 4908-fit test-file set

The 97 files, before (rellib-r23 and the restored user library) and
after (the fix-round-2 build), the two arms at the same time
(`SMOOTHSD_TAG=-fx2 bash dev/smoothsd-timed.sh`, summary
`dev/smoothsd-sum-timed-fx1.R -fx2`, `fx2-timed-sum.txt`):

```
before: files 97, fits 4909; with a smooth (not test-smooth-sd-refit.R) 722: median 0.050 p90 0.109 s; in the refit median 0.000 p90 0.000 max 0.000 s; moved 0
after: files 97, fits 4932; with a smooth (not test-smooth-sd-refit.R) 722: median 0.070 p90 0.160 s; in the refit median 0.030 p90 0.070 max 2.780 s; moved 2
fits matched 4909 (before 4909, after 4932); log-likelihood differs on 10: 10 moved by the refit, 0 not
```

The same 10 fits as fix round 1 (test-sandwich.R 8 +0.0183, test-se-conv.R
17 +0.0201, and the lane file's 8 cases with the same gains). The
before arm has 4909 fits against fix round 1's 4908: that run predates
the option's tests, and on rellib-r23 "smooth_sd_refit = FALSE is the
fit without the runs" makes one fit before it stops at the unknown
argument (17 FIT lines in the lane's file against 16). Every RESULT line
is the same in both arms except the lane's own file (before: `pass=8
fail=9 err=5`: the 2 errors of fix round 1, the option's 2, and the
direction test's missing `smooth_sd_refit`).

### The mixture rows of the scale probe

`dev/smoothsd-scale-probe.R "mixre0 mixre0y100" 1:20` and `"mixsm"
1:20` (`fx2-scale-a.txt`, `fx2-scale-b.txt`), refit off in both arms,
0.84.0's `se_sd_scale()` against the new one: 59 of 60 fits identical
(estimates, objective, warnings, messages, SEs, `diagnose()`); 30 carry
one message in both arms. The one that differs, a fit the change
improves:

```
mixre0y100 seed 3 old -1810.609498 new -1808.900325 diff 1.71 esc -/1.709 warn frmtmb_warning/- msg 0/0 identical FALSE
   old only: Standard errors are not available for 1 of 9 parameters. theta_1: a step along it raises the log-likelihood, so the estimates are not a maximum in that direction and other starting values may reach a
```

A mixture with `(1 | g)` in each location at y * 100: with the old
scale (1, against a component sd near 50) `sd_up_escape()`'s grid was
too low to see the gain, and the fit stopped 1.71 short with the warning
that it is not a maximum; with `sigma<k>` the escape gains 1.709 and the
fit ends at the higher maximum with no warning.

### Cost after fix round 2

`smoothsd-review-cost.R <design> 3`, unchanged (`fx2-cost-*.txt`), refit
off and on in one process; no run kept in these 12 fits, every
log-likelihood equal off and on:

```
add8 seed 1 t_off 5.23 t_on 20.85 ssr_t 16.37
add8 seed 2 t_off 4.40 t_on 22.83 ssr_t 18.31
add8 seed 3 t_off 4.33 t_on 19.98 ssr_t 15.50
t2by seed 1 t_off 1.10 t_on 3.65 ssr_t 3.14
t2by seed 2 t_off 0.77 t_on 4.84 ssr_t 4.03
t2by seed 3 t_off 0.66 t_on 4.64 ssr_t 3.93
n1e4 seed 1 t_off 2.70 t_on 2.94 ssr_t 0.61
n1e4 seed 2 t_off 2.42 t_on 2.97 ssr_t 0.51
n1e4 seed 3 t_off 2.55 t_on 3.20 ssr_t 0.72
f11n1e4 seed 1 t_off 15.23 t_on 27.14 ssr_t 13.63
f11n1e4 seed 2 t_off 13.46 t_on 27.96 ssr_t 14.05
f11n1e4 seed 3 t_off 11.98 t_on 25.45 ssr_t 13.11
```

Within the machine's spread of fix round 1 (add8 19.98 to 22.83 s on,
against 23.86 to 24.48 then; t2by 3.65 to 4.84 against 3.94 to 4.92;
f11n1e4 25.45 to 27.96 against 24.72 to 29.39): one re-optimization
per smooth sd, as the review measured. The one objective evaluation
that picks the direction is the run down's own first point. Ten
designs (no-move set above): median 0.240 s off, 0.490 s on. Test
files: median 0.050 to 0.070 s, 90th percentile 0.109 to 0.160 s.

### Rounding after fix round 2

`dev/smoothsd-ulp.R 0:20` and `dev/smoothsd-ulp2.R 0:20` (`fx2-ulp.txt`,
`fx2-ulp2.txt`): all 8 cases "21 draws, assertion fails 0, off short
21", and "CASE seed 11 no-move: 21 draws, identical 21"; no warning on
the 168 fits counted. The direction test's y * 1 fits sit far from the
rule's threshold: the objective at the run-down start is 575.7 to 5153
above the stop's, against `grad_tol` = 1e-3 (`fx2-dirs.txt`), so a
rounding of y cannot move them across it.

### Suites after fix round 2

`dev/release/run-par.sh smoothsd-suite-fx2 dev/smoothsd-out/suite.jobs
2`, `NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`, the lane's library
(`dev/release/smoothsd-suite-fx2.log`, `SMOOTHSD-SUITE-FX2 ran 554 of
554`; every `lib:` line reads frmtmb from the lane's library):

```
frmtmb          354 files pass=29898 fail=1 err=0 skip=15 warn=0
frmtmb.coupling  11 files pass=551   fail=0 err=0 skip=5  warn=0
frmtmb.eam       33 files pass=1861  fail=0 err=0 skip=3  warn=0
frmtmb.latent    13 files pass=700   fail=0 err=0 skip=2  warn=0
frmtmb.learn     16 files pass=545   fail=0 err=0 skip=2  warn=0
frmtmb.ode       11 files pass=549   fail=0 err=0 skip=1  warn=0
frmtmb.sample    92 files pass=4651  fail=0 err=0 skip=1  warn=0
frmtmb.spatial    8 files pass=634   fail=0 err=0 skip=0  warn=0
frmtmb.survival  16 files pass=575   fail=0 err=0 skip=0  warn=0
```

Core's one failure is test-curve-gratia.R, `pass=12 fail=1`: "the
max-deviation simulation is gratia's, on gratia's own inputs",
`abs(mine$crit - theirs)` 0.23 against `3 * mine$mcse` 0.01. It fails
the same way on rellib-r23 (`fx2-gratia-base.txt`, base) and on the
lane's build (`fx2-gratia-after.txt`), one file per process; it passed
13 of 13 in every run before the user library was restored
(`smoothsd-suite-fx1`, the fix-round-1 timed arms). The restored library
has gratia 0.12.1 (packaged 2026-11-23, built under R 4.6.2), whose NEWS
changes the simultaneous bands. Not the lane's change; filed MEDIUM
under "From lane smoothsd". Core's pass count is fix round 1's 29893
plus the direction test's 6, less the gratia assertion.

`dev/release/run-sessions.sh smoothsd-suite-fx2sess 2`
(`dev/release/smoothsd-suite-fx2sess.log`, `SMOOTHSD-SUITE-FX2SESS ran
27 of 27`): every extension session fail=0 err=0 warn=0, all three
orders; core forward pass=29898 fail=1, reverse pass=30066 fail=1,
preload pass=30172 fail=1 (skip 15, 15, 17; err 0, warn 0), the one
failure in each the gratia assertion above. No LEAK line without a
`[with load of ...]` or `[extension session state]` tag.

### OpenBLAS after fix round 2

`dev/ciharden-openblas.sh 0.3.26 lapack` and `0.3.32 lapack`
(`fx2-ob-build-0326.txt`, `fx2-ob-build-0332.txt`),
`SMOOTHSD_OBTAG=fx2 bash dev/smoothsd-fx1-ob.sh <version>`:

```
file                      0.3.26                               0.3.32
test-smooth-sd-refit.R    pass=56  fail=0 err=0 skip=0 warn=0  pass=56  fail=0 err=0 skip=0 warn=0
test-se-check.R           pass=134 fail=0 err=0 skip=0 warn=0  pass=134 fail=0 err=0 skip=0 warn=0
test-se-tier.R            pass=114 fail=0 err=0 skip=0 warn=0  pass=114 fail=0 err=0 skip=0 warn=0
test-se-conv.R            pass=55  fail=0 err=0 skip=0 warn=0  pass=55  fail=0 err=0 skip=0 warn=0
test-sandwich.R           pass=58  fail=0 err=0 skip=0 warn=0  pass=58  fail=0 err=0 skip=0 warn=0
test-smooths.R            pass=60  fail=0 err=0 skip=0 warn=0  pass=60  fail=0 err=0 skip=0 warn=0
```

Rounding under each version (`fx2-ob<ver>-ulp.txt`, `-ulp2.txt`): every
one of the 8 cases "21 draws, assertion fails 0, off short 21" and
"CASE seed 11 no-move: 21 draws, identical 21"; no warning on the 168
fits counted. No move under 0.3.26 (`fx2-ob0326-nomove-sum.txt`): "ALL
200 16 184 of 184", "moved and identical: 0; unmoved and not identical:
0", the same 16 moves with the same gains to 1e-6. `dev/ciharden-out/`
deleted.

### R CMD check after fix round 2

`R CMD build` (with vignettes) and `R CMD check --as-cran` in
`dev/smoothsd-check/`, as in section 6 (`fx2-check-00check.log`):
`Status: 1 ERROR, 1 NOTE`. The NOTE is the expected "Skipping checking
math rendering: package 'V8' unavailable". The ERROR is "checking tests
... ERROR", whose only failure is test-curve-gratia.R:64 ("Actual
comparison: 0.23 >= 0.01"; `[ FAIL 1 | WARN 0 | SKIP 279 | PASS 26525
]`), the gratia 0.12.1 failure that rellib-r23 shows too (see "Suites
after fix round 2"). Vignettes [291s] OK, PDF manual OK.
`dev/smoothsd-check/` deleted.

### Not done in fix round 2

- test-curve-gratia.R against gratia 0.12.1: filed MEDIUM, not fixed
  (outside the lane; it fails on the base).
- `fit$opt$smooth_sd_refit` is lost when a later `sd_up_escape()` run is
  kept (seen on the mixture at y * 1e-3); its kept path is outside the
  lane's hunk (with the LOW item already filed for that path).

## Fix round 3

Short review 2 `dev/reviews/2026-11-30-smoothsd-short2.md`, verdict
SHIP with two LOW findings; the coordinator asked to fix finding 1 (a
silent short fit) and to record finding 2.

### What changed in fix round 3

- `R/fit-smooth-sd.R`, `smooth_sd_start()`: when the objective at the
  run-down start (`se_sd_far` below the log of the scale) is not
  finite, the start moves nearer, to 2 and then 5 below it (new
  constant `smooth_sd_retry <- c(2, 5)`), each clamped as before (not
  above the stop, not below the lower bound), and the side is read at
  the first finite value; only when none is finite does the run go up.
  A non-finite value used to count as a tie and send the run up. The
  doc block says why, with the review's numbers.
- `tests/testthat/test-smooth-sd-refit.R`: "an objective not finite at
  the far run-down start still runs down". On the 5923 stops (seeds 5,
  8, 14, refit mocked off), `smooth_sd_start()` is handed an objective
  that is NaN at the far start only (as the review's
  `smoothsd-short2-nonfinite.R` forced it); the start it picks must be
  below the stop, and a run of the fit's optimizer from it must gain
  more than `grad_tol`.
- `NEWS.md`: the cost sentence carries the fix-round-2 numbers and says
  that this is the accepted cost, with the review's evidence that no
  cheap test skips a run (finding 2).
- No exported help changed (roxygenise wrote no Rd), so R CMD check
  was not rerun, as the coordinator allowed.

### Finding 2, recorded

The review's `smoothsd-short2-pretest.R` (`-pretest.log`): the objective
at a run's start, with the rest held, does not separate the runs up that
gain (0.78 to 1.33 above the stop) from those that do not (0.04 to 0.34
on t2by, 2.1 to 4.5 on add8); a loose run (`rel.tol = 1e-4`) took 1.18
to 1.44 s against 1.69 to 1.88 s in full on add8 (20 to 30 percent) and
missed f11reml seed 3's gain (0.001139 full, -0.0147 loose). So the one
re-optimization per smooth sd is the cost: add8 (500 rows, eight
smooths) 4.33 to 5.23 s off and 19.98 to 22.83 s on, t2by 0.66 to 1.10
s off and 3.65 to 4.84 s on (fix round 2's `fx2-cost-*.txt`). That is
the accepted cost.

### Seen failing, then passing

On the fix-round-2 build (`fx3-t-ssr-fx2build.txt`):

```
DETAIL FAIL [an objective not finite at the far run-down start still runs down] Expected seed 5 < `p[j]`. | Actual comparison: 0.00 >= -0.40 | Difference: 0.40 >= 0
DETAIL FAIL [an objective not finite at the far run-down start still runs down] Expected seed 5 > `tol`. | Actual comparison: -0.0000000004 <= 0.0010000000 | Difference: -0.0010000004 <= 0
DETAIL FAIL [an objective not finite at the far run-down start still runs down] Expected seed 8 < `p[j]`. | Actual comparison: 0.00 >= -0.80 | Difference: 0.80 >= 0
DETAIL FAIL [an objective not finite at the far run-down start still runs down] Expected seed 8 > `tol`. | Actual comparison: 0.000000005 <= 0.001000000 | Difference: -0.000999995 <= 0
DETAIL FAIL [an objective not finite at the far run-down start still runs down] Expected seed 14 < `p[j]`. | Actual comparison: 10.3 >= 0.3 | Difference: 10.0 >= 0
DETAIL FAIL [an objective not finite at the far run-down start still runs down] Expected seed 14 > `tol`. | Actual comparison: -0.0000000007 <= 0.0010000000 | Difference: -0.0010000007 <= 0
RESULT test-smooth-sd-refit.R pass=56 fail=6 err=0 skip=0 warn=0
```

On the fix-round-3 build (`fx3-t-ssr-after.txt`): `pass=62 fail=0
err=0 skip=0 warn=0`.

### No move, rounding

- `dev/smoothsd-nomove.R` (`fx3-nomove-a.txt`, `fx3-nomove-b.txt`,
  `fx3-nomove-sum.txt`): "ALL 200 16 184 of 184", "moved and
  identical: 0; unmoved and not identical: 0", the same 16 moves with
  the same gains to 1e-6. Median fit 0.200 s off, 0.420 s on.
- `dev/smoothsd-ulp.R 0:20` and `dev/smoothsd-ulp2.R 0:20`
  (`fx3-ulp.txt`, `fx3-ulp2.txt`): all 8 cases "21 draws, assertion
  fails 0, off short 21", "CASE seed 11 no-move: 21 draws, identical
  21"; no warning on the 168 fits counted.
- The new test under rounding, `dev/smoothsd-fx3-ulp3.R 0:20`
  (`fx3-ulp3.txt`): "CASE seed 5: 21 draws, assertion fails 0", the same
  for seeds 8 and 14; at k = 0 the start is -2.000 and the runs gain
  0.532335, 0.141838 and 0.589451.

### Core session

`dev/smoothsd-fx3-session.sh` (`run-session.R frmtmb forward`, the
lane's library, `NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`;
`dev/release/smoothsd-suite-fx3sess-sessions/frmtmb--forward.txt`):
`SESSION frmtmb forward files=354/354 pass=29904 fail=1 err=0 skip=15
warn=0`. The one failure is test-curve-gratia.R against gratia 0.12.1
(fix round 2, "Suites"; to be ignored per the coordinator). 29904 is
fix round 2's 29898 plus the new test's 6. No LEAK line without a
`[with load of ...]` or `[extension session state]` tag.
