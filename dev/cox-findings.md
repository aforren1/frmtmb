# Lane cox: findings (round of 2026-12-03, match brms 2.24.0)

Base 51f65ffe (frmtmb 0.86.0, frmtmb.survival 0.4.1). brms 2.24.0
NEWS item #1898, two bullets: the knots of the Cox baseline hazard on
event times only, and the basis stored with the response. Logs are in
`dev/cox-out/` (gitignored); every number below is pasted from them.

Libraries: "after" = `wt-cox-lib` (this lane), `uplib-r87` (brms
2.24.0), `rellib-r25`, user library. "before" = `uplib-r87`,
`rellib-r25` (frmtmb 0.86.0), user library. Each log's `lib:` line
names the libraries it loaded.

## Item 1. Knots at event times only (HIGH, CI red): FIXED

### What brms 2.24.0 does (source read, then run)

`bhaz_basis()` in `brms-2.24.0/R/data-response.R`: the internal knots
are `splines2::mSpline()`'s default, quantiles of `y[cens == 0]`; the
boundary knots stay `max(min(y) - d/50, 0)` and `max(y) + d/50` over
ALL `y`. With a `cens()` term and no exact event it warns "No exact
events were found ..." and uses all times. brms 2.23.1 and earlier
keep the old placement for old fits (`require_old_default("2.23.2")`);
frmtmb keeps no version switch (lane-env rule).

splines2 0.5.4 (user library) places its default internal knots at
type-7 quantiles of the `x` inside the boundary knots, and where these
repeat or reach a boundary knot it warns "Set equidistant internal
knots (found duplicated knots / on-boundary knots ...)" and spaces them
evenly between the boundary knots (`dev/cox-probe-splines2.R`,
`dev/cox-out/probe-splines2.txt`):

```
dup quantiles          knots 5.5 11 16.5   q7 1 1 8.75   WARN: Set equidistant internal knots (found duplicated knots from
quantile on lower bk   knots 11.5          q7 1          WARN: Set equidistant internal knots (found on-boundary knots from
quantile on upper bk   knots 11            q7 22         WARN: Set equidistant internal knots (found on-boundary knots from
x at bk ends           knots 7 14          q7 7 14
```

frmtmb 0.86.0 took quantiles of all times and had no such fallback.
With events only, ties make repeated quantiles far more likely, so the
"ties" design of the brief needs the fallback.

### Change

`extensions/frmtmb.survival/R/cox-family.R`:
- `fam_cox()`'s `aterm_data` passes `events = y[cens == 0]` (all `y`
  without a `cens()` term) to `bhaz_spec()`.
- New `bhaz_internal_knots()`: type-7 quantiles of the events,
  computed with splines2's own arithmetic (`bhaz_s2_quantile()`, fix
  round 1; it was `stats::quantile()` at first, see "Fix round 1"
  below); no event: all times, with a warning; repeated quantiles or
  one on a boundary knot: evenly spaced, with a warning; the knots are
  sorted. Every event lies inside
  the boundary knots, because `bhaz_spec()` refuses boundary knots that
  miss an observed time before it places internal knots.
- No warning where the internal knots are given (`knots =`) or there
  are none (`df = degree + intercept`). brms warns about absent events
  even when `knots =` is given; that warning has no subject there, so
  frmtmb does not copy it.
- Docs: `?cox` (description, `knots`), version mentions moved to brms
  2.24.0 where they were checked against 2.24.0's source
  (`.family_cox()` links, `cox(link)` with no `bhaz =`, `resp_bhaz()`
  identical by `diff` of the two trees). The compat row
  `bhaz() x cox` (`R/zzz.R`) now names brms 2.24.0 and the event-time
  knots.

### Basis against brms 2.24.0's standata()

`dev/cox-probe-basis.R`, logs `dev/cox-out/probe-basis-before.txt`
(rellib-r25) and `probe-basis-after.txt` (this lane). Seeds are in the
script. Columns: largest |difference| in the internal knots relative
to the largest knot, then `Zbhaz` and `Zcbhaz` in units of
`eps * max|ref|`.

| design | events/n | before: knots, Zbhaz, Zcbhaz | after |
|---|---|---|---|
| bhaz18 df6 | 146/200 | 0.0729, 1.92e+14, 1.77e+14 | 0, 1.85, 2.5 |
| bhaz18 knots+bk (given) | 146/200 | 0, 1, 2 | 0, 1, 2 |
| bhaz18 deg2 noint | 146/200 | 0.0991, 1.01e+15, 6.48e+14 | 0, 1.41, 2.5 |
| bhaz18 default | 146/200 | 0.236, 8.6e+14, 4.02e+14 | 0, 1.45, 3 |
| bhaz18 no cens | 146/200 | 0, 1.79, 3 | 0, 1.79, 3 |
| heavy default | 30/200 | 0.816, 2e+15, 1.11e+15 | 0, 1.3, 2.5 |
| heavy df8 | 30/200 | 0.395, 2.93e+15, 2.31e+15 | 0, 1.13, 2.5 |
| beyond df8 (brms's test data) | 80/100 | 109, 1.48e+15, 4.42e+15 | 0, 1.11, 3.5 |
| beyond default | 80/100 | 0.525, 1.54e+15, 7.92e+14 | 0, 1.74, 2 |
| ties default | 147/200 | 1, 2.27e+16, 7.23e+14 | 0, 1.47, 2 |
| ties df7 (quantiles repeat) | 147/200 | 0.826, 1.04e+16, 4.34e+15 | 0, 0.599, 1.5 |
| Boundary.knots c(0, 40) | 146/200 | 0.236, 8.6e+14, 4.02e+14 | 0, 1.45, 3 |
| Boundary.knots = range, 6-decimal times | 146/200 | not run | 0, 0.722, 3 |
| all censored (fallback) | 0/200 | 0, 1.37, 2.5 | 0, 1.37, 2.5 |

Before, "beyond df8" put a knot at 203.4597 among the censoring times
at 1000; brms 2.24.0 and the lane put 0.1263788 0.6396958 1.002416
1.844067. "ties df7": both put 3.98 7.75 11.52 (evenly spaced), and
both warn. "all censored": both warn and place 0.8844062.

Two designs still differ, by construction and not by this item:
- `mixed cens` (right, left and interval censoring): the internal
  knots agree (0.7905382), the upper boundary knot does not (brms
  14.52295, frmtmb 21.35736). frmtmb widens the default upper knot to
  the interval upper bounds (frmtmb.survival 0.3.0, documented in
  `?cox`); brms extrapolates there.
- `Boundary.knots` written as 17-digit literals at the data's range:
  brms reads the literal to 15 digits, a time falls outside its knots,
  and splines2 drops it from the quantiles (brms 0.7292036, frmtmb
  0.722256). Filed upstream as brms-59. With a range that 15 digits
  hold exactly, the two agree (row "6-decimal times").

`bhaz(gr = )`: frmtmb refuses a stratified baseline by name
(unchanged), so there is no basis to compare. brms 2.24.0 pools the
events of all strata for the one knot vector (`bhaz_basis()` reads
`y[cens == 0]` before the strata), so nothing in this item depends on
`gr`.

### Log likelihood at brms 2.24.0's draws

`dev/cox-probe-loglik.R`, logs `dev/cox-out/probe-loglik-after.txt` and
`probe-loglik-before.txt`. Formula `time | cens(cens) + bhaz(df = 8) ~
x`, brms fit with rstan, seed 1, 1 chain, 400 iterations (200 warmup),
kept in `dev/cox-out/brmsfit-<design>.rds` so both arms read the same
draws. frmtmb's value is `-fit$obj$fn()` at each draw's `b_Intercept`,
`b_x` and `sbhaz` (through `mo_coords()`), against the row sum of
brms's `log_lik()`. Control: `-fn(opt) - logLik(fit)` is 0 in all four
runs. 50 draws each.

| design | after: max abs diff, ratio | before: max abs diff, ratio |
|---|---|---|
| heavy (30 events of 200) | 5.68e-14, 7.79e-16 | 7.87, 0.108 |
| beyond (80 of 100) | 1.42e-13, 5.79e-16 | 58.9, 0.24 |

brms's log likelihood ranges over the draws: heavy -72.96 to -67.17,
beyond -245.52 to -237.04.

### Tests

`extensions/frmtmb.survival/tests/testthat/test-cox-bhaz.R`:
- "the default internal knots are quantiles of the event times" (no
  brms): knots equal `quantile(events)` and do not move when the
  censoring times move to 2000 (brms 2.24.0's own test), over 20 ulp
  perturbations of the times; no `cens()` term reads all times; left
  and interval censored rows are not events.
- "tied or absent events place the knots as brms does, and say so":
  the even spacing for repeated quantiles and for a quantile on a given
  boundary knot, the absent-event fallback, each warning required; and
  the absent cases (knots given, `df = 4`, ordinary data) do not warn.
- "the bhaz() basis equals brms 2.24.0's standata()" (renamed from
  2.23.0; `skip_if_not_installed("brms", "2.24.0")`): 12 designs, the
  knots and boundary knots to 4 eps of the boundary's scale, `Zbhaz`
  and `Zcbhaz` to 16 eps of their scale.

`extensions/frmtmb.survival/tests/testthat/test-cox.R`, "cox() matches
a hand-rolled M-spline PH likelihood exactly": its reference built the
basis with `bhaz_spec()` on all times, so it failed on the lane
(`pass=42 fail=3`, logLik off by 0.303706; first driver run). The
reference now writes brms 2.24.0's rule itself, one internal knot at
the median of the event times. Lane `pass=45 fail=0`
(`dev/cox-out/after-cox.txt`); rellib-r25 `pass=42 fail=3`
(`before-cox.txt`), so it pins the change a second way.

Seen to fail on rellib-r25 with brms 2.24.0
(`dev/cox-out/before-bhaz2.txt`): `RESULT test-cox-bhaz.R pass=222
fail=73 err=0`, 41 of the failures in the event-quantile test. The
original CI failure, the old test on rellib-r25
(`dev/cox-out/before-bhaz.txt`): `pass=141 fail=6`, the largest
`Zbhaz` difference 1.05626276133405 (CI's "off by up to 1.06"). On the
lane: `RESULT test-cox-bhaz.R pass=295 fail=0 err=0 skip=0 warn=0`
(`dev/cox-out/after-bhaz.txt`).

## Item 2. Basis stored with the response (MEDIUM): ALREADY MATCHED

brms 2.24.0 keeps the fitted basis for `standata(newdata)`, and so for
`log_lik()`, `loo()` and `kfold()` on new data, also for nl formulas;
brms 2.23.0 built it again on nl models. Run on brms 2.24.0
(`probe-loglik-after.txt`): `log_lik(newdata = rows 1:10)` equals
columns 1:10 of `log_lik()` exactly (0) on both designs, and
`standata(newdata)` carries the fitted knots.

frmtmb never builds a `cox()` basis from new data: the basis is
`aterm_data()` of `assemble_frame()`, which runs on the data a model is
fitted on, and every post-fit path reads `fit$frame$aterm_values`. Run
on both arms (`dev/cox-probe-newdata.R`, logs
`probe-newdata-{before,after}.txt`), for `time | cens(cens) + bhaz(df =
8) ~ x` and its `nl = TRUE` form `~ a0 + a1 * x`, with draws built by
hand around the estimates:
- frmtmb.sample `log_lik(draws, newdata = <fitted rows>)` (rows 1:10,
  c(85, 3, 90), 81:100) equals the fitted columns exactly (0), where
  the rows alone would have given other knots (0.18008 0.33101 0.78589
  1.019 for rows 1:10).
- Rows the fit did not see (censored rows given as events, or a new
  time) are refused: "log_lik() does not take newdata"
  (`dev/cox-probe-newcens.R`; also on a gaussian `cens()` and a
  `weights()` model).
- `loo(newdata = <fitted rows>)` runs on the same columns.
- `kfold()` is refused on fits and draws.
- `posterior_epred()` and `predict()` refuse a `cox()` mean;
  `posterior_linpred()` reads no basis.

So no path re-derives the knots, on 0.86.0 or now. The test the brief
asks for is in `extensions/frmtmb.sample/tests/testthat/test-cox-draws.R`
("log_lik() of fitted rows keeps the fit's baseline knots"): linear and
nl, three row sets, each equal to the fitted columns, equal to brms's
`log_lik_cox()` written out on the fit's basis to 64 eps, with the
guard's condition checked (the rows alone give other knots or none),
and new rows refused. It passes on rellib-r25 too, as it must where the
defect does not exist: `dev/cox-out/before-coxdraws.txt` `pass=32
fail=0`, `after-coxdraws.txt` `pass=32 fail=0`.

Found while probing, not in scope: `influence()`'s deletion refits do
place the knots again on the kept rows (0.7076669 on all rows, 0.7058677
without group 1; `dev/cox-probe-influence.R`, seed 5). Filed LOW in
`dev/test-backlog.md`; brms's `kfold()` refits do the same.

## Item 3. Names and claims

- `test-cox-bhaz.R`: header and two test names now say brms 2.24.0.
  "bhaz() reads argument names as brms 2.24.0 reads them" rests on
  `dev/bhaz-brms-partial.R` (run on 2.23.0); `resp_bhaz()` is identical
  in the two trees and splines2 did not change, so the reading is the
  same.
- `?cox`, the compat row and NEWS as above. No vignette, README or
  other test of frmtmb.survival states where the default knots go
  (searched for "knot" and "quantile"). Core has no `cox()` path
  (`test-cox-home.R` refuses by name), and no core doc places cox
  knots.
- frmtmb.sample's `test-cox-draws.R` header still says "the same script
  compares the draws with brms 2.23.0's": a record of a past run, left
  as it is.

## brms 2.24.0 tests in this area (diff -r of the two trees' tests/)

Three new tests in `tests/testthat/tests.standata.R`, none in 2.23.0:
"cox baseline hazard knots are based on event times only", "cox
baseline hazard basis is fixed after model fitting" and "cox baseline
hazard basis stored by brms 2.23.0 is still used". No cox or bhaz row
is in any `dev/brmsport-*.tsv`, so no ledger row flips here; the
consolidation regenerates the ledger against 2.24.0 and meets these
three. The first two are what the lane's tests assert in frmtmb's
terms; the third is about brms's old fit objects and has no frmtmb
counterpart.

## Not done, and why

- `valid_y`'s "fewer distinct event times" message counts all times:
  filed LOW (wording, and `test-cox.R:191` matches it).
- The interval-censoring upper boundary knot still differs from brms by
  design (frmtmb.survival 0.3.0).
- No version switch for fits made by older frmtmb: no existing users.

## Bump and floor

- frmtmb.survival: minor (behavior change marked BREAKING in NEWS).
- frmtmb.sample: tests only, no code change.
- frmtmb core: changed in fix round 1 (`refit()` rebuilds a family's
  `aterm_data`, and `frmtmb_family()` documents the contract). It fixes
  a silent wrong value and adds to the extension contract, so I
  suggest a minor bump; patch would also do. No BREAKING entry.
- Tests that compare with brms skip below brms 2.24.0
  (`skip_if_not_installed("brms", "2.24.0")`); no Suggests floor is
  needed. Run under brms 2.23.0 in the driver (arm "b223").

## Decision recorded

The splines2 even-spacing fallback for repeated quantiles is accepted
as brms parity (main, 2026-12-03): it is what brms 2.24.0 fits. It is
documented in `?cox` (`knots`) and NEWS. Its warning fires only when the
fallback is taken: `test-cox-bhaz.R` requires the warning on the tied
design and on a quantile at a given boundary knot. It asserts no
warning on given knots, on `df = 4` (no internal knot) and on ordinary
data.

## Runs

Driver `dev/cox-driver.sh`. The first run found `test-cox.R` failing
(above). I stopped that run (my own processes only) and restarted it
after the fix. The block below is the second run's log, filtered by
grep (`RESULT`, `SESSION`, `Status` and the `DETAIL FAIL` lines), not
typed:

- A: one file per process, lane build. Arm `b223` is brms 2.23.0, arm
  `before` is rellib-r25.
- B: whole suites in one session, three orders.
- C: OpenBLAS 0.3.26 with LAPACK, 4 threads.
- D: `R CMD check --as-cran` in `dev/cox-check/`, with `R_LIBS` = lane
  library, uplib-r87, rellib-r25, user library, and `NOT_CRAN=true`.

Not this lane's:
- `test-guardrail1.R`'s one failure is "frmtmb's brms vocabulary is
  brms 2.23.0's ... Absent: ordbeta". Lane ordbeta owns it.
- frmtmb.sample's one failure, in all three sessions and in its R CMD
  check ERROR (`[ FAIL 1 | WARN 0 | SKIP 5 | PASS 4620 ]`), is
  `test-draws-spellings.R:306` (`posterior_predict()`'s `output`
  argument, brms 2.24.0). Lane ppout owns it.

Every frmtmb.sample LEAK line is tagged; the one naming
`test-cox-draws.R` is "[with load of frmtmb.survival]". frmtmb.survival
has no LEAK line. Both packages' NOTE is "Skipping checking math
rendering: package 'V8' unavailable", the expected one.

OpenBLAS 0.3.32 was not run. WITHDRAWN: this paragraph said "The
fallback tests exact equality of quantiles of exactly tied values, so
no rounding decides a branch". That holds for R's `quantile()` only.
On brms's side splines2's arithmetic decides it by an ulp. The review
found it (H1, `dev/reviews/2026-12-03-cox.md`); see "Fix round 1". The
branch is decided by exact arithmetic on the data (interpolation and a
comparison, no BLAS), so the OpenBLAS arm cannot move it.
`dev/ciharden-out/` and `dev/cox-check/` were deleted after the run.

Driver log, filtered:

```
A after frmtmb--test-aterm-option: RESULT test-aterm-option.R pass=19 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-brms-families: RESULT test-brms-families.R pass=1280 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-compat-extensions: RESULT test-compat-extensions.R pass=2 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-cox-home: RESULT test-cox-home.R pass=8 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-curve-check: RESULT test-curve-check.R pass=8 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-extension-home-mixed: RESULT test-extension-home-mixed.R pass=363 fail=0 err=0 skip=0 war
A after frmtmb--test-extension-home: RESULT test-extension-home.R pass=31 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-famgaps: RESULT test-famgaps.R pass=65 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-guardrail1: RESULT test-guardrail1.R pass=41 fail=1 err=0 skip=0 warn=0
A after frmtmb--test-hurdle-nb-zoib: RESULT test-hurdle-nb-zoib.R pass=89 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-mv-gaps: RESULT test-mv-gaps.R pass=67 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-simplex-pars: RESULT test-simplex-pars.R pass=76 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-simulate-density: RESULT test-simulate-density.R pass=630 fail=0 err=0 skip=0 warn=0
A after frmtmb--test-update-pool: RESULT test-update-pool.R pass=21 fail=0 err=0 skip=0 warn=0
A after frmtmb.sample--test-cox-draws: RESULT test-cox-draws.R pass=32 fail=0 err=0 skip=0 warn=0
A after frmtmb.sample--test-simplex-family-notes: RESULT test-simplex-family-notes.R pass=4 fail=0 err=0 skip=
A after frmtmb.sample--test-simulators: RESULT test-simulators.R pass=55 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-bracket-access: RESULT test-bracket-access.R pass=1 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-conditions-census: RESULT test-conditions-census.R pass=11 fail=0 err=0 skip=0 w
A after frmtmb.survival--test-conditions: RESULT test-conditions.R pass=5 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-cox-bhaz: RESULT test-cox-bhaz.R pass=295 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-cox-bounds: RESULT test-cox-bounds.R pass=19 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-cox-chart: RESULT test-cox-chart.R pass=15 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-cox-home: RESULT test-cox-home.R pass=12 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-cox-links: RESULT test-cox-links.R pass=31 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-cox: RESULT test-cox.R pass=45 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-frailty: RESULT test-frailty.R pass=30 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-message-uniqueness: RESULT test-message-uniqueness.R pass=4 fail=0 err=0 skip=0 
A after frmtmb.survival--test-no-reach: RESULT test-no-reach.R pass=3 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-royston-parmar: RESULT test-royston-parmar.R pass=71 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-rp-floored: RESULT test-rp-floored.R pass=81 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-rp-surface: RESULT test-rp-surface.R pass=44 fail=0 err=0 skip=0 warn=0
A after frmtmb.survival--test-saved-fits: RESULT test-saved-fits.R pass=56 fail=0 err=0 skip=0 warn=0
A b223 frmtmb.survival--test-cox-bhaz: RESULT test-cox-bhaz.R pass=223 fail=0 err=0 skip=1 warn=0
A before frmtmb.sample--test-cox-draws: RESULT test-cox-draws.R pass=32 fail=0 err=0 skip=0 warn=0
B-frmtmb.sample--forward: SESSION frmtmb.sample forward files=92/92 pass=4670 fail=1 err=0 skip=1 warn=0
DETAIL FAIL test-draws-spellings.R [ten brms-facing methods take brms's arguments in brms's order] Expected `b
B-frmtmb.sample--preload: SESSION frmtmb.sample preload files=92/92 pass=4670 fail=1 err=0 skip=1 warn=0
DETAIL FAIL test-draws-spellings.R [ten brms-facing methods take brms's arguments in brms's order] Expected `b
B-frmtmb.sample--reverse: SESSION frmtmb.sample reverse files=92/92 pass=4670 fail=1 err=0 skip=1 warn=0
DETAIL FAIL test-draws-spellings.R [ten brms-facing methods take brms's arguments in brms's order] Expected `b
B-frmtmb.survival--forward: SESSION frmtmb.survival forward files=16/16 pass=723 fail=0 err=0 skip=0 warn=0
B-frmtmb.survival--preload: SESSION frmtmb.survival preload files=16/16 pass=723 fail=0 err=0 skip=0 warn=0
B-frmtmb.survival--reverse: SESSION frmtmb.survival reverse files=16/16 pass=723 fail=0 err=0 skip=0 warn=0
C-frmtmb.sample--test-cox-draws: RESULT test-cox-draws.R pass=32 fail=0 err=0 skip=0 warn=0
C-frmtmb.survival--test-cox-bhaz: RESULT test-cox-bhaz.R pass=295 fail=0 err=0 skip=0 warn=0
C-frmtmb.survival--test-cox-bounds: RESULT test-cox-bounds.R pass=19 fail=0 err=0 skip=0 warn=0
C-frmtmb.survival--test-cox: RESULT test-cox.R pass=45 fail=0 err=0 skip=0 warn=0
frmtmb.survival: Status: 1 NOTE
frmtmb.sample: Status: 1 ERROR, 1 NOTE
```

## Fix round 1 (review `dev/reviews/2026-12-03-cox.md`, verdict FIX)

The record of each finding, with numbers, is
`dev/reviews/2026-12-03-cox-fix.md`. In short:

- H1: the even-spacing branch is now decided with splines2 0.5.4's own
  quantile arithmetic (`bhaz_s2_quantile()`), and the knots are sorted.
  On the review's 4000-design search, the new build and splines2 have
  0 differing knots and 0 differing branches (sorted comparison,
  `dev/cox-probe-ties2-sorted.R`). The first rule had 130 differing
  knots and 49 differing branches. The two failing designs are now in
  the brms parity test. A new no-brms test against
  `splines2::mSpline()` fails 7 times on the first rule
  (`dev/cox-probe-oldrule-test.R`). Earlier sections of this file that
  said "R's quantile" or "no rounding decides a branch" are corrected
  or withdrawn in place.
- H2: `refit()` kept a family's response data from the old response
  (silent wrong value on 0.86.0: cox b_x 0.5125 against 0.1240; gddm
  logLik -19.03 against -24.21). A core hook in `refit()` now calls
  `aterm_data()` again with the fit's values in reach. cox() keeps the
  fit's knots. Filed HIGH with a CLOSED line, plus a MEDIUM item for a
  frmtmb.eam test.
- L1, L2, L3: done as asked.

## Consolidation

- frmtmb.eam's `Depends: frmtmb (>= 0.84.0)` must rise to the frmtmb
  version that carries the new `refit()` (the core hunk in
  `R/sugar.R`). Its new test `test-gddm-refit.R` fails on any earlier
  core: on rellib-r25 it fails 2 of 4. The lane did not edit
  DESCRIPTION; the release sets the number. frmtmb.survival's
  `refit()` test needs the same core, so its floor
  (`frmtmb (>= 0.85.0)`) must rise with it.
- NEWS: core, frmtmb.survival and frmtmb.eam each have a BREAKING
  `refit()` bullet, and frmtmb.survival has two BREAKING knot bullets.
  These were rewritten after the short check (N1 to N3,
  `dev/reviews/2026-12-03-cox.md`). The core bullet names only `cox()`
  and `gddm()`: 0.86.0's `wiener()` interval refit already matched a
  fresh fit (-314.360576263).
