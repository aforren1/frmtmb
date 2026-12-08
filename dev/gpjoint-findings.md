# Lane gpjoint, round of 2026-12-05

Branch `wt-r88-gpjoint`, worktree `frmtmb-wt-gpjoint`, base 259949fc
(frmtmb 0.87.1). Library `wt-gpjoint-lib`. Arms: "base" = `rellib-r27`
(frmtmb 0.87.1, brms 2.24.0); "lane" = `wt-gpjoint-lib` then
`rellib-r27`; "off" = the lane build with 259949fc's
`gp_marginal_cov()`, `gp_marginal_joint()` and `gp_marginal_joint_max()`
injected into its namespace (`dev/gpjoint-fgrid.R`), which is 0.87.1's
start (checked below: equal to the base build's own logLik on every
row). Scripts are `dev/gpjoint-*.R` and `.sh`; logs are in
`dev/gpjoint-out/` (local, gitignored). Lane gpby's scripts, removed at
259949fc, were read from c5198119 (`git show c5198119:<path>`).
Nothing is committed.

STATUS: done after fix round 1 (review
`dev/reviews/2026-12-06-gpjoint.md`, FIX). The final build is install10
(the profile stop of item 3 withdrawn, the working start kept beside an
approximate field); its runs are `dev/gpjoint-final6.sh` (08:03 to
12:33), recorded in "Fix round 1" at the end, which supersedes the
earlier numbers below where they differ. The earlier runs (final2 to
final5, on install6 to install8) are kept as the record of how the
round got here. The Rd files of the last text edit (man/frmtmb-gp.Rd,
man/refit.Rd, man/frm_bootstrap.Rd) were edited by hand to the roxygen
text, with no R run allowed; consolidation's roxygenise must leave them
unchanged.

## Item 1: backlog "Fits with two or more exact gp() blocks still stop silently short" (HIGH)

### The grid, rebuilt

`dev/gpjoint-data.R` draws the 660 rows exactly as lane gpby's
`dev/gpby-r87-mgrid.R` did (c5198119): set `rv` (seed 91000 + 37 seed +
n, 11 classes, seeds 1 to 4, n 40 and 80), set `lane` (seed 74000 + 31
seed + n, 5 classes, seeds 1 to 4, n 40 and 80; `byc` and `twoc` also at
n 160, seeds 1 and 2). `dev/gpjoint-grid.R base` fits each row on
rellib-r27 and the reference: the best of theta starts per gp() block
(set `lane` at n 40 and 80: sd 0.3 and 3 by length scale 0.1, 0.3, 1, 3,
8, as `dev/gpby-r87-scope.R`; otherwise length scale 0.1 to 8 at sd 1,
and 15 pairs for `iso = FALSE`, as `dev/gpby-r87-mgrid.R`). Logs
`grid-base-rv.log`, `grid-base-lane.log`, `grid-base-n160.log`.

The base reproduces the record's worst rows to the printed digit, e.g.
`byiso wig 80 4` -96.853511 against -70.956040 (25.897) and `bymix two 80
4` -49.050502 against -34.983492 (14.067). On my references the base has
59 silently short fits (the record, against lane gpby's references, 62);
by class `byiso` 13, `pby3` 12, `bymix` 9, `zby` 6, `gamby` 5, `bernby`
3, `byp` 3, `by` 2, and 1 each in `byc`, `by3`, `by3u`, `binby`; `pois2`
2.

### Mechanisms (`dev/gpjoint-probe.R`, `probe1.log`; `dev/gpjoint-hsgp.R`,
`hsgp1.log`)

- `byiso` (`gp(x, x2, by = g, iso = FALSE)`): the fit ends at the
  marginal start, and the marginal at the reference is the reference:
  the start never reached it. Both sweeps set every length scale of a
  block to one value (`gp_marginal_theta()`), so no cell holds a field
  rough in x and flat in x2, which is the maximum (row `wig 80 4`:
  length scales 0.19 in x and e^11.7 in x2 for both levels).
- `zby` (`gp(x2) + gp(x, by = g)`): the same in another form. The joint
  sweep moves every block at one share of its distance, so the smooth
  `gp(x2)` and the rough levels move together; the one-block sweep
  holds the others long. Row `two 80 4`: the fit has level a's length
  scale 0.90, the maximum 0.21.
- `bymix` (`gp(x, by = g) + gp(x2, k = 10)`): no marginal at all. The
  approximate block's `vcov()` calls `as.numeric()`, which fails on the
  tape ("Invalid argument to 'advector'"), the error threw the marginal
  away (`gp_marginal_max()` returned NULL), and the fit took the working
  response's start, which leaves the approximate field out of its
  marginal, so its noise is inflated and every exact field starts long.
- The other families (`pby3`, `bernby`, `gamby`, `byp`, `binby`,
  `pois2`): `dev/gpjoint-white.R` (`white1.log`) refits each short row's
  reference and reads its exact blocks' length scales against
  `gp_relin_ls_min` (0.5) of the median nearest-neighbor gap. Of the 12
  silent `pby3` shorts, 11 references are below it (white-noise fields,
  ratio 0.017 to 0.437); the bernoulli references warn
  `frmtmb_gp_laplace` (2 of the 3 also white); `byp` 2 of 3 white;
  `binby` 1 of 1 white; `gamby` 1 of 5 white. A white-noise field's
  higher Laplace value is the regime gp_relin_regular() refuses on
  purpose, not a maximum the start missed. The regular references left:
  `pby3 wig 80 3` (2.28), `gamby` 4 (0.03 to 0.69), `pois2` 2 (0.51,
  0.15), `byp step 80 3` (0.12). The change reaches these classes'
  working start too; it moved none of them (below).
- The `step` curve rows (`by step 80 2` 7.30, `byc step 80 4` 4.09,
  `by3u step 40 4` 4.27, `zby step 40 3` 6.02, `byiso step 80 3` 5.26)
  are the step curve's own short stops, which lane gpby found the
  single gp() has too; no sweep variant below moved them.

### The change (R/gp-start.R)

1. `gp_marginal_cov()` builds an approximate block's covariance from
   `hsgp_sds()` (`Zb diag(sd)`, then its cross product), which the tape
   takes, so the marginal holds `gp()` with `k =` beside exact blocks.
2. `gp_marginal_joint()` keeps 0.87.1's joint sweep (every block at
   `d / 2^k`, the best cell of each of the 3 best steps) and adds a
   second sweep from the best step: one unit at a time over the same 11
   shares, the others held, each unit once. Units: every length scale of
   one written term (`gp_brms$term`; the levels of a by-term together),
   then, for a term with several levels, every length scale of one
   level. A length scale of an `iso = FALSE` block is its own unit, at
   its own coordinate's largest distance. It runs where the model has
   two or more exact length scales, so also on one `iso = FALSE` block.
3. `gp_marginal_joint_max()` returns the best descended maximum of each
   sweep separately (where higher than the base start's), each a second
   start. Kept together (best of both), the second sweep's higher
   marginal maximum descended to -98.61 on `byiso mix 80 4` where 0.87.1's
   joint start reached -73.98; 3 rows moved down (v1 lane run,
   `v1/grid-lane-rv.log`). With each sweep's maximum its own start, no row
   moved down.
4. `gp_hsgp_ridge_back()`: below the spacing its basis resolves, an
   approximate field's sd and length scale trade along a flat ridge
   (every basis sd is about `sd * prod(ls)^(1/2)` times a constant). The
   marginal's descent ran out on it (log sd 799, 2300) and the fit stayed
   there; its standard errors failed ("building the Hessian at the
   optimum failed ('to' must be a finite number)") and it gained
   `frmtmb_gp_basis` on 5 of 40 `hsmix` rows that did not move
   (`fgrid-ctrl` v2, `look2.log`). The start now moves such a block back
   along the ridge to `gp_basis_white_frac` of the spacing; after it
   `hsmix` changes no warning on a row that does not move
   (`fgrid-hs5.log`).
5. `gp_marginal_outer_gr()` returns NULL beside an approximate block:
   with change 1 its gradient would have been used there, and on `hsmix
   mix 80 1` it moved a standard error by 9.091e-05 relative against the
   z tape, and on `hsmix mix 40 1` the Hessian's differences failed
   (`se0.log`). The z tape keeps the job there, as in 0.87.1.

Variants measured and not taken (`dev/gpjoint-var.R`, `var2.log`, 24
gaussian rows short on base or v2): the unit sweep twice, every unit's
best cell descended, and the unit sweep from each of the 3 best joint
steps. Together they moved 2 of the 17 rows still short (`byiso mix 40
3` 1.75 and `byiso step 80 4` 0.04) and none of the `step` rows.

### Results on the grid (final2, install6)

`dev/gpjoint-fgrid.R` (off and lane in one process, order alternating
by row; logs `fgrid-a.log`, `fgrid-b.log`), summed by
`dev/gpjoint-sum.R` (`fgrid-sum-final.txt`) and checked by
`dev/gpjoint-check.R`:

    BASECHECK off equals the base build's own log on 659 of 660 rows
    SUM ALL          off    rows 660 | short  65 silent  59 worst   25.897 | up   0 down  0 | warn/code changed  0 (not up  0) | wall  1093.7 ratio 1.000
    SUM ALL          lane   rows 660 | short  49 silent  42 worst    7.303 | up  20 down  1 | warn/code changed  8 (not up  6) | wall  1383.0 ratio 1.264
    SILENT off    | > 1: 36 | > 5: 17 | > 10: 6 | > 20: 2 | worst 25.897
    SILENT lane   | > 1: 21 | > 5: 6 | > 10: 0 | > 20: 0 | worst 7.303
    NOTUP rows 640 | largest relative difference 2.540e-04 | warning or code changed 6

The one BASEDIFF row is `lane by step 80 4` (off -36.53122 against the
base build's -35.29762): both arms there ran the profile start with the
stop at 10, which is not 0.87.1's ladder (item 3). With the stop at 20
the row reads -35.297625 again (`steps1.log`); final3's `fgrid-prof.log`
reruns the 120 rows the profile start runs on.

By class (silent off -> lane; wall lane/off): `byiso` 13 -> 7 (worst
25.90 -> 5.26; 1.566), `bymix` 9 -> 0 (14.07 -> 0; 1.151), `zby` 6 -> 4
(9.89 -> 6.02; 1.370); every other class unchanged in count (wall 1.165
to 1.398). The one row lower: `bymix wig 40 2`, -45.80934 against
-45.79770 (0.012), now code 1 with `frmtmb_conv_code`,
`frmtmb_conv_gradient`, `frmtmb_gp_nugget`, `frmtmb_gp_basis` (the off
arm: code 0, `frmtmb_warning`). Warning or code changes on rows that did
not move up (all at the nugget, sigma's log between -10 and -15,
`look1.log`): `by3 wig 40 1` gains `frmtmb_gp_nugget` at the same value
(-30.12811156 both; log sigma -11.65 off, -15.29 lane); `bymix wig 40
1` c0 -> c1 (`frmtmb_conv_code`, `frmtmb_gp_basis`); `bymix wig 40 3`
loses `frmtmb_gp_nugget` (c1 both); `bymix wig 40 4` c0 -> c1; `zby wig
40 4` c0 -> c1 (-39.36377 -> -39.36375).

Control classes the change reaches (`grid-base-ctrl.log`,
`fgrid-ctrl.log`, final2):

    SUM rv:aniso1    off    rows  40 | short   8 silent   7 worst   14.221
    SUM rv:aniso1    lane   rows  40 | short   4 silent   3 worst    3.141 | up   4 down  0 | warn/code changed  0 | ratio 1.482
    SUM rv:hsmix     off    rows  40 | short   2 silent   2 worst   29.843
    SUM rv:hsmix     lane   rows  40 | short   0 silent   0 worst    0.000 | up   2 down  0 | warn/code changed  0 | ratio 0.889
    BASECHECK off equals the base build's own log on 80 of 80 rows
    NOTUP rows 74 | largest relative difference 1.604e-10 | warning or code changed 0

So on every row that did not move, outside the 5 nugget rows above,
the lane's value equals 0.87.1's to 1.6e-10 relative (grid: 2.5e-4 on
`bymix wig 40 2` and 5.6e-7 on three nugget rows).

Roundings (`dev/gpjoint-ulp.R lane`, `ulp-lane.log`, y * (1 + 2e-15 k),
k 0 to 20, the new tests' assertions): `ULPSUM lane byiso pass 21 of
21`, `zby 21 of 21`, `bymix 21 of 21`, `refit 21 of 21`.

Tests seen failing on rellib-r27 (`t-gpby-base.log`): `RESULT
test-gp-by.R pass=72 fail=5 err=0 skip=3`: "an iso = FALSE by-term
finds each coordinate's length scale" -96.9 < -71.0 (25.9) on k 0, 7
and 13; "two terms of different roughness find their length scales"
-46.0 < -36.1 (9.9); "an approximate gp() beside gp(x, by = g) is in
the marginal" -49.1 < -35.0 (14.1). test-gp-start.R's agreement test
gains the spec `y ~ gp(x) + gp(z, k = 10)` (coverage of change 1, not a
pin: on numbers the base's `vcov()` works).

## Item 2: backlog "refit() does not run the gp() profile start" (LOW)

`refit()` now passes `gp_relin = is.null(start)` to `fit_assembled()`
(R/sugar.R), which hands it to `gp_start_scan()` as `relin` (R/fit.R; the
default is the old rule, `gp_body && announce_start && cold_start`). So
a refit reads the gp() field again at its optimum (the body, the mean's
working marginal, the profile start), as the user's cold fit does.
`influence()`, anova()'s ML refit, the autoscale pre-fit and
`frm_allfit()` keep the old rule.

`dev/gpjoint-refit.R` (lane gp's review script with my libraries;
gsigma rows, n 40 and 80, seeds 1 to 10, 100 rows; y2 = f(x) + 0.02
N(0, 1) drawn after the data):

- base (`refit-base.log`): REFSHORT 2 of 100, `step 40 1` 25.140293
  against 31.769915 (6.630), `step 80 7` 50.165074 against 51.461374
  (1.296), both code 0 and silent; COLDSHORT 1 (`step 40 2`, the cold fit
  9.980858 against the refit's 12.169095). The record's numbers.
- lane (v2, `v2/refit-lane.log`; final2, `refit-lane.log`, 100 REFIT
  lines): REFSHORT 0 of 100; COLDSHORT 1, the same row (a cold fit's
  short stop, not the refit's). final3 reruns it with the stop at 20
  (`refit-lane3.log`).

Test: test-gp-profile.R "refit() reads the profile start, as a cold fit
does". Seen failing on rellib-r27 (`t-gpprof-base.log`): "Actual
comparison: 25.1 < 31.8 | Difference: -6.6 < 0", `RESULT
test-gp-profile.R pass=18 fail=1`.

## Item 3: backlog "Cut the cost of the gp() profile start on classes that are not gaussian" (MEDIUM), with the LOW "Where the Gamma profile start's time goes"

### Measured first (`dev/gpjoint-cost.R`, `dev/gpjoint-costsum.R`)

An instrumented copy of the build's `gp_profile_relin()` logs every
ladder step (iterations, evaluations, the step's value against the fit),
beside `gp_profile_applies()` mocked FALSE, in one process, order
alternating by row. Lane build (v2, ladder unchanged from 0.87.1):

    COSTSUM gsigma 40 rows 50 | wall copy 29.40 off 16.28 ratio 1.806 | prof 11.41 (0.388 of copy) | evals 5534
    COSTSUM gsigma 80 rows 50 | wall copy 104.33 off 50.54 ratio 2.064 | prof 53.87 (0.516 of copy) | evals 6411
    COSTSUM gsigma 160 rows 50 | wall copy 570.30 off 227.03 ratio 2.512 | prof 338.74 (0.594 of copy) | evals 7338
    COSTSUM sz 40 rows 50 | wall copy 154.49 off 66.26 ratio 2.332 | prof 83.80 (0.542 of copy) | evals 6796
    COSTSUM sz 80 rows 50 | wall copy 521.30 off 276.39 ratio 1.886 | prof 246.17 (0.472 of copy) | evals 6277
    COSTSUM gamma 40 rows 20 | wall copy 20.96 off 7.49 ratio 2.798 | prof 12.31 (0.587 of copy) | evals 2191
    COSTSUM gamma 80 rows 20 | wall copy 92.00 off 25.45 ratio 3.615 | prof 66.93 (0.728 of copy) | evals 2437

The Gamma evaluations reproduce lane gpby's record exactly (4628: first
steps 1866, later 2762, down past the 6th 534). The ladder moved 11 fits
up: the 7 gsigma rows of the record, `sz step 40 1`, and Gamma `two 40
2`, `two 40 3`, `two 80 3`, at the record's values.

Where the time goes: a direction that finds nothing runs on far below
the fit (Gamma `mix 80 1`: -6.0, -48.9 up; -7.0, -25.5, ..., -152.8
down). Before the step that read above the fit, no step of the 11 moved
rows was more than 5.717 below it (Gamma `two 40 3`, at d5). Rules,
simulated from the step logs:

    CAP down 6 | moved rows still found 11 | evals cut 4693 of 36984 (0.127)
    DROP M 5 | moved rows still found 9 of 11 | evals cut 18328 of 36984 (0.496)
    DROP M 8 | moved rows still found 11 of 11 | evals cut 17332 of 36984 (0.469)
    DROP M 10 | moved rows still found 11 of 11 | evals cut 16546 of 36984 (0.447)
    DROP M 20 | moved rows still found 11 of 11 | evals cut 13513 of 36984 (0.365)

### The change, first at 10 and then at 20 (WITHDRAWN in fix round 1)

The review found rows of `bf(y ~ gp(x), sigma ~ z)` at low noise where
a capped step read 22.07 below the fit and the next 19.41 above it, so
the stop at 20 left fits 23.63 and 9.98 short that 0.87.1 fits. The stop
is removed and `gp_profile_relin()` is 259949fc's ("Fix round 1"). What
follows is the record of the measurement.

`gp_profile_drop`: a ladder direction ends at its first step more than
`gp_profile_drop` below the fit (in log-likelihood). The cap of 6 down
steps (lane gpby's suggestion) cuts 0.127 and is not taken.

At 10 (install6, final2): `dev/gpjoint-cost2.R` (three arms in one
process, order rotated: the build, the same with `gp_profile_drop = Inf`
= 0.87.1's ladder, and the start off; `m10/cost2-*.log`,
`dev/gpjoint-cost2sum.R`):

    COST2CLASS gamma rows 40 | ratio copy 2.565 nodrop 3.535
    COST2CLASS sz rows 100 | ratio copy 1.537 nodrop 1.998
    COST2CLASS gsigma rows 150 | ratio copy 1.631 nodrop 2.364
    COST2 rows 290 | copy and nodrop apart on 0

and all 11 moved fits kept. But the 660-row grid's `lane by step 80 4`
(`y ~ g + gp(x, by = g), sigma ~ z`) ended 1.23 lower (-36.531224
against -35.297625) on both of final2's arms. Its ladder
(`dev/gpjoint-steps.R`, `steps1.log`):

    STEPS lane by step 80 4 drop 10 | ll -36.531224 | steps u1 d-2.6292 u2 d-8.3356 d1 d-3.6909 d2 d-10.3368
    STEPS lane by step 80 4 drop 20 | ll -35.297625 | steps ... d2 d-10.3368 d3 d0.4000 ...
    STEPS lane by step 80 4 drop Inf | ll -35.297625 | (as drop 20, on to d4 -52.8140)

A capped step (5 iterations) reads a log-likelihood below its profile,
so a step 10.34 below the fit was followed by one 0.40 above it: the
rule is measured, not proved. The stop is 20 (install7), 1.93 times the
deepest dip measured before a find; on the step logs it cuts 0.365 of
the evaluations of the 290 cost rows.

At 20 (install7, final3; `cost2-*.log`, `dev/gpjoint-cost2sum.R`):

    COST2SUM gamma 40 rows 20 | ratio copy 2.491 nodrop 2.687 | prof copy 9.02 nodrop 12.14 (0.743)
    COST2SUM gamma 80 rows 20 | ratio copy 2.622 nodrop 3.601 | prof copy 41.46 nodrop 64.89 (0.639)
    COST2SUM sz 40 rows 50 | ratio copy 2.113 nodrop 2.287 | prof copy 67.85 nodrop 79.30 (0.856)
    COST2SUM sz 80 rows 50 | ratio copy 1.494 nodrop 1.909 | prof copy 128.28 nodrop 238.39 (0.538)
    COST2SUM gsigma 40 rows 50 | ratio copy 1.641 nodrop 1.766 | prof copy 7.68 nodrop 10.00 (0.768)
    COST2SUM gsigma 80 rows 50 | ratio copy 1.628 nodrop 2.168 | prof copy 29.17 nodrop 53.81 (0.542)
    COST2SUM gsigma 160 rows 50 | ratio copy 1.680 nodrop 2.481 | prof copy 150.44 nodrop 327.02 (0.460)
    COST2CLASS gamma rows 40 | ratio copy 2.593 nodrop 3.401
    COST2CLASS sz rows 100 | ratio copy 1.614 nodrop 1.982
    COST2CLASS gsigma rows 150 | ratio copy 1.669 nodrop 2.392
    COST2 rows 290 | copy and nodrop apart on 0

Every moved fit is kept at its value (the 11 MOVED lines, copy =
nodrop). The 120 grid rows the profile start runs on (`lane by`, `lane
two`, `rv gamby`; `fgrid-prof.log`): `BASECHECK off equals the base
build's own log on 120 of 120 rows`, `NOTUP rows 120 | largest relative
difference 0.000e+00 | warning or code changed 0`, no row up or down;
`lane by step 80 4` reads -35.297625, the base's value. Refit on
install7 (`refit-lane3.log`, 100 REFIT lines): REFSHORT 0; COLDSHORT 1
(`step 40 2`, as before).

Cost of the profile start over the fit with it off: Gamma `shape ~ z`
3.40 -> 2.59 (n 40 2.69 -> 2.49, n 80 3.60 -> 2.62); gsigma 2.39 ->
1.67; `sigma ~ s(z)` 1.98 -> 1.61. The record's Gamma figure (3.1 at n
40, 4.0 at n 80 on 0.85.0) is the item's; the user accepted up to 3.57
on 0.84.0.

## Final runs (`dev/gpjoint-final4.sh`, install8, 22:13 to 05:10)

Log `dev/gpjoint-out/final4-driver.log`. Every per-file log's `lib:`
line shows frmtmb 0.87.1 from `wt-gpjoint-lib`, and the extensions from
`rellib-r27` (no extension changed).

- Suites, one file per process, `NOT_CRAN=true`
  (`dev/release/gpjsuite.log`, `GPJSUITE ran 579 of 579`), summed per
  package from the RESULT lines:

      frmtmb           pass 29899 fail 2 err 0 skip 253 warn 0
      frmtmb.coupling  pass 551   fail 0 err 0 skip 5   warn 0
      frmtmb.eam       pass 1859  fail 0 err 0 skip 5   warn 0
      frmtmb.latent    pass 704   fail 0 err 0 skip 2   warn 0
      frmtmb.learn     pass 474   fail 0 err 0 skip 13  warn 0
      frmtmb.ode       pass 549   fail 0 err 0 skip 1   warn 0
      frmtmb.sample    pass 4397  fail 0 err 0 skip 18  warn 0
      frmtmb.spatial   pass 551   fail 0 err 0 skip 6   warn 0
      frmtmb.survival  pass 833   fail 0 err 0 skip 0   warn 0

  The 2 core failures: test-codemeta.R (codemeta.json says 0.87.0 at
  259949fc, `git show 259949fc:codemeta.json`; pre-existing, not mine)
  and test-gp-start.R:823, MINE: "the body is linearized again only for
  its field, with no start" asserted that `refit()` does not run
  gp_body_relin(), which item 2 changes on purpose. The test now asserts
  that it does, and that a caller's `start` to `refit()` turns it off
  (`dev/gpjoint-final5.sh`, below).
- Gated tier, core's 17 `test-*gp*.R` with `FRMTMB_BRMS_FIT_TESTS=true`
  (`dev/release/gpjgated.log`, `GPJGATED ran 17 of 17`): every file fail
  0, err 0, skip 0, warn 0 except test-gp-start.R (the same failure).
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32, the same on both:
  test-gp-by.R pass 77 skip 3 (the gated blocks); test-gp-profile.R 19;
  test-gp-ar-start.R 49; test-gp-start.R 252 with the same 1 failure;
  `ULPSUM lane byiso/zby/bymix/refit pass 21 of 21` each.
  `dev/ciharden-out/` removed.
- Sessions, all nine suites in three orders (`dev/release/gpjsess.log`,
  `GPJSESS ran 27 of 27`): fail 2 in each core session (the two above),
  0 elsewhere, warn 0 everywhere. 70 LEAK lines, all 70 tagged `[with
  load of ...]` or `[extension session state]`; none untagged.
- R CMD check --as-cran of core (`dev/gpjoint-check/check.log`): Status:
  1 ERROR, 1 NOTE. The ERROR is the tests: `[ FAIL 1 | WARN 0 | SKIP 656
  | PASS 23305 ]`, the one failure test-gp-start.R:823 (above; codemeta
  is skipped under check). The NOTE: "Skipping checking math rendering:
  package 'V8' unavailable", the expected one.

After the fix: `dev/gpjoint-final5.sh` (log `final5-driver.log`):
`PLAIN RESULT test-gp-start.R pass=254 fail=0 err=0 skip=0 warn=0`,
`GATED RESULT test-gp-start.R pass=254 fail=0 err=0 skip=0 warn=0`
(`t5-gpstart.txt`, `t5-gpstart-gated.txt`). R CMD check --as-cran of
core rerun (`dev/gpjoint-check/check.log`, ended 06:51): `Status: 1
NOTE`, the NOTE "Skipping checking math rendering: package 'V8'
unavailable"; tests `[ FAIL 0 | WARN 0 | SKIP 656 | PASS 23307 ]`.

Overlap: lane parity4 edits `gp_corr()` in R/covstruct.R (a block of one
position keeps its 1 x 1 shape). This lane does not touch R/covstruct.R.
The marginal reads `cs_entry("gp")$vcov()`, which calls it, and the
joint sweeps leave out a block whose largest distance is 0, as 0.87.1
did, so the two compose; no textual overlap.

## Verdicts

- 5125 (HIGH): fixed for the mechanisms found (an `iso = FALSE`
  coordinate, terms of different roughness, an approximate field beside
  exact ones); the rest refiled with numbers ("From lane gpjoint",
  MEDIUM and LOW).
- 5499 (LOW): fixed.
- 5526 (MEDIUM) and 5168 (LOW): measured, not fixed. The stop that cut
  the cost (Gamma 3.40 to 2.59 on the 290 cost rows) left fits silently
  short that 0.87.1 fits, and is withdrawn; both items stay open with
  the measurements of item 3 (the ladder's dips before a find reach
  -22.07 at low noise, so no fixed depth is safe).
- Filed: the remaining gaussian short rows (MEDIUM), the non-gaussian
  white-noise references (LOW), the standard-error failure at an extreme
  theta (LOW); from the review, `gp(x) + gp(x2, k = 10), sigma ~ z`
  35.505 short (MEDIUM) and the poisson by-term with an approximate field
  7 of 20 short (LOW).

Not done: the variants of the unit sweep (`var2.log`, 2 of 17 rows for
more descents); a warning that proves a fit short (no condition found
that tells these stops from a maximum without the descents that find
the maximum); R/se-check.R (seremeas's) untouched.

Bump: minor (fitted values change on classes of models; no new API).
Floor: none new (brms 2.24.0 as at the base).

## Fix round 1 (review dev/reviews/2026-12-06-gpjoint.md: FIX)

STATUS: done. Code and tests changed and installed (install10);
`dev/gpjoint-final6.sh` reran what the changes reach (log
`dev/gpjoint-out/final6-driver.log`, results below). The sections above
that cite the 20-nat stop, the grid counts and the cost of the profile
start are superseded where they differ from this section.

- H1 (HIGH), reproduced first (`dev/reviews/gpjoint-rv-confirm.R lane`
  on install8, `fx-confirm-lane0.log`): `gx005 multi 60 12` -5.953990
  against 17.675481 (23.6295), `gx01 multi 60 18` -10.056766 against
  -0.072513 (9.9843), both code 0 and silent. Fix: `gp_profile_drop` and
  its stop are removed; `gp_profile_relin()` is 259949fc's to the byte
  (compared after `tr -d '\r'`). Its roxygen says why there is no stop
  far below the fit. On install9 the rows read 17.675481 and -0.072513,
  gap 0 (`fx-confirm-lane1.log`). Test: test-gp-start.R "the profile
  start climbs past a deep step at low noise" (both rows). Seen failing
  with the stop put back (`dev/gpjoint-dropcheck.R`,
  `fx-dropcheck.log`): -6.0 < 17.7 (-23.6) and -10.06 < -0.07 (-9.98),
  `RESULT test-gp-start.R pass=255 fail=2`; on install9
  (`fx-t-gpstart.log`) `pass=257 fail=0`. The cost cut of item 3 is given
  up; items 5526 and 5168 stay open (their CLOSED lines removed).
- M1 (MEDIUM), reproduced first (`dev/reviews/gpjoint-rv-hs.R lane hk5,
  hk40 2 40 0`, `fx-hs-lane0.log`): `hk5 wig 40 2` -46.949617 (base
  -41.676488), `hk40 smooth 40 2` 18.225833 (base 18.830450). Mechanism
  (`dev/gpjoint-m1.R`, `m1a.log`): the descent starts at the marginal's
  maximum and stays there (start value = end value, -46.949617; the
  approximate field's log sd -9.81). Without `gp_hsgp_ridge_back()` the
  fit ends at the same value (-46.949617, log sd -8.52, log ls -5.58), so
  the ridge move is not the cause. The marginal sweeps no approximate
  field's length scale (`gp_marginal_theta()` sets its sd only), and its
  maximum on these rows holds the field off. 0.87.1's start for these
  models was the working response's (its marginal failed), from which the
  fit reaches -41.676488 and 18.830450. Fix: `gp_start_scan()` keeps the
  marginal's start first and, beside an approximate block, runs the
  working start's whole branch after it: the working start becomes a
  second start after the joint ones, with its own second starts and its
  readings at the optimum, as on 0.87.1. On install9 (`m1b.log`) both
  rows reach the base values. Test: test-gp-start.R "beside an
  approximate gp() the working start stays a start" (`hk5 wig 40 2`).
  Seen failing with install8's route injected
  (`dev/gpjoint-margcheck.R`, `fx-margcheck.log`): -46.9 < -41.7 (-5.3),
  `pass=256 fail=1`.
- L1: the same cause. `bymix wig 40 2` on install9 (`fx-l1.log`): off
  -45.7977016899 c0 [frmtmb_warning], lane -45.7976130255 c1
  [frmtmb_conv_code, frmtmb_gp_nugget, frmtmb_gp_basis]: 8.9e-5 higher
  now. The review's 13 roundings rerun in final6 (`rv/ulp.log`).
- The two pre-existing items are filed (backlog "From lane gpjoint"):
  `gp(x) + gp(x2, k = 10), sigma ~ z` 35.505 short; poisson by-term with
  an approximate field, 7 of 20 short by up to 1.621.
- M2 (MEDIUM): kept. NEWS says exact or approximate, and names the
  approximate refits' gains (+0.09 to +0.57, one code 1 to code 0, the
  review's `same-cmp.log`). man/refit.Rd (R/sugar.R) and
  man/frm_bootstrap.Rd (R/bootstrap.R) state the cost; their numbers are
  the review's `boot.log` (2.0 to 2.7 on `sigma ~ z`, 1.5 to 1.9 on
  `gp(x, k = 12)`), remeasured on install10 in final6 (`rv/boot.log`)
  because the profile ladder is 0.87.1's again. NEWS carries
  PENDING_BOOT until then.
- L2: NEWS and `?frmtmb-gp` say one `iso = FALSE` field gets one more
  start and two or more fields get two.
- L3: the R CMD check line is in "Final runs"; final6 reruns OpenBLAS
  0.3.26 and 0.3.32 on the fixed test-gp-start.R.

### Results of fix round 1 (`dev/gpjoint-final6.sh`, install10, 08:03 to 12:33)

Log `dev/gpjoint-out/final6-driver.log`.

The 660-row grid, off (0.87.1's start) and lane in one process
(`fgrid-a.log`, `fgrid-b.log`; `fgrid-sum-f6.txt`; `dev/gpjoint-check.R`):

    BASECHECK off equals the base build's own log on 660 of 660 rows
    SUM ALL          off    rows 660 | short  65 silent  59 worst   25.897 | up   0 down  0 | wall  1047.9 ratio 1.000
    SUM ALL          lane   rows 660 | short  48 silent  42 worst    7.303 | up  20 down  0 | warn/code changed  8 (not up  6) | wall  1344.9 ratio 1.283
    SILENT off    | > 1: 35 | > 5: 17 | > 10: 6 | > 20: 2 | worst 25.897
    SILENT lane   | > 1: 20 | > 5: 6 | > 10: 0 | > 20: 0 | worst 7.303
    NOTUP rows 640 | largest relative difference 1.936e-06 | warning or code changed 6

By class (silent off -> lane; wall lane/off): `byiso` 13 -> 7 (worst
25.90 -> 5.26; 1.446), `bymix` 9 -> 0 (14.07 -> 0; 2.122), `zby` 6 -> 4
(9.89 -> 6.02; 1.405); every other class unchanged in count (wall 1.123
to 1.381). No row is more than 1e-3 below 0.87.1. Rows below it at all:
`bymix wig 40 3` -44.58362 against -44.58359 and `bymix wig 40 4`
-37.29524 against -37.29522 (2.6e-5 and 2.0e-5, both at code 1 with
warnings, sigma at the nugget). `bymix wig 40 2` (L1) is now 8.9e-5
above 0.87.1 (-45.79761 against -45.79770). Warning or code changes on
the 6 rows that did not move up, all with the noise at the nugget:
`by3 wig 40 1` gains `frmtmb_gp_nugget`; `bymix wig 40 1`, `40 2`, `40 4`
and `zby wig 40 4` code 0 -> 1; `bymix wig 40 3` loses
`frmtmb_gp_nugget` (code 1 both).

Control classes (`fgrid-ctrl.log`):

    SUM rv:aniso1    lane   rows  40 | short   4 silent   3 worst    3.141 | up   4 down  0 | ratio 1.533   (off: silent 7, worst 14.221)
    SUM rv:hsmix     lane   rows  40 | short   0 silent   0 worst    0.000 | up   2 down  0 | ratio 1.594   (off: silent 2, worst 29.843)
    BASECHECK off equals the base build's own log on 80 of 80 rows
    NOTUP rows 74 | largest relative difference 5.558e-11 | warning or code changed 0

So the working start run beside the marginal's costs 2.122 (`bymix`)
and 1.594 (`hsmix`) times the working start alone, in one process; at
install8, with the marginal's start alone, the two classes read 1.151
and 0.889.

The review's M1 grid (`dev/reviews/gpjoint-rv-hs.R lane`, 140 rows,
`rv/hs-lane.log`, against the review's `hs-base.log`;
`dev/gpjoint-hscmp.R`, `rv/hscmp.log`; wall ratios across two processes):

    HSCMP hk5      rows  20 | silent short base  5 (worst  5.106) lane  0 | up  5 down  0 | warn/code changed  0 | wall ratio 1.631
    HSCMP hk40     rows  20 | silent short base  2 (worst 40.921) lane  0 | up  2 down  0 | warn/code changed  2 | wall ratio 1.436
    HSCMP hby      rows  20 | silent short base  3 (worst 32.508) lane  0 | up  4 down  0 | warn/code changed  2 | wall ratio 1.701
    HSCMP hani     rows  20 | silent short base  5 (worst 22.220) lane  0 | up  7 down  0 | warn/code changed  4 | wall ratio 1.371
    HSCMP hsigz    rows  20 | silent short base  1 (worst 35.505) lane  1 (worst 35.505) | up 0 down 0
    HSCMP hpois    rows  20 | silent short base  1 (worst  0.183) lane  1 (worst  0.183) | up 0 down 0
    HSCMP hbypois  rows  20 | silent short base  7 (worst  1.621) lane  7 (worst  1.621) | up 0 down 0
    HSCMP ALL      rows 140 | silent short base 24 (worst 40.921) lane  9 (worst 35.505) | up 18 down  0 | warn/code changed  8 | wall ratio 1.295

0 of 140 rows worse than 0.87.1 by more than 1e-3; the 9 silent shorts
left are the base's own, at the base's gaps. Warning changes on rows that
did not move: `hk40 wig 40 1` and `wig 40 2` code 1 -> 0; `hby wig 40 1`
2e-4 lower, `frmtmb_conv_gradient` dropped (code 1 both); `hani step 40
1` gains `frmtmb_gp_basis` at the same value.

H1 rows (`dev/reviews/gpjoint-rv-confirm.R lane`, `rv/confirm-lane.log`):
`gx005 multi 60 12` 17.675481, `gx01 multi 60 18` -0.072513, and the
near miss `gbylow multi 80 13` -14.609223, each gap 0 against its
reference.

L1 (`dev/reviews/gpjoint-rv-ulp.R`, 13 roundings, `rv/ulp.log`): on
`bymix wig 40 1` to `40 4`, `zby wig 40 4`, `by3 wig 40 1` the lane is
lower by more than 1e-3 on 0 of 13 roundings each; higher on 1, 4 and 2
of 13 on `bymix wig 40 2`, `40 3`, `40 4`; the lowest difference -0.0008
(`bymix wig 40 4`).

Bootstrap cost (`dev/reviews/gpjoint-rv-boot.R 10 2`, `rv/boot.log`, arm
"old" = 0.87.1's refit, both in one process): `gsig` (`bf(y ~ gp(x),
sigma ~ z)`) 2.345, 2.019 (step), 3.713, 3.520 (mix), every replicate
equal; `gp1` (`y ~ gp(x)`) 0.869 to 1.227, equal; `hs`
(`gp(x, k = 12)`) 1.536, 1.469, 1.548, 2.077, 2 of 10 replicates higher
by up to 0.3858 on the mix rows. These are the numbers in NEWS,
man/refit.Rd and man/frm_bootstrap.Rd (2.0 to 3.7, 1.5 to 2.1).

Tests and checks:

- gp test files of core and frmtmb.sample, one per process
  (`dev/release/gpj6gp.log`, `GPJ6GP ran 18 of 18`): frmtmb pass 722
  fail 0 skip 8 warn 0; frmtmb.sample pass 20 fail 0.
- Plain tier, every suite (`dev/release/gpj6suite.log`, `GPJ6SUITE ran
  579 of 579`): frmtmb pass 29904 fail 1 err 0 skip 253 warn 0, the one
  failure test-codemeta.R (codemeta.json says 0.87.0 at 259949fc,
  pre-existing); coupling 551, eam 1859, latent 704, learn 474, ode 549,
  sample 4397, spatial 551, survival 833 passes, each fail 0 err 0 warn
  0. The `lib:` lines show frmtmb from `wt-gpjoint-lib` and the
  extensions from `rellib-r27`.
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32 alike: test-gp-by.R pass 77
  skip 3; test-gp-start.R pass 257 fail 0; test-gp-profile.R 19;
  test-gp-ar-start.R 49; `ULPSUM lane byiso/zby/bymix/refit pass 21 of
  21`. `dev/ciharden-out/` removed.
- R CMD check --as-cran of core (`dev/gpjoint-check/check.log`): `Status:
  1 NOTE`, the NOTE "Skipping checking math rendering: package 'V8'
  unavailable"; tests `[ FAIL 0 | WARN 0 | SKIP 658 | PASS 23307 ]`.
  This check ran before the last text edit (the PENDING_GRID and
  bootstrap numbers in R/gp-by.R, R/sugar.R, R/bootstrap.R and their Rd
  files); that edit changes prose only.
- Sessions were not rerun in this round (the coordinator kept the driver
  to the list above); the final4 sessions (27 of 27, no untagged LEAK)
  ran on install8, whose test files differ only by the two new tests and
  the refit expectation of test-gp-start.R.

## Commit message

    frmtmb: gp() starts find each coordinate and term, refit reads gp

    Fits with several exact gp() length scales stopped silently short
    (backlog, HIGH): 59 of a 660-fit simulated grid at code 0 with no
    warning, by up to 25.9 nats, against the best of theta starts
    (seed 91000 + 37 seed + n and 74000 + 31 seed + n, n 40, 80, 160).
    Three causes:

    - Both start sweeps set every length scale of a block to one value,
      and the joint sweep moves every block at one share of its
      distance. No start reached a field rough in x and flat in x2
      (gp(x, x2, by = g, iso = FALSE): 13 short, worst 25.90) or two
      terms of different roughness (gp(x2) + gp(x, by = g): 6, worst
      9.89). gp_marginal_joint() adds a sweep from the joint sweep's
      best step that moves one unit at a time: every length scale of
      one written term, then of one level, each coordinate of an
      iso = FALSE block on its own. gp_marginal_joint_max() keeps each
      sweep's maximum as its own second start: kept as the best of
      both, the new sweep's higher marginal maximum descended to
      -98.61 where 0.87.1's reached -73.98.
    - An approximate gp() beside exact ones: its vcov() fails on the
      tape, so the marginal was thrown away and the working start left
      that field out (gp(x, by = g) + gp(x2, k = 10): 9 short, worst
      14.07; gp(x) + gp(x2, k = 10): 2, worst 29.84).
      gp_marginal_cov() builds it from hsgp_sds(). The marginal sweeps
      no approximate field's length scale, and from its maximum alone
      gp(x) + gp(x2, k = 5) (seed 62000 + 43 * 2 + 40) ended with that
      field off, 5.27 below the working start's fit, so gp_start_scan()
      keeps the working start, its second starts and its readings
      after the marginal's start there. gp_hsgp_ridge_back() moves an
      approximate field whose length scale is below its basis's spacing
      back along its flat sd/length-scale ridge to that limit: the
      marginal's descent ran out to a log sd of 2300, and the fit's
      standard errors failed there. gp_marginal_outer_gr() stays off
      beside an approximate field (its gradient moved a standard error
      by 9.1e-5 relative).

    Grid, 0.87.1's start injected beside the new one in one process
    (equal to the 0.87.1 build on 660 of 660 rows): silent short 59 ->
    42, worst 25.90 -> 7.30, above 10 nats 6 -> 0; 20 fits higher, none
    more than 1e-3 lower (two by 2.6e-5 and 2.0e-5, at the nugget, code
    1 with warnings); 6 fits at the nugget that did not move warn
    otherwise. One gp(x, x2, iso = FALSE) field: 7 -> 3 of 40 (14.22 ->
    3.14). On 140 fits of an approximate field beside an exact one
    (k 5, 10, 40, a by-term, iso = FALSE, sigma ~ z, poisson): 24 -> 9
    silent short, worst 40.92 -> 35.51 (the 9 as on 0.87.1, where this
    start does not reach), 18 higher, none more than 1e-3 lower. Every
    other row unchanged to 1.9e-6 relative. Cost 1.28 overall, 1.45 for
    the iso = FALSE by-term; beside an approximate field the two starts
    take 1.59 to 2.12 times the working start alone. Left: step-curve
    rows and non-gaussian rows short of a white-noise field (filed).

    refit() skipped the gp() readings at its optimum (backlog, LOW): 2
    of 100 refits of bf(y ~ gp(x), sigma ~ z) to a new response stopped
    below a cold fit by 6.63 and 1.30, silent (seeds 1 to 10, n 40 and
    80). refit() now passes gp_relin = is.null(start) to
    fit_assembled(); 0 of 100. This reaches approximate-only fits too,
    whose refits end 0.09 to 0.57 higher on some responses and one
    from code 1 to 0. frm_bootstrap() refits take 2.0 to 3.7 times as
    long on bf(y ~ gp(x), sigma ~ z) and 1.5 to 2.1 on gp(x, k = 12)
    (bootstraps of 10 refits); ?refit and ?frm_bootstrap say so.

    The profile start's cost off the gaussian (backlog, MEDIUM) is
    measured, not cut: a stop of each ladder direction 20 nats below
    the fit took the Gamma shape ~ z cost from 3.40 to 2.59, but the
    capped ladder steps read below the profile, and on bf(y ~ gp(x),
    sigma ~ z) at noise 0.005 and 0.01 a step 22.07 below the fit came
    before one 19.41 above it, so the stop left fits 23.63 and 9.98
    short that 0.87.1 fits (seeds 55000 + 41 * 12 + 60 + 17000 and
    55000 + 41 * 18 + 60 + 18000). The ladder is 0.87.1's.

    Tests: test-gp-by.R (iso = FALSE by-term, two terms, approximate
    beside exact; fail on 0.87.1 by 25.9, 9.9, 14.1), test-gp-profile.R
    (refit; fails on 0.87.1 by 6.6), test-gp-start.R (the two low-noise
    profile rows, which fail by 23.6 and 9.98 with a 20-nat stop; the
    working start beside an approximate field, which fails by 5.3 with
    the marginal's start alone; marginal agreement with gp(z, k = 10);
    refit() now runs the body's reading at its optimum, which that file
    asserted it did not, and a caller's start still turns it off). The
    new assertions hold on 21 roundings of the response, under the
    reference BLAS and OpenBLAS 0.3.26 and 0.3.32 with LAPACK. All
    suites (core and eight extensions, 579 files) pass but for core's
    codemeta test (codemeta.json says 0.87.0, as at the base); R CMD
    check --as-cran of core: Status: 1 NOTE (V8 math rendering).

    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

