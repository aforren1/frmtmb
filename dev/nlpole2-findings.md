# Lane nlpole2: nonlinear denominators the pole reader misses

Round of 2026-12-05, base 259949fc (frmtmb 0.87.1). Worktree
`frmtmb-wt-nlpole2`, branch `wt-r88-nlpole2`, library
`wt-nlpole2-lib`, before arm `rellib-r27`. Brief:
`round-briefs/r088-nlpole2.md`: item 5951 (HIGH), then 6083 + 6614,
6065, 6027, 6037, 6075; if time 6046, 6071, 6170.

Scripts are `dev/nlpole2-*.R` and `-*.sh`; logs are under
`dev/nlpole2-out/` (gitignored, local). Every number below is pasted
from the log named beside it. "Before" is rellib-r27 (`NLPOLE2_ARM=
before`); "after" is the lane's library. Each log's first line names
the library, frmtmb 0.87.1 and brms 2.24.0.

Status: see "Status" at the end.

## What changed

- `R/fit-restart.R` (the lane's own code):
  - `nl_pole_walls()`: a denominator that fails the affine test goes to
    the new `nl_mono_walls()`; an affine reading is checked at its walls
    with one evaluation of each row at its own wall (`(x + b)^2` with
    large rows fails the check, 6075), and where a row's value there is
    above its rounding, the wall is moved to the secant's root (the
    central slope's rounding put walls 1.7 from -x at x near 1e7); a
    coefficient at the edge of the body's domain is read with a step of
    a quarter of its value (`log(b)` with b at 7.5e-12).
  - new `nl_mono_walls()`, `nl_mono_walk`, `nl_mono_bisect`: each row's
    wall of a denominator affine in one monotone function g of the
    coefficient (5951).
  - `nl_pole_escape()`: walls are read for every coefficient first; a
    third start for a gap run where another coefficient of the body is
    held by a band (6065); a start past the far end of a band for a fit
    beyond it on a ridge to a limit of the body, kind "far" (6083,
    6614), kept only when it is a maximum (new `nl_far_at_max()`);
    argument `base` for the carried check.
  - new `nl_escape_ridge()`, `nl_pole_escape_on()`,
    `nl_escape_rounds`: the escape again from each fit it keeps (6065).
  - `nl_pole_message()`, `nl_pole_from()`, `nl_pole_where()`: the chain
    of starts, and the "far" kind.
  - `nl_row_loglik_at()`: warnings of the body's evaluation are
    suppressed (a refit of `a / (log(b) - x)` stepped to b < 0 and
    leaked 53 "NaNs produced" warnings).
- `R/par-template.R` (shared; two small hunks): `nl_body_at()` takes
  `move` (each row at its own value of one coefficient);
  `nl_fit_probed()` calls `nl_pole_escape_on()` for a default fit.
- `tests/testthat/test-fit-restart.R`: helpers `mono_data()`,
  `mono_body`, `mono_truth`, `mono_reaches()`, `wall_fit()`; five tests
  at the end of the file.
- `NEWS.md`: `# frmtmb (development version)`, `## Fitting`, four
  bullets (three BREAKING).
- `dev/test-backlog.md`: CLOSED lines and the lane's subsection.
- `dev/nlpole2-*` scripts, `dev/nlpole2-hist/` (copies of lane
  nlstop2's survey scripts from c5198119, run by the survey) and this
  file. Every new function is `@noRd`; `man/` is unchanged.

No extension, compat rule or brmsport row changed.

## 1. Item 5951 (HIGH): a denominator affine in a monotone g

### Reproduction on rellib-r27

`dev/nlpole2-repro.R expb,hill,logb 1:20` (`acc20-before.txt`), each
default fit against the exact profile maximum over every gap of the
walls (`glob_w()` in `dev/nlpole2-common.R`, gaussian, a and sigma out
in closed form). Bodies: `a / (exp(b) - x)` (the backlog's design),
`a / (b^3 + x^3)` (the Hill form of the review of lane nlband, x in
U(-4, 4), pole at x = -2) and `a / (log(b) - x)`; "hole 0.3" drops the
rows within 0.3 of the pole, "hole 0.0" keeps every row.

```
SUM before expb hole 0.0 | rows 20 | short > 0.01: 20 | short 1284.716 to 3993.371 | warned 0 | pole message 0
SUM before expb hole 0.3 | rows 20 | short > 0.01: 20 | short 588.196 to 683.333 | warned 0 | pole message 0
SUM before hill hole 0.0 | rows 20 | short > 0.01: 20 | short 205.118 to 1758.137 | warned 10 | pole message 0
SUM before hill hole 0.3 | rows 20 | short > 0.01: 20 | short 20.832 to 54.509 | warned 12 | pole message 0
SUM before logb hole 0.0 | rows 20 | short > 0.01: 11 | short 0.000 to 3330.761 | warned 15 | pole message 0
SUM before logb hole 0.3 | rows 20 | short > 0.01: 10 | short 0.000 to 668.194 | warned 0 | pole message 0
```

(`dev/nlpole2-sum.sh`.) The backlog's seeds 1 and 2 reproduce exactly:
expb hole 0.3 seed 1 609.424 short, seed 2 648.161, code 0, no
condition. expb is silent on all 40 draws.

### The rule

The walls are where each row's denominator is 0. A denominator is read
where it is affine in one function g of the coefficient c on every row,
d_i(c) = A_i + B_i g(c): then the ratio of the second to the first
central difference at the fit is one number on every row that reads c
(a test to 1e-6 of the curvature term plus the rounding). Where it is,
v(c) = (d_i(c) - a_i) / s_i is the same function of c on every row,
and the walls are where v reaches -a_i / s_i; that is one wall per row
only where v is monotone, which is checked on a grid c0 +- h 4^k (k = 0
to 25) and on every point of the walks. `b^2 - x` passes the ratio
test and fails the monotone check (two walls per row); `1 + exp(b * x)`
and `(x + b)^2` fail the ratio test. Each row's wall is found by a walk
from c0 toward the row's 0 (Newton's first step, doubled while the value
keeps its sign and shrinks, halved where it is not finite) and a
bisection of the bracket to 4 eps of c. One evaluation of the body
reads every row at its own c (`nl_body_at(move =)`), so the cost is one
evaluation per step, not per row.

A coefficient at the edge of the body's domain (b at 7.5e-12 in
`log(b)`, dense draws 4, 8, 9, 12, 15 and 19) had non-finite values at
c0 - h; the step is then a quarter of |c0|.

### After (install of 2026-12-05, before the final build)

`acc20-after.txt` (expb, hill) and `logb-after2.txt` (logb, after the
domain-edge step):

```
SUM after expb hole 0.0 | rows 20 | short > 0.01: 0 | short -0.042 to 0.000 | warned 0 | pole message 20
SUM after expb hole 0.3 | rows 20 | short > 0.01: 0 | short 0.000 to 0.000 | warned 0 | pole message 20
SUM after hill hole 0.0 | rows 20 | short > 0.01: 2 | short 0.000 to 452.656 | warned 2 | pole message 18
SUM after hill hole 0.3 | rows 20 | short > 0.01: 1 | short 0.000 to 33.473 | warned 1 | pole message 19
SUM after logb hole 0.0 | rows 20 | short > 0.01: 0 | short 0.000 to 0.000 | warned 9 | pole message 11
SUM after logb hole 0.3 | rows 20 | short > 0.01: 0 | short 0.000 to 0.000 | warned 0 | pole message 10
```

The three hill rows still short (hole 0.3 seed 19, 33.473; hole 0.0
seeds 14 and 19, 452.656 and 205.118) are warned, as before:
`frmtmb_nl_multistart_unsettled`. The sign probe's refit did not
settle, and `nl_fit_probed()` runs the escape only from a settled
probe fit, so the escape does not run there; unchanged from 0.87.1 and
not silent. The nine warned logb dense rows are at the maximum (short
0.000) and carry the same `frmtmb_nl_multistart_unsettled` warning on
both arms. The logb rows whose maximum the default already reached
(the "msg frmtmb_nl_multistart" rows) are unchanged. A negative short
(-0.042, expb dense seed 1) is the default above `glob_w()`'s own
optimize() result.

On the final build (driver 2, `acc20-final.txt`) the six SUM lines are
the same, line for line.

## 2. Items 6083 + 6614: a ridge beyond the band

Binomial `Vm * xp / (K + xp)`, logit p = -0.5 xp / (xp - 6), 200 rows
of U(0.1, 5), 10 trials (`dev/nlpole2-other.R past`). Seeds 9001 to
9020 on rellib-r27 (`other-before.txt`): every default fit ends on the
ridge to the linear limit at K 8.3e7 to 7.3e9, warned (`frmtmb_warning`
or `frmtmb_conv_code`), 8.308 to 21.315 below the best of five fixed
starts beyond the band, as the backlog says.

The fit is clear of the band (not `nl_pole_pressed()`), so no start ran
past it. `Vm * xp / (K + xp)` has one limit, `(Vm / K) * xp`, as K runs
to either infinity, so a fit far out at one end is as near the other.
The escape now asks, for a fit beyond a band that does not hold it,
whether `nl_limit_message()` finds it on a ridge (once per call), and
if so runs from half the band's width past the other end, from the fit
and from the default start (kind "far"). On the ridge fits
`nl_limit_message()` answered on 5 of 5 seeds tried, each in under 10 ms
(`dbg3.txt`).

After (`other-after-a.txt`): 20 of 20 reach the best start (short
-0.000 to 0.000), K -5.47 to -7.38, no warning, message
`frmtmb_nl_pole_start`. On seeds 1 to 20 of the same design
(`past-before.txt`, `past-after.txt`): before 20 of 20 short, 5.013 to
29.093; after 20 of 20 at the best start, no warning.

The message for this start (`msg.txt`, seed 9001): "The fit of the
nonlinear model reached log-likelihood -372.2911 far beyond the poles of
the body (a denominator at 0) that the rows of the data put on
K_(Intercept), on a ridge to a limit of the body that reaches past both
ends of them. The optimizer cannot cross a pole. A start beyond the
other end of the poles reached -354.2575, optimizer return code 0, and
frm() returns that fit. Give `start` to choose your own".

6614's own row, binomial mm 22 of lane nlstop2's fresh rows (survey of
driver 2, `fresh-before/binomial.log`, `fresh-after/binomial.log`):
before -643.501398 at Vm 7.212e6, K 9.781e7, warned; after
-638.885255 at Vm -0.1775, K -6.327, no warning: the value 6614 names
for a start beyond the poles. On the final build (`past-final.txt`)
seeds 9001 to 9020: 20 of 20 at the best start, none warned, 20 with
the message, K -7.384 to -5.472.

## 3. Item 6065: two poles in one body

`a / ((x + b) * (x + c))`, y = 1 / ((x - 1)(x - 3)) + N(0, 0.2), 400
rows of U(0, 4) without |x - 1| < 0.25 or |x - 3| < 0.25
(`dev/nlpole2-other.R two`, the profile maximum by optim() from the
truth). rellib-r27, seeds 1 to 20 (`past-before.txt`): 18 of 20 short,
353.384 to 404.213; seeds 12 and 19 at the maximum.

Two changes were needed (traced with `dev/nlpole2-dbg4.R`):

1. A run moves one coefficient into a gap; the escape kept the fit with
   b at its pole and stopped. `nl_pole_escape_on()` calls the escape
   again from each fit it keeps, up to `nl_escape_rounds` (3) more
   times; the message names each start in turn. Seeds 2, 3 and 5 then
   reached the maximum (`other-after-b.txt`).
2. On seeds 1 and 4 the first kept fit had the other coefficient and
   `a` far out on a ridge (a -5.7e7, c 1.1e8 beside b -1.06), and
   neither the fit nor the default start (b at 0) keeps b at its pole
   while c moves. A third start takes the default start with every
   coefficient that a band holds at the fit held there.

After (`past-after.txt`): 20 of 20 at the maximum, no warning, message
`frmtmb_nl_pole_start`. The message of seed 1 (`msg.txt`): "... A start
with b_(Intercept) between -1.265 and -0.7449, a gap that the rows'
poles leave, reached -311.6692; from that fit, a start with
c_(Intercept) between -3.254 and -2.748, a gap that the rows' poles
leave, reached 41.71486, optimizer return code 0, and frm() returns
that fit."

The chain changed one existing test's warning, and that found a choice
to make: on two outlying rows side by side (test "two outlying rows
side by side warn, and name both rows", seed 7001,
`outl-before.txt`, `outl-after.txt`), the second call moved the pole
from beside both rows (-121.1321) to between them (-67.5464, 53.6
higher), and the carried check, read against the first kept fit, said
"carried by one row (228)". The carried check is now read against the
fit before the chain (`base`), as the user's decision of 2026-11-24
frames it (the pole fit against the fit without it): "carried by two
rows (228 and 114) ... trails the other by 117" (`outl-after2.txt`).
Seed 7005 is unchanged.

## 4. Item 6075: a squared denominator of large values

`dev/nlpole2-other.R sq` (`sq-before.txt`, `sq-after.txt`):
`a / (x + b)^2`, x = x0 + U(0, 4), walls read at b = 0.

```
before: SQ x0 1 / 1000 / 10000: wall sets 1;  x0 20000: 2 [-10002, -10000] [-20004, -20000.1]; 50000: 2; 100000: 2; 1e+07: 2
after:  SQ x0 1 / 1000 / 10000 / 20000 / 50000 / 100000 / 1e+07: wall sets 1
```

Before, from x0 = 2e4 the squared denominator was read as affine, with
walls at -x / 2 (its linearization), beside the base's at -x. The
affine reading is now checked at its walls: each row's value there must
be within 1e-6 of its value at c0 plus its rounding. The squared one
fails, goes to `nl_mono_walls()`, and fails its ratio test.

The test found a second defect of the same reading: the base `x + b`
at x0 = 1e7 was read 1.7 from -x (test output on the first after
build: actual -9999999.8 against -10000001.5), where adjacent rows'
walls are 0.02 apart. The central slope carries the rounding of the
values over the step, about eps |x| / h of it (2.2e-6 at x 1e7, h
1e-3). Where a row's value at its wall is above its rounding, the wall
is moved to the root of the secant from c0 through that point. The test
asserts |wall + x| <= 16 eps x at x0 2e4, 1e5 and 1e7. On data with
rows of ordinary size no row moves (the values at the walls are within
rounding), so those walls are bitwise those of 0.87.1.

## 5. Items 6027 and 6037: closed with the argument

### 6027: a lower point toward a wall

`nl_wall_rises()` refuses a gap run whose end has a lower objective
toward a wall (rest held). The run is refused only after it beat the
fit by nl_probe_gain(), and every such refusal records the run as the
`wall` candidate (`on_wall()`). If no run is kept, frm() warns
(`frmtmb_nl_pole_wall`) with the run's value against the fit returned;
if another run is kept, it warns where the refused run's value is above
the kept fit's. So a refused run is never lost in silence: the only
silent case is a refused run below the fit kept, whose gap holds an
interior maximum above both that the run did not reach, and that is the
limit of any run from a gap's middle, refused or not. What can be wrong
is the warning's text: it says the gap has a supremum on the wall,
which is false if the lower point lies before an interior maximum.

Not observed. I looked for a gap with two interior maxima: two poles of
opposite sign in one hole of x (`dev/nlpole2-bimodal.R`,
`dev/nlpole2-bimodal2.R`, base R profile over a 2000-point grid) give
two interior maxima of the profile in b (for example 1.85 and 2.15, seed
1: -362.2 at b -1.7123 and -410.5 at b -2.2894; `bimodal.txt`), and in
2 of 144 configurations the ascent from the gap's middle reaches the
lower (`bimodal2.txt`). Fitted (`dev/nlpole2-lower.R`, `lower-before.txt`
seeds 1 to 6, `lower-a1.txt`, `lower-a2.txt`): every run reached the
gap's maximum or lost to the fit, and every call of `nl_wall_rises()`
answered FALSE (12 of 12 on seeds 1 to 6); the lower point never
appeared. Closed: harmless to the value by the argument, not built.

### 6037: a level-both end in a dense gap

An end level toward both walls changes the objective by less than
1e-10 |f0| at every probe, up to 1 - 1e-6 of the way to each wall. So
whether such an end is kept or refused, its value is within 1e-10 |f0|
of every point probed between the walls, below nl_probe_gain() for any
|f0| under 1e8: keeping it cannot overstate the gap's maximum by a
gain the escape counts, and refusing it (`nl_hole_se()`) is said in a
message (`frmtmb_nl_pole_refused`). The likelihood along the
coefficient is flat to that level across the gap, so the data do not
place the pole in it, which is what the refusal says. For a family
whose density is unbounded at a row's pole (gaussian and every
location-scale family), the probe at 1 - 1e-6 of the way to a wall
sends that row's residual to about 1e6 times its value and cannot be
level, so a level-both end needs a bounded density with both wall rows
at their limits already. Not seen: the lane nlpole's four 20000-row
fits rose toward both walls on all 14 calls. Closed by the argument.

## 6. The "if time" items: not done

6046 and 6071 (cost) and 6170 (a diagnostic of the carried clause)
were not done: the five items above, the suites and the check took the
lane's time. They stay open, unchanged.

## 7. Found and filed

- LOW (filed): `a / (log(b) - x)` on dense rows leaks "NaNs produced"
  warnings (class `simpleWarning`) from the first fit, held and said by
  `nl_fit_probed()`, on 0.87.1 and after (`acc20-before.txt`: dense
  seeds 4, 8, 9, 12, 15, 19). Where the escape now wins, the first
  fit's warnings are dropped with it; where the sign probe or the first
  fit is returned they remain (`dbg2b.txt` traces the said warning to
  `say(held$c)`; the evaluation that raised it is inside
  `nl_fit_off_saddle()`).
- LOW (filed): a fit whose sign-probe refit did not settle is not
  escaped (`pr$settled` gates `nl_pole_escape_on()`): hill seeds 14 and
  19 dense and 19 with a hole stay 205 to 453 short, warned
  `frmtmb_nl_multistart_unsettled`.

## 8. Roundings

`dev/nlpole2-ulp.R` (`ulp-after.txt`), 20 roundings of the response
(of `xp` for the binomial design), y (1 + 2e-15 k), k = 1 to 20, the
tests' criterion |ll - ll_ref| < 1e-6 gap:

```
ULPSUM exp | reach 20 of 20 | message 20 of 20 | worst rel 5.27e-15
ULPSUM cube | reach 20 of 20 | message 20 of 20 | worst rel 3.49e-15
ULPSUM log | reach 20 of 20 | message 20 of 20 | worst rel 1.96e-16
ULPSUM two | reach 20 of 20 | message 20 of 20 | worst rel 9.21e-15
ULPSUM past | reach 20 of 20 | message 20 of 20 | worst rel 4.73e-14
```

No warning on any of the 100 fits. The same five lines on the final
build (`ulp-final.txt`, driver 2), and under OpenBLAS 0.3.26 and 0.3.32
with LAPACK 20 of 20 on every design (worst rel 1.95e-13, past).

## 9. Tests

New tests at the end of `tests/testthat/test-fit-restart.R`:

1. "a denominator affine in exp(b), log(b) or b^3 is read" (exp seed 1,
   log seed 2, cube seed 2, log dense seed 4; walls of exp(b) - x equal
   log(x) to 16 eps; 4 roundings);
2. "a denominator with two walls a row, or not one g, is not read"
   (`b^2 - x` and `1 + exp(b * x)` NULL, `exp(b) - x` read: the guard's
   absent case);
3. "a squared denominator of large values is not read as affine";
4. "a fit on a ridge beyond a band is restarted past its other end"
   (seeds 9001, 9002);
5. "two poles in one body are each moved to their gap" (seeds 1, 2, 4).

Seen to fail on rellib-r27, the final test file
(`tfr-before3-files/frmtmb--test-fit-restart.txt`): `RESULT
test-fit-restart.R pass=256 fail=26 err=2 skip=0 warn=6`, every
failure, error and escaped warning in the five new tests and none in
the 35 old ones (DETAIL lines by test: 9 FAIL + 1 ERROR + 3 WARN in the
exp/log/cube test, 1 FAIL in the not-read test, 6 FAIL in the squared
test, 1 FAIL + 1 ERROR + 1 WARN in the ridge test, 9 FAIL + 2 WARN in
the two-pole test). The failures are behavioral: no pole message and
no reach on each exp/log/cube row; `nl_pole_walls()` of exp(b) - x has
length 0; the squared denominator has 2 wall sets with walls at -x / 2;
the ridge fit has no pole message and its standard-error warning
escapes; the two-pole fits stop 353.3840, 395.5869 and 377.4383 short.
On the lane's build (`tfr-after3-files/`): `pass=301 fail=0 err=0
skip=0 warn=0`.

## 10. Final driver 1 (`dev/nlpole2-final.sh`, `final.txt`)

Ran 2026-12-05 18:47 to 2026-12-06 04:06 on the build before the fix
below.

- acc (`acc20-final.txt`, `past-final.txt`, `two-final.txt`,
  `ulp-final.txt`): the section 1 table repeated line for line (expb 40
  of 40, hill 37 of 40, logb 40 of 40 at the maximum); past 20 of 20 at
  the best start, none warned; two 20 of 20 at the maximum; sq one wall
  set at every x0; ULPSUM as in section 8, line for line.
- plain (`plain.log`): `PLAIN ran 579 of 579`, every file's `lib:` line
  the lane's library; one failure, `test-codemeta.R` pass=3 fail=1
  (codemeta.json says 0.87.0, DESCRIPTION 0.87.1: pre-existing at
  259949fc, not this lane's). warn=0 on every file.
- gated (`gated.log`): `GATED ran 39 of 39`, every file fail=0 err=0
  warn=0; 0 files with a skip.
- sess (`sess.log`): `SESS ran 27 of 27`; every session fail=0 err=0
  but core's three, each with only the codemeta failure. 0 untagged
  LEAK lines (each carries `[with load of ...]` or `[extension session
  state]`).
- ob (`ob-<ver>-*.txt`): OpenBLAS 0.3.26 and 0.3.32 with LAPACK (Rblas
  74 symbols to OpenBLAS, Rlapack 616). test-nl-starts-control,
  test-nl and test-nl-start pass on both (21, 92, 59, fail 0); the ulp
  rows reach 20 of 20 on all five designs on both (worst rel 1.95e-13,
  past). test-fit-restart.R: pass=299 fail=1 on both, "a body on a
  ridge to its linear limit says so": `is.null(nl_limit_message(fit))`
  was TRUE. Caused by this lane's "far" start; see below.
- check (`dev/nlpole2-check/check.txt`): `Status: 1 NOTE`, "checking
  HTML version of manual ... NOTE / Skipping checking math rendering:
  package 'V8' unavailable", the expected one; not new against
  259949fc.
- survey: INVALID. The driver built the arms' job lists with `sed
  's/ARM/before/g'`, which also renamed the variable `NLPOLE2_ARM`, so
  both arms read the lane's build (every COST line says "arm after").
  Its numbers are not used; driver 2 reruns it.

### The OpenBLAS failure: a "far" run kept beyond the band

Test-fit-restart's bernoulli mm 55 fit ends, by rounding, at one of two
stops on the ridge to the linear limit. OpenBLAS takes the second; on
reference BLAS, xp (1 + 2e-15 k) takes it for k 1, 2 and 4
(`dev/nlpole2-mm55.R`, `mm55-before.txt`, `mm55-after.txt`):

```
before MM55 k 1 | ll -206.277640 code 0 Vm 1780 K 2.333e+04 | warn frmtmb_warning msg frmtmb_nl_multistart | limit TRUE
after  MM55 k 1 | ll -206.257557 code 0 Vm -16.24 K -228.9 | warn frmtmb_warning msg frmtmb_nl_multistart+frmtmb_nl_pole_start | limit FALSE
```

From the second stop the "far" run ended at K -228.9, 0.020 above the
fit, beyond walls from -5 to -0.1, and was kept; its standard-error
warning says "a step along them raises the log-likelihood, so the
estimates are not a maximum" (`mm55-after2.txt`). It had followed the
ridge it left to its other end. (Toward the wall the likelihood rises:
the fit from (0, -7.44) ends at -204.454477 with K at -5, code 8.)

The first fix (driver 2, section 11) refused a "far" run that ended
more than the band's span beyond the band. That distance rule kept the
true maximum of fn_mmlin by 0.020 of a span (section 12) and was
replaced, at the coordinator's direction, by the rule of section 13: a
far run is kept only when it is a maximum. The ridge test now also
asserts, on its fit and on 4 roundings, no `frmtmb_nl_pole_start` and a
non-NULL `nl_limit_message()`.

## 11. Final driver 2 (`dev/nlpole2-final2.sh`, `final2.txt`)

This build had the span rule, since replaced (section 13); its numbers
stand for that build only. On it: install, test-fit-restart.R on both arms, mm55 on
both arms, acc, the survey on both arms (job lists fixed), the plain
tier, OpenBLAS 0.3.26 and 0.3.32 (the nonlinear files and the ulp rows)
and the check. Sessions and the gated tier are not rerun: the fix only
refuses more "far" runs, and driver 1 ran both with the wider rule.
Ran 2026-12-06 04:09 to 07:39.

- install: `INSTALL EXIT 0`; `man/` unchanged.
- tests: test-fit-restart.R on the lane's build `pass=310 fail=0 err=0
  skip=0 warn=0` (`tfr-final-files/`); on rellib-r27 `pass=265 fail=26
  err=2 skip=0 warn=6` (`tfr-before-final-files/`), every failure,
  error and escaped warning in the five new tests (the same DETAIL
  counts by test as in section 9); the 9 added assertions of the ridge
  test pass on 0.87.1.
- mm55 (`mm55-final.txt`, `mm55-before-final.txt`): the five roundings
  are line for line those of 0.87.1 (k 0 and 3 at -206.271197 with the
  limit warning, k 1, 2, 4 at -206.277640 with the standard-error
  warning; `nl_limit_message()` non-NULL on all five; no pole-start
  message).
- acc: the section 1 table line for line; past 20 of 20 at the best
  start, 0 warned; two 20 of 20 at the maximum, 0 warned; sq 1 wall set
  at all 7 x0; ULPSUM as in section 8, line for line, no warning on the
  100 fits.
- survey (`accsum2.txt`, `dev/nlpole2-accsum.sh before after`): 25 jobs
  each arm, every COST line of the before arm says "arm before" with
  rellib-r27 on its `lib:` line. `ALL rows 2555 differ 3`:

  ```
  bernoulli mm 22 (fresh): before -206.007057, Vm 1.668e8, K 2.075e9, frmtmb_warning
                           after  -205.523827, Vm -0.197, K -6.394, no warning
  binomial mm 22 (fresh):  before -643.501398, Vm 7.212e6, K 9.781e7, frmtmb_warning
                           after  -638.885255, Vm -0.1775, K -6.327, no warning
  fn_mmlin n 50 seed 5 (limit, start at the truth): same value 10.755563 and
                           estimates; after adds frmtmb_nl_pole (a "far"
                           start beat the given start's fit)
  ```

  The first two are the "far" start reaching the maximum beyond the
  band (6614's row among them). The third is the warning path of a
  given start; it is true (section 12).
  Cost: `COSTSUM before jobs 25 escapes 1984 holes 12 past 11 evals
  4088238 in escape 1452`; `after ... escapes 1989 holes 12 past 11
  evals 4091775 in escape 4989`, 3537 more evaluations (0.09 percent),
  from 58 "far" starts in 29 calls of the escape and 5 more calls (the
  chain). The wall reading: 2766 calls of `nl_pole_walls()` in 4.48 s
  before, 2798 in 17.71 s after (868 calls of `nl_mono_walls()`, 366
  of them read), 13.2 s more over runs of 786.7 and 808.2 s (the secs
  are wall time beside other lanes and not comparable to that
  precision).
- plain (`plain.log`): `PLAIN ran 579 of 579`, every `lib:` line the
  lane's library, warn=0 on every file; one failure, `test-codemeta.R`
  (pre-existing).
- ob: 0.3.26 and 0.3.32 with LAPACK, test-fit-restart.R `pass=309
  fail=0`, test-nl-starts-control 21, test-nl 92, test-nl-start 59, all
  fail 0 err 0 warn 0; the ulp rows 20 of 20 on all five designs on
  both (worst rel 1.95e-13). `dev/ciharden-out/` deleted.
- check (`dev/nlpole2-check/check.txt`): `Status: 1 NOTE`, "checking
  HTML version of manual ... NOTE / Skipping checking math rendering:
  package 'V8' unavailable", the expected one; tests OK (89 min).

## 12. The fn_mmlin warning: true

`dev/nlpole2-mmlin.R` (`mmlin.txt`, one R process, approved by the
coordinator): lane nlstop2's limit row fn_mmlin, n 50, seed 5, gaussian
`Vm * x / (K + x)` on y = 0.5 x + N(0, 0.2), x in U(0, 1), `start` at
(Vm 1, K 1). Walls K = -x from -0.9660 to -0.0145 (span 0.951).

```
RUN from 1 1 -1.32343                    -> 47487.8 87499.6 -1.63405 objective -10.755517 code 1
RUN from 47487.8 87499.6 -1.63405        -> 6.78232e+10 1.2497e+11 -1.63405 objective -10.755563 code 0
RUN from 6.78232e+10 -1.4417 -1.63405    -> 6.78232e+10 -2.58876 17.2466 objective 11954966.393067 code 0
RUN from 0 -1.4417 -1.32343              -> -0.601184 -1.89706 -1.66746 objective -12.426217 code 0
RUN from -0.601184 -1.89706 -1.66746     -> the same, objective -12.426217 code 0
ESCAPE returns fit TRUE ll0 10.755563 ll1 12.426217 kind far
RETURNED ll 10.755563 code 0 beta 6.78232e+10 1.2497e+11
DEFAULT ll 12.426217 code 0 beta -0.601184 -1.89706 warn - msg frmtmb_nl_pole_start
```

The fit from the given start stops on the ridge to the linear limit
(Vm 6.8e10, K 1.25e11; its standard errors say a step still rises). Of
the two "far" runs, the one from the fit's other coefficients ends far
off (objective 1.2e7); the one from the default start ends at Vm
-0.601, K -1.897, code 0, log-likelihood 12.426217, 1.670654 above the
fit, and its refit ends at the same point, code 0. It was kept: not
pressed, and 0.931 beyond the band's lower end, within the span rule's
bound (0.951). The default fit (no `start`) returns that point with the
pole-start message and no warning. So the warning is true. The value
did not move because frm() keeps a caller's `start`: where the escape
beats a fit from a given start, frm() returns the caller's fit and
warns (`frmtmb_nl_pole`, "Give a `start` on the other side of the
poles"), as it has since the pole restart was added; it moves only a
default fit. No fix.

This row was a third measurement of the span rule, and the closest: a
true maximum 0.979 of the span beyond the band (0.931 of 0.951), kept
by 0.020. Any bound from 1 to 45 spans separated the three designs
measured, which is no evidence for any one bound, so the rule was
replaced (section 13).

## 13. The far keep rule: a far run is kept only when it is a maximum

Superseded by section 15: the far start no longer waits for the limit
check, any lost standard error refuses (not only the three reasons
below), and a coefficient on a bound is allowed under the KKT
conditions. The measurements below are of the driver 3 build.

`nl_far_at_max(r)` (R/fit-restart.R), on the refit of a far run, after
the existing "pressed" refusal: the refit is kept only where
(a) its optimizer code is 0, or the fit-end check found its nonzero
code at the maximum (`frmtmb_converged_at_max` held with the refit);
(b) no coefficient is on a bound of the optimizer's box
(`fit_outer_box()`); (c) the standard-error check's own analysis,
`se_fit_analysis(fit, force = TRUE)`, loses no standard error for
"concave" (a step still raises the log-likelihood), "nocurv" or
"nonfinite". (c) is the analysis that produced mm 55's warning; no new
check was written. No distance term: the maximum test alone separates
every measured case.

Measured on the final build (driver 3), `dev/nlpole2-farcost.R`
(`farcost-f3.txt`; the same answers under OpenBLAS 0.3.26 and 0.3.32,
`ob3-<ver>-farcost.txt`):

```
binomial 6083, seeds 9001 to 9020: 20 far refits, code 0, nothing lost: at max TRUE, K -5.47226 to -7.38372, kept
bernoulli mm 55, the roundings that stop at the second place (k 1, 2, 4; k 0, 2, 3 under OpenBLAS): FAR K -228.932 code 0 ll -206.257557 | at max FALSE | lost concave: refused
  every rounding k 0 to 4: the fit of 0.87.1 (-206.271197 or -206.277640), limit TRUE, no pole-start message
fn_mmlin n 50 seed 5: FAR K -1.89706 code 0 ll 12.426217 | at max TRUE | lost -: kept (default fit 12.426217; with start the warning)
FARCOST calls 25 | as called total 0.00 s, mean 0.0000 s | cold mean 0.0014 s, max 0.0050 s
```

(22 "at max TRUE" lines: 20 binomial and 2 fn_mmlin.) Cost per far run:
as called, 0.00 s on 25 calls together (under proc.time()'s 10 ms tick;
the refit's own fit-end check has cached the analysis); cold, with that
cache entry removed, a mean of 1.4 ms over 10 calls each and at most 5
ms (1.2 ms mean under OpenBLAS 0.3.32).

## 14. Final driver 3 (`dev/nlpole2-final3.sh`, `final3.txt`)

The final build. Ran 2026-12-06 07:47 to 11:52.

- install: `INSTALL EXIT 0`; `man/` unchanged.
- tests, reference BLAS: test-fit-restart.R `pass=313 fail=0 err=0
  skip=0 warn=0` (`tfr-f3-files/`); on rellib-r27 `pass=265 fail=26
  err=2 skip=0 warn=6` (`tfr-before-f3-files/`), every failure, error
  and escaped warning in the five new tests, DETAIL counts by test as
  in section 9. On rellib-r27 the ridge-beyond-band test stops at its
  first seed (subscript out of bounds on the missing message), so its
  fn_mmlin block is not reached there: its failure on 0.87.1 is not
  observed. Every test-nl*.R file (`nl-f3.log`, 10 of 10): fail 0 err 0
  warn 0 (test-nl-brms.R 11 skips, test-nl-stan-funs.R 2, as gated or
  as on 0.87.1).
- mm55 (`mm55-f3.txt`): the five roundings line for line those of
  0.87.1 (`mm55-before-final.txt`). fn_mmlin (`mmlin-f3.txt`): as in
  section 12, line for line.
- acc (`acc20-f3.txt`, `past-f3.txt`, `two-f3.txt`, `ulp-f3.txt`): the
  section 1 table line for line; past 20 of 20 at the best start, 0
  warned, 20 with the message; two 20 of 20, 0 warned; sq 1 wall set at
  7 of 7 x0; ULPSUM as in section 8.
- survey (`accsum3.txt`), before on rellib-r27 and after on the final
  build, 25 jobs and 2555 rows each: `ALL rows 2555 differ 18`.
  - fresh bernoulli mm 22: before -206.007057 (K 2.075e9), warned;
    after -205.523827 (K -6.394), no warning.
  - fresh binomial mm 22 (6614): before -643.501398 (K 9.781e7),
    warned; after -638.885255 (K -6.327), no warning.
  - limit Cstart (`start` at the truth), fn_mmlin: 16 rows (n 50 seeds
    2, 3, 5, 8, 9; n 200 seeds 1, 3, 4, 6, 7, 8, 9, 10; n 1000 seeds 3,
    7, 8), each with the same value and estimates (the fit from the
    given start, on the ridge, K 6.3e9 to 3.2e11, already warned
    `frmtmb_warning`) and now also `frmtmb_nl_pole`: a far run that
    passed the maximum test beat it. Under the span rule only seed 5 of
    n 50 warned: the other 15 maxima lie more than a span beyond the
    band, so the span rule refused 15 true maxima by this test. Their
    values are not in the log; seed 5's is (section 12: 12.426217
    against 10.755563).
  - cost: `COSTSUM before jobs 25 escapes 1984 holes 12 past 11 evals
    4088238 in escape 1452`; `after ... escapes 1989 holes 12 past 11
    evals 4091840 in escape 5054`: 3602 more evaluations (0.09
    percent), 58 far starts in 29 calls. The wall reading: 2766 calls
    of `nl_pole_walls()` in 5.10 s before, 2813 in 15.09 s after (868
    calls of `nl_mono_walls()`, 366 read), over 775.8 and 778.6 s.
- plain (`plain.log`): `PLAIN ran 579 of 579`, every `lib:` line the
  lane's library, warn=0 on every file; one failure, `test-codemeta.R`
  (codemeta.json 0.87.0 against DESCRIPTION 0.87.1, pre-existing at
  259949fc). test-fit-restart.R pass=313.
- ob, 0.3.26 and 0.3.32 with LAPACK: test-fit-restart.R `pass=312
  fail=0` on both (one assertion fewer than reference BLAS: the
  ridge test's `frmtmb_nl_limit` branch runs on the stop OpenBLAS does
  not take); every test-nl*.R fail 0 err 0 warn 0 on both, the same
  counts as reference BLAS; ULPSUM 20 of 20 on all five designs (worst
  1.95e-13); past 20 of 20, two 20 of 20, sq 7 of 7. The acceptance
  table differs in one row on both versions: hill hole 0.3 seed 9 stays
  49.683 short, warned `frmtmb_nl_multistart_unsettled` (the sign
  probe's refit ended at code 1 there, so the escape does not run: the
  filed LOW item of section 7), where reference BLAS reaches the
  maximum. `dev/ciharden-out/` deleted.
- check (`dev/nlpole2-check/check.txt`): `Status: 1 NOTE`, "checking
  HTML version of manual ... NOTE / Skipping checking math rendering:
  package 'V8' unavailable": the expected one, not new against
  259949fc. Tests OK.
- Not rerun on the final build: sessions and the gated tier (driver 1,
  section 10: 27 of 27 sessions, 0 untagged LEAK; gated 39 of 39). The
  change since driver 1 only decides which far runs are kept.

## 15. Fix round (review dev/reviews/2026-12-06-nlpole2.md, verdict FIX)

Each finding's script was rerun on the build before the fix (the
driver 3 build) first; logs `dev/nlpole2-out/rv-*-pre.txt`.

- Finding 1 (MEDIUM, silent), `nlpole2-rv-sinh.R`: `a / (sinh(b) - x)`,
  y = 1 / (6 - x) + N(0, 0.05), seeds 1 to 5: before the fix the
  default fit stopped at b -16.2 to -17.6, code 0, no condition, 248.001
  to 295.157 short (`rv-sinh-pre.txt`), limit message FALSE on 5 of 5.
  Fix: the far start no longer asks `nl_limit_message()`; every fit
  beyond a band that does not hold it runs from past the other end, and
  `nl_far_at_max()` decides. After (`rv-sinh-post.txt`): 5 of 5 at the
  maximum (short -0.000 to 0.000), with the pole-start message; cube,
  pow5, exp unchanged at the maximum; `a / (b - x)` seed 5 still 284.454
  short, warned (finding 2, filed).
- Finding 3: `nl_far_at_max()` refuses any lost standard error (the
  review measured eigmin >= 7.4e-5 and no lost reason on all 34 kept
  far runs).
- Finding 4, `nlpole2-rv-ebound.R`: before the fix 6 of 10 ended on the
  ridge, 3.525 to 7.787 short, warned (`rv-ebound-pre.txt`). The far
  run reached the constrained maximum, lost only `c_(Intercept)` as
  "bound", gradient 137 in c, eigmin 5.168 (`rv-farkeepE-post.txt`).
  Fix: a coefficient on a bound is allowed where its gradient points
  out of the box and the analysis loses it only as "bound", the free
  coefficients nothing. After (`rv-ebound-post2.txt`): 10 of 10 at the
  maximum (6 with the pole-start message), warned `frmtmb_warning` (the
  standard error of c on its bound), as the fit from (0, -1, -3) is.
- The ungated far start changed two wall tests' fits
  (`dev/nlpole2-wallcase.R`, `wallcase-before.txt`,
  `wallcase-after.txt`): bernoulli band seed 3 with the pole on a row,
  -240.012263 (b -0.005) on 0.87.1, now -222.862547 at b -4.3915, a far
  run with code 0 and nothing lost; binomial binnear seed 5, -1319.393230
  (b 0.197) now -1217.939380 at b -4.56073. Both still warn
  `frmtmb_nl_pole_wall` (the supremum on the row's pole stays above). The
  tests now assert that no gap run is kept (`gap_start_kept()`) and that
  b is outside the hole, in place of "no pole-start message".
- Findings 2 and 7 filed in the lane's backlog subsection with the
  review's numbers (`rv-p4s4-post.txt`: the four-pole row unchanged by
  this round's fix, -467.106378, code 1, warned).
- Finding 5: NEWS numbers are the logs' (588.2 to 683.3, 1284.7 to
  3993.4, K 8.3e7 to 7.3e9); long sentences split.
- Finding 6: the commit message cites no dev/ file; the backlog line
  that cited a local log cites this file.
- New test "a fit beyond a band is restarted past its other end on any
  ridge" (sinh seed 1, ebound seed 1): on rellib-r27 4 failures, 267.4258
  and 6.730109 short (`tfr-before-fx-files/`); on the fixed build
  test-fit-restart.R `pass=319 fail=0 err=0 skip=0 warn=0`
  (`tfr-fx-files/`).

Driver 4 (`dev/nlpole2-final4.sh`, log `final4.txt`) ran 2026-12-06
12:22 to 17:35 on the final build:

- install: `INSTALL EXIT 0`; `man/` unchanged.
- tests, reference BLAS: test-fit-restart.R `pass=319 fail=0 err=0
  skip=0 warn=0` (`tfr-f4-files/`); on rellib-r27 `pass=267 fail=30
  err=2 skip=0 warn=6` (`tfr-before-f4-files/`), every failure, error
  and escaped warning in the six new tests (the section 9 counts, and 4
  FAIL in "... on any ridge"). test-nl*.R (`nl-f4.log`, 10 of 10): fail
  0 err 0 warn 0.
- far check (`farcost-f4.txt`): 20 binomial far runs kept, the mm 55
  run refused ("concave"), fn_mmlin kept at 12.426217; 25 calls, 0.00
  s as called, cold mean 1.1 ms, at most 6 ms. mm55 (`mm55-f4.txt`):
  the five roundings those of 0.87.1. fn_mmlin (`mmlin-f4.txt`): as in
  section 12.
- the review's rows: sinh 5 of 5 at the maximum (`rv-sinh-f4.txt`;
  rellib-r27 248.001 to 295.157 short, silent, `rv-sinh-before-f4.txt`),
  `a / (b - x)` seed 5 still 284.454 short and warned (filed); ebound 10
  of 10 at the maximum (`rv-ebound-f4.txt`; rellib-r27 6 of 10 short,
  3.525 to 7.787, `rv-ebound-before-f4.txt`); the wall cases as above
  (`wallcase-f4.txt`). farkeep (`rv-farkeep-f4.txt`): 40 far runs kept,
  34 with no lost standard error (least Hessian eigenvalue at least
  7.365e-5) and 6 constrained maxima with only `c` lost as "bound"
  (gradient 99.8 to 203 out of the box, eigmin 2.047 to 6.307); the
  ridge stops asked directly (fn_mmlin n 50 seeds 2, 3, 5, 8, 9, lost
  "flat"; mm 55) answer FALSE; 0 stale caches.
- acc (`acc20-f4.txt`, `past-f4.txt`, `two-f4.txt`, `ulp-f4.txt`): the
  section 1 table line for line; past 20 of 20 at the best start, 0
  warned; two 20 of 20, 0 warned; sq 7 of 7; ULPSUM as in section 8.
- survey (`accsum4.txt`), rellib-r27 against the final build, 25 jobs
  and 2555 rows each: `ALL rows 2555 differ 18`, the same 18 rows as
  driver 3 (2 mm 22 rows fixed, 16 fn_mmlin rows with `start` now also
  warned, true). Cost: `COSTSUM before ... evals 4088238 in escape
  1452 secs 783.3`; `after ... evals 4152697 in escape 65911 secs
  762.7`: 64459 more evaluations (1.58 percent), from 956 far starts in
  478 calls of the escape. Most are on Michaelis-Menten fits with K > 0,
  beyond their band: limit job A (mm, decay, logis, emax, 360 fits) went
  from 120274 to 170107 evaluations (1.41 times) and 33.1 to 35.6 s of
  wall time; job B unchanged (44298). The wall reading: 2766 calls in
  3.98 s, 2813 in 15.31 s.
- plain (`plain.log`): `PLAIN ran 579 of 579`, every `lib:` line the
  lane's library, warn=0; one failure, `test-codemeta.R`
  (pre-existing).
- ob, 0.3.26 and 0.3.32 with LAPACK: test-fit-restart.R `pass=318
  fail=0` on both (the ridge test's limit branch, as before); every
  test-nl*.R fail 0 err 0 warn 0; ULPSUM 20 of 20 on all five designs;
  past 20 of 20, two 20 of 20, sq 7 of 7; far check 22 kept, mm 55
  refused; the acceptance table as reference BLAS but hill hole 0.3
  seed 9 (49.683 short, warned unsettled, the filed item).
- gated (`gated.log`): `GATED ran 39 of 39`, fail 0 err 0 warn 0, no
  skip; every `lib:` line the lane's library.
- sess (`sess.log`): `SESS ran 27 of 27`; fail 0 err 0 in every session
  but core's three, each with only the codemeta failure; 0 untagged LEAK
  lines.
- check (`dev/nlpole2-check/check.txt`): `Status: 1 NOTE`, "checking
  HTML version of manual ... NOTE / Skipping checking math rendering:
  package 'V8' unavailable", the expected one; tests OK.

Coverage of the fix round by tests: the sinh gate and the bound rule by
"a fit beyond a band is restarted past its other end on any ridge"
(seen to fail on rellib-r27); the refusal of "concave" by the ridge test
(mm 55). The refusal of a far run that loses a standard error as "flat"
is measured (farkeep's ridge stops) and, after driver 4, pinned by
the test "a far run that stops on a ridge is not kept" (fn_mmlin n 50
seed 2: the ridge stop from (1, 1) loses "flat" and nl_far_at_max()
refuses it; the maximum at K about -2.95 loses nothing and is kept;
the default fit reaches it with the message). test-fit-restart.R on
the lane's build, reference BLAS, one process: `pass=326 fail=0 err=0
skip=0 warn=0` (`tfr-flat-files/`). On rellib-r27 (`tfr-flat-before-
files/`, `pass=268 fail=30 err=3 warn=6`) the test's first assertion
passes (0.87.1's analysis also loses both as "flat") and the second
errors: `nl_far_at_max()` does not exist. 0.87.1 has no far start, so
it never kept such a run: the test is a regression guard of the rule,
not of a defect of 0.87.1. It has not run under OpenBLAS.

## 16. The consolidation's random-slope case: order, not the keep rule

Probe `dev/rel088-ms4-nlslope.R` of the consolidation worktree, copied
to `dev/nlpole2-ms4.R`: `a / (x + b)`, `a ~ 1 + (1 + t | g)`, `b ~ 1`,
the band data (1 / (x - 2), no rows within 0.3 of 2), t = 2000 + 3 z,
`autoscale = FALSE`. Seeds 1 to 3 (`ms4-before13.txt`, rellib-r27;
`ms4-after5.txt`, the lane's build):

```
                 0.87.1        lane          fit from the hole start
seed 1 autoscale_off -9.811533  -26.898463   -9.811533
seed 2 autoscale_off -27.592949 -27.592949   15.179955
seed 3 autoscale_off -0.227251  -0.227441    11.619482
seed 1 default       -27.003228 -26.992291   (both code 1, warned)
```

Trace (`dev/nlpole2-ms4trace.R`, `ms4trace-before.txt`,
`ms4trace-after.txt`): the fit before the escape is -567.099524 on both
builds. On 0.87.1 the escape runs two hole starts in order: from the fit
(ends at objective 26.984409, code 0), then from the default start (0,
-1.9971, 0.32817, 0, 0, 0), which ends at 9.811533 and is kept. On the
lane's build two "far" starts run first (end at 579.838908 and
583.182570, neither beats the fit, nothing kept, `nl_far_at_max()` never
asked); then the same two hole starts: the first ends at 26.984409 as on
0.87.1, and the second, from the same outer point, ends at 26.898463,
code 1, with the last coefficient at 1956.1 instead of -195.14, and is
kept (its refit 26.898463, code 1, warned). The chain's second call
keeps nothing.

So no run is refused that 0.87.1 kept, and the keep rule never runs.
The difference is the inner (Laplace) solve: TMB starts it from the
random effects of the objective's last best point, so a run's end on
this random-slope model depends on the runs made before it on the same
objective. On 0.87.1 the default-start hole run inherited the first
hole run's random effects and reached 9.81; after the far runs it does
not. Made independent of order, it does not either: with the
objective's state restored to the fit's before every run, the same run
ends at 26.894468 (`ms4trace-after2.txt`), and with the random effects
also set to 0, at 26.892202 (`ms4trace-after4.txt`). The 9.81 of 0.87.1
is one order's luck: on seeds 2 and 3 both builds stop 42.8 and 11.8
below the hole-start fit, and with autoscale on, seed 1 stops at -27.0
on both. Both of those experiments were taken out again: neither
reaches 9.81, and the order dependence is the filed four-pole item,
which now carries this case. `R/` is as in driver 4.

## Bump and floor

Minor: three BREAKING behavior changes of the default fit (NEWS).
No new floor: no dependency or version requirement changes. No
extension changed: their versions and floors stay as at 259949fc.

## Status

Code, tests, NEWS and backlog done; drivers 1 to 4 done (sections 10,
11, 14 and 15). The final rules are those of section 15 (the far start
for every fit beyond a band, kept only at a maximum). The
consolidation's random-slope case is section 16: no change to R/.
Nothing committed.

## Commit message

frmtmb: read poles of a denominator affine in a monotone g(coef)

The restart of a nonlinear fit from past the poles of its body
(nl_pole_escape(), R/fit-restart.R) read only a denominator affine in
the coefficient itself. Each defect below was measured on 0.87.1
against this build; seeds and designs are given with each.

- a / (exp(b) - x) has a pole at b = log(x_i) for each row, and its
  denominator is not affine in b. On y = 1 / (2 - x) + N(0, 0.2), 400
  rows of U(0.05, 4), seeds 1 to 20, the default fit stopped 588.2 to
  683.3 (no rows within 0.3 of 2) and 1284.7 to 3993.4 (every row)
  below the exact profile maximum, code 0, no condition, on 40 of 40
  draws. New nl_mono_walls(): a denominator whose second-to-first
  central difference ratio is one number on every row is affine in one
  g of the coefficient; if g is monotone (checked on a grid and on the
  walks), each row's wall is found by a walk and a bisection, with one
  evaluation of the body per step reading every row at its own value
  (nl_body_at(move =)). After: 40 of 40 at the maximum, with the
  pole-start message. a / (b^3 + x^3) (pole at x = -2, x in U(-4, 4))
  was 20.8 to 1758.1 short on 40 of 40, 22 warned; after, 37 of 40 at
  the maximum, and the 3 others warned frmtmb_nl_multistart_unsettled
  as before (the escape does not run after an unsettled sign probe;
  filed). a / (log(b) - x): 21 of 40 short, up to 3330.8; after 0 of
  40, after a step of |b| / 4 where b sits at the edge of the domain
  (7.5e-12). a / (sinh(b) - x), y = 1 / (6 - x) + N(0, 0.05), 200 rows
  of U(0.1, 5), seeds 1 to 5: 248.001 to 295.157 short, silent; after,
  5 of 5 at the maximum. b^2 - x (two walls a row) and 1 + exp(b * x)
  are not read.
- A fit beyond one end of the poles was not restarted past the other
  end. Binomial Vm * xp / (K + xp), the pole at K = -6, seeds 9001 to
  9020: the default ended on the ridge to the linear limit at K 8.3e7
  to 7.3e9, warned, 8.308 to 21.315 below the best of five fixed
  starts. Every fit beyond a band of poles that does not hold it now
  runs from past the other end ("far" start); the ridge to the limit
  reaches both ends. A first version asked the limit check first, and
  missed the sinh ridge above, which the check does not see. After, 20
  of 20 at the best start, no warning (and 20 of 20 on seeds 1 to 20,
  5.0 to 29.1 short before).
  A far run is kept only when it is a maximum (nl_far_at_max()): code 0
  or a code the fit-end check finds at the maximum; no standard error
  lost in the standard-error check's analysis (se_fit_analysis()), for
  any reason; and at a coefficient on a bound of the box, a gradient
  that points out of the box, with that coefficient lost only as
  "bound" (the Karush-Kuhn-Tucker conditions); the existing refusal of
  an end pressed against a wall stays. Measured cases: the 20 binomial
  maxima above are kept (code 0, nothing lost, K -5.47 to -7.38); on
  bernoulli Vm * xp / (K + xp) (mm_data(55) of test-fit-restart.R),
  whose fit stops on the ridge at one of two places by rounding, the
  run from the second ends at K -228.9, 0.020 higher, lost "concave",
  and is refused, so every rounding keeps 0.87.1's fit with
  nl_limit_message() non-NULL (a version that kept it failed the ridge
  test under OpenBLAS 0.3.26 and 0.3.32); gaussian Vm * x / (K + x), y
  = 0.5 x + N(0, 0.2), 50 rows, seed 5, keeps its run at K -1.897,
  12.426217 against the ridge fit's 10.755563; ridge stops of that
  design that lose both standard errors as "flat" are refused; c + Vm *
  x / (K + x) with lb = 0 on c, y = -0.1 + 0.5 x + N(0, 0.1), 100 rows,
  seeds 1 to 10, keeps the constrained maximum (c lost only as "bound",
  gradient 99.8 to 203 out of the box), where 0.87.1 was 3.525 to 7.787
  short on 6 of 10. Of 40 far runs kept on the review's ridge designs,
  34 lose no standard error (least Hessian eigenvalue at least 7.4e-5)
  and 6 are those constrained maxima. A bound on the distance beyond the
  band, tried first, kept the seed 5 maximum by 0.020 of a span and
  refused 15 others that pass this test; no distance term remains. The
  test costs 0.00 s per far run as called (25 calls under a 10 ms tick:
  the refit's own fit-end check has cached the analysis) and 1.1 ms
  mean, 6 ms at most, with that cache cleared.
  On two wall tests the far start finds a higher maximum beyond the
  rows (bernoulli, -240.012263 to -222.862547; binomial, -1319.393230 to
  -1217.939380), and the supremum warning on the row's pole stays.
- Two poles in one body moved one coefficient per run: a / ((x + b) *
  (x + c)), poles at x = 1 and 3, seeds 1 to 20, 18 of 20 stopped 353.4
  to 404.2 short. nl_pole_escape_on() runs the escape again from each
  fit it keeps (at most 3 more times) and the message names each start;
  a third start holds the coefficients a band holds at the fit. After,
  20 of 20 at the maximum. The carried check is read against the fit
  before the chain: on two outlying rows side by side (seed 7001) the
  second call moved the pole between them, 53.6 higher, and the warning
  names both rows.
- (x + b)^2 with every x above about 2e4 passed the affine test and its
  walls were read at -x / 2 (x0 2e4 to 1e7: 2 wall sets before, 1
  after). An affine reading is now checked at its walls; where a row's
  value there is above its rounding, the wall moves to the secant's
  root: the central slope put the walls of x + b 1.7 from -x at x near
  1e7, where adjacent walls are 0.02 apart.
- nl_row_loglik_at() evaluated the body outside its warning
  suppression; refits of a / (log(b) - x) stepped to b < 0 and leaked 53
  "NaNs produced" warnings.

Twenty roundings of each design's response (y (1 + 2e-15 k), k 1 to
20) reach the maximum with the message, worst relative gap 4.7e-14,
and under OpenBLAS 0.3.26 and 0.3.32 with LAPACK 1.95e-13.
test-fit-restart.R (seven new tests, assertions added to three) on
0.87.1: pass=268 fail=30 err=3 warn=6, every failure, error and
escaped warning in the new tests; the seventh, which pins the refusal
of a far run lost as "flat", errors there for want of nl_far_at_max()
(0.87.1 had no far start). Two suspected defects were closed by
argument, without a change: that a gap run refused for a higher point
toward a wall could hide an interior maximum (a refused run that beat
the fit is always warned about), and that an end level toward both
walls in a dense gap is no proof of a supremum (it is within 1e-10
|f0| of every probe, kept or refused).

Bodies with no pole: the survey of nonlinear designs used since the
nonlinear stop checks (fresh rows, scan rows and the limit battery),
2555 rows on each arm, differ on 18. Two are the binomial
and bernoulli mm 22 rows, now at the maximum (-643.501398 to
-638.885255, the value a start beyond the poles reaches there, and
-206.007057 to
-205.523827) and no longer warned. Sixteen are fn_mmlin rows with
`start` at the truth (n 50, 200, 1000), whose fit from the given start
is on the ridge (K 6.3e9 to 3.2e11) and already warned: value and
estimates are unchanged, and frm() now also warns frmtmb_nl_pole, that
a far run that is a maximum beat it; frm() keeps a caller's start. On
n 50 seed 5 the run reached 12.426217 against 10.755563, the point the
default fit returns. Cost on the survey: 64459 more optimizer
evaluations of 4088238 (1.58 percent), from 956 far starts in 478 calls
of the escape, most on Michaelis-Menten fits with K > 0 (one job of 360
such fits: 120274 to 170107 evaluations, 33.1 to 35.6 s), and 11.3 s
more in nl_pole_walls() (2766 calls in 3.98 s, 2813 in 15.31 s) over
about 770 s.

Validated: test-fit-restart.R pass=326 fail=0 on reference BLAS
(with the "flat" ridge test; 318 of the file before it under OpenBLAS
0.3.26 and 0.3.32) and every test-nl*.R file with 0 failures on all
three BLAS; plain tier 579 of 579 files, gated tier 39 of 39, 27
one-session runs with no untagged LEAK line, the only failure
test-codemeta.R (codemeta.json 0.87.0 against 0.87.1, pre-existing);
R CMD check --as-cran 1 NOTE, the V8 math rendering of the HTML
manual.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
