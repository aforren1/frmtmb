# Lane nlpole: a pole inside dense data, and the hole run's keep rule

Round of 2026-11-22, base 00c68f48 (frmtmb 0.84.0). Worktree
`frmtmb-wt-nlpole`, branch `wt-r85-nlpole`, library `wt-nlpole-lib`,
before arm `rellib-r23`. Brief: `round-briefs/r085-nlpole.md`, items
5189 (HIGH), 5199 (MEDIUM), then LOW 5216, 5208, 5236, and cases for
5244 and 5250.

Scripts are `dev/nlpole-*.R` and `-*.sh`; logs are under
`dev/nlpole-out/` (gitignored, local). Every number below is pasted
from a log named beside it. "Before" is rellib-r23; "after" is the
lane's final build (install 7) unless a section names another.

Status: see the end.

## What changed

- `R/fit-restart.R`:
  - new `nl_pole_jumps()`: the gaps between adjacent walls across which
    the response jumps much further than the jumps around it (section
    2); new `nl_pole_response()`: the response of a body of `mu`, as a
    proportion of its trials;
  - `nl_pole_walls()`: optional argument `y`; returns `below`, `above`
    (the nearest wall on each side) and `jumps`; the affine test allows
    each row's rounding (16 eps of its value; section 5, the dilution);
  - `nl_pole_escape()`: starts in the jump gaps as in the holes (same
    two runs, kind "hole", duplicates dropped); the keep rule of a hole
    run and its refit is `nl_wall_rises()` in place of "no nearer a
    wall than the median gap" (section 3); a gap run or refit that beat
    the fit and was refused against a wall is reported when nothing is
    kept (`refused$why = "wall"`);
  - new `nl_wall_rises()` and `nl_wall_steps`;
  - `nl_denoms()`: also the base of a positive literal power that is the
    denominator of `/` (section 5);
  - `nl_pole_refused_message()`: a second reason, the wall;
  - roxygen of `nl_pole_holes()` and `nl_pole_escape()`.
- `R/se-check.R` (5208; outside the lane's area): `separation_check()`
  sends a nonlinear body to the new `sep_certificate_nl()` (placed after
  `sep_links`). No wording of the standard-error check changed.
- `R/fit.R`: the `@param nl_starts` text only (the jump starts, and that
  a pole the response does not mark is not sought);
  `man/frmtmb_control.Rd` regenerated.
- `tests/testthat/test-fit-restart.R`: header lines, helpers
  `dense_data()` and `reaches()`, seven tests at the end of the file.
- `NEWS.md`: a `# frmtmb (development version)` section, `## Fitting`,
  four bullets (two BREAKING).
- `dev/test-backlog.md`: CLOSED lines under 5189, 5199, 5208 and 5216;
  section "Filed in the round of 2026-11-22", `### From lane nlpole`, six
  items.
- `dev/nlpole-*` scripts and this file. Every new function is `@noRd`.

No extension, compat rule or brmsport row changed.

## 1. Reproduction of 5189 on rellib-r23

`dev/nlpole-repro.R` (`NLPOLE_ARM=before`, log `repro-before.txt`). The
review's dense design: `a / (x + b)`, y = 1 / (x - 2) + N(0, 0.2), 400
rows of U(0, 4), no hole, `set.seed(seed)`. GLOB is the exact profile
maximum (a and sigma profiled out in closed form, every gap between
adjacent walls and both ends maximized by `optimize()`,
`dev/nlpole-common.R` `glob1()`). Seeds 1 to 3 reproduce the item to
the printed digits: 2005.274, 2100.239, 1574.743 short, code 0, no
condition.

Why every gap has to be tried, and why a scan of the gaps cannot find
the right one (`dev/nlpole-envelope.R`, log `envelope.txt`, pure R): the
profile maximum of each gap, by gap rank around the best one ("near:"
offset:value), dense seed 1:

```
dense 1 | gaps 399 | best gap 183 at b -1.9979 ll 62.796 | ends -1942.404 -1942.447
   near: -6:-1942 -5:-1941 -4:-1941 -3:-1942 -2:-1938 -1:-1586 0:63 1:-1935 2:-1938 3:-1941 4:-1941 5:-1942 6:-1942
```

The gap with the pole stands alone: the gap beside it is at the level
of the fit clear of the poles, so a coarse grid of gaps, or a search
along them, does not find it. A start in each of the 399 gaps costs
399 runs; one objective evaluation at n 400 costs 1e-5 s, a gradient
2e-5 s (`dev/nlpole-probe1.R`), a default fit about 0.03 s, so that is
about 13 times a fit at n 400, and grows as n squared.

## 2. The rule for 5189: starts where the response jumps

A pole between two adjacent rows sends the body to its extremes on both
sides, so the response of those two rows shows it. `nl_pole_jumps()`
reads the rows in the order of their walls (rows on one wall, within
1e-9 of the range, are one group with their mean response), and returns
the gaps where the jump of the response is more than log2(1000 m) times
the running median of the 41 jumps around it (m jumps), at most the 2
largest by that ratio: the sizes of `nl_pole_holes()`, reused, not
tuned. It reads the response of a body of `mu` only (as a proportion
where there are trials); a body of another parameter is not screened.
Each jump gap gets the two runs a hole gets (the rest of the model at
the fit and at the default start), and the same keep rules.

The sizes were measured before any fit was run, `dev/nlpole-jump.R`
(log `jump.txt`, pure R, `set.seed(s)` for draw s; 200 draws of each
design with a pole, 400 without, 50 at n 1e4). "any" is the share of
draws with a gap returned, "found" the share where the pole's gap is
among the 2 returned:

```
dense a/(x-2) n 50 sd 0.2          reps  200 | any 1.000 mean 3.29 max 7 | found 1.000 | qmax med 175.9 thr 15.6
dense a/(x-2) n 50 sd 1.0          reps  200 | any 0.920 mean 1.72 max 5 | found 0.920 | qmax med 43.1 thr 15.6
dense a/(x-2) n 400 sd 0.2         reps  200 | any 1.000 mean 4.58 max 10 | found 1.000 | qmax med 402.5 thr 18.6
dense a/(x-2) n 400 sd 1.0         reps  200 | any 1.000 mean 3.31 max 10 | found 1.000 | qmax med 218.5 thr 18.6
dense a/(x-2) n 4000 sd 0.2        reps  200 | any 1.000 mean 4.60 max 10 | found 1.000 | qmax med 581.2 thr 21.9
dense a/(x-2) n 4000 sd 1.0        reps  200 | any 1.000 mean 4.50 max 10 | found 1.000 | qmax med 547.4 thr 21.9
dense t3 n 400                     reps  200 | any 1.000 mean 4.50 max 10 | found 1.000 | qmax med 372.4 thr 18.6
dense poisson 0.05/(x-2) n 100     reps  200 | any 0.350 mean 0.70 max 3 | found 0.350 | qmax med 7.0 thr 16.6
dense poisson 0.05/(x-2) n 400     reps  200 | any 0.810 mean 2.18 max 8 | found 0.805 | qmax med 636.5 thr 18.6
loose 0.2/(x-1.3) sd 1.5 n 50      reps  200 | any 0.000 mean 0.00 max 0 | found 0.000 | qmax med 3.5 thr 15.6
```

With no pole (every start a false start):

```
a/(x+0.5) sd 0.2 n 400             reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 5.1 thr 18.6
MM 2x/(0.5+x) sd 0.2 n 400         reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 5.1 thr 18.6
t3 noise n 400                     reps  400 | any 0.098 mean 0.20 max 4 | found - | qmax med 9.9 thr 18.6
t3 noise n 1000                    reps  400 | any 0.195 mean 0.37 max 4 | found - | qmax med 13.4 thr 19.9
t3 noise n 10000                   reps   50 | any 0.560 mean 1.86 max 8 | found - | qmax med 24.6 thr 23.3
cauchy noise n 400                 reps  400 | any 0.998 mean 13.12 max 28 | found - | qmax med 205.8 thr 18.6
exp growth sd 1 n 400              reps  400 | any 0.002 mean 0.00 max 1 | found - | qmax med 7.2 thr 18.6
poisson MM n 400                   reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 5.3 thr 18.6
bernoulli n 400                    reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 1.0 thr 18.6
replicates 5 doses x 8             reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 1.5 thr 12.0
jittered 60 x 3 +-0.01             reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 6.4 thr 17.4
visits 10 x 40 jit 0.2 no pole     reps  400 | any 0.000 mean 0.00 max 0 | found - | qmax med 5.4 thr 18.6
step at 2 (no pole) sd 0.2 n 400   reps  400 | any 0.195 mean 0.20 max 1 | found - | qmax med 15.0 thr 18.6
```

The full table (n 20 to 1e4 for each no-pole design) is in the log; the
exponential body fires on 78 and 84 percent of draws at n 20 and 50 (its
slope makes the jumps uneven), 15 percent at 100, 0.2 percent at 400.
A start that fires with no pole costs runs only: a run is kept only if
it ends higher (section 4, cost, and section 6, no change).

What the screen does not see: a pole the response does not show beyond
its noise (the loose design, 0 of 200), a bernoulli response (jumps are
0 or 1), and a body of a parameter other than `mu`.

## 3. The keep rule (5199)

0.84.0 refused a hole run, and its refit, that ended nearer a wall than
the walls' median gap, a proxy for a supremum on a wall. A pole between
adjacent rows is always that near a wall, and so is the 5199 maximum
(0.003 from the row, median gap 0.0060 to 0.0069). Replaced by
`nl_wall_rises()`: from the end, the objective is read at 0.5, 0.9,
0.99, 0.999, 0.9999 and 1 - 1e-6 of the way to the nearest wall on each
side, the rest of the model held. The end is refused if a point is
lower by more than `nl_probe_gain()` (the point proves the end is not
the gap's maximum), or if on some side no point is higher by more than
1e-10 of the objective (the end sits on the wall to within rounding).
The standard-error bound of 0.84.0 (`nl_hole_se()`, below the span of
the walls) is unchanged.

The second condition was added after a guard-absent case failed open.
`dev/nlpole-wallsup.R`: bernoulli band data with the pole on a row
(logit p = 2 / (x - x1), x1 the first row above the hole, that row's y
1), seeds 1 to 5. On seed 3 the hole run ends 5.5e-14 from the row's
wall, where the row's probability is 1 at every point between; with the
first condition only, the end was kept: log-likelihood -149.172525,
code 1, `frmtmb_conv_code` + `frmtmb_conv_gradient` and
`frmtmb_nl_pole_start` (`wallsup-after1.txt`). The final build
(`wallsup-after3.txt`, seed 3; seeds 1, 2, 4, 5 end 0.07 to 0.14 from
the wall and are interior maxima, the same on both builds):

```
ROW seed 3 x1 2.31044 | ll -240.012263 code 0 b -0.004990 | warn - msg frmtmb_nl_pole_refused
   MSG A start with b_(Intercept) between -2.31 and -1.697, a gap that the rows' poles leave, reached log-likelihood -149.1725 against -240.0123, but frm() does not return that fit: it ends with b_(Intercept) at -2.3104397, against the pole of a row, and the likelihood rises toward that pole, where the body is infinite, so it has no maximum in the gap. Give `start` in that gap to see the fit
```

rellib-r23 returns the same fit, silent (`wallsup-before.txt`). The
rounding threshold came from the same design: on 3 of 24 roundings
(`dev/nlpole-ulp.R` WALL) the first point read 2.84e-14 above the end
and counted as a rise (`dev/nlpole-wallk.R`, `wallk.txt`); with the
threshold, 24 of 24 pass (section 7).

Loose seed 4 of the release review's design moves from -88.974473 to
-88.338285 (repro logs): its hole run ends 0.011 from a wall (median gap
0.0307), an interior maximum the 0.84.0 rule refused
(`dev/nlpole-probe3.R`).

## 4. Acceptance table of 5189 and 5199

`dev/nlpole-repro.R` on both arms (`repro-before.txt`,
`repro-after7.txt`), the table generated by `dev/nlpole-table.R`
(`table-after7.txt`). short = GLOB - logLik; "silent" no condition,
"said" a message only, "warned" a warning. dense: the review's design,
seeds 1 to 13; loose: the release review's loose design (n 50, 0.2 / (x
- 1.3) + N(0, 1.5)), seeds 1 to 12; near: 5199, seeds 1 to 3; band: the
0.84.0 band data (unchanged).

| design, seed | before: short | before | after: short | after |
|---|---|---|---|---|
| dense 1 | 2005.274 | silent | 0.000 | said |
| dense 2 | 2100.239 | silent | 0.000 | said |
| dense 3 | 1574.743 | silent | 0.000 | said |
| dense 4 | 2380.530 | silent | 0.000 | said |
| dense 5 | 1344.984 | silent | 0.000 | said |
| dense 6 | 1429.764 | silent | 0.000 | said |
| dense 7 | 1748.868 | silent | 0.000 | said |
| dense 8 | 1455.398 | silent | 0.000 | said |
| dense 9 | 1869.066 | said | 0.000 | said |
| dense 10 | 1911.044 | warned | 0.000 | said |
| dense 11 | 1651.637 | silent | 0.000 | said |
| dense 12 | 1643.895 | silent | 0.000 | said |
| dense 13 | 1622.393 | silent | 0.000 | said |
| loose 1 | 5.676 | said | 5.676 | said |
| loose 2 | 3.016 | said | 3.016 | said |
| loose 3 | 3.691 | said | 3.691 | said |
| loose 4 | 3.697 | silent | 3.061 | said |
| loose 5 | 4.842 | said | 4.842 | said |
| loose 6 | 0.000 | said | 0.000 | said |
| loose 7 | 1.166 | said | 1.166 | said |
| loose 8 | 0.353 | said | 0.353 | said |
| loose 9 | 1.280 | said | 1.280 | said |
| loose 10 | 6.858 | silent | 6.858 | silent |
| loose 11 | 0.995 | silent | 0.995 | silent |
| loose 12 | 3.110 | silent | 3.110 | silent |
| near 1 | 1510.611 | warned | 0.000 | said |
| near 2 | 1580.260 | warned | 0.000 | said |
| near 3 | 1611.408 | warned | 0.000 | said |
| band 1 | 0.000 | said | 0.000 | said |
| band 2 | 0.000 | said | 0.000 | said |
| band 3 | 0.000 | said | 0.000 | said |
SUM dense: 13 rows; before short above 0.001 on 13 (11 silent), after on 0 (0 silent)
SUM loose: 12 rows; before short above 0.001 on 11 (4 silent), after on 11 (3 silent)
SUM near: 3 rows; before short above 0.001 on 3 (0 silent), after on 0 (0 silent)
SUM band: 3 rows; before short above 0.001 on 0 (0 silent), after on 0 (0 silent)

The dense and near rows end at the profile maximum on every seed, with
`frmtmb_nl_pole_start`. 9 of the 13 dense fits end at code 1 ("false
convergence (8)") with no warning, at the same log-likelihood to 8
decimals as the fit from (1, -2), which ends at code 0
(`dev/nlpole-probe2.R`); frm()'s convergence check accepts both (the
maximum's standard error of b is 1e-6, the gradient in natural units
0.07 to 0.6). This is the review's finding 14 of lane nlband, not new.

The loose rows are not fixed: section 8.

## 5. LOW items

### 5216, the hole starts' misses

`dev/nlpole-low.sh` runs `dev/reviews/nlband-review-fits.R
edge,visits,two,jitter,dense` and `nlband-review-extra.R double` on both
arms (`low-before-*.txt`, `low-after*-*.txt`). shortfall below the
review's GLOB:

```
BEFORE edge k6 1 | before short 703.770 w - m -  EV 284
AFTER  edge k6 1 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 428
BEFORE edge k6 2 | before short 715.053 w - m frmtmb_nl_pole_start  EV 486
AFTER  edge k6 2 | after  short 0.000 w - m frmtmb_nl_pole_start  EV 650
BEFORE edge k6 3 | before short 756.420 w - m -  EV 239
AFTER  edge k6 3 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 389
BEFORE edge k12 1 | before short -0.000 w - m frmtmb_nl_pole_start  EV 470
AFTER  edge k12 1 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 470
BEFORE edge k12 2 | before short -0.000 w - m frmtmb_nl_pole_start  EV 400
AFTER  edge k12 2 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 400
BEFORE edge k12 3 | before short -0.000 w - m frmtmb_nl_pole_start  EV 398
AFTER  edge k12 3 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 398
BEFORE visits 1 | before short -0.000 w - m frmtmb_nl_pole_start  EV 476
AFTER  visits 1 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 476
BEFORE visits 2 | before short -0.000 w - m frmtmb_nl_pole_start  EV 510
AFTER  visits 2 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 510
BEFORE visits 3 | before short 657.064 w - m -  EV 386
AFTER  visits 3 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 529
BEFORE visits 4 | before short 676.821 w - m -  EV 418
AFTER  visits 4 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 567
BEFORE visits 5 | before short 681.966 w - m -  EV 450
AFTER  visits 5 | after  short -0.000 w - m frmtmb_nl_pole_start  EV 580
BEFORE two 1 | before short 353.384 w frmtmb_warning m frmtmb_nl_pole_start  EV 1922
AFTER  two 1 | after  short 353.384 w frmtmb_warning m frmtmb_nl_pole_start  EV 1922
BEFORE two 2 | before short 395.587 w - m frmtmb_nl_pole_start  EV 2144
AFTER  two 2 | after  short 395.587 w - m frmtmb_nl_pole_start  EV 2144
BEFORE two 3 | before short 392.716 w - m frmtmb_nl_pole_start  EV 1920
AFTER  two 3 | after  short 392.716 w - m frmtmb_nl_pole_start  EV 1920
BEFORE jitter 1 | before short 0.000 w - m -  EV 507
AFTER  jitter 1 | after  short 0.000 w - m -  EV 507
BEFORE jitter 2 | before short 0.000 w - m -  EV 499
AFTER  jitter 2 | after  short 0.000 w - m -  EV 499
BEFORE jitter 3 | before short 0.000 w - m -  EV 591
AFTER  jitter 3 | after  short 0.000 w - m -  EV 591
BEFORE dil2fold 1 | before short -0.000 w - m -  EV 746
AFTER  dil2fold 1 | after  short -0.000 w - m -  EV 746
BEFORE dil2fold 2 | before short 0.000 w - m -  EV 564
AFTER  dil2fold 2 | after  short 0.000 w - m -  EV 732
BEFORE dil2fold 3 | before short 0.000 w - m -  EV 557
AFTER  dil2fold 3 | after  short 0.000 w - m -  EV 734
BEFORE DBL a/(x + b)^2 seed 1 | default -708.787960 b 112.3715 msg - warn - | from hole 36.622810 b -1.9990
BEFORE DBL a/(x + b)^2 seed 2 | default -644.046641 b 456.0060 msg - warn frmtmb_conv_code | from hole 66.100077 b -1.9980
BEFORE DBL a/(x + b)^2 seed 3 | default -780.155761 b 491.8363 msg - warn frmtmb_conv_gradient | from hole 81.349729 b -2.0005
AFTER  DBL a/(x + b)^2 seed 1 | default 36.622810 b -1.9990 msg frmtmb_nl_pole_start warn - | from hole 36.622810 b -1.9990
AFTER  DBL a/(x + b)^2 seed 2 | default 66.100077 b -1.9980 msg frmtmb_nl_pole_start warn - | from hole 66.100077 b -1.9980
AFTER  DBL a/(x + b)^2 seed 3 | default 81.349729 b -2.0005 msg frmtmb_nl_pole_start warn - | from hole 81.349729 b -2.0005
BEFORE CUBIC default -489.126913 est 1.0936 0.047413 msg frmtmb_nl_restart warn - | from EC50 -2 39.900985 est 2.014 -1.9947
AFTER  CUBIC default -489.126913 est 1.0936 0.047413 msg frmtmb_nl_restart warn - | from EC50 -2 39.900985 est 2.014 -1.9947
```

- fewer than 11 rows past a hole (edge k6): fixed by the jump starts;
- 10 jittered visits: fixed by the jump starts;
- `a / (x + b)^2`: fixed by `nl_denoms()` (the base of a positive
  literal power under `/`);
- the dilution's walls: read on seeds 1 to 3 (they were read on seed 1
  only); the losing runs add 168 to 177 evaluations on seeds 2 and 3;
- two poles in one body and Hill with x of both signs (CUBIC, 529
  short): not changed, refiled;
- jittered replicates: unchanged (no jump fires; the hole cost stays),
  refiled.

### 5208, standard errors of 8.6e133

`dev/nlpole-5208.R` (`5208-before.txt`, `5208-after6.txt`): separated
bernoulli band data, from (1221, -2.01) and from (1, -2), seeds 2 to 4.
Before, from the far start, all three seeds: code 0, log-likelihood
about -5e-268, standard errors 3.2e133 to 9.5e133 and 5.3e130 to
1.5e131, tier 1, no warning; from (1, -2), seed 3 is the same (3.7e33,
no warning). After: every one of the 6 fits warns `frmtmb_separation`
("complete separation ... a_(Intercept)") and reports no standard
error. Root cause: `separation_check()` skipped every nonlinear body. The
new `sep_certificate_nl()` certifies a body linear in one coefficient
(read at 2 and 1000 times the estimate) whose every nonzero row value
has the sign of its outcome: growing that coefficient moves every row
toward its outcome, so the likelihood rises without end. A first
version passed over rows below 1e-8 of the largest value, as the linear
certificate does; beside a pole one row is 1e10 times the rest, so it
called a fit quasi-complete with 1 row moved. Every nonzero row now
counts.

### 5236

Not changed. More evidence filed (section "Filed in the round of
2026-11-22"): `dev/nlpole-5244.R past`, binomial `Vm * xp / (K + xp)`
with the pole beyond the data, seeds 9001 to 9020: the default ends on
the ridge to the linear limit (Vm 2e7 to 2e9), warned, 8.308 to 21.315
below a start beyond the band, on 20 of 20 draws, the same on both
builds (`5244-before.txt`, `5244-after7.txt`). A start past the far end
for every fit clear of a band adds a run to every such fit (every
Michaelis-Menten fit with K > 0); I did not build or measure it.

### 5244: case built, silent and large

`dev/nlpole-5244.R expb` (`5244-before.txt`, `5244-after7.txt`):

```
before EXPB hole 0.3 seed 1 | default ll -559.606219 code 0 b 0.00163 warn - msg - | from log 2 49.817646 | GLOB 49.817646 at b 0.69045 | short 609.424
before EXPB hole 0.3 seed 2 | default ll -583.720509 code 0 b -0.00104 warn - msg - | from log 2 64.440961 | GLOB 64.440961 at b 0.69145 | short 648.161
before EXPB hole 0.3 seed 3 | default ll -600.322311 code 0 b 0.00789 warn - msg - | from log 2 57.518437 | GLOB 57.518437 at b 0.69092 | short 657.841
before EXPB hole 0.0 seed 1 | default ll -2431.387229 code 0 b -0.00078 warn - msg - | from log 2 62.974784 | GLOB 62.973451 at b 0.69315 | short 2494.361
before EXPB hole 0.0 seed 2 | default ll -2971.103487 code 0 b -0.00338 warn - msg - | from log 2 74.546283 | GLOB 74.546281 at b 0.69315 | short 3045.650
before EXPB hole 0.0 seed 3 | default ll -2514.359998 code 0 b 0.00058 warn - msg - | from log 2 68.194066 | GLOB 68.194054 at b 0.69315 | short 2582.554
after  EXPB hole 0.3 seed 1 | default ll -559.606219 code 0 b 0.00163 warn - msg - | from log 2 49.817646 | GLOB 49.817646 at b 0.69045 | short 609.424
after  EXPB hole 0.3 seed 2 | default ll -583.720509 code 0 b -0.00104 warn - msg - | from log 2 64.440961 | GLOB 64.440961 at b 0.69145 | short 648.161
after  EXPB hole 0.3 seed 3 | default ll -600.322311 code 0 b 0.00789 warn - msg - | from log 2 57.518437 | GLOB 57.518437 at b 0.69092 | short 657.841
after  EXPB hole 0.0 seed 1 | default ll -2431.387229 code 0 b -0.00078 warn - msg - | from log 2 62.974784 | GLOB 62.973451 at b 0.69315 | short 2494.361
after  EXPB hole 0.0 seed 2 | default ll -2971.103487 code 0 b -0.00338 warn - msg - | from log 2 74.546283 | GLOB 74.546281 at b 0.69315 | short 3045.650
after  EXPB hole 0.0 seed 3 | default ll -2514.359998 code 0 b 0.00058 warn - msg - | from log 2 68.194066 | GLOB 68.194054 at b 0.69315 | short 2582.554
```

Silent on both builds, 609 to 3046 short. Filed again as HIGH with the
reproduction and a route (section "Filed in the round of 2026-11-22");
not fixed: it needs a reading of a denominator affine in a monotone
function of the coefficient, and the brief asked for a case.

### 5250: not reproduced as a wrong result

`dev/nlpole-5250.R` (`5250-after7.txt`): on the eight fresh rows where
the 0.83.0 starts past the band run (bernoulli and binomial mm, seeds
11, 33, 44, 55), each start beyond the band from Vm at the fit and from
Vm 0:

```
PAST bernoulli mm 11 | default -205.167254 Vm 0.07258 K -1.164 warn frmtmb_conv_code+frmtmb_conv_gradient msg frmtmb_nl_multistart | best -206.652924 short -1.486
    K0 -7.42 Vm0 0.0726 -> -206.652924 | K0 -7.42 Vm0 0 -> -206.652924 | K0 2.30 Vm0 0.0726 -> -206.745302 | K0 2.30 Vm0 0 -> -206.745074 
PAST bernoulli mm 33 | default -201.893266 Vm -0.3049 K -0.133 warn frmtmb_conv_code+frmtmb_conv_gradient msg - | best -201.891597 short 0.002
    K0 -7.45 Vm0 -0.305 -> -206.407967 | K0 -7.45 Vm0 0 -> -202.251741 | K0 2.35 Vm0 -0.305 -> -201.891597 | K0 2.35 Vm0 0 -> -204.076639 
PAST bernoulli mm 44 | default -204.851681 Vm -0.08303 K -0.114 warn frmtmb_conv_code+frmtmb_conv_gradient msg - | best -206.542767 short -1.691
    K0 -7.44 Vm0 -0.083 -> -206.542767 | K0 -7.44 Vm0 0 -> -206.542767 | K0 2.33 Vm0 -0.083 -> -206.742825 | K0 2.33 Vm0 0 -> -206.742137 
PAST bernoulli mm 55 | default -206.271197 Vm 1.273e+04 K 1.772e+05 warn frmtmb_nl_limit msg frmtmb_nl_multistart | best -204.429398 short 1.842
    K0 -7.44 Vm0 1.27e+04 -> -204.555160 | K0 -7.44 Vm0 0 -> -204.429398 | K0 2.31 Vm0 1.27e+04 -> -206.271180 | K0 2.31 Vm0 0 -> -206.277782 
PAST binomial mm 11 | default -618.966489 Vm -0.1253 K -6.015 warn - msg frmtmb_nl_pole_start | best -618.966489 short 0.000
    K0 -7.42 Vm0 -0.125 -> -618.966489 | K0 -7.42 Vm0 0 -> -618.966489 | K0 2.30 Vm0 -0.125 -> -624.783832 | K0 2.30 Vm0 0 -> -624.771384 
PAST binomial mm 33 | default -630.923617 Vm -0.1241 K -0.1642 warn - msg - | best -640.258237 short -9.335
    K0 -7.45 Vm0 -0.124 -> -640.258237 | K0 -7.45 Vm0 0 -> -640.258237 | K0 2.35 Vm0 -0.124 -> -644.494838 | K0 2.35 Vm0 0 -> -644.435920 
PAST binomial mm 44 | default -625.980024 Vm -0.1833 K -6.453 warn - msg frmtmb_nl_pole_start | best -625.980024 short 0.000
    K0 -7.44 Vm0 -0.183 -> -625.980024 | K0 -7.44 Vm0 0 -> -625.980024 | K0 2.33 Vm0 -0.183 -> -630.493215 | K0 2.33 Vm0 0 -> -630.405532 
PAST binomial mm 55 | default -627.468943 Vm -0.124 K -6.042 warn - msg frmtmb_nl_pole_start | best -627.468943 short 0.000
    K0 -7.44 Vm0 -0.124 -> -627.468943 | K0 -7.44 Vm0 0 -> -627.468943 | K0 2.31 Vm0 -0.124 -> -632.732291 | K0 2.31 Vm0 0 -> -632.721450 
```

On bernoulli mm 33 the start below the band from Vm at the fit ends
4.16 below the same start from Vm 0, but neither beats the fit; on no
row does Vm at the fit lose a maximum that Vm 0 finds. On bernoulli mm
55 (a fit far beyond the band, which takes no start past it: 5236) the
start below the band from Vm at the fit, 1.27e4, ends 0.126 below the
one from Vm 0.

## 6. No change on bodies with no pole

- Lane nlband's guard script (`dev/nlband-guard.R` through
  `dev/nlpole-run-nlband.R`, compared by `dev/nlband-cmp.sh`; logLik and
  estimates to 17 digits, standard errors to 12, condition classes):
  34 of 34 rows SAME between rellib-r23 (`guard-before.txt`) and the
  final build (`guard-after8.txt`): no hole, a hole whose start loses,
  given starts, binomial and bernoulli band rows (each a hole fit),
  `Vm * x / (K + x)`, two holes, `nl_starts = FALSE`, mm clusters.
- The review's bitwise rows (`dev/reviews/nlband-review-extra.R
  bitwise`: no hole, seeds 11 to 20, default, `nl_starts = FALSE`,
  poisson; band data with `nl_starts = FALSE`; logLik, `opt$par` and
  standard errors to 17 digits, condition classes): 33 of 33 lines
  identical (`bit-before.txt`, `bit-after8.txt`).
- The survey of lane nlstop2's designs (fresh, fresh2, scan and limit
  jobs, `dev/nlpole-survey.R` through `dev/nlpole-queue.sh`, compared by
  `dev/nlpole-accsum.sh`, ROW lines with the time field dropped;
  `accsum-after7.txt`):

  ```
  ALL rows 2555 differ 0
  COSTSUM before jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 723.6
  COSTSUM after7 jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 823.9
  ```

  No jump fired on any of the 1985 calls of the escape (the hole and
  past counts and the evaluations are equal), so the designs of the
  surveys pay nothing. The ROW lines print logLik to 6 decimals and
  estimates to 4 or 5 digits; the bitwise evidence is the two items
  above. The secs are not comparable (one job at a time beside other
  lanes on both arms).
- 24 roundings of each of three no-pole data sets (section 7): identical()
  to the same fit with `nl_pole_jumps()` returning NULL, in one process.

## 7. Roundings and OpenBLAS

`dev/nlpole-ulp.R`, k = 0 to 23, y * (1 + 2e-15 k) (x for the bernoulli
designs), one process (`ulp-after7.txt`):

```
ULP DENSE 1: 24 draws, 24 pass, largest |default - from start| 1.36e-12
ULP DENSE 2: 24 draws, 24 pass, largest |default - from start| 8.38e-13
ULP DENSE 3: 24 draws, 24 pass, largest |default - from start| 3.69e-13
ULP NEAR 1: 24 draws, 24 pass, largest |default - from start| 2.96e-12
ULP NEAR 2: 24 draws, 24 pass, largest |default - from start| 2.02e-12
ULP NEAR 3: 24 draws, 24 pass, largest |default - from start| 7.21e-12
ULP WALL 3: 24 draws, 24 pass
ULP SEP 2: 24 draws, 24 pass
ULP SEP 3: 24 draws, 24 pass
ULP SEP 4: 24 draws, 24 pass
ULP NOPOLE 1: 24 draws, 24 pass
ULP NOPOLE 2: 24 draws, 24 pass
ULP NOPOLE 3: 24 draws, 24 pass
```

The same under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
(`dev/ciharden-openblas.sh <v> lapack`: Rlapack 616 and 617 routines to
OpenBLAS; `dev/nlpole-ob.sh`, OPENBLAS_CORETYPE=Haswell, 4 threads;
`ob-0.3.26-ulp.txt`, `ob-0.3.32-ulp.txt`):

```
OpenBLAS 0.3.26 lapack:
RESULT test-fit-restart.R pass=181 fail=0 err=0 skip=0 warn=0
ULP DENSE 1: 24 draws, 24 pass, largest |default - from start| 1.38e-12
ULP DENSE 2: 24 draws, 24 pass, largest |default - from start| 8.24e-13
ULP DENSE 3: 24 draws, 24 pass, largest |default - from start| 3.84e-13
ULP NEAR 1: 24 draws, 24 pass, largest |default - from start| 3.37e-12
ULP NEAR 2: 24 draws, 24 pass, largest |default - from start| 4.69e-13
ULP NEAR 3: 24 draws, 24 pass, largest |default - from start| 1e-11
ULP WALL 3: 24 draws, 24 pass
ULP SEP 2: 24 draws, 24 pass
ULP SEP 3: 24 draws, 24 pass
ULP SEP 4: 24 draws, 24 pass
ULP NOPOLE 1: 24 draws, 24 pass
ULP NOPOLE 2: 24 draws, 24 pass
ULP NOPOLE 3: 24 draws, 24 pass
OpenBLAS 0.3.32 lapack:
RESULT test-fit-restart.R pass=181 fail=0 err=0 skip=0 warn=0
ULP DENSE 1: 24 draws, 24 pass, largest |default - from start| 1.38e-12
ULP DENSE 2: 24 draws, 24 pass, largest |default - from start| 8.24e-13
ULP DENSE 3: 24 draws, 24 pass, largest |default - from start| 3.84e-13
ULP NEAR 1: 24 draws, 24 pass, largest |default - from start| 3.37e-12
ULP NEAR 2: 24 draws, 24 pass, largest |default - from start| 4.69e-13
ULP NEAR 3: 24 draws, 24 pass, largest |default - from start| 1e-11
ULP WALL 3: 24 draws, 24 pass
ULP SEP 2: 24 draws, 24 pass
ULP SEP 3: 24 draws, 24 pass
ULP SEP 4: 24 draws, 24 pass
ULP NOPOLE 1: 24 draws, 24 pass
ULP NOPOLE 2: 24 draws, 24 pass
ULP NOPOLE 3: 24 draws, 24 pass
```

## 8. The loose design (not fixed; needs a user decision)

The release review counted the loose design as 5189 ("global on 1 of
12"). Its maximum is a pole between two adjacent rows that fits the
noise: on seed 5 the rows are 0.002 apart, at y -1.42 and 5.61 (the
noise sd is 1.5), and the pole's body fits both (fitted -1.51, 5.62).
"sd" below is the residual sd at the maximum. The jump starts do not
run (0 of 200 draws, section 2). `dev/nlpole-loose.R`
(`loose-after7.txt`) starts in every gap (49), a at 0 and at the
default fit:

```
LOOSE 1 | default -95.398807 short 5.676 ev 528 t 0.62 | every gap (49) best -89.722374 short -0.000 ev 6347 t 1.69
LOOSE 2 | default -93.904543 short 3.016 ev 874 t 0.08 | every gap (49) best -90.888717 short 0.000 ev 7106 t 2.27
LOOSE 3 | default -101.907428 short 3.691 ev 568 t 0.09 | every gap (49) best -98.216348 short -0.000 ev 7360 t 2.26
LOOSE 4 | default -88.338285 short 3.061 ev 575 t 0.11 | every gap (49) best -85.277487 short -0.000 ev 6337 t 2.38
LOOSE 5 | default -92.668994 short 4.842 ev 357 t 0.08 | every gap (49) best -87.827059 short -0.000 ev 6466 t 1.98
LOOSE 6 | default -89.409678 short 0.000 ev 699 t 0.06 | every gap (49) best -89.409678 short -0.000 ev 6939 t 2.21
LOOSE 7 | default -94.759093 short 1.166 ev 313 t 0.07 | every gap (49) best -93.593461 short -0.000 ev 6261 t 2.21
LOOSE 8 | default -84.917140 short 0.353 ev 483 t 0.08 | every gap (49) best -84.564070 short 0.000 ev 6619 t 2.05
LOOSE 9 | default -82.663604 short 1.280 ev 1475 t 0.11 | every gap (49) best -81.383239 short 0.000 ev 8262 t 2.05
LOOSE 10 | default -95.234858 short 6.858 ev 288 t 0.04 | every gap (49) best -88.376996 short -0.000 ev 6447 t 1.94
LOOSE 11 | default -79.286689 short 0.995 ev 660 t 0.04 | every gap (49) best -78.291522 short -0.000 ev 6263 t 2.06
LOOSE 12 | default -87.199313 short 3.110 ev 700 t 0.05 | every gap (49) best -84.089526 short -0.000 ev 6353 t 2.10
```

The rows beside each maximum's pole (same log):

```
LOOSE 1 | rows beside pole 2.821 2.863 y 3.54 -2.03 fitted 3.72 -2.21 sd 1.46
LOOSE 2 | rows beside pole 0.474 0.570 y -2.63 4.22 fitted -0.12 4.21 sd 1.49
LOOSE 3 | rows beside pole 2.126 2.149 y 3.49 -3.15 fitted 4.07 -3.52 sd 1.73
LOOSE 4 | rows beside pole 0.693 0.707 y 0.76 -3.80 fitted 0.70 -3.79 sd 1.33
LOOSE 5 | rows beside pole 2.410 2.412 y -1.42 5.61 fitted -1.51 5.62 sd 1.40
LOOSE 6 | rows beside pole 0.063 0.083 y -2.04 2.99 fitted -1.50 2.93 sd 1.45
LOOSE 7 | rows beside pole 2.630 2.758 y 2.51 -3.07 fitted 1.53 -2.95 sd 1.57
LOOSE 8 | rows beside pole 2.220 2.290 y 2.16 1.78 fitted 2.64 -0.44 sd 1.31
LOOSE 9 | rows beside pole 0.584 0.641 y 0.64 2.86 fitted -0.89 2.97 sd 1.23
LOOSE 10 | rows beside pole 0.219 0.219 y -5.71 0.75 fitted -5.70 0.69 sd 1.42
LOOSE 11 | rows beside pole 1.822 1.847 y 0.38 2.94 fitted -0.55 3.03 sd 1.16
LOOSE 12 | rows beside pole 2.401 2.458 y -1.07 3.87 fitted -1.07 3.84 sd 1.30
```

A start in every gap reaches the maximum on 12 of 12, at 6261 to 8262
evaluations against 288 to 1475 for the default fit. Recommendation:
do not search every gap by default (the maximum it finds fits noise
with a pole between two rows, and the cost grows as n squared). Done in
this lane: `?frmtmb_control` (`nl_starts`) now says that a pole between
two rows that the response does not mark is not sought. Filed MEDIUM
with the question, for the user.

## 9. Cost

### Per fit, by design

`dev/nlpole-cost.R 3 1:20` (`cost-after7.txt`), one process, three arms
per fit interleaved: on (the build), off (`nl_pole_jumps()` returns
NULL, the 0.84.0 starts) and ctl (the build again). Time is the
minimum of 3 fits; at about 0.03 s a fit the clock (10 ms ticks) makes
the time ratio noisy (no-jump designs, where on and off run the same
code, read 1.000 median and 1.258 to 1.333 at the 90th percentile), so
the evaluation counts decide. The ctl arm is the build again, so ctl/off
repeats on/off: it shows the ratio's own spread, not a null control; the
no-jump designs are the null control (on and off run the same code).

```
SUM mm50 fits 20 jump 0 | time on/off med/p90 1.000 / 1.333 ctl/off 1.000 / 1.333 | evals on/off 1.000 / 1.000 | ll changed 0
SUM mm400 fits 20 jump 0 | time on/off med/p90 1.000 / 1.258 ctl/off 1.000 / 1.333 | evals on/off 1.000 / 1.000 | ll changed 0
SUM hyp_t3 fits 20 jump 2 | time on/off med/p90 1.000 / 1.667 ctl/off 1.000 / 1.667 | evals on/off 1.000 / 1.108 | ll changed 0
SUM hyp_cauchy_student fits 20 jump 20 | time on/off med/p90 1.172 / 1.510 ctl/off 1.147 / 1.500 | evals on/off 1.641 / 2.462 | ll changed 0
SUM poismm200 fits 20 jump 0 | time on/off med/p90 1.100 / 1.667 ctl/off 1.000 / 1.500 | evals on/off 1.000 / 1.000 | ll changed 0
SUM dense_pole fits 20 jump 20 | time on/off med/p90 1.708 / 2.517 ctl/off 1.775 / 2.700 | evals on/off 2.814 / 4.534 | ll changed 20
```

Bodies with no pole: Michaelis-Menten (gaussian n 50 and 400, poisson
n 200) and the hyperbola with normal noise start no jump run and make
exactly the evaluations of 0.84.0's starts (1.000 at the median and the
90th percentile). With t3 noise 2 of 20 fits start one (evaluations 1.000
median, 1.108 at the 90th percentile); with Cauchy noise under
`student()` 20 of 20 (1.641 median, 2.462 at the 90th percentile, time
1.172 and 1.510). No fit without a pole changed its log-likelihood (ll
changed 0 on 100 fits). A dense pole: 2.814 and 4.534 times the
evaluations, every fit moved to the maximum. The fit's extra cost when
no gap fires is one sort and one running median of the rows per
coefficient and denominator.

### The nonlinear test files

`dev/nlpole-nltime.sh` (`nltime.txt`): the files one process at a time,
the arms interleaved file by file, NOT_CRAN and FRMTMB_BRMS_FIT_TESTS on.
Over the ten `test-nl*.R` files the after/before time ratio has median
0.986 and 90th percentile 1.041 (0.910 to 1.070), the same counts on
both arms; `test-fit-restart.R` gained tests and is not comparable.

```
TIME before test-fit-restart.R secs 13.47 | rellib-r23 | RESULT test-fit-restart.R pass=137 fail=34 err=2 skip=0 warn=3
TIME after test-fit-restart.R secs 12.39 | wt-nlpole-lib | RESULT test-fit-restart.R pass=182 fail=0 err=0 skip=0 warn=0
TIME before test-nl-body-vars.R secs 2.20 | rellib-r23 | RESULT test-nl-body-vars.R pass=23 fail=0 err=0 skip=0 warn=0
TIME after test-nl-body-vars.R secs 2.29 | wt-nlpole-lib | RESULT test-nl-body-vars.R pass=23 fail=0 err=0 skip=0 warn=0
TIME before test-nl-brms.R secs 26.85 | rellib-r23 | RESULT test-nl-brms.R pass=91 fail=0 err=0 skip=0 warn=0
TIME after test-nl-brms.R secs 25.32 | wt-nlpole-lib | RESULT test-nl-brms.R pass=91 fail=0 err=0 skip=0 warn=0
TIME before test-nl-family.R secs 46.79 | rellib-r23 | RESULT test-nl-family.R pass=333 fail=0 err=0 skip=0 warn=0
TIME after test-nl-family.R secs 45.35 | wt-nlpole-lib | RESULT test-nl-family.R pass=333 fail=0 err=0 skip=0 warn=0
TIME before test-nl-lexical.R secs 2.14 | rellib-r23 | RESULT test-nl-lexical.R pass=31 fail=0 err=0 skip=0 warn=0
TIME after test-nl-lexical.R secs 2.18 | wt-nlpole-lib | RESULT test-nl-lexical.R pass=31 fail=0 err=0 skip=0 warn=0
TIME before test-nl-rtmb-scope.R secs 15.46 | rellib-r23 | RESULT test-nl-rtmb-scope.R pass=105 fail=0 err=0 skip=0 warn=0
TIME after test-nl-rtmb-scope.R secs 14.70 | wt-nlpole-lib | RESULT test-nl-rtmb-scope.R pass=105 fail=0 err=0 skip=0 warn=0
TIME before test-nl-stan-funs.R secs 5.70 | rellib-r23 | RESULT test-nl-stan-funs.R pass=162 fail=0 err=0 skip=0 warn=0
TIME after test-nl-stan-funs.R secs 5.26 | wt-nlpole-lib | RESULT test-nl-stan-funs.R pass=162 fail=0 err=0 skip=0 warn=0
TIME before test-nl-start.R secs 13.62 | rellib-r23 | RESULT test-nl-start.R pass=59 fail=0 err=0 skip=0 warn=0
TIME after test-nl-start.R secs 14.57 | wt-nlpole-lib | RESULT test-nl-start.R pass=59 fail=0 err=0 skip=0 warn=0
TIME before test-nl-starts-control.R secs 3.17 | rellib-r23 | RESULT test-nl-starts-control.R pass=21 fail=0 err=0 skip=0 warn=0
TIME after test-nl-starts-control.R secs 3.18 | wt-nlpole-lib | RESULT test-nl-starts-control.R pass=21 fail=0 err=0 skip=0 warn=0
TIME before test-nl.R secs 4.31 | rellib-r23 | RESULT test-nl.R pass=92 fail=0 err=0 skip=0 warn=0
TIME after test-nl.R secs 3.92 | wt-nlpole-lib | RESULT test-nl.R pass=92 fail=0 err=0 skip=0 warn=0
TIME before test-nlf.R secs 3.32 | rellib-r23 | RESULT test-nlf.R pass=83 fail=0 err=0 skip=0 warn=0
TIME after test-nlf.R secs 3.33 | wt-nlpole-lib | RESULT test-nlf.R pass=83 fail=0 err=0 skip=0 warn=0
```

## 10. Tests

`tests/testthat/test-fit-restart.R`, seven new tests at the end:

- "a pole between adjacent rows of dense data is reached": dense seeds
  1 to 3, `frmtmb_nl_pole_start`, within 1e-6 of the gap the restart
  closes (fit from (1, -2) minus the fit with `nl_starts = FALSE`), b
  between the walls of the rows beside x = 2; then 4 roundings of seed 1;
- "a maximum with its pole near a row's wall is kept": the 5199 design,
  seeds 1 to 3;
- "a gap run that ends against a row's pole is not kept": the wall
  design, seed 3: no `frmtmb_nl_pole_start`, `frmtmb_nl_pole_refused`,
  b clear of the poles, no warning;
- "a maximum rises toward each wall, and a point beside it does not":
  `nl_wall_rises()` at the dense maximum (FALSE), halfway from the lower
  wall to it (TRUE), the objective's state left as it was;
- "a jump is a change of the response far beyond those around it":
  `nl_pole_jumps()` on constructed rows (none on a noisy smooth curve,
  one at a step of 50, the same in any row order and with replicates, none
  where most responses are equal or one is NA, none on the no-pole band
  body's rows);
- "the walls of a dilution series are read on every draw": seeds 1 to
  3, the walls' range to 1e-6 (the wall's own rounding is about 5e-8);
- "a nonlinear body that separates the outcomes says so": 5208, seeds 2
  to 4 warn `frmtmb_separation` and have no finite standard error; a
  bernoulli band fit the body does not separate has no certificate.

Seen failing on rellib-r23 (`t-fit-restart-before6.txt`, the final file
less the header edit): `RESULT test-fit-restart.R pass=137 fail=34 err=2
skip=0 warn=3`. The failures are the behavior: no
`frmtmb_nl_pole_start` and not at the maximum on dense seeds 1 to 3 and
4 roundings (17), the near-wall fits refused with an SE warning each (3
warnings, 6 failures), no `frmtmb_nl_pole_refused` on the wall design
(1), the dilution's walls not read on seeds 2 and 3 (4), no separation
warning and finite standard errors (6). The 2 errors are the missing
`nl_wall_rises()` and `nl_pole_jumps()` (the weak form; their behavior
is pinned by the fit tests).

Seen failing on the lane's build with one rule taken out
(`dev/nlpole-mockrun.R`): MOCK=rises (an end that does not rise toward a
wall kept, the lane's first build), `mock-rises.txt`: `pass=172 fail=3
err=0 skip=0 warn=2` (the wall fit kept at -149.17 with code 1 and two
convergence warnings); MOCK=jumps (`nl_pole_jumps()` returns NULL),
`mock-jumps.txt`: `pass=156 fail=19 err=0 skip=0 warn=0` (the dense
tests and the unit test of the jumps).

Final file on the final build: see section 11 (plain tier); on the
build before the `nl_starts` text (install 7, `t-fit-restart-after7.txt`)
`pass=182 fail=0 err=0 skip=0 warn=0`. Under OpenBLAS 0.3.26 and 0.3.32
with LAPACK: `pass=181 fail=0 err=0 skip=0 warn=0` each (section 7; the
one fewer is the branch of "a body on a ridge to its linear limit says
so" that runs only on the reference BLAS ending, lane nlband section 7).

## 11. Suites

### Plain tier, one file per process

`dev/nlpole-tier.sh` (`dev/release/run-par.sh nlpole-plain
dev/nlpole-plain.jobs 2`: every test file of core and the eight
extensions, 553, NOT_CRAN=true, the lane's library first;
`dev/release/nlpole-plain.log`: "NLPOLE-PLAIN ran 553 of 553"). Every
file's lib: line names `wt-nlpole-lib` for core. Per package
(`plain-sum.txt`, summed from the log):

```
frmtmb files=353 pass=26784 fail=0 err=0 skip=243 warn=0
frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam files=33 pass=1855 fail=0 err=0 skip=5 warn=0
frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn files=16 pass=474 fail=0 err=0 skip=13 warn=0
frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample files=92 pass=4286 fail=0 err=0 skip=18 warn=0
frmtmb.spatial files=8 pass=551 fail=0 err=0 skip=6 warn=0
frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0
```

The extensions load from rellib-r23 behind the lane's core; none of
their files changed. `test-fit-restart.R` in this run (final build):
`pass=182 fail=0 err=0 skip=0 warn=0`.

### Gated nonlinear files

`dev/nlpole-nltime.sh` ran the eleven nonlinear files with
FRMTMB_BRMS_FIT_TESTS on (section 9): `test-nl-brms.R` pass 91 and
`test-nl-stan-funs.R` pass 162, skip 0, on both arms; every file fail 0,
err 0, skip 0, warn 0 after.

### One session per suite

`dev/nlpole-sessions.sh` (`dev/release/run-sessions.sh nlpole-sessions
2`, every package, forward, reverse and preload, NOT_CRAN, the lane's
library first; `dev/release/nlpole-sessions.log`): "ran 26 of 27". The
core preload session did not start: the disk was full at that moment
("No space left on device" creating its log, `sessions-run.txt`; 81 GB
were free when I looked). The core forward session read `fail=2`, both
in `test-compat-register.R` ("a declared but unresolved rule side is
reported, not dropped": the printed table did not hold "Unresolved rule
sides" and "thmm"). It did not reproduce: the first 86 core files in one
forward session (`session-prefix-after.txt`) pass that file 103 of 103,
and the three core sessions run again (`dev/nlpole-sess-core.sh`,
`dev/release/nlpole-sess-core.log`, "ran 3 of 3") are clean. My
reading, not proved: the full disk cut the captured output. No file
this lane changed is in that path.

The record (core from the rerun, the extensions from the first run):

```
SESSION frmtmb forward files=340/353 pass=26784 fail=0 err=0 skip=243 warn=0
SESSION frmtmb reverse files=340/353 pass=26952 fail=0 err=0 skip=243 warn=0
SESSION frmtmb preload files=340/353 pass=27058 fail=0 err=0 skip=245 warn=0
SESSION frmtmb.coupling forward files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.coupling reverse files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.coupling preload files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam forward files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam reverse files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam preload files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.latent forward files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.latent reverse files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.latent preload files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.learn forward files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
SESSION frmtmb.learn reverse files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
SESSION frmtmb.learn preload files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
SESSION frmtmb.ode forward files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.ode reverse files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.ode preload files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.sample forward files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
SESSION frmtmb.sample reverse files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
SESSION frmtmb.sample preload files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
SESSION frmtmb.survival forward files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.survival reverse files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.survival preload files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.spatial forward files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
SESSION frmtmb.spatial reverse files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
SESSION frmtmb.spatial preload files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
```

No LEAK line without a `[with load of ...]` or `[extension session
state]` tag in either log.

### R CMD check

`dev/nlpole-check.sh` (built and checked in `dev/nlpole-check/`,
`--as-cran`, `_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`, NOT_CRAN=true,
pandoc and TinyTeX on PATH, R_LIBS the lane's library, rellib-r23, the
user library) on the final build: "Status: 1 NOTE" (V8 unavailable for
the HTML manual's math rendering); tests OK (47 min). Only core
changed, so no extension was checked. `dev/nlpole-check/` and
`dev/ciharden-out/` deleted afterwards.

## Bump and floor

Minor: two BREAKING behavior changes in fits (a jump start or a near-wall
maximum can return a different fit, with a message) and a new warning
on nonlinear separation. No new dependency; floors unchanged.

## What this lane did not do

- 5236 (a start past the far end of a band for a fit clear of it): not
  built; more evidence filed.
- 5244 and Hill with x of both signs: reproduced, not fixed (filed HIGH).
- Two poles in one body: not changed (refiled LOW).
- The loose design: not changed; needs a user decision (section 8).
- 5250: not reproduced as a wrong result (section 5).
- A squared denominator read as affine when every row is large: seen by
  construction only, filed LOW (pre-existing; this lane's per-row
  tolerance lowers the threshold from about 5e4 to 2e4).

Status (round 0): done.

## Fix round 1 (review dev/reviews/2026-11-24-nlpole.md, verdict FIX)

Final build: install 14 (`dev/nlpole-out/install14.txt`; the numbers
below named "after11" are of install 11, before the user decisions,
and section "Reruns on the final build" gives install 14). Logs of this
round are under `dev/nlpole-out/fr1/` unless named otherwise. The
review's scripts (`dev/reviews/nlpole-review-*.R`) were rerun unedited.

### What changed in this round

- `R/se-check.R`, `sep_certificate_nl()`: certifies only where the
  objective the fit maximized (`fit$obj$fn`, priors included) is no worse
  at 2 and 1000 times the coefficient than at the fit, and both points
  are inside the optimizer's box (`fit_outer_box()`). Reading the
  objective was chosen over skipping a coefficient that a prior or bound
  acts on: a flat or wide prior leaves the runaway in place, and the
  objective says which case it is.
- `R/fit-restart.R`: `nl_wall_rises()` calls an end a wall end only if
  the objective is level toward one wall and rises toward the other (a
  lower point is still a refusal); level toward both is no wall (see
  "A failure this round found"). `nl_pole_escape()` returns the highest
  wall end as `wall`, apart from `refused`, also when a fit is kept.
  New `nl_pole_wall_warning()` (class `frmtmb_nl_pole_wall`);
  `nl_pole_refused_message()` back to the standard-error reason only.
  `nl_refit_held()` holds `frmtmb_converged_at_max` beside
  `frmtmb_boundary_fit`.
- `R/par-template.R`, `nl_fit_probed()`: `nl_pole_wall_warning()` at each
  of its five returns, with the log-likelihood of the fit returned (one
  new line per return; no other line touched).
- `R/fit.R`: the `@param nl_starts` text (review finding 8, the
  suggested text adapted); `man/frmtmb_control.Rd` regenerated.
- `tests/testthat/test-fit-restart.R`: the wall test now expects the
  warning; the dense test asserts `frmtmb_converged_at_max` where the
  fit ends at a nonzero code; three new tests (the supremum warning,
  `a / (x + b)^2`, the prior that is not separation).
- `NEWS.md`: the first bullet corrected (finding 2), the second rewritten
  (the warning), a bullet for the code-8 message, the separation bullet
  names the objective.
- `dev/test-backlog.md`: the loose item takes the outlier side (finding
  2); new MEDIUM (the linear certificate ignores a prior) and LOW (a
  lower point refuses a run that stopped short); the 5199 CLOSED line
  restated.
- User decision (a), on top of the above: `R/fit-restart.R` gains
  `nl_row_loglik()`, `nl_pole_carried()`, `nl_carried_share` and
  `nl_pole_carried_warning()` (class `frmtmb_nl_pole_carried`), and
  `nl_pole_escape()` returns `carried` with a kept gap fit;
  `R/par-template.R` says it at the two returns of a kept pole fit (one
  new line each); `R/fit.R` names the warning in `nl_starts`; NEWS
  says it in the first bullet; two new tests; lane nlband's loose-hole
  test allows and asserts it; the loose backlog item is CLOSED on the
  decision (section "User decisions of 2026-11-24").

### Finding 1 (HIGH): the certificate and the prior

`dev/reviews/nlpole-review-sepprior.R` on the final build
(`sepprior-after11.txt`) is identical, line for line on the 12 SP rows,
to the review's before arm (`nlpole-review-sepprior-before.log`): seed 2
code 0, standard errors 0.97 and 0.389, no warning; the other 11 code 1
with `frmtmb_conv_code` + `frmtmb_conv_gradient`; no
`frmtmb_separation`. `nlpole-review-sep.R` (`sep-after11.txt`): "SEP
prior" and "SEP bound" rows as on rellib-r23 (the bound rows, which
warned separation on the round-0 build, now give the old convergence
warnings). The unpenalized separated fits still warn
(`dev/nlpole-5208.R`, `5208-after9.txt`: 6 of 6 `frmtmb_separation`, no
standard error). The linear certificate's prior defect ("SEP linear
prior", seeds 1 and 3 of 3 warn, the same on both builds) is filed
MEDIUM.

### Finding 3 (MEDIUM): the wall refusal is a warning

`dev/reviews/nlpole-review-binnear.R` (`binnear-after10.txt`; the
final build changes nothing on that path since):

```
BN binomial 1 | ll -491.691313 ref -491.691313 at b -2.276103 (-p0 -2.310416) short -0.0000 | b -2.276103 code 0 | w - m frmtmb_nl_pole_start
BN binomial 2 | ll -532.106611 ref -532.223880 at b -2.367038 (-p0 -2.380668) short -0.1173 | b -2.378697 code 0 | w - m frmtmb_nl_pole_start
BN binomial 3 | ll -506.783569 ref -506.783569 at b -2.289175 (-p0 -2.307440) short -0.0000 | b -2.289175 code 0 | w - m frmtmb_nl_pole_start
BN binomial 4 | ll -495.195371 ref -495.195371 at b -2.294845 (-p0 -2.309103) short -0.0000 | b -2.294845 code 0 | w - m frmtmb_nl_pole_start
BN binomial 5 | ll -1319.393230 ref -519.812553 at b -2.283457 (-p0 -2.297087) short 799.5807 | b 0.197434 code 0 | w frmtmb_nl_pole_wall m -
BN bernoulli 1 | ll -144.210162 ref -144.210162 at b -2.274305 (-p0 -2.310416) short -0.0000 | b -2.274305 code 0 | w - m frmtmb_nl_pole_start
BN bernoulli 2 | ll -178.221964 ref -142.611789 at b -2.383668 (-p0 -2.380668) short 35.6102 | b 0.438566 code 0 | w frmtmb_nl_pole_wall m -
BN bernoulli 3 | ll -134.513080 ref -134.513080 at b -2.268313 (-p0 -2.307440) short -0.0000 | b -2.268313 code 0 | w - m frmtmb_nl_pole_start
BN bernoulli 4 | ll -139.547559 ref -139.547559 at b -2.216307 (-p0 -2.309103) short -0.0000 | b -2.216307 code 0 | w - m frmtmb_nl_multistart+frmtmb_nl_pole_start
BN bernoulli 5 | ll -171.841751 ref -139.157532 at b -2.300087 (-p0 -2.297087) short 32.6842 | b -4.796661 code 0 | w frmtmb_nl_pole_wall m frmtmb_nl_pole_start
```

The three rows the review named (binomial 5, bernoulli 2 and 5) now warn
`frmtmb_nl_pole_wall`; bernoulli 5 warns beside the kept fit of another
gap. The seven rows with a maximum are unchanged, with no warning.

### A failure this round found, and its fix

The first build of this round made the wall refusal a warning on top of
round 0's rule, and `test-fit-restart.R` failed 3 times in "a hole run
that rises without end is not kept" (`t-fit-restart-after9.txt`): on
data the gap separates, the hole run's end is level toward both walls
(every row's probability at its outcome), round 0 called that a wall
end, and the new warning said "against the pole of a row" where `a` runs
to infinity. The rule now needs a rise toward the other wall; an end
level toward both passes to the refit, which `nl_hole_se()` refuses as
before (`frmtmb_nl_pole_refused`). Mock `levelboth` below shows the test
fails without it.

### Finding 4 (LOW): not fixed, filed

A continuation from the lower point was built, then taken out: on 16
fits (separated seeds 2 to 4, the ten binnear designs, dense 1 to 3;
`dev/nlpole-lowercount.R`, `lowercount.txt`) no gap run ended with a
lower point, and the review saw none in 180 gaussian fits. Without a
case it would be untested code; filed LOW.

```
ROW sep 2 | ll -178.763676 warn frmtmb_conv_code+frmtmb_conv_gradient msg frmtmb_nl_multistart+frmtmb_nl_pole_refused | lower 0 wall 0 other 4
ROW sep 3 | ll -193.379644 warn frmtmb_conv_code+frmtmb_conv_gradient msg frmtmb_nl_multistart+frmtmb_nl_pole_refused | lower 0 wall 0 other 4
ROW sep 4 | ll -182.061838 warn frmtmb_conv_code+frmtmb_conv_gradient msg frmtmb_nl_multistart+frmtmb_nl_pole_refused | lower 0 wall 0 other 4
ROW binnear n20 1 | ll -491.691313 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n20 2 | ll -532.106611 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n20 3 | ll -506.783569 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n20 4 | ll -495.195371 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n20 5 | ll -1319.393230 warn frmtmb_nl_pole_wall msg - | lower 0 wall 2 other 0
ROW binnear n1 1 | ll -144.210162 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n1 2 | ll -178.221964 warn frmtmb_nl_pole_wall msg - | lower 0 wall 2 other 0
ROW binnear n1 3 | ll -134.513080 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n1 4 | ll -139.547559 warn - msg frmtmb_nl_multistart+frmtmb_nl_pole_start | lower 0 wall 0 other 3
ROW binnear n1 5 | ll -171.841751 warn frmtmb_nl_pole_wall msg frmtmb_nl_pole_start | lower 0 wall 2 other 0
ROW dense 1 | ll 62.795866 warn - msg frmtmb_nl_pole_start+frmtmb_converged_at_max | lower 0 wall 0 other 4
ROW dense 2 | ll 72.607985 warn - msg frmtmb_nl_pole_start+frmtmb_converged_at_max | lower 0 wall 0 other 4
ROW dense 3 | ll 68.220911 warn - msg frmtmb_nl_pole_start | lower 0 wall 0 other 3
```

("lower", "wall" and "other" count the answers of `nl_wall_rises()`:
a lower point, a wall end, and FALSE. The counts were taken on the
build with the continuation and the level-both rule, install 10.)

### Finding 6 (LOW): the code-8 verdict

Routed through the existing check, at no cost: the refit's
`frmtmb_converged_at_max` message was muffled by `nl_refit_held()`, which
now holds it. No extra fit or evaluation (the message is computed by
`check_convergence()` in the refit already). `nlpole-review-code1.R`
(`code1-after9.txt`): dense seeds 1, 2 and 4 end at code 1 and now say
`frmtmb_nl_pole_start+frmtmb_converged_at_max` ("a Newton step from the
stop gains 2.57e-14 ... treated as converged" on seed 1); seed 5 ends at
code 0 with no code-8 message. `nlpole-review-heavy.R`
(`heavy-after11.txt`): the same 20 rows as the review's after arm,
except that the 6 code-1 pole fits add `frmtmb_converged_at_max`.

### Finding 7 (LOW)

"a body spelled a / (x + b)^2 has its poles read": `nl_denoms()` returns
`(x + b)` for `a / (x + b)^2`, and the default fit reaches the fit from
the hole to 1e-6 of the gap the restart closes, with
`frmtmb_nl_pole_start`. Fails on rellib-r23 (3 failures).

### Findings 2 and 8: NEWS and `?frmtmb_control`

The first NEWS bullet no longer says that no fit with heavy tails
changed; it gives the review's outlier and t2 results, checked on the
final build (`false-outlier-after11.txt`: rows moved by 8 and 15, 40 and
75 noise sd, go to the maximum whose pole fits that row; 4, 20 sd, does
not; `heavy-after11.txt`: 6 of 20 t2 fits change). The `nl_starts` text
now says: at most two holes and two jump gaps per coefficient and
denominator; a pole between rows that differ by no more than the noise
starts no run and is not sought; an outlying row can start one, and the
maximum can then fit that row alone; `start` in a gap is the remedy;
and the wall warning. The threshold and the every-gap search are not
changed (with the user).

### User decisions of 2026-11-24

(a) Keep a real pole maximum that the jump starts find, also where one
or two rows carry it, and warn when they do. (b) No every-gap search for
the loose design; `?frmtmb_control` documents it. Both done.

"Carried by" (new `nl_row_loglik()`, `nl_pole_carried()`,
`nl_carried_share`, `nl_pole_carried_warning()`, class
`frmtmb_nl_pole_carried`; in `nl_pole_escape()` for a kept gap fit and
said at the two returns of `nl_fit_probed()` that return a kept pole
fit): per row, the log-likelihood contribution at the kept fit minus
that at the fit it beat, from the composition the objective runs
(`row_lpdf()` on `eval_dpars()`, as frmtmb.sample's pointwise
log-density; it must sum to `logLik()` to 1e-8, else nothing is said;
not read for a residual covariance, several responses, a family's own
grouped likelihood or imputed values). The gain is carried by 1 row,
else 2, where they hold at least a third of it.

The threshold was chosen from the shares, measured before the warning
existed (`dev/nlpole-carried.R`, sections many and small on install 12,
`carried-many2.txt`; one, `carried-one2.txt`):

- 89 kept gap fits whose pole many rows support (dense poles on 50, 100
  and 400 rows with noise sd 0.2 and 1, near-wall, band, double pole,
  edge k6 and k12, visits, binomial, bernoulli, poisson and student band
  data, the bounded near-wall design seeds 1 to 4): top row at most
  0.1956, top 2 rows at most 0.2635 (dense, 50 rows, sd 1, seed 6);
- 9 kept gap fits on the review's one-row designs (outlier seeds 1, 2,
  4; t2 on 1000 rows, seeds 1, 2, 3, 5, 11, 16): top row at least
  0.3666 (t2 seed 3);
- the 7 kept gap fits of the loose design (gains 0.18 to 2.57): top 2
  rows 0.459 to 5.385.

The one-row shares are not near 1 because fitting the outlier lowers the
residual scale and every other row gains a little. Taking that common
shift out (each row's gain above the median row's) separates worse: the
many-row fits reach 0.91 on it (`carried-many2.txt`, ex2), so the raw
share is the statistic. The margins are 1.26 (0.333 over 0.2635) and
1.10 (0.3666 over 0.333).

On the final rule (install 13, `carried-many3.txt`, `carried-one3.txt`):
0 of the 89 many-row fits warn, 9 of the 9 one-row fits warn, and 7 of
the 7 loose gap fits warn (their gain is the noise of a few rows). The
text, outlier seed 1 (`dev/nlpole-probe7.R`):

    The fit's gain over the fit without a pole in that gap, 175.9 in
    log-likelihood, is carried by one row (222), which gains 162.1 of it
    (92 percent): the maximum puts the pole of the body beside that row
    to fit it. The standard errors at such a spike are not reliable.
    Check the row, or give `start` to fit from elsewhere

Row 222 is the moved row. Lane nlband's test "a hole fit is kept where
the data place its pole loosely" (n 60, noise sd 2) now warns: one row
carries 0.54 of its gain of 1.46; the test allows and asserts it.

Tests: "a pole maximum that one row carries is kept, with a warning"
(outlier seed 1 warns and names the row, the pole beside it; a 20 sd
row starts nothing; dense seed 2 does not warn) and "t2 noise: a pole on
one row warns, from the rows' contributions" (t2 seed 1; the rows'
contributions sum to logLik(); a fit against itself carries nothing).
Seen failing on rellib-r23 (`t-fit-restart-before13.txt`) and with the
warning taken out (`MOCK=carried`, `mock-carried.txt`: `pass=223 fail=3
err=1`). Roundings: ULP CARRIED 101, 24 of 24 (`ulp-after14.txt`), and
under both OpenBLAS builds.

### Finding 5 (LOW): up_tol, reasoning, not changed

`up_tol = 1e-10 * max(1, |f0|)` must sit above the rounding of the
objective, about eps times the sum of the rows' absolute terms. Where
the level-toward-a-wall rule matters (a bounded density at a row's
pole), every row's term of the negative log-likelihood is at least 0,
so |f0| is that sum, and the threshold is 1e-10 / eps, about 4.5e5,
roundings wide. A prior's terms can be negative and cancel, so |f0| can
fall below the rounding scale; then a rounding "rise" toward the near
wall makes the end read as rising on both sides, and it is kept (fail
open). Not built: the separated designs under a prior (`sepprior`, 12
seeds) have |f0| from 6.97 to 29.86, far above their rounding. Since
this round the rule also needs a rise toward the far wall, so the
fail-open case needs a real rise there and a rounding rise toward the
near wall at once. Left as it is.

### Tests

`test-fit-restart.R` on the final build (`t-fit-restart-after11.txt`):
`pass=219 fail=0 err=0 skip=0 warn=0`. On rellib-r23
(`t-fit-restart-before10.txt`, the file before the code-8 assertion was
added), failures by test:

```
RESULT test-fit-restart.R pass=167 fail=39 err=2 skip=0 warn=3 secs=12.0
      1 FAILED [ expectation_error ] a jump is a change of the response far beyond those around it
      1 FAILED [ expectation_error ] a maximum rises toward each wall, and a point beside it does not
      3 FAILED [ expectation_failure ] a body spelled a / (x + b)^2 has its poles read
      1 FAILED [ expectation_failure ] a gap run that ends against a row's pole is not kept
      6 FAILED [ expectation_failure ] a maximum with its pole near a row's wall is kept
      6 FAILED [ expectation_failure ] a nonlinear body that separates the outcomes says so
     17 FAILED [ expectation_failure ] a pole between adjacent rows of dense data is reached
      2 FAILED [ expectation_failure ] a supremum on a row's pole above the fit returned warns
      4 FAILED [ expectation_failure ] the walls of a dilution series are read on every draw
      3 FAILED [ expectation_warning ] a maximum with its pole near a row's wall is kept
```

The prior test passes on rellib-r23, which has no nonlinear certificate;
it is seen to fail on the round-0 rule by a mock. `dev/nlpole-mockrun2.R`
(one rule taken out each; `mock-<name>.txt`):

```
RESULT mock rises pass=213 fail=6 err=0 skip=0 warn=6
      3 FAILED [ expectation_failure ] a gap run that ends against a row's pole is not kept
      3 FAILED [ expectation_failure ] a supremum on a row's pole above the fit returned warns
      2 FAILED [ expectation_warning ] a gap run that ends against a row's pole is not kept
      4 FAILED [ expectation_warning ] a supremum on a row's pole above the fit returned warns
RESULT mock levelboth pass=216 fail=3 err=0 skip=0 warn=3
      3 FAILED [ expectation_failure ] a hole run that rises without end is not kept
      3 FAILED [ expectation_warning ] a hole run that rises without end is not kept
RESULT mock sepnopen pass=195 fail=24 err=0 skip=0 warn=12
     24 FAILED [ expectation_failure ] a prior that gives the objective a maximum is not separation
     12 FAILED [ expectation_warning ] a prior that gives the objective a maximum is not separation
RESULT mock held8 pass=217 fail=2 err=0 skip=0 warn=0
      2 FAILED [ expectation_failure ] a pole between adjacent rows of dense data is reached
```

### Roundings and OpenBLAS

`dev/nlpole-ulp.R`, two new designs (SEPPRIOR, seed 802, x perturbed:
no separation, finite standard errors; BINWALL, binomial seed 5: the
warning), and WALL now expects the warning alone (`ulp-after11.txt`):

```
ULP DENSE 1: 24 draws, 24 pass, largest |default - from start| 1.36e-12
ULP DENSE 2: 24 draws, 24 pass, largest |default - from start| 8.38e-13
ULP DENSE 3: 24 draws, 24 pass, largest |default - from start| 3.69e-13
ULP NEAR 1: 24 draws, 24 pass, largest |default - from start| 2.96e-12
ULP NEAR 2: 24 draws, 24 pass, largest |default - from start| 2.02e-12
ULP NEAR 3: 24 draws, 24 pass, largest |default - from start| 7.21e-12
ULP WALL 3: 24 draws, 24 pass
ULP SEP 2: 24 draws, 24 pass
ULP SEP 3: 24 draws, 24 pass
ULP SEP 4: 24 draws, 24 pass
ULP NOPOLE 1: 24 draws, 24 pass
ULP NOPOLE 2: 24 draws, 24 pass
ULP NOPOLE 3: 24 draws, 24 pass
ULP SEPPRIOR 802: 24 draws, 24 pass
ULP BINWALL 5: 24 draws, 24 pass
```

OpenBLAS 0.3.26 and 0.3.32 with LAPACK (`dev/ciharden-openblas.sh <v>
lapack`, rebuilt: Rlapack 616 and 617 routines to OpenBLAS;
`dev/nlpole-ob.sh`; `fr1/ob-0.3.26-*.txt`, `fr1/ob-0.3.32-*.txt`):
`test-fit-restart.R` `pass=219 fail=0 err=0 skip=0 warn=0` on each, and
15 ULP lines of 24 of 24 on each, as on the reference BLAS (the DENSE
and NEAR differences up to 1e-11). `dev/ciharden-out/` deleted.

### No change on bodies with no pole

- Guard script: 34 of 34 rows SAME against rellib-r23
  (`guard-after11.txt`); bitwise rows: 33 of 33 identical
  (`bit-after11.txt`).
- The review's no-change set (`nlpole-review-nochange.R`, 40 fits, 17
  digits): identical, line for line, to the review's before arm
  (`nochange-after11.txt`).
- Survey: 2555 rows, 0 differ (ROW lines, time field
  dropped; `fr1/accsum-after11.txt`), the same escapes, hole and past
  runs and evaluations as on rellib-r23:

  ```
  ALL rows 2555 differ 0
  COSTSUM before jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 723.6
  COSTSUM after11 jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 773.8
  ```

### Reruns on the final build (install 14)

- `test-fit-restart.R` (`t-fit-restart-after14.txt`):
  `RESULT test-fit-restart.R pass=231 fail=0 err=0 skip=0 warn=0`. On rellib-r23
  (`t-fit-restart-before13.txt`, the final file less the loose-hole
  test's new assertion): `RESULT test-fit-restart.R pass=167 fail=42 err=4 skip=0 warn=3`.
- Roundings (`ulp-after14.txt`): 16 of 16 ULP lines 24 of 24,
  CARRIED 101 among them; largest DENSE/NEAR difference
  7.21e-12.
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK (rebuilt, Rlapack 616 and 617
  routines; `ob14-<v>-*.txt`): `test-fit-restart.R`
  `RESULT test-fit-restart.R pass=231 fail=0 err=0 skip=0 warn=0` and
  `RESULT test-fit-restart.R pass=231 fail=0 err=0 skip=0 warn=0`; 16 and 16 of 16 ULP lines
  24 of 24. `dev/ciharden-out/` deleted.
- Guard script 34 of 34 SAME (`guard-after14.txt`); bitwise
  33 of 33 identical (`bit-after14.txt`); the review's no-change
  set identical to its before arm (`nochange-after14.txt`).
- Survey (`accsum-after14.txt`):

  ```
  ALL rows 2555 differ 0
  COSTSUM before jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 723.6
  COSTSUM after14 jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 683.2
  ```

### Suites and check

Plain tier on the final build (`dev/nlpole-tier14.sh`,
`dev/release/nlpole-plain14.log`, "NLPOLE-PLAIN14 ran 553 of 553"; every
file's lib: line names `wt-nlpole-lib`; `fr1/plain14-sum.txt`):

```
frmtmb files=353 pass=26833 fail=0 err=0 skip=243 warn=0
frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam files=33 pass=1855 fail=0 err=0 skip=5 warn=0
frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn files=16 pass=474 fail=0 err=0 skip=13 warn=0
frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample files=92 pass=4286 fail=0 err=0 skip=18 warn=0
frmtmb.spatial files=8 pass=551 fail=0 err=0 skip=6 warn=0
frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0
```

(The plain tier of install 11, `nlpole-plain11.log`, was also 553 of
553 with fail 0, err 0, warn 0; its session run was stopped when the
user's decisions came, and not used.)

Sessions on the final build (`dev/nlpole-sess14.sh`,
`dev/release/nlpole-sess14.log`, "NLPOLE-SESS14 ran 27 of 27"):

```
SESSION frmtmb forward files=340/353 pass=26833 fail=0 err=0 skip=243 warn=0
SESSION frmtmb reverse files=340/353 pass=27001 fail=0 err=0 skip=243 warn=0
SESSION frmtmb preload files=340/353 pass=27107 fail=0 err=0 skip=245 warn=0
SESSION frmtmb.coupling forward files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.coupling reverse files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.coupling preload files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam forward files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam reverse files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam preload files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.latent forward files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.latent reverse files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.latent preload files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.learn forward files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
SESSION frmtmb.learn reverse files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
SESSION frmtmb.learn preload files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
SESSION frmtmb.ode forward files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.ode reverse files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.ode preload files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.sample forward files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
SESSION frmtmb.sample reverse files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
SESSION frmtmb.sample preload files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
SESSION frmtmb.survival forward files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.survival reverse files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.survival preload files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.spatial forward files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
SESSION frmtmb.spatial reverse files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
SESSION frmtmb.spatial preload files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
```

No LEAK line without a `[with load of ...]` or `[extension session
state]` tag.

R CMD check `--as-cran` of core on the final build (`dev/nlpole-check.sh`):
"Status: 1 NOTE" (V8 unavailable for the HTML manual's math rendering);
tests OK (50 min). `dev/nlpole-check/` deleted.

Status (fix round 1): done. No job of this lane is running; every watcher
loop it started has ended.

## Fix round 2 (short check dev/reviews/2026-11-24-nlpole-short.md, verdict FIX)

Final build: install 18 (`dev/nlpole-out/install18.txt`). Logs under
`dev/nlpole-out/fr2/`. The short check's scripts were rerun unedited.

### What changed in this round

- `R/fit-restart.R`:
  - `nl_pole_carried(fit0, fit1, resp, ck, frame)` is a refit test
    (finding 1). The rows of the largest per-row gain (1, else 2) must
    each be a row whose wall bounds the gap the pole sits in at the kept
    fit (new `bound` of `nl_pole_walls()`); with them left out, both fits
    are made again from where they stand (new `nl_rows_refit()`: nlminb
    on doubles of `nl_row_loglik_at()`, the pole's coefficient held
    inside the piece between the kept rows' walls that it is in, new
    `nl_kept_piece()` and `wall_row` of `nl_pole_walls()`), and the
    warning comes only where the kept fit then leads by no more than
    `nl_probe_gain()`. `nl_carried_share` is gone. New helpers
    `nl_row_loglik_at()` and `nl_par_est()`; `nl_row_loglik()` keeps its
    sum check. The warning's text gives the lead without the rows.
  - two roxygen lines rewrapped to 80 columns.
- `R/se-check.R`, `sep_certificate_nl()`: the objective must be
  non-increasing over 2, 10, 100 and 1000 times the coefficient (each
  point no worse than the one before, the fit first, to 1e-12 of it)
  (finding 2).
- `tests/testthat/test-fit-restart.R`: lane nlband's loose-hole test now
  asserts no carried warning; the prior test adds the cauchy(0, 1) seed
  804 fit; the t2 test checks `nl_rows_refit()` instead of the share.
- `NEWS.md`: the carried rule and its counts; the separation bullet's
  four points.
- `dev/test-backlog.md`: two LOW items (finding 3; the carried check's
  cost).

### Finding 1: the carried warning, before and after

The short check's designs (`dev/reviews/nlpole-short-carried.R`; before
= its own logs on install 14, the share rule; after = install 17,
`fr2/short-carried-<a-d>17.txt`; truth "pole": a warning is false,
"row": a kept fit without one is a miss):

| design, truth | fits | kept | warned before | warned after |
|---|---|---|---|---|
| loose60 pole | 30 | 21 | 19 | 4 |
| two clusters n60 pole | 15 | 15 | 0 | 0 |
| dense n15 sd0.2 pole | 15 | 11 | 0 | 0 |
| dense n15 sd1 pole | 15 | 8 | 3 | 1 |
| dense n20 sd0.2 pole | 15 | 14 | 0 | 0 |
| dense n20 sd1 pole | 15 | 8 | 1 | 0 |
| dense n30 sd0.2 pole | 15 | 14 | 0 | 0 |
| dense n30 sd1 pole | 15 | 12 | 0 | 0 |
| student dense n100 t3 pole | 15 | 15 | 0 | 0 |
| student outlier n400 row | 10 | 0 | 0 | 0 |
| poisson log a/(x+b) n200 pole | 15 | 12 | 11 | 0 |
| poisson outlier n300 row | 10 | 10 | 10 | 10 |
| binomial band n20 pole | 15 | 15 | 0 | 0 |

The lane's own sets (`dev/nlpole-carried.R`; before `fr1/carried-
many3.txt`, `carried-one3.txt`; after `fr2/carried-many17.txt`,
`carried-one17.txt`):

| set | kept | warned before | warned after |
|---|---|---|---|
| 89 fits whose pole many rows support | 89 | 0 | 0 |
| the loose design's gap fits | 7 | 7 | 0 |
| one-row: outlier 1, 2, 4 | 3 | 3 | 3 |
| one-row: t2 n 1000, seeds 1, 2, 3, 5, 11, 16 | 6 | 6 | 5 |

So, after: false warnings 5 of 241 kept pole-model fits (before 41);
misses 1 of 19 one-row fits (before 0).

- The 5 that still warn (loose60 seeds 501, 512, 514, 518; dense n15 sd1
  seed 2) pass the refit test as the check defined it: their top row
  bounds the pole's gap (0.00 to 0.84 median gaps from the pole), and
  without it the pole fit no longer leads the other by more than 0.01.
  Their gains are 0.91 to 1.93 (loose60) and 23.5 (15 rows, noise sd 1).
  I read them as carried by that row: the data less that row do not
  prefer the pole.
- The miss, t2 seed 11 (gain 8.0, the pole near x 3.9, the review's
  "another pole fit 320 short"): its top row does not bound the pole's
  gap, so no refit runs.
- A first build of the refit let each refit move the pole anywhere: on
  edge k6 seed 2 (gain 815) the refit of the fit it beat went into the
  pole's gap and the check warned. Each refit now keeps the coefficient
  in its own piece. A second error in that build (an infinite inset on
  a piece open on one side) stopped the refit of the fit beaten from
  moving, and cost 6 of the 9 one-row warnings (`carried-one16.txt`),
  found with `dev/nlpole-probe8.R`.

Cost (`dev/nlpole-carried.R`, the time of `nl_pole_carried()` per kept
gap fit, 105 fits): 0.01 to 0.95 s, median 0.14 s; as a share of that
fit's whole time, median 0.57, 90th percentile 0.80, at most 0.91. It
runs only where a gap fit is kept and the top row bounds its gap; filed
LOW (a refit on the tape would be cheaper).

### Finding 2: the separation certificate

`dev/reviews/nlpole-short-sepcert.R` (`fr2/sepcert-after15.txt`): every
one of the 24 prior and bound fits now has the line of rellib-r23
(`nlpole-short-sepcert-before.log`), cauchy(0, 1) seed 4 among them
(code 1, standard errors 0.374 and 0.337, `frmtmb_conv_code` +
`frmtmb_conv_gradient`); the three far-start separated fits with no
prior (flatfar 1, 3, 4) keep `frmtmb_separation`. Test: "a prior that
gives the objective a maximum is not separation" adds seed 804; mock
`twopoint` (2 and 1000 times, each against the fit only) fails it
(`fr2/mock-twopoint.txt`: `pass=231 fail=2 err=0 skip=0 warn=1`).

### Finding 3: a large dense fit

`dev/nlpole-large.R` (`fr2/large.txt`): `a / (x + b)` on 20000 rows,
pole amplitude 1 and 0.05, seeds 1 and 2, |f0| 28363 to 43210. All four
reach the exact profile maximum (glob1() lower by 0.0000 to 0.86), and
each of the 14 calls of `nl_wall_rises()` rose toward both walls (the
ends 7e-5 to 5e-4 from them), so none was a level-both end. No false
refusal; filed LOW with these numbers.

### Tests and mocks

`test-fit-restart.R` (`fr2/t-fit-restart-after18.txt`):
`pass=233 fail=0 err=0 skip=0 warn=0`; rellib-r23
(`fr2/t-fit-restart-before.txt`): `pass=170 fail=42 err=4 skip=0
warn=3`. Mocks (`dev/nlpole-mockrun2.R`, `fr2/mock-<name>.txt`):

| mock | result |
|---|---|
| share (the round-1 rule) | pass=232 fail=1 warn=1 (the loose-hole test) |
| twopoint | pass=231 fail=2 warn=1 (seed 804) |
| carried (no warning) | pass=226 fail=2 err=1 |
| rises | pass=227 fail=6 warn=6 |
| levelboth | pass=230 fail=3 warn=3 |
| sepnopen | pass=207 fail=26 warn=13 |
| held8 | pass=231 fail=2 |
| jumps | pass=204 fail=22 err=1 |

### Roundings and OpenBLAS

`dev/nlpole-ulp.R` (`fr2/ulp-after18.txt`), two new designs
(LOOSEHOLE 513: the pole start and no warning; CAUCHY 804: no
separation, the convergence warning kept): 18 of 18 designs 24 of 24.

OpenBLAS 0.3.26 and 0.3.32 with LAPACK, rebuilt (Rlapack 616 and 617
routines to OpenBLAS; `fr2/ob-0.3.26-*.txt`, `fr2/ob-0.3.32-*.txt`):
`test-fit-restart.R` `RESULT test-fit-restart.R pass=233 fail=0 err=0 skip=0 warn=0` and
`RESULT test-fit-restart.R pass=233 fail=0 err=0 skip=0 warn=0`; 18 and 18 of 18
rounding designs 24 of 24. `dev/ciharden-out/` deleted.

### No change on bodies with no pole

- Guard script: 34 of 34 rows SAME (`guard-after18.txt`); bitwise
  rows 33 of 33 identical (`bit-after18.txt`); the review's no-change
  set identical to its before arm (`fr2/nochange-after18.txt`).
- Survey (`fr2/accsum-after18.txt`):

  ```
  ALL rows 2555 differ 0
  COSTSUM before jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 723.6
  COSTSUM after18 jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 972.1
  ```

### Suites and check

Plain tier on install 18 (`dev/nlpole-tier18.sh`,
`dev/release/nlpole-plain18.log`, "NLPOLE-PLAIN18 ran 553 of 553"; every
file's lib: line names `wt-nlpole-lib`; `fr2/plain-sum.txt`):

```
frmtmb files=353 pass=26835 fail=0 err=0 skip=243 warn=0
frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam files=33 pass=1855 fail=0 err=0 skip=5 warn=0
frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn files=16 pass=474 fail=0 err=0 skip=13 warn=0
frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample files=92 pass=4286 fail=0 err=0 skip=18 warn=0
frmtmb.spatial files=8 pass=551 fail=0 err=0 skip=6 warn=0
frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0
```

Not done: the three-order sessions and R CMD check. The session run of
install 18 (`dev/nlpole-sess18.sh`) was stopped by the machine
shutdown of 2026-11-24 and is void. On resuming (2026-11-29) the lane's
library was intact (install 18 finished at 10:56 on 2026-11-24, after
the last source edit at 10:54), but the user library
`C:/Users/adf44/AppData/Local/R/win-library/4.6` had 218 of 411
package directories with no `DESCRIPTION` (hollow, all dated
2026-11-29 05:50, among them generics, Rcpp, RTMB, TMB, Matrix, brms),
and frmtmb no longer loads ("there is no package called 'generics'",
`fr2/t-fit-restart-resume.txt`). The count did not change over 80 s,
so no restore was in progress. The user library is read-only to a lane,
so I did not repair it.

Status (fix round 2): code, tests, mocks, roundings, OpenBLAS, no-change runs
and the plain tier done on install 18; the sessions and R CMD check are
blocked by the hollow user library (above). No job of this lane is
running.

## Fix round 3 (second short check dev/reviews/2026-11-29-nlpole-short2.md, verdict FIX)

Final build: install 20 (`dev/nlpole-out/install20.txt`). Logs under
`dev/nlpole-out/fr3/`. The check's scripts were rerun unedited. The
session run of install 18 (`dev/nlpole-sess18.sh`), started after the
user library was restored, was stopped for this round and is void.

### What changed in this round

- `R/fit-restart.R`:
  - `nl_pole_carried()`: no bound condition (finding 1). The first row
    is the row of the largest per-row gain; the second is the row of
    the largest gain of the refit of the kept fit without the first
    over the refit of the fit it beat (finding 1). The gain is not read
    as carried where, with the rows left out, the piece of the beaten
    fit holds the kept coefficient, or the two refits end at one point
    (each parameter within 1e-6 of the other, relative) (finding 2).
  - `nl_rows_refit()`: nlminb runs once more from its own end (finding
    3); it returns the log-likelihood with the point as attribute `par`.
  - `nl_pole_walls()`: the `bound` field is gone.
  - `nl_pole_carried_warning()`: "trails the other by X" where the lead
    is below 0, "leads it by only X" where it is 0 to 0.01;
    "puts the pole of the body where it fits that row" (finding 4).
- `tests/testthat/test-fit-restart.R`: three tests (two adjacent
  outliers, seeds 7001 and 7005, warn and name both moved rows; t2 seed
  11 warns; 15 rows, seed 15002, keep the pole start with no warning).
- `NEWS.md`: the rule and its counts.
- `dev/test-backlog.md`: finding 5 filed LOW; the cost item rewritten
  with this round's numbers and the refit shortfall; a MEDIUM item for
  the design class the rule still gets wrong (below).
- dev scripts: `dev/nlpole-probe9.R`, `dev/nlpole-probe10.R`,
  `dev/nlpole-fr3a.sh`, `dev/nlpole-fr3b.sh`, `dev/nlpole-fr3mocks.sh`,
  `dev/nlpole-tier20.sh`, `dev/nlpole-sess20.sh`,
  `dev/nlpole-acc-after20.jobs`; four mocks in `dev/nlpole-mockrun2.R`;
  two rounding designs in `dev/nlpole-ulp.R`.

### Finding 1: two outlying rows, before and after

Before = the check's logs on install 18
(`dev/reviews/nlpole-short2-carried2-{pair,a}.log`); after = install 20
(`fr3/carried2-pair.txt`, `fr3/carried2-five.txt`).

| design, truth | kept | warned before | warned after |
|---|---|---|---|
| pair moved +8 +8, seeds 7001 to 7005, rows | 5 | 0 | 5 |
| pair moved +8 -8, seeds 7101 to 7103, rows | 2 | 0 | 2 |
| one outlier at the edge, seeds 7201 to 7203, row | 2 | 2 | 2 |
| t2 seeds 1 and 11, row | 2 | 1 | 2 |
| loose60 seeds 501, 512, 514, 518, pole | 4 | 4 | 4 |
| loose60 seed 513, pole | 1 | 0 | 0 |
| dense n15 sd 1 seed 2, pole | 1 | 1 | 0 |

Every two-row warning names the two moved rows (`fr3/probe9.txt`:
7005 rows 24 and 385, 7004 rows 248 and 356, 7101 rows 304 and 147,
each the pair `order(x)[200:201]`).

The first short check's designs (`dev/reviews/nlpole-short-carried.R`;
before = install 17, `fr2/short-carried-<a-d>17.txt`; after =
`fr3/short-carried-<a-d>.txt`):

| design, truth | fits | kept | warned before | warned after |
|---|---|---|---|---|
| loose60 pole | 30 | 21 | 4 | 12 |
| two clusters n60 pole | 15 | 15 | 0 | 0 |
| dense n15 sd0.2 pole | 15 | 11 | 0 | 0 |
| dense n15 sd1 pole | 15 | 8 | 1 | 0 |
| dense n20 sd0.2 pole | 15 | 14 | 0 | 0 |
| dense n20 sd1 pole | 15 | 8 | 0 | 0 |
| dense n30 sd0.2 pole | 15 | 14 | 0 | 0 |
| dense n30 sd1 pole | 15 | 12 | 0 | 0 |
| student dense n100 t3 pole | 15 | 15 | 0 | 0 |
| student outlier n400 row | 10 | 0 | 0 | 0 |
| poisson log a/(x+b) n200 pole | 15 | 12 | 0 | 0 |
| poisson outlier n300 row | 10 | 10 | 10 | 10 |
| binomial band n20 pole | 15 | 15 | 0 | 0 |

The lane's own sets (`dev/nlpole-carried.R`; before
`fr2/carried-many17.txt`, `carried-one17.txt`; after
`fr3/carried-many.txt`, `carried-one.txt`):

| set | kept | warned before | warned after |
|---|---|---|---|
| 89 fits whose pole many rows support | 89 | 0 | 0 |
| the loose design's gap fits | 7 | 0 | 4 |
| one-row: outlier 1, 2, 4 | 3 | 3 | 3 |
| one-row: t2 n 1000, seeds 1, 2, 3, 5, 11, 16 | 6 | 5 | 6 |

Totals:

| | before (fix round 2) | after (fix round 3) |
|---|---|---|
| false warnings, 241 kept pole-model fits | 5 | 16 |
| misses, 28 kept one-row and two-row fits | 8 | 0 |

(The 28: poisson outlier 10, outlier 3, t2 6, pair 7, edge 2; the
check's t2 1 and 11 are in the lane's t2 six.)

The rule still gets one design class wrong: a weak true pole that the
data place loosely in a hole (loose60: 0.2 / (x - 2) + N(0, 2), 60 rows;
the lane's loose set). 16 of 28 such kept fits warn, all 16 false
warnings above. Their gains are 0.03 to 1.9, at the level of the noise,
so leaving out one or two rows takes the lead away. `fr3/probe10-
loose.txt` places the named rows: on 6 of the 12 loose60 warnings (501,
508, 512, 514, 518, 530) the row's wall borders the pole's gap and the
pole sits beside it, as the check read seeds 501 to 518; on the other 6
(504, 506, 509, 511, 515, 517) the rows are 2 to 5 rows' walls from the
pole (gains 0.03 to 1.33, leads -0.05 to -0.72), and the text "puts the
pole where it fits that row" is wrong for them. The bound condition of
fix round 2 hid most of these (4 of 21 warned) at the cost of 8 misses.
A relaxed condition, the top row at most 2 walls from the pole, would
leave 8 of 21 loose60 warnings and keep the 13 t2 and pair warnings
(`fr3/probe10-t2pair.txt`: the top row is 0 to 2 walls from the pole);
I did not adopt it, since it is another threshold set on these designs.
Filed MEDIUM (needs a user decision).

### Finding 2: refits that meet

Dense n 15 sd 1 seed 2 (`fr3/probe15.txt`, the check's script): both
refits without rows 14 and 15 end at b -2.168043, ll -14.57544, as the
check found; the rule now reads that as not carried (`fr3/carried2-
five.txt`: kept, no warning). Test "refits that meet do not call a true
pole carried"; mock `samepoint` fails it.

### Finding 3: the refits stop short

nlminb now runs once more from its own end. That closed none of the 4
gaps of the check's table (`fr3/carried2-pair.txt`: 185.3 against
197.6, 101.9 against 186.2, 101.5 against 187.6, 127.9 against 196.7).
`fr3/probe9.txt` shows why: without the outlier the fit with the pole
moves toward the other row's wall, a near 0; nlminb stops at its
iteration limit (code 10, 150 iterations), and the run from its end
stops at once with false convergence (8), 0.003 higher. With 1000
iterations the refit gains 1.7 more, still 83 below the jittered
starts. No warning turned on it: each such lead is 100 or more from
0.01, and where the two refits meet the rule no longer reads the lead.
Mock `onerun` (one run) fails no test. Kept, and filed with the cost
item.

### Finding 4: the text

`fr3/carried2-five.txt`, loose60 501: "fitted again without it, the fit
with the pole trails the other by 0.856". The finding-2 case no longer
warns.

### Finding 5: filed

LOW in `dev/test-backlog.md` ("A runaway coefficient that stops at a
bound gets no message"), with the check's numbers.

### Cost

The check's `cost` section (`fr3/carried2-cost.txt`, 10 kept gap fits):
`nl_pole_carried()` took 0.13 to 0.58 s, 0.15 to 0.83 of the fit's
time, median 0.72 (the check on install 18: 0.07 to 0.86 s, median
0.74). Pair seed 7005: 0.47 s of 0.58 (before 1.25 of 1.44). The lane's
105 kept gap fits (`dev/nlpole-carried.R`): 0.06 to 0.72 s, median 0.22
s, median 0.76 of the fit's time, 90th percentile 0.86, at most 0.92
(fix round 2: median 0.14 s, 0.57); the check now runs on every kept gap
fit, not only where the top row borders the gap. Filed LOW (updated).

### Tests and mocks

`test-fit-restart.R` (`fr3/t-fit-restart-after20.txt`):
`pass=242 fail=0 err=0 skip=0 warn=0`; rellib-r23
(`fr3/t-fit-restart-before.txt`): `pass=171 fail=47 err=5 skip=0
warn=3`. Mocks (`dev/nlpole-mockrun2.R`, `fr3/mock-<name>.txt`):

| mock | result | fails |
|---|---|---|
| bound (top row must border the gap) | pass=241 fail=1 | t2 seed 11 |
| nextgain (second row = second-largest gain) | pass=240 fail=1 err=1 | two adjacent outliers |
| samepoint (no one-piece or one-point check) | pass=241 fail=1 warn=1 | refits that meet |
| onerun (one nlminb run) | pass=242 fail=0 | none |
| share (fix round 1 rule) | pass=239 fail=2 err=1 warn=3 | loose hole, pair, refits that meet |
| carried (no warning) | pass=230 fail=4 err=2 | |
| twopoint | pass=240 fail=2 warn=1 | |
| rises | pass=236 fail=6 warn=6 | |
| levelboth | pass=239 fail=3 warn=3 | |
| sepnopen | pass=216 fail=26 warn=13 | |
| held8 | pass=240 fail=2 | |
| jumps | pass=205 fail=27 err=2 | |

### Roundings and OpenBLAS

`dev/nlpole-ulp.R` (`fr3/ulp-after20.txt`), two new designs (PAIR 7005:
the pole start and `frmtmb_nl_pole_carried` alone, naming both moved
rows; DENSE15 15002: the pole start and no warning): 20 of 20 designs
24 of 24.

OpenBLAS 0.3.26 and 0.3.32 with LAPACK, rebuilt (Rlapack 616 and 617
routines to OpenBLAS; `fr3/ob-build-*.txt`, `fr3/ob-0.3.26-*.txt`,
`fr3/ob-0.3.32-*.txt`): `test-fit-restart.R`
`RESULT test-fit-restart.R pass=242 fail=0 err=0 skip=0 warn=0` under
both; 20 and 20 of 20 rounding designs 24 of 24. `dev/ciharden-out/`
deleted.

### No change on bodies with no pole

- Guard script: 34 of 34 rows SAME (`fr3/guard-after20.txt`); bitwise
  rows 33 of 33 identical (`fr3/bit-after20.txt`); the review's
  no-change set, 40 rows, identical to its before arm
  (`fr3/nochange-after20.txt`).
- Survey (`fr3/accsum-after20.txt`):

  ```
  ALL rows 2555 differ 0
  COSTSUM before jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 723.6
  COSTSUM after20 jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452 secs 836.2
  ```

### Suites and check

Plain tier on install 20 (`dev/nlpole-tier20.sh`,
`dev/release/nlpole-plain20.log`, "NLPOLE-PLAIN20 ran 553 of 553"; every
file's lib: line names `wt-nlpole-lib`; `fr3/plain-sum.txt`, by
`dev/nlpole-plainsum.sh`):

```
frmtmb files=353 pass=26843 fail=1 err=0 skip=243 warn=0
frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam files=33 pass=1855 fail=0 err=0 skip=5 warn=0
frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
frmtmb.learn files=16 pass=474 fail=0 err=0 skip=13 warn=0
frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample files=92 pass=4286 fail=0 err=0 skip=18 warn=0
frmtmb.spatial files=8 pass=551 fail=0 err=0 skip=6 warn=0
frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0
```

The one failure is not this lane's: `test-curve-gratia.R`, "the
max-deviation simulation is gratia's, on gratia's own inputs"
(`abs(mine$crit - theirs)` 0.23 against 3 Monte Carlo SEs 0.01). It
fails the same way on rellib-r23 (`fr3/t-curve-gratia-before.txt`,
`pass=12 fail=1`) and passed in fix round 2 on 2026-11-24 (`pass=13`).
In between, the user library was restored as CRAN binaries
(2026-11-29); its gratia is now 0.12.1, and the version of 2026-11-24 is
not recorded. The test compares with gratia's `confint(type =
"simultaneous")`, and the frmtmb code it runs is the same on both
arms, so the change is in the user library, most likely gratia. Needs
the user (not filed in this lane).

Three-order sessions on install 20 (`dev/nlpole-sess20.sh`,
`dev/release/nlpole-sess20.log`, "NLPOLE-SESS20 ran 27 of 27"):

```
SESSION frmtmb forward files=340/353 pass=26843 fail=1 err=0 skip=243 warn=0
SESSION frmtmb reverse files=340/353 pass=27011 fail=1 err=0 skip=243 warn=0
SESSION frmtmb preload files=340/353 pass=27117 fail=1 err=0 skip=245 warn=0
```

The one failure in each core session is `test-curve-gratia.R` (above).
Each of the 24 extension sessions has fail=0 err=0, with the counts of
the plain tier (coupling 551, eam 1855, latent 700, learn 474, ode 549,
sample 4286 over 87 of 92 files, survival 575, spatial 551). 70 LEAK
lines, as in the session run of install 14.

R CMD check `--as-cran` (`dev/nlpole-check.sh`, log kept as
`fr3/check.log`): "Status: 1 ERROR, 1 NOTE". The ERROR is the tests,
whose only failure is `test-curve-gratia.R:64` (above): `[ FAIL 1 |
WARN 0 | SKIP 279 | PASS 26580 ]`, 44 min. The NOTE is the known one (V8
unavailable for the HTML manual's math rendering). Every other check is
OK. `dev/nlpole-check/` and `dev/ciharden-out/` deleted.

Status (fix round 3): all jobs done on install 20. The rule now misses
none of the 28 one-row and two-row fits and gives no false warning on
dense or poisson poles. It still gets one design class wrong, a weak
true pole that the data place loosely in a hole: 16 false warnings of
28 such kept fits (12 of 21 loose60, 4 of 7 of the lane's loose set),
up from 4. That needs a user decision (MEDIUM in the backlog). The
`test-curve-gratia.R` failure comes from the restored user library, not
from this lane, and needs the user. No job of this lane is running.

## Fix round 4 (user decision of 2026-11-30 on the weak loose pole)

The user's decision on the class fix round 3 left open: "Keep, fix
text". The rule of fix round 3 stays, with no distance cutoff. At a
gain of 0.03 to 1.9, the choice between the two starts is as fragile
as the warning says. The text now states only what was measured.

Final build: install 21 (`dev/nlpole-out/install21.txt`). Logs under
`dev/nlpole-out/fr4/`.

### What changed in this round

- `R/fit-restart.R`:
  - New `nl_rows_beside(wl, at, rows)`: the named rows whose wall
    borders the gap that the pole's coefficient sits in, that is, no
    other row's wall lies between that row's wall and the coefficient.
    `nl_pole_carried()` returns them as `beside`.
  - `nl_pole_carried_warning()`: the text says that leaving out the
    rows "flips the choice between the two starts" (lead below 0) or
    "leaves open the choice" (lead 0 to 0.01). It adds "The pole sits
    beside row k, where it fits that row, and the standard errors at
    such a spike are not reliable" only for the rows in `beside`;
    otherwise it says "The standard errors do not reflect that choice".
    The roxygen of both functions gives the why: that one row flips the
    choice is measured; that the pole fits the row is not, and it was
    false on 6 of the 12 loose60 warnings.
- `R/fit.R`, `nl_starts` (`man/frmtmb_control.Rd` regenerated): the
  warning's two parts, and the weak-pole case with its counts (12 of 21
  kept fits warn on the loose60 design, 6 of them naming a row beside
  the pole).
- `NEWS.md`: the same, with the gains (0.03 to 1.9) as a property of
  the fits.
- `tests/testthat/test-fit-restart.R`: one assertion for each branch.
  The outlier test (seed 101, row 222 borders the gap) asserts "The
  pole sits beside row 222, where it fits that row". The t2 seed 11
  test (row 608, two walls from the pole) asserts "flips the choice
  between the two starts", "The standard errors do not reflect that
  choice", and no "where it fits".
- `dev/test-backlog.md`: the MEDIUM item is now "(was: needs a user
  decision)", with a CLOSED line that gives the decision and points to
  `?frmtmb_control` and NEWS. The history is kept.
- dev scripts: `dev/nlpole-probe11.R` (every carried warning's text
  against the walls), `dev/nlpole-fr4old.sh`, `dev/nlpole-fr4a.sh`,
  `dev/nlpole-fr4b.sh`.

### The clause, warning by warning

`dev/nlpole-probe11.R` (`fr4/probe11-{loose,t2,pair}.txt`) prints, for
each carried warning, the named rows, the number of other rows' walls
between each row's wall and the kept pole, and the rows the clause
names. It checks that the clause names exactly the rows at 0. That
holds on all 44 warnings:

| design | warnings | with the clause | rows at 0 named, others not |
|---|---|---|---|
| loose60, seeds 501 to 530 | 12 | 6 (501, 508, 512, 514, 518, 530) | 12 of 12 |
| lane's loose set (n 50) | 4 | 2 (seeds 3, 4) | 4 of 4 |
| t2 n 1000, seeds 1 to 20 | 6 | 5 (not seed 11: row 608, 2 walls) | 6 of 6 |
| outlier 1, 2, 4 | 3 | 3 | 3 of 3 |
| pair +8 +8, seeds 7001 to 7005 | 5 | 4 (not 7003: row 161, 1 wall) | 5 of 5 |
| pair +8 -8, seeds 7101 to 7103 | 2 | 2 (both rows) | 2 of 2 |
| edge, seeds 7201 to 7203 | 2 | 2 | 2 of 2 |
| poisson outlier, seeds 4101 to 4110 | 10 | 10 | 10 of 10 |

On the 6 loose60 warnings without the clause (504, 506, 509, 511, 515,
517), the named rows are 2 to 6 walls from the pole. On a two-row
warning the clause can name one row of the two: pair seed 7005 gives
"carried by two rows (24 and 385) ... The pole sits beside row 24",
since row 385 is one wall beyond. Of the 28 one-row and two-row fits,
26 have the clause.

Examples (`fr4/probe11-loose.txt`, `fr4/probe11-t2.txt`):

- loose60 501: "... is carried by one row (46): fitted again without
  it, the fit with the pole trails the other by 0.856, so leaving out
  that row flips the choice between the two starts. The pole sits
  beside row 46, where it fits that row, and the standard errors at
  such a spike are not reliable. Check the row, or give `start` to fit
  from elsewhere"
- loose60 504: "... is carried by two rows (15 and 36): fitted again
  without them, the fit with the pole trails the other by 0.0561, so
  leaving out those rows flips the choice between the two starts. The
  standard errors do not reflect that choice. Check the rows, ..."

### Tests

- On the fix-round-3 build (install 20, before the reinstall;
  `fr4/t-fit-restart-old20.txt`): `pass=242 fail=4 err=0 skip=0
  warn=0`. The 4 failures are the new assertions, each in the intended
  way: the outlier test does not find "The pole sits beside row 222,
  where it fits that row". The t2 seed 11 test does not find "flips the
  choice" or "The standard errors do not reflect that choice", and finds
  "where it fits".
- On install 21 (`fr4/t-fit-restart-after21.txt`): `pass=246 fail=0
  err=0 skip=0 warn=0`.

### Roundings, one session, check

- `dev/nlpole-ulp.R` on install 21 (`fr4/ulp-after21.txt`): 20 of 20
  designs pass 24 of 24 (CARRIED 101 and PAIR 7005 among them, whose
  pass test reads the warning's class and rows, not its clause).
- Core suite in one R session, forward order (`dev/nlpole-fr4b.sh`,
  `fr4/sess-frmtmb-forward.txt`, lib: `wt-nlpole-lib`):
  `SESSION frmtmb forward files=340/353 pass=26847 fail=1 err=0
  skip=243 warn=0`. That is 4 more passes than fix round 3 (the new
  assertions) and the same one failure, `test-curve-gratia.R`, which
  comes from the library restore (gratia 0.12.1; the gratia lane fixes
  it). 10 LEAK lines, as in fix round 3's forward session.
- Not run, as the coordinator directed: OpenBLAS and the survey. This
  round changes the warning's text and adds `beside`, computed only
  after the rule has decided to warn. It changes no fit, no estimate and
  no decision to warn, so neither run can differ.
- R CMD check `--as-cran` (the help changed; `dev/nlpole-check.sh`, log
  kept as `fr4/check.log`): "Status: 1 ERROR, 1 NOTE". The Rd checks
  are OK (files, line widths, cross-references, code/documentation,
  usage). The ERROR is the tests, whose only failure is
  `test-curve-gratia.R:64`: `[ FAIL 1 | WARN 0 | SKIP 279 | PASS 26584 ]`,
  40 min. The NOTE is the known one (V8 unavailable for the HTML
  manual's math rendering). `dev/nlpole-check/` deleted.

Status (fix round 4): all jobs done on install 21. No job of this lane
is running.

## Fix round 5 (third short check dev/reviews/2026-11-30-nlpole-short3.md, verdict SHIP, three LOW)

Final build: install 22 (`dev/nlpole-out/install22.txt`). Logs under
`dev/nlpole-out/fr5/`.

### What changed in this round

- L1, `nl_rows_beside()` (`R/fit-restart.R`): the walls of the other
  named rows no longer block. On two outlying rows on one side of the
  pole, the inner row's wall had hidden the outer row's, though the pole
  fits both and moves onto the outer row once the inner one is left out.
  The roxygen gives that reason.
- L2, `nl_pole_carried_warning()`: the text says "fitted again without
  it, as far as the refits reached, the fit with the pole trails the
  other by X". The lead is that of the refits, and they can stop short.
  On loose60 seed 517 the refits gave -0.0475 where the exact profile
  gives +0.0007 (the check's `nlpole-short3-exact.R`), so "flips" there
  should be "leaves open". The wording applies to every warning, not
  only that case. The cost and shortfall item in `dev/test-backlog.md`
  now records the case. There is no lead band and no special case.
- L3, `nl_starts` (`R/fit.R`, `man/frmtmb_control.Rd` regenerated) and
  NEWS: a pole that three or more rows carry is not flagged. With three
  adjacent rows moved by 40 noise sd under `c + a / (x + b)` (the
  check's seeds 7301 to 7303), one fit of three (seed 7301) kept the
  pole with only the `frmtmb_nl_pole_start` message.
- `tests/testthat/test-fit-restart.R`: the two-row test (seeds 7001 and
  7005) also asserts that the clause names both moved rows ("beside
  rows a and b").
- `dev/nlpole-probe11.R` counts the walls between with the same rule.
  "any row" gives the old count. New scripts: `dev/nlpole-fr5old.sh`,
  `dev/nlpole-fr5a.sh`, `dev/nlpole-fr5b.sh`.

### The clause on all 44 warnings, with this rule

`fr5/probe11-{loose,t2,pair}.txt`: on 44 of 44 warnings the clause names
exactly the rows at 0 under the new rule (0 WRONG). It changed on 6
warnings, each a two-row warning whose rows lie on one side of the pole:

| warning | rows | walls between, new (old) | clause, new (old) |
|---|---|---|---|
| pair 7001 | 114, 228 | 0, 0 (0, 1) | 114, 228 (114) |
| pair 7002 | 72, 216 | 0, 0 (0, 1) | 72, 216 (72) |
| pair 7004 | 248, 356 | 0, 0 (0, 1) | 248, 356 (248) |
| pair 7005 | 24, 385 | 0, 0 (0, 1) | 24, 385 (24) |
| lane's loose set 4 | 30, 46 | 0, 0 (1, 0) | 30, 46 (46) |
| lane's loose set 3 | 44, 6 | 1, 0 (2, 0) | 6 (6) |

(The last row's count changed but its clause did not.) The 12 loose60
warnings keep their clauses: 6 with the clause (501, 508, 512, 514,
518, 530), 6 without (504, 506, 509, 511, 515, 517), as the docs say.
The one-row and two-row fits keep 26 of 28 with the clause (not t2
seed 11, not pair 7003). Pair 7005 now reads: "... carried by two rows
(24 and 385): fitted again without them, as far as the refits reached,
the fit with the pole trails the other by 193, so leaving out those
rows flips the choice between the two starts. The pole sits beside rows
24 and 385, where it fits those rows, and the standard errors at such a
spike are not reliable. ..."

### Tests, roundings, check

- The new test file on install 21, before the reinstall
  (`fr5/t-fit-restart-old21.txt`): `pass=246 fail=4 err=0 skip=0
  warn=0`. The 4 failures are the new assertion, on both seeds, as
  intended: no "beside rows a and b" (length 0), so the set is not the
  moved pair.
- On install 22 (`fr5/t-fit-restart-after22.txt`): `pass=250 fail=0
  err=0 skip=0 warn=0`.
- `dev/nlpole-ulp.R` (`fr5/ulp-after22.txt`): 20 of 20 designs pass 24
  of 24.
- R CMD check: see the end of this section.
- Not run, as in fix round 4: OpenBLAS and the survey. `beside` and the
  text are computed only after the rule has decided to warn, so no fit,
  estimate or decision to warn can change.
- R CMD check `--as-cran` (the help changed; `fr5/check.log`):
  "Status: 1 ERROR, 1 NOTE". The Rd checks are OK. The ERROR is the
  tests, whose only failure is `test-curve-gratia.R:64` (the library
  restore; the gratia lane fixes it): `[ FAIL 1 | WARN 0 | SKIP 279 |
  PASS 26588 ]`, 39 min. The NOTE is the known one (V8 unavailable).
  `dev/nlpole-check/` deleted.

Status (fix round 5): all jobs done on install 22. No job of this lane
is running.

## Fix round 6 (fourth short check dev/reviews/2026-11-30-nlpole-short4.md, verdict FIX)

Final build: install 23 (`dev/nlpole-out/install23.txt`). Logs under
`dev/nlpole-out/fr6/`.

### What changed in this round

- Finding 1 (MEDIUM), `nl_rows_beside(wl, at, rows, d)`: a row is named
  in the clause only if the kept fit also gains on it (`d`, the per-row
  gain that `nl_pole_carried()` already has, above 0). Why: the geometric
  condition cannot tell a row the pole fits from a row the pole only
  moves to once the first row is left out. On pairs 7004, 7005, 7101
  and 7102 the second row ranks 399 or 400 of 400 by gain at the kept
  fit (-6.3 to -48.6), so "where it fits those rows" was false for it.
  The condition is stated in the roxygen and here.
- Finding 2 (LOW): "leads the other by only X" (was "leads it by only
  X"). The help says that the choice "flips or is left open, as far as
  the refits without them reached".
- Finding 3 (LOW): the help and NEWS now say that a pole that three or
  more rows carry is flagged only where leaving out one or two of them
  flips the choice. With three adjacent rows moved by 40 noise sd, one
  fit of three kept the pole with only the `frmtmb_nl_pole_start`
  message (seed 7301), and one warned, naming two of the rows (7303).
- The help (`nl_starts`, `man/frmtmb_control.Rd` regenerated) and NEWS
  say that the clause names a row "whose wall borders the gap the pole
  sits in, or is cut off from it only by the other named row, and which
  the kept fit gains on".
- `tests/testthat/test-fit-restart.R`, the two-row test: seed 7001
  asserts that the clause names both moved rows, and seed 7005 asserts
  that it names row 24 only.
- `dev/nlpole-probe11.R` checks the rule with the gain and prints each
  named row's gain. It has a new `triple` section (seeds 7301 to 7303).
  `dev/nlpole-mockrun2.R` has the new mock `toponly` (the clause names
  the first row only). New scripts: `dev/nlpole-fr6old.sh`,
  `dev/nlpole-fr6a.sh`, `dev/nlpole-fr6b.sh`.

### The clause on 45 warnings

`fr6/probe11-{loose,t2,pair}.txt`: the 44 warnings of fix rounds 4 and
5 plus the triple 7303 warning. On every one, the clause names exactly
the rows that border the gap under the rule and have a gain above 0
(0 WRONG). The reviewer's opposite pairs 7101 and 7102 are the
`PAIROPP 1` and `2` rows. The two-row warnings:

| warning | rows (gain) | clause, fix round 6 | fix round 5 |
|---|---|---|---|
| pair 7001 | 114 (+73.6), 228 (+56.1) | 114, 228 | 114, 228 |
| pair 7002 | 72 (+79.7), 216 (+61.5) | 72, 216 | 72, 216 |
| pair 7004 | 248 (+88.7), 356 (-47.6) | 248 | 248, 356 |
| pair 7005 | 24 (+90.7), 385 (-48.6) | 24 | 24, 385 |
| opposite 7101 | 304 (+91.5), 147 (-6.28) | 304 | 304, 147 |
| opposite 7102 | 351 (+92.8), 134 (-39.7) | 351 | 351, 134 |
| triple 7303 | 47 (+48.0), 172 (+39.7) | none (1 wall each) | none |
| loose60 530 | 28 (+1.34), 15 (-0.0064) | 28 | 28 |

This is the result the coordinator expected: both rows for 7001 and
7002, and the first row only for 7004, 7005, 7101 and 7102. The
documented counts hold: 6 of the 12 loose60 warnings have the clause,
and 26 of the 28 one-row and two-row fits do.

### Tests, roundings, check

- The new test file on install 22, before the reinstall
  (`fr6/t-fit-restart-old22.txt`): `pass=247 fail=1 err=0 skip=0
  warn=0`. The failure is the seed 7005 assertion, as intended: actual
  24 and 385, expected 24.
- The seed 7001 assertion (both rows) cannot fail on install 22, which
  already names both rows (L1 of fix round 5). It failed on install 21
  (fix round 5, `fr5/t-fit-restart-old21.txt`). On install 23 the mock
  `toponly`, which names the first row only, fails it
  (`fr6/mock-toponly.txt`: `pass=247 fail=1`, "Actual: 114 Expected:
  114, 228"). So it guards against a fix that drops the second row
  everywhere.
- On install 23 (`fr6/t-fit-restart-after23.txt`): `pass=248 fail=0
  err=0 skip=0 warn=0`.
- `dev/nlpole-ulp.R` (`fr6/ulp-after23.txt`): 20 of 20 designs pass 24
  of 24.
- Not run, as in fix rounds 4 and 5: OpenBLAS and the survey. `beside`
  and the text are computed only after the rule has decided to warn.
- R CMD check `--as-cran` (the help changed; `fr6/check.log`):
  "Status: 1 ERROR, 1 NOTE". The Rd checks are OK. The ERROR is the
  tests, whose only failure is `test-curve-gratia.R:64` (the library
  restore; the gratia lane fixes it): `[ FAIL 1 | WARN 0 | SKIP 279 |
  PASS 26586 ]`, 39 min. The NOTE is the known one (V8 unavailable).
  `dev/nlpole-check/` deleted.

Status (fix round 6): all jobs done on install 23. No job of this lane
is running.
