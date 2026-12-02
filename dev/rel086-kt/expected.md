# Key-table reruns for frmtmb 0.86.0: what each item should show

This page is a reference for the person who reads the queue logs. It gives, per
item of `dev/rel086-kt/run-queue.sh`, the numbers that the lane's last record
states, the record line that holds them, the approximate runtime, and the build
the number came from.

Sources: the four digests in `dev/rel086-log/digest-*.md`, checked against the
lane records and logs named per item. A citation `ordmix-findings.md:312` is a
line of `dev/ordmix-findings.md` in the lane tree
(`C:/Users/adf44/source/r/frmtmb-wt-<lane>`); a log citation is a line of the
lane's own log. Every quote is verbatim; where the record condenses spaces, the
log line is cited too.

Logs: `dev/rel086-log/kt/<item>.txt`; files the scripts write go to
`dev/rel086-log/kt/ordmix-out/`, `drawlaw-out/` and `gp-out/`. Driver lines:
`KT <item> start`, `KT <item> end ... exit <code>`, then `KT <item> lib: ...`.
Every frmtmb item must show `rellib-r25` (frmtmb 0.86.0), except the `base`
arms, which show `rellib-r24` (0.85.0). The lanes' own base arms read
`rellib-r23` (0.84.0); every base arm here reads `rellib-r24` instead, because
the record says that 0.85.0 left each lane's functions as they were at
00c68f48 (ordmix-findings.md:18-20, drawlaw-findings.md:927-928, smallsilent-findings.md:739-755,
gp digest section 2). So a base arm should reproduce the lane's rellib-r23
numbers; a difference there is a 0.85.0 effect, not a lane effect.

Items that print no `lib` line (the driver says "none printed"): the summary
items (`*-sum`, `ordmix-rvsum`, `ordmix-rvsurvey`, `ordmix-llobj`,
`drawlaw-cmp3`, `drawlaw-csum-*`), `ordmix-nan3-base` (the script prints none;
it loads rellib-r24 only) and `gp-ex1-lane-q*` (the script prints none; it
loads rellib-r25 first).

Runtimes are for one R process at a time, estimated from lane log timestamps
and the per-fit times in the lanes' TSVs. The lanes ran most of these with two
R processes at a time on a shared machine, so the times here can be shorter.

None of the four lanes reran a key table on its 0.85.0 build, except gp (the
cost grid and the scope counts). Every other number below is from a build before
the move onto 0.85.0; the item says which.

## Run it

```sh
bash dev/rel086-kt/run-queue.sh > dev/rel086-log/kt/queue.txt 2>&1
```

To run a subset, give item names or quoted patterns, for example
`bash dev/rel086-kt/run-queue.sh 'smallsilent-*' 'gp-exact-*'`. A summary item
needs the items it reads (named per item below).

Total: about 3 h 20 min at one process (88 items): cheap items about 60 min,
the ordmix weight battery about 28 min, the gp cost grid and scope about 29 min,
the drawlaw fires about 13 min, the ordmix defer battery about 72 min (36 min
per arm), plus about 7 min of process start-up. This is below 6 hours, so no
item is marked optional. If time is short, drop the `ordmix-defer-base-*` arm
first (36 min): the lane's rellib-r23 arm is on record.

## What was copied and edited

Each script is a copy of the release tree's `dev/` copy (each was compared
byte for byte with the lane tree's file: all equal), named
`<lane>-<original basename>`. Edits are library paths, tree paths, output paths
and `source()` paths only; nothing else changed, and no line was added.

- Library paths, every R copy: the lane library (`wt-ordmix-lib`,
  `wt-drawlaw-lib`, `wt-smallsilent-lib`, `wt-gp-lib`) became
  `C:/Users/adf44/source/r/rellib-r25`, and `rellib-r23` became
  `C:/Users/adf44/source/r/rellib-r24`. So a lane arm reads
  `c(rellib-r25, rellib-r24, user library)` and a base arm
  `c(rellib-r24, user library)`. The drawlaw scripts take the library as an
  argument; the queue passes rellib-r25 or `base`.
- `ordmix-ordmix-r86-defer-sum.R`: `O` is `dev/rel086-log/kt/ordmix-out/`.
- `ordmix-ordmix-r86-nan3.R`: reads
  `dev/rel086-kt/ordmix-in/nan-cum_cum-int-300-29.rds`, a copy of the lane's
  `dev/ordmix-r86-out/nan-cum_cum-int-300-29.rds` (an input, made by the lane's
  `dev/ordmix-r86-nan.R` on rellib-r23).
- `ordmix-ordmix-r86-rvsum.R`, `-r86-rvsurvey.R`, `-rv-w2-sum.R`,
  `-rv-floor-sum.R`, `-rv-llobj.R`: the base and lane directories are both
  `dev/rel086-log/kt/ordmix-out/rv`. The base files there are this queue's
  rellib-r24 arm, not the lane reviewer's rellib-r23 files.
- `drawlaw-drawlaw-fires.R`, `-poolk.R`, `-cost.R`, `-rv-fr2.R`,
  `-rv-route.R`: `source("dev/rel086-kt/drawlaw-drawlaw-cases.R")` (the lane's
  helper, copied unchanged). The tracked helpers it reads
  (`dev/predraw2-cases.R`, `dev/reviews/drawdir-review-survey.R`,
  `dev/drawdir-cases.R`, `dev/ppdraw-sweep-gen.R`, and ordmix's
  `dev/optima-csmix.R`) are read in place in the release tree; each is equal
  to the lane tree's file.
- `drawlaw-drawlaw-rv-fr2.R`, `-rv-route.R`: `setwd()` to the release tree.
  `-rv-route.R` saves `dev/rel086-log/kt/drawlaw-out/route-<tag>.rds`;
  `drawlaw-drawlaw-rv-cmp3.R` reads `route-r25.rds` and `route-r24.rds` there.
- `drawlaw-drawlaw-csum.sh`: `cd` to the release tree, and the brms reference
  is read READ-ONLY from the lane tree,
  `C:/Users/adf44/source/r/frmtmb-wt-drawlaw/dev/drawlaw-out/brms-1.txt`.
- Copied unchanged: `drawlaw-drawlaw-cases.R`, `gp-gp-gscostsum.sh`,
  `gp-gp-rv-scopesum.sh`.
- New, not a lane script: `kt-ordmix-wsweep-sum.sh`, the awk count that the
  ordmix record took by hand over the wsweep TSVs (no R). Run on the lane's
  own TSVs it gives the record's counts (see ordmix-wsweep-sum).
- Not copied: the lanes' bash drivers (`dev/ordmix-r86-defer.sh`,
  `-wsweep.sh`, `-rv.sh`, `dev/reviews/ordmix-rv-w2.sh`, `-w3.sh`,
  `dev/gp-r85cost-driver.sh`, `dev/gp-r.sh`, `dev/drawlaw-run.sh`). The queue
  calls their Rscript lines directly, with the same arguments, one at a time.

brms: the drawlaw comparison reuses the lane's brms 2.23.0 reference
(`brms-1.txt`, brms fits on rellib-r23). It is not rerun. The brms fits do not
depend on the frmtmb build (the data come from R's generators; the posterior is
brms's), so the reference holds for 0.86.0. A rerun would need a Stan compile
per model plus 7 to 92 s per fit (about 6 min of sampling,
drawlaw-findings.md:66-76) and is not needed for the comparison.

## smallsilent

### smallsilent-gevtail-lane, smallsilent-gevtail-base (6062, 6084), about 30 s each

Lane lines, `gevtail-lane.txt` lines 7, 13, 18, 21, 23, 25 (log
`dev/smallsilent-out/`):

    xi -0.90 x     -1e+19 tape  -1.14887e+21 evd  -1.14887e+21 grad -128 1.28e+21 -6.05e+21
    xi  0.20 x      1e+17 tape      -225.207 evd      -225.207 grad 6e-17 5 1090
    LPDF_OFF 0 of 246
    LCCDF rows 1607 nonfinite 0 worst finite rel err 1.61e-11
    xi 1e-8 x    744.8 tape -744.7972264 exact -744.7972264 grad 1.22139 744.794 277361
    xi 1e-8 x    1e+12 tape -921044036.7 exact -921044036.7 grad 0.000122128 99990000 8.21054e+16

Record: smallsilent-findings.md:128 "| lane (`gevtail-lane.txt`) | 0 of 246 |
-1.14887e+21 | -225.207 |" and :196 "| lane | 0 | 1.61e-11 |".

Base (rellib-r24; record from rellib-r23), `gevtail-base.txt` lines 108, 114:
`LPDF_OFF 96 of 246`, `LCCDF rows 1607 nonfinite 1058 worst finite rel err
0.000487`; smallsilent-findings.md:127 "| base (`gevtail-base.txt`) | 96 of 246 |
+1e+19 against -1.14887e+21 | -1e+17 against -225.207 |".

Build: the lane line is from the build with the switch at 700 (2026-11-30
10:53), before fix round 1 moved it to 600; not rerun on 600 or 0.85.0. The
1607-row grid has no w in [698, 700] (smallsilent-findings.md:198-200), so the
counts should not change.

### smallsilent-ls600-lane, smallsilent-ls600-base (6084 Hessian band), about 30 s each

Lane, smallsilent-findings.md:666-669 and :678-679 (log `ls600-lane.txt`):

    600 build: GEV xi 0      x 590..710: Hessian non-finite at 0 of 121 (first x NA); finite rows: value rel 0, gradient rel 1.7e-16, Hessian rel 3.5e-14
    600 build: GEV xi 1e-08  x 590..710: Hessian non-finite at 0 of 121 (first x NA); finite rows: value rel 1.9e-16, gradient rel 4.9e-16, Hessian rel 3.3e-14
    600 build: GEV xi -1e-08 x 590..710: Hessian non-finite at 0 of 121 (first x NA); finite rows: value rel 3.8e-16, gradient rel 5e-16, Hessian rel 4.7e-14
    600 build: FRECHET w 590..710: non-finite at 0 of 121 (first w NA); finite rows: value rel 0, gradient rel 1.9e-16, Hessian rel 5.1e-14
    W 483 points in [590, 710]: new == old 483; new == -w 483; old == -w 483; max |new - old| (w <= 709) 0.00 eps of w
    W at w <= 600: 42 points, new == old 42

(The log lines have no "600 build:" prefix.) Base, smallsilent-findings.md:658-661:
"Hessian non-finite at 13 of 121 (first x 698)" at each xi, "FRECHET w 590..710:
non-finite at 7 of 121 (first w 704)". Build: fix round 1 (switch at 600), the
lane's final code for this item; before 0.85.0.

### smallsilent-anova-lane, smallsilent-anova-base (6128), about 30 s each

Lane, smallsilent-findings.md:340-361 (log `anova-lane.txt`): 18 rows. The 7
`want refuse` rows read `ERROR: anova() needs fits of the same data: model 2's
likel...`; the 11 `want ran` rows read `ran`. The 7: `cens(c1) vs cens(c2)`,
`cens(c1) vs no cens()`, `cens(ci, ya) vs cens(ci, yb)`, `weights(w) vs none`,
`mvbf subset(keep) vs subset(keep2)`, `mvbf cens(c1) on y vs cens(c2) on y`,
`mvbf subset(keep) + cens(c1) vs + cens(c2)`. Base, smallsilent-findings.md:319-338:
only `mvbf subset(keep) vs subset(keep2)` refused (1 of 7). Build: the lane's
first build (2026-11-30 10:08); fix round 1 did not touch anova(); before 0.85.0.

### smallsilent-handboot-lane, smallsilent-handboot-base (6254), about 1.5 min each

Lane (log `ce-handboot-lane.txt`, lines 2 to 7):

    FRMTMB level 10 wald est 0.5547 1.1998 1.8450 width 3.391 3.143 3.169
    FRMTMB level 10 boot400 est 0.5547 1.1998 1.8450 width 3.334 3.195 3.157 lower -1.1303 -0.3296  0.2843 upper 2.203 2.865 3.441 (7.8s)
    FRMTMB level 3 wald est 0.7794 1.4246 2.0697 width 3.524 3.327 3.389
    FRMTMB level 3 boot400 est 0.7794 1.4246 2.0697 width 3.325 3.251 3.308 lower -0.9836 -0.2373  0.3805 upper 2.341 3.014 3.688 (8.9s)
    fit: beta 0.7131 0.6451 sd_g 0.9407 sigma 1.6394
    HAND level 10 nboot 400 ok 400 est 0.5547 1.1998 1.8450 width 3.334 3.195 3.157 ...

Record: smallsilent-findings.md:375 "| frmtmb boot 400, seed 2, lane | 3.334 3.195
3.157 | 3.325 3.251 3.308 |", and :382 "The lane boot band is 94 to 102 percent
of Wald." Base, smallsilent-findings.md:373 "| frmtmb boot 400, seed 2, base |
2.077 1.727 1.807 | 2.078 1.812 1.942 |"; the HAND and Wald lines are the same
on both arms (`ce-handboot-base.txt` lines 2, 4, 7, 8). Build: first build
(2026-11-30 10:16), before 0.85.0. The 0.85.0 lane rerun was only the ce-slope
probe, not this table.

## ordmix

### ordmix-lss-lane, ordmix-lss-base (5597), about 10 s each

ordmix-findings.md:535-538: "base, at log gap -40 and below, value -692.224 and
Hessian `NaN ... NaN`; lane, value -139.603 and Hessian finite (1.6e-18 at
-40)." Lane log line (`lss-lane.txt`):
`log gap   -40.0 | value -139.603 | gradient 1.604e-18 -0.2449 | Hessian 1.604e-18 -9.984e-19 -9.984e-19 -0.47`.
Build: first lane build (2026-11-30 10:10); the floor was not changed after.

### ordmix-nan3-base (5597), about 15 s

Base arm only (the script has no lane arm), rellib-r24; record from rellib-r23.
ordmix-findings.md:520:
`tau_raw2_3 (-31.9) set to -5                 fn 369.818554 | gradient non-finite  0 | inner Hessian finite TRUE`,
and the first line (log `nan3.txt` line 1):
`theta[2] = -50                               fn 369.819221 | gradient non-finite 13 | inner Hessian finite TRUE`.
This shows the NaN Laplace gradient at a tie on the base build; the merged
build's side is the test "the gap floor leaves the curvature finite at tied
thresholds" and the 7 NaN fits that end in the defer battery.

### ordmix-floor-base, ordmix-floor-lane, ordmix-floor-sum (5597), about 30 s, 30 s, 5 s

Review `dev/reviews/2026-11-30-ordmix.md`:194-199: "75 of 75 models identical()
across arms in the fit and in fn, gr and (without random effects) he at 10
points each (750 points)." Log line (`floor-sum.txt`):
`identical fit and fn/gr/he at 10 points: 75 of 75 models ( 750 evaluation points )`.
Build: the first lane build against rellib-r23 (review run 2026-11-30 14:26,
before fix round 1). Fix round 1 did not touch the floor; the arms here are
rellib-r25 against rellib-r24, and any line other than 75 of 75 is a change
made by another lane or by 0.85.0 against these fits.

### ordmix-wprobe-base, ordmix-wprobe-lane (5653), about 1 min each

Lane, ordmix-findings.md:406-408:

    frm w 1      | starts=0 ll/w -1292.733883 code 0 (relative convergence (4)) | default ll/w -1292.436058 code 0 swapped 1
    frm w 0.001  | starts=0 ll/w -1292.733883 code 0 (relative convergence (4)) | default ll/w -1292.436058 code 0 swapped 1
    frm w 10     | starts=0 ll/w -1292.733883 code 0 (relative convergence (4)) | default ll/w -1292.436058 code 0 swapped 1

Base, ordmix-findings.md:411: "Before (`wprobe-base.txt`), the default at
1/1000 read -1292.662400." Build: first lane build (all weights scaled). Under
the final rule (`min(mean weight, 1)`) the w 10 line runs the unscaled path,
which is 0.84.0's; on this seed it ends at the same values as weights 1
(wsweep below shows w 10 ends can move on other seeds).

### ordmix-wcc-base, ordmix-wcc-lane (5653), about 30 s each

Lane (fix round 1 build), log `fix1/wcc-lane.txt` lines 2 to 5, the same as
ordmix-findings.md:429-432:

    seed 3 w 1      | ll/w -665.874855 code 0 iters 30 | fit:  | summary:
    seed 3 w 0.002  | ll/w -665.874855 code 0 iters 30 | fit:  | summary:
    seed 8 w 1      | ll/w -668.721348 code 0 iters 75 | fit:  | summary:
    seed 8 w 0.002  | ll/w -668.721348 code 0 iters 75 | fit:  | summary:

Base, ordmix-findings.md:426:
`base  seed 3 w 0.002  | ll/w -665.876786 code 0 iters 91 | fit: Standard errors are not available for 1 of 9 parameters. tau_raw1_3: ...`
(the base log prints no "base" prefix). Build: fix round 1, before 0.85.0.

### ordmix-ulps-5653, ordmix-ulps-5582, about 1 min each

ordmix-findings.md:476-479: "holds on 20 of 20; the relative per-unit logLik
difference is at most 1.6e-14 (cum_sratio) and 2.3e-12 (cum_cum), against the
test's 1e-8." ordmix-findings.md:348-351 (5582): "holds on 20 of 20; every draw
waited, was flat (SE 4495), was said once at summary(), and a second summary()
was silent." Last line of each log: `holds on 20 of 20`. Build: first lane
build (2026-11-30 10:03); not rerun after fix round 1 or on 0.85.0.

### ordmix-diag-lane, ordmix-absent5611-lane (5611), about 20 s each

ordmix-findings.md:630-633: "Lane (`diag-lane.txt`): a third warning, "Standard
errors are not available for 8 of 15 parameters. tau_raw1_1, tau_raw1_2,
tau_raw1_3, tau_raw2_1, tau_raw2_2, bcs3_1, bcs3_2, bcs3_3: ..."". Absent case,
ordmix-findings.md:633-637: "the cauchit step function of test "strong
predictors are not a degenerate boundary" has no lost threshold in its other
component (`lost FALSE, FALSE`) and gives the degenerate warning alone"; log
`absent5611-lane.txt`: the control `== cum_cum_19: ll -389.0058 code 1; thres SE 1110, 0.222; lost TRUE, FALSE`
(line 3, with the `frmtmb_ord_unplaced` warning and the SE list) and the absent
case `== cauchit_4: ll -647.5328 code 0; thres SE 0.212, 97900; lost FALSE, FALSE`
(the degenerate warning alone).
Build: first lane build, before 0.85.0.

### ordmix-wsweep-base, ordmix-wsweep-lane, ordmix-wsweep-sum (5653), about 1.2 min each

cum_sratio, n 1000, seeds 1 to 20, weights 1, 1/1000 and 10, arms A0
(`starts = 0`) and D (default). Record, ordmix-findings.md:160-166: "at 1/1000, 0
of 20 seeds differ from weights 1 in either arm, largest logLik difference
4.9e-11). At weights 10 the fit is 0.84.0's again: 4 and 5 of 20 seeds take
another point of a flat ridge (logLik within 6.5e-8, parameters up to 4.0), as
on base."

`kt-ordmix-wsweep-sum.sh` on the lane's own TSVs gives these lines (lane:
`fix1/wsweep-lane-cum_sratio.tsv`, fix round 1 build; base:
`wsweep-base-cum_sratio.tsv`, rellib-r23), so the queue's lines should read:

    WSWEEP base cum_sratio A0 w 0.001 seeds 20 different 5 max|dll| 1.27e-07 code!=0 0
    WSWEEP base cum_sratio A0 w 10 seeds 20 different 4 max|dll| 6.46e-08 code!=0 0
    WSWEEP base cum_sratio D w 0.001 seeds 20 different 7 max|dll| 0.226 code!=0 0
    WSWEEP base cum_sratio D w 10 seeds 20 different 5 max|dll| 5.47e-08 code!=0 0
    WSWEEP lane cum_sratio A0 w 0.001 seeds 20 different 0 max|dll| 4.87e-11 code!=0 1
    WSWEEP lane cum_sratio A0 w 10 seeds 20 different 4 max|dll| 6.46e-08 code!=0 0
    WSWEEP lane cum_sratio D w 0.001 seeds 20 different 0 max|dll| 4.87e-11 code!=0 1
    WSWEEP lane cum_sratio D w 10 seeds 20 different 5 max|dll| 5.47e-08 code!=0 0

(the w 1 rows read `different 0 max|dll| 0`, with one code-1 fit in each arm
and run). The base counts add up to the record's "different 9 of 40 pairs" (A0)
and "12 of 40" (D), ordmix-findings.md:446-447. Build: fix round 1, before 0.85.0.

### ordmix-rvw-{base,lane}-{U,W}, ordmix-survey-{base,lane}, ordmix-rvsum, ordmix-rvsurvey (5653 battery)

Runtimes: part U about 1 min, part W about 3.5 min, survey about 3.5 min per
arm; summaries a few seconds. The base arm is rellib-r24 (the lane's base was
the reviewer's rellib-r23 run, `dev/reviews/ordmix-rv-out/w-base-*.rds`).

Record, final build of fix round 1, ordmix-findings.md:147-155 (logs
`rv2/w-sum.txt`, `rv2/survey-sum.txt`):

    identical (par, ll, objective, vcov, se, warnings, code): 72 of 72
    warned on base: 12 ; on lane: 12
    lane warns, base silent: 0
    base warns, lane silent: 0
    absolute logLik lane - base: lane lower by > 1e-3 on 0 ; higher by > 1e-3 on 0
    fits 40 mean weight 1353.95 | warn base 0 lane 0 | lane warns, base silent 0
    lane ll below base by >1e-4: 0 ; above by >1e-4: 0 ; d from 0 to 0

And ordmix-findings.md:158-160: "logLik identical to base on 108 of 108 fits at
each of 1, 1e3 and 1e4; at 1e-3, 20 of 108 identical, the largest difference
4.2e-9" (an awk count over `w-table.tsv`, which `ordmix-rvsum` writes to
`dev/rel086-log/kt/ordmix-out/rv/w-table.tsv`). Build: fix round 1, before
0.85.0.

### ordmix-llobj (review item 7), a few seconds

Review `dev/reviews/2026-11-30-ordmix.md`:167-170: "`opt$objective` is `(f / fs) *
fs`: on the lane it differs from `obj$fn(opt$par)` on 38 of 422 weighted fits, by
at most 1.9e-16 relative (base: 1 of 422, 1.1e-15) ... `-logLik` equals
`opt$objective` exactly on both arms." Log `llobj.txt`:

    base : fits 422 | opt$objective identical to obj$fn(par) on 421 | max rel |objective - fn(par)| 1.12e-15 | max rel |-logLik - objective| without a prior 0
    lane : fits 422 | opt$objective identical to obj$fn(par) on 384 | max rel |objective - fn(par)| 1.87e-16 | max rel |-logLik - objective| without a prior 0

Build: the FIRST lane build, which divided every weighted fit. The final rule
divides only fits with a mean positive weight below 1 (in part W, the scale
1e-3 rows), so the lane count of fits not identical should now be smaller than
38. It is not rerun anywhere in the record. The digest's "38 of 422 weighted
fits" (digest-ordmix.md:214) is this first-build number, and the release
tree quotes it in dev/test-backlog.md:4985-4986 (the LOW item "A fit's objective is
the scaled one multiplied back"); check that line against this item.

### ordmix-w2-base, ordmix-w2-lane, ordmix-w2-sum; ordmix-w3-base, ordmix-w3-lane, ordmix-w3-sum

Runtimes: w2 about 3 min per arm (468 fits), w3 about 2.5 min per arm (585
fits); summaries a few seconds. Record, short check
`dev/reviews/2026-11-30-ordmix-short.md`:31-34 (log `w2-sum.txt` lines 2 to 5):

    scale 0.001  n 117 | warn base 9 lane 9 | lane only 0 base only 0 | ll identical 4 | lane lower >1e-6 rel 0, higher 0 | max |d| 4.23e-09 | lost-SE count differs 0 | errors base 9 lane 9
    scale 0.01   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 4 | lane lower >1e-6 rel 0, higher 0 | max |d| 3.39e-06 | lost-SE count differs 0 | errors base 0 lane 0
    scale 0.99   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 117 | lane lower >1e-6 rel 0, higher 0 | max |d| 0 | lost-SE count differs 0 | errors base 0 lane 0
    scale 1.01   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 117 | lane lower >1e-6 rel 0, higher 0 | max |d| 0 | lost-SE count differs 0 | errors base 0 lane 0

Short check :50-54 (log `w3-sum.txt` lines 2 to 6):

    scale 0.98   n 117 | ... | ll identical 4 | lane lower >1e-6 rel 0, higher 0 | max |d| 1.94e-05 | lost-SE count differs 0 | errors base 0 lane 0
    scale 0.999  n 117 | ... | ll identical 7 | lane lower >1e-6 rel 0, higher 0 | max |d| 3.58e-06 | lost-SE count differs 0 | errors base 0 lane 0
    scale 1      n 117 | ... | ll identical 107 | lane lower >1e-6 rel 0, higher 0 | max |d| 7.61e-10 | lost-SE count differs 0 | errors base 0 lane 0
    scale 1.001  n 117 | ... | ll identical 117 | ... | max |d| 0 | ...
    scale 1.02   n 117 | ... | ll identical 117 | ... | max |d| 0 | ...

(every w3 line has `warn base 0 lane 0 | lane only 0 base only 0`). The 9 errors
at 1e-3 are gaussian REML "NA/NaN gradient" on both builds (filed LOW). The w3
summary runs with `w3 0.999 1.001`, the pair the short check compares
(`w3-sum.txt` line 12). Build: fix round 1 against rellib-r23, before 0.85.0.

### ordmix-defer-{lane,base}-{cum_cum,cum_sratio}-{int300,int1000,slope300,slope1000}, ordmix-defer-sum (5582)

Runtimes, per arm: cum_cum about 10.5 min (int300 2 min, int1000 3.5 min,
slope300 2 min, slope1000 3 min), cum_sratio about 25.5 min (int300 2.2 min,
int1000 7 min, slope300 4.5 min, slope1000 11.7 min); summed from the `el_fit`
and `el_sum` columns of the lane's TSVs. Both arms: about 72 min.

The four cases, ordmix-findings.md:252-255 (base) and :294-295 (lane); they are
lines of the int300 and int1000 cum_sratio item logs:

    base cum_sratio int n1000 seed 2 ll -1304.4484 code 0 def FALSE tse 0.452 512.8 fitw 1 sumw 0
    base cum_sratio int n1000 seed 20 ll -1284.5099 code 0 def FALSE tse 0.308 2520 fitw 1 sumw 0
    base cum_sratio int n300 seed 33 ll -370.9283 code 0 def FALSE tse 0.5907 4014 fitw 1 sumw 0
    base cum_sratio int n300 seed 38 ll -388.9080 code 0 def TRUE tse 0.4988 4495 fitw 0 sumw 0
    lane cum_sratio int n300 seed 33 ll -370.9283 code 0 def FALSE tse 0.5907 4014 fitw 1 sumw 0
    lane cum_sratio int n300 seed 38 ll -388.9080 code 0 def TRUE tse 0.4988 4495 fitw 0 sumw 1

Only seed 38 is hidden on the base (rellib-r23; the digest's "only 1 of 4 is
hidden on 0.84.0/0.85.0" is an inference for 0.85.0, which the rellib-r24 arm
here measures).

Summary, ordmix-findings.md:312-325 (log `defer-sum.txt`, lane block
`defer-sum-lane2.txt`):

    == arm base: 320 fits, 7 stopped with an error, 92 waited
      said at the fit: 0 ; at summary(): 0 ; HIDDEN: 1
    did not wait, threshold SE above 100: 4 ; said at the fit: 4
    FALSE ALARMS (threshold SE at most 100, 'its standard error is' quoted): 0
    waited, SE at most 100, a summary() warning of any kind: 15 ; a degenerate one: 0
    == arm lane: 240 fits, 0 stopped with an error, 90 waited
      said at the fit: 0 ; at summary(): 1 ; HIDDEN: 0
    did not wait, threshold SE above 100: 5 ; said at the fit: 5
    FALSE ALARMS (threshold SE at most 100, 'its standard error is' quoted): 0
    waited, SE at most 100, a summary() warning of any kind: 12 ; a degenerate one: 0

The lane arm here has 320 fits, not 240: the lane never ran cum_sratio's two
slope designs on its build (ordmix-findings.md:304-309). So the lane block's
fit and waited counts will be larger. What must hold: 0 errors, HIDDEN 0, FALSE
ALARMS 0, seed 38 said at summary(). Per design, from the lane's TSVs (awk over
`defer-<arm>-<family>.tsv`; waited = `deferred` TRUE):

| design | base fits / errors / waited | lane fits / errors / waited |
|---|---|---|
| cum_cum int n300 | 40 / 1 / 27 | 40 / 0 / 27 |
| cum_cum int n1000 | 40 / 0 / 39 | 40 / 0 / 39 |
| cum_cum slope n300 | 40 / 1 / 4 | 40 / 0 / 3 (fix round 1 rerun: 40 / 0 / 3) |
| cum_cum slope n1000 | 40 / 2 / 3 | 40 / 0 / 5 |
| cum_sratio int n300 | 40 / 1 / 13 | 40 / 0 / 13 |
| cum_sratio int n1000 | 40 / 0 / 3 | 40 / 0 / 3 |
| cum_sratio slope n300 | 40 / 2 / 1 | not run (fix round 1 rerun: 40 / 0 / 2) |
| cum_sratio slope n1000 | 40 / 0 / 2 | not run |

The 7 base errors are the 5597 NaN fits; on the lane they end with the
degenerate warning, ordmix-findings.md:554-560 (for example
`lane cum_cum int n300 seed 29 ll -369.8003 code 0 def FALSE tse 0.3234 NA fitw 2 sumw 0`).
The short check's slope n300 rerun on fix round 1
(`dev/reviews/2026-11-30-ordmix-short.md`:92-98): "cum_cum: 35 of 40 stop short.
0 gain a degenerate or "do not place" warning at summary()"; "cum_sratio: 37 of
40 stop short. 0 gain one at summary()".

Build: the lane's defer runs are from its FIRST build (2026-11-30 09:41 to
13:58), before fix round 1 (which added the `sdr_of()` path of item 5); only the
two slope n300 designs were rerun on fix round 1 (by the reviewer). Nothing ran
on 0.85.0.

## drawlaw

### drawlaw-hist (fix round 2 history), about 1 min

Short check 2 `dev/reviews/2026-11-30-drawlaw-short2.md`:23 (log `hist-fr2.txt`):

    history: A first == B TRUE | A after a 6000-draw call == A first TRUE (max abs diff 0) | predict Estimate A vs B max rel 0 | pool A 6000 B 4000

and `hist-fr2.txt` line 3: `pslope:43 conv 0 fire TRUE wo TRUE dir 109.9 | NA draws 0 of 4000 | max finite 799`.
Build: fix round 2, the SHIP build, before 0.85.0.

### drawlaw-route-lib, drawlaw-route-base, drawlaw-cmp3 (unfired bit-identity, 5514), about 1.5 min, 1.5 min, 5 s

cmp3, short2 :71-73: "on all four fits the draws, the summary and the stream
after are identical (max rel 0.00e+00)"; log `cmp3.txt`:

    gauss_glmm   draws identical TRUE (max rel 0.00e+00) | summary identical TRUE | stream after identical TRUE TRUE
    pois         draws identical TRUE (max rel 0.00e+00) | summary identical TRUE | stream after identical TRUE TRUE
    lognormal    draws identical TRUE (max rel 0.00e+00) | summary identical TRUE | stream after identical TRUE TRUE
    held_S0.1_13 draws identical TRUE (max rel 0.00e+00) | summary identical TRUE | stream after identical TRUE TRUE

Route lines, short2 :74-78: "Poisson GLM, 20000 rows, 1000 draws, summary
(`route-fr2.txt`): 7.33 s and 6.98 s, `gc()` max 758 and 759 MB. Base: 9.86 s
and 8.97 s at 758 and 759 MB." and "The ten routes give the same outcomes as
base. A fired fit with a seen or allowed new level still says
`frmtmb_draw_narrowed`." In `route-fr2.txt`, `new_default`, `new_noprop`,
`na_level`, `fitted_new`, `mv_new`, `sigma_re` read
`E:frmtmb_error:New levels in grouping factor ...`; `fired seen` and
`fired allowed` read `M:frmtmb_draw_narrowed`; the four `unfired` rows
`fire FALSE`. The lib arm's tag is `r25`, the base arm's `r24` (the lane's were
`fr2` and `base`). Base here is rellib-r24 (lane: rellib-r23); the cmp3 pair is
merged build against 0.85.0, so a FALSE is a change from any lane of this round
(gp edits the same file, R/predict-brms.R). Build: fix round 2, before 0.85.0.

### drawlaw-fr2 (pool prefix and ESS), about 2.5 min

Short2 :34-39 and :59-62 (log `fr2-prefix.txt`):

    mix    pool 4000 k 0.972 | prefix 4000 stratum weight sums 1 ess 26.3 | 400-draw call: unmatched 0, max source index 4000, distinct 181
    mix    after 6000-draw call: pool 6000 k 0.972 | call draws from columns > 4000: 0.5160, their weight in the 6000 prefix 0.5159 | unmatched 0
    mix    400-draw call after growth identical TRUE, max source index 4000
    slpw12 pool 4000 k 0.752 | prefix 4000 stratum weight sums 1 ess 132.1 | 400-draw call: unmatched 0, max source index 4000, distinct 305
    slpw12 after 6000-draw call: pool 6000 k 0.752 | call draws from columns > 4000: 0.3855, their weight in the 6000 prefix 0.3855 | unmatched 0
    slpw12 400-draw call after growth identical TRUE, max source index 4000
    mix    ndraws 20000: pool 20000 distinct parameter draws 3441, prefix ess 54.8 | ndraws 400 distinct 181, ess at 4000 26.3
    mix    said at 20000: from 20000 proposals with an effective sample size of 54.8
    slpw12 ndraws 20000: pool 20000 distinct parameter draws 7020, prefix ess 309.2 | ndraws 400 distinct 305, ess at 4000 132.1
    slpw12 said at 20000: from 20000 proposals with an effective sample size of 309.2

(the log puts one space after `mix`). Build: fix round 2, the SHIP build,
before 0.85.0.

### drawlaw-cost-base, drawlaw-cost-lib (6486, 5457, 5471), about 3 min and 4.5 min

Each arm in its own process, R1 R2 D1 D2. Lane, the latest per row:
R1 and R2 from fix round 1, drawlaw-findings.md:845-846:

    R1 slpw:12 (fires, reweighted)  first predict   1.45 s (4091 evals) second 0.28 s (0 evals)
    R2 poisson GLMM, 2000 levels    first predict 115.98 s (4001 evals) second 9.00 s (0 evals)

D1 and D2 from the FIRST build, drawlaw-findings.md:340 and :342 (not rerun on
fix round 1 or later):

    lane D1 gaussian y ~ 0 + f(1000) p 1001 dirs  0.63 s | stat 0.03487559308 n 2002
    lane D2 gaussian y ~ 0 + f(2000) p 2001 dirs  7.82 s | stat 0.02456681209 n 4002

Base (rellib-r24; record rellib-r23), drawlaw-findings.md:335, 337, 339, 341:

    base R1 slpw:12 (fires, reweighted)             first predict  0.70 s ( 1091 evals) second  0.43 s ( 1001 evals)
    base R2 poisson f(60) + x + (1 | g:2000) forced first predict 33.02 s ( 1001 evals) second 33.69 s ( 1001 evals)
    base D1 gaussian y ~ 0 + f(1000) p 1001 dirs  2.95 s | stat 0.03487559308 n 2002
    base D2 gaussian y ~ 0 + f(2000) p 2001 dirs 38.07 s | stat 0.02456681209 n 4002

The evaluation counts and the stat and n are load-independent and must match;
times depend on load (the lane's were single runs on a machine shared by six
lanes). Fix round 2 did not change what the first call evaluates (the pool is
4000 proposals either way), so the lane's 4091 and 4001 should hold.

### drawlaw-poolk (pool k and ESS), about 4 min

Log `poolk.txt`, n 4000 rows (lines 5, 10, 15, 20, 25):

    slpw:12   n 4000 | k 0.752 0.883 0.998 0.961 0.987 0.854 0.742 0.738 | mean 0.864 sd 0.111, > 0.7 on 8 of 8 | ess 132.1 80.7 25.7 37.4 74.4 60.4 144.3 113.8
    mix101    n 4000 | k 0.972 1.123 1.096 1.061 1.081 1.036 1.055 0.807 | mean 1.029 sd 0.100, > 0.7 on 8 of 8 | ess 26.3 9.2 9.9 25.6 20.8 18.2 27.5 29.7
    pois:5    n 4000 | k 1.286 1.025 0.942 1.038 0.880 1.181 0.927 1.098 | mean 1.047 sd 0.137, > 0.7 on 8 of 8
    gauss:20  n 4000 | k 0.898 1.077 1.101 0.919 0.918 0.961 0.997 1.068 | mean 0.992 sd 0.081, > 0.7 on 8 of 8
    cumul:12  n 4000 | k 0.694 0.755 0.591 0.824 0.663 0.863 0.922 0.889 | mean 0.775 sd 0.118, > 0.7 on 5 of 8

(ids shortened here; the log prints `== <id> fire ...` above each block).
Record, drawlaw-findings.md:793-797, for example
`slpw:12                        n 1000 k mean 0.838 sd 0.163, > 0.7 on 6 of 8 | n 4000 mean 0.864 sd 0.111, > 0.7 on 8 of 8 (min 0.738)`.
Evaluation times (log): 9.9, 4.4, 49.9, 18.9, 78.0 s. The gaussian:boundary:20
block reads `fire FALSE` (the probe forces the pool). Build: the FIRST lane
build; the record states the functions it calls are unchanged since
(drawlaw-findings.md:787-788). The SHIP build's own pool k and ESS are
drawlaw-fr2 (k 0.972 and 0.752, ESS 26.3 and 132.1, the seed-0 values above).

### drawlaw-fires-wo, drawlaw-fires-slpw12, drawlaw-csum-wo, drawlaw-csum-slpw12 (5478), about 11 min and 1.5 min

20000 draws, seed 1, arms `lane` and `norm` (the cached verdict's fire set
FALSE: the normal law). The csum items compare with the lane's brms reference
(not rerun; see the top). Per fit, drawlaw-findings.md:133-154 (spaces
condensed; the warn-only fits, first build):

    S0.1:14   lane  mae 0.3182 (brms 0.3167, ratio 1.005) | w90 5.011 / 5.083 = 0.986 | w98 7.609 / 7.345 = 1.036
    S0.1:16   lane  mae 0.3117 (brms 0.3080, ratio 1.012) | w90 4.807 / 5.007 = 0.960 | w98 7.602 / 7.251 = 1.048
    S0.1:24   lane  mae 0.3007 (brms 0.2902, ratio 1.036) | w90 4.650 / 4.669 = 0.996 | w98 7.224 / 6.792 = 1.064
    S0.2:8    lane  mae 0.2520 (brms 0.2488, ratio 1.013) | w90 5.349 / 5.651 = 0.947 | w98 7.999 / 8.263 = 0.968
    slpw:14   lane  mae 7.1376 (brms 7.1568, ratio 0.997) | w90 118.032 / 124.203 = 0.950 | w98 172.966 / 175.853 = 0.984
    slpw:15   lane  mae 7.8512 (brms 7.6331, ratio 1.029) | w90 116.065 / 131.938 = 0.880 | w98 168.520 / 188.805 = 0.893
    slpw:18   lane  mae 7.3965 (brms 6.8989, ratio 1.072) | w90 148.118 / 157.238 = 0.942 | w98 220.279 / 226.133 = 0.974
    slp10:10  lane  mae 10.3068 (brms 10.2705, ratio 1.004) | w90 165.669 / 205.219 = 0.807 | w98 247.243 / 316.032 = 0.782
    prsp:1    lane  mae 0.6989 (brms 0.7290, ratio 0.959)
    prsp:10   lane  mae 0.6228 (brms 0.5261, ratio 1.184)

The `norm` lines are drawlaw-findings.md:134 to 154 (every second line), for
example `S0.1:14   norm  mae 0.3176 (brms 0.3167, ratio 1.003) | w90 5.199 / 5.083 = 1.023 | w98 10.688 / 7.345 = 1.455`.
The csum-wo summary lines, drawlaw-findings.md:156-159: "Over the 8 warn-only
fits with a new level (slpw:12 left out ...; log `fires-lane-wo.txt`), mean |log
ratio to brms| at 90% goes 0.085 (normal law) to 0.071 and at 98% 0.286 to
0.072." So:

    arm lane  fits 8 | mean |log ratio to brms| w90 0.071 w98 0.072
    arm norm  fits 8 | mean |log ratio to brms| w90 0.085 w98 0.286

slpw:12 (mixed fire, reweighted), latest from fix round 1 (`fr1-fires.txt`,
drawlaw-findings.md:838-840):

    lane  mae 7.4576 | frmtmb_draw_held,frmtmb_draw_paretok=0.752 | new cov90 0.835 w90   113.521 cov98 0.954 w98   163.404 | fire TRUE warn_only FALSE dir 202.7 (theta_3) say sigma_(Intercept) | maps - | 47 s
    norm  mae 7.2759 |  | new cov90 1.000 w90 19471.463 cov98 1.000 w98 3714752.798 | fire FALSE warn_only FALSE dir 202.7 (theta_3) say sigma_(Intercept) | maps - | 43 s

so csum-slpw12 reads w90 113.521 / 119.255 = 0.952 and w98 163.404 / 169.064 =
0.967 ("0.952 and 0.967 of brms's", drawlaw-findings.md:839-840).

Builds: the warn-only fits are from the FIRST build (`fires-lane.txt`); both fix
rounds left the direction law as it was, and fix round 1 reproduced S0.1:14
exactly (`fr1-fires.txt`). slpw:12 is from fix round 1. No fires run is on
record on the fix round 2 (SHIP) build or on 0.85.0. The `said` field of the
warn-only rows now reads `frmtmb_draw_narrowed` (`fires-lane.txt` shows the
first build's `frmtmb_draw_held`). A 20000-draw call reads the whole 20000 pool
in fix rounds 1 and 2 alike, so slpw:12 should repeat fix round 1's values
(inference in digest-drawlaw.md:121-123, not measured).

## gp

### gp-exact-lane-probe, gp-exact-lane-fresh, gp-exact-base-probe, gp-exact-base-fresh (4991), about 1 min each

Lane, gp-findings.md:157-158 (logs `exact-lane3-probe.txt`,
`exact-lane3-fresh.txt`), rep 3 seed 2:

    probe | se theta 0.114,  NaN | lost [theta_2=boundary] | kind [theta_2=limit] | fit warn [] msg [frmtmb_gp_white] | summary warn [] msg []
    fresh | se theta 0.114,  NaN | lost [theta_2=boundary] | kind [theta_2=limit] | fit warn [] msg [frmtmb_gp_white] | summary warn [] msg []

gp-findings.md:160-162: "rep 3 seed 4: the same verdict as before, plus the
message. The six other fits (length scale 2.1 to 10.1 times the smallest gap, or
rep 1 seed 1 with sdgp at 0.0066) are unchanged in both states, no message".
Base (rellib-r24; record
rellib-r23), gp-findings.md:96-97:

    probe | ls/mingap 0.182 | f(ls t)-f0 t=-2 -6.09e-09 t=-12 -6.09e-09 t=2 1.54 | se theta 0.114,  NaN | lost [theta_2=concave] | kind [=] | fit warn [] msg []
    fresh | ls/mingap 0.182 | ... | se theta   0.114,437.704 | lost [=] | kind [=] | fit warn [] msg []

Build: the lane's 0.84.0 build of 2026-11-30 10:06, before the review and its
fix rounds (short FIX, short3 FIX, fix3), which changed gp_stop_doubted() that
gp_exact_white_message() reads. Not rerun as a table on 0.85.0
(test-gp-exact-white.R passed, 17, on 0.85.0).

### gp-ex1-lane-q1 to gp-ex1-lane-q4 (4991, one fit per process), about 15 s each

gp-findings.md:362, each of the four:

    EX1 lane q1 rep 3 seed 2 | ll -99.756204746 ls 0.00234933 sd 1.11624 | se 0.114,  NaN | tier 3 | lost [theta_2=boundary] | kind [theta_2=limit] | fit w [] m [frmtmb_gp_white] | summary w []

(with q2, q3, q4 in place of q1). The script prints no lib line. Build: 0.84.0
lane build of 2026-11-30 10:29, before the fix rounds.

### gp-reml-lane-gauss, gp-reml-lane-pois, gp-reml-base-gauss, gp-reml-base-pois (6403), about 2 min each

Lane gaussian, gp-findings.md:257-259 (log `reml-lane-gauss.txt`):

    PRED ml      own   sd 0.246 0.671 2.277 3.794 3.913 0.260 0.238
    PRED reml    own   sd 0.239 0.650 2.268 4.713 5.114 0.252 0.235
    PRED profile own   sd 0.246 0.659 2.207 3.880 3.913 0.262 0.238

Base gaussian, gp-findings.md:237-239:

    PRED ml      own   sd 0.246 0.671 2.277 3.794 3.913 0.260 0.238
    PRED reml    own   sd 1.668 1.826 2.572 4.516 5.114 1.720 1.665
    PRED profile own   sd 1.360 1.452 2.244 3.587 3.913 1.359 1.352

Poisson, gp-findings.md:369-373 (the log lines have no arm prefix):

    base PRED ml      own sd 1.625 2.845 4.942 4.994 7.253 3.610 1.533
    base PRED reml    own sd 2.005 3.115 8.167 10.724 31.936 4.759 1.806
    base PRED profile own sd 1.664 2.905 5.148 5.215 8.193 4.075 1.573
    lane PRED reml    own sd 1.665 3.150 7.274 9.285 31.888 3.961 1.559
    lane PRED profile own sd 1.633 2.815 4.095 5.155 7.619 3.643 1.559

brms 2.23.0 (gaussian, x 5.5, 10.5, 12, 15, 60): 0.242, 0.633, 2.188, 3.373,
3.612 (gp-findings.md:234). Build: 0.84.0 lane build of 2026-11-30 10:11 to
10:12, before the fix rounds; not rerun on 0.85.0. The draws pass through
predict_b_drawer(), whose parameter draws drawlaw's reweighting can change on a
fired fit; these fits do not fire (no `frmtmb_draw_*` message is expected).

### gp-gscost-1to5, gp-gscost-6to10, gp-gscost-sum (6390 grid), about 5 min each

The 0.85.0 run (the lane's final build), log `dev/gp-out/r85cost-driver.txt`
line 3 and the summary of `r85-gscost-all.txt` (digest-gp.md:111-121):

    MOVE step 160 7 | lane 149.839040 c0 [] | base 125.905566 c0 [] | d +23.933474
    MOVE step 40 1 | lane 35.861222 c0 [] | base 34.412387 c0 [] | d +1.448835
    MOVE step 40 10 | lane -8.755699 c0 [] | base -16.168306 c0 [] | d +7.412607
    MOVE step 40 2 | lane 15.261805 c0 [] | base 6.821082 c0 [] | d +8.440723
    MOVE step 80 10 | lane 8.774175 c0 [] | base 7.031982 c0 [] | d +1.742193
    MOVE step 80 5 | lane 26.257634 c0 [] | base 16.319892 c0 [] | d +9.937742
    MOVE two 40 6 | lane 0.058096 c0 [] | base -11.564770 c0 [] | d +11.622866
    SUM rows 150 | up 7 down 0 | warn/code changes 0 | wall lane 418.7 base 170.4 ratio 2.457
    SUMN n 160 wall lane 343.1 base 134.1 ratio 2.560
    SUMN n 40 wall lane 17.0 base 8.3 ratio 2.061
    SUMN n 80 wall lane 58.6 base 28.1 ratio 2.082

Record, gp-findings.md:942-943: "On 0.85.0: `SUM rows 150 | up 7 down 0 |
warn/code changes 0`, the same 7 rows moved to the same values"; the MOVE lines
are gp-findings.md:436-442 (an earlier build, same values). The 7 MOVE rows and
`up 7 down 0 | warn/code changes 0` must hold. The wall ratios are the cost NEWS
states ("2.1 to 2.6", NEWS.md:20-22 of the lane tree): the lane's were two
processes at once on a shared machine; here one process runs, so the ratios can
move. "base" is the profile start mocked off in the same process (no base
library). The joined file is `dev/rel086-log/kt/gp-out/r86-gscost-all.txt`.

### gp-scope-sz, gp-scope-gamma, gp-scope-sum (scope counts), about 10 min and 4 min

The 0.85.0 run, log `r85cost-driver.txt` line 4:

    SCOPESUM gamma rows 40 gate 40 | lane short 0 silent 0 (worst -0.00) | off short 3 silent 3 | lane below off 0 | errors 0 | wall lane 67.4 off 17.7
    SCOPESUM sz rows 40 gate 40 | lane short 6 silent 0 (worst -0.00) | off short 7 silent 1 | lane below off 0 | errors 0 | wall lane 153.8 off 67.3

Record, gp-findings.md:954-958: "`sigma ~ s(z)`, "lane short 6 silent 0": the same
six rows as on the 0.84.0 lane build (wig 40 1, wig 80 2, step 40 2, step 40 3,
mix 40 4, two 80 4), at the same log-likelihoods on both arms, each with
`frmtmb_conv_code` and `frmtmb_conv_gradient`". Per n (short3
`dev/reviews/2026-12-01-gp-short3.md`:71-75): sz n 40 33.7 / 15.9 = 2.116, n 80
120.1 / 51.4 = 2.335; gamma n 40 12.0 / 3.9 = 3.059, n 80 55.4 / 13.7 = 4.029.
Build: the lane's 0.85.0 build (final).

### gp-exact-jit (4991 roundings), about 4 min

gp-findings.md:383 (log `exact-lane-jit.txt`):

    42 of 42  lost [theta_2=boundary]   kind [theta_2=limit]   fit warn [] msg [frmtmb_gp_white]   summary warn [] msg []

This is the record's count over the 42 fit lines of the log (rep 3, seeds 2 and
4, k 0 to 20), not a line the script prints. Build: 0.84.0 lane build of
2026-11-30 10:44, before the fix rounds.

## Not set up, and why

- drawlaw OpenBLAS, ordmix OpenBLAS, smallsilent OpenBLAS, gp OpenBLAS: not key
  tables, and each needs an OpenBLAS R build (`dev/ciharden-openblas.sh`).
- drawlaw brms reference (`dev/drawlaw-brms.R`): reused, not rerun (see the top).
- smallsilent coverage (`dev/smallsilent-ce-cover.R`, about 16 min per arm) and
  perturbation (`-ce-perturb.R`, `-ce-perturb-mm.R`): not asked; not key tables
  of the band ratios.
- gp 15-start reference (`dev/gp-gsgrid.R base 1:10 1`): a rellib-r23 reference
  the 0.85.0 driver did not print; its GSCREF line was a 0.84.0 lane-build read.
- ordmix review probes `dev/reviews/ordmix-rv-defer.R` and `-defer2.R` (the
  covariance readers that say the threshold): not asked. They read seed 38 and
  seed 2 on the lane only; the defer battery covers the counts.
