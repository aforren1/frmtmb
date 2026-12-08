# Cost queue 2: what each item measures and how to read it

This page is reference for `dev/rel088-kt/cost2/run-cost2.sh`. For each
cost or time figure of lanes aldglobal2, slopes2, gpjoint and gpdraw in
the "# frmtmb 0.88.0" section of NEWS.md and in the roxygen help, it
gives:

- the exact text and its locations,
- the items that remeasure it,
- the output lines and fields that hold the new numbers,
- how to form the stated range or ratio,
- the lane's own numbers and logs.

Run the queue from any directory. It changes to
`C:/Users/adf44/source/r/frmtmb-wt-rel088`. It runs one R process at a
time.

## Builds and arms

| Arm name in the item | Library | frmtmb |
|---|---|---|
| `lane`, `lib` | `rellib-r28`, then the user library | 0.88.0 |
| `base` | `rellib-r27`, then the user library | 0.87.1 |
| gpjoint `off` | `rellib-r28`, with 0.87.1's `gp_marginal_cov()`, `gp_marginal_joint()` and `gp_marginal_joint_max()` injected into the namespace | 0.88.0 with 0.87.1's start |

The user library is `C:/Users/adf44/AppData/Local/R/win-library/4.6`.
Each output starts with a `lib:`, `arm` or `ARM` line. Make sure that it
names the correct library before you read the numbers.

## Changes from the lane scripts

Each copy is the lane's script with only these changes:

| Copy | Lane source | Change |
|---|---|---|
| `aldglobal2-aldglobal2-common.R` | `frmtmb-wt-aldglobal2/dev/aldglobal2-common.R` | `lane_lib` is `rellib-r28`; the lane arm is `c(rellib-r28, user)`, not `c(wt-aldglobal2-lib, rellib-r27, user)`. This file is the same as `dev/rel088-kt/aldglobal2-aldglobal2-common.R`. |
| `aldglobal2-aldglobal2-cost.R`, `-multistart.R`, `-elfquad.R` | `dev/aldglobal2-<name>.R` | Sources the common copy above. |
| `aldglobal2-aldglobal2-elfcount3.R` | `dev/aldglobal2-elfcount3.R` | Reads its setup lines from `aldglobal2-aldglobal2-elfquad.R` (above), not from `dev/aldglobal2-elfquad.R`. |
| `aldglobal2-aldglobal2-rv-boot.R`, `-rv-route.R` | `dev/reviews/aldglobal2-rv-<name>.R` | `setwd()` to the rel088 tree, not the lane tree; sources the common copy. Neither script reads or writes another file. |
| `slopes2-slopes2-cost.R`, `-rv-cost.R` | `dev/slopes2-cost.R`, `dev/reviews/slopes2-rv-cost.R` | `.libPaths()`: the lib arm is `c(rellib-r28, user)`, not `c(wt-slopes2-lib, rellib-r27, user)`. |
| `slopes2-slopes2-memo.R` | `dev/slopes2-memo.R` | The same `.libPaths()` change; `saveRDS()` writes `cost2/out/slopes2-memo-<arm>.rds`, not `dev/slopes2-log/`. |
| `gpjoint-gpjoint-fgrid.R`, `-sum.R` | `dev/gpjoint-fgrid.R`, `dev/gpjoint-sum.R` | The same as the copies in `dev/rel088-kt/`: `.libPaths(c(rellib-r28, user))`; `gp-start-base.R` and `grid-base-*.log` are read by absolute path from the lane tree. `sum.R` is not changed. |
| `gpdraw-gpdraw-rv-time.R` | `dev/reviews/gpdraw-rv-time.R` | The same as `dev/rel088-kt/gpdraw-gpdraw-rv-time.R`: the lane arm is `c(rellib-r28, user)`. |
| `gpdraw-gpdraw-rv-chol.R` | `dev/reviews/gpdraw-rv-chol.R` | Not changed. It loads no package. |

The merged tree's `dev/` and `dev/reviews/` copies of these lane scripts
are byte-identical to the lane trees' copies. `cmp` showed this for each
script above, and also for `dev/gpjoint-data.R`, which the fgrid copy
sources from the rel088 tree.

Read-only inputs in the lane tree (gitignored there), all in
`C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/gpjoint-out/`:
`gp-start-base.R`, `rows-a.txt`, `rows-ctrl.txt`, `grid-base-rv.log`,
`grid-base-lane.log`, `grid-base-n160.log`, `grid-base-ctrl.log`. The
fgrid copy also reads the glob `grid-base-*.log`, as the lane did. That
glob includes `grid-base-driver.log`.

## Figure A1: the quantile model's search (aldglobal2)

Text:

- NEWS.md lines 84 to 85: "It takes 1.4 to 2.0 s of CPU time at 200
  rows, 5.3 to 6.4 s at 1000 and 35 to 43 s at 5000. Before, a fit took
  0.05 s."
- R/families.R lines 9922 to 9923, in man/frmtmb-families.Rd lines 584
  to 585: "took 1.4 to 2.0 s of CPU time (5.3 to 6.4 s at 1000 rows and
  35 to 43 s at 5000)". The help does not give the 0.05 s.

Items:

| Item | Command | Design |
|---|---|---|
| `aldglobal2-cost-E200-lane` | `cost.R lane E 200 1:5 3` | Design E, `bf(y ~ x, quantile ~ z)`, seeds 5001 to 5005, minimum of 3 fits after a warm-up |
| `aldglobal2-cost-E1000-lane` | `cost.R lane E 1000 1:3 1` | seeds 5001 to 5003, 1 fit each |
| `aldglobal2-cost-E5000-lane` | `cost.R lane E 5000 1:2 1` | seeds 5001 and 5002, 1 fit each |
| `aldglobal2-ms-E-base` | `multistart.R base E 1:40` | 0.87.1; the lane's source of "0.05 s" |
| `aldglobal2-cost-E200-base` | `cost.R base E 200 1:5 3` | A cross-check. The lane did not run it (see below). |

Fields:

- Lane rows: `E n <n> seed <s>: elapsed min <e> cpu min <c> evals <k>
  global TRUE ...`. The figure is the `cpu min` field (user plus system
  time of the R process). Check that `global` is TRUE on every row.
- Old arm: the last line of `aldglobal2-ms-E-base`, `SUMMARY E n 200: ...
  | elapsed median <m> max <x> | cpu median <m2> max <x2>`. The lane's
  "0.05 s" is the elapsed median.

How to form the figure:

- At each size, the range is the minimum to the maximum of `cpu min`
  over the seeds, to 2 significant figures. This gives 5 seeds at 200, 3
  at 1000 and 2 at 5000.
- "Before" is the elapsed median of the base SUMMARY line, to 1
  significant figure.
- In `aldglobal2-cost-E200-base`, the minimum and the maximum of `cpu
  min` give the same quantity as the new figure, on the same script and
  seeds. If they disagree with the multi-start median, the sentence
  compares two different quantities: CPU minimum after warm-up for the
  new build, and elapsed median of single fits for the old build.

Lane's numbers. The lane ran these with two processes at a time on a
loaded machine.

- `frmtmb-wt-aldglobal2/dev/aldglobal2-out/cost5-lane-E200.txt`: cpu
  min 1.49, 1.65, 1.50, 1.95, 1.44 (1.44 to 1.95).
- `cost5-lane-E1000.txt`: cpu min 5.31, 5.48, 6.37.
- `cost5-lane-E5000.txt`: cpu min 35.31, 43.26.
- Elapsed was 2.36 to 3.61, 8.11 to 11.95 and 67.24 to 79.58. These
  elapsed times are much larger than CPU because of the load.
- `ms1-base-E.txt`: `elapsed median 0.05 max 0.61 | cpu median 0.04 max
  0.61`.
- The findings section "Other fixrun numbers" says: "200 rows 1.44 to
  1.95 s / 2.36 to 3.61 s ...; 1000 rows 5.31 to 6.37 s ...; 5000 rows
  35.3 and 43.3 s".

Estimated runtimes:

| Item | Estimate |
|---|---|
| `aldglobal2-cost-E200-lane` | 0.7 min |
| `aldglobal2-cost-E1000-lane` | 0.5 min |
| `aldglobal2-cost-E5000-lane` | 1.5 min |
| `aldglobal2-ms-E-base` | 1 min (the lane's run took under 1 min) |
| `aldglobal2-cost-E200-base` | 0.3 min |

## Figure A2: frm_bootstrap() and the search (aldglobal2)

Text:

- NEWS.md lines 96 to 98: "`frm_bootstrap()` pays the search in every
  replicate: 1.6 to 1.7 s per replicate at 200 rows and 5.3 s at 1000,
  against 0.03 to 0.08 s."
- R/bootstrap.R lines 67 to 70, in man/frm_bootstrap.Rd lines 93 to 95
  (section "Time"): "for `quantile ~ z`, 20 replicates of 200 rows took
  31.6 to 33.9 s where a refit without the search took 0.5 s (none of
  those replicates proved), and 5 replicates of 1000 rows 26.5 s against
  0.4 s."

Items. The order is the lane's (dev/aldglobal2-fixrun.sh step 3):

| Item | Command |
|---|---|
| `aldglobal2-boot-base-200-r1` | `rv-boot.R base 200 20 1` |
| `aldglobal2-boot-lane-200-r1` | `rv-boot.R lane 200 20 1` |
| `aldglobal2-boot-base-200-r2` | `rv-boot.R base 200 20 1` |
| `aldglobal2-boot-lane-200-r2` | `rv-boot.R lane 200 20 1` |
| `aldglobal2-boot-base-1000` | `rv-boot.R base 1000 5 1` |
| `aldglobal2-boot-lane-1000` | `rv-boot.R lane 1000 5 1` |

The design is E at seed 5001, with `nsim` replicates at
`frm_bootstrap(seed = 1)`.

Fields:

- `BOOT <arm> n <n> nsim <k> seed 1 | fit <f> s | bootstrap elapsed <E>
  s cpu <C> s | per replicate <P> s`. `P` is `E / nsim`, printed to 2
  decimals.
- The next line, `replicates global <g> of <k> | code 0 <c>`, should
  read all replicates global on the lane and 0 on base.

How to form the figure:

- NEWS, at 200 rows: the minimum to the maximum of `per replicate` over
  r1 and r2 of the lane arm. At 1000 rows: the lane's single value.
- NEWS, "against": the minimum to the maximum of `per replicate` over
  the three base items.
- Help: `bootstrap elapsed` of the two lane 200 items (range), base 200
  (0.5 s), lane 1000 (26.5 s) and base 1000 (0.4 s).

Lane's numbers (`frmtmb-wt-aldglobal2/dev/aldglobal2-out/`):

| Log | Per replicate | Bootstrap elapsed |
|---|---|---|
| `boot-lane-200-r1.txt` | 1.69 | 33.9 |
| `boot-lane-200-r2.txt` | 1.58 | 31.6 |
| `boot-lane-1000.txt` | 5.29 | 26.5 |
| `boot-base-200-r1.txt` | 0.03 | 0.5 |
| `boot-base-200-r2.txt` | 0.02 | 0.5 |
| `boot-base-1000.txt` | 0.08 | 0.4 |

Note: one base log reads 0.02, so the lane's own base range is 0.02 to
0.08, not "0.03 to 0.08".

Estimated runtimes: about 0.7 min for each lane item and 0.3 min for
each base item, so about 3 min in total.

## Figure A3: the default quadrature route of quantile_elf() (aldglobal2)

Text:

- NEWS.md lines 127 to 129: "A fit takes 0.3 to 1.1 s at 80 to 100
  rows, against 0.1 to 0.9 s; at 120 rows a nested `(1 | g / k)` took
  4.0 s against 0.2 s and a `cens()` model 24.2 s against 7.6 s."
- R/families-quantile.R lines 165 to 169, in man/quantile_elf.Rd lines
  198 to 202: "A fit took 0.3 to 1.1 s at 80 to 100 rows, against 0.1
  to 0.9 s with the Laplace approximation and the check. Other default
  fits with a group-level term are slower too: on 120 rows a nested
  `(1 | g / k)` took 4.0 s against 0.2 s on the Laplace approximation,
  and a `cens()` model 24.2 s against 7.6 s."

The comparison arm is 0.87.1 (rellib-r27), which fits these models by
the Laplace approximation and its check by default. It is not the same
build with `quadrature = FALSE`. The lane measured it this way, and the
queue keeps it.

### Rows of 80 to 100

Items:

| Item | Command |
|---|---|
| `aldglobal2-elfcount3-base` | `elfcount3.R base "c(0.1, 0.25, 0.5, 1)" auto` |
| `aldglobal2-elfcount3-lane` | `elfcount3.R lane "c(0.1, 0.25, 0.5, 1)" auto` |

The design is `y ~ x + (1 | g)`, `quantile_elf(smoothing = h)`, with
designs g4, g10, g2 and al4 at quantile 0.5 and g4 at 0.9, and seeds
20261114 to 20261123. This gives 50 fits for each smoothing, 200 in
total. The default `quadrature` is used.

Fields:

- The four lines `SUMMARY h <h>: n 50 | quadrature <q> | ... | median
  time <m> max <x>`. On the lane, `quadrature` should be 50 on each
  line. On base, it should be 0.
- Each fit line ends in `time <t>`. `t` is the elapsed time of the
  frm() call only.

How to form the figure:

- The lower bound is the smallest of the four `median time` values,
  rounded to 0.1.
- The upper bound is the largest of the four `max` values, rounded to
  0.1.
- This rule gives the lane's stated numbers. The minimum over single
  fits does not: the lane's minimum was 0.20, the base minimum 0.06.

Lane's numbers (`frmtmb-wt-aldglobal2/dev/aldglobal2-out/`):

- `elfcount3-lane.txt`: medians 0.47, 0.31, 0.29, 0.28; max 1.12, 0.54,
  0.44, 0.36. This gives 0.3 to 1.1.
- `elfcount3-base.txt`: medians 0.24, 0.14, 0.12, 0.11; max 0.89, 0.31,
  0.20, 0.16. This gives 0.1 to 0.9.

### Rows of 120

Items:

| Item | Command |
|---|---|
| `aldglobal2-route-base` | `rv-route.R base` |
| `aldglobal2-route-lane` | `rv-route.R lane` |

The script fits 21 models on 120 rows (seed 20261207). Each model gets
a default fit and a `quadrature = TRUE` fit.

Fields:

- `ROUTE nested | default: quad <TRUE|FALSE> | ll <ll> | code <c> | <t>
  s | ...`. `t` is printed to 0.1 s.
- `ROUTE cens | default: ...`.
- On the lane, `quad` should be TRUE. On base, it should be FALSE.
- `ROUTE nested_colon` is the same model written as `(1 | g) + (1 |
  g:k)`. The text does not use it.

How to form the figure: lane `nested` default time "against" base
`nested` default time; lane `cens` default time "against" base `cens`
default time.

Lane's numbers (`route-lane.txt`, `route-base.txt`): nested 4.0 against
0.2; cens 24.2 against 7.6. In the same logs, `quadrature = TRUE` took
22.1 (lane) and 25.6 (base) on cens.

Estimated runtimes:

| Item | Estimate |
|---|---|
| `aldglobal2-elfcount3-base` | 6 min |
| `aldglobal2-elfcount3-lane` | 8 min |
| `aldglobal2-route-base` | 1 min |
| `aldglobal2-route-lane` | 1.5 min |

The lane ran both elfcount3 arms side by side in under 8 min. The 200
fits are 33 s (base) and 74 s (lane) of the total. The two profiles and
the exact marginal of each fit take the rest.

## Figure S1: the first reader of the joint covariance (slopes2)

Text:

- NEWS.md lines 290 to 293: "The first reader of the joint covariance
  (`fitted()`, `emmeans()`) takes 4.0 s at 6006 joint parameters, not
  44.6 s. It takes 3.0 s at 3510, not 25.9 s; a saved fit after
  `fitted()` is 4.8 MB there, not 331 MB."
- R/joint-sparse.R lines 77 to 78. This is an `@noRd` roxygen block of
  `jcs_center_wanted()`, so it has no man page: "(joint_reader_check())
  took a second dense inverse, 44.6 s of the first read at 6006 joint
  parameters against 4.0 s here."

Items:

| Item | Command | Design |
|---|---|---|
| `slopes2-cost-base` | `cost.R base` | 3000 groups x 4 rows, `y ~ x + (1 + x \| g)`, x = 2000 + z, seed 1; 6006 joint parameters |
| `slopes2-cost-lib` | `cost.R lib` | the same |
| `slopes2-rvcost-base` | `rv-cost.R base 4000` | 1752 groups x 4 rows, the same model, `options(frmtmb.joint_root_max = 4000)` (the default limit); 3510 joint parameters |
| `slopes2-rvcost-lib` | `rv-cost.R lib 4000` | the same |

The lane ran each pair at the same time. Here, each arm runs alone.

Fields:

- In `slopes2-cost-*`: `first get_joint_cov(): <t> s, max used <M> MB
  (<M0> MB before); sparse <TRUE|FALSE>; probe ran <TRUE|FALSE>`. The
  lib arm should read `sparse TRUE; probe ran FALSE`. The base arm
  should read `sparse FALSE; probe ran TRUE`.
- In `slopes2-rvcost-*`: the line `joint parameters 3510`, the same
  `first get_joint_cov():` line, and `first fitted(): <t3> s ; RDS after
  fitted() <K> KB`.
- In both scripts: `fitted() SE vs twin` should stay near 1e-8 or
  smaller on both arms.

How to form the figure:

- 6006: lib `first get_joint_cov()` time, "not" base time, to 2
  significant figures.
- 3510: the same from the rvcost items.
- Size: `RDS after fitted()` divided by 1000, in MB. The script's KB are
  file.size / 1024. The lane's 4827 and 331031 became "4.8 MB" and "331
  MB" by division by 1000.

Lane's numbers:

- `frmtmb-wt-slopes2/dev/slopes2-log/cost-lib.log`: 4.00 s, 1890 MB.
- `cost-base.log`: 44.61 s, 1914 MB.
- `rvcost-lib-f1.log`: 3.02 s, 855 MB, RDS after fitted() 4827 KB.
- `rvcost-base-f1.log`: 25.92 s, 945 MB, 331031 KB.
- Twin errors: 4.11e-9 and 1.56e-8 (cost); 5.76e-9 on both arms
  (rvcost).

Estimated runtimes:

| Item | Estimate |
|---|---|
| `slopes2-cost-base` | 1.5 min |
| `slopes2-cost-lib` | 0.7 min |
| `slopes2-rvcost-base` | 1 min |
| `slopes2-rvcost-lib` | 0.4 min |

## Figure S2: the memo of the whole joint covariance after vcov() (slopes2)

Text:

- NEWS.md lines 326 to 328: "At 3508 joint parameters the saved fit
  after `vcov()` was 186 MB and is now 50 MB (the factor itself). The
  first `vcov()` takes 12.6 s, not 19.5 s."
- R/se-reparam.R lines 611 to 613. This is an `@noRd` block of
  `joint_cov_inverse()`, so it has no man page: "a whitened REML fit
  with 3508 joint parameters saved to 186 MB after vcov(), against 50 MB
  held as its factor, and its first vcov() took 19.5 s against 12.6 s".
- The memo item's 1134 KB and 656 KB (at 208 joint parameters) are not
  in NEWS.md or in any roxygen block. They are only in the lane's
  findings and commit message. The item measures them anyway.

Items:

| Item | Command |
|---|---|
| `slopes2-memo-base` | `memo.R base` |
| `slopes2-memo-lib` | `memo.R lib` |

The design is gaussian REML of `y ~ x1 + ... + x5 + (1 | g)`, a raw
degree-5 polynomial in x on [1, 2], at 200 groups (208 joint
parameters) and 3500 groups (3508), seed 1. The script also writes
`cost2/out/slopes2-memo-<arm>.rds`.

Fields:

- `groups 3500, joint parameters 3508: RDS <s0> KB fresh, <s1> after
  vcov(), ...`.
- The next line, `time vcov() <t1>, ...`.
- The `groups 200` lines give the 208-parameter sizes.
- The `cache` list on base should contain `Vinverse`. On lib, it should
  not.

How to form the figure:

- Size: `<s1>` / 1000, rounded to MB (the lane's 186046 gave 186, and
  49551 gave 50).
- Time: lib `time vcov()` "not" base `time vcov()`, to 0.1 s.

Lane's numbers (`frmtmb-wt-slopes2/dev/slopes2-log/`):

- `memo-base.log`: 3508 RDS 3131 fresh, 186046 after vcov(); vcov()
  19.47 s; 208: 463 / 1134.
- `memo-lib.log`: 3131 / 49551; vcov() 12.58 s; 208: 463 / 656.

Estimated runtimes: 1 min for base, 0.8 min for lib.

## Figure J1: the profile start's two starts (gpjoint)

Text:

- NEWS.md lines 436 to 437: "The two starts take 1.6 to 2.1 times as
  long as the working start alone."
- No roxygen block or man page states this ratio. R/gp-start.R line 827
  has a different ratio (1.27, 1.37, 1.87, the joint sweep's steps) in
  a plain comment. It is not queued.

Design: the lane's grid. Each row is fitted twice in one process, and
the order alternates row by row:

- `off`: 0.87.1's three marginal start functions injected into the
  0.88.0 namespace. This is the working start alone.
- `lane`: the 0.88.0 build. This is the marginal's start, then the
  working start's whole branch beside an approximate field.

The figure is two classes:

- `rv:bymix` (40 rows, all in `rows-a.txt`).
- `rv:hsmix` (40 rows, in `rows-ctrl.txt`).

`rows-b.txt` has neither class, so it is not queued.

Items:

| Item | Command |
|---|---|
| `gpjoint-fgrid-a` | `fgrid.R .../rows-a.txt` (330 rows) |
| `gpjoint-fgrid-ctrl` | `fgrid.R .../rows-ctrl.txt` (80 rows) |
| `gpjoint-sum-a` | `sum.R off,lane grid-base-rv.log grid-base-lane.log grid-base-n160.log out/gpjoint-fgrid-a.txt` |
| `gpjoint-sum-ctrl` | `sum.R off,lane grid-base-ctrl.log out/gpjoint-fgrid-ctrl.txt` |

Fields:

- In `gpjoint-sum-a`: `SUM rv:bymix lane rows 40 | ... | wall <w> ratio
  <r>`.
- In `gpjoint-sum-ctrl`: `SUM rv:hsmix lane rows 40 | ... | ratio <r>`.
- `ratio` is the sum of the lane arm's elapsed time over the 40 rows,
  divided by the off arm's sum.
- Each `TRY` line in the fgrid outputs gives the two arms' times per
  row.
- `sum.R` skips rows that do not have both arms. Thus sum-a, which has
  no fgrid-b output, still gives complete per-class lines for every
  class in rows-a. Its `SUM ALL` line covers only those 330 rows, so do
  not compare it with the lane's 660-row `SUM ALL`.

How to form the figure: the smaller to the larger of the two `ratio`
values, to 1 decimal.

Lane's numbers:

- `frmtmb-wt-gpjoint/dev/gpjoint-out/fgrid-sum-f6.txt`: bymix wall 50.4
  (off) and 106.9 (lane), ratio 2.122.
- `fgrid-ctrl.log`: hsmix ratio 1.594 (quoted in the findings, "Fix
  round 1" results).
- The lane ran rows-a, rows-ctrl and rows-b in sequence in one driver,
  `dev/gpjoint-final6.sh`.

The merged build already gave these in the first queue
(`dev/rel088-kt/out/gpjoint-sum.txt` and `gpjoint-sum-ctrl.txt`, run
2026-12-07): bymix ratio 2.182 (wall 37.2 and 81.1), hsmix 1.592. This
gives "1.6 to 2.2", not the stated "1.6 to 2.1". This queue measures it
a second time.

Estimated runtimes:

| Item | Estimate |
|---|---|
| `gpjoint-fgrid-a` | 12 min (721 s in the first queue) |
| `gpjoint-fgrid-ctrl` | 1.5 min (83 s) |
| `gpjoint-sum-a` | under 0.1 min |
| `gpjoint-sum-ctrl` | under 0.1 min |

## Figure D1: a draw beside (1 | g) at 500 positions (gpdraw)

Text:

- NEWS.md lines 486 to 487: "Beside `(1 | g)` at 500 positions, about
  0.53 to 1.37 s, as in 0.87.1 under maximum likelihood."
- R/predict-brms.R lines 294 to 295, in man/predict.frmtmb_fit.Rd lines
  373 to 374: "beside `(1 | g)` at 500 positions a draw took 0.53 to
  1.37 s."

Script: `dev/reviews/gpdraw-rv-time.R <arm> 500 50` (the lane's
`dev/gpdraw-fix1-measure.sh` and the three final drivers ran it this
way). The design is gaussian `bf(y ~ gp(x) + (1 | g))` at 500 positions
and 10 groups, seed 5990, ML and REML. The script times predict() of 50
draws (best of 2) and the drawer alone per draw. It also records the
allocations of one draw (Rprofmem, at least 1e5 B) and the peak working
set.

Where the range comes from. The findings, "Over every measurement this
round", list these:

| Source | Script | ML per draw | REML per draw |
|---|---|---|---|
| `fix1-time-500.txt` | rv-time.R | 0.5554 | 1.3728 |
| `fix1f-time-500.txt` | rv-time.R | 0.5696 | 0.5566 |
| `fix2-time-500.txt` | rv-time.R | 0.5912 | 0.5810 |
| `fix3-time-500.txt` | rv-time.R | 0.6054 | 0.5628 |
| `fix2-prof-500.txt` | `dev/gpdraw-prof.R`, Rprof over 20 draws | 0.6155 | 0.5295 |

All of these are in `frmtmb-wt-gpdraw/dev/gpdraw-out/`.

- The 1.37 bound is the REML per-draw time of `fix1-time-500.txt`. That
  is the first fix round's build, before the factor reuse. Later builds
  of the lane never read more than 0.61.
- The 0.53 bound is the REML draw under Rprof (`gpdraw-prof.R`), a
  different script.
- "As in 0.87.1 under maximum likelihood" is the review's base run of
  the same script, `frmtmb-wt-gpdraw/dev/reviews/gpdraw-rv-out/
  time-base-500.txt`. It reads ML `predict(ndraws 50) 31.31s`, which is
  0.63 s a draw, and `per draw 0.5550s`. Under REML, 0.87.1 drew to
  first order: `per draw 0.0000s`, predict 3.90 s.

Already measured on the merged build (`dev/rel088-kt/out/
gpdraw-time-500.txt`, item `gpdraw-time-500` of the first queue, 291
s): ML per draw 0.5084 s and predict 25.65 s; REML per draw 0.4912 s and
predict 24.50 s. Both are below the stated 0.53. The first queue's copy
is the same as the one here (only the library path differs from the
lane's).

Items:

| Item | Command |
|---|---|
| `gpdraw-time-500-base` | `rv-time.R base 500 50`, 0.87.1, for "as in 0.87.1 under maximum likelihood" |
| `gpdraw-time-500-lane` | `rv-time.R lane 500 50`, 0.88.0, a second reading next to the base one |

To run only the base arm, pass `gpdraw-time-500-base` as the argument.

Fields: `TIME <arm> <ml|reml> m 500 | fit <f>s | predict(ndraws 50)
<p>s | drawer setup <s>s, per draw <d>s | one draw: <n> allocations >=
1e5 B, <MB> MB | peak <P> MB | sd ...`.

How to form the figure:

- New range: the minimum to the maximum of `per draw` over the lane's ML
  and REML lines. Add the first queue's two values if you keep the
  "over every measurement" reading.
- 0.87.1 comparison: base ML `per draw`, and base ML `predict / 50`.

Estimated runtimes: 4.5 min for base (the review's base fits took 36 s
and 125 s), 5 min for lane (291 s in the first queue).

## Figure D2: a field alone at 2000 positions (gpdraw)

Text:

- NEWS.md line 488: "A field alone at 2000 positions, 1.33 s."
- R/predict-brms.R lines 290 to 291, in man/predict.frmtmb_fit.Rd lines
  369 to 370: "the dense work of one draw alone takes 1.33 s at 2000
  positions."

Item: `gpdraw-chol-2000`, command `rv-chol.R 2000`.

Important: the script loads no package. It times, in base R, the dense
steps that `gp_field_newton()` takes for one gaussian draw at m = 2000
(best of 3). The steps are the kernel, two Cholesky factors, the
triangular solves and the Matheron update, on synthetic positions (seed
1). There is no fit, because a fit at 2000 positions passes the 4 GB
cap. So the number does not depend on the frmtmb build. It depends on R
4.6.1 and its BLAS, which the first line `R R version ... BLAS ...`
names. A remeasure confirms the machine, not 0.88.0.

Field: `CHOL m 2000 | one draw's dense work <t>s | 1000 draws <T>s`. The
figure is `t`, to 2 decimals.

Lane's number: `frmtmb-wt-gpdraw/dev/gpdraw-out/fix1-chol-2000.txt`,
1.330 s. The lane ran it in `dev/gpdraw-fix1-measure.sh` beside another
R process.

Estimated runtime: 0.3 min.

## Runtime of the queue

| Item | Estimate (min) |
|---|---|
| gpdraw-chol-2000 | 0.3 |
| aldglobal2-cost-E200-lane | 0.7 |
| aldglobal2-cost-E1000-lane | 0.5 |
| aldglobal2-cost-E5000-lane | 1.5 |
| aldglobal2-ms-E-base | 1 |
| aldglobal2-cost-E200-base | 0.3 |
| aldglobal2-boot-base-200-r1 | 0.3 |
| aldglobal2-boot-lane-200-r1 | 0.7 |
| aldglobal2-boot-base-200-r2 | 0.3 |
| aldglobal2-boot-lane-200-r2 | 0.7 |
| aldglobal2-boot-base-1000 | 0.3 |
| aldglobal2-boot-lane-1000 | 0.7 |
| aldglobal2-route-base | 1 |
| aldglobal2-route-lane | 1.5 |
| aldglobal2-elfcount3-base | 6 |
| aldglobal2-elfcount3-lane | 8 |
| slopes2-cost-base | 1.5 |
| slopes2-cost-lib | 0.7 |
| slopes2-rvcost-base | 1 |
| slopes2-rvcost-lib | 0.4 |
| slopes2-memo-base | 1 |
| slopes2-memo-lib | 0.8 |
| gpdraw-time-500-base | 4.5 |
| gpdraw-time-500-lane | 5 |
| gpjoint-fgrid-a | 12 |
| gpjoint-fgrid-ctrl | 1.5 |
| gpjoint-sum-a | 0.1 |
| gpjoint-sum-ctrl | 0.1 |
| Total | about 55 |

The total is about 55 min. The two elfcount3 items and the slopes2
items are estimated from file times of runs with two processes at once,
so they can take longer. Allow up to about 75 min.

## Figures that the queue does not cover

These figures are in the same text or the same files but were not in
the list for this queue:

- R/predict-brms.R lines 289 to 290, in man/predict.frmtmb_fit.Rd lines
  368 to 369: "a draw took 0.8 to 1.9 times as long as one that held
  the field at its mode". The lane's script is `dev/gpdraw-time.R
  <arm>` (`time-base.txt`, `time-lane.txt`).
- R/autoscale.R lines 2849 to 2851 (`@noRd`): "30.1 s and a saved fit
  191 MB after fitted(), against 3.67 s and 4.8 MB" at 3510 joint
  parameters.
- R/se-reparam.R lines 609 to 610 (`@noRd`): "7.8 to 22 s at 3510 to
  4510 joint parameters".
- The other aldglobal2 times in NEWS.md lines 88 to 95 and 133 to 134,
  and in the help. The first queue (`dev/rel088-kt/run-queue.sh`, items
  `aldglobal2-skewtab-*`, `aldglobal2-refusetime-lane` and
  `aldglobal2-edge-E1n20000-lane`) covers them.
- The gpjoint bootstrap ratios in NEWS.md lines 448 to 449. The first
  queue covers them with item `gpjoint-boot`.
