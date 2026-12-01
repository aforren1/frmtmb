# Key-table reruns for frmtmb 0.85.0: what each item should show

This page is a reference for the person who reads the queue logs. It gives, per
item of `dev/rel085-kt/run-queue.sh`, the numbers that the lane's last review or
short check states, the log lines that hold them, and the approximate runtime.

Sources: the eight digests in `dev/rel085-log/digest-*.md`, checked against the
lane logs and review text named per item. Where the last number comes from a
build before the lane's final build, the item says so.

Logs: `dev/rel085-log/kt/<item>.txt`. Driver lines: `KT <item> start`,
`KT <item> end ... exit <code>`, then `KT <item> lib: ...`. Every frmtmb item must
show `rellib-r24` and frmtmb 0.85.0, except the `before` and `base` arms, which
show `rellib-r23` and 0.84.0. The lane logs printed 0.84.0 on the lane library,
because the lanes did not bump the version.

Runtimes are for one R process at a time on this machine, estimated from lane
log timestamps where these exist. The lanes ran most of these with 2 R processes
at a time.

## Run it

```sh
bash dev/rel085-kt/run-queue.sh > dev/rel085-log/kt/queue.txt 2>&1
```

To run a subset, give item names or quoted patterns, for example
`bash dev/rel085-kt/run-queue.sh 'cumse-*' parity3-perf`.

When the queue is done and the two OpenBLAS builds exist
(`dev/ciharden-openblas.sh 0.3.26 lapack`, then `0.3.32 lapack`), run
`bash dev/rel085-kt/quadanchor-ob-sweep.sh [Rscript-0.3.26] [Rscript-0.3.32]`.

Total, queue: about 2 h 20 min (cheap items about 70 min, long items about
66 min, plus process start-up). OpenBLAS script: about 65 to 70 min.

## slopecenter

### slopecenter-acc-C (G2 REML part C), about 10 s

The last measure is the lane's fix 4d log (`rr3-acc-C-fix4d.log`; the re-review 3
design). Lines start with `REML s`. The table gives vcov(x) SE, hypothesis SE and
fitted SE, two seeds per ratio:

| Ratio | vcov(x) SE | hypothesis SE | fitted SE |
|---|---|---|---|
| 7 | 6.5e-15, 4.9e-16 | 1.4e-12, 1.1e-12 | 4.0e-13, 5.4e-14 |
| 69 to 70 | 4.3e-15, 1.6e-16 | 1.3e-12, 1.1e-12 | 5.7e-13, 3.8e-14 |
| 693 to 700 | 8.6e-16, 1.8e-15 | 1.1e-12, 1.2e-12 | 2.9e-13, 8.5e-14 |
| 6933 to 6999 | 3.9e-15, 1.6e-16 | 8.0e-13, 8.2e-13 | 1.7e-12, 7.4e-13 |
| 69332 to 69989 | 1.5e-15, 2.8e-15 | 9.5e-13, 7.0e-13 | 8.7e-12, 8.4e-12 |

Every line: `lossy FALSE` three times, `fit warn 0`. These are relative errors
near 1e-12, so the digits can move; a value above about 1e-10, any
`lossy TRUE`, or any fit warning is a change.

### slopecenter-rr2-mfx3 (F1 predictions()), about 20 s

The last log is `rr2-mfx3-fix3d.log`, from fix round 3. It was not rerun at fix
round 4. Lines start with `x = `. Every line: `fit warn 0`,
`NaN SE rows 0 of 300`, `warn 0`.

| Design | Ratio | SE rel to twin (seeds 11, 12) |
|---|---|---|
| 40 + 10 z | 4.3 | 4.4e-7, 4.6e-6 |
| 2000 + 300 z | 7.0 | 8.3e-7, 4.4e-6 |
| 2000 + 30 z | 69.6 | 5.1e-7, 4.6e-6 |
| 2000 + 3 z | 696 | 6.0e-6, 6.0e-6 |

Fix round 4 (G1) changed how marginaleffects reads a centered fit, so the values
can differ from fix3d. The fix-4 bound is G1's: in-sample within 8.3e-6.

### slopecenter-cost-before, slopecenter-cost-after, about 30 s each

The last measure is the short check, which read `rr4-cost-after.log` against
`rr3-cost-before-fix4d.log`. Each line gives the median of 3. Lines look like
`<design> autoscale <NULL|FALSE> frm ... | fitted ... | total ...`.

| Line | 0.84.0 (before) | Lane (after) |
|---|---|---|
| First `fitted()`, 6000 rows (age and year, NULL and FALSE) | 2.80 to 3.27 s | 0.59 to 0.61 s |
| Total, 6000 rows | 3.6 to 4.1 s | 1.2 to 1.5 s |
| `year n300 autoscale FALSE`, frm | 0.11 s | 0.35 s |
| `year n6000 autoscale FALSE`, frm | 0.79 s | 0.81 s |

The lane's fix 4d after-arm figures were: age 6000 fitted 0.64 s, total 1.46 s;
year 6000 fitted 0.58 s, total 1.52 s. The NEWS text says 0.57 to 0.64 s against
2.9 to 3.4 s. The short check wins. Timings depend on load. The queue runs
nothing else at the same time.

### slopecenter-rr4-mfx-before, -mfx-after, -sand-before, -sand-after, -cmp, -reml-after

The last review is the short check, `2026-11-30-slopecenter-short.md`. Runtimes:
mfx about 1.5 min per arm, sand about 15 s per arm, cmp about 5 s, reml about
40 s.

**mfx-after.** In each `x = ...` block, `hypotheses(f, 'b2 = 0') vs twin/sx`,
`comparisons(f, variables = 'x')` and `avg_slopes(f) (x scaled)` give
`NaN 0`. The SE against the twin:

- avg_comparisons: 1.0e-9 to 1.7e-8.
- avg_slopes: 5.9e-6 to 9.3e-6.
- hypotheses("b2 = 0"): 1.2e-9 to 6.2e-9.

`get_coef names` show `centered.(Intercept), centered.x, ...` (the BREAKING
item). On both builds, `hypotheses(f, 'x = 0')` and
`predictions(vcov = vcov(f))` give ERROR lines (the reviewer's call errors).
The only warning is marginaleffects' note on the order of estimates.

**cmp.** The lines are `mfxplain ... identical: TRUE` (5 lines) and
`sand ... identical: TRUE` (9 lines). These compare fits with no centering on
0.84.0 and on 0.85.0. If another lane changed such a fit, a line reads FALSE:
report that against the lane.

**reml-after.** On the `year` lines (`rb TRUE`):

- fitted est vs twin 2.5e-9 to 2.0e-6, SE 4e-12 or below.
- `diff 0.0e+00` under REML; 6.5e-9 and 6.1e-7 under profile.
- `AIC - (2k - 2 logLik) 0.0e+00`.
- `warn fit 0 fitted 0`.

The `sd0` and `cor1` lines show `rb FALSE`, and every fit warns: they are not
silent.

### slopecenter-rr3-mfx (G1, reviewer), about 1 min

The last log is `rr3-mfx-fix4d.log`. Lines look like
`<design> s <s> seed <n> kappa ... | built: NaN FALSE warn 0 | gate off: SE rel ...`.

- All 54 rows: `NaN FALSE warn 0`.
- The findings state built-arm errors of in-sample 8.1e-6, datagrid 3.0e-7 and
  averages 2.8e-6. These are not printed: the script prints only the gate-off
  SE. The gate-off column was 4.8e-4, 1.7e-4 and 4.1e-6, and NaN on 100 groups
  at s = 0.03.

### slopecenter-r3mfx (F1/F2, vcov TRUE and ~ g, emmeans), about 1 min

The last log is `r3mfx-fix3c.log`, from fix round 3. It was not rerun at fix
round 4. Lines look like
`x = ... | TRUE <rel> (<warn classes>) | ~g <rel> (...) | emmeans <rel> (...)`.

fix3c:

- s >= 0.3: within 6.6e-5, `()` (quiet).
- s <= 0.1: `NaN (frmtmb_cov_products)` for TRUE and ~g.
- emmeans: within 1.2e-6 everywhere.

On the merged build, per G1 (fix round 4), the s <= 0.1 rows should be finite
and quiet. G1's own bounds are in-sample 8.3e-6 and `vcov = ~ g` 1.4e-5. The
digest marks this table SUPERSEDED by G1. A NaN at s <= 0.1 now is a regression.

### slopecenter-g1meas (G1 table), about 3.5 min

The last log is `g1meas-fix4d.log`: 60 fits, 7 kinds each. Lines look like
`<design> s <s> seed <n> centered <TRUE|FALSE> kappa_u ... <kind> | SE rel <e> NaN <b> warn <w>`.

On the 58 `centered TRUE` fits, the largest SE rel per kind:

| Kind | Largest SE rel |
|---|---|
| insample | 8.3e-6 |
| grid | 5.3e-6 |
| avg, avg2 | 2.8e-6 |
| cmp | 1.4e-6 |
| grid_cl | 1.4e-5 |
| hyp | 1.2e-6 |

All lines: `NaN FALSE`, empty `warn`. The 2 `centered FALSE` fits (`age`,
s = 3, that is, 40 +- 30) are within 5.4e-6 and quiet.

### slopecenter-calib-gau, -calib-pois, -calib2-gau, -calib2-pois, slopecenter-grid-sum

The four calib items take about 11 min together; grid-sum takes about 5 s.
The calib items write TSVs to `dev/rel085-log/kt/slopecenter-log/*-r24.tsv`.
grid-sum compares them with the lane's `*-before.tsv`, which it READs from
`frmtmb-wt-slopecenter/dev/slopecenter-log/`.

The last numbers are the lane's r3 build (`grid-sum-r3.log`; not rerun on the
final r4 build). Read the `after:` block:

- `after: cases 1920 ; ... short D 0 (silent 0, max 5.88e-05)`: none of 1920
  short; max 5.88e-5.
- `D warns at the maximum: 12 of 1920 (engaged 11) ; of the ratio rule's engaged
  fits (spread >= 0.05): 11 of 1200`. On 0.84.0 (the `before:` block): 36 of
  1199.
- Per grid: 3, 0, 9, 0 of 480. This is not printed by grid-sum; read it from
  the rbcmp item, `warn_at_max` per calib set.
- `time D / F where engaged: median 1.20, 90th 2.00 (n 1520)`, from the
  digest. Times depend on load.

The `before:` block must repeat the lane's exactly, because the TSVs are the
same: `short D 1 (silent 1, max 0.00183)`, `59 of 1919 (engaged 58)`, `36 of 1199`.
grid-sum takes the best over both libraries, so the before block's short counts
can change if the after arm finds a higher maximum.

### slopecenter-oos, slopecenter-rbcmp

oos takes about 3 to 5 min; rbcmp takes about 5 s. oos writes
`kt/slopecenter-log/oos-r24.tsv`; the queue deletes the file first, because the
script appends. rbcmp READs `oos-before.tsv` and the present route's `*-fix3.tsv`
(fix2f where fix3 is missing) from the lane log directory.

The last numbers are from `rbcmp-r3.log`:

- `oos n 220 | before short=64 silent=7 warn_at_max=33 | present short=4
  silent=2 warn_at_max=19 | route b short=4 silent=2 warn_at_max=13`.
- `route b - present log-likelihood: min -3.97e-08, below by > 1e-6: 0`.
- Second `time D / F` line (route b): median 0.842, 90th 2.01.
- The per-design list and the 13 route-b fits still warning: nested_year 1, 10;
  outlier_dose 4; year_zero30 4; fac_year 1, 10; fac_dose 1; grby_year 3, 5;
  ar_year 6; subset_year 5; grby3 4, 6.
- The four calib lines: route b `warn_at_max` 3, 0, 9, 0 (sum 12 of 1920), and
  `short=0`.

The 4 short fits, 2 of them silent, are the 2 designs that the default does not
engage. The backlog MEDIUM "11 of 1200 grid, 13 of 220 oos" is this table.

## cumse

### cumse-cumlost (4915), about 15 s

The last log is `cumlost-lane-s2.txt`. The line `max Est.Error: 0.14919  rows
above 0.5: 0 of 900` gives lane 0 of 900. Base: 289 of 900, max 5.5931.

### cumse-ref4915 (reviewer reference), about 30 s

The last log is `cumse-review-ref-lane-s2.txt`:

- `RESULT arm lane seed 2 k 0 max pkg SE 0.14919 max ref SE 0.14919 max rel
  1.822e-05 n rel>1e-3 0 n NaN 0 of 900`.
- `RESULT summary rel 4.813e-05`.
- `RESULT vcov rel 4.813e-05`.
- Estimates within 1.665e-7.

### cumse-flat-i4915 (final build), about 30 s

The last log is `cumse-rr-flat-lane-i4915.txt`:

- `seed 2: lost [theta_1 nonfinite] ... se_obj_curv NA | marginal change of
  Vf 0`.
- `RESULT lane i4915 seed 2: fitted NaN 0 of 900, max rel 1.822e-05 | summary
  NaN 0, rel 4.813e-05`.

### cumse-ref-cum (4915 table, s30 seed 2), about 1 min

The last log is `fx1-ref-lane-s2.txt` (fix round 1; the code path is unchanged
since then):

- `reference Vf vs package vcov(full) (scaled max): 6.673e-05`.
- `dense new rows ... 1.072e-05; with the package's Vf 2.572e-08 (max pkg
  0.0709, max ref 0.0709)`.
- `dense in-sample ... 1.246e-05; ... 4.152e-08 (max pkg 0.1492 ...)`.
- `sparse new rows ... 1.073e-05; ... 3.021e-08`.
- `sparse in-sample ... 1.246e-05; ... 4.087e-08`.
- Base: 1.128e+02 new, 1.413e+02 in-sample, package Vf NaN.

### cumse-ulp-k2k7 (ulp k = 2, 7), about 1.5 min

The last log is `cumse-rr-ulp-lane.txt` (re-review, final build).

k = 2:

- `seed 1 k 2: lost []`.
- `RESULT-a ... NaN 0 of 7, finite pkg/marg 1.003..1.003`.
- `RESULT-b ... fitted NaN 0 of 900, max rel 6.435e-04, median 6.846e-05,
  > 1e-3 0`.
- `RESULT-c ... 5.380e-03`.
- `RESULT-d ... ce se__ NaN 0 of 300`.

k = 7:

- `lost []`.
- `RESULT-a ... 0.9988..0.9988`.
- `RESULT-b ... max rel 2.956e-04, median 3.149e-05`.
- `RESULT-c ... 2.570e-03`.
- `RESULT-d ... NaN 0 of 300`.

On base and round 1, the summary SEs were 0.15 to 0.22 of the marginal reference
at k = 2 and 0.044 to 0.17 at k = 7.

## parity3

### parity3-perf (10000-level timing), about 20 s

The arguments are `P3R_ARM=lane P3R_LEVELS=1000,5000,10000`. The lines are
`ranef() first` and `coef() first` under `levels N`. The last review (short,
fix 1, `parity3-short-perf.txt`):

- 5000: 0.30 / 0.31 s, 214 / 225 MB.
- 10000: 0.66 / 0.67 s, 240 / 240 MB.

The lane's last run (fix 2, `fix2-review-perf.txt`): 10000 ranef 0.75 s 269 MB,
coef 0.72 s 240 MB. Before the lane: 1663 / 2412 MB at 10000. Read the heap
size (under about 300 MB) and the order of the seconds; the exact seconds
depend on load.

### parity3-route (sparse vs dense routes), about 2 min

The last log is `parity3-short3-route.txt` (= short 2). It needs frmtmb.spatial,
which is in rellib-r24. Each design prints a `route ...` line and then
`ranef max|s/d-1|` and `coef max|s/d-1|`:

| Design | ranef / coef |
|---|---|
| sleep ML | 1.11e-15 / 1.11e-15 |
| sleep REML | 6.66e-16 / 8.88e-16 |
| sleep profile | 3.33e-16 / 5.55e-16 |
| cumulative | 2.22e-16 / 2.22e-16 |
| acat cs() (144 coef cells) | 2.22e-16 / 2.22e-16 |
| dist mu+sigma | 8.88e-16 / 1.11e-15 |
| poisson slope (route jc) | 0 / 0 |
| autoscale x*1000 | 4.44e-16 / 3.33e-16 |
| poly7 ML, REML, profile (route jc) | 0 / 0 |
| rr d=1 | 4.44e-16 / 2.22e-16 |
| gp exact + (1\|g) | 1.87e-14 / 1.87e-14 |
| esicar | 7.33e-15 / 6.66e-15 |

`frm_multiple pooled coef max|s/d-1| 2.22e-16`. Two FIT ERROR rows are expected
in every run: `asym_laplace (1|g)` and `short stop` (unused arguments).

Under `## frmtmb.ranef_dense_max = 5`:

- gp exact: `ranef NA 59 of 66`, `coef NA 59 of 67`.
- esicar: `ranef NA 16 of 16`, `coef NA 16 of 32`.
- rr and positionwise: 0.

A route that changes from `sparse` to `jc`, or the reverse, is a change. The
merge routed `re_cov_ctx()` through `sdr_joint_of()` (slopecenter F7), so a
centered fit can now take another route. The table has no centered fit except
`autoscale x*1000`.

## smoothsd

### smoothsd-nomove-a, -nomove-b, smoothsd-nomove-sum

The two nomove items take about 1.5 min each; the sum takes about 5 s. The last
log is `fx3-nomove-sum.txt` (fix round 3):

- `ALL 200 16 184 of 184 | 0.200 0.360 | 0.420 0.801`.
- `moved and identical: 0; unmoved and not identical: 0`.
- Per design (fits, moved): f11 3, add4 1, pois2 0, t2 0, hetsig 1, f11reml 6,
  f11prof 4, byfac 0, binom 1, gamshape 0.

The 16 moves and their gains are in the nomove logs (`moved <gain>[...]`):

- f11 seeds 5, 8, 14: 0.532335, 0.141838, 0.589451.
- add4 seed 15: 0.005925.
- hetsig seed 20: 1.180520.
- f11reml seeds 2, 3, 5, 7, 8, 14: 0.013398, 0.001139, 0.531703, 0.161879,
  0.020759, 0.619910.
- f11prof seeds 5, 8, 14, 15: 0.532483, 0.141875, 0.589547, 0.647991.
- binom seed 1: 0.001599.

These are the same to 1e-6 in every round. The times depend on load.

The lane ran these through `dev/smoothsd-run.sh`, which also drops gamSim's
`Gu & W` lines from the log. The queue does not; the summary reads only the
` seed N off ` lines.

### smoothsd-cost-add8, about 1.5 min

The last log is `fx2-cost-add8.txt` (fix round 2; not remeasured in fix
round 3). Lines look like `add8 seed s t_off ... t_on ... ll_off ... ll_on ...`:

- Seeds 1 to 3: t_off 5.23 / 4.40 / 4.33 s, t_on 20.85 / 22.83 / 19.98 s.
- `ll_off` = `ll_on` (-729.073733, -729.007832, -714.288033), gain `-`.

The accepted cost is "4 to 5 times" (t_on / t_off). The times depend on load;
the ll equality and the ratio are what to read.

## quadanchor

### quadanchor-ident-base, -ident-lib, quadanchor-identcmp

The two ident items take about 1 min each; identcmp takes about 5 s. The last
log is `identcmp.txt` (short check 3): `TOTAL fits 144 identical 144 differ 0;
time base 55.2 s lane 54.9 s (ratio 1.00)`.

On the merged build, a `CMP ... DIFF` line may come from another lane (the digest
says so). Report each DIFF with its design and dll.

### quadanchor-sw-r24-ref-{alphax,symsmall,weak} and quadanchor-table

Each sweep log takes about 10 to 13 min, so the three take about 35 min. The
table takes about 5 s. These are the reference BLAS third of the 189-fit sweep
(63 fits). The lane's last numbers are fr16. Each log holds 21 `FIT` lines.

quadanchor-table prints its rows for `r24 ref` only, because the OpenBLAS logs
are not there yet:

| Row | wrong/silent | short/silent | max short | max \|diff\| |
|---|---|---|---|---|
| ref alphax | 3 / 0 | NA | NA | 0.0228 |
| ref symsmall | 1 / 0 | 4 / 0 | 0.0033 | 0.0013 |
| ref weak | 0 / 0 | 3 / 0 | 0.0048 | 0.0004 |

From the fr16 ref logs: every FIT line has `nwarn` 1 or more (0 silent).
`frmtmb_quad_runoff` is on 6 + 21 + 21 = 48 of 63, and `frmtmb_quad_unanchored`
on 0. To count them:

```sh
grep -c frmtmb_quad_runoff dev/rel085-log/kt/quadanchor-sw-r24-ref-*.txt
grep '^FIT' <log> | grep -c 'nwarn 0 '
```

Short check 3: WEAK ref k = 20, alpha 37451, 0.0048 below, warned; ALPHAX
off-fits at ref k = 6, 9, 17.

### quadanchor-ob-sweep.sh (run later; not in the queue)

This script writes `quadanchor-sw-r24-0.3.32-<case>.txt` and
`quadanchor-sw-r24-0.3.26-<case>.txt`, then `quadanchor-short.txt` and
`quadanchor-table-all.txt`.

`quadanchor-short.txt` (fr16):

- `r24 symsmall 0.0004 0.0008 0.0033 0 of 63 0 25.2`.
- `r24 weak 0.0003 0.0005 0.0048 0 of 63 0 30.2`.

The columns are median, q75, max, >0.03, silent and median time; the time
depends on load. The rows of `quadanchor-table-all.txt`:

| Row | wrong/silent | short/silent | max short | max \|diff\| |
|---|---|---|---|---|
| 0.3.32 alphax | 1 / 0 | NA | NA | 0.0033 |
| 0.3.32 symsmall | 2 / 0 | 3 / 0 | 0.0033 | 0.0083 |
| 0.3.32 weak | 0 / 0 | 1 / 0 | 0.0012 | 0.0007 |
| 0.3.26 | same as 0.3.32 | | | |

The ref rows are as above. Over all 189 fits:

- Every fit warns.
- 140 carry `frmtmb_quad_runoff` (OpenBLAS: 4 + 21 + 21 per build), and 0
  carry `frmtmb_quad_unanchored`.
- 179 of 189 are within 1e-3 of exact; all are within 0.023.
- OpenBLAS ALPHAX off-fit at k = 9; 0 silent.

## gratia (gratia 0.12.1 from the user library only)

The gratia 0.11.2 arms are not prepared, because there is no 0.11.2 install.

### gratia-arms, about 1 min

The last log is `arms-0121.txt`:

- `ARM A_smooth_dev_full_se crit=2.737616 mcse=0.004485`.
- `ARM B_smooth_dev_own_se crit=2.974585 mcse=0.004923`.
- `ARM C_full_dev_full_se crit=2.956791 mcse=0.004550`.
- `SE gratia_se_vs_full max_rel=4.441e-16`.
- `GRATIA seed=1 crit=2.960282`, `seed=2 crit=2.962516`,
  `seed=3 crit=2.956090` (dC in mcse +0.8, +1.3, -0.2).
- `FRM_CURVE crit_sim=2.963456`.

The lane printed `lib: frmtmb 0.84.0 .../rellib-r23` here: its frmtmb argument
was rellib-r23. The queue passes rellib-r24. FRM_CURVE moves only if the merge
changed the fit or `frm_curve()`.

### gratia-seeds, about 1 min

The last log is `seeds-0121.txt`. It has 20 `SEED k=` lines, all
`a1=TRUE a2=TRUE`. Over those lines, z_new is in [-2.01, 2.71] and z_old is in
[31.01, 37.16]. The script prints no summary line: count with
`grep -c "a1=TRUE a2=TRUE"`, which gives 20.

### gratia-fac-seeds2, about 1 min

The last log is `facseeds2-0121.txt`:

- `FACDATA without=3.00085983 with=3.00085983 identical=TRUE`.
- `CMX 1.0000 0.2125`.
- `FRM_CURVE fac=a crit_sim=2.99540`; `FRM_CURVE fac=b crit_sim=2.92315`.
- 20 `SEED k=` lines, all `a1=TRUE a2=TRUE`.

These figures are derived over the 20 SEED lines; they are not printed:

- Means: theirs (gratia) 3.00121, cm (column mean) 3.00008, at_a 2.99447,
  at_b 2.92020.
- z_cm in [-1.85, 2.12], z_a in [-0.70, 3.21], z_b in [10.83, 14.38]
  (bound 4).

### gratia-cases (reviewer cases), about 1 min

The last log is `gratia-short2-cases.txt`:

- `numeric by ... gratia=2.8493 | ... smooth_only=2.8452 z=-0.5 ... |
  whole=2.9803 z=+20.8`.
- `two smooths ... whole=2.8735 z=-15.4`.
- `offset ... text=2.9426 z=-1.0`.
- The centered fits' text design is within 2.0 sqrt(2) mcse, with se_rel 0.

The script uses frmtmb only for `curve_sim_crit()`.

## aldglobal

### aldglobal-pend (fit-end check S1), about 2 min

The last log is `fr2-pend.txt` (fix round 2, final code), the only proved-global
measure after S1:

- `SUMMARY const: n 40 | global 4 | global with quantile within 1e-3 of an
  end 0 | of them profile still rising 0`.
- `SUMMARY scale: n 40 | global 29 | ... 0 | ... 0`.

### aldglobal-scale-fixed, -scale-est, -scale-collE (independent reference)

scale-fixed takes about 5 min, scale-est about 4 min, and scale-collE about
1 min. collE runs only on seeds 1:3: `rq.fit.br(tau = -1)` crashes R (exit
139) on seed 4. The lines start with `SUMMARY`. The last logs are
`fr1-scale-{fixed,est,collE}.txt`, measured on the fix-round-1 build.

- Every line: `proved-below-ref 0`.
- 396 of 411 global.
- scale-fixed: `tiny n 20 | global 19`, `tiny5 n 20 | global 10 ... short&local
  6`; the other designs are all global (20 of 20).
- scale-est: `heavyE n 12 | global 11`, `tinyE n 12 | global 9`; the other
  designs are all global (12 of 12).
- scale-collE: `n 3 | global 3`.

Fix round 2's end check (S1) can only turn global into local, so a global count
BELOW fr1's is allowed. A `proved-below-ref` above 0 is a defect.

### aldglobal-multistart, about 5 min

The last logs are `ms-lane2.txt` (E, F5, H5) and `fr1-ms-lane.txt` (D, F2, H2).
The lines start with `SUMMARY <design>`:

| Design | short > 1e-6 | short and silent | max gap | global | Other |
|---|---|---|---|---|---|
| D | 0 | 0 | 3.064e-11 | 40 | fit above multistart by > 1e-6: 3 |
| E | 17 | 0 | 1.885e+00 | 0 | local-warned 40 |
| F2 | 0 | 0 | 4.292e-11 | 40 | |
| F5 | 0 | 0 | 9.283e-11 | 40 | |
| H2 | 0 | 0 | 5.974e-11 | 40 | |
| H5 | 0 | 0 | 7.662e-11 | 40 | |

### aldglobal-elfcount2 (silent short by smoothing, lane seeds), about 6 min

The last log is `fr2-elfcount2-lane.txt`. It was not rerun by short 2. Read the
`SUMMARY h ...: n 50 | short (either profile) S, silent Q | ... | sawtooth
warned W (not short by either: 0)` lines:

| h | short | silent | warned |
|---|---|---|---|
| 0.10 | 10 | 2 | 8 |
| 0.25 | 3 | 1 | 2 |
| 0.50 | 1 | 0 | 1 |
| 1.00 | 0 | 0 | 0 |

No fit warned that is not short. Base silent: 10, 3, 1, 0.

### aldglobal-short-elfcount (review seeds), about 6 min

The last log is `fr2-short-elfcount.txt` (short 2). Read the `SUMMARY h ...: n 50
| short S | silent short (final) Q | warned W (not short N)` lines:

| h | short | silent | warned | not short |
|---|---|---|---|---|
| 0.10 | 16 | 3 | 13 | 0 |
| 0.25 | 7 | 1 | 7 | 1 |
| 0.50 | 2 | 2 | 0 | 0 |
| 1.00 | 0 | 0 | 0 | 0 |

At h 0.25, the 1 warned fit that is not short is the scan's own point, held
+0.2308.

## nlpole

### Carried-warning counts, 8 items, about 12 min together

The last logs are fix round 3 (`dev/nlpole-out/fr3/`). Fix rounds 4 to 6 changed
only text and `beside`, after the decision to warn, so the counts must hold.

**nlpole-short-carried-a, -b, -c, -d.** Read the `TOTAL <design> ... fits F
kept K warned W` lines:

| Design | Fits | Kept | Warned |
|---|---|---|---|
| loose60 | 30 | 21 | 12 |
| two clusters n60 | 15 | 15 | 0 |
| dense n15 sd0.2 | 15 | 11 | 0 |
| dense n15 sd1 | 15 | 8 | 0 |
| dense n20 sd0.2 | 15 | 14 | 0 |
| dense n20 sd1 | 15 | 8 | 0 |
| dense n30 sd0.2 | 15 | 14 | 0 |
| dense n30 sd1 | 15 | 12 | 0 |
| student dense n100 t3 | 15 | 15 | 0 |
| student outlier n400 (row) | 10 | 0 | 0 |
| poisson log a/(x+b) n200 | 15 | 12 | 0 |
| poisson outlier n300 (row) | 10 | 10 | 10 |
| binomial band n20 | 15 | 15 | 0 |

**nlpole-carried-many.** 101 `ROW` lines, 5 of them `no gap fit kept`. The 89
many-row fits warn 0; the loose set (12 rows) has 7 kept and 4 warned. Count
with `grep '^ROW' <log> | grep -c frmtmb_nl_pole_carried`, which gives 4.

**nlpole-carried-one.** 24 `ROW` lines, 15 `no gap fit kept`. Outliers 1, 2
and 4: 3 of 3 warned. t2 seeds 1, 2, 3, 5, 11, 16: 6 of 6 warned. The same
grep gives 9.

**nlpole-carried2-pair.** 13 `J` lines; 11 are `kept TRUE warned TRUE`:

- PAIRSAME 1 to 5 (pair +8 +8): 5 of 5.
- PAIROPP 1, 2 (pair +8 -8): 2 of 2; PAIROPP 3 is not kept.
- EDGE 2, 3: 2 of 2; EDGE 1 is not kept.
- T2 1 and 11: 2 of 2.

**nlpole-carried2-five.** 6 `J` lines:

- LOOSE60 501, 512, 514, 518: kept and warned (4).
- LOOSE60 513: kept, not warned.
- DENSE15 sd1 2: kept, not warned.

**Totals.** False warnings 16 of 241 kept pole-model fits: loose60 12 of 21,
plus the loose set's 4. The 241 are the 145 kept pole fits of the short-carried
designs plus the 96 kept of carried-many. Misses 0 of 28: poisson outlier 10,
outlier 3, t2 6, pair 7, edge 2.

### nlpole-sv-* (25 survey jobs) and nlpole-accsum

The 25 jobs take about 16 min together (the COST lines' secs summed to 836 on the
lane; jobs run one at a time here). accsum takes about 5 s.

Each item log is copied to `kt/nlpole-out/<set>-r24/<file>`. accsum compares it
with the lane's `frmtmb-wt-nlpole/dev/nlpole-out/<set>-before/<file>`, which it
READs. The last result is `accsum-after20.txt`, fix round 3, install 20:

- 25 `JOB <set>/<file> rows after N before N differ 0` lines.
- `ALL rows 2555 differ 0`.
- `COSTSUM r24 jobs 25 escapes 1985 holes 12 past 11 evals 4099561 in escape 1452
  secs ...`. The secs are not comparable; the lane saw 684 to 972.

A `differ` above 0 prints the changed ROW lines under its JOB line. Those are
movers to report: another lane may have moved them.

## Not prepared, and why

- gratia 0.11.2 arms: excluded by the brief. There is no 0.11.2 install.
- `dev/gratia-design.R` and `dev/reviews/gratia-short3-gm.R`: they do not load
  frmtmb, so a rerun measures nothing of the merged build.
- The quadanchor OpenBLAS arms are a separate script,
  `quadanchor-ob-sweep.sh`. It needs `dev/ciharden-out/Rob0.3.26-lapack` and
  `Rob0.3.32-lapack`, which do not exist in the release tree yet.
- Tables outside the brief's list are not in the queue:
  - slopecenter: ulp, the 5074 SE table, OpenBLAS.
  - cumse: 4953, 4891, the summary() HIGH, the 20 draws, seeds 1 to 8.
  - parity3: whitened, T1, cache.
  - aldglobal: scan cost, 5108 cost, 5695.
  - nlpole: guards, clause check, ulp.
  - smoothsd: rounding, the 20-seed table, survey pairs, the test-file set.
  - quadanchor: testulp, testalphax, finite, gain.
