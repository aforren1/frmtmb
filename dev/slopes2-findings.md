# Lane slopes2: slopes on columns far from zero

Round of 2026-12-05, base 259949fc (frmtmb 0.87.1), branch
`wt-r88-slopes2`, library `C:/Users/adf44/source/r/wt-slopes2-lib`,
"before" arm `C:/Users/adf44/source/r/rellib-r27`. Logs are local and
gitignored, under `dev/slopes2-log/`; every number below is pasted from
the log named beside it. Scripts from history (c5198119) that I re-ran
are adapted as `dev/slopes2-*.R` (`dev/slopes2-designs.R` is the
review's designs file and lane slopecenter's additions, joined); the
grid scripts are read from history by `git show` at run time.

Status: fix round 1 (review FIX) built and measured; the 5785 sections
below up to "Fix round 1" record the first build (the bulk ratio), which
the fix round replaced, and their "short" counts are against the
standardized twin only. READY: the final pass (`dev/slopes2-run3.sh f2`)
and the rerun after its one lane-caused failure (`dev/slopes2-run4.sh
f3`) are recorded below; R CMD check `Status: 1 NOTE` (V8).

## Summary of verdicts

| item | verdict |
|---|---|
| 5785 (silent, M) | fixed for the default by its starts (fix round 1); `autoscale = FALSE` documented and filed |
| 5798 | fixed |
| 6193 | fixed |
| 5643 | fixed for the memo; the dense factor in the sdreport stays (filed) |
| 5778 | not fixed: larger than its size, measured and filed |
| 5732 (+6181) | not fixed: the same cause as 5778 for the pre-fits it names; filed with it |

Bump: minor (one BREAKING bullet: the default engages on more fits).
Floor: none; no extension calls a function this lane changed, and the
extensions' suites run against this core from rellib-r27's builds.

Files touched: `R/autoscale.R` (owned: autoscale_block_cols(), new
autoscale_bulk_ratio(), roxygen of sdr_centered_joint() and
joint_reader_check()), `R/joint-sparse.R` (jcs_joint_cov() `center`,
new jcs_center_wanted(), `[.frm_joint_sparse` reads `Vf_user`,
jcs_check_size()'s wording), `R/predict.R` (get_joint_cov(): the centered
route and the reader check; joint_precision(): the check moved out),
`R/se-reparam.R` (joint_cov_inverse(), joint_cov_inverse_of(), new
jc_root_held() and its `[` and as.matrix() methods), `R/fit.R`
(`?frmtmb_control` text only, two hunks), `NAMESPACE` (two S3method
lines, roxygen), `man/frmtmb_control.Rd` (roxygen),
`tests/testthat/test-autoscale.R`, `tests/testthat/test-slope-center.R`,
`tests/testthat/test-se-reparam-reml.R`,
`tests/testthat/test-ranef-centered.R`, `NEWS.md`,
`dev/test-backlog.md`, and new `dev/slopes2-*` scripts and this file.
`R/se-check.R` (seremeas's) is not touched.

## Item 5785: a slope column just under the ratio threshold

### What decides the stop

`dev/slopes2-p1.R base dev/slopes2-log/p1-base40.tsv
outlier_dose,year_zero30 1:40` (the review's two designs of
`dev/slopes2-designs.R`, seeds 1 to 40; arms ref = the standardized
twin, F, T, D), summary `dev/slopes2-p1sum.R`:

```
outlier_dose  D n 40 short 5 (silent 4, warned 1) max 0.214 | seeds short: 1 31 32 34 38
year_zero30   D n 40 short 9 (silent 5, warned 4) max 1.79 | seeds short: 10 17 19 20 27 29 32 37 38
outlier_dose  T n 40 short 0 (silent 0, warned 0) max 2.84e-05
year_zero30   T n 40 short 0 (silent 0, warned 0) max 4.73e-06
F short: boundary message on 9 of 14 ; centered polish gain max 4.567937e-09
```

(D is F here: the default does not engage at ratios 1.57 and 1.82.)
Each short fit was polished on the centered tape (built in the session
with the ratio threshold moved to 1) from its own point: the largest
gain was 4.6e-9, and the centered gradient there was at most 7.4e-4. So
the short fits are not stalls in the noise of the user's coordinates;
they are other, lower maxima. On `outlier_dose` seed 1
(`dev/slopes2-p2.R base outlier_dose 1`): F has the slope's sd at
2.5e-9 (a boundary maximum, said by the boundary message), T has it at
0.0067 with the correlation at 0.99999; the objective along the segment
between them rises by 0.030 before it falls by 0.055. Every one of the 9
silent short fits had the boundary message and no warning.

What decides which maximum the fit reaches is its start. The start is
`theta = 0` in the user's coordinates: the slope's sd 1 per unit of x and
the correlation 0 at x = 0. For a column whose bulk sits at x0 with
spread s, that is, on the bulk, a correlation of x0 / sqrt(1 + x0^2) and
a slope sd of s per bulk sd: a start far out whenever |x0| / s is
large. The ratio rule measures |x0| / s through the mean and the sd,
and three rows at 50 (`outlier_dose`, 5 + 0.1 z) or 30 percent of rows at
0 (`year_zero30`) inflate the sd while the bulk stays where it was. The
bulk's own ratio, `sqrt(median^2 + mad^2) / mad`, reads 44 to 56 and 323
to 374 there (`dev/slopes2-cross.R`).

### The change

`autoscale_block_cols()` takes as `ratio` the larger of the plain ratio
and the bulk ratio (`autoscale_bulk_ratio()`, NA where the mad is 0).
For a normal column the two agree up to sampling. Nothing else reads
`ratio` but the two comparisons with `autoscale_slope_ratio` (the
default's decision and `autoscale_re_basis()`).

### Before and after

The default's decision and the side of 2 of every case of the
calibration grids (`calib` 960, `calib2` 960, as
`dev/slopes2-hist/slopecenter-calib*.R` build them) and of the 22
out-of-sample designs (220), without fitting (`dev/slopes2-cross.R` per
library, `dev/slopes2-crosscmp.R`):

```
cases 2140 ; decision moved 32 (engaged before 1720 after 1752 ); ratio crossed 2: 32
```

The 32: `outlier_dose` and `year_zero30`, seeds 1 to 10, and 12 grid
cases: `calib2`'s cell at rho = 2 (ratio 1.976 before, 2.00 after), seed
6, c0 1, 10 and 1000, both families and forms. Every other case of the
2140 takes the same branch at fit time as on the base: the fit-time code
reads `ratio` only through those two comparisons, and the joint
covariance (items 5798, 6193, 5643) is read only after the fit.

The 12 grid cases, refitted (`dev/slopes2-grid12.R`,
`dev/slopes2-g12cmp.R`):

```
cases 12 ; D below best by more than 1e-6: base 0 lib 0 ; lib D - base D in [ -5.604761e-11 , 2.540958e-09 ] ; warnings D base 0 lib 0 ; engaged base 0 lib 12
```

The two designs, seeds 1 to 40 (`dev/slopes2-p1.R lib
dev/slopes2-log/p1-lib40.tsv ...`, `dev/slopes2-p1cmp.R`):

```
outlier_dose  n 40 | base D: short  5 (silent  4, max 0.214) warned at max 2, engaged 0
                   | lib  D: short  0 (silent  0, max 2.84e-05) warned at max 0, engaged 40
year_zero30   n 40 | base D: short  9 (silent  5, max 1.79) warned at max 1, engaged 0
                   | lib  D: short  0 (silent  0, max 4.73e-06) warned at max 0, engaged 40
lib D - base T log-likelihood, min 0 max 0
```

The F arm changed in its warnings only, because these columns now get
the centered outer Hessian (`dev/slopes2-p1f.R`): `outlier_dose` seed 11
lost a false "singular convergence" warning at the maximum, and
`year_zero30` seed 38, 1.79 short and silent before, now warns
"Standard errors are not available for 2 of 5". Log-likelihoods equal.

### `autoscale = FALSE` (the 38 of 152 and 180 of 389 silent F fits)

Not fixed. `dev/slopes2-p1.R base dev/slopes2-log/p1-eng2.tsv` on ten
engaged designs (seeds 1 to 10): F is short on 95 of 100, by up to 127
units; the centered polish from F's point gains nothing on most of them
(0 on 70 of the 95), so these too are other maxima (a slope sd or a
correlation run to its limit), not stalls a polish could prove. Proving
them short needs the centered fit itself, which `autoscale = FALSE`
declines. `grby3` (`gr(g, by = h)` with three levels) is short on 10 of
10 under F with no warning and no message at all, by up to 62.9.
Recommendation for the user: say in `?frmtmb_control` that
`autoscale = FALSE` on a random slope whose column is far from 0 can
stop at a lower maximum with no warning.

## Items 5798 and 6193: the joint covariance above the dense limit and on a repaired covariance

### The change

A fit with a centered random slope whose sdreport keeps no dense factor
of the centered covariance (above `joint_root_limit()`, or where `Qc`
does not factor dense), or whose outer covariance the SE check repaired
(`cov_fixed_prop`), now reads its joint covariance by sparse solves of
the centered precision `Qc`, `V = K Qc^-1 K'`, through the route a
whitened REML fit already takes (`jcs_joint_cov(center = TRUE)`,
`jcs_center_wanted()`, R/joint-sparse.R): a reader's loads are carried
into the centered coordinates by `K` (`jcs_white_load()`). `K` maps the
outer parameters too, so a repaired `Vf` and its factor are carried in by
`K`'s inverse on them. `get_joint_cov()` takes it, and
`joint_cov_inverse()` (vcov(), hypothesis(), the draws) takes it with
the factor's rows at the coefficients and outer parameters
(`jcs_root_rows()`). `joint_reader_check()` no longer runs at the first
`joint_precision()` read; it runs where a reader still inverts the mapped
precision (the sparse route failed).

### 5798, measured

`dev/slopes2-jmeas.R <arm> A` (`y ~ x + (1 + x | g)`, x = 2000 + s z,
`joint_root_max = 10`, so these fits take the route above the limit),
largest |ratio - 1| against the twin; logs `jmeas-A-base.log`,
`jmeas-A-lib.log`:

```
                     fitted() SE           reader warning
s     seed     base        lib       base                lib
3     11       1.11e-09    9.28e-13  -                   -
3     12       2.39e-09    7.81e-12  -                   -
1     11       4.65e-08    3.62e-12  -                   -
1     12       1.02e-07    1.09e-11  -                   -
0.3   11       1.79e-06    5.90e-12  -                   -
0.3   12       1.68e-06    4.16e-11  -                   -
0.1   11       3.41e-05    2.26e-11  frmtmb_joint_lossy  -
0.1   12       5.77e-05    3.34e-11  frmtmb_joint_lossy  -
0.03  11       2.36e-03    5.76e-11  frmtmb_joint_lossy  -
0.03  12       1.46e-03    8.55e-11  frmtmb_joint_lossy  -
0.01  11       3.33e-02    4.85e-11  frmtmb_joint_lossy  -
0.01  12       3.73e-02    3.25e-10  frmtmb_joint_lossy  -
```

ranef() conditional SDs and hypothesis() SEs unchanged (they read the
centered precision or the outer factor already): condSD within 4.2e-11,
hypothesis within 2.9e-8, both arms.

The repaired covariance (`dev/slopes2-jmeas.R <arm> B`, the quadratic
in a year, seeds 7 to 9, s = 3, default limit; `cov_fixed_prop` set on
all three): fitted() SEs against the twin 2.95e-6, 6.14e-6, 3.60e-6
(base) and 2.39e-6, 3.49e-6, 1.32e-6 (lib), no warning either way. What
is left is the outer covariance's own (the SE check's repair in the
user's coordinates), not the joint's.

### 6193, measured

`dev/slopes2-cost.R <arm>` (3000 groups x 4 rows, x = 2000 + z, seed 1,
6006 joint parameters; logs `cost-base.log`, `cost-lib.log`):

```
                              base        lib
first get_joint_cov()         44.61 s     4.00 s
  peak memory (gc max used)   1914 MB     1890 MB
  reader check (probe) ran    yes         no
first fitted() after it       1.76 s      0.05 s
emmeans() after it            0.04 s      0.04 s
fitted() SE against the twin  1.56e-08    4.11e-09
emmeans() SE against the twin 2.62e-09    2.04e-09
```

The 4.0 s left is the centered joint precision itself (`sdr_joint_of()`,
the first reader's), as the item measured (2.5 to 3.3 s); its peak
memory is the same in both arms.

## Item 5643: the memo of the whole joint covariance

`joint_cov_inverse()` kept `root root'`, a dense joint-size matrix, in
the fit's cache. A fit whose sdreport has a whole dense factor
(`joint_root`) now hands its readers the factor (`jc_root_held()`, class
`frm_joint_root`), whose `[` forms the block a reader asks for and whose
as.matrix() forms the whole as before; nothing is memoized for it. Every
other fit keeps the memo.

`dev/slopes2-memo.R <arm>` (the review's design: gaussian REML, degree-5
raw polynomial, `(1 | g)`, whitened), logs `memo-base.log`,
`memo-lib.log`:

```
                                   base                   lib
208 joint parameters
  saveRDS() fresh / after vcov()   463 / 1134 KB          463 / 656 KB
3508 joint parameters
  saveRDS() fresh / after vcov()   3131 / 186046 KB       3131 / 49551 KB
  first vcov()                     19.47 s                12.58 s
```

vcov(), vcov(full = TRUE), the fixed-effect SEs and hypothesis() are
identical between the arms at both sizes (`dev/slopes2-memocmp.R`). The
49.6 MB left at 3508 is the dense factor `joint_root` itself, which the
cached sdreport keeps (sdr_unwhiten(), below `joint_root_limit()`); not
touched (filed).

## Item 5778

Not fixed; filed (MEDIUM, "Route (b) does not take a pre-fit at a
boundary ...").

`dev/slopes2-bnd.R base 1:5` (`bnd-base.log`) reproduces it on 0.87.1:
seeds 1, 3, 4, 5 warn "false convergence (8)" and "Large maximum
absolute gradient" (291317 to 38088119, at the correlation parameter,
at -1.9e5 to -5.4e5 in the user's coordinates), 8.7e-5 to 9.1e-4 above
the twin in log-likelihood, where the twin gives the boundary message;
route (b) does not run (seed 2, interior, takes it and is quiet).

Why route (b) does not run (`dev/slopes2-bnd2.R lib 1:5 plain`,
`bnd2-plain.log`): the pre-fit stops at code 1 (singular convergence on
seeds 1, 3, 5, false convergence on 4) with its centered correlation
parameter at 507 to 1256 (the correlation at +1 in the centered
coordinates) and one eigenvalue of its outer Hessian at -1.1e-4,
-3.4e-4, -1.3e-3 and -4.7e-5, so autoscale_fit_sound() calls it not an
interior maximum.

With that gate opened in the session (`... open`, `bnd2-open.log`), route
(b) reports the pre-fit's point: log-likelihood within 3.9e-6 of the
twin's (6.9e-11, -1.3e-9, -3.9e-6, -1.3e-9), but the fit still warns
`frmtmb_conv_code` and `frmtmb_conv_gradient`. The gradient the checks
read is the pre-fit's taken to the user's coordinates (fit_outer_gr(),
`J^-T g`), where the correlation parameter is far out and the map
amplifies it. A fix needs a soundness test that holds a boundary
direction (as tier 3 holds a lost variance) and a convergence verdict
taken in the centered coordinates, which reaches the shared convergence
code (`R/fit.R`, `R/se-check.R`); larger than this item's size, so it
is filed with the measurements rather than built.

## Item 5732 (+6181)

Not fixed. The item's own record says that 9 of its 11 out-of-sample
fits are pre-fits at code 7 or 1 and 2 at code 0 with a curvature
autoscale_fit_sound() refuses: the same gate as item 5778, and the same
remedy (filed together). The priors part (route (b) cannot run under a
prior, which acts on the pre-fit's coordinates) and 6181's `s(w)` at sd 0
beside a year slope were not measured this round.

## Tests

New and changed, each seen failing on rellib-r27 first (the test files
of this worktree run against the base library by `dev/slopes2-tf.sh
base`):

- `test-autoscale.R`, new "a slope column whose bulk is far from 0
  engages the default" (`outlier_dose` seed 1, `year_zero30` seed 20,
  and the absent case: the same dose moved to 0, not engaged, identical
  to `autoscale = FALSE`); "a gr(by =) block reads its ratio" now
  expects the larger of the two ratios. Base (`ff-autoscale-base.log`):
  `pass=291 fail=7 err=1`; the behavioral failures are the ratios 1.57
  and 1.82, not engaged, and the log-likelihood 1.1e-4 and 4.4e-4 of
  itself below the twin's; the error is the new function's name.
  Lib (`t-autoscale-a3.log`): `pass=301 fail=0 err=0 skip=0 warn=0`.
- `test-slope-center.R`, "a year over a few months keeps its group
  effects' SEs": above the limit (`joint_root_max = 10`) at s = 0.03 and
  3 the route is sparse, quiet, the probe does not run, and fitted() SEs
  are within 1e-6 of the twin's; below the limit the dense factor
  stands. Base (`ff-center-base.log`): `pass=133 fail=6`: the lossy
  warning, the route, the probe ran, and the SE 1.46e-3 off. Lib
  (`t-center-a4.log`): `pass=139 fail=0 err=0 skip=0 warn=0`.
- `test-se-reparam-reml.R`, new "a whitened REML fit keeps no whole
  joint covariance after vcov()". Base (`ff-reml-base.log`): `pass=650
  fail=2` (the memo is there; `V` is a matrix). Lib (`t-reml-a5.log`):
  `pass=652 fail=0 err=0 skip=0 warn=0`. A first build carried the
  repaired outer block of a centered fit through the map and back, and
  this file's "a REML fit shows a lost parameter as NaN and reads it
  held" failed 20 times on the last bit of `vcov(full = TRUE)` against
  `cov_fixed_prop` (`t-reml-a4.log`); the block is now read as it was
  repaired (`Vf_user`), as joint_cov_repair() writes it.

Over roundings (`dev/slopes2-ulp.R lib ref`, `ulp-ref.log`, y * (1 +
2e-15 k), k = 0 to 20):

```
bulk dose seed  1: engaged 21, quiet 21, at the twin 21 of 21; largest ratio 1.17e-12
bulk year seed 20: engaged 21, quiet 21, at the twin 21 of 21; largest ratio 1.67e-15
absent case: not engaged 21, identical to FALSE 21 of 21
above the limit s 0.03: sparse 21, quiet 21, SE within 1e-6 21 of 21; largest 3.66e-10
above the limit s 3   : sparse 21, quiet 21, SE within 1e-6 21 of 21; largest 6.10e-11
```

## The last pass (`dev/slopes2-run.sh r1`, `run-r1.log`)

OpenBLAS with LAPACK routed, 4 threads (`t-*-ob0.3.26-r1.log`,
`t-*-ob0.3.32-r1.log`, `ulp-ob*-r1.log`), both versions alike:

```
RESULT test-autoscale.R pass=301 fail=0 err=0 skip=0 warn=0
RESULT test-slope-center.R pass=139 fail=0 err=0 skip=0 warn=0
RESULT test-se-reparam-reml.R pass=649 fail=0 err=0 skip=0 warn=0
bulk dose seed  1: engaged 21, quiet 21, at the twin 21 of 21; largest ratio 1.02e-12
bulk year seed 20: engaged 21, quiet 21, at the twin 21 of 21; largest ratio 1.44e-15
absent case: not engaged 21, identical to FALSE 21 of 21
above the limit s 0.03: sparse 21, quiet 21, SE within 1e-6 21 of 21; largest 3.61e-10
above the limit s 3   : sparse 21, quiet 21, SE within 1e-6 21 of 21; largest 5.37e-11
```

(`test-se-reparam-reml.R` counts 649 under OpenBLAS against 652 on the
reference BLAS: its 20 roundings of "a REML fit shows a lost parameter
as NaN" assert the held block only on the draws where a parameter is
lost, and how many are lost depends on the rounding.)
`dev/ciharden-out` deleted.

Every suite, one file per process, 2 jobs, `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane library then
rellib-r27; `SLOPES2-SUITE ran 579 of 579`, the lane's core on all 579
`lib:` lines:

```
frmtmb           376 files pass=33117 fail=4 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        34 files pass=1865 fail=0 err=0 skip=3 warn=0
frmtmb.latent     14 files pass=704 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     93 files pass=4777 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=833 fail=0 err=0 skip=0 warn=0
```

The 4 failures:

- `test-codemeta.R` 1: codemeta.json says 0.87.0, DESCRIPTION 0.87.1.
  Pre-existing at 259949fc, not this lane's.
- `test-ranef-centered.R` 3, "above joint_root_limit() ranef() skips
  the reader check": the test pinned the old route, in which fitted()
  above the limit inverted the mapped Q, ran the reader check and warned
  at s = 0.1 (`expect_true(joint_checked)` at s = 1 and 0.1, and
  `expect_true(lossy)` at 0.1). Caused by this lane's change, which is
  the fix of 5798: fitted() now reads `Qc` sparse, runs no check and is
  quiet. The test now asserts that (no warning, no check), in
  `dev/slopes2-run2.sh r2`.

`test-drmtmb-agreement.R` with its gate (`t-drmtmb-r1.log`):
`pass=131 fail=0 err=0 skip=0 warn=0`.

Every suite in one session, three ways (`dev/release/run-sessions.sh
slopes2-sessions 2`, `dev/release/slopes2-sessions.log`): `ran 27 of
27`. Core forward `pass=33117`, reverse `33291`, preload `33401`, each
`fail=4 err=0 warn=0`, the same 4 failures as above (codemeta 1,
ranef-centered 3); every extension session `fail=0 err=0 warn=0`, its
counts equal to its one-file run. 224 LEAK lines, every one tagged
`[with load of ...]` or `[extension session state]`; no untagged line.

R CMD check --as-cran of core (`check-r1.log`): `Status: 1 ERROR, 1
NOTE`. The ERROR is the tests: `[ FAIL 3 | WARN 0 | SKIP 652 | PASS
23317 ]`, the 3 of `test-ranef-centered.R` above (new against
259949fc, caused by this lane, fixed in the test). The NOTE is the
expected V8 math rendering ("Skipping checking math rendering: package
'V8' unavailable"). `test-codemeta.R` is skipped under R CMD check.

## The rerun after the test fix (`dev/slopes2-run2.sh r2`, `run2-r2.log`)

- `test-ranef-centered.R` on the lane library (`t-ranefc-lib-r2.log`):
  `pass=103 fail=0 err=0 skip=0 warn=0`.
- The same file on rellib-r27 (`t-ranefc-base-r2.log`): `pass=100
  fail=3`: the reader check ran at s = 1 and 0.1, and fitted() warned
  `frmtmb_joint_lossy` at s = 0.1.
- R CMD check --as-cran of core (`check-r2.log`): tests OK (32 min),
  `Status: 1 NOTE`, the expected V8 math-rendering note ("Skipping
  checking math rendering: package 'V8' unavailable"). The check tree
  is deleted.

## Not done, and why

- `autoscale = FALSE`'s silent short stops (part of 5785): no proof of
  the stop exists short of the centered fit; documented in
  `?frmtmb_control` and filed.
- 5778 and 5732: filed, as above.
- The dense joint factor in the cached sdreport (the rest of 5643's 98
  MB): sdr_unwhiten()'s design, below joint_root_limit(); filed LOW.
- Above the limit, a centered fit's sdreport keeps no rows of its joint
  factor, as a whitened fit's does (joint_root_rows()); its readers form
  them on demand from the sparse route (jcs_root_rows()). Not needed by
  any measurement here.
- The equivalence survey: not remeasured. Its slope columns are
  `round(rnorm(n), 3)` (ratio near 1), so neither the bulk ratio nor the
  joint routes reach them.
- The brms-suite ledger: no row reads a far-out slope column; not
  regenerated (consolidation does it).

## Defects found, not fixed

- predict()'s draws of the group effects of a centered fit read
  conditional blocks of the mapped joint precision in the user's
  coordinates (predict_b_drawer()); unmeasured, filed LOW.

## Fix round 1 (review `dev/reviews/2026-12-06-slopes2.md`: FIX)

Measured in `dev/slopes2-msrun.sh f1` (log
`dev/slopes2-log/msrun-f1.log`). The numbers of 5785 above are
superseded: they judged the default against the standardized twin, which
is itself at a lower maximum on most `outlier_dose` fits (HIGH 1).

Changes:

- HIGH 1, 2, MEDIUM 3: the bulk ratio is removed (the ratio rule is
  0.87.1's again). A default fit with a random slope centered exactly,
  at any ratio, is fitted from each of its starts and the highest
  maximum kept (`autoscale_starts_plans()`, `autoscale_starts()`,
  R/autoscale.R; one hunk in `fit_assembled()`, R/fit.R): the default's
  own route first, then the plain fit (where the route runs the pre-fit)
  or the fit from the pre-fit centered on the mean (where it does not),
  and the fit from the pre-fit centered on the median and scaled by the
  mad (`autoscale_center_bulk()`). Another start is kept only where it
  ends lower than the default's route by more than `grad_tol` and warns at
  least as often or is a verified optimum (autoscale_choose()'s rule);
  then a message of class `frmtmb_autoscale_starts` gives the gap.
- MEDIUM 4: `sdr_centered_joint()` keeps no dense joint factor at any
  size; `jcs_center_wanted()` is TRUE wherever the centered precision
  exists.
- LOW 5: predict_b_drawer() (R/predict-brms.R, one hunk) and the
  fallback of interop_joint_from_outer() (R/interop.R, one hunk) call
  joint_reader_check() again.
- Tests: test-autoscale.R's bulk test replaced by "a random slope's fit
  is the best of its starts" (outlier dose seed 2, the same moved to 0
  seed 1, the 4.59-short case, and year with zeros seed 20, against the
  best of four; and the absent case, a column at its spread's scale,
  identical to `autoscale = FALSE`); the gr(by =) ratio test restored;
  test-slope-center.R: the sparse route also below the limit.

### Fix round 1, measured (`dev/slopes2-msrun.sh f1`, `msrun-f1.log`)

User decision (2026-12-06): ship the starts as the default; correctness
first.

(a) Short of the best of four fits of both arms (the default, F, the
twins on mean/sd and on median/mad), more than 1e-3
(`dev/slopes2-mssum.R`, `mssum-sweep-f1.txt`, `mssum-lane-f1.txt`):

```
sweep (240, review's designs, seeds 1-20)  0.87.1 short 70 (silent 46) max 24.5 | lane short 21 (silent 16) max 24.5 | other start kept 49
  bimod45, bimod55, plain                  0 / 0
  cauchy                                   2 (silent 2) max 0.216   | 0 max 0.000119
  grby                                     10 (silent 5) max 2.27   | 5 (silent 0) max 2.27
  near0                                    3 (silent 3) max 3.65    | 0
  noint                                    16 (silent 16) max 24.5  | 16 (silent 16) max 24.5
  outfar                                   12 (silent 11) max 10.5  | 0
  two                                      15 (silent 3) max 22     | 0
  yz45, yz55, yz70                         5, 3, 4 (2 silent each) max 0.205, 0.848, 1 | 0, 0, 0
lane (120: outlier_dose, year_zero30, outfar; seeds 1-40)
                                           0.87.1 short 57 (silent 47) max 35.2 | lane short 2 (silent 0) max 0.374 | other start kept 55
  outlier_dose                             29 (silent 28) max 35.2  | 0
  year_zero30                              9 (silent 5) max 1.79    | 2 (silent 0) max 0.374
  outfar                                   19 (silent 14) max 21.2  | 0
at the best on 0.87.1 and short on the lane: 0 (sweep), 0 (lane)
```

Another start was kept, and the `frmtmb_autoscale_starts` message said
so, on 49 of 240 and 55 of 120 fits; its gain over the 0.87.1 default was
0.00205 to 22 and 0.00141 to 35.2.

(b) Where the default's own start was kept (191 of 240, 65 of 120), the
fit equals 0.87.1's bitwise in log-likelihood, estimates and SEs, with
the same number of warnings: 191 of 191 and 65 of 65.

(c) Cost (`dev/slopes2-mscost.R`, both arms at once in one window, least
of three, `mscostsum-f1.txt`): time over 0.87.1 median 3.23, worst 6.33
(REML, two slopes, a year column, n = 200: 0.09 s to 0.57 s); year
columns median 3.29, plain median 3.23. Per cell ratios 1.71 to 6.33;
the largest absolute: poisson, two slopes, year, n = 5000, 4.06 s to
13.91 s. Memory (gc max used) median 1, worst 1.29 (gaussian, one slope,
plain, n = 200: 245 to 299 MB). Log-likelihood equal on every cell.
In the sweep and lane runs the default's time over 0.87.1: median 2.8
and 2.82, 90th percentile 4.31 and 4.34, largest 10.6 and 7.

(d) Tests on the f1 build: test-autoscale.R 304, test-slope-center.R
140, test-se-reparam-reml.R 652, test-interop.R 45,
test-marginaleffects-re.R 59, all `fail=0 err=0 warn=0`;
test-ranef-centered.R `pass=103 fail=0 warn=2` (below). test-interop.R
and test-marginaleffects-re.R fit no REML centered model, so they do
not show the REML case; a check of it is added to test-slope-center.R
("marginaleffects reads a centered fit's covariance where it can").

(e) The first joint read at 3510 joint parameters
(`dev/reviews/slopes2-rv-cost.R <arm> 4000`, both at once): 0.87.1
(rellib-r27), dense factor: 25.92 s, gc max used 945 MB, saveRDS() after
fitted() 331031 KB; the lane, sparse route: 3.02 s, 855 MB, 4827 KB;
fitted() SEs against the twin 5.76e-09 on both.

The 2 warnings of test-ranef-centered.R ("a centered joint that cannot
be read exactly is not route sparse"): the test removes `K`, or negates
`Qc`, of a fit's centered joint, so route "jc" inverts the mapped Q in
the user's coordinates. joint_reader_check() then cannot measure that
inverse: joint_probe() returns NULL without `K` (its first line) and
where `Qc` gives a non-positive form (its `qe <= 0` test), and an
unmeasured loss is said by design ("or none measured"). Up to 0.87.1 the
check returned at once on such a fit because a dense centered factor
existed (`!is.null(sdr$joint_root)`); the lane keeps none. So the warning
is right by the check's contract on a joint the test broke on purpose,
not a false alarm from a new path; the test now requires it
(`allow_warnings(..., require =)`). No real fit reaches a centered joint
without `K` (sdr_centered_joint() sets both).

### Fix round 1, the final pass (`dev/slopes2-run3.sh f2`, `run3-f2.log`)

The build is the multi-start code (install f2 after every change of the
round; the rounding draws below show the `frmtmb_autoscale_starts`
message on 21 of 21 per case).

Rounding draws, y * (1 + 2e-15 k), k = 0 to 20 (`dev/slopes2-ulp.R`;
reference BLAS `ulp-ref-f2.log`; OpenBLAS 0.3.26 and 0.3.32 with LAPACK
routed alike, largest 3.69e-13, 1.45e-12, 3.61e-10, 5.37e-11):

```
starts dose seed  2 shift 0: plain short 21, quiet 21, message 21, at the best 21 of 21; largest 3.63e-13
starts year seed 20 shift 0: plain short 21, quiet 21, message 21, at the best 21 of 21; largest 0.00e+00
starts dose seed  1 shift 5: plain short 21, quiet 21, message 21, at the best 21 of 21; largest 1.78e-12
absent case: no message 21, identical to FALSE 21 of 21
above the limit s 0.03: sparse 21, quiet 21, SE within 1e-6 21 of 21; largest 3.66e-10
above the limit s 3   : sparse 21, quiet 21, SE within 1e-6 21 of 21; largest 6.10e-11
```

OpenBLAS 0.3.26 and 0.3.32 (`t-*-ob0.3.2*-f2.log`), both alike:
test-autoscale.R 304, test-slope-center.R 145, test-se-reparam-reml.R
649, test-ranef-centered.R 105, each `fail=0 err=0 skip=0 warn=0`.

Every suite, one file per process (`ran 579 of 579`, the lane's core on
all 579 `lib:` lines):

```
frmtmb           376 files pass=33129 fail=2 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        34 files pass=1865 fail=0 err=0 skip=3 warn=0
frmtmb.latent     14 files pass=704 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=545 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     93 files pass=4777 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=833 fail=0 err=0 skip=0 warn=0
```

The 2 core failures: `test-codemeta.R` (codemeta.json 0.87.0,
pre-existing), and `test-verbose.R` "a verbose fit reports every stage
and a silent one is quiet", caused by the lane: sleepstudy's Days slope
is centered exactly, so its fit runs the starts, and their verbose line
(`vb_say("autoscale starts: kept ...")`) had no elapsed time, which the
test asks of every stage line. Fixed: the line is a timed stage
(`vb_stage("autoscale starts", ...)`), rerun in `dev/slopes2-run4.sh f3`.
drmTMB agreement `pass=131 fail=0`. Sessions `ran 27 of 27`: core
forward 33129, reverse 33303, preload 33413, each `fail=2` (the same
two files); every extension session `fail=0 err=0`, counts equal to its
one-file run; 224 LEAK lines, every one tagged, none untagged.
R CMD check --as-cran (`check-f2.log`): `Status: 1 ERROR, 1 NOTE`; the
ERROR is the same `test-verbose.R` failure (`[ FAIL 1 | SKIP 652 | PASS
23323 ]`), the NOTE the expected V8 math rendering.

### Provenance and line endings (final code, before run4)

Added lines in R/, man/, tests/, NEWS.md and NAMESPACE against 259949fc
(`dev/slopes2-log/added-f3.txt`, 645 lines): 0 hits for `dev/`, the
lane's name, a round label, a backlog number, `rellib`, the placeholder
or the removed bulk ratio; no em dash. Every changed file keeps CRLF on
every line (CR count equal to the line count on all 14 shipped files and
the backlog).

### After run3 (`dev/slopes2-run4.sh f3`, `run4-f3.log`)

The verbose-line fix installed (f3); test-verbose.R and test-autoscale.R
on the lane library, test-autoscale.R on rellib-r27 (the starts test
seen failing), and R CMD check --as-cran:

```
lane library  RESULT test-verbose.R pass=40 fail=0 err=0 skip=0 warn=0
lane library  RESULT test-autoscale.R pass=304 fail=0 err=0 skip=0 warn=0
rellib-r27    RESULT test-autoscale.R pass=298 fail=6 err=0 skip=0 warn=0
R CMD check --as-cran (check-f3.log): Status: 1 NOTE (V8 math rendering)
```

The 6 failures on rellib-r27 are all in "a random slope's fit is the
best of its starts", two per case: no `frmtmb_autoscale_starts` message,
and the default short of the best of three fits, as a share of the
log-likelihood, by 0.0678 (dose, seed 2), 4.4e-4 (year with zeros, seed
20) and 9.5e-3 (dose moved to 0, seed 1), against the test's 1e-8.

An incident after run4: a shell command of mine meant only to search the
findings held the text `` `dev/slopes2-run3.sh f2` `` in double quotes,
and the shell ran it. That second run3 reinstalled the lane library from
this worktree (the same code as f3; no file of the worktree had changed
since), rewrote `install-f2.log`, `rox-f2.log` and the first lines of
`ulp-ref-f2.log`, and was stopped while its rounding draws ran, before
its OpenBLAS, suite, session and check steps. `run3-f2.log`, which the
numbers above are pasted from, is untouched, and `git status` lists the
same files as before. No other process was touched.

## Consolidation

- silent3 adds `re_alias_null()` to `get_joint_cov()` after the dense
  route. Every sparse route returns before it, and this lane sends every
  centered fit there (`jcs_center_wanted()`): the merge must apply
  `re_alias_null()` to the sparse return too, or a centered fit with
  aliased group terms gets no alias null.
- seremeas's NaN block for a failed repair (in `get_joint_cov()`'s dense
  route) is no longer reached by a repaired centered fit, which takes the
  sparse route: run seremeas's new tests on a centered fit with
  `cov_fixed_prop` after the merge. Neither is testable in this tree.

## Commit message

```
frmtmb: random slopes from three starts; centered joint read sparse

Under the default autoscale, a fit with a random slope that autoscale
centers exactly (an intercept beside it, in us(), cs() of two columns or
gr()) is fitted from up to three starts and reports the best: the
default's own route (the plain fit, or the fit from the mean/sd pre-fit
where the ratio rule engages), the other of those two, and the fit from
a pre-fit centered on the column's median and scaled by its median
absolute deviation (autoscale_starts(), autoscale_center_bulk()).
Another start replaces the default's own only where it is higher by
more than grad_tol and warns at least as often or is a verified optimum
(autoscale_choose()'s rule); a message of class frmtmb_autoscale_starts
then gives the gap. BREAKING. User's decisions of 2026-12-06: ship the
starts as the default at the measured cost (time median 3.2 and worst
6.3 times 0.87.1's, memory median 1 and worst 1.29 times), correctness
first; autoscale = FALSE keeps the single fit; a faster detector of when
the extra starts matter is filed MEDIUM rather than built now. The
starts' verbose line is a timed stage, as test-verbose.R asks of every
stage line.

Why: the likelihood of such a slope can have more than one maximum, and
the start decides which one a fit reaches. Against the best of four fits
of the same model (autoscale = FALSE, the default, and the fits on the
column standardized by mean/sd and by median/mad, both libraries), the
0.87.1 default was short by more than 1e-3 on 70 of 240 fits of the
review's sweep (12 designs, seeds 1 to 20; 46 silent, up to 24.5) and on
57 of 120 of outlier_dose, year_zero30 and a dose with 3 rows at 5000
(seeds 1 to 40; 47 silent, up to 35.2). Now 21 of 240 (16 of them a slope
block with no intercept, which cannot be centered exactly and keeps the
single fit) and 2 of 120, both warned. No fit at the best on 0.87.1 is
short now. Another start was kept on 49 of 240 and 55 of 120; where the
default's own start was kept (191 and 65) the fit equals 0.87.1's bitwise
in log-likelihood, estimates and SEs, with the same warnings. Cost, both
arms in one window, least of three: time median 3.23 and worst 6.33 times
0.87.1 (REML, two slopes, a year column, 200 rows), on gaussian, poisson
and REML fits with one and two slopes at 200, 1000 and 5000 rows; memory
median 1, worst 1.29. autoscale = FALSE keeps the single fit. A first
build of this round engaged the default on a bulk ratio (median and mad)
instead; the review measured it against the best of four fits and found
it a threshold that still decided wrong, so it was replaced.

A fit with a centered random slope reads its joint covariance by sparse
solves of the centered precision, V = K Qc^-1 K', at any size and where
the SE check repaired its outer covariance, and keeps no dense factor of
it. Above joint_root_limit() and on a repaired covariance it was inverted
in the user's coordinates: with joint_root_max = 10 on x = 2000 + s z
(seeds 11, 12) in-sample fitted() SEs were 1.5e-3 to 2.4e-3 off the
twin's at s = 0.03 and 3.3e-2 to 3.7e-2 at s = 0.01, warned
frmtmb_joint_lossy; now within 3.3e-10, quiet. The first joint read at
6006 joint parameters (3000 groups, x = 2000 + z, seed 1) took 44.6 s and
takes 4.0 s; at 3510 (the default limit, where 0.87.1 kept a dense
factor) 25.92 s and 3.02 s, and the fit saved after fitted() 331031 KB
and 4827 KB, fitted() SEs 5.76e-9 from the twin on both. The reader
check now runs where a reader still inverts the mapped precision: the
dense fallback, predict()'s draws of the group effects and the fallback
of interop_joint_from_outer().

joint_cov_inverse() no longer memoizes root root' where the sdreport
keeps a whole dense factor (a whitened REML fit): readers form the block
they read (frm_joint_root). Degree-5 polynomial, (1 | g), seed 1: the fit
saved after vcov() was 1134 KB at 208 joint parameters and 186046 KB at
3508; now 656 KB and 49551 KB (the factor itself); first vcov() at 3508
19.5 s, now 12.6 s; vcov(), vcov(full = TRUE), the fixed-effect SEs and
hypothesis() identical.

Tests: test-autoscale.R ("a random slope's fit is the best of its
starts", against the best of four fits), test-slope-center.R (the sparse
route at any size; marginaleffects on a REML centered fit),
test-se-reparam-reml.R (no whole joint covariance kept after vcov()),
test-ranef-centered.R (fitted() above the limit runs no check; a
deliberately broken centered joint is said lossy). Each seen failing on
0.87.1 where it pins a defect.

Filed in the backlog, not fixed: autoscale = FALSE's silent stops at a
lower maximum (documented in ?frmtmb_control); a random slope in a block
with no intercept (16 of 20 silent short, up to 24.5); a faster detector
for when the extra starts matter (MEDIUM); the warned short fits left (grby 5 of
20, year_zero30 2 of 40); and "Route (b) does not take a pre-fit at a
boundary, and the convergence checks read the gradient in the user's
coordinates" (the proportional year slope that warns "false convergence"
where the twin gives the boundary message, and fits on a far-out slope
that warn), whose follow-up needs a multi-start reference.

Validated: every suite of core and the eight extensions one file per
process (579 of 579) and in one session three ways (27 of 27), fail 0
but test-codemeta.R (codemeta.json says 0.87.0) and, before its fix,
test-verbose.R; after the fix test-verbose.R 40 pass, 0 fail;
test-autoscale.R 304 pass on this build and 6 failures on 0.87.1 (the
default 0.0678, 4.4e-4 and 9.5e-3 of the log-likelihood short of the
best of three fits, with no message); OpenBLAS 0.3.26 and 0.3.32 with
LAPACK on the four changed test files and 21 roundings of each new
assertion; drmTMB agreement 131 pass; R CMD check --as-cran Status:
1 NOTE (V8 math rendering).
```
