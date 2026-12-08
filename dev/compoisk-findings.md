# Lane compoisk (round of 2026-12-05): findings

Base 259949fc (frmtmb 0.87.1). "Before" is `rellib-r27` (the base
build); "after" is the lane library `wt-compoisk-lib` (core from this
worktree) in front of it. The arms are set by `dev/compoisk-libs.R`
(`COMPOISK_ARM`). Logs are in `dev/compoisk-out/` (gitignored); every
number below is pasted from them. Scripts are `dev/compoisk-*.R`.

Status: done (fix round of 2026-12-06 included); READY for consolidation. The sections run in time order; where a later one supersedes an earlier, it says so.

## The change

`R/families-compois.R` (new): frmtmb's own COM-Poisson sums. Every
quantity the two families read is a sum of the weights
`lambda^j / (j!)^nu` over a range of counts:

- the log normalizing constant (the range `0..Inf`),
- the log mass at `y` (the range `y..y` against everything else),
- the log CDF and log survivor at `q` (`0..q` and `q+1..Inf`, each
  summed over its own counts).

`cmp_sums()` computes them on doubles. Each range is summed outward
from its largest term until the geometric bound of Shmueli et al.
(2005, App. B) puts the omitted weights below `2^-60` of that term
(times a fourth-moment factor, for the derivatives), with no limit on
the number of terms but `2^24` per row. The terms are
`nu * dpois(j, mu, log = TRUE)`, which R forms without the cancellation
of `j log(lambda)` against `nu lgamma(j + 1)`.

In the natural parameters `(log lambda, nu)` the log of a sum over a
range is a cumulant generating function of `(j, -lgamma(j + 1))`, so
its derivatives of order k are the joint cumulants of order k of the
range (less those of the whole support, for a log probability). These
reach the tape as `RTMB::ADjoint()` atomics, one per order 0 to 4, each
atomic's reverse pass reading the next. Derivatives are exact to the
fourth order; a fifth stops with an error.

The mean form (`compois()`) solves `log lambda` from the mean by Newton
steps on doubles (`cmp_solve()`), as an atomic whose derivatives are the
implicit function's, from the order-2 atomic at the solution.

PENDING: numbers.

## Fits 0.87.0 measured (`dev/compoisk-fit.R`)

Log `dev/compoisk-out/fit-after.txt` and `fit-before.txt`. brms 2.24.0
refitted once on this machine (rstan, 4 chains of 2000, seed
20261203, 745 s, Rhat at most 1.0023, bulk ESS at least 2961) and kept
in `dev/compoisk-out/fit-brms.rds`; its summary is the 0.87.0 record's
to every printed digit.

com_poisson `bf(y ~ x, shape ~ x)`, n = 400, seed 20261203, z is
(frmtmb - brms posterior mean) / posterior sd. Both arms print the same
table, which is 0.87.0's:

```text
                  brms_mean brms_sd  frmtmb      z se_ratio
b_Intercept          1.5219  0.0207  1.5235 0.0754   0.9833
b_x                  0.3034  0.0205  0.3038 0.0182   0.9923
b_shape_Intercept    0.4155  0.0761  0.4288 0.1755   0.9943
b_shape_x           -0.5519  0.0796 -0.5511 0.0099   1.0002
after:  logLik -768.1089737656; brms's at frmtmb's estimates, frmtmb - brms -1.353e-11
before: logLik -768.1089737655; frmtmb - brms 1.535e-11
fit time: after 1.48 s, before 0.59 s
```

compois `bf(y ~ x, nu ~ z)` against glmmTMB 1.1.15.2, n = 600, seed 11:

```text
after:
               glmmTMB     frmtmb             z se_ratio
(Intercept)  0.9790810  0.9790804 -3.100224e-05 1.000001
x            0.4224224  0.4224228  2.783224e-05 1.000000
(Intercept)  0.6204736  0.6204729 -1.120255e-05 1.000001
z           -0.6543017 -0.6543032 -2.092203e-05 1.000001
logLik: glmmTMB -961.53320846 frmtmb -961.53320846, difference 8.36e-10
before: the same z to 7 digits; difference 8.43e-10
fit time: after 3.81 s, before 2.81 s
```

Neither data set reaches RTMB's Laplace region, so both arms agree
there; `dev/compoisk-fit3.R` fits data inside it (below).

### Inside RTMB's Laplace region (`dev/compoisk-fit3.R`)

n = 400, seed 88, mode `150 exp(0.1 x)`, dispersion 3, drawn from the
defining weights. Logs `fit3-after.txt`, `fit3-before.txt`.

```text
com_poisson bf(y ~ x, shape ~ 1):
  after:  logLik -1329.3562095221; brms 2.24.0 at these estimates -1329.3562095220; frmtmb - brms -6.298e-11
  before: logLik -1329.3563914287; brms 2.24.0 at these estimates -1329.3562095222; frmtmb - brms -1.819e-04
  estimates: Intercept 5.01269022 (before 5.01269023), shape_Intercept 1.20716828 (1.20716698), x 0.09778762 (same)
  fit time: after 3.12 s, before 0.76 s
compois bf(y ~ x, nu ~ 1) against glmmTMB 1.1.15.2 (TMB's constant):
  after:  logLik glmmTMB -1329.3569253690 frmtmb -1329.3567434588, difference 1.819e-04
  before: difference -2.092e-11
  nu_Intercept: glmmTMB 1.20716375, after 1.20716489, before 1.20716413;
  mu coefficients equal to 7 digits in both arms (z below 3e-7)
  fit time: after 10.65 s, before 1.97 s
```

So in that region frmtmb now agrees with brms 2.24.0 to 6e-11 over 400
rows where it was 1.8e-4 off, and differs from glmmTMB by exactly what
glmmTMB's (TMB's) constant is off: 1.819e-4, the same number. (The
probe's glmmTMB dispersion SE is not read correctly: `vcov(g4)$disp` is
empty without a `dispformula`, so the printed `se_ratio` of 31.5 for
the dispersion row is the recycled mu SE, not a measurement.)

## Accuracy against Rmpfr (`dev/compoisk-ref.R`, `dev/compoisk-acc.R`)

Reference: Rmpfr 1.1.3 at 128 bits, 211 points: mu in {1e-3, 0.1, 0.5,
1, 3, 10, 50, 99.9, 100 - 1e-9, 100 + 1e-9, 100.5, 150, 300, 1000, 1e4}
times shape in {1e-4, 1e-3, 0.01, 0.05, 0.3, 1, 2, 3, 10, 50, 199.9,
200.1, 1000}, plus 16 points on the edges of RTMB's regions (mu = 100,
mu shape = 200, shape = 2 mu) and of brms's Gaunt region (mu shape =
200, mu / shape = 50), each from both sides at 1e-9. Per point: log Z,
the first two cumulants of `(Y, -lgamma(Y + 1))`, the log mass at the
mode and 3 and 8 sd above, the log CDF and survivor at 3 sd below, at,
and 3 and 8 sd above the mode, in the mode form and in the mean form
(the rate solved in Rmpfr). Skipped: mu 1e4, shape 1e-4 (4.0e5
terms). The mean-form solve failed at mu 3, shape 199.9 (ill
conditioned, below). Logs `ref.txt`, `acc-after.txt`, `acc-before.txt`,
`acc2.txt`. Regions are by the mode TMB reads: "TMB Laplace" is
`mu > 100, mu nu > 200, nu < 2 mu`; "beyond 1e4 terms" needs more than
1e4 terms on a side of the mode; "series" is the rest. Errors are
absolute for log Z and relative where |ref| > 1 for the rest.

Mode form, `brmsfamily("com_poisson")`, max error per region:

```text
after                   n     logZ     lpmf       lF       lS     grad     hess t3_finite
beyond 1e4 terms       30 1.17e-13 1.38e-14 4.40e-14 6.07e-14 1.01e-13 7.85e-14        30
series                128 5.82e-11 1.87e-12 1.90e-12 1.90e-12 7.63e-14 1.57e-12       128
TMB Laplace            52 9.31e-09 1.34e-12 1.66e-12 2.46e-12 2.83e-15 4.15e-13        52
before
beyond 1e4 terms       30 9.36e-02 1.05e-02 9.36e-02 7.01e-01 1.84e-01 3.61e-01        30
series                128 1.16e-10 5.19e-10 7.44e-11 2.65e-09 2.37e-09 5.61e-08       128
TMB Laplace            52 1.05e-04 1.05e-04 1.09e-08 2.00e-06 2.93e-07 2.04e-03        52
brms 2.24.0 (either arm): lpmf 6.47e-14 / 2.28e-10 / 3.17e-09, lS 3.64e-12 / 6.40e-11 / 2.46e-09
frmtmb - brms, lpmf:      after 6.43e-14 / 2.28e-10 / 3.17e-09; before 1.05e-02 / 2.91e-10 / 1.05e-04
```

The after arm's log Z errors are absolute at log Z up to 1e7 (mu 1e4,
shape 1000); relative they are at most 1.4e-14 in every region
(`dev/compoisk-dbg4.R`): worst 1.38e-14 at mu 300, shape 1e-4. The
before arm's worst log Z errors: 9.36e-2 at mu 1000, shape 1e-4 (TMB's
1e4-term limit) and 1.050e-4 at mu 101, shape 202 - 1e-9 (TMB's
Laplace region where shape nears 2 mu; 1.045e-4 at mu 100 + 1e-9,
shape 199.9). The gradient and Hessian are the tape's, in
`(log lambda, shape)`, against the Rmpfr cumulants; the third
derivatives are finite at all 210 points on both arms. brms's own
errors (3.17e-9 at most, relative) bound the parity: frmtmb - brms is
brms's error.

Mean form, `compois()`, with the ill-conditioned points apart
(`dev/compoisk-acc2.R`; `Var(Y) / E[Y] < 1e-8`, 6 points: mean 1 at
shape 199.9, 200.1, 1000; mean 3 at 200.1, 1000; mean 10 at 1000):

```text
after                            n     lpmf       lF       lS grad_vs_fd derivs_finite
beyond 1e4 terms                12 2.47e-14 3.31e-14 5.50e-14   9.25e-08            12
series                         113 3.43e-11 5.77e-12 3.43e-11   3.73e-01           113
TMB Laplace                     68 2.30e-11 3.15e-12 2.14e-11   4.61e-09            68
ill-conditioned                  6 1.65e-01 3.88e-17 1.65e-01  3.64e+116             5
before
beyond 1e4 terms                12 3.03e-03 5.06e-03 5.49e-03   1.64e-01            12
series                         123 1.99e+02 1.05e-01 9.99e+02   3.73e-01           120
TMB Laplace                     68 2.96e-04 3.00e-04 1.76e-04   6.51e-07            68
ill-conditioned                  6 9.03e-01 3.42e-17 1.27e+00   1.19e+09             6
```

The after arm's "series" row has 113 points, not 123: on this build
(before the solve fix below) the mean form gave NaN at 10 points with
shape 1e-4 or 1e-3 and a mean up to 10. Fixed (next section); to be
rerun. `grad_vs_fd` 0.373 at mean 50, shape 1000 is the finite
difference, not the tape: Var/E there is 2e-6 and the central
difference at a relative step of 1e-6 is noise (`dbg1.txt`: the tape's
-23451319 against -23449830 at 1e-8 and -17084842 at 1e-6).

### Two mean-form defects found by the table, fixed

1. A warm start from the previous point (a different `nu`) sent
   Newton into the staircase where `E[Y]` is flat in `llam` (large
   `nu`, mean near a whole number), and 200 steps held at their limit
   ended in `NaN` (the tape's gradient at mean 10, shape 199.9 and
   200.1, and at 1000). Now: each row keeps a bracket of the root and
   bisects when a step leaves it, and a warm start is used only on rows
   whose `log mean` moved less than 0.5 and `nu` less than a factor
   `e^0.5` (`dbg1.txt`, `dbg2.txt`).
2. A small mean at a tiny `nu`: the first guess `nu log(mu0)` put the
   rate where the sum passes its `2^24`-term cap, which returned `NaN`
   and stopped the row. Now a `NaN` sum counts as a rate too large
   (it can only come from the cap once the parameters are valid), and
   the first guess for a tiny `nu` is the geometric one,
   `log(m / (1 + m))` (`dbg3`).

## Where this stands (2026-12-05, evening)

- Done: the change, its tests (seen failing on rellib-r27 below), the
  accuracy table, the fits, the window probe, the upstream entries,
  the backlog lines, the `?frmtmb-families` text.
- Running: `dev/compoisk-driver1.sh` queue B, `dev/compoisk-cost.R` on
  the lane build (before the solve fix; the fix does not touch the
  paths it times) then on the base build. Log `dev/compoisk-out/
  cost-after.txt`, `cost-before.txt`; driver log `driver1.txt`, last
  line "DRIVER1 DONE".
- Next: install the solve fix, rerun `compoisk-acc.R` after (mean form)
  and the two COM-Poisson test files, then `dev/compoisk-final-driver.sh`
  (all suites, sessions, OpenBLAS, R CMD check).

## Tests, seen failing on rellib-r27 (`dev/compoisk-out/tb/`)

The worktree's test files against the base build (`COMPOISK_ARM=before`):

```text
RESULT frmtmb test-com-poisson.R pass=83 fail=51 err=0 skip=0 warn=0
RESULT frmtmb test-compois.R pass=75 fail=5 err=0 skip=0 warn=0
```

Behavioral failures, among them: the log mass at mu 150, shape 3 off by
4.08e-7, at mu 100.5, shape 50 by 1.94e-6, at mu 101, shape 201 by
1.00e-4 (tolerance 64 eps |log Z|); the change across mu = 100 at
shape 3 off by 9.15e-7 at every one of the 20 ulp-perturbed points, and
at shape 50 at every one of 20; log Z at mu 1, shape 1e-4; the tape
gradient and Hessian against the cumulants at three of the four points;
log S at mu 1e5, shape 0.002 (-1.7889652 for -1.788967148); and in
test-compois.R the log mass at means 150, 700, 1000, the window at
mean 150, nu 10 and the broad survivor at 1e-10. On the lane build
(`dev/compoisk-out/t2`, `t3`): test-com-poisson.R pass=132 and
test-compois.R pass=80, fail=0 err=0 skip=0 warn=0, before the window
test was added; rerun pending.

## Cost (`dev/compoisk-cost.R`, `dev/compoisk-prof2.R`, `-prof3.R`, `-prof4.R`)

n = 400, seed 31, dispersion 0.5, mean 20 or 3000 with `0.1 x` and a
20-level random intercept (sd 0.2) in the draws; models `y ~ x`
(plain), `y | cens(cc) ~ x` (half right-censored), `y ~ x + (1 | g)`
(re). Tape, 20 fn, 20 gr each the minimum of 3 rounds at a new point
per call; fit time the minimum of 3 at mean 20, one round at 3000.
`poisson()` is the control (0.01 s and 0.02 s to 0.03 s in both arms).
Logs `cost-after.txt` (the lane build before the two speed changes
below) and `cost-before.txt`; `cost-after-final.txt` is the final
build's, run by the final driver (pending).

```text
fit seconds                     before    after    ratio
mean 20   com_poisson plain       0.28     1.06     3.8
mean 20   com_poisson cens        1.72     3.64     2.1
mean 20   com_poisson re          7.48    10.43     1.4
mean 20   compois     plain       4.54     4.85     1.1
mean 20   compois     cens        6.62     7.67     1.2
mean 20   compois     re        122.52    27.89     0.23
mean 3000 com_poisson plain      31.44    98.32     3.1
mean 3000 com_poisson cens       68.25   298.99     4.4
mean 3000 com_poisson re          0.53   146.70   277
mean 3000 compois     plain     313.15   484.80     1.5
mean 3000 compois     cens      408.92   855.25     2.1
mean 3000 compois     re          6.04   379.97    63
Laplace region (fit3), com_poisson    0.76     3.12     4.1
Laplace region (fit3), compois        1.97    10.65     5.4
brms-parity fit (fit), com_poisson    0.59     1.48     2.5
glmmTMB-parity fit (fit), compois     2.81     3.81     1.4
20 fn at mean 3000, com_poisson plain: before 0.00 s, after 6.28 s
20 fn at mean 3000, compois re:        before 0.67 s, after 108.45 s
```

The base build's whole-fit times are not its evaluation times: its
mean-3000 plain fits take 31 s and 313 s with 20 objectives in 0.00 s
and 0.01 s, so the time is in the optimizer's iterations or post-fit
work, which this probe does not split. Both arms reach the same
log-likelihood to 1e-7 or better in every class (the logLik column of
the logs). The mean-20 compois re fit is 4.4 times faster after (122.5
s to 27.9 s): the base fit's 20 gradients take 15.0 s there, ours 5.8 s.

Where the time goes (`prof2b.txt`, one objective and one gradient at a
new point, final build except the order rule below):

```text
mean   20 com_poisson plain | fn:  1 sums calls,   400 rows,    41972 terms
mean   20 compois     re    | fn: 30 sums calls, 11520 rows,  1208026 terms, 6 solves
mean 3000 com_poisson plain | fn:  1 sums calls,   400 rows,   633725 terms
mean 3000 com_poisson cens  | fn:  2 sums calls,  1200 rows,  1900903 terms
mean 3000 com_poisson re    | fn: 12 sums calls,  4800 rows,  7303490 terms
mean 3000 compois     re    | fn: 29 sums calls, 11480 rows, 17405810 terms, 6 solves
```

- Terms per row and sum: 105 at mean 20 (sd 6.3), 1584 at mean 3000
  (sd 77), about 20.5 sd: the `2^-60` bound and its fourth-moment factor
  reach about 10 sd on each side.
- A plain objective is one pass over the rows; a censored one sums the
  CDF and survivor too (3 rows a data row); the mean form adds the rate
  solve (2 passes from a warm start); a Laplace fit evaluates the
  atomic at every inner Newton step (12 sums per objective for
  com_poisson, 29 for compois).
- On the tape each family is a single atomic node per call (no tape
  ops per row): the time is all in R, in the passes over the terms.
  Rprof of 3 fn + gr pairs, mean 3000 compois re (9.4 s): `dpois()`
  32 percent, the arithmetic of `cmp_chunk()` 30 percent, the grouped
  sums (`rowsum()` and its `unique()`) 12 percent, the moment products
  7 percent.

Two speed changes taken after that profile, neither touching the
values (the objectives printed by `prof3.txt`/`prof4.txt` are equal to
10 digits between the rules):

1. The rate solve reads the count's mean and variance only
   (`count_only`), without an `lgamma()` per term or the second
   statistic's moments.
2. `cmp_level()` computes as many derivative orders as the last 8
   calls asked for, not one order more than asked: a Laplace fit asks
   for orders 2 and 3 at every inner step, and each order computed late
   was another pass. 5 objective and gradient pairs of the mean-20 re
   models (`prof4.txt`, two repeats): com_poisson 52 to 23 passes, 1.16
   and 1.66 s to 0.73 and 0.89 s; compois 141 to 114 passes, 3.41 and
   3.78 s to 2.75 and 2.81 s. 40 pairs of the plain models: com_poisson
   0.89, 1.05 s to 0.98, 1.03 s; compois 3.53, 3.66 s to 3.76, 3.72 s
   (no change beyond the run-to-run spread).

No cheap change cuts the term count while keeping the proved bound.
The one that would (backlog, "From lane compoisk"): a wide
distribution's sum is the trapezoidal rule of a smooth integrand, so a
coarser step with a proved remainder needs about 80 nodes a row for
any spread; or the sums in compiled code. Either is a lane of its own.

**Needs the user (cost).** Against a 1.5x-per-fit rule of thumb: the
mean-20 fits are 1.1x to 3.8x (compois re 0.23x); the Laplace-region
fits 4.1x and 5.4x; mean-3000 fits 1.5x to 4.4x without random effects
and 63x to 277x with them (0.5 s and 6 s become 147 s and 380 s,
before the order change). The accuracy bought: TMB's errors of up to
1.05e-4 (Laplace region) and 9.4e-2 (wide) in each row's log density
go to 1.4e-14 relative. Options: (a) take it as is and file the faster
path; (b) keep RTMB's constant where TMB's series is exact and use the
sums only in TMB's Laplace region and past its 1e4-term limit (a
region switch, the kind of special case the project avoids, with a step
at the region edge of TMB's series error, up to 1.2e-10 in log Z);
(c) hold the lane until a compiled or trapezoidal sum exists. My
recommendation: (a).

## Where this stands (2026-12-05, 20:46; supersedes the block above)

- Installed in `wt-compoisk-lib`: the solve fixes and both speed
  changes. test-com-poisson.R pass=134, test-compois.R pass=80,
  test-registry-helper.R 10, test-cdfs.R 243, test-cens-windows.R 38,
  test-tmb-examples.R 34, test-simulate-density.R 654,
  test-families.R 252, test-nl-family.R 339, test-brms-families.R 1326,
  each fail=0 err=0 skip=0 warn=0 (`dev/compoisk-out/t4`, `t5`).
- Running: `dev/compoisk-final-driver.sh` (log
  `dev/compoisk-out/final-driver.txt`, last line "COMPOISK FINAL
  DONE"): phase 0 reruns the cost probe, the accuracy table, the fits,
  the window probe and the pass counts on the final build; then every
  test file of core and the eight extensions, gated, one per process,
  two at a time; the sessions; OpenBLAS 0.3.26 and 0.3.32 with LAPACK
  on six COM-Poisson files; R CMD check --as-cran of frmtmb.
- Then: NEWS (draft `dev/compoisk-news.txt`), line endings, provenance
  grep, commit message.

## Final driver (`dev/compoisk-final-driver.sh`, ended 2026-12-06 10:54)

Log `dev/compoisk-out/final-driver.txt`.

- Every test file, one process each, gated (`all/summary.txt`): ALL ran
  579 of 579. Every file fail=0 err=0 warn=0 except
  test-codemeta.R fail=1 (codemeta.json says 0.87.0, DESCRIPTION
  0.87.1; pre-existing, not this lane's). Files with skips, all opt-in
  tiers: test-curve-scale.R 1 and the extensions' test-scale.R
  (FRMTMB_SCALE_TESTS), test-drmtmb-agreement.R 13
  (FRMTMB_DRMTMB_FIT_TESTS), test-fuzz.R 1 (FRMTMB_FUZZ). The lib line
  of all 579 logs names `wt-compoisk-lib` for frmtmb (376 core files,
  203 extension files loading the extension from rellib-r27).
- Sessions (`dev/release/compoisk-suite.log`): ran 27 of 27; fail 0 in
  every session except frmtmb's three (fail=1 each, test-codemeta.R);
  warn 0 everywhere; no untagged LEAK line (every LEAK is tagged "with
  load of" an extension or a Stan model).
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK (`ob-0.3.26/`, `ob-0.3.32/`):
  6 of 6 each, fail=0 err=0 warn=0: test-com-poisson 134, test-compois
  80, test-cdfs 243, test-cens-windows 38, test-simulate-density 654,
  test-tmb-examples 34. `dev/ciharden-out/` deleted by the driver.
- R CMD check --as-cran of frmtmb (`dev/compoisk-check/frmtmb/`):
  "Status: 1 NOTE", the NOTE "Skipping checking math rendering: package
  'V8' unavailable". Tests OK (70 min), vignettes OK. frmtmb.sample's
  code is unchanged, so it was not checked.
- Phase 0 on the final build: the accuracy table's mode form is as
  above to every digit (`acc-after.txt` before it was overwritten by
  final2). It found a defect in the mean form, below. The fits print
  the same estimates, z, se_ratio and log-likelihood differences as the
  first run; the window probe the same errors (frmtmb within 1.1e-13).
  Timings in phase 0 ran beside a second R process and other lanes: the
  same brms-parity fit took 5.08 s there against 1.48 s in the first
  run, so phase 0's times are about 3 times load.

### A third mean-form defect, fixed after the final driver

At a small mean and a tiny `nu` the solved mode `exp(llam / nu)`
underflows to 0 below `llam / nu = -745` (mean 0.1 at nu 1e-4 has
`log mode = -745.1`), and `dpois(j, 0)` is a point mass at 0: the sum
read `E[Y] = 0`, the solve stopped at a wrong rate, and the accuracy
table on the final build had log mass errors up to 2.54 (mean 0.1,
nu 1e-4) and non-finite derivatives at 6 well-conditioned points
(`acc2.txt`, `dbg5`). `cmp_lw()` now writes the log weight out below a
mode of 1, where `j log(lambda)` and `-nu lgamma(j + 1)` have one sign
and do not cancel, and keeps `dpois()` at and above it. The rerun is
`dev/compoisk-final2-driver.sh` (PENDING): install, `dbg5`, the
accuracy table, the files that read a COM-Poisson family, OpenBLAS,
R CMD check.

## Thresholds and routes before the fix round (superseded below)

Values (each decides a result):

1. `tol = 2^-60` (`cmp_sums()`, `cmp_reach()`): a sum stops where the
   geometric bound of the omitted weights is below `2^-60` of the
   range's largest weight, times `(1 + (|J - s| + 1/(1 - r))/den)^4`
   for the derivatives' fourth moments (`den` = 1 + the Gaussian sd at
   the mode for the piece that starts at the mode, else 1). Proved for
   the value (ratios fall away from the mode); the moment factor is a
   heuristic. Measured: log Z within 1.4e-14 relative, gradient 1.0e-13,
   Hessian 1.6e-12 against Rmpfr on 210 points; third derivatives
   against central differences in test-com-poisson.R.
2. `cap = 2^24` terms per row and a mode above `1e9`: `NaN`. The widest
   grid point summed has 1.0e5 terms in the reference's range (mu 1,
   shape 1e-4; 104224) and the lane's sum gets it within 64 eps; mu
   1e4, shape 1e-4 (4.0e5 terms) was not in the reference. Not a route
   between two methods: past it there is no value.
3. `cmp_lw()`: the written-out log weight below a mode of 1,
   `nu dpois()` at and above. The same quantity either way; the switch
   point is where the written-out form stops being free of
   cancellation. Measured: the table's mode-form points at mu 0.001 to
   0.5 and 1 and above, both sides (PENDING the final2 rerun for the
   mean form).
4. `chunk = 2^21` terms: memory only; rows are never split across
   chunks, so the sums do not depend on it.

Routes that change only the time, never the value:

5. `cmp_reach()`'s 12 Newton steps toward the count where the weight
   falls to `tol`: a start; the bound check after them pushes out until
   the bound holds.
6. `cmp_solve()`: step limit `max(nu, 1/2)`, the bracket, stop at a
   step or bracket below `1e-12 * max(1, |llam|)` or `f == 0`, 500 steps
   then `NaN`, first guess by three regimes, warm start on rows whose
   `log mean` moved under 0.5 and `nu` under a factor `e^0.5`. The
   bracket makes the root independent of the guess; the stop leaves an
   error about the square of the last step. Measured: well-conditioned
   mean-form log mass within 3.4e-11 (lane build before the underflow
   fix; PENDING final2). Ill-conditioned points (`Var/E < 1e-8`, 6 of
   210) are fixed only to the precision of the mean, inherent.
7. `cmp_level()`'s orders (as many as the last 8 calls asked, at least
   `k + 1`), the 4-entry cache keyed by `identical(x)`, and the solve's
   cache: objectives equal to 10 digits with and without
   (`prof3.txt`, `prof4.txt`).

Removed: `compois_cdf_sum()`'s three smooth switches (window remainder
below 1e-14 of the mass, survivor below 1e-3, `log F` between log 0.4
and log 0.6) and its window of `40 sqrt(max(q))` capped at 4000.

Test tolerances added or changed: log mass within `64 eps |log Z|` of a
double-precision sum (Laplace region, the step at mu = 100 over 20
points `2e-15 k` apart at shapes 3 and 50, mu 1 shape 1e-4); gradient
1e-10 and Hessian 1e-9 relative to the double-precision cumulants;
third derivatives 1e-5 relative to central differences at a step of
`1e-5 max(|v|, 1)`; CDF and survivor 1e-10 (were 1e-7 and 1e-8 where
they read TMB's constant).

## Versions at consolidation

frmtmb: minor bump recommended (the log-likelihood of COM-Poisson fits
changes in TMB's Laplace region and past its 1e4-term limit; one
BREAKING bullet: `NaN` past `2^24` terms). No extension changes:
frmtmb.sample's code and tests are untouched (its COM-Poisson code is
the prior-class mapping, which reads no constant), so no extension
version or floor moves for this lane. No new dependency.

## Fix round (review `dev/reviews/2026-12-06-compoisk.md`)

- HIGH-1 (dense random-effects Hessian): each row is now its own atomic
  node, and the engine is a per-row one (`cmp_row()`, terms in blocks of
  2^16). Review probe rv-2 on the fixed build (`compoisk-out/rv2-fix.txt`):
  nnz 20 and 150 at q 20 and 150, both families, as on rellib-r27; the
  log-likelihoods equal the base's to the printed 8 digits. Per-row
  engine against the batched one on 400 random rows (seed 9,
  `cmp-engines.txt`): values within 5.6e-15 relative; derivatives of
  orders 1, 2, 3, 4 within 1.1e-14, 2.9e-14, 1.8e-12, 3.6e-9 of the
  whole distribution's cumulant scale (order 4 is the cancellation of
  `mu4 - 3 mu2^2` in both).
- The cache is a slot per node id (data in the node's input), checked
  with `identical()`; a string key from `sprintf("%a")` took 35 to 63
  percent of the profile (`prof5.txt`).
- MEDIUM-1: the solve always starts from the same guess (no warm
  start); the purity test fails on the pre-fix code (`prefix-v1.txt`:
  "fn, nu 400" and "gr, nu 400" not identical) and passes now.
- MEDIUM-2: `cmp_solve1()` is `NaN` (with a warning that names the
  limit) for a mean above `1e9 - (1 - 1/nu)/2 - 1`; counts of 1e9 or
  more are refused before a fit, by name, in both families.
- MEDIUM-3: one row at mu 1e4, nu 3e-6, order 4: 4.1 s, peak 64 MB
  (was 4.9 s, 1816 MB; `mem-quick`).
- MEDIUM-4: tests added; seen failing on rellib-r27 (`tb2/`) or on the
  pre-fix code reconstructed from `dev/compoisk-engine-v1.R`
  (`prefix-v1.txt`, `prefix-lw.txt`).
- Cost: the per-row nodes cost more where the rows are cheap. Interleaved
  cost table running (`dev/compoisk-cost-driver.sh`, `cost2-a.txt`,
  `cost2-b.txt`); first lines: mean 20 com_poisson plain fit 0.25 s
  before, 2.06 s after; censored 0.97 s, 2.09 s.

### Interleaved cost table (fix round; `dev/compoisk-cost-driver.sh`, `dev/compoisk-costtab.R`)

Each case one R process per arm, base then per-row build, back to back;
two queues at once on the shared machine. Fit seconds (one fit), 5
objectives at new points, random-effects Hessian nonzeros base/after,
and the lane's log-likelihood minus the base's at each one's fit.

```text
    case      family  form fit_base fit_rows  ratio fn5_base fn5_rows       nnz
      20 com_poisson plain     0.25     2.06   8.24     0.02     0.26     NA/NA
      20 com_poisson  cens     0.97     2.09   2.15     0.03     0.23     NA/NA
      20 com_poisson    re     6.53    18.00   2.76     0.22     1.07     20/20
  lap150 com_poisson plain     0.14     3.42  24.43     0.03     0.35     NA/NA
  obs500 com_poisson    re     3.42    24.94   7.29     0.16     1.32   500/500
      20     compois plain     2.66     7.67   2.88     0.03     0.38     NA/NA
      20     compois  cens     4.70     7.96   1.69     0.06     0.43     NA/NA
      20     compois    re   112.30    56.71   0.50     1.24     2.83     20/20
  lap150     compois plain     0.84    11.65  13.87     0.10     0.54     NA/NA
  obs500     compois    re    55.92    63.75   1.14     0.78     3.64   500/500
    3000 com_poisson plain    28.11    60.05   2.14     0.00     0.95     NA/NA
    3000 com_poisson  cens    62.17    56.53   0.91     0.70     0.86     NA/NA
    3000 com_poisson    re     0.31    52.52 169.42     0.05     4.75     20/20
 obs1500 com_poisson    re     9.19    60.44   6.58     0.47     5.14 1500/1500
    3000     compois plain   288.81   169.76   0.59     0.01     1.81     NA/NA
    3000     compois  cens   372.17   226.52   0.61     0.77     1.74     NA/NA
    3000     compois    re     4.98   170.87  34.31     0.16    15.58     20/20
 obs1500     compois    re   162.99   196.62   1.21     2.79    12.17 1500/1500
 logLik_diff
   -4.00e-10
   -3.00e-10
   -8.00e-10
    1.82e-04
   -1.00e-10
   -5.00e-10
   -3.00e-10
    3.00e-10
    1.82e-04
    0.00e+00
   -5.68e-08
   -7.40e-09
    9.49e-07
   -1.30e-09
   -5.69e-08
   -7.30e-09
    9.49e-07
   -1.00e-09
```

Split of one objective, com_poisson plain, 400 rows (`dev/compoisk-split.R`,
`dev/compoisk-bench2.R`):

```text
mean 20, 400 rows: (a) new point 51.5 ms; (b) cache hits 0.0 ms; (c) sums in a loop 73.8 ms; (d) one-term rows 42.3 ms; (e) batched engine 34.2 ms
mean 3000, 400 rows: (a) new point 265.0 ms; (b) cache hits 0.0 ms; (c) sums in a loop 294.3 ms; (d) one-term rows 47.7 ms; (e) batched engine 617.5 ms
400 one-row ADjoint nodes with f the identity: 0.20 ms a forward pass (0.04 ms as plain exp() terms)
```

(b) is 0.0 because RTMB does not re-evaluate at the same point, so it
is not a measure of the callbacks; bench2 is.

User decisions: 2026-12-05, accept the exact sums at their measured cost;
2026-12-06, ship one ADjoint node per row and accept the interleaved
table above; file compiled sums (options A and B) MEDIUM for the next
round (done: `dev/test-backlog.md`, "From lane compoisk").

## Final3 (`dev/compoisk-final3-driver.sh`, 2026-12-06 13:54 to 19:45)

Log `dev/compoisk-out/final3-driver.txt`.

- OpenBLAS 0.3.26 and 0.3.32 with LAPACK (`ob3-*/summary.txt`): 15 of
  15 each, every file fail=0 err=0 skip=0 warn=0:
  test-com-poisson.R 141, test-compois.R 89, test-cdfs.R 243, test-cens-windows.R 38, test-simulate-density.R 654, test-families.R 252, test-nl-family.R 339, test-brms-families.R 1326, test-hurdle-nb-zoib.R 89, test-tmb-examples.R 34, test-compat.R 898, test-registry-helper.R 10, test-default-priors-dpar.R 72, test-family.R 61, test-latres-brms.R 281.
- Every test file, one process each, gated (`all3/summary.txt`): 579 of
  579; every file fail=0 err=0 warn=0 except test-codemeta.R fail=1
  (codemeta.json 0.87.0 against DESCRIPTION 0.87.1, pre-existing). Skips
  only in the opt-in tiers (scale, drmTMB agreement, fuzz). frmtmb from
  `wt-compoisk-lib` in all 579 logs (and in the 30 OpenBLAS logs).
- Sessions (`dev/release/compoisk-suite3.log`): 27 of 27; fail 0
  everywhere except frmtmb's three sessions, fail=1 each, test-codemeta.R;
  warn 0; no untagged LEAK line.
- R CMD check --as-cran of frmtmb: "Status: 1 NOTE", the V8
  math-rendering NOTE. After it, two edits with no code: the cap
  sentence of `?frmtmb-families` and NEWS (below; roxygenised, Rd
  rendered and `tools::checkRd()` clean, `rdcheck.txt`) and the name of
  one test ("... does not depend on earlier evaluations", for 80
  columns), and the line endings of `R/families.R` set back to main's LF.
- Accuracy table on the final build (`acc-after-final3.txt`,
  `acc2-final3.txt`): mode form log Z relative within 1.4e-14 (absolute
  9.31e-9 at log Z near 1e7), log mass 1.87e-12, log F 1.90e-12, log S
  2.46e-12, gradient 5.0e-14, Hessian 1.35e-12, third derivatives finite
  at 210 of 210. Mean form well conditioned: log mass 3.43e-11, log F
  5.77e-12, log S 3.43e-11; ill conditioned (6 points): 0.165;
  derivatives not finite only at (1, 1000), ill conditioned.
- One broad row (`mem-final3.txt`): mu 1e4, nu 1e-5, 3e-6, 1e-6 at
  order 4: 0.6, 4.3, 10.3 s, peak 64 to 67 MB; nu 1e-7 is past the cap
  (NaN, limit TRUE, at once). The Rd and NEWS said "below about 1e-8"
  until this run; they now say 1e-7 is past it and 1e-6 is not.
- The review's scripts, lane arm (`rvfix/`): rv2 nnz 20 and 150 at q 20
  and 150, both families, log-likelihoods equal to the review's base;
  rv6 nnz 500 and 1500; rv4 (brms against frmtmb) as the review's; rv8
  (frmtmb.sample tmbstan, both families) done; rv5 one row at mu 1e4,
  nu 3e-6, order 4: 3.9 s, 78 MB; rv9: `cmp_solve(log(2e9), 1)` NaN at
  once with the limit warning, and the fit stops at the count check.
  rv1, rv1b, rv3 and rv7 stop where they call arguments the fix removed
  (`tol =` of the old batched engine, `start =` of the warm start);
  rv3's row-order check before that point: logLik 9.6e-12, parameters
  6.1e-14.

## Thresholds and routes in the change (final; supersedes the earlier list)

Values (each decides a result):

1. `tol = 2^-60` (`cmp_row()`, `cmp_reach()`): a sum stops where the
   geometric bound of the omitted weights is below `2^-60` of the
   range's largest weight, times `(1 + (|J - s| + 1/(1 - r))/den)^4`
   for the fourth moments (`den` = 1 + the Gaussian sd at the mode for
   the piece that starts there, else 1). Proved for the value; the
   moment factor is a heuristic. Measured: log Z 1.4e-14 relative,
   gradient 5.0e-14, Hessian 1.35e-12 against Rmpfr (210 points); the
   review tightened `tol` to 2^-120 on 320 points and moved no value
   and derivative orders 1 to 4 by at most 1.2e-19, 3.7e-18, 8.1e-17,
   1.4e-15 of the largest entry (rv-1, rv-1b).
2. `cap = 2^24` terms a row, and a mode above 1e9: `NaN` with a warning
   that names the limit; no value past it. mu 1e4: nu 1e-6 sums (10.3 s
   at order 4), nu 1e-7 is past the cap (`mem-final3.txt`).
3. `cmp_lw()` at a mode of 1: written out below, `nu * dpois()` at and
   above; the same quantity, switched where the written-out form stops
   being free of cancellation and before `exp(log mode)` underflows. The
   review measured the jump across mu = 1 at 1 to 64 ulps as the size
   of a one-sided step (4.4e-16 in value at nu 1).
4. `cmp_mean_limit(nu) = 1e9 - (1 - 1/nu)/2 - 1`: the mean form's
   largest mean; past it `NaN` with the limit warning. The mean at a
   mode of 1e9 is `1e9 - (1 - 1/nu)/2` to about 1e-9 (Gaunt et al.
   2019); one count of margin keeps the solved mode below 1e9.
5. Counts of 1e9 or more are refused before a fit (`cmp_valid_y()`).
6. A count bound that is not a whole number: `q` read as `floor(q)`;
   a mass at a non-integer count is 0 with one warning per call.

Routes that change only the time, never the value:

7. `block = 2^16` terms at a time: memory only (one row at nu 1e-6:
   67 MB); the sums over blocks are the same sums.
8. `cmp_reach()`'s Newton steps (at most 30, stop at a change below
   0.5): a start; the bound check after them pushes out until the bound
   holds.
9. `cmp_solve1()`: always the same first guess (three regimes), a
   bracket of the root, Newton steps held to `max(nu, 1/2)`, stop at a
   step or bracket below `1e-12 max(1, |llam|)` or `f == 0`, 500 steps
   then `NaN`. A function of `(lmean, nu)` alone: the purity test
   evaluates in two orders and gets bitwise-equal objective and
   gradient. Ill-conditioned points (6 of 210) are fixed only to the
   precision of the mean.
10. The cache: one slot per atomic node, keyed by an id the node carries
    as data and checked with `identical()` against the input; ids wrap
    at 2e5 and the slots are emptied then. `cmp_level()` computes as
    many derivative orders as any call asked for in the last 1e5 calls.

## Versions at consolidation (final)

frmtmb: minor bump recommended (COM-Poisson log-likelihoods change by
RTMB's error in its Laplace region and past its term limit; one
BREAKING bullet: `NaN` past the limits, counts of 1e9 refused). No
extension changes: frmtmb.sample's COM-Poisson code is the prior-class
mapping, untouched; no extension version or floor moves. No new
dependency. `dev/upstream-bugs.md`: TMB-8, TMB-9 updated, brms-68 new
(renumbered from 67, which port224 took).

## Commit message

```text
frmtmb: exact COM-Poisson sums replace RTMB's constant and window

Both COM-Poisson families (compois(), the mean form, and
brmsfamily("com_poisson"), brms 2.24.0's mode form) now compute their
log mass, log CDF and log survivor, and the mean form's rate, as
frmtmb's own sums over the counts (R/families-compois.R), instead of
RTMB::dcompois(), dcompois2() and a windowed CDF.

Defect 1, the normalizing constant. TMB 1.9.25's compois_calc_logZ()
is a Laplace approximation where mode > 100, mode * nu > 200 and
nu < 2 mode. Against Rmpfr at 128 bits on 210 points (mu 1e-3 to 1e4,
shape 1e-4 to 1000, plus both sides of every region edge) it was up to
1.050e-4 too large on the log scale (mu 101, shape 202 - 1e-9; the
0.87.0 record's 1.94e-6 was the worst on a smaller grid), and it
stepped by 9.15e-7 where mu crosses 100 at shape 3. Its series stops
at 1e4 terms per side: log Z 9.36e-2 short at mu 1000, shape 1e-4,
1.94e-4 at mu 1, shape 1e-4. Now each sum runs out from its largest
term until a geometric bound puts the rest below 2^-60 of it (times a
fourth-moment factor), up to 2^24 terms a row, in blocks of 2^16 so
memory stays flat (67 MB at mu 1e4, nu 1e-6). The terms are
nu * dpois(j, mu, log = TRUE) at a mode of 1 or more and written out
below it, where exp(log mode) underflows (a mean of 0.1 at nu 1e-4).
Derivatives are the cumulants of the same sums, through
RTMB::ADjoint() atomics chained by order: exact to the fourth order
for com_poisson, the third for compois(). Each row is its own node, so
random effects keep the Hessian sparsity of 0.87.1 (20, 150, 500 and
1500 nonzeros at q = 20, 150, 500, 1500; one node over all rows made
it q (q + 1) / 2).

Measured, final build: com_poisson log Z within 1.4e-14 relative; log
mass, log F and log S within 2.46e-12; gradient 5.0e-14 and Hessian
1.35e-12 of the Rmpfr cumulants; third derivatives finite at 210 of
210. compois(): log mass, log F, log S within 3.43e-11 where
Var(Y) / E[Y] >= 1e-8; at the 6 points below (large nu, mean near a
whole number) the mean fixes the rate only to double precision, the
log mass of counts away from the mean is up to 0.165 off, and at mean
1, nu 1000 the derivatives in the mean overflow. brms 2.24.0's own
constant is up to 1.07e-7 off (mu 7.5e5, shape 328, where frmtmb is
within 4.4e-12), so frmtmb agrees with brms to brms's error.

Effect on fits: a com_poisson fit of 400 counts at mode 150, shape 3
(seed 88) now has brms 2.24.0's log-likelihood to 6.3e-11 (was
1.819e-4 off). compois() there now differs from glmmTMB 1.1.15.2 by
1.819e-4, the error of glmmTMB's (TMB's) constant. The fits 0.87.0
measured outside that region are unchanged: com_poisson against brms
2.24.0 (n 400, seed 20261203; z 0.0754, 0.0182, 0.1755, 0.0099),
compois against glmmTMB (n 600, seed 11; logLik difference 8.36e-10).
Elsewhere a row's log-likelihood changes by RTMB's error: up to
1.05e-4 in its Laplace region, 9.4e-2 past its term limit.

Defect 2, the survivor's window: 40 sqrt(max(q)) terms, at most 4000,
sized by the largest count of the call, plus a geometric bound; log S
7.0e-2 off at mu 1e5, shape 0.002, 5 sd above the mode. Each tail is
now summed over its own counts to its own bound per row: within
1.1e-13. A fractional bound is read as floor(q).

Defect 3, compois()'s rate solve: TMB's calc_loglambda() stopped with
"Maximum number of iterations exceeded" at mean 0.001 and 0.1, nu near
200, its log mass up to 199 off. frmtmb's solve brackets the root and
always starts from the same guess, so the objective is a function of
its arguments alone (bitwise-equal objective and gradient in either
order of evaluation; a warm start moved it by up to 108 nats where
the mean is flat in the rate).

BREAKING: a row past the sums' limit (a mode above 1e9, or more than
2^24 terms: at mode 1e4, nu 1e-7 is past it and 1e-6 is not) has a
log-likelihood of NaN with a warning that names the limit, where RTMB
returned a value cut short; counts of 1e9 or more are refused before a
fit, by name.

Cost, user decisions of 2026-12-05 and 2026-12-06: the exact sums are
accepted at their measured cost, one node per row ships, and compiled
sums (an Rcpp engine behind the same nodes, or an elementwise TMB
atomic) are filed MEDIUM for the next round. Each row costs about 105
microseconds of fixed R work per evaluation plus its terms (the sums
are 40 percent of an objective at mean 20 and 84 percent at mean 3000;
the callbacks under 1 percent). Fit seconds, 0.87.1 -> this build,
each case's arms back to back (n 400, seed 31, nu 0.5 unless said):
com_poisson / compois, mean 20 plain 0.25 -> 2.06 / 2.66 -> 7.67;
censored 0.97 -> 2.09 / 4.70 -> 7.96; 20-level random intercept
6.53 -> 18.00 / 112.3 -> 56.7; observation-level intercept (seed 808,
nu 1.5) at 500 rows 3.42 -> 24.94 / 55.9 -> 63.8 and at 1500 rows
9.19 -> 60.44 / 163.0 -> 196.6; mode 150, nu 3 (seed 88) 0.14 -> 3.42
/ 0.84 -> 11.65; mean 3000 plain 28.1 -> 60.1 / 288.8 -> 169.8;
censored 62.2 -> 56.5 / 372.2 -> 226.5; random intercept
0.31 -> 52.5 / 4.98 -> 170.9. Log-likelihoods agree with 0.87.1's to
2e-9 except in RTMB's Laplace region, where they differ by its error
(1.82e-4, 9.5e-7, 5.7e-8, 7.4e-9): the correction. ?frmtmb-families
and NEWS state the cost.

Tests: test-com-poisson.R and test-compois.R pin the Laplace-region
log mass, the step at mu = 100 at 40 ulp-perturbed points, the broad
case, the cumulant derivatives, the per-row survivor, the mean form in
the Laplace region, NaN past both limits and the fit's refusal, the
underflow case, the bracketed solve, the sparse Hessian and the
history-free objective. On rellib-r27 (0.87.1) they fail 56 and 9
times; the three that 0.87.1 passes (sparsity, history, underflow)
fail on the lane's code before the fix round.

Validated: 579 of 579 test files of core and the eight extensions, one
process each, gated, fail 0 except the pre-existing test-codemeta.R;
27 of 27 sessions, no untagged leak; the 15 COM-Poisson files under
OpenBLAS 0.3.26 and 0.3.32 with LAPACK, fail 0; R CMD check --as-cran
of frmtmb, 1 NOTE (V8).
```
