# Lane compois (round of 2026-12-03): findings

Base 51f65ffe (frmtmb 0.86.0). brms 2.24.0 NEWS items #1927 and #1938.
"Before" is `rellib-r25` with brms 2.24.0 from `uplib-r87`; "after" is
the lane library `wt-compois-lib` (core and frmtmb.sample from this
worktree) with the same brms. The arms are set by `dev/compois-libs.R`
(`COMPOIS_ARM`). Logs are in `dev/compois-out/` (gitignored); every
number below is pasted from them. Scripts are `dev/compois-*.R`.

Status: done. Items 1 to 3, the user's two naming decisions, suites,
sessions, OpenBLAS and R CMD check are recorded below.

**Final naming (user decision of 2026-12-04, second).** `compois()` is
the MEAN form, as in 0.86.0 and glmmTMB (`RTMB::dcompois2()`, `mu` the
mean, dispersion `nu`). brms 2.24.0's mode form is a family of its own,
named `com_poisson`, reached only the brms way: `family = "com_poisson"`,
`brmsfamily("com_poisson")` or a brms family object, with brms's `mu`,
`shape` and links; it has no constructor. `compois2()` existed for one
pass and is gone. Wherever the sections below (written before the
rename) say `compois()` for the mode form, read `com_poisson`; where
they say `compois2()`, read `compois()`. The probes `dev/compois-probe1`
to `-probe11` ran on the builds of their time, and their numbers stand:
the code that computes each family moved name, not body (one exception:
`compois_cdf_log()` became `com_poisson_cdf_log()`, and the mean form's
CDF took the name `compois_cdf_log()`).

## Summary

| item | verdict | before (0.86.0) | after |
|---|---|---|---|
| 1, #1927 parameterization | fixed, BREAKING | frmtmb's `mu` was the MEAN (`RTMB::dcompois2()`), dpar `nu`; log density off brms 2.24.0's by up to 15.85, mean by a factor up to 4.37 | mode parameterization (`RTMB::dcompois()`), dpar `shape`; log density within 9.2e-7 of brms's, mean within 1.4e-14 relative |
| 2, #1938 numerics | fixed where frmtmb differed; two upstream limits filed | CDF and survivor in the mean parameterization; survivor 7e-4 off where the normalizer is a Laplace approximation | CDF and survivor within 1e-12 of the reference outside RTMB's Laplace region, survivor within 2.0e-5 relative inside it |
| 3, parity | fixed | `shape ~ x` refused; `link_shape` of a brms family dropped; `nu ~ x` fit 2.07 and 3.08 posterior sd off brms on mu | `shape ~ x` fits within 0.18 posterior sd of brms 2.24.0, SE / sd 0.983 to 1.000 |

Bump: minor (BREAKING: `brmsfamily("com_poisson")`, `family =
"com_poisson"` and a brms com_poisson object gave 0.86.0's `compois()`,
the mean form with `nu`, and now give brms's mode form with `shape`;
`compois()` itself fits what it fitted in 0.86.0). Floor: brms
(>= 2.24.0) is NOT needed by the package or by the tests; the one
test that reads brms's family object needs any brms. No new
dependency.

## Item 1: which parameterization, and whether the pieces agree

### brms 2.24.0

The Stan side (`inst/chunks/fun_com_poisson.stan`) and the R side
(`brms:::dcom_poisson()`) are both the mode parameterization,
`p(y) propto (mu^y / y!)^shape`. Measured with brms 2.24.0's Stan
functions exposed through `rstan::expose_stan_functions()` (compiled in
34.8 s), against its R side and a long-series reference
(`dev/compois-probe2.R`, `dev/compois-out/probe2-before.txt`):

```text
mu 3 nu 2: max|stan - R| lpmf 0.00e+00, lcdf 4.49e-20, lccdf 1.07e-14; max|stan - exact| lpmf 6.57e-14
mu 3 nu 0.3: max|stan - R| lpmf 0.00e+00, lcdf 2.22e-16, lccdf 2.22e-15; max|stan - exact| lpmf 4.04e-14
mu 20 nu 3: max|stan - R| lpmf 4.26e-14, lcdf 1.22e-14, lccdf 2.13e-14; max|stan - exact| lpmf 1.21e-13
mu 200 nu 3: max|stan - R| lpmf 0.00e+00, lcdf 2.87e-13, lccdf 6.82e-13; max|stan - exact| lpmf 1.14e-13
mu 700 nu 0.3: max|stan - R| lpmf 5.40e-13, lcdf 1.42e-13, lccdf 5.12e-13; max|stan - exact| lpmf 2.99e-11
mu 100 nu 3: max|stan - R| lpmf 0.00e+00, lcdf 1.78e-13, lccdf 3.41e-13; max|stan - exact| lpmf 3.41e-13
mu 0.5 nu 0.3: max|stan - R| lpmf 0.00e+00, lcdf 1.39e-16, lccdf 4.44e-16; max|stan - exact| lpmf 1.42e-14
```

brms 2.24.0's own normalizer is within 1.455e-10 of the long series on
the dense grid of `dev/compois-probe2.R` (mu 90 to 3000, shape 0.21
to 50).

### frmtmb 0.86.0

frmtmb never had brms 2.23.0's bug (Stan in one parameterization, R in
another): its density, CDF, mean and draws were all one
parameterization, the MEAN one (`RTMB::dcompois2()`), self-consistent.
That was a third parameterization, documented as a difference from
brms (decision R6 of `dev/remeasure-findings.md`, taken while brms
disagreed with itself). With brms 2.24.0 consistent in the mode
parameterization, the project tiebreaker (match brms unless brms is
clearly wrong) selects brms's. Measured on 0.86.0
(`dev/compois-probe1.R`, `probe1-before.txt`; `dev/compois-probe4.R`,
`probe4-before.txt`):

```text
mu 3 nu 2: mass 1.000000000000  mean of frmtmb pmf 3.00000000  mean_fn 3.00000000  mode-param mean 2.73707791  brms mean 2.73707791
mu 3 nu 0.3: mass 1.000000000000  mean of frmtmb pmf 3.00000000  mean_fn 3.00000000  mode-param mean 4.29854042  brms mean 4.29854042
mu 20 nu 3: mass 1.000000000000  mean of frmtmb pmf 20.00000000  mean_fn 20.00000000  mode-param mean 19.66478344  brms mean 19.66478344
max |lpdf - ref| 1.585e+01; max |lpdf - brms| 1.585e+01
max |mean/ref - 1| 3.370e+00; max |mean/brms - 1| 3.370e+00
mu 3 shape 2: draw mean 2.9965 ref 2.7371 z 94.45 | var 1.6332 ref 1.5084
mu 3 shape 0.3: draw mean 3.0014 ref 4.2985 z -181.92 | var 6.3253 ref 10.1678
mu 0.5 shape 0.3: draw mean 0.4984 ref 1.4732 z -276.36 | var 0.6356 ref 2.4885
```

The grid is the brief's: shape 0.3, 1, 3 and mu 0.5, 1, 2, 5, 10, 20,
50, 100, 150, 200, 700, 1000 (36 points; "ref" is the mode
parameterization summed over a support of at least 2000 counts, checked
against Rmpfr at 200 bits to 1.1e-13 in log Z). Two more 0.86.0 defects
of the same family, both from the dpar name: `brmsfamily("com_poisson",
link_shape = "identity")` from brms came back with a log link on the
dispersion, silently, and `bf(y ~ x, shape ~ x)` was refused ("dpar(s)
not available for family 'compois': shape (available: nu)").

### Change

- `fam_compois()` (`R/families.R`): dpars `mu` and `shape`, density
  `RTMB::dcompois(y, mu, shape)`, which is TMB's mode parameterization
  (`dcompois(x, mode, nu)`, `loglambda = nu * log(mode)`).
- `post$mean_fn` is `compois_mean()`, brms 2.24.0's rule: Gaunt et
  al.'s expansion where `mu * shape >= 200` and `mu / shape >= 50`, the
  sum outward from the mode with geometric bounds elsewhere
  (`compois_sum_mean()`). `NaN` off the support, without a warning.
- `sim` draws from the defining weights (`compois_probs()`); the mean
  solve (`compois_loglambda()`) is gone.
- `compois_cdf_log()` (`R/families-cdf.R`) reads `RTMB::dcompois()` and
  `log(lambda) = shape * log(mu)`; see item 2 for its other change.
- `compois(link, link_shape)`; `brmsfamily("com_poisson")` and a brms
  family object carry `link_shape` now. frmtmb.sample's special case
  that mapped `nu` to brms's prior class `shape` is removed
  (`brms_dpar_class()`), since the name is brms's now.

After (`probe4-after.txt`, the same 36 points):

```text
max |lpdf - ref| 9.152e-07; max |lpdf - brms| 9.152e-07
max |mean/ref - 1| 5.649e-13; max |mean/brms - 1| 1.421e-14
mu 3 shape 2: draw mean 2.7362 ref 2.7371 z -0.30 | var 1.5060 ref 1.5084
mu 3 shape 0.3: draw mean 4.2992 ref 4.2985 z 0.09 | var 10.1194 ref 10.1678
mu 20 shape 3: draw mean 19.6580 ref 19.6648 z -1.17 | var 6.6827 ref 6.6673
mu 0.5 shape 0.3: draw mean 1.4725 ref 1.4732 z -0.20 | var 2.4688 ref 2.4885
```

(2e5 draws each, seed 20261203.) The 9.152e-7 is at mu 100, shape 3:
RTMB's normalizer, below.

## Item 2: numerical consistency (#1938)

### The normalizer: RTMB's, with two limits (filed upstream)

The tape density must be TMB's atomic `compois_calc_logZ()`: its loop
lengths are decided at run time and it has derivatives of every order,
which a tape-built sum cannot have. Two limits, both in TMB 1.9.25's
`tiny_ad/compois/compois.hpp`:

1. Where `mu > 100`, `mu * shape > 200` and `shape < 2 * mu` it is a
   Laplace approximation, too large by up to 1.94e-6 on the log scale
   (mu 100.5, shape 50), and it jumps by 9.15e-7 at mu = 100 for
   shape 3 (`dev/compois-probe3.R`, `probe3.txt`):

   ```text
   TMB  max |err| inside its Laplace region: 1.938e-06 (at mu 100.5 nu 50)
   brms max |err| anywhere: 1.455e-10
   mu 99.9999999990: logZ TMB - reference -9.663e-13
   mu 100.0000000010: logZ TMB - reference 9.152e-07
   ```

   The gradient there is within 1.2e-8 relative of the reference's
   Richardson differences, and the Hessian is finite at all 8 points
   probed (`probe3.txt`). 0.86.0 had the same constant (through
   `dcompois2()`).
2. Its series stops at 1e4 terms on each side of the mode, so a very
   broad distribution is cut short: at mu = 1, shape = 1e-4 (brms
   2.24.0's "broad distributions beyond the old work limit" case) log Z
   is 1.94e-4 too small (`dev/compois-probe6.R`, `probe6-after.txt`).
   brms 2.24.0 raised its own limit to 1e5 for this case.

Both are recorded in `dev/upstream-bugs.md` (TMB) and documented in
`?frmtmb-families`. Neither is fixed here: a tape-safe replacement
needs an atomic with higher derivatives, which RTMB's R-level tools do
not give.

### Mean

`compois_mean()` against the reference and brms 2.24.0 at the 36 grid
points: 5.6e-13 and 1.4e-14 relative (above). At brms's own cases
(tests.com_poisson.R, including mu = 1, shape = 1e-4, the switch
boundaries at 1 +- 1e-8): within 1.4e-12 (`probe6-after.txt`).

### CDF and survivor

0.86.0's CDF was mean-parameterized like the rest. Moving it to
`RTMB::dcompois()` exposed one more error: the survivor is the
complement of the summed CDF until it falls below 1e-3, and the
complement magnifies the normalizer's error by F / S. At mu 100,
shape 3, q 117 (S = 1.28e-3) log S was 7.1e-4 off (`probe5`, first
run). The fix: where the window of 100 terms above q holds all but
1e-14 of the upper mass, F and S are the two sums' shares of their
total, from which RTMB's constant cancels; elsewhere the old blend. The
CDF still mirrors the survivor in the upper tail, which a window in
that tail reads (a trunc(6, 8) row at mu 2, shape 30 read +596.7 for 0
when it did not, in the first form of this change).

After (`probe4-after.txt`, relative where |ref| > 1):

```text
max CDF err frmtmb: lF 2.343e-07 lS 2.015e-05 | brms: lF 3.041e-11 lS 3.029e-11
identical lF: TRUE  lS: TRUE
brms pcom_poisson recycled - frmtmb: 1.51e-14 2.78e-14 2.33e-22 2.84e-59
below the support (q = -1): lF -Inf  lS 0
```

The remaining 2.0e-5 (1.27e-4 absolute in log S) is at mu 700,
shape 0.3, q 845: a distribution with sd 48 that the 100-term window
does not cover, in RTMB's Laplace region, where the complement still
magnifies the constant's 2.3e-7. Outside RTMB's Laplace region the
worst is 3.2e-10 (mu 200, shape 0.3). Not fixed: covering it needs a
window of about 8 sd, a parameter, and the window's length is fixed at
taping. (Superseded: the review found the same error outside the Laplace
region, 9.9e-3 at mu 3000, shape 0.05, caused by the window and its
geometric bound, not by the complement; fix round 1 fixes it.)

### brms 2.24.0's new tests.com_poisson.R, answered by frmtmb

`dev/compois-probe6.R` runs its blocks against frmtmb through the bin-2P
adapter (`dev/brmsport-bin2-adapters.R`, which `row_lpdf()` backs):

- 'normalization, moments and tails' and 'hybrid at its switching
  boundaries': log Z, mean, log F and log S at the 18 cases within
  2.6e-8 except RTMB's two limits above (Laplace region: up to 5.1e-7
  in log Z; mu 1, shape 1e-4: 1.94e-4).
- the far tail `pcom_poisson(5, 2, 30, FALSE, TRUE)`: -94.0986090649,
  equal to brms and the reference to 10 digits; trunc(lb = 6, ub = 8)
  there: 0.0000000000 (0.86.0: -0.0000000000).
- 'log_lik applies censoring, truncation, and weights': equal to the
  reference for every row except three kinds, all the truncation
  composition that lane trunc owns, not com_poisson's:
  - a right-censored row under an upper bound: frmtmb scores
    P(1 < Y <= 5) / P(Y <= 5), brms P(Y > 1) / P(Y <= 5)
    (-6.917642000960 against -6.917638947931); frm_compat() states
    this composition.
  - a left-censored row under a lower bound: frmtmb scores
    P(lb <= Y <= y) / P(lb <= Y), brms P(Y <= y) / P(lb <= Y). At
    mu 0.8, shape 2, y 5, lb 2: frmtmb -1.2e-6, brms +2.767, a log
    probability above 0 (`dev/reviews/compois-rv-out/b.txt`). frmtmb's
    is the probability; frm_compat("cens()", "trunc()") states it.
  - a non-integer lower bound `lb = 0.2`: brms 2.24.0 reads it as
    `ceiling(lb)` = 1 (#1903), frmtmb's `trunc_edges()` as no
    truncation (-2.514729376868 against -0.396447592695 for the
    uncensored row). The adapter calls `row_lpdf()` directly; whether
    `frm()` lets such a bound through is lane trunc's to say.
- tests.log_lik.R:302 (the count block), 200 seeds: max
  |frmtmb - brms:::dcom_poisson| / max(1, |.|) = 2.281e-13 after,
  2.089 before. Ledger row `log_lik:302` moves from "divergence
  (parameterization)" to "cannot transfer" (class "reference"): its
  reference is brms:::dcom_poisson(), which the harness never runs, so
  the row cannot be observed to hold; the agreement is this probe's.
  The manual row in `dev/brmsport-bin2-verdicts-manual-2p.tsv` and its
  source in `dev/brmsport-bin2-verdicts-2p.R` say so.

### brms 2.24.0 tests in this area, new or changed against 2.23.0

`diff` of the two trees' `tests/`: `tests.com_poisson.R` is new (310
lines, 7 blocks, all reading brms internals: `dcom_poisson`,
`pcom_poisson`, `qcom_poisson`, `log_Z_com_poisson`,
`mean_com_poisson`, `log_lik_com_poisson`, `pp_cdf`, and a cmdstanr
block). The com_poisson lines of `tests.log_lik.R`,
`tests.posterior_epred.R`, `tests.posterior_predict.R` and
`tests.stancode.R` are unchanged. `helper-distributions.R`,
`helper-posterior-predict.R` and `tests.distributions_analytical.R` are
new files that name com_poisson among other families.

## Item 3: parity

`dev/compois-fit.R`: n = 400 counts drawn from the mode
parameterization by its own weights (seed 20261203), mu =
exp(1.5 + 0.3 x), shape = exp(0.4 - 0.5 x); brms 2.24.0
`bf(y ~ x, shape ~ x)`, rstan, 4 chains of 2000, seed 20261203, brms's
default priors (673 s, Rhat at most 1.0023, bulk ESS at least 2961);
frmtmb's maximum-likelihood fit on the same data. z is (frmtmb - brms
posterior mean) / posterior sd (`fit-after.txt`, `fit-before.txt`; the
before arm fits `nu ~ x`, its spelling, against the same brms draws):

```text
after:
                  brms_mean brms_sd  frmtmb      z se_ratio
b_Intercept          1.5219  0.0207  1.5235 0.0754   0.9833
b_x                  0.3034  0.0205  0.3038 0.0182   0.9923
b_shape_Intercept    0.4155  0.0761  0.4288 0.1755   0.9943
b_shape_x           -0.5519  0.0796 -0.5511 0.0099   1.0002
before:
b_Intercept          1.5219  0.0207  1.4790 -2.0723   0.9598
b_x                  0.3034  0.0205  0.3664  3.0752   0.9683
b_shape_Intercept    0.4155  0.0761  0.4340  0.2431   0.9898
b_shape_x           -0.5519  0.0796 -0.5366  0.1921   0.9615
```

The mean at brms's posterior-mean coefficients, x = -1.5, 0, 1.5:
frmtmb's `mean_fn` against `brms:::mean_com_poisson()`, relative
difference 2.2e-16, -4.4e-16, -7.8e-16 after; 0.146, 0.040, -0.036
before.

Gated parity tests and ledger rows for com_poisson: no gated test in
`tests/` or the extensions names com_poisson against a brms fit; the
bin-1 ledger has no com_poisson row. The bin-2 row `log_lik:302` is the
one that moves (item 2).

The recovery case of `test-compois.R` (n = 1500, seed 1938, mu and
shape both linear in x on the log scale), each build in its own
spelling (`dev/compois-probe9.R`):

```text
before (nu ~ x):
Intercept     1.4673399 0.009965488   1.5 -3.27732140
nu_Intercept  0.4952526 0.038572904   0.4  2.46941829
x             0.3630337 0.010073902   0.3  6.25712989
nu_x         -0.4977443 0.040750732  -0.5  0.05535369
after (shape ~ x):
Intercept        1.5187334 0.009889086   1.5 1.89434780
shape_Intercept  0.4976642 0.038549415   0.4 2.53348041
x                0.3096887 0.009700172   0.3 0.99881640
shape_x         -0.4972706 0.040273108  -0.5 0.06777138
```

## Tests

New: `tests/testthat/test-compois.R`. Changed: `test-tmb-examples.R`
(the TMB example's mode fit, coefficients compared: with an intercept
alone both parameterizations reach the same maximum), `test-cdfs.R`,
`test-cens-windows.R`, `test-families.R`, `test-simulate-density.R`,
frmtmb.sample's `test-default-priors-dpar.R`.

`test-compois.R` on the base build with brms 2.24.0
(`t-compois-before.txt`): pass=6 fail=23 err=6. The behavioral
failures: `mean_fn` 3.00 for 2.74 at (3, 2), 0.50 for 1.47 at
(0.5, 0.3); the CDF at every one of brms's 8 cases; draws stop in the
old mean solve. After (`t-compois-after.txt`): pass=63 fail=0 err=0
skip=0 warn=0.

The touched files, one process each, gated, after
(`dev/compois-out/touched.log`, then the two files rerun after their
fix: `t-test-tmb-examples-after.txt`, `t-test-cdfs-after.txt`):

```text
RESULT test-compois.R pass=63 fail=0 err=0 skip=0 warn=0
RESULT test-tmb-examples.R pass=30 fail=0 err=0 skip=0 warn=0
RESULT test-cdfs.R pass=243 fail=0 err=0 skip=0 warn=0
RESULT test-cens-windows.R pass=38 fail=0 err=0 skip=0 warn=0
RESULT test-families.R pass=252 fail=0 err=0 skip=0 warn=0
RESULT test-simulate-density.R pass=630 fail=0 err=0 skip=0 warn=0
RESULT test-hurdle-nb-zoib.R pass=89 fail=0 err=0 skip=0 warn=0
RESULT test-nl-family.R pass=333 fail=0 err=0 skip=0 warn=0
RESULT test-brms-families.R pass=1280 fail=0 err=0 skip=0 warn=0
RESULT test-compat.R pass=878 fail=0 err=0 skip=0 warn=0
RESULT test-default-priors-dpar.R pass=64 fail=0 err=0 skip=0 warn=0 (frmtmb.sample)
```

The first run of `test-tmb-examples.R` failed (fixef() holds no
`shape_Intercept` without a `shape` formula) and of `test-cdfs.R`
failed (log S of -2e-3 at a relative 1e-12: the reference's own
rounding); both tests were corrected, not the code.

## Final verification

`dev/compois-final-driver.sh` (log `dev/compois-out/final-driver.txt`):
OpenBLAS 0.3.26 and 0.3.32 with LAPACK on the six com_poisson files,
every suite one file per process, the sessions, R CMD check of frmtmb
and frmtmb.sample. Ran 2026-12-03 15:08 to 2026-12-04 00:31, on the
build before `compois2()` was added (the next section reruns what
`compois2()` reaches).

- OpenBLAS (`ob0.3.26.log`, `ob0.3.32.log`): the six files pass under
  both, identical counts to the reference-BLAS run (test-compois 63,
  test-cdfs 243, test-cens-windows 38, test-tmb-examples 30,
  test-families 252, test-simulate-density 630; 0 fail, 0 warn).
  `dev/ciharden-out/` deleted.
- Every file, one process each, gated (`all.log`): ALL ran 565 of 565.
  Files with a failure, every one owned by another lane:
  test-brms-lik-cdfs.R fail=1 (censored-gradient block, lane trunc),
  test-brms-likelihood.R fail=2 (row 22c, lane ordinal),
  test-guardrail1.R fail=1 (lane ordbeta), test-pooled-anova.R fail=3
  (lane misc), frmtmb.sample test-draws-spellings.R fail=1 (lane
  ppout), frmtmb.survival test-cox-bhaz.R fail=6 (lane cox). No file
  has warn > 0.
- Sessions (`sess.log`): SESS ran 27 of 27; fail 7 in each frmtmb
  session, 1 in each frmtmb.sample one, 6 in each frmtmb.survival one,
  the same tests as above; warn 0 everywhere; no untagged LEAK line.
- R CMD check --as-cran (`dev/compois-check/`): frmtmb "1 ERROR,
  1 NOTE", frmtmb.sample "1 ERROR, 1 NOTE". The NOTE is the V8
  math-rendering one. The ERRORs are the tests: frmtmb's
  test-brms-likelihood.R:1634 and :1635 (row 22c),
  test-guardrail1.R:170, test-pooled-anova.R:57, :59 and :68;
  frmtmb.sample's test-draws-spellings.R:306. All are other lanes'.
  (The censored-gradient block of test-brms-lik-cdfs.R and
  test-cox-bhaz.R are gated or in another package, so the ungated
  check does not reach them.)

## compois2(): the mean parameterization (user decision of 2026-12-04)

The user chose to keep glmmTMB's mean-parameterized COM-Poisson beside
brms's mode form.

### Name

`compois2()`. It is in neither vocabulary: brms 2.24.0's families with
"pois" in the name are com_poisson, hurdle_poisson, poisson and
zero_inflated_poisson, and glmmTMB 1.1.15.2's objects matching
"compois" are compois, truncated_compois and their RTMB helpers
(`dev/compois-probe10.R`, `probe10.txt`: "'compois2' in brms: FALSE ;
in glmmTMB: FALSE"). It names the density it wraps,
`RTMB::dcompois2()`, which is TMB's mean form, and it follows brms's
own suffix for a second parameterization of a family (`negbinomial2`,
`dirichlet2`).

The name `compois()` itself stays the brms mode form, as the brief and
the user's decision have it. That reuses glmmTMB's name for another
parameterization: a glmmTMB model moved over unchanged fits the mode
form. `?frmtmb-families` says so and says which to use. See "Needs the
user".

### glmmTMB's parameterization

glmmTMB's dispersion is `sigma = 1 / nu`, on a log link
(`probe10.txt`): at the fit's estimates, `sum(dcompois2(y, mu, nu))`
is -736.98930601 with `nu = 1 / sigma(g)`, equal to `logLik(g)`, and
-926.95 with `nu = sigma(g)`. So frmtmb's `nu ~ z` coefficients are
glmmTMB's `dispformula ~ z` coefficients with the sign changed.

### Change

- `fam_compois2()` (`R/families.R`): dpars `mu` and `nu`, links log and
  log (`link_nu`, the positive set), density `RTMB::dcompois2()` on the
  tape and on doubles, `mean_fn` = `mu`, `var_fn` from the mass function
  per distinct pair, draws from the weights with frmtmb's own rate
  solve (`compois2_loglambda()`, `compois2_probs()`: 0.86.0's mean-form
  code, kept), starts `mean(y) + 0.1` and 1, `weights()`, `cens()`,
  `trunc()`.
- CDF: `compois2_cdf_log()` (`R/families-cdf.R`) feeds the mass at 0
  and the log rate from `dcompois2()` to `compois_cdf_sum()`, the sums
  `compois_cdf_log()` now shares.
- Registry entry, exported constructor `compois2(link, link_nu)`, link
  set `brms_mu_links$compois2` as an analog of com_poisson (in
  `R/links-brms.R` and its generator `dev/famlink-gen-links.R`).
- Compat: `compois2` added to the family feature list and to the
  discrete group (each on its own line); rows `cens()` works, `trunc()`
  conditional (no truncated mean), `nl` works, each "no brms
  reference". These are the compat rows this lane adds.
- frmtmb.sample: `brms_dpar_class()` maps compois2's `nu` to class
  `shape`. brms has no compois2; the same quantity is `shape` in brms's
  com_poisson, and brms's class `nu` defaults (gamma(2, 0.1),
  normal(2.7, 0.8)) are for student's degrees of freedom, which would
  put a prior mean of 20 on a dispersion whose Poisson value is 1.
- Docs: one section of `?frmtmb-families` for both families, with when
  to use which; `?frmtmb-links` tables; NEWS for both packages.

### Validation (`dev/compois-probe11.R`, `probe11.txt`)

Against a long-series reference (the rate solved by `uniroot()` to
1e-14 so that the mean over 0..6000 is `mu`), 21 points, mu 0.5 to
700, nu 0.3, 1, 3:

```text
max |lpdf - ref| 1.215e-06; max |ref mean / mu - 1| 2.398e-14; max |var / ref - 1| 1.308e-12; lF 2.607e-07; lS 2.165e-05
```

The 1.2e-6 and the CDF's worst values are inside TMB-8's region
(mean 150, nu 3; mean 700, nu 0.3), as for `compois()`; elsewhere the
log density is within 2.2e-10 (TMB's rate solve stops at a relative
step of 1e-9). Draws, 1e5 each, seed 20261204: z of the mean 0.49,
1.43, 0.26, 0.08; variances within 0.7 percent of the reference.

Against glmmTMB 1.1.15.2 (n = 600, seed 11, `y ~ x` with
`nu ~ z` / `dispformula = ~ z`):

```text
               glmmTMB     frmtmb             z se_ratio
(Intercept)  0.9790810  0.9790804 -3.100225e-05 1.000001
x            0.4224224  0.4224228  2.783225e-05 1.000000
(Intercept)  0.6204736  0.6204729 -1.120256e-05 1.000001
z           -0.6543017 -0.6543032 -2.092207e-05 1.000001
logLik: glmmTMB -961.53320846 frmtmb -961.53320846, difference 8.43e-10
```

A right-censored row (y 4 at mean 3, nu 2) and a trunc(2, 6) row agree
with the reference to 1e-12.

Tests: `tests/testthat/test-compois2.R` (new); `compois2` added to
`test-families.R`'s link table and `test-nl-family.R`'s family list;
frmtmb.sample's `test-default-priors-dpar.R` checks that compois2's
`nu` takes brms com_poisson's `shape` defaults. On the base build
`compois2` does not exist, so these fail with a missing function: the
weak form, as for any new family.

The rerun of every file these reach, and R CMD check, are in
`dev/compois-round2-driver.sh` (log `dev/compois-out/round2-driver.txt`).
Round 2 (`round2-driver.txt`, ended 2026-12-04 01:55): 49 of 49 files
ran (`round2.log`); every file fail=0 err=0 warn=0 except
test-simulate-density.R fail=1 (mine: the registry coverage test,
`test-simulate-density.R:1182`, did not know `compois2`; fixed in
round 3 by an entry for each COM-Poisson family) and frmtmb.survival
test-cox-bhaz.R fail=6 (lane cox). R CMD check: frmtmb "1 ERROR,
1 NOTE" (test-brms-likelihood.R:1634, :1635; test-guardrail1.R:170;
test-pooled-anova.R:57, :59, :68; and mine at
test-simulate-density.R:1182), frmtmb.sample "1 ERROR, 1 NOTE"
(test-draws-spellings.R:306, lane ppout). The NOTE is V8's.

## Round 3: the final naming (user decision of 2026-12-04, second)

### What moved

- `R/families.R`: the mode form is `fam_com_poisson()`, family name
  `"com_poisson"` (dpars `mu`, `shape`; `link_shape`), with
  `com_poisson_mean()`, `com_poisson_sum_mean()`,
  `com_poisson_probs()`. The mean form is `fam_compois()`, family name
  `"compois"` (dpars `mu`, `nu`; `link_nu`), with
  `compois_loglambda()`, `compois_probs()`, `compois_by_pair()`: 0.86.0's
  names and bodies, plus the variance and the shared CDF sums. The
  registry has `compois` and `com_poisson`; `family_ctor()`'s alias that
  turned "com_poisson" into "compois" is gone, so the brms name finds
  its own entry. The exported `compois(link, link_nu)` is the mean form
  as in 0.86.0; no exported function gives the mode form.
- `R/families-cdf.R`: `com_poisson_cdf_log()` (mode),
  `compois_cdf_log()` (mean), both through `compois_cdf_sum()`.
- `R/links-brms.R` and `dev/famlink-gen-links.R`: `com_poisson` takes
  brms's own set, `compois` the set of its analog com_poisson.
- `R/compat.R`: `com_poisson` in the feature list, the discrete group
  and `compat_cdf_discrete` (brms's reading, the old com_poisson text);
  `compois` keeps its feature-list and group lines and gets rows of
  its own, each "no brms reference": `cens()` works, `trunc()`
  conditional, `nl` works. `com_poisson`'s `nl` row is `nl_same`.
- `R/autocor-latent.R`: `com_poisson` added beside `compois` in the two
  log-count lists (own lines).
- frmtmb.sample: code identical to the base: `brms_dpar_class()` maps
  `compois`'s `nu` to class `shape`, as 0.86.0 did; only its comments
  and the frm_sample help changed. `com_poisson` takes brms's defaults
  by brms's names.
- Help: `?frmtmb-families` has one section with a table of both
  (glmmTMB's `sigma = 1 / nu` included), `?brmsfamily` says that
  `brmsfamily("com_poisson")` is brms's and `compois()` is not.
- Tests: `test-compois.R` is the mean form (density, CDF, draws,
  glmmTMB fit, compat rows) plus "compois never gives brms's mode form,
  and com_poisson always does" (`compois()`, `brmsfamily("compois")`,
  `family = "compois"`, the bare constructor, and a fit by name, against
  `brmsfamily("com_poisson")`, `family = "com_poisson"` and brms's
  object; no exported `com_poisson`). `test-com-poisson.R` is the mode
  form (the old `test-compois.R`, on `brmsfamily("com_poisson")`).
  `test-tmb-examples.R` fits both of the TMB example's forms.
  `test-simulate-density.R` covers both families. `test-families.R` is
  back to the base text. `test-brms-families.R:368` expects
  `brmsfamily("com_poisson")$family` to be `"com_poisson"`.
- NEWS: BREAKING against 0.86.0 for the com_poisson spellings, and the
  statement that `compois()` fits what it fitted in 0.86.0.

What changes for 0.86.0 code that called `compois()`: nothing in the
model. 0.86.0's `compois()` was the mean form of `RTMB::dcompois2()`
with `mu` the mean and dispersion `nu` (`link_nu`); so is this one. It
has a variance now (Pearson residuals), and its log survivor in the
upper tail no longer carries the normalizer error through a complement.
Code that used `brmsfamily("com_poisson")`, `family = "com_poisson"` or
a brms com_poisson object got that same mean form in 0.86.0 and now
gets brms's mode form with `shape`.

Quick check before the driver (`t3-compois.txt`, `t3-com-poisson.txt`):
test-compois.R pass=73 fail=0 err=0 skip=0 warn=0; test-com-poisson.R
pass=63 fail=0 err=0 skip=0 warn=0.

The rerun of every file these reach (`round3.jobs`, 50 files: round 2's
with test-com-poisson.R for test-compois2.R, plus test-latres-brms.R for
the autocor-latent lists), OpenBLAS 0.3.26 and 0.3.32 with LAPACK on
six COM-Poisson files, and R CMD check of both packages are in
`dev/compois-round3-driver.sh` (log `round3-driver.txt`, ended
2026-12-04 06:27). Results:

- 50 of 50 files ran (`round3.log`). Every file fail=0 err=0 warn=0
  except frmtmb.survival test-cox-bhaz.R fail=6 (lane cox). Among them:
  test-compois.R 73, test-com-poisson.R 63, test-compat.R 887,
  test-simulate-density.R 640, test-tmb-examples.R 34,
  test-latres-brms.R 281, test-brms-families.R 1302, frmtmb.eam
  test-family.R 61, frmtmb.sample test-default-priors-dpar.R 66.
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK (`ob3-0.3.26.log`,
  `ob3-0.3.32.log`): 6 of 6 each, identical counts, all fail=0 err=0
  warn=0: test-compois 73, test-com-poisson 63, test-cdfs 243,
  test-cens-windows 38, test-tmb-examples 34, test-simulate-density
  640. `dev/ciharden-out/` deleted.
- R CMD check --as-cran (`dev/compois-check3/`, deleted after reading):
  frmtmb "1 ERROR, 1 NOTE": test-brms-likelihood.R:1634 and :1635
  (lane ordinal), test-guardrail1.R:170 (ordbeta),
  test-pooled-anova.R:57, :59, :68 (misc). frmtmb.sample "1 ERROR,
  1 NOTE": test-draws-spellings.R:306 (ppout), its only failure. The
  NOTE is V8's. None is this lane's.

Seen failing on rellib-r25 with brms 2.24.0 (`t3b-compois.txt`,
`t3b-com-poisson.txt`): test-com-poisson.R pass=1 fail=9 err=7 warn=2
(behavioral: `brmsfamily("com_poisson")`'s mean_fn 3.00 for 2.74 at
(3, 2), 0.50 for 1.47 at (0.5, 0.3); dpars mu, nu for mu, shape);
test-compois.R pass=39 fail=9 err=1 (the 9 are "compois never gives
brms's mode form, and com_poisson always does": the base build's
com_poisson spellings give family "compois", dpars mu, nu, and mean 3
for 2.737; the error is the variance, which the base has not got).

## Not done, and why

- RTMB's normalizer limits (item 2): upstream; documented. They reach
  both families (TMB-8, TMB-9 in `dev/upstream-bugs.md`).
- The truncation composition differences (item 2): lane trunc's.

## Fix round 1 (review of 2026-12-04, `dev/reviews/2026-12-03-compois.md`)

The answer to each finding, with its numbers, is in
`dev/reviews/2026-12-03-compois-fix.md`. In short:

- HIGH 1 (lower-tail windows read the floor): `compois_cdf_sum()` now
  takes each tail's own sum where that tail is the small one, the CDF
  below the median and the survivor above it, and the other as its
  complement, blended by a smooth weight on `log F` between `log 0.4`
  and `log 0.6`. Below the median `log F` is normalized by the window's
  total where the window covers the upper mass. The reviewer's rows
  (`dev/reviews/compois-rv-d.R`, rerun as
  `dev/compois-out/fix1/rv-d-after.txt`) agree with the long series
  within 9.3e-12 (compois) and 1e-13 (com_poisson), under the window
  rule of the base and under lane trunc's (`dev/compois-fix1-truncrule.R`,
  `trunc-d.txt`: -9.34e-12 to 9.95e-14).
- MEDIUM 1 (broad upper tail): the window is `40 sqrt(max(q))` terms,
  100 to 4000. `rv-e-after.txt`: com_poisson mu 3000, shape 0.05 at
  q 4225, log S within 6.0e-14 (was 9.87e-3); compois mean 3000,
  nu 0.05 within 1.1e-9. Cost (`dev/compois-fix1-cost.R`, 200
  right-censored rows near 3000, window 2505): tape 3.48 s for 2.23 s,
  20 objectives 0.16 s for 0.05 s, 20 gradients 4.47 s for 2.50 s.
- MEDIUM 2 (mixture prior): `brms_dpar_class()` reads the component's
  family; `nu1` and `nu2` of `mixture(compois(), compois())` take
  `gamma(0.01, 0.01)`, as brms gives `shape1` and `shape2`.
- LOW 3: com_poisson has a `var_fn`. LOW 4: the support warns at its cap
  of 2^23 counts; compois draws take 0.56 s for 2000 distinct pairs at
  mean 1000, from 25.3 s (`dev/compois-fix1-surv.R`).

Tests added: `test-compois.R` (lower-tail windows, broad survivor),
`test-com-poisson.R` (the same two, the variance, the support cap),
frmtmb.sample `test-default-priors-dpar.R` (the mixture prior). Against
the code they fix (`dev/compois-fix1-prefix.R`): test-compois.R 4
failures and test-com-poisson.R 4, in exactly the new tests; the
sample file 1, the mixture prior. On the lane build now: test-compois.R
pass=77, test-com-poisson.R pass=72, test-default-priors-dpar.R
pass=68, each fail=0 err=0 skip=0 warn=0 (`dev/compois-out/fix1/`).

The rerun of the 50 files, OpenBLAS and both checks:
`dev/compois-round4-driver.sh`, log `dev/compois-out/round4-driver.txt`.

### Rerun (round 4, `dev/compois-round4-driver.sh`, ended 2026-12-04 08:14)

- 50 of 50 files ran (`dev/compois-out/round4.log`), gated, one process
  each. Every file fail=0 err=0 warn=0 except frmtmb.survival
  test-cox-bhaz.R fail=6 (lane cox), as in rounds 2 and 3.
  test-compois.R 77, test-com-poisson.R 72, test-default-priors-dpar.R
  68.
- OpenBLAS with LAPACK (`ob4-0.3.26.log`, `ob4-0.3.32.log`): 6 of 6 each,
  counts identical to the reference-BLAS run and to each other, all
  fail=0 err=0 warn=0: test-compois 77, test-com-poisson 72, test-cdfs
  243, test-cens-windows 38, test-tmb-examples 34, test-simulate-density
  640. `dev/ciharden-out/` deleted by the driver.
- R CMD check --as-cran (`dev/compois-check4/`): frmtmb "1 ERROR,
  1 NOTE", frmtmb.sample "1 ERROR, 1 NOTE". The NOTE is the V8
  math-rendering one. The ERRORs, none this lane's:
  - frmtmb test-brms-likelihood.R:1634 and :1635, "row 22c: brms 2.23.0
    cannot compile its own softit program" (lane ordinal);
  - frmtmb test-guardrail1.R:170, "frmtmb's brms vocabulary is brms
    2.23.0's" (lane ordbeta);
  - frmtmb test-pooled-anova.R:57, :59, :68, "D1 and D2 match mice on a
    poisson GLM" (lane misc, mice 3.20.0);
  - frmtmb.sample test-draws-spellings.R:306, "ten brms-facing methods
    take brms's arguments in brms's order" (lane ppout).
- Reviewer probe C rerun (`dev/reviews/compois-rv-c.R`,
  `dev/compois-out/fix1/rv-c-after.txt`, against the review's `c.txt`):
  - full-support scan: max relative log S error 1.08e-12 (was 3.62e-4 at
    mu 2000, shape 0.1) and 1.89e-14 at mu 700, shape 0.3 (was 4.78e-5);
    max |F + S - 1| 2.2e-16 (was 3.98e-7); no monotonicity violation;
  - broad, Laplace region: worst absolute log S error 3.64e-12 (mu 3000,
    shape 2); the review's worst, 5.26e-3 at mu 3000, shape 0.1, is now
    below the eight listed (all at most 3.6e-12);
  - across the v/w blend at mu 600..800, shape 0.3, q 845: max error
    1.26e-13 (was 3.81e-4);
  - tape gradient at mu 700, shape 0.3, q 845: relative 5.0e-11 and
    7.8e-11 (was 1.3e-4 and 5e-5); the other four points unchanged;
  - compois (mean form) survivor at mean 100, nu 3 etc.: unchanged, up
    to 6.6e-7, which is TMB's rate solve (HIGH 1 of the fix file).

## Consolidation

- Measure `posterior_predict(output = )` for `brmsfamily("com_poisson")`
  against brms 2.24.0 after the consolidation merges lane ppout, which
  adds the argument. Neither this lane nor ppout could: ppout's probe
  ran before com_poisson had brms's `shape`. The cases: outputs
  "probability", "pit", "density" and "quantile" at mu 3, shape 2 and
  0.3, with and without `trunc()`; the reference is
  `brms:::posterior_predict_com_poisson()` on the same draws.
- Lane trunc's `log_window_two()` (small tail at the lower edge) and
  this lane's slots agree: `dev/compois-fix1-truncrule.R` ran the
  reviewer's lower-tail rows and both COM-Poisson test files under it
  (test-compois.R 77, test-com-poisson.R 72, no failure).
- `dev/equiv-nl-sweep.R` has a com_poisson data case and no longer
  maps compois to brms's com_poisson; the record is rerun at
  consolidation.

## Other observations

- roxygen2 under brms 2.24.0 rewrites frmtmb.sample's
  `man/frmtmb-draws-deprecated.Rd` usage line of `posterior_samples()`
  (`posterior_samples(model, ...)` for `posterior_samples(x, pars = NA,
  ...)`): brms 2.24.0 changed the generic. Not this lane's; the file is
  restored to the base content here.
