# Lane silent3: small silent defects (round of 2026-12-05)

Base 259949fc (frmtmb 0.87.1). Before arm: `rellib-r27`. After arm: the
lane library `wt-silent3-lib` (core, frmtmb.eam and frmtmb.learn from this
worktree) in front of `rellib-r27`. brms 2.24.0 in every log header.
Logs are local (`dev/silent3-*.log`, `dev/silent3-*-out/`); the numbers
below are copied from them.

## Verdicts

| Item | Verdict |
|---|---|
| 5300 anova() and registered data terms | fixed (new `observed =`) |
| 5307 pooled anova() row counts only | fixed |
| 5657 aliased group terms, finite SE | fixed |
| 5258 softmax_dpar_se() new-level variance | fixed, and a second defect in fitted() fixed |
| 5877 sd_up_escape() kept path | fixed by wiring, shown with a forced case; nonfinite part closed by argument |
| 6165 smooth-sd retry clamped to the stop | fixed |
| 8993 Q1 (user decision 2026-12-05) | done: NA under the warning (BREAKING) |

## 1. anova() and registered data terms (5300) and pooled anova() (5307)

### Change

- `frmtmb_register_aterm(observed = FALSE)`: new argument. `TRUE` puts
  the term's values in `loglik_aterms_key()` under each of its keys, so
  `anova()` refuses two fits whose values differ, or where one fit has
  the term and the other does not (a term the density scores has no
  neutral value). `FALSE`, the default, is a covariate (`vint()`'s
  rule). An option term with `observed = TRUE` and a non-logical value
  are refused before anything registers.
- frmtmb.eam registers `dec()` with `observed = TRUE`. frmtmb.learn
  registers `stage2()` with `observed = TRUE` (`ts_par7()` scores the
  stage-two choice, `resp = list(NULL, "stage22")`); `reward()` and
  `payoff()` stay covariates.
- The same-data block of `anova.frmtmb_fit()` moved into
  `anova_same_data(fits, where)` (R/confint.R), unchanged except the
  registered-term message. `pooled_order()` (R/multiple.R) keeps its
  row-count message and then runs `anova_same_data()` on each
  imputation's pair, so rows, response values, `cens()`, `weights()`,
  observed registered terms and `me()` terms are checked per imputation.

Why a declaration and not "every registered term": learn's `reward()`
and `payoff()` are what each option paid, covariates of the choices;
refusing two fits under other payoff codings would refuse a correct
comparison of two models of the same choices. brms 2.24.0's
`hash_response()` (R/loo.R:593) reads `Y` and every `resp_*` addition
term whose standata name matches `^(Y|<term>)(_|$)`, which includes
`dec`.

### Measured (`dev/silent3-anova.R <arm>`, data seed 7 for wiener, 21 for pooled)

Generated from `dev/silent3-anova-before.log` and `-after.log`:

```
before (rellib-r27):
wiener: dec(upper) vs dec(flip) [other dec]  COMPARED: Chisq NA -77.5449
wiener: dec(upper) vs lognormal(rt) [no dec] COMPARED: Chisq NA 311.53
wiener: dec(upper) vs dec(upper) [same]      COMPARED: Chisq NA 1.32206
wiener: dec(upper) vs dec(side) [reversed]   COMPARED: Chisq NA -306.902
wiener: dec(upper) vs dec(side2) [same, factor] COMPARED: Chisq NA 1.32206
wiener: dec(upper) vs reversed rows [same]   COMPARED: Chisq NA 1.32206
pooled: other y in imputation 2              COMPARED: statistic 14.1443, p 0.0001693
pooled: weights(w) on one fit                COMPARED: statistic 50.9749, p 9.355e-13
pooled: cens(c) on one fit                   COMPARED: statistic 7.69042, p 0.005551
pooled: other values on 8 rows, imp 3        COMPARED: statistic 4.14797, p 0.04168
pooled: the same imputations                 COMPARED: statistic 0.0844946, p 0.7713
after (lane):
wiener: dec(upper) vs dec(flip) [other dec]  REFUSED (other dec() values)
wiener: dec(upper) vs lognormal(rt) [no dec] REFUSED
wiener: dec(upper) vs dec(upper) [same]      COMPARED: Chisq NA 1.32206
wiener: dec(upper) vs dec(side) [reversed]   REFUSED
wiener: dec(upper) vs dec(side2) [same, factor] COMPARED: Chisq NA 1.32206
wiener: dec(upper) vs reversed rows [same]   COMPARED: Chisq NA 1.32206
pooled: other y in imputation 2              REFUSED (imputation 2, response values)
pooled: weights(w) on one fit                REFUSED (imputation 1, weights())
pooled: cens(c) on one fit                   REFUSED (imputation 1, cens())
pooled: other values on 8 rows, imp 3        REFUSED (imputation 3, response values)
pooled: the same imputations                 COMPARED: statistic 0.0844946, p 0.7713
```

The "no dec" message was reworded after this run to "reads no dec()
values where model 1's reads them"; the test pins the new wording.

## 2. Aliased group terms (5657)

### Diagnosis

`y ~ x + (1 | g) + (1 | g2)`, g2 a relabeled g, 300 rows, 30 groups
(`dev/silent3-alias.R <arm> <seeds> <REML>`). Where the split is lost,
the null direction is (0, ..., -0.19, +0.19) over the two log sds. Its
move of the group effects' modes, `J u` with `J = -Qrr^-1 Qrf`, per data
row (before log, ML seeds 1 to 8, REML seeds 2 and 5):

```
ML seed 1: move per row of b_g 0.264, of b_g2 0.264, of b_g + b_g2 1.42e-14
ML seed 3: 0.431, 0.431, 1.1e-14
ML seed 5: 0.245, 0.245, 2.72e-15
ML seed 6: 0.188, 0.188, 1.18e-14
ML seed 8: 0.253, 0.253, 9.99e-15
REML seed 2: 0.267, 0.267, 2.72e-15
REML seed 5: 0.249, 0.249, 1.03e-14
```

`joint_cov_lift()` holds the group effects at their modes, so the null
basis had no group-effect rows and `jc_nonest()` never asked a row that
reads `b_g`.

### Change

`joint_cov_lift_alias()` (R/predict.R), called from
`joint_cov_repair_meta()` with the whole `J`: a lost, non-boundary
direction along which the group effects' modes move and no fitted
linear predictor does (`max |X m_par + Z m_b| <= sqrt(eps) max |m_b|`,
over the fit's own designs, the outer and inner moves together) is an
alias; its group-effect rows get `J u` (rows a `gp()` field already set
are left), and the flat subspace gets a scale there. A `re_formula`
view masks columns of Z and shares the fit's cache, so `re_view()` keeps
the fit's designs in `frame$linpreds_fit` and the lift reads those:
without it the result depended on which reader built the cache first.

### Measured (SE of `fitted(newdata = d[1:4, ])`)

```
           (1|g) only before         (1|g) only after   both terms (both arms)
ML s1   0.3538 0.3530 0.3542 0.3568   NaN x4 + warning   0.1651 0.1639 0.1665 0.1714
ML s3   0.3938 0.3931 0.3929 0.3951   NaN x4 + warning   0.1571 0.1565 0.1555 0.1622
ML s5   0.3549 0.3555 0.3556 0.3532   NaN x4 + warning   0.1636 0.1620 0.1638 0.1584
ML s6   0.2905 0.2908 0.2917 0.2948   NaN x4 + warning   0.1522 0.1525 0.1545 0.1585
ML s8   0.3218 0.3229 0.3220 0.3221   NaN x4 + warning   0.1679 0.1699 0.1685 0.1682
REML s2 0.3098 0.3088 0.3108 0.3099   NaN x4 + warning   0.1551 0.1536 0.1557 0.1556
REML s5 0.3610 0.3615 0.3617 0.3593   NaN x4 + warning   0.1640 0.1624 0.1642 0.1588
```

Not lost (ML 2, 4, 7; REML 1, 3, 4, 6): unchanged, (1|g)-only SEs
0.5656 to 1230.7. In-sample `fitted(re_formula = ~ (1 | g))`: 300 of 300
NaN with the warning where lost. `re_formula = NA` and both-term SEs are
printed identically in both arms.

## 3. Mixing weights at a new level (5258), and fitted()'s draw

### softmax_dpar_se()

The new-level variance is now taken over the thetas jointly through
`extra_var_grad()` (R/predict.R), factored out of `predict_mean_se()`
(which keeps its arithmetic order: the helper adds to the vector it is
given). `dev/silent3-softmax.R <arm> 1:3`, 3-component gaussian mixture,
`theta1 ~ 1 + (1 | p | g)`, `theta2 ~ 1 + (1 | p | g)`, 40 groups, 1200
rows, true correlation 0.8: the new level's share of
`frm_linpred(se.fit = TRUE)`'s variance against `g' S g`:

```
seed theta  cor     before ratio  after ratio
1    1      0.8670  3.924733752   1.000000000
1    2      0.8670  3.478112861   1.000000000
2    1      0.9308  4.529290829   1.000000000
2    2      0.9308  5.280010045   1.000000000
3    1      0.6841  2.306062760   1.000000000
3    2      0.6841  2.063722199   1.000000000
```

(before ratio equals the independent sum's, to every printed digit.)

### fitted(dpar = "theta<k>") at a new level (found here, fixed)

`me_row_loads()` drew the named dpar's predictor only, and a mixing
weight reads every theta. `dev/silent3-softmax-fitted.R <arm> 1:2`
(draws seed 99, 1e6 draws at the estimates):

```
before: s1 theta1 Estimate 0.426050 Est.Error 0.208230 | draws on both: mean 0.386828 sd 0.132529 | theta1 alone: 0.425760 0.206625
        s1 theta2 0.336896 0.210747 | both 0.296101 0.132705
        s2 theta1 0.387052 0.167763 | both 0.362504 0.093867
        s2 theta2 0.364063 0.161804 | both 0.337528 0.084895
after:  s1 theta1 0.387028 0.135405 | s1 theta2 0.296156 0.135780
        s2 theta1 0.362646 0.096582 | s2 theta2 0.337579 0.088426
```

`Est.Error` includes the coefficients' part (0.024 to 0.032 at the
population level), so it sits a little above the draws' sd.

## 4. sd_up_escape()'s kept path (5877)

`check_map_unbounded()` now runs on the kept run, before
`newton_polish()`, as on the smooth-sd refit's path. A real case was not
constructed (as filed: it needs the restart to stop at an
infinite-density end where the first stop did not); the test forces it
by mocking `sd_up_escape()` to return the first optimum with
`open_local` set, and the base build gives no warning (pin below).
`nonfinite_not_converged()` is not added: it acts only on a non-finite
objective, and `sd_up_escape()` keeps a run only where
`is.finite(o$objective)` and it is below the first optimum's, so it
would be a no-op there (closed by argument).

## 5. Smooth-sd retry (6165)

`smooth_sd_start()`: a retry (offsets 2, 5) whose `log(sc) - off` is not
below the stop starts `off` below the stop instead, and a retry that its
lower bound holds at the stop is not read. `dev/silent3-ssr.R <arm> 1:3`,
`y ~ exp(B), B ~ s(x1) + s(x2)` at y * 1000, objective NaN at the far
start only:

```
before: seed 1 theta 1 stop -2.537 log(scale) 5.946 | start 5.946 (up)
        seed 1 theta 2 stop -0.613 | start 5.946 (up)
        seed 2 theta 2 stop -0.695 | start 5.922 (up)
        seed 3 theta 2 stop -0.271 | start 5.871 (up)
after:  seed 1 theta 1 start -4.537 (down); seed 1 theta 2 -2.613 (down)
        seed 2 theta 2 -2.695 (down); seed 3 theta 2 -2.271 (down)
```

Every run, up or down, ends within 3e-10 of the stop: these fits are at
their maximum, as the review found; the fix changes the direction the
rule takes, which the review showed matters only for a short stop.

## 6. Infinite mean under a draw: NA (8993 Q1, user decision)

`fitted_me_moments()` marks the rows whose draws move a lognormal's
sigma (or a parameter a sigma body reads), as `me_mean_diverges()`
proves the mean infinite: `me_diverge_rows()`, per row. Their `mean` is
NA and the object carries `inf`; the 11-node moments stay for the band.
`fitted()` sets `Est.Error` NA on those rows after the band;
`conditional_effects()`'s `se__` is NA there; the `mean_only` reader
(marginaleffects) reads NA. The unsettled net (`frmtmb_mean_unsettled`,
a mean that may be finite, such as a periodic body) is unchanged.
`me_rule_change()` and `me_change()` fed only the old warning's figure
and are removed. `dev/silent3-mean.R <arm>`:

```
A. mixture(lognormal, lognormal), sigma1 ~ me(zo, sz), seed 7201
  sz 3  (link sd 0.166): before Estimate 2.41468 Est.Error 0.119135 | after NA NA | Q2.5 2.37895 Q97.5 2.74316e+09 both arms | draws 2.414 to 2.415
  sz 6  (link sd 0.333): before 2.422738 0.155434 | after NA NA | Q 2.37944 37.86244 | draws 2.422 to 2.424
  sz 10 (link sd 0.555): before 222685 2.47828e+08 | after NA NA | Q 2.38251 2.80343 | draws 2.455 to 2.666
  predict() Estimate (draws): 2.33318, 2.33179, 28.4347 both arms
B. lognormal, sigma ~ 1 + (1 | g), seed 7102, new level beside level 3
  new row: before 2.089686 0.346978 1.758977 2.956668 | after NA NA 1.75898 2.95667
  level 3: 1.952018 0.084909 both arms (plug-in 1.95202)
  draws 2.08051 to 2.10305; predict() 2.14483 1.91404 both arms
C. lognormal, sigma ~ me(zo, sz), seed 7101, x = -1, 0, 1
  conditional_effects estimate__ 1.78643 2.69062 4.05245 both arms
    se__ before 0.316013 0.473727 0.717694, after NA; lower__/upper__ unchanged
  fitted Estimate before 1.84741 2.78246 4.19077, after NA; Q unchanged
  marginaleffects::predictions before 1.84741 2.78246 4.19077, after NA
```

Readers checked: `fitted()` (and its Q columns), `predict()` (draws,
not this mean: unchanged), `frm_linpred()` (the value at the draw's
center: unchanged), `conditional_effects()` (its estimate is the value
at the center, its band unchanged, `se__` now NA), marginaleffects
(NA), frmtmb.sample (no extension reads `fitted_me_moments()`; its
summaries are means of per-draw values, as brms's).

## Tests (each seen failing on rellib-r27)

One file per process, `NOT_CRAN=true`, `dev/silent3-pins.sh`
(`dev/silent3-pins-before.log`, `dev/silent3-pins-after.log`):

```
[before: rellib-r27]
RESULT test-confint-anova.R pass=46 fail=0 err=2 skip=0 warn=0
RESULT test-pooled-anova.R pass=67 fail=5 err=0 skip=0 warn=0
RESULT test-mixture-weight-se.R pass=25 fail=4 err=0 skip=0 warn=0
RESULT test-se-lost-re-predict.R pass=47 fail=10 err=0 skip=0 warn=0
RESULT test-predict-draw-mean.R pass=132 fail=12 err=0 skip=0 warn=0
RESULT test-smooth-sd-refit.R pass=64 fail=2 err=0 skip=0 warn=0
RESULT test-anova-dec.R pass=2 fail=2 err=0 skip=0 warn=1
RESULT test-families.R pass=47 fail=1 err=0 skip=0 warn=0
[after: lane]
RESULT test-confint-anova.R pass=53 fail=0 err=0 skip=0 warn=0
RESULT test-pooled-anova.R pass=72 fail=0 err=0 skip=0 warn=0
RESULT test-mixture-weight-se.R pass=29 fail=0 err=0 skip=0 warn=0
RESULT test-se-lost-re-predict.R pass=57 fail=0 err=0 skip=0 warn=0
RESULT test-predict-draw-mean.R pass=144 fail=0 err=0 skip=0 warn=0
RESULT test-smooth-sd-refit.R pass=66 fail=0 err=0 skip=0 warn=0
RESULT test-anova-dec.R pass=4 fail=0 err=0 skip=0 warn=0
RESULT test-families.R pass=48 fail=0 err=0 skip=0 warn=0
```

How each failed on the base:
- test-confint-anova.R: the two new tests error with "unused argument
  (observed = TRUE)" (the weak form: the API is new). The behavioral
  failure of the same rule is test-anova-dec.R on the base: `anova(w1,
  wf)` and `anova(w1, lognormal fit)` did not throw.
- test-pooled-anova.R: the four refusals of other data and the mice run
  did not throw.
- test-mixture-weight-se.R: new-level variance ratio 2.924734 and
  2.478113 against `g' S g`; fitted() 0.0389 and 0.0408 from the draws'
  mean where 5 MC standard errors are 0.0007.
- test-se-lost-re-predict.R: seeds 1, 3, 5, 6, 8 kept a finite SE and
  gave no warning.
- test-predict-draw-mean.R: Estimate not NA (12 expectations), and the
  warning without the new wording.
- test-smooth-sd-refit.R: the retry start 5.9 >= stop -0.6 (up); no
  warning from the forced kept run.
- test-families.R (learn): `stage2` not observed.

Rounding: the alias test's assertions on y * (1 + 2e-15 k), k = 0..20,
seeds 1 to 8 (`dev/silent3-alias-perturb.R`, reference BLAS):
`PERTURB draws 168 lost 105 bad 0`. The split is lost on 105 of 168
draws; on every draw the both-term SE is finite with no warning, and the
(1 | g) SE is NaN with one warning where lost, finite and above it where
kept.

## Final pass (`dev/silent3-final.sh`, 18:43:32 to 01:42:40)

Every log's `lib:` line names the lane library for frmtmb (and for
frmtmb.eam and frmtmb.learn where they ran); the other extensions came
from rellib-r27 and loaded the lane's core.

OpenBLAS with LAPACK (`dev/ciharden-openblas.sh <ver> lapack`, then the
eight changed files and the rounding sweep on that copy of R):

```
0.3.26: OB0.3.26 ran 8 of 8; every file fail=0 err=0 skip=0 warn=0,
        the same pass counts as the reference arm (53, 72, 29, 57, 144,
        66, 4, 48); PERTURB draws 168 lost 105 bad 0
0.3.32: OB0.3.32 ran 8 of 8; the same counts; PERTURB draws 168 lost
        105 bad 0
```

`dev/ciharden-out/` is deleted.

Every suite, one file per process, `NOT_CRAN=true`
(`dev/silent3-suite.log`): `SUITE ran 580 of 580` (core 376,
coupling 11, eam 35, latent 14, learn 16, ode 11, sample 93, spatial 8,
survival 16). Totals: pass 39887, fail 1, err 0, skip 303, warn 0.

- The one failure is `test-codemeta.R`: "codemeta.json carries the
  version of DESCRIPTION", actual "0.87.0", expected "0.87.1". It is
  pre-existing: `codemeta.json` at 259949fc carries 0.87.0 and this lane
  does not touch it. The file skips under R CMD check and covr, so CI
  does not see it.
- The skips are gates: 213 "set FRMTMB_BRMS_FIT_TESTS=true to run brms
  fit tests", 52 for the Stan tier, 15 for the scale tier, 13 for the
  drmTMB tier, 1 fuzz, and the rest brms-row or slow-sampler gates.

R CMD check --as-cran (`dev/silent3-check/<pkg>/check.log`):

```
frmtmb       Status: 1 NOTE   (tests 89 min)
frmtmb.eam   Status: 1 NOTE   (tests 11 min)
frmtmb.learn Status: OK
```

Both NOTEs are "checking HTML version of manual ... NOTE / Skipping
checking math rendering: package 'V8' unavailable". This is the one
NOTE that dev/lane-rules.md lists as expected on this machine, and it
is not new against 259949fc: V8 is not installed here. The `.Rcheck`
trees and tarballs are deleted; `build.log` and `check.log` stay.

Sessions, `NOT_CRAN=true` (`dev/silent3-sessions.log`): `SESSIONS ran
27 of 27`.

```
frmtmb        forward/reverse/preload files=363/376 fail=1 err=0 warn=0
frmtmb.sample forward/reverse/preload files=88/93   fail=0 err=0 warn=0
every other package: all files, fail=0 err=0 warn=0
```

- The one failure in each core session is the same `test-codemeta.R`.
- The 13 core files without a row are gated brms files with no test in
  the ungated tier. Each also reads `pass=0 ... skip=0` in the per-file
  run: `test-brms-suite-*` (10), `test-latres-newrow-brms.R`,
  `test-linpred-layers-brms.R` and `test-me-newdata-brms.R`.
- There are 70 LEAK lines, all tagged `[with load of ...]` or
  `[extension session state]`. None is untagged.

Gated tier, run after the coordinator approved it, on the seven gated
files that mention lognormal, mixtures, `anova()` or `re_formula` and
so can reach a changed path. Settings: `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true`, one file per process, two at a time, the
lane build (`dev/silent3-gated.sh`, `dev/silent3-gated.log`). Every
`lib:` line names the lane library; brms 2.24.0 and mice 3.20.0.

```
RESULT test-me-newdata-brms.R pass=53 fail=0 err=0 skip=0 warn=0
RESULT test-brms-methods.R pass=1016 fail=0 err=0 skip=0 warn=0
RESULT test-brms-agreement.R pass=191 fail=0 err=0 skip=0 warn=0
RESULT test-brms-likelihood.R pass=572 fail=0 err=0 skip=0 warn=0
RESULT test-brms-lik-cdfs.R pass=84 fail=0 err=0 skip=0 warn=0
RESULT test-brms-priors.R pass=102 fail=0 err=0 skip=0 warn=0
RESULT test-nl-brms.R pass=97 fail=0 err=0 skip=0 warn=0
GATED ran 7 of 7
```

No file failed or skipped. The other gated files were not run.

## Files touched

Core: `R/parse.R` (`frmtmb_register_aterm(observed =)`), `R/frame.R`
(`loglik_aterms_key()`, `loglik_aterms_diff()`), `R/confint.R`
(`anova_same_data()` out of `anova.frmtmb_fit()`), `R/multiple.R`
(`pooled_order()`), `R/predict.R` (`joint_cov_repair()` passes `J`,
`joint_cov_repair_meta()`, `joint_cov_lift_alias()`, `extra_var_grad()`
out of `predict_mean_se()`, `softmax_dpar_se()`, `fitted_me_moments()`,
`fitted()`'s Est.Error, the `?fitted` paragraph), `R/me.R`
(`me_row_loads()`, `me_warn_not_finite()`, `me_diverge_rows()`,
`me_na_rows()`; `me_rule_change()` and `me_change()` removed),
`R/conditional-effects.R` (`ce_me_band()`'s `se__`), `R/re-formula.R`
(`re_view()` keeps `linpreds_fit`), `R/fit.R` (the sd escape's kept
path), `R/fit-smooth-sd.R` (`smooth_sd_start()`), `R/compat.R` (the text
of the `me()` x `fitted` row only; its status is unchanged),
`man/frmtmb_register_aterm.Rd`, `man/fitted.frmtmb_fit.Rd`, `NEWS.md`.
Core tests: `test-confint-anova.R`, `test-pooled-anova.R`,
`test-mixture-weight-se.R`, `test-se-lost-re-predict.R`,
`test-predict-draw-mean.R`, `test-smooth-sd-refit.R`.

frmtmb.eam: `R/zzz.R` (`dec()` observed), `NEWS.md`, new
`tests/testthat/test-anova-dec.R`.
frmtmb.learn: `R/zzz.R` (`stage2()` observed), `NEWS.md`,
`tests/testthat/test-families.R`.

Shared files outside this lane's area (small hunks): `R/fit.R` (4
lines), `R/re-formula.R` (3 lines), `R/conditional-effects.R` (2
lines), `R/compat.R` (one row's text), `R/frame.R` (the two anova key
functions only), `R/parse.R` (the registration function).

dev: `dev/test-backlog.md` (7 CLOSED lines, the "From lane silent3"
subsection), `dev/silent3-*` scripts and this file.

Compat rows changed: `me()` x `fitted` (text only, status "works"
unchanged). No ledger row of `dev/brmsport-*` was edited.

Bump: minor for core (a new argument of an exported function, and a
BREAKING change of `fitted()`); frmtmb.eam and frmtmb.learn need their
frmtmb floor raised to the release that carries
`frmtmb_register_aterm(observed =)`, and a minor bump each (an
`anova()` behavior change). No DESCRIPTION was edited here.

## Not done, and why

- The periodic-body part of 8993 (`frmtmb_mean_unsettled`) keeps the
  11-node value: that mean can be finite, and the user's decision named
  the infinite case.
- The alias lift does not run on the sparse joint-covariance route
  (latent residual fits); filed.
- The Q-column defects found while measuring item 5 and the one-row
  mixture `predict()` stop are filed, not fixed: outside the items.

## Defects found and filed (dev/test-backlog.md, "From lane silent3")

- fitted() theta at a new level drew one theta (MEDIUM): filed and closed.
- Q columns of an old level collapse beside a new level (MEDIUM, silent).
- Q97.5 2.74e9 on the lognormal mixture at sz 3 (LOW).
- predict() on a mixture with one newdata row stops (MEDIUM, loud).
- Alias lift absent on the sparse route (LOW).
- Smooth-sd retry below the far start (LOW).

## Fix round (review `dev/reviews/2026-12-06-silent3.md`, verdict FIX)

### R1. MEDIUM: the alias lift read only a split the SE check flagged

I reproduced the finding by rerunning `dev/reviews/silent3-rv-alias.R`
on the round-1 build (the review's `alias-after.log`). On exact seeds 2,
4 and 7 the (1 | g) SE was 341.5 to 1064.5, 145.2 to 1003.9 and 0.5656 to
91.03, with `lost 0` and no warning. In the round-1 sweep, 63 of 168
draws (all of seeds 2, 4 and 7) kept a finite SE with no warning.

Fix: `re_alias_null()` (R/predict.R) reads the alias from the design.
- Two blocks alias when every column of one is a column of the other,
  level for level and component for component. Each column is keyed by
  its predictor, its rows and its values (`%.17g`).
- A block is skipped if it is smooth, gp, hsgp or latres, if its levels
  are coupled, or if its `b_idx` differs from its `c_idx`.
- The direction in theta is the null space of the Jacobian of
  `vec(G_a + G_b)` (central differences, SVD, tolerance 1e-6 of the
  largest singular value). It is kept only where it moves both blocks.
- The inner positions move by `J = -Qrr^-1 Qrf`, and the direction is
  appended to `jc$null` in `get_joint_cov()` only where
  `joint_move_aliases()` finds that it moves no fitted predictor.
  `joint_move_aliases()` is the round-1 check, now shared.
- `re_view()` now keeps `re_blocks_fit` beside `linpreds_fit`.
- `se_pred_warn()` (R/se-check.R, one small hunk) names the aliased
  terms.

The sparse latent-residual route is still out of scope; it stays filed.

After the fix, `silent3-rv-alias.R after` (`dev/silent3-rvalias-after.log`):

```
exact seed 2: lost 0 | (1|g) SE NaN x4 W[frmtmb_se_lost_prediction] | both 0.1546 0.1531 0.1553 0.1553 W[]
exact seed 4: lost 0 | (1|g) SE NaN x4 W[frmtmb_se_lost_prediction] | both 0.1548 0.1532 0.1541 0.1520 W[]
exact seed 7: lost 0 | (1|g) SE NaN x4 W[frmtmb_se_lost_prediction] | both 0.1592 0.1552 0.1505 0.1496 W[]
exact seed 1: lost 2 | (1|g) SE NaN x4 W[frmtmb_se_lost_prediction] | both 0.1651 0.1639 0.1665 0.1714 W[]
near aliases (one_row, merge2, five_rows; seeds 1, 3, 5): every (1|g) and
both-term SE equal to the review's printed digits, no warning
```

Part 3 of that script (the saved 0.87.1 fit, REML seed 1) stopped
because its `.rds` is not on disk. REML seeds 1 and 2 are in the
rewritten test instead.

Sweep, `dev/silent3-alias-perturb.R` (reference BLAS): `PERTURB draws
168 lost 105 silent 0 bad 0`. The SE check still loses the split on 105
of the 168 draws, and every draw now reads NaN with one warning.

Test: `test-se-lost-re-predict.R` asserts NaN and one warning on ML
seeds 1 to 8 and REML seeds 1 and 2, with the both-term SE finite and
unwarned. The not-lost branch is gone. The near-alias variants (one row
moved, two levels merged, five rows moved; seeds 1, 3 and 5) are
asserted finite and unwarned.

### R2. MEDIUM: marginaleffects' averages dropped the NA rows in silence

Reproduced (`silent3-rv-me.R after`, round-1 build): `avg_predictions`
read 2.368463, `avg_comparisons` 1.138932, `comparisons` returned 2 rows
of 3, and `avg_slopes` read 0.9299356. On 0.87.1 (the review's
`me-before.log`) these were 2.275537, 1.094247, 3 rows and 0.8934499.

What frmtmb controls: only `get_predict()`'s column of estimates. In
marginaleffects 1.0.0, `get_by()` averages with `na.rm = TRUE` and
`comparison_plan_build_frequentist()` keeps `which(!is.na(estimate))`
(read with `dev/silent3-me-src.R`). An NA therefore cannot carry into an
average. Inf would carry into `avg_predictions()` only: a comparison or
slope of Inf against Inf is NaN, and that row is dropped too. So the NA
stays.

Superseded by the user's decision of 2026-12-06 (refuse); see "Refusal
in marginaleffects" below. The round-1 fix was a warning:
`get_predict.frmtmb_fit()` (R/interop.R) muffled the proven
`frmtmb_mean_not_finite` warning of the mean it reads (not the
unsettled one) and gave `interop_mean_na_warn()` in its place, with
class `c("frmtmb_interop_mean_na", "frmtmb_mean_not_finite")`. It said
that the rows read NA, that avg_predictions(), comparisons(),
avg_comparisons() and avg_slopes() report the other rows only, and that
the exact average is infinite. The values were unchanged:

```
silent3-rv-me.R after (dev/silent3-rvme-after.log)
avg_predictions 2.368463 | avg_comparisons x 1.138932 | comparisons x 2 rows
avg_slopes x 0.9299356
warnings: 245 frmtmb_interop_mean_na (in all four calls), 4
frmtmb_interop_se_part, 4 marginaleffects "not known to be supported"
```

The 245 count is the same count of `frmtmb_mean_not_finite` that the
round-1 build gave: one per `get_predict()` call, as before.
Limitation: under `vcov = FALSE`, `comparisons()` makes only its
estimate pass, inside marginaleffects' `myTryCatch()`, which muffles
warnings there. Test: `test-predict-draw-mean.R`, "marginaleffects says
which rows its averages leave out".

### R3. LOW: boundary sd

Documented in `?fitted.frmtmb_fit` and NEWS, using the review's numbers
(fitted sd 1.92e-5, 0.87.1 plug-in 1.93343, NA now). There is no
special case.

### R4. LOW: pooled_order() names

`pooled_order()` now takes the counts unnamed. Filed and closed in the
backlog. `test-pooled-anova.R` compares a mids fit with the list of its
completed data sets; per the review, the base stops there with
"imputation NA has NA observations".

### R5. Nits

- The roxygen now says "0.29 to 0.40", as NEWS and the commit message
  do.
- The NEWS scope for the theta fix now covers a mixture with a group
  term on any theta, with the review's numbers: 0.379853 before and
  0.369062 after for theta2 with `theta1 ~ 1 + (1 | g)`, `theta2 ~ 1`.
- frmtmb.learn has a behavioral test: `anova()` of two `ts_par7()`
  fits, 20 of the second-stage choices flipped, is refused, and the same
  choices compare.

### Fix-round pass

`dev/silent3-fix.sh`, 04:44:14 to 09:38:03 (`dev/silent3-fix.log`).
Every per-file log names the lane library for frmtmb (78 of 78 `lib:`
lines). Each of the 27 session logs loads frmtmb from the lane library.

The nine changed files, one per process, on the reference BLAS, OpenBLAS
0.3.26 with LAPACK and OpenBLAS 0.3.32 with LAPACK (`dev/silent3-fixref.log`,
`dev/silent3-fixob0.3.26.log`, `dev/silent3-fixob0.3.32.log`). The
counts are the same on all three, every file fail=0 err=0 skip=0
warn=0:

```
test-confint-anova.R 53 | test-pooled-anova.R 73 | test-mixture-weight-se.R 29
test-se-lost-re-predict.R 82 | test-predict-draw-mean.R 150
test-smooth-sd-refit.R 66 | test-marginaleffects-re.R 59
eam test-anova-dec.R 4 | learn test-families.R 50
```

Sweep on both OpenBLAS copies: `PERTURB draws 168 lost 105 silent 0
bad 0`, as on the reference BLAS.

frmtmb.eam and frmtmb.learn suites, one file per process
(`dev/silent3-fixext.log`): `FIXEXT ran 51 of 51`, pass 2342, fail 0,
err 0, skip 18, warn 0. The skips are the Stan tier (11), the scale
tier (5) and the slow-sampler gate (2), gated by
`FRMTMB_BRMS_FIT_TESTS` and `FRMTMB_SCALE_TESTS`.

R CMD check --as-cran: frmtmb `Status: 1 NOTE` (tests 96 min),
frmtmb.eam `Status: 1 NOTE` (tests 10 min), frmtmb.learn `Status: OK`.
Both NOTEs are "checking HTML version of manual ... Skipping checking
math rendering: package 'V8' unavailable", the expected one, which is
not new.

Sessions (`dev/silent3-fixsessions.log`): `FIXSESSIONS ran 27 of 27`.
- frmtmb: files=363/376 in every order (pass 29994, 30168 and 30278),
  fail=1 each. That failure is `test-codemeta.R` (codemeta.json 0.87.0
  against DESCRIPTION 0.87.1). It is pre-existing at 259949fc, as in the
  first pass, and this lane does not touch the file.
- The 13 files without a row are the gated brms files, as before.
- Every other package: all files, fail 0, err 0, warn 0. learn passes
  479 in each order, 2 more than before, from the new `anova()` test.
- There are 70 LEAK lines, every one tagged `[with load of ...]` or
  `[extension session state]`. There are 0 untagged.

### Once per call (coordinator, item 4; superseded)

The 245 warnings were one per `get_predict()` call: 35 from
`avg_predictions()` and 70 from each of `comparisons()`,
`avg_comparisons()` and `avg_slopes()` (`dev/silent3-rvme-after.log`).
The `interop_said()` dedupe brought that to one per call
(`dev/silent3-rvme-dedupe.log`: 4 warnings, one per call). The refusal
below replaces the warning, and `interop_said()` is removed: it had no
other use.

The R CMD check of frmtmb on that build (`dev/silent3-dedupe.sh`,
`DEDUPE DONE 12:13:15`) gave `Status: 2 NOTEs`, with tests OK [118m].
- **"checking HTML version of manual ... NOTE"**, "Skipping checking
  math rendering: package 'V8' unavailable": the expected one, and not
  new.
- **"checking examples ... [110s] NOTE"**: `frm_hazard_reads` took user
  2.73 s and system 0.28 s, so 3.01 s of CPU, against 12.93 s elapsed.
  CPU is below the 5 s line, and elapsed is 4.3 times CPU, so the time
  is waiting on a loaded machine.
  - The example is `frm_hazard_reads("frmtmb")`. It scans the installed
    code for `$` reads on hazard containers. It runs none of this diff,
    and `R/hazard-containers.R` is not changed.
  - The examples step was OK in this lane's two earlier checks.

The build picked up the 82-column wrap. `R/predict.R` was last written
at 09:42:59.998, before `== frmtmb build 09:43:00`. In any case the wrap
is whitespace inside one call.

### Refusal in marginaleffects (user decision of 2026-12-06)

The user decided to refuse. Where a row is predicted on the response
scale and its expected response is infinite, all six calls stop with an
error of class `frmtmb_interop_mean_na`: predictions(),
avg_predictions(), comparisons(), avg_comparisons(), slopes() and
avg_slopes(). The error names the rows and tells the user to drop
them, give them a level the fit saw, or predict with `re_formula = NA`.
It does not carry `frmtmb_mean_not_finite`, which is a warning class: a
handler that muffles that warning would meet an error with no
`muffleWarning` restart.

Where it is raised. `get_predict.frmtmb_fit()` refuses
(`interop_mean_na_stop()`), but marginaleffects 1.0.0 makes every first
prediction through `get_predict_error()`: `prediction_plan_build()`,
`comparison_plan_build()` and `predictions_hi_lo_*()` all call it
(`dev/silent3-me-src3.R`). Its `myTryCatch()` catches the error and
stops again with `stop_sprintf()`: "Unable to compute predicted values
with this model. ... In addition, this error message was raised: <our
message>" (`dev/silent3-me-fallback.log`). So the error is not
swallowed, but its class is lost and its text comes after
marginaleffects' own. The frame that keeps it is
`sanitize_model_specific()`. `sanitize_model()` calls it from
`marginaleffects_init()` with `newdata` and the user's dots, before any
prediction and outside every `myTryCatch()`. The method
`sanitize_model_specific.frmtmb_fit()` (registered with
`S3method(marginaleffects::sanitize_model_specific, frmtmb_fit)`; the
generic is not exported) reads the rows (`interop_inf_rows()`) and
refuses there. It skips a link-scale call: it reads `type` from the
predictions(), comparisons() or slopes() frame (`interop_call_type()`).
Where `newdata` is not a data frame, the `get_predict()` refusal is
the fallback.

Measured (`dev/silent3-me-refuse.R <arm>`, review's case, seed 7102):

```
after, nd = (x = 0, 0, 1; g = new, 3, 5), allow_new_levels = TRUE:
all 6 calls x vcov TRUE and FALSE: ERROR
  [frmtmb_interop_mean_na,frmtmb_error,error,condition]
  "Of the 3 rows marginaleffects predicts, 1 (row 1) has an infinite
   expected response: ..."
before (0.87.1), the same 12 calls: 2.089685690 1.952018379 2.784907775
  (predictions), 2.275537281, 1.004875618 0.938674981 1.339189877,
  1.094246826, 0.8204784918 0.7664258329 1.0934452690, 0.8934498646
nd2 = (x = 0, 1; g = 3, 5): the 12 lines of the after log are identical
  to the before log (diff empty): predictions 1.952018379 2.784907775,
  avg_predictions 2.368463077, comparisons 0.938674981 1.339189877,
  avg_comparisons 1.138932429, slopes 0.7664258329 1.0934452691,
  avg_slopes 0.929935551
```

`comparisons(vcov = FALSE)` refuses with the class: the refusal comes
from sanitize, before its estimate pass inside `myTryCatch()`.

Test: `test-predict-draw-mean.R`, "marginaleffects refuses rows whose
mean is infinite". Each of the six calls, with vcov TRUE and FALSE,
expects the class and "(row 1) has an infinite expected response". A
link-scale `avg_predictions()` runs. On nd2, `avg_predictions()`
equals the mean of `fitted()` (ratio 1e-8) and every call gives finite
estimates.

The probe ran on the build before the last edit, which only suppresses
the precheck's own warnings; the tests below ran on the last build.

Every core test file that calls marginaleffects, and `test-interop.R`
(20 files), one per process on the lane build
(`dev/silent3-refuse.log`): `REFUSE ran 20 of 20`, every file fail=0
err=0 skip=0 warn=0. Among them: `test-predict-draw-mean.R` pass=164,
`test-marginaleffects-re.R` 59, `test-interop.R` 45,
`test-marginaleffects-args.R` 57, `test-me-newdata.R` 180. No other
test used the old warning (grep for `frmtmb_interop_mean_na`).

PENDING: R CMD check of frmtmb in `dev/silent3-refuse-check.sh` (log
`dev/silent3-refuse-check.log`, last line `REFUSECHECK DONE <time>`).

Files changed in this step, for the re-merge: `R/interop.R`,
`NAMESPACE` (the new `S3method(marginaleffects::sanitize_model_specific,
frmtmb_fit)`), `R/compat.R` (the `me()` x `marginaleffects` row's text),
`NEWS.md`, `tests/testthat/test-predict-draw-mean.R`, and this file.
`R/predict.R` was not changed in this step.

## Provenance grep

After the fix round, I searched the 1249 lines added to shipped files
(R/, man/, tests/, NEWS and the two extensions' R/, tests/ and NEWS) for
`dev/`, "silent3", "lane", "round of", `rellib`, "review", em dashes
and the backlog numbers 5258, 5300, 5307, 5657, 5877, 6165 and 8993.
There were 0 hits. Lines above 80 columns: the `me()` x `fitted` row
string of R/compat.R, which follows that file's convention, and one
82-column line in R/predict.R, now wrapped (formatting only).

## Commit message

```
frmtmb: silent defects; NA and refusal where a mean is infinite

fitted() on a new row whose draws reach a lognormal's sigma (a me()
value, a latent or a new level's effects) reports NA as Estimate and
Est.Error, keeping the frmtmb_mean_not_finite warning and the draw's
quantiles in the Q columns (BREAKING; user decision of 2026-12-05).
The exact mean is infinite there, and the 11-node Gauss-Hermite mean
read 222685 on mixture(lognormal, lognormal) with sigma1 ~ me(zo, sz)
at a sigma link sd of 0.555 (data seed 7201), where means of 4000 draws
read 2.455 to 2.666 over draw seeds 1 to 20. conditional_effects()'s
se__ is NA on those rows; a row whose draws do not reach sigma keeps
its mean (level 3 beside a new level, seed 7102: 1.952018 in both
arms). It holds at any positive draw size: a group sd fitted at 1.92e-5
read the plug-in 1.93343 and reads NA. The periodic-body net
(frmtmb_mean_unsettled) is unchanged.

marginaleffects 1.0.0 averages with na.rm = TRUE and drops a
comparison row whose estimate is NA, so an NA cannot carry into an
average, and Inf would carry into avg_predictions() alone (Inf - Inf is
NaN, which is dropped too). Over rows (x = 0, 0, 1; g = new, 3, 5),
avg_predictions() read 2.275537 on 0.87.1 and 2.368463 with the NA (the
mean of the two finite rows), avg_comparisons() 1.094247 and 1.138932,
avg_slopes() 0.8934499 and 0.9299356, and comparisons() returned 2 rows
of 3, all with no word of it. By the user's decision of 2026-12-06,
predictions(), avg_predictions(), comparisons(), avg_comparisons(),
slopes() and avg_slopes() now stop on the response scale with an error
of class frmtmb_interop_mean_na that names the rows (BREAKING). It is
raised in sanitize_model_specific.frmtmb_fit(), which marginaleffects
calls with newdata before any prediction. The same refusal in
get_predict() is the fallback: marginaleffects makes its first
prediction inside get_predict_error()'s myTryCatch(), which stops again
with its own text ahead of ours and drops the class, under vcov = FALSE
too. All 12 calls (six functions, vcov TRUE and FALSE) refuse with the
class. Without the new level, (x = 0, 1; g = 3, 5), the same calls print
the numbers of 0.87.1 to ten digits (avg_predictions 2.368463077), and
a link-scale call runs.

fitted(dpar = "theta<k>") at a new level drew theta<k>'s effect alone,
while the weight is a softmax over every theta: on theta1 ~ (1 | p | g),
theta2 ~ (1 | p | g) (data seed 1) it read 0.426050 where 1e6 draws on
both thetas average 0.386828; it reads 0.387028. With theta1 ~ 1 +
(1 | g) and theta2 ~ 1, theta2 read 0.379853 and reads 0.369062.
frm_linpred(se.fit)
added the new level's variance per theta as independent: 2.06 to 5.28
times g' S g at correlations 0.68 to 0.93 (data seeds 1 to 3); it is
now taken jointly (extra_var_grad(), shared with predict_mean_se()),
ratio 1.000000000.

anova() reads a registered addition term declared observed:
frmtmb_register_aterm(observed = TRUE), default FALSE (a covariate, as
vint()). Two fits with other values of such a term, or one with and one
without it, are refused. Two wiener fits of the same times with 30 of
300 dec() values flipped compared with an LRT statistic of -77.5 (data
seed 7); they are refused, and dec(upper) against the same boundaries
as a factor, or in reversed row order, still compares (1.32206).
Pooled anova() of two frm_multiple() fits compared row counts only; it
now runs anova()'s same-data check (rows, values, cens(), weights(),
me()) per imputation: other y in one imputation compared at statistic
14.1443, weights() at 50.9749, cens() at 7.69042 (data seed 21), and
are refused; the same imputations still compare (0.0844946).
pooled_order() takes the observation counts unnamed:
mice::complete(action = "all") names its list, and a mids fit against
the list of its own completed data sets stopped with "imputation NA has
NA observations in one fit and NA in the other" on the names alone.

Two aliased group terms, (1 | g) + (1 | g2) with g2 a relabeled g: the
likelihood reads sd_g^2 + sd_g2^2 only, at every parameter value, yet
fitted(re_formula = ~ (1 | g)) kept a finite SE: 0.29 to 0.40 where the
SE check lost the split (ML seeds 1, 3, 5, 6, 8; REML seeds 2, 5), and
0.57 to 1231 with no warning where its first tier passed it (ML seeds
2, 4, 7, curvature along the split 6.4e-7 to 2.7e-6; REML seed 1). The
alias is now read from the design (re_alias_null()): two blocks whose
columns are the same columns, level for level and component for
component. The direction in theta is the null space of the Jacobian of
vec(G_a + G_b), kept where it moves both blocks, and the inner
positions move by J = -Qrr^-1 Qrf; it joins the prediction covariance's
lost directions where it moves no fitted predictor
(joint_move_aliases(): max |X m + Z m_b| <= sqrt(eps) max |m_b|; along
the split each b_g moves by 0.19 to 0.43 and b_g + b_g2 by at most
1.4e-14). The same check lifts a lost direction the SE check found
(joint_cov_lift_alias()). Every such row reads NaN with the
frmtmb_se_lost_prediction warning, which names the two terms;
both-term SEs are unchanged. Over y * (1 + 2e-15 k), k = 0..20, seeds 1
to 8, the check loses the split on 105 of 168 draws and 0 of 168 are
silent (63 were), on the reference BLAS and OpenBLAS 0.3.26 and 0.3.32.
Near aliases (one row moved, two levels merged, five rows moved; seeds
1, 3, 5) print the same SEs as 0.87.1 with no warning. re_view() keeps
the fit's designs and blocks (linpreds_fit, re_blocks_fit), because a
re_formula view shares the fit's cache.

sd_up_escape()'s kept run now gets check_map_unbounded(), as the
smooth-sd refit's does: a kept run forced to stop at an infinite-density
end gave no warning. nonfinite_not_converged() is not needed there: a
run is kept only with a finite objective.

smooth_sd_start(): a retry whose offset below the scale is not below
the stop starts that far below the stop, and one its bound holds at the
stop is not read. On y ~ exp(B), B ~ s(x1) + s(x2) at y * 1000 (data
seeds 1 to 3) with the far start not finite, every sd was sent up from
log(scale) 5.87 to 5.95 by a tie at the stop; it now starts down
(-4.537, -2.613, -2.695, -2.271).

frmtmb.eam registers dec() as observed; frmtmb.learn registers stage2()
as observed (ts_par7() scores the stage-two choice), reward() and
payoff() as covariates. Two ts_par7() fits with 20 of 800 second-stage
choices flipped are refused; the same choices compare. Both extensions
need frmtmb (>= 0.88.0): their .onLoad() passes observed =.
```
