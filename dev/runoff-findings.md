# Lane runoff (round R2): findings

Worktree `frmtmb-wt-runoff`, branch wt-r90-runoff off a7d3a6d2. Library
`wt-runoff-lib` (frmtmb 0.89.1 plus this lane), base rellib-r31. Every log
header prints RTMB 3.0, frmtmb and brms 2.24.0.

## What changed

Package files:

- `R/se-check.R` (shared, small hunks):
  - new `se_runoff_lose(fit, pars, N)`, beside `sdr_sep_lost()`. Both
    fit-end checks call it. It records the run-off parameters and their
    directions in the cache and applies `sdr_runoff_lost()` to an
    sdreport the fit already took.
  - new `sdr_runoff_lost()`. The named rows and columns of `cov.fixed`
    are NaN, reason "runoff". A "flat"/"nocurv" label of a named
    parameter becomes "runoff"; a measured "limit" keeps its label. What
    predictions and draws read (`cov_fixed_prop`, `cov_fixed_root`)
    holds the directions N: `V - V N (N'V N)^-1 N'V` and its factor. N
    joins `se_null`.
  - review fix: `se_runoff_lose()` takes `decay`, which a caller sets
    TRUE only for a link on an allow-list (`se_runoff_decay_links`:
    logit, probit, probit_approx, cloglog; ordbeta: xi identity and
    every positive kappa link, `se_runoff_decay_xi`,
    `se_runoff_decay_kappa`), and marks N's columns (attributes `limit`
    and `runoff`); `sdr_runoff_lost()` keeps the marks of `se_null` when
    it appends N, marks the Hessian's own column of the run-off (in the
    span of N) the same way (new `se_null_runoff_mark()`), holds N even
    where the Hessian lost every named parameter (re-review R1): a
    direction lost before is projected off, the others are held as
    before, over the directions that still have variance;
    `jc_nonest_null()` asks a decaying run-off column's move per unit
    against `se_runoff_move` (new, 1e-3) of the standard error, with a
    loading at rounding size counted as none;
    `sdr_flat_lost()` appends with `joint_null_add()` and
    `jc_drop_boundary()` subsets with the marks (re-review R3).
  - new `se_runoff_labels()`: the same labels for the certificate's
    evidence when no sdreport is taken yet.
  - `sdr_rescue()`: applies `sdr_runoff_lost()` after the separation
    step, so every later sdreport has the NaN.
  - `se_lost_clauses()`: a "runoff" clause, which names what the fit's
    own verdicts hold (a thres() threshold, an ordbeta() cutpoint).
  - `se_report()`: a "limit" loss of a mean coefficient that has a known
    kind and does not rise (`se_limit_edge()`) is an edge verdict,
    reason "runoff", not "lost_se".
- `R/cert.R` (shared, small hunks): new reason row
  `r("runoff", "edge", "warning")`; ordbeta_no_max and thres_unplaced
  move from "se" to "edge"; `cert_evidence()` reads
  `se_runoff_labels()`; the roxygen Levels text of edge and se (not the
  scope text, which startchk owns).
- `R/thres.R`: `thres_fit_check()` names the run-off parameters with
  the new `thres_runoff_pars()`, calls `se_runoff_lose()`, and its
  warning says the thresholds have no standard error. Under
  `sum_to_zero`, only the gaps between unplaced thresholds are named;
  with none, no verdict.
- `R/families-ordbeta.R`: `ordbeta_fit_check()` calls
  `se_runoff_lose()`. With no exact 0 alone, the new
  `ordbeta_runoff_dirs()` gives the direction xi falls along with
  `xi + kappa` held (null space of the Jacobian of `xi + kappa`), so a
  contrast of `xi ~ g` that does not move `xi + kappa` keeps its SE.
  The roxygen section "Data with no 0 or no 1".
- `man/frmtmb-certificate.Rd`, `man/ordbeta.Rd`: roxygen.
- `NEWS.md`: three bullets under `# frmtmb (development version)`, two
  BREAKING.
- Tests: `test-ordinal-disc-thres.R`, `test-ordbeta.R`,
  `test-se-limit.R` (see "Tests").

Files outside the lane's area: `R/cert.R` (reason rows, the Levels
text, one line of `cert_evidence()`, a comment on the ord_degenerate
row), `R/se-check.R`'s `se_report()`, `sdr_rescue()`,
`se_lost_clauses()`, `sdr_flat_lost()` (one line), `jc_drop_boundary()`
(the marks) and `jc_nonest_null()` hunks, `R/predict.R`
(`joint_cov_repair_meta()`, `joint_null_add()` and `jc_at()` carry the
`runoff` attribute beside `limit`, a few lines each), and
`tests/testthat/test-cert-flat.R` (one level assertion in the
degenerate-mixture test). No other lane's function is touched. certlow owns `brms_fixef_extra_vcov()`; it is not touched.

## Item 2: the level, and the rule

Rule: a parameter whose maximum likelihood estimate does not exist
because the likelihood keeps rising toward the end of its range, so that
its SE is NaN and the other SEs are those of the model at that limit, is
level "edge". It is the same verdict as separation, which the design's
section 4 lists under edge ("a coefficient at the end of its range,
separation"). Section 4 says the edge SEs "do not exist and are NaN" and
"the other SEs are those of the edge model"; with this lane both hold
for the run-off cutpoints, so they are edge. Kind: a warning, as 0.88.0
gave (the design: no edge condition changes type).

The same rule settles the LOW record item: a mean coefficient run off
(se_report()'s "limit" loss with a known kind that does not rise) moves
from se (`lost_se`, `frmtmb_cert_se`) to edge (reason "runoff",
`frmtmb_cert_edge`). BREAKING in NEWS. A limit that rises
(limit_rise) stays se: there the estimate exists and its SE is not
known, which is the se level's meaning.

Precedence is unchanged: an edge beside a not-certified level folds into
that level (`cert_emit()`). The ordbeta fixture shows it: on 1 of 20
draws the fit is "short" (gradient) with ordbeta_no_max among its
reasons.

### Where the rule stops: the ordinal mixture verdicts (main's question)

Decision: ord_degenerate and ord_unplaced both stay se. The rule does
not reach them, for three reasons:

1. The rule needs all three of its conditions. The MLE does not exist,
   the named SE is NaN, and the other SEs are those of a limit model.
   For a degenerate mixture component the third fails. The limit is
   another model: a step-function component, a tie with another
   component, or a closed category. The component's warning explains
   the lost SEs of the parameters it holds, beyond the run-off threshold
   (0.89.0's release review F1: the SEs it explains "mean nothing").
   That is the se level's meaning, not the edge's.
2. ord_unplaced names a threshold whose SE is finite and above the cut.
   Nothing has measured that the MLE does not exist there; the check
   cannot tell a run-off from a weakly placed threshold. Under the rule
   it is se.
3. Which of the two a fit gets moves with rounding (0.89.1's CI
   failure). One level for both is required, so the user never sees the
   level flip, and se is the only level both meet.

The lane does not change either verdict (`mixture_ord_degenerate_check()`
is not touched). A component's run-off threshold is NaN already, with
reason "degenerate". Only the run-off parameters of a family that has
one model at the limit (thres() with a category no row takes, ordbeta()
with no row at an end, a mean coefficient with all counts at a bound)
are edge. The why is now a comment on the ord_degenerate row of
`cert_reasons` (`R/cert.R`).

Pin: test-cert-flat.R's "a degenerate mixture component's record holds
its parameters" now asserts the level on each of its four ulp draws,
whichever of the two reasons the draw gets: "se", or "short" where a
code or gradient reason is present. The test "... is an SE verdict
under every check_se" already asserts "se" and `frmtmb_cert_se`.

Measurement (arm L of `dev/runoff-ordeg.R`, `dev/runoff-ordeg/L-*.log`,
lane build; arm A the same on rellib-r31). Both reasons are marked, on
47 fits in the seven files:

- ord_degenerate: 17 fits, 14 se and 3 short.
- ord_unplaced: 30 fits, 26 se and 4 short.
- No fit with either reason is at edge or certified on either build.
- Arms A and L agree line for line (level and reasons). One fit
  (test-ordinal-mixture.R k 60) carries thres_unplaced, which is now
  edge, beside ord_unplaced. It stays se, because se comes before edge
  in the level order.

test-cert-flat.R with the new level assertion:

- reference BLAS: pass=1434 fail=0 err=0 warn=0
  (`dev/runoff-tests/plain.log`);
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK: pass=1434 fail=0 err=0 warn=0
  each (`dev/runoff-tests/after.log`, `ob<ver>-test-cert-flat.log`).

## Acceptance

Fixtures (`dev/runoff-fixtures.R`): data drawn from the model, 20 ulp
draws each (`x * (1 + 2e-15 k)`, k = 0..19), run on rellib-r31 and on
the lane build by `dev/runoff-accept.R`, scored by
`dev/runoff-score.R`. Log `dev/runoff-score.log` (rows: 700), headers
in `dev/runoff-accept-{before,after}.log`. Run-off kinds:

- ordbeta_no_max: `ordbeta_no0` (no exact 0, `y ~ x`) and
  `ordbeta_no0_xig` (`bf(y ~ x, xi ~ g)`).
- thres_unplaced: `thres_probit` (cumulative probit, thres(4), 3
  categories taken), `thres_acat`, `thres_sum_to_zero`.
- Controls without run-off: `thres_all`, `ordbeta_both`.

From the log (fin.bef: draws where a named SE was finite on rellib-r31;
nan.aft: draws where every named SE is NaN with reason runoff or limit on
the lane build; others=: draws where every other SE is identical; max|rel|:
the largest relative change of another SE; moved: the largest relative
change of another parameter's SE in what predictions read, over the draws
where every named SE was finite before):

```
fixture            draws level before               level after                 fin.bef  nan.aft  others=   max|rel|      moved    codes
ordbeta_both          20 certified :20              certified :20                     -        -       20          0       -Inf     0:20
ordbeta_no0           20 se ordbeta_no_max:19,short gradient,ordbeta_no_max:1 edge ordbeta_no_max:19,short gradient,ordbeta_no_max:1       18       20       20          0   4.46e-09     0:20
ordbeta_no0_xig       20 se ordbeta_no_max:20       edge ordbeta_no_max:20           19       20       20          0   7.35e-08     0:20
thres_acat            20 se thres_unplaced:20       edge thres_unplaced:20           20       20       20          0   5.77e-10     0:20
thres_all             20 certified :20              certified :20                     -        -       20          0       -Inf     0:20
thres_probit          20 se thres_unplaced:20       edge thres_unplaced:20           20       20       20          0       -Inf     0:20
thres_sum_to_zero     20 se thres_unplaced:20       edge thres_unplaced:20           20       20       20          0   1.82e-11     0:20
```

- Each run-off kind: on rellib-r31 a named SE is finite on 18, 19, 20,
  20 and 20 of 20 draws. On the other draws the Hessian analysis had
  already lost them as "flat" (level se either way). On the lane build
  every named SE is NaN with its reason on 20 of 20 draws of every
  fixture. Draw-0 SEs on rellib-r31: ordbeta_no0 xi 677.3, kappa
  31.451; xig xi 1297.24, kappa 59.306; acat tau_raw_3 7218.41,
  tau_raw_4 46918.2; probit tau_raw_3 195.35 (tau_raw_4 lost as flat
  already); sum_to_zero tau_raw_3 4813.9.
- Each other parameter's SE (`vcov()`): identical to rellib-r31 on 20 of
  20 draws in every fixture, max|rel| 0. What predictions read moves by
  at most 7.35e-08 of itself (the inverse without the run-off
  directions).
- Review rerun on the final build (`dev/runoff-accept-after2.{log,tsv}`,
  scored in `dev/runoff-score2.log`): the same table, except what
  thres_probit's predictions read. Before the review fix nothing was
  held there (moved 0 on 20 of 20 draws; the score's "-Inf" column
  skips the fixture, because tau_raw_4 had no SE on rellib-r31). Now
  it moves by at most 1.6e-08 of itself, and summary()/fixef() of the
  derived `Intercept[j]` by at most 1.47e-09/1.6e-08. Every
  `vcov()` SE stays identical.
- summary()/fixef()/confint(), where finite on both builds: max relative
  change 0 except thres_acat (summary 5.43e-11, fixef 5.77e-10) and
  thres_sum_to_zero (2.63e-09 both). Those rows are the derived
  thresholds `Intercept[j]`, whose delta method reads what predictions
  read.
- Controls: certified on 20 of 20 draws on both builds; every SE
  identical. Pinned by the tests "every category taken is untouched"
  (thres) and "rows at 0 and at 1 is untouched" (ordbeta): no run-off
  record, `se_lost` empty, no `cov_fixed_raw`.
- The tests are seen to fail on rellib-r31
  (`dev/runoff-tests/focus-before*.log`): test-ordinal-disc-thres
  fail=301, test-ordbeta fail=115, test-se-limit fail=62. On the lane
  build: fail=0 err=0 warn=0 (`dev/runoff-tests/focus-after.log`, and the
  full suites below).

## Item 3: displays

Probe `dev/runoff-probe2.R` (ordbeta seed 1, `bf(y ~ x, xi ~ g)`; the
thres() probit fixture; the poisson all-zero level), logs
`dev/runoff-probe2-{before,after}.log`:

- `vcov()`: run-off rows NaN, no second warning (`warnings 0`); the
  other SEs as before.
- `fixef()`, `summary()` (both tables), `confint()`: NaN for the run-off
  rows; `summary()` prints the "runoff" clause under "Parameters without
  a standard error". ordbeta: `xi_Intercept` and `kappa` NaN, `xi_gb`
  0.40349773 and `xi_gc` 0.39907687 kept.
- `as.data.frame()` of the summary: frmtmb has no
  `as.data.frame.summary.frmtmb` method; it errors on rellib-r31 too.
  The summary's `$fixed` and `$spec_pars` are data frames, and the
  tests read those.
- `fitted()`: ordbeta fitted SEs identical before and after (min
  0.01523). thres(): see "Review response", M1 and M2. The probit
  fixture's P(Y = 4) and P(Y = 5) are NaN with
  `frmtmb_se_lost_prediction` on both builds (400 of 1000); the 11
  P(Y = 3) rows the first lane build lost keep their SEs.
- `diagnose()`: prints the certificate as "Certified, edge" with the
  reason. The certificate's evidence line read "(lost: tau_raw_4 flat)"
  for a fit with no sdreport yet; it now reads both thresholds as
  "runoff" (`se_runoff_labels()`; `dev/runoff-evid.log`; pinned in
  test-ordinal-disc-thres.R).
- frmtmb.sample: `frm_sample()`'s draws come from Stan and read no SE.
  `check_laplace()` reads `sdr_of(fit)$cov.fixed`, so a run-off row
  now has `wald_se` and `sd_ratio` NaN, and its flag rule
  (`%in% TRUE`) does not flag it. Before, the huge Wald SE gave
  `sd_ratio` far under 2/3, which flagged it "questionable". Stan was
  not run. Filed below (LOW).
- Core draws (`predict(draws = )`, `frm_draws`) read `cov_fixed_root`,
  which holds the run-off directions.

## Item 4: the 17 ord_degenerate fits

Script `dev/runoff-ordeg.R`, drivers `dev/runoff-ordeg.sh` (arms A and
B) and `dev/runoff-after.sh` (arms A and L and the replay, log
`dev/runoff-ordeg/driver2.log`). Logs `dev/runoff-ordeg/{A,B,L}-<file>.log`
and `r088.log`. NOT_CRAN=true, one file per process. Each top-level
`frm()` call of a test file is numbered (k). A fit that
`mixture_ord_degenerate_check()` names is marked in its cache with the
reason. After the file, its level is read from its records alone
(`cert_level_of()` of the certificate's reasons and `cert_late`), as
`dev/rel089-flatfix/r5/run1-trace.R` does.

- Arm B, "without the record": rellib-r31 with the verdict put back as
  it was before the record. That is `cert_signal("ord_unplaced")` where
  that condition holds, else the plain `frm_warning()`, patched into
  the namespace. The flat test is included; it named nothing on any of
  the 17.
- Arm A: rellib-r31 as it is.
- Arm L: the lane build (wt-runoff-lib ahead of rellib-r31).
- 0.88.0: bb39de74, extracted with `git show` and installed into
  `wt-runoff-lib/old088` against RTMB 3.0 from rellib-r31
  (`dev/runoff-ordeg/old088-install.log`; the source copy is deleted).
  It has no certificate (`R/cert.R` does not exist at bb39de74), so it
  has no level. `dev/runoff-ordeg088.R` replays arm A's saved `frm()`
  arguments, RNG state and frmtmb options. It lists the conditions each
  fit raises at the fit and at `summary()`. All 17 replayed without
  error.

| Test file | k | without the record (reasons) | rellib-r31 (reasons) | lane build | 0.88.0 conditions |
|---|---|---|---|---|---|
| test-mixture-starts.R | 30 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-mixture-starts.R | 31 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-mixture-starts.R | 34 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-mixture-starts.R | 35 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-mixture-starts.R | 61 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-mixture-starts.R | 62 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-ordinal-mixture.R | 17 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-ordinal-mixture.R | 19 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-ordinal-mixture.R | 37 | edge (limit) | se (ord_degenerate,limit) | se | code 0: degenerate warning |
| test-ordinal-mixture.R | 41 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-ordinal-mixture.R | 45 | edge (limit) | se (ord_degenerate,limit) | se | code 0: degenerate warning |
| test-family-fitend.R | 7 | short (code,gradient) | short (code,gradient,ord_degenerate) | short | code 1: conv_code, conv_gradient, degenerate warning |
| test-family-fitend.R | 8 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-cert-flat.R | 203 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |
| test-linpred-layers.R | 17 | short (code,gradient) | short (code,gradient,ord_degenerate) | short | code 1: conv_code, conv_gradient, degenerate warning |
| test-optima.R | 11 | short (code,gradient) | short (code,gradient,ord_degenerate) | short | code 1: conv_code, conv_gradient, degenerate warning |
| test-ordinal-mixture-draws.R | 2 | certified (none) | se (ord_degenerate) | se | code 0: degenerate warning |

- The record moved 12 fits from certified to se and 2 from edge to se.
  It left 3 short fits short.
- The lane build gives the same level and reasons as rellib-r31 on all
  17. Arms A and L agree line for line on all 47 marked fits, 17
  ord_degenerate and 30 ord_unplaced (`diff` empty).
- 0.88.0 gives the degenerate warning (plain `frmtmb_warning`) on all
  17. The 3 short fits also give `frmtmb_conv_code` and
  `frmtmb_conv_gradient`, at code 1. The cs() fits also give the
  "experimental" warning. 0.88.0 gives no boundary message on
  test-ordinal-mixture k 37 and 45, where rellib-r31 records "limit".
- Every record is raised at the fit; none is deferred.
- Records: 18 ord_degenerate events, 17 of them on fits that `frm()`
  returned. The 18th is the second event inside top-level call 35 of
  test-mixture-starts.R: a fit that call made and did not return
  (presumably a candidate of the start search). The item's "17" is its
  per-file list (7+5+2+1+1+1+1 = 18) less that one.
- Test results:
  - arms A and L: fail 0 in all seven files;
  - arm B: fail 0, except test-cert-flat fail=4, which is 0.89.1's pin
    of the record.
- The first 0.88.0 replay saved no arguments, because `sys.function()`
  inside a trace is not `frm`. Fixed, and rerun.

## Rounding

New SE and warning assertions, run on the reference BLAS and under
OpenBLAS 0.3.26 and 0.3.32 with LAPACK, 4 threads
(`dev/runoff-ob.sh`, runner `dev/runoff-ob1.R`, logs
`dev/runoff-tests/ob.log` and `ob<ver>-<file>.log`):

```
0.3.26 RESULT test-ordinal-disc-thres.R pass=611 fail=0 err=0 skip=0 warn=0
0.3.26 RESULT test-ordbeta.R pass=320 fail=0 err=0 skip=0 warn=0
0.3.26 RESULT test-se-limit.R pass=536 fail=0 err=0 skip=0 warn=0
0.3.32 RESULT test-ordinal-disc-thres.R pass=611 fail=0 err=0 skip=0 warn=0
0.3.32 RESULT test-ordbeta.R pass=320 fail=0 err=0 skip=0 warn=0
0.3.32 RESULT test-se-limit.R pass=536 fail=0 err=0 skip=0 warn=0
```

The same counts as the reference BLAS. The certificate-evidence
assertion was added after this run. The rerun under both builds
(`dev/runoff-tests/full.log`, the "openblas:" line) gives
test-ordinal-disc-thres.R pass=651 fail=0 err=0 warn=0 on 0.3.26 and
0.3.32, with test-ordbeta.R 320 and test-se-limit.R 536 unchanged.
`dev/ciharden-out/` deleted after each run.

Review rerun on the final build (`dev/runoff-predtests.sh`, log
`dev/runoff-tests/predtests.log`, last line "RUNOFF PREDTESTS DONE";
OpenBLAS logs `dev/runoff-tests/obr<ver>-<file>.log`):

```
reference BLAS  test-ordinal-disc-thres.R pass=753  test-ordbeta.R pass=320  test-se-limit.R pass=736  test-cert-flat.R pass=1434
OpenBLAS 0.3.26 test-ordinal-disc-thres.R pass=753  test-ordbeta.R pass=320  test-se-limit.R pass=736  test-cert-flat.R pass=1434
OpenBLAS 0.3.32 test-ordinal-disc-thres.R pass=753  test-ordbeta.R pass=320  test-se-limit.R pass=736  test-cert-flat.R pass=1434
```

All fail=0 err=0 warn=0. `dev/ciharden-out/` deleted (logged). m4:
the treatment-coded end (`y ~ g`, `y ~ g + x`, 20 ulp draws each) passes on every draw under all three BLAS builds, so no draw is se
(the test admits only edge, or short with a short reason), and the
equal pass counts suggest no draw took a different branch between the
builds. Rounding did not move it on these 120 fits.

Every test file that predicts from an ordinal or ordbeta() fit (grep:
an ordinal family or `ordbeta(` or `thres(`, and `fitted(`, `predict(`,
`posterior_epred`, `conditional_effects` or `marginal`), 95 files, plus
test-se-limit.R and test-cert-flat.R: 97 (core 73, frmtmb.sample 21,
frmtmb.eam, frmtmb.latent, frmtmb.spatial 1 each), one per process, on
the final build: 97 of 97, pass=14806 fail=0 err=0 warn=0 skip=119. The
three brms-gated files among them (FRMTMB_BRMS_FIT_TESTS=true): pass=1613
fail=0 err=0 warn=0.

What depends on rounding, and how the tests avoid it:

- ordbeta with no exact 0: on 1 of 20 draws the stop is "short"
  (gradient), and the edge folds into it. The 20-draw test accepts
  "short" when a code or gradient reason is present, else requires
  "edge", and checks the NaN and the kept SEs either way.
- Whether the Hessian loses a run-off parameter as "flat"/"nocurv" or
  the SE check measures a "limit": `sdr_runoff_lost()` relabels the
  first two to "runoff" and keeps "limit". The ordbeta test accepts
  "runoff" or "limit"; both are NaN.
- Which of the two run-off cutpoints the Hessian loses first: the tests
  assert the named set (`expect_setequal`), not the order.
- The poisson all-zero level: the test asserts the reason and class on
  20 ulp draws, not a draw on which an event happens.

## Suites and check

Driver `dev/runoff-full.sh`, log `dev/runoff-tests/full.log`, last
line "RUNOFF FULL DONE". It runs, at most two R processes at once:
OpenBLAS rerun of the thres file; every suite (core and the eight
extensions) one file per process, plain tier; core's brms-gated files;
each suite in one session (forward); R CMD check --as-cran of core in
`dev/runoff-check/`; the equivalence pairs with thres() (p049, p145;
no sampled pair has ordbeta()).

Results (headers: RTMB 3.0 from rellib-r31, frmtmb 0.89.1 from
wt-runoff-lib, brms 2.24.0):

- **Plain tier, one file per process:** 586 of 586 files, pass=45383
  fail=1 err=0 warn=1 skip=303. The two non-zero files, neither from
  this lane:
  - test-codemeta.R fail=1: `codemeta.json` says 0.89.0 and
    DESCRIPTION 0.89.1. That is the tree at a7d3a6d2
    (`git show a7d3a6d2:codemeta.json`), and the lane touches neither
    file. Regenerating codemeta at the 0.90.0 release fixes it.
  - frmtmb.sample test-gev-tmp-xi.R warn=1: Stan's low-BFMI warning.
    It is the open backlog item "A Stan low-BFMI warning escapes a
    frmtmb.sample test".
- **The lane's test files:** test-cert-flat 1434, test-ordbeta 320,
  test-ordinal-disc-thres 651, test-se-limit 536, all fail 0 warn 0.
- **Core's brms-gated files** (FRMTMB_BRMS_FIT_TESTS=true): 13 of 13,
  pass=2274 fail=0 err=0 warn=0. No ported-brms test changes outcome,
  so no ledger row flips as far as the tests read.
- **One session per suite, forward order** (`dev/runoff-tests/sessions.log`):
  - nine of nine sessions, fail 0 and err 0, except core's fail=1, which
    is the same test-codemeta failure;
  - frmtmb.sample warn=1, the same low-BFMI warning;
  - 30 LEAK lines, 0 untagged;
  - core shows files=369/382 and frmtmb.sample 88/93. The files missing
    from the count are the gated files that skip as a whole (core: the
    13 test-brms-suite-*, latres/linpred/me-newdata -brms files;
    sample: 5 test-brms-suite-* files), which leave no row;
  - reverse and preload orders were not run.
- **R CMD check --as-cran of core** (`dev/runoff-check/frmtmb/check.log`):
  "Status: 1 NOTE", the environment's "Skipping checking math
  rendering: package 'V8' unavailable" on the HTML manual. Tests ran
  (69 min), and the examples and vignettes are OK.
- **Equivalence** (`dev/runoff-equiv-out/`, logs
  `dev/runoff-equiv-out-<id>.log`):
  - p049 and p145 are equivalent at L1, "every level agrees", with
    l1_const, l1_grad and l1_extra identical to the record
    (`dev/equiv-data/results.tsv`, 0.89.0). No verdict flips.
  - The equiv-measure log does not print RTMB. Its library path
    (wt-runoff-lib, rellib-r31, user) loads RTMB 3.0 from rellib-r31.

Provenance grep of the added lines of R/, man/, NEWS.md and tests/ for
`dev/`, lane names, "backlog" and item numbers: no `dev/` path and no
backlog reference. "runoff" hits only as the reason name and the
identifiers built on it (decision 1 below).

## For main's decision

Main accepted 1 to 3 (2026-12-13). The ordinal mixture question is
settled above ("Where the rule stops").

1. The reason name "runoff" is the same word as the lane name, so the
   provenance grep hits it in shipped files (`R/cert.R`,
   `R/se-check.R`, the tests, NEWS). It is a reason name, not
   provenance. Recommendation: keep it. Renaming means one
   search-and-replace over the lane's hunks (`"runoff"`,
   `se_runoff_*`, `sdr_runoff_lost`, `thres_runoff_pars`,
   `ordbeta_runoff_dirs`).
2. `sum_to_zero` with one empty top category no longer warns (NEWS
   bullet 3, not marked BREAKING). It was a false warning: the fit has a
   maximum (raw-parameter SEs 0.092/0.104 cumulative, 0.167/0.158
   acat, 0.147/0.142 sratio; `dev/runoff-s2z-before.log`).
   Recommendation: keep it unmarked; it removes a wrong warning.
3. 0.88.0 has no certificate, so item 4 gives it no level, only the
   conditions it raises (accepted; done above).
4. The item's "17 records" is 18 by its own per-file counts and by this
   trace. 17 are on returned fits; the 18th is on a fit inside
   test-mixture-starts.R call 35 that the call did not return.
5. Not from this lane, for the release: `codemeta.json` at a7d3a6d2
   says 0.89.0 against DESCRIPTION 0.89.1. test-codemeta.R fails in
   the plain tier and the core session until the 0.90.0 release
   regenerates it.
6. Not run: the reverse and preload session orders (forward only), and
   Stan for `check_laplace()`.

## Review response (2026-12-14)

Review `dev/reviews/2026-12-14-runoff.md`, verdict FIX. Scripts
`dev/runoff-pred.R` (20 ulp draws, both builds), `dev/runoff-pred-held.R`
(draw 0, moves to the limit), `dev/runoff-probit-held.R`,
`dev/runoff-no0-18.R`; logs in `dev/runoff-pred-out/`
(`before.log` rellib-r31; `after1.log` the M1 build; `after.log` the
final build; `held.log`, `probit-held.log`, `no0-18-after.log`).

### M1: rows the run-off does not move

Cause as the review says: `sdr_runoff_lost()` appended N with
`cbind()`, which dropped `se_null`'s `limit` attribute and left N's
columns unmarked, so `jc_nonest_null()` asked the cosine (1e-6).

The level-range route (`jc_limit_extrap()`, `se_limit_ranges_of()`)
does not fit: it moves the linear predictors of the two mean-response
paths of `R/predict.R`. The category-probability path of an ordinal
fit reads `jc_nonest()` alone, with no predictor list and no value at a
moved threshold, and a run-off has no finite range end. So the fix
asks the same question in `jc_nonest_null()`: N's columns are marked
`limit`, and `runoff` where the direction decays (since the re-review,
an allow-list of links, R5; not ordbeta's xi on log1p, which stops at
-1). A decaying
column loses a row only when the row's move per unit at the estimate
exceeds `se_runoff_move` = 1e-3 of its standard error (`ref`, the
gradient over the positions no null column loads). Along a run-off the
sensitivity decays at least exponentially, so the move per unit at
the estimate bounds the move to the limit; 1e-3 is `se_limit_move`
(0.01) over a reach of 10 units, which covers a rate down to 0.1 per
unit (a discrimination down to 0.1). A cauchit or softit tail and
log1p xi keep the strict test (1e-6); in this round's build cauchit did
not, because the link was read from the wrong field (see R5). Existing marks are kept (`cbind()` replaced), and
the Hessian's own unit column of a named parameter is marked like N's
(`se_null_runoff_mark()`), so a row does not depend on which of the two
lost the parameter.

Found on the way and fixed (not in the review): on thres_probit the
Hessian loses tau_raw_4 as flat, so its column of N has no variance in
`cov_fixed_prop`, N'VN is singular, `solve()` fails, and nothing was
held. tau_raw_3 kept its variance of 3.8e4 in what predictions read
(`probit-held.log`, before the fix). `sdr_runoff_lost()` now holds only
the columns with variance left. This is why the probit fixture showed
"moved -Inf" in the acceptance table (see the rerun bullet there).

Result, thres_probit P(Y = 3): NaN on 11 of 200 rows on all 20 draws
(review, `dev/runoff-rev-out/`, first lane build) -> 0 of 200 on all 20
draws (`after.log`). The run-off moves those rows by at most 5.58e-09,
4.02e-07 of their SE (`held.log`).

Tests:
- `test-ordinal-disc-thres.R` "a run-off direction takes only the
  predictions it moves": `jc_nonest_null()` on a decaying run-off
  column keeps a row moved by 1e-4 of its SE per unit and loses one
  moved by 1e-2. Under the strict test it loses both. No fit, no
  rounding.
- The probit 20-draw test: `fitted()` SEs of P(Y = 1..3) finite on every
  row and P(Y = 4), P(Y = 5) not, with `frmtmb_se_lost_prediction`, on
  each draw that is not short (none is). The margins are 4.0e-7 kept
  against 0.33 lost around the 1e-3 share, so rounding cannot flip a
  row. The same test asserts that `cov_fixed_prop` holds tau_raw_3
  (below sqrt(eps) of the largest kept variance).

### M2: fitted() and predict() on every run-off fixture

Counts of draws, 20 ulp draws each, NaN per category of `fitted()`
(rows NaN / draws), and the draws that warn `frmtmb_se_lost_prediction`.
`predict()` of an ordinal fit has no Est.Error column ("no SE") and
never warns; `predict()` of ordbeta has 0 NaN and 0 warnings on every
draw of both builds.

| fixture | rows | rellib-r31 fitted NaN per cat | warns | first lane build (review) | final build | warns |
|---|---|---|---|---|---|---|
| thres_probit | 200 | 0/0/0/200/200 x20 | 20 | 0/0/11/200/200 x20 | 0/0/0/200/200 x20 | 20 |
| thres_acat | 250 | 0/0/0/0/0 x20 | 0 | 0/0/0/250/250 x20 | 0/0/0/250/250 x20 | 20 |
| thres_sum_to_zero | 250 | 0/0/0/0/0 x20 | 0 | 0/0/0/250/0 x20 | 0/0/0/250/0 x20 | 20 |
| ordbeta_no0 | 300 | 0 x19, 300 x1 (short) | 1 | the same | 0 x19, 300 x1 (short) | 1 |
| ordbeta_no0_xig | 300 | 0 x20 | 0 | - | 0 x20 | 0 |
| ordbeta_no1 | 200 | 0 x20 | 0 | - | 0 x20 | 0 |
| thres_all (control) | 250 | 0 x20 | 0 | - | 0 x20 | 0 |
| ordbeta_both (control) | 300 | 0 x20 | 0 | - | 0 x20 | 0 |

Levels: se on rellib-r31, edge on the final build, except the one
short ordbeta_no0 draw (k 18) on both.

Is each NaN a real loss? `held.log`, draw 0: each run-off direction's
leading parameter moved by t = 0.5 to 40 and the rest re-optimized (the
profile), on the side where the objective does not rise; every step to
t = 40 is within 1e-6 of the objective at the estimate for all six
fixtures. The move to the limit is compared with the SE with the
run-off held (the delta method by hand over `cov_fixed_prop`; on the
kept rows it equals this build's SE: max |rel| 0 for thres, 1.5e-09 for
ordbeta).

| fixture | category | rows NaN | P at estimate (max) | move / held SE, NaN rows | move / SE, kept rows (max) |
|---|---|---|---|---|---|
| thres_probit | 4 | 200 | 1.43e-09 | 0.473 to 2.45 | - |
| thres_probit | 5 | 200 | 4.16e-09 | 0.325 to 1.2 | - |
| thres_probit | 1 to 3 | 0 | | - | 4.02e-07 |
| thres_acat | 4 | 250 | 1.99e-09 | 1.19 to 8.84 | - |
| thres_acat | 5 | 250 | 1.87e-10 | 0.898 to 8.58 | - |
| thres_acat | 1 to 3 | 0 | | - | 3.43e-07 |
| thres_sum_to_zero | 4 | 250 | 4e-10 | 4.39 to 417 | - |
| thres_sum_to_zero | 1 to 3, 5 | 0 | | - | 1.49e-08 |
| ordbeta_no0 | mean | 0 | | - | 1.32e-05 |
| ordbeta_no0_xig | mean | 0 | | - | 2.99e-06 |
| ordbeta_no1 | mean | 0 | | - | 5.54e-11 |

- Every NaN row class is the probability of a category no row takes.
  The run-off takes it to 0, by 0.33 to 417 of its held SE: a real
  loss. rellib-r31 gave acat and sum_to_zero a finite SE there, with no
  warning.
- Every kept row moves by at most 1.32e-05 of its SE. The rule's cut
  (1e-3) sits between 1.3e-5 and 0.33.
- The ordbeta_no0 short draw (k 18) is NaN on all 300 rows on both
  builds. It is not this change: the stop lost both cutpoints as flat
  before the run-off step, `se_null` and `cov_fixed_prop` are empty
  (`no0-18-after.log`), so `sdr_runoff_lost()` returns early and the
  prediction path loses every row that loads a parameter with no SE.
  The level is short. Filed LOW below.
- A straight line along N (`after1.log`'s first move table) leaves
  ordbeta's curved valley: the objective rose from 53 to 6139 at
  t = 40. That table is superseded by the profile.

NEWS: the first BREAKING bullet now says that `fitted()` gives NaN, with
`frmtmb_se_lost_prediction`, for the probability of a category no row
takes, where `acat()` and `sum_to_zero` gave a finite one, and that the
categories taken keep theirs.

### M3: test-ordbeta.R

The 20-draw test accepts "short" only with a code or gradient reason,
as before. The run-off NaN assertions stay on every draw. The
assertions that need the maximum (finite kept `vcov()`, `confint()` and
`fitted()` SEs) run only when the draw is not short.

### Minor items

- m1: the commit message says 0.89.1, not rellib-r31.
- m2: NEWS bullet 2 states the scope: every "limit" loss with a known
  kind that does not rise moves from se (`lost_se`) to edge
  (`runoff`). Examples: a poisson level of zeros, a gaussian with
  every row right-censored (all three parameters), a probability slope
  that separates.
- m3: the two meanings of "runoff" are documented where users read the
  levels (`?frmtmb-certificate`, Levels, edge). Reason "runoff" is a
  coefficient that ran off toward the end of its range; its evidence
  label in `fit$cert$evidence$se_lost` is "limit". The parameters of
  "thres_unplaced" and "ordbeta_no_max" carry the label "runoff". The
  labels are not renamed: "limit" carries the end and direction its
  clause prints. The summary clause no longer names `ordbeta()` on a
  `thres()` fit; it names what the fit's verdicts hold.
- m4: new test in `test-se-limit.R`, "a treatment-coded end that runs
  off jointly is an edge": `y ~ g` and `y ~ g + x`, 20 ulp draws each;
  "runoff" among the reasons, level edge (short only with a short
  reason), `(Intercept)` and `gb` lost and NaN. Under OpenBLAS: see
  Rounding.
- m5: the check_laplace() LOW item stays in the Backlog lines, marked
  as caused by this change.
- m6: "identical" means equal to 15 significant digits, as the TSV
  writes them, not bitwise.

## Re-review response (2026-12-14)

Re-review: `dev/reviews/2026-12-14-runoff.md`, "Re-review 2026-12-14",
verdict MERGEABLE AFTER PUNCH LIST. Scripts `dev/runoff-r1.R`,
`runoff-r1b.R`, `runoff-r1c.R`, `runoff-r1d.R`, `runoff-r3.R`,
`runoff-r5.R`, `runoff-r5b.R`; logs in `dev/runoff-pred-out/` (`-before`
logs read `wt-runoff-rev-lib`, the reviewer's install of the previous
final build; `-after` logs read the build of this round).

### R1: the hold when the Hessian lost every named parameter

Fixed in `sdr_runoff_lost()`: no early return. The NaN and the label of
a parameter the Hessian lost are kept, but N is held and appended with
its marks on every call. A repeat call appends only the columns of N it
has not seen (`sdr$se_runoff_ncol`).

Two more defects showed on the way, both on the same draws:

1. The hold was the wrong operation there. On ordbeta no0 draw 15 the
   prop is the Hessian's pseudo-inverse, which leaves the run-off out in
   the Hessian's own metric, so N keeps 0.007 that is not run-off
   variance. Conditioning on N (the hold) then moved the parameters off
   N and the fitted() SEs away from the neighbouring draws'. That was
   seen on an intermediate build whose log was overwritten, so no number
   is given. The
   hold's limit on the full inverse is the projection off N, (I - P_N)
   V (I - P_N), which keeps every parameter off N. A column of N that
   loads only parameters lost before this step is now projected off;
   the others are held as before. A loading at rounding size counts as
   none (ordbeta_runoff_dirs() gives xi's contrasts 4.5e-16).
2. `jc_nonest_null()` measured the SE (`ref`) over the positions that
   no null column loads. On test-ordbeta.R's own data, draw 19 (the
   same kind of draw), the Hessian's flat column loads every parameter
   by about 1e-11 of its largest. That left no position, `ref` was 0,
   and all 300 fitted() rows were NaN (`r1d-after.log`; the reviewer's
   build: 0, `r1d-before.log`). A loading at rounding size
   (sqrt(eps) of the column's largest) now counts as none: 0 NaN
   (`r1d-after2.log`).

`se_null_runoff_mark()` now marks a Hessian column in the span of N
(to 1e-3 of its length), not only a unit column. The Hessian's column
was 1.56e-09 (no0, k 15) and 2.53e-09 (xi ~ g, k 5) off the span.

N'·`cov_fixed_prop`·N (over N'N), `r1-before.log` and `r1-after.log`:

| fixture | draw | before | after | largest kept variance |
|---|---|---|---|---|
| ordbeta no0 | 15 | 0.00704 (1.02 of the kept max) | -3.98e-21 | 0.00688 |
| ordbeta no0, xi ~ g | 5 | 0.0184 (0.117) | 1.14e-20 | 0.156 |
| ordbeta no0, other non-short draws | | up to 1.42e-07 of the kept max | the same | |
| xi ~ g, other draws | | up to 2.37e-09 | the same | |

On both R1 draws the hold now gives what the neighbours give
(`r1b-after.log`): diag of prop 0.002513 0.002705 0.006876 (no0, k 14,
15, 16) and fitted() SE min 0.0137534, median 0.0157916, max 0.0287294
on all three; xi ~ g k 4, 5, 6: 0.002513 0.002706 0.006876 ... 0.1561
0.1439, fitted SE min 0.0181557, median 0.0202366. On the reviewer's
build the fitted() SEs were the same too (`r1b-before.log`), so the
measured effect of R1 is on what predictions read, not on fitted().

20-draw counts are unchanged from the M2 table (`after4.log`), so the
re-review fixes move no fitted() row on the fixtures.

Test: test-ordbeta.R "the run-off is held in what predictions read on
every rounding": the no-0 fixture data, `y ~ x` and `xi ~ g`, 20 draws
each. On each non-short draw N'PN is below 1e-4 of the largest kept
variance (measured: 1.42e-07 at most held, 0.117 and 1.02 unheld), and
every column of `se_null` is marked `limit` and `runoff`.

### R2: assertions that need the maximum

- test-se-limit.R, the treatment-coded test: "runoff" in the reasons,
  the edge warning, the lost set and the NaN run only when the draw is
  not short. The level assertion runs on every draw.
- test-ordinal-disc-thres.R: the `cov_fixed_prop` assertion is under
  the short guard.

### R3: jc_drop_boundary()

It now carries `limit` and `runoff` over the columns it keeps. No fit
was built: a boundary variance component beside a run-off is not cheap
to draw. The constructed case of `dev/runoff-r3.R` (boundary column 1,
decaying run-off column 2; rows move along both, along the run-off
alone by 1e-4 per unit, and by 1e-2 per unit):

- before (`r3-before.log`): lost TRUE FALSE TRUE, warn TRUE FALSE TRUE,
  and the marks are gone after `jc_drop_boundary()`. Row 1's NaN comes
  only from the boundary, but it warned.
- after (`r3-after.log`): lost TRUE FALSE TRUE, warn FALSE FALSE TRUE,
  marks TRUE TRUE.

Pinned in the unit test of test-ordinal-disc-thres.R (no fit).

### R5: decay is an allow-list, and the link was read from the wrong place

`se_runoff_decay_links` (logit, probit, probit_approx, cloglog) for
thres(); `se_runoff_decay_xi` (identity) and `se_runoff_decay_kappa`
(the four positive links) for ordbeta(). Any other link keeps the strict
test.

Two defects showed while checking every link:

1. `thres_fit_check()` read the link from `links$mu`, which for an
   ordinal family is the identity of the latent predictor
   (`r5b.log`; the ordinal link is `ord_link`). So the deny-list never
   matched cauchit, and every thres() fit took the relaxed test,
   cauchit included. The earlier findings and the reviewer's check 3
   ("cauchit keeps the strict test") described the intent, not the
   build. With the allow-list on the wrong field, the probit fixture
   went strict, and P(Y = 3) lost 3 rows (`after3.log`, 0/0/3/200/200),
   which exposed it. It now reads `ord_link`.
2. softit, which cumulative, acat and hurdle_cumulative take, has a
   power upper tail: 1 - F(t) is 0.0909, 0.0476 and 0.0244 at t = 10,
   20, 40 (`r5.log`). The deny-list gave it the relaxed test; it is now
   strict.

`r5.log`, old rule against new, per link: logit, probit, probit_approx
and cloglog relaxed under both rules; cauchit strict under both (as
meant); softit relaxed under the old rule and strict now. ordbeta(): all
16 combinations of xi link, kappa link and no-0 keep their outcome.

Tests: the unit test asserts that a link is on the list exactly when
both of its tails are below 1e-15 at 40 (the six ordinal links). The
probit 20-draw test asserts the run-off marks TRUE on every draw; a
cauchit thres(4) fit on the same data has both marks FALSE.

### R6

Filed below (LOW, not from this lane).

### R4: full runs on the final build

Driver `dev/runoff-r4.sh`, log `dev/runoff-tests/r4.log`, last line
"RUNOFF R4 DONE" (04:48 to 08:15). Headers: RTMB 3.0 (rellib-r31),
frmtmb 0.89.1 (wt-runoff-lib), brms 2.24.0. The build is the last one
of this round (`dev/runoff-pred-out/build8.log`); no file under R/
changed after it.

- **OpenBLAS with LAPACK, 4 threads** (`dev/runoff-tests/r4ob<ver>-<file>.log`):

  | file | reference BLAS | 0.3.26 | 0.3.32 |
  |---|---|---|---|
  | test-ordinal-disc-thres.R | 784 | 784 | 784 |
  | test-ordbeta.R | 477 | 480 | 480 |
  | test-se-limit.R | 736 | 736 | 736 |
  | test-cert-flat.R | 1434 (plain tier) | 1434 | 1434 |

  All fail=0 err=0 warn=0 (reference BLAS: `r4focus.log`, and the same
  counts in the plain tier). test-ordbeta.R's 3 more passes under
  OpenBLAS match, by count, the R1 test's 3 assertions on one draw: under
  both OpenBLAS builds that test passes 160 (40 draws, 4 each, none
  short; `r4ob<ver>-test-ordbeta.log`), so
  on the reference BLAS one draw most likely stopped short and was
  skipped, as the guard says. The reference runner does not print
  per-test counts, so this is inferred.
  `dev/ciharden-out/` deleted by the driver ("removed: yes"); it does
  not exist now.
- **Plain tier, one file per process** (`dev/runoff-tests/r4plain.log`):
  586 of 586 files, pass=45873 fail=1 err=0 warn=1 skip=303. Per suite:

  | suite | files | pass | fail | warn | skip |
  |---|---|---|---|---|---|
  | frmtmb | 382 | 35542 | 1 | 0 | 253 |
  | frmtmb.coupling | 11 | 549 | 0 | 0 | 5 |
  | frmtmb.eam | 35 | 1863 | 0 | 0 | 5 |
  | frmtmb.latent | 14 | 1101 | 0 | 0 | 2 |
  | frmtmb.learn | 16 | 479 | 0 | 0 | 13 |
  | frmtmb.ode | 11 | 549 | 0 | 0 | 1 |
  | frmtmb.sample | 93 | 4401 | 0 | 1 | 18 |
  | frmtmb.spatial | 8 | 551 | 0 | 0 | 6 |
  | frmtmb.survival | 16 | 838 | 0 | 0 | 0 |

  The non-zero files are the two of the first full run, neither from
  this lane: test-codemeta.R fail=1 (codemeta.json says 0.89.0 at
  a7d3a6d2) and frmtmb.sample test-gev-tmp-xi.R warn=1 (Stan's low-BFMI
  warning, an open backlog item). Core passes 490 more than the first
  full run (35052): +133 test-ordinal-disc-thres, +157 test-ordbeta,
  +200 test-se-limit. Every other suite has the same counts.
- **Core's brms-gated files** (FRMTMB_BRMS_FIT_TESTS=true,
  `r4brms.log`): 13 of 13, pass=2274 fail=0 err=0 warn=0, as before.
- **One session per suite, forward order** (`r4sessions.log`): 9 of 9
  sessions. Each has fail 0 and err 0, except core's fail=1 (the same
  test-codemeta). frmtmb.sample has warn=1 (the same BFMI warning). 30
  LEAK lines, 0 untagged. Core files=369/382 and sample 88/93: the gated
  files that skip as a whole, as before.
- **R CMD check --as-cran of core** (`dev/runoff-check/frmtmb/check.log`,
  written 08:15, version 0.89.1): "Status: 1 NOTE". The one NOTE is
  "checking HTML version of manual ... NOTE / Skipping checking math
  rendering: package 'V8' unavailable". Tests OK (63 min); examples,
  examples with --run-donttest, vignettes and the PDF manual OK.
- **Acceptance rescore** (`dev/runoff-score3.log`, 700 rows): identical
  to `dev/runoff-score2.log` line for line. Every named SE is NaN with
  its reason on 20 of 20 draws of every fixture. Every other `vcov()` SE
  is unchanged (max|rel| 0). What predictions read moves by at most
  7.35e-08 (ordbeta_no0_xig), 1.6e-08 (thres_probit), 4.46e-09,
  5.77e-10 and 1.82e-11. Over all 20 draws of each run-off fixture
  (`runoff-accept-after3.tsv`, the R1 draws included, where the score
  leaves them out), the maxima are the same.
- **M1, M2, R1 on the final build:** fitted() NaN per category over 20
  draws (`after4.log`) is the M2 table: probit 0/0/0/200/200, acat
  0/0/0/250/250, sum_to_zero 0/0/0/250/0, ordbeta 0 (300 on the one
  short draw), all warning where NaN. P(Y = 3) keeps its SE on every
  row. R1: N'PN 1.42e-07 of the kept maximum at most, over every
  non-short draw of both ordbeta fixtures (`r1-after.log`).

Before the driver, the three changed files on the reference BLAS
(`dev/runoff-tests/r4focus.log`): test-ordinal-disc-thres.R pass=784,
test-ordbeta.R pass=477, test-se-limit.R pass=736, all fail=0 err=0
warn=0.

## Third review response (2026-12-14)

Third review: `dev/reviews/2026-12-14-runoff.md`, "Third review
2026-12-14", verdict MERGEABLE AFTER PUNCH LIST. Build
`dev/runoff-pred-out/build9.log` (T1 to T3); no file under R/ changed
after it. Logs in `dev/runoff-pred-out/`: `t2-after.log` (the
reviewer's probe8, `dev/runoff-t2.R`, on this build), `after5.log`,
`r1-after-t.log`. Header of each: RTMB 3.0, frmtmb 0.89.1
(wt-runoff-lib), brms 2.24.0.

Changed this round, all in R/se-check.R:

- `jc_nonest_null()`, limit branch: a loading at or below `se_pred_tol`
  (1e-6) of its column's largest counts as none when picking the
  positions that measure `ref` (was sqrt(eps), 1.49e-8).
- `sdr_runoff_lost()`: the same cut in `ld`, which picks the columns to
  project off; it calls `sdr <- se_null_runoff_mark(sdr, N, decay)`.
- `se_null_runoff_mark()`: takes and returns `sdr`; the span tolerance
  is 1e-6 of the column's length (was 1e-3); a column in
  `se_null_flat$cols` that lies in span(N) is marked too and leaves
  `se_null_flat$cols`, so the run-off test asks it.

`se_report()`, `sdr_flat_lost()` and `se_limit_edge()` did not change
this round.

### T1: the loading cut is se_pred_tol

The largest noise loading on probe8's draws is 2.29e-09 of the column's
largest (`tob_xig` k 19; `t2-after.log`, "noise"); the cut is now 437
times that. `kp` is unchanged on every one of the 140 rows (3 for
`tob_y`, 5 for `tob_xig`).

### T2: flat-subspace columns on the run-off are marked

The preferred fix. N itself is appended to `se_null` with its marks, so
a flat-subspace column within 1e-6 of span(N) is a second copy of the
run-off direction. Marking it gives it the test that N's own column
gets, so it can take only a row that N's column takes too (to 1e-6).
Before, which test asked the copy depended on which path lost it.

probe8 on this build against the reviewer's previous build
(`dev/runoff-rev-out/probe8-after.log`), 140 rows, per draw:

- marks and `fc` changed on 3 draws only: `tob_y` k 2 and 6, `tob_xig`
  k 19, from limit `01`, runoff `01`, fc `1` to limit `11`, runoff
  `11`, fc empty;
- every other field of the 140 rows is identical: fitted() NaN (0/300
  on those three), `kp`, the noise loading, `prop-vs-limit` and
  `N'PN/kept`.

Test: test-ordbeta.R "cutpoints run off have no standard error on any
rounding" (the `tob_xig` data, 20 draws) now asserts that every column
of `se_null` is marked `limit` and `runoff` on each non-short draw;
draw 19 has the flat-subspace column on the reference BLAS.

### T3: span tolerance 1e-6

The distances measured are 1.56e-09 (no0 k 15) and 2.53e-09 (xi ~ g
k 5) of the column's length (`r1-after-t.log`, "off span"), 2.6
decades below the cut; on the 3 flat-subspace draws of probe8 the
column is marked, so it is within 1e-6 too.

### Unchanged numbers

- 20-draw fitted() NaN per category (`after5.log`): `after5.tsv` is
  byte-identical to `after4.tsv`. probit 0/0/0/200/200, acat
  0/0/0/250/250, sum_to_zero 0/0/0/250/0, ordbeta no0 0 on 19 draws
  and 300 on the short one, xi ~ g and no1 0.
- R1 (`r1-after-t.log` against `r1-after.log`): identical line for
  line. N'PN over the largest kept variance is at most 1.42e-07 (no0)
  and 2.37e-09 (xi ~ g) on the non-short draws; -3.98e-21 (no0 k 15)
  and 1.14e-20 (xi ~ g k 5) on the R1 draws. Every `se_null` column of
  the 40 draws is marked `limit` and `runoff`.

### T4: text

NEWS: "(under the `cauchit` and `softit` links, by any amount)". Commit
message: `jc_drop_boundary()` and the 0.89.1 behavior it fixes, the
reference cut on measured limits, the flat-subspace marking; no process
wording; lines at most 72 characters.

### Reruns

Driver `dev/runoff-t-runs.sh`, log `dev/runoff-tests/t-runs.log`. Reference
BLAS, one file per process (`tpred.log`): 97 files, pass=15034 fail=0
err=0 warn=0 skip=119, no file without a result. test-ordinal-disc-thres.R
784, test-ordbeta.R 517 (477 before plus the 40 new mark assertions, 20
draws, none short), test-se-limit.R 736, test-cert-flat.R 1434.
The 3 brms-gated files among them (`tpredbrms.log`): pass=1613 fail=0
err=0 warn=0. OpenBLAS 0.3.26 and 0.3.32 with LAPACK, 4 threads
(`tob<ver>-<file>.log`), both: test-ordinal-disc-thres.R 784,
test-ordbeta.R 520, test-se-limit.R 736, test-cert-flat.R 1434, all
fail=0 err=0 warn=0. test-ordbeta.R's 3 more passes than on the
reference BLAS are the same gap as in R4 (480 against 477), consistent
with one draw that stops short there, where the guard skips (inferred:
the reference runner prints no per-test counts). `dev/ciharden-out/`
deleted by the driver ("removed: yes"). Last line "RUNOFF T DONE".

## Backlog lines

Under "The run-off cutpoints of ordbeta() and of thres() with an empty
category keep finite standard errors under the "se" verdict." (HIGH):

  CLOSED in round R2 (lane runoff): the named cutpoints are NaN with reason "runoff" in vcov(), fixef(), summary() and confint() through se_runoff_lose()/sdr_runoff_lost(), at level edge; on 20 ulp draws of five run-off fixtures every named SE is NaN, every other SE identical to rellib-r31 (to 15 significant digits), and predictions hold the run-off directions (moved at most 7.35e-08); a prediction loses its SE only where the run-off moves it by more than 1e-3 of it per unit (fitted() of a category no row takes: moved 0.33 to 417 of its SE; kept rows at most 1.3e-05), pinned in test-ordinal-disc-thres.R.

Under "A coefficient at the end of its range where the maximum
likelihood estimate does not exist is level "SE"." (LOW, record):

  CLOSED in round R2 (lane runoff): one rule, a parameter at the end of its range with no maximum (SE NaN, the others those of the limit model) is edge, as separation is; a mean coefficient run off is now reason "runoff", class frmtmb_cert_edge (BREAKING in NEWS); limit_rise stays se.

Under "The level of the 17 fits that now carry an `ord_degenerate`
record was not measured before the change." (LOW, record):

  CLOSED in round R2 (lane runoff): measured with the record (rellib-r31 and the R2 build, identical) and without it (the old plain warning patched back in): 12 fits certified to se, 2 edge to se, 3 short unchanged; 18 records, 17 on returned fits; 0.88.0 has no certificate and gives the plain degenerate warning on all 17 (plus conv_code and conv_gradient on the 3 short ones); ord_degenerate and ord_unplaced both stay se (one level, since rounding chooses between them).

New items:

- LOW. **`diagnose()`'s flat-direction block says every other standard
  error is NaN when they are finite.** On a thres() fit with two
  run-off thresholds, "Flat directions (zero gradient, empty Hessian
  row): tau_raw_4" goes on "every other standard error is NaN because
  the Hessian cannot be inverted", while x, Intercept[1] and
  Intercept[2] have finite SEs (R/confint.R, the `out$flat` block).
  The same holds wherever the SE check lost a flat parameter and kept
  the others.
- LOW. **`diagnose()` says a NaN standard error is larger than the
  estimate.** ordbeta() with no exact 0: "Distributional parameter at
  the end of its link: xi: (Intercept) = -19.8 (se NaN ...)" goes on
  "its standard error is larger than the estimate itself".
- LOW. **frmtmb.sample's `check_laplace()` does not flag a parameter
  with no Wald standard error.** Caused for the run-off cutpoints by
  round R2's change that makes them NaN (lane runoff). It reads
  `sdr_of(fit)$cov.fixed`; a NaN row (run-off, separation, boundary)
  gives `sd_ratio` NaN, and `flagged %in% TRUE` drops it. Before the
  run-off cutpoints were NaN, their huge Wald SE flagged them as
  questionable. Name them, as the mo() face case is named.
- LOW. **`sdr_sep_lost()` drops the `limit` and `runoff` marks of
  `se_null`.** It appends its directions with `cbind()`, which drops
  the attributes, so a fit with a measured limit and a separation
  asks the limit's directions by the cosine. `sdr_runoff_lost()` and
  `sdr_flat_lost()` keep them since round R2 (`joint_null_add()`).
  Not measured on a fixture.
- LOW. **A short stop loses every fitted() SE of an ordbeta() with no
  exact 0.** Ulp draw k 18 of the fixture (gradient stop): the stop's
  inverse has NaN rows for xi and kappa, so no pseudo-inverse is formed
  and `fitted()` is NaN on all 300 rows (0.89.1 and this build; since
  round R2 the run-off direction is marked and appended there too, and
  the rows stay NaN), where the other 19 draws keep every row. The level
  is short, so the SEs are those of the stop; whether a short stop
  should hold the run-off and keep them is open.
- LOW (not caused by round R2). **Past a run-off threshold, newdata
  predictions get SE 0 or lose it, because the decay premise holds only
  below the threshold.** thres() probit fixture, draw 0, newdata x from
  4 to 22 (`dev/runoff-rev-probe6.R`, T2): P(Y = 5) at x >= 17 has SE 0
  on 0.89.1 and on the R2 build, though it goes from 1 to 0 at the limit
  (the gradient underflows); on the R2 build P(Y = 3) is NaN for every
  x >= 4, finite on 0.89.1. The run-off test bounds the move to the
  limit by the move per unit only where the row is below the threshold.
- LOW. **The zoi_coi and xbeta_kappa verdicts are level se and keep
  their parameters' SEs.** The same shape as ordbeta_no_max before this
  round: a family's fit-end verdict that its likelihood does not place
  the named parameters. Not measured whether those parameters run off
  (no maximum, then edge with NaN under this round's rule) or are only
  weakly placed (se).

## Commit message

```
frmtmb: a run-off cutpoint has no standard error and is an edge

A thres() threshold that bounds only categories no row takes, and the
cutpoints of ordbeta() with no exact 0 or 1, run off toward the end of
their range: the likelihood has no maximum. Their verdicts were records
of level se, and vcov(), fixef(), summary() and confint() showed the
inverse Hessian's numbers (677 for an ordbeta xi, 7218 and 46918 for
two acat thresholds). Every other verdict that says a standard error
does not exist shows NaN.

Both fit-end checks now call se_runoff_lose() (R/se-check.R, beside
sdr_sep_lost()). Their parameters are NaN with reason "runoff" on the
sdreport and on every later one (sdr_rescue()). What predictions and
draws read holds the run-off directions: V - V N (N'V N)^-1 N'V and
its factor, over the directions that still have variance (a direction
the Hessian lost made N'V N singular, and on a probit fit nothing was
held). Where the Hessian already lost a direction, its pseudo-inverse
is projected off N, the limit of that hold, which leaves every other
parameter as the draws where the Hessian kept it have it (on 2 of 40
ordbeta draws N kept 0.007 and 0.018 there; now 1e-20). With no exact
0 alone, ordbeta's direction is xi falling with xi + kappa held, so a
contrast of xi ~ g keeps its SE.

A prediction loses its SE only where the run-off moves it. The run-off
directions are marked as a limit's are, and, under a link on an
allow-list of tails that fall off exponentially (logit, probit,
probit_approx, cloglog; ordbeta's xi on identity), a row is asked its
move per unit against 1e-3 of its SE, not the cosine. cauchit and
softit (1 - F(40) = 0.024) keep the strict test, under which any move
takes the SE. The ordinal link is read from ord_link, not from the
latent predictor's identity link. With the cosine, a probit fit's
P(Y = 3) was NaN on 11 of 200 rows that the run-off moves by 4e-7 of
the SE. On six run-off fits, the run-off moves every kept prediction
to the limit by at most 1.3e-5 of its SE, and every lost one, the
probability of a category no row takes, by 0.33 to 417 of it. Those
are now NaN with frmtmb_se_lost_prediction for acat() and sum_to_zero
too, where 0.89.1 gave a finite SE.

A direction the Hessian lost that lies within 1e-6 of the span of N is
the run-off and takes its marks, also where the flat-subspace test lost
it, which then no longer asks it. On 3 of 40 ulp draws of an ordbeta()
fit the flat-subspace test lost it, 2e-9 off the span; which test asked
it depended on rounding. No fitted() row changes on those draws.

Two changes also reach a measured limit, which 0.89.1 asked by the
same per-unit test, so they can change fits 0.89.1 handled. First,
the SE a move is weighed against is measured over the parameters no
lost direction loads, and a loading below 1e-6 of its direction's
largest now counts as none, where 0.89.1 counted only an exact 0.
With only an exact 0, on one ordbeta() draw a flat direction that
loaded every parameter by about 1e-11 of its largest left no
parameter to measure by, and all 300 fitted() rows were NaN. Second,
jc_drop_boundary() now keeps the limit and runoff marks of the
directions it keeps. On 0.89.1 it dropped them, so beside a variance
component at its boundary a measured limit's directions were asked by
the cosine, and a prediction whose SE only the boundary takes also
warned that a limit took it.

The level is edge, by one rule: a parameter at the end of its range
where the maximum likelihood estimate does not exist, its SE NaN and
the others those of the limit model, is an edge, as separation is
(the design's section 4). The same rule moves every "limit" loss with
a known kind that does not rise from lost_se to the new reason
"runoff", class frmtmb_cert_edge: a poisson level with all counts 0, a
gaussian with every row right-censored, a probability slope that
separates, a treatment-coded end. A limit that still rises stays se.
Both are BREAKING in NEWS. The certificate's help says that reason
"runoff" labels its parameters "limit", and that the cutpoint verdicts
label theirs "runoff".

Under sum_to_zero, only the gaps between unplaced thresholds run off.
One empty top category no longer warns: the thresholds sum to zero,
so the fit has a maximum (raw-parameter SEs 0.09 to 0.17).

The 17 fits with an ord_degenerate record, measured on 0.89.1 with
the record and with the old plain warning patched back in: 12 went
from certified to se, 2 from edge to se, and 3 short fits stayed
short. This build gives them the same levels. 0.88.0, which has no
certificate, gives all 17 the plain degenerate warning.

The rule stops at an ordinal mixture's degenerate component:
ord_degenerate and ord_unplaced stay se. The component's other
parameters are not those of one limit model, ord_unplaced's threshold
keeps a finite SE, and which of the two a fit gets moves with rounding,
so they share a level. test-cert-flat.R now asserts that level on
each ulp draw, whichever reason it gets.

Tests that need the maximum (kept SEs finite) are asked only where a
draw does not stop short.

On 20 ulp draws of five fixtures drawn from the model, every named SE
is NaN with its reason (finite on 0.89.1 on 18, 19, 20, 20 and 20
draws). Every other SE equals 0.89.1's to 15 significant digits on 20
of 20 draws. What predictions read moves by at most 7.35e-08 of
itself. thres() and ordbeta() fits without run-off are certified and
unchanged.

The 97 test files of core and the extensions that predict from an
ordinal or ordbeta() fit, with test-se-limit.R and test-cert-flat.R,
one per process on the reference BLAS, fail 0 (pass 15034):
test-ordinal-disc-thres.R 784, test-ordbeta.R 517, test-se-limit.R
736, test-cert-flat.R 1434; the three brms-gated ones among them
fail 0 (pass 1613). The four files pass with the same counts under
OpenBLAS 0.3.26 and 0.3.32 with LAPACK, except test-ordbeta.R, 520
there, consistent with one reference-BLAS draw that stops short,
where the guard skips 3 assertions.

Before the last change (the 1e-6 cuts and the marking of flat-subspace
directions), every file of core and the eight extensions, one per
process: 586 of 586, fail 0 except test-codemeta (codemeta.json says
0.89.0, from the tree before this change) and warn 0 except
frmtmb.sample's Stan low-BFMI warning; the 13 brms-gated files fail 0;
one session per suite in forward order, fail 0 except the same
test-codemeta, no untagged leak; R CMD check --as-cran 1 NOTE (V8
absent, HTML manual).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
```
