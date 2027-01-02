# Test backlog mined from lme4 / glmmTMB / brms

Edge cases harvested from the reference packages' test suites and
issue/PR history (2026-08-31). Status: DONE items have tests in
tests/testthat/ (mostly test-edgecases.R); the rest are open work.

## Triage, 2026-09-07 (frmtmb 0.53.0)

Every entry under an `Open` heading was re-measured against the tree at
0.53.0, by running it rather than by reading for it. Of the 17, six
closed as done, one closed as moot, one halved, and nine remain; two of
the nine are restated below, because what they predicted is not what
now happens. The Done, Fixed and Verified-immune sections were not
re-measured and stay as the archive they are.

An `Open` heading is therefore live: an entry under one is work still
to do, and every closure carries the measurement that closed it.

## Done

- Frozen data-dependent bases (poly/ns/scale) via predvars stored from
  the fit-time model frame, applied to every linear predictor and RE
  component at prediction; single-row newdata. [glmmTMB#402, #512, #853;
  lme4 predict_basis; brms#494]
- Rank-deficient X: drop aliased columns per linear predictor with a
  message naming the component; frozen column set reused for newdata.
  [lme4#144; glmmTMB test-checkRank.R]
- scale()-style n x 1 matrix responses dropped to vectors. [glmmTMB#937]
- Row-permutation invariance for us/ar1; relevel invariance for us.
  [brms#1747 - silent bias with sorted rows; glmmTMB test-varstruc.R]
- Numeric/character/factor grouping equivalence. [lme4 test-factors.R]
- Duplicate multivariate responses rejected. [brms tests.standata.R]
- trials() validation: y > trials, non-integer y, constant literal.
  [brms data-response.R taxonomy]
- Gaussian rescaling equivariance of coefficients and logLik.
- NA rows dropped across response/predictors/grouping jointly.
- Pooled model comparison over imputations: `anova()` on
  `frmtmb_multiple` with the D1, D2 and D3 rules. Checked against
  `mice::D1`/`D2` on a poisson GLM, where our ML covariance and
  `df.residual` equal `glm()`'s, and against the Meng-Rubin formula
  written out by hand for D3; plus the degenerate identity (identical
  imputations collapse D3 and D2(likelihood) to the single-fit LRT)
  and a GLMM smoke case with no reference implementation, where the
  three rules have to agree with the per-imputation LRTs in rejection
  direction. tests/testthat/test-pooled-anova.R

## Addressed in v0.6 (moved up from Open)

- Non-default contrasts in prediction (global option and per-factor).
- re.form = NA without grouping columns in newdata.
- Formula-environment robustness: combined model frame stored on the
  fit; model.frame/predict/emmeans survive the calling env vanishing.
- na.exclude: fitted/residuals/predict padded via napredict; na.pass
  errors informatively; Inf responses rejected.
- Slash grouping (1|a/b) equivalence with (1|a) + (1|a:b).
- cens() x dpar-formula cross-product (vs hand-rolled reference).
- Frequency-weight equivalence for aggregated poisson data.
- dpar/nlpar names with dots or underscores rejected.
- predict() warns on unknown arguments.

## Open - high priority

- DONE, lane wt-reunc (`dev/reunc-findings.md`): `predict()` draws the
  group effects at a known level jointly from their conditional law,
  `fitted()`'s ordinal and categorical route carries them, and a
  partial `re_formula` keeps only its own terms. The entry as decided:
  DECIDED 2026-09-22 (user): match brms. `predict()` AND `fitted()` carry
  the group effects' uncertainty at a level the fit saw; `re_formula = NA`
  adds none, and a partial `re_formula` adds only its own terms, so this
  goes in one lane with the silent partial-`re_formula` defect. The lane
  must state which coverage the interval claims (conditional on each
  group's true effect, or averaged over groups) and measure that one.
  The record as filed: should `predict()` carry `Var(b | y)` at a grouping
  level the fit saw? Today it draws conditional on the modes, so its
  interval at a known level of a mixed fit is narrow: 0.9445 out of
  sample on `dev/shapes-coverage.R`'s mixed design, 0.9336 on the
  reviewer's, and adding exactly the analytic conditional variance
  moves it to 0.9609 and 0.9477. brms's draws carry the posterior of
  `r_g` at a known level, so leaving the term out DIVERGES from brms;
  the case for leaving it out is only that every other method here
  (`fitted()`, `frm_linpred()`, `residuals()`) is conditional on the
  modes. Carrying it means drawing each replicate's modes from their
  joint conditional law (the `sdreport()` joint precision has it),
  not adding a per-row variance, so that `summary = FALSE` stays
  jointly right across rows of one group. Filed by lane wt-shapes,
  punch round 2 (`dev/shapes-findings.md` section 3).

- DECIDED NOT TO DETECT, lane wt-predfix (`dev/predfix-findings.md`
  item 2): no statistic calibrated here separates a flat direction
  from a genuine heavy tail or from extrapolation. The share of a row's
  absolute deviation carried by its single largest draw is 0.553 to
  1.000 on flat directions and 0.517 to 0.600 on well-identified
  lognormal fits with sigma 5.5 and 6.5. The link-scale se.fit is 10.0
  to 11.3 on the near-collinear 1e-2 rows and 16.4 to 20.1 on a
  legitimate poisson extrapolation to x = 300. Those collinear rows
  ARE design-space extrapolation (leverage 3.8e4 to 4.5e4); the only
  flat case that is not, an all-zero poisson cell, already raises the
  non-finite warning. The entry as filed:
  `predict()` on a draw that is FINITE but absurd. Masking a
  non-finite cell (punch round 2) does nothing for a draw that
  overflows to a huge finite number: a poisson row whose linear
  predictor sits just under the overflow point summarizes to an
  Estimate of 1.4e146 in the recheck. The parametric-bootstrap law is
  honest about a barely identified parameter and the summary is
  useless. Candidates: report the median and quantiles only when the
  mean is dominated by a few draws, or warn when the draw law puts
  mass far outside the data's range. Not fixed; filed by lane
  wt-shapes.

- DONE, lane wt-reunc: such a term is refused now, classed and named.
  brms does NOT refuse it: `check_re_formula()` drops an unmatched term
  silently, so `~(1 | nosuch)` there equals `re_formula = NA`
  (`dev/reunc-log/brms-lane.txt`). frmtmb departs from brms here on
  purpose; `dev/reunc-findings.md` names it for the user. The entry:
  `re_formula` naming a grouping factor the model does not have is
  silently treated as `NULL`. Measured by the review of items 2.6d and
  2.6f (`dev/reviews/20260918-shapes.md`, m5): `predict(fit,
  re_formula = ~(1 | nosuch))` returns the CONDITIONAL prediction, bit
  for bit what `re_formula = NULL` returns, with no warning, on a
  grouping factor the model never had. The same holds for `fitted()`,
  `frm_linpred()` and `conditional_effects()`. `check_re_form()`
  accepts any formula and `re_form_keeps()` only asks whether it is
  `NA` or `~0`, so a typo in a grouping-factor name reads as "keep
  everything". This is the same family as the partial-`re_formula`
  defect (a formula naming SOME of the model's blocks is also read as
  all of them) that another lane filed, and it wants one fix for both:
  resolve the formula's terms against the fit's blocks, keep exactly
  those, and error on a name the fit does not have. Pre-existing; the
  shapes lane did not touch `check_re_form`.

- Constant-weight (non-)invariance for gaussian documented and tested.
  The behavior is already right and only unpinned: at 0.53.0 a constant
  `weights(w)` of 2 leaves the coefficients invariant to 5.9e-06 and
  exactly doubles the logLik (-347.5174 against -173.7587). What is
  missing is the regression test and the sentence saying so.
  [lme4 priorWeights.R]
  CLOSED in the round of 2026-11-13 (lane hygiene): constant weights are pinned
  by tests/testthat/test-weights-constant.R, and vignettes/inputs.Rmd says so.

- `simulate(re_formula = )` still reads any formula as "condition on
  every group effect". Its switch is lme4's, `NA` redraws the effects
  and anything else keeps the modes, so `~0` and a partial formula such
  as `~ (1 | g)` both simulate conditionally with nothing said. Lane
  wt-reunc fixed `re_formula` in `predict()`, `fitted()`,
  `frm_linpred()` and `frm_lp_basis()` and left `simulate()` alone,
  because brms has no `simulate()` and what a partial formula should
  MEAN there (redraw the dropped terms, as `NA` does for all of them?)
  is a decision. `dharma_residuals()` and `pp_check()` on a fit reach
  it. Filed by lane wt-reunc. RESOLVED by lane wt-simnewdata: the user
  decided on 2026-09-23 that simulate() reads re_formula as predict()
  does, and a term that is not kept is redrawn
  (`dev/simnewdata-findings.md`).

- DONE, lane wt-resmooth (`dev/resmooth-findings.md`). `re_formula = NA`
  keeps every smooth. brms's `posterior_epred(re_formula = NA)` is
  BITWISE its `re_formula = NULL` on all three constructions and differs
  on `s(x) + (1 | g)` (`dev/resmooth-brms.txt`), and frmtmb now agrees on
  both: the row sd over sigma is 1.000 for each of the three, against
  1.260, 1.741 and 1.919, and 1.258 for `s(x) + (1 | g)` before and
  after (`dev/resmooth-before.txt`, `dev/resmooth-after.txt`). brms
  REFUSES a new level of the grouping factor of a smooth whatever
  `allow_new_levels` says, so frmtmb refuses too, and a missing grouping
  column with it: `re_formula = NA` is no longer a way out of either.
  Two open items go with it. The partial-formula refusal beside a factor
  smooth is now conservative rather than forced, and section 4 of the
  findings PROPOSES dropping it, for the user to decide. And the lane
  found and fixed a separate defect on the way: the finite-difference
  `Est.Error` of a category probability differenced no smooth
  coefficients at any `re_formula`, which put it 74 percent from a Monte
  Carlo reference on an ordinal `s(x)` fit (findings section 5).
  The entry as filed:
  `re_formula = NA`
  must keep EVERY smooth, as brms keeps every smooth under any
  `re_formula`. Today `predict(re_formula = NA)`, and so
  `simulate(re_formula = NA)`, drops three kinds of smooth that are
  indexed by a grouping factor: `s(g, bs = "re")`, a factor smooth
  `s(x, g, bs = "fs")`, and a `t2()` with an `re` margin. Measured by
  the review of lane wt-simnewdata (`dev/simnewdata-review/rv-smooth.R`,
  log `dev/simnewdata-review/log/smooth.txt`): of the constructions
  that fit, `predict(NA)` keeps every smooth block of `s(x)`,
  `s(x, by = f)`, `t2(x, z)`, `gp()`, `hsgp`, `sigma ~ s(x)` and
  `s(x) + (1 | g)`; it keeps block 1 of `s(g, bs = "re")` and drops
  block 2, which `simulate(NA)` then redraws (row sd over sigma 1.260);
  it keeps none of `s(x, g, bs = "fs")` (redraws 1, 2, 3; 1.741) and
  none of `t2(x, g, re)` (redraws 1, 2; 1.677). The rule to change is
  `smooth_group_block_ids()` and its use in `lp_eta_design()`;
  `sim_group_block_ids()` follows it. The refusal of a partial formula
  beside a factor smooth (`re_fit_components()`'s "unnamed" content)
  has to be revisited with it, because its stated reason is that `NA`
  drops that content. Recorded, not changed, by lane wt-simnewdata.

- The uncertainty in the VARIANCE PARAMETERS is not in any interval
  here. Measured by lane wt-reunc with an exact positive control
  (`dev/reunc-findings.md` section 3): with sigma and tau known, the
  prediction interval covers 0.9523 and 0.9513 on two designs; with the
  fit's own ML estimates in the same formula it covers 0.9403 and
  0.9337, and `predict()` and `fitted()` sit on those numbers. REML
  covers better in every arm (0.9437, 0.9380), which is the same cause
  seen from the other side. `fitted()`'s interval is the one where it
  shows most: 0.9170 and 0.8977 against the oracle's 0.9480. brms
  carries this term because its posterior includes tau. Candidates: a
  t-like widening with the profile curvature of tau, or a bootstrap
  interval. Filed by lane wt-reunc.

- DONE, lane wt-predfix: the scalar route now warns, classed
  `frmtmb_modes_conditional_se`, as the finite-difference route and
  `predict()` do. The entry as filed:
  A quadrature fit's SCALAR standard errors leave out the group-effect
  term and say nothing. On `y ~ x + (1 | g)` with `bernoulli()` and
  `quadrature = TRUE`, `fitted()` reports Est.Error 0.09407 and 0.08913
  at a known level against 0.09340 and 0.09095 at `re_formula = NA`, so
  the term is missing; a Laplace fit of the same data reports 0.15115
  against 0.09158. The objective marginalizes the random effects, so
  the joint covariance of such a fit carries `beta` and `theta` and no
  `b`, and `lp_delta_A()`'s guard does not fire because the design adds
  no b columns to pair. Pre-existing in 0.61.0, and more visible since
  lane wt-reunc made the finite-difference route warn in the same
  situation. Candidates: warn on the scalar route too, or refuse
  `fitted()` at a known level on a quadrature fit. Filed by lane
  wt-reunc, punch round 1.

### Closed at the 2026-09-07 triage (was: Open - high priority)

- DONE. Interval censoring (cens code 2 + y2), NA y2 off the interval
  rows. `cens_code_map` carries `interval = 2` (R/frame.R:531), an NA
  y2 is allowed off interval rows (:1086) and refused on them (:1383),
  and a gaussian fit over all four codes converges. [brms#1070]
- DONE. Discrete truncation normalizes with F(lb - 1)
  (R/objective.R:71-77): a poisson `trunc(lb = 2)` fit's logLik
  matches a hand-rolled
  `ppois(lb - 1)` reference to 1.1e-13. Duplicate of the
  "Verified immune" entry below, which already said so. [brms#1903]
- DONE. `predict(newdata =, allow_new_levels = TRUE, se.fit = TRUE)` at
  a new level of a `(1 | ID | g)` block spanning mu and sigma returns a
  finite estimate and standard error, and a `student()` fit with
  `sigma` and `nu` swapped in `bf()` gives a bit-identical logLik
  (difference 0.0e+00). [brms#779, #674]
- DONE. tests/testthat/test-aliased-grouping.R:144 pins the label order
  against `levels(droplevels(a:b))`, and `(1 | a * b)` is covered under
  "Verified immune" below. [lme4#635/#636/#945]

## Open - medium

- The finite-difference `Est.Error` route costs one pair of model
  evaluations per differenced coefficient, and a smooth or `gp()` block
  can have as many coefficients as there are observations. Filed by lane
  wt-resmooth after its nits round fixed the part that was fixable.
  Counted, not timed (`dev/resmooth-batchcost.R`, log
  `dev/resmooth-batchcost-after.txt`; wall clock on three arms in
  `dev/resmooth-cost3-*.txt`):
  * `fitted(newdata = 3 rows, re_formula = NA)` on a `cumulative()`
    `gp(x)` fit with 160 coefficients makes 329 model evaluations and
    takes 1.56 s against 0.0497 s on 0.64.0, about 31x. The three rows
    are OFF the fitted `gp()` positions, so every kriging row loads all
    160 columns and no batch of two columns can be attributed by row.
  * `fitted()` on `s(x, k = 8) + (1 | g)` at 40 levels is 1.70x at
    `re_formula = NULL` and 1.48x at `NA` for the same reason at a
    smaller size: 25 and 23 evaluations against 11 and 9. Every row
    loads every basis column of a smooth, so the block cannot batch.
  * A CONTROL with no smooth is 11 evaluations on both arms and moves
    0.0731 s to 0.0537 s, which bounds the wall-clock noise at about
    1.36x and is why the counts are the instrument here.
  The route that would fix it: a category probability depends on `b`
  only through `eta`, and `eta` is LINEAR in `b`, so
  `dp/db = (dp/deta) Z` needs one evaluation pair per ROW rather than
  per coefficient, and `Z` is already built by `lp_delta_A()`. That
  needs a seam `fit_fd_se()` does not have, because it differences the
  composite `f` and cannot perturb `eta` alone. A cheaper partial
  measure this round did not take: an `fs` block's columns partition by
  LEVEL, so a row loads only its own level's basis columns and its 50
  columns could be 5 batches rather than 50. `re_b_batches()`'s
  whole-block test cannot see that; a greedy grouping on the column
  conflict graph would, at the cost of an `O(ncol^2)` sparse product
  that has to stay off the path a fit with thousands of levels takes.

- DONE 2026-09-22 (lane `wt-correct`, `dev/correct-findings.md`
  section 7). `?frm` says it under `REML`, and `test-smooths.R`
  measures it: over seeds 44 to 48, `log(1 / sd^2) - log(sp)` is
  -0.011 to -0.005 for the `mu` smooth under REML against 0.129 to
  0.262 under ML, while the `sigma` smooth's stays where ML left it
  (0.142 to 0.170 against 0.138 to 0.165, ratio 1.026 to 1.037). The
  test pins those RATIOS. A first design put the `sigma` smooth on its
  boundary in both packages, where the difference measures nothing;
  the recorded one has both smooths interior. The entry as filed:
  REML against mgcv on a location-scale smooth (filed 2026-09-22).
  frmtmb's `REML = TRUE` integrates the `mu` coefficients and keeps the
  distributional coefficients outer, which is the double-GLM REML
  (Smyth and Verbyla; `nlme` varFunc; pinned against
  `gls(method = "REML")` at 1e-5). mgcv's LAML integrates every
  coefficient of every linear predictor, so for `sigma ~ s(z)` the two
  `REML` criteria differ by design, and nothing says so: the only
  frmtmb-versus-`gaulss` comparison (`test-smooths.R`) runs under ML.
  Two parts. (1) One sentence in `?frm` under `REML` naming the
  difference, so a ported mgcv model compared under REML is not read as
  a defect. (2) A test fitting `bf(y ~ s(x), sigma ~ s(z))` with
  `REML = TRUE` against `gam(list(y ~ s(x), ~ s(z)), family =
  gaulss(b = 0), method = "REML")` that MEASURES the gap in the fitted
  curves and smoothing parameters and pins its size, rather than
  asserting agreement. Integrating the distributional coefficients is
  not proposed: it would turn a gaussian model's sigma back into the
  ML estimate, and the inner problem can be unbounded as sigma goes to 0.

- DONE, lane wt-predfix: the draws methods refuse an unseen level with
  or without the flag, and say the flag is refused too; core's
  new-level errors are classed `frmtmb_new_levels` so the draws side
  can catch them. The entry as filed:
  Draws hint that leads to a refusal (found 2026-09-22 by the round-3
  recheck of 2.6d/2.6f). On a draws object, a `newdata` holding an
  unseen level WITHOUT `allow_new_levels` gets core's error, whose hint
  says "Use allow_new_levels = TRUE". Following the hint reaches
  frmtmb.sample's refusal, since new levels are not implemented on
  draws. The same happens with `sample_new_levels` alone. Either
  implement new levels on draws or have the draws methods replace the
  hint with the refusal.

- Singular-fit detection: the isSingular verdict is done (see the
  diagnostics/UX cluster below); what is left is profile CIs on
  boundary parameters. RESTATED 2026-09-07, because it does not hang,
  and it fails in TWO ways rather than one. Sweeping 17 gaussian fits
  whose grouping factor carries no signal, all returning in well under
  a second, `confint(parm = "theta_1", method = "profile")`:
  - dies inside `approx()` with "need at least two non-NA values to
    interpolate", a raw internal message (10 of 17 here, 6 of 17 on a
    reviewer's sweep; the split is seed-dependent, both modes always
    appear);
  - or returns a CI with `lwr = NA` and a finite `upr`, warning only
    "NA/NaN function evaluation", which names no component (7 of 17
    here, 11 of 17 on the reviewer's). This is the worse mode: a
    plausible-looking half-answer rather than a refusal, and the first
    pass of this triage recorded only the error.

  One fix covers both: catch it and return NA bounds with a warning
  naming the component, which is what the Wald path already does.
  [lme4 test-isSingular.R, #660]
- The offset ARGUMENT form: `frm(..., offset = )` is still an
  "unused argument" error. HALVED 2026-09-07: the offset-only model is
  done, `y ~ 0 + offset(o)` fits, and offset inside a dpar formula was
  already done. [glmmTMB test-offset.R, #625, #286]
- gam-style exclude= for zeroing individual smooths in prediction.
  Confirmed 2026-09-07: `predict(exclude = "s(z)")` still warns
  "ignoring unknown arguments to predict(): exclude". `re.form = NA`
  keeps smooths (implemented; keep the regression test).
  [glmmTMB test-smooths.R; mgcv semantics]
- confint/vcov excluding mapped parameters everywhere. Constant dpars
  are covered and nothing else maps yet, so this is a rule to apply
  when a new map appears rather than work waiting. [glmmTMB#1120]

### Closed at the 2026-09-07 triage (was: Open - medium)

- DONE. predict type grid for zi families: on a
  `zero_inflated_poisson()` fit, `type = "response"` equals
  `(1 - zi) * conditional` exactly, maximum difference 0.0e+00. The
  third part of the same entry, truncated conditional means, is done
  too and recorded under the open-issue sweep's "Fixed": `fitted()`,
  `predict(type = "response")` and `residuals()` report
  E[Y | lb <= Y <= ub].
- MOOT. "zprob on a non-zi model returns 0 not garbage": it now refuses
  by name instead, `Unknown dpar: 'zi' for response 'y'. Available:
  mu`, which is the better answer and retires the item as written.
  [glmmTMB#798, #873, #634]
- DONE, and a duplicate. dpar/nlpar names with dots or underscores are
  refused at R/bf.R:157 with the message this entry asks for; the same
  item already sits under "Addressed in v0.6" above.
  [brms tests.brmsformula.R]

## Diagnostics and UX cluster (2026-09-01)

The porting papercuts: what a user moving from glm, lme4, glmmTMB or
brms meets before anything statistical goes wrong. Regression tests in
tests/testthat/test-diagnostics-ux.R.

### Fixed

- `cbind(successes, failures)` binomial responses are ACCEPTED, which
  is what every reference package does. The spelling is rewritten at
  parse time to the internal `successes | trials(successes + failures)`
  form, so frame assembly, `valid_y`, `fitted()`, `predict()` and
  `simulate()` need no matrix branch of their own and the two spellings
  give bit-identical fits. Verified against `glm(cbind(s, f) ~ x)`:
  coefficients, logLik and standard errors all agree to 1e-5 or better.
  `cbind(s, f) | trials(n)` (two contradictory sources of trials), a
  three-column `cbind()`, and a fractional failure column are refused
  with messages that name the actual problem; the old message spoke
  about `trials` without saying what the user had written wrong.
  Matrix-response families (multinomial) keep their own spelling.
  [glmmTMB#1319, #1325]
- A model with zero free outer parameters (`y | trials(n) ~ 0`) fits
  degenerately instead of dying inside nlminb with "'d' must be a
  nonempty numeric (double) vector". `optimize_obj()` evaluates the
  template once and reports convergence 0 with the message "no free
  parameters (degenerate model)"; `logLik` is the template's, with
  `df = 0`. `par_est_se()` and `diagnose()` were fixed alongside: an
  empty sdreport summary has no rows for `as.list(what = "Std. Error")`
  to reshape, and `check_convergence()` took `max()` of an empty
  gradient. [glmmTMB#1325, #1317]
- One-level grouping factors and gaussian OLRE now have lme4's
  three-way control vocabulary: `frmtmb_control(check_nlev_1 =)` and
  `check_olre =`, each `"warning"` (default) / `"ignore"` / `"stop"`.
  Both previously fit silently. The nlev check fires only on SCALAR
  blocks - a structured block over several terms per level (ar1, us,
  the spatial covstructs) is one realization of a field, where a single
  grouping level is the normal spelling. The OLRE check fires only when
  sigma is free to absorb the variance: `se()` and a constant sigma
  both identify the split, which is exactly the random-effects
  meta-analysis. [lme4 lmerControl checks]
- `diagnose()` gained three checks and lost a crash. It errored on
  ANY fit without random effects, because `theta` is NULL there and
  `abs(NULL)` is an error rather than an empty result. The new checks:
  a complete-separation heuristic for binomial-type fits (|coef| > 10
  on the link scale WITH a standard error to match - a genuinely large
  effect on a well-populated cell keeps a small se); predictor-scale
  warnings (|log10 sd(x)| > 3, pointing at `autoscale`); and an
  isSingular-style verdict listing every variance component on the
  boundary of its parameter space (sd at zero, |cor| at one), read off
  the estimates so it stands independently of `pdHess`.
  [glmmTMB diagnose(), lme4 isSingular]
- `simulate()` returns the response's own type. The four ordinal
  families had NO simulator at all ("Family 'cumulative' has no
  simulator yet"); they now have one, and it hands back an ordered
  factor carrying the original levels rather than 1..K codes. The
  category distributions are built in plain doubles, one branch per
  family, and reproduce `exp(lpdf)` at the observed category to 1e-15
  for cumulative, sratio, cratio and acat (the taped lpdf only scores
  the observed category, so the whole distribution is new code and is
  pinned against it). `multinomial()` gained a simulator too, returning
  an n x K count matrix with the response's column names in a data
  frame of matrix columns (the lme4 convention). `simulate()` now
  respects `na.exclude` padding like `fitted()` and `residuals()` do;
  the internal consumers that work in fitted-row space
  (`frm_bootstrap()`, `dharma_residuals()`, `pp_check()`) unpad first.
  `dharma_residuals()` refuses ordinal fits outright: DHARMa's rank
  transform needs a numeric scale, and an ordinal response has only an
  order. [glmmTMB test-simulate.R; lme4#737]
- An nlpar whose name is also a data column is refused. The nonlinear
  body resolved the name to the PARAMETER and silently ignored the
  column, so the fit ran and reported numbers for a model the user did
  not write. Silent precedence was the other option and is worse: no
  one would remember it. [brms#391]
- A nonlinear fit that dies from the default zero starting values now
  names `start=` and the template layout instead of surfacing RTMB's
  own error; a non-convergence warning on an nl fit says the same. The
  raw "NA/NaN function evaluation" from nlminb is muffled on that path,
  since it is the optimizer noticing the same undefined objective the
  error already names. [brms#734 doctrine]
- `anova()` no longer refuses every REML fit. A REML likelihood is a
  likelihood for the error contrasts of its fixed-effect design, so two
  of them are on a common scale exactly when the designs span the same
  column space - which is the usual REML comparison, of
  variance-component structures with the fixed effects held fixed. The
  check projects each design onto the other's column space, so a
  reordered but equivalent design passes (which also settles the "REML
  logLik invariance to fixed-effect term order" item). Different column
  spaces are refused with the reason, and mixing REML with ML fits is
  refused separately. [glmmTMB#776]

### Already worked (regression tests added)

- `offset()` inside a dpar formula (`sigma ~ x + offset(o)`) reaches
  the likelihood exactly - the fitted logLik matches a hand-rolled
  `dnorm(y, mu, exp(Xb + offset))` to 1e-13 - and follows through to
  `predict(dpar = "sigma")` both in sample and on newdata. Pinned down
  so it cannot regress into the silent drop glmmTMB#625 describes.
  [glmmTMB test-offset.R]

## Open-issue sweep (2026-09-01)

Mined from the *currently open* trackers of brms (145), lme4 (191) and
glmmTMB (223); 34 shortlisted and run against frmtmb. Fixed items have
regression tests in tests/testthat/test-open-issues.R, except lme4#303
and lme4#464/#156, which live in
tests/testthat/test-aliased-grouping.R.

### Fixed

- Random-effect terms crossed with `*` or `:` (`y ~ x * (1 | g)`) now
  error instead of being silently refit as `+`. [lme4#196]
- `mo()`/`mi()` interaction multipliers: the numeric type gate never
  fired for character vectors (`is.numeric(as.numeric("a"))` is TRUE),
  so the column went all-NA and the fit died at "NA/NaN gradient
  evaluation". [brms#1828]
- `anova()` rejected fits with different `nobs`; previously it compared
  likelihoods across data sets and returned a negative Chisq.
  [lme4#622]
- `||` over a factor produced a fully correlated `us` block (|cor| up to
  0.99), the opposite of what the syntax promises. `parse_linpred()` now
  expands each `||` term itself and tags every piece `diag()`, so a
  factor's levels get independent variances; the fit is identical to an
  explicit `diag(f | g)`. Numeric double bars keep lme4's block split
  and their old estimates, because `diag` and `us` coincide at dimension
  one. [lme4#818]
- Prediction at an aliased cell of a rank-deficient design returned the
  random-effect contribution alone. The fit now freezes the null space
  of the fixed-effect design, and `predict(newdata =)` returns NA (with
  NA standard errors) plus one warning naming the dropped columns for
  the rows that load on it. Rows that merely restate a kept column
  (`x2 = 2 * x`) stay exact, and the in-sample paths are untouched.
  lme4 still returns the partial sum silently. [lme4#303]
- Grouping factors written as calls - `(1 | factor(x))`,
  `(1 | interaction(a, b))` - now fit. reformulas re-evaluates the bar
  RHS inside the model frame, where the call's own arguments are not
  columns, and died with an error raised several frames down
  ("unique() applies only to vectors"). Frame assembly now points the
  bar at the frame column the expression already produced; the original
  expression is kept for labels and for newdata prediction, and `:`
  / `/` groupings keep their reformulas expansion. [lme4#464, #156]
- The quadrature defect cluster (dev/fuzz-findings.md N1-N4). TMBad's
  `marginal_gk` rescales each integrand ONCE, at whatever parameter
  values the template holds when `MakeADFun` tapes it, and freezes that
  `(mu, sigma)` pair. One cold calibration explained all of it: every
  conditional mode but the first came back `NA` (the marginalized
  objective carries none, and `parList()` slid an outer value into the
  first slot), and poisson, Gamma and Beta over nested scalar blocks -
  Beta over a single one - died at a bare `NA/NaN gradient evaluation`.
  `frm()` now fits the plain Laplace objective first, tapes the
  marginalized one at that optimum, and reads the modes back from the
  inner Newton solve there. They match `glmer(nAGQ = 25)`'s `ranef()`
  to 3e-05. `quadrature` crossed with `trunc()` is refused instead:
  the normalizer `log(F(ub) - F(lb))` underflows at the Gauss-Kronrod
  nodes, so the objective is `-Inf` even at the Laplace optimum, and
  the fit used to report `logLik = +Inf` as converged. What survives is
  a runtime limitation on hard likelihoods (singular variance
  components, nested blocks on thin data), reported as an error naming
  `quadrature` rather than an RTMB string. Regression tests in
  tests/testthat/test-quadrature-defects.R.
- `mixture()` under `REML = TRUE` or `frmtmb_control(profile = TRUE)`
  is refused. Both integrate the fixed effects out with a Laplace
  approximation about a single inner mode, and a mixture likelihood is
  invariant to permuting its components, so it is multimodal in exactly
  those coefficients. The fits used to stop at `NA/NaN gradient
  evaluation` or report a gradient near 1e9 with no guard.
  `quadrature = TRUE` stays allowed - it marginalizes the random
  effects, not the coefficients - and test-v19.R pins down that it is
  exact when the per-group integrand is univariate.
- Truncation reached only the likelihood, never the post-fit surface.
  `fitted()`, `predict(type = "response")` and `residuals()` now report
  E[Y | lb <= Y <= ub] (closed forms for every family with an `lcdf`:
  gaussian, lognormal, poisson, exponential, weibull, inverse.gaussian;
  the poisson form reuses the objective's F(lb-1) convention), and
  `simulate()`/`posterior_predict()` reject out-of-bounds draws instead
  of sampling the untruncated distribution (23% of draws used to land
  outside [lb, ub] on a Poisson trunc(2, 6) fit, which silently
  invalidated DHARMa and pp_check). Dpar-scale predictions stay
  untruncated on purpose. `residuals(type = "osa")` was wrong too: the
  taped density integrates to 1 only over [lb, ub], so the conditional
  CDF is now built on that domain (and never with `fullGaussian`, since
  a truncated gaussian is not gaussian). [brms#1923, #1903]

### Mitigated

- `ar1()`/`hetar1()` over an ordering factor with gaps still treat level
  POSITION as time - dropping times 7-9 from a 1..10 series makes
  cor(t6, t10) come back as rho, not rho^4, and biases rho itself. That
  reading is glmmTMB's, and the glmmTMB agreement tests pin it down, so
  the likelihood is unchanged and frame assembly warns instead: when the
  ordering levels are whole numbers but not consecutive, the warning
  names the gap and points at `ou()` over `num_factor()`, which is the
  correct spelling for irregular spacing. Non-integer labels stay
  silent, since position is then the only available meaning.
  [glmmTMB#1278]

### Open - medium

- `quadrature = TRUE` still breaks down on hard likelihoods: a variance
  component near zero (the fuzzer found `sd = 8.8e-05`) defeats the
  finite-difference curvature estimate `marginal_gk` calibrates with
  (`dx = 1`), and nested scalar blocks on thin data make the outer
  integrand the output of a frozen inner rescaling. `quad_fit()` tries
  three calibration points and then errors, naming `quadrature`. A real
  fix wants an integrator that recalibrates per evaluation; TMBad's
  `adaptive = TRUE` is meant to be that and is measurably worse, so it
  would have to be built rather than switched on.
  Confirmed 2026-09-07: unchanged at 0.53.0, and the fix is still an
  integrator to build rather than a flag to set.
  CLOSED in the round of 2026-11-13 (lane quadseam2): not reproduced. 0
  breakdowns in 240 one-block fits with a group sd of 0 or 0.05 over six
  families, 145 of them ending below an sd of 1e-3 (dev/quadseam2-break.R).
  The rule's anchor-dependent error is 4846, set by TMBad's integrator
  tolerances (upstream TMB-7).
- No `link_zi` / `link_hu`: the zero-inflation and hurdle parts are
  logit-only, as in glmmTMB. Confirmed 2026-09-07:
  `zero_inflated_poisson(link_zi = "probit")` is an unused-argument
  error. [glmmTMB#847]

(`cbind(successes, failures)` and the zero-free-parameter model moved
to the diagnostics/UX cluster below; both are fixed.)

### Verified immune (regression tests added)

- Zero prior weights are exactly equivalent to subsetting. [lme4#880]
- `(1 | a * b)` expands to a + b + a:b; lme4 still cannot. [lme4#234]
- Nonlinear fixed-effect SEs match nlme; nlmer is ~100x too small on
  the same fit, and `predict(newdata =)` works. [lme4#819, #164]
- REML predictions agree with `fixef()`. [glmmTMB#1143, #983]
- Numeric vs character grouping levels in newdata. [lme4#616]
- Non-integer binomial/poisson responses rejected. [lme4#682, #180]
- `t2()` matches mgcv; `te()`/`ti()` refused clearly. [glmmTMB#1082]
- Discrete truncation normalizes with F(lb-1). [brms#1903, #1923]

## OSA and inference surface (2026-09-01)

From the compatibility-registry probes and the grammar fuzzer.
Regression tests in tests/testthat/test-osa-inference.R.

### Fixed

- `cens()` x `residuals(type = "osa")`. A censored row contributes a
  probability MASS, and in the tape that contribution does not depend
  on the observation at all, so `fullGaussian` inverted an exactly
  singular Hessian block and `oneStepGeneric` integrated a flat slice
  to infinity and returned NaN. What is well defined is the CDF of the
  UNCENSORED rows conditional on the censoring events, so those rows go
  in `subset` and the censored rows in `conditional`; an uncensored row
  is a draw that landed inside the censoring window, so its integration
  domain is that window, exactly as a `trunc()` fit's is. Censored rows
  return NA. Verified against the analytic conditional PIT
  `qnorm(F(y) / F(c))` to 7e-09 and by KS uniformity. Row-varying
  censoring points (the distribution of an uncensored response is then
  not identified without a model for the censoring process) and
  interval censoring are refused with a message that also says why
  `dharma_residuals()` is not the fallback: `simulate()` draws the
  LATENT uncensored response, so its draws are not comparable with the
  observed censored values.
- `cens()` x `simulate()` semantics. Drawing the latent response is
  CORRECT and is what brms does: no `posterior_predict_*` method in
  brms 2.23.0 reads the censoring column (only `log_lik_censor` does),
  and brms's `pp_check()` therefore drops the censored rows outright
  ("Censored responses are not included"). The model describes the
  latent distribution; censoring belongs to the observation process.
  Documented as the default, with `simulate(censored = TRUE)` as the
  opt-in that applies the mechanism: every draw is recorded at the
  edge of the observation window, so the draws become comparable with
  the observed data. That needs one censoring point per side (type-I
  censoring), because an uncensored row's censoring point is unknown
  when the times vary by row; row-varying times and interval censoring
  are refused.
- Ordinal x `residuals(type = "osa")`. `oneStepPredict` re-tapes with
  the response promoted to a parameter, and the ordinal lpdfs index and
  compare with it (`y == K`, `tau[pmin(y, K1)]`), which no advector
  supports. The four ordinal families now carry an OSA branch that
  selects the category with a Lagrange basis over 1..K - exact in
  floating point at integer y - and applies the `@keep` data-term
  indicator that RTMB's own densities get from `dGenericOSA`. The
  residuals match the analytic randomized quantile residual to 4e-14
  and are uniform under KS for cumulative, sratio, cratio and acat,
  with or without random effects.
- Raw LAPACK error from `solve(jointPrecision)` under REML or
  `profile = TRUE`. See fuzz finding N4.

### Open - medium

- OSA under `cens()` covers the uncensored rows only. A residual for a
  censored row would have to be a randomized quantile inside the
  censoring interval, which `oneStepPredict` cannot produce; doing it
  would mean computing the conditional CDF at the censoring point
  outside TMB. Confirmed 2026-09-07: a standing design limit, not a
  defect that a fix would close.
- `dharma_residuals()` on a censored fit compares latent draws with
  observed censored values and is not valid. It neither warns nor
  refuses. Confirmed 2026-09-07: `dharma_residuals()` on a gaussian
  `cens()` fit returns normally, silently. `simulate(censored = TRUE)` makes the draws comparable, but
  the point mass it puts at each censoring point is not a distribution
  DHARMa's rank transform can use, so it is not a drop-in fix.
  CLOSED in the round of 2026-11-11 (lane silent): a censored row's
  residual is drawn over its event through DHARMa's PIT tie rule;
  `tests/testthat/test-dharma-cens.R`, `dev/silent-findings.md`.

## Code-review fixes, v0.22-v0.25 (2026-09-01)

Confirmed defects from a review of the v0.22-v0.25 work. Regression
tests in tests/testthat/test-review-v25.R.

### Fixed

- `cens()` x `trunc()` was a silently wrong likelihood. Censoring
  contributed `log(1 - F(y))` / `log(F(y))` against the whole line and
  truncation then subtracted `log(F(ub) - F(lb))`, so only the
  normalizer was windowed: the model censored the UNTRUNCATED
  variable. Under truncation a right-censored row observes
  `y < Y <= ub` and a left-censored one `lb <= Y <= y`, so the
  numerators are `(F(ub) - F(y)) / Z` and `(F(y) - F(lb)) / Z`, with
  `Z` the window mass and the discrete inclusive lower bound still
  `F(lb - 1)`. An interval-censored row was already a windowed
  difference of CDFs and only needed the division by `Z`, which it had.
  Verified against hand-rolled likelihoods: gaussian on `[-1, 3]`
  right-censored at 1.5 matches to 1e-8, and the residual sd drops
  from 1.021 (old composition) to 0.896 against a data-generating 0.9;
  the discrete composed form matches a `ppois` reference to 1e-10.
  The corrected likelihood is also the one `simulate(censored = TRUE)`
  draws from (truncate by rejection, then clamp to the censoring
  window), which the old form was not. The OSA path is unchanged and
  still matches the analytic PIT `(F(y) - F(lb)) / (F(c) - F(lb))` on
  the uncensored rows to 5e-14, so `osa_cens_domain`'s window
  intersection and the likelihood still agree.
- `residuals(type = "deviance")` ignored `se()`. The gaussian unit
  deviance `(y - mu)^2` assumes one dispersion, which `se()` removes:
  two rows with `se` 0.1 and 0.5 got the same scale. The known
  variance now enters as a glm prior weight `sigma^2 / s_i^2`, which
  is the familiar `1 / se_i^2` when `se()` maps `sigma` out and 1
  (hence exact `glm()` agreement) when there is no `se()`.
- `quadrature = TRUE` x `predict(se.fit = TRUE)` died non-conformable.
  A marginalized objective has no `b` rows in its covariance, so the
  Z block was cbind'd against an empty column-position vector. The RE
  columns are dropped and the standard error is reported conditional
  on the modes, with a warning saying the random-effect uncertainty is
  not in it.
- `frm_sample()` mode inits could sit outside `lower`/`upper`. Stan
  turns a bound into a constrained transform, so an init at or past it
  has no preimage and rstan reports an unrecoverable initialization
  failure naming neither parameter nor bound. Every chain's init is
  clamped strictly inside the box (jittered chains included), and a
  bound that excludes the ML mode itself warns.
- `aterms_for_newdata()` dropped `vint()`/`vreal()`. A custom family
  reading `aterms$vreal1` in its `mean_fn` then returned a LENGTH-0
  prediction with no message. Those payloads are now required on
  newdata (the error names the missing column) and the general
  fallback warns rather than omitting silently.
- `quad_fit()` kept the first non-stationary candidate instead of the
  one with the lowest objective.
- `get_joint_cov()` inverted the joint precision by hand, so a
  singular REML/profile fit threw a raw LAPACK message from inside
  `predict(se.fit = TRUE)`. It routes through
  `solve_joint_precision()` and degrades to NaN plus one warning, as
  `vcov()` does.
- `decode_cens()` rejected the character codes `"0"`, `"1"` and
  `"-1"` that its own error message advertises; numeric-looking
  strings are coerced before prefix matching.

### Open - medium

- `conditional_effects(method = "predict")` still drops an unevaluable
  `vint()`/`vreal()` payload silently (`ce_aterms()`), where
  `aterms_for_newdata()` now errors or warns. The grid case is
  deliberately laxer, but a custom family that needs the payload gets
  the same length-0 mean there. Confirmed 2026-09-07 at
  R/conditional-effects.R:14: `ce_aterms()`'s `strict` set is trials,
  se, trunc_lb and trunc_ub, and vint/vreal are not in it.
  CLOSED in the round of 2026-11-11 (lane silent): `ce_aterms()` refuses
  an unevaluable custom data term or `rate()`;
  `tests/testthat/test-newdata-aterms.R`.
- `cens()` stays refused for discrete families, so the discrete
  censored-truncated branch is reachable only through
  `build_objective()` and is tested that way. Confirmed 2026-09-07:
  a poisson `cens()` fit refuses with "cens() is not supported for
  discrete families yet (truncation is)".
  CLOSED: poisson censors since 0.54.0, and at 0.73.0 every
  discrete family brms 2.23.0 censors does (lane cdfs).

## Recorded by the loose-ends lane, 2026-09-07

Found while clearing other debt; none of it is done. The first entry is a SILENT WRONG ANSWER, which this package treats as the worst category: the feature search stays quiet in exactly the case that matters and speaks in one that does not.

- `frm_curve_feature()`'s stencil span check is incoherent, and both
  main and every branch share it. When the five-point stencil leaves a
  `ps()` term's span, the guard at `curve-feature.R:235` is true and
  the code then re-asks about the WHOLE grid: it refuses when some
  unrelated grid row leaves some other term's span (evidence the search
  never touched), and stays silent in the case that actually matters,
  where the stencil left the span but the grid is clean. `parts$span`
  holds the right answer at `:224` and is discarded. `frm_curve()` and
  `frm_curve_deriv()` both warn about their own excursions; the feature
  path, which `sp_span_stop()`'s own roxygen at `curve-cov.R:50-56`
  argues is the one that most needs to speak, says nothing. Fixing it
  means changing what a refusal keys on, so it is a behavior decision
  rather than debt. Covered both ways by test-span.R's two-ps() test.
- `gp()` has no Rd topic. It is a formula special, parsed at
  R/parse.R:960 and registered at R/covstruct.R:1587, documented only
  in the vignettes and not exported, so an unqualified roxygen
  `[gp()]` resolved against installed brms until this lane unlinked
  it. A topic for it is a documentation feature rather than debt:
  `ps()` has one because `ps()` is called directly and `gp()` never is.
- `local_mocked_bindings()` without `.package` at
  extensions/frmtmb.ode/tests/testthat/test-ode.R:128 and :132. The
  same defect was cleared in core and in frmtmb.sample; ode was left
  because verifying a change there means checking a package this lane
  does not otherwise touch.
  CLOSED in the round of 2026-11-13 (lane hygiene): both mocks name `.package =
  "frmtmb.ode"`.
- Several test files run only under `pkgload::load_all()`, because they
  reach package internals by bare name, and `test_check()` hides it.
  Measured under a bare `test_file()` against the installed package:
  tests/testthat/test-compat-register.R fails all 27 tests at
  `frmtmb_compat_contrib`; tests/testthat/test-structure.R takes 13
  errors at `fam_structure`, `structure_unit`, `structure_gate`,
  `structure_allows`, `structure_group_codes` and
  `check_structure_block`; and frmtmb.sample's test-loo.R takes 6 at
  `mixture`, `mvbf`, `cumulative`, `rescor_matrix` and
  `expose_functions`, none of which the file attaches. Qualifying the
  calls would make each file runnable on its own.
  CLOSED in the round of 2026-11-13 (lane hygiene): the three files qualify
  every internal and name each mock's package; each passes under a bare
  `test_file()`.

## Recorded by the skew-normal start lane (wt-skewinit), 2026-09-22

Found while fixing the `alpha = 0` stall. Neither item is done, and
neither is the defect that lane fixed.

- **A `sigma` start taken from `sd(y)` ignores the `mu` predictor, in
  every family that does it.** `sigma` in these families is the
  CONDITIONAL standard deviation, so the marginal `sd(y)` overstates it
  by whatever the mean structure explains. On the wt-skewinit design
  the start was `log(sd(y)) = 0.662949` against a fitted
  `sigma_(Intercept)` of `-0.014760`, a factor of two. `skew_normal()`
  now starts from the residual sd; `gaussian()`, `student()`,
  `lognormal()`, `exgaussian()`, `asym_laplace()` and every other
  family written as `sigma = function(y, aterms) stats::sd(y)` in
  `R/families.R` still do not. For those families the optimizer
  recovers without help, so this is cost and conditioning rather than a
  wrong answer, and changing it moves the optimizer path of nearly
  every fit in the package. `dev/skewinit-starts.R` measures what the
  change is worth on skew_normal, where it does change the answer:
  arm `res_sdy` (residual alpha, marginal sigma) stalls on 1 of 40
  seeds of the dead-draw stream, arm `res_sdr` (residual sigma too) on
  0 of 40.

- **`skew_normal()` has a second local optimum away from `alpha = 0`,
  which the stationary-point escape does not reach.** Construction, in
  `dev/skewinit-falsealarm.R`, arm `mild_a05` seed 22: true `alpha`
  0.5, n = 200, the data from that script's `make_mild(22, 0.5, 200)`.
  The fit converges at `alpha = -0.551280` with logLik -351.81810,
  while `sn::selm` reports -351.79426 at `alpha = 0.672091`, a
  shortfall of 0.023841. The escape does not fire because `|alpha|` is
  0.55, far outside the 0.05 stationary-point window, and it should
  not: this is ordinary multimodality, not the singular point, and a
  window wide enough to catch it would refit on genuine optima. It is
  1 of 240 fits over six arms. Filed rather than fixed because the
  remedy is a multi-start policy, which is a decision about every
  family rather than about this one.

- **`diagnose()` says nothing about a dpar whose information is
  singular.** A `skew_normal()` fit can converge cleanly with `alpha`
  0.2477 and a standard error of 5.09, and every check passes:
  convergence 0, `pdHess = TRUE`, smallest covariance eigenvalue
  0.0045, max abs gradient 4.3e-05. Construction in
  `dev/skewinit-claims.R`, seed 3 of that script's `make_sym()` at
  n = 50. The only signal the user gets is the standard error. When
  `alpha` runs away instead, `diagnose()` does speak (convergence 1,
  `pdHess = FALSE`, eigenvalue -0.378), so the gap is the FINITE
  weakly-identified case. Whether `diagnose()` should carry a
  "this parameter is barely identified" line is a design question about
  every family, not about skew_normal, which is why the wt-skewinit
  lane did not add one.

## Added by wt-skewinit after punch round 1, 2026-09-22

- **`quadrature = TRUE` calibrates the Gauss-Kronrod tape at the
  Laplace optimum and never recalibrates it.** When that Laplace
  optimum is a stall, the stationary-point escape re-optimizes a tape
  frozen at the wrong point: on acceptance seed 1 with `(1 | g)` it
  recovers 24.262 of 24.272 units and still lands 1.003e-02 below the
  unstalled fit, against 9.5e-09 for the same model under Laplace.
  Reproduction: `dev/skewinit-punch1c.R`. The fix is to escape BEFORE
  `quad_fit()` calibrates, or to recalibrate after it, both of which
  are changes to `quad_fit()` rather than to the escape.
  CLOSED in the round of 2026-11-11 (lane quadseam): `quad_fit()` escapes on the
  Laplace objective before it tapes the rule, and re-tapes after any
  later move; the case lands 1.0e-8 from the unstalled fit
  (`dev/quadseam-punch1c.R`).

- DECIDED 2026-09-24 (user): KEEP REPORTING nonzero optimizer
  convergence codes, "I'd rather people think about their fits". The
  measured case for each option is in `dev/predfix-findings.md` item 7;
  nothing changed. The entry as filed:
  **nlminb reports "false convergence (8)" on fits that satisfy
  frmtmb's own gradient criterion.** Construction in
  `dev/skewinit-m3.R`: `set.seed(8)`, n = 200, `x ~ N(0, 1e4^2)`,
  `y = 0.001 x + rskewnorm2(n, 0, 1.5, 4)`. The fit reaches
  logLik -342.388188574, which equals `sn::selm` to 2.3e-10, at a
  finite alpha of 5.79, with max abs gradient 4.81e-04 against a
  `grad_tol` of 1e-3, and warns. Measured causes ruled OUT: autoscale
  (`par_units` is NULL, it never engaged) and the escape (it never
  fired); the cause is which start the optimizer arrives from, and
  five extra restarts do not clear it. frmtmb reports the optimizer's
  code verbatim, so the question is whether a nonzero PORT code should
  still warn when the package's own convergence criterion is met. That
  is a policy decision about every family and every fit mode, which is
  why wt-skewinit did not change it.

- **`hmm()` does not carry a component's `post$stationary`.**
  `extensions/frmtmb.latent/R/hmm.R` copies `comp$init_dpars[[dp]]`
  into the composed family but nothing copies the stationary
  declaration, so `hmm(K, skew_normal())` keeps the alpha = 0 stall
  unguarded. `mixture()` was fixed in core in the same round and is
  the model to copy: build the declaration alongside `init_fns`, keyed
  by the same `paste0(dp, k)` name. Left to the extension's own lane.
  CLOSED in the round of 2026-11-11 (lane silent): `hmm()` copies the
  declaration per state; frmtmb.latent `test-hmm-stationary.R`.

## Added by wt-skewinit after punch round 2, 2026-09-22

- **A least-squares start for an intercept-less design helps several
  families and is NOT safe to ship as a general rule.** wt-skewinit
  briefly placed one for every family and had to withdraw it. The
  upside is real: on ordinary cell-means factor models with no scaling
  pathology the reviewer measured gaussian **+263.96**, Gamma
  **+624.94** and exgaussian **+16.85** log-likelihood units, and
  seven jobs in six families improved.

  The counterexample is why it is filed rather than shipped.
  `ypois ~ 0 + xt` with `xt` on a 1e-6 scale, n = 250, seed 23:
  the placement starts the coefficient at 1.6e6, nlminb reports
  "X-convergence (3)" before the fit moves because the relative step
  is negligible at that magnitude, and the answer is **1967.03 units**
  below `stats::glm()`, with convergence 0 and no warning. A six-start
  sweep from 0 to 1e7 reaches glm's value, so it is the start and not
  multimodality. A scale sweep puts the crossover between 1e-4 (matches
  glm) and 1e-6. The value is right on the PREDICTOR scale and ruinous
  on the PARAMETER scale.

  A safe version needs one of: a guard on the resulting coefficient
  magnitude, or keeping the new start only when its objective beats the
  old one, which costs an extra evaluation but cannot lose. Either is a
  change to `make_start()` for every family and wants its own lane.
  Batteries to reuse: `dev/skewinit-noint.R` and its comparator.

- DONE, lane wt-predfix: `frmtmb_control(autoscale = )` defaults to
  `NULL`, which engages the pre-fit when a qualifying column's sd is
  below 1e-3 and its coefficient is an outer parameter. The job
  below reaches glm() exactly. The entry as filed:
  **frmtmb sits below `glm()` on a no-intercept poisson with a
  1e-6-scaled covariate, on the UNCHANGED build.** Same construction as
  above: `dev/skewinit-noint.R` job `pois_s6` gives -512.543671042038
  against glm's -449.965387300331, a gap of **62.578284**, and
  `rellib-r3` and the lane build agree to the last bit, so this is not
  wt-skewinit's. At scales 1, 1e-2 and 1e-4 frmtmb matches glm exactly.

  **`frmtmb_control(autoscale = TRUE)` fixes it completely.** An
  earlier version of this entry said autoscale does not rescue it,
  which was WRONG and would have sent the next reader away from the one
  remedy that already works; the claim is withdrawn here rather than
  edited out. Measured in `dev/skewinit-punch3.R`, log
  `skewinit-log/punch3-lane.txt`, autoscale off against on, both
  compared to `glm()`:

  | covariate scale | autoscale off | autoscale ON |
  |---|---|---|
  | 1 | 0.000000 | 0.000000 |
  | 1e-2 | 0.000000 | 0.000000 |
  | 1e-4 | 0.000000 | 0.000000 |
  | 1e-6 | **-62.578284** | 0.000000 |
  | 1e-8 | **-62.578284** | 0.000000 |

  So the open question is narrower than it looked: not "why is the fit
  wrong" but "why does the default not turn autoscale on here", since
  the default leaves the 62.58 gap in place. The fit still reports
  convergence 0 and says nothing, which is the part worth fixing.

- DONE by the same default, lane wt-predfix: at 1e-6 and 1e-9 the
  default now engages and beats the predictor-scale sweep on 24 of 24
  fits, by 0.115 to 7.14 units (`dev/predfix-skewalpha.R`). The entry
  as filed:
  **The same scale mechanism survives INSIDE a dpar that declares a
  stationary point, which is the one place wt-skewinit still places a
  start on an intercept-less design.** Reproduction in
  `dev/skewinit-punch3.R` part 2: `bf(y ~ xr, sigma ~ 1,
  alpha ~ 0 + xs)` with `xs` the covariate rescaled, n = 250, seed 1.
  At scale 1e-6 the placement starts the alpha coefficient at
  -6.769e+05 and the fit stops at **-346.8767477** with
  "X-convergence (3)", convergence 0 and no warning, against
  **-340.9903976** from a sweep of predictor-scale starts: **5.886
  units short, silently**. At 1e-9 the same, starting at -6.769e+08.
  At scales 1 and 1e-3 the default equals the sweep exactly.

  Two facts that keep this in proportion, and both belong here. Base
  is **-356.8824988** on the same design at every scale, so the lane
  is **9.65 to 18.91 units BETTER** than base, not worse. And over 48
  paired fits (12 seeds x scales 1, 1e-3, 1e-6, 1e-9,
  `dev/skewinit-alphascale-cmp.R`) the lane is better on **48 of 48**,
  worst gain +3.70194, best +26.444, mean better at every scale, with
  0 nonzero convergence codes on either build. The reviewer's own
  construction gave 33 better and 15 worse with a worst deficit of
  -0.012426; the designs differ, so both are recorded rather than
  reconciled. The defect is the shortfall against a predictor-scale
  sweep, NOT a regression against base.

  Why no test catches it: the lane's complement test uses a
  well-conditioned cell-means factor, where every column is 0 or 1 and
  the placement cannot produce a large coefficient. A test for this
  needs an intercept-less alpha design on a CONTINUOUS covariate whose
  scale is swept, asserting the default fit against the best of a
  predictor-scale start sweep on the same data. Filed beside the
  poisson entry because they share one mechanism: a start that is
  right on the predictor scale and too large on the parameter scale.

## Recorded by the phase-3a lane (wt-phase3a), 2026-09-24

- **frmtmb.spline: a penalty on negative hazards, as rstpm2 has.** Since
  the user decision of 2026-09-24, `rp_floored()` refuses a
  non-positive `d(eta)/d(log t)` on an EVENT row and only warns on a
  CENSORED row, which is where a cure-fraction design with
  `gamma1 ~ arm` puts it: 27 of 80 such fits flag rows past an arm's
  last event, with the fitted survival rising by 5.2e-04 to 0.13
  (`dev/phase3a-findings.md`). rstpm2 prevents the rise during the fit
  instead, with an adaptive quadratic penalty on negative hazards
  (`kappa.init = 1`, raised up to `maxkappa = 1000`). A comparable
  option on `royston_parmar()` would remove the warning at its source,
  at the price of a penalized likelihood that `logLik()` would have to
  report as such. Not started; the size of the change to the density
  and to `logLik()` is the first thing to measure.
- **frmtmb.spline: `frm_curve(dpar = "mu")` refuses on a
  `gamma1 ~ x` fit.** On the cure design above (seed 20260932,
  `df = 4`), `frm_curve(fit, dpar = "mu")` stops with "the assembled
  covariance of this grid disagrees with frm_linpred(se.fit = TRUE) by 1
  relative", on the released 0.7.0 build as well. On that one fit
  `dpar = "gamma1"` answers, and `dpar = "mu"` on a proportional-hazards
  fit of the same data answers; but on the reviewer's cure design
  `dpar = "gamma1"` refuses too, on 3 of 4 fits, identically on the
  released build. So the refusal reaches both dpars of a fit with a
  covariate on `gamma1`. It refuses rather than answering wrong, so it
  is filed rather than fixed; the cause is not yet known.

## Recorded by lane wt-predfix, 2026-09-24

- DONE: `fitted()` on a multivariate fit refused while `predict()`
  answered (`dev/shapes-findings.md`, "fitted(mv)"). It returns brms's
  `n x 4 x nresp` now.
- DONE: `vcov()` on a `REML = TRUE` or `profile = TRUE` fit with no
  random effect and no free dispersion died in `vcov_estimated()`
  (`dev/correct-findings.md`, "Found and NOT fixed" 1). TMB leaves the
  joint precision unnamed when there is no outer parameter.
- DONE in punch round 1: a random slope on a badly scaled column,
  found by the reviewer (`y ~ x + (1 + x | g)`, gaussian, scale-1
  optimum -311.327238; at sd 1.86e-3 seed 1 was 3.18 units short with
  code 0, and even with autoscale engaged at 1e-6 it was 4.87 and 1.79
  short on two seeds; base identical). Autoscale rescaled X but not Z,
  so the slope's log sd started where the scale-1 fit starts it. The
  pre-fit now rescales the Z column of `us()`, `diag()`, `us_t()` and
  `diag_t()` slopes too, and the default engages for a slope column
  below sd 0.05 (`dev/predfix-p1-slopecal*.R`, 736 fits).
- OPEN, from the same calibration: a random slope whose covariance
  structure is not `us()`, `diag()` or a Student-t block (`cs()`,
  `ar1()` and the rest), or whose column is not also a fixed effect
  (`y ~ 1 + (0 + x | g)`), is not rescaled, so it keeps the stall. And
  just above the 0.05 threshold the plain fit fell short by at most
  2.2e-4 units (spread 0.06, 64 fits). Filed by lane wt-predfix.
  CLOSED in the round of 2026-11-13 (lane slopescale): every random-effect
  column is planned on its own, in every structure where scaling is exact
  (0 of 72 triage fits and 0 of 78 structure fits short; the 0.05
  threshold is unchanged).
- OPEN, pre-existing, found by the wt-predfix reviewer: `frm_sample()`
  on a one-parameter model (`y ~ 0 + x`) fails inside rstan with "no
  more scalars to read", on the 0.62.0 base as well. Not reproduced by
  the lane, which only files it.
- DONE in punch round 1 (assigned by the organizer, found by the
  wt-simnewdata reviewer): `predict()` and draws `posterior_predict()`
  drew every `cs()` model as if the term were absent, in sample and at
  newdata, silently (max |z| 1216.7). `dev/predfix-findings.md`, the
  cs() section.
- DONE by lane wt-csfactor (`dev/csfactor-findings.md`), A SILENT WRONG
  ANSWER, pre-existing (0.62.0 through 0.64.0): `cs()` on a factor is
  fitted and predicted on the factor's INTEGER CODES.
  `ord_cs_values()` calls `as.numeric()` on the factor,
  so the model is linear in the codes (logLik -446.9233 against
  -446.6361 with the two dummy columns written out), and a `newdata`
  factor is re-coded from its own levels: a single row
  `factor("c")` gets level a's probabilities (0.1876, 0.6725, 0.1399)
  instead of (0.7430, 0.0883, 0.1687), from `fitted()` and `predict()`
  alike. Found by the wt-predfix reviewer, punch round 2
  (`dev/predfix-review2/r2-cs2.R`, seed 405). brms 2.23.0 builds
  treatment-contrast dummy columns, `fcb` and `fcc`, with one `b` row
  each (`dev/predfix-brms-csfactor.R`, `dev/predfix-log/brms-csfactor.txt`),
  so the fix is to build `cs()` from `model.matrix()` with the fit's
  contrasts and levels, in the frame and at `newdata`. That is what was
  done, one `bcs<j>` per design COLUMN; `tests/testthat/test-cs-factor.R`
  pins it and was seen to fail 27 of 46 with 3 errors on the 0.64.0
  reference build.
- The frmtmb.sample floor must move to the core that carries
  `frmtmb_new_levels` and exports `cs_offsets_add()`: against 0.62.0
  core the draws check falls back to its flagged path, core's old hint
  reaches the caller again, and `posterior_predict()` cannot find
  `cs_offsets_add()`.

## Filed by wt-mvprior after punch round 1, 2026-09-24

Found by the punch-round reviewer, reproduced on the lane build and on
brms 2.23.0's `stancode()` with the same data
(`dev/mvprior-filed.R`, `dev/mvprior-log/filed.txt`). All five are
pre-existing and none is a wrong answer: each is a loud refusal where
brms accepts the model. Not fixed by that lane.

### Closed at 0.64.0

All five shipped in the brms-parity round. The entries are kept with
what closed each one; NEWS.md's 0.64.0 section has the detail.

- **Three `bf()` summed with `+` fail at construction.**
  `bf(y1 ~ x) + bf(y2 ~ x) + bf(y3 ~ w) + set_rescor(FALSE)` warns
  `Incompatible methods ("+.frmtmb_mvformula", "+.frmtmb_formula")`
  and stops with R's "non-numeric argument to binary operator". Two
  `bf()` work, and `mvbf(bf(y1 ~ x), bf(y2 ~ x), bf(y3 ~ w))` works.
  brms accepts the three-term sum.
  SHIPPED: any number of `bf()` can be summed. The formula and the
  multivariate formula had two `+` methods and now have one, and `lf()`
  and `nlf()` take brms's `resp =` (lane mv, `dev/mv-findings.md`).
- **`cumulative()` in a multivariate model** is refused: "Families with
  extra parameters ('cumulative') are not supported in multivariate
  fits yet". brms accepts `bf(y1 ~ x) + bf(o ~ x, family =
  cumulative())`.
  SHIPPED: `cumulative()`, `sratio()`, `cratio()` and `acat()`
  responses keep their own thresholds and can share `|ID|` group
  effects. `cox()` and `mixture_mvn()` stay refused, now with the
  reason (lanes mv and thres).
- **`me()`** is not a function: `bf(y1 ~ me(xe, sde))` stops with
  `could not find function "me"`, R's message rather than a designed
  refusal. brms accepts it.
  SHIPPED: `me(x, sdx)` and `me(x, sdx, gr = g)` with brms's meaning
  and brms's names, agreeing with brms 2.23.0's Stan program to 1e-13
  on five shapes. See `?frmtmb-me` (lane me, `dev/me-findings.md`).
- **`0 + Intercept`** reads `Intercept` as a data column: "The model uses
  `Intercept`, which is not a column of `data`". brms accepts
  `y1 ~ 0 + Intercept + x` as its uncentered intercept.
  SHIPPED: brms's reserved intercept, as an uncentered class `"b"`
  coefficient, in the location, distributional and nonlinear-parameter
  formulas. `bf(center = FALSE)` is the same mechanism, and ordinal
  families refuse it as brms does (lane icpt0,
  `dev/icpt0-findings.md`).
- **`student()` with `set_rescor(TRUE)`** is refused: "rescor = TRUE
  requires all responses to be gaussian (got: student)". brms accepts
  it (a multivariate student-t).
  SHIPPED: brms's multivariate Student-t, one shared `nu`, a sigma per
  response, checked against `mvtnorm::dmvt()` and brms's own
  `log_lik()` (lane mv, `dev/mv-findings.md`).

## Filed by wt-mvprior after punch round 2, 2026-09-24

Reported by the punch-round-2 reviewer with probes in
`dev/mvprior-review2/` (`r2-probe-*.txt`, `r2-brms-defaults.txt`,
`r2-sample-*.txt`), measured on base 0.62.0 as well. Filed as reported;
the lane did not re-measure them. None is a wrong answer from the fit.

### Open - medium

- **frm_sample() gives a mixture's `sigma1`, `sigma2` and `theta` no
  default**, where brms uses `student_t(3, 0, mad)` on each sigma and
  `dirichlet(1)` on the mixing proportions, and the announcement does
  not list them among the slots it leaves flat.
- **Three spellings frmtmb accepts and brms refuses:** `cor` with
  `dpar = "mub"`; a bound (`lb`/`ub`) with `coef`; and class `b` with
  `coef = "Intercept"` on `y ~ 1`.
  CLOSED in the round of 2026-11-11 (lane priortab): the first spelling only,
  `cor` with `dpar` (and `nlpar`), refused as brms. `coef = "Intercept"` on
  `y ~ 1` is refused already (checked on the lane build); a bound with `coef`
  stays frmtmb's own box on frm() (`?set_prior`, Hard bounds) and refused by
  frm_sample(), so that spelling stays open as a decision.
- **One spelling brms accepts and frmtmb refuses:** `Intercept` with
  `coef = "2"` on `cumulative()`, brms's per-threshold intercept.
- **`cratio()` with `disc ~ z`** is unsupported.
- **default_prior() rows brms has and frmtmb lacks:** `sd` rows with
  `coef = "Intercept"`, the per-threshold ordinal `Intercept` rows
  (`coef = "1"`, `"2"`, ...), and a `theta1` row on a mixture whose
  sigma is modeled.
  CLOSED in the round of 2026-11-13 (lane priors2): brms lists `theta` (dirichlet(1)), not `theta1`, with sigma1 modeled; default_prior() lists it now, and the sd coef and per-threshold rows already were.

## Filed by wt-phase3b after punch round 2, 2026-09-24

- **Core seam: a log-difference slot for interval and truncation
  masses.** frmtmb forms an interval-censored row as
  `log(F(y2) - F(y))` and a truncation window as `log(F(ub) - F(lb))`,
  both on the probability scale from one `lcdf` slot. That loses every
  digit when the two values agree to their error, and holds the mass at
  1e-300 or above. frmtmb.eam works around it for `wiener()` by
  recognizing the upper edge inside its own `lcdf` and returning the
  mass there (`ddm_rt_linterval_b()`, 4.9e-11 on the log against 751
  Rmpfr intervals), which is why left or interval censoring cannot be
  combined with `trunc()` on that family. A family slot
  `linterval(lo, hi, dpars, aterms)` returning the log mass directly
  would remove both the workaround and the refusal. Test: an interval
  holding 1e-40 of the mass before it, against Rmpfr, through the core
  path.
  CLOSED in core at 0.73.0 (lane cdfs): `frmtmb_family(cdf_log = )`
  and `log_window()` form every censored row and truncation window on
  the log scale. frmtmb.eam's `wiener()` declares no `cdf_log` and
  keeps its workaround and its refusal.
- **Core seam: refuse a missing `dec()` on a censored row by name.**
  For `wiener()` a left- or interval-censored row reads `dec()` (the
  boundary is known), a right-censored row does not. frmtmb's
  `na.action` drops a row with an NA `dec()` before the family sees it,
  with "1 row removed because of missing values"; the family cannot
  refuse it or keep a right-censored row whose `dec()` it would not
  read. Needs a hook that lets a family say which addition terms a row
  needs, by censoring code. Test: a right-censored row with NA `dec()`
  kept, a left-censored one refused by name.
- **Under-coverage of log sd(log bs | s) on the base build.**
  `wiener()` at 30 subjects by 400 trials, no censoring, no
  contaminant, fresh seeds 2001 to 2070 on frmtmb.eam 0.10.0: the Wald
  interval for the log subject sd of log boundary separation covers on
  60 of 70, 85.7 percent, Wilson [75.7, 92.1], mean SE 0.1307 against
  an sd of 0.1426 (SE/sd 0.917). Every other quantity covers on 65 or
  66 of 70. From the review of punch round 1
  (`dev/phase3b-review2/cov-summary-fresh.log`). Not caused by items
  3.4 or 3.5; not investigated. Test: coverage of that quantity on
  independent seeds, with enough replicates for the Wilson interval to
  exclude or include 95.

## Filed at the 0.64.0 release (2026-09-25)

The brms-parity round's "Left open" list, from
`dev/parity-round-20260925.md`. Each bullet names the lane that found
the item and the findings file with its measurement. Six lanes started
on 2026-09-28; the items they closed at 0.65.0 say so.

### Open - high priority

- **The convergence check fires on correct fits.** "Large maximum
  absolute gradient" appears on ordinal and multivariate fits whose
  likelihood identities hold to 1e-12, and on fits with an active
  bound. The 1e-3 threshold is absolute, so it does not scale with the
  data or the parameter count. Found by lanes thres, mv and arcov
  (`dev/thres-findings.md`, `dev/mv-findings.md`,
  `dev/arcov-findings.md`). Done at 0.65.0, lane wt-gradcheck.
- **Refits can lose a threshold.** `frm_bootstrap()` and other refits
  recount the ordinal thresholds on each simulated data set, so a
  category that is empty in one draw silently changes the model that
  draw fits. Lane thres (`dev/thres-findings.md`). Done at 0.65.0,
  lane wt-thresrefit: the bootstrap never recounted; `influence()` did.
- **`y ~ x + cs(x)` is not identified and is not refused.** The
  category-specific effect and the population effect of the same
  column carry the same information. Lane sratio
  (`dev/sratio-findings.md`). Done at 0.65.0, lane wt-csfactor.
- **`draw_prior_entry()` on an unordered threshold vector** may copy
  one draw into every threshold. Not known to be reachable, so prove
  reachability or unreachability by construction before fixing it.
  Lane sratio (`dev/sratio-findings.md`). Done at 0.65.0: unreachable,
  and now refused, lane wt-thresrefit.

### Open - medium

- **Adding a family to a multivariate formula.** In
  `bf(o ~ x) + cumulative() + bf(y ~ x) + gaussian()`, frmtmb fills
  only the responses that have no family, so `o` stays ordinal, while
  brms gives the last family to every response. frmtmb behaved this way
  before the round and the behavior is now documented. CLOSED
  2026-09-29: the user keeps frmtmb's rule, because brms's silently
  overwrites an ordinal response's family. Lane mv
  (`dev/mv-findings.md`).
- **Priors on `me()` hyperparameters.** brms's classes `meanme`, `sdme`
  and `corme` are refused by name, not implemented. Lane me
  (`dev/me-findings.md`).
- **REML with `me()` in `mu` is approximate**, and is registered as
  conditional. The same argument applies to the existing `mi()`
  predictor, which is registered as working, so one of the two
  registrations is wrong. Lane me (`dev/me-findings.md`).
  CLOSED in the round of 2026-11-13 (lane hygiene): REML x `mi()` is
  conditional, and a new REML x `mi_pred()` rule says the same, measured.
- **frmtmb.sample `log_lik()` and `loo()` for `cov = FALSE` ARMA** are
  not built. Lane arcov (`dev/arcov-findings.md`). Done at 0.65.0,
  lane wt-arcovsample.
- **brms's latent-residual AR for non-gaussian families** is not built;
  the 0.64.0 form is brms's residual-regression one. Lane arcov
  (`dev/arcov-findings.md`).
- **`gr(g, by = f, cov = A)`** is refused by name, because brms
  correlates the by-levels through `A`, which is not a by-split. Lane
  grby (`dev/grby-findings.md`).

### Upstream

- **brms `posterior_predict_hurdle_negbinomial()` does not draw the
  zero-truncated negative binomial.** Lane fams
  (`dev/fams-findings.md`). Drafted nowhere yet; see
  `dev/round-handoff.md` for the other unfiled upstream reports.

### Closed at 0.64.0 by lane wt-records, 2026-09-28

The round also listed two older record inconsistencies, both closed:

- frmtmb.eam's tests called `frmtmb.sample::` while its Suggests was
  empty of it. `frmtmb.sample` is now suggested, and
  `.github/workflows/check-frmtmb-eam.yaml` installs it from the
  checkout and lists `extensions/frmtmb.sample/**` in `paths:`, which
  `tests/testthat/test-ci-siblings.R` asserts.
- `codemeta.json` said 0.50.0 and lacked `ordinal`. Regenerated with
  `codemetar::write_codemeta()` at 0.64.0.
  CLOSED in the round of 2026-11-13 (lane hygiene): regenerated; step 3 of
  dev/release/checklist.md and tests/testthat/test-codemeta.R keep it current.

## Filed by wt-thresrefit, 2026-09-29

### Open - medium

- **A character-coded ordinal response with non-numeric labels dies in
  an internal error.** `frm(bf(y ~ x), family = cumulative())` on a
  character `y` whose values are not numeric text stops with "missing
  value where TRUE/FALSE needed", which names neither the response nor
  the requirement. Reported by the punch-round-1 reviewer as nit 3, on
  the ground that this lane's new `?influence.frmtmb_fit` and `?frm` text
  tells readers a character coding gives the same influence table as
  integers, which points them at the refusal. Re-measured rather than
  filed as reported (`dev/thresrefit-p2-charresp.R`, seed 2501, n = 60,
  four categories): with labels `"none" < "mild" < "moderate" <
  "severe"` the message above, on the lane build and on base 0.64.0
  alike, so it is pre-existing and was not fixed here; with labels
  `"1"..."4"` the fit runs; and `factor(..., levels = , ordered = TRUE)`
  over the SAME four non-numeric labels fits with `n_tau = 3` on both
  arms. So the capability is there and only the spelling fails, loudly
  but anonymously. Test: the refusal names the response and says an
  ordinal response is positive integers or an ordered factor, and the
  ordered factor over the same labels still fits.
  CLOSED in the round of 2026-11-13 (lane refits): refused in brms's words with the response's name, digit text too, as brms refuses it.
## Filed by lane wt-csfactor after punch round 1, 2026-09-29

Both found by the wt-csfactor reviewer
(`dev/reviews/2026-09-29-csfactor.md`), both pre-existing on the 0.64.0
reference build, neither this lane's.

### Open - medium

- **`fitted(mv, newdata = )` errors on ANY multivariate ordinal fit**
  with "values must be length 1, but FUN(X[[1]]) result is length 0",
  R's own `vapply()` message rather than a designed refusal. Measured
  with `cs()` and without it, same message either way, so it is not
  about `cs()`; in-sample `fitted(mv)` returns the `n x 4 x K` array
  both ways (300 x 4 x 6), and `predict(mv, newdata = )` refuses with a
  designed message. Construction:
  `frm(bf(yo ~ x + cs(fc)) + bf(yo2 ~ z + cs(fc)), sratio())` on seed 77,
  n = 300, then `fitted(mv, newdata = data.frame(x = 0, z = 0, fc =
  factor("a", levels = c("a","b","c"))))`
  (`dev/csfactor-rev-docs.R`, `dev/csfactor-rev-log/rev-docs-lane.log`).
  CLOSED in the round of 2026-11-13 (lane refits): it failed only on a one-row newdata (a dropped dimension); fitted_mv() keeps it.
- **`y ~ mo(m) + m` is not identified and is fitted in silence**, with no
  `cs()` term anywhere. A monotone function of `m`'s categories lies in
  the span of `m`'s own dummies, so the two coefficient blocks share a
  flat direction. Measured on both builds, seed 1907, n = 300, `m` an
  ordered factor with 4 levels (`dev/csfactor-p2.R`,
  `dev/csfactor-log/p2.txt`): `mo(m) + m` gives df 8 and logLik
  -328.534572784 where `m` ALONE gives df 5 and -328.534572790, so three
  extra parameters buy 6e-09 of log likelihood; the covariance matrix has
  a smallest eigenvalue of -6441 and 6 of 6 standard errors are
  non-finite, with only R's own `In sqrt(diag(V)) : NaNs produced` to show
  for it. Written with `m` as an UNORDERED factor the eigenvalue is -6724
  and the standard errors happen to stay finite, which is worse: nothing
  at all is visible. Lane wt-csfactor's `check_cs_identified()`
  deliberately does NOT refuse this, being about `mo()` rather than about
  `cs()`, and its comment points here. The fix belongs with a rank check
  over the FILLED design rather than the assembly-time one, since the
  `mo()` column is a zero placeholder at assembly.
CLOSED in the round of 2026-11-11 (lane names): by user decision, keep fitting with the SE check naming the flat parameters; brms 2.23.0 fits it with no identification check (only sampler warnings).

### Open - minor

- **`variables()` on a `frm_sample()` draws object of an ORDINAL fit
  lists the raw internal names.** It gives `tau_raw_1`, `tau_raw_2` where
  `variables(fit)` gives `b_Intercept[1]`, `b_Intercept[2]`, and
  `bcs2_1`, `bcs2_2`, `bcs3_1`, `bcs3_2` where `variables(fit)` gives
  `bcs_fcb[1]` and the rest. It does the `tau_raw` half for an ordinal
  fit with NO `cs()` term, so the defect is about ordinal draws and not
  about `cs()`: `variables(ds)` for `sratio, yo ~ x` gives
  `b_x tau_raw_1 tau_raw_2 lp__`, while `fixef(ds)` for the same fit
  gives `Intercept[1] Intercept[2] x`. A gaussian fit's draws are
  correct (`b_Intercept b_x sigma lp__`). So `fixef()` on the draws
  object goes through `draws_fixef_ordinal()` and `variables()` does
  not. `?variables` now records the exception rather than claiming the
  draw columns follow the same convention
  (`dev/csfactor-rev-docs2.R`, `dev/csfactor-log/sample.txt`). Done at
  0.66.0, lane wt-sampfix: the draws carry brms's names; the covariance
  parameters (`theta_1`) are the one gap left, filed below.
- **The covariance machinery is not bound-aware.** At a constrained
  optimum the UNCONSTRAINED Hessian can be indefinite, because the fit
  is only a minimum along the feasible directions. `sdreport()` reads
  the full Hessian, so such a fit reports `pdHess = FALSE` and NaN
  standard errors while being exactly right. Constructed
  (`dev/gradcheck-01-construct.R`, seed 101,
  `dev/gradcheck-rev-10-flip.R` for the cap sweep): gaussian
  `y ~ x` with a true slope of 2 under
  `set_prior("", class = "b", ub = 0.1)` stops with `x` on the bound;
  the full Hessian's eigenvalues are 693.40, 73.10 and -29.63, and the
  same Hessian restricted to the two parameters no bound holds is
  positive definite, which is why the convergence check can measure a
  headroom there. Whether it bites depends on how far the bound is from
  the unconstrained optimum, not on bound-awareness: over caps 0.1 to
  1.99 on that design the bound holds `x` at every cap while `pdHess`
  is FALSE at 0.1 and 0.5 and TRUE at 1 and above. Fix: restrict the
  reported covariance to the free subspace, and say in the report that
  a bound-held parameter has no standard error rather than returning
  NaN for every parameter. Test: on the `ub = 0.1` fit, the free-set
  Hessian is positive definite while `pdHess` is FALSE, and the free
  parameters get finite standard errors.
## Filed by wt-arcovsample after punch round 1, 2026-09-29

Found by the punch-round reviewer
(`dev/reviews/2026-09-29-arcovsample.md`, section 9) and by this lane
while probing `log_lik()` for brms's `cov = FALSE` ARMA. Every item was
reproduced on the LANE build and on the base build `rellib-r3`, so none
is caused by that change. Item 1 is a wrong ANSWER and item 3 fails on
every model, which is what makes them worth tests; item 2 is a bare
internal error. Not fixed: all four are outside that lane's gap.

### Open - high

- **`posterior_predict()` and `posterior_epred()` on
  `frm_sample(laplace = TRUE)` draws return NaN silently.** The draws
  hold only the outer parameters, because the Laplace route integrates
  the random effects out, and the predictive methods evaluate the model
  as if `b` were there. `dev/arcovsample-rev-11-laplace.R` (seed 1212,
  N = 30 in 6 groups of 5), re-run by the lane into
  `dev/arcovsample-log/punch1-laplace-{lane,ref}.txt`, byte-identical on
  the two builds: `y ~ x + ar(t, g) + (1 | g)` gives **4500 non-finite
  cells of 4500**, `y ~ x + (1 | g)` gives **3000 of 4500**, and the
  only signal is a repeated base warning "NAs produced". `log_lik()` on
  the same object already refuses with a designed message
  ("needs draws of the random effects ... Resample without
  laplace = TRUE", `draws_require_b()`); the two predictive methods
  should reach the same refusal. Test: assert the refusal on a laplace
  draws object for `posterior_predict()` and `posterior_epred()`, and
  assert no NaN is returned. Done at 0.66.0, lane wt-sampfix: laplace
  draws are read in their own layout, and a call that reads the
  integrated values is refused by name (`test-laplace-draws.R`).

### Open - medium

- **`frm_sample(laplace = TRUE)` on a model with NO random effect dies
  with a bare internal error.** Same script, same on both builds:
  `Error in -obj$env$random : invalid argument to unary operator`. With
  nothing to marginalize, `obj$env$random` is `NULL` and the negation
  is R's error rather than a designed one. Either accept the
  combination as a no-op (there is nothing to integrate out, so the
  Laplace route and the full route are the same model) or refuse it by
  name. Test: construct `frm_sample(bf(y ~ x), family = gaussian(),
  laplace = TRUE)` and assert whichever is chosen, not the unary-minus
  error. Done at 0.66.0, lane wt-sampfix: accepted, with a message, and
  the draws equal those of the call without `laplace`.
- **`pp_check()`'s four `loo_*` types fail on every model.**
  `pp_check.frmtmb_draws` resolves the bayesplot function and calls it
  with the response and the predictions, and nothing in it computes
  `lw` or a `psis_object`, which `bayesplot::ppc_loo_*` require and
  which `brms:::pp_check.brmsfit` builds from `log_lik()`.
  `dev/arcovsample-rev-07-ppcheck.R` (seed 31) over THREE models, a
  plain `y ~ x` gaussian fit, one with `(1 | g)` and one with
  `ar(t, g)`: **4 of 6 types tried, 3 of 3 models, 2 of 2 builds**,
  character for character identical.

  ```
  [dens_overlay]    OK ggplot2::ggplot
  [stat]            OK ggplot2::ggplot
  [loo_pit_overlay] rlang_error: One of 'lw' and 'psis_object' must be
                    specified.
  [loo_pit]         getvarError: argument "lw" is missing, with no
                    default
  [loo_intervals]   getvarError: argument "psis_object" is missing,
                    with no default
  [loo_ribbon]      getvarError: argument "psis_object" is missing,
                    with no default
  ```

  The lane measured the same thing independently
  (`dev/arcovsample-ppcheck.R`, one model, both builds). Test: one
  block per `loo_*` type asserting a plot object, which will fail until
  `pp_check()` passes the PSIS weights. Done at 0.66.0, lane
  wt-sampfix: built as brms builds them, bitwise equal to brms 2.23.0
  on brms's own draws (`test-ppcheck-loo.R`).

### Open - low

- **`nchains.frmtmb_draws()` and `draws_derived_matrix()` share the
  `NULL`-`stanfit` bug that `draws_chain_id()` had.**
  `x$stanfit@sim$chains %||% 1L` cannot guard a `NULL` `stanfit`,
  because `@` on `NULL` is an error and never reaches `%||%`.
  `draws_chain_id()` was fixed in the arcovsample round, and the
  reviewer saw the unfixed form fail behaviorally
  (`log_lik -> draws_chain_id -> %||%` on the base build,
  `dev/arcovsample-rev-log/12-nan-ref.txt`). The remaining two show up
  as `print(VarCorr(ds))` dying in
  `nchains.frmtmb_draws -> %||%` on a draws object built with
  `stanfit = NULL`, which is how a test supplies a chosen parameter
  vector without a sampler. A sweep of every `@` read behind a `%||%`
  is its own change. Test: `nchains()`, `ndraws()` and `VarCorr()` on a
  `stanfit = NULL` draws object. Done at 0.66.0, lane wt-sampfix: every
  read goes through `draws_nchains()` (`test-draws-no-stanfit.R`).

## Filed by lane splinecurve at the 0.65.0 consolidation, 2026-09-29

### Open - medium

- **An exact `gp()` read off its observed positions leaves out the
  kriging variance in three frmtmb.spline routes.** Under the default
  `allow_new_levels = FALSE`, `frm_curve(simultaneous = TRUE)`,
  `frm_curve_deriv()` and `frm_curve_feature()` build their draws or
  their delta method from `A V A'`, while the pointwise `frm_curve()`
  band adds `frm_lp_basis()`'s per-row `extra_var`. Pre-existing, and
  small where measured: `extra_var` 7.3e-07 to 8.5e-07 on `y ~ gp(x)`
  (`dev/splinecurve-findings.md`, "For the consolidating session to
  file"). Under `allow_new_levels = TRUE` the 0.9.0 refusal already
  covers it. The fix that makes every route right is a core seam that
  returns the between-row covariance block, not only its diagonal.
  Test: at grid points off the observed `x`, the simultaneous critical
  value from the full covariance against the one `frm_curve()` reports.

## Filed at the 0.66.0 release (2026-09-29)

What the six lanes of the parity round found and did not fix. Each
item names its lane and the findings section with the measurement;
`dev/round-20260929b.md` is the round's record. Items a lane chose not
to build, with the reason, stay in that lane's "decided not to do"
section and are listed here only where a user could hit them.

### Open - high

- **Laplace-draws probe: a NaN can pass.** On
  `bf(yn ~ log(c1) * x + exp(a)^k, c1 ~ 1, a ~ 1 + (1 | g), k ~ 1,
  nl = TRUE)` with `c1 = -1` and `k = 0` on draw 1 only, draw 1 is NaN
  for its own reason at both fills, so the watch takes the all-`NA`
  pattern as its reference and `posterior_epred()` returns 480 of 480
  cells non-finite where full draws give 80. Needs two exact values at
  one draw; the result is NaN, never a finite wrong number. Fix:
  compare each draw with itself at fill 0, at one more evaluation per
  draw. Lane sampfix, R2 (`dev/sampfix-rev-r2-01-watch.R`).
CLOSED in the round of 2026-11-11 (lane sampfront): per-draw fills.
- **`predict(newdata = )` with NA responses under `ar()`/`arma()` with
  `cov = FALSE`** is refused by name. brms fills a missing response with
  its predicted draws and runs the recursion over them;
  `simulate(newdata = )` does that here. Ledger row
  `brmsfit-methods:747`. Lane defects, section 6.
- **bernoulli on a two-valued response that is not 0/1** (`-1`, `-2`)
  is refused; brms codes it by level order. The coding has to be stored
  with the fit and applied on every refit and every response read from
  newdata, or a subset holding one of the two values is coded wrong in
  silence. Ledger row `standata:75`. Lane defects, section 6.

### Open - medium

- **New levels in `conditional_effects(re_formula = NULL)` follow
  brms's `sample_new_levels = "gaussian"`**, not brms's default
  `"uncertainty"`, which lends an observed level's draw and gives
  narrower bands (brms 0.60, 0.51, 0.75 against frmtmb 0.90, 0.95,
  1.05 at 40 draws). On the fit and on draws. Lanes sampfix (M7) and
  postfit2 (section 8).
  CLOSED in the round of 2026-11-13 (lane parity2): draws lend an observed level's effects by default (sample_new_levels = "uncertainty"); a fit keeps "gaussian" and refuses the lending rules by name (the fit's own "uncertainty" is filed MEDIUM in the round's section).
- **`conditional_effects()` refuses two displays brms answers:**
  crossed `(1 | g) + (1 | h) + (1 | g:h)` with `g` and `h` at observed
  levels never seen together, on `band = "boot"` and draws (the Wald
  band answers), and an `mm()` term with a `by` variable at a new
  level. Both refused by name. Lane postfit2, section 8.
- **`conditional_effects()` of a model with `mi(x, idx = )`** stops
  with "Could not match all indices" on its grid, whose `idx` and
  `index` values are reference values. Lane aterms2, section 6.
- **`conditional_effects()` and `emmeans()` on
  `y ~ x + offset(log(time))`** fail with "non-numeric argument to
  mathematical function" and "undefined columns selected". Pre-existing
  on 0.65.0. Lane aterms2, section 7.
- **An addition term given an expression**, `weights(wt * 2)` or
  `rate(time * 2)`, fails with "invalid model formula in ExtractVars";
  brms accepts it. Pre-existing for `weights()`. Lane aterms2,
  section 7.
- **`rate()` with `cens()` or `trunc()` on `poisson()`** runs brms's
  CDF at `mu * d`, but was never compared with brms. The compat row
  says "untested". Lane aterms2, section 6.
  CLOSED in the round of 2026-11-13 (lane hygiene): agrees with brms 2.23.0 to
  5.1e-13 (row 24b of test-brms-likelihood.R); both rows say works.
- **frmtmb.sample puts no default prior on a mixture's `sigma1` and
  `sigma2`**: `default_priors_for()` matches `dpar == "sigma"` only, so
  a mixture samples them flat where brms uses `student_t(3, 0, 2.6)`.
  Pre-existing. Lane formula2, section 4.
- **`thres(gr = )`, `cens()`/`trunc()` and mixtures** are refused on
  `hurdle_cumulative()`, `zero_inflated_beta_binomial()` and in a
  mixture respectively; brms fits each. `disc` on the four older
  ordinal families, and `threshold = "equidistant"` or `"sum_to_zero"`
  on any of them, are not built (ledger row `priors:14`). Lane fams2,
  "Decided not to do".
- **The covariance parameters in draws keep internal names**
  (`theta_1` where brms has `sd_g__Intercept`). `VarCorr()` and
  `hypothesis()` compute the brms quantities; `variables(ds)` and
  `variables(fit)` still differ there. Needs a per-structure map.
  Lane sampfix, "Found and not fixed" 2.
- **`plot()` of a conditional-effects object and of a hypothesis**
  refuses brms's `plot`, `rug`, `stype` and `ignore_prior`. frmtmb
  draws with base graphics where brms returns ggplot objects; whether
  to return plot objects is a decision for the user. Ledger rows
  `brmsfit-methods:154`, `:162`, `:164`, `:169`, `:391`, `:396`.
- **`parnames()` on a fit** (ledger row `brmsfit-methods:995`) moves
  the generic between the two packages' owner tables; and
  `nsamples(incl_warmup = TRUE)` (`:595`) needs stored warmup. Lane
  defects, section 6.

### Open - low

- **A harmless false alarm on laplace draws**: `(0 + x | g)` at
  `newdata` with `x = 0` is refused, because the probe's `NA` times 0
  is `NA`. Lane sampfix, M2 (`dev/sampfix-rev-01-probe.R`).
CLOSED in the round of 2026-11-11 (lane sampfront): computed.
- **REML with `laplace = TRUE`** samples an objective rebuilt without
  the REML integral over `beta`, so the draws are the ML Laplace
  posterior. Lane sampfix, item 3.
CLOSED in the round of 2026-11-11 (lane sampfront): a message.
- **`?frm_sample`'s `prior` says list names are "parameter names as in
  the draws"**; named-list priors resolve against the internal outer
  names (`tau_raw`, `beta`). Lane sampfix, item 4.
- **`update(fit, bf(y ~ x2))` with a complete `bf()` replaces the
  model**, where brms pools the old parameter formulas into it; and
  brms replaces an equation with a later formula on the same parameter
  where frmtmb refuses it. Both loud. Lane formula2, section 4.
  CLOSED in the round of 2026-11-13 (lane parity2): a later lf() or nlf() replaces the parameter with brms's message; update(fit, bf()) pooling is filed again.
- **`summary()`'s Formula line** does not print `sigma1 = sigma2`, or
  any parameter formula. Lane formula2, section 4.
CLOSED in the round of 2026-11-11 (lane names): the Formula lines print every pform, nlform and fixed dpar under the response formula, as brms's print.brmsformula().
- **A `y ~ . - w` fit refit on data without `w`** is refused ("The
  model uses `w`"), as `y ~ x1 + w - w` is. Lane formula2, 9.2.
  CLOSED in the round of 2026-11-13 (lane refits): the dot is expanded without a removed column; `y ~ x + w - w` is filed apart.
- **A refusal from frmtmb.sample's draws accessors names the internal
  function**, "draws_accessor_args() has no argument `chains`", where
  the caller typed `as.array()`. Lane defects, section 7.
CLOSED in the round of 2026-11-11 (lane sampfront): names the method.
- **`summary()`'s `Data:` line is empty** for a fit whose data came by
  value through `do.call()`; brms records a deparse cut at 50
  characters. Lane defects, section 7.
CLOSED in the round of 2026-11-11 (lane names): by user decision, data passed by value is named `<data.frame: rows x cols>` (class shown), with no deparse.
- **`xbeta()` third derivatives inside the tie blend of
  `log_pbeta_ad()`** are off by up to 0.12 relative at shapes (1e6,
  3e6), against 3e-9 for plain `log(RTMB::pbeta())`. Values and first
  derivatives are unaffected; few rows land in the band. And `xbeta()`
  at `phi` 2e4 can stop 2.4e-5 short of the reference optimum without
  a warning, on a flat ridge. Lane fams2, m1 and n5.
CLOSED in part (2026-12-29): `log_pbeta_ad()` and its blend are gone (R/ibeta.R).
  The flat ridge at `phi` 2e4 is open.
- **`posterior_average()`'s refusals** quote the variable without
  brms's quotes, and `pp_average()` and `model_weights()` are not
  exported. Lane postfit2, section 8.
CLOSED in the round of 2026-11-11 (lane sampfront): quoted; both defined.
- **A multivariate model's `logLik()` `nobs` attribute** counts rows
  that no response's `subset()` uses (80 where 72 rows carry data).
  `BIC()` reads it. Lane aterms2, re-check.
  CLOSED in the round of 2026-11-11 (lane silent): `logLik()`'s `nobs`,
  `df.residual()` and `anova()` count rows a response keeps (`nobs()`
  stays brms's); `tests/testthat/test-subset-rate.R`.

### Upstream, listed in `dev/upstream-bugs.md` for the user to file

- brms 2.23.0 `hurdle_cumulative_logit_lpmf()` tests `y == nthres + 2`
  where the top category is `nthres + 1` (lane fams2).
  CLOSED in the round of 2026-12-03 (lane ordinal): brms 2.24.0 tests nthres + 1 (#1952); row 16h and test-ordinal-mixture-brms.R check the logit.
- RTMB 2.0: `pbeta()`, `pbinom()` and `pnbinom()` have non-finite third
  derivatives at ordinary points, and `dbeta()` a `NaN` gradient past a
  shape sum of about 1e3 (lane fams2).

## Filed at the 0.67.0 release (2026-09-30)

What the three lanes of the round of 2026-09-30 (`ordinal`, `ceplot`,
`formrobust`) found and did not fix, and what the consolidation found.
Each item names its lane and the findings section with the
measurement; `dev/round-20260930.md` is the round's record. Deliberate
divergences from brms are not listed here; each lane's findings list
them, and the ledger records the ones the ported suite reaches.

### Closed by this round (were open at 0.66.0)

- `predict(newdata = )` with NA responses under `cov = FALSE` ARMA
  (formrobust, `brmsfit-methods:747`); bernoulli on two values that are
  not 0 and 1 (formrobust, `standata:75`).
- `conditional_effects()` on crossed `(1 | g) + (1 | h) + (1 | g:h)` at
  an unseen combination and on a new `mm(by = )` member (ceplot); with
  `mi(x, idx = )` it now stops with the reason, as brms stops.
- `conditional_effects()` and `emmeans()` on an `offset()` model, and
  an addition term given an expression (formrobust).
- `disc`, `threshold = "equidistant"` and `"sum_to_zero"` on the four
  older ordinal families (ordinal, `priors:14`).
- `plot()` of conditional effects and of a hypothesis takes brms's
  arguments and returns plot objects; the six ledger rows are a
  divergence, since the objects are not ggplot objects (ceplot).
- `parnames()` on a fit and `nsamples(incl_warmup = TRUE)` (ceplot).
- `update(fit, bf(y ~ x2))` pools the stored parameter formulas, as
  brms does (formrobust).

### Open - medium

- **`emmeans()` on a fit with a transformed predictor stops** with
  "undefined columns selected": `poly(z, 2)`, `log(abs(z) + 1)` and
  `scale(z)`, with or without an offset. The reference grid is built
  from the model frame, which holds the transformed columns; lane
  ceplot's raw-variable frame (`ce_base_frame()`) solved the same
  problem for `conditional_effects()`. Pre-existing on 0.66.0 and on
  both lane builds. Found at consolidation (`dev/rel067-emmoffset.R`,
  `dev/rel067-log/emmoffset.txt`).
- **`update(fit2, formula. = bf(count ~ a + b, nl = TRUE))` stops in
  the refit** from the default starting values ("NA/NaN gradient
  evaluation"), on the lane build and the release build alike. The
  update itself is brms's now. Ledger row `brmsfit-methods:955`, a
  defect; the lane had recorded it as a class-name divergence. Found at
  consolidation (`dev/rel067-update955.R`,
  `dev/rel067-log/update955.txt`).
- **Ordinal mixtures stay refused.** brms fits them with `disc1`,
  `disc2` and thresholds fixed across components (its equidistant
  mixture does not compile, brms-17). Lane ordinal, "Not done".
- **`thres(gr = )` and `cs()` on `hurdle_cumulative()`** stay refused;
  brms fits both. Lane ordinal, "Not done".
- **`posterior_linpred(incl_thres = TRUE)`** in frmtmb.sample stays
  refused; brms returns `disc * (thres - mu)` per threshold for every
  ordinal family. Lane ordinal, "Not done".
- **`conditional_effects()` refuses `trunc()` and `se()` terms whose
  variables are not pinned in `conditions`** (`ce_aterms()`); brms
  holds such a variable at its mean, and a `min(y) - 1` bound at
  `mean(y) - 1`. Pre-existing. Lane formrobust, section 9.

### Open - low

- **A fixed `disc` in `variables()`**: brms lists `disc` (a transformed
  parameter, 1) on every ordinal fit; frmtmb lists no fixed dpar for any
  family. Lane ordinal, "Not done". Closed at 0.68.0 (lane fixes).
- **Class `"Intercept"` with `coef`** does not address one ordinal
  threshold; brms lists per-threshold rows under flexible and
  sum-to-zero thresholds. Pre-existing. Lane ordinal, "Not done".
  Closed at 0.68.0 (lane fixes).
- **`confint()` names the ordinal internal parameters `tau_raw_k`**;
  under equidistant thresholds `tau_raw_2` is `log(delta)`.
  Pre-existing. Lane ordinal, "Not done". Closed at 0.68.0 (lane
  fixes).
- **The compatibility table (`R/compat.R`)** has no rows for the
  threshold structures or `disc`. frmtmb.eam's tests read that table.
  Lane ordinal, "Not done". Closed at 0.68.0 (lane fixes).
- **frmtmb.sample's default prior on the `disc` intercept under
  `link_disc = "identity"`**: brms uses `lognormal(0, 1)`, which
  `set_prior()` does not carry, and the default-prior message names the
  gap. Lane ordinal (frmtmb.sample NEWS).
- **`fitted(ndraws = )` on a fit** is refused, so ledger row
  `brmsfit-methods:314` does not hold although `fitted()` takes
  `sample_new_levels = "old_levels"` now. Lane ceplot, section 7.
- **`frm_sample()` takes no `drop_unused_levels`**; fit with
  `frm(drop_unused_levels = FALSE)` and sample the fit. Lane
  formrobust, section 9.
CLOSED in the round of 2026-11-11 (lane sampfront): taken.
- **`refit(newresp = )` of a recoded bernoulli fit** takes the 0/1
  codes that `simulate()` returns and refuses the original values by
  name. Lane formrobust, section 9.
  CLOSED in the round of 2026-11-13 (lane refits): refit() reads the fit's values first, then 0/1 codes; a vector read both ways is refused; the bootstrap passes codes.

### Upstream, listed in `dev/upstream-bugs.md` for the user to file

- brms 2.23.0: brms-15 (`cratio("cloglog")` with `disc`, NaN gradient
  on some data), brms-16 (`sum_to_zero` with the logit link does not
  compile), brms-17 (equidistant `delta` declared twice in a
  multivariate or mixture model), all lane ordinal; brms-18 (a new
  `mm(by = )` member cannot be drawn), lane ceplot; brms-19 (an
  all-`TRUE` bernoulli response coded as all failures), lane
  formrobust. Lane ordinal met brms-2 (softit) and brms-8
  (`probit_approx`) again.

## Filed at the 0.68.0 release (2026-10-06)

What the four lanes of the round of 2026-10-05 (`vigport`, `fixes`,
`gpby`, `ordmix`) found and did not fix, and what the consolidation
found. Each item names its lane and the record with the measurement;
`dev/round-20261005.md` is the round's record. Lane nanse (silent NaN
standard errors, the starts of `frm_allfit()`) was still in work at the
release and owns vigport's defects 8 and 9 and fixes' consolidation
items 1 and 3; they are listed here so that nothing is lost if that
lane's merge is delayed. Lane ordmix's own section below ("Filed by
lane ordmix after punch round 1") holds the probit underflow and the
multi-start option. Deliberate divergences are in the lanes' findings
and the ledger, and upstream defects in `dev/upstream-bugs.md`.

### Closed by this round (were open at 0.67.0)

- Class `"Intercept"` with `coef = "1"`, ... addresses one ordinal
  threshold, and `default_prior()` lists the per-threshold rows, also
  under `dpar = "mu<k>"` in an ordinal mixture (fixes, ordmix and the
  merge).
- `confint()` and `vcov(full = TRUE)` name the ordinal internal
  parameters by what they are (fixes; ordinal mixtures at the merge).
- The compatibility table has rows for `disc` and the threshold
  structures (fixes; their mixture cells at the merge).
- A fixed `disc` in `variables()` (fixes).
- `emmeans()` on a transformed predictor (fixes).
- `conditional_effects(method = "predict")`'s `estimate__` is the
  median of its draws, as brms's is (the user's decision of
  2026-10-06, at the merge; lane fixes' m8).
- `cs()` on `cumulative()` fits, as in brms (the user's decision of
  2026-10-06, at the merge).
- vigport's defect 1 (the `s()` null-space scale; fixes) and defect 6
  (the migration vignette on `hurdle_cumulative()`; at the merge).

### Open - medium

- **vigport defect 2: `stancode()`, `standata()` and `pp_mixture()` on
  a `frmtmb_fit` have no refusal.** Without brms loaded the error is
  "no applicable method"; with the brms namespace loaded they dispatch
  to brms's default and say "Data must be specified using the 'data'
  argument". Repro `dev/vigport-repros.R` R1. Lane vigport.
  CLOSED at 0.69.0 (lane surface): refusals by name on a fit; pp_mixture()
  computed at the estimates.
- **vigport defect 4: `update()` keeps a prior the new formula cannot
  use, and refuses.** brms's `update()` of `brms_overview`'s `fit2`
  recompiles and drops the stale `lkj(2)` prior without a message
  (the reviewer's `dev/vigport-rev-brms-update.R`). Repro
  `dev/vigport-repros.R` R3. Lane vigport.
  CLOSED at 0.69.0 (lane surface): update() drops it as brms does, with a
  message.
- **vigport defect 7: `brms_multilevel`'s `fit_loss2` does not
  converge reliably.** nlminb reports false convergence; eight refits
  over four optimizers and two starts span -358.52 to -359.26 (0.74),
  the best `nloptr_lbfgs` at -358.5206 with code 0, 0.025 above
  nlminb's code-1 value (`dev/vigport-pr1-conv.R`). brms samples it
  with Rhat 1.01. Whether a better optimum exists is not settled.
  Lane vigport.
- **vigport defects 8 and 9, owned by lane nanse**: `ls ~ mo(income) *
  age` has all-NaN standard errors on 72 of 200 of `brms_monotonic`'s
  data sets, 55 of them silent (`dev/vigport-pr1-mo.R`); and
  `frm_allfit()` refits a nonlinear model with `start = NULL`
  (`R/allfit.R:93`; `dev/vigport-rev2-allfit.R`).
  CLOSED at 0.68.0 (lane nanse); the mo() SE losses are gone at 0.69.0 (lane
  optima, 0 of 400 fits).
- **fixes, consolidation item 1: a linear ridge next to a coefficient
  near an undefined region gives NaN standard errors and no warning.**
  `a + b + log(c0)` with `a, b ~ 1 + x`, `c0` estimated at 5.9e-5: the
  differenced Hessian of the flat check is not finite, so the check is
  silent, and the gradient is finite, so no non-finite-gradient
  warning either (the fixes final review, item 7). Owned by lane
  nanse with the item below.
  CLOSED at 0.68.0 (lane nanse); measured closed by lane setier
  (dev/nanse-item3.R).
- **`fixef()` and `summary()` report NaN standard errors without a
  warning** when the outer Hessian is singular, as at a smoothing SD on
  its boundary; only `vcov()` warns. 3 of 140 gamSim smooth fits on
  0.67.0, 5 of 140 on lane fixes' build (`dev/fixes-sx-conv3.R`,
  `-conv5.R`). Lane fixes, punch round 1.
  Owned by lane nanse.
  CLOSED at 0.68.0 (lane nanse); measured closed by lane setier
  (dev/setier-sx.R, 0 of 140).
- **`fitted()` on an ordinal fit whose `disc` predictor has no fixed
  column stops** with "requires numeric/complex matrix/vector
  arguments" in `lp_eta_design()` at `X %*% est[[lp$par]][lp$idx]`:
  `bf(y ~ z, disc ~ 0 + gp(x, k = 6))` and `disc ~ 0 + (1 | g)` on
  `cumulative()`, in sample and on newdata. `est$betad` is `NULL` when
  no `disc` column is fixed. `disc ~ 0 + s(x)` (which keeps a fixed
  linear column), `sigma ~ 0 + gp(x)` and `sigma ~ 0 + (1 | g)` work,
  so the gap is the `betad` slot, not gp(). Pre-existing on 0.67.0 and
  on the gpby lane build. Found by the gpby review
  (`dev/reviews/2026-10-05-gpby.md`); scope in `dev/gpby-p1-disc2.R`,
  `dev/gpby-p1-disc2.txt`.
  CLOSED at 0.69.0 (lane surface).
- **`frm_sample(fit)` on an exact `y ~ gp(x)` fit does not move**:
  stepsize NaN, acceptance 0, all 300 post-warmup transitions
  divergent, every draw at one point, on rellib-r5 and on the gpby lane
  build alike (60 points, data seed 5, `chains = 1, iter = 600,
  seed = 4`). It is not a flat prior: since frmtmb.sample 0.43.0 the
  fit route carries brms's defaults, and `prior_summary()` is the same
  four rows on both routes. The formula route on the same data and
  seed samples (acceptance 0.97 lane, 0.92 base). The fit route's
  start or its first gradient is the suspect. Repro
  `dev/gpby-p1-m1b.R lane|base`, logs `dev/gpby-p1-m1b-*.txt`,
  `dev/gpby-p1-m1.txt`.
  CLOSED at 0.69.0 (lane surface): the field's log density was +Inf at an
  underflowed sd; the variance is floored.
- **`frm_sample()` repeats a warning the frame build gives**: on
  `y ~ z + cs(x)` with `cumulative()` it gives brms's experimental
  warning 6 times where `frm()` and brms's `brm()` give it once
  (`dev/rel068-cs-probe.R`, `dev/rel068-log/cs-probe.txt`). Every
  warning raised while the sampling route builds its frames is
  repeated the same way. Found at the 0.68.0 consolidation.
  CLOSED at 0.69.0 (lane surface): not a defect; the six warnings were six
  different ones, and a guard test pins the one.
- **`cs()` on a cumulative component of an ordinal mixture often stops
  in the optimizer.** On 20 seeds of a two-class mixture with no `cs()`
  effect (n = 300; the release review's `dev/relrev-csfail.R`):
  `mixture(cumulative, sratio)` with `cs(z)` gave a NaN-gradient error
  on 7, no convergence on 11, 1 clean fit and 1 warned;
  `mixture(cumulative, cumulative)` with `cs(z)` gave 4 errors, 16 not
  converged, 0 clean. Controls: `mixture(sratio, sratio)` with `cs(z)`
  0 errors (6 not converged, 3 clean, 11 warned), and
  `mixture(cumulative, sratio)` without `cs()` 0 errors (5 not
  converged, 14 clean, 1 warned). Plain `cumulative()` and the probit
  with `cs()` fit 20 of 20. The NaN gradient comes from rows crossing
  during the search; brms's warning ("may have convergence issues")
  covers it. The release review, m5.
  CLOSED at 0.69.0 (lane optima): no NaN-gradient error on 40 fits; the
  non-convergence that remains is correct.
- **`mo()` point estimates are not always the maximum.** On 52 of 200
  seeds of `brms_monotonic`'s `ls ~ mo(income) * age` the log-likelihood
  is more than 0.01 below the exact profile maximum, up to 1.95 below;
  on 20 the fit stops with code 0 on a softmax plateau that a step
  toward a simplex vertex improves by up to 0.70 (prototype
  `dev/nanse-mo-escape.R` in lane nanse's worktree), and on 38 it is at
  another local maximum after that escape. An escape, or a simplex
  parameterization with a reachable boundary, changes every saturated
  `mo()` fit and the sampler's parameterization: a lane of its own.
  Lane nanse, `dev/nanse-findings.md`, "Defect found, not fixed"; it
  corrects the vigport review's "valid optimum" (corrected on that page).
  CLOSED at 0.69.0 (lane optima): 199 of 200 seeds at the exact maximum to
  1e-6.

### Open - low (found by the review of the 0.68.0 consolidation)

- **Unseeded data in the ported brms suite** moves the recorded
  messages of `standata:310`, `:315` and `:316` at every regeneration,
  so `dev/rel068-msgdiff.R` lists them each time. Mask numbers in its
  `norm()` (for example `gsub("-?[0-9.]+(e-?[0-9]+)?", "#", s)`) or
  seed each block in `brms_port()`. The verdicts are not affected. The
  release review, m9.
  CLOSED at 0.69.0 (lane ciharden): each block is seeded.
- **`(cs(1) | g)` with brms attached after frmtmb dies with an internal
  error**, "variable lengths differ (found for '.frm_cs(1)')", on every
  family (`dev/relrev-cs1g.R`); without brms attached it gets frmtmb's
  refusal. Pre-existing, the same on rellib-r5. And
  `conditional_effects(method = "predict")` on `categorical()` says it
  "has no meaning on an ordinal family". The release review, m10.
  CLOSED at 0.69.0 (lane surface), with the categorical message.
- **A sum-to-zero component of an `order = "none"` mixture lists no
  class `"Intercept"` rows**, where brms lists 4, as for one sum-to-zero
  family (the threshold vector brms declares before centering is not a
  frmtmb parameter). The NEWS mixture bullet says so. The release
  review, m11.
  CLOSED at 0.69.0 as a documented divergence (lane surface, item 7).
- **`test-perf.R` "fit time grows with n and stays within a linear
  envelope" is a wall-clock bound** (`t_large < 100 * max(t_small,
  0.01)`), which the rules forbid. Under load it failed once in the
  release's first gated run after lane nanse's merge (1.29 s against
  1.00; 22 test processes beside two study scripts), and passed 3 of 3
  alone (`dev/release/perf1..3.log`). nanse's fit-time check adds 8 to
  24 percent to a small fit, which narrows the margin. Replace it with
  a count (objective evaluations, AD nodes) or a ratio to a control
  timed in the same process. Found at the 0.68.0 nanse merge.
  CLOSED at 0.69.0 (lane ciharden): node and byte counts replace the clock.

### Open - low

- **vigport defect 3: `plot()` of a fit suggests `x` for brms's `N`**
  ("plot() has no argument `N`. Did you mean `x`?"). Repro
  `dev/vigport-repros.R` R2. Lane vigport.
  CLOSED at 0.69.0 (lane surface).
- **vigport defect 5: `fixef()` has no `frm_multiple()` method**, and
  the pooled table names the intercept `(Intercept)` and sigma
  `sigma_(Intercept)`, where brms's `fixef()` of a `brm_multiple()`
  fit says `Intercept`. Repro `dev/vigport-repros.R` R4. Lane vigport.
  CLOSED at 0.69.0 (lane surface): Rubin's rules, brms's names.
- **ordmix: the degenerate-component check misses a component that
  stopped using an interior category** (8 misses of the review's
  sets, accepted at its re-check), and it costs 11 to 14 percent of
  the fit at n = 50000 (1.45 s of 12.9 s; 2.55 s of 17.8 s with
  `cs()`; `dev/ordmix-rev3-misc.R`). The ordmix final review, c2, c3.
- **ordmix: an `order = "mu"` mixture's `insight` parameter scale**
  stays internal, since its block list holds `tau_raw` twice; and a
  sum-to-zero component has no class `Intercept` row, which brms
  lists. `dev/ordmix-findings.md`, "Not done, and why".
CLOSED in the round of 2026-11-11 (lane names): insight reads every component's thresholds on fixef()'s scale under order = "mu"; the sum-to-zero Intercept row stays with the decision of 1832.
- **fixes: F11 seed 8** (`bf(y ~ s(x1), sigma ~ s(x2))`) stops 0.142
  below rellib-r5's optimum, converged, with finite standard errors:
  sigma's smoothing SD sits at a local optimum (theta -7.99, -0.80)
  where 0.67.0 runs it to the boundary (-28.88, -9.87). `restarts = 3`
  does not move it, and dropping the smooth units brings back the
  NaN-SE runaway elsewhere (`dev/fixes-p2-f11.R`). A known local
  optimum of the new optimizer path. `dev/fixes-findings.md`, m11.
- **gpby: brms's other `gp()` kernels** (`cov = "matern32"`,
  `"matern52"`, `"exponential"`) are refused by name. The exact form
  needs the kernel in `gp_corr()` and `gp_cross_cov()`; the
  Hilbert-space form needs brms's spectral densities.
  `dev/gpby-findings.md` section 7.
  CLOSED in the round of 2026-11-13 (lane gpfield): the four kernels, exact and approximate, agree with brms 2.23.0's own kernel and spectral-density code to 1.2e-10 in the log-likelihood (dev/gpfield-kernels.R).
- **gpby: `zgp` is not a draw name.** frmtmb samples the field and
  brms its standardized `zgp`; the map is the change of variables
  `L^-1 b`, which a column cannot be renamed into. Section 7.
CLOSED in the round of 2026-11-11 (lane names): exact gp() draws are zgp_<term>[i] (z in the farthest-first order, documented as not elementwise brms's).
- **gpby: the draws' column order** puts each sub-GP's `sdgp` beside
  its `lscale`; brms puts every `sdgp` first. Names match, order does
  not. Section 7.
CLOSED in the round of 2026-11-11 (lane names): the draws list every sdgp_ before the lscale_, by brms's class order.
- **gpby: core `predict()` holds a `gp()` curve at its mode** and draws
  neither its coefficients nor the kriging residual, so its interval
  past the positions is narrower than brms's. Section 7.
  CLOSED in the round of 2026-11-13 (lane gpfield): predict() draws a gp() term's coefficients at every re_formula, an exact field at its replicate's inner mode, and krigs a new position given the drawn field; table against brms in dev/gpfield-findings.md.
- **gpby: a nonlinear body refuses a contributing exact `gp()` at an
  unseen position** (`lp_basis_nl()`). Section 7.
- **gpby r4: `test-gp-by-draws.R`'s formula-route fixture chain is
  poorly mixed** (on the m1b construction, `iter = 600`, one chain: 215
  transitions over the maximum tree depth, R-hat 1.56,
  `dev/gpby-p1-m1b-lane.txt`). Its assertions read the kriging law at
  one fixed draw, so they are not at risk; a later test must not read
  posterior summaries off it. The gpby re-check, r4.

### Upstream, listed in `dev/upstream-bugs.md` for the user to file

- brms 2.23.0: brms-20 (an ordinal mixture's NaN gradient at a
  finite density) and brms-22 (crossing `cs()` thresholds), lane
  ordmix; brms-21 (`incl_thres` on `hurdle_cumulative()`), lane fixes;
  brms-23 (`threshold =` passed to `brm()` and dropped), lane vigport.
  Lane ordmix met brms-1 (on the `cs()` path) and brms-17 (in
  mixtures) again.

## Filed by lane ordmix after punch round 1, 2026-10-05

### Open - medium

- **The probit's log-odds form underflows past `|eta| = 38.2`**
  (`R/links.R`, `logit_eta` of `probit`): `log(pnorm(eta)) -
  log(pnorm(-eta))` is `-Inf` or `Inf` there, and the ordinal densities
  then give `NaN`. A plain cumulative probit fit at slope 20 has a
  `NaN` objective on both 0.67.0 and the lane build
  (`dev/ordmix-rev-probit-sat.R`); in an ordinal mixture a component
  can reach that region on its own, and the review's
  `mixture(cumulative("probit"), sratio("cloglog"), acat())` ended
  there with an infinite gradient (now a warning in
  `check_convergence()`). The fix, `pnorm(eta, log.p = TRUE) -
  pnorm(-eta, log.p = TRUE)`, holds to `|eta| = 60` and beyond, but it
  is not the current form bit for bit where that is finite: 483 of
  2001 grid values on `[-38, 38]` differ (at most 4.3e-12 relative),
  and 1903 of 1977 derivatives (at most 1.4e-13), through RTMB's tape
  (`dev/ordmix-p1-probit.R`, log `dev/ordmix-p1-log-probit.txt`). So
  it moves every plain probit fit, and the round's rule kept it out. A
  fix that keeps the plain fits needs a branch at `|eta| = 38` on the
  tape, or an accepted change to the probit fits.
  CLOSED at 0.69.0 (lane optima), with cloglog and softit.

### Open - low

- **A multi-start option for ordinal mixtures** (`frmtmb_control(starts
  = n)`, best of `n` jittered starts). Not built: in the review's 160
  two-component fits, 22 ended at a degenerate boundary, and in 16 of
  the 22 that point had the higher log-likelihood, so "best of n"
  picks the degenerate point more often than it escapes it. A useful
  option has to rank starts by something other than the likelihood
  (the degenerate check of `mixture_ord_degeneracy()` is a candidate)
  and report every start, which is more than a small change. Priors on
  the components (as brms has them) are the remedy the warning names.

## Filed at 0.68.1

Found by lane cifix (`dev/cifix-findings.md`) and its review
(`dev/reviews/2026-10-06-cifix.md`); none blocks the CI patch. "The
emulator" is `dev/cifix-openblas.sh`, R 4.6.1 with OpenBLAS 0.3.26.

### Open - high

- **The SE check's tier 1 accepts an inverse built on a Hessian row of
  pure noise** (review item 4). Instrumented, all 353 test files: 117
  fits in 58 files (core 102, coupling 4, learn 2, sample 6, spline 3)
  keep `solve(H)` with a row whose maximum is 2.0e-12 to 3.1e-05; 125
  of the 128 parameters are variance components at a boundary, whose
  reported SE (optimizer scale) is 884 to 750,000, median 4,960, with
  no warning. 5 of 104 change verdict with the BLAS, which is why
  `test-aliased-grouping.R:138` and `test-open-issues.R:52` now wrap
  the warning. Repro: `(1 | Subject/a)` on sleepstudy with
  `a = factor(Days %% 3)` (`dev/cifix-diagnest.R`: Hessian row
  +7.1e-12 with the reference BLAS, -7.1e-12 with OpenBLAS). Remedy the
  review recommends: apply tier 3's empty-row rule before tiers 1 and
  2, in a planned round. Budget 48 test files (most need
  `allow_warnings()`; `test-diagnostics-ux.R:99` and
  `test-car-spde.R:324` need a decision), and consider a shorter
  message for a variance component at its boundary (lme4: "boundary
  (singular) fit").
  CLOSED at 0.69.0 (lane setier): tier 3 is asked first.
- **A nonlinear ridge on a fit with random effects reports a huge SE
  with no SE warning** (review item 4). `y ~ a + b, a ~ 0 + f,
  b ~ 1 + (1 | g), nl = TRUE` (`dev/cifixrev-refits.R`, R2, seed 1,
  k = 10 levels of f, 6 of g): tier 1 accepts the finite-difference
  Hessian and a prediction of `a` has SE 822,571; only the lane-fixes
  identification warning fires. Without `(1 | g)` the exact Hessian
  gives NaN. The empty-row rule does not catch it; it needs tier 2's
  eigenvalue test on the finite-difference Hessian.
  CLOSED at 0.69.0 (lane setier).
- **Separation is not named at the default budget** (review m5).
  `set.seed(514); d <- data.frame(x = rnorm(240) * 1e-4, z =
  rnorm(240)); d$yb <- as.integer(d$z > 0); frm(yb ~ z + x, family =
  bernoulli(), data = d)`: with OpenBLAS nlminb stops at code 9 after
  1997 evaluations with "function evaluation limit reached", and the
  word separation never reaches the user; the reference BLAS stops at
  code 0 after 1939 and names it. `glm()` reports fitted probabilities
  of 0 or 1 after 25 iterations. The convergence check should name
  separation when a binomial-type mean coefficient has run past |10|
  with fitted probabilities at 0 or 1, whatever code nlminb returns.
  `test-se-check.R` now sets `eval.max = iter.max = 4000` for that
  test (`dev/cifix-diagsep.R`).
  CLOSED at 0.69.0 (lane setier): named whatever the optimizer's code.

### Open - medium

- **`ranef(condVar = TRUE)` still reads sdreport()'s own random-effect
  covariance** (review m6), which is the indefinite inverse when an SE
  is lost. On the `gr(g, by = f)` fixture (`dev/cifixrev-r1.R`, seed
  11) condsd / sqrt(diag of the repaired V_bb) runs from 0 to 99, so
  `ranef()` and `frm_linpred()` describe the same `b` with different
  covariances. Route it through `get_joint_cov()` when the repair ran.
  CLOSED at 0.69.0 (lane setier).
- **`test-cumulative-cs.R:132` and `test-ordinal-mixture.R:751` are
  fragile to rounding** (review item 5). With the emulator, on 0.68.0
  and 0.68.1 alike, the first stops with "NA/NaN gradient evaluation"
  (`mixture(cumulative, sratio)`) and the second lets "singular
  convergence (7)" escape; both pass on the Ubuntu runner. The
  `ubuntu-latest` label moves to Ubuntu 26 from 2026-10-19, and a new
  OpenBLAS there may surface them. Repro: run each file with the
  emulator, `OPENBLAS_NUM_THREADS=4` (`dev/cifix-par.sh`).
  CLOSED at 0.69.0 (lane ciharden).
- **frmtmb.sample lets two warnings escape on the Ubuntu runner**
  (review item 5; check-frmtmb.sample on d24f7b86: FAIL 0, WARN 2,
  SKIP 18, PASS 2274). `test-brms-shapes-draws.R:106`: "Method
  'posterior_samples' is deprecated", from the runner's brms, more
  than once, past the test's `expect_warning()`; use
  `allow_warnings()`. `test-compat-preflight.R:95`: "no DISPLAY
  variable so Tk is not available"; find which call loads tcltk at
  preflight.
  CLOSED at 0.69.0 (lane ciharden).

### Open - low

- **Core's gp() position key is 15 significant digits, not exact**
  (review m2). `pos_rowkey()` pastes the coordinates, so 1/3 and
  1/3 * (1 + 2^-52) share a key and are kriged as one position; the
  spline's `sp_row_key()` compares doubles exactly, so the two layers
  disagree on what one row is. Harmless numerically (the rows differ
  by 9.1e-11 at most there, the per-row rounding). Remedy: key on
  exact doubles, for example `sprintf("%a")` per coordinate
  (`dev/cifixrev-dedup.R`).
  CLOSED at 0.69.0 by decision: the key stays brms's 15-digit key, which brms
  2.23.0's new-data rule uses (lane ciharden, review B2).
- **`gp_krig_cov()` forms `outer(w, w)` whole under `gp(x, by =
  <numeric>)`** (review m9): two n x n beside the result, which undoes
  part of the blockwise memory discipline of the gpby review's m5.
  Peak memory on a 2000-row grid was not distinguishable from load
  noise (`dev/cifixrev-krigmem.R`). Remedy: scale each column block
  after it is symmetrized.
  CLOSED at 0.69.0 (lane ciharden).

## Filed at the 0.69.0 release (2026-10-07)

What the four lanes of the round of 2026-10-06 (`ciharden`, `surface`,
`setier`, `optima`) found and did not fix, and what their reviews and
the consolidation listed. Each item names its lane and the record with
the measurement: `dev/<lane>-findings.md` and
`dev/reviews/2026-10-07-<lane>.md`. `dev/round-20261007.md` is the
round's record. This section replaces the four sections the lanes
added ("Filed by lane ciharden", "Filed by lane surface", "Filed by
lane setier", "Filed by lane optima after punch round 1"), item for
item. Each item this round closed is marked in place above with
"CLOSED at 0.69.0".

### Closed by this round (were open at 0.68.1)

- The SE check's tier 1 accepted an inverse built on a Hessian row of
  noise; a nonlinear ridge with random effects kept a huge SE;
  separation was not named at the default budget; `ranef(condVar =
  TRUE)` read sdreport()'s indefinite covariance (setier).
- `test-cumulative-cs.R:132` and `test-ordinal-mixture.R:751` fragile
  to rounding; frmtmb.sample's two escaped warnings on Ubuntu;
  `gp_krig_cov()`'s `outer(w, w)`; the ported suite's unseeded data;
  `test-perf.R`'s wall-clock bound (ciharden). The `gp()` position key
  stays brms's 15-digit key, the user's decision of this round, since
  brms 2.23.0 groups new-data rows the same way (ciharden review, B2).
- vigport defects 2, 3, 4 and 5 (`stancode()`, `standata()` and
  `pp_mixture()` on a fit; `plot()` and `N`; `update()` and a stale
  prior; `fixef()` of `frm_multiple()`); `fitted()` with no fixed
  `disc` column; `frm_sample(fit)` on an exact `gp()`; `(cs(1) | g)`
  with brms attached and the categorical message (surface). The
  repeated frame-build warning of `frm_sample()` was a misreading: the
  six warnings were six different ones, and the frame-build warning is
  given once (surface, item 5, with a guard test). The sum-to-zero
  component's missing `Intercept` rows are a documented divergence:
  brms's rows name a vector its Stan program declares before
  centering (surface, item 7).
- `mo()` point estimates below the maximum; `cs()` on a cumulative
  component of an ordinal mixture stopping on a NaN gradient; the
  probit log-odds underflow past `|eta| = 38.2` (and the same in
  cloglog and softit) (optima). frmtmb.sample's `mo()` draws are named
  `simo_<term>1[k]` as brms names them, which closes surface's filing
  of the `zeta1_1` names in the same round.
- vigport defects 8 and 9, fixes' consolidation item 1 and the NaN
  `fixef()` standard errors were closed at 0.68.0 by lane nanse;
  setier measured them closed on rellib-r6 (`dev/setier-sx.R`, 140
  fits, 0 non-finite; `dev/nanse-item3.R`).

### Open - high

- **A gaussian random-intercept fit stops short of the maximum near
  sd = 0, at code 0.** `y ~ x + (1 | g)` (20 groups of 5, sigma 1) with
  the response multiplied by 1e-3, 1 and 1e3, 40 seeds each: the fit
  ends more than 1e-4 below lme4's log-likelihood on 4, 0 and 20 of
  the 40, by up to 0.825, 23 of the 24 at optimizer code 0 (seed 36 at
  1e-3: "false convergence (8)"). The sd sits near zero (2.5e-22 times
  sigma on seed 19 at 1e-3, where lme4 puts it at 0.31), so the
  log-likelihood is flat toward zero, and `escape_stationary()` does
  not reach it. rellib-r6 gives the same fits, and so does lane
  optima's build. Since lane setier the SE warning says "the fit
  stopped short of the maximum" (or the convergence warning stays);
  the answer itself is still wrong. Under `quadrature = TRUE` the
  short fits keep the "flat" SE warning or nothing, as on 0.68.1.
  Repro: `dev/setier-rev2-scale2.R <lib>`, `dev/setier-rev2-trap.R
  <lib>`, `dev/setier-rev2-short.R <lib>`, `dev/setier-rev3-trapq.R`
  (setier review, RB2 and RQ1). Remedy to try: start a group sd scaled
  to the response, or an escape that tries the sd at a fraction of the
  residual sd as `se_sd_gain_up()` does. Lane setier.
  CLOSED at 0.70.0 (lane optrap): the identity-link mu of ten location-scale
  families has a unit, the residual MAD; 0 of 40 short at 1e-3, 1 and 1e3.
- **A prediction along a lost direction is flagged when it is
  estimable** (the consolidation review, B1 and m4). On the ported
  fixture 1 (`data-helpers:7`), where the fit converges under OpenBLAS
  LAPACK, `fitted(fit1, newdata)` warns that all 5 predictions move
  along a direction the fit does not determine. They do not: the
  `s(Age)` fixed column is exactly `-0.046394458 + 0.190041455 * Age`
  (residual 1.3e-16), so the alias is (Intercept, Age, `s(Age).fx1`),
  `max |X d|` along it is 1.1e-16, and every prediction is constant
  along it. The lost basis the prediction test reads
  (`get_joint_cov()$null`) is restricted to the named parameters (lane
  nanse's m1 follow-up): it keeps Age 0.293 and `s(Age).fx1` -1.545
  and zeroes the intercept's share (0.0455 of unit norm) because the
  intercept keeps its SE. That truncated direction is not flat
  (objective +1.0e-6, +9.9e-5, +9.8e-3 at steps 1e-3, 1e-2, 1e-1), so
  `jc_nonest()`'s cosine against `se_pred_tol = 1e-6` flags every row.
  Estimability must be judged against the full null direction, before
  the loadings of kept parameters are zeroed, or `se_pred_tol` scaled
  to the basis's own precision. The SE losses themselves (Age and
  `s(Age).fx1` flat, the correlation at its boundary) are right.
  Repro: `dev/relrev069-dh7diag.R` under
  `dev/ciharden-openblas.sh 0.3.26 lapack`; `dev/rel069-dh7.R`. The
  test must not be loosened to allow the warning. Consolidation.
  CLOSED at 0.70.0 (lane seflags): the design alias is taken from the design
  (se_design_null()); the prediction test reads the unit-diagonal metric.
  data-helpers:7 holds under OpenBLAS LAPACK.
- **A restart that raises discards a finite first run** (the
  consolidation review, item 3a and m2). In `optimize_obj()`, when the
  restart from a first run's optimum raises "NA/NaN gradient
  evaluation", `optimizer_from_best()` restarts from `last.par.best`,
  where the objective can be NaN, and the error propagates although
  the first run's result was finite (fuzz seed 20379118: first run at
  "false convergence (8)", objective -49.18, finite gradient). The
  minimal fix the review measured keeps the run before a restart that
  raises:

      opt2 <- tryCatch(run(opt$par), error = function(e) NULL)
      if (is.null(opt2)) { obj$fn(opt$par); break }

  (`obj$fn()` settles the objective's state at the kept point, as
  `obj_settle()` does). Over 300 seeds per cell of the spec's family
  (`dev/relrev069-fuzzsweep.R`) it removes 9 to 12 errors and adds
  none; on seed 20379118 under OpenBLAS 0.3.26 it returns code 1,
  objective -54.0241049, as 0.68.1 returns a fit. 0.69.0's error rate
  is not worse than 0.68.1's overall (spec family: 37, 42, 42 of 300
  against 31, 52, 52 under the reference BLAS, 0.3.26 and 0.3.32). It
  needs a test seen to fail and a run with OpenBLAS LAPACK.
  Consolidation.
  CLOSED at 0.70.0 (lane optrap): a restart that raises keeps the run before
  it; fuzz seed 20379118 fits under OpenBLAS LAPACK.
- **A boundary message on an sd the likelihood does not read** (the
  consolidation review, item 6 and m3). On `test-diagnostics-ux.R` fit
  58 ("a theta in the flat set ...") the message says
  "sd_id__pk_Intercept is at zero" while `diagnose()` gives that sd as
  0.2199, and the objective is exactly unchanged moving its log by
  -10, -3, -log 7, +log 7 and +1: the sd is not at an edge, it does
  not enter the likelihood. 0.68.1 listed it as flat with the other
  three in one SE warning (`dev/relrev069-flatsd.R` on both builds).
  `se_at_edge()` and `se_boundary_names()` should require the sd to be
  near zero on the scale `se_sd_gain_up()` uses (below its smallest
  probe, 0.01 of the residual sd, or of 1 on the link scale) before a
  boundary verdict, and report it as "flat" otherwise. Lane setier.
  CLOSED at 0.70.0 (lane seflags): a boundary verdict needs the likelihood to
  change when the sd moves up, as far as +10 on the log scale.

### Open - medium

- **One fit in `test-id-kron.R` ends at one of two optima from run to
  run.** The merged-dpar fit ("merging across dpars of one response
  takes the same path") stops at code 7 with the log-likelihood flat in
  the sd-sigma correlation. Ten runs of the file at once: 8 of 10 end
  at objective 128.07435688 (largest gradient 1.6e-4), 2 of 10 at
  128.074356883 (gradient 5.6e-4); on rellib-r6, 6 and 2 of 8. Run
  alone it is always the first. Since lane setier the first is a
  boundary stop (the boundary message) and the second keeps the code 7
  warning, so the file's condition count changes between runs; the
  tests pass either way. Likely `dev/rtmb-pitfalls.md` item 21 (P and
  E cores). Repro: `dev/setier-idk-test.R`, ten at once;
  `dev/setier-idk.R <lib>`. Lane setier.
  CLOSED for the test at 0.70.0 (lane optrap): the test no longer depends on
  which point it reaches; the two points by core type remain.
- **cox()'s baseline simplex (`sbhaz_raw`) is a softmax and meets the
  plateau `mo()` met**: weights of 1.1e-8, 8.3e-9 and 5.9e-8 on seeds
  2, 5 and 6 of `dev/optima-rev-cox1.R`. The argument of
  `mo_simplex()` applies, but the change is not local: the baseline is
  read by `cox_baseline()`, the predictions and the sampler, which
  would need the softmax-and-Dirichlet treatment frmtmb.sample now
  gives a `mo()` simplex (brms puts `dirichlet(1)` on `sbhaz`). Lane
  optima, review m9.
  CLOSED at 0.70.0 (lane moparity): the baseline is in the mo() chart,
  searched at its faces (cox_face_leave()); frmtmb.sample samples it in
  softmax coordinates under dirichlet(1).
- **`escape_stationary()`'s sibling paths**: the objective's state is
  settled after an escape and after `mo_search()` (`obj_settle()`);
  any other post-fit refit that keeps a run other than the last must
  call it too. Lane optima.
  CLOSED at 0.70.0 (lane optrap): every run the optimizer discards leaves the
  objective at the kept optimum (obj_settle()).
- **A dense block with several scales still has a `+Inf` or `NaN` log
  density where a log sd underflows.** Lane surface floored the
  variance of the six one-scale dense structures (`sd2_floored()`), but
  at log sd -1137.64 with a nonzero field `us` with two or more
  coefficients and `cs` give `+Inf`, and `ar1` gives `NaN`, on 0.68.1
  and 0.69.0 alike (`us` with one coefficient and `diag` give `-Inf`;
  `dev/surface-rev-otherblocks.R`). On `frm_sample(fit)` every prior
  is flat on the fit route and frmtmb.sample keeps these blocks
  centered (`ncp_plan()`), so a long first leapfrog step could stick a
  chain there as it stuck the exact `gp()` chain. Latent: 16 sampler
  seeds of `(1 + x | g)` never went below theta -15.3
  (`dev/surface-rev-ussweep.R`). The remedy is the same floor per
  scale, or a log-scale density. Lane surface, review m4.
  CLOSED at 0.70.0 (lane moparity): sd_floored() on us, us_t, cs, toep, ar1,
  hetar1 and gr(cov =, prec =).
- **A degree-7 raw polynomial with `(1 | g)` keeps standard errors far
  from lmer()'s.** Seed 7 (`dev/setier-rev-deg7.R`) loses x3 to x5 and
  keeps five SEs up to 0.946 relative from lmer()'s (before lane
  setier it lost x2 to x6 and kept `(Intercept)` at 37.7 against
  lmer()'s 2774). The tier-3 threshold `tau = 10 * ||E|| / gap`
  explodes when the eigenvalue gap is 1.4e-11, so only dominant
  loadings are named. Pre-existing. Setier review, m7 and the final
  check.
  CLOSED at 0.70.0 (lane seflags): all eight SEs within 0.5 percent of the QR
  reference (second differences of the objective).
- **Curved ridges with an eigenvalue above 1e-9 keep silent finite
  standard errors**, on 0.68.1 and 0.69.0 alike: `a + exp(b)` on 9 of
  20 fits, the same ridge with `(1 | g)` on 20 of 20, c0k on 16 of 18
  code-0 fits, `a * b` on 3 of 20. The objective along the exact ridge
  moves by at most 1e-8 (`dev/setier-rev-aexpb.R`,
  `dev/setier-rev-c0k-sweep.R`). The curvature probe never sees them,
  because their eigenvalues are above the threshold that sends a
  direction to it. Pre-existing. Setier review, m8.
  CLOSED at 0.70.0 (lane seflags): the curvature is measured again on the
  ridge's floor.

### Open - low

- **Two results of the merged tree depend on OpenBLAS's LAPACK**,
  found at the 0.69.0 consolidation and corrected by its review
  (`dev/reviews/2026-10-07-release.md`, B1). Both fail under OpenBLAS
  0.3.26 and 0.3.32 when OpenBLAS also provides LAPACK (the
  ubuntu-24.04 and 26.04 runners' configuration) and pass with either
  version as BLAS only; neither file runs on CI. (1) `test-fuzz.R`:
  the spec of seed 20379118 (`Gamma(link = "log")`, `REML = TRUE`,
  `weights`, `ar1(tt + 0 | g)`, `mo(xo) * z`, `shape ~ 1 + z`) stops
  with "NA/NaN gradient evaluation" after the restart from the best
  point; with the reference BLAS it ends at code 1 (objective
  -4074.54), with 0.3.26 as BLAS only at code 1 (-354.88), and
  rellib-r6 at code 1 in each configuration measured; lane optima's build
  errors the same way. The trigger is optima's chart on a REML
  likelihood without a bound; the mechanism is 0.68.1's restart (the
  Open - high item above). It is not a rate regression: over 300 seeds
  of the generator per cell (`dev/relrev069-fuzzsweep.R`), the spec's
  family errors on 37, 42 and 42 under 0.69.0 (reference, 0.3.26,
  0.3.32) against 31, 52 and 52 under 0.68.1, and with `mo(xo)` alone
  on 35, 35 and 35 against 58, 48 and 48 (`dev/rel069-fuzz1.R`,
  `dev/rel069-log/fuzz1/`). (2) The ported row `data-helpers:7`
  (`expect_silent(fitted(fit1, newdata))` on fixture 1): with OpenBLAS
  LAPACK the merged build's fixture converges (code 0; base, setier
  and surface stop at code 1, optima alone at code 0 without the
  warning), and the prediction warns that it moves along a lost
  direction. That is a false alarm: the alias is (Intercept, Age,
  `s(Age).fx1`), the five predictions are estimable, and the lost
  basis the prediction test reads drops the intercept's share because
  the intercept keeps its SE (the Open - high item above;
  `dev/rel069-dh7.R`, `dev/rel069-log/dh7/`). Fix to try: test a
  prediction against the lost directions before the loadings of kept
  parameters are zeroed, or scale `se_pred_tol` to the basis's own
  precision.
  CLOSED at 0.70.0: the fuzz spec (lane optrap, the restart) and
  data-helpers:7 (lane seflags, the alias); see dev/round-20261013.md for the
  release build under OpenBLAS 0.3.26 and 0.3.32 with LAPACK.
- **A mixture precision with an infinite MLE fits with no warning.**
  `test-bcm-latent-mixtures.R`'s Malingering_2 fit,
  `mixture(beta_binomial, beta_binomial)` on `bcm_malingering_data()`:
  component 2's phi runs to the binomial limit, and nlminb stops where
  the flat ridge lets it, phi2 7.19e8 with the reference BLAS and
  2.13e9 with OpenBLAS 0.3.32. With the reference BLAS the fit gives
  no warning at all; with OpenBLAS only "Optimizer did not report
  convergence: false convergence (8)" (`dev/ciharden-rev-bcmmal.R`).
  The flat-direction warning does not fire on a parameter that runs to
  infinity. Lane setier's boundary rule covers random-effect blocks,
  not a family's precision. Lane ciharden, review m5.
- **`update(prior =)` replaces the stored prior; brms merges** the new
  rows with the stored user rows (a new row wins its slot) and drops
  what matches nothing. A stored `normal(0, 0.05)` on `b_x` is
  discarded by `update(fit, prior = <a sigma prior>)` (b_x 0.236 to
  0.766; merged 0.236). frmtmb could merge and still check the new
  rows strictly. Lane surface, review m1.
  CLOSED at 0.70.0 (lane moparity): merged by slot as brms; an empty table
  row resets its slot.
- **`mo()` seed 194** of `dev/optima-mo-study.R` stays 0.0489 below
  the exact maximum, at the other sign's cone, which 0.68.1 found: the
  search's vertex start (chosen from the gradient at `b = 0` with the
  other parameters held) did not lead into that cone's optimum there.
  A start at each vertex would reach it at D times the cost. Lane
  optima, review m8.
  CLOSED at 0.70.0 (lane optrap): the search tries the next vertex while the
  coefficient ends on its bound; 400 of 400 at the maximum.
- **A `simo` prior row is refused by `frm()` and `frm_sample()`**:
  brms accepts `prior(dirichlet(c(2, 1, 1)), class = simo, coef =
  moincome1)`. `set_prior()` has no Dirichlet density; the sampler's
  `mo_simplex_nlp()` is where a concentration vector would go. Lane
  optima.
  CLOSED at 0.70.0 (lane moparity): prior_dirichlet(), classes simo and
  sbhaz, in frm() (MAP) and frm_sample().
- **`as_tmbstan(fit)` on every `mo()` fit**, ML or MAP, samples the
  fit's own tape, whose simplex coordinates have no density: on a
  weakly identified simplex the draws collapse to the barycenter (sd
  1e-17, coordinates to 7e17). By contract the route adds nothing; it
  says so in a message and `?as_tmbstan` names `frm_sample()`. Lane
  optima.
  CLOSED at 0.70.0 (lane moparity): contract kept; the message names only the
  simplexes with no density on the tape.
- **`mo(x) * f` with a factor and `mo()` in group-level terms**, both
  of which brms fits, are refused (pre-existing). Lane optima, review
  m11.
  CLOSED at 0.70.0 (lane moparity), in brms 2.22.0's parameterization (brms
  2.23.0 is broken here, brms#1828).
- **The SE check misses an exactly flat simplex direction that is not
  along a coordinate**: with four categories and the third unobserved
  (`dev/optima-segap.R`), the flat direction warned on 6 of 9 fits and
  was silent on 3 on lane optima's build. Lane setier's tier-3-first
  rule may cover it; rerun the script on 0.69.0 before starting. Lane
  optima.
  NOT CLOSED at 0.70.0: much reduced, a residue remains (the consolidation
  review, m1; dev/relrev070-segap.R, 40 seeds by 4 designs): fits silent with
  every zeta SE finite, 64 of 160 on 0.69.1, 8 of 160 on the release under
  either BLAS (lane seflags). See "Filed at the 0.70.0 release", Open - low.
- **The `cs()` ordinal-mixture wall has no message naming its cause**:
  most `mixture(cumulative(), sratio())` fits with `cs(z)` stop with
  "false convergence (8)" where a row's category closes in one
  component; the convergence warning is right but does not say why.
  Lane optima.
- **vigport defect 7 and fixes F11 seed 8, measured again**: `fit_loss2`
  stops 0.0319 below the best of 40 jittered starts (-358.5132) and
  says so ("false convergence"); `restarts` does not move it
  (`dev/optima-loss2.R`). F11 seed 8 stays 0.1418 below the optimum a
  start at the boundary finds; a one-evaluation screen does not see it
  (`dev/optima-f11.R`, `dev/optima-f11-screen.R`). Both stay open
  above. Lane optima, item 4.
- **A multi-start for ordinal mixtures, measured again and not built**:
  best of 10 jittered starts beats the default on 20 of 40 fits, but
  on 12 of those 20 the better point is degenerate
  (`dev/optima-ordmix-starts.R`). Lane optima, item 4c.
  CLOSED in the round of 2026-11-11 (lane ordstart): 10 jittered starts by default (no random effects), converged runs only, ranked so that a step function never wins; 12 of 40 fits move and the degenerate warning goes from 12 fits to 5, but 2 of the 7 new points are flat points the check does not see (dev/ordstart-findings.md).
- **`parnames.frmtmb_fit()` and `parnames.frmtmb_draws()` decide
  whether to warn from which generic the `parnames` binding resolves
  to**, not which generic dispatched; a call through a generic the
  binding does not name can still warn twice or not at all. Not
  measured to happen; `posterior_samples()` asks the dispatching frame
  instead, and the two could share that test. Lane ciharden.
  CLOSED at 0.70.0 (lane moparity): decided from the dispatching frame; 26 of
  26 load orders and routes warn once.
- **`logitnormal_sd()` at extreme inputs** (`pp_mixture()`'s
  `Est.Error`): at p = 1e-30 with logit SD 10 the single `integrate()`
  misses the logistic's transition, 2.21e-6 against 1.41e-6 (relative
  0.57; absolute size negligible); at logit SD 0 the result is
  rounding noise (3e-16), not 0. Surface review, n2 and n3.
- **frmtmb.sample's exact `gp()` sampling mixes poorly from either
  route** (R-hat 1.56 to 1.89 at 600 iterations, 197 to 215
  transitions over the tree depth): the field is sampled centered, a
  funnel, where brms samples the standardized `zgp`. Confirms gpby r4
  (above). Lane surface.
  CLOSED at 0.70.0 (lane moparity): the field is sampled non-centered when
  its sd and length scales have priors.

### Upstream, listed in `dev/upstream-bugs.md` for the user to file

- RTMB-3: RTMB's `pnorm(log.p = TRUE)` derivative is 1.2 percent off at
  9.4e6 and NaN near 4.46e9 (`dev/optima-pnorm-scan.R`); frmtmb's
  probit continues as the tail's leading term past `|eta| = 1000`.
  Lane optima.

## Filed at the 0.70.0 release (2026-10-13)

What the three lanes of the round opened 2026-10-07 (`moparity`,
`optrap`, `seflags`) found and did not fix, and what their reviews and
the consolidation listed. Each item names its lane and the record with
the measurement: `dev/<lane>-findings.md` and
`dev/reviews/2026-10-08-<lane>.md`. `dev/round-20261013.md` is the
round's record. Lanes moparity and seflags added their own sections;
they follow this one as the lanes wrote them, one heading level down.
Lane optrap added none; its filings are below. Each item this round
closed is marked in place above with "CLOSED at 0.70.0".

### Closed by this round (were open at 0.69.1)

- The gaussian random-intercept fit short of the maximum at units
  1e3; the restart that raised and discarded a finite first run (fuzz
  seed 20379118 under OpenBLAS LAPACK); the objective's state after a
  discarded run (`obj_settle()` on every path); `mo()` seed 194; the
  test of `test-id-kron.R`, which no longer depends on which of its two
  points a core type reaches (optrap).
- The estimable predictions flagged on fixture 1 (`data-helpers:7`)
  under OpenBLAS LAPACK; the boundary message on an sd the likelihood
  does not read; curved ridges above 1e-9; the degree-7 raw polynomial
  with `(1 | g)` (seflags). The flat simplex direction off the
  coordinates is much reduced but not closed (Open - low, below).
- `mo(x) * f` and `(mo(x) | g)`; `simo` and `sbhaz` Dirichlet priors;
  `update(prior =)` merging as brms; the `cox()` baseline's plateau;
  the dense blocks' `+Inf` and `NaN` log density at an underflowed log
  sd; `parnames()` deciding from the binding; the exact `gp()` field
  sampled centered; `as_tmbstan()`'s message on `mo()` fits
  (moparity).

### Open - high

- **The wide high-R^2 design, seed 1, stops 9107.66 below lmer at
  code 0 with no warning**, on 0.69.0 and on 0.70.0 alike
  (`dev/optrap-p2-wide1.R`, `p2/wide1-r7.txt`; n 101000, 50 columns).
  3 iterations, 9 evaluations; the group sd ends at 6.5e-16 against
  lmer's 0.486 and sigma at 1.11 against 0.999. The start is the
  cause: sigma at `log(sd(y))` = 9.21 and every slope at 0, so the
  first steps put the group sd at the boundary, where the log-scale
  gradient vanishes. The response units do not catch it (the residual
  spread is 1, no unit), and `newton_polish()` does not run (the
  design is not near collinear, so its random-effect steps do not
  apply). Measured candidate (`dev/optrap-p2-wide1-starts.R`): sigma
  started at the residual MAD and the mu coefficients at least squares
  reach lmer at code 0 (-1.3e-8, 9 iterations). That changes the
  starting values of every location-scale fit whose response is far
  from its residual spread, across ten families' sigma conventions, so
  it needs its own fit diff over the suites: its own round. Lane
  optrap, punch round 2; its review's consolidation item 2.
  CLOSED at 0.71.0 (lane optstart): mu starts at least squares and sigma at
  the spread it leaves; seeds 1 to 3 end within 4e-8 of lmer (seed 1 at code
  1 with a warning, the convergence-warning policy's).
- **Accurate SEs on ill-conditioned designs** is its own lane: see
  lane seflags' section below ("Open - high priority"). 0.70.0 keeps
  0.69.0's NaN for the coefficients an ill-conditioned direction
  carries, with a message that names the design, after the punch
  round 2b attempt gave wrong finite SEs through emmeans,
  marginaleffects, `vcov()` read whole and the ordinal category route
  (review B6 and B7).
  CLOSED at 0.71.0 (lane illse): the covariance is computed in the design's
  coordinates and held as a factor, and every route frmtmb controls reads the
  factor; degree 8 with and without (1 | g) within 1.5e-5 of a 256-bit
  reference on the correlation scale (dev/illse-findings.md, sections 3 and
  10).

### Found at the consolidation (the merged build), fixed before the release

Two lanes can each be right and their union wrong. The reruns of the
three reviews on the first merged build found these three
(`dev/round-20261013.md`, "The reruns the reviewers asked for" and
"Found at the consolidation, fixed"); lane optrap fixed them in its
consolidation fixes (`dev/optrap-findings.md`, "Consolidation fixes",
install 32), and the release tree took the fixes by a rerun of
`dev/rel070-merge.sh`.

- **`newton_polish()` accepted a step whose actual gain was a tiny
  fraction of the predicted one.** CLOSED at 0.70.0 (lane optrap,
  consolidation fixes). On the false-alarm battery's
  `negbin_large_shape` (negative binomial data near the Poisson limit,
  where the shape's MLE is infinite), seed 2 under the reference BLAS:
  the Hessian's eigenvalues were 700.7, 310.6 and 9.9e-7, the actual
  gain 2.965e-8 of a prediction above 1e-6, and the step took the log
  shape from 19.98 to 66.76, where the gradient is 565; every SE was
  NaN, `b_Intercept` and `b_x` included, behind a large-gradient
  warning (`dev/rel070-seflags-attrib.R`). Over 200 seeds
  (`dev/rel070-polishgate.R negbin`): 0.69.1 warned on 66 and lost no
  coefficient SE; the first merged build polished 11, warned on 74 and
  lost both coefficient SEs on 3. The fix: a step is kept only if it
  gains at least 0.1 of its prediction (the consolidation's candidate
  0.25 refused a needed first step of a degree-7 raw polynomial, seed
  17, whose actual gain is 0.203 of the prediction), and steps that
  end where the Hessian has no Cholesky factor are undone.
- **Raw polynomials with `(1 | g)` stopped short of the maximum in
  silence.** CLOSED at 0.70.0 (lane optrap, consolidation fixes). On
  the first merged build, against an exact profile maximum
  (`dev/rel070-optrap-diag-repoly.R`, 20 seeds per degree): degree 6,
  13 of 20 short (to 1.1), all silent (0.69.1: 5, to 0.0229, 4
  silent); degree 7, 20 of 20 short (to 3.1), all silent, where 0.69.1
  warned through the SE check's false "flat" verdict, which lane
  seflags removed. The cause is lane optrap's coefficient units (the
  lane's ablations: without them these fits are 0.69.1's). The fix:
  Newton steps on fits with random effects too, on a Hessian by
  central differences of the exact gradient (`stats::optimHess()` in
  natural units), when the fixed design is near collinear
  (`predictor_design_kappa(frame) > 1e5`: 3e5 at degree 5, 4e6 at
  degree 6, 3.4 for sleepstudy), so other fits pay one QR of their
  design and are otherwise unchanged.
- **The polish could end where the convergence check rejects the
  gradient, so the SE check did not run** (medium). CLOSED at 0.70.0
  (lane optrap, consolidation fixes): on seflags' B5 design without
  random effects (degree 8, seeds 4 and 5) every SE was NaN, z, wb and
  sigma included; the steps ended where the Hessian does not factor
  and are now undone, so the fit is lane seflags' again.
- Not a defect, recorded: ported fixture 1 under OpenBLAS LAPACK stops
  at code 1 (lane optrap's unit 4 on the mu of `count`), so seflags'
  B1 premise there no longer arises; with `predictor_units()` off it is
  code 0 with seflags' lost set (`dev/rel070-seflags-fx1.R`). The B1
  constructions that hold under both BLAS (`b1ref`) keep their test.

### Open - medium

- **A group sd 1000 times the residual sd gives "false convergence"
  at lmer's maximum** on 2 of 20 fits (seeds 6 and 14, unit 1020;
  `re1000-lane.txt` of the review), where 0.69.0 gives 0. The MAD of
  the residuals holds the group variance (unit 1024), so the group sd
  starts right, but sigma starts at the family's own `sd(y)`, 1000
  times its value. The warning is right about the optimizer and wrong
  about the fit. The sigma start of the item above would remove it.
  Lane optrap, review r2.
  CLOSED at 0.71.0 (lane optstart): a restart that neither gains nor moves
  keeps the converged run's code (restart_result()); 20 of 20 at code 0.
- **The convergence-warning policy**: the SE check does not run on a
  fit with a convergence warning, so on a ridge the reported
  uncertainty flips with rounding (lane ci691; lane seflags' section
  below, "Pre-existing"). It covered seflags' B5 seeds 4 and 5
  without random effects on the review's merge build (fixed above, by
  undoing the polish). A policy decision for the user before a lane.
  CLOSED at 0.71.0 (lane illse, item c): a stop nlminb did not call converged
  is judged as a converged fit when a Newton step from it gains at most
  grad_tol (conv_headroom()); otherwise its standard errors are kept with the
  reason stated. The xbeta fit of lane ci691 is judged on code 0 and code 1
  alike.
- **The ported row `brmsfit-methods:326` fails again**: fixture 1
  (student, `mo()`, `s()`, `arma`, `sigma ~ Trt`) stops at "false
  convergence (8)" with an sd at -723 to -1253 on the log scale, on an
  objective that is unbounded within reach (from one of 41 jittered
  starts lane optrap ran it to -1308.3, `dev/optrap-rev-fix1.R`). At
  the stop the sigma coefficients' `sdreport()` variances are
  negative, so `fitted(fit1, dpar = "sigma")` has NaN errors. 0.69.0's
  pass was luck of the stop point: with 40 jittered starts (sd 0.3) the
  row holds from 34 of 41 on rellib-r7 and fails from the other 7, and
  lane optrap's unit (8 on this fixture) changes which stop the default
  start reaches (`dev/optrap-fix1.R`; optrap review, item 6 and
  consolidation item 1). The ledger records it as cannot transfer
  again (fixture). The remedy is the fixture's degeneracy, not the
  test.

### Open - low

- **A residue of the exactly flat simplex direction off the
  coordinates** (the consolidation review, m1; reopens the 0.69.0 item
  above). Over 40 seeds of four designs (`dev/relrev070-segap.R`, the
  review's `segap/` logs), the fits that are silent with every zeta SE
  finite: 64 of 160 on 0.69.1, 7 with lane seflags alone, 71 with lane
  optrap alone, 8 on the release under either BLAS (`ls ~ mo(inc)` 2,
  `ls ~ mo(inc) + age` 2, `ls ~ mo(inc) * age` 0, `y ~ mo(x2)` with n
  300 4). The release names the direction on 148 (reference) and 149
  (OpenBLAS) of 160; the others warn otherwise. A silent fit reports,
  for example, zeta SEs 547.9 and 949.0 (seed 10 of `y ~ mo(x2)`) on a
  direction the likelihood does not read. Pre-existing and much
  reduced; every fit is at its maximum. Lane seflags' ground.
  CLOSED at 0.71.0 (lane illse, item b): se_mo_null() adds the split of an
  empty interior mo() category to the exact flat directions; 0 of 160 fits
  silent with finite zeta SEs (8 on 0.70.0; dev/illse-segap.R).
- **The least-squares subsample of the unit reads evenly spaced
  rows**, so on rows sorted by a covariate with strong
  heteroscedasticity (sd `exp(1.5 x)`) and a subsample of 100 rows the
  unit is more than one power of two off on 8 of 20 seeds (2 of 20
  unsorted; `dev/optrap-rev3-sub2.R`). At the cap's real sizes (5e6 /
  p rows, 5e4 or more for up to 100 columns) neither arm moves, and
  the worst seed's fit with the subsample's unit still ends within
  4.4e-10 of `lm()`. Harmless; a seeded random subsample would remove
  the dependence on row order. Lane optrap, review c3.
- **`y + 1e9`**: a response with a huge offset gets no unit from its
  residual spread and fits as before (lane optrap, m4).
- **Mixture components get no unit** (lane optrap, m3, measured).
- **huber()'s Laplace objective is discontinuous** and stops on either
  side of a jump, on every build (lane optrap, m6).
- **Raw polynomials of degree 8 and up** are singular in double
  precision; Newton steps cannot help, and every such fit is warned
  (lane optrap; see seflags' ill-conditioned item). At degree 7
  without a group term 1 of 20 stays 4.0e-4 short in silence (lane
  optrap's consolidation fixes, seed 4).
  CLOSED at 0.71.0 (lane illse): degree 8 gets standard errors through the
  factor (lm()'s QR keeps it to 3.6e-9); degree 9 is where the frame drops an
  aliased column, so a degree-9 fit is a degree-8 one.
- **The one-level group with a bound** (`y ~ x + (1 | g1)`, g1 one
  level, `ub = 0.1` on x): nlminb zigzags to its evaluation limit on 5
  of 40 seeds on optrap's round-0 build, 0 of 40 on rellib-r7; with the
  residual unit the test's own data have unit 1 (lane optrap, round 0
  and punch round 1). The model is degenerate and frmtmb warns so.
- **fit_loss2 and F11 seed 8** stay short (0.032, 0.1418), as lane
  optima filed; their causes are not the response's units or the
  restart (lane optrap).
- **The objective keeps the constant `n log u`**, so the invariance of
  a fit to the response's units is 1e-7 in the log-likelihood rather
  than exact; removing it made relative convergence stricter and broke
  converged `mo()` fits (lane optrap).
- **`frmtmb.eam` `test-defects.R:92`'s mixing weight at 6e-11** is
  called "flat", where "a mixing parameter at its limit", in the
  boundary message that exists, explains the fit better (lane
  seflags' section below; review consolidation list).
  CLOSED in the round of 2026-11-11 (lane boundfam): the mixing logit is named at the end of its range (-23.4, toward -Inf), and the wiener parameters as undetermined there.
- **Read every `||` term as brms does** (moparity's r2, in its section
  below). A core parsing change; its own lane.
  CLOSED at 0.71.0 (lane dblbar): a `||` term is `(x | gr(g, cor = FALSE))`,
  one block coded with the formula's contrasts, column for column brms
  2.23.0's on 29 spellings.

### Filed by lane moparity after punch round 1, 2026-10-07

#### Open - medium

- **m6. A chain started at the ML mode can stick.** `frm_sample(fit)`
  starts chain 1 exactly at the mode (`init = "last.par.best"`) and
  jitters chains 2 to 4 (`mode_inits()`). On lane surface's exact
  `y ~ gp(x)` (data seed 5, 4 chains of 1000, sampler seed 1), chain 1
  had 326 divergences and mean sigma 0.256, where the jittered chains
  had 24 to 38 and 0.290 to 0.293, and every `init = "random"` chain
  had 9 to 27 (`dev/moparity-gp-init.R`,
  `dev/moparity-log/gp-init.txt`). Over four data seeds the stuck
  chain is 1 of 4 data sets, with max R-hat 1.22 and bulk ESS 13
  (`dev/moparity-rev-gp-init.R`, review log `gp-init-lane-5.txt`).
  Policy question for the sampler lane, for every model: jitter
  chain 1 too, or start it from a short Laplace draw.
- **m10. The delta method of `predict()` ignores a `mo()` simplex.**
  `lp_delta_A()` (R/predict.R) has columns for `beta` and `b` only, so
  the uncertainty of the simplex coordinates `zeta<j>` does not enter
  `se.fit` of a `mo()` model, with or without group-level `mo()`
  terms. Also on 0.69.0. The Jacobian of the linear predictor in
  `zeta` is `b * D * d(cumsum(w))/d(zeta)` per row, on the fit's
  chart. Review of lane moparity, m10.
- The exact `gp()` mixing item above (lane surface) is addressed by
  the non-centered field of lane moparity, item 7; the centered field
  remains with `reparameterize = FALSE`.
- **r2. Read every `||` term as brms does.** A `||` term with `mo()`
  is one `diag()` block over the whole term, coded as brms codes it
  (lane moparity, m7); a `||` term without `mo()` keeps lme4's
  piecewise expansion, so a factor in it gets a column per level.
  Adding `mo(x)` to a `||` term therefore changes how a factor in the
  same term is coded. `(1 + z + f || g)` has 5 sds in frmtmb and 4 in
  brms (`Intercept`, `z`, `fb`, `fc`); logLik -661.518 against
  -661.983 for brms's columns written out (review of lane moparity,
  `dev/moparity-rev2-dblbar.R`). For numeric terms the two readings
  have the same likelihood. Changing it reverses a NEWS-documented
  choice ("(f || g) with a factor now yields independent per-level
  effects") and is a core parsing change: its own lane.
  CLOSED at 0.71.0 (lane dblbar), as above.

### Filed by lane seflags (round opened 2026-10-07)

Lane seflags closed the SE items of "Filed at the 0.69.0 release"
above that name it (the estimable prediction flagged, the boundary
message on an unread sd, the curved ridges, the degree-7 polynomial,
the simplex face off the coordinates); the consolidation marks them.
`dev/seflags-findings.md` and `dev/reviews/2026-10-08-seflags.md` have
the measurements.

#### Open - high priority (lane seflags)

- **Accurate SEs on ill-conditioned designs.** A degree-8 raw
  polynomial on [1, 2] (with and without `(1 | g)`; with a covariate z
  and a two-level factor w beside it, the "B5 design") has a smallest
  unit-diagonal curvature of about 1e-17 of the largest, below machine
  epsilon. The objective measures it accurately (`se_span_remeasure()`:
  the same to 0.03 percent at 0.25 to 2 times the step on 73
  directions), so the data do determine those coefficients. Since
  punch round 2c the coefficients it carries are "illcond" with no SE,
  as 0.69.0 gave (as "flat"), and so is every prediction that reads
  them; the terms beside them (z, w, sigma, the sd) keep theirs.
  - Measured in punch round 2b: the direction kept beside the
    covariance, `ill = list(D, lam)`, with `(g . d)^2 / lambda` added
    on every route that knew of it, gave the coefficient SEs 0.98 to
    1.05 times the exact ones (QR of the whitened design; the excess is
    where the optimizer stopped short), `fitted(newdata)` rows 1.000 to
    1.020, and `frm_linpred()`, `frm_lp_basis()` with `extra_var` and
    `extra_cov`, `hypothesis()`, `conditional_effects()`,
    frmtmb.spline's curves, `VarCorr()`, `ranef(condVar = TRUE)` and
    `fit_fd_se()` 1.000 to 1.016 (`dev/seflags-p2b-paths.R`,
    `dev/seflags-rev4-routes.R`). Folded into one matrix, the rows were
    0 to 1.47 times exact: one double-precision matrix cannot hold a
    variance 1e17 times another.
  - What it must also cover (final check after punch round 2b, B6 and
    B7, `dev/seflags-rev4-whole.R`, `dev/seflags-rev4-cum.R`): every
    consumer that reads the covariance whole got wrong numbers in
    silence where 0.69.0 gave NaN. emmeans' design route
    (`emm_basis_design()`, `vcov_estimated()`): 0.57 to 1.30.
    marginaleffects through `get_vcov()`: `predictions()` 0.71 to 3.04,
    `slopes()` 0.31 to 1690, `comparisons()` 0.86 to 2.94. A caller's
    own `A vcov() A'` or `frm_joint_cov()`: 0.62 to 1.35.
    `vcov_cluster()` (its bread is the whole `vcov()`):
    `hypothesis(vcov = vcov_cluster(fit))` 226 to 3587. Influence
    measures (`cooks.distance()`, `dfbetas()` through
    `interop_vcov()`): not measured. The ordinal and finite-difference
    category route (`ord_prob_se()`, `fit_fd_se()`): cumulative seed 9
    at its maximum gave `P(y = 1)` SEs 15925 to 255929 times the
    `poly()` fit's.
  - A route can come back only where it is shown accurate on these
    designs (the `poly(x, 8)` fit of the same likelihood is the
    reference); elsewhere NaN with the warning, as now.
  CLOSED at 0.71.0 (lane illse), as above. marginaleffects and
  insight::get_varcov() get NaN with the frmtmb_cov_products warning where a
  product of the whole matrix loses its digits; vcov() keeps its entries and
  warns.

#### Regression sources (tests exist; keep these constructions)

- The review's B1 to B3, each a test in `test-se-flags.R`: a
  hypothesis off a design alias beside an identified pair
  (`dev/seflags-b1ref.R`, `dev/seflags-rev-pred3.R` under OpenBLAS
  LAPACK on fixture 1); the identified pair beside an alias and the nl
  `a + b` alias (`dev/seflags-rev-join.R`); an sd read only far above
  its estimate (`dev/seflags-rev-sd2.R`). Fixture 1's theta_1 and
  theta_2 under OpenBLAS LAPACK (`dev/seflags-rev-fx1theta.R`) have no
  test, since the fixture stops at code 1 with the reference BLAS.

#### Open - low (lane seflags)

- **A mixture precision with an infinite MLE fits with no warning**
  (Malingering_2, `dev/seflags-bcmmal.R`): log phi2 at 20.4 with a
  decoupled row (unit-diagonal eigenvalues 0.98 to 1.01) and an
  objective rounding of about 1e-3 there; needs a limit test per family
  precision.
  CLOSED in the round of 2026-11-11 (lane boundfam): log phi2 at 23.4 gets the boundary message and a NaN SE; the other SEs are kept.
- **The cs() ordinal-mixture wall has no message naming its cause.**
  CLOSED in the round of 2026-11-13 (lane famend): a cs() effect that closes a row's own category is named by mixture_ord_degenerate_check(), with the row and the width; on dev/optima-csmix-wall.R's 20 data sets the 18 code-1 fits (widths 1.4e-15 to 2.3e-13) are named and the 2 converged ones (0.509, 0.893) are not.
- **`mo(inc) * age` with the interaction's simplex at a face**
  (`dev/seflags-segapface.R`, seeds 2, 3, 5 of 6): the flat split along
  the face is not named; its SE is 1846 on a weight in [0, 1].
- **c0k seeds 1 and 7 (and 17 under OpenBLAS) keep one ridge
  parameter's SE** (2.88, 17.8, 3.3) under the cap of half the largest
  projection, warned for the other two.
- **`s(x) + s(x2)` with x2 = x** is named under OpenBLAS LAPACK and not
  under the reference BLAS (`dev/setier-rev-smooth2.R`).
- **A downward direction the line probe does not confirm keeps
  0.69.0's zeroed loadings** (review m1; c0k seeds 3 and 7, largest
  zeroed loading 0). Such a direction comes from a finite-difference
  row of a near-zero sd, whose eigenvector is noise; the flat path
  would read that noise as a subspace.

#### Pre-existing, found by the review of lane seflags

- **`y ~ 1e4 x + 5e4 + s(x) + (1 | g)`, seed 1** (re-check m7): code
  0 with the large-gradient warning, nothing lost, and
  `hypothesis(b_xk = 0)` NaN with no warning (`dev/seflags-rev2-alias.R`).
- **`bf(y ~ a + b, a ~ 1 + x + (1 | g), b ~ 1 + x)`**: `fitted(newdata,
  re_formula = NA)` gives an NA Est.Error for mu, which is estimable,
  with no warning (re-check m7).
- **The SE check does not run on a fit with a convergence warning**
  (lane ci691, `dev/ci691-findings.md`): on a ridge, a fit nlminb calls
  false convergence shows the standard errors unchecked while a
  converged fit a few ulps away shows none, so the reported
  uncertainty flips with rounding. Degree 8 with (1 | g), seed 4, is
  one (code 0 with the large-gradient warning;
  `dev/seflags-rev2-illpred.R`): coefficient SEs NaN, nothing
  named, `fitted()` finite at 0.37 of the exact SE at x = 2.5, silent.
  Running the check there is a policy change (the convergence warning
  is meant to explain the fit), so it is filed, not changed.
  CLOSED at 0.71.0 (lane illse, item c), as above.
- **Gaussian linear predictors could take their SEs from a QR of the
  whitened design** (re-check m6): accurate where the Hessian is not.
  Not built. See "Accurate SEs on ill-conditioned designs" (Open -
  high, below).
  CLOSED at 0.71.0 (lane illse): reparam_basis() takes every dense design's
  QR, not only gaussian ones.
- **The optimizer stops short along an ill-conditioned direction**
  (punch round 2b): on degree-8 raw polynomials at code 0, a Newton
  step along the direction gains 0.0009 to 4.5 of log-likelihood
  (`dev/seflags-p2b-scan.R`), which the gradient test cannot see at a
  curvature of 1e-17. Three Newton steps along it reach the maximum,
  and the SEs there are exact (`dev/seflags-p2b-span2.R`, seed 7: gain
  3.63, SE / exact 1.036 to 1.000). The "illcond" reason now says
  when the gain is above 0.005 (the stated gain was 0.97 to 1.09 times
  the true shortfall on every such fit, `dev/seflags-rev4-gain.R`).
  Polishing the estimates is an optimizer change (lane optrap's
  ground), so it is filed.
  CLOSED at 0.71.0 (lane illse): newton_polish() steps in the design's
  coordinates where the natural Hessian needs them, also from a coded stop;
  the degree-8 fits end within a Newton gain of 1e-7 to 8e-7.
- **A mixing weight at its limit could be named "boundary"** (final
  check after punch round 2, frmtmb.eam `test-defects.R:92`): the mixing
  logit at -23.44 is called "flat", and "a mixing parameter at its
  limit", in the boundary message that exists, explains the fit better.
  CLOSED in the round of 2026-11-11 (lane boundfam): as 2591 above.
- **frmtmb.eam's R CMD check warns "'::' or ':::' import not declared
  from: 'rstan'"**: its `test-sampling.R` calls `rstan::` and rstan is
  not in Suggests (since 5f39a6f5, 0.69.0). Seen by lane seflags'
  check of frmtmb.eam in punch round 2; add rstan to Suggests.

- **`y ~ year + z + (1 | g)`, bernoulli, n = 1e5, 500 groups, year
  2000 to 2020** loses theta_1 as "flat" though its sd (0.680) matches
  glmer(); with year centered nothing is lost
  (`dev/seflags-rev-year.R`). A false alarm on an ordinary design.
- **n = 2e4 `s(x, k = 100) + (1 | g)` gaussian** dies with "NA/NaN
  gradient evaluation" (`dev/seflags-rev-cost.R smooth_big`; an
  optimizer path).
  CLOSED in the round of 2026-11-13 (lane nlstop2): does not reproduce on 0.82.0; code 0, no warning, logLik -14964.054453, mgcv::gamm()'s ML value (dev/nlstop2-rerun.R 2818).
- **logistic_early seed 19** (`dev/seflags-rev-falarm.R`): code 0 and a
  reported SE 37 percent off the exact AD Hessian's inverse.
- **The degree-7 raw polynomial with (1 | g) under REML** stops at
  code 1 with a gradient of 4.58 at sigma, and its ML fit stops 0.391
  below lmer()'s log-likelihood (both optimizer paths).

### Filed by lane ci701 (0.70.1, 2026-10-13)

- **Two "NaNs produced" warnings escape `vcov()` and `summary()` under
  `check_se = "ignore"`** on `y ~ x + (1 + x | g)` with no slope
  variance, seeds 7 and 12 (the shape of `dev/ci701-vc-spread.R`).
  Pre-existing: 0.70.0 and the ci701 build alike (lane ci701 review,
  R6).
  CLOSED in the round of 2026-11-13 (lane selimit2): does not reproduce
  on 0.82.0; vcov() and summary() give 0 warnings (seeds 7, 12).
- **The dense `dmvnorm()` of a `us` block loses digits as a
  correlation runs to +/-1**: the outer gradient is noise above t of
  about 1000 (`dev/ci701-bcor-rank1.R`). Evaluating the block from its
  Cholesky factor changes the rounding of every `us` fit, so it is for
  a minor. With it, a pull-back in correlation space could replace
  0.70.1's dimension-2 rule (`se_edge_cor()`) for wider blocks.
- **The warning side of a correlation past the clamp keeps
  sdreport()'s SEs from the noisy Hessian** (4.7 percent low on the
  review-v29 fit) and its convergence and gradient warnings, at a
  point 3.2e-7 below the maximum (`dev/ci701-findings.md`).
  CLOSED in the round of 2026-11-13 (lane selimit2): on 0.82.0 all 21
  ulp-moved fits read 0.21767-8 and 0.22244-5, the rank-one model's.

## Filed at the 0.71.0 release (2026-10-14)

Seven lanes off 0.70.0 (`dev/round-20261014.md`). What each lane filed
and did not fix, from its findings, with the record to read. The items
this round closed are marked "CLOSED at 0.71.0" in place above. Lane
famuni's own section follows this one as the lane wrote it.

### Found at the consolidation

See `dev/round-20261014.md`, "Found at the consolidation".

- **The count header of `test-simulate-density.R` was short at 0.70.0**
  (low). It said 251 statistical assertions; the file made 289 on
  rellib-r8 (`dev/rel071-simcount.R`, `dev/rel071-log/simcount-head-r8.txt`:
  the `P(Y = 1)` atoms and ten cells were not counted). The header now
  states the count measured on the merged build, 363. CLOSED at 0.71.0.
- **illse's test of an sd held near zero lost its premise under
  optstart's least-squares start** (`test-se-conv.R`; 5 of its
  expectations failed on the merged tree). The first replacement
  (every parameter started at 0) did not pin illse's R2-1 fix: the
  intercept was short too, so the test passed with the fix removed
  (the release review, 6a). The test now starts at `lm()`'s maximum
  given sd = 0 with `iter.max = 0`, so only the sd is short; it fails
  on 0.70.0, fails with `se_sd_gain_up()` stubbed to 0, and passes on
  the merged build (`dev/rel071-seconv3.R`). CLOSED at 0.71.0.
- **`_pkgdown.yml` lacked `frmtmb-extreme-families`** (lane famuni's
  new topic; `check_pkgdown()` stopped). CLOSED at 0.71.0.
- **24 bin-2 rows of the ported suite carried a false verdict** once
  lanes famuni's and famsimplex's families were in one build: 5 now
  pass, `log_lik:349` is a divergence (domain), and 18 move from
  "absent" to "not ported (cost)". Each has a true verdict and reason
  (`dev/rel071-bin2-moves.R`, `dev/rel071-log/bin2-diff.txt`). The
  ledger had stopped on 14 rows (lane postfix 9, lane famuni 5).
  CLOSED at 0.71.0.
- **The families instrument had no data generator for the five new
  families** (`dev/brms-port/families-coverage.R`): added, each on its
  own seed; 39 of 40 fitted by core, 40 of 40 with frmtmb.eam.
  CLOSED at 0.71.0.

### Filed by the release review (`dev/reviews/2026-10-14-release.md`)

#### Open - low

- **A correlation's boundary verdict depends on where the stop lands
  on a flat ridge** (section 2, `dev/relrev071-rssd.R`). On the
  false-alarm battery's `rs_sd0.02` seed 4 the merged build stops at
  t = 19.66 (rho 0.99871, code 1, the correlation's SE 1.86e4, "at
  the maximum"), and 0.70.0 at t = 23.75 (rho 0.99911, code 0, a
  boundary message); both are at the same maximum to 6e-8, and lme4
  gives rho 0.99926. ci701's `se_edge_cor()` acts only past t = 70.7.
  It goes with ci701's deferred general case, a pull in correlation
  space (lane ci701's section, "The warning side of a correlation
  past the clamp"). Pre-existing; the merge makes it visible.
- The false-alarm battery's new warnings on the merged build are 7 of
  4000 fits (reference BLAS) and 6 (OpenBLAS 0.3.26) over 100 seeds
  per model, all `rs_sd`, each within twice the base SE error; fewer
  warnings in 19 and 22 (section 2). The record's "1 new convergence
  warning" was the count over 20 seeds.

### Filed by lane dblbar (`dev/dblbar-findings.md`, "Not done")

#### Open - medium

- **sd priors per coefficient.** brms's `default_prior()` lists an sd
  row per coefficient and honors `set_prior(class = "sd", coef = )`;
  frmtmb lists class and group rows only and refuses `coef` on class
  sd. A `||` block could honor it. A priors lane. CLOSED at 0.72.0 (lane prilabel).
- **Nested and multi-membership prior labels.** frmtmb labels
  `(1 + x | g1/g2)` `g2:g1` and `g1`, and `mm(m1, m2)` as written; brms
  writes `g1:g2` and `mmm1m2`, so `set_prior(group = "g1:g2")` is
  refused. Pre-existing for `|` terms (`dev/dblbar-preexist.R`). CLOSED at
  0.72.0 (lane prilabel).
- **brms shares one Student-t latent scale across all the Student-t
  terms of a grouping factor**; frmtmb gives each block its own.
  `?frmtmb-student-re` says to write one term to share the scale.
  CLOSED at 0.72.0 (lane prilabel).
- **`frm_sample(seed = )` does not fix every chain** (frmtmb.sample):
  two calls with `seed = 3` and 2 chains differ unless `set.seed()`
  comes first, on rellib-r8 too (`dev/dblbar-rev2-seed2.R`). CLOSED at
  0.72.0 (lane sampleprior).

#### Open - low

- `variables()` lists `sd_g1:g2__*` before `sd_g1__*` (brms the
  reverse); `gr(g, id = )` and group-level `cs()` refused;
  `re_formula = ~ diag(x | g)` names no term. Pre-existing. CLOSED at
  0.72.0 (lane prilabel), but for group-level `cs()`, which lane
  prilabel filed again.
- Messages and tables that read a block's `term_label` still say
  `1 + f | g [diag]` for a `||` term (the class "cor" prior refusal,
  `confint_varcorr()$block`); `term_label` is a matching key, so the
  change is not cosmetic. The class "cor" refusal names the term as
  written since 0.72.0 (lane prilabel); the tables still read it.
CLOSED in the round of 2026-11-11 (lane names): confint_varcorr()$block shows a || term as written; term_label stays the internal key.
- A diagonal within-level covariance for `gr(cov = )` / `gr(prec = )`
  would let a factor sit in a `||` term over a known matrix; now
  refused.
  CLOSED in the round of 2026-11-13 (lane refits): one gr_cov/gr_prec block per column (gr_known_split()), brms's contrasts coding.
- frmtmb.sample's draws carry `theta_*`, not brms's `sd_` names, in
  `variables(draws)` and `as_draws_df()`. CLOSED at 0.72.0 (lane
  sampleprior: the draws carry brms's `sd_` and `cor_` columns).

### Filed by lane famsimplex (`dev/famsimplex-findings.md`, sections 5 and 8)

#### Open - low

- `logistic_normal()` in `mvbf()` is refused (family extras in a
  multivariate frame); `dirichlet()` in `mvbf()` is untested. CLOSED at
  0.72.0 (lane catmulti).
- `posterior_linpred()` without `dpar` is one predictor's `S x N`
  matrix for every multi-predictor family; brms gives `S x N x (K - 1)`.
  CLOSED at 0.72.0 (lane catmulti).
- `categorical()` has no `refcat`, so a brms `categorical(refcat = )`
  object loses it. CLOSED at 0.72.0 (lane catmulti).
- `multinomial()`'s `fitted()` refuses; brms returns `n x 4 x K`.
  CLOSED at 0.72.0 (lane catmulti).
- The simplex families' `phi` (and every family's `phi`, `shape`,
  `nu`) keep no frmtmb.sample default where brms has one; one change
  across families. CLOSED at 0.72.0 (lane sampleprior).
- Pre-existing, from the review: `confint(parm = "lncor__b__c")` and
  `"rescor__y1__y2"` refused on a 2 x 2 matrix with advice that fails;
  `conditional_effects(dpar = )` reports `se__` on the link scale
  beside a response-scale estimate (gaussian `sigma ~ z` too); `nobs()`
  counts rows `subset()` drops; `drop1()` and
  `marginaleffects::predictions()` on a matrix response fail.
  The `confint()` aliases and `drop1()` are CLOSED at 0.72.0 (lane
  catmulti); `nobs()` is not a defect (brms counts the same rows,
  `dev/catmulti-findings.md`); marginaleffects is filed again
  (lane catmulti).

### Filed by lane postfix (`dev/postfix-findings.md`, "Not done", "Defects")

#### Open - medium

- **The review's Emax model M6 converges silently 114.85 below its
  maximum** (`dev/postfix-rev-nlscan.R`, pre-existing).
- `conditional_effects(<frm_multiple()>, int_conditions = )` stops with
  "matched by multiple actual arguments" (pre-existing).
  CLOSED in the round of 2026-11-13 (lane parity2): the j > 1 imputations take the first one's grid in place of the caller's int_conditions.

#### Open - low

- `predict()` and `conditional_effects(method = "predict")` of a
  `frm_multiple()` result stay refused (a mixture of simulated
  replicates is not Rubin's rules); `update()` of one is refused
  (`frm_multiple()` keeps neither its call nor the data list).
- `fitted(ndraws = )` stays a Wald summary; `summary = FALSE` has no
  answer.
- brms's "first imputed data set" warning on in-sample methods of
  pooled draws is not copied (documented).

### Filed by lane optstart (`dev/optstart-findings.md`, "Filed")

#### Open - medium

- **At a condition number of 2e4 to 1e5 with `(1 | g)`**, where
  `newton_polish()` does not run, 7 of 40 fits stop short of lme4 at
  code 0 with no warning (up to 0.143 on the lane, 0.038 on rellib-r8;
  `dev/optstart-rev-collin.R`). Pre-existing; the start moves which
  seeds.
- **exgaussian's density** (`RTMBdist::dexgauss`) ends at "NA/NaN
  gradient" on a group sd 30 times sigma, 5 of 10 fits on both builds
  and from the true values too.
  CLOSED in the round of 2026-11-13 (lane famend): does not reproduce on 0.81.0 or 0.82.0: 0 of 40 fits error, from the default start or the true values (dev/famend-probe-exg.R); 0.73.0's Mills-ratio density fixed it.

#### Open - low

- huber() reached +1.39e5 on 400 rows on rellib-r8 (a degenerate stop
  of its density); fuzz specs with `weights(w)` and `ar1()` on beta and
  Gamma reach objectives near -1e15 on rellib-r8.
  CLOSED in the round of 2026-11-11 (lane wcheck): neither reproduces.
- 0.70.0's initializers read an `mi()` response's imputed zeros outside
  the least-squares rule (`bf(y | mi() ~ 1)`).
- The wide design ends at "false convergence (8)" at lme4's maximum on
  1 of 3 seeds from any start; an anova start halves its time.
- `fit_assembled()` solves the unit's least squares a second time.
- The gr(g, by = f) fixture of `test-se-check.R` and `test-se-tier.R`
  pins SE verdicts at a point 1.44e-4 below the maximum.
- `fd_hessian()` keeps a step that leaves the matrix positive definite
  however large its rise.
  CLOSED in the round of 2026-11-13 (lane selimit2): since 0.81.0 every column rising above tau_band is retaken whether or not the matrix factors.
- Not done: a within-group or anova start for sigma and the group sd;
  families outside the rule (tweedie, compois, nbinom1, beta_binomial,
  the zero-inflated and hurdle families, von_mises, inverse.gaussian,
  Gamma's inverse link, cox) keep their starts; nonlinear formulas keep
  theirs.

### Filed by lane remeasure (`dev/remeasure-findings.md`, "Defects found")

- R1 (two `mi()` fits lose their SEs at 0.70.0): CLOSED at 0.71.0 by
  lane optstart (`fd_hessian()`'s retake; `dev/optstart-findings.md`,
  "Item R1"). R2 to R4 (draws' `loo(newdata = )`, `logLik()`,
  `bayes_R2(newdata = )`): CLOSED at 0.71.0 by lane postfix (item h).
- **R5** (low): frmtmb.eam's default `ndt` link is not brms's; lane
  famuni added `wiener(link_ndt = )` with brms's links and kept the
  bounded default, and `family = brms::wiener()` now reaches frmtmb.eam
  with brms's link. The default remains a documented difference.
- **R6** (decided): `com_poisson`'s `mu` is the mean in frmtmb; brms
  2.23.0 fits the rate and post-processes another pmf (brms-24 in
  `dev/upstream-bugs.md`). The difference is documented in
  `?brmsfamily` and `?frmtmb-families` at 0.71.0.
  CLOSED in the round of 2026-12-03 (lane compois): brms 2.24.0 is the mode parameterization on both sides (#1927), and frmtmb's brmsfamily("com_poisson") follows it, with brms's `shape`; compois() keeps the mean form R6 chose, as glmmTMB's.
- **R7** (low): the ported-suite harness lets staleness lapse through a
  setup line that reads a stale name (`helper-brms-suite.R`); 0 held
  assertions read one today (`dev/remeasure-stale-reach.R`).
  CLOSED in the round of 2026-11-13 (lane hygiene): `brms_setup()` passes the
  staleness on; tests/testthat/test-port-harness.R.
- **R8** (low): a family's `$lcdf` slot returns the CDF, by documented
  convention; the name misleads.
  CLOSED in the round of 2026-11-16 (lane cdfname): the slot is `cdf`; the old name stops with frmtmb_cdf_slot_renamed on every route (tests/testthat/test-cdf-slot-name.R).
- The bin-2 port leaves 49 rows "not ported (cost)" and 41 gaps in its
  denominator at 0.71.0 (`dev/brmsport-bin2-summary.md`). 18 of the 49
  are rows of families this round added that the thin adapter or the
  G1 shims do not map yet (dirichlet, dirichlet2 and logistic_normal's
  per-category `mu` and `lncor`; brms's d/p/r functions of frechet and
  gen_extreme_value): the cheapest bin-2 rows to port next. CLOSED at
  0.72.0 (lane bin2port).

### Filed by lane famuni (round opened 2026-10-13)

Non-blocking items from the review (`dev/reviews/2026-10-13-famuni.md`,
section C) and fix round 1 (`dev/famuni-findings.md`, section 12).

- **frechet near nu = 1.** At nu0 = 1.1, n = 300, `y ~ x`, seed 31 ran
  to nu = 1 + 5e-9 with the mean intercept at 17.38 and NaN SEs for it
  and nu (`dev/famuni-rev-frechet11.R`). The "Standard errors are not
  available" warning fires; the boundary message does not. It is brms's
  parameterization: when the sample's best nu is below 1 the mean is
  infinite and the maximum is at the edge. Wanted: a message that names
  nu = 1 as the edge, as `gev_fit_check()` now names xi = -1.
  CLOSED in the round of 2026-11-13 (lane famend): frechet_fit_check() warns (frmtmb_frechet_nu_edge) where nu is within 1e-3 of 1 and the log-likelihood does not fall along the scale-held ridge toward it; seed 9031 warns, and 77 interior maxima of the 80 probe fits do not (dev/famend-probe-frechet.R).
- **GEV gradient NaN 19.5 to 20.3 scale units below the location.** An
  outside row near the `exp(700)` cap of `exp_neg_capped()` has a
  non-finite gradient at x in [-20.26, -19.47] (xi 0.06, sigma 1; 80 of
  401 grid points, `dev/famuni-rev-out/numerics2.txt`). In a mixture
  the adjoint reaching such a row is 0, so it does not propagate (0 of
  40 mixtures failed); a single-component fit meets it only on a
  rejected step. Latent; the fix is a cap that also bounds the
  derivative.
  CLOSED in the round of 2026-11-13 (lane famend): gev_parts() puts every outside row exactly on the clamp (0.82.0's rounding left some 7 ulps above it, at xi 0.44 to 0.84 too) and reads the ratio there through ad_min() at a constant 64 ulps below its clamp value, so the zero derivative meets the adjoint before the 1e15 slope does; the cap stays at exp(700). 0 of 6000 rows with a non-finite gradient at each of 12 xi from 0.001 to 10 and 0 of 75531 rows on xi 0.40 to 0.90 by 0.01 (0.82.0: 9 to 19 of 1200 sampled rows at each xi from 0.06 to 10), and every inside row's value, gradient and Hessian bit-identical, 19287 rows x slots (dev/famend-gevbit.R).
- **SEs at -1 < xi < -0.5 carry no message.** The help page says the
  maximum is not regular there (Smith 1985); fits at xi -0.63 and -0.89
  return SEs silently. A MESSAGE is warranted, not a warning: a true xi
  in that range is a correct model, and a warning would fire on it. It
  should say that the SEs of `mu`, `sigma` and `xi` are not
  asymptotically normal there and point to `confint(method =
  "profile")`.
  CLOSED in the round of 2026-11-13 (lane famend): gev_fit_check() gives the message frmtmb_gev_xi_nonregular below -0.5, with the call confint(fit, parm = "xi_(Intercept)", method = "profile"), which runs; fits at xi -0.663, -0.736 and -0.936 get it, -0.313 and -0.473 do not.

### Filed by lane illse (`dev/illse-findings.md`, sections 9 to 11)

#### Open - medium

- **Degree 7, seed 4 of the 80 sd-at-zero fits now loses its
  coefficient SEs** (`dev/illse-log/fx/r2-edge4-lane.txt`, `-ob32.txt`).
  A larger group sd gains 1.1e-3 there, above `grad_tol`, so the fit
  warns that it may not have converged and keeps `sdreport()`'s
  standard errors, which are NaN. 0.70.0 named theta_1 "short" and kept
  finite coefficient SEs. Safe (a NaN with a warning, not a wrong
  number), but theta_1's verdict now equals 0.70.0's on 77 of the 80
  fits, not 78. The coordinator filed it at the consolidation. CLOSED
  at 0.72.0 (lane illse2's sd escape: the fit ends 7.6e-9 short,
  `dev/illse2-findings.md`, section 2).
- **The influence measures and the D1 and D2 tests** of `anova()` on
  `frm_multiple()` fits (`cooks.distance()`, `solve(V)`, `solve(U)`)
  read the whole matrix; at degrees 7 and 8 they stop with an error.
  CLOSED at 0.72.0 (lane illse2).
- **marginaleffects and a caller's `a' vcov() a`** cannot be made
  accurate on these designs in double precision; they get NaN or the
  `frmtmb_cov_products` warning.

#### Open - low

- Fits with more than 100 outer parameters, a bound that holds a
  parameter or an sd at its edge keep 0.70.0's verdicts (at degree 8
  with `(1 | g)` and the sd at zero only theta_1 is lost on 16 of 20
  seeds; on the others the route does not apply). The route reaches 400
  outer parameters and bounds since 0.72.0 (lane illse2).
- REML, and nonlinear formulas, keep the "illcond" verdict. CLOSED at
  0.72.0 (lane illse2).
- frmtmb.sample's jitter is scaled by the diagonal SEs only, not by
  the factor. Not done at 0.72.0: lane sampleprior found the premise
  wrong (`dev/sampleprior-findings.md`, item 4).
- The cost: 1.45 to 1.66 times 0.70.0's on n = 1e5 with 100 outer
  parameters, and 1.47 to 1.52 with `(1 | g)` (section 10, item 7).
  At 0.72.0 the cost is 0.87 to 0.89 of 0.71.0's (lane illse2).
## Filed at the 0.72.0 release (2026-10-20)

Nine lanes off 0.71.0 (`dev/round-20261020.md`). What each lane, or its
reviewer, filed and did not fix, with the record to read. The items
this round closed are marked "CLOSED at 0.72.0" in place above. Bugs in
other packages are in `dev/upstream-bugs.md` only (brms-28, brms-29,
TMB-4, and the correction to brms-26).

### Found at the consolidation

See `dev/round-20261020.md`, "Found at the consolidation".

### Filed by the release review (`dev/reviews/2026-10-20-release.md`)

#### Open - low

- **A zero-width correlation interval at a stop far out on a flat
  ridge, with nothing lost** (section 3, `rev072-seed7.R`). Seed 7 of
  the review's three-dimensional `us` design stops at code 1 with
  theta_6 = -294.6 and no parameter lost; `cor(x,z)` gets the interval
  [-0.122416, -0.122416] with `se_t` exactly 0, on 0.71.0 and on
  0.72.0. A restart at theta_6 = -30 is 1.3e-4 lower in logLik and
  reports NA for both affected correlations. It is 0.71.0's filed
  flat-ridge item; a cheap guard would treat `se_t == 0` on a row that
  is not at its boundary as NA.
  CLOSED in the round of 2026-11-11 (lane boundfam): a zero se gives NA bounds, and so do the correlations of a us() row past the clamp in a block of 3 or more.
- **`summary()` prints "Method: ML (MAP)" for a fit whose prior only
  sets bounds**, which adds no density and which `drop1()` now treats
  as maximum likelihood. On 0.71.0 too.

### Filed by lane testiso (`dev/testiso-findings.md`, "Not done, and found but not fixed")

#### Open - low

- **A reload duplicates registrations.** `frmtmb_register_frame_check()`
  and `frmtmb_register_prior_defaults()` append without a key, so a
  `pkgload::load_all()` of an extension (which runs `.onLoad()` again)
  makes each of its frame checks run twice per fit for the rest of the
  session. A fix needs a key per registrant (package and function).
  CLOSED in the round of 2026-11-13 (lane hygiene): a provably same
  registration (same function, or same code over the same values up to the
  namespace, no environment or pointer among them, and no named environment
  but a namespace, the global, base or empty environment on the walk)
  replaces its entry, and anything else is kept (`register_once()`,
  `registration_named_env()`); test-register-once.R.
- `test-brms-suite-emmeans.R` (generated by `dev/brmsport-gen.R`) calls
  `library(emmeans)` at file level, so a gated one-session run has
  emmeans attached for every later file.
  CLOSED at 0.73.0: the generator attaches it with
  `withr::local_package()` for that file only.
- Extensions' once-per-session state (frmtmb.ode's `ode_warned`, the
  eam cache, frmtmb.sample's call state) has no test seam, and the RNG
  state is shared across the files of one session. No test depends on
  either today; nothing guards them.
  CLOSED in the round of 2026-11-13 (lane hygiene): dev/release/run-session.R
  prints each change to an extension's session state as a tagged LEAK line.
  The RNG half is declined: most files seed it, so a per-file line carries
  no signal.
- The one-session runs are `NOT_CRAN=true` only; the gated tiers were
  not run in one session. CLOSED at 0.73.0: the release ran both
  (`dev/round-20261021.md`).
- The reviewer's optional notes (`dev/reviews/2026-10-14-testiso.md`,
  check of fix round 2): `local_frmtmb_registries()` replaces each
  `onLoad` hook list at the restore, so a hook another party added in
  the scope is lost (remove only the helper's own function, by
  identity); the registry proof compares rules by count, not by order,
  and order decides precedence.
  CLOSED in the round of 2026-11-13 (lane hygiene): the restore removes only its
  own hooks, and the proof compares the rules themselves.
- The extension coverage matrix has no path filter, so every push runs
  eight coverage jobs; check Codecov's first report for how it joins
  `<source>` paths (the review, R2 and its notes).
  CLOSED in the round of 2026-11-13 (lane hygiene): a plan job runs only the
  coverage jobs whose files changed; Codecov carries the others forward.

### Filed by lane catmulti (`dev/catmulti-findings.md`, section 13 and "To file (added)")

#### Open - medium

- **A log- or logit-scale interval for `fitted()` of `categorical()`
  and `multinomial()`**, so a bound near 0 is not clamped to exactly 0
  (review finding 6: 57 of 900 lower bounds at 0 on a rare category).
- `marginaleffects::predictions()` on a matrix response fails in
  marginaleffects's data.table step ("Column 2 ['Yc'] is length 600 but
  column 1 is length 200").
  CLOSED in the round of 2026-11-13 (lane refits): the fit carries the split data in marginaleffects_modeldata; upstream as marginaleffects-2.

#### Open - low

- `ranef()` of a categorical fit is 25 x 2; brms's is 25 x 4 x 2.
  `coef()` is a list by dpar, so `coef(fit)$g` is `NULL`; brms's is
  25 x 4 x 4. Pre-existing.
CLOSED in the round of 2026-11-11 (lane names): ranef() is one levels x coefficients matrix per factor and coef() one frame per factor with every fixef() column; the ML shape stays lme4's 2-D, not brms's levels x 4 x coefs.
- `variables()` order on a categorical fit is `b_mua_Intercept b_mua_x
  b_muc_Intercept b_muc_x`; brms's is `b_mua_Intercept b_muc_Intercept
  b_mua_x b_muc_x`. The names agree.
CLOSED in the round of 2026-11-11 (lane names): variables() and the draws follow brms's reorder_pars() order.
- `default_prior()` prints a multivariate response by its raw name
  (`Y_a`) where brms prints its Stan name (`Ya`); `set_prior(resp = )`
  takes both. Pre-existing for every class.
  CLOSED in the round of 2026-11-11 (lane priortab): default_prior() lists `Ya`, brms's Stan name.
- `multinomial(K = )` and `categorical(K = )` keep positional `mu2`,
  `mu3` names with named columns; `categorical()` keeps unused factor
  levels where brms drops them; `insight::get_predicted()` on
  `multinomial()` returns flattened counts where brms errors; the
  observation margin of `posterior_epred()` of categorical draws is
  named where brms leaves it `NULL`.
CLOSED in the round of 2026-11-11 (lane names): K takes named categories from the data, categorical() drops unused levels, and draws' posterior_epred() leaves the rows unnamed; insight::get_predicted() on multinomial() is not done (filed again).
- The review's nit (check of round 2): the `tryCatch()` around the
  twin's `assemble_frame()` in `refcat_first_outer()` catches only
  `frmtmb_error`, so a base R error there would stop the fit instead of
  giving `NA` with a reason. No case reaches it.
- The bin-2 rows `log_lik:510` and `posterior_predict:355` stay gaps:
  frmtmb has no `dirichlet_multinomial()`. CLOSED at 0.73.0 (lane nb2dm):
  both hold.

### Filed by lane prilabel (`dev/prilabel-findings.md`, "Not done"; review R2)

#### Open - medium

- **Group-level `cs()`** (`(cs(1) | g)`): a per-threshold random effect
  of the sequential ordinal families; it needs a new block layout.
- **brms estimates the Student-t df of a group-level term; frmtmb fixes
  `nu`** (documented, "Why nu is fixed" in `?frmtmb-student-re`). An
  `|ID|`-keyed Student-t term stays refused.

#### Open - low

- The order across predictors is frmtmb's: brms lists dpars in the
  order the formula writes them (`bf(y ~ (1 | h), alpha ~ (1 | g),
  sigma ~ (1 | ga))` with `skew_normal()` gives h, alpha g, sigma ga;
  frmtmb h, sigma ga, alpha g; `dev/prilabel-rev2-predorder.R`).
  Within a predictor the order is brms's (review R2).
CLOSED in the round of 2026-11-11 (lane names): group ids follow the written dpar order, as brms numbers them.
- `mm(id = )` stays refused.
- Population-level `variables()` order: brms `b_Intercept,
  b_sigma_Intercept, b_x`; frmtmb `b_Intercept, b_x,
  b_sigma_Intercept`.
CLOSED in the round of 2026-11-11 (lane names): population-level order is brms's, every class b intercept first.
- `coef()` of a distributional model is keyed by dpar, then group;
  brms keys by group.
CLOSED in the round of 2026-11-11 (lane names): coef() is keyed by group, holding every predictor's coefficients.
- Class `cor` rows of a dpar block: frmtmb lists `cor, g, sigma` where
  brms has one `cor, g` row, and brms sorts `cor` before `sd`.
  CLOSED in the round of 2026-11-11 (lane priortab): one `cor, g` row per group, no dpar, as brms.
- `confint_varcorr()$block` and other tables read `term_label` (`1 + f
  | g` for a `||` term); it is the matching key.
CLOSED in the round of 2026-11-11 (lane names): as 2897.
- `ranef()` gives one entry per block: two blocks on one factor give
  the names `g g`; brms merges them into one `g` entry.
CLOSED in the round of 2026-11-11 (lane names): blocks on one factor are one ranef() entry.
- `validate_prior()` and `prior_summary()` keep `default_prior()`'s
  order for every class but `sd`; brms sorts by class, group, resp,
  dpar, nlpar and coef.

### Filed by lane sampleprior (`dev/sampleprior-findings.md`, "To file", "Not done")

#### Open - medium

- **`frm_sample()` from a formula cannot sample a `gen_extreme_value()`
  model with a scalar `xi`** (pre-existing at 0.71.0). Core's
  `gev_xi_chart_start()` reads the start of the `tmp_xi` chart through
  `frm_linpred()`, which needs a fitted model; the formula route stops
  with "frm_linpred() needs a fitted model", the fit route samples
  (`dev/sampleprior-gevform.R`). Fix: compute the chart's start from
  the starting parameter list.
CLOSED in the round of 2026-11-11 (lane sampfront): samples.

#### Open - low

- **`lba()` posteriors do not mix in short chains**: R-hat 2.04 to
  2.93 on three data seeds at 2 x 400 under `ndt_group()`
  (`dev/sampleprior-ndtgroup.R`), whatever the `ndt` default; `rdm()`
  1.03 to 2.48. (The lane's "To file" says 2.26; its log says 2.926.)
- `default_prior()` lists no row for a mixture's weights without a
  formula, though `frm_sample()` applies `dirichlet(1)`; the
  disclosure message and `prior_summary()` do not list it either.
  CLOSED in the round of 2026-11-13 (lane priors2): class "theta" row listed, set_prior(dirichlet()) routed on frm() and frm_sample(); frmtmb's old class renamed "thetacov".
- The prior table's `lb`/`ub` columns, and brms's empty group `sd` row
  under the class row (frmtmb repeats the density).
  CLOSED in the round of 2026-11-11 (lane priortab): `lb`/`ub` as brms's; group `sd` rows read (flat).
- Draw columns other than `sd_`/`cor_` (autocor, rescor and the like)
  go through `hyp_env_vals()` once per draw, about 33 times the fast
  path's cost.
- Item 4 of the lane (jitter scaled by the covariance factor) was not
  done: its premise was wrong. Sampling in the QR coordinates the fit
  holds (brms's `decomp = "QR"`) is what would change those outcomes,
  and would let `frm_sample()` converge on an ill-conditioned fixed
  design.

### Filed by lane bin2port (`dev/bin2port-findings.md`, "To file")

#### Open - medium

- **`log_lik()` of draws for residual covariance blocks**
  (`arma(cov = TRUE)`, `cosy()`, `unstr()`) refuses the pointwise
  matrix. brms returns the leave-one-out conditional density of each
  row given the rest of its group (`log_lik_gaussian_time()`,
  `log_lik_student_time()`); its own suite checks the FCOR Student-t
  case in closed form. Bin-2 rows `log_lik:130` and `:133` are gaps
  until it exists, and neither SPEC.md, the compatibility table nor
  `vignettes/brms-migration.Rmd` lists the refusal.

#### Open - low

- The bin-2 tier does not reach the logistic-normal correlation path
  (only `dev/bin2port-probe1.R` checks it), and the categorical-like
  `posterior_predict` rows do not check category order (review
  finding 6).
- 8 bin-2 rows stay "not ported (cost)" (multivariate residual
  correlation, `arma(cov = TRUE)` draws, a custom family).

### Filed by lane ndaterm (`dev/ndaterm-findings.md`, "To file")

#### Open - medium

- **`predict()` at a boundary parameter**: on a `zero_inflated_binomial()`
  fit whose zi is at its boundary (`dev/ndaterm-r1-probe.R`, last block,
  seed 7), `predict()` averages 3.04 where `fitted()` says 5.74, with no
  condition raised: `propagate_error = TRUE` draws the zi intercept from
  N(estimate, 4926.7^2). The boundary message and `frmtmb_boundary_fit`
  are the seam a fix would read. Of the same class: `predict()` of
  `se(s, sigma = TRUE)` with sigma near 0 overflows the draws (sd
  1.6e141).
  CLOSED in the round of 2026-11-11 (lane ppdraw): predict() reads each
  side of a parameter at or near the end of its range off the
  likelihood (flat side not drawn into, steep side narrowed), for zi,
  hu, `zi ~ x`, sigma and group sds (`frmtmb_draw_held`). The joint
  move it does not read is filed in this round's section.
- **`mixture(cumulative(), cumulative())` draws `NA`**: `predict(
  propagate_error = TRUE)` gives `NA` in 42.75% of draws with no
  condition (review R1-c, `dev/ndaterm-rev-r1ord.R`). Pre-existing.
  CLOSED in the round of 2026-11-11 (lane ppdraw): the collapsed gap's
  flat side is not drawn into (0 NA), and a non-finite simulator draw at
  finite parameters now warns with a count.

#### Open - low

- `mixture_mvn(K = 2, D = 2)`'s `fitted(newdata = )` labels its two
  response dimensions "P(Y = 1)" and "P(Y = 2)" and reports quantiles
  of 1 and 0 beside estimates of 1.36 and -1.04 (review R1-d,
  `dev/ndaterm-rev-r1dpar.R`). Pre-existing.
- frmtmb.sample's `posterior_predict(newdata = )` does not add a shared
  `nu` (`with_shared_nu()`, a rescor Student-t fit) as core's
  `predict_dpar_values()` does.

### Filed by lane illse2 (`dev/illse2-findings.md`, "Defects found, not fixed"; review findings 2 and 5)

#### Open - medium

- **`newton_polish()` turns off whenever `optCtrl` names any
  tolerance**, so `rel.tol = 1e-12` leaves degree 7 seed 4 of the 80
  sd-at-zero fits 0.211 short, with a warning and every coefficient SE
  NaN (`f4/esc2-lane.txt`). The rule also ignores `sing.tol`,
  `step.min` and `step.max` (review nit).
- **An active bound on an ill-conditioned design whose least-squares
  start is off** (condition number above 1e5) starts at a saddle and
  stops there 2580 to 2700 short with a warning (degree 8, seeds 1 to
  3). Fix: a start that solves the least squares with the bound
  coefficient held.

#### Open - low

- The REML `beta` whitener needs the joint precision's dense factor;
  above `joint_root_max` (4000) joint parameters such a fit keeps
  0.71.0's inverse of the whole joint precision.
- `joint_cov_repair()` (a REML fit whose variance parameter is lost)
  still inverts the inner block `Qrr`, which under REML holds `beta`;
  not met on the designs measured.
  CLOSED in the round of 2026-11-13 (lane selimit2): met at degree 7 with the sd at 0 (fitted SEs 3.3% off, silent); now inverted in gamma, kept as a factor.
- frmtmb's REML AIC counts only the outer parameters (278.44 against
  lme4's 290.44 by the REML df convention; review finding 5).
  Pre-existing.
  CLOSED in the round of 2026-11-13 (lane parity2): the REML df counts the fixed effects, as lme4's; AIC 1755.628 on sleepstudy as lme4's.
- marginaleffects and a caller's `a' vcov() a` stay inaccurate on
  these designs in double precision (filed at 0.71.0).

### Filed by lane adhess (`dev/adhess-findings.md`, section 9; its review)

#### Open - medium

- **ML on a shifted covariate stops short** (illse2 review finding 8):
  `Reaction ~ (Days + s) + (1 | Subject)` at s = 1e5 stops 2.45e-2
  short with a gradient warning; at s = 1e6 the Hessian is indefinite
  and 2 parameters are lost as "flat". Fix: optimize ML's `beta` in
  the design's coordinates as illse2's REML does, or start
  `newton_polish()` at a design kappa near 1e4.
- **No `asym_laplace()` or `zero_inflated_asym_laplace()` fit has a
  valid Hessian standard error**, and their fits never pass the
  gradient check. Refuse by name, or use a sandwich estimate.
- **Silent extreme SEs**: a poisson fit to an all-zero response gives
  SEs of 1.5e136 with only the convergence warning (no separation
  verdict for poisson); `y | cens(cen) ~ x` with every row
  right-censored gives SEs near 4e9 with no warning (seeds 2 and 3
  lose two SEs as "flat").
  CLOSED in the round of 2026-11-11 (lane boundfam): se_edge_limit() names the coefficients at the end of their range and those left undetermined, with NaN SEs and a warning that the MLE does not exist.

#### Open - low

- A nonlinear body with random effects keeps 0.71.0's step: `nl_re`
  has SEs 2.05e-4 off. A step from the RMS of the body's Jacobian
  column was not built.
  CLOSED in the round of 2026-11-13 (lane selimit2): 5.3e-7 on 0.82.0
  (fd_hessian()'s retake, kept since 0.81.0).
- `autoscale_prefit_converged()` and `autoscale_fit_sound()` decide
  with `optimHess()`; they could read the AD Hessian, which would
  change which start autoscale keeps.
- `TMB::tmbroot()`'s internal `sdreport()` has no Hessian (its bracket
  only).
- `y | trunc(lb = 1) ~ x` with poisson: the gradient at the optimum is
  not finite and `obj$fn()` at `last.par.best` is `Inf` (seed 19). CLOSED
  at 0.73.0 by lane cdfs's log-survivor normalizer: relative
  convergence, no warning, gradient 7.6e-07 and 3.5e-04, and
  `obj$fn(last.par.best)` 333.752789196, an independent
  zero-truncated fit on `stats::dpois()` and `stats::ppois()` to 12
  digits; SEs 0.35776564 and 0.00108982 against 0.35776574 and
  0.00108982 (the release review, `dev/rel073-rev-adhess19.R`).
- `logLik()` of a MAP fit is the log posterior, not what brms or lme4
  call a log-likelihood. Possibly intended; a policy question.
- On a short fit the variances that stay positive come from the inverse
  of an indefinite Hessian (pre-existing; the convergence warning
  covers it).

### Filed by lane drop1raw (`dev/drop1raw-findings.md`, "To file", "Defects found and not fixed")

#### Open - low

- **N3**: after a delta update, `getCall(update(fit, ~ . - x3))` holds
  the deparsed `bf()` object (2474 characters). Record the delta
  through `bform_call()`, as the complete-formula branch does.
  CLOSED in the round of 2026-11-13 (lane refits): update() records the delta as a formula or a frmtmb::bf() call.
- `vcov_cluster()` on a variable outside the model reads the call's
  data and fails when they are gone; `update()` still evaluates
  `na.action`, `se` and `verbose` of the stored call where it is
  called.
  CLOSED in the round of 2026-11-13 (lane refits): the data's column before the workspace's, rows checked and matched by name, gone data named; update() takes refit_args.
- A smooth (`s(x)`) in an `influence()` deletion refit is rebuilt from
  the subset's rows (mgcv's knots move); `predvars` do not cover it.
  CLOSED in the round of 2026-11-13 (lane refits): assemble_frame(smooth_map = ) keeps the fitted basis in deletion refits.
- `ce_base_frame()` repeats `fit_refit_data()` without the subset rows;
  it could call it.
  CLOSED in the round of 2026-11-13 (lane refits): ce_base_frame() calls fit_refit_data().

## Filed at the 0.73.0 release (2026-10-21)

Four lanes off 0.72.0 (`dev/round-20261021.md`). What each lane, or its
reviewer, filed and did not fix, with the record to read. The items
this round closed are marked "CLOSED at 0.73.0" in place above. Bugs in
other packages are in `dev/upstream-bugs.md` only (brms-30 to brms-35,
RTMB-8, RTMB-9, RTMBdist-2 to RTMBdist-4, rstan-3, Stan-1). Nothing was
posted.

### Nested quadrature (the user wants it in a future round)

Record: `dev/fuzzfix-findings.md`, "To file: nested quadrature, a
design note for a later lane"; `dev/reviews/2026-10-20-fuzzfix.md`,
findings 2 to 4 and "Item 1".

- **An exact route for a row that reads two random-effect blocks.**
  0.73.0 refuses it (`quad_check_blocks()`), as lme4 refuses
  `nAGQ > 1` for more than one term. The exact iterated route is
  `dev/fuzzfix-nested-quad.patch` against 4854e425: `quad_passes()`,
  `quad_check_depth()`, `quad_crossed_stop()`, their call sites in
  `fit_assembled()` and `quad_fit()`, the round-0 `quadrature` docs, and
  the round-0 test as `test-quadrature-nested-exact.R`. On top of 0.73.0,
  remove the `quad_check_blocks()` call first.
  - Accuracy: quadrature minus an iterated Gauss-Hermite integral in R
    over frmtmb's own joint objective, 4.794e-09 (cumulative fuzz spec)
    and 4.505e-08 (Bernoulli); the review's five models 4.1e-09 to
    1.0e-05 in the log-likelihood, SEs equal to a numerical Hessian of
    the exact integral (ratios 0.99998 to 1.00000).
  - Memory is linear in rows at depth 2: Bernoulli 12.3 to 19.4 MB per
    row (1356 MB at 72 rows, 11016 MB at 576); a censored Beta 551 MB
    per row (6612 MB at 12 rows). One block: 405 MB at 576 rows. Depth
    3: 378 s and 49 GB on 32 Poisson rows.
  - The patch orders the passes by level count; a by-split inner factor
    then goes second and costs 5 GB on 12 rows, with a false "crossed"
    refusal at 24. Order by nesting instead: a block goes before another
    when the rows of each of its levels lie inside one level of the
    other (inner first: 1.9 s and 439 MB, 4.7 s and 534 MB, 12.1 s and
    694 MB; `dev/fuzzfix-rev-order.R`).
  - It needs a memory guard that predicts before the iterated tape: the
    Laplace tape's operation count per row, times a per-family factor
    per depth calibrated on the points above, refused above a budget the
    user can set (for example `frmtmb_control(quad_max_gb = )`). Not
    built or measured.
  - The root cause of the old `summary()` failure ("no 'dimnames'
    attribute for array"): one Gauss-Kronrod pass over every effect
    integrated the outer block and left the inner one to the Laplace
    approximation; `RTMB::sdreport()` then warned "Cannot mix inner and
    outer integration methods (yet)" and returned no random-effect
    summary. A route that keeps any effect `random` meets it again.
  - Unmeasured ideas: one tape per outer cluster bounds memory by the
    largest cluster; a smaller inner rule may cut the per-row growth.

### Filed by lane fuzzfix (`dev/fuzzfix-findings.md`, "Defects found, not fixed", "To file"; its review)

#### Open - medium

- **The weights check fails open where it could decide.** Each leaves
  0.72.0's runaway, and none refuses a valid model
  (`dev/reviews/2026-10-20-fuzzfix.md`, "Check after fix round 2"; N3):
  - a `b` prior on only some cell means of an intercept-free
    dispersion (`normal(0, 1)` on `b_sigma_faca` only: logLik 363.151,
    log sigma -36.89, conv 1);
  - `student_t()` on every cell mean (logLik 330.942, log sigma
    -37.54): every column is "free", and the verdict should say so;
  - `student_t()` on Gamma's `shape` or Beta's `phi` (log shape 33.76,
    logLik 352.966; log phi 39.11, logLik 29663.6). The growth is a
    power, about `k^(excess / 2)`, and a Student-t tail is
    `k^-(nu + 1)`, so the verdict follows from `nu`.
  CLOSED in the round of 2026-11-11 (lane wcheck): decided, with Jacobian.
- **`mvbf()` with `(1 | obs)` per response runs away without a
  refusal** (two gaussian responses, weights summing above n: logLik
  790.247 on 0.72.0 and 0.73.0). The check runs for one response only.
  CLOSED in the round of 2026-11-11 (lane wcheck): each response checked.
- **The Laplace allowance for censored rows is derived, not proved.**
  Since the release review's finding 1 the check runs on the uncensored
  rows and, under the Laplace approximation, takes 1/2 off the excess
  per censored row (a censored row's own effect sits where its
  probability turns from 0 to 1, where the curvature grows like
  1 / width). It fails open where that is too much: on 80 gaussian
  rows with 16 right censored, an uncensored excess of 8 is not
  refused, and the unguarded fit ran away (log sigma -13.635, conv 1);
  excesses of 2 and 4 stopped inside (log sigma -0.862, -1.923), 16
  and 32 ran away and are refused (`dev/rel073-wcens-probe.R`,
  `dev/rel073-log/wcens-probe-before.txt`, `-after.txt`). The same for
  asym_laplace with 72 of 80 rows censored: 8 uncensored rows less 36
  is below 0, so it is not refused, and it stopped at logLik 36.51, log
  sigma -7.24 with false convergence (0, 8 and 40 censored are
  refused). A measurement of the censored rows' Laplace term would
  settle the constant.
  CLOSED in the round of 2026-11-11 (lane wcheck): one side costs 0.
- **Quadrature stops a runaway at a spurious maximum.** In the same
  probe, `quadrature = TRUE` stopped at log sigma -3.65 to -5.21 (conv
  0) at every excess from 2 to 32, where the exact integral has no
  maximum: TMB's Gauss-Kronrod rule fixes its nodes at tape time
  (TMB-3) and cannot follow a spike narrower than their spacing. The
  check treats quadrature as exact for that reason; a fit that the
  check does not reach (several responses, `se()`) gets that
  spurious maximum.
  CLOSED in the round of 2026-11-11 (lane quadseam): `quad_settle()`
  re-tapes the rule at the estimate until it is stationary, and warns
  `frmtmb_quad_unsettled` on a runaway the weights check does not
  reach: a gaussian with `mi()` stopped at log sigma -4.06 with code 0
  (`dev/quadseam-runaway3.R`). The weighted `(1 | obs)` cases of this
  item are refused by the weights check since lane wcheck (3447).

#### Open - low

- **A quadrature fit with a variance at zero gets a finite Wald SE for
  the sd and an interval below zero**, where the Laplace fit gives NaN
  and the boundary message (`dev/fuzzfix-quad-boundary.R`, seed 3: sd
  4.773e-05, Est.Error 0.1355, Q2.5 -0.2654). `sdr_nan_nonpos()` and the
  boundary rule do not run on a quadrature objective.
  CLOSED in the round of 2026-11-11 (lane quadseam): on the one-block route the
  boundary rule probes rules taped at each sd (`se_probe_fn()`): the
  same message and NaN SE as under Laplace. The nested route is
  filed under "Filed in the round of 2026-11-11".
- **Weights summing to exactly n with an observation-level effect**
  drift to a boundary dispersion (log shape 15.7 on the fuzz data;
  gaussian `scale = TRUE` log sigma -8.27). Bounded, so not refused; the
  boundary message should reach a dispersion at its limit.
  CLOSED in the round of 2026-11-11 (lane boundfam): a dispersion at its limit is named (se_edge_limit()); a Gamma shape whose ray still rises warns that the fit stopped on the way up.
- **`gamma(2, 1)` on a log-scale `b` of `shape ~ 0 + fac`** stops at
  "NA/NaN gradient evaluation" on 0.72.0 and 0.73.0 alike (a
  positive-support prior on a coefficient of either sign; review,
  "Check after fix round 2").
  CLOSED in the round of 2026-11-13 (lane famend): a start where a prior's density is 0 moves inside its support (prior_start_inside()); the fit reaches the objective of the lb = 0 fit, which also stuck before (dev/famend-probe-gprior.R).

### Filed by lane cdfs (`dev/cdfs-findings.md`, sections 10 and 12; its review)

#### Open - medium

- **Fuzz spec 20478772: `zero_inflated_poisson()` with `trunc(lb = 1)`
  and `zi ~ 1 + z`** returns 12 non-finite vcov entries and warns about
  nothing. Under `trunc(lb >= 1)` the window holds no zeros, so `zi`
  cancels from the likelihood exactly and is not identified. brms fits
  it with `zi` set by its prior alone. Refuse a zero-inflated family
  under `trunc(lb >= 1)`, or warn by name (the review, "Not closed").
- **`asym_laplace()` with a free quantile stops at nlminb's false
  convergence** on 160 rows drawn from it with no censoring, on 0.72.0
  and 0.73.0 alike (`dev/cdfs-dbg14.R`); the likelihood has a kink at
  every observation. Related: lane adhess's filed "no `asym_laplace()`
  fit has a valid Hessian standard error" (0.72.0 section).
- **The cost of a CDF pair per row** (`dev/cdfs-fix1-cost.R`, one sweep
  each): `RTMB::ppois()` 3.00 ms, `poisson_cdf_log()` 207 to 245 ms,
  `log_igamma_two()` 422 ms, `gamma_cdf_log()` 419 ms,
  `nbinom_cdf_log()` 677 ms, so the incomplete gamma and beta pairs are
  140 to 226 times `ppois()`. The poisson pair takes the closed form at
  0 and finite sums to a count of 30, and a zero-truncated poisson under
  importance sampling is back to 0.72.0's time; a large censored or
  truncated fit on the other families pays the full factor.
  - A censored count costs more, most of all under quadrature (the
    release review, finding 4: `dev/rel073-rev-quadmem.R`, seed
    20261021, `(1 | g)` with 6 rows per group, right censored, each run
    alone under a memory cap, peak working set):

    | model, 1440 rows | 0.72.0 | 0.73.0 |
    |---|---|---|
    | poisson `cens()` at 5, Laplace | 0.6 s, 281 MB | 2.6 s, 455 MB |
    | poisson `cens()` at 5, quadrature | 2.3 s, 495 MB | 25.0 s, 2996 MB |
    | gaussian `cens()` at 1, Laplace | 0.6 s, 260 MB | 0.6 s, 267 MB |

    Poisson quadrature at 360 and 720 rows: 0.72.0 399 and 393 MB,
    0.73.0 901 and 1528 MB, about 2 MB per row. A censored Beta under
    single-block quadrature, new at 0.73.0, uses 1272 MB at 180 rows,
    4266 MB at 360 and 5971 MB at 540.

#### Open - low

- **A censored Gamma at shape 3000 stops with "false convergence (8)"
  at the maximum** (logLik equal to the independent one, AD and FD
  gradients agreeing at -0.0116): nlminb's tolerance at a CV of 1.8
  percent. It reported conv 0 on 0.72.0; the warning now reaches a user
  (the review, N6).
- **frmtmb.eam's `wiener()` declares no `cdf_log`**, so it keeps the
  probability-scale path, its own interval workaround and its refusal
  of left or interval censoring with `trunc()`.
- Student-t tails at `nu = 1e12` hold 3.6e-9 relative, and a
  beta-binomial CDF at shapes (1e5, 1e5) 2e-10 to 3.8e-10 (`lgamma`
  cancellation): inputs that do not occur in practice (the review, re-
  check of fix round 1).
- `residuals(type = "osa")` stays refused on a censored discrete fit
  (its window would shift by one; no reference measures it).
  CLOSED in the round of 2026-11-13 (lane famend): residuals(type = "osa") reads a censored count on the window (lo, hi]; poisson, negbinomial, binomial and zero-inflated poisson match the exact randomized PIT to 1.5e-13 (dev/famend-osa.R).

### Filed by lane nb2dm (`dev/nb2dm-findings.md`, "To file", "Not done", "Defects found and not fixed"; its review)

#### Open - medium

- **`beta_binomial()` on binomial data stops with "false convergence"
  in 4 of 8 seeds** (the review's `runoff.txt`, seeds 3 to 6): the plain
  `lgamma` difference that `lgamma_shift_diff()` replaced for
  `dirichlet_multinomial()`. At `phi = 1e8` the K = 2
  dirichlet_multinomial agrees with `beta_binomial()` only to 4.22e-07,
  `beta_binomial()`'s own error.
- **The joint-density translator of the gated brms tests
  (`stan_pars_from_fit()`, `tests/testthat/helper-brms.R`) misreads
  uncorrelated per-category group terms**: `multinomial()` with
  `(1 | g)` fails check C by 8.04 log units with a gradient of 2.45, and
  `dirichlet_multinomial()` by 126.7 (seed 65), while `(1 | ID | g)`
  passes. The model is right: `frm_sample()` of the same model agrees
  with brms's posterior. Pre-existing for `multinomial()`.
  CLOSED in the round of 2026-11-13 (lane hygiene): a column name the pooled
  blocks repeat takes its dpar (`brms_block_qualify()`); test-nb2dm-brms.R
  checks both families.

#### Open - low

- **frmtmb.latent's `hmm()` refuses a `dirichlet_multinomial()` state
  distribution** with its "needs a 'mu' parameter" message: it names
  `multinomial` only. No brms counterpart.
- At the Poisson limit `negbinomial()` and `negbinomial2` can stop at
  different points (seed 4: log shape 16.83, log sigma -17.53; seed 6:
  false convergence against an SE warning). The objectives agree at
  mirrored points to every digit, gradients included
  (`dev/nb2dm-rev-mirror.R`): nlminb's path on a flat ridge.
  CLOSED in the round of 2026-11-13 (lane famend): fixed by lane boundfam at 0.82.0: both spellings name the limit, and their log-likelihoods agree to 1e-8 relative on 20 of 20 ulp-perturbed data sets (dev/famend-perturb.R).
- brms's `tests.posterior_epred.R` and `tests.stancode.R` call both
  families, and neither file is in the ported-suite ledgers.

### Filed by lane loodraws (`dev/loodraws-findings.md`, "Defects found, not fixed"; its review)

#### Open - medium

- **`posterior_epred()`, `posterior_linpred()` and `posterior_predict()`
  of multivariate draws with `resp = NULL` return the first response's
  S x N matrix**; brms returns S x N x nresp (frmtmb 4000 x 60, brms
  4000 x 60 x 2). The `loo_*()` functions build brms's layout
  themselves.
- **`posterior_linpred()` of draws of an ordinal model with a `cs()`
  term returns S x N**; brms returns one layer per threshold (bin-2 row
  `brmsfit-methods:523`: brms's third dimension is 3). `loo_linpred()`
  inherits it.

#### Open - low

- **`posterior_linpred.frmtmb_draws()` ignores an unknown argument**
  (`posterior_linpred(ds, junk = 1)` returns the matrix): it never calls
  `frm_check_dots()`, where `posterior_epred()` refuses.
CLOSED in the round of 2026-11-11 (lane sampfront): refused.
- **`fit$data` is NULL on draws**: a `frmtmb_draws` holds `stanfit`,
  `draws` and `fit`, so brms code that reads `fit$data` gets NULL in
  silence (bin-2 row `brmsfit-methods:469` holds hollowly on it).
- `log_lik()`, `posterior_*()` and `loo()` of draws take frmtmb's
  response spelling (`y_a`) only; the `loo_*()` functions and `psis()`
  take both, and `loo_R2()` and `bayes_R2()` brms's (`ya`) only.

### Filed by the release review (`dev/reviews/2026-10-21-release.md`, "Check after the fixes")

#### Open - low

- **The weights check misses some censored runaways.** The Laplace
  allowance of 1/2 per censored row errs toward letting a model through:
  an uncensored excess of 7.5 or 8 with 16 censored rows, and
  asym_laplace with 72 of 80 rows censored, still run away (with a
  false-convergence warning). The measured cost of a censored row is
  about 0.16. A tighter, proved allowance would close them.
  CLOSED in the round of 2026-11-11 (lane wcheck): one side costs 0.
- **A quadrature fit can stop at a false maximum on a runaway** (TMB's
  fixed Gauss-Kronrod nodes, `dev/upstream-bugs.md` TMB-3): gaussian
  `(1 | obs)` at an excess of 0.5 returns conv 0 while the exact
  likelihood keeps rising. The weights check refuses that case; other
  unbounded quadrature fits are not detected.
  CLOSED in the round of 2026-11-11 (lane quadseam): the one-block rule
  is taped again at the estimate until it is stationary
  (`quad_settle()`), and an unbounded fit the weights check does not
  reach (`mi()`, `se()`, a family outside its table) warns
  `frmtmb_quad_unsettled`; the gaussian `(1 | obs)` case is refused by
  the weights check.
- **Extension families are outside the weights check.** frmtmb.eam's
  `wiener()` and `rdm()` with `cens()`, weights 1.5 and `(1 | obs)` run
  away (logLik 1782.55 and 766.21) with warnings. Each extension would
  need its own table entry, proved per family (`dev/rel073-rev-fp.R`).

## Filed at the 0.74.0 release (2026-10-23)

Three lanes off 0.73.1, the first round under the core boundary rule
(`dev/round-20261023.md`, `dev/core-boundary.md`). What each lane, its
reviewer or the consolidation filed and did not fix, with the record to
read. Nothing was posted upstream.

### frmtmb.survival failed R CMD check --as-cran: FIXED at the release

- **`test-saved-fits.R` failed under R CMD check** (7 failures, the
  whole "not installed" arm; `Status: 1 ERROR, 1 NOTE`;
  `dev/rel074-check/survival-before/`). The test built a library stack
  without frmtmb.survival by dropping every library that holds it.
  Under R CMD check --as-cran the tests see one temporary library that
  holds the package and all its dependencies, then R's own
  (`dev/rel074-log/survival-check-probe.txt`), so the child process had
  no `generics` and could not load frmtmb. FIXED at the release, as a
  release fix the coordinator approved (`dev/rel074-release-fix.R`):
  both packages copy one helper, `helper-absent-package.R`, with the
  two stacks and frmtmb.spatial's probe; frmtmb.survival gained the
  "installed but unloadable" arm, which runs under R CMD check, and
  only the "not installed" arm skips there. Check after the fix:
  `Status: 1 NOTE` (V8), FAIL 0, SKIP 4, PASS 366
  (`dev/round-20261023.md`, "R CMD check --as-cran").
- Still open from it: a lane that writes a test that builds its own
  library stack runs R CMD check on the final test. The two copies of
  `helper-absent-package.R` have no check that they stay identical, as
  `helper-scale.R`'s copies have in `scale-helper-identical.yaml`.

### Stale text found at the consolidation

- `.github/workflows/check-frmtmb-learn.yaml` compares itself with "the
  spline job" twice (comments); frmtmb.spline's job is gone.

### brms spellings of `cox()`

- **brms's `bhaz()` addition term.** `time | bhaz(df = 6) ~ x` (with
  `knots =` and `Boundary.knots =`) is refused by name since 0.74.0,
  with a pointer to `cox(df =, degree =, intercept =)` in
  frmtmb.survival, but it is not accepted. frmtmb.survival could take
  `bhaz(df =, knots =, Boundary.knots =)` into `cox()` and refuse
  `bhaz(gr = )` by name, since frmtmb has no stratified baseline.
  Record: `dev/splitsurv-findings.md` ("Defects found, not fixed");
  `dev/reviews/2026-10-23-splitsurv.md`, finding 7.
- **`brms::cox(bhaz = list(df = 6))` passed to `frm()`** stops with
  "unused argument (bhaz = list(df = 6))", which names neither the
  frmtmb spelling (`cox(df = 6)`) nor a reason. Same records.

### Coefficient names

- **The coefficient of `exp(x)` is named `.frm_expx`; brms names it
  `expx`.** `fixef()` gives `Intercept, .frm_expx` and `variables()`
  `b_.frm_expx`, on 0.73.0 (rellib-r11) and on 0.74.0 alike. brms
  2.23.0's `standata()` has the columns `Intercept expx` and
  `default_prior()` the coef `expx`. The parser's placeholder for a
  special name (`sub_specials()`, `dev/rtmb-pitfalls.md` item 9) leaks
  into the brms names, probably for every function it rewrites this
  way. It breaks `set_prior(coef = "expx")` and `hypothesis()` on
  brms's spelling. Found by the spatial review
  (`dev/reviews/2026-10-23-spatial.md`, "A pre-existing name defect,
  outside this lane"); not caused by this round.

### The covariance-structure seam

Record: `dev/spatial-findings.md` ("What I did not do") and
`dev/reviews/2026-10-23-spatial.md`.

- frmtmb.sample's `draws_cov_fast()` keeps its own list of field
  structures. A registered field is correct there (the map falls back
  when it disagrees with `hyp_env_vals()`) but slower. A core reader
  export would close it.
- `rr()`'s factor-space expansion, `gp()` and `hsgp()` as specials, and
  the Student-t sharing of `us_t` and `diag_t` are not on the published
  entry shape.
- The weights check (`unbounded_full_rank_blocks`) fails open for a
  registered structure, and autoscale skips one without a message
  (the spatial review's table of consumers). Neither is wrong for the
  built-in structures.
- The refusal of `sar()` and `fcor()` says "The supported residual
  correlation terms are ar(), ma(), arma(), cosy(), unstr() and car()"
  (`R/parse.R`). `car()` is in frmtmb.spatial since 0.74.0, so the
  sentence should say so. Found at the consolidation.

### A saved fit that needs two extensions

- A fit with a family from one extension and a structure from another
  (`cox()` with a `car()` term) is refused at the first method that
  needs a missing package, by that package's name, and never with
  "could not find function" (`dev/rel074-saved-mixed.R`,
  `dev/rel074-log/saved-mixed.txt`). But the refusal names one missing
  package at a time: without both, `summary()` names frmtmb.survival
  and `print()` names frmtmb.spatial, and the user learns of the second
  only after installing the first. One message could name both. Found
  at the consolidation.

### Releases in lockstep

- frmtmb.latent 0.6.2 does not load with frmtmb 0.74.0: its `.onLoad()`
  registers `hmm()` rules that name the `mixture_mvn` feature, which
  core no longer has. The release is in lockstep (frmtmb has no
  existing users). From now on an extension can declare a feature that
  another package supplies with `expects =`, so a later move does not
  break an older extension's load. Record: `dev/mvnlatent-findings.md`
  section 6; `dev/reviews/2026-10-23-mvnlatent.md`, finding 5.
- frmtmb.sample suggests frmtmb.latent with no version. Its
  `test-simulators.R` block "mixture_mvn simulates its class
  covariances" fails, not skips, with a frmtmb.latent older than 0.7.0.

### mixture_mvn() and the latent tests

Record: `dev/mvnlatent-findings.md` section 7 and fix round 1;
`dev/reviews/2026-10-23-mvnlatent.md`, finding 11.

- The moved tests keep their absolute tolerances (`1e-5`, `1e-4`,
  `1e-10`, `0.3`), so that the move stayed verbatim. They should be
  ratios to a quantity the run measures (`dev/lane-rules.md`).
- frmtmb.latent's `test-prior-dpar.R` reaches three core internals
  (`frmtmb:::prior_design`, `resolve_priorlist`, `par_template_names`)
  through its `pd_reached()`, and the moved block depends on it too.
- `predict(newdata =)` refuses a `mixture_mvn()` fit with "its draws are
  structured (a hidden state sequence, a group-level latent class, or a
  correlated residual)" (`R/predict-brms.R`): none of the three is a
  multivariate normal mixture. Pre-existing.

### Smaller items from the splitsurv review

Record: `dev/reviews/2026-10-23-splitsurv.md`, finding 8.

- `set_prior("dirichlet(2)", class = "Intercept", dpar = "sigma")` is
  refused when it is written, while the same prior written
  `class = "sigma"` is refused at the fit. brms refuses neither.
- `print()` of a curve refuses `digits =` with the generic "has no
  argument" message. Users of data frames will try it; the message
  could name it.

## Filed at the 0.75.0 release (2026-10-24)

Four lanes off 18b536fc (frmtmb 0.74.0), merged onto 4fd134db
(`dev/round-20261024.md`). What each lane, its reviewer or the
consolidation filed and did not fix, with the record to read. Nothing
was posted upstream.

### The next round's first lane: the `mo()` coding defect

- **MAJOR. `mo()` of an integer that does not start at 0 has one
  simplex cell too many per unit of the minimum, so frmtmb fits another
  model than brms on 1..k scales.** brms 2.23.0 subtracts the minimum
  (`get_mo_values()`, brms `R/formula-sp.R` lines 603 to 627): values 1
  to 4 have `Jmo = 3`, `Xmo_1` in 0 to 3. frmtmb sizes the simplex
  from `max(x)` (`R/frame.R`, `D_mo <- max(codes)`), since 0.15.0
  (65fed080, 2026-08-31, the commit that added `mo()`), and refuses
  negative integers, which brms takes. Measured (the brmsnames review,
  `dev/review-brmsnames-mo.R` in the lane's tree, seed 5, n = 300):
  `mo(k0)` on 0 to 3 has logLik -427.181869 (df 5), Intercept 2.0834
  (SE 0.1138); `mo(k)` on 1 to 4 has the same logLik with df 6 and NaN
  standard errors; `mo(k2)` on 2 to 5 df 7, NaN. Point predictions
  agree (to 1e-6), but the ML coefficients are not identified, 3 of 4
  predictions lose their standard errors, and `frm_sample()` samples
  another model than brms with only ESS warnings (Intercept 0.912, sd
  1.330, against brms's 2.098, 0.117; a cell `simo_mok1[1]` with
  posterior mean 0.176 on a category no row is in; 2 chains, 1000
  iterations, seed 11). Likert items start at 1, so this is a wrong
  Bayesian model on the common input. The fix: subtract the minimum,
  store it for newdata as brms does (`attr(x, "min")`), and take
  negative integers. Record: `dev/brmsnames-1024-findings.md`,
  "Defects found and not fixed", item 1;
  `dev/reviews/2026-10-24-brmsnames.md`, finding 7. The user asked for
  this to be the next round's first lane.

### Default priors and pointwise likelihoods of residual terms

- **`ar()` and `cosy()` default priors are flat on the internal
  parameter.** frmtmb.sample's default for an `ar` or `cosy` coefficient
  is flat on its unconstrained parameter, where brms's is flat on the
  natural one (no Jacobian in `default_priors_for()`). `sar()` got
  brms's flat-on-its-interval default through the `bounds =` slot in
  this round, and core already has the logistic map and its Jacobian
  for `cosy` (`ac_trans_value()`, `ac_trans_logjac()`), so the fix is
  small. Record: `dev/sarfcor-findings.md`, "What needs the user";
  `dev/reviews/2026-10-24-sarfcor.md`, finding 2.
- **One `ar()` parameter has two prior slots.** `default_prior(y ~
  ar(time = t))` lists `class = "ar"` and `class = "theta", coef =
  "thetaac_1"`, the same parameter in two spellings;
  `validate_prior()` and `frm()` take a prior on each, and the fit
  applies both. brms has the `ar` row only. Pre-existing (0.74.0 does
  the same; the release review's `dev/review-rel075-log/ardouble.txt`,
  finding 3). The 0.75.0 release fixed it for `sar()`'s `lagsar` and
  `errorsar`, the parameters with `bounds` (`dev/rel075-release-fix.R`,
  item 3): their internal row is not listed and a prior on it is
  refused by the class's name. The same for `ar`, `ma`, `cosy` and
  `cortime` needs their positions within `thetaac`
  (`autocor_class_idx()`), and a test that `class = "theta"` still
  bounds an internal parameter where no class reaches it.
- **`log_lik()` for residual covariance terms.** brms gives the
  leave-one-out conditional density per row for `sar()`, `fcor()` and
  `ar(cov = TRUE)` (`log_lik_gaussian_lagsar()`,
  `log_lik_gaussian_time()`, after the loo vignette on non-factorized
  models); frmtmb refuses `log_lik()` for every residual covariance
  term (`ar(cov = TRUE)`, `cosy()`, `unstr()`, `fcor()`, `sar()`). The
  review's estimate of the cost: per draw `Q = K'K / sigma^2` with `K`
  the Jacobian of `whiten()`, `g = Q e`, `yloo = y - g / diag(Q)`,
  `sdloo = 1 / sqrt(diag(Q))`, and brms's `student_t_cov_factor()` for
  student; 80 to 120 lines in core plus frmtmb.sample's plumbing and
  tests. Seven bin-2 ported rows read it. Record:
  `dev/reviews/2026-10-24-sarfcor.md`, finding 12;
  `dev/sarfcor-findings.md`, A5.

### brms names: what the brmsnames lane found and left

Record: `dev/brmsnames-1024-findings.md`, "Defects found and not
fixed", items 2 to 6, and "What I did not do". None is a defect of the
names the lane changed.

- `s(exp(x))` is refused ("The model uses `exp(x)`, which is not a
  column of `data`"); brms fits it (`sexpx_1`, `sds_sexpx_1`). The
  smooth's frame variables are taken as names (`dpar_frame_rhs()`).
  CLOSED in the round of 2026-11-13 (lane parity2): s(exp(x)) fits (bs_sexpx_1, sds_sexpx_1); the frame evaluates a smooth's term as an expression.
- `conditional_effects()` picks other default effects than brms on
  `exp(x):z`, `t2(x, z)`, `mo(k):z`, `cs(x)`, `sigma ~ exp(z)`, `mi()`
  and multivariate models.
  CLOSED in the round of 2026-11-13 (lane parity2): default effects follow brms's get_all_effects() over every dpar and nlpar; names equal brms's on 11 formulas (cs() only in the per-category key).
- `ranef()` of a smooth-only model returns the smooth's penalized
  coefficients under the internal names `s(x).1`, ...; brms stops, and
  names them `s_sx_1[1]`, ... in `variables()`.
CLOSED in the round of 2026-11-11 (lane names): ranef() of a model with no group-level term stops in brms's words; smooth draws are s_<label>[i].
- `variables()` of an ML fit with `mo()` has no `simo_` entries; brms's
  has `simo_mok1[1]`, ..., and frmtmb.sample's draws have them.
CLOSED in the round of 2026-11-11 (lane names): variables() of an ML fit lists simo_ and hypothesis() reads it.
- The column order of `variables()` and of the draws is frmtmb's
  template order, not brms's (every centered intercept first, then
  response by response); recorded by the earlier lane
  (`dev/brmsnames-findings.md`, "Found and NOT fixed", item 1). The
  summaries follow brms since 0.75.0: `fixef()` of the fit and of the
  draws.
CLOSED in the round of 2026-11-11 (lane names): variables() and the draws' accessors follow brms's order; x$draws keeps the template order.
- The prior table's classes sort as brms's do since 0.75.0; `confint()`
  keeps frmtmb's internal parameter rows on purpose (brms has no
  `confint()` method).
- `y ~ mo(k) + mok` with a data column `mok`: frmtmb refuses the
  duplicate name, brms lists one `b mok` row (the review's
  `dev/review-brmsnames-mok.R`). frmtmb's refusal is the safer one.

### `bhaz()` and `cox()`

Record: `dev/bhaz-findings.md`, sections 4 and 7;
`dev/reviews/2026-10-24-bhaz.md`.

- `bhaz(gr = )`, brms's stratified baseline (one simplex per level), is
  refused by name. It needs a data path for an option term, one simplex
  per level in the simplex seam, `class = "sbhaz"` with `group =`, and
  frmtmb.sample's names and default (`sbhaz[<group>, k]`).
- `bhaz()` evaluates its arguments in the formula's environment and
  does not read `data2`; brms checks that a flag's variables are in
  `data` or `data2`, then evaluates the flag in the formula's
  environment, so a variable only in `data2` fails in brms too.
- The refusal of boundary knots that do not cover the data checks `y`
  only; an interval-censoring upper bound past the knots is clamped to
  the knot, as at 0.74.0 for `cens_y2` and truncation bounds, so "must
  cover every observed time" says less than it seems to (the review's
  "Cases the lane did not test").
  CLOSED in the round of 2026-11-11 (lane silent): the upper knot covers
  every upper bound the likelihood reads; `test-cox-bounds.R`.
- Without frmtmb.survival, `bhaz()` on any family says to load
  frmtmb.survival, and with it loaded the same call on gaussian is
  refused; `dec()` has the same shape with frmtmb.eam (review finding
  10, left by instruction).
- The generic `frm_compat()` rows of an addition term now describe a
  data term and an option term; no status changed
  (`dev/rel075-compat.R`).

### `sar()`, `fcor()` and the covariance-structure seam

Record: `dev/sarfcor-findings.md` (A6, B4, "What needs the user");
`dev/reviews/2026-10-24-sarfcor.md`.

- `rr()`'s factor-space expansion, `gp()`/`hsgp()` as specials and the
  Student-t sharing of `us_t`/`diag_t` are still not on the published
  entry shape: measured (41, 65 and 38 code lines; 3, 5 and 6 commits in
  five rounds), not ported, since each would change the tape of every
  fit that uses it.
- `sar()` refuses a matrix with complex eigenvalues beyond rounding (an
  asymmetric kNN graph, common in spdep). brms fails too; a general
  complex log-determinant (`log|1 - rho lambda|` over conjugate pairs)
  is cheap and not built.
  CLOSED in the round of 2026-11-11 (lane arspat): `sar()` takes a W with
  complex eigenvalues; each pair adds log|1 - rho lambda|^2, rho's interval
  from the real eigenvalues alone, as spatialreg reads it
  (dev/arspat-findings.md).
- `confint_varcorr()` gives rho a delta-method interval on the raw
  scale, so its upper end can pass `1 / max eigenvalue` near the bound.
- `sar()` with `mi()` or with `ar(cov = FALSE)`, and `newdata2`, are
  refused (brms fits the first two). A complete-graph W warns; its
  likelihood has no maximum with an intercept.
- brms 2.23.0 defects, now `dev/upstream-bugs.md` brms-37 to brms-39
  (complex eigenvalues of a row-standardized W; `sar()` with weights,
  se, cens or trunc writes code stanc rejects; `posterior_epred()`
  fails on every error SAR fit), plus brms-36 (interval-censored
  `cox()`, from the bhaz lane): not posted. The user decides.
- covr could not install frmtmb.spatial from inside an R process on
  this machine ("lazy loading failed", 13 attempts, the base commit's
  package too), while the review's single attempts succeeded; an R
  child here sometimes ends without its last line. Worth its own look.
  CLOSED in the round of 2026-11-13 (lane arspat2): not reproduced; covr 3.6.5 installed it 5 of 5 times and ran its tests (dev/arspat2-findings.md).

### The saved-fit refusal and its CI step

Record: `dev/smallfix-findings.md`, "Not done, and for the user".

- frmtmb.sample's `posterior_predict(newdata =)` refusal
  (`R/methods-draws.R`) keeps the old three-case text that core
  replaced; wording it per family needs `fam_sim_ctx()`, which is not
  exported.
- The skip gate on GitHub's runners is unverified: macOS's bash 3.2,
  the Windows `find`, and the pkgdown job's saved-fit step on the
  runner's library layout. The first push will show them.
- `recover_data.frmtmb_fit()` (`R/interop.R`) turns every error into
  emmeans's character refusal; `dev/smallfix-handlers.R` lists it on
  the merged build. FIXED at the release for the missing-package case:
  smallfix's head check there was raised inside emmeans's `try()`,
  which replaced it with "Perhaps a 'data' or 'params' argument is
  needed" (the release review, finding 1). The head check is removed;
  `emm_basis.frmtmb_fit()`, outside `try()`, refuses by the package's
  name, and `ref_grid()` and `emmeans()` are in the saved-fit test.
  Still open: an error raised inside `recover_data()` for another
  reason reaches the user as text, not as its class.
  CLOSED in the round of 2026-11-13 (lane refits): raised with its class when data are given; the rest is emmeans-1 (no value can carry it).
- The pkgdown deploy depends on the saved-fit step: a failure, or a
  runner killed during it, stops the site build (a choice, recorded in
  the workflow).

### Found at the consolidation

- **No single model holds `cox()` and `sar()`**: `sar()` takes a
  gaussian or student response, and `cox()` is refused in a
  multivariate fit ("Families with extra parameters ('cox') are not
  supported in multivariate fits yet"; `dev/rel075-mixed-probe.R`). The
  saved-fit refusal across three seams is tested with a family, a
  structure and a residual term from three absent packages in process,
  and with a real `car()` and `sar()` fit in child processes
  (`test-extension-home-mixed.R`).
- `test-guardrail1.R`'s block "a column named like an extension's
  special" checks the first home only (`car`) and drops its assertion
  without a word when frmtmb.spatial has registered it: 36 assertions
  with every extension loaded first, 37 otherwise (the release review,
  finding 7). No defect; it could check every home that is not
  registered.
  CLOSED in the round of 2026-11-13 (lane hygiene): the block checks every home,
  one assertion each, whatever an earlier file loaded.
- A merge rerun restores `NAMESPACE` and `man/` to the HEAD blob, so an
  install without roxygen after it builds the old exports; the release
  library is rebuilt in full (`dev/rel075-install.sh`) after every
  merge rerun.

### Closed at 0.75.0, from the 0.74.0 section above

- `bhaz()` is accepted with frmtmb.survival loaded, and
  `cox(bhaz = list(df = 6))` is refused with the spellings to use.
- The coefficient of `exp(x)` is `expx`, as in brms.
- frmtmb.sample reads `frmtmb_covstruct_info()` instead of its own list
  of field structures; the weights check reads each structure's
  `full_rank`; autoscale says which random slopes it did not rescale.
- The `sar()` refusal is gone (`sar()` is frmtmb.spatial's, `fcor()`
  core's), and the supported-terms sentence is built from the registry.
- A saved fit that needs two extensions names both in one refusal.
- `helper-absent-package.R` has three copies and its master, checked by
  `absent-helper-identical.yaml`.
- The `mixture_mvn()` tolerances are ratios; `test-prior-dpar.R` uses
  exported functions only; the `predict(newdata =)` refusal names the
  model's reason.
- `set_prior("dirichlet(2)", ...)` is refused at one point however it
  is written; `print()` of a curve takes `digits =`.

## Filed at the 0.76.0 release (2026-10-27)

Three lanes off 70476dc3 (frmtmb 0.75.0), merged onto 70476dc3
(`dev/round-20261027.md`). What each lane, its reviewer or the
consolidation filed and did not fix, with the record to read. Nothing
was posted upstream.

### The next round's first lane: brms's `sigma` under `ar/ma/arma(cov = TRUE)`

- **MAJOR (a reporting divergence). Under a first-order `cov = TRUE`
  `ar()`, `ma()` or `arma()`, frmtmb reports the MARGINAL sd as
  `sigma`, where brms's `sigma` is the innovation sd.** The model is the
  same; only the name differs, by a factor `c = sqrt(1 - ar^2)`,
  `1 / sqrt(1 + ma^2)` or `sqrt((1 - ar^2) / (1 + ma^2 + 2 ar ma))`.
  Measured by the acprior reviewer (`dev/review-acprior-r1-report.R` in
  the lane's tree, `r1-report.txt`; the AR(1) 0.9 data of
  `dev/acprior-agree.R`, seed 20261027): brms's posterior mean of
  `sigma` is 0.432; frmtmb gives `summary(fit)` 1.08,
  `VarCorr(fit)$residual__$sd` 1.078, `sigma(fit)` 1.078,
  `posterior_summary(ds)` and `summary(ds)` 1.158, the draws' `sigma`
  column 1.158, and `variables(ds)` lists `sigma`. brms's draws carried
  to the marginal sd give 1.149, and frmtmb's carried to the innovation
  sd give 0.4324. 0.76.0 reads every prior on class `sigma` at the
  innovation sd, as brms does, so the priors already agree; the
  reporters do not. A fix touches `summary()`, `VarCorr()`, `sigma()`,
  the draws and `variables()`, the predictions and `posterior_predict()`
  (which read sigma), the ML standard errors (a delta-method row in the
  new coordinates), `log_lik()` (whose conditional reads the marginal
  covariance; the 0.76.0 consolidation test "ar(cov = TRUE) under the
  default priors" in frmtmb.sample's `test-loglik-autocor.R` pins that
  reading), `hypothesis()` names, and the "Divergence from brms" in
  `?frmtmb-autocor`. A larger API change; frmtmb has no users, so it is
  allowed, in a lane of its own. Record: `dev/acprior-findings.md`, Fix
  round 2, item 3; `dev/reviews/2026-10-27-acprior.md`, Fix round 1
  check, item 2. The coordinator asked for this to be the next round's
  FIRST lane.
- **`sigma ~ x` under a first-order `cov = TRUE` term: brms's
  `Intercept_sigma` is the log innovation sd; frmtmb's default and user
  priors on the sigma intercept read the log marginal sd.** brms passes
  `sigma = exp(Intercept_sigma + ...)` to `normal_time_het_lpdf()` with
  the AR correlation divided by `1 - ar^2`
  (`dev/review-acprior-r2-brmssigx.R`, `r2-brmssigx.txt`). So a prior on
  `class = "Intercept", dpar = "sigma"` differs from brms's by a shift of
  `log c`; the slopes (`class = "b", dpar = "sigma"`) are the same in
  both. The default and a user prior read the same scale, so the
  sampling table still round-trips. The fix is small: read the density
  at `x + log c`, with no Jacobian term (a shift). Covers the DEFAULT
  and the USER prior both. `?set_prior` (Residual correlation) states
  the difference since 0.76.0. Record: `dev/reviews/2026-10-27-acprior.md`,
  Fix round 2 check, consolidation note 1.

### mo()

- **Two-category `mo()`.** brms 2.23.0 fits `mo(x)` on two values
  (`Jmo = 1`, codes 0 and 1, a simplex of one weight fixed at 1, a
  `simo mox1` row with `dirichlet(1)` in `default_prior()`); one value
  gives `Jmo = 0`. frmtmb refuses both ("mo() needs at least 3 ordered
  categories; mo(x) has 2"). A build needs a zero-length simplex through
  frame assembly, `mo_simplex()` and `mo_coords()` (`mo_sphere_basis(1)`
  calls `contr.helmert(1)`, which stops), `mo_search()`, the Dirichlet
  prior, `se_mo_gaps()`, `lp_delta_mo()`, and frmtmb.sample's softmax
  chart, its `dirichlet(1)` density and `draws_mo_cols()`. The values 1
  and 2, which 0.75.0 fitted with an unidentified extra cell, are
  refused since 0.76.0. Record: `dev/mocode-findings.md`, Fix round 1,
  item 7; `dev/reviews/2026-10-27-mocode.md`, finding 7.
- **`fixef()` and `variables()` of saved 0.75.0 `frm_sample()` draws**
  of an integer `mo()` variable that does not start at 0 are not
  refused; every computed quantity on such draws is. frmtmb.sample may
  not call `frmtmb:::mo_check_fit()` (guardrail 3), so the refusal needs
  a new exported seam, its docs and a test. Record:
  `dev/mocode-findings.md`, Fix round 2, Nits.
- **Gap-aware marginaleffects standard errors.** On a fit with a `mo()`
  category that no row has, every marginaleffects standard error is
  `NaN`, with one warning per fit, also at the observed categories;
  frmtmb's own routes give `NaN` only at the gap. marginaleffects forms
  `J V J'` itself, so no covariance can be `NaN` only where a gap code
  loads. A later improvement: pass the identified reparametrization (the
  observed categories' cumulative steps) through `get_coef()` on a gap
  fit. Record: `dev/reviews/2026-10-27-mocode.md`, Fix round 2 check,
  item 2.
- **`predictions(re_formula =)` through marginaleffects** is refused by
  marginaleffects ("not known to be supported ... re_formula"); not a
  `mo()` matter, pre-existing. Record: the same review, item 1.
- emmeans refuses a `mo()` variable held at its mean, as brms does.
  Holding it at `round(median())` instead is a one-line change in
  `emm_check_mo_grid()` if the user prefers convenience (a user
  decision). Record: `dev/mocode-findings.md`, "What needs the user
  after fix round 1".
- `attr(x, "min")` is not read; brms reads it for new data (brms-40,
  `dev/upstream-bugs.md`, is brms's own inconsistency there). Record:
  `dev/mocode-findings.md`, "Where frmtmb still differs from brms".
  CLOSED in the round of 2026-11-13 (lane parity2): attr(x, "min") of an integer mo() variable sets the lowest category at the fit (brms's Jmo = 4 on 1..4 with min 0); new data are coded from it.
- `variables()` of an ML fit has no `simo_` entries (filed at 0.75.0,
  still open).
CLOSED in the round of 2026-11-11 (lane names): as 3846.

### Residual correlation priors

- **The random-effect and `rescor` double prior slot.** Class `sd` or
  `cor` and `class = "theta", coef = "theta_k"`, and `class = "rescor"`
  and `theta thetar_1`, are two spellings of one parameter. Measured by
  the acprior reviewer (`dev/review-acprior-re.R`, block `(1 + x + z |
  g)`): in `frm()`, `cor lkj(2)` then `theta theta_4 normal(0, 1)`
  leaves only the theta entry on position 4, and the LKJ on theta_5
  and theta_6 is gone; in `frm_sample()` one `theta theta_4` prior
  retires the default `lkj(1)` on all three correlations (a changed
  sampled density), and `sd` with `coef = "x"` plus `theta theta_2`
  drops the sd spec with no message. A filter in `prior_table()` and a
  refusal map in the theta branch of `resolve_priorlist()`, about 40 to
  60 lines in `R/priors.R`, plus tests; the registered covariance
  structures' parameters, which only class theta reaches, keep the
  spelling. It removes the box on a single RE correlation, which brms
  does not have, and flips the ported divergences `priors:5` and
  `priors:123`: a USER DECISION. Record: `dev/acprior-findings.md`,
  "Not done, and why"; `dev/reviews/2026-10-27-acprior.md`, "The same
  double slot elsewhere".
- The sampling table prints `uniform(-1, 1)` for `ar` and `ma` where
  brms prints `(flat)` with `lb`/`ub` (as `sar()`'s row did at 0.75.0).
- frmtmb.sample's `prior = "flat"` still means flat on the internal
  parameter, so for `ar` it is the old `(1 - rho^2)^(-3/2)`: the
  documented meaning of the opt-out.

### log_lik() of residual covariance terms

- **`frm()` gives no message for an interior time gap** under `ar()`,
  `ma()` or `arma()`: `autocor_warn_gaps()` warns only on
  non-consecutive GLOBAL levels, so a ported brms script fits the
  by-level model where brms fits the by-position one. Pre-existing.
  Record: `dev/loglik-findings.md`, Fix round 1, "Not done".
  CLOSED in the round of 2026-11-11 (lane arspat): a message of class
  `frmtmb_autocor_gap`; the levels reading is kept, a question for the user in
  dev/arspat-findings.md.
- **brms accepts `se()` and `mi()` beside `ar(cov = TRUE)`**, where
  frmtmb refuses them. Pre-existing. Record: the same.
  CLOSED in the round of 2026-11-11 (lane arspat): `se(sigma = TRUE)` and
  `mi()` beside the covariance form fit as in brms; L1 to 1.1e-13 and 1.7e-13
  (dev/arspat-findings.md).
- **The Jacobian check is literal.** `frmtmb_register_autocor(jacobian
  =)` is checked against the map entry by entry, so a slot that returns
  `O K` for an orthogonal `O`, with the same `K'K`, is refused although
  the precision it gives is right. Record: `dev/reviews/2026-10-27-loglik.md`,
  Fix round 2 check, "Still open".
  CLOSED in the round of 2026-11-11 (lane arspat): a slot giving O K is
  accepted by its Gram matrix and read through K'K e (`jacobian_rotated`).
- **Optional: a documented option for the dense-fallback threshold**
  (`getOption("frmtmb.autocor_dense_max", 1000L)`, named in "The
  Jacobian"), which would also let frmtmb.spatial's `test-sar.R` set it
  instead of reading `frmtmb:::autocor_loo_dense_max`. Record: the same
  review, Fix round 2 check, item 2.
  CLOSED in the round of 2026-11-11 (lane arspat):
  `options(frmtmb.autocor_dense_max = )`; frmtmb.spatial's test sets it to 60.
- `fcor()` allocates two `n x n` matrices per draw. Record:
  `dev/loglik-findings.md`, "Open items and defects".
  CLOSED in the round of 2026-11-11 (lane arspat): fcor() reads diag(M^-1) from
  the block: peak 34.5 Mb to 0.2 Mb and 4.0x faster per draw at n = 1500
  (dev/arspat-fcor-cost.R).

### Found by the consolidation

- **marginaleffects' `vcov =` matrix is not read for a frmtmb fit.**
  `get_vcov.frmtmb_fit(model, ...)` returns `interop_vcov(model)` and
  ignores the argument, so a user's robust or clustered covariance is
  dropped without a message. Measured (`dev/rel076-me-vcov.R`, seed 1,
  `y ~ x` on 80 rows): `predictions(fit, vcov = 2 * get_vcov(fit))`
  gives the standard errors of `predictions(fit)`, ratio 1, 1, 1, where
  the `lm()` control gives 1.414214; the same on rellib-r13 and
  rellib-r14 (`dev/rel076-log/me-vcov-rellib-r1[34].txt`), so it is
  pre-existing. Either read a matrix given, or refuse it.
- RESOLVED, not a defect (the 0.76.0 release review, finding 2):
  **draws under the sampling table passed back as `prior =` are not
  the defaults' draws.** The two prior stacks sum their terms in
  another order: evaluated right after each run, the log densities
  differ at 9 of 500 points by one ulp (1.4e-14), the gradients at none,
  and the warmup paths part at iteration 14 (`dev/review-rel076-trip.R`).
  The consolidation's first comparison, bitwise equal at 800 points,
  was invalid: tmbstan holds the objective in a process-global pointer
  (`dev/rtmb-pitfalls.md` item 23). Kept here as a record; nothing to
  do.
- **The ported block "update has reasonable outputs" now stops at its
  refits.** Its newdata hold `Exp = 4` on every row, so since 0.76.0
  `mo(Exp)` has one category and both refits (setup lines 921 and 935)
  are refused. `brmsfit-methods:924` is a divergence by policy for that
  reason; `:923`, `:927` and `:937` keep their outcome and class
  (divergence) but no longer reach what their reasons describe
  (frmtmb's class name; the `data =` spelling). A later pass could port
  the block with a non-constant `Exp` as an adapted input, so the three
  reasons are observed again. Record: `dev/round-20261027.md`, "The
  ported brms suite".
- `dev/brmsport-bin2-survey.tsv` keeps its hand-written gap note
  ("frmtmb has no sar term; frm() refuses it") on the 13 `sar()` and
  `fcor()` rows the 0.76.0 round ported; the ledger's reason overrides
  it, but the survey reads wrong.
  CLOSED in the round of 2026-11-13 (lane hygiene): the survey generator no
  longer gives the 13 ported rows the gap note.
- In a multivariate model where only one response has a residual
  covariance term, the `log_lik(newdata =)` refusal says
  `posterior_predict(newdata =)` is "refused for this model too", but
  `posterior_predict(newdata =, resp =)` on the other response works.
  `draws_pp_structured()` should take `resp`. Found by the release
  review's short check.
- In `extensions/frmtmb.sample/R/methods-draws.R`, the doc comment of
  `draws_pp_structured()` sits between `draws_refuse_newdata()`'s comment
  and its function. Both are `@noRd`; move the block.

## Filed in the round opened 2026-10-27, after 0.76.0

### Lane sigmainn (`dev/sigmainn-findings.md`; review `dev/reviews/2026-10-27-sigmainn.md`)

- **PARITY GAP: `se()` beside a `cov = TRUE` `ar()`, `ma()` or
  `arma()`.** brms 2.23.0 fits `y | se(s, sigma = TRUE) ~ x + ar(t, g,
  cov = TRUE)` with `normal_time_hom_se_lpdf()` (and the `_het_` and
  `_flex_` versions), adding `se^2` to the diagonal of each group's
  covariance; frmtmb refuses it ("se() cannot be combined with a
  residual correlation term"). Measured by the reviewer
  (`dev/review-sigmainn-se.R`, `se.txt`). The ported rows `log_lik:130`,
  `:133`, `posterior_predict:93` and `:97` exercise brms's se covariance
  as written, and pass only on an adapted input that drops `se`. A fix
  adds `diag(se^2)` to `D R D` in the objective, the simulator and the
  pointwise conditional, and lifts the refusal for `cov = TRUE`. The
  compat row and `?frmtmb-autocor` ("Divergence from brms") state the
  gap. Not checked: `mi()` beside `cov = TRUE`, which the 0.76.0 loglik
  lane noted brms accepts too.
  CLOSED in the round of 2026-11-11 (lane arspat): fits, `D R D + diag(se^2)`
  per group; objective, draws and pointwise log-density
  (dev/arspat-findings.md).
- **Saved 0.76.0 draws** of a model with one of these terms report the
  old marginal sd as `sigma` in `summary()`, `posterior_summary()`,
  `as.matrix()` and `variables()`; only the computed quantities
  (`log_lik()`, `posterior_predict()`, `loo()`) refuse. A refusal
  needs an exported seam for frmtmb.sample, as the `mo()` item of the
  0.76.0 section does; one seam could serve both.

## Filed at the 0.77.0 release (2026-10-28)

Four lanes off 435e7ce6 (frmtmb 0.76.0), merged onto 435e7ce6
(`dev/round-20261028.md`). What each lane, its reviewer or the
consolidation filed and did not fix, with the record to read. Nothing
was posted upstream. The two items of the section above (the `se()`
parity gap and saved 0.76.0 draws) stand.

### Defects found, not fixed

- **MAJOR. frmtmb.sample's `posterior_predict()` of `set_rescor(TRUE)`
  draws draws the responses independently, and without `resp` returns
  one response.** Seed 3, 300 rows, residual correlation 0.8:
  `posterior_predict(ds)` is 300 x 300, one response; the
  cross-response draw correlations at rows 1 to 5 are -0.052, -0.040,
  -0.005, 0.082 and 0.026, where core's `predict()` gives 0.795 to
  0.861. `log_lik(ds)` is exact (1.6e-15). The same on rellib-r14.
  Repro: `dev/review-mointerop-rescorpp.R` (copied from the mointerop
  tree with `dev/review-mointerop-common.R`, which it sources by the
  lane tree's path); review `dev/reviews/2026-10-27-mointerop.md`,
  finding 8 and "The rescor record". The ported rows
  `posterior_predict:69` and `:72` pass through core's `predict()` and
  say nothing about this path (their ledger note).
- **`predictions()` on a multivariate fit without `resp` returns the
  first response only.** Seed 3, 200 rows, `mvbf(y1 ~ x, y2 ~ x)`: 3
  rows equal to `fitted()`'s `y1`, no `group` column, no `y2`. It should
  return every response keyed by `group`, as for a categorical outcome,
  or refuse without `resp`. Pre-existing (rellib-r14 the same).
  Review `dev/reviews/2026-10-27-mointerop.md`, short check S3
  (`dev/review-mointerop-mv.R`).
- **`frm_sample(formula, family = gen_extreme_value())` fails** with
  "frm_linpred() needs a fitted model"; the route from a fit works.
  Pre-existing (rellib-r14 too). Review
  `dev/reviews/2026-10-27-priordraws.md`, new finding 13
  (`dev/review-priordraws-gevbase.R`).
CLOSED in the round of 2026-11-11 (lane sampfront): with 3215.
- **`default_prior()` fails on `rr()`**: `y ~ x + rr(0 + tf | g, d = 1)`
  stops with "arguments imply differing number of rows: 1, 0", on both
  arms. Review `dev/reviews/2026-10-27-reslot.md`, finding 6
  (`dev/review-reslot-p3b.R`).
  CLOSED in the round of 2026-11-13 (lane parity2): default_prior() lists an rr() model (no sd row for the block).
- **`fitted()` gives `Est.Error` 0, not `NaN`, at an empty category**
  of the degenerate `(mo(x) | g)` gap fit (seed 23), both arms.
  `dev/mointerop-findings.md`, fix round 1, "Pre-existing".
- **`drop1()` omits `mo()` terms**, both arms, also on a 4-category
  fit. Same record.
  CLOSED in the round of 2026-11-11 (lane silent): `drop1()` and `add1()`
  read the whole formula; `tests/testthat/test-drop1-specials.R`.
- **`predict()` of a gap fit draws at the estimates alone** (the
  parameter uncertainty is dropped), both arms. Same record.
- **The marginaleffects `re_formula` warning (upstream).**
  marginaleffects 1.0.0 warns that `re_formula`, `allow_new_levels`,
  `dpar` and `resp` are "not known to be supported" for a `frmtmb_fit`,
  because it keeps a fixed list of known arguments per class; they work.
  A feature request (a way for a package to declare its prediction
  arguments) would remove it. Not posted. `dev/mointerop-findings.md`,
  "Defects found, not fixed", 1.
- **`frm_sample()`'s default-prior message prints `b (flat), as brms
  leaves slopes`** when the call gives class `"b"` a prior; the prior
  applies, the line is wrong. Pre-existing (`dev/priordraws-disclosure.R`,
  `dev/priordraws-findings.md`, section 8).
  CLOSED in the round of 2026-11-11 (lane priortab): the line reads "(flat) where your prior sets none".
- **The sampling table shows `lb` NA on `sd` and `sigma` rows**, where
  brms's `default_prior()` shows 0, on both routes. `dev/reslot-findings.md`,
  "Not done, and why".
  CLOSED in the round of 2026-11-11 (lane priortab): `sd` class rows `lb = 0`, `sigma` 0, as brms.
- **`vignettes/brms-migration.Rmd`, the paragraph on prior classes**,
  still says `sdgp` and `lscale` are refused by name and that a `coef`
  on an `sd` row is refused; both have been wrong since 0.72.0 or
  earlier. Same record.
- **`summary()` and `variables()` of saved 0.76.0 draws are not
  refused** for a model with a `cov = TRUE` `ar()`, `ma()` or `arma()`
  (the old marginal sd is reported as `sigma`); only the computed
  quantities refuse. The section above has the item and the seam it
  needs.
- **`confint(parm = "x")` is refused on a saved `ar(cov = TRUE)`
  fit**, though a Wald interval for a mean coefficient does not read
  sigma. Consistent with NEWS. Review `dev/reviews/2026-10-27-sigmainn.md`,
  short check S2: check `parm`, or leave it.
  CLOSED in the round of 2026-11-13 (lane refits): confint() refuses only sigma's coefficients and method boot.
- **The plain-data-frame mark of the 0.77.0 release fix R1 can refuse
  an intended `(flat)`.** `as.brmsprior()` of a data frame that holds
  frmtmb's printed `(flat)` (after the release review, on any row,
  whatever its `source` column says) is marked, and frm_sample()
  refuses it where a `(flat)` row replaces one of brms's proper
  defaults. Each of these is refused, with the message, where a brms
  user may have meant brms's `(flat)` (the release review, finding 8,
  `dev/review-rel077-b-run/r1-route.txt`, lines 57 to 63):
  `as.brmsprior(as.data.frame(<route = "sample" table>)) +
  set_prior("", class = "sigma")`; the same coerced table with
  `source = "user"` on the edited row; a coerced sample-route table
  edited to `""` on `sd`; and a data frame built by hand with `(flat)`
  on sigma. The message says to pass only the specifications you set.
  The cure is a route that survives `as.data.frame()`, which
  `test-get-prior-route.R` ("coercion drops the class and the label
  together") rules out today. `dev/round-20261028.md`, "Release fixes",
  R1 and F1.
  CLOSED in the round of 2026-11-11 (lane priortab): "" rows read, "(flat)" rows refused.
- **`frm()` refuses `pe[, "prior", drop = FALSE]` with the wrong
  cause.** A one-column selection of an edited fit-route table keeps
  its route since release fix F1, and `frm()` then stops with
  "Duplicated prior specifications are not allowed: 'b' is given 10
  times": with only the `prior` column every row reads as class `b`.
  0.76.0 fitted it (the column selection dropped the route and the
  class, and the plain rows read the same way). A one-column table
  names no slot, so a refusal that says so would be right. Release
  review, short check of release fix 2, S3
  (`dev/review-rel077-c-run/fix2-r15.txt`, seed 11).
  CLOSED in the round of 2026-11-11 (lane priortab): refused for the dropped slot columns.
- **`default_prior() + set_prior()` and `set_prior() + default_prior()`
  fail** in R's `Ops` dispatch ("Incompatible methods" between
  `Ops.data.frame` and `+.frmtmb_priorlist`, then "non-numeric argument
  to binary operator"), on 0.76.0 too; brms 2.23.0's `+` combines them.
  `c()` takes the table in either order since the release review
  (finding 3). Release review, `dev/review-rel077-b-run/r1c-rellib-r15.txt`.
  CLOSED in the round of 2026-11-11 (lane priortab): `+` combines a table and set_prior(), either order.
- **PARITY GAP: a cluster sandwich over the series of a residual
  correlation term.** Under `ar(time = t, gr = h, cov = TRUE)`,
  marginaleffects' `vcov = ~ h` is refused by `vcov_cluster()` with
  every other sandwich spelling ("does not support the residual
  correlation term ... Use frm_bootstrap()"). The scores do factor by
  series there, so `~ <the ar group>` (or a grouping that nests it)
  has a valid cluster sandwich. Release review, finding 2
  (`dev/review-rel077-b-run/x3.R`, `x3.txt`).
  CLOSED in the round of 2026-11-11 (lane arspat): `vcov_cluster()` and `vcov =
  ~ g` work when every series lies in one cluster; a split series is refused.
- **A residual-correlation term of order 2 or 3 under `prior = "flat"`**:
  `prior_summary()` prints `ar` as `uniform(-2, 2)` or `uniform(-3, 3)`
  with no bounds, not as `(flat)`. The round trip gives identical draws,
  and brms has no such model. Release review, finding 8
  (`dev/review-rel077-b-run/x1.txt`, line 52).
- **Release fix R2's message**: it reads "a list of 1 set_prior()
  specifications" for `list(sp1)` and still suggests `sp1 + sp2` there;
  `list("flat")` and `list()` get the generic message. Release review,
  finding 8 (`s1r2-rellib-r15.txt`).
  CLOSED in the round of 2026-11-11 (lane priortab): `list(sp1)`, `list()`, `list("flat")` named.
- **`frm(prior = "flat")` is refused with the generic message**, where
  `frm_sample()` takes the string; a pointer to `frm()`'s
  maximum-likelihood default would help. Pre-existing. Release review,
  finding 8 (`s1r2-rellib-r15.txt`, line 24).
  CLOSED in the round of 2026-11-11 (lane priortab): the refusal points at frm_sample() and ML.
- **`predictions(newdata =)` on an `ar(cov = FALSE)` fit stops behind
  marginaleffects' generic message** ("newdata repeats a time within a
  group"), on rellib-r14 too; and the `"HAC"` refusal says a frmtmb fit
  "does not carry" a time order, but an `ar()` fit does. Release review,
  finding 8 (`x4.txt`).
  CLOSED in the round of 2026-11-11 (lane arspat): `get_predict()` predicts
  marginaleffects' padding rows apart under cov = FALSE; the HAC refusal names
  the within-group order and `~ g`.
- **The bin-2 adapters find brms's suite through `../../brms-suite`**
  when `FRMTMB_PORT_ROOT` is unset: a stage folder at another depth
  then fails `distributions:446`, `:479`, `:527` and `:549` with "object
  'ndraws_vec' not found". With the variable set, as
  `dev/brmsport-bin2-all.sh` sets it, the file passes 92. Release
  review, finding 8.
  CLOSED in the round of 2026-11-13 (lane hygiene): the adapters find
  dev/brms-suite above the run's directory, or name FRMTMB_PORT_ROOT.
- **`check-frmtmb-sample.yaml` calls the skip gate with no allow-list**
  and its install steps name no r-universe repository, yet RTMBode
  arrives in CI (run 40182637732). If it stops arriving,
  `test-compat-preflight.R:336` skips and the gate fails the job.
  Pre-existing; the same cause as the local skip-gate failure. Release
  review, finding 8.
- **The record `dev/round-20261028.md` was the one changed file stored
  LF** (every other is CRLF; harmless with `core.autocrlf=true`).
  Release review, finding 8.
- **Optimizer precision on `mo()` fits**, pre-existing:
  `frm(y ~ mo(x) + z)` on two values stops at "relative convergence (4)"
  about 2.5e-6 relative from `lm()`'s coefficients, where
  `frm(y ~ I(x - 1) + z)` reaches them; `newton_polish()` does not move
  it. Statistically nil (1e-5 standard errors). `dev/mointerop-findings.md`,
  "Defects found, not fixed", 2 (`dev/mointerop-twofit.R`).

### Not done, with the reason

- **brms's `meanme` and `sdme` prior classes** (a user question): brms
  needs proper priors there for `sample_prior = "only"` on an `me()`
  model; frmtmb has no prior slot for them, so `"only"` refuses `me()`
  models naming the two classes. The change touches `set_prior()`'s
  class lists, the prior table, the resolver, the brmsprior translation
  and frm_sample()'s defaults, all in `R/priors.R`. Decide whether to
  add them. `dev/priordraws-findings.md`, section 14, item 5.
- **Prior draws for `gp()` terms.** brms 2.23.0 names them
  `prior_sdgp` and `prior_lscale__1_gpx` by an accident of its renaming,
  and a second gp term would give duplicate names. Not emulated; no
  column. `dev/priordraws-findings.md`, section 8.
- **`car()`'s dependence parameter is flat on its logit** under the
  defaults and `prior = "flat"`, not brms's `(flat)` on (0, 1): it
  needs a seam slot for a registered structure's (flat) chart. Under
  `prior = "flat"` such a posterior is improper. Documented in
  `?frm_sample` and NEWS. `dev/reslot-findings.md`; review
  `dev/reviews/2026-10-27-reslot.md`, finding 5.
- **Two random-effect terms on one grouping factor** with different
  ids (`(1 | g) + (0 + x | g)`) get one `prior_sd_g` statement here;
  brms makes one per id, both named `prior_sd_g`. `dev/priordraws-findings.md`,
  section 8.
- **`prior_samples()` is not defined in frmtmb.sample**; brms's
  deprecated `prior_samples()` reaches `prior_draws()` while brms is
  loaded. Same record.
CLOSED in the round of 2026-11-11 (lane sampfront): defined.
- **`variables()` of an ML fit lacks `simo_` entries**: the hypothesis
  layout would need the simplex and its delta-method rows.
  `brmsfit-methods:978` stays a divergence anyway. `dev/mointerop-findings.md`,
  section 7.
CLOSED in the round of 2026-11-11 (lane names): as 3846; hyp_par_cov() carries the simplex coordinates.
- **The ported helper `brms_shim_update()` drops `sample_prior`** with
  the sampling arguments, so a ported `update(fit, sample_prior = )` row
  would not reach it. No such row is ported. `dev/priordraws-findings.md`,
  section 8.
- **`dev/brmsport-bin2-survey.tsv` still carries "not ported (cost)"**
  for the four rescor rows; the ledger's run overrides it. Same as the
  0.76.0 survey note on `sar()`. `dev/mointerop-findings.md`, "Defects
  found, not fixed", 3.

## Filed by the exact-gp round (2026-11-03)

- The SE check's outer Hessian on a gaussian exact field could come from the marginal's
  tape: 0.87 s against 11.3 s at 500 positions, the same SEs to every printed digit, about 2
  times the base's cost overall against 3 now (`dev/review-ncgp-r2-prof.R`). It touches the
  SE check's tiers, so it is not built.
- `avg_slopes()`'s standard error on a gaussian exact field reads 1e-8 to 1e-6 where
  `frm_curve_deriv()` reads 0.1 (`dev/review-ncgp-readers-show2.R`), and NA on
  `gr = FALSE`, anisotropic and `cmc = FALSE`. Wrong on 0.78.0 too (3e-7 to 4e-6);
  the Poisson row is right on both. Not fixed.

## Filed at the 0.78.0 release (2026-10-29)

Three lanes off ac4906bd (frmtmb 0.77.0 plus one test fix), merged onto
ac4906bd (`dev/round-20261029.md`). What each lane, its reviewer or the
consolidation filed and did not fix, with the record to read. Nothing
was posted upstream (brms-43 and brms-44 are in `dev/upstream-bugs.md`,
not reported).

**Closed by this release**: the MAJOR item of the 0.77.0 section,
frmtmb.sample's `posterior_predict()` of `set_rescor(TRUE)` draws, which
drew the responses independently and returned one response without
`resp`. It now draws them jointly through core's `predict_rescor_draw()`
(`dev/rescorpp-findings.md`; review `dev/reviews/2026-10-28-rescorpp.md`).
The ledger notes of `posterior_predict:69` and `:72` say so.

### The equivalence survey's defects (`dev/equiv-findings.md`, section 4)

The survey measured 172 feature pairs against brms 2.23.0 (headline
83.6 percent, Wald [78.2, 89.0], reach-weighted). Its defects, each with
a repro script, seed and brms comparison; none is fixed in 0.78.0.

- **MAJOR. D1, silent: `nl = TRUE` with an ordinal family drops the
  nonlinear body.** cumulative, sratio, cratio, acat and
  hurdle_cumulative: frm() fits the thresholds alone, without a word. On
  p049's data the logLik is -267.12, the intercept-only fit, against
  -255.52 for the same predictor written linearly and for brms's
  maximum. The compat table says nl x every ordinal family is refused,
  and frm() does not refuse. Repro `dev/equiv-repro-thresnl.R` (seed
  49); `dev/equiv-nl-sweep.R` (seed 20261029) adds hurdle_cumulative.
  Refuse it, or honor the body.
- **D2, loud: brms's `class = "sds"` prior on a smooth is refused**
  (p043). frmtmb's own spelling, `class = "sd"` with `group = "s(x)"`,
  is an L1 identity with brms's `sds` prior (constant -0.667 at three
  points, gradient 1.6e-13; `dev/equiv-variant.R` with
  `dev/equiv-variant-d2.R`). Fix: alias `"sds"` to that spelling.
- **D3, loud: `importance =` stops with "did not converge"** on the
  models it exists for (p124 binomial, a works row; p069
  `(1 + x | g)` poisson). binomial, 10 groups of 20: `importance = 200`
  and `512` stop ("the corrected negative log-likelihood ROSE"), 1000
  fits. `dev/equiv-repro-importance.R`, seeds 124 and 69.
- **MAJOR. D4, silent: `frm_curve()` and `frm_linpred(type = "link")`
  drop the `cs()` offsets** (p013). They return the shared eta; brms's
  `posterior_linpred()` at the same values returns eta plus the
  per-threshold offset, and frmtmb's own `fitted(scale = "linear")`
  already matches brms digit for digit. `dev/equiv-repro-cscurve.R`,
  seed 13.
- **D5, loud: `mm()` with an `|ID|` key, and `mm(cov = A)`, are
  refused** (p070, p087); brms 2.23.0 builds and compiles both
  (`dev/equiv-repro-refusals.R`). The reasons live only in compat notes,
  and the sampled rows also say conditional, so the rows are wrong too.
- **D6, loud: `arma(cov = TRUE)` on a poisson response is refused**
  (p167); brms builds the latent-residual model. The same refusal
  probably covers every autocor term on every family but gaussian and
  student; only this pair was measured.
- **D7, loud: `bf(..., nl = TRUE, autocor = ~ fcor(M))` is refused**
  (p158), brms's spelling, which builds and compiles.
- **D8, loud: an `mi()` response under von_mises is refused** (p169).
  NEWS 0.16.0 states the limit without a reason.
- **frm()'s default starts fail for a nonlinear coefficient under
  Gamma's and inverse.gaussian's default links.** A nonlinear
  coefficient starts at 0, where the inverse link and 1/mu^2 are
  undefined: `frm(bf(y ~ b0 + b1 * x, b0 + b1 ~ 1, nl = TRUE), family =
  Gamma())` stops with "The nonlinear fit failed from its default
  starting values (NA/NaN gradient evaluation)", where the linear fit
  succeeds. From starts that keep mu positive the nl maximum equals the
  linear one (`dev/equiv-data/nl-sweep.tsv`; review short check 2,
  seeds 5101 and 5102). frm() has the data to start the body at the
  mean.
- **The exact `gp()` gap.** On the exact gp() pairs (p022, p023, p094,
  p109) the L1 joint differs from brms's by 94 to 1127 nats. Matching
  frmtmb's nugget to brms's size removes about 11 of p094's 94 nats; the
  remaining gap of about 83 nats (-83.81 at a nugget of 1e-9, -83.74 at
  1e-12) is unexplained. `dev/equiv-gp-gap.R` cannot attribute it in
  double precision (92 of 196 correlation eigenvalues below 1e-6). A
  candidate in the instrument's translator or in the model; the four
  pairs are scored cannot measure. CLOSED in the round of 2026-10-29: the
  translator read the positions in the wrong order
  (`dev/gpgap-findings.md`). Left open: non-centering `frm()`'s exact gp() at a
  relative 1e-12, a round of its own for the user to decide; frm() warns until
  then (class `frmtmb_gp_nugget`).
- **frm_sample()'s drawn exact field at low noise needs long chains.** Filed by the same
  round. With the factor in farthest-first order it mixes as brms's does, not better: at
  true sigma 1e-3, 15 rows, 4 chains of 12000, Rhat on sigma 1.025 and on sdgp 1.069 in
  3474 s (brms: 1.031 and 1.154 in 3189 s); at 40 rows, 4 chains of 3000, 1.072 and 1.144
  in 3550 s. Neither reaches 1.01. Over sorted positions it read 2.46 after 14347 s; the
  order was the cause (`dev/gpgap-findings.md`, section 10). `laplace = TRUE` reads the
  target at Rhat 1.001 for the outer parameters and refuses the field's readers. A sampler
  that keeps the field and mixes at this noise is open.
- **`gp(x, k = )` with too small a k says nothing.** Filed by the same round. On
  `sin(8 * x)` over 0 to 6 at noise 1e-3, k = 30 has a top basis frequency of 6.5,
  below the signal, so the fit reads sigma 720 times high with convergence 0. It is
  the approximation and not the optimizer: from the scales of k = 60 the k = 30
  tape returns to the same maximum (`dev/gpgap-kstart.R`). A check of the fit's
  length scale against the top frequency would make it loud; brms has none.
- **An exact gp() field does not name its positions.** Filed by the same round.
  `frm_sample()`'s `b[i]` and the `ranef()` levels `gp(x).1` hold the field in
  sorted order, and neither name carries the position. `?"frmtmb-gp"` says so. The
  fix touches the block's `cnms`, which every reader of the labels shares, so it
  is not this round's.
- **The 53 compat-row proposals** of the survey, NOT applied:
  `dev/equiv-data/compat-proposals.tsv` (id, pair, current status,
  proposal, reason; 14 from sampled pairs, 39 from the nl x family
  sweep). Among them the nl x family rule: the table refuses nl for every
  family but gaussian, and frm() enforces it only for the five
  multi-mu families; 35 honored rows are corrections, the 5 ordinal rows
  are D1.
- **The survey's own open items** (review finding 9 and the findings,
  section 8): the `bar_crossing` reach pattern counted nested grouping
  where the feature is the refused `x * (1 | g)` crossing; the pattern
  is corrected (83.5 with the corrected weights) but the sample is not
  redrawn. Redraw at the next frame change. An nl body cannot call
  Stan's `inv_logit()`, which brms's nonlinear vignette uses ("could not
  find function"). The translator gaps the survey did not close: mv
  mixtures, gev `xi`, the univariate `Ymi`, `mo()` outside `mu`, `cs()`
  in a mixture, `t2()` under `mvbf()`.

### Filed by the meme lane and its review

Review `dev/reviews/2026-10-28-meme.md`, "Pre-existing, outside the
lane"; repros `dev/meme-filed.R` (seed 5), `dev/meme-findings.md`,
section 7.4.

- **`update(<draws>, prior = )` replaces the first call's prior instead
  of merging it**, as brms's `update.brmsfit()` does
  (`dev/brms-suite/brms/R/update.R` lines 144 to 155). After
  `frm_sample(prior = meanme normal(0, 1) + sdme exponential(1))` then
  `update(prior = corme lkj(4))`, `meanme normal(0, 1)` and `sdme
  exponential(1)` are gone.
- **`variables()` orders the `me()` hyperparameters by term, brms by
  group**: on `me(xg, gr = g) + me(z) + me(wg, gr = g)` frmtmb gives
  `meanme_mexg meanme_mez meanme_mewg`, brms `meanme_mexg meanme_mewg
  meanme_mez`. `b_` and `bsp_` interleave differently on the dpar, mv
  and mi shapes. Same set of names on every shape.
CLOSED in the round of 2026-11-11 (lane names): me() hyperparameters are listed group by group; b_ and bsp_ follow the class order.
- **`default_prior()` gives `sigma` no `lb = 0`**, on every shape;
  brms gives `lb = 0`. The same as the 0.77.0 item on the `sd` and
  `sigma` rows of the sampling table, still open.
  CLOSED in the round of 2026-11-11 (lane priortab): `sigma` and `sd` class rows `lb = 0`, as brms.
- **`mi()` latent values are `miss_<k>` in draws**; brms names them
  `Ymi_<resp>[k]`.
- **`"only"` refuses a `me()` vector with a proper prior on some terms
  only**, naming `'meanme_1'`; brms samples it, flat on the rest. A
  refusal, consistent with class `b` (the 0.77.0 rule); the review
  accepted it. `dev/meme-findings.md`, section 5.
- **brms refuses a restated `lb = 0` on `sd` and `sdme` with a `coef`**,
  frm_sample() takes it (it bounds nothing). Harmless; review short
  check 1, S1.
- **`dev/feature-gaps.md` lines 68 and 423 are stale about `me()`**
  (not edited, historical). `dev/meme-findings.md`, section 5.

### Filed by the rescorpp lane and its review

Review `dev/reviews/2026-10-28-rescorpp.md`; `dev/rescorpp-findings.md`,
"Filed, not fixed".

- **`conditional_effects()` on multivariate draws** (pre-existing, the
  same on rellib-r15). Without `resp` it returns one effect, for the
  first response; brms returns one per response (`y1.y1_x`, `y2.y2_x`,
  `y3.y3_x`). With several responses it fails with a message that is
  not about the call: `resp = c("y1", "y2")` gives "'length = 2' in
  coercion to 'logical(1)'", and with `method = "posterior_predict"`
  "method = 'predict' needs a family with a simulator", false for a
  gaussian model. Fix: one panel set per response, as brms; until then,
  refuse several `resp` with a sentence that says so (review finding 7,
  `dev/review-rescorpp-readers.R`). The 0.78.0 release review (finding
  3 and finding 8, `dev/review-rel078-b-run/x1.txt`, `x3.txt`, `x5`) adds:
  on a `me()` model with rescor, `conditional_effects(resp = c("y",
  "y"))`, `resp = c("y2", "y2")` and `resp = c("y", "y2")` all stop with
  R's internal "'length = 2' in coercion to 'logical(1)'", where brms
  takes several responses; and **`pp_mixture()`** stops with the same
  internal message for `resp = c("y", "y")` and `c("y2", "y2")`. Neither
  reads `draws_resp_set()`, the shared reading of `resp` that refuses a
  name given twice. Fix both with it.
- **A stored `loo_R2` in saved 0.77.0 draws keeps the old weights**:
  draws saved on rellib-r15 after `add_criterion(c("loo", "loo_R2"))`
  return their stored values on 0.25.0 (`R2y2` -0.002062348), computed
  with joint-density weights for `resp`. frmtmb has no users, so no seam
  (review finding 9).
- **One-response matrices carry `NULL` dimnames where brms has
  `list(NULL, NULL)`** (pre-existing nit, review finding 12): every
  `resp = first` difference on `posterior_predict`, `predictive_error`,
  `predict(summary = FALSE)` and `log_lik` in the review's layout logs.
CLOSED in the round of 2026-11-11 (lane names): one-response draws matrices carry list(NULL, NULL).
- **On a univariate model, `posterior_epred()` and `fitted()` with
  `resp = character(0)` stop with a raw "attempt to select less than one
  element"**, and with `resp = c("y", "y")` with "Unknown response:
  'yy'". `posterior_predict()` and `log_lik()` on the same model read
  `character(0)` as the response; brms ignores `resp` on a univariate
  model. rellib-r15 gives the same two errors (review, short check of
  fix round 1, `dev/review-rescorpp-uniresp.R`).
- **`log_lik(combine = FALSE)` without rescor is refused**; brms returns
  a draws x observations x responses array. `dev/rescorpp-findings.md`,
  section 8.
CLOSED in the round of 2026-11-11 (lane sampfront): brms's array.
- **Two brms 2.23.0 defects**, `dev/upstream-bugs.md` brms-43 (one
  response of a student rescor model reads `nu = 1`) and brms-44 (a
  permuted `resp` stops every method that prepares several responses
  under rescor). Not reported.

### Found at the consolidation

- **Release fix R1** (meme's review, short check of fix round 2, S3):
  with both `set_prior(class = "Intercept", nlpar = "a")` and
  `set_prior(class = "b", nlpar = "a")` on `a ~ 1`, frm_sample() kept the
  later row. Fixed: the pair is resolved by specificity, as frm() does
  (`dev/round-20261029.md`, "Release fixes"). Its printed summary is
  fixed after the release review (finding 2): `prior_summary()` lists
  both rows as written.

### Filed from the 0.78.0 release review

`dev/reviews/2026-10-29-release.md`, findings 5 and 8; its evidence is in
`dev/review-rel078-b-run/` (gitignored). Each is the same on rellib-r15:
none is a regression of this release.

- **MAJOR. `me()` on new data is a plug-in: a silent narrowing of the
  predictive interval.** `posterior_epred()` and `posterior_predict()`
  with `newdata` take the observed `x` as the latent value and ignore
  `sdx`; brms 2.23.0 draws a new latent per draw from `normal(x, sdx)`
  (`dev/brms-suite/brms/R/prepare_predictions.R`, the branch "sample new
  values of latent variables"). Confirmed by
  `dev/rel078-fix2-me-newdata.R` (`dev/rel078-log/fix2-me-newdata.txt`;
  test-rescor-me.R's model, data seed 29, sampler seed 5, 800 draws): on
  row 1 the sd over draws of the expected value is 0.1658 on new data,
  the same 0.1658 with `sdx = 0`, and equal to `b0 + b x` on the draws to
  a difference of 0; brms's draw, `b0 + b (x + sdx z)` on the same draws,
  gives 0.2749, so frmtmb's sd is 0.603 of brms's and its 95 percent
  interval 0.634 wide against 1.036. The review measured 0.171 against
  about 0.27 on its own fit (`x3.txt`, part f). Nothing warns. Fix: draw
  the latent values on new data as brms does, or refuse `newdata` with a
  `me()` term; until then, say so in the help of both methods.
- **`bayes_R2()` and `loo_R2()` with `resp = character(0)` stop with
  R's internal "'data' must be of a vector type, was 'NULL'"**, where
  the other methods read an empty `resp` as every response, as brms's
  `validate_resp()` does (`posterior_epred(resp = character(0))` gives
  `y` and `y2`). Their `brms_resp_index()` matches nothing and builds an
  empty table. The same on rellib-r15, so older than this release
  (`dev/rel078-fix3-emptyresp.R`, `dev/rel078-log/fix3-emptyresp-*.txt`,
  data and sampler seed 3; the release review's short check of fix 2).
  Fix: read an empty `resp` as every response in `brms_resp_index()`.
- **`update(<draws>, prior = new)` replaces the first call's prior**;
  brms keeps the old user rows (`brms/R/update.R` lines 150 to 155). In
  `x8.txt`, `b_x` went from 9.932 to 2.094 after an `update()` that
  added only a sigma prior. `?update.frmtmb_draws` documents it, so it is
  a documented divergence; meme filed the same (section above).
- **Multivariate `cor` group rows carry `resp`**: the tables have one
  `cor group = g` row per response, where brms has one row with no
  `resp`; `set_prior("lkj(5)", class = "cor", group = "g", resp = "y2")`
  is accepted on both routes and reaches only y2's block, where brms
  refuses it (`x4-r16.txt`, `x6-*.txt`).
  CLOSED in the round of 2026-11-11 (lane priortab): rows have no resp; cor resp kept (decision 2026-09-24).
  CLOSED in the round of 2026-11-13 (lane priors2): cor with resp refused in brms's words on both routes (user decision of 2026-11-13, reversing 2026-09-24).
- **`set_prior("lkj(2)", class = "rescor", coef = "y__y2")` is
  accepted** on both routes; brms refuses it (`x4`).
  CLOSED in the round of 2026-11-11 (lane priortab): rescor with `coef` or `group` is refused, as brms.
- **`conditional_effects()` of a multivariate model without `resp`**
  returns the first response only (`x3`, `x5`); the rescorpp item above
  has the rest.
- **`default_prior()` table `+ set_prior()`** fails with "non-numeric
  argument to binary operator", an `Ops` method conflict; `c()` works.
  Filed at 0.77.0 too; still open.
  CLOSED in the round of 2026-11-11 (lane priortab): `+` combines a table and set_prior(), either order.
- **Draws depend on the order of specifications in different slots**:
  the floating-point sums differ by order, pB + pb gives 4.788349 and pb
  + pB 4.797311 (`x5`). No action needed; recorded so a bitwise
  comparison of two orders is not read as a defect.
- **frmtmb.sample's Suggests lacks RTMBode.** `test-compat-preflight.R`
  skips at line 336 ("{RTMBode} is not installed") under `R CMD check
  --as-cran` only: RTMBode is installed in the user library, and the
  file passes 86 with 0 skips one file per process. frmtmb.sample
  suggests frmtmb.ode but not RTMBode, and `--as-cran` masks packages a
  package does not declare (inferred by the review, not run). The skip
  gate's allow-list for frmtmb.sample's coverage job hides it in CI. Fix:
  declare RTMBode in Suggests (finding 5).

## Filed at the 0.90.0 release (2026-12-15)

### From lane r2cases

- LOW (dev/fitcorpus): settle.R moves the stored se_ai/se_bi of the
  glmmTMB-route metas by up to 1.7e-8 relative on each run (27 files on
  rellib-r31; no decision column). Fix: regenerate those metas once, so
  that settle.R is idempotent on them.
- LOW (frmtmb.spatial; already filed as "sar_warn_repeated() warns on a
  sar() fit that has a maximum"): now a corpus CONTROL,
  c-ext-spat-sar-complete. It warns frmtmb_spatial_warning on 20 of 20
  draws at a settled maximum. Add to the existing item: "measured by
  c-ext-spat-sar-complete (CORRECT-WARNED=20 on 0.89.1)".
- MEDIUM (fit; near-deterministic Gamma with a group term): the fit
  reports logLik 12320288.67 for Gamma(log) y ~ x + (1 | g) with
  profile = TRUE at shape 1e16 (data seed 9304). This is a wrong value
  shown to the user, not only a stop. Each of the 8 variants also stops
  at code 1 with frmtmb_cert_short, with profile = TRUE and with
  profile = FALSE.
  - Construction (`dev/r2cases-gamma-prof.R`): n 200, 20 groups,
    mu = exp(0.5 + 0.3 x + u_g), u_g ~ N(0, 0.4),
    y ~ Gamma(shape, rate = shape / mu). Shape 1e12, 1e14, 1e15 and
    1e16; data seeds 9303 (seed 1 below) and 9304 (seed 2).
  - Why 1.23e7 cannot be right: the marginal likelihood is at most the
    supremum of the conditional one. For each observation the Gamma
    log density at shape k is at most 0.5 log(k / (2 pi)) - log y + O(1/k).
    At k = 1e16 and n 200 that bound is 3500.2 - sum(log y). The other
    seed at shape 1e16 reports 3297.6.
  - Where it first turns implausible: shape 1e16, seed 2 only. Every
    other variant reports 2000 to 3300. I did not compute sum(log y), so
    I did not check those values against the bound.
  - logLik with profile = FALSE minus logLik with profile = TRUE
    (`dev/r2cases-gamma-prof.log`):
    - shape 1e+12, seed 1: -115
    - shape 1e+12, seed 2: -218.4
    - shape 1e+14, seed 1: -320.6
    - shape 1e+14, seed 2: -1111
    - shape 1e+15, seed 1: -1154
    - shape 1e+15, seed 2: -715.2
    - shape 1e+16, seed 1: -839
    - shape 1e+16, seed 2: -1.232e+07
  - profile = FALSE does not reach the maximum either: it stops at code 1
    on 8 of 8. No route found a maximum, so the gap to it is unknown.
  - The GLM y ~ x converges on the same data, but it drops the group
    term, so it is not the same model.
  CLOSED (2026-12-29): `RTMB::dgamma()` adds terms of size
  `shape log(shape)` that cancel, so the objective was rounding noise from a
  shape of about 1e8 up. `dgamma_mean_log()` replaces it in Gamma() and
  hurdle_gamma(). Shapes 1e2 to 1e16, data seed 9304: code 0 on every fit,
  the two profile settings agree in logLik to 1e-3, and at 1e10 the logLik is
  1691.7135 for the 1691.7134 of `lme4::lmer(log(y))`. Open: at 1e16 with
  profile = FALSE, 1 of 4 standard errors is missing. Cost: 20 percent on a
  Gamma fit of n 3000 (0.25 to 0.30 s), 35 percent with `shape ~ x`.
- MEDIUM (fit): **A one-block quadrature skew_normal fit from a stalled
  alpha start stops 0.11 short with no warning.** d-po-quadsd-sn is
  SHORT-SILENT on 20 of 20 draws on 0.89.1. The gap is 0.1073 to 0.1101
  log-likelihood units, and the parameters end up to 6.57 reference SEs
  from the reference (par_gap). 16 draws return code 0 and 4 return
  code 1 ("false convergence (8)"), all with no warning.
  - Construction: skew_normal y ~ xs + (1 | g), sigma ~ 1, alpha ~ 1,
    quadrature = TRUE, n 200, 20 groups, seed 6. The fit starts from the
    path's design start, betad = (log sd(y), 2 sign(m3) + 0.5 m3). Source:
    item 4861 (dev/quadseam2-snref.R at commit 739c0166).
  - The reference is settled: 8 starts reach it, and a second multi-start
    agrees within 6.5e-9.
  - Fit time: 127.8 s of fit_sec over 20 draws (164.7 s with summary()).
  - quad_sd_up_escape gains 0.055 here. With the path off, the fit reports
    244.1552 against the reference 243.9926: 0.163 short, code 0, no
    warning, on 20 of 20 draws. The corpus scores that arm REF-BEATEN only
    because it reads the reference point on the off fit's rule, which is
    anchored at the stall.
  CLOSED (2026-12-29): not a short fit. By a dense quadrature that shares no
  code with the package the fit is the maximum (244.1005, 12 starts). The
  corpus reference (243.9926, group sd e^-6.05) is a false dip of the fit's
  own tape, whose rule is frozen at the fit: the exact value there is
  244.1551. Two defects found on the way, both fixed:
  - `quad_reanchored_fn()` and `cert_quad_value_fn()` place the outer values
    by name, and the start check passes a vector without names. Every end of
    every quadrature fit read the fit's own value (one block) or nonsense
    (nested), so the check could find nothing.
  - `confint(method = "profile")` and `profile()` walked on the frozen tape:
    the log sd's lower end was -6.45 where there is none, and its upper end
    -1.392 for -1.382.
- MEDIUM (corpus): the reference of a quadrature case is searched on the
  user's tape (`dev/fitcorpus/reference.R`), so d-po-quadsd-sn's is wrong and
  d-sn-nest-limit's is not checked. It must read `cert_quad_value_fn()`.
  CLOSED (2026-12-30): the reference and the gaps read each point with the
  rule anchored at it (fc_quad_obj()). d-po-quadsd-sn's reference is now
  244.100466 (243.992624 before, where the exact integral is 244.155), within
  4e-8 of an independent integral in the case, and the fit is at it.
  d-sn-nest-limit's stated limit is confirmed by a second search of the closed
  form, 154.6475740 against 154.6475739.
- LOW (fit; path elf_sawtooth_mark): d-po-elfsaw-ri is SHORT-WARNED on
  20 of 20 draws on 0.89.1, gap 1.8825, with frmtmb_cert_short. The
  parameters end up to 6.03 reference SEs from the reference (par_gap).
  - Construction: quantile_elf(smoothing = 0.25), y ~ x + (1 | g),
    quantile 0.9, quadrature = FALSE, n 80, 20 groups, seed 20261123. This
    is the path's design case in test-families-quantile.R ("a stop on a
    tooth of the Laplace sawtooth is warned").
  - The reference is settled: 18 starts reach it, and a second
    multi-start agrees within 1.4e-11.
  - With the path off, the outcome is SHORT-SILENT, so the path supplies
    the warning.
- LOW (fit; paths elf_quad_attempt and elf_sawtooth_mark):
  d-po-elfquad-crossed is SHORT-WARNED on 20 of 20 draws on 0.89.1, gap
  0.9535, with frmtmb_cert_short. The parameters end up to 2.49 reference
  SEs from the reference (par_gap).
  - Construction: the d-po-elfsaw-ri data with a crossed factor h of 4
    levels (sd 0.5), y ~ x + (1 | g) + (1 | h), quantile 0.9,
    smoothing 0.25, with the default quadrature. The rule refuses crossed
    blocks, so the fit is Laplace.
  - The reference is settled: 24 starts reach it, and a second
    multi-start agrees within 2.8e-14.
- MEDIUM (dev/fitcorpus; reference SE rule): d-po-nlbasis-w1e6 and
  d-po-prior-icpt score SE-WRONG-SILENT on 20 of 20 draws. The reference
  is what is wrong, not frmtmb.
  - Now c-po-nlbasis-w1e6 and c-po-prior-icpt (see Fix).
  - Cause: the flat test in `fc_pinv()` (lib.R), not the eigenvalue rule.
    The eigenvalue rule already works at unit diagonal. Before it runs,
    `fc_pinv()` marks a parameter flat (SE Inf) when its raw Hessian
    diagonal is at most 1e-10 of the largest diagonal. That compares
    parameters in their own units. So the test fires whenever two
    parameter scales differ by more than about 1e5 (diagonals by 1e10),
    whatever the curvature.
    - prior-icpt: the beta diagonals are about n / sigma^2 = 2.1e-10,
      plus 1e-8 from the prior on the centered intercept. The diagonal of
      log sigma is about 2n = 400, so the cut is 4e-8.
    - nlbasis: the diagonal of b1 is about n 1e12 = 2e14, so the cut is
      2e4. That cut is above the diagonals of b0, log sigma and theta_1.
    - Measured (`dev/r2cases-out/selost.tsv`): prior-icpt intercept
      1.021e-8, x 2.128e-10, log sigma 400. nlbasis b1 5.578e13, b0
      55.78, log sigma 363.2, theta_1 20.68.
    - With the flat test limited to a diagonal that is not positive,
      prior-icpt's SEs match the package within 1e-4. nlbasis recovers
      sigma and theta_1, but b0 stays lost by the eigenvalue rule (b0
      and b1 nearly collinear at unit diagonal), and b1 reads 6.7e-8.
      The pair needs the linear model's parameters for a reference SE.
  - d-po-nlbasis-w1e6: gaussian b0 + b1 w with w = x + 1e6, b0 ~ 1 + (1 | g),
    n 200, 20 groups, seed 9302.
    - Reference SEs: b1 1.339e-7, and b0, sigma and theta_1 Inf.
    - frmtmb SEs: b1 0.07711, b0 77113.6 (b0 / b1 = 1.0000e6, as w's offset
      requires), sigma 0.0527, theta_1 0.221.
    - The SE of a least-squares slope with sigma 1.004, n 200 and
      sd(x) near 1 is about 0.07, so frmtmb is right. The worst SE ratio,
      frmtmb / reference, is 5.76e5 on b1. The other three keys score
      as "finite where the reference has none".
    - The logLik gap is at most 6.9e-9. par_gap reaches 35.5 only because
      it divides by the reference SE of 1.3e-7.
  - d-po-prior-icpt: gaussian yl ~ x with yl near 1e6 and
    normal(0, 1e4) on the centered intercept, n 200, seed 6201.
    - The MAP has sigma = exp(13.795) = 9.8e5. The reference marks the
      intercept and x lost (Inf).
    - frmtmb SEs: intercept 10138, x 68774, log sigma 0.0511.
    - sigma / sqrt(n) = 6.9e4 is about the SE of x (sd(x) near 1).
      1 / sqrt(n / sigma^2 + 1e-8) = 9.9e3 is the SE of the centered
      intercept; the reported intercept is uncentered, so its SE is
      slightly larger. frmtmb is right.
    - The worst ratio on the one finite key is sigma, 1.021 (within the
      0.05 tolerance). The two Inf keys score as "finite where the
      reference has none".
  - Fix: apply the flat test only to a diagonal that is not positive or
    not finite, and let the eigenvalue rule at unit diagonal decide the
    rest. Then the rule reads every parameter at unit diagonal. Route B
    (se_fn) uses the same `fc_pinv()`, so the fix covers both routes.
  - Applied in this lane, as main decided: both cases are CONTROLs again
    with `se_scored = FALSE`, and each case file states the reason.
    reference.R, lib.R and the existing references are unchanged.
  - Extent in the corpus (`dev/r2cases-selost.R`, read-only; section 5
    has the table). Over the 41 references with an Inf SE, 98 keys are
    lost as stored and 79 at unit diagonal. 18 keys in 10 cases are lost
    under the stored rule and not at unit diagonal. 16 of those 18 are
    cut by the raw-diagonal test:
    - 12 are false losses: the package or the unit-diagonal SE is
      ordinary. They are in c-po-nlbasis-w1e6, c-po-prior-icpt,
      d-nl-loose-pole, d-ord-shift1e6-pow and d-ord-shift1e6-prod.
    - 4 are near flat: unit-diagonal SEs from 1605 to 3.6e85, in
      c-po-mix-ten, c-ssr-f11-s46, d-gau1e5-sdzero and n-ar-cov-yrslope.
    - Only the two c-po cases flipped to SE-WRONG.
    - No diagonal-ratio cut separates the 12 false losses (1.0e10 to
      1.3e24) from the near-flat keys (4e10 to 4.8e172). So the fix also
      needs a rule on the SE itself, for example a bound on the SE of a
      log-scale parameter. Without one, c-ssr-f11-s46 could flip from
      CORRECT-QUIET to SE-WRONG, because the package reports NaN there.
    - d-slope-prior's 2 other keys (intercept and log sigma) are not cut
      by the raw-diagonal test. They are lost through an interaction not
      analyzed here.
  - The eigenvalue cut also loses identified SEs. n-nl-body-asym's
    reference has b0 to b5 infinite at unit diagonal (degree-6 raw
    polynomial), while lane certlow measures that body as identified:
    the polynomial's SEs are within 1% of lm()'s with A and k held. So
    the rule's 1e-9 eigenvalue cut at unit diagonal needs the same
    review as the raw-diagonal cut. That case is NOREPRO for this reason.
  CLOSED (2026-12-30): c-po-nlbasis-w1e6 and c-po-prior-icpt read
  CORRECT-QUIET.
- Line under the existing LOW "A fit beyond a band is not restarted on
  its own side" (lane nlpole2), raised to MEDIUM: on 0.89.1,
  d-nl-pole-ownside (that item's construction, seed 5) is SHORT-WARNED
  on 18 of 20 draws, gap 284.454 on every one of them. With
  nl_basis_descent switched off, it is CORRECT-QUIET on 20 of 20 (gap
  -1.4e-11) (`dev/r2cases-out/pathoff/nl_basis_descent/onoff.tsv`).
  - So on 0.89.1 the default fit reaches the maximum, and it is
    nl_basis_descent's second descent that sends it to the ridge past the
    band. The path fires and acts on all 20 draws.
  - The warning on the 18 draws is frmtmb_cert_se, which does not say the
    value is short.
  - MEDIUM: a path turns a correct fit into one 284.5 short, under a
    warning that names another problem.
- Line under the existing MEDIUM "autoscale_starts() keeps a default fit
  2.27 below another start because the default warned once" (lane
  dstarts): the switch-off run measures it on all 20 draws of
  d-slope-grbyz on 0.89.1.
  - With sd_up_escape on: SHORT-WARNED on 19 of 20, gap up to 2.27
    (frmtmb_cert_se), and CORRECT-WARNED on 1.
  - With sd_up_escape off: CORRECT-QUIET on 19, and the same
    CORRECT-WARNED draw (`dev/r2cases-out/pathoff/sd_up_escape/onoff.tsv`).
  - The cause is the one that item names: autoscale_starts()' warning
    count rule (R/autoscale.R:1454-1460). sd_up_escape only adds the one
    warning that makes the rule reject the better start.
  - The table's "harmful" for sd_up_escape rests on this interaction.
- MEDIUM (raises an existing item): "The natural reading misses the same
  nonlinear ridge on other data" (LOW, R2). Its corpus cases
  d-nl-ridge-weakprior-s78 and -s79 are SHORT-SILENT on 20 of 20 draws
  each on 0.89.1, gap 3.16e-3 on every draw (`data/baseline-089-new.tsv`).
  A silent wrong value is at least MEDIUM.
  CLOSED (2026-12-30): both cases warn frmtmb_cert_undetermined and are at
  the reference (gap below 3e-7) on 5 of 5 draws.
- LOW (fit; false alarm on a control): c-po-elflate-nl is CORRECT-WARNED
  on 20 of 20 draws with frmtmb_cert_short. The reference is settled, and
  the gap is at most 2.8e-14.
  - Construction: quantile_elf(smoothing = 0.25), y ~ a + exp(lb) x with
    a ~ 1 + (1 | g), quantile 0.9, quadrature = FALSE, n 80, seed
    20261123 (the tooth data; elf_scan_late's design case).
  - elf_scan_late fires on all 20 draws, acts on none, and the warning
    stays with it off. So the warning comes from the certificate, not
    from the path.

### From lane olre

- LOW. **An observation-level term beside a random effect on sigma stops
  with an error when the sigma groups are few.** `bf(y ~ x + (1 | obs),
  sigma ~ 1 + (1 | h))`, n 300, tau 0.5, sigma 0.6 with log-normal group
  factors (sd 0.4): with 5 or 10 levels of h, 4 of 4 data sets stop with
  "NA/NaN gradient evaluation" (nlminb) or "L-BFGS-B needs finite values
  of 'fn'" (optim), on 0.89.1 and on round R2's lane olre build; the same
  data without the observation-level term fit and are certified, and
  with 30 levels the model fits and is certified. Whether a maximum
  exists is not measured. Seeds 51, 52, 101, 102 (`10 * H + s`).
  Reproduced (2026-12-30) at 5 sigma groups; 10 and 30 fit. An interior
  maximum exists, but the Laplace objective is wrong there (1795.6 for 340.8
  at log tau -1). The cure is another integral for the observation term.
  Open.

### From lane runoff

- LOW. **`diagnose()`'s flat-direction block says every other standard
  error is NaN when they are finite.** On a thres() fit with two
  run-off thresholds, "Flat directions (zero gradient, empty Hessian
  row): tau_raw_4" goes on "every other standard error is NaN because
  the Hessian cannot be inverted", while x, Intercept[1] and
  Intercept[2] have finite SEs (R/confint.R, the `out$flat` block).
  The same holds wherever the SE check lost a flat parameter and kept
  the others.
  CLOSED (2026-12-30): said only where it is true.
- LOW. **`diagnose()` says a NaN standard error is larger than the
  estimate.** ordbeta() with no exact 0: "Distributional parameter at
  the end of its link: xi: (Intercept) = -19.8 (se NaN ...)" goes on
  "its standard error is larger than the estimate itself".
  CLOSED (2026-12-30): "it has no standard error".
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
  CLOSED (2026-12-30): the marks survive. No fit showed the loss.
- LOW. **A short stop loses every fitted() SE of an ordbeta() with no
  exact 0.** Ulp draw k 18 of the fixture (gradient stop): the stop's
  inverse has NaN rows for xi and kappa, so no pseudo-inverse is formed
  and `fitted()` is NaN on all 300 rows (0.89.1 and this build; since
  round R2 the run-off direction is marked and appended there too, and
  the rows stay NaN), where the other 19 draws keep every row. The level
  is short, so the SEs are those of the stop; whether a short stop
  should hold the run-off and keep them is open.
  CLOSED (2026-12-30): not reproduced, 0 of 80 fits.
- LOW (not caused by round R2). **Past a run-off threshold, newdata
  predictions get SE 0 or lose it, because the decay premise holds only
  below the threshold.** thres() probit fixture, draw 0, newdata x from
  4 to 22 (`dev/runoff-rev-probe6.R`, T2): P(Y = 5) at x >= 17 has SE 0
  on 0.89.1 and on the R2 build, though it goes from 1 to 0 at the limit
  (the gradient underflows); on the R2 build P(Y = 3) is NaN for every
  x >= 4, finite on 0.89.1. The run-off test bounds the move to the
  limit by the move per unit only where the row is below the threshold.
  Replayed (2026-12-30): standard error 0 at x from 17, 17 standard
  deviations outside the data. Needs fitted values taken along the run-off.
- LOW. **The zoi_coi and xbeta_kappa verdicts are level se and keep
  their parameters' SEs.** The same shape as ordbeta_no_max before this
  round: a family's fit-end verdict that its likelihood does not place
  the named parameters. Not measured whether those parameters run off
  (no maximum, then edge with NaN under this round's rule) or are only
  weakly placed (se).
  The standard errors are right (2026-12-30). What is open is the level:
  these verdicts read "se" where ordbeta()'s reads "edge".
  CLOSED (2026-12-30): level edge, with a warning, a NaN standard error for
  the parameter, and the others kept.

### From lane certlow

- MEDIUM. **test-se-reparam.R's identified body loses its polynomial's
  SEs at its maximum on 5 of 20 ulp draws.** The body beside a degree-6
  raw polynomial (seed 2, A = 0.05) is at its maximum on all 20 draws
  (objective at most 2.7e-8 above the exact profile maximum), yet on 5
  (reference BLAS k1, k10, k11, k13, k19; OpenBLAS 0.3.26 and 0.3.32 k4,
  k7, k9, k14, k19) the SE check's tier 3 removes the polynomial's
  direction (smallest eigenvalue 1.4e-13 to 3e-13, below its 1e-9 cut)
  and the SEs are NaN with lost_se (level se; two also short by code
  1). The flat test does not confirm the direction. The other 15 draws
  are certified with SEs within 1% of lm()'s.
  CLOSED (2026-12-30): the weakest curvature, 4.6e-13 of the largest, was
  read on the ridge's floor within that reading's error (6e-12 to 2.4e-11).
  A reading below zero went to the objective, which measured it right; one of
  1.2e-12 to 2.3e-12 sized the step test's step too short and was removed. A
  reading within its error that the step test refuses now goes to the
  objective. 20 of 20 draws
  keep their standard errors.
- LOW. **sigma's standard error is lost beside an alias far from zero.**
  `y ~ 1 + (1 + x | g) + (1 + x | g2)`, g2 a relabeled g, x = 2000 + 3 z:
  on 1 of 20 rounding draws (seed 1, draw 15) tier 3, which reads the
  Hessian in the units of x, loses sigma with the alias ("subspace"),
  warned. Predictions are right there since jcs_alias_root() takes the
  alias out in the centered coordinates; vcov() and summary() still read
  tier 3.
  CLOSED (2026-12-30): all six thetas read "flat" on 60 of 60 draws and
  sigma keeps its standard error.
- LOW. **A gen_extreme_value() fit at xi = -1 has standard errors up to 9
  percent off.** d-po-gev-edge (warned, no maximum): 0.0584 for the
  intercept on draws 0, 1, 2 and 4, where the exact Hessian at the point,
  inverted in 400-bit arithmetic, gives 0.0536; draw 3 is exact. The Hessian
  tier 3 reads is right to 1e-7, so the reading on the ridge's floor
  (se_ridge_ritz()) is what moves it.
  CLOSED (2026-12-30): 0.0536 on 5 of 5 draws, the exact value.
- LOW. **An alias with no exact null reads "se" or "undetermined" by
  rounding.** A lost SE is "undetermined" with no test only on an exact
  null: a fixed design's, a mo() step no row reads, or two group terms
  on the same columns. Every other alias depends on the flat test's 1e-6
  cut (and on tier 3's "neg" or "subspace" tag), so the same alias can
  read two levels across seeds or BLAS. Kinds in the suites (driver 6
  audit):
  - a residual sd against a random-effect, latent or structured
    variance (olre type): "se" where the olre verdict fires; elsewhere
    lost_flat where the flat test confirms it (test-covstruct.R homdiag,
    test-diagnostics-ux.R, test-se-lost-re-predict.R, test-latres.R) and
    lost_se where it does not or tier 3 tags it "neg" (test-latres-brms.R
    1, test-v15.R homtoep 1, test-case-studies.R animal model 1,
    test-id-kron.R 2). For the pedigree and Kronecker cases, whether the
    alias is exact or only near is not measured;
  - a mo() term whose lowest category no row holds
    (test-brms-surface-mixed.R, 1, lost_se from "neg"): the intercept and
    `b * w_1` alias along a direction nonlinear in `b` and the simplex,
    which no linear null holds.
  A fix needs an exact null per kind (the olre test's cells, the mo()
  lowest-category direction at the estimate), or a rule that the olre
  verdict and lost_flat agree.
  Lowered to LOW (2026-12-30): what varies is the label, not the warning.
  Three aliased bodies (n-skewn-three-bodies, data seeds 107 to 126) warn on
  20 of 20 fits, 15 "undetermined", 4 "se" and 1 "short", and 19 lose all
  four aliased standard errors. Seed 113, called short, keeps two of them at
  up to 31.1.
- LOW, record. **A Frechet fit at nu = 1 reads undetermined if its edge
  check is off.** test-family-fitend.R mocks `frechet_fit_check()` off;
  the SE check's loss of nu and the mean intercept (nu - 1 = 4.9e-9) then
  gives lost_flat. The coordinate test does not find nu one-sided, and
  the direction test reads only directions that move a variance
  component (nu is a family parameter). Why the coordinate test misses
  it is not measured. With the check on, the fit is edge.
- LOW. **An error-type sar() fit on a graph with a repeated eigenvalue
  is certified at a local maximum of an unbounded likelihood.**
  `y ~ 0 + x + sar(K, type = "error")` on test-sar.R's complete graph:
  rho 0.6101, "certified", on 20 of 20 ulp draws. The profile at
  b = sum(y) / sum(x) climbs without bound toward rho's lower end (1.96,
  8.87, 15.77 at -8 + 8e-3, 8e-6, 8e-9). frmtmb.spatial's frame check
  warns; the certificate cannot see the end of the interval.
  Reproduced (2026-12-30). It needs a verdict from frame assembly, which
  frm() does not collect; the frame check's warning is already beside it.
  Open.
- LOW, for lane startchk. **`cert_family_tier()` reads cumulative's
  link as "identity".** The pair "cumulative:logit" never matches, so
  every ordinal fit is T2, whatever its prior. Found while measuring the
  "vec" prior.
  CLOSED in round R2 (lane startchk): fixed here (family_mu_link_name(),
  primary dpars); probe3-new2.log: 0 mismatches against 12 on rellib-r31
- LOW, record. **Four corpus SHORT cases carry no short verdict.**
  d-nb-cens-start30, d-nb-plateau-start25, d-nl-pole-ownside and
  d-slope-corclamp-short, draws 0..4: the stop is off the maximum and the
  only verdict is the SE check's flat loss of the SE the reference has
  finite (betad:shape_(Intercept), beta:a_ and beta:b_(Intercept),
  theta_3). d-nl-pole-ownside now reads "undetermined" (lost_flat); the
  other three read "se", as on 0.89.1; none reads "short".
- LOW. **roxygen warns on 40 points of frmtmb's sources.** A roxygen
  run on a7d3a6d2 gives the same 40 messages as on this lane's tree:
  bracketed numbers read as links ("[1, 2]", "[0, 1]", "[1000, 1010]",
  "[1e-300, 1]" and others in R/autoscale.R, R/fit.R, R/frame.R,
  R/families-extreme.R, R/pp-output.R, R/se-check.R), links to internal
  or unexported topics (get_link, robust_logit, fam_binomial,
  log_inv_logit, drop_flat_slots, ar1, fuzz_plan, 'Y'), "summary",
  "print" and "update" found in several packages, two inline-code
  errors (R/covstruct.R:1282, R/families.R:4173) and a two-line
  @aliases (R/cert.R:193). man/ is unaffected (the @noRd blocks write
  nothing), but the messages hide a new one.

### From lane startchk

- MEDIUM. **The nested quadrature rule anchored at one point misreads
  it where an inner sd is near 0.** probe14 (test-quadrature-nested's
  skew normal over (1 | ga/gb)): 4 ends that differ from the fit only in
  the ga:gb log sd (-6.6 to -9.4 against -8.83) read 12.73, 0.89, 0.03
  and 0 above the fit with the check's anchored reading, 125 to 165
  below with the test's quad_nest_at(), and equal to the fit, to 4e-4,
  with stats::integrate. quad_nest_anchor() is outside the start check.
  The start check now treats an anchored gain as "unreached" unless the
  refit ends above the first fit, so it does not warn on this.
CLOSED (2026-12-29): the rule is right, to 4e-4 of the exact integral at inner
  log sds from -1 to -9.4. The start check passed it a vector without names, and
  it read the estimate's values on the anchor of another point.
- LOW (fit): the default fit of the same data (quad_nest_sn_data(), no
  `start`) ends with the inner sd at e^-8.95, and the exact log-likelihood is
  0.0102 higher at an inner sd of e^-2 with the other parameters held. None of
  the 16 starts reaches it, and sd_up_escape() is not on the nested route.
  CLOSED (2026-12-30): the probes and the sd escape read the nested rule
  anchored at each point. 3 of 48 fits are higher, none lower.
- MEDIUM. **A prediction through one of two aliased centered
  random-slope blocks reads a finite SE at the maximum.**
  test-se-lost-re-predict, y ~ 1 + (1 + x | g) + (1 + x | g2) with g2 a
  relabel of g, autoscale = FALSE: the fit stops 15.7 (seed 1) and 41.1
  (seed 2) below the maximum that 16 starts reach. On the moved fit the
  one-term SE is finite and no warning is said, where the test expects
  NaN and one warning. Not probed: the alias may be a different null at
  the maximum. The fixture is pinned to starts = 0.
  CLOSED (2026-12-30): on the filed data (seeds 1 to 10) every default ML fit
  read a finite standard error, 0 to 101. The alias null was read from
  the raw covariances, whose Jacobian spans 16 orders of magnitude there,
  and tested by a cosine the raw correlation parameter swamped. It is now
  read where the summed covariance is the identity, with the group
  effects' move in closed form: 50 of 50 fits (ML, REML, autoscale off,
  starts = 0, the standardized twin) give NaN and one warning. LOW, left:
  under REML on seeds 6 and 7 the prediction through both terms is NaN as
  well, with the warning, since the SE check keeps one sd of the split and
  its lost direction then moves the intercept.
- MEDIUM. **A skew normal with random effects in alpha and sigma stops
  quietly 6.58 below a point where alpha runs out.** test-brms-layout,
  bf(ys ~ (1 | h), alpha ~ (1 | g), sigma ~ (1 | ga)): the first fit
  (code 1) is quiet; the start check reaches 6.58 higher, with false
  convergence and a gradient of 3.9e8 in alpha's intercept. The same
  half-normal limit as the KEEP line above. The fixture is pinned.
  CLOSED (2026-12-29): by design. On the defaults the fit warns
  frmtmb_cert_short and says that a point 4.96 higher is not at a maximum;
  only the fixture, with starts = 0, is quiet.
- MEDIUM. **brms example 1 held at its correlation limit is 0.40 below
  another point.** test-se-conv, "a stop at a correlation's limit is
  measured as the maximum": the boundary fit (code 1, -logLik 109.3200)
  is judged as converged; the start check reaches 108.9211 (code 1, a
  large gradient, reach 1). Whether that point is a maximum or a stop
  on the way to the same limit is not probed. Pinned to starts = 0.
  LOWERED to LOW (2026-12-30): the default fit stays at 109.3200 and warns
  frmtmb_cert_short (and at 64 starts), so it is not silent.
- LOW. **The hole fit of "a hole fit is kept where the data place its
  pole loosely" is not the highest maximum.** test-fit-restart: from
  the hole fit (-127.9431) and from the fit with nl_starts = FALSE
  (-129.4054), the start check reaches -127.6529, outside the hole
  (reach 1 each). Pinned to starts = 0.
- LOW. **test-cert-flat's ys fits stop 0.154 below a point 14 of 16
  starts reach**, where ys's own gp() fields reach the basis's white
  limit too; there gp_basis names the label twice (a label two
  responses' fields share). Pinned to starts = 0.
  Read (2026-12-30), not rerun: the test pins starts = 0 on purpose, and the
  default start check reaches the higher point.
- LOW. **gp() with ar(), ma() or arma() residuals: the likelihood
  appears to rise without bound as the noise reaches the gp() nugget
  (not probed).** test-gp-ar-start's frame-only fits: the start check
  moves 3 of them 0.19 to 502 higher, two with false convergence and the
  nugget message. No verdict of the first fits says "no maximum", so the
  check runs there and reports the run-off with its warnings.
  CLOSED (2026-12-30), not a defect: without weights the likelihood is
  bounded (a peak near log sigma -3, and a fall to the nugget). With weights
  of 2 on half the rows it does rise without bound, as each such row is a
  repeated row; the start check says so.
- MEDIUM. **An exact gp() fit from a user theta start at a long length
  scale stops quietly 17.3 to 176.0 below the maximum.**
  test-gp-start's reference helpers gs_best() and gs_ll(): 25 fits from
  starts with length scale 1.5 or 5 stop at code 0 with no record at
  length scale 3.6 to 10.9. The start check reaches the maximum (reach
  5 to 10; the refit reaches the gain, code 0, no record, length scale
  0.57 to 0.93, not at the white limit). Silent only where the user
  gives `start =` and `starts = 0` (or on rellib-r31); the default
  control moves it, and default fits in the same tests reach the
  maximum. MEDIUM (main): a user start is ordinary use, and starts = 0
  is the documented way to turn the check off, so this is silent-wrong
  on a supported path.
  LOWERED to LOW (2026-12-29): only with `starts = 0` beside a user start;
  the default control moves the fit to the maximum.
- MEDIUM. **The habit vignette's categorical nonlinear fits stop 0.003
  to 17.24 below a higher point from the vignette's own starts.**
  cost2-habit.checks-install12: 23 of the loop's 58 per-participant habit fits
  (start = start_habit; gain up to 17.24) and 8 of its 58 no-habit fits
  (start_nohabit; up to 8.93) are moved, 31 in all (fit_one repeats the
  loop's first participant; pooled_20 is not moved), refit kept; the hierarchical
  fit_20 is moved 5.27 with reach 1. The per-subject `dAIC` table and
  its group means change with the check on, and `starts = 0` (or
  rellib-r31) reproduces the short fits. probe18.log (each fit with
  starts = 0 and its warnings shown, outside the vignette): 31
  per-participant fits move, every first fit at code 0; 24 of the 31
  first fits are quiet (gains up to 3.88: 20day e2-12 3.88, minimal
  e1-12 2.71, e1-24 2.59), and 7 warn only that standard errors are
  not available for 1 or 2 parameters (gains up to 17.24). The
  hierarchical fit_20's first fit is quiet at code 0 (logLik
  -2572.1037). So silent-wrong on a supported path, by the gp() line's
  rule. The precomputed habit-hierarchical.csv
  (several starts per fit) is not rechecked.
  LOWERED to LOW (2026-12-30): on the defaults 10 of the 116
  per-participant fits are below the best of 128 starts, by 0.01 to 2.31, 9
  of them quiet. Those higher points are ones that 16 starts do not reach,
  the cost of the default accepted for 0.90.0.
- MEDIUM. **A MAP fit of a mo() term under a dirichlet prior is certified
  0.50 below a higher mode.** frmtmb.sample test-mo-simplex-draws, ls ~
  mo(income) on mo_strong_data() with dirichlet(c(2, 2, 2)) on
  simo_moincome1 (CLOSED 2026-12-29, below): with starts = 0 the fit ends at 331.6128,
  code 0, gradient 2.3e-5, level certified; the check reaches 331.1090
  (code 0, gradient 6.7e-5), the simplex's zeta from (-0.160, -0.543)
  to (-0.125, -0.107), reach 1 (only the 4th of 16 starts ends
  there), and warns (probe19.log). The first fit says nothing: silent on
  rellib-r31 and with starts = 0. Pinned to starts = 0 (the test's
  subject is as_tmbstan()'s messages).
  CLOSED (2026-12-29): the two modes are copies of one simplex on two
  sheets of the sphere chart, whose Jacobian gives the canonical copy the
  highest density. `mo_search()` went back to it only from outside the unit
  ball. It now does so wherever the prior makes it higher. On 60 simulated
  MAP fits (D 3 to 5, dirichlet 1, 2, 5) 12 were short by 0.19 to 0.90 and
  certified; now 0. The test's pin is removed.
- LOW. **A student() gp() fit on a link-scale row moves 4.65 to a code 1
  point (not probed).** test-gp-start, "a link-scale response starts
  where its working response reads": the default fit (code 0, quiet)
  is moved to code 1 with a large gradient, reach 1, and warns. Whether
  that point is a maximum or a run-off in nu is not read. Since the
  irregular-refit rule, the first fit is reported with starts_refit.
  Not reproduced (2026-12-30): the fit is kept, and the higher point is a
  Laplace spike that the start check rejects. On 1 of 5 rounding draws the
  correct fit still warns that it is short.
- LOW. **The habit vignette's fit_20 is short of a point it cannot
  converge at.** The refit from the start check's higher end rises
  5.27 and more but stops at false convergence (8), its covariance
  block's correlations running toward a limit; no start or control
  tried converges there. The vignette now shows the warning and says
  why. Whether that block should be simplified or the point is a limit
  of the model is not read.
  Measured (2026-12-30): the fit ends at -2572.10. The best starts end at
  three different points up to 2.83 higher, and the refit from there does
  not converge. The 4 x 4 covariance block is singular on these data. To
  simplify the block is a change to the vignette. Open.

## Filed in design round d089 (2026-12-08)

### From lane dcorpus

- **MEDIUM. The Hill body on step data: the tape is NaN at the maximum,
  and the fit stops 0.719 short in silence.** Restates the 0.83.0 item
  "LOW. The Hill body on step data stops 1.8e-3 short at code 0 in". On
  its construction (n 1000, seed 1, start (10, 5, 2); corpus case
  `d-nl-hill-step`) the maximum is at h 487.456, objective 757.6098566
  (the same likelihood written Emax * plogis(h (log x - log EC50)): 300
  polished starts, 28 reached; frm() on that body from there stays at
  757.6098566, code 0; `dev/dcorpus-rev-hill2.R`, the review of lane
  dcorpus). The package's body `Emax * x^h / (EC50^h + x^h)` overflows
  for h above 308, so its tape is NaN at the maximum and no start or
  escape of the package can reach it; the fit (758.3288) is 0.719 above
  it with no warning. A draft of this entry said the model has no
  maximum; that was wrong (the profile had been read only to the
  overflow). Fix candidates: write `x^h / (EC50^h + x^h)` as
  `plogis(h (log x - log EC50))` when the body is parsed, or warn when a
  power's tape goes non-finite beside a finite likelihood.
  LOWERED to LOW (2026-12-30): the overflow is not what stops the fit. The
  body written without it, `exp(-logspace_add(0, h (log EC50 - log x)))`,
  stops at the same 758.3288 from the same start (seeds 1 to 4), so a
  rewrite at parse gains nothing here. The likelihood is a change point's,
  with several maxima over a gap in x that holds no data, and 256 starts of
  the start check do not reach the higher one. The standard error of h, 101
  on 62, says that h is not determined.
- **MEDIUM. The cumulative `a * xp^b` fit of seed 22 has no maximum, and
  the fit returns a stop in silence.** Restates the 0.83.0 item "LOW.
  Cumulative `a * xp^b` seed 22 of the review's fresh rows stops". On the
  hand-written cumulative logit with the body exp(lc) (xp / xp_(4))^b
  (corpus case `d-nl-cumpow-s22`), the profile falls as b goes down:
  408.3554 at b -10, 406.9315 at -40, 406.5097 at -320; its limit (the
  three lowest rows at eta +Inf) is 406.5097161, not attained, 1.87 below
  the fit's 408.3803. The item's best start (407.3511) was a point on the
  descent. The 0.88.0 baseline returns the fit on 20 of 20 draws with no
  warning (SHORT-SILENT).
  LOWERED to LOW (2026-12-30): the fit is a real maximum, and the higher
  values are on another branch, b to -Inf, that fits three rows alone. The
  fit is quiet at 16 and 64 starts; at 256 it warns frmtmb_cert_short.
- **LOW. Gaussian REML with weights summing below the number of
  coefficients has no maximum; frm() refuses it with an optimizer
  message.** Restates the 0.86.0 item "LOW. Gaussian REML with constant
  weights times 1e-3 stops with". The weighted REML criterion is
  -(W / 2) log sigma^2 + (p / 2) log sigma^2 + terms bounded in sigma,
  with W the sum of the weights (0.96 on the construction, corpus case
  `d-wt-reml-scale1e-3`) and p = 2 coefficients integrated: with W < p it
  rises without bound in sigma (a multi-start ran to log sigma 369.6,
  still rising). The refusal is right on 20 of 20 draws
  (WRONG-REFUSED-RIGHTLY); its text ("NA/NaN gradient evaluation") does
  not say why. A check of W against p before the fit would say it.
  CLOSED (2026-12-30): the error says that the weights sum below the number
  of coefficients that REML integrates out, so there is no maximum.
- **MEDIUM. The Laplace objective of a frmtmb.learn random-effect fit
  takes different values at the same point and has spurious dips.** On
  `bf(choice | reward(pay1, pay2) ~ after_reversal + (1 | id), tau ~ 1)`,
  family `bandit2arm_delta(subject = id, trial = trial)`, at seed 4
  of the reversal design (lane dcorpus helper c, scripts
  `dev/dcorpus-c-revre.R`, log `dev/dcorpus-c-revre.log`), a multi-start
  on `fit$obj$fn` ended at 607.63 against the fit's 610.37 with a
  gradient of 1.5e8 and negative curvature; `fn` at that point read
  609.585 on one call and 609.598 on a later one, and moving one
  coordinate by 1e-4 changed it by up to 1.2. A 40-node Gauss-Hermite
  marginal gives 612.48 there and 610.19 at the fit, so the fit is right
  and the dip is the inner problem's, not the model's. Any start or
  restart machinery that compares objective values on this tape can be
  misled. The corpus case moved to seed 7, where the objective is
  regular. Not traced.
  LOWERED to LOW (2026-12-30): against a 40-node integral the fit is right on
  seeds 1 to 5 and 7 to 10 (at most 0.033 in log-likelihood from the exact
  maximum), seed 4 among them. Seed 6 ends in a dip and warns
  frmtmb_cert_short. In the dip a subject's inner curvature is 7e-6: the
  Laplace value itself goes to -Inf where two inner modes meet. Quadrature
  would not have it, and is refused for this family.
- **LOW. The same frmtmb.learn model at seed 6 stops with false
  convergence and a largest gradient of 9.2e8 (warned).** Same design
  (`dev/dcorpus-c-seeds-learn-rev-re.log`); not built as a corpus case
  and not measured against a reference.
  Measured (2026-12-30): the fit is in a false dip of the Laplace
  approximation, 0.51 below the maximum by integration (-604.6425), and
  warns. importance = 500 gives -604.608, certified. Open; the cure is
  quadrature for the family.

- **MEDIUM. `fit$obj$fn` reads far below the likelihood at extreme
  parameters, on three model classes.** Found by the review of lane
  dcorpus (500 starts in p_ref +- 6, `dev/dcorpus-rev-beat.R`) and
  reproduced by the lane (`dev/dcorpus-tape.sh`, logs
  `dev/dcorpus-tape-*.log`), each against an exact likelihood that equals
  the tape at the reference point:
  `d-cs-slope-corlim` (gaussian, `cs()` slope, correlation at its limit):
  tape -8263.358715 where the dense gaussian marginal reads 1054.271133;
  the tape is also NaN for theta_2 at -100 and below, where the marginal
  is 611.433431. `c-ext-eam-rdm3` (frmtmb.eam `rdm(3)`): as the third
  drift goes to 0 the tape falls to -71.914986 where a hand racing
  diffusion likelihood reads -54.122456 (v3 = exp(-40)); the survivor
  divides by 2 v. `d-nl-pole-reslope` (a pole body with a centered random
  slope): the centered tape reads -6736.761653 where the exact gaussian
  marginal reads 591.262416, and the user's tape is NaN there. A start,
  escape or restart that compares objective values can take such a
  point as a higher maximum. A fourth, `c-ext-spat-car-pois` (the review
  found -8.7e63 under a poisson CAR, which no poisson likelihood can
  reach), is not reproduced: at the 5-digit point the review recorded the
  tape is NaN (`dev/dcorpus-tape-carpois.log`); it needs the unrounded
  point.
  PARTLY CLOSED (2026-12-29): `rdm()` is fixed. Its survivor divided a
  rounding error by the drift; against 256 bits it is now within 6e-10 at
  drifts from 1e-60. With an alternative nobody chose, a fit had gained 3.1
  in log-likelihood from the error (1 of 6 seeds), and all 6 were called
  short instead of at the edge. `cs()` and `homcs()` are fixed as well:
  their density is written from the matrix's two eigenvalues, without
  `1 - rho`. `d-cs-slope-corlim` now gets the boundary message and the
  standard errors of `(1 + x | g)`; the far point reads NaN, which a search
  rejects, in place of -8263. The pole body is open.
  CLOSED (2026-12-30): the pole body does not reproduce. Against the exact
  marginal the centered tape is within 5e-12 (relative) at 2000 points in
  +- 6 of the maximum. At 48,000 points within 1e-12 to 1 of a pole and
  scales +- 15, 15 percent read more than 1e-3 below the exact value and
  none below the maximum.
- **LOW. The slopes2 item "A random slope in a block with no intercept
  stops at a lower maximum with no warning" does not reproduce, and
  compared two models.** On its construction the default equals
  `autoscale = FALSE`, the x/sd twin and lme4 ML within 6.5e-8 on seeds 1
  to 20; the item's "best of four" (`dev/slopes2-ms.R` at 4fef9949)
  includes the column centered on its mean and on its median, which for
  `(0 + x | g)` is another model (it differs both ways, -0.755 to +0.489,
  and equals lme4 on the same twin). Evidence: corpus case
  `n-slope-noint`, the review's `dev/dcorpus-rev-probe-noint.log`. Not
  closed here; the record of design round d089 asks for its closure.

- **LOW. "The covariance machinery is not bound-aware" (backlog line
  1356 at bb39de74) is fixed on 0.88.0.** That item says the
  unconstrained Hessian at a constrained optimum can be indefinite. The
  review of lane dcorpus ran it on 0.88.0 (`dev/dcorpus-rev2-bound.R`,
  log `dev/dcorpus-rev2-bound.log`): with the slope held at an upper bound
  of 0.1, 0.5 and 1, the bound-held slope's SE is NaN and the intercept
  and log sigma SEs equal the free-set exact values (0.116988, 0.098623,
  0.078009 and 0.040825), with a warning. The old item is stale; not
  closed here.

### From lane dstarts

Code at bb39de74. The first three items are shown by runs; the three
LOW items are readings of the code, hypotheses until a run reaches them.

- MEDIUM. **autoscale_starts() keeps a default fit 2.27 below another
  start because the default warned once.** Its rule (R/autoscale.R:
  1454-1460) takes a candidate only when it is better by grad_tol AND
  has at least as many warnings as the default (outside the three
  convergence classes, `n_old`) or has none and passes
  autoscale_fit_sound(). Run (`dev/dstarts-1b-grbyz.R`, log
  `dev/dstarts-1b-grbyz.log`; corpus case d-slope-grbyz, draws 0 to 2):
  the default route ends at -logLik 467.5305264 with one
  `frmtmb_warning` (n_old = 1); the two centered starts end at
  465.2594413 and 465.2594400, 2.2711 better, with 0 warnings and
  autoscale_fit_sound() FALSE, so both are rejected and the fit reports
  the lower maximum (SHORT-WARNED, gap 2.271, 3 of 3 draws). With
  sd_up_escape switched off the default ends at 468.2356481 with 0
  warnings (n_old = 0), both candidates pass, and the fit reaches the
  reference (CORRECT-QUIET, 3 of 3). So one warning on the default
  decides between two maxima 2.27 apart. Found with the reviewer's
  trace of the same case (`dev/dstarts-rev-1b-grbyz.R`).
  NOTE in round R2 (lane startchk): the start check reaches the higher
  maximum: d-slope-grbyz 19 CORRECT-QUIET and 1 CORRECT-WARNED of 20
  draws (startchk score2.log). The rule in autoscale_starts() is
  unchanged; whether this item stays (as LOW, the rule's cause) or
  closes is main's decision.
  CLOSED (2026-12-29): the start check reaches the maximum, 5 of 5 draws of
  d-slope-grbyz CORRECT-QUIET.

- HIGH. **A nested-quadrature fit that escape_stationary() moves reports
  a log-likelihood above the maximum, and says the stop is fine.** On
  the nested route fit_assembled() runs escape_stationary() and
  mo_search() on the frozen nested tape (R/fit.R:1937-1951), and the
  re-anchoring after a moved estimate runs only when `is.null(qnest)`
  (R/fit.R:1953); the one-block route re-anchors (`qf$settle`). Runs
  (`dev/dstarts-nest.R`, log `dev/dstarts-nest.log`): skew_normal,
  `y ~ x + (1 | ga/gb)`, 12 x 2 groups, 96 rows, `quadrature = TRUE`, a
  `start` with alpha = 0 (the family's declared stationary point), data
  seeds 20261209 to 20261213. The reference is an independent integral
  (stats::integrate over each ga and ga:gb effect with brms's
  skew-normal density, which gives frmtmb's logLik to 0 on a fit
  without random effects, `dev/dstarts-nest-probe.R`; at the escaped
  point of seed 20261209 it moves by 3e-5 as alpha alone goes from 1e3
  to 1e6, `dev/dstarts-nest-check.R`). On 4 of 5 seeds the nested route
  made 0 anchor rounds, the escape took alpha to 2.2e6 to 2.3e7 (code
  1), and the fit reports -logLik 141.264, 146.121, 147.562, 153.620
  where the integral at that point is 143.192, 147.378, 150.701,
  155.157: the reported logLik is 1.26 to 3.14 too high, and 1.24 to
  2.65 above the best true value found (at the default-start fit's
  point or the escaped one). On 3 of the 4 the convergence warning is
  `frmtmb_conv_code` saying "a Newton step from the stop gains" 4.2e-5
  to 7.3e-4 "within grad_tol" (seed 20261210 also reports 5 of 6
  standard errors lost); on seed 20261209 no warning is raised
  (the reviewer's log, `dev/dstarts-rev-nest.log`, shows the message
  that the stop is treated as converged). Seed 20261212: alpha moved
  to 7.97 and the report is right to 4.3e-4. 20 ulp draws
  (y * (1 + 2e-15 k)) of seed 20261209: 20 of 20 escaped (alpha 2.4e5
  to 8.8e7) and reported a logLik 1.843 to 1.844 above the true
  maximum; of seed 20261212: 0 of 20. The reviewer's run of the same
  fits re-anchored the nested rule at the escaped point and read 222 to
  275, so the rule breaks there; the integral says the escaped point
  itself is 0.02 to 0.49 worse than the best point found on three seeds
  and 0.04 better on seed 20261213. The default-start nested fits of
  the same data take 35 to 95 s and warn `frmtmb_quad_unsettled` and
  `frmtmb_conv_gradient` on 4 of 5 seeds. HIGH by main's decision: the
  reported objective is above the maximum and the message reassures.
  CLOSED (2026-12-29) as HIGH: replayed on the five seeds from both starts,
  with and without the start check. The reported value is within 0.11 of the
  independent integral, where it was 1.26 to 3.14 off, and the 16 of 20 fits
  more than 2e-4 off all warn (frmtmb_quad_unsettled and
  frmtmb_cert_short). What is left is LOW: the rule does not settle at alpha
  13 to 21.
- MEDIUM. **The quantile_elf() automatic quadrature route stops on a rule
  breakdown instead of falling back to Laplace.**
  elf_quad_attempt() turns only class `frmtmb_quad_refused` into the
  Laplace fallback (R/families-quantile.R:723) and re-raises any other
  error. quad_fit()'s breakdown error carries `frmtmb_quad_kinked` or no
  class of its own (R/fit.R:2608-2611). The mechanism is shown by a
  forced breakdown (review of 2026-12-09, `dev/dstarts-rev-elfquad.R`,
  log `dev/dstarts-rev-elfquad.log`): with every `attempt()` of
  quad_fit() made to return NULL, frm() on a quantile_elf() model stops
  with class `frmtmb_error` only, while `quadrature = FALSE` fits the
  same data (logLik -115.4860181). No natural breakdown was found: 0 of
  48 automatic-route fits (smoothing 0.25, 0.05, 0.01 x group sd 0.7, 0
  x 8 seeds) broke down. The package's fuzz harness lists the breakdown
  as a known safe refusal (`FUZZ_KNOWN_REFUSAL` "quad-breakdown",
  tests/testthat/helper-fuzz.R), which the missing class contradicts.
  LOWERED to LOW (2026-12-29): no natural breakdown is known (0 of 48).
- LOW. **The kept runs of mixture_starts() and ald_polish() skip the
  stop checks every other kept run gets (by reading).**
  check_map_unbounded() and nonfinite_not_converged() run on the first
  stop, the quadrature sd restart, smooth_sd_refit() and sd_up_escape()
  (R/fit.R:2035-2036, 2089-2090, 2109-2110, 2128), but not on the run
  mixture_starts() keeps (R/fit.R:2155-2163) or the point ald_polish()
  returns (R/fit.R:2177-2185).
  CLOSED (2026-12-30): not reproduced on 24 fits; the check is asked at a
  kept start all the same.
- LOW. **Dead branch in mixture_starts_pick() (by reading).** Its first
  line returns the default when `tier[1L] == 1L && sticky`
  (R/mixture-starts.R:303). The only caller passes `sticky = travel`
  (R/mixture-starts.R:217) and calls it only when `run_jit`, which needs
  `!travel` (R/mixture-starts.R:178). So `sticky` is always FALSE there.
  CLOSED (2026-12-30): removed.
- LOW. **nl_restart_round() takes `saddle_floor` and never reads it (by
  reading).** R/par-template.R:809; its caller passes it at
  R/par-template.R:934. The roxygen above it describes a use.
  CLOSED in round R1 (lane nestq): quad_nest_fit() escapes on the
  Laplace objective before anchoring and a later restart is kept only
  where the rule anchored at its end gains (then re-settled);
  dstarts-nest.R: 0 of 30 runs above the reference (0.88.0: 24 of 30),
  new core test pins it on 20 ulp draws.

### From lane dcert

The three MEDIUM items are runs (punch round 1,
`dev/dcert-repro.R`, `dev/dcert-repro-hmm.R`, logs
`dev/dcert-out/repro.log`, `dev/dcert-out/repro-hmm.log`; the first two
reproduce the review's `dev/dcert-rev-seexpl*.R` with own data). The four
LOW items are readings of the code and the help pages at bb39de74
(`dev/dcert-findings.md`, sections 3 and 4). The phase 1b item below is
a run on lane dcorpus's corpus (`dev/dcert-probe.R`, findings 6.1).

- MEDIUM. **A "Boundary fit" message certifies gp() fits that are short
  of their maximum, and is their only signal.** On the corpus cases
  `d-gp-hbypois` (short by 1.62) and `d-gp-hsgp-sigz` (short by 35.5)
  every draw (20 of 20 each, baseline-088) raised no warning and only
  the messages `frmtmb_gp_basis` / `frmtmb_gp_white`, whose text opens
  "Boundary fit: the approximate gp() term ... is at the white limit of
  its basis" and says the field's SEs are NaN because the likelihood
  stays level there. The reference maximum lies elsewhere, so the
  message tells the user that a short fit is a boundary fit.
  `gp_basis_message()` turns the message into a warning only when
  `check_convergence()` doubted the stop (`gp_stop_doubted()`), and here
  it did not. On d-gp-hbypois the stop is not a strict maximum:
  `theta_2` has an absolute curvature of 9.6e-7 and a +4 step, polished,
  reaches the reference basin (phase 1b review, coordinate probe).
  Three jittered starts (sd 3) found the higher point on 12 and 17 of
  the 20 draws.
  CLOSED in round R1 (lane cert): an edge on a fit that is not certified
  is not said on its own; with lane flat's flat test on the merged
  0.89.0 build, d-gp-hbypois is "undetermined" on 20 of 20 draws, with
  one frmtmb_cert_undetermined warning (reasons flat, gp_basis,
  gp_white), no edge message, and the SEs of sdgp(gpx2) and lscale(gpx2)
  NaN (dev/rel089-ms3-flat.R)
  REOPENED by the 0.89.0 flat fix (dev/rel089-log.md, "Flat fix"): main
  decided "one direction, one verdict" on 2026-12-10, so the flat test
  does not read sdgp(gpx2) and lscale(gpx2), which the gp_basis edge and
  the boundary (gpwhite) name; d-gp-hbypois and d-gp-hsgp-sigz are again
  "edge" with the "Boundary fit" message on 20 of 20 draws each
  (dev/rel089-flatfix/join.log). test-gp-white-limit.R pins the same
  reading at its point as a correct edge; only a search from other
  starts tells them apart (R2).

- MEDIUM. **A non-zero optimizer code next to separation silences the
  SE check for every parameter.** `fit_assembled()` sets
  `se_explained = "convergence"` from ANY entry of
  `check_convergence()`'s warnings (R/fit.R:2228-2231), and separation
  with a non-zero code returns its message there (R/fit.R:7777-7779);
  `se_check()` then reports nothing. A bernoulli GLMM with a separating
  indicator and a group sd at 0 (seed 2028, 400 rows, 20 groups): the
  default run (code 0) gives `frmtmb_separation` and
  `frmtmb_boundary_fit` on 20 of 20 ulp draws; the same nlminb run
  reported with code 9 gives `frmtmb_separation` only on 20 of 20,
  objective 191.631376466 both ways. The boundary verdict is on a
  parameter the separation does not name. `separation_check()`'s
  roxygen records code 9 under OpenBLAS on a separated fit, so the loss
  can depend on the platform (the run forces the code; OpenBLAS not
  run). The importance-rounds, "Hessian is not positive definite" and
  sawtooth warnings set the same flag (reading).
  CLOSED (2026-12-29): only a verdict that the stop is short sets the flag
  now. Four separated bernoulli fits with (1 | g) give the same warning
  with nlminb's own code and with code 1 forced on every run.
- MEDIUM. **A family fit check or the nonlinear flat message removes
  every lost-SE verdict, not only its own parameters.**
  `se_explained_pars()` returns `family = TRUE` for these, and
  `se_report()` then drops every lost parameter but a bound-held one
  (R/se-check.R:3629-3632). `y ~ a + b + c * x`, `a ~ 1 + (1 | g)`,
  no group effect (seed 79, 240 rows, 15 groups): the unclassed alias
  warning and no boundary message on 20 of 20 ulp draws, although the
  analysis lost `boundary`; without the alias, `frmtmb_boundary_fit` on
  20 of 20. Objective 101.1147038 both ways.
  CLOSED (2026-12-29): `se_explained_pars()` names parameters only, and the
  certificate, summary() and diagnose() each name both causes on this
  design (seed 80).
- MEDIUM. **frmtmb.latent's `hmm_starts()` muffles its refits'
  conditions and calls a refit "converged" that `frm()` warns on (shown at
  `frmtmb_control(grad_tol = 1e-9)` only).** It
  refits under `suppressWarnings(suppressMessages())`
  (R/hmm-starts.R:422) and judges each refit by its own relative test
  on the raw gradient (`max|grad| / max(|logLik|, 1) <= grad_tol`,
  lines 433-441), not by `check_convergence()`. On probe D4 of
  `test-hmm-starts.R` with `frmtmb_control(grad_tol = 1e-9)` and seed
  4101, refits 5 and 6, listed "converged", each raise
  `frmtmb_conv_gradient` when run alone from the same start (the same
  log-likelihoods as the table); the `hmm_starts()` call raises
  nothing. The fit returned as `$best` loses its own conditions the
  same way (there refit 1, which is clean). `?hmm_starts` says
  neither.
  CLOSED in round R1 (lane cert): separation is an edge and no longer
  sets se_explained; the code-9 report gives separation and the group
  boundary on 20 of 20 draws (0.88.0: separation only), test-cert.R
  CLOSED in round R1 (lane hmmst): the refits' warnings and messages
  reach the caller once per class with their classes and refit indexes;
  a refit frm() warned on is "warned", and $best is chosen after the
  loop from the whole table: the original if within mode_tol of the top,
  else the highest unwarned candidate, else the highest warned one
  (probe D4, grad_tol 1e-9, seed 4101: frmtmb_conv_gradient of refits 5
  and 6 now raised). At the release (consolidation): the class is
  frmtmb_cert_short; "warned" is a certificate that is not "certified"
  or "certified, edge", the original's included, so a doubted original
  is displaced by a candidate refit that is not warned; a certificate
  condition is raised once per class and reasons.
  CLOSED in round R1 (lane sedrop): each verdict records the parameters
  it names (se_explain()) and se_report() drops only those; run R2
  boundary message 20 of 20 beside the alias (0.88.0: 0 of 20).

- LOW. **`?frm` says the SE check always runs at the fit.** The `se`
  argument reads "Either way the fit builds the Hessian at the optimum
  and warns when a parameter has no standard error". On a mixed model
  above `se_check_at_fit()`'s work rule (more than 10 outer parameters
  and `4 * np > 0.25 * evals`) the build and the warning wait for the
  first SE use, as `?frmtmb_control` (`check_se`) and the diagnostics
  vignette say.
  CLOSED (2026-12-30): ?frm names the deferral.
- LOW. **The main fit-correctness warnings carry no class of their
  own.** The lost-SE warning (`re_check_act()`), the "Hessian is not
  positive definite" and importance-rounds warnings of
  `check_convergence()`, `warn_nonfinite_cov()`,
  `solve_joint_precision()`, the nonlinear flat-direction warning and
  eight family fit checks are `frmtmb_warning` only, so a caller cannot
  catch or silence one of them by class, while the boundary message
  and the convergence warnings have classes. 161 unclassed warning and
  message sites in all (`dev/design-d089/dcert-unclassed.tsv`).
  CLOSED (2026-12-30): frmtmb_se_lost and frmtmb_importance_ess are the new
  classes; the others had one.
- LOW. **`diagnose()`'s "No convergence problems detected" and
  `frm()`'s verdict can disagree.** The line needs code 0, so a fit
  that `frm()` called converged at the maximum
  (`frmtmb_converged_at_max`, nlminb code 1) never prints it; the line
  also ignores `extreme_theta` (R/confint.R:2089). (Amended in punch
  round 1: `flat` was listed too, but it is computed only when `pdHess`
  is FALSE or an SE is not finite, R/confint.R:1867, which already
  withholds the line.)
  CLOSED (2026-12-30): only refit() and frm_allfit() reach the line; it is
  withheld there beside an extreme theta.
- LOW. **The diagnostics vignette reads `frm_allfit()` agreement as
  evidence.** Step 4 says optimizers that agree "usually" mean a flat
  ridge and "not a wrong answer"; `?frm` says `frm_allfit()` cannot
  show a higher maximum, since it starts every optimizer from one
  point. No code measures the vignette's claim.
  CLOSED in round R1 (lane cert): the lost-SE, not-PD and failed-Hessian
  warnings are frmtmb_cert_se, the nonlinear alias warning
  frmtmb_cert_undetermined, the importance-rounds warning
  frmtmb_cert_short; the family fit checks, warn_nonfinite_cov() and
  solve_joint_precision() keep no class (out of R1's list)
  CLOSED in round R1 (lane cert): diagnose() prints the certificate, the
  same verdict frm() raised, in place of the line
  CLOSED in round R1 (lane cert): `se` says when the check waits and
  that a short stop keeps sdreport()'s SEs
  CLOSED in round R1 (lane cert): step 4 says agreement shows a local
  maximum, not the highest; step 7 says the gain is local

### From lane dcond

- **MEDIUM. A cumulative REML fit with a centered random slope stops
  0.066 nats short along its first threshold on every draw, with code 0
  and no convergence warning; on 22 of 40 draws nothing at all is
  said.** `yc ~ x1 + ... + x7 + (1 + v | g)`, `cumulative()`, REML, x
  on [1, 2], v = 2000 + 3 z, 300 rows, 30 groups, seed 7, x moved by k
  ulps (k = 0..39). The default fit stops at tau_raw_1 = 0.61. Along tau_raw_1 alone (the other outer
  parameters held, the inner problem solved again at each point) the
  objective falls by 0.0663 to its 1-D optimum near 9295; a refit from
  there with `autoscale = FALSE` converges (code 0 on 40 of 40, max
  |gradient| at most 1.24e-5) at 241.588413 on every draw, 0.0663 below
  the default's 241.6547. That is 66 times grad_tol, and tau_raw_1 moves
  by about 0.37 of its conditional sd (25462). What the user is told
  depends on the draw: 14 of 40 get the SE check's "tau_raw_1: a step
  along it raises the log-likelihood" (true), 4 get "the likelihood is
  flat along it" (not true: the conditional sd is finite), and 22 get no
  warning. x1..x7 lose their SEs on the 18 that warn. An optimizer stop
  along a near-flat threshold, not an SE fault. `dev/dcond-axisgap2.R`
  (log `dev/dcond-out/axisgap2.txt`, warning texts
  `dev/dcond-out/axisgap2-msg.txt`); first seen by
  `dev/dcond-axisgap-probe.R`, whose "1.422e-4" was a scan of steps of at
  most 10 and understated the shortfall.
  LOWERED to LOW (2026-12-29): 7 of 12 draws are still short by 0.066, 2 of
  them (draws 4 and 8) with the boundary message only. The gain is along a
  first threshold of 9295 beside raw powers x..x^7; the inner solve for
  the coefficients does not follow a move of the threshold there.
  CLOSED (2026-12-29): `flat_axis_escape()` follows such an axis to its
  maximum. The fit reaches 241.588413 on 8 of 8 draws, with no warning. The
  same silent stop was 1.25 short on `test-se-axis.R`'s K = 2 design without
  `(1 | g)` and 0.33 on its K = 3 design with it; both reach the maximum.
- **MEDIUM. At the maximum, the same fit keeps a threshold SE that is
  provably too small, in silence, or loses every coefficient's SE.**
  This duplicates in part the 0.88.0 item "An unresolved row of a
  centered fit's outer Hessian keeps a wrong standard error, or loses
  it, in silence" and the comment at R/se-check.R:2695-2699 ("lost
  'flat' on 11 of 20 draws or kept at 0.88 to 1.28 of its standard
  error"), on a construction where the kept SE is far further off. The
  model and draws of the item above, refitted at the maximum (start at
  the 1-D optimum, `autoscale = FALSE`): the outer Hessian is taken in
  outer_re_basis()'s centered coordinates on 40 of 40 draws; 19 lose
  x1..x7 with a warning; 21 are silent with every SE, and their
  tau_raw_1 SE is 1637 to 38611. The conditional sd of tau_raw_1 at the
  maximum, from second differences of the objective at steps of 3000 and
  1500 (both 25462), bounds a marginal SE from below
  ((H^-1)_ii >= 1 / H_ii for a positive definite H), so 20 of the 21
  silent SEs are too small by 4 to 16 times. The same refit with
  outer_re_basis() replaced by NULL in the process (the Hessian then in
  par_units) loses nothing and gives 25464 to 25466 on 40 of 40.
  `dev/dcond-axisgap2.R`.
  CLOSED (2026-12-29): the row is measured again from the objective in the
  centered coordinates too. 25464 to 25466 on 8 of 8 draws, against the
  conditional 25462, and nothing is lost.
- **LOW. On a fit the optimizer steps in a design basis, the
  convergence check's trip wire fires at the maximum on every draw.**
  poisson `y ~ x + (1 | g)`, x = 1e6 + z, 400 rows, seed 101, 20 ulp
  draws: max |g x par_units| reads 1.15e-3 to 2.97 (above grad_tol on 20
  of 20) where the optimizer's own coordinates (opt_coords()) read at
  most 6.9e-6, so each fit pays for grad_verdict()'s headroom Hessian;
  none warned. On route (b) (`y ~ x + (1 + x | g)`, x = 2000 + 3 z) the
  check reads 3.3e-2 on 20 of 20. A cost, not a wrong verdict.
  `dev/dcond-coords-probe.R`.
- **LOW. `optimizer = "optim"` gets no `par_units`.** run_optimizer()
  hands L-BFGS-B no `parscale`, while the convergence check, the outer
  Hessian and newton_polish() read the units. Run on a gaussian
  `y ~ x + (1 | g)` with x = 1e-4 z (autoscale units on): the objective
  is within 1.4e-10 of nlminb's on 20 of 20 draws, so no effect is
  measured yet; a case where it matters is not constructed.
  `dev/dcond-coords-probe.R`.

## Filed at the 0.89.0 release (2026-12-11)

Record: `dev/round-20261209.md`. Lane hmmst filed no new item.

### From lane cert

- LOW. **A short verdict raised outside check_convergence() does not
  suspend the SE analysis.** Design section 4 says the SE level does not
  use the SE analysis at a stop that is not certified, but only
  check_convergence()'s short reasons set `se_explained =
  "convergence"`. The short reasons raised by the nonlinear restart and
  pole paths (nl_pole, nl_pole_wall, nl_pole_carried, nl_pole_refused,
  nl_saddle, nl_local, nl_multistart_unsettled), the gp() white-limit
  warnings (gp_basis_short, gp_white_short) and elf_scan_late()'s
  laplace_sawtooth leave it on, so an SE warning can fire beside them.
  0.88.0 behaves the same (those classes never set the flag). Found by
  the review of round R1 (lane cert, reading). For R2.

### From lane flat

- LOW. **The flat test reads an exact alias at the first-order error
  of the stop.** The test file's own alias construction (two labels of
  one factor) under ML, data seeds 1 to 20, draw 0: missed on 7 of 20
  (ratio 1.26e-6 to 5.03e-6 and -1.59e-6 to -2.31e-6, max |gradient|
  5e-5 to 3.6e-4); REML is flagged on 20 of 20. All 7 misses are warned
  by the SE check ("the likelihood is flat along them"). Polishing seed
  1's stop (objective change 7.2e-11, max |gradient| 8.7e-6) moves its
  ratio from 2.175e-6 to -5.6e-8. A bilinear alias reads a ratio
  proportional to the stop's gradient (max |g| 0.824 to 8.1e-7: 2.3e-3
  to 1.3e-9). n-skewn-three-bodies over data seeds 107 to 126: 16 of 20.
  A gradient-aware tolerance or a reading at a polished point is a
  design change for main; raising the constant is not supported (ML
  seed 18 reads 5.03e-6). Evidence: review `dev/reviews/2026-12-09-flat.md`
  finding 1, `dev/flat-rev-probe2.log`, `dev/flat-rev-probe4.log`.
  Lowered to LOW (2026-12-30): two terms on one factor are now named by an
  exact rule that reads no Hessian (re_alias_outer()), and the other kinds
  warn on every seed (the entry above, "An alias with no exact null").
- LOW. **The flat test's Richardson Jacobian costs 8 Laplace gradients
  per outer parameter.** Poisson, n = 4000, `(1 | g)` with 200 levels,
  ML: 10 covariates (np 12) 0.65 s against frm()'s 1.02 s (0.64 times);
  40 covariates (np 42) 5.17 s against 1.86 s (2.78 times). The corpus
  controls (np at most 20) cost 1.321 times frm() summed, inside the
  round's bound, so wide random-effect designs are where it exceeds it.
  Evidence: review finding 7, `dev/flat-rev-probe.log`.

### From lane nestq

- MEDIUM. **The nested rule does not settle on a skew normal whose maximum has
  alpha above about 10.** skew_normal over `(1 | ga/gb)`, the dstarts-nest.R data
  (96 rows). From the default start, and after the R1 fix also from alpha = 0, 4
  of 5 data seeds end with `frmtmb_quad_unsettled` and `frmtmb_conv_gradient`
  (rule gradient 0.035 to 0.51 after 7 to 12 rounds), at 16 to 84 s a fit. The
  reported value is 0.042 to 0.52 short of the reference, the higher of an
  interior maximum of the independent integral and its closed-form half-normal
  limit. It is never above the reference. The reported value is the rule
  anchored at the estimate, which can sit on either side of the integral at that
  point within the warned rule error. Seed 20261211 (alpha = 0 arm): the logLik
  is 0.0216 above the integral at its own point, with a stated rule error of
  about 0.03. At alpha 20 to 50 the 31 x 31 rule itself reads 0.003 to 0.036 off
  the integral. In the R1 design search, 14 of 16 run-off designs end the same
  way. The Laplace Gaussian anchors the rule poorly near the density's
  near-step edge.
  Replayed 2026-12-30: still so, warned. Seeds 20261210, 20261211 and
  20261213 end with frmtmb_quad_unsettled and a "short" certificate after 79
  to 99 s.
  Measured (2026-12-30): error of 11 x 15 nodes 1.8e-4 at alpha 8, 9.3e-2 at
  20 and 0.83 at 40; 21 x 31 nodes give 2.2e-7, 1.5e-3 and 8.8e-2 at 4 times
  the cost. The supremum is at the limit on 4 of the 5 filed seeds, and the
  fit says so. A fix needs nodes that follow the kink.
- MEDIUM, R2 scope (the start check). **A skew-normal fit stops quietly at an
  interior local maximum when the supremum is the half-normal limit (alpha ->
  infinity).** dstarts-nest.R, seed 20261212, quadrature = TRUE: every fit from
  either start, on both builds (2 arms and 20 ulp draws), ends at alpha 7.99 with
  code 0 and no warning. The integral's interior maximum is 154.6517475 (two
  routes agree to 2e-7). The closed-form limit is 154.6475739, 4.17e-3 higher;
  the general integral at alpha 1e6 there gives 4.06e-3. The fits are 4.4e-3 to
  4.6e-3 short of it. Seeds 20261210, 20261211 and 20261213 also have their
  supremum at the limit; those runs are short and warned. Why R2: the stop is a
  regular interior local maximum, not flat. B1's flat test and the local
  verdicts correctly certify it as local, and only agreement of starts (A2/B2)
  can see a higher point at the limit (review 2026-12-10, section 10). Not tested
  whether the Laplace route does the same.
  CLOSED (2026-12-30): the half-normal limit is maximized in closed form and
  compared on both quadrature routes, reason `skew_limit`. Against direct
  integration, 40 nested designs: 16 warn, all below the limit, and no other
  is.
- LOW. **The nested loop settles after 0 rounds at the Laplace end where the rule
  is flat in alpha near 0, and the fit is warned.** Four designs of the R1 design
  search (`y ~ x + (1 | ga/gb)`, skew normal: 6x4 shape 2 seed 3, 8x4 shape 2
  seed 3, 8x4 shape 3 seed 4, 6x4 shape 5 seed 2). The alpha = 0 arm was silent
  on 0.88.0. After R1 it ends where the default start ends on both builds: the
  SE check names alpha (theta_2 on the fourth), and the fit is 3.6e-5 to 2.7e-4
  lower, all within 1e-3 (CORRECT-QUIET -> CORRECT-WARNED). The default start
  already did this on 0.88.0.
  Replayed (2026-12-30): same values; the design that is 0.157 below the
  half-normal limit says so.
- LOW. **One nested skew-normal design stops at alpha -0.109 after the Laplace
  escape, where the frozen rule had run off to -5.0e7.** `y ~ x + (1 | ga/gb)`,
  8 x 2 groups of 2 rows, shape 5, seed 3 (the lane's design search): 0 rounds and
  an SE warning. Not measured: whether the integral's supremum there is at alpha
  -> -infinity, which would leave the fit short.
  NOTE in round R2 (lane startchk): the start check does not reach the
  limit: all starts stop at the interior maximum, 0.004354 below the
  supremum (reach 17); SHORT-SILENT on rellib-r31 and on the R2 build.
  The item stays open.
  CLOSED (2026-12-30) by the same check: the maximum is at alpha to -Inf.

### From lane sedrop

- MEDIUM. **A prior whose density is infinite at an edge of its
  support has no check: the penalized objective is unbounded, and the
  fit can stop at a local mode.** `bernoulli()` `y ~ z`, `y = z > 0`
  (100 rows, seed 801), `gamma(0.5, 1)` on the slope, no bound: code 0
  at slope 6.189, objective 13.40. With the slope held at 1e-64 and the
  intercept re-fitted, the objective is -3.80, and it falls without
  bound as the slope nears 0 (log density `-0.5 log b`).
  `box_end_density()` and the open-end rescue act only where a bound
  sits at that end. On these data the fit is warned only because the
  separation verdict fires (0.88.0, and this round's rule, which leaves
  such a prior out of `sep_prior_stops()`), and that warning's text
  (the likelihood rises without end) is wrong for it. On data that are
  not separated, nothing is said. Pre-existing; not caused by this
  round.
  LOWERED to LOW (2026-12-29): on data that are not separated the fit says
  frmtmb_prior_unbounded, as brms does, and reports the inner mode, which
  is the point a user wants.
- LOW. **A flat prior with `lb`/`ub` on a separating coefficient and
  `uniform()` with the same bounds get different verdicts.** Same data,
  slope bounded to [-5, 5]: the objectives differ by the constant
  `log 10` (9.6305 against 7.3280), and both fits stop at slope 5.
  `uniform(-5, 5)` gets the bound verdict (intercept SE 0.4621, slope
  "bound"). `set_prior("", class = "b", lb = -5, ub = 5)` gets the
  separation verdict, with both SEs NaN. The separation certificate
  reads a prior's density but not a user's bound.
  CLOSED (2026-12-30): both give the bound verdict.

### From the consolidation

Runs on the merged build (rellib-r30), scripts `dev/rel089-ms*.R`,
outputs in `dev/rel089-log/ms/` (not tracked); the record is
`dev/round-20261209.md`.

- HIGH. **The flat test's "undetermined" fires on identified but
  ill-conditioned fits, and folds edge verdicts into it.** Wired into
  frm() on the merged build, `cert_flat_check()` read ratios of 1e-11
  to 1e-17 at unit diagonal on fits whose standard errors the SE check
  resolves and the tests pin as right (a covariate far from zero, ratio
  2.29e-12; raw polynomials; shifted columns), and folded edge verdicts
  on the same direction into "undetermined" (a gp() field at its
  basis's white limit, Frechet nu at 1, separation, `1 | id`). The
  whole-suite scan: 11 core files, 87 failed expectations, every
  extension clean.
  CLOSED in round R1 (consolidation, flat fix): the parameters another
  verdict names are held out of the test (one direction, one verdict);
  a natural flat reading is cleared only by a re-read at or above
  cert_flat_tol (the SE check's tier-4 spectrum, the design re-read, or
  the tier-3/4 spectrum). The 11 files pass; test-se-reparam.R's identified
  body fit keeps a false "undetermined" under its allowance (see the
  MEDIUM below). Record: `dev/rel089-log.md`, "Flat fix".
- MEDIUM. **An "undetermined" flat verdict left the named parameters'
  standard errors finite.** `?frmtmb-certificate` says they are not
  finite. On the merged build before the fix, d-alias-ri-reml (sd_g,
  sd_g2) and d-nl-ridge-weakprior (c0, a, k) kept finite SEs.
  CLOSED in round R1 (consolidation, flat fix): the named SEs are NaN
  (sdr_flat_lost()), and the other parameters take the inverse without
  the flat directions (flat_kept_cov()): d-nl-ridge-weakprior draw 0
  theta_1 0.3048 (15.77 before), d-alias-ri-reml sigma 0.04311.
- LOW. **A non-zero code beside a held separation reads
  "undetermined" alone.** d-sep-linear-prior's data with
  `normal(0, 1e7)` on z: every one of 20 draws stops at "singular
  convergence (7)" with z at 776.01 and the largest gradient 1.26e-8.
  se_boundary_stop() takes the stop as one whose lost directions a
  boundary explains, so the code verdict does not run and no
  `frmtmb_cert_short` fires. Lane cert's review expected "short" there;
  the reading here is that the objective is at its maximum to rounding
  along a direction of curvature 1e-14, which "undetermined" says.
- LOW, for R2. **`cert_prior_concave()` takes a "vec" prior (one
  density per threshold) as not log-concave.** Conservative: the fit's
  tier is T2 where it may be T1. A density of kind "flat" is now
  log-concave (test-cert.R).
  CLOSED in round R2 (lane certlow): a "vec" is log-concave when each of
  its densities is; a fit's prior holds one row per threshold, so no
  fit's tier changes (the per-threshold reading was already right);
  test-cert.R
- LOW. **`hmm_starts_scale()` reads the original fit's `confint()`
  inside `suppressWarnings()`.** Where the original's SE check waits
  for the first SE use (more than 10 outer parameters), that call may
  be the one that runs it, and its warning is then lost. Not measured
  (lane hmmst's question).
- LOW, record. **A coefficient at the end of its range where the
  maximum likelihood estimate does not exist is level "SE".** The class
  table maps that warning to `frmtmb_cert_se`; the design's section 4
  lists "a coefficient at the end of its range" under edge (lane cert's
  review).
  CLOSED in round R2 (lane runoff): one rule, a parameter at the end of
  its range with no maximum (SE NaN, the others those of the limit
  model) is edge, as separation is; a mean coefficient run off is now
  reason "runoff", class frmtmb_cert_edge (BREAKING in NEWS); limit_rise
  stays se.

### From the flat fix of the consolidation

Record: `dev/rel089-log.md`, sections "Flat fix" to "V1 to V3"; review
`dev/reviews/2026-12-10-flatfix.md`.

- MEDIUM. **A short gp() fit reads, at its point, as a field at its
  basis's white limit.** d-gp-hbypois and d-gp-hsgp-sigz (40 silent
  draws, short of a maximum 1.6 and 35.5 higher elsewhere) give the
  gp_basis edge and the boundary (gpwhite) on exactly the sdgp and lscale
  that the flat test reads at 1.35e-8 and 1.08e-9; test-gp-white-limit.R
  pins the same reading as a correct edge. Nothing at the point separates
  them; a search from other starts would. R2, its first lane (the
  user's decision of 2026-12-11, shipping 0.89.0 with these 40 draws
  silent).
  CLOSED in round R2 (lane startchk): The start check moves both cases:
  d-gp-hbypois 20 of 20 CORRECT-QUIET, d-gp-hsgp-sigz 20 of 20
  CORRECT-WARNED (score2.log). Before: 40 draws silent.
- MEDIUM. **Where a nonlinear body's design reading is too asymmetric to
  trust, the flat test cannot tell ill-conditioning from a ridge.**
  test-se-reparam.R's identified body beside a degree-6 raw polynomial
  (seed 2, A = 0.05) reads 6.1e-14 in its coefficients' coordinates, and
  its design re-read is refused (asymmetry 6.6e-3); it is called
  undetermined, and its correct SEs (within 0.6 percent of lm()'s with A
  and k held) become NaN. The test's allowance takes the warning, by
  main's decision. The same refusal on d-nl-ridge-weakprior's ridge is
  right. A probe along the asymmetric reading's weakest eigenvectors
  confirmed the body and also cleared the ridge (review V1: directions 1
  to 9 degrees off the flat subspace). R2.
  This is a known exception to the user's rule that a check must not warn
  on a correct fit. Main decided it; it is to be reported to the user.
  CLOSED in round R2 (lane certlow): a design re-read refused as too
  asymmetric falls back to the natural Hessian in the coordinates of the
  design blocks that enter the body affinely, and a design reading
  clears only at >= 1e-3; test-se-reparam.R's body (seed 2, A = 0.05) is
  certified on 15 of 20 ulp draws (0.89.1: undetermined, SEs NaN) under
  the reference BLAS and OpenBLAS 0.3.26 and 0.3.32, SEs within 1% of
  lm()'s, the test's allowance removed; test-fit-restart.R's
  Michaelis-Menten ridge (seed 9002) keeps its flat verdict on the 7
  draws without nl_limit, as on 0.89.1 (a re-read in all coordinates
  cleared it at 0.974); d-nl-ridge-weakprior keeps its flat verdict on
  19 of 20 draws and pins 77 and 81 on 5 of 5 each, as before;
  test-se-reparam.R
- MEDIUM, R2. **A ridge fit stops 267 below its maximum and no check
  says "short".** test-fit-restart.R's `off` fit ("a fit beyond a band is
  restarted past its other end on any ridge") stops where only
  a / sinh(b) is determined (b -16.2; the objective moves by 3.3e-5 to
  5.4e-4 for b moved by 0.5 to 2 with a / sinh(b) held). The flat
  verdict (natural 6.18e-8) is its only signal, and it is right; the
  stop is also 267 below the maximum, which nothing reports. On 0.87.1
  the stop raised no condition. Outside the flat fix's scope.
  LOWERED to LOW (2026-12-29): only with `nl_starts = FALSE`, which turns off
  the starts that find the maximum. The default fit reaches it on 12 of 12
  data seeds; with the switch off all 12 stop 248 to 319 short and all
  warn frmtmb_cert_undetermined.
- LOW. **A poisson fit whose coefficients run off together along a ray
  level to 1e-6 reads undetermined.** test-se-limit.R's `y ~ x`, two
  counts 1e-3 apart at x = 15: a finite maximum, 1.22e-8 in the design's
  coordinates, (Intercept) and x NaN; at 1e-4 and 1e-5 apart the SE check
  loses the same two as "flat" and the level is "SE". Defensible; the two
  verdicts should agree.
  CLOSED in round R2 (lane certlow), by main's decision (BREAKING): a
  standard error the SE check loses because the data do not determine
  its direction (the exact design null, or the flat subspace where the
  flat test confirms it and the likelihood does not ignore it on one
  side only) is undetermined, reason lost_flat; a loss along an exact
  null (a fixed design's, a mo() step no row reads, the split of two
  gaussian group terms on the same columns; a Student-t block or another
  package's structure pairs with nothing) is lost_flat whatever source
  tier 3 gave it and whatever the flat test reads; a loss at an edge
  keeps lost_se and a loss another verdict names keeps that verdict's
  level; test-se-limit.R's fit at counts 1e-3, 1e-4, 1e-5 apart is
  undetermined on 20 of 20 ulp draws each (0.89.1: undetermined, se,
  se); `(1 | g) + (1 | g2)` with g2 a relabeled g, seeds 1:8 ML and 1:2
  REML, undetermined on 10 of 10 under the reference BLAS and OpenBLAS
  0.3.26 and 0.3.32 (0.89.1: 4 of 10); the 518 flat-loss calls of the 64
  suite files: 339 alias or ridge (lost_flat), 159 edge, 10 held, 10 not
  confirmed by the flat test (none an exact alias); corpus [JOIN]: 10
  DEFECT draws in 4 cases move from se to undetermined, 9 off the
  maximum or already short and 1 an exact group-term alias, 0 controls;
  test-se-limit.R, test-cert.R, test-cert-flat.R
- LOW. **nl_limit carries no parameters, so the flat test names its
  direction again.** test-fit-restart.R's binomial Michaelis-Menten fit
  (Vm 3.1e7, K 1.1e8, code 1): one condition with nl_limit (pars empty)
  and the flat verdict on Vm and K (1.22e-9). nl_limit should name its
  parameters so the flat test holds them (review F8).
  CLOSED in round R2 (lane certlow): nl_limit names the coefficients it
  moved and makes their SEs NaN; test-fit-restart.R's fit, seed 9002, 20
  ulp draws: parameters on 13 of 13 nl_limit draws (0 before), a second
  flat verdict on 0 of those 13 (13 before), SEs NaN on 20 of 20; a
  forced code-0 stop reads exactly nl_limit with NaN SEs;
  test-fit-restart.R
- LOW. **The verdict on an exact alias depends on the start.**
  d-alias-ri-reml from log sd_g2 starts of -4, -8, -12 reaches the same
  objective (281.72031059) and ends "certified" (sd_g2 0.018, ratio
  3.06e-4, theta_2 SE 5583), "edge" and "edge" (sd_g2 3e-4 and 6e-6)
  (review question 1, `review/out/probe1.log`). A limit of the 1e-6
  reading near a boundary (R2).
  Replayed (2026-12-30): a start at a log sd of -6 or below stops at sd 0, a
  boundary maximum with the same likelihood.
- LOW. **The flat text opens "At the optimum" on a stop the certificate
  calls short** (test-fit-restart.R's pole carried by one row). Say "At
  the reported point".
  CLOSED in round R2 (lane certlow): the flat test's text and the
  nonlinear alias text say "At the reported point"
- LOW. **The natural reading misses the same nonlinear ridge on other
  data.** d-nl-ridge-weakprior's construction at data seeds 78 and 79,
  stopped at k = 20 to 80 (review probe7 (b)): 31 fits "certified",
  natural ratios 2.1e-6 to 8.9e-5, the same as the function before the
  fix. The corpus case is one point of a family the 1e-6 reading covers
  only in part. R2.
  CLOSED in round R2 (lane startchk): d-nl-ridge-weakprior, seed 78 and
  seed 79: 20 of 20 CORRECT-WARNED each (score2.log).
- LOW. **Two Newton thresholds for one quantity.** quad_settle()
  settles a failure-code stop at a Newton gain up to 1e-5, with no
  allowance for flat directions; the fit-end check calls a point a
  maximum up to 2e-5 plus that allowance. For a gain between the two,
  the unsettled warning says "not the maximum" while the certificate
  says certified. Use one threshold (flat-fix review 4, P4). R2.
  CLOSED in round R2 (lane certlow): quad_settle() uses the fit end's
  bound, min(conv_at_max_tol, grad_tol) plus its flat allowance; at
  Newton gains 1.2e-5, 1.5e-5 and 1.9e-5 the two disagreed (3 of 7
  gains), after 0 of 7; test-quad-anchor.R
- MEDIUM. **On OpenBLAS, vcov()'s ordinal-threshold block sets NaN on
  rows no verdict names.** It marks a row lost when it leans slightly on
  a flat verdict's directions; on OpenBLAS the flat eigenvectors carry
  small components of other parameters (the mixture's mu2_Intercept[1]
  and mu2_x, whose outer variances with the flat directions removed,
  0.8137 and 1.155, match the SE check's). Affects every flat verdict
  (flat-fix review 4, Q2). R2.
  CLOSED in round R2 (lane certlow): the directions a flat verdict
  stores for the SE path carry 0 on parameters the verdict does not
  name; a cumulative fit with a built flat direction loading 1e-3 or
  0.05 on every other parameter: NaN on Intercept[1:3] and x on 20 of 20
  ulp draws before, none after; the original OpenBLAS fit no longer
  raises a flat verdict on 0.89.1, so the natural case is not
  reproduced; test-cert-flat.R
- LOW. **On fits with random effects, the natural reading misses exact
  variance aliases.** An exact alias of two group sds: 75 of 80 fits read
  outside the flat band (flat-fix review 4, Q3). R2.
  The alias part is done (2026-12-30): named from the design, no Hessian
  read.
- HIGH, silent wrong value. **A lost ordinal threshold showed a standard
  error of 0 and an interval of zero width.** On the reference BLAS, a
  three-component ordinal mixture's mu3_Intercept[1], which the SE check
  lost ("flat"), read 0 in vcov(), and fixef() and summary() gave the
  interval [-735.74, -735.74]. The same on 0.88.0 (flat-fix review 4, Q1).
  CLOSED in round R1 (flat-fix review 4): in `brms_fixef_extra_vcov()`, a
  row with a nonzero design row and a variance not above 0 is NaN, as
  `sdr_nan_nonpos()` treats `cov.fixed`; no other number moved. NEWS says
  so.

### From the release review

Review `dev/reviews/2026-12-12-rel089.md`, items L10 and L11; the final
runs are in `dev/rel089-log.md`, "Final runs".

- HIGH, R2. **The run-off cutpoints of ordbeta() and of thres() with an
  empty category keep finite standard errors under the "se" verdict.**
  The release review's F1 fix made both fit-end warnings records of
  level SE (reasons ordbeta_no_max and thres_unplaced), but the
  cutpoints they name keep finite numbers in vcov(), fixef(), summary()
  and confint(): 8870 for a thres() Intercept[3]. Every other verdict
  that says a standard error does not exist shows NaN (separation, a
  boundary, the flat test, a degenerate mixture component). Set the
  named cutpoints' SEs to NaN with their reason, as `sdr_sep_lost()` does
  for separation; the level can then be edge (`dev/rel089-log.md`,
  "Release review F1").
  CLOSED in round R2 (lane runoff): the named cutpoints are NaN with
  reason "runoff" in vcov(), fixef(), summary() and confint() through
  se_runoff_lose()/sdr_runoff_lost(), at level edge; on 20 ulp draws of
  five run-off fixtures every named SE is NaN, every other SE identical
  to rellib-r31 (to 15 significant digits), and predictions hold the
  run-off directions (moved at most 7.35e-08); a prediction loses its SE
  only where the run-off moves it by more than 1e-3 of it per unit
  (fitted() of a category no row takes: moved 0.33 to 417 of its SE;
  kept rows at most 1.3e-05), pinned in test-ordinal-disc-thres.R.
- LOW. **A Stan low-BFMI warning escapes a frmtmb.sample test.**
  test-gev-tmp-xi.R:106 (`frm_sample()` on a mixture of two GEV
  components, one chain, 300 iterations, seed 1) gives Stan's warning
  "the estimated Bayesian Fraction of Missing Information was low", which
  its allowance does not list. Both final scans (plain and gated) show it,
  and so did the scans after the user-library restore; the scans before
  it did not. Most likely the RcppEigen 0.5 (Eigen 5) build of
  tmbstan, which also moved test-stan-control.R's divergences. CI will
  likely show it. Not measured: whether Eigen 3.4 removes it.
- LOW, record. **The level of the 17 fits that now carry an
  `ord_degenerate` record was not measured before the change.** Review 5
  made a degenerate ordinal mixture component a record on every path; 17
  records in 7 test files (test-mixture-starts 7, test-ordinal-mixture
  5, test-family-fitend 2, test-cert-flat, test-linpred-layers,
  test-optima and test-ordinal-mixture-draws 1 each) used to get only the
  plain warning. No test asserts a level that changed, but the earlier
  levels are not known, so NEWS cannot say what moved.
  CLOSED in round R2 (lane runoff): measured with the record (rellib-r31
  and the R2 build, identical) and without it (the old plain warning
  patched back in): 12 fits certified to se, 2 edge to se, 3 short
  unchanged; 18 records, 17 on returned fits; 0.88.0 has no certificate
  and gives the plain degenerate warning on all 17 (plus conv_code and
  conv_gradient on the 3 short ones); ord_degenerate and ord_unplaced
  both stay se (one level, since rounding chooses between them).
- LOW. **`frm_bootstrap()` counts a replicate as converged only at code
  0.** `R/bootstrap.R` sets `converged` to `ft$opt$convergence == 0`.
  Since 0.89.0 a non-zero optimizer code at a measured maximum is
  certified (D2), so a replicate that the certificate certifies can count
  as not converged (flat-fix review 4). Read the replicate's certificate
  instead.
  CLOSED in round R2 (lane certlow): a replicate converged when it
  raised no short verdict; code 1 at the maximum, 20 ulp draws x nsim 4:
  converged 80 of 80 (0 before); an optimizer stopped at the start: 0 of
  80 in both; test-boot.R
- LOW. **`cert_tier()` keeps censored and truncated responses in T1.**
  A T1 family and link with `cens()` or `trunc()` in the response reads
  "the maximum is the global one". No comment cites a theorem for, for
  example, an interval-censored poisson log-likelihood, and no test pins
  T1 for `cens()`. Exclude `cens()` and `trunc()` from T1, or cite why
  they keep one maximum.
  CLOSED in round R2 (lane startchk): cens() and trunc() now move a T1
  model to T2 (BREAKING, NEWS).
- LOW, R2. **`frm_warning(cert =)` has gaps as an extension API.** The
  release review's F1 fix lets an extension's `fit_check` give a
  certificate verdict through `frm_warning(cert =, pars =)`. The help
  does not list which reasons an extension may use. An unknown reason
  reads as an internal error of frmtmb, not of the caller. An extension
  cannot add a reason of its own. `call.` is ignored under `cert`
  (the release review's re-check).
  CLOSED in round R2 (lane certlow): ?frm_warning "Reasons" is generated
  from the reason table, every reason under its level, and says an
  extension cannot add one (main's decision); an unknown reason is an
  error of the caller's package class; an explicit `call.` other than
  FALSE with `cert` is refused; test-conditions.R checks each reason
  under its level
- LOW, R2. **`frmtmb_discrete_loglik` may be a short verdict.** The
  warning says that digits were lost in a sum of the log-likelihood. The
  F1 fix left it plain, as a statement about the sum and not the
  estimate. Where the lost digits are large enough to move the optimum,
  the point may not be the maximum; measure whether that happens.
  CLOSED in round R2 (lane certlow), measured, no change: 5 seeds;
  lgamma dropped (ll > 0): the warning fires, the fit is certified and
  the optimum moves <= 9.15e-6 SE; digits lost: short by code already,
  moved 0.089 to 0.733 SE, with or without the warning; a verdict on the
  warning would call the first case short wrongly and add nothing to the
  others
- LOW, R2. **`sar_warn_repeated()` warns on a sar() fit that has a
  maximum.** `y ~ 0 + x + sar(K)` on test-sar.R's complete graph reads
  "certified" with rho's SE 0.845, but frmtmb.spatial's repeated
  eigenvalue warning fires. The warning holds only beside an intercept,
  and the code that raises it cannot see the formula. A warning on a
  correct fit, the same on 0.88.0 (the release review's re-check;
  `dev/rel089-log.md`, "Release review G1").
  CLOSED in round R2 (lane certlow): the warning is a frame check that
  tests whether the innovations can be exactly 0 at an end of rho's
  interval; complete graph, 20 ulp draws: lag y ~ 0 + x warns 0 of 20
  (20 before), lag y ~ x, lag y ~ 0 + g, error y ~ x and error y ~ 0 + x
  still warn 20 of 20, all unbounded; lane r2cases' control
  c-ext-spat-sar-complete is CORRECT-QUIET on 20 of 20 (CORRECT-WARNED
  before); test-sar.R
- LOW, R2. **student() is no longer in the observation-level check.**
  The re-check's G1 fix dropped it because its tails separate the
  observation-level sd from sigma (a probe: nu SE 0.312, sigma SE 0.073,
  the sd at its boundary). When nu runs large, student() approaches the
  gaussian and the two are nearly confounded; then only the boundary
  check and the flat-direction test can see it, and no olre verdict is
  given.
  CLOSED in round R2 (lane olre): no verdict, none is a proof: nu fixed
  at 1000 is certified with finite SEs (sigma 0.794, sd 6.08 on the log
  scale); a free nu at its limit already reads se [limit, lost_se] (3 of
  12 fits); ?frmtmb_control states it
- LOW, R2. **The observation-level check does not look at mo() terms on
  sigma.** A mo() term alone on sigma is a factor with an order
  constraint: saturated over its levels, it trades with the
  observation-level sd, and the likelihood is flat inside the
  constraint. That is the same confounding as `sigma ~ g` (the release
  review's H1), but the check treats any term of sigma's own as not
  confounded, so no olre verdict is given.
  CLOSED in round R2 (lane olre): an intercept and one mo() term on
  sigma is saturated over the mo() levels inside its constraint; olre
  fires there when w * exp(-2 * o) is the same on every row and each
  level's weights sum to its rows (20 of 20 ulp draws, 0 of 20 on
  rellib-r31, which read se [lost_se]); sigma ~ mo(z) + x and a sigma
  offset that differs between the levels stay quiet (20 of 20 each)
- LOW, R2. **The one-level check (nlev_1) tests one predictor at a
  time.** It fires where the term's one column lies in the span of its
  own predictor's fixed design. In a nonlinear model with the one-level
  term in one nlpar and the constant in another, the two are confounded
  through the body, and the check does not fire; the boundary check
  still flags the sd at 0.
  CLOSED in round R2 (lane olre): nlev_1 also fires where every
  nonlinear formula reads the term's nlpar and another only through
  their sum (identical D()) and the other's fixed design holds the
  column; 20 of 20 ulp draws (rellib-r31 0, edge [boundary]); a + b * x
  and a ~ 0 + x quiet (20 of 20). A product such as a * exp(b) is not
  covered
- LOW, R2. **The observation-level check does not look at random
  effects on sigma.** With `sigma ~ 1 + (1 | h)`, the observation-level
  sd and sigma's group effects are told apart only through the normal
  law of the u_h, so identification is weak, as with student(); no olre
  verdict is given there.
  CLOSED in round R2 (lane olre): no verdict (not a proof; both sds have
  SEs). The check did not see the random effect (comp_ids is deleted
  from the frame) and gave olre on sigma ~ 1 + (1 | h): 20 of 20 ulp
  draws on rellib-r31, 0 of 20 now (certified)
- LOW, R2. **The observation-level check runs its cell test on every
  grouped block before its cheap tests.** In `check_re_structure()`
  (R/fit.R, near line 4085), `olre_confounded()` is called for every
  grouped block of every response with a sigma, before the
  `n_levels == n_obs`, family and dimension tests. Its `as.matrix()`,
  `paste()` and `qr()` cost 0.08 s per block at 1e5 rows and 0.81 s at
  1e6. Move the call inside the `if` that already holds those tests.
  CLOSED in round R2 (lane olre): olre_confounded() is the last
  condition of the olre if; check_re_structure() on a 1000-level y ~ x +
  (1 | g) frame, median of 7 interleaved: 0.110 s -> 0.000 s at 1e5
  rows, 1.200 s -> 0.000 s at 1e6
- LOW, R2. **NEWS and `?frmtmb_control` state the cell rule too
  strictly.** They say the weights and the sigma offset "must not
  differ" inside a cell. The rule is that `w * exp(-2 * o)` is constant
  in a cell, so a weight and an offset that cancel also fire.
  CLOSED in round R2 (lane olre): the rule is w * exp(-2 * o) constant
  in a cell and the cell's weights summing to its rows (a weight
  multiplies its row's log-likelihood, so other sums identify the split,
  with the maximum at sd 0). The check now tests both; ?frmtmb_control
  and NEWS state both. Weights 0.5/1.5 with a cancelling offset fire;
  0.5/1.2 with it, constant 0.8 and constant 0.5 gave olre on 0.89.1 (20
  of 20 ulp draws each) and now read edge (20 of 20); pinned in
  test-cert.R
- LOW, R2. **`?frmtmb_control` says that a numeric predictor of sigma
  separates the two variances.** A numeric predictor with two values is
  in effect a factor, and the check fires on it, as it should.
  CLOSED in round R2 (lane olre): ?frmtmb_control says a numeric
  predictor with two values is in effect a factor (pinned: fires)
- LOW, R2. **`?frmtmb_control` overstates student()'s case.** "Its
  tails tell the two apart" is true only where nu is small; see the
  student() item above.
  CLOSED in round R2 (lane olre): ?frmtmb_control says the tails
  separate the two only where nu is small, and how a large nu shows
- LOW, R2. **Two roxygen lines of the check_olre block of
  `?frmtmb_control` are over 80 characters.**
  CLOSED in round R2 (lane olre): no line of the check_olre or
  check_nlev_1 block is over 80 characters
- LOW, R2. **A fit at a correlation limit with a non-positive-definite
  Hessian and a wrong standard error reads edge with no warning.** The
  final corpus run's d-cs-slope-corlim (gaussian, `cs()` slope,
  correlation at its limit), ulp draw 2: gap 2.4e-7, the Hessian is not
  positive definite, theta_3's SE is NaN (right at the limit), theta_2's
  SE is 13 percent off, and the fit raises `frmtmb_cert_edge` as a
  message only. The other 19 draws warn `frmtmb_cert_short`. 0.88.0
  gives the same draw on the current library; on an RTMB built against
  TMB 1.9.25's headers the draw warns like the others. So the class is
  in both releases, and the RTMB build moves the draw into it
  (`dev/rel089-log.md`, 'Corpus: "worse: 11" is the library').
  NOTE in round R2 (lane startchk): on rellib-r31 (RTMB 3.0) this draw
  is one of the 16 silent [JOIN] draws; the start check does not move
  it. The target of 15 silent draws was set on the old library; on
  rellib-r31 the same rule reads 16.
  CLOSED (2026-12-29): the density of `cs()` no longer loses its digits at
  the limit, and the fit gets the standard errors of `(1 + x | g)`.

## Filed at the 0.88.0 release (2026-12-07)

### From lane port224

- MEDIUM. **A count's `trunc()` bound that is not a whole number read
  the wrong window.** `frm()` refuses such a bound, but newdata can carry
  one. `trunc_edges()` took the lower edge as `lb - 1`, so `lb = 2.5`
  was `Y >= 2` where brms 2.24.0 reads `Y >= 3` (brms#1923): a poisson
  row, mean 3, `y = 3`, `trunc(lb = 2.5, ub = 6)`, log density -1.231
  against brms's -0.886; `fitted()` and `predict(output = "density")`
  on newdata read the same window. At `lb = 1.999999` the edge 0.999999
  reached the count CDF slots, which are exact only at whole numbers,
  and the row's log density was +689.3. Found by brms 2.24.0's
  log_lik:823 (`dev/port224-probe-trunc.R`, `dev/port224-probe-brms.R`).
  CLOSED in the round of 2026-12-05 (lane port224): edges taken to whole numbers in trunc_edges(), row_lpdf_prob(), response_mean() and sim_trunc_inverse(); test-cens-trunc.R pins it (8 failures on 0.87.1)
- LOW. **The count CDF slots are wrong at an argument that is not a
  whole number.** poisson, negbinomial and binomial `cdf_log` at 1.5,
  0.999999 or 5.5 do not equal R's `ppois()`, `pnbinom()`, `pbinom()`
  (negbinomial log F(5.5): -0.1394 against -0.1727; binomial log
  F(1.5): -1.3665 against -1.9017; `dev/port224-probe-trunc.R`, section
  4). `frm()` refuses fractional bounds and the `trunc()` edges are now
  whole numbers, and `pp_output_draw()` floors `q`; no other caller is
  known to pass a fraction. Not shown unreachable.
  CLOSED (2026-12-30): 13 families floor the argument. frm() refuses a
  fractional bound, so no fit was affected.
- LOW. **brms 2.24.0's two new test files were classified by file.**
  The 84 rows of tests.com_poisson.R and tests.distributions_analytical.R
  are "no counterpart" by the 0.87.0 consolidation's decision, not block
  by block. Some read a frmtmb counterpart (COM-Poisson `log_lik` with
  censoring, truncation and weights; `zi = 0` reduces to poisson;
  geometric equals negbinomial at size 1) and could be ported through
  the G1 shims. The ledger's reason for them named the multivariate
  normal block; lane port224 corrected the reason only.
- LOW. **An `xbeta()` fit warns under OpenBLAS with LAPACK.**
  test-xbeta-zibb-hurdle-cum.R, "xbeta fits a precise response, with its
  ends", lets one warning escape under OpenBLAS 0.3.26 and 0.3.32 with
  LAPACK ("Large maximum absolute gradient at the optimum (0.138 at
  (Intercept))"); pass 632, fail 0 in all three arms, warn 0 under R's
  reference BLAS. Seen on lane port224's build, whose change reads only
  discrete families; pre-existing: lane parity4 saw 0.138 on rellib-r27 under OpenBLAS 0.3.26. Owner:
  the xbeta densities.
  Not reproduced (2026-12-30) on 32 fits with R's own BLAS. OpenBLAS was not
  run.
### From lane compoisk

- MEDIUM. **The COM-Poisson sums cost about 20 standard deviations of
  terms per row and evaluation, in R, plus about 105 microseconds of
  fixed R work a row.** Both families' densities and CDFs are exact sums
  (`R/families-compois.R`, `cmp_row()`), one atomic node per row so
  that random effects keep a sparse Hessian. The user accepted the cost
  on 2026-12-05 and again on 2026-12-06 with one node per row, and
  asked for compiled sums next round. Fit seconds, 0.87.1 then the lane
  build, each case base and lane back to back (`dev/compoisk-cost2.R`,
  `dev/compoisk-cost-driver.sh`, `dev/compoisk-costtab.R`):

  | case | com_poisson | compois |
  |---|---|---|
  | mean 20, plain | 0.25 -> 2.06 | 2.66 -> 7.67 |
  | mean 20, right-censored | 0.97 -> 2.09 | 4.70 -> 7.96 |
  | mean 20, 20-level random intercept | 6.53 -> 18.00 | 112.3 -> 56.7 |
  | observation-level intercept, 500 rows | 3.42 -> 24.94 | 55.9 -> 63.8 |
  | observation-level intercept, 1500 rows | 9.19 -> 60.44 | 163.0 -> 196.6 |
  | mode 150, nu 3 (TMB's Laplace region) | 0.14 -> 3.42 | 0.84 -> 11.65 |
  | mean 3000, plain | 28.1 -> 60.1 | 288.8 -> 169.8 |
  | mean 3000, right-censored | 62.2 -> 56.5 | 372.2 -> 226.5 |
  | mean 3000, 20-level random intercept | 0.31 -> 52.5 | 4.98 -> 170.9 |

  Where the time goes, per objective of 400 rows
  (`dev/compoisk-split.R`, `dev/compoisk-bench2.R`): the callbacks are
  0.2 ms (under 1 percent); `cmp_row()`'s fixed R work about 105
  microseconds a row (42 ms; 57 to 80 percent at mean 20, 16 percent at
  mean 3000); the sums themselves 40 percent at mean 20 and 84 percent
  at mean 3000 (about 30 ms and 246 ms). Fix, two options:
  (A) `cmp_row()`, `cmp_reach()` and `cmp_solve1()` in C++ (Rcpp),
  called from the same per-row ADjoint nodes: fixed work about 1 to 2
  microseconds a row and 30 to 50 ns per term and pass, an estimated
  4 to 6 ms per objective at mean 20 (0.87.1 about 4 ms) and 60 to 80 ms
  at mean 3000 (now 265 ms); scope: frmtmb's first compiled code (a C++
  build in every CI job, Rcpp in LinkingTo), about 250 to 350 lines of
  C++ and an equivalence test against the R engine, one lane.
  (B) an elementwise TMB atomic against RTMB's headers, with
  derivatives to order 3 or 4 from the same cumulants: no R callbacks,
  OpenMP possible; about 600 to 900 lines, one to two lanes. A wide
  distribution's sum is also the trapezoidal rule of a smooth integrand,
  so a coarser step with a proved remainder (Trefethen and Weideman
  2014) would cut the terms to about 80 a row at any spread.
  CLOSED (2026-12-30) in R alone: a trapezoidal step or a Gauss rule on
  panels, at most 933 terms. Values and gradients agree with sums of 40
  digits to 2e-13 and 1.4e-11. A com_poisson fit takes 0.5 s for 2.0 at mean
  20 and 3.4 s for 60.6 at mean 3000. A fit still takes 19 to 55 times a
  negbinomial() fit; compiled sums could cut that and are not built.
  Compiled sums will not be built (2026-12-31, user decision).
- LOW. **`compois()` cannot place its rate where the dispersion is
  large and the mean near a whole number.** The mean is then flat in
  the log rate to double precision (`Var(Y) / E[Y]` below 1e-8: mean 1,
  3 or 10 at a dispersion of 200 or 1000 on the grid of
  `dev/compoisk-ref.R`), so any solve in doubles fixes the rate, and
  the mass of the counts away from the mean, only to that precision:
  log P(0) at mean 1, nu 200.1 read -80.80 on a build of the lane (the
  warm-started solve) and is -69.35 at 128 bits.
  The derivative in the mean is `E / Var`, up to 1e58 there. Inherent
  in the parameterization; documented in `?frmtmb-families`. A fix
  would need the mean in more than double precision.
  CLOSED (2026-12-30), not a defect: the mean is flat in the rate there.
### From lane parity4

- MEDIUM. **The beta families' densities lose digits with `phi` on the
  tape.** `Beta()`, `zero_inflated_beta()`, `zero_one_inflated_beta()` and
  `ordbeta()` read `RTMB::dbeta()`, TMB's written-out lgamma() form: 1.0e-11
  at phi 1e4, 4.4e-10 at 1e6 and 3.4e-8 at 1e8 against 256 bits, where R's
  dbeta() on the same doubles is 7.1e-15, 6.0e-14 and 3.5e-11, so the
  objective and log_lik() disagree by up to n times that
  (dev/parity4-betadigits.R, seed 20261205). The deviance form at every phi
  with R's bd0() series (the round of 2026-12-05) held 1.8e-14 everywhere but
  costs 537 tape operations a row against 53, and a `Beta()` fit with (1 | g)
  5.1 times as long at n 10000 (76.86 s against 15.14 s, the same 31
  iterations; dev/parity4-prof.R). The user's rule was at most 1.5 times a
  fit, so it was reverted. The deviance form without the series and with
  Binet's remainder from lgamma() costs 145 operations and 1.44 times, but
  lgamma() of a large shape is the same loss again: 8.3e-12 at phi 1e4
  against RTMB::dbeta()'s 4.5e-12, 3.5e-9 at 1e8 against 4.7e-9
  (dev/parity4-bareacc.R). A form that keeps the digits at about 1.5 times
  needs a cheaper Binet remainder or an atomic. 0.87.1's `xbeta()` blend
  keeps its own form. 0.87.1 follow-up.
  CLOSED (2026-12-29): all four families read `log_dbeta_dev()`, Loader's
  form with a shifted Stirling series and no lgamma(). Against 256 bits:
  3e-14 up to phi 1e4, 1e-13 at 1e6, 2e-12 at 1e8. A fit with (1 | g) takes
  1.3 to 1.4 times as long, and xbeta() 0.3 times. The loss was not only
  digits: from phi 1e6, 2 of 6 Beta() fits at their maximum warned
  frmtmb_cert_short, and 6 of 6 at 1e8; none does now. At 1e10 and above
  most still warn.
- LOW. **0.87.1's `log_dbeta_blend()` (xbeta's interior density) is NaN
  where `z` is subnormal at a small phi.** Its deviance branch forms
  `p / z`, which overflows, and the blend's weight of 0 carries the NaN:
  every `z` near 1e-320 from phi 1e-8 to 0.56 (dev/parity4-bd0proto.R,
  rellib-r27). xbeta's `z` is at least `kappa / (1 + 2 kappa)`, so a fit
  meets it only at a subnormal kappa.
  CLOSED (2026-12-29): the blend is gone; `log_dbeta_dev()` forms no
  quotient by `z`.
- LOW. **frmtmb.sample `rhat()` and `neff_ratio()` ignored an argument they
  do not have** (`variable = "x"`), where brms errors. 0.87.1 follow-up.
  CLOSED in the round of 2026-12-05 (lane parity4): both call frm_check_dots(..., .allow = "inc_warmup").
- LOW. **frmtmb.sample `test-pp-output.R` fitted `xbeta()` to a Beta(2, 3)
  with 0s and 1s put in**, not xbeta data. 0.87.1 follow-up.
  CLOSED in the round of 2026-12-05 (lane parity4): the fixture is drawn from xbeta (phi 6, kappa 0.15) and fits with no warning allowance; 21 ulp perturbations of y: 0 warnings, logLik range 2.5e-13.
- MEDIUM. **`dirichlet()` loses digits with `phi`, on the tape and off it.**
  Its written-out lgamma() form (K = 3, p = 0.2, 0.3, 0.5) is 2.2e-12 off at
  phi 1e4, 4.7e-10 at 1e6 and 1.7e-8 at 1e8 against 256 bits
  (dev/parity4-dirdigits.R). The deviance form with a term phi (sum(y) - 1)
  for rows that sum to 1 within 1.5e-8 would hold it, at the cost the beta
  families cost (5.1 times a fit, above). Not done in the round of
  2026-12-05, for that cost.
  2026-12-29: the form the beta families took holds 1e-13 at phi 1e8 here
  too, but a fit with (1 | g) and K = 3 takes 1.7 times as long, and
  dirichlet2() 3.8 times, since its total ties the categories together in
  the Hessian. Over the 1.5 limit, so not taken.
  CLOSED (2026-12-30): dirichlet(), dirichlet2(), Beta() and xbeta() share a
  density written in the deviations. The error at phi 1e8 is 1.5e-13 (7.1e-8
  before). At phi 1e7 the old fit stopped 0.117 short on 3 of 3 draws. A
  dirichlet fit takes 1.25 to 1.4 times as long, a Beta fit 0.7 to 0.85.
- LOW. **`lbeta_ad()` returns NaN where one shape is below 1e-308 of the
  other.** The ordering its weight sets to 0 reads lgamma_shift_diff(a, b)
  with b / a overflowing, and 0 * Inf is NaN: lbeta_ad(2^-1074, 1) is NaN
  (dev/parity4-nanprobe.R on rellib-r27). xbeta()'s ends read it through
  ibeta_shape(), and the quantile families read it; not measured on a fit.
  Holding each ordering's base at 0.8 times the other shape keeps it bit for
  bit where its weight is above 0.
  CLOSED (2026-12-30): matches lbeta() and digamma() to shapes of 1e-300.
- MEDIUM. **`gp(x, by = g, scale = FALSE)` cannot fit a level with one
  distinct position; it is refused by name.** brms 2.24.0 fits the model (its
  standata() has Nsubgp_1 = 15 15 1) from the length scale's prior. With the
  one-position block's 1 x 1 shape kept on the tape, the fit ran and was only
  its start point (review of 2026-12-06, dev/reviews/parity4-rv-gp.R and
  parity4-rv-misc.R, seed 1, the backlog's reproducer): the start the fit
  hands to nlminb has level c's log length scale at -Inf, as the block's one
  distance is 0, where the objective's template has 0 and is finite there
  (31.32425, gradient finite); nlminb stopped after 1 iteration and 2
  evaluations at false convergence (8), every sdgp at its start 1.33 with NaN
  standard errors, lscale(c) 0, and levels a and b, with 15 distinct
  positions each, never fitted. So the -Inf comes from the gp start of a
  zero-distance block, not from the likelihood. With level c at x = 4, 5, 6
  the fit converges (code 0, logLik 11.9095504466) on 0.87.1 and the lane
  alike. Support needs a start that leaves a one-position block's length
  scale finite and a likelihood with no information on it handled (a fixed or
  profiled length scale, or a refusal kept for maximum likelihood). Owner:
  gp; recheck after the gp start rewrite of the round of 2026-12-05.
  CLOSED (2026-12-30): the model fits. The unread length scale stays at its
  start with a NaN standard error, and a prediction that reads it has a NaN
  one too. 27 of 27 fits equal a likelihood written by hand to 7 decimals.
### From lane aldglobal2

Record: `dev/aldglobal2-findings.md`.

- **MEDIUM. The quantile model's search of asym_laplace() is slow at
  large n.** `dev/aldglobal2-cost.R lane E` (design E, seeds 1 to 5, 1 to
  3, 1 and 2), after the fix round (data-derived box, nomax rule):
  CPU 1.44 to 1.95 s at 200 rows, 5.31 to 6.37 s at 1000 and 35.3 to
  43.3 s at 5000 (3,271 to 6,629 linear programs; 0.05 s with no
  search). Skewed errors at 200 rows: 1.3 to 7.7 s; one capped fit
  (chisq seed 7) runs 86.9 s to the cap. `frm_bootstrap()` pays it per
  replicate (1.6 s at 200 rows, 5.3 s at 1000). The number of linear
  programs does not grow with the rows; each one is O(n) R vector work
  (5.6 ms at 5000 rows), of which `ald_vertex()` is about 55 percent
  and `plogis()` 22. A partial sort of the pivot's line search made no
  difference. A faster linear program, or fewer of them (a
  second-order bound valid on wider boxes), would cut it. The user
  kept the search as the default (2026-12-05).
  CLOSED (2026-12-30): 3.6 to 9.2 times faster at 200 to 5000 rows with the
  same maximum; 27 s at 20000 rows. A fit proved highest skips the start
  check.
- **LOW. quadrature = TRUE on quantile_elf() is off by up to 1.1e-3 in
  logLik.** `dev/aldglobal2-elfexact.R`: design g4 seed 20261120,
  quantile 0.5, smoothing 0.1, the quadrature fit -116.92814959 where
  integrate() over one range, split at each row's kink, and a
  200001-point trapezoid all give -116.92928900; 4.1e-4 at quantile
  0.9 (seed 20261122), 1.7e-4 even at smoothing 1 (seed 20261120,
  quantile 0.9). The Gauss-Kronrod rule's own error; the Laplace
  approximation is up to 10.9 off on the same fits.
  Measured (2026-12-30): the rule's error. The adaptive rule repairs one of
  three seeds at 2.5 to 5 times the time.
- **LOW. asym_laplace() with both `quantile ~ z` and `sigma ~ z` stays
  local.** Each alone is searched; together the profile is in four
  coefficients, and no nested search was built (the quantile model's
  bound needs a constant sigma to profile it out).
- **LOW. A quantile_elf() fit with an exact gp() can take minutes at 60
  rows.** `dev/aldglobal2-elfgp.R` seed 20261207 (y ~ x + gp(z), 60
  rows, smoothing 1): 139 s on 0.87.1 and 171 s on the lane, where the
  other five seeds took 2 to 4 s. Not measured where the time goes (TMB's
  inner search, as the compat note says for the default smoothing?).
  CLOSED (2026-12-30): 141 s to 7.5 s. gp_mean_relin() leaves out a row
  whose density is almost linear.
### From lane gpjoint

- **MEDIUM. Gaussian fits with two or more exact gp() length scales
  still stop silently short, mostly on a step-shaped curve.** On the
  660-row grid of the item "Fits with two or more exact gp() blocks
  still stop silently short" (rebuilt as `dev/gpjoint-data.R`; seed
  91000 + 37 seed + n and 74000 + 31 seed + n), after the unit sweep of
  the round of 2026-12-05 the gaussian classes keep 16 silent short
  fits. The step curve: `by step 80 2` 7.303, `byc step 80 4` 4.092,
  `by3u step 40 4` 4.266, `zby step 40 3` 6.018, `byiso step 80 3`
  5.261, `byiso step 40 2` 1.476, `by step 80 4` 0.161, `zby step 80 3`
  0.389, `byiso step 80 4` 0.040. Others: `zby two 80 2` 5.831, `byiso
  two 80 2` 2.797, `byiso mix 40 3` 1.753, `byiso smooth 40 4` 1.048,
  `zby wig 40 3` 0.413, `byiso wig 40 2` 0.025, `by3 two 40 1` 0.016.
  The unit sweep run twice, every unit's best cell descended, and the
  sweep from each of the 3 best joint steps moved 2 of these
  (`byiso mix 40 3`, `byiso step 80 4`) and no step row
  (`dev/gpjoint-var.R`, `dev/gpjoint-findings.md`).
  CLOSED in part (2026-12-29): the start check moves 8 of the 16. A crossed
  set of length scales (`gp_marginal_cross()`) moves 6 more. Left: `zby step
  80 3` 0.389, and `by step 80 4` 0.161, whose `sigma ~ z` has no marginal.
  On 555 new rows (`dev/gpcross-new.R`, seeds 11 to 14 and 21 to 23) 20 fits
  end higher, by up to 14.0, none lower, for 16 to 19 percent more time.
- **LOW. Most non-gaussian rows of that grid are short only of a
  white-noise field.** Refitting each short row's reference
  (`dev/gpjoint-white.R`): of the 12 silent poisson 3-level `gp(by =
  g)` shorts, 11 references hold a field whose length scale is below
  half the median gap between positions (0.017 to 0.437 of it); the
  bernoulli references warn `frmtmb_gp_laplace`; 2 of 3 poisson 2-level,
  the binomial one and 1 of 5 Gamma are white too. The fit refuses such
  a field on purpose (gp_relin_regular()), so the grid's count should
  read them apart. Regular references still above the fit: `pby3 wig 80
  3` 2.284, Gamma 4 rows (0.031 to 0.691), `pois2 mix 40 3` 0.509 and
  `step 40 3` 0.152, `byp step 80 3` 0.120.
  Mostly closed by the start check (2026-12-30): pby3 wig 80 3 is 0.632
  short (2.284 when filed), pois2 step 40 3 still 0.152, Gamma step 40 1
  0.031. Open for those three rows.
- **LOW. The outer Hessian's differences stop with "'to' must be a
  finite number" at an extreme theta.** Seen on the lane's intermediate
  build, where an approximate gp() field ran out on its flat sd and
  length-scale ridge to a log sd of 799 and 2300 (`hsmix mix 40 1`,
  `bymix wig 80 4` of that grid): the fit's standard errors were "not
  computed: building the Hessian at the optimum failed ('to' must be a
  finite number)", from `seq()` in the standard-error code. The start
  now keeps such a field off the ridge, so no fit of the grid reaches
  it; the standard-error code itself is unchanged and the case is not
  reproduced on 0.87.1.

- **MEDIUM. `bf(y ~ gp(x) + gp(x2, k = 10), sigma ~ z)` stops silently
  short by 35.5.** Found by the review of this lane: on its grid of an
  approximate gp() beside an exact one (seed 62000 + 43 seed + n, n 40
  and 80, seeds 1 and 2, noise 0.05 exp(0.5 z)), row `two 80 2` ends
  35.505 below the best of 10 theta starts at code 0 with no warning, on
  0.87.1 and on this lane's build alike. `sigma ~ z` keeps the model out
  of the gaussian marginal, and the working start reads exact blocks
  only (`gp_start_working()`), so the approximate field starts at its
  default. 1 of 20 rows of that class.
  LOWERED to LOW (2026-12-29): the start check moves the default fit to the
  higher point (-2.2457, also the best of 40 random starts). It still warns
  frmtmb_cert_short, since only 1 of the 16 starts ends there.
- **LOW. Poisson `g + gp(x, by = g) + gp(x2, k = 10)` stops silently
  short on 7 of 20 fits, by up to 1.621.** Same grid, the response
  poisson with log mean f(x) / 2 + 0.5 cos(x2) + 1; the same on 0.87.1
  and on this lane's build. The working start reads the exact blocks and
  leaves the approximate field at its default.
  Not reproduced (2026-12-30): 30 fits, one 0.75 short, of a white-noise
  field, and one 0.007.
### From lane slopes2

- **MEDIUM. Under `autoscale = FALSE` a random slope far from 0 stops at
  a lower maximum with no warning** (the `autoscale = FALSE` part of item
  5785). On ten out-of-sample designs (seeds 1 to 10), F is short on 95
  of 100, by up to 127 units; `grby3` (`gr(g, by = h)`, three levels) is
  short on 10 of 10 with no warning and no message, by up to 62.9. A
  polish of each short fit on the centered tape from its own point gains
  nothing on 70 of the 95: they are other maxima (a slope sd or a
  correlation at its limit), not stalls, so no check of the stop can
  prove them short; only the centered fit does, which `autoscale = FALSE`
  declines. `?frmtmb_control` now says so. Options: a second start from
  the centered pre-fit where a slope's variance stops at its boundary,
  or a message naming the default.
  LOWERED to LOW (2026-12-29): with the start check 9 of 130 such fits are
  short (up to 32.6) and 7 of the 9 warn; the two silent ones are `outfar`
  seeds 2 and 5 (8.23, 1.87). The user turned the centering off, and
  ?frmtmb_control says what that costs.
- **MEDIUM. Route (b) does not take a pre-fit at a boundary, and the
  convergence checks read the gradient in the user's coordinates** (items
  5778 and 5732). On the proportional-slope design (`dev/slopes2-bnd2.R`
  seeds 1, 3, 4, 5) the pre-fit stops at code 1 with its centered
  correlation parameter at 507 to 1256 and one Hessian eigenvalue of
  -4.7e-5 to -1.3e-3, so autoscale_fit_sound() refuses it. With that gate
  opened in the session the fit is reported at the pre-fit's point,
  within 3.9e-6 of the twin's log-likelihood (8.7e-5 to 9.1e-4 above it
  before), and still warns "false convergence" and "Large maximum
  absolute gradient": the gradient is taken to the user's coordinates
  (fit_outer_gr()), where the correlation parameter runs off. A fix needs
  a soundness test that holds a boundary direction and a convergence
  verdict in the centered coordinates. "At the maximum" in both items
  was judged against the standardized twin, which is itself at a lower
  maximum on some of these designs (the twin on the median and the mad
  reached up to 35.2 units higher on an outlier dose): the follow-up
  needs a multi-start reference (the best of the plain fit and the
  twins on the mean and sd and on the median and mad) before it tunes
  any warning.
  CLOSED in the round of 2026-12-05 (lane routeb): route (b) takes a pre-fit its own check calls a boundary stop on a 2 x 2 us() correlation past the clamp in both coordinates, keeps that verdict and maps its held covariance (seeds 1, 3, 5: the twin's boundary message, fitted() SEs within 2.2e-5 over 63 draws; out of sample, warned at the reference 14 to 7); the "above the twin" log-likelihoods were user-tape noise (lme4 devfun); the rest is filed under "From lane routeb".
- **LOW. A fit whose sdreport keeps a dense joint factor carries it in
  every saveRDS() after its first joint read.** A whitened REML fit with
  3508 joint parameters saves to 50 MB after vcov(), against 3.1 MB
  fresh (`dev/slopes2-memo.R`): `joint_root` (sdr_unwhiten()) is dense
  up to joint_root_limit(), 98 MB in memory at that size.
- **LOW. predict()'s draws of the group effects of a centered fit read
  conditional blocks of the mapped joint precision in the user's
  coordinates** (predict_b_drawer()). The lane's review measured the
  conditional variance of b 3.4e-5 off at a year's sd of 0.01, below
  Monte Carlo error; the reader check runs there again and says so
  above 1e-5 of a variance. Drawing in the centered coordinates
  (`Qc`, `K`) would be exact.
- **MEDIUM. A random slope in a block with no intercept stops at a
  lower maximum with no warning.** `y ~ x + (0 + x | g)` with x a dose
  of 5 + 0.1 z and 3 rows at 50 (the review's `noint`,
  `dev/reviews/slopes2-rv-bulk.R`, seeds 1 to 20): short of the best of
  four fits on 16 of 20, all silent, by up to 24.5, before and after
  this round. Such a block cannot be centered exactly (no column absorbs
  the shift), so the default's starts do not run there; whether a start
  that scales the column by its median absolute deviation reaches the
  best is not measured.
  CLOSED (2026-12-29): not a defect. On the filed design all 20 fits are
  at the highest point of the exact profile over the variance ratio (within
  7e-8), which has at most one minimum. The best of four fits it was
  compared with included fits on a centered column, which is another model
  where the block has no intercept.
- **MEDIUM. The default's starts cost a median of 3.2 times the single
  fit, at worst 6.3 times** (`dev/slopes2-mscost.R`), on every fit with
  a random slope centered exactly, most of which reach the same maximum
  from every start (256 of 360 measured). A cheap detector that a
  second start can matter (a slope sd or a correlation at its limit in
  some coordinates, a bimodal column) would let the others keep the
  single fit; it needs its false-negative rate measured on the sweep of
  `dev/slopes2-ms.R` first.
- **LOW. Short fits left after the default's starts, all warned.** On
  the review's `grby` (a year with 30 percent zeros in each level of
  `gr(g, by = h)`) 5 of 20, up to 2.27 (10 before, 5 silent); on
  `year_zero30` 2 of 40, up to 0.374 (9 before, 5 silent), against the
  best of four fits (`dev/slopes2-mssum.R`).
  CLOSED (2026-12-30): none of 60 fits is short or warned.
### From lane nlpole2

- **LOW. A body with `log()` of a coefficient leaks "NaNs produced"
  from its first fit.** `a / (log(b) - x)` on 400 dense rows of U(-1,
  2), y = 1 / (log(2) - x) + N(0, 0.2): on seeds 4, 8, 9, 12, 15 and 19
  frm() says a `simpleWarning` "NaNs produced" from the first fit,
  held and said by `nl_fit_probed()` (`say(held$c)`); the evaluation
  that raised it is inside `nl_fit_off_saddle()`. The same on 0.87.1.
  Where the pole escape now wins, the first fit's warnings are dropped
  with it, so after the round only fits the escape does not replace
  say it (dev/nlpole2-findings.md, section 7; lane nlpole2).
- **LOW. A fit whose sign-probe refit did not settle is not escaped.**
  `nl_fit_probed()` runs the pole escape from the probe's fit only
  where it settled. `a / (b^3 + x^3)` with x in U(-4, 4) and the pole
  at x = -2 stays 205.1 and 452.7 short on dense seeds 19 and 14 and
  33.5 short with a hole of 0.3 at seed 19, warned
  (`frmtmb_nl_multistart_unsettled`), where every other draw of 40
  reaches the maximum (dev/nlpole2-findings.md, section 1; lane
  nlpole2).
- **LOW. The walls of an affine denominator were read from the central
  slope, which carries the rounding of large rows.** `x + b` with x
  near 1e7, read at b = 0 with the step 1e-3, put the walls 1.7 from
  -x, where adjacent rows' walls are 0.02 apart (eps |x| / h of the
  slope, 2.2e-6).
  CLOSED in the round of 2026-12-05 (lane nlpole2): where a row's value at its wall is above its rounding, the wall moves to the secant's root; |wall + x| <= 16 eps x at x0 2e4 to 1e7 (test-fit-restart.R).
- **LOW. The refits of the carried check leaked the body's warnings.**
  `nl_row_loglik_at()` evaluated the body outside its suppression:
  the refits of `a / (log(b) - x)` stepped to b < 0 and said 53
  "NaNs produced" warnings on dense seed 2.
  CLOSED in the round of 2026-12-05 (lane nlpole2): the evaluation is suppressed, a NaN is read as no value; no "NaNs produced" on 40 draws of a / (log(b) - x) (dev/nlpole2-findings.md, section 1).
- **LOW. A fit beyond a band is not restarted on its own side.**
  `a / (b - x)` on y = 1 / (6 - x) + N(0, 0.05), 200 rows of U(0.1, 5),
  seed 5: the default fit ends on the ridge to the linear limit at b
  3.94e9 (a 1.47e9), 284.454 below the maximum at b 6.00, on the same
  side of the band, warned (`frmtmb_warning`, the limit check finds the
  ridge); the same on 0.87.1. The start past the band runs only past
  its other end (`lo - half`); a start at `hi + half` for a fit beyond
  `hi` would reach it. Seeds 1 to 4 reach the maximum (0.87.1: 248 to
  296 short, warned) (review of lane nlpole2, finding 2; lane
  nlpole2).
- **LOW. With four poles the kept run depends on the order of the
  escape's runs on one tape.** `dev/reviews/nlpole2-rv-chain.R 4 4`
  (four poles, seed 4): at the k = 0 rounding 0.87.1 kept a gap run at
  -458.359 (silent, 524 short); after this round frm() returns
  -467.106, code 1, warned. The same start (0, 0, 0, -2.589, 0) gave
  458.3587 on 0.87.1 and 467.1063 code 1 after this round's extra
  starts ran on the same `obj`. On k = 1 to 10 both give -467.107173 or
  -467.106327 on every rounding; on seed 5 this round reaches the
  maximum on 2 of 11 roundings (0.87.1 on 0) (review of lane nlpole2,
  finding 7; lane nlpole2).
  The same holds on a random-slope model: `a / (x + b)` with
  `a ~ 1 + (1 + t | g)`, band data, `autoscale = FALSE`, seed 1: 0.87.1
  keeps a hole run at -9.811533 because it ran after another hole run
  on the same objective (the inner solve starts from the best point
  seen); after this round two far runs come first and the same run ends
  at -26.898463, code 1, warned. Restoring the objective's state before
  each run gives -26.894468, so 9.81 is that order's luck; the
  hole-start fit is -9.811533 (consolidation of the 0.88.0 round).
### From lane gpdraw

- **MEDIUM. predict() on two exact `gp()` fields spreads the prediction
  1.6 to 3.4 times as wide as the fields' exact law given the
  parameters, on every route, silently.** gp_field_newton() takes one
  field's mode; with two exact blocks ML keeps the tape's inner solve
  plus a deviation drawn at the estimates and read through each draw's
  own sd and length scale, and REML/profile keep the first-order draw.
  `y ~ gp(x) + gp(w)`, set.seed(5483), 40 rows,
  `2 sin(x) + cos(w) + N(0, 0.25)`, predict at rows 5 and 20, ndraws
  4000, set.seed(1), against b's exact gaussian law given each
  parameter draw (dev/gpdraw-probe.R d5): sd over exact ML 1.593 1.565,
  REML 3.136 3.369, profile 2.205 2.319; the 95 percent interval holds
  99.6 to 100 percent of the exact law. Fix: the joint draw that
  gp_joint_draw() now takes beside group effects (Newton steps on the
  tape's density in b at the replicate's parameters, a normal draw with
  the precision there) does not need the one-field Newton plan except
  as its start; a start for two fields would let it apply.
  CLOSED (2026-12-29): worse than filed. The two fields of the ordinary
  `gp(x, by = g)` took the same route: 6 to 8 times the exact law's spread
  under REML, 2.7 to 4.5 under profile, and `gp(x) + gp(w)` 3.5 (ML) and 12
  (REML), with the REML estimates moved as well (-1.30 for -2.02). Every
  exact field is now drawn with the others from their joint law
  (gp_joint_draw()): 0.99 to 1.03 of the exact spread, at 6 to 10 ms a
  draw for 60 rows where the wrong draw took 2 to 7.
  test-gp-draw-inner.R.
- **LOW. On a log-link field predict()'s draw of mu is high by up to 2.9
  percent at low counts: the field is drawn normal on the log scale at
  its mode, so mu carries exp(v / 2) of its conditional variance.** The
  draw that ships (gp_joint_draw(): the group effects from one normal
  law over them and the field, then the field again given them by its
  own law) reads, against the sampler below: 60 positions, row 30
  1.3726 against 1.3343 (+2.87 percent, 7.8 se, sd ratio 1.037), row
  10 17.7682 against 17.6670 (+0.57 percent, 2.5 se, 0.995); 200
  positions +1.13 percent (5.2 se, 1.025) and +1.24 percent (4.8 se,
  1.014). Drawing the field from that one joint normal law as well read
  +4.8, +1.8, +1.9 and +1.7 percent (sd ratio up to 1.071), so the
  field's own law is kept. Before the joint draw the
  review's elliptical slice sampler of the exact law of (f, u) at the
  ML estimates (dev/reviews/gpdraw-rv-pois-ess.R; dev/gpdraw-pois.R
  data, set.seed(5480), `y ~ gp(x) + (1 | g)`, poisson; drawer at the
  estimates, 8000 draws; sampler 3e6 iterations, thin 10, batch-means
  se): 60 positions, row 30 (counts near 1.3) drawer 1.3729 against
  1.3343 (+2.9 percent, 7.8 se), row 10 (counts near 17) 17.7591
  against 17.6670 (+0.5 percent, 2.3 se); 200 positions +0.8 percent
  (3.8 se) and +1.4 percent (5.2 se). The exact mean of mu sits at the
  mode's mu (1.3343 against 1.3369; 2.1449 against 2.1454), so the
  excess is the normal draw's exp(v / 2), not a mean below the mode.
  The spread agrees (sd ratio 0.993 to 1.040). Same construction for
  every group effect on a log link (the Laplace law at the mode).
  Read (2026-12-30): the normal approximation at the mode, which every group
  effect on a log link uses; not a gp() error.
- **LOW. One joint draw of a gp() field beside a group term allocates
  about 125 MB at 500 positions, and takes 0.56 to 0.61 s, mostly in work
  that cannot be hoisted.** Rprofmem over one draw on the review's
  timing fixture (set.seed(5990), 500 positions, 10 groups, gaussian),
  allocations of 1e5 B or more by the function that makes them, after
  the kernel K is taken once per draw (dev/gpdraw-alloc.R): ML 67
  allocations, 124.6 MB (REML 69, 126.1 MB). Of that, R's chol() 26
  allocations, 49.6 MB (three m x m factors per draw: the kernel's, and
  C + W^-1 in each of the two field calls); the objective's sparse
  Hessian and gradient (EvalADFunObject, f) 26 allocations, 48.7 MB;
  gp_field_newton() 9.5 MB; gp_corr() 7.6 MB. For a gaussian mean W does
  not depend on the field or the group effects, so the second call's
  C + W^-1 equals the first's and its factor could be reused (one m x m
  factor and about 16 MB per draw); the tape's share needs a Hessian on
  numbers. Taking K once already cut 132.2 MB to 124.6 MB (ML) with
  every draw bitwise unchanged.
  CLOSED (2026-12-30), not worth it: the factor that could be reused is 1.5
  percent of a draw. The tape's Hessian is 73 percent.
### From lane silent3

- MEDIUM. **`fitted(dpar = "theta<k>")` at a new level drew theta<k>'s
  effect alone** (`me_row_loads()`, `R/me.R`): the weight is a softmax
  over every theta, and on a `(1 | p | g)` on two thetas it read 0.426
  where draws on both read 0.387, `Est.Error` 1.5 to 1.8 times too large
  (`dev/silent3-softmax-fitted.R`, seeds 1 and 2). Found while measuring
  5258.
  CLOSED in the round of 2026-12-05 (lane silent3): me_row_loads() draws every theta a softmax weight reads; 0.387028 against 0.386828 from 1e6 draws.
- MEDIUM. **`fitted()`'s Q columns of a level the fit saw collapse to its
  value beside a new level** (silent): `nd = data.frame(x = 0, g =
  c("new", "3"))` on `bf(y ~ x, sigma ~ 1 + (1 | g))`, lognormal, seed
  7102: the old level reads Estimate 1.952018, Est.Error 0.084909, Q2.5
  and Q97.5 both 1.952018, on 0.87.1 and the lane alike
  (`dev/silent3-mean.R`). `me_band_end()` gives a row with no draw
  (variance 0) a share of 0 for the coefficients, so its band has no
  width. Owner: fitted()'s draw band.
  CLOSED (2026-12-29): a row with no draw takes the band it has alone
  (me_rows_drawn()). The category probabilities collapsed the same way
  (prob_band_draw()), and so could conditional_effects().
  test-predict-draw-mean.R.
- LOW. **`fitted()`'s Q97.5 on `mixture(lognormal, lognormal)` with
  `sigma1 ~ me(zo, sz)` reads 2.74e9 at sz 3 and 2.80 at sz 10** (seed
  7201, `dev/silent3-mean.R`, 0.87.1 and the lane alike): the
  coefficients' share over the 11-node variance is large where the draw
  is small, and the draw's value at that many sds overflows. Under the
  infinite-mean warning, but the band is not the draw's quantile it
  claims to be. Owner: fitted()'s draw band.
- MEDIUM. **`predict()` on a mixture with a one-row `newdata` stops with
  "incorrect number of dimensions"** in the family's simulator
  (`P[i, ]` without `drop = FALSE`), on 0.87.1 and the lane alike: the
  fit of `dev/silent3-mean.R` part A, `predict(fm, newdata =
  data.frame(zo = 1, sz = 3))`. Two rows run. Loud.
  CLOSED (2026-12-29): the simulator's weights keep their row dimension.
  predict(), simulate() and fitted() with one row ran on 159 fits of the
  fuzz plan (seed 20261229), with no error but fitted()'s refusal of a
  truncated mean. test-mixture-reference.R.
- LOW. **The alias lift of lost directions into the group effects does
  not run on the sparse joint-covariance route** (`jcs_joint_cov()`,
  `R/joint-sparse.R`, a fit with a latent residual): it does not pass
  the inner rows' `J` to `joint_cov_repair_meta()`. Not constructed.
  CLOSED (2026-12-30): the repair reads the whole Jacobian. Not for a latent
  residual fit.
- LOW. **A retry of the smooth-sd run-down start below a stop can fall
  below the far start**: on `y ~ exp(B)` at y * 1000, seed 1, the first
  sd stops at -2.537 with the far start at -4.054, and the retry at
  -4.537 is farther out. Where the inner solve fails beyond the far
  start, every retry fails and the run goes up, as before the fix
  (`dev/silent3-ssr.R`). Not shown to leave a fit short.
- LOW. **Pooled `anova()` of a mids fit against the list of its own
  completed data sets stopped with "imputation NA has NA observations in
  one fit and NA in the other"** (pre-existing, `pooled_order()`):
  `mice::complete(action = "all")` names its list, `vapply()` kept the
  names, and `identical()` failed on them alone (review of lane silent3,
  finding 4).
  CLOSED in the round of 2026-12-05 (lane silent3): the counts are taken unnamed; test-pooled-anova.R compares the mids with its completed list.

### From lane seremeas

Record: `dev/seremeas-findings.md`.

- **MEDIUM. predict()'s draws at a row a limit direction moves keep a
  finite spread.** The non-local test of a limit direction
  (jc_limit_extrap()) now runs on fitted(), frm_linpred() and
  hypothesis(), not on the draws: on the ZIP `zi ~ x + z` fit of
  test-se-limit.R (seed 31, zi_x at its end) predict() at (x, z) =
  (1, 1), (1, 0.8), (1.5, 0.9) gives Est.Error 1.36, 2.52, 2.54 with no
  warning, where zi goes from about 0.9 to 0 over the level range and
  fitted() is NaN (`dev/seremeas-routes.R lane`). A dpar with a
  reporting hook (a mixture weight) and the category probabilities of
  an ordinal or categorical fit are not asked either.
  CLOSED (2026-12-29): predict() warns (frmtmb_se_lost_prediction) and
  names the rows of newdata that fitted() gives no standard error. The
  draws stay as they were: they hold the parameter at its estimate.
- **LOW. diagnose() says every other standard error is NaN where they
  are finite.** On the cumulative REML fit of x..x^5 with `(1 | g)`
  whose group log sd runs to -354.9 (seed 2), its flat-parameter note
  says "every other standard error is NaN because the Hessian cannot be
  inverted" beside seven finite coefficient standard errors
  (`dev/seremeas-cum5.R lane readers 2`).
  CLOSED (2026-12-30) with the entry on diagnose()'s flat-direction block.
- **LOW. fitted() shows NA, not NaN, for a standard error lost to a
  covariance that is not finite.** fit_fd_se() returns NULL there and
  its callers fill NA, where frm_linpred() and vcov() show NaN, which
  the package reserves for a lost standard error (the short stop of
  test-se-axis.R).
  CLOSED (2026-12-30): NaN on every route.
- **MEDIUM. An unresolved row of a centered fit's outer Hessian keeps a
  wrong standard error, or loses it, in silence (as in 0.87.1).** The
  check does not measure again a Hessian differenced in a block's
  centered coordinates. On a cumulative REML fit of x..x^6 (K = 4,
  x in [1, 2], seed 1) with `(1 + v | g)`, v = 2000 + 3 z, the first
  threshold's diagonal there reads 4.0e-8 to 9.3e-7 against a curvature
  of 5.44e-8. Over 20 ulp draws it is lost "flat" on 11, and kept at
  0.88 to 1.28 of the SE on the others, against 4309.3 on the twin
  v = 3 z (dev/reviews/seremeas-guards-g1.R). A re-measure in the centered
  coordinates (this lane, not shipped) gave 4309.2 to 4309.4 on 9 of 20
  draws; 3 draws were measured but the reported SE did not follow (5506.6,
  4118.0, 4012.3), and 8 failed the measurement checks.
  CLOSED (2026-12-29): the centered tape now takes an integrated beta in the
  design's coordinates, as the user's tape does, which lowers its Hessian's
  noise 300 times, and the unresolved row is measured again there. The
  threshold's error is the twin's within 1e-3 on 24 of 24 fits. A gaussian
  REML fit of x..x^7 lost every coefficient's error on 3 of 3 seeds and now
  agrees with the twin within 1e-6. Cumulative x..x^7, seed 2, warns
  frmtmb_cert_short, and its twin loses a standard error as well.

### From the consolidation

- MEDIUM. **An exact alias of two correlated random-slope blocks at a
  correlation limit keeps a finite one-term prediction SE, with no
  warning.** `y ~ 1 + (1 + x | g) + (1 + x | g2)`, g2 a relabeled g,
  x = 2000 + 3 z, the default fit, seeds 1 to 3
  (`dev/rel088-ms1-alias.R`): both blocks' correlation parameters run to
  theta -880, and the alias direction moves a prediction through
  `(1 + x | g)` alone by a cosine of 2.1e-7, under `se_pred_tol` 1e-6
  (`dev/rel088-ms1-debug2.R`), so its SE reads 0.24 to 15.3 where it is
  not identified. The same on the dense route of silent3's own build.
  With autoscale = FALSE the fits stay off the limit and the SE is NaN
  with one warning. Silent. Owner: the alias null's cosine test.
  LOWERED to LOW (2026-12-29): the standard errors are still finite (0.3 to
  101, seeds 1 to 3), but every fit now warns frmtmb_cert_short, two of the
  three frmtmb_cert_undetermined as well.
- MEDIUM. **A nonlinear pole body with a centered random slope on its
  numerator stops 556 to 623 below the hole start's maximum.**
  `a / (x + b)`, `a ~ 1 + (1 + t | g)`, b ~ 1, band data
  (1 / (x - 2)), t = 2000 + 3 z, seeds 1 to 3
  (`dev/rel088-ms4-nlslope.R`): the default reaches -26.99, -546.15,
  -611.19 against -9.81, 15.18, 11.62 from `start = list(beta = c(1,
  -1.9))`, with code 1 or a gradient warning, and the pole escape's
  message that its far run was refused. 0.87.1, nlpole2's build,
  slopes2's build and the merged build give the same default fits. The
  multi-start runs 3 to 5 times per fit and the pole escape once; neither
  reaches the hole. Warned, not silent. Owner: the nonlinear pole start
  with group terms.
  CLOSED (2026-12-29): the default fit, the fit from the hole and the fit
  with autoscale = FALSE reach the same maximum on seeds 1 to 3.
- MEDIUM. **A latent `ar(cov = TRUE)` block beside a random slope on a
  column far from zero: the fit stops short with every outer SE lost, and
  fitted() keeps finite SEs with no prediction warning.**
  `bin ~ x + (1 + yr | g) + ar(t, g, cov = TRUE)`, bernoulli, yr = 2000 +
  3 z (`dev/rel088-ms2-heldcenter.R`, osa and lrb designs, seeds 1 to 3):
  code 1 with frmtmb_conv_code and a gradient warning; on 4 of the 6 fits
  every outer parameter is lost "nocurv"; the in-sample fitted() SEs are
  0.00 to 1.04 of the same model on the standardized column, which fits
  (lost: the three correlation parameters, "boundary"). Centering is not
  taken on a fit with a latent residual (jcs_center_wanted()). The same on
  0.87.1, but lrb seed 3, where both builds give NaN and 0.88.0 warns.
  Silent at prediction, warned at the fit. Owner: centering beside a
  latent residual, and the SE check on a stopped fit.
  CLOSED (2026-12-30), no longer occurs. The filed designs, seeds 1 to 3: 5
  of 6 reach the standardized column's log-likelihood within 1e-6, lose the
  same correlations ("boundary") and give fitted() standard errors within
  3e-4 of its. osa seed 2 ends 1.4e-5 above its twin, warned (cert_short),
  with fitted() standard errors 0.79 to 1.00 of the twin's (LOW).
- LOW. **One SE the re-measure makes finite has no reference that decides
  it.** frmtmb.sample's test-flat-prior.R, `frm(y ~ x + (1 + x + z | g))`
  on its seed-5 data: theta_6 lost "flat" on 0.87.1 (NaN), 143.6 after
  the re-measure; every other SE is unchanged. The Richardson Hessian of
  the outer gradient at the optimum is indefinite (eigenvalue -11.1, also
  with theta_4 and theta_5 held), so it does not say which is right
  (`dev/rel088-chkb-ref.R`). A reparametrized twin is the next check.
  CLOSED at the 0.88.0 release (consolidation): 143.6 is right and 0.87.1's NaN was finite-difference noise (lane seremeas's diagnosis, `dev/seremeas-fp.R`). With theta_6 fixed and the rest refit, the profile's curvature gives an SE of 138 to 148; the Richardson eigenvalue depends on the step (-6.27 at h = 1e-3, -0.077 at h = 1e-2) and the objective rises on both sides along its direction; the shifted and scaled twin reaches the same objective within 1e-5, and its theta_6 SE of 191 lies inside its own profile range, 169 to 222.
- LOW. **test-xbeta-zibb-hurdle-cum.R, "xbeta fits a precise response,
  with its ends", lets a warning escape under this machine's OpenBLAS
  copies.** "Large maximum absolute gradient at the optimum (0.138 at
  (Intercept))" at line 454, under OpenBLAS 0.3.26 and 0.3.32 with
  LAPACK, CORETYPE Haswell and unset (`dev/rel088-ob.sh`); the reference
  BLAS gives none. The same on 0.87.1 with 259949fc's copy of the file,
  and on every lane's build (`dev/rel088-obfix.sh`, `dev/rel088-obfix2.sh`),
  so not from this round; the ubuntu runners were green at 259949fc. The
  test allows "false convergence" and the SE warning on that ridge, not
  this one. Owner: the xbeta precise-response fixture.
  See the entry on xbeta() under OpenBLAS (2026-12-30).

### From lane routeb

Record: `dev/routeb-findings.md`. "The reference" is the best of five
fits of the same model, each point re-evaluated on the centered tape
(`dev/routeb-ms.R`, `dev/routeb-mssum.R`; lme4's profiled deviance at a
fit's point, `dev/routeb-lme4chk.R`, checks that re-evaluation).

- **MEDIUM. Route (b) at a boundary covers only the correlation of a
  2 x 2 `us()` block past the clamp in both coordinates; the other
  boundary stops still warn at the reference** (the rest of the slopes2
  item on 5778 and 5732). On the 22 out-of-sample designs, seeds 1 to 10
  (`dev/routeb-ms.R oos`), 7 fits warn at the reference after the lane: on
  `fac_year` seeds 1 and 10 and `fac_dose` 1 and 10 (a 3 x 3 block, `1
  + trt + x`), "false convergence (8)" with a gradient warning or an SE
  warning, 3.8e-8 to 8.6e-4 below the reference; `ar_year` 6, 7.8e-9;
  `outlier_dose` 4 and `year_zero30` 4, "false convergence (8)" beside
  the boundary message, 1.6e-6 and 1.1e-6. Also out of reach: an sd at
  zero in the centered coordinates, and a correlation past the clamp
  there but not in the column's units (calib2 binlev c0 = 2 and 3:
  centered 148, user 23.2), which keep 0.88.0's route. A block of
  dimension 3 or more needs the held rows of the Cholesky factor mapped
  (se_edge_cor()'s rows) in both coordinates.
  Measured (2026-12-30): of 220 fits none is short and 5 warn; 4 of the 5
  warn in standardized units too. A boundary test for blocks of dimension 3
  or more needs the block's eigenvalues. Open.
- **MEDIUM. A flat `s(w)` beside a year slope still warns at the
  reference** (item 6181 at 259949fc). `y ~ s(w) + x + (1 + x | g)`, x =
  2000 + 0.03 z, seeds 1 to 4 (`dev/routeb-designs.R` "smooth"): 3 of 4
  warn "false convergence (8)", 2 with a gradient warning, within 9.5e-6
  of the reference, on 0.87.1, 0.88.0 and the lane alike; route (b) is
  taken on none of the 8 fits (x = 2000 + 0.1 z, seeds 11 to 14, at the
  maximum with the converged-at-max message). The smooth's sd at zero is
  not a boundary the lane's route maps.
  CLOSED (2026-12-29): the pre-fit was at the maximum; its one flat
  direction, the smooth's log sd at zero, is outside the centered block, and
  autoscale_fit_boundary() now takes it. 8 of 8 certified, within 1e-12 of
  the standardized twin (4 of 8 warned). The same for `(1 | h)` with no
  variance, `sigma ~ s(w)` and REML; fitted() standard errors within 2e-6
  of the twin's, 9e-4 before. test-slope-center.R.
- **MEDIUM. Route (b) does not run under a prior** (the priors part of
  item 5732). `y ~ x + (1 + x | g)`, x = 2000 + s z, s = 3, 0.3, 0.03,
  a normal() prior on the slope or a student_t() prior on its sd, wide to
  tight (`dev/routeb-designs.R` "prior", 18 fits, the log posterior with
  the sd prior on the log sd scale): 0.88.0's default is more than 1e-3
  below the reference on 3 (s 0.03: 1.56 and 0.0131; s 0.03, sd prior 1:
  1.89e-3), all warned, and warns at the reference on 5 of 18 (0.87.1:
  9 short, up to 7.98). A pre-fit that carries the prior mapped to its
  coordinates would let the route run.
  Replayed 2026-12-29: 2.01 short on one of 18 (case 302, warned), and 6
  warn within 1.1e-3 of the twin (104, 203, 205, 303, 304, 305).
  PARTLY DONE (2026-12-30): the start check runs on the centered tape under
  a prior on a slope or a standard deviation: on 168 fits under twelve sets
  of priors, 13 are higher (up to 11.3) and none is lower. A prior on a
  correlation keeps the user's tape, where its modes are; from centered
  starts one fit was 0.011 short. Open: the fit itself ends on the user's
  tape, and 7 of 18 designs warn where the standardized fit does not.
- **LOW. A fit off route (b) reports a log-likelihood up to 1.9e-3 above
  its point's value near a singular covariance.** The user's tape loses
  those digits: 0.88.0's default on the out-of-sample set, largest
  1.85e-3 (`nested_year` 1); on the lane 4.2e-4 (the fits it moves to
  the route read 0). logLik(), AIC() and anova() read it. The lane
  compares the default's starts on the centered tape where the default's
  own fit is a boundary stop; where it is an interior route (b) fit,
  the other starts are still read on the user's tape.
  CLOSED (2026-12-30) for fits that end on the centered tape, whose rivals
  are read there too. A fit that ends on the user's tape still reports that
  tape's value: 1 of 220 is off by more than 1e-5 (7.9e-4, warned).
- **LOW. The boundary route's gate refuses a pre-fit whose gradient is
  just above `grad_tol` where the twin's check accepts it.** `y ~ x + (1 +
  x | g)` under REML, 25 groups of 12, x = 1990 + 5 z, the slope -0.7
  times the intercept, seed 1 (the review of 2026-12-07): the pre-fit
  stops at code 0 with no warning and only the correlation lost
  ("boundary"), but its largest gradient is 1.18e-3, so the gate refuses
  it, and the fit warns "false convergence (8)" and "Large maximum
  absolute gradient", where the standardized twin gives the boundary
  message alone. check_convergence() accepts such a gradient when the
  Newton step gains at most `grad_tol`; the gate could ask the same.
  A binomial fit of that design (seed 1, gradient 1.38e-3) is refused
  the same way, but its twin warns too.
  CLOSED (2026-12-30): the Newton gain decides, not the gradient. On 24 fits
  the build before warned on about 12 with a sound boundary fit; 1 warns
  now, and its pre-fit did stop short.

## Filed at the 0.87.0 release (2026-12-05)

### From lane trunc

- LOW. **`log_sum_exp()` and `log_diff_exp()` in a nonlinear body are
  `NaN` on the tape where both arguments are infinite**, where Stan's
  are `-Inf` (`log_sum_exp(-Inf, -Inf)`, `log_diff_exp(-Inf, -Inf)`)
  or `Inf` (`log_sum_exp(Inf, Inf)`). On doubles and with one argument
  a data column they are Stan's (`R/ad-env.R`). A body reaches it when
  two terms it computes on the tape are both `log(0)`. A fix needs a
  comparison on the tape (`TapeConfig(comparison = "tape")`, which
  frmtmb has not adopted). Test: a body `log_sum_exp(b + log(x),
  b + log(x))` on a row with `x = 0`, against Stan's `-Inf`
  (`dev/trunc-findings.md`, item 4).
  CLOSED (2026-12-30): -Inf with zero derivatives at (-Inf, -Inf). A
  nonlinear fit that calls log_sum_exp() takes 1.3 times as long.
  `log_sum_exp(Inf, Inf)` is still NaN, where Stan gives Inf.
### From lane compois

- **MEDIUM: the COM-Poisson normalizing constant is RTMB's Laplace
  approximation where `mu > 100`, `mu * shape > 200`, `shape < 2 mu`.**
  It is up to 1.94e-6 too large on the log scale and jumps by 9.15e-7
  across `mu = 100` at shape 3 (TMB-8 in `dev/upstream-bugs.md`). Each
  row's log-likelihood there differs from brms 2.24.0's by that much,
  and the objective of underdispersed counts near 100 has a step of
  n times that. Fix: an exact constant upstream, or an atomic of
  frmtmb's own with derivatives to third order
  (`dev/compois-findings.md`, item 2).
  CLOSED in the round of 2026-12-05 (lane compoisk): frmtmb's own sums replace RTMB's constant; log Z within 1.4e-14 of Rmpfr (relative) on 210 points, no step at mu 100.
- **LOW: RTMB's COM-Poisson series stops at 1e4 terms per side.** At
  `mu = 1`, `shape = 1e-4` the log constant is 1.94e-4 too small, with
  no warning (TMB-9). brms 2.24.0 sums to 1e5 terms or errors.
  CLOSED in the round of 2026-12-05 (lane compoisk): the sums have no term limit but 2^24 a row (NaN past it); mu 1, shape 1e-4 within 64 eps of the long series.
- **LOW: the COM-Poisson upper-tail window has a length cap.** The
  survivor's window is `40 sqrt(max(q))` terms, from 100 up to 4000:
  about 6 sd for a dispersion down to 0.02 at counts up to 10000. A
  broader distribution, or larger counts, leaves the geometric bound to
  cover the rest, and below a survivor of 1e-3 that bound
  overestimates (log S 9.9e-3 off at mu 3000, shape 0.05, with the
  100-term window it replaced; `dev/reviews/2026-12-03-compois.md`,
  MEDIUM 1). The window costs one `logspace_add()` per term and
  censored row: at 200 right-censored rows near 3000 the tape took
  3.48 s for 2.23 s and 20 gradients 4.47 s for 2.50 s
  (`dev/compois-fix1-cost.R`). The length comes from the largest count
  in the call, so narrow rows pay for it too (about 2200 terms at
  counts near 3000, nu near 1, sd 55; fits 1.5x to 1.7x). Fix: a
  per-row window from each row's own spread, a sharper remainder, or an
  atomic.
  CLOSED in the round of 2026-12-05 (lane compoisk): each tail is summed to its own bound per row, no window or cap; log S within 1e-13 at mu 1e5, shape 0.002, where it was 7.0e-2 off.
### From lane ordinal

- LOW. **The one-step density of `acat("cloglog")` is NaN from a linear
  predictor of 1000.** It sums every category times a 0 or 1
  indicator, and there the other categories' log probabilities are
  below -1.8e308 and come out `-Inf`; the data path is finite
  (`dev/ordinal-findings.md`, round of 2026-12-03, item 2).
  CLOSED in the round of 2026-12-03 (lane ordinal): the cloglog clamp at 500 keeps those categories near -1.4e217, finite; the review's osa2.txt has 0 non-finite to eta = 1e8.
- LOW. **Under `softit`, a category between two thresholds that are
  one ulp apart in `tau - eta` is `-Inf`** (at |eta| = 1e16, where the
  reference is about -74). brms 2.24.0's `log_lik()` is `-Inf` there
  too; only a closed-form difference of the two CDF values would
  recover it. `cauchit` is exact there since the round of 2026-12-03
  (its category is one `atan2()` angle: -74.1343056811 at
  (1e16 + 2, 1e16), equal to Rmpfr; `dev/reviews/ordinal-rv-out/atan2.txt`).
  CLOSED (2026-12-30): within 1e-14 of a 600-bit reference.
- LOW. **Under `cauchit`, an ordinal category between two thresholds
  is `-Inf` once its probability is below the double range**, from
  |eta| of about 2e154, where its log probability is a double. In
  `ord_log_gap()` the scaled `(a s) b` overflows once |a b| passes about
  1.8e308 / s, and the angle is `atan2(finite, Inf) = 0`. The short
  check's `dev/reviews/ordinal-rv-out/atan2.txt`,
  `cumulative("cauchit")` with thresholds (-1, 0.5, 2): categories 2
  and 3 are -709.94 at |eta| = 1e154 and `-Inf` at 1e160, 1e200 and
  1e300, where the true values are about -737, -921 and -1382. No angle
  form holds a probability below about 1e-308; 0.86.0's form was `-Inf`
  there too. Fix route: in that region take the log probability from
  the asymptotic form log g - log|a| - log|b| - log(pi) (the angle is
  about g / (a b)), switched on |a b|, so the category is finite
  wherever its log probability is a double. Filed in the round of
  2026-12-03 (lane ordinal, short check round 2, finding MEDIUM D).
  CLOSED (2026-12-30): only past |eta| of about 2e154.
- LOW. **The plain-difference branches of the ordinal densities are
  unreachable.** Every link `ord_link()` admits now has a log-odds
  form, so the `is.null(q)` branches of `ord_cumulative_logpmf()`,
  `fam_sequential()`, `acat_general_E()` and `thres_lpdf()` run only for
  a link the constructors refuse. Remove them or keep them as the
  custom-link route, by decision.
  CLOSED in the round of 2026-12-03 (lane ordinal): removed with ord_gap_floor() and ord_cumulative_logpmf_cs(), as the review asked (no custom-link route exists).
### From lane ordbeta

- LOW. **The unit-interval families read `1 - mu` by subtraction
  under the `cloglog` and `probit` links.** `dpar_complement()` and
  `dpar_log1m()` (`R/families.R`) have an exact form only for links
  with a log odds (`logit`, `probit_approx`, `softit`). `1 - mu` rounds
  to 0 at a cloglog predictor of 3.6 and a probit one of 8.3, so the
  beta part of `Beta()`, `zero_inflated_beta()`,
  `zero_one_inflated_beta()` and `xbeta()` reads a second shape of 0
  there, where the exact density is finite. Seen on `ordbeta()` before
  its own exact forms (`dev/ordbeta-probe3.R`: 231 of 2000 cloglog rows
  at `mu = 1`, every one `NaN`); not measured on the other families.
  `ordbeta_mu_logs()` (`R/families-ordbeta.R`) has the forms:
  `1 - mu = exp(-exp(eta))` and `pnorm(-eta)`. Owner: the robust dpar
  accessors.
  CLOSED (2026-12-30): the Beta families read the logit of the mean now.
  cauchit still subtracts: 1e-8 relative at eta 1e10.
- LOW. **The ported brms-suite rows that brms 2.24.0 added for
  `ordbeta` need verdicts at the regeneration.** tests.families.R: the
  links and `link_phi` rows and `print()` pass on frmtmb's `ordbeta()`
  (`dev/ordbeta-probe9.R`); `$closed`, `$ybounds`, `$type` as `"real"`
  and `$include` read brms fields no frmtmb family carries, as for
  `xbeta()` (`dev/brmsport-verdicts-manual.tsv`, families:107 to 122 of
  brms 2.23.0); `$dpars` passes. tests.log_lik.R, tests.posterior_epred.R
  and tests.posterior_predict.R call `brms:::*_ordbeta()` on a
  hand-built `brmsprep`, and tests.stancode.R reads Stan code. Owner: the
  consolidation's ledger run.
  CLOSED in the round of 2026-12-05 (lane port224): log_lik:598/:599 and posterior_predict:250/:251 ported, pass (598's value check against brms:::log_lik_ordbeta() holds, rel 5.6e-14); the epred row is bin 3I, measured: 2.2e-16 abs (dev/port224-probe-brms.R)
- LOW. **A `mixture()` component gets no linear predictor, so it loses
  the exact tail of its mean.** The objective stores `.eta_mu` for a
  plain family, but not `.eta_mu<k>` for a component, so a component's
  density reads `mu<k>` and its saturation. The review's probe H
  (`dev/reviews/ordbeta-rv-h.R`): `mixture(ordbeta, ordbeta)` with the
  intercept moved by +37 has a finite objective and a non-finite
  gradient, where `ordbeta()` alone stays finite in both. The behavior
  is generic to mixtures, not new with ordbeta: every component that
  reads `dpar_complement()` or `dpar_log()` is affected. Owner: the
  mixture objective.
  CLOSED (2026-12-30): components get their linear predictors. A mixture fit
  takes 1.19 to 1.31 times as long.
### From lane misc

- MEDIUM. **`frmtmb_control(optimizer = "optim")` drops optim's own
  options in silence.** `optimize_obj()` (`R/fit.R`) always runs
  L-BFGS-B and passes only `maxit`, `factr`, `pgtol`, `trace` and
  `REPORT`, so `method = "BFGS"`, `reltol`, `abstol`, `parscale`,
  `ndeps` and `lmm` are ignored, and the fit says nothing. `reltol` and
  `abstol` still turn `newton_polish()` off, which reads any named
  tolerance as the caller's stopping rule. test-pooled-anova.R asked
  for BFGS to `reltol = 1e-14` this way and got L-BFGS-B at
  `factr = 1e7`, 2.3e-6 short in its coefficients
  (`dev/misc-findings.md`, item 1). Fix: refuse an `optCtrl` name the
  chosen built-in optimizer does not read, or pass `method` through.
  CLOSED in the round of 2026-12-03 (lane misc, fix round 1): refused by
  name (`optim_lbfgsb_ctrl()`, `R/fit.R`); test-optim-ctrl.R.
- QUESTION. **Pooled D3 pools a gaussian sigma on the log scale; mice
  3.20.0 and mitml pool sigma^2.** On 200 rows and 6 imputations the D3
  statistic differs by 0.02 percent and the RIV by 0.1 percent from both
  (`dev/misc-mice-d3.R`). Meng and Rubin (1992) leave the scale open;
  the lane recommends keeping the log scale, which is defined for every
  family's parameters (`dev/misc-findings.md`, item 1).
  CLOSED in the round of 2026-12-03 (lane misc): the user kept the log scale;
  ?anova.frmtmb_multiple states the difference.
- QUESTION. **`mixture(refcat = NA)` (brms 2.24.0, #1450) is not
  supported.** Without a reference category the likelihood is flat
  along a common shift of every `theta<k>` predictor, which brms
  identifies only through priors. Options and a recommendation are in
  `dev/misc-findings.md`, item 4.
  CLOSED in the round of 2026-12-03 (lane misc): added as brms writes it
  (the user chose option A); test-mixture-refcat-na.R.
- LOW. **The summary of a smooth at a zero sd prints a negative edf.**
  `frm(bf(y ~ s(X, by = L, k = 5)))` with a numeric matrix `X` prints
  "edf of the penalized part -0.38" where the sd is at the boundary
  (`dev/misc-mrf-trace2.R`, `misc-out/mrf-trace2.txt`). An edf is
  not negative.
  CLOSED (2026-12-30): larger than filed. The edf of every smooth was wrong
  (0.28 for mgcv's 0.90 at 40 rows), as the covariance held the uncertainty
  of the standard deviations. Now mgcv's to 4 digits on gaussian fits and
  0.005 on poisson.
- LOW. **`predict()` on a `mixture(refcat = NA)` fit without a prior
  draws at the estimates.** It warns "the covariance of the estimates
  could not be recovered from the Hessian, so the draws are taken at
  the estimates alone": the draws are of every parameter, and the theta
  coefficients have no covariance along the flat direction
  (`dev/misc-wse-predict.R`). The predicted weights themselves are
  right: since fix round 1 of the round of 2026-12-03 (review finding
  1), `fitted(dpar = "theta<k>")` takes the delta method through every
  theta predictor, and on such a fit gives the reference-category fit's
  standard error to 2.2e-5 relative, with no warning
  (`dev/misc-wse-noprior.R`; before the fix it was NaN, or with a
  prior 20 to 30 times too large). Fix: draw the identified directions
  only (the reference-category parameterization).
  CLOSED (2026-12-30): the draws hold the shared shift, and nothing warns.
- LOW. **`AIC()` and `BIC()` of a `mixture(refcat = NA)` fit count the
  unidentified theta coefficients**: one more parameter per shared
  coefficient than the same model with a reference component, so AIC is
  larger (2483.9 against 2479.9 on three components with
  `theta<k> ~ x`, `dev/misc-refcat-probe3.R`). Documented in `?mixture`.
  CLOSED (2026-12-30): the shared shift is not counted.
- LOW. **Character `newdata` for the grouping factor of an `re` or `fs`
  smooth stops in mgcv.** `s(g, bs = "re")` with `g = c("a", "b")` in
  newdata: "'names' attribute [1] must be the same length as the vector
  [0]"; `s(x, g, bs = "fs")`: "'names' attribute [2] ...", also with
  `allow_new_levels = TRUE`. brms 2.24.0 builds `standata(newdata = )`
  for the `re` case (`dev/reviews/misc-rv-smooth.R` section 6,
  `misc-rv-out/brms224.txt`). Pre-existing. Fix: read a character
  grouping variable as the fitted factor before
  `smooth_newdata_check()`, keeping its new-level rule.
  CLOSED in the round of 2026-12-05 (lane parity4): a character grouping column becomes a factor with the fitted levels first.
- LOW. **Fixed mixing proportions fail with the wrong message.**
  `bf(y ~ 1, theta1 = 0.3, theta2 = 0.7)` with `mixture(gaussian(),
  gaussian())`, with or without `refcat = NA`, stops with "dpar(s) not
  available ... theta2"; brms 2.24.0 builds both
  (`dev/reviews/misc-rv-brms.R`, `misc-rv-out/brms224.txt`).
  Pre-existing.
  CLOSED (2026-12-30): every weight given is scaled to sum to 1 and held, as
  in brms. One weight alone still reads as a log ratio, where brms refuses:
  the user's decision.
### From lane cox

- LOW. **`influence()` places a `cox()` baseline's knots again on each
  deletion refit.** `influence.frmtmb_fit()` rebuilds the frame from the
  kept rows (`R/influence.R`), and keeps the fit's `s()` basis
  (`smooth_map`) and `gp()` scale (`gp_map`) because a basis that moves
  with the deletion is a change of model, not of data. The `cox()`
  baseline basis has no such map, so `aterm_data()` places its knots on
  the kept rows: on `dev/cox-probe-influence.R` (seed 5, 60 rows) the
  internal knot is 0.7076669 on all rows and 0.7058677 without group
  1. brms 2.24.0's `kfold()` also places the knots again in each fold's
  refit, so this is a design choice, not a parity defect. Fix, if
  wanted: a family data map in `assemble_frame()` that `influence()`
  passes, as it passes `smooth_map`.
  CLOSED (2026-12-30): `influence()` holds the knots of the full fit.
- LOW. **`cox()`'s check on too few distinct times names event times
  and counts all times.** `valid_y` in `fam_cox()` refuses "fewer
  distinct event times (n) than baseline basis functions", with `n`
  the distinct observed times, censored ones included. Since the
  knots are placed on the event times only, the message reads as a
  count of events. Fix: say "observed times", or count the events if
  a basis with fewer distinct events than `df` is shown to be
  unidentified (brms has no such check). `test-cox.R:191` matches the
  current wording.
  CLOSED (2026-12-30): the message names observed times.
- HIGH. **`refit()` keeps a family's data built from the OLD
  response.** `refit.frmtmb_fit()` (`R/sugar.R`) replaced `frame$y` and
  kept `frame$aterm_values`, where `frmtmb_family(aterm_data = )`
  stores data that is a function of the response. Silent: no warning.
  Measured on rellib-r25 (0.86.0):
  - frmtmb.survival `cox()`: the baseline's `Zbhaz`, `Zcbhaz` and
    `cox_cb` stay at the old times. `dev/reviews/cox-rv-paths.R`, seed
    77: refit b_x 0.5125 where the new times on the fit's knots give
    0.1240. `test-cox.R` "refit() fits a new response on the fit's own
    knots" fails 5 ways on rellib-r25 (`dev/cox-out/before-cox3.txt`).
  - frmtmb.eam `gddm()`: the rows' time-grid indices (`.gddm$i1`, `i2`,
    `w`) stay at the old times. `dev/cox-probe-eamrefit.R` (seed 5,
    120 rows, new times `rt * 1.05`): refit logLik -19.02928368, the
    ORIGINAL fit's value, where a fresh fit on the new times gives
    -24.20692637.
  - frmtmb.eam `wiener()` with interval censoring: `cens_ylo` (an
    interval's lower edge) stays at the old times. Same script (seed 29,
    300 rows, 50 interval rows, new times `rt * 1.05`): the logLik still
    equals a fresh fit's (difference 8.92e-12), so no wrong value was
    found on this design, but the stale data is there.
  CLOSED in the round of 2026-12-03 (lane cox): refit() calls aterm_data() again on the new response, with the fit's values in reach; gddm then equals a fresh fit (1.93e-12), wiener's cens_ylo is the new response; no frmtmb.eam code changed, and frmtmb.eam has no refit() test yet.
- MEDIUM. **frmtmb.eam has no test that `refit()` of a `gddm()` or
  interval-censored `wiener()` fit equals a fresh fit on the new
  response.** The core fix above reaches both through their
  `aterm_data()`, and is measured by `dev/cox-probe-eamrefit.R` only.
  Fix: port that script's two cases into frmtmb.eam's tests, each seen
  to fail on rellib-r25.
  CLOSED in the round of 2026-12-03 (lane cox): gddm case added as frmtmb.eam test-gddm-refit.R, 2 of 4 fail on rellib-r25 (refit logLik off by 5.177642689), 4 of 4 pass on the lane; the wiener interval case showed no wrong value and is not tested.
### From lane gpby

- **HIGH. Fits with two or more exact gp() blocks still stop silently
  short, by up to 25.9.** After the second start from the joint sweep
  (3 steps), 62 of 660 simulated fits stop short of the best of four
  starts and a theta-start reference by more than 1e-3, at code 0 with
  no warning (139 on 0.86.0). By class: `gp(x, x2, by = g, iso = FALSE)`
  13, poisson 3-level `gp(by = g)` 13, `gp(by = g) + gp(x2, k = 10)` 9,
  `gp(x2) + gp(x, by = g)` 6, Gamma `shape ~ z` 5, bernoulli 3, poisson
  2-level 3, gaussian 2-level 2, with `sigma ~ z` 2, 3-level unbalanced
  2, poisson `gp(x) + gp(x2)` 2, 3-level 1, binomial 1. The worst
  (`dev/gpby-r87-out/mg-sum.txt`, SHORTM3 lines; data of
  `dev/reviews/gpby-rv-grid.R`, seed 91000 + 37 seed + n, and of
  `dev/gpby-r87-scope.R`):

      byiso wig 80 4    -96.853511 against -70.956040  25.897
      byiso wig 80 2    -98.252224 against -76.182560  22.070
      byiso wig 80 3    -80.214318 against -63.350086  16.864
      bymix two 80 4    -49.050502 against -34.983492  14.067
      byiso mix 40 3    -68.721198 against -57.558439  11.163
      byiso wig 80 1    -85.700394 against -74.567846  11.133
      zby two 80 4      -45.993630 against -36.103072   9.891
      bymix two 80 3    -46.022770 against -37.434567   8.588
      by step 80 2      -29.939160 against -22.635875   7.303
      zby two 80 3      -46.471491 against -39.309760   7.162

  Descending from all 11 steps of the joint sweep leaves 38 (worst
  14.07) at 1.87 times the time of the fit (dev/gpby-r87-mgrid.R; review
  of lane gpby, 2026-12-03, H2). Not reached: a joint sweep that also
  moves each dimension of an `iso = FALSE` block apart.
  CLOSED in the round of 2026-12-05 (lane gpjoint): a unit sweep (each term, level and iso = FALSE coordinate) and the approximate field in the marginal; silent short 59 -> 42 of 660, worst 25.90 -> 7.30; the rest refiled ("From lane gpjoint").
- **LOW. `gp(x, by = g, scale = FALSE)` stops with "incorrect number of
  dimensions" where a level's x has one value.** brms 2.24.0's
  `standata()` takes it (`Nsubgp_1 = 15 15 1`). With `scale = TRUE`
  frmtmb refuses it by name, as brms does. Pre-existing on 0.86.0. The
  stop is in `gp_corr(theta, blk)[p, p, drop = FALSE]`, beside "no
  non-missing arguments to min" from the positions' smallest gap.
  Reproducer `dev/gpby-r87-l5.R` (log `dev/gpby-r87-out/l5.log`):

      set.seed(1)
      d <- data.frame(x = c(runif(30, 0, 10), 5, 5, 5),
                      g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
      d$y <- sin(d$x) + 0.05 * rnorm(nrow(d))
      frm(bf(y ~ g + gp(x, by = g, scale = FALSE)), data = d)

  (review of lane gpby, 2026-12-03, L5).
  CLOSED in the round of 2026-12-05 (lane parity4): the one-position level is refused before the fit, naming the term and the level; fitting it is filed MEDIUM in this round.
- **LOW. Where the Gamma profile start's time goes, for the open item
  "Cut the cost of the gp() profile start".** Measured on the lane
  build (`dev/gpby-r87-cost3.R gamma 1:4`, 40 rows): 0.70 of the wall is
  inside gp_profile_relin(); of its 4628 objective evaluations 1866 are
  first steps, 2762 capped later steps, 534 down steps past the 6th. The
  3 rows it fixes read above the fit at d4, d5 and d4. A cap of 6 down
  steps would take the ratio from 3.49 to about 3.2, and needs the
  gsigma, `sigma ~ s(z)` and Gamma grids rerun first
  (dev/gpby-findings.md, round of 2026-12-03, item 3).
  Acted on (2026-12-30), with the item it measures.
- **LOW. `conditional_effects(conditions = NULL)` is refused.** brms's
  default is `conditions = NULL`, and brms takes it written out; frmtmb's
  default is `list()`, and `check_named_list()` refuses `NULL` ("must be
  a named list, e.g. conditions = list(z = 0), not NULL"). A call ported
  from brms that spells the default fails. Found writing
  `dev/gpby-r87-pred2.R` (dev/gpby-findings.md, round of 2026-12-03,
  item 1).
  CLOSED in the round of 2026-12-05 (lane parity4): conditions = NULL and int_conditions = NULL are the defaults, on the fit and on draws.
- **LOW. The brms test helper cannot start brms at a degenerate exact
  gp() fit.** `brms_fixed_fit()` on `y ~ gp(x, by = g) + gp(x)` (exact,
  data of `dev/gpby-r87-byx.R`), where the fit put the by-levels' sds at
  7e-5 and the plain field's length scale at 3.7e-143, stops in rstan
  with "no more scalars to read"; the same model written `gp(x) + gp(x,
  by = g)` ends 3.2e-7 higher (-76.1264773 against -76.12647762,
  `dev/gpby-r87-out/pred2-before.log`) and works. Not studied further;
  it limits only which fits the gated parity tests can read.
  Reproduced (2026-12-30): the length scale is 3.7e-142. Open; it concerns
  the test helper only.
### From lane ppout

- MEDIUM. **`xbeta()` and `zero_one_inflated_beta()` have no CDF
  slot**, so `posterior_predict(output = )` and `predict(output = )`
  refuse `"probability"`, `"pit"` and `"quantile"` for them where brms
  2.24.0 answers (`pxbeta()`, `pzero_one_inflated_beta()`); `cens()`
  and `trunc()` cannot reach them either. Owner: the families' CDFs.
  CLOSED in the round of 2026-12-03 (lane ppout): the outputs take the closed forms brms uses (`pp_fast_zoib()`, `pp_fast_xbeta()`); `cens()` and `trunc()` are the next item.
- LOW. **`xbeta()` and `zero_one_inflated_beta()` still have no CDF
  slot**, so `cens()` and `trunc()` cannot reach them. Their closed
  forms are in `R/pp-output.R` for the outputs; a `cdf_log` slot built
  from them would serve the likelihood too. Owner: the families' CDFs.
  CLOSED in the round of 2026-12-05 (lane parity4): both have a cdf_log slot (brms's pxbeta(), pzero_one_inflated_beta()); an xbeta() mixture component takes cens(); cens()/trunc() on the families alone stay refused, as brms 2.24.0 refuses them.
- LOW. **`exponential()` and `weibull()` CDF slots form `1 - exp(-z)`**,
  so their lower tail has 1e-16 absolute steps: the quantile output at
  `p = 1e-12` is 3.3e-5 and 2.0e-5 relative from `qexp()` and
  `qweibull()` (`dev/ppout-out/parity-after3.txt`, `quant_tiny`). A
  `cdf_log` pair with `log(-expm1(-z))` would fix both.
  CLOSED in the round of 2026-12-03 (consolidation): lane trunc gave
  both families a log-scale `cdf_log` pair, and the outputs take R's
  `pexp()`, `qexp()`, `pweibull()` and `qweibull()`; see the record for
  the merged build's numbers.
- LOW. **A family without R's own `p` and `q` functions bisects its
  quantile once per draw** and evaluates its tape-written CDF slots on
  doubles: the doubles paths of fix round 1 (`pp_fast()`) cover
  gaussian, student, lognormal, Gamma, exponential, weibull, beta, the
  negative binomials, geometric, poisson, binomial, bernoulli,
  zero_one_inflated_beta and xbeta. Stacking the draws of a family
  without `extra_pars` into one vector would cut the rest's R overhead.
  PARTLY DONE (2026-12-30): Chandrupatla's method halves the time of
  continuous responses. The draws are not stacked into one call.
- LOW. **An ordinal output evaluates the family's log density once per
  category on doubles**, where `RTMB::logspace_add()` dispatches per call
  (40 percent of a cumulative probability output,
  `dev/ppout-out/prof2.txt`). `fitted()` (`ord_probs_from_eta()`) pays
  the same cost. A doubles form of the ordinal densities would close
  both. Owner: the ordinal densities.
  Measured (2026-12-30): about 2.5 ms a draw at 200 rows and 5 categories; a
  second form for doubles only is not worth its upkeep.
- LOW. **student()'s quantile output takes R's `qt()`**, which far in a
  tail loses digits: at `log p = log(1e-300)` it is 2.0e-11 off in log p
  (about 3.5e-9 relative in `x` at `nu = 4`), where a bisection on the
  family's CDF is 3.3e-16.
  brms 2.24.0 calls `qt()` too, so the outputs match brms.
  Bisecting the tail beyond `|p| < 1e-100` would recover the digits.
  CLOSED (2026-12-30): qt()'s own error, which brms has too.
- LOW. **Two inversions of a truncated CDF**: `sim_trunc_inverse()`
  (`R/families-cdf.R`) draws by inversion and `pp_quantile_out()`
  (`R/pp-output.R`) finds a quantile; one could serve both, with the
  uniform as an argument.
  CLOSED (2026-12-30): one inversion serves both.
- LOW. **com_poisson's outputs are not measured against brms 2.24.0**:
  frmtmb's `compois()` takes the mean, brms's `com_poisson()` another
  parameter (#1927), so a brms prep needs the conversion lane compois
  owns.
  CLOSED (2026-12-30): the log-likelihood, the epred and the density agree
  with brms 2.24.0 to rounding, and the draws in distribution.

### From the consolidation

Record: `dev/round-20261203.md`.

- LOW. **`restart_rel_tol()` read `reltol` for `optimizer = "optim"`**
  (`R/fit.R`), which L-BFGS-B does not read and `optim_lbfgsb_ctrl()`
  now refuses, so the branch could not be reached (lane misc's review,
  item 2).
  CLOSED in the round of 2026-12-03 (consolidation): the branch is
  gone; test-optim-ctrl.R "the restart tolerance under optim reads
  factr, not reltol".
- LOW. **`allFit()` repeated `optim_lbfgsb_ctrl()`'s list of names**
  (`R/allfit.R`), so the two could drift apart (lane misc's review,
  item 2).
  CLOSED in the round of 2026-12-03 (consolidation): both read
  `optim_lbfgsb_names()` (`R/fit.R`); test-optim-ctrl.R "allFit()'s
  optim names are the ones the refusal accepts".
- LOW. **`softmax_dpar_se()` adds each theta predictor's new-level
  variance as if the predictors were independent** (`R/predict.R`).
  That is exact for one predictor and documented in its roxygen. With
  correlated `|p|` group terms on two or more thetas, the standard error
  of a mixing weight at a new level is approximate (lane misc's review,
  item 3). Measure it against draws before a fix.
  CLOSED in the round of 2026-12-05 (lane silent3): the new-level variance is taken over the thetas jointly (extra_var_grad()); fitted() now draws every theta too.
- LOW. **brms 2.24.0 fixed brms#1828** (a factor multiplier of `mo()`):
  `stancode(y ~ mo(x) * f)` with a three-level `f` now writes one term
  per column (`Csp_1`, `Csp_2`), where 2.23.0 stopped with "replacement
  has 2 rows, data has 3" (`dev/rel087-log/probe/mo-factor.R`, not
  tracked). `test-mo-factor-re.R` still checks the log density against
  brms's program for numeric indicator columns, and `R/frame.R`'s
  `mo_term_entries()` doc describes 2.23.0. Compare with brms 2.24.0's
  own program for the factor.
  CLOSED in the round of 2026-12-05 (lane parity4): brms 2.24.0's program for mo(x) * f (three levels) is frmtmb's model (Csp_1 = fb, Csp_2 = fc); doc and test-mo-factor-re.R now compare with it.
- LOW. **`set_prior()` recycles an argument whose length divides the
  longest**: lengths 2 and 4 give 4 rows, where brms 2.24.0 refuses any
  length other than 1 or the common one ("must have length 1 or the same
  length"; its new test tests.priors.R:163-180). Both refuse 2 and 3, in
  their own words (`dev/rel087-log/probe/setprior.R`, not tracked; ported
  row priors:176). Refuse as brms does.
  CLOSED in the round of 2026-12-03 (consolidation): set_prior() refuses
  any length other than 1 or the common one, in brms 2.24.0's words;
  test-brms-formula-priors.R; the ported row priors:176 holds.
- LOW. **A truncated com_poisson fit with no maximum warns about its
  gradient, not its boundary**: 40 counts clamped into
  `trunc(lb = 1, ub = 8)` (`dev/rel087-kt/cpclamp.R`) take `mu` to
  1.9e-318 and `shape` to 6.5e-5 at convergence code 0. The likelihood
  has no maximum: as `shape` goes to 0 with `shape * log(mu)` held, the
  mass tends to `exp(c y)` on the window, whose best logLik is
  -82.93927322 (c = -0.0477); the fit stops 2.0e-4 short of that at the
  smallest double `mu`. `frm()` warns (`frmtmb_conv_gradient_nonfinite`,
  "a parameter at a boundary of the likelihood") and the intercept's
  standard error is NaN, so the fit is not silent. `compois()` on the same
  data says "Boundary fit: nu_(Intercept) ... moving toward -Inf" and
  reaches -82.93927323, the same on 0.86.0 and 0.87.0. Name the boundary
  for the mode form as for the mean form. `frm_sample()` on that fit stops
  in rstan ("no more scalars to read"; `dev/rel087-kt/ms3-chain.R`).
  CLOSED (2026-12-30): the warning names the boundary, and the code is 1.

## Filed at the 0.86.0 release (2026-12-01)

### From lane smallsilent

- LOW. **`anova()`'s same-data check does not read a registered data
  term** such as frmtmb.eam's `dec()`: two wiener fits of the same
  times under other `dec()` values are likelihoods of other data and
  compare. `loglik_aterms_key()` (`R/frame.R`) reads `cens()` and
  `weights()` only; a registered term would need a declaration that it
  is observation data and not a covariate (`vreal()`, `vint()` are
  covariates of a custom family). Owner: the same-data check.
  CLOSED in the round of 2026-12-05 (lane silent3): frmtmb_register_aterm(observed = TRUE) puts the term in the key; eam's dec() and learn's stage2() declare it.
- LOW. **The pooled `anova()` of two `frm_multiple()` fits compares the
  row counts per imputation only** (`pooled_order()`, `R/multiple.R`):
  not the rows the likelihoods read (5246's rule) and not `cens()` or
  `weights()` (6128's). Owner: the pooled comparison.
  CLOSED in the round of 2026-12-05 (lane silent3): pooled_order() runs anova()'s same-data check per imputation (rows, values, cens(), weights(), me()).
- LOW. **`conditional_effects(band = "boot")` could now honor
  `sample_new_levels = "uncertainty"` and `"old_levels"` on a fit**
  (6240, 6262): each replicate redraws every term and the observed
  levels' draws carry the replicate's prediction error
  (`ce_boot_draws()`), so a lent observed level, read with its error,
  carries its conditional variance. Not built in the round of
  2026-11-30; the refusal (`ce_snl_fit()`) still says a refit holds the
  mode only. Owner: conditional effects.
  CLOSED (2026-12-30): the boot band honors it now.
- LOW. **`ad_min()` and `ad_max()` lose the bound when `x` lies past
  about `2^53 |m|` beyond it** (`x - (x - m)` keeps the rounding of
  `x - m`; 0 there). Item 6062 moved the GEV's clamp of `xi x` to the
  exact `ad_min_far()`; the other 24 direct callers were not audited
  for an unbounded `x`. In the first form of that fix, which made every
  caller exact, the Gamma CDF and log survivor at y = 1e17 changed (3
  rows each, `dev/smallsilent-callers-cmp.R`); whether the old values
  there are wrong was not measured. `exp_neg_capped()`'s
  `ad_max(w, -700)` reads 0 past `w = -6e18`, which a GEV row reaches
  only at |xi| below about 1e-16; the exact form there made the
  outside-row Hessian NaN (`test-family-fitend.R`): at xi = 0 and
  x = -1e19 the tape lpdf is still +1e19 and the cdf `exp(-1)`. Also
  (review of the round, `dev/reviews/smallsilent-rv-farcdf.R`, base and
  lane alike): the negbinomial tape cdf and lccdf are NaN, with
  non-finite gradients, at q = 1e17 and 1e19, and the student (nu 3)
  tape cdf and lccdf are NaN at |q| = 1e300. Owner: the `ad_*` helpers
  (`R/families.R`) and those families' CDF pairs.
  CLOSED (2026-12-30): both are exact on either side. The old forms gave
  silent wrong values past 2^53 of the bound (gamma shape 3 at q = 1e16: log
  F -0.43 for 0).
- LOW. **The boot band at an observed level of a Poisson model covers
  2 to 5 points of 200 less than the Wald band** (183 180 176 against
  187 186 186, 20 groups of 5, review of the round,
  `dev/reviews/smallsilent-rv-cover.R`), and its midpoint sits 0.19
  widths above the estimate. The draw is the fit plus the replicate's
  prediction error, a percentile pivot; on a skewed error the basic
  pivot (fit minus the error) was not tried. Not a regression: the
  base band covered less. Owner: conditional effects.
  CLOSED (2026-12-30): the limits are the order statistics at rank p(B + 1),
  so the intervals are slightly wider at a small number of refits.
- LOW. **A boot band's simulation stream depends on the other rows of
  the call**: `boot_refits()` evaluates `t0 = FUN(fit)` after
  `set.seed(seed)`, and on a grid with new levels `FUN` draws them, so
  the observed rows' band moves with the grid's composition (seed 6,
  boot 30: upper ends 4.30, 3.86, 4.63 and 4.85 at x = 1 over four row
  sets; `dev/reviews/smallsilent-rv-mixdiag.R`). Monte Carlo noise,
  not a wrong value. Take `t0` off the stream. Owner: the bootstrap.
  CLOSED (2026-12-30): the point estimates are evaluated after the
  simulations, so the stream does not depend on the other rows.
### From lane ordmix

- **LOW. Below weights 1 the convergence verdict is looser than the
  optimizer.** Below a mean case weight of 1 the optimizer, its restart
  test and `newton_polish()` count per unit of mean weight (backlog
  5653); `check_convergence()`'s gradient tests and the standard-error
  check's flat-direction tests read the gradient and Hessian as they
  are, so at constant weights 1/1000 a stop with a gradient 1000 times
  `grad_tol` per unit passes. The optimizer stops stricter than that, so
  no false warning follows; a stop the verdict should catch at such
  weights was not constructed. Above weights 1 both read the objective
  as it is (the first version divided there too and made 25 of 432
  heavy-weight fits warn; review of 2026-11-30, item 1).
  Not reproduced (2026-12-30) on 36 fits with equal weights of 1, 1e-3 and
  1e-5. Weights that differ by row were not tried.
- **LOW. The quadrature and importance-sampling objectives carry no
  weight scale.** `obj$env$.frmtmb_fn_scale` is set on the Laplace and
  fixed-effect objective that frm() builds; `quad_fit()`,
  `quad_nest_fit()` and `importance_fit()` optimize objectives of their
  own, which keep the scale of the weights. Not measured.
  CLOSED (2026-12-30): not reproduced at weights of 1, 1e-3 and 1e-5.
- **LOW. A mixture with component-wise random slopes stops where its
  Laplace gradient is not the objective's** (what is left of 5604).
  `(1 + x | g)` in `mixture(cumulative(), cumulative())` (n = 300, 20
  groups) stops at "false convergence" with an AD gradient 1e2 to 1e5
  times the central differences of the objective, which are themselves
  231 to 47480; the inner Hessian's smallest eigenvalue is 2e-6 to 7e-4.
  AD and central differences agree to 1e-8 at the start and 0.05 off
  the stop, and a single `cumulative()` converges, so the tape is right.
  `mixture(gaussian(), gaussian())` with `(1 + x | g)` stops the same
  way, and `(1 + x || g)` too. The convergence warning says so on each
  fit; the remedy is in the inner problem (dev/ordmix-r86-fc.R,
  -fc2.R).
  (2026-12-30): the same defect as the entry on `(1 + x | g)` in an ordinal
  mixture. The remedy is not in the inner problem.
  Refused (2026-12-30) in ordinal mixtures. Open for the others: `(1 + x |
  g)` in a mixture of two gaussians stops on such a spike on 3 of 10 data
  sets.
- **LOW. A bare "NaNs produced" from summary().** On rellib-r23,
  summary() of `dev/ordstarts-run.R`'s cum_sratio slope n300 seed 18
  default fit raised a base R "NaNs produced" warning
  (`dev/ordmix-r86-defer.R`, sum_wc `simpleWarning`). Not traced; the
  lane build was not run on that design.
  CLOSED (2026-12-30): not reproduced on the filed design; the two sources
  of the bare words go to the one vcov() warning.
- **LOW. Gaussian REML with constant weights times 1e-3 stops with
  "NA/NaN gradient evaluation".** Found by the review of 2026-11-30
  (`dev/reviews/ordmix-rv-w.R`, logs `w-*-W.log`): the review's REML
  model at weights scaled by 0.001 fails on 9 of 9 fits (three weight
  patterns, seeds 1 to 3) on rellib-r23 and on the lane build alike;
  the same data at weights 1 fit. Not traced.
  Measured (2026-12-30): not a defect of the fit. The likelihood has no
  maximum there, by the cause of the entry on REML weights that sum below
  the number of coefficients, whose message now says so.
- **LOW. A fit's objective is the scaled one multiplied back.** On a
  weighted fit `opt$objective` is `(f / s) * s` for the mean weight
  `s`, so it can differ from `obj$fn(opt$par)` in the last bit: 11 of
  422 weighted fits, at most 1.12e-15 relative, on the 0.86.0 build
  (`dev/reviews/ordmix-rv-llobj.R`, rerun at consolidation). The 38 of
  422 of the review of 2026-11-30, item 7, came from the lane's first
  build, which divided every weighted fit. `-logLik()` equals
  `opt$objective` exactly. Harmless; an `identical()` test against
  `obj$fn()` would see it.
### From lane drawlaw

Record: `dev/drawlaw-findings.md`.

- **LOW. The direction law cuts prsp:10's steep side to 3% of the
  law's reach.** On the review's poisson random-slope fit prsp:10 the
  firing direction falls by 6.4 at half a standard deviation where the
  normal law says 0.125, so `draw_dir_law()` narrows that side almost
  to the estimate, and the in-sample MAE of the predictive mean goes
  from 0.566 to 0.623 against brms 2.23.0's 0.526 (the reweighting of
  0.84.0's first build gave 0.918). A normal law that misreads the
  likelihood that close to the estimate is a Hessian or Laplace
  question, not a tail one; not read further (`dev/drawlaw-fires.R`,
  log `dev/drawlaw-out/fires-lane.txt`).
- **LOW. The first call that reweights costs 4000 objective
  evaluations.** The pool of `draw_pool_n` = 4000 proposals, which
  keeps the Pareto k's verdict from following one seed (sd 0.08 to 0.14
  over pool seeds at 4000, 0.15 to 0.22 at 1000), is paid on the first
  reweighted call whatever `ndraws` is: on a poisson GLMM with 2000
  levels that is about 4 times 0.84.0's 33.9 s for a default call, once
  per fit, after which calls evaluate nothing. Reweighting fired on no
  GLMM with many levels in the lanes' corpora.
- **LOW. The pool's k margin is a heuristic, not a proof.** The message
  needs the pool's k at most 0.5 (`draw_pool_k_margin` 0.2 below 0.7),
  set on the spread of 8 pool seeds of five fits. Against a k of 16000
  proposals from another seed, the 4000-proposal k differed by more
  than 0.2 on 17 of 56 reweighted fits (zinb seeds 1 to 20 and three
  mixture designs), and mixture_poisson:boundary:20 read 0.467 against
  0.887 and gets the message; mixture_cumulative:interior:19 read 0.686
  against 0.964 and warns only because of the margin
  (`dev/reviews/drawlaw-rv-fr1k.R`, the short review of 2026-11-30). 55
  of the 56 warn either way (backlog 6494).
- **LOW. The direction law depends on the order of its ends.** The
  ends are read in order of their excess, and two near-equal excesses
  decide it: reversing the order changes the new level's 98% width by
  -12% on S0.1:16 (excess 29.03 against 25.68), +7% on S0.1:24 and
  slpw:18, -1% and -2% on slpw:14 and slp10:10. No rounding swaps the
  order (gaps of 0.9 or more), but across neighboring data sets the
  width steps where two excesses cross, as `draw_edge_blend()` was built
  to stop for one side (backlog 4932). A blend of the two orders by
  their gap is one route (`dev/reviews/drawlaw-rv-order.R`).
- **LOW. On the sleepstudy-like fires the narrowed new level covers
  below nominal.** Over slpw seeds 21 to 60, the five fires cover 0.871
  at 90% and 0.974 at 98% under the known-parameter law, against the
  normal law's 0.904 and 0.985 (down to 0.848 and 0.972 on slpw:56);
  every other design stays at or above nominal on its fires
  (`dev/reviews/drawlaw-rv-cov.R`). brms 2.23.0 itself covers 0.84 to
  0.95 at 90% on this lane's slpw fires.
- **LOW. On poisson and binomial(10) random-slope fires the narrowed 90%
  width is 0.83 to 0.86 of brms's.** On 4 of 5 GLMM fires
  (`dev/reviews/drawlaw-rv-brms.R`, widths of counts, so coarse) where
  the gaussian fires were 0.94 to 1.03; brms's prior widens these fits
  and the direction law follows the likelihood. Known-law coverage on
  those designs' fires is 0.928/0.992 (poisson) and 0.949/0.999
  (binomial(10)), only pslope:23 below nominal (0.851/0.956).
- **LOW. The per-direction reading's time is not capped.** It still
  costs 2p objective evaluations once per fit (p 3001: 19.7 s on a
  gaussian GLM; an inner solve each on a fit with random effects). Its
  memory is now bounded (blocks of 32 MB); a cap on p would drop the
  reading where dilution is worst. The remainder of backlog 5457.
### From lane gp

- **HIGH. `gp(by = g)` fits stop silently short, by up to 71 nats.**
  Pre-existing (0.84.0 and the lane build alike). On the data of the
  gsigma grid (seed 74000 + 31 seed + n, five curves, n 40 and 80, seeds
  1 to 4), g two levels drawn with `sample()` after z and the noise:
  `bf(y ~ g + gp(x, by = g))` with a constant sigma is short of the best
  of 10 theta starts per block on 14 of 40 rows, all silent (code 0, no
  warning), worst `wig 80 1` -95.845431 against -25.096163 (70.75 nats);
  with `sigma ~ z` the lane is short on 7 of 40 (0.84.0 on 12), all
  silent, worst `wig 80 4` -83.506393 against -43.456097 (40.05).
  Forcing the profile start on (gp_profile_applies() TRUE) leaves the 14
  rows short. A second mechanism beside 6390's, not a start for one
  field (review of lane gp, 2026-11-30, finding 2;
  dev/reviews/gp-rv-scope2.R, gp-rv-scope.R class `by`, gp-rv-force.R
  byc).
  CLOSED in the round of 2026-12-03 (lane gpby): a second start from a sweep of every exact field's length scale at once (gp_marginal_joint_max()); byc 16 -> 2 silent short, by 7 -> 2; the rest filed again (HIGH, From lane gpby).
- **MEDIUM. predict() under `REML = TRUE` or `profile = TRUE` keeps the
  first-order draw of an exact field beside another random effect.**
  The field's mode at each replicate's own beta (gp_field_draw_plan_inner())
  needs gp_field_newton(): one exact gp() block, the model's only random
  effect, in a predictor that is no body's. Elsewhere the tape's inner
  solve would move beta too, so the first-order draw stays. Measured on
  `y ~ gp(x) + (1 | g)` (the 6403 data, set.seed(9200), 30 rows, a group
  of 5 levels; predict at rows 5 and 15, ndraws 4000, set.seed(1)): sd
  REML 1.636 and 1.619, profile 1.285 and 1.310, where ML reads 0.309 and
  0.277 and the noise is 0.20; the profile fit has the ML estimates. The
  size of the defect 6403 closed (review of lane gp, finding 3;
  dev/reviews/gp-rv-draw2.R).
  CLOSED in the round of 2026-12-05 (lane gpdraw): the field is drawn from its law given each draw's parameters and other group effects on every route; REML/profile sd over the exact law 2.0 to 11.8 -> 0.96 to 1.03 on three gaussian designs; with re_formula = NA the field is drawn with the group effects at each draw's parameters, 0.96 to 1.02 (dev/gpdraw-findings.md).
- **LOW. Under `REML = TRUE` the group effects' deviation is drawn from
  the joint draw over beta and b, while beta is drawn on its own.** For
  an exact field this double counted the beta-field tradeoff
  (dev/gp-findings.md, 6403: the field's own rows of the joint precision
  fixed it there). For a `(1 | g)` block the same construction holds in
  predict_b_drawer(), the draw-law owner's function; on a plain
  `y ~ x + (1 | g)` (12 levels by 5 rows, set.seed(6403)) it does not
  show: predict sd at rows 1 and 2 ML 0.306 0.309, REML 0.310 0.312,
  profile 0.306 0.309 (dev/reviews/gp-rv-remlre.R).
  CLOSED in the round of 2026-12-05 (lane gpdraw): misdiagnosed; beta's rows are among the conditioning ones under REML, so b is drawn given beta; a mutant drawing b with beta fails the existing pin (stat 25.3 against 4).
- **LOW. `refit()` does not run the gp() profile start, and can stay
  short of a cold fit.** The start runs on the user's own cold call
  only, so `refit(fit, newresp = )` keeps the warm start. On the gsigma
  rows (n 40 and 80, seeds 1 to 10, 100 rows, a fresh response y2 = f(x)
  + 0.02 N(0, 1)) the refit is below a cold `frm()` on y2 by more than
  1e-3 on 2 of 100, both silent: `step 40 1` 25.140293 against 31.769915
  (6.63), `step 80 7` 50.165074 against 51.461374 (1.30); and a cold fit
  below the warm refit once (`step 40 2` 9.980858 against 12.169095,
  2.19). A simulation that refits is not held to the cold fit's search
  (review of lane gp, findings 4 and 5; dev/reviews/gp-rv-refit.R).
  CLOSED in the round of 2026-12-05 (lane gpjoint): refit() reads the gp() field again at its optimum (gp_relin); refits short of the cold fit 2 of 100 -> 0 of 100.
- **LOW. On the late path the gp() conditions are said before the late
  sawtooth scan.** By reading only, not built: on a model with a
  nonlinear body whose returned fit is an unannounced refit, R/fit.R:1178
  runs `elf_scan_late(gp_end_warn(...))`, so the gp() conditions are said
  before the late scan, and elf_scan_late() does not add its class to
  `conv_classes`. A quantile_elf() model with a nonlinear body, a group sd
  and a gp() field at its white limit could get the boundary message
  beside the sawtooth warning. Fix: swap the two calls and have
  elf_scan_late() append `"frmtmb_laplace_sawtooth"` to
  `fit$cache$conv_classes` (gp_stop_doubted() then withholds the
  message). No quantile_elf() gp() fit was measured (short check 3 of
  lane gp, 2026-12-01, dev/reviews/2026-12-01-gp-short3.md).
  CLOSED (2026-12-30): the late scan runs first and records its class.
  Tested with a mocked scan only.

### From the consolidation

Record: `dev/round-20261130.md`.

- **MEDIUM. Cut the cost of the gp() profile start on classes that are
  not gaussian**: on Gamma rows with `shape ~ z` the start multiplies the
  time of a fit by 3.1 at n 40 and 4.0 at n 80 (3.059 and 4.029), against
  the same fits with the start mocked off, where the gaussian
  `sigma ~ z` class it targets costs 2.1 to 2.6 (2.061, 2.082 and 2.560 at
  n 40, 80 and 160). Logs: `dev/gp-findings.md` (the 0.85.0 cost and scope
  runs, `dev/gp-out/r85-gscost-all.txt` and `r85-scope-*.txt` in lane gp's
  tree). The user accepted up to 3.57 on 0.84.0, shipped 0.86.0 at 4.0,
  and asked for this item on 2026-12-02.
  PARTLY DONE (2026-12-30): each inner solve of the ladder starts at the
  modes of the evaluation before. Time over the same fit with the profile
  start off, starts = 0, from 2.35 to 1.75 (Gamma) and 4.10 to 2.41 (Beta, n
  = 80), with the same maximum on 409 rows. The start check is now most of a
  fit's time.
- **LOW. Eleven `Matrix::Cholesky()` calls catch only the error**:
  CHOLMOD warns ("not positive definite") before it fails, and a
  `tryCatch(error = )` lets that warning reach the user before the
  caller's fallback (release review of 0.86.0, L4;
  `dev/reviews/rel086-rv/probe.R` part B). `re_cov_ctx()` and
  `re_centered_exact()` catch it now. Not audited: `R/autocor-latent.R`
  1015, `R/autoscale.R` 2595, `R/gp-start.R` 1747 and 2311,
  `R/interop.R` 938 and 1127, `R/joint-sparse.R` 111,
  `R/predict-brms.R` 3034 and 3138, `R/predict.R` 307,
  `R/se-reparam.R` 540. For each, say whether a matrix that is not
  positive definite can reach it, and catch the warning where it can.
- **LOW. Roxygen writes frmtmb.sample's `frmtmb-draws-deprecated.Rd` by
  what its session loaded first**: run on the extensions alone (the
  install, `dev/rel086-install.sh`) it takes
  `gratia::posterior_samples()`'s signature (`posterior_samples(model,
  ...)`) and moves the `...` item, where the tracked file has the
  package's own (`posterior_samples(x, pars = NA, ...)`); run after core's
  roxygen in one session (the docs check) it writes the tracked text. Lane
  smallsilent and the 0.85.0 and 0.86.0 consolidations put the file back
  by hand (`dev/rel086-log.md`, Install). Fix: give the block an `@usage`,
  so that the output does not depend on the session.
- **LOW. `prefit_cov_gp_white()` runs on every centered fit before it
  looks for a gp() block** (short check of the 0.86.0 release review,
  `dev/reviews/2026-12-02-rel086-short.md`): its call at
  `R/se-check.R:434` is outside the `tryCatch` that guards
  `prefit_cov()`, and it calls `se_edge_probed()` and `outer_par_map()`
  before it tests for an exact gp() block. Both already run unguarded on
  every fit that reaches the tiers, so the risk is small. Fix: test for a
  gp() block first, so that a fit without one never reaches them.
  CLOSED (2026-12-30): it returns first when there is no exact gp() block.

### After the release

- **HIGH. CI pins brms 2.23.0; match brms 2.24.0 and remove the pin**:
  brms 2.24.0 (CRAN, 2026-12-01) turned 0.86.0's CI red in two
  extensions. `test-draws-spellings.R:306` (frmtmb.sample):
  `posterior_predict()` has a new argument `output` at position 12.
  `test-cox-bhaz.R:340` (frmtmb.survival): Cox models place the
  baseline-hazard knots at event times only, so the basis is off by up
  to 1.06. Every workflow that installs brms installs `brms@2.23.0`
  (search `.github/workflows/` for "brms pinned 2026-12-02"; user
  decision of 2026-12-02). The pin hides every other 2.24.0 change from
  CI: the ordinal log scale, truncation and censoring, com_poisson,
  `gr(cov = )` with negative Cholesky entries, `refcat = NA` for
  mixtures, the ordbeta family and gp(by = ) predictions (brms NEWS
  2.24.0). Fix: the next round matches brms 2.24.0, then removes the
  pin.
  CLOSED in the round of 2026-12-03 (consolidation): frmtmb matches
  brms 2.24.0 (frmtmb 0.87.0), Suggests asks for `brms (>= 2.24.0)`, and
  the 12 workflows are again as at 0.86.0 (fa9d0a46), with no pin.

## Filed at the 0.85.0 release (2026-11-30)

### From lane cumse

Record: `dev/cumse-findings.md`.

- **HIGH. summary() of a REML fit on a whitened design gave the
  coefficients the standard errors of the whitened coordinates where the
  joint precision did not factor.** sdr_unwhiten() replaces
  `diag.cov.random`'s `beta` entries only where its `chol()` succeeds; on
  the `(1 + x1 | g)` fit of `dev/reviews/sparsese-short-vcovneg.R`
  (seed 2, correlation lost at its boundary) it failed, and summary()
  read x1's standard error as 0.029 (z value 4752) where vcov() and GLS
  at the estimates give 372 (`dev/cumse-corfixed.R`). Silent wrong value,
  pre-existing.
  CLOSED in the round of 2026-11-22 (lane cumse): summary() reads the joint covariance vcov() reads there (par_se_beta_joint()).
- **LOW. A group sd lost as "nonfinite" at its zero boundary keeps
  predict() at the estimates.** The cumulative REML fit of item 4915
  runs its log sd to -354.9, where the Hessian row is NaN, so the loss
  reads "nonfinite" and not "boundary". predict() draws only where every
  loss is a boundary, so it draws at the estimates with its warning,
  where the repaired covariance holds the sd at 0 as for a boundary
  (`dev/cumse-readers.R`). Loud, not wrong. Deciding it is the
  standard-error check's classification, not a reader's.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: a group log sd whose row overflows at zero is "boundary" (se_boundary_names()); predict() draws with it held at zero; test-se-axis.R.
- **LOW. A REML or profile fit whose repair fails keeps the old
  readers.** joint_cov_whole() takes the repaired covariance only where
  get_joint_cov() repaired it; where joint_cov_repair() returns NULL
  (its inner block does not invert in natural coordinates, or the
  positions do not line up), vcov() and the draws read the inverse of
  the joint precision as before, while the warning now promises the
  coefficients' standard errors. Not constructed.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed with 5712: where the repair cannot reach the inner block, the inner rows are NaN with reason "repair" and every reader warns; test-se-axis.R.
- **HIGH. A REML fit that keeps a weak outer direction reads the
  Hessian's noise as its curvature: coefficient SEs up to 0.96 relative
  off, fitted() 0.14, in silence.** The cumulative REML fit of
  `yc ~ x1 + ... + x7 + (1 | g)` of the review of lane cumse (F1),
  seed 1, covariate moved by `k * 2e-15` of itself: draws k = 2 and 7
  lose nothing, and summary() gives the coefficients standard errors
  0.8497 and 0.9563 relative off the RTMB reference's marginal ones and
  fitted() 0.1354 and 0.1393, on 0.84.0 and the lane alike
  (`dev/cumse-f1draws.R <base|lane> 1`). The first threshold's curvature
  is 1.31e-9 in the reference and in the package's own objective by
  second differences at steps of 64 to 4096 (`dev/cumse-f2curv.R`); the
  fit-time Hessian reads it as noise (-3.75e-7 at seed 1, -1.7e-8 at
  seed 8, `dev/cumse-f2hess.R`), and where the noise lands positive the
  check keeps it. Fix in se_tier3(): re-measure, by the objective, a
  kept direction whose eigenvalue is within the Hessian's noise of 0.
  CLOSED in the round of 2026-11-22 (lane cumse): se_axis_remeasure() measures the row by the objective; 20 of 20 draws lose nothing, coefficients within 2.9e-3 of the reference.
- **MEDIUM. The standard-error check loses a direction whose curvature
  the objective measures.** On the same design seeds 1 to 8 lose the
  first threshold ("flat" or "concave"), where the objective's second
  differences along it are quadratic and positive (1.3069e-9, 1.6756e-9,
  1.6944e-9 at seeds 1 to 3, against the reference's eigenvalues
  1.310e-9, 1.675e-9, 1.68e-9). The readers now put that curvature back
  for estimable predictions (joint_cov_marginal()), but the threshold
  and the coefficients stay NaN, where the reference's marginal SEs are
  finite (x1 134940 at seed 1, 0.97 of the ML fit's). Confirming such a
  direction in se_tier3() before it is lost would give them.
  CLOSED in the round of 2026-11-22 (lane cumse): se_axis_remeasure() measures the unresolved row by the objective; seeds 1 to 8 lose nothing, coefficients 0.999 to 1.000 of the reference.
- **LOW. joint_cov_inverse() keeps the dense joint covariance on the fit
  (review of lane cumse, F4).** The memo is sound
  (`dev/reviews/cumse-review-memo.R`: update(), a swapped sdreport,
  readRDS() and a changed limit all read the right matrix), but it
  stores `V`: a saved gaussian REML fit with 607 joint parameters is
  1134 KB after vcov() against 656 KB on 0.84.0, and at 3510 joint
  parameters that is about 98 MB in memory and in every saveRDS(). Keep
  `root` and form blocks on demand, or say so in `?vcov.frmtmb_fit`.
  CLOSED in the round of 2026-12-05 (lane slopes2): the memo is gone where a whole factor exists; 186 MB to 50 MB after vcov() at 3508; the factor itself filed below.
- **LOW. A REML fit stopped short with every outer parameter lost gives
  fitted() NaN in every entry with no warning from fitted() (review of
  lane cumse, F5).** `dev/reviews/cumse-review-routes.R <arm> c5 1:6`,
  seeds 1 and 4: code 9, lost [theta_1, tau_raw_1, tau_raw_2 "nocurv"],
  no `cov_fixed_prop`, so no repair and no `jc`: 900 of 900 NaN on 0.84.0
  and the lane alike, and only the fit's convergence warning. Pre-existing.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: fitted() warns when the covariance it would propagate is not finite (fd_se_nonfinite_warn()); test-se-axis.R.
- **LOW. A prediction through one of two aliased group terms keeps a
  finite SE (short check of lane cumse, S2).**
  `dev/reviews/cumse-short-alias.R`: `y ~ x + (1 | g) + (1 | g2)` with g2
  a relabeled copy of g, so only sd_g^2 + sd_g2^2 is identified. At seed
  2 both log sds are lost "flat", and fitted(re_formula = ~ (1 | g))
  gives a finite SE of 0.31, on 0.84.0 and the lane alike, for a split
  the data do not identify: the group effects are held at their modes,
  as on an ML fit, so no row that reads them is asked. At seeds 1 and 3
  nothing is lost and the same SE reads 112.9 and 1044.8. Pre-existing.
  CLOSED in the round of 2026-12-05 (lane silent3): the alias is read from the design (re_alias_null()), so the (1 | g) row reads NaN with the warning on every seed; 0 of 168 perturbed draws silent.
- **MEDIUM. se_axis_remeasure() cannot ask a fit with one outer
  parameter, or one whose noise matrix is NULL (re-review of lane
  cumse, R1).** Loud: NaN with a warning, where 0.84.0 gave held SEs
  5e-5 to 0.30 of the marginal in silence. A cumulative REML of x..x^7,
  no intercept, x in [1, 2], two categories, no group term
  (`dev/reviews/cumse-rr-small.R <arm> 2 0 <seeds> <ks>`,
  `cumse-rr-small-*-K2g0.txt`): the threshold is the only outer
  parameter, so `E` is 1 x 1 and 0, `ne > 0` fails, and tau_raw_1 is
  lost "flat" on 32 of 32 draws (seeds 1 to 5) with the coefficients
  NaN, where the reference's curvature is 1.32e-9 to 1.65e-9. The same
  where sdr_rescue_hessian() passes `E = NULL` (it passes `E` only for
  the cached Hessian). Gate change: a noise estimate that needs no
  off-diagonal entry, such as the difference between the Hessian's
  diagonal at two steps.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: a row tier 3 would empty on its floor, or with a diagonal not positive, is asked without a noise estimate; test-se-axis.R.
- **MEDIUM. se_axis_rel measures a row's noise against the largest
  diagonal, not against the row (re-review of lane cumse, R2).** Loud:
  NaN with a warning, where 0.84.0 held SEs 0.087 to 0.22 of the
  marginal. The same design with two categories and `(1 | g)`
  (`cumse-rr-small.R <arm> 2 1`, `dev/reviews/cumse-rr-why.R`,
  `cumse-rr-why-K2g1-s2k1.txt`): at seed 2 the largest diagonal is
  theta's, 2.77e-2, so a threshold row with noise 5.1e-8 is 1.8e-6 of
  it and not asked, though its diagonal is 3 times its noise. Over 20
  ulp draws 12 lose the threshold and 8 are measured within 0.05
  percent of the marginal, so rounding decides (k = 8 is a diagonal 161
  times its noise, outside se_axis_mult, so not every loss is this
  gate's). Gate change: judge the row's precision against its own scale
  or against the other rows' noise.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: the gate is the Hessian's best resolution (se_axis_res, 1e4), not the largest diagonal; 0 of 20 draws lose the threshold; test-se-axis.R.
- **MEDIUM. se_axis_remeasure()'s whole-vector agreement rejects a good
  diagonal on a cross term (re-review of lane cumse, R3).** Loud: NaN
  with a warning, where 0.84.0 held SEs 0.15 to 0.45 of the marginal.
  Three categories, no group term, seed 3 (`cumse-rr-small.R <arm> 3
  0`): the diagonal measures within 3.1e-5 of the objective and 9.8e-5
  of the half step, but the largest entry of the row is a cross term
  that reads -1.787e-8 and -1.808e-8, so max(abs(w - w2)) / max(abs(w))
  is 0.0116, above se_axis_agree (0.01), and the row is left: tau_raw_1
  lost on 4 of 4 draws. Gate change: judge each cross term on its own
  scale (sqrt(H_ii H_jj)), or keep the measured diagonal with the old
  cross term where only a cross term disagrees.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: each cross term is judged on sqrt(w_ii |H_jj|); 0 of 20 draws lose the threshold; test-se-axis.R.
- **LOW. se_axis_remeasure()'s checks prove that two secants agree, not
  that either is the curvature at the estimate (re-review of lane
  cumse, R4).** On a mock objective `C x^2 / 2 - A (1 - cos(kappa x))`
  whose probe steps 4096 and 2048 land on whole periods, every check
  passes and the rule returns 3e-9 where the curvature at the estimate
  is 1.5e-9 (`dev/reviews/cumse-rr-secant.R`); a `C x^2 / 2 + D x^4`
  term is rejected at every D tried. Not built on a real model.
  Documented in the function's comment.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: a quarter step (gradient and objective) is checked too, and the bound under Taylor's model and its blind spot are documented; the period-2048 mock is refused; test-se-axis.R.
- **LOW, possibly silent, not constructed. par_est_se()'s muffle of
  "NaNs produced" keys on `cov_fixed_prop`, not on the NaN being
  replaced (re-review of lane cumse, R5).** par_se_beta_joint()
  replaces the coefficients' SEs only where joint_cov_held() holds;
  where joint_cov_repair() returns NULL (a natural `Qrr` that does not
  invert, a size mismatch) a NaN coefficient SE would show in summary()
  with nothing lost and no warning (`dev/reviews/cumse-rr-muffle.R`:
  on the F1 design sdreport()'s own SEs have 6 of 7 `beta` NaN, all
  replaced). Fix: warn once after par_se_beta_joint() if a shown SE is
  still NaN with nothing lost.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: summary() warns where a NaN it shows has nothing lost, and warn_nonfinite_cov() is not used up under frmtmb's own suppressWarnings(); test-se-axis.R.
- **LOW. diagnose() prints "Hessian positive definite: FALSE" beside
  finite SEs on a fit whose row the check measured again (re-review of
  lane cumse, R6).** It reads sdreport()'s `pdHess` of the Hessian before
  the measurement (`cumse-rr-muffle.txt`). Report the measured Hessian,
  or say the row was measured.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed: diagnose()$pdHess is of the measured Hessian and `remeasured` names the rows; test-se-axis.R.

### From lane slopecenter

Record: `dev/slopecenter-findings.md`.

- **MEDIUM. Fits at the maximum on a slope far from zero still warn
  where the correlation is far out in the column's units** (replaces
  the counts of item 5045). After centering and the Hessian in the
  centered coordinates, and with the fit reported at the pre-fit's
  mapped optimum (route (b) of the review's F3, the user's decision of
  2026-11-24; `autoscale_route_b()`), 11 of 1200 grid fits the ratio
  rule engages (`dev/slopecenter-calib.R`, `-calib2.R`; 15 with the
  centered Hessian alone) and 13 of 220 out-of-sample fits
  (`dev/slopecenter-oos.R`; 19 alone) at the maximum still warn:
  "false convergence (8)" with a "Large maximum absolute gradient" or
  lost standard errors. Per design: `trt * year` 2 of 10 (5 alone; the
  review's own seeds 501 to 508 gave 4 of 8 before route (b),
  `dev/reviews/slopecenter-review-oos.R`), `grby3` 2 of 10, `gr(by =)`
  2 of 10, nested 2 of 10. Route (b) applies only where the pre-fit
  reached an interior maximum (autoscale_fit_sound()) and the model has
  no prior or bound (under ML, REML or `profile`). Priors keep the
  present route's stops: on `y ~ x + (1 + x | g)` with x = 2000 + s z,
  a tight `student_t(3, 0, sig)` on the slope's sd at s <= 3 and a `b`
  prior at s <= 0.3 stop "false convergence (8)" 7e-4 to 1.5 below the
  twin in log-likelihood, every one warned
  (`dev/reviews/slopecenter-rr3-acc.R` part B; third re-review of lane
  slopecenter, G4), because route (b) cannot run under a prior: the
  prior acts on the pre-fit's coordinates. The fits left are those whose pre-fit
  autoscale_fit_sound() does not call an interior maximum (code 7 or
  a singular curvature: the pre-fit stopped at code 7 or 1 on 9 of the
  11 engaged ones and at code 0 with a curvature it does not call sound on 2,
  `dev/slopecenter-rbdbg.R`, logs `rb-left2.log` and the trace of
  fac_year 1, grby_year 3 and nested_year 1), and the 2 fits
  of designs the default does not engage. So route (b) does not reach
  the noisy fits it was built for: in the re-review's own sample
  (`dev/reviews/slopecenter-rr-oos.R`, 56 fits at the maximum) the
  fits that warn went from 6 to 4, and none of the 4 (`us3` 501,
  nested 503, `trt * year` 503 and 505) took route (b); their pre-fits
  are the ones autoscale_fit_sound() refuses, with objective noise of
  5e-5 to 1.1e-4 against 4.9e-10 to 5.0e-8 on the 51 that took it. The
  cause measured on the present route: the `us()` density in the
  user's parameterization forms Sigma and factorizes it, which loses
  digits near a singular Sigma; along each centered theta coordinate
  the objective minus its quadratic fit is 5e-5 to 1.1e-4 on the
  user's tape against 3e-10 on the centered twin's
  (`dev/reviews/slopecenter-review-noise.R`, fac 505 and us3 501), and
  route (b) measured 1e-8 to 1.2e-3 at its own points. Not built: the
  boundary case of route (b) (the pre-fit's curvature with a variance
  held, as tier 3 holds one), and a density through the triangular
  factor (`dev/slopecenter-dbg7.R`: 11 of 24 warnings removed on 12
  fits, 5 fits 9.7e-5 to 1.3e-3 lower, one "NaNs produced").
  LOWERED to LOW (2026-12-29): on 15 of the out-of-sample designs, seeds 1 to
  4, one fit warns (fac_year 1), and its standardized twin warns too.
- **LOW (pre-existing). A random slope proportional to its intercept on
  a year column warns instead of the boundary message.** x = 2000 + 3 z,
  y = 0.5 + b0 + 0.5 b0 z + ..., `dev/slopecenter-bnd.R` seeds 1 and 3
  to 5: the centered twin gives the boundary message; the default warns
  "false convergence (8)" and "Large maximum absolute gradient", on
  0.84.0 and after this lane alike (after, its log-likelihood is above
  the twin's on all four).
  CLOSED (2026-12-31): no longer reproduces on 0.91.0. Of seeds 1 to 20 of
  the corpus case d-slope-bnd-prop, the 13 whose twin gives the boundary
  message all give it with no warning. Seed 8 warns for another reason,
  filed next.
- **LOW (pre-existing). A random slope on a year column can warn "false
  convergence (8)" at the maximum when its correlation is large but not
  at a limit.** d-slope-bnd-prop's design, seed 8, 1 of 20 seeds: the
  default warns with a gain of 1.06e-4, and its log-likelihood is 1.3e-7
  above the standardized twin's, which is silent. The gradient is
  rounding: in the year's units the two log sds read 7.581 and -7.580
  with curvatures near 3e6, and moving the stop by 1e-15 of itself moves
  them between -25 and 25. The correlation parameter (-10494) is not at
  its edge, so pulling it back is not the remedy: at -10000 the
  log-likelihood is 6 lower. A remedy would read the gradient in the
  centered coordinates.
- **LOW (pre-existing). A slope column just under the ratio threshold
  stops short with no warning.** The review's `outlier_dose` (5 + 0.1 z
  with 3 rows at 50, ratio 1.57) and `year_zero30` (a year with 30
  percent of rows 0, ratio 1.82): 2 of 10 short by 0.055 and 0.031, both
  silent, and 1 of 10 by 0.374, warned, under the default, which does
  not engage; `autoscale = TRUE` reaches the maximum on 2 of the 3
  (`dev/slopecenter-oos.R`).
  Under `autoscale = FALSE` such fits now warn more often, not less:
  over the grids and the out-of-sample designs, 159 short F fits that
  were silent on 0.84.0 now warn and none lost its warning
  (`dev/slopecenter-fsil.R`). Still silent: 38 of 152 out of sample
  and 180 of 389 on the grids; review of lane slopecenter F4 (nested
  seed 506, 0.389 short) now warns "stopped short".
  CLOSED in the round of 2026-12-05 (lane slopes2): for the default, which fits such a slope from up to three starts and keeps the best; short of the best of four fits 70 to 21 of 240 and 57 to 2 of 120. `autoscale = FALSE` filed below.
- **LOW. The joint covariance of a far-out slope is read in the
  model's units above the dense factor's limit and on a repaired
  covariance.** The joint precision is taken on the centered tape and
  mapped exactly (re-review of lane slopecenter, R1), but
  `joint_cov_whole()` above `joint_root_limit()` and
  `joint_cov_repair()` (with `cov_fixed_prop`) invert it, or its inner
  block, in the model's units. With `joint_root_max = 10`, fitted()
  SEs on `x = 2000 + s z` were 2.4e-3 off at s = 0.03 and 5.8e-2 at
  0.01 (`dev/slopecenter-r1meas.R`); a probe of that inverse on the
  fit's own rows (`joint_reader_check()`) makes those readers warn
  (`frmtmb_joint_lossy`) above 1e-5 of a variance. The exact route is
  `V = K Qc^-1 K'` from `sdr$joint_center`, as
  `interop_joint_centered()` forms it. Under importance sampling or a
  prior on an integrated coefficient there is no centered tape and the
  readers warn unmeasured (REML, `profile` and bounds have the tape since
  fix round 4).
  CLOSED in the round of 2026-12-05 (lane slopes2): read by sparse solves of `Qc`, `V = K Qc^-1 K'`; fitted() SEs above the limit 3.7e-2 to 3.3e-10, quiet.
- **LOW. Under `autoscale = FALSE` a year slope's fitted() SEs can be
  off with no warning at the user's optimum.** `y ~ x + (1 + x | g)`,
  x = 2000 + z, seed 11 (`dev/slopecenter-r1meas.R`, arm FALSE): 1.6e-2
  from the twin's, fit 1.1e-8 above it, the same with and without the
  centered joint precision; the outer Hessian at a point in the noise
  of the user's objective. Route (b) does not run there.
  CLOSED (lane slopecenter, fix round 3): the outer Hessian is the
  centered tape's at the fit's estimates mapped; within 1e-3 of the
  twin's in `test-slope-center.R`, 1.6e-2 with the user tape's.

### From lane parity3

- **MEDIUM. `skew_normal()` with a latent `ar(t, g)` residual and no
  `se()`, or with `cov = TRUE`, is not checked against its exact
  marginal.** The round refused the `se()` with `cov = FALSE` case,
  whose Laplace fit was 5.40 nats above the exact marginal at its own
  optimum, with the slope 2.6 SE from the exact maximum
  (dev/parity3-findings.md, item 7075). The two neighbors still fit and
  still warn (Laplace bias, shifts 273 and 29 on test-autocor-se-mi.R's
  data). The grid recursion of dev/parity3-skew-grid.R measures them
  exactly; for cov = TRUE the latent is not a chain and needs another
  quadrature.
  MEASURED (2026-12-30) against the exact marginal, 86 fits, 60 or 150
  groups of 3: 73 warn; the log-likelihood reads 6.6 (median) to 34 too high
  there, alpha passes 10 in 43, and sderr or ar is materially off in 40. Of
  the 13 silent fits 3 lose 0.4 to 1.2. The help page says so. Whether to
  refuse `cov = FALSE` (36 of 39 warned) is the user's decision.
  PARTLY DONE (2026-12-30): cov = FALSE is refused. ar(), ma() and cosy()
  with cov = TRUE share the cause: the log-likelihood is 4 to 6 (median)
  above the exact maximum. Most of those fits warn. Decision: refuse them
  too, or keep the warning.
  CLOSED (2026-12-31, user decision): every latent residual on skew_normal()
  is refused by frm(), class frmtmb_latres_skew. frm_sample() fits them.
- **LOW. The Laplace-bias warning of a latent residual reports a shift
  that the residual's parameters do not make.** On the 7075 case it
  said "moves log(sderr) or ar[1] by 354"; at the exact maximum the two
  moved by -0.068 and +0.039, and the bias was in the coefficients and
  sigma. The 354 is `V grad(C)` read through the variance of a flat
  alpha (224.7). The verdict "biased" was right; the number and the
  named parameters were not (`latres_shift_tk()`).
  CLOSED (2026-12-30): reworded.
- **LOW. `ranef()` and `coef()` of a fit now form the joint covariance
  on every call** (for `Est.Error`), where `ranef()` read nothing but
  the modes unless `condVar = TRUE`. The cost on a group of many
  thousand levels is not measured; the rows go through `jc_rowvar()` in
  chunks of 256, but `get_joint_cov()` is dense outside the latent and
  whitened-REML routes.
  CLOSED in the round of 2026-11-22 (lane parity3, fix round 1): sdreport()'s variances of the modes plus one sparse solve per coefficient; 10000 levels 0.63 s and 240 MB, 50000 levels 3.9 s and 312 MB; nothing left in the fit's cache (dev/parity3-findings.md).
- **MEDIUM. test-curve-gratia.R fails against gratia 0.12.1**, which the
  library restore of 2026-11-29 installed (the 2026-09-28 manifest has
  0.11.2): "the max-deviation simulation is gratia's, on gratia's own
  inputs" gives `abs(mine$crit - theirs)` 0.23 against `3 * mine$mcse`
  0.01, on rellib-r23 and on the lane build alike
  (dev/parity3-findings.md, fix round 3). Either gratia changed its
  simulation or the test reads an internal that moved; not diagnosed.
  CLOSED in the round of 2026-11-22 (lane gratia): gratia 0.12.1 changed `confint(type = "simultaneous")` by design (the whole predictor at the column means, divided by its own SE); test-curve-gratia.R compares against that construction, frm_curve() unchanged, Suggests gratia (>= 0.12.1) (dev/gratia-findings.md).

### From lane smoothsd

- **HIGH. `se_sd_scale()` gives a block in a distributional parameter's
  predictor the response's residual sd as its scale.** It finds the
  block's response and returns the median of that response's `sigma`,
  whatever predictor the block is in. A smooth or a group term in
  `sigma`'s own predictor is on the log link, where y's units do not
  reach it: on `bf(y ~ s(x1), sigma ~ s(x2))` (dev/smoothsd-f11.R) it
  reads 4.2 to 5.3, and 100 times that at y * 100. `sd_up_start()`,
  `se_sd_gain_up()` and the first build of `smooth_sd_refit()` place
  their near-zero line and their grid on it, so the line moves with y's
  units: at y * 100 (line 1.5) the refit skipped the stops of item 5923
  and seeds 5, 8 and 14 stayed 0.53, 0.14 and 0.59 short, in silence;
  at y * 10 seed 8 (dev/reviews/2026-11-24-smoothsd.md, finding 1).
  CLOSED in the round of 2026-11-22 (lane smoothsd, fix round 1): the
  scale is the residual sd only for a term in a location predictor on
  the identity link, else 1; the refit asks every smooth sd
  (dev/smoothsd-findings.md, "Fix round 1").
- **LOW. A kept run of `sd_up_escape()` skips the end checks the first
  optimum got.** Its kept path in `fit_assembled()` assigns `fit$opt`
  without `check_map_unbounded()` and `nonfinite_not_converged()`, which
  `quad_sd_up_escape()`'s kept path and `smooth_sd_refit()`'s run
  again. `optimize_obj()` can return `open_local` or an `open_end_stop`
  from `open_end_rescue()`, and a kept run with either would lose its
  warning. Not constructed: it needs a prior with an infinite-density
  bound beside a variance component whose sd stops near zero
  (dev/reviews/2026-11-24-smoothsd.md, finding 4).
  CLOSED in the round of 2026-12-05 (lane silent3): the kept run now gets check_map_unbounded() (forced open_local warns); nonfinite_not_converged() is a no-op there, its objective being finite.
- **MEDIUM. test-curve-gratia.R fails against gratia 0.12.1.** "the
  max-deviation simulation is gratia's, on gratia's own inputs": `abs(
  mine$crit - theirs)` 0.23 against `3 * mine$mcse` 0.01, on rellib-r23
  and on lane smoothsd's build alike, one file per process
  (dev/smoothsd-findings.md, "Fix round 2"). It passed 13 of 13 before
  the user library was restored on 2026-11-29 with CRAN binaries, which
  brought gratia 0.12.1 (packaged 2026-11-23); its NEWS changes the
  simultaneous bands (a "tube" method, bands for positive-semidefinite
  covariances). Whether gratia's critical value moved by design or the
  test's construction no longer matches gratia's was not measured.
  CLOSED in the round of 2026-11-22 (lane gratia): gratia 0.12.1 changed `confint(type = "simultaneous")` by design (the whole predictor at the column means, divided by its own SE); test-curve-gratia.R compares against that construction, frm_curve() unchanged, Suggests gratia (>= 0.12.1) (dev/gratia-findings.md).

### From lane aldglobal

- **MEDIUM. asym_laplace() with `quantile ~ z` has several local maxima
  and no global search.** The rest of the HIGH item of the 0.84.0
  release. On `dev/aldglobal-multistart.R lane E 1:40` 17 of 40 fits
  are below a 27-start multi-start maximum, by up to 1.885 (seed 18),
  every one warned `frmtmb_ald_local` with code 1. A bound inside a
  bounded box of the quantile's coefficients exists (S concave in the
  vector of quantiles, linear sandwiches of each `plogis()`, the log
  term below its tangent plane), but the domain is unbounded and the
  profile tends to finite limits along whole families of directions
  (d0 to -Inf with d1 held, and the step limits of large d1); no
  bound uniform over them was found (`dev/aldglobal-findings.md`,
  "quantile ~ z: why no search").
  CLOSED in the round of 2026-12-05 (lane aldglobal2): ald_qmodel_search() bounds the far plane by cones; E 0 of 40 short, 120 of 120 designs proved global.
- **MEDIUM. The scale-model search of asym_laplace() is slow at large n
  and in the bootstrap.** `dev/aldglobal-cost.R` (fix round 1): 6.0 to
  6.9 s at 5000 rows with an estimated quantile (2,208 to 2,543 linear
  programs), 0.14 to 0.19 s before the search; at 20000 rows it reaches
  its work cap after 38 s and stays local
  (`dev/reviews/aldglobal-review-cap.R`). The search runs in every
  refit, so `frm_bootstrap()` of a 1000-row fit took 21.7 s for 20
  replicates against 1 s before (`dev/reviews/aldglobal-review-elf.R`
  part 3). Quantiles proved more than 1 log-likelihood below the best
  already stop early; an exact close of the optimal basis's cell, or a
  replicate proof warm from the original fit's bracket, would cut more.
  CLOSED (2026-12-30) with the quantile model's search: 3.2 to 7.9 times
  faster.
- **LOW. asym_laplace() with a bound on sigma and an estimated quantile
  or a scale model stays local.** The searches profile sigma freely
  (`exp(c) = S / W`); a box on it changes the profile to the clamped
  sigma, whose bound in the quantile has no closed form here
  (`dev/aldglobal-bound.R`: code 1, `frmtmb_ald_local`, at the
  constrained local maximum).
  PARTLY DONE (2026-12-30): a box on a constant sigma beside an estimated
  constant quantile is searched (159 of 160 proved). Bounds with a scale or
  quantile model are open.
- **LOW. The quantile_elf() sawtooth check misses some stops.**
  `dev/aldglobal-elfcount2.R lane` (fix round 1): 3 of 50 at smoothing
  0.1, 1 of 50 at 0.25 and 1 of 50 at 0.5 still stop at code 0 with no
  warning below a higher point of a re-optimized profile (offsets -3 to
  8 and -1.25 to 1.25). The check reads the held line from -1 to 1 and
  re-optimizes at -1, -0.5, 0.5 and 1 only where that line has a
  valley, which kept its cost to 0.15 to 2.1 times the fit (it was 10
  to 40 times). Even its highest point is not the integrated
  likelihood's (0.74 log sd apart at smoothing 0.1,
  `dev/aldglobal-elfre.R`); the fix is quadrature, not a search.
  CLOSED in the round of 2026-12-05 (lane aldglobal2): frm() integrates quantile_elf() group-level terms by quadrature where the rule applies (user decision 2026-12-05); 150 stops: short 14 (3 silent) before, 0 after.
- **LOW. The scale search's highest point can be one no fit in
  doubles reaches.** `dev/reviews/aldglobal-short-heavy3.R`: on heavyE
  seed 3 of `dev/reviews/aldglobal-review-scale.R` (z ~ t with 1.5 df)
  the search's point, 0.291 above the fit, puts sigma near 3e-17 on its
  two basis rows, below the rounding of their residuals, so it is real
  in exact arithmetic only; the fit stays at its proved local maximum,
  code 1, and the warning says so. (tinyE seed 3, filed with it in fix
  round 1, has no maximum: its profile rises toward quantile 1, and the
  fit now says that.)
  CLOSED in the round of 2026-12-05 (lane aldglobal2): decision, user 2026-12-05: the warning is accurate; a spike at sigma 3e-17 is not a usable estimate.

### From lane nlpole

- **HIGH. A denominator affine in a monotone function of a coefficient
  is not read, and the fit stops 609 to 3046 short in silence** (item
  5244 reproduced). `a / (exp(b) - x)` on y = 1 / (2 - x) + N(0, 0.2),
  400 rows of U(0.05, 4), seeds 1 to 3: with no rows within 0.3 of 2
  the default stops 609.424, 648.161 and 657.841 below the profile
  maximum at b = log 2; with every row, 2494.361, 3045.650 and 2582.554
  below; code 0, no warning, no message, the same on 0.84.0
  (`dev/nlpole-5244.R expb`). The walls are at b = log(x_i); the
  restart reads only a denominator affine in the coefficient. The same
  reading would take Hill with x of both signs, `EC50^3 + x^3` (walls at
  EC50 = -x_i, 529 short, review of lane nlband, finding 10). A route:
  test that the second differences over the first differences are one
  ratio on every row (affine in one g(c)), read the walls in g, and
  invert g only at the starts' points and the walls beside a run's end
  (lane nlpole).
  CLOSED in the round of 2026-12-05 (lane nlpole2): nl_mono_walls() reads it; 40 of 40 draws of the backlog's design reach the maximum, with a message; so do a / (sinh(b) - x), seeds 1 to 5, with the far start that no longer waits for the limit check.
- **MEDIUM (needs a user decision). On loose data the maximum is a pole
  between two rows that fits the noise, and frm() does not reach it.**
  The release review's loose design (n 50, 0.2 / (x - 1.3) + N(0, 1.5),
  seeds 1 to 12): the default is 0 to 6.858 below the profile maximum
  with no warning (11 short, 3 of them with no message either); the
  maximum puts the pole between two adjacent rows (on seed
  5, rows 0.002 apart at y -1.42 and 5.61, noise sd 1.5). The
  jump starts do not run there (the jumps are noise). A start in every
  gap (49) reaches the maximum on 12 of 12, at 6261 to 8262 evaluations
  against 288 to 1475 for the default fit (`dev/nlpole-loose.R`). The
  other side of the same policy: a row past the jump threshold IS
  sought. Under `c + a / (x + b)` (gaussian) one row moved by 40 or 75
  noise sd moves the fit to the maximum whose pole fits that row (a
  near 0, standard error of a about 1e-4), 20 sd does not; with t2 noise,
  1000 rows, 6 of 20 fits move (`dev/reviews/nlpole-review-false.R
  outlier`, `nlpole-review-heavy.R`; review of lane nlpole, finding 2).
  The question is one policy for both: search every gap of a small
  design, warn when a kept gap fit's gain is carried by one or two rows,
  or only document it, as `?frmtmb_control` (`nl_starts`) now does
  (lane nlpole).
  CLOSED in the round of 2026-11-22 (lane nlpole): user decision of
  2026-11-24, no every-gap search (documented in `nl_starts`), and a kept
  gap fit whose gain one or two rows carry warns
  (`frmtmb_nl_pole_carried`).
- **MEDIUM (was: needs a user decision). The carried warning comes on a weak
  true pole that the data place loosely in a hole.** The data
  0.2 / (x - 2) + N(0, 2), 60 rows with a hole around 2 (lane nlband's
  loose-hole design, seeds 501 to 530): 12 of 21 kept gap fits warn
  `frmtmb_nl_pole_carried` (`dev/reviews/nlpole-short-carried.R
  loose`), and 4 of 7 of the lane's own loose set
  (`dev/nlpole-carried.R many`); the gains are 0.03 to 1.9, at the
  level of the noise, so leaving out one or two rows takes the lead
  away. On 6 of the 12 the named row's wall borders the pole's gap and
  the pole sits beside it (seeds 501, 508, 512, 514, 518, 530); on the
  other 6 the named rows are 2 to 5 rows' walls from the pole (504,
  506, 509, 511, 515, 517, `dev/nlpole-probe10.R`), so "puts the pole
  where it fits that row" is wrong there. Fix round 2 asked the top
  row's wall to border the pole's gap and warned on 4 of 21, but missed
  t2 seed 11 (the row two walls away) and 7 of 7 fits on two adjacent
  outliers. Asking for at most 2 walls between would leave 8 of 21 and
  keep the warning on the 6 t2 and 7 two-row fits (the other one-row
  fits not measured). The rule warns on 0 of 89 dense-pole fits, 0 of
  12 poisson true poles, and on 28 of 28 one-row and two-row fits (lane
  nlpole, fix round 3).
  CLOSED in the round of 2026-11-22 (lane nlpole, fix round 4): user
  decision of 2026-11-30, "keep, fix text". The rule stays, with no
  distance cutoff: at a gain of 0.03 to 1.9 the choice between the two
  starts is that fragile. The warning now says only what it measured
  (leaving out the rows flips the choice), and that the pole fits a row
  only for a row whose wall borders the pole's gap. The weak-pole case
  and its counts (12 of 21 on this design) are in `?frmtmb_control`
  (`nl_starts`) and NEWS.
- **MEDIUM. The linear separation certificate ignores a prior.**
  Pre-existing. `y ~ z`, bernoulli, y = 1 for z > 0, 100 rows,
  `prior(normal(0, 2), class = "b")`, `set.seed(800 + s)`: the
  penalized fit has a maximum, and seeds 1 and 3 of 1 to 3 warn
  `frmtmb_separation` and drop both standard errors (slope 5.50 and
  5.81, code 0); seed 2 keeps them (`dev/reviews/nlpole-review-sep.R`,
  "SEP linear prior", both builds). The nonlinear certificate now reads
  the penalized objective at the points it scales to; the linear one
  (`sep_certificate()`) does not (review of lane nlpole, finding 1).
  CLOSED (2026-12-29): replayed, seeds 801 to 804 are certified with no
  warning, and estimates and standard errors match a direct optimization of
  the penalized likelihood.
- **LOW. A gap run whose end has a higher point toward a wall is
  refused, though the gap may have a maximum beyond that point.**
  `nl_wall_rises()` refuses an end with a point lower in the objective
  toward a wall; that proves only that the end is not the gap's
  maximum. A run that stopped short of an interior maximum would be
  dropped. Not observed: no such end in 180 gaussian fits of the review
  (`nlpole-review-wallscan.R`) nor on 16 fits of separated, near-wall
  bounded and dense designs (`dev/nlpole-lowercount.R`). A continuation
  from that point was built and taken out again for want of a case
  (review of lane nlpole, finding 4; lane nlpole).
  CLOSED in the round of 2026-12-05 (lane nlpole2): closed by the argument (dev/nlpole2-findings.md, section 5): a refused run that beat the fit is always warned about (frmtmb_nl_pole_wall); not built on two-mode gaps.
- **LOW. In a dense gap of a large fit, an end level toward both walls
  is not a proof of a supremum.** A level-both end goes to the refit, and
  `nl_hole_se()` refuses it unless |f0| is above about 1.25e9 (d /
  span)^2 (short check of lane nlpole, finding 3), about 5e3 in a dense
  gap. Not seen failing: on four dense fits of 20000 rows (`a / (x + b)`,
  pole amplitude 1 and 0.05, seeds 1 and 2, |f0| 28363 to 43210, the
  ends 7e-5 to 5e-4 from their walls) every call of `nl_wall_rises()`
  rose toward both walls and every fit reached the profile maximum
  (`dev/nlpole-large.R`; lane nlpole).
  CLOSED in the round of 2026-12-05 (lane nlpole2): closed by the argument (dev/nlpole2-findings.md, section 5): a level-both end, kept or refused, is within 1e-10 |f0| of every probe; a refusal is said in a message.
- **LOW. The carried check costs about three quarters of a kept gap
  fit's time.** `nl_pole_carried()` refits both fits without the rows,
  on doubles (`nl_rows_refit()`, nlminb over `eval_dpars()`, run again
  from its own end), up to 4 refits: 0.06 to 0.72 s, median 0.22 s,
  0.76 of the kept fit's time (90th percentile 0.86) on 105 kept gap
  fits (`dev/nlpole-carried.R`); since the second short check it runs
  on every kept gap fit (before: median 0.14 s, 0.57 of the time). A
  refit on the tape would be cheaper. The refits also stop short where
  the fit with the pole moves toward another row's wall (a near 0): on
  4 of 12 outlier fits 12 to 84 below a refit with jittered starts,
  nlminb at its iteration limit and then false convergence, so the run
  from its own end gains less than 0.01. No warning turned on it, but
  one verb did: on loose60 seed 517 both refits stopped short, 0.137
  and 0.077 below the exact best of their pieces (both at the no-pole
  limit), so the lead read -0.0475 and the text says "flips" where the
  exact lead is +0.0007, "leaves open" (third short check of lane
  nlpole, L2, `dev/reviews/nlpole-short3-exact.R`). The warning now says
  "as far as the refits reached". A refit that reached the pieces' ends
  would fix the verb (lane nlpole).
- **LOW. Two poles in one body move one coefficient per run** (refiled
  from the 0.84.0 item on hole starts). `a / ((x + b) * (x + c))`, y =
  1 / ((x - 1)(x - 3)) + N(0, 0.2), holes at 1 and 3: 353.384, 395.587
  and 392.716 short on seeds 1 to 3 with `frmtmb_nl_pole_start`, the
  same on 0.84.0 (`dev/reviews/nlband-review-fits.R two`). A start with
  each coefficient in a different gap would reach it (lane nlpole).
  CLOSED in the round of 2026-12-05 (lane nlpole2): the escape runs again from each fit it keeps, and a third start holds the coefficients a band holds; 20 of 20 draws reach the maximum.
- **LOW. Replicates measured with a small jitter start 4 losing runs**
  (refiled from the 0.84.0 item on hole starts). 60 levels x 3, +-0.01:
  2 holes on every draw, the fit unchanged, 1.47 to 1.58 times the
  evaluations; unchanged in this round (lane nlpole).
- **LOW. A squared denominator is read as affine when every row's value
  is large.** The affine test of nl_pole_walls() compares the second
  difference at a step of 1e-3 with 1e-8 of the largest first
  difference over the rows (and, since this round, with 16 eps of each
  row's value), so `(x + b)^2` passes it where every row has x above
  about 2e4 (5e4 before this round); the walls it reads are then those
  of the linearization, and the runs from them lose. Seen only by
  construction (lane nlpole).
  CLOSED in the round of 2026-12-05 (lane nlpole2): an affine reading is checked at its walls; (x + b)^2 is no longer read at x0 2e4 to 1e7, and the base's walls are moved to the secant's root where the central slope's rounding misplaced them.
- **LOW. A fit on the ridge to the linear limit beyond the band of
  poles is not restarted past the other end, on 20 of 20 draws** (more
  evidence for the 0.84.0 item on mm 22). Binomial `Vm * xp / (K + xp)`
  with the pole beyond the data (logit p = -0.5 xp / (xp - 6), 200
  rows of U(0.1, 5), seeds 9001 to 9020): the default ends at Vm 2e7 to
  2e9 on the ridge, warned, 8.308 to 21.315 below a start beyond the
  band (`dev/nlpole-5244.R past`) (lane nlpole).
  CLOSED in the round of 2026-12-05 (lane nlpole2): the "far" start past the other end; 20 of 20 draws (seeds 9001 to 9020) reach the best start, no warning.
- **LOW. A runaway coefficient that stops at a bound gets no message.**
  Pre-existing (rellib-r23 gives the same line). `a / (x + b)` on
  bernoulli data separated at x = 2, with a flat prior and `ub = 200`
  on `a` (about 50 times a start of 4), seed 2: the fit stops at a =
  46.8, code 0, standard error 1.97e5, no warning; the penalized
  log-likelihood is -0.918939 there and at every larger `a` read. The
  points 10 to 1000 times `a` are outside the box, so the separation
  certificate rightly does not say the coefficient runs without end,
  but nothing says it runs to its bound (second short check of lane
  nlpole, finding 5; `dev/reviews/nlpole-short2-sepcert.R`).
  CLOSED in round R1 (lane sedrop): the certificate is sought only among
  directions no proper prior moves (sep_prior_free());
  d-sep-linear-prior CORRECT-QUIET on 20 of 20 (0.88.0: SE-WRONG-WARNED
  20 of 20); no-prior twin still warns 20 of 20.

### From lane quadanchor

Lane record: `dev/quadanchor-findings.md`.

- **MEDIUM. asym_laplace() with a random effect in mu cannot be fitted
  with quadrature = TRUE** (refiled from item 5128 with the cause
  measured; findings, section 5). The rule taped at the Laplace warm
  start reads the exact marginal to 2e-4 with sane widths, and is not
  finite once mu's coefficients move a few hundredths: the integrand
  has a kink at each row. 9 of 10 fits of the g4 design break down,
  now with class `frmtmb_quad_kinked` naming quantile_elf(). A fix
  needs a rule whose nodes follow the kinks, or an optimizer that
  re-anchors at every step (`dev/quadanchor-aldgrad.R`). Size L.
  Measured (2026-12-30): the adaptive Gauss-Kronrod rule fits 10 of 10 seeds
  (error up to 1.5e-3) in 41 to 61 s for 80 rows, and 9 still warn. The
  other way is an exact marginal for one scalar effect, a large item.
  CLOSED (2026-12-30): left out by decision. ?frm states the cause and names
  quantile_elf().
- **LOW. A skew normal's run-off quadrature fit is about ten times
  slower, and the gap grows with the rows** (findings, sections 4 and
  fix rounds 1 to 3): median 28.1 s against 2.4 s over the 189 sweep
  fits of the fix-round-3 build (53.9 s on fix round 2), max 71.2 s.
  SYMSMALL's groups copied to 60, 120 and 240 rows took 17.7, 53.8 and
  92.4 s against 2.0, 3.3 and 4.2 s on base, with about 40 rule tapes
  each (`dev/reviews/quadanchor-short2-scale2.R`): the rules taped by
  the escape's scores, the pullback, the hold and the fit-end probes
  each cost in proportion to the rows. A skew-normal quadrature fit with
  no escape pays about 1.8 times base for pnorm_log_tape()'s two clamps
  (1.69 s against 0.96 s). Test times, base against lane:
  test-quad-escape-record.R 5.6 s against 33.8 s, test-quad-anchor.R
  19.4 s against 43.5 s, test-quadrature-defects.R 26.1 s against
  35.0 s. Size M.
- **LOW. Fits whose rule escape does not run can report a value 0.02
  off, warned** (findings, fix round 3): over the 189 sweep fits of the
  fix-round-3 build, 10 read 1e-3 to 0.023 off the exact value (5 of 63
  on ALPHAX, against 1 of 63, 0.0064, on fix round 2), each warned
  (convergence or settle classes). On ALPHAX the new density's
  rounding moved quad_fit()'s cold-template candidate off the stall
  (gradient 2.5e-3), so the escape on the rule does not run and the fit
  settles from a candidate at alpha about 700 or 1e4. Size M.
- **LOW. Near a wall the rule reads values up to 0.04 off and settles
  where it is not stationary** (findings, section 7 and fix round 1):
  15 of 189 fix-round sweep fits read 1e-3 to 0.039 off the exact
  value, each warned. `quad_settle()`'s "two rules agree" branch calls
  a round settled with code 0 while the rule's gradient there is above
  `grad_tol`: SYMSMALL k = 12 (reference BLAS, alpha 56720) gained
  1.81e-3 with the intercept moved 0.011, rule gradient 9.1e-3; WEAK k
  = 3 (alpha 69220) gained 8.9e-4 (review of lane quadanchor, finding
  1, `dev/reviews/quadanchor-review-cond.R`). Those fits now warn
  `frmtmb_quad_runoff`; the branch is kept for the rule's calibration
  noise it was built for. The rule's own error at a near-wall anchor;
  continues item 5836. Size M.
- **LOW. A restart whose whole run is past where rules tape keeps the
  frozen rule's end** (findings, section 4): 1 of 189 sweep fits on the
  build the review read (SYMSMALL k = 8, reference BLAS), 0 of 189 on
  the fix-round build; warned `frmtmb_quad_unanchored`. Between two such
  ends the frozen rule still decides. Size M.
- **LOW. The probit link's logit_eta computes its shift twice**
  (`R/links.R`, `-cap - eta` in both halves of the clamp): its
  derivative differs from the plain difference of RTMB's logs by an ulp
  on 4396 of 10000 points (`dev/quadanchor-pnorm2.R`, variant
  "probit"), where one node gives 0 of 10000. Within the 9e-10 relative
  its record allows; filed so a bitwise claim is not built on it.
  Size S.
  CLOSED (2026-12-30): one tape node.

### From the consolidation

Record: `dev/round-20261122.md`.

- **LOW. A retry start of the smooth-sd refit clamped to the stop reads
  as a tie and sends the run up** (smoothsd short check 3,
  `dev/reviews/2026-11-30-smoothsd-short3.md`). Fix as the check says:
  skip a retry whose start equals the stop, and where `log(sc) - off` is
  not below the stop, retry below the stop instead (`p[j] - off`).
  CLOSED in the round of 2026-12-05 (lane silent3): a retry is below the stop (p - off) and a retry held at the stop is skipped; y ~ exp(B) at y * 1000 now starts down.
- **LOW. `nl_rows_beside()`'s `d > 0` also holds the common shift that
  a fall of sigma gives every row** under a family with a scale
  parameter (nlpole short check 5,
  `dev/reviews/2026-11-30-nlpole-short5.md`). If it matters, compare
  against the median row's `d`, with no new threshold.
- **LOW. `tape_at()` tapes the quadrature rule again for a parameter
  template it has taped before**: 12 of 32 tapes repeat, about a quarter
  of a run-off fit (6.4 of 26.9 s; quadanchor short check 3,
  `dev/reviews/2026-11-30-quadanchor-short3.md`). Caching the tape
  object by template, as `score()` caches its values, needs an identity
  check on the sweep first: the callers share the object's state.
  CLOSED (2026-12-30): the last tape scored is kept.
- **MEDIUM. Fits at the maximum on a slope far from zero still warn**
  (11 of 1200 grid fits, 13 of 220 out of sample, after route (b)): the
  user's open item since 2026-11-24, no objection. Lane slopecenter
  filed it above, under "From lane slopecenter", with its numbers;
  the pre-fit is unsound on 11 of the 13 out-of-sample fits, and the
  other 2 are on designs the default does not engage.
  The release review adds a design class its sample does not name: a
  smooth whose sd is at 0 beside a year slope, `y ~ s(w) + x + (1 + x |
  g)` with x = 2000 + 0.03 z: code 1 on 4 of 4, 3 of them with
  `frmtmb_conv_code` / `frmtmb_conv_gradient`, logLik 7e-6 to 3e-5 above
  the standardized twin's (`dev/reviews/2026-12-01-rel085.md`, merge step
  3; `dev/reviews/rel085-review-probe.R`, part C).
  CLOSED (2026-12-29): the same item as the one above under "From lane
  slopecenter", and its smooth class is fixed.
- **MEDIUM. `get_joint_cov()` on a fit with a centered random slope is
  slow**: 32.6 s at 6006 joint parameters (3000 groups x 4 rows,
  `y ~ x + (1 + x | g)`, x = 2000 + z), where the same design without
  centering took 1.65 s, and `sdr_joint_of()` 2.5 to 3.3 s and 1.9 GB
  (`dev/reviews/2026-12-01-rel085.md`, F1; `rel085-review-probe.R`, parts
  D and G). The cost is not `get_joint_cov()`'s own: it is
  `joint_reader_check()`, once per fit at the first `joint_precision()`
  read, whose `joint_probe()` forms `A W A'` with up to 1000 in-sample
  rows against the dense inverse `W` of all 6006 parameters (20.0 of
  23.0 profiled s of a first emmeans() of 36.8 s; the second emmeans()
  0.01 s; `dev/rel085-emm-prof.R`, log `dev/rel085-log/emm-prof.txt`).
  emmeans() and in-sample fitted() reach it through `get_joint_cov()`.
  ranef() and coef() of a centered fit no longer do (they read `Qc` on
  the sparse route and skip the check, which is about readers that
  invert the mapped `Q`). A probe on fewer rows, or only on the block a
  reader reads, would cut it; it needs the false-negative rate of the
  smaller probe measured first.
  CLOSED in the round of 2026-12-05 (lane slopes2): the readers solve the centered precision sparse and the probe does not run; first read 44.6 s to 4.0 s at 6006 joint parameters.
- **LOW. The centered branch of `re_cov_ctx()` would factor the mapped
  `Q` unchecked if `K` were missing**: where `joint_center$K` does not
  have `Q`'s dimensions, `K` is NULL and the branch takes a Cholesky of
  the mapped `Q` read straight from the sdreport, without
  `joint_precision()`'s reader check. `sdr_centered_joint()` sets
  `jointPrecision` with `K`'s dimensions, so no fit reaches it today.
  Fix: read `joint_precision()` (with its check) when `K` is NULL
  (`dev/reviews/2026-12-01-rel085-short.md`, L3). With it, fold in N1
  of the second short check (`dev/reviews/2026-12-01-rel085-short2.md`):
  `re_cov_ctx()` should return the route it took (or
  `re_centered_exact()` also require that `Qc` factors), so that
  `joint_lossy_warn()`'s message and the route cannot disagree.
  CLOSED in the round of 2026-11-30 (consolidation): re_centered_exact()
  is TRUE only where `K` has the joint precision's dimensions and `Qc`
  factors, so such a fit takes a not-centered fit's routes and
  joint_lossy_warn() reads the same answer. Before, `cen$K` matched `Ki`
  by partial matching, so a missing `K` was solved with `Ki`;
  test-ranef-centered.R.

## Filed at the 0.84.0 release (2026-11-16)

### From lane sparsese

- **MEDIUM. The dense joint-covariance route of a whitened REML fit is
  slow below joint_root_max, where the sparse route agrees with it.** At
  3510 joint parameters (`dev/sparsese-agree.R 3500 <1-3> <0|0.3>`)
  every vcov(), hypothesis() and predict() draw space took 7.8 to 20 s
  (joint_cov_whole() forms `root root'`, joint-size, on each call, not
  memoized), an in-sample fitted() 157 to 217 s, and the first fitted()
  on new rows 8.5 s; the sparse route took 0.00 to 0.19 s for each and
  agreed to 5.5e-10 (SEs) and 7.9e-13 (vcov()). At 4510 the dense route's
  vcov() took 20 to 22 s (`dev/sparsese-out/cost-dense-4500-*`). The
  gain depends on size (review of lane sparsese, section 6; first
  fitted() / vcov(), dense against sparse): 0.01 / 0.02 s against 0.03 /
  0.02 s at 510 joint parameters, where the dense route is faster; 0.24
  / 0.20 s against 0.03 / 0.00 s at 1510, one order; 9.6 / 9.2 s
  against 0.03 / 0.01 s at 3510, two to four orders (and 62 s against
  0.13 s for a cumulative fit's fitted() at 4508). The review found a
  lower default unsafe while frm_lp_basis()'s V_root (frm_curve()) and
  fd_joint_root() (fit_fd_se(): cumulative and categorical fitted())
  were missing on the sparse route (its F1 and F2); both are fixed in
  the round of 2026-11-16, and the review found no other reader of the
  factor's rows at the group effects. A user decision: lower the
  default of `options(frmtmb.joint_root_max)` (to about 1000, where the
  two routes cost the same), or keep it and memoize the dense `V` in
  joint_cov_whole(), which removes the 8 to 22 s per vcov() call without
  moving any fit to the other route. The default is not changed.
  CLOSED in the round of 2026-11-22 (lane cumse): joint_cov_whole() memoized with its Q: vcov(), hypothesis() and predict() at 3510 took 7.0 to 14.3 s per call, now 0.00 to 0.72 s.
- **HIGH. fitted() of a cumulative REML fit whose group sd is lost as
  "nonfinite" reports standard errors 113 to 141 times too high, with no
  warning from fitted().** `Rscript dev/sparsese-cumlost.R <base|lane> 2
  4000`: 30 groups of 10 rows, degree-5 raw polynomial, the fit warns
  that theta_1's Hessian is not finite (log sd -354.9), the thresholds'
  SEs are NaN and the coefficients' NA in summary(), and the estimates
  run to -902 and -3183. fitted()'s Est.Error is 5.5931 at most and
  above 0.5 on 289 of 900 entries, on rellib-r22 and on the lane alike,
  dense and sparse routes alike (`dev/sparsese-out/cumlost-*-s2.txt`,
  `dev/sparsese-out/fix1-after-s2.txt`). An independent reference that
  holds the sd at its estimate (the group effects at their modes, about
  0) gives 0.1492 at most in-sample and 0.0709 for new rows, so the
  package is 141 and 113 times too high; the reference objective's
  gradient at the package's estimates is -1.2e-6 and -1.3e-7 in sd
  units, so both read one optimum. A silent wrong value
  (`dev/reviews/sparsese-short.md` section 4,
  `dev/reviews/sparsese-short-cum.R`). Pre-existing; found while testing
  the sparse route.
  CLOSED in the round of 2026-11-22 (lane cumse): every REML reader takes the repaired joint covariance (joint_cov_whole()); Est.Error max 0.1492, 1.2e-5 off the reference.
- **LOW. TMB's whitened Hessian keeps a precision floor of the natural
  design** (review of lane sparsese, P1). The tape forms `T' (X'X) T`
  through the raw design (kappa 2e8), and its beta block differs from
  the analytic `(X T)'(X T) / s^2` by 7.2e-8 of its largest entry; a
  near-zero entry is 18 times its true value
  (`dev/reviews/sparsese-review-floor.R`,
  `dev/reviews/sparsese-review-out/floor-3500-s1-g3.txt`). Conditional
  SEs of a fitted value at x in 1 to 2 are 3.64e-7 off at group sd 3,
  1e-8 at group sd 0, on both routes.
- **LOW. vcov(full = TRUE) of a whitened REML fit is 3.8e-6 to 1.9e-5
  off the Richardson inverse Hessian** (review of lane sparsese, P2;
  `dev/reviews/sparsese-review-indep.R`, 100 to 3500 groups). It drives
  3e-7 to 3e-6 of the SEs of rows that load group effects, on both
  routes. On cumulative fits (short check of lane sparsese,
  `dev/reviews/sparsese-short.md`, "Pre-existing, beside the lane") it is
  7.8e-4 and 5.0e-4 (scaled) off at 30 groups (seeds 1 and 3) and 2.3e-5
  at 4508 joint parameters; a Richardson Jacobian of the tape's AD
  gradient is closer to the reference (6.4e-5, 9.0e-5) than to the
  package (8.1e-4, 4.8e-4). Effect on fitted()'s Est.Error: up to 1.4e-4
  relative, the same on both routes.
- **LOW. vcov(full = TRUE) of a REML fit prints finite values for a
  lost parameter** (short check of lane sparsese,
  `dev/reviews/sparsese-short-vcovfull.R`,
  `dev/reviews/sparsese-short-vcovneg.R`). The boundary message says the
  parameter is NaN in vcov(), and the ML fit gives NaN; REML gives a
  variance of 1.157e8 for a boundary sd and -5.85e5, a negative
  variance, for a boundary correlation, on rellib-r22 and the lane
  alike. Its theta diagonal (0.0183, 0.0178) is also not the
  `cov_fixed_prop` that summary() and the predictions read (0.242,
  0.046). Pre-existing.
  CLOSED in the round of 2026-11-22 (lane cumse): vcov() of a REML fit reads the repaired joint covariance: the lost row is NaN, the others are cov_fixed_prop.
- **LOW. jcs_fd_root()'s least-squares solve stops on drawn parameters
  whose standard deviations differ by 1e8 or more and correlate** (short
  check of lane sparsese, section 3b,
  `dev/reviews/sparsese-short-qrsolve.R`).
  `qr.solve(Ld, ...)` keeps qr()'s default `tol = 1e-7`, calls the
  full-rank `Ld` singular, and fitted() stops with "singular matrix 'a'
  in solve"; it runs at ratios up to 1e7, and `tol = 0` is exact to
  1.9e-16 at 1e8 and 1e9. `Ld` is full column rank by construction. Not
  reached on a real fit; an error, not a wrong value.
  CLOSED in the round of 2026-11-22 (lane cumse): qr.solve(tol = 0); jcs_fd_root() solves at sd ratios to 1e12 (dev/cumse-qrsolve.R).
- **LOW. emmeans takes the design route on a whitened REML or profile
  fit** (review of lane sparsese, P3). emm_basis()'s `held` test
  (R/interop.R:2324) reads `cov_fixed_root` and not `joint_root`, so
  emmeans forms `X V X'` from the natural matrix: `emmeans(~ f)` SE is
  -1.6e-4 (dense route) and 1.5e-5 (sparse route) off frm_linpred() on
  the review's base design (`dev/reviews/sparsese-review-follow.R`,
  `follow-base.txt`).
  CLOSED in the round of 2026-11-22 (lane cumse): emm_basis() also takes the grid route where the fit holds the joint factor; emmeans(~ f) agrees with frm_linpred() within 1e-7 on both routes.
- **LOW. Where the sparse whole-inverse route of a whitened REML fit
  fails, joint_cov_whole() falls back to the natural inverse.** It needs
  the inner block of the whitened precision, or the Schur complement, to
  fail to factor while the whole precision factored (joint_root_rows());
  not constructed. The repaired route keeps NaN and a warning there; the
  whole route would read the natural inverse with no warning, and the
  NaN rows of the stored factor at the group effects (get_joint_cov()
  carries the factor). Make both refuse the same way if a case is found.
### From lane gpselimit

Record: `dev/gpselimit-findings.md`.

- **MEDIUM. An exact gp()'s length scale at the low end of its range
  keeps a standard error, or loses it in silence.** An iid effect per
  position plus noise, 40 positions with 3 rows each, `y ~ gp(x)`
  (dev/gpselimit-exact.R, rep 3 seed 2): the length scale ends at 0.18
  of the smallest gap, where the objective is level toward 0 (-6.1e-9
  at moves of -2 and -12 on the log scale). In a fresh process the
  fit-time check stands at tier 1 and summary() gives lscale an SE (0.12
  shown, CI 0 to Inf) with no condition (dev/gpselimit-exact2.R); in a
  process that evaluated the objective at other points first, sdr_of()
  lost `theta_2` as "concave", again with no condition. Seed 4 of the
  same design, at 0.040 of the gap, gets the right verdict: "boundary"
  (kind "limit"), sdgp keeps its SE. The length scale's Hessian row is
  5.2e-6, above the empty-row floor, so tier 3 is not reached; a rule
  like se_edge_sd()'s for a log sd at zero (level toward the end, two
  moves) would decide it on the likelihood.
  CLOSED in the round of 2026-11-30 (lane gp): gp_exact_white() certifies the
  white limit; the length scale is "boundary" (kind limit) in every process
  state, with message frmtmb_gp_white
- **LOW. Two gp() terms on one covariate share brms's names.**
  `y ~ gp(x1, k = 10) + gp(x1, k = 5)` names both terms' parameters
  `sdgp_gpx1` and `lscale_gpx1`, and `hypothesis()` on either stops with
  "Internal error: two parameters of this model share the name
  'sdgp_gpx1'" (dev/reviews/2026-11-17-gpselimit.md, finding 6, case
  G-two-white). It predates the white-limit message, which only repeats
  the name. Check what brms 2.23.0 names such a model before choosing a
  suffix.
  CLOSED in the round of 2026-11-30 (lane gp): brms 2.23.0's repaired names
  (sdgp_gpx1__1, lscale_gpx1__1, zgp_gpx1[i]__1); terms keyed by place, so
  gp(x) + gp(x, cov = "matern32") are two terms
- **LOW. A separated fit at a nonzero code leaves no convergence verdict
  for the gp() white-limit gate.** check_convergence() returns early when
  it finds separation and the optimizer's code is not 0, before it sets
  `fit$cache$conv_classes`, so gp_basis_message() reads no
  `frmtmb_conv_*` verdict there and a field certified at its basis's
  white limit could get the boundary message beside the separation
  warning. Found by code read in the short check of this lane's fix
  round (dev/reviews/gpselimit-short.md); not reproduced. Setting the
  classes (or a separation marker) before that return would close it.
  CLOSED in the round of 2026-11-30 (lane gp): with 5679
### From lane slopetrig

- **HIGH. The default, and `autoscale = TRUE`, stay short where
  rescaling cannot fix the geometry** (review of lane slopetrig,
  `dev/reviews/2026-11-17-slopetrig.md`, findings 2 and 7; scripts
  `dev/reviews/slopetrig-review-designs.R`, `-oos.R`, logs
  `-oos-sum.log`, `-start.log`; `dev/slopetrig-grby.R`). A calendar year
  (2000 + 3 z) as a random slope, seeds 1 to 10, gaussian: two random
  slopes `y ~ 1 + (1 + x1 + x2 | g)` short on 10 of 10 (up to 43.7
  units); a nested term `(1 + x | g1 / g2)` 10 of 10 (up to 64.6);
  `cs(1 + x | g)` 10 of 10 (up to 41.1); `(1 + x | gr(g, by = h))` 7 of
  10 under `autoscale = TRUE` (and under the default, which now engages
  there: 7 of 10, 2 silent, up to 15.6); a factor-by-numeric column
  `trt * year` 7 of 10 under `autoscale = TRUE` (the default does not
  engage there: ratio 1.41). The default now warns on most of them (on
  the first three, silent short fits went from 21 to 3). The centered,
  standardized fit reaches the maximum on every one of these designs.
  Rescaling by the root mean square leaves the column at the same angle
  to the intercept; centering, with the covariance mapped exactly by
  A = [[1, -m/s], [0, 1/s]] for `us()`, is what fixes them. A start at
  log sd - log(root mean square) for each slope fixes item 5033's 10
  cases with no pre-fit, but none of these.
  CLOSED in the round of 2026-11-22 (lane slopecenter): slopes centered with the covariance mapped exactly; on these designs short default fits went from 61 of 70 to 1 (1.37e-3), silent from 5 to 0 (dev/slopecenter-oos.R).
- **MEDIUM. Fits the default now brings to the maximum warn there,
  falsely** (dev/slopetrig-findings.md; review of lane slopetrig,
  finding 5, `dev/reviews/slopetrig-review-warn36.R`, `.log`). Of the
  1200 grid fits the ratio rule newly engages, 36 warn at the maximum,
  all at a ratio of 200.5 or more (years with sd 1 or 3, c0 >= 10 with
  r = 1e-3, a 0/1 column on level 100). All 36 are within 3.2e-8 of the
  centered, standardized fit, which gives 0 warnings on all 36 (and 0
  `VarCorr()` warnings). The correlation in x's own units is near -1
  (-0.99999953 and the like) and is determined: its delta-method
  standard error from the centered fit is at most 3.3e-7. The default
  prints on them: 28 "Standard errors are not available ... theta_3:
  ... the data do not determine it"; 28 `VarCorr()` "entries move along
  a direction the fit does not determine"; 8 "Large maximum absolute
  gradient at the optimum ... The fit may not have converged" (0.0377 to
  1.44); 13 "Optimizer did not report convergence: false convergence
  (8)"; and on 1 fit (poisson, c0 = 1000) the standard errors of both
  sds, theta_1 and theta_2, are lost. `autoscale = TRUE` prints the
  same. Out of sample (`-oos-sum.log`), fits at the maximum that newly
  warn, lane against base: binomial year 4 against 0, negative binomial
  year 3 against 0, a slope in sigma 6 against 3, `ar()` 9 against 1,
  `mm()` 1 against 0, a `subset()` response 3 against 0. On base these
  fits were short instead (29 of the 36 silent), so the default trades
  a wrong value for a correct one with a wrong warning. The cause is
  the correlation parameter t (rho = t / sqrt(1 + t^2)) far out (-1047
  on the year with no fixed x, seed 2, `dev/slopetrig-probe2.R`), where
  its curvature is below what the Hessian measures. test-autoscale.R
  allows three of these texts in "a slope column far from 0 against its
  spread engages the default". Whether the SE check should read the
  curvature in the pre-fit's coordinates is open (a user decision).
  CLOSED in the round of 2026-11-22 (lane slopecenter): 36 to 11 of 1200 grid fits and 33 to 13 of 220 out of sample (route (b) of the review's F3); the rest refiled (lane slopecenter, MEDIUM).
- **MEDIUM. Standard errors skewed on a year slope with no fixed
  effect** (review of lane slopetrig, finding 4,
  `dev/reviews/slopetrig-review-back.R`, `.log`). x = 2000 + 3 z,
  `y ~ 1 + (1 + x | g)`, gaussian, seed 2: against the centered,
  standardized fit, which is the same model, the default's fixef
  standard error is 0.63 percent low, its fitted-value standard errors
  2.87 percent off, `hypothesis("Intercept > 0")` gives Est.Error
  0.17598 against 0.17710, and the `VarCorr()` correlation's standard
  error is NaN. In exact arithmetic these are invariant to the
  reparameterization; the likely cause is the lost theta_3 direction
  dropped from the joint covariance. `autoscale = TRUE` gives the same
  numbers. The other 7 newly engaged cases of that script agree within
  2.7e-5 on fixef and 2.4e-4 on fitted standard errors.
  test-autoscale.R leaves this case out of its standard-error checks.
  CLOSED in the round of 2026-11-22 (lane slopecenter): the Hessian is taken in the centered coordinates; fixef SE within 2.7e-11, fitted SEs 1.3e-6, sd SEs 8.8e-10, correlation SE 6.8e-5 of the centered twin, no warning (dev/slopecenter-se.R).
- **LOW. A flat correlation past the clamp at a short stop keeps the
  "flat" warning** (dev/slopetrig-findings.md, step 4). On
  `dev/slopetrig-cor.R`'s design under `autoscale = FALSE`, 7 fits
  (gaussian 1e-4 seeds 1, 2, 3, 6; poisson 1e-5 seeds 1, 2, 3) stop
  1.68 to 30.5 units short with the correlation parameter at 157 to
  599, where moving it back toward 0 gains 1.28 to 26.6. The move
  further out changes the likelihood, so it is not at an edge, and the
  warning says the data do not determine it. `se_cor_short()` could
  call it short too.
- **LOW. `autoscale = TRUE` stops 1.83e-3 short on a 0/1 column on a
  level, with no warning** (`dev/slopetrig-calib2.R`, base log
  `dev/slopetrig-log/calib2-gau-base.tsv`). x = 3 + trt + 0.01 z,
  `y ~ x + (1 + x | g)`, gaussian, seed 8: optimizer code 1, no
  warning, 1.83e-3 below `autoscale = FALSE`, which reaches the
  maximum. The ratio there is 7, so the default now engages on it and
  gives the same fit.
  CLOSED in the round of 2026-11-22 (lane slopecenter): the default and `autoscale = TRUE` reach the maximum there (5.88e-5 at most from the best arm on both grids, dev/slopecenter-calib2.R).
### From lane alapse

Record: `dev/alapse-findings.md`.

- **HIGH. An asym_laplace() likelihood with an estimated quantile, or a
  scale or quantile model, has several local maxima, and the first
  lane build reported the one it reached as converged, removing the
  warning 0.83.0 gave.** With sigma profiled, the log-likelihood in
  the quantile p is `n log p(1 - p) - n log S(p)`, `S(p)` the quantile
  regression's concave, piecewise linear objective, so it has an
  upward kink at every breakpoint of the quantile process and a local
  maximum can sit in many intervals near the top. The review
  (`dev/reviews/2026-11-17-alapse.md`, finding 1) found 24 of 46
  design-B fits silently below the global maximum (seed 109 by 2.65,
  quantile 0.420 against 0.725), and 9 of 20 each on `sigma ~ z` and
  `quantile ~ z` (up to 0.313 and 1.885). Fixed in the fix round for a
  constant sigma: a fixed quantile is concave in a reparameterization,
  and an estimated one is searched by branch and bound over the
  quantile (46 of 46 design-B fits now at the global maximum, within
  8.9e-11). What remains: with `sigma ~` or `quantile ~` terms (and a
  fixed quantile with `sigma ~ z`: 4 of 40 fits up to 0.153 below a
  multi-start maximum, `dev/alapse-fixsig.R`) no global proof exists;
  those fits warn (class `frmtmb_ald_local`) and keep a nonzero code.
  A global search over a scale or quantile model is open.
  CLOSED in the round of 2026-11-22 (lane aldglobal): sigma ~ z (one log-linear term), fixed or estimated quantile, searched; 0 of 160 short; quantile ~ z refiled.
- **MEDIUM. quadrature = TRUE breaks down on asym_laplace() with a
  random effect in mu; the cause given here is inferred, not
  measured.** TMBad's marginal_gk transform freezes a width per effect
  from the log-integrand's curvature at its mode, by differences with
  a step of 1 (upstream TMB-7: the step does not reach from an RTMB
  spec). With a piecewise linear log density the only curvature is the
  prior's, 1 / sd^2, while the integrand's real width is about sigma /
  (rows per group); and quad_fit() anchors at the Laplace optimum,
  which by the proof of check_ald_laplace() does not exist, so the
  anchor's sd is wherever TMB's inner search stopped. No calibrated
  width was read. `Rscript dev/alapse-quad.R lane` (the review's g4
  design, seeds 1 to 10): 9 of 10 quadrature fits broke down ("the
  calibration expired at every point tried"), the tenth fitted with
  frmtmb_quad_unsettled and both convergence warnings; TMB's Laplace
  objective from the default start stopped at log sd 0.001 to 2.306,
  and 2 log units higher (the rest re-optimized) it was higher on 10
  of 10, by 1.13 to 15.33. Not a defect of the integrator's arithmetic
  as far as measured; the fix is a rule with kink-aware widths (route
  (a) of the quadseam2 item, a Gauss-Hermite rule on the tape), owner
  quadesc.
  CLOSED in the round of 2026-11-22 (lane quadanchor): cause measured (the kinks, not the width step); the breakdown is class frmtmb_quad_kinked and no longer advises the refused Laplace fit; the breakdown itself is refiled (findings, section 5).
- **LOW. The asym_laplace() random-effect refusal leaves open models
  with no proof either way.** Measured or argued in
  `dev/alapse-findings.md` ("5449"): another link, censored rows and a
  random effect in sigma add curvature (their profiles fell, wcheck2);
  an exact gp() and rr() have the scaling on paper but no profile that
  confirms it (TMB's inner search fails at a large gp() sd; rr() was
  not profiled along a common scale of its loadings); a Student-t or
  another package's block has a mode-dependent or unknown density; an
  me() latent through a fixed slope keeps the proof, one in a varying
  slope does not, and the check reads neither. Each still fits with the
  convergence warnings of the kink.
  CLOSED in the round of 2026-12-05 (lane aldglobal2): exact gp(), rr() and me() in a fixed slope now refused (profiles at the better inner mode never fall); the curved cases stay open, recorded.
- **LOW. `confint(method = "profile")` lets TMB's "collapsing to unique
  'x' values" warning escape.** On an asym_laplace() fit (seed 5,
  `dev/alapse-readers.R`), on 0.83.0 and the lane alike; the warning
  comes from `approx()` in TMB's `confint.tmbprofile()`. The profile's
  inner optimizer also meets the location's kinks, which nothing
  checks there. (The fix round refuses the profile for the parameters
  whose Hessian standard error is refused by name; the warning stays
  for every other fit it reaches.)
  CLOSED in the round of 2026-11-22 (lane aldglobal): location refused on RE fits too; TMB warnings held and said once (frmtmb_ald_profile).
- **LOW. The generic "flat" words name asym_laplace()'s location on a
  fit with a random effect outside mu.** `sigma ~ (1 | gg)` (review
  `alapse-review-readers.R`, `readers-lane.txt`): `(Intercept)` and `x`
  are lost as "flat", "the data do not determine them", where the
  location's Hessian is 0 by the kink, not by the data. Outside the user
  decision (fits without random effects); words to change.
  CLOSED in the round of 2026-11-22 (lane aldglobal): the location lost as flat is said to be flat by the kinks (se_lost_clauses() "kinkre").
- **LOW. One exact row above every censoring point gives an unbounded
  asym_laplace() likelihood, and the refusal names the kink.** Review
  `alapse-review-cens.R`: logLik +1.54, log sigma -238, convergence
  warnings beside "no Hessian standard error, by design"; the reason is
  that no maximum exists (sigma to 0 at that row). Edge case.
  CLOSED in the round of 2026-11-22 (lane aldglobal): ald_cens_unbounded() names the missing maximum (frmtmb_separation) by construction.
- **LOW. Two asym_laplace() responses that share no parameter get the
  local warning.** The short review of the fix round
  (`dev/reviews/alapse-short.md`, finding 3): the joint logLik equals
  the sum of the single fits, each of which is proved the highest
  maximum, but `ald_global_case()` reads one response only, so the fit
  warns `frmtmb_ald_local` with code 1. The proof separates when the
  responses share no parameter (no shared block, no rescor); applying
  it per response is open. The warning's advice now says to fit each
  response alone.
  CLOSED in the round of 2026-11-22 (lane aldglobal): responses with disjoint parameters are searched one by one; global, code 0.
### From lane nlband

- **HIGH. A pole inside dense data is not reached, and the fit stops
  1575 to 2100 short in silence.** `a / (x + b)` on y = 1 / (x - 2) +
  N(0, 0.2), x ~ U(0, 4), 400 rows, no hole, seeds 1 to 3: the default
  fit stops at -1942.478102, -2027.630685 and -1506.522295, code 0, no
  warning, no message, 2005.274, 2100.239 and 1574.743 below the profile
  maximum at b -2.0000 (pole between two adjacent rows). The same on
  0.83.0 and with the hole starts, which start only in a wide gap
  (`dev/reviews/nlband-review-fits.R dense`, log
  `dev/reviews/nlband-review-out/fits-after.txt`; review of lane nlband,
  item 3).
  CLOSED in the round of 2026-11-22 (lane nlpole): starts in the gaps
  across which the response jumps (nl_pole_jumps()); seeds 1 to 13 reach
  the profile maximum, 24 roundings each of seeds 1 to 3.
- **MEDIUM. The hole run's keep rule refuses a maximum with its pole
  near a row.** A pole 0.003 below the first row above the hole, nearer
  that row's wall than the median gap (0.0060 to 0.0069), seeds 1 to 3:
  the default fit ends at -1450.329001, -1513.763057, -1551.512072 on a
  ridge to a limit (warned), where a fit from the pole reaches
  60.282032, 66.496927, 59.895778; the hole run that reaches it is
  refused by the distance test, a proxy for a supremum on a wall
  (`dev/nlband-fix1.R near`, `dev/reviews/nlband-review-sep.R`; review
  of lane nlband, item 4).
  CLOSED in the round of 2026-11-22 (lane nlpole): a gap run is refused
  only where the objective falls toward a wall, or is level toward one
  and rises toward the other (nl_wall_rises()); seeds 1 to 3 reach the
  maximum.
- **LOW. The standard-error check keeps standard errors of 8.6e133 on a
  separated nonlinear fit.** Bernoulli band data with y = 1 for x > 2,
  `a / (x + b)` refitted from a = 1221, b = -2.01: logLik -5.4e-268,
  code 0, the analysis at tier 1 with nothing lost, no warning
  (`dev/nlband-dbg3.R`); the same data fitted from (1, -2) warns that
  standard errors are not available. The hole runs no longer keep such
  a fit (nl_hole_located()); the check itself is unchanged (lane
  nlband).
  CLOSED in the round of 2026-11-22 (lane nlpole): separation_check()
  certifies a body linear in one coefficient (sep_certificate_nl());
  seeds 2 to 4 warn `frmtmb_separation` and lose the standard errors.
- **LOW. The hole starts miss or misfire on these designs** (review of
  lane nlband, findings 4 to 11, `dev/reviews/nlband-review-*.R`, logs
  in `dev/reviews/nlband-review-out/`):
  a hole with fewer than 11 rows beyond it is not a hole (pole 0.25, 6
  rows below, 704 to 756 short, two of three silent);
  two poles in one body, `a / ((x + b) * (x + c))`, move one coefficient
  per run (353 to 396 short with the message on seeds 2 and 3);
  10 visits of jittered x give 9 holes and the 2 widest by ratio are
  started, so the pole's gap is started on 20 percent of draws (seeds 3
  to 5 657 to 682 short, silent);
  replicates with a small jitter (60 levels x 3, +-0.01) give 2 holes on
  every draw, 4 losing runs, 1.47 to 1.58 times the evaluations;
  `a / (x + b)^2` is not read where `a * (x + b)^-2` is (seeds 2 and 3
  710.1 and 861.5 short, warned; seed 1 silent, 745 short);
  `Emax * x^3 / (EC50^3 + x^3)` with x of both signs has walls at EC50 =
  -x_i that are not read (529 short, no warning);
  `nl_pole_walls()` reads the walls of a 30-level two-fold dilution
  (x to 5.4e5) on seed 1 and not on seeds 2 and 3: its affine test
  compares a rounding error of about |x| eps with 1e-8 of the step
  (lane nlband).
  CLOSED in the round of 2026-11-22 (lane nlpole): fewer than 11 rows
  past a hole, the jittered visits, `a / (x + b)^2` and the dilution
  walls fixed; two poles, Hill with x of both signs and the jittered
  replicates' cost refiled in that round's section.
- **LOW. A fit far beyond one end of a band of poles is not restarted
  past the other end.** Binomial mm 22 of the review's fresh rows
  (`Vm * xp / (K + xp)`, `dev/nlstop2-fresh.R binomial`) stops on the
  ridge to the linear limit at -643.501398 (Vm 7.2e6, K 9.8e7), where a
  start beyond the poles reaches -638.885255; it warns (standard
  errors). Unchanged by the hole start (no gap). Starting past the far
  end for every fit clear of a band adds a run to every such fit; not
  measured (filed again from 5099; lane nlband).
  CLOSED in the round of 2026-12-05 (lane nlpole2): a fit beyond a band that does not hold it runs from past the other end ("far" start), kept only when it is a maximum; this row, binomial mm 22, now reaches -638.885255 (lane nlstop2's survey).
- **LOW. A denominator affine in a monotone function of a coefficient
  is not read.** `a / (exp(b) - x)` has walls at b = log(x_i), and the
  restart reads only a denominator affine in the coefficient itself.
  Reading it needs the inverse of the function at each hole's walls.
  No body of the surveys has one, and no fit trapped by one was built
  (lane nlband).
  CLOSED in the round of 2026-12-05 (lane nlpole2): read where the denominator is affine in one monotone g on every row (nl_mono_walls()); a / (exp(b) - x) reaches the maximum on 40 of 40 draws.
- **LOW. The starts past a band take the body's other coefficients at
  the fit.** A hole start from a fit on a ridge to a limit of the body
  (Vm 3.0e8 in `Vm * x / (K + x)`) ended at -5.5e9, where Vm 0 reached
  the hole's maximum, 64.94 (`dev/nlband-dbg2.R`); hole starts now run
  from the fit and from the default start. The starts past the ends of
  a band (0.83.0) were not changed or measured for the same failure
  (lane nlband).
### From lane quadesc

- **MEDIUM. A quadrature fit whose alpha runs off reports the
  log-likelihood of a rule anchored at alpha = 0** (dev/quadesc-findings.md,
  section 6). After the rule's stationary escape, `quad_settle()` cannot
  re-anchor at alpha near 1e6 (the rule taped there is not finite), so the
  estimate keeps the rule calibrated at the stall. Against the exact
  marginal log-likelihood (one-dimensional integrals, no rule) it reads
  high: ALPHAX -84.560 against -85.101 (0.54), SYMSMALL -84.925 against
  -85.195 (0.27), WEAK -74.138 against -74.579 (0.44); 0.83.0 is the same
  where it escaped. The same rule ranks restarts: an ending at alpha near
  (5920, -16445), which the rule reads 0.48 lower, has the higher exact
  value (by 0.06 to 0.12). Between two abandoned restarts it can pick
  the exact-worse one: ALPHAX k = 9, rule objectives 84.560080 and
  84.578059, exact -85.105859 and -85.024758 (review of lane quadesc,
  section 2; valid endings span -85.106 to -84.974). Related:
  `quad_fit()` drops the Laplace
  escape's point when the rule anchored there runs off (its re-anchor
  does not tape), and the cold template's stall then wins
  `quad_keep_best()` as "stationary". Size M.
  CLOSED in the round of 2026-11-22 (lane quadanchor): endings ranked by rules taped there, run-offs pulled back to a tapeable point, the rest warn frmtmb_quad_unanchored; 156 wrong (57 silent) of 189 to 16 (1 silent, 1.6e-3); quad_keep_best() unchanged (findings, sections 4 and 7).
- **LOW. Beside run-off alphas the standard-error check calls
  (Intercept) and x flat on some endings** (refiled from the LOW in
  item 5015). Not OpenBLAS only. On the lane's ALPHAX roundings (k = 0
  to 20) it is 2 of 21 under each OpenBLAS build ("(Intercept), x" and
  "x, sigma_(Intercept)") and 0 of 21 under the reference BLAS, where
  the lane's first build gave 1 of 21; WEAK gives "(Intercept),
  sigma_(Intercept)" once of 21 under the reference BLAS
  (dev/quadesc-findings.md, section 5). Not diagnosed.
  CLOSED in the round of 2026-11-22 (lane quadanchor): the flat calls read the stall's rule at run-off ends; 5 of 189 sweep fits before, 0 after 5259's change (findings, section 8).
- **MEDIUM. skew_normal()'s density has a NaN gradient where alpha * z
  is below about -3e9** (owner: the skew normal's density,
  `fam_skew_normal()`; review of lane quadesc, finding 1;
  dev/upstream-bugs.md, RTMB-3). RTMB 2.0's `pnorm(log.p = TRUE)`
  derivative is non-finite at 174 of 4001 points in [-9.9e13, -3.1e9]
  and already wrong from -1e6 (relative error 3.7e-5 at -1e6, 0.34 at
  -1e8). With alpha run off to 1e6 to 1.4e7, a quadrature rule's far
  nodes reach alpha * z of -3.0e9 to -3.9e9 at a weight of 0, and 0
  times Inf is NaN: the objective is sound and its gradient is NaN, so
  the optimizer raises (the cause of item 5015's dropped restarts). The
  candidate, tested by the review and not built: a soft floor on the
  argument, `-1e6 + logspace_add(0, w + 1e6)`, gives the same group
  value to 10 decimals and a finite gradient
  (dev/reviews/quadesc-review-clamp.R), but changes every skew-normal
  density at the ulp level (an anchor's alpha gradient moved from
  -4.3e-16 to -3.4e-14), so it needs every skew-normal test and record
  rerun. The stationary escape's `escape_track()` stays the safety net
  either way: with a finite gradient the run-off still rises on a
  near-level plateau. (Filed first as a LOW saying the NaN was not
  `pnorm()`'s; that was wrong: the lane's probe stopped at x = -1000.)
  CLOSED in the round of 2026-11-22 (lane quadanchor): pnorm_log_tape() clamps alpha * z at +-1000 with the tail's two leading terms; bitwise unchanged inside (dev/quadanchor-findings.md, section 3).
### From lane nbrobust

Lane record: `dev/nbrobust-findings.md`; review
`dev/reviews/2026-11-17-nbrobust.md`.

- **MEDIUM. A negbinomial fit started far out on the poisson plateau of
  overdispersed data stays there, with only a false "flat" SE warning.**
  Seed 5, n = 200, `rnbinom(size = 2)`: the maximum is at log shape
  0.7613, logLik -424.5690959863. From `start = list(betad = b)` with
  b = 15, 20, 25 or 30 the fit stops at the start, code 0, logLik
  -470.948 (46 units below the maximum). From 15 the SE warning says the
  log-likelihood "rises by a further 17" toward -Inf; from 20, 25 and 30
  the only signal is its "flat ... so the data do not determine it",
  which is false here; no limit message (correctly). The true gradient
  there is 6e-9 at 25 and 4e-11 at 30, so no gradient-based stop can
  see the maximum. On 0.83.0, 5 of the 6 stops from 25 and 30 also
  warned "Large maximum absolute gradient" (0.00173 to 0.347), but only
  through the noise of `dnbinom_robust()`'s shape derivative (RTMB-4);
  the stable density of this round removes that accidental alarm and
  nothing replaces it. The same with item 4903's data censored at 5
  (`yc | cens(cc)`): from `betad = 30` the fit ends at log shape 30,
  logLik -330.601016988, against -323.685028305 from the default start
  (`dev/reviews/nbrobust-review-start.R`, logs
  `nbrobust-review-start-{base,lib}.log`; review finding 8). A cheap,
  principled fix to try: when the SE check calls a dispersion "flat" at
  a large value, evaluate the objective at the data's moment estimate
  of the shape (the `init_dpars` rule, `m^2 / (v - m)` with the other
  parameters re-optimized or held) and, if it is higher, call the stop
  a local plateau and say so (or restart from there), rather than "the
  data do not determine it". Not built in this lane. Owner: the SE
  check's flat verdict (`R/se-check.R`) or the fit-end restarts.
  LOWERED to LOW (2026-12-29): from a user start of 15 the default now
  reaches the maximum; from 20 and 30 it stays, and warns.
- **LOW. `nbinom_cdf_log()` returns NaN from a log shape of about 37.5
  for a count of 1 or more.** First non-finite log shape (by 1/8, log
  mean 0): 37.875 at q = 1, 37.5 at q = 3, 39.625 at q = 8 and q = 20,
  41.625 at q = 100; patchy above (q = 3: NaN at 37.5, finite at 38.0
  and 38.5, NaN from 39 to 40), where `stats::pnbinom(3, size =
  exp(40), mu = 1, log.p = TRUE)` is -0.01917075. Below that its value
  and shape derivative are right (error at most 1.1e-14 through log
  shape 35). A censored fit of item 4903's data (right-censored at 5)
  started at `betad = 40` stops with "The optimizer failed on this
  model (negbinomial, ML, nlminb): NA/NaN gradient evaluation", where
  the uncensored density is finite. Pre-existing in 0.83.0
  (`R/families-cdf.R` unchanged). LOW because only a far start reaches
  it: from the default start the censored and truncated fits end at
  log shapes 1.6 and 5.2, and the uncensored poisson-limit stops of
  this round stay below 24.6; it is a loud error, not a silent value.
  Now the only negbinomial path that fails at a large shape
  (`dev/reviews/nbrobust-review-cens.R` and `-cdfnan.R`, logs
  `nbrobust-review-cens-a.log`, `nbrobust-review-cdfnan-lib.log`;
  review finding 4). Owner: the CDF code in `R/families-cdf.R`.
  CLOSED (2026-12-30): not reproduced on log shapes 35 to 45; NaN only from
  about 710, where exp() overflows.
- **LOW. `nb_rising()` stops on an NA count.** `nb_lpmf(c(1, NA, 3), 0,
  0)` errors "missing value where TRUE/FALSE needed" (`max(short, 1)`
  is NA), where `dnbinom_robust()` returned NA for that row. No package
  path hands it an NA (plain NA rows are dropped, `mi()` is refused,
  hmm() masks a placeholder; `dev/reviews/nbrobust-review-na.R`, logs
  `nbrobust-review-na-{base,lib}.log`), but a custom family that wraps
  a core lpdf could. Fix: `max(short, 1, na.rm = TRUE)` and leave the
  NA row NA. Owner: `R/families.R`.
  CLOSED (2026-12-30): NA on that row; `lgamma_count_shift()` had the same
  fault.
### From lane squant

Record: `dev/squant-findings.md`.

- **MEDIUM. A parametric bootstrap is not a calibrated interval for
  quantile regression.** `?asym_laplace` ("Quantile regression
  inference") says to use `frm_bootstrap()` "for intervals you can
  defend", and lane alapse's refusal lists it first. `frm_bootstrap()`
  draws from the fitted family, so it gives the working likelihood's
  variance. On `y = 1 + 2 x + N(0, 1)`, 400 rows, quantile 0.9
  (rellib-r22, `dev/squant-boot-ald.R`, seeds 20261117 to 20261119, 200
  draws) the slope's bootstrap SE was 0.1062, 0.1254 and 0.1116, with
  38, 47 and 39 of 200 refits converged, against a Monte Carlo sd of
  rq()'s slope of 0.2977 over 300 data sets (`dev/squant-se.R`).
  `quantile_elf()` measures the same (0.39 to 0.44 of its Monte Carlo
  sd). A row (case) bootstrap is a calibrated route; for
  `quantile_elf()` the sandwich `vcov_cluster(fit, ~ row, "CR0")` is
  (0.97 to 1.01 of the Monte Carlo sd at 400 rows, smoothing 0.25).
  CLOSED (2026-12-30) as documented: the help page gives the coverages
  (parametric 0.54 to 0.84, rows 0.94 to 0.97) and a recipe that refits
  resampled rows. A row bootstrap in frm_bootstrap() is the user's decision.
- **MEDIUM. quantile_elf() with a group-level term can stop on a local
  maximum of its Laplace objective, silently.** At a small smoothing the
  objective profiled in log sd (the rest re-optimized) is a sawtooth
  with several local maxima: the log determinant of the inner Hessian
  jumps by up to `1 / (4 lambda sigma^2)` per row as a group's mode
  crosses a data point. On 5449's designs (`dev/squant-re.R`, a
  10-point profile) at least 7, 2, 1 and 0 of 50 fits at smoothing 0.1,
  0.25, 0.5 and 1 stopped at code 0 with no warning below a higher
  point; these counts are lower bounds. On g4, quantile 0.9, seed 10
  the review's finer profile (`dev/reviews/squant-review-re.R`) was
  1.764 higher at smoothing 0.25 and 3.420 higher at 0.1 (offsets -0.75
  to +0.25 read -2.165, +0.136, +3.420, 0, -3.801), and `nlminb` from
  there reached -142.0713 and -142.8796 against the fits' -143.8349 and
  -146.2993. Documented in `?quantile_elf` ("Group-level terms":
  smoothing 1 and quadrature); no check flags it.
  CLOSED in the round of 2026-11-22 (lane aldglobal): cause measured (the Laplace approximation itself); frmtmb_laplace_sawtooth warns, silent short 10, 3, 1 to 3, 1, 1 of 50 (code 1 when warned); rest refiled.
- **MEDIUM (pre-existing; owner: OSA residuals).
  `residuals(type = "osa")` errors on a right-censored fit.** On
  `y | cens(ci) ~ x`, 300 rows right censored at 3.5 (seed 601,
  `dev/reviews/squant-review-osa.R`), `residuals(fit, type = "osa")`
  stops with "residuals(type = \"osa\", osa_method =
  \"oneStepGeneric\") failed in oneStepPredict(): Not compatible with
  requested type: [type=S4; target=double]" for `asym_laplace()` and
  `student()` on rellib-r22 (`squant-review-osa-base.txt`) and for
  those and `quantile_elf()` on lane squant's build
  (`squant-review-osa-lane.txt`); `gaussian()` returns 300 rows with 26
  NA. `frm_compat("asym_laplace", "cens()")` says "works ...
  one-step-ahead residuals cover the uncensored rows only": a loud error
  against a documented "works".
  CLOSED (2026-12-29): a censored continuous response takes
  osa_method = "cdf" like every other response of a core family with a
  CDF. It matches the closed form to 2e-13 on gaussian() and lognormal(),
  and the old route to 7e-12 where that ran and there is no group term;
  with (1 | g) the two differ by up to 0.011. test-osa-cdf.R.
- **LOW. quantile_elf() is not in the per-family lists of autoscale
  and gp starts.** `predictor_unit_families` (R/autoscale.R) and the
  response-scale list of R/gp-start.R do not name it, as they do not
  name huber(). Its fits in this round were measured without them. (The
  compat vocabulary names it since the round's fix 1.)
  CLOSED in the round of 2026-12-05 (lane aldglobal2): added to both lists; at y x 1e3, 2 of 40 short and 16 warned before, 0 and 0 after.
- **LOW. `frmtmb_control(optCtrl = list(rel.tol = 1e-14))` does not
  move a stop.** On `dev/squant-qgam.R`'s parametric fits at lsig -2,
  frm stopped with a coefficient score of 7e-4 to 9e-4 where qgam's is
  1e-8 (log-likelihoods 5e-9 apart); the tighter `rel.tol` returned the
  same estimates bit for bit with code 1.
  CLOSED in the round of 2026-12-05 (lane aldglobal2): the option reaches nlminb, which stops at the same iterate with "singular convergence (7)" (its sing.tol follows rel.tol); not a frmtmb defect.
- **LOW (pre-existing; owner: the SE check or convergence). `cs(1 + x
  | g)` with the correlation at its limit warns where `(1 + x | g)`
  gets the boundary message.** On the same data (seed 20261117, 400
  rows, `dev/reviews/squant-short-compat2.R` (a)), `(1 + x | g)` ends at
  code 1 with "Boundary (singular) fit: cor_g__Intercept__x is at the
  limit of its range" under gaussian(), student() and
  quantile_elf(smoothing = 1), and no warning. `cs(1 + x | g)` reaches
  the same logLik (-601.6429, -595.8681, -595.8993) but warns: under
  gaussian() "Large maximum absolute gradient at the optimum (0.0789 at
  theta_1)" at code 0; under student() and quantile_elf() also
  "false convergence (8)" (gradients 0.0227 and 0.0425)
  (`dev/reviews/squant-short-compat2.txt`). On data with a slope sd of
  1.5 both structures fit at code 0 with no condition, 20 of 20 (5
  seeds, quantiles 0.5 and 0.9, part (b)).
  CLOSED (2026-12-29): the density of `cs()` no longer loses its digits at
  the limit. Under gaussian(), student() and quantile_elf() both terms give
  the boundary message, no warning and the same standard errors; student()
  had lost the slope's.
### From lane drawdir

Record: `dev/drawdir-findings.md`.

- **LOW. A weakness spread over many directions is still not
  flagged.** Of the 7 mixture fits with 10 or 20 noise covariates in
  both components that the summed check's ratio silenced (the item
  "the draw check's ratio rule misses a weak direction diluted"), the
  per-direction reading fires on 4 (poisson seeds 25, 26, 36, 39 at
  K = 20). Seeds 13 (K 20), 20 (K 10) and 36 (K 10) stay silent, with
  predict()'s mean 29.0, 18.3 and 19.7 Monte Carlo SEs from fitted():
  their largest direction excess at 2 standard deviations is 3.8, 2.2
  and 5.0, under the threshold of 6 and inside the gaussian GLMMs'
  range (up to 5.6). The second component's coefficients are all
  weakly identified, each direction only a little off the normal law. A
  reading of a subspace (the second component's block) might see it;
  neither a single direction nor the summed median can without firing
  on GLMMs or on the K designs (`dev/drawdir-repro.R`,
  `dev/drawdir-v-partR.txt`). Silence is not shown to cost accuracy:
  with the reweighting forced on, the predictive means' error against
  the truth goes 0.4665 to 0.4062 (seed 13 K 20), 0.2621 to 0.2829
  (seed 20 K 10) and 0.2201 to 0.2667 (seed 36 K 10), worse on 2 of 3,
  with the k > 0.7 warning on all three; and a z far from 0 is no mark
  of a wrong law here (unfired fits read z up to 27.9).
- **LOW. The per-direction reading is not capped.** It costs 2p
  objective evaluations once per fit and a 2p x p matrix of deviates:
  5.9 s on a poisson GLMM with 62 parameters and 2000 levels (first
  predict() 10.1 s), 4.8 s on a GLM with 1001 coefficients
  (`dev/drawdir-cost.R`). At p = 5000 the deviates alone are 400 MB.
  No cap was built (a cap on p loses the reading where dilution is
  worst); the side law's first-call cost (4924) is the same question.
- **LOW. The k > 0.7 warning depends on `ndraws`.** The Pareto k is
  read from the call's own draws, so whether a fired fit warns or only
  gets the once-per-fit message depends on how many draws the caller
  asks for: of the review's 8 random-slope fires, 4 warned at 200 draws
  and 8 at 20000 (slpw:12 k 0.56 at 200, 0.80 at 20000;
  `dev/reviews/2026-11-17-drawdir.md` section 6). The same holds on the
  summed check's path since 0.83.0.
  CLOSED in the round of 2026-11-30 (lane drawlaw): the Pareto k is read once, on the first 4000 proposals of the pool (draw_pool()), so ndraws does not move it; over pool seeds its sd is 0.08 to 0.14; the random-slope fires are narrowed, not reweighted (dev/drawlaw-findings.md section 3)
- **LOW. The deviates' product is formed twice at large p.**
  `draw_check_dirs()` forms `crossprod(L, Z)` (through
  `draw_edge_apply()` or directly) and `draw_logratio()` forms it again
  as `X`. At p = 1001, Rprof gives `crossprod` 1.17 s of the reading's
  1.80 s (`qr.qty` 0.37 s, `qr` 0.13 s; the review's
  `dev/reviews/drawdir-review-cost.R`). Passing the product in would
  halve the largest part.
  CLOSED in the round of 2026-11-30 (lane drawlaw): the product is formed once for both sides of each direction, and the QR is gone (an identity); p 1001 2.95 s to 0.63 s, p 2001 38.07 s to 7.82 s (dev/drawlaw-findings.md section 3)
- **MEDIUM. A variance component's too-wide far tail is said, not
  mended.** Where only variance components' directions fire the
  per-direction reading, predict() now warns and keeps the normal
  law's draws (user decision of 2026-11-17, option b). The defect is
  real: on random-slope fits with a weakly identified slope sd and
  correlation, the normal law's 98% new-level interval was 1.36 to 2.04
  times the known-parameter law's (S0.1 seeds 14, 16, 24, S0.2 seed 8)
  and 1.43 and 1.67 times a brms-prior posterior's (seeds 14, 16), its
  90% interval 0.99 and 1.07 times; on slpw:12 the normal new-level
  w90 was 19471 against the posterior's 120. Reweighting overshot (90%
  width 0.89 of the posterior's; in-sample error worse on 10 of 12
  fires) because the likelihood is flat toward a variance of 0. Option
  (c): narrow the variance component's steep side through the side
  law along the firing direction instead (the side law already narrows
  a slice that falls by 2 within 1 conditional sd; here the direction
  falls 8 or more at 2 marginal sds while the slice does not), and
  check the new-level 90% and 98% widths against the posterior on the
  review's fits (`dev/reviews/drawdir-review-fires.txt`,
  `dev/reviews/drawdir-review-mcmc.txt`, `dev/drawdir-fires12.txt`).
  CLOSED in the round of 2026-11-30 (lane drawlaw): option (c) built, each firing direction's steep side narrowed in turn (draw_dir_law()); 98% width 1.21-1.68 to 0.97-1.06 of brms 2.23.0's on the S fits, 90% 0.95-1.00 (dev/drawlaw-findings.md section 1)
- **LOW. On a mixed fire the message names the wrong direction.** Where
  both a variance component's direction and another one fire, the
  draws are reweighted (the other one decides), but the message and
  the Pareto warning name the direction with the largest excess. On
  slpw:12 that is `theta_3` (202.7, a variance component) while
  `-sigma_(Intercept)` (48.0, `betad`) is what made the draws reweight,
  so the message reads as contradicting `?predict.frmtmb_fit`, which
  says a variance component's fire is not reweighted
  (`dev/reviews/drawdir-short.md` section 2). Name the largest
  non-variance direction when the draws are reweighted.
  CLOSED in the round of 2026-11-30 (lane drawlaw): the message names the largest direction that is not a variance component's where the draws are reweighted (dev/drawlaw-findings.md section 4)
- **LOW. A direction non-finite at 1, 0.75 and 0.5 of its distance is
  left unread.** `draw_check_dirs()` reads a non-finite end again at
  `draw_dir_back` and leaves the direction unread if none is finite. A
  hard wall within half the distance (the objective failing because
  the data rule the point out) then goes unreported. Not a regression:
  0.83.0 had no reading, and the first build read every non-finite end
  as a wall, also where the direction was flatter than the law.
- **LOW. predict() raises the draw-law warning before it refuses an
  unrouted new level.** On a `(1 + x | gr(g, by = f))` fit whose
  by-level correlation fires the per-direction reading,
  `predict(newdata = <new level>)` without `allow_new_levels` gives
  the `frmtmb_draw_wide_tail` warning and then the refusal "New levels
  in grouping factor `g`" (`tests/testthat/test-gr-by.R`, the refusal
  test). The draw law is read before new data are routed (0.83.0's
  order); routing first would refuse without the warning.
  CLOSED in the round of 2026-11-30 (lane drawlaw): new data are routed at the estimates before the draw law is read (predict_route_check()); test-gr-by.R asserts no warning (dev/drawlaw-findings.md section 4)
### From lane ordstarts

- **MEDIUM. The jittered starts of an ordinal mixture rank a point as
  proper that the degenerate check or the standard-error check then
  warns about, under today's default too.** `mixture_starts_pick()`
  lets a proper default give way only to a proper point, so that no fit
  the fit-end check passes gains its warning. But
  `mixture_ord_start_class()` reads the sharpening, the run-off and the
  collapse, and not the threshold standard-error test
  (`mixture_ord_thres_se()` above `mixture_ord_se_cut`) that 0.83.0
  added to `mixture_ord_degenerate_check()`.
  - Today's default (10 starts, no random effects): 3 of 120 fits
    moved from a proper point without the degenerate warning to a
    higher one with it (cum_sratio n = 1000 seeds 13 and 34, n = 300
    seed 28 of `mk(seed, n, mix = TRUE)` with `y ~ x + z`; largest
    threshold standard error 2.2 to 2705, 12.0 to 2853, 1.37 to 5190;
    `dev/reviews/ordstarts-review-nore.R`, review of 2026-11-17). The
    lane's own run of the same data (`dev/ordstarts-swap.R` with
    `re = none`, seeds 1 to 40) agrees: 2 of 40 at cum_sratio n = 1000,
    1 of 40 at n = 300, 0 on cum_cum.
  - With `(1 | g)` and `starts = 10`: 3 of 34 upward moves end at a
    point with the degenerate warning (threshold standard errors 493,
    5140, 7090). One is a clean instance (cum_sratio n = 1000 seed 24);
    at n = 300 the default of seed 24 already had a lost threshold and
    that of seed 33 a threshold standard error of 4014 that the deferred
    check hid (`dev/ordstarts-run.R`, `dev/ordstarts-findings.md`
    section 3).
  - 7 upward moves end at a point where the standard-error check loses
    a threshold ("Standard errors are not available ...
    tau_raw<k>_<j>": cum_cum slope n1000 seed 17, cum_sratio int n1000
    seed 9, cum_sratio int n300 seeds 4, 6, 14, 31, 40;
    `dev/ordstarts-sum3.R`). `mixture_ord_thres_se()` reads a lost
    threshold's covariance entry as an ordinary number (1.8 at n300
    seed 24), so a fix that reads only the cut would not see them.
  Fix: in `mixture_ord_start_class()`, count as flat a component whose
  threshold standard error is above the cut OR whose threshold the
  standard-error check lost; this needs the covariance at each candidate
  (cost not measured). Fix before any change to the default of 6136.
  Severity MEDIUM, not HIGH: the outcome is a worse fit, but never a
  silent one. Each of these points carries the degenerate warning or the
  lost-standard-error warning at the fit, so the user is told; what is
  wrong is that the starts traded a clean maximum for a warned point
  that the pick rule promises not to take.
  CLOSED in the round of 2026-11-16 (lane ordstarts): `mixture_ord_start_class()` counts a threshold standard error above the cut, or a lost threshold, as flat on the covariance built at each point; the review's 3 cases stay proper on 63 of 63 roundings (`dev/ordstarts-ulps.R rank`).
- **LOW. A fit made with `starts = n` passes the starts to every refit,
  and a warm-started refit without them is often short.** `refit()`,
  `frm_bootstrap()` and `influence()` reuse the fit's control, so each
  replicate or deletion runs n starts: on 4 n = 300 fits with
  `(1 | g)`, `influence(groups = "g")` took 3185.0 s with starts against
  52.3 s without (one fit 2308 s against 9.3 s). Without starts the
  warm-started refits miss higher maxima: bootstrap replicates of the
  default fit were below the same replicate with starts on 12 of 40
  (8 fits, `nsim = 5`); replicates warm-started from the starts' better
  point, without starts, were below the same replicate with starts on
  16 of 39; and deletion refits of the default fit on 47 of 80
  (`dev/ordstarts-paths.R`, `dev/ordstarts-findings.md` section 4). The
  `starts` help says replicates start from the chosen point and can end
  at a step function; it does not say that they are also short of
  better proper maxima this often, nor what an inherited `starts`
  costs. Docs, or a `starts` argument for the refit paths.
  CLOSED in the round of 2026-11-30 (lane ordmix): on docs only, not remeasured; the `starts` help now quotes the ordstarts lane's influence() cost (3185 s against 52 s) and short replicates (12 of 40, 47 of 80); no refit argument added.
- **LOW. How often an ordinal mixture with random effects defers the
  standard-error check, measured** (the open LOW item "The
  ordinal-mixture threshold standard-error test needs the fit-end
  covariance" said not measured): it waited on 148 of 313 default fits
  of `dev/ordstarts-run.R` (two families, `(1 | g)` and `(1 + x | g)`,
  n = 300 and 1000). On 6 of those 148 the threshold standard error of
  the forced covariance is above 100; 2 of the 6 warn anyway as step
  functions, so 4 are hidden at the fit (cum_sratio int n1000 seeds 2
  and 20, n300 seeds 33 and 38). `summary()` adds no warning on any of
  the 4, so they stay silent at threshold standard errors of 513, 2520,
  4010 and 4490 (`dev/ordstarts-sum3.R`, `dev/ordstarts-out/sum3.txt`).
  With `starts = 10` the check waited on 9 of 313, because the starts'
  evaluations count toward `se_check_at_fit()`; so on 3 of those 4 the
  starts arm gains the degenerate warning at the same logLik, without
  moving.
  CLOSED in the round of 2026-11-30 (lane ordmix): on 0.84.0 1 of the 4 still waits (cum_sratio int n300 seed 38, threshold SE 4495, silent); the degenerate check now runs again at the first standard-error use, and summary() names the threshold (dev/ordmix-r86-defer.R).
- **LOW. 7 of 320 ordinal mixtures with random effects stop with an
  error.** "The optimizer failed on this model ... NA/NaN gradient
  evaluation" on `dev/ordstarts-run.R` cum_cum int n300 seed 29, cum_cum
  slope n1000 seeds 12 and 23, cum_cum slope n300 seed 9, cum_sratio
  int n300 seed 10, cum_sratio slope n300 seeds 16 and 24. Not
  investigated (the lane measured the starts, which run after the
  default fit and so never ran on these).
  CLOSED in the round of 2026-11-30 (lane ordmix): the gap floor of 1e-300 had an infinite second log derivative, so the Laplace gradient was NaN at tied thresholds; the floor is 1e-60 (ord_gap_lo) and all 7 fits end with the degenerate warning (dev/ordmix-r86-nan3.R).
- **LOW. `(1 + x | g)` in an ordinal mixture stops at false convergence
  on most fits.** 138 of 160 default fits of `dev/ordstarts-run.R`
  (two families, n = 300 with 20 groups and n = 1000 with 50) end at
  code 1, with a maximum gradient of 1e5 to 1.8e8 on the four pilot
  seeds (`dev/ordstarts-out/pilot-c.tsv`). The convergence warning
  says so; the starts do not run on such a fit unless it is a step
  function. Not investigated.
  Cause measured (2026-12-30), with the entry on component-wise random
  slopes: the inner Hessian of a mixture is not bounded away from 0, so the
  Laplace term has a singularity the optimizer climbs. The log-likelihood
  reads 4 to 7 above an importance estimate at the same parameters. The fits
  warn of non-convergence. The remedy is another integral or a refusal.
  CLOSED (2026-12-30): refused, with every form of two or more coefficients
  for each level in one component. `(1 + x || g)` stopped on a spike on 5 of
  10 data sets, one coefficient on 2 to 4, and those fits say that they did
  not converge.
- **LOW. A step-function ending says nothing of the other component's
  lost thresholds.** `frm(bf(y ~ cs(x) + z), family = mixture(sratio(),
  acat()))` on the review sweep's cs_sr_acat seed 1 (the data of
  test-ordinal-mixture.R's "a threshold with no standard error is said
  so") ends at -399.3975, code 1, with component 1 a step function. The
  degenerate warning names component 1 only, and no warning names
  component 2's two thresholds, whose `fixef()` standard errors are NaN.
  0.83.0 reached this point with `starts = 0`; since the default runs no
  jittered starts it is the default ending, and the point -404.9916
  that 0.83.0's starts chose is flat to the fixed ranking (a lost
  threshold). `dev/ordstarts-f3.R`.
  CLOSED in the round of 2026-11-30 (lane ordmix): the degenerate warning leaves the standard-error list standing when a component it does not flag lost a threshold; that list now names tau_raw2_1 and tau_raw2_2 (dev/ordmix-r86-diag.R).
- **LOW. The swap's check costs four refits where it is kept.** A kept
  swap cost a median 7.1 times the fit with random effects, against 2.1
  to 4.1 times where it ran and was not kept (`dev/ordstarts-sum6.R`).
  The four jittered runs of `mixture_swap_settle()` are the measured
  check: one, two or three runs would have missed the one non-maximum
  of 46 (cum_sratio int n300 seed 40, `dev/ordstarts-refits.R`). The
  Hessian's smallest eigenvalue did not separate it (-1.8e-4 there,
  -1.0e-3 at a point that holds). On 23 kept swaps the review saw all
  92 jittered ends within 3.6e-8 of the swap's point (review of
  2026-11-18, item 5). A cheaper sound check is open; since the fix
  round the check keeps a climbing proper end instead of dropping the
  swap.
  Measured (2026-12-30): no cheaper sound check was found. Kept.
- **LOW. From four components the swap tries the pairwise swaps only,
  unmeasured.** At K = 3 the 3-cycles gave the best end on 7 of 20
  seeds (`dev/ordstarts-sum5.R`), so K = 3 tries all 5 assignments;
  K = 4 would be 23 refits, and no K = 4 design was fitted.
  Measured (2026-12-30): cumulative, sratio, acat and cratio, 4 classes, n =
  3000, 12 seeds. The six pairwise swaps improve 1 seed (2.32), all 23
  orders 1 more (1.11), for 3.4 times the time. Kept pairwise; the help
  states it.
  CLOSED (2026-12-31, user decision): pairwise stays.
- **LOW. A lost threshold makes a point flat to the ranking whatever
  the weights' scale.** The standard-error check's list of lost
  parameters depends on the scale of constant case weights (weights
  1/500 lost thresholds on a sound fit of test-ordinal-mixture.R), and
  `mixture_ord_start_class()` counts a lost threshold as flat, so such a
  fit takes no swap or start. Not measured on weighted fits.
  CLOSED in the round of 2026-11-16 (lane ordstarts): measured by the review of 2026-11-18 (weights 1/500 on cum_cum seed 3, n = 500); the ranking reads the lost list on the Hessian per unit of mean weight, and gains count per unit of mean weight; weights 1/1000, 1 and 10 return the same maximum (test-mixture-starts.R, test-ordinal-mixture.R).
- **LOW. Without random effects, fits of one family are short more
  often now.** With no jittered starts by default, `mixture(cumulative(),
  cumulative())` without random effects ended short of a better clean
  point in silence on 4 of 40 fits at n = 1000 (none before) and 1 of 40
  at n = 300, and its degenerate warning rose from 14 to 20 of 40 at
  n = 300 (step functions the starts left); the swap cannot help a
  mixture of one family. The user's decision (C0 + D) accepts it; the
  `starts` help names `starts = 10` (`dev/ordstarts-sum6.R`).
- **LOW. nlminb stops at another point when constant weights shrink the
  objective.** Older than this lane: the fit with `starts = 0` is
  0.83.0's to the last digit. cum_sratio without random effects, n =
  1000, seed 2: at weights 1/1000 the default ends 0.226 per unit of
  weight below the fit at weights 1, because plain `nlminb()` from the
  same swapped start stops at -1292.6624 per unit at 1/1000 and at
  -1292.4361 at 1, both "relative convergence (4)". On
  test-ordinal-mixture.R's weighted cum_cum data at weights 1/500, seed
  3 with `starts = 0` stops 0.0019 per unit lower with a lost threshold,
  and seed 8 stops at the weights-1 likelihood but at collapsed
  thresholds (the degenerate warning), where weights 1 give neither.
  The swap's keep rule counts gains per unit of
  weight since the build fix round; the optimizer's stopping rule does
  not (short check of 2026-11-18, `dev/reviews/ordstarts-short-p9.txt`,
  `-p10.txt`, `-p11.txt`).
  CLOSED in the round of 2026-11-30 (lane ordmix): the cause is general, nlminb's path moves with the objective's scale; below a mean positive weight of 1 the optimizer runs, the restart test and newton_polish() now count per unit of mean weight (above 1 nothing changes); at weights 1/1000 cum_sratio differs from weights 1 on 0 of 20 seeds, and both cum_cum cases at 1/500 end at the weights-1 point (dev/ordmix-r86-wsweep.R, -wcc.R).
- **LOW. Futile swaps on unconverged one-family fits with random
  effects.** On mixtures of one family with random effects, the
  objective test of `mixture_swap_distinct()` misses the label switch
  on 14 of 160 fits, all unconverged: the objective at the swapped start
  is not the fit's there, so a refit runs, at up to 1.72 times the fit,
  and is never kept; whether it runs flips with the inner start
  (`mixture_swap_inner()`). The returned fit does not change (short
  check of 2026-11-18; `dev/ordstarts-prof2.R` saw 4 such fits of 20).
  Not replayed (2026-12-30): cost only, as the returned fit does not change.

### From the 0.84.0 release review

- **LOW. The separated fit beside the gp() white-limit gate, measured.**
  gpselimit's LOW item above (a separated fit at a nonzero code leaves
  no convergence verdict for the gate) is reproduced: bernoulli
  `y ~ g + gp(x, k = 5)`,
  n 200, a field with length scale 0.7 on [0, 10], level "c" of `g` all
  1 (quasi-separation). On seeds 2 and 4 of 8 the fit ends at code 1 with
  `frmtmb_separation` and also the message `frmtmb_gp_basis` /
  `frmtmb_boundary_fit` ("The fitted field and its predictions hold");
  with `conv_classes` set to a convergence class the same call warns
  instead. Seeds 1, 5, 6 and 7 end at code 0, which is consistent.
  Through `ald_cens_sep()` (asym_laplace, every row `cens(right)`,
  `y ~ gp(x, k = 5)`, seeds 1 to 6) separation warned on 6 of 6 with no
  gp message, as the field does not reach its white limit; no case was
  found on that route. LOW: the separation warning already says the
  estimates do not exist (dev/reviews/2026-11-18-rel084.md, F4 a;
  dev/reviews/rel084-review-sepgp2.R, rel084-review-sepgp.R).
  CLOSED in the round of 2026-11-30 (lane gp): separation is recorded in
  conv_classes on either code, so the field gets the warning, not the
  boundary message (6 of 8 seeds had it, code 0 too)
- **MEDIUM. asym_laplace() with a binding bound on the quantile or sigma
  warns "may not have converged" on a correct fit.** With
  `set_prior(lb =, ub =)` holding the estimated quantile at its bound
  (data seed 8411, skewed errors, p 0.086606), the fit is inside its box
  and at the constrained maximum: logLik -126.55465857, equal to the
  fixed-quantile fit at that p, which is proved global. But it warns
  `frmtmb_conv_gradient` "Large maximum absolute gradient at the optimum
  (7.48 at x) ... may not have converged", the kink's one-sided gradient
  in the location that the exact finish otherwise explains; with a
  binding sigma box the fit also gets code 1 and `frmtmb_conv_code`. It
  never says `frmtmb_ald_local` or its advice on bounds. rellib-r22
  (0.83.0) gives the same classes: not a regression. Owner
  `R/ald-fixed.R`; candidate: on a binding bound, take the exact linear
  program finish at the bound value and warn `frmtmb_ald_local` with the
  bound advice (dev/reviews/2026-11-18-rel084.md, F4 b;
  dev/reviews/rel084-review-alapse.R, rel084-review-alapse2.R).
  CLOSED in the round of 2026-11-22 (lane aldglobal): a held bound is read at the bound (one-sided gradient checked); quantile box global inside it, sigma box local with frmtmb_ald_local.

## Filed at the 0.83.0 release (2026-11-13)

### From lane ci082

- **LOW. Under `check_se = "ignore"` nlminb's code at a supremum decides
  the convergence warning** (dev/ci082-findings.md, item 3). A
  negbinomial fit to poisson data (seed 2 of `test-se-limit.R`) stops
  with "relative convergence (4)" or "false convergence (8)" by
  rounding: code 8 on 2 of 20 ulp perturbations on the reference BLAS
  and 2 of 20 under OpenBLAS 0.3.26. Under "warning" both read as the
  limit (a message). Under "ignore" the code-4 stop is silent and the
  code-8 stop warns "Optimizer did not report convergence", because the
  check that reads a code-8 stop as a boundary is the one "ignore" turns
  off (documented in `se_boundary_stop()`, pinned by `test-se-conv.R`).
  A user decision: keep it, or let "ignore" still ask the boundary
  question for a stop with a nonzero code, at the cost of the SE
  analysis on those fits only.
- **MEDIUM. A negbinomial fit at its poisson limit can end with a false
  "Large maximum absolute gradient" warning in place of the limit
  message** (dev/ci082-findings.md, item 3). The same data as above,
  x scaled by `1 + 30e-15`, under OpenBLAS 0.3.26 with
  `OPENBLAS_CORETYPE=Sandybridge`: code 0 at log shape 24.48, gradient
  0.00504 in the shape, "one Newton step ... would still gain 0.158",
  no limit message, under check_se "warning" and "ignore" alike. The
  log-likelihood there is 3.6e-11 below the poisson maximum, so no step
  can gain 0.158: the gradient is the noise of TMB's `dnbinom_robust()`
  derivative at a large size (`dev/upstream-bugs.md`, RTMB-4; exact
  derivative 3.6e-11). On the reference BLAS the same data stop at
  15.21 with the limit message. Fix candidates: a stable negbinomial
  density (RTMB-6's `lgamma_shift_diff()`), or a gradient verdict that
  measures the Newton step's gain with the objective instead of
  predicting it.
  CLOSED in the round of 2026-11-16 (lane nbrobust): nb_lpmf(), an exact shape
  derivative; no gradient warning on 252 fits; test-numerical-robustness.R.
### From lane selimit2

Lane record: `dev/selimit2-findings.md`.

- **LOW. The non-local test of a limit direction reads fitted()'s mean
  only.** jc_limit_extrap() moves a limit direction over its level range
  on the route of fitted()'s expected response (predict_mean_se()). The
  other routes that call jc_nonest() (frm_linpred() on the response
  scale, a dpar through fitted(dpar =), hypothesis(), conditional
  effects, the category probabilities, the draws of predict()) keep the
  derivative at the estimate. Where such a route reads a limit
  direction beside parameters that keep their standard errors, a row
  far outside the data can keep a finite one; not measured route by
  route. Each route needs its quantity as a function of the moved
  predictor.
  CLOSED in the round of 2026-12-05 (lane seremeas): fixed for frm_linpred() (fitted(dpar =), conditional_effects() through it) and hypothesis(); predict()'s draws filed; test-se-limit.R.
- **LOW. A joint end is found only where both sides are level two units
  out.** se_limit_joint_dir() asks that, so that a weak interior
  maximum far along a collinear pair (test-se-tier.R, standard errors of
  7135) is not called an end. A joint run that stopped closer in (a
  predictor at -12 rather than -22) keeps 0.82.0's "flat".
- **LOW. A hurdle probability's two ends get different words.** With
  `hu ~ f` and level b free of zeros, hu_b runs to 0 under the quiet
  family-limit message ("drops that part of the model"), while hu sent
  to 1 on a level all zero is a one-sided separation with a warning.
  For a hurdle both are the bernoulli of zero against nonzero, so both
  are a quasi-separation of that level's rows; zi toward 0 is the
  family's limit (no excess zeros) and is not (review of lane selimit2,
  item 2).
- **LOW. se_limit_ranges() reads `obj$fn`.** Under one-block
  quadrature that is the frozen tape; lane quadseam2's se_probe_fn()
  (not in this tree) is the probe se_edge_limit() takes there. The
  level ranges measured on quadseam2's runoff fits agree, and differ
  only past the range (review of lane selimit2, item 7). Use it at the
  merge.
  CLOSED in the round of 2026-11-22 (lane quadanchor): se_limit_ranges() reads se_probe_fn(); test-quad-anchor.R.
- **HIGH. A whitened REML fit above joint_root_max has no prediction
  standard errors.** Above `options(frmtmb.joint_root_max)` (4000 joint
  parameters) joint_cov_white_inner() forms no dense factor. Through the
  round of 2026-11-13 the natural-coordinate inverse ran there and was
  silently wrong: REML, degree-7 raw polynomial, `(1 | g)` with 4500
  groups of 2 rows (4510 joint parameters), sd lost "boundary", fitted()
  at x = 1, 1.5, 2 gave 0, 0.006780297, 0 against the conditional
  0.026547773 0.006987372 0.024168042 (seed 2), and 0.028095623
  0.007124937 0.027467583 against 0.026203606 0.006970559 0.025911831
  (seed 3), the same on rellib-r21
  (`dev/reviews/selimit2-short-3370ref.R`). Now those rows are NaN with
  a warning. The exact fix: `a' Qrr^-1 a` for the predicted rows from
  the sparse Cholesky of `Qg[r, r]` (solve with `M' a`, `M` the
  whitener on the beta rows, no dense factor), plus `J Vf J'` through
  `Jg` by solves. Seed 1 (sd not lost, the whole-joint route, not
  joint_cov_repair()) reads 0.023272941 against a conditional lower
  bound of 0.024359899 (4.5 percent low) on both builds: sdr_unwhiten()
  forms no factor above the constant joint_root_max either.
  CLOSED in the round of 2026-11-16 (lane sparsese): above the limit the
  joint covariance is read by sparse solves in the design's coordinates
  (jcs_joint_cov(), joint_root_rows()); seeds 2 and 3 within 3.3e-9 of
  the exact SEs, seed 1 equal to the dense route to 1e-11, vcov() too.
- **MEDIUM. A mixing weight's end is not certified.** The far check of
  se_limit_joint_cert() for `theta` neither holds nor saturates the rows
  it moves by less than 1e-3 of the largest move, and 0.82.0's
  single-coefficient rule has no certificate at all: two gaussians 16
  sd apart with a reversed pair 1e-8 apart in z get "theta1_z (at
  -821.2, toward -Inf): the data separate the rows ... the maximum
  likelihood estimate does not exist" on rellib-r21 and on this lane,
  while theta times 1e4 raises the objective by 0.082 and times 1e6 by
  43 (a finite MLE; `dev/reviews/selimit2-short-theta.R <arm> 1e-8`).
  Certify a mixing weight's end, single or joint, by holding the rows it
  moves by less than `se_sep_move` and checking each row's side, as for
  the mean families.
  LOWERED to LOW (2026-12-29): with the reversed pair 1e-2, 1e-4 or 1e-6
  apart the fit is finite, code 0 and quiet. Only the 1e-8 pair still reads
  as separated, a gap of 5e-9 of the range of z.
- **MEDIUM. asym_laplace() has no Hessian standard error by design**
  (items 3389 and 3575). Every fit measured (dev/cdfs-dbg14.R's data,
  gaussian data, a fixed quantile, zero_inflated_asym_laplace) stops
  with every parameter "nocurv", code 8 or a gradient of 0.13 to 2.8,
  and the false-convergence and gradient warnings, which describe a
  stop short of a maximum (`dev/selimit2-asym.R`). The log density is
  piecewise linear in the location, so its curvature is 0 almost
  everywhere and the MLE is the quantile regression's. A user decision:
  refuse the Hessian SE by name at fit time with words that say why,
  or report a quantile-regression (sparsity) or sandwich covariance.
  CLOSED in the round of 2026-11-16 (lane alapse): refused by name without random effects (class frmtmb_ald_no_se, every reader NaN with the reason); the fit is moved to the exact quantile regression solution (tied data included), proved a local maximum, and silent with code 0 only where proved the highest (a fixed quantile with constant sigma, or an estimated constant quantile searched); else it warns frmtmb_ald_local; dev/alapse-findings.md.
- **LOW. 3404's AD Hessian is not a drop-in for autoscale's
  optimHess().** autoscale_prefit_converged() and autoscale_fit_sound()
  (R/autoscale.R, lane slopescale's file, not edited) take optimHess()
  with its absolute step of 1e-3 in the fit's natural units. obj$he()
  exists only without random effects; a fit with them would need
  fit_outer_hessian()'s steps (outer_fd_steps()) instead. Their cutoffs
  (reciprocal condition 1e-4 on the coefficient block, 1e-8 on the
  whole) were measured on optimHess() matrices (dev/predfix-p2-prefit.R)
  and would need remeasuring; which start autoscale keeps would change.
### From lane quadseam2

- **MEDIUM. The one-block rule's anchor error is the integrator's
  tolerance, not its calibration** (item 4846). A tape whose integrand
  has its exact Laplace mode and scale, so that TMB's `dx = 1`
  differences and `ytol` cannot matter, has a worst log-likelihood error
  of 1.19e-3 on the 120 fits of 4846, against 1.06e-3 for TMB's own
  calibration; better by more than 1e-6 on 29, worse on 21
  (dev/quadseam2-white.R). TMBad's `integrate()` stops at `reltol =
  abstol = 1e-4` per integral, and neither those nor `dx` and `ytol`
  reach it from an RTMB spec (upstream TMB-7), so route (b) is closed.
  What remains is route (a): a Gauss-Hermite rule on the tape with
  enough nodes, as the nested route writes it. Size L.
  Cause (2026-12-30): TMBad's fixed tolerance of 1e-4 per integral, which
  RTMB does not expose. A 41-point trapezoid on the Laplace scale is at
  worst 2.0e-5 off. Replacing the rule is a large item: the route also
  serves t blocks, several responses, nonlinear bodies and cs().

- **MEDIUM. Under OpenBLAS the rule's stationary escape can fail where it
  succeeds under the reference BLAS** (0.82.0 as well). Two skew normals
  with `(1 | g)` and `quadrature = TRUE`, alpha started at 0
  (dev/reviews/quadseam2-review-esc2.R, SYMSMALL seed 1 and WEAK seed 4):
  under the reference BLAS the rule's escape gains 2.29 and 1.45 and
  alpha runs toward its end; under OpenBLAS 0.3.26 with LAPACK
  (`OPENBLAS_CORETYPE=Haswell`) both of its restarts come back to alpha
  1e-15, and the fit stops 2.29 and 1.45 below, with only the
  "flat" standard-error warning. Identical on rellib-r21 and the lane
  (dev/quadseam2-symsmall.R, dev/quadseam2-log/fr-esc2-ob-*.txt). The
  maximum is at alpha -> infinity (the half-normal limit); the restarts
  run on the rule frozen at alpha = 0, as item 828's did before
  `quad_fit()` escaped on the Laplace objective first (inferred, not
  isolated). Related, LOW: on test-quad-escape-record.R's ALPHAX fit,
  OpenBLAS also calls (Intercept) and x flat beside the run-off alphas,
  where the reference BLAS keeps their standard errors.
  CLOSED in the round of 2026-11-16 (lane quadesc): the restarts raised
  (gradient NaN on the run-off) and were dropped; an abandoned restart
  now keeps its last finite-gradient point. The LOW is refiled.
### From lane slopescale

- **HIGH. The default never engages on a poorly centered random-slope
  column, which stalls silently** (review of lane slopescale, F1b;
  `dev/reviews/slopescale-review-uncentered3.R`, `.log`). x = c0 + s z,
  gaussian, 20 groups of 15, seeds 1 to 5, short against the fit on the
  centered, standardized column (the same model). A calendar year as a
  slope (x = 2000 + 3 z, sd 3): 10 of 10 fits short (5 with
  `y ~ 1 + (1 + x | g)`, 5 with `y ~ x + (1 + x | g)`), 7 of them
  silent, by 3.3 to 41.1 units. x = 5 + 0.1 z (sd 0.1, above the 0.05
  that engages the default): 8 of 10 short, 7 silent, by 3.1 to 15.3.
  x = 5 + z, x = 1 + 0.05 z and x = 0.5 + 0.02 z are not short.
  `autoscale = TRUE` is within 1.1e-8 on all 30 cases, so the plan is
  right and only the trigger misses them: what fails is a large ratio
  of root mean square to sd, not a small sd. 0.82.0 is the same (not a
  regression). Changing when the default engages is a user decision;
  the review recommends engaging on that ratio, calibrated as
  `autoscale_slope_sd` was. Calibrate it against indicator-times-
  near-constant designs too (short check of the review, 1c;
  `dev/reviews/slopescale-short-trigger.R`, `.log`): the default now
  engages on 30 of 30 of them where 0.82.0 did not (x is 0, or
  1 + 0.01 z; x in 0, 1, 1.01; x in 0, 0.3, 0.1 * 3, spread 3.6e-17,
  a rounding-decided branch). It is never worse (short at most
  4.95e-7, 0 warnings against 2 on 0.82.0), but it costs the pre-fit,
  1.59 to 1.68 times the `autoscale = FALSE` fit. The ratio of root
  mean square to sd is about 100 there, so a ratio trigger fires on
  them as well.
  CLOSED in the round of 2026-11-16 (lane slopetrig): the default also
  engages on a ratio of root mean square to sd above 2 over every row;
  the item's 18 short fits of 50 are 0 (dev/slopetrig-findings.md).
- **MEDIUM. A correlation run to its limit at a short stop is called a
  boundary** (dev/slopescale-findings.md). Under
  `autoscale = FALSE`, `y ~ 1 + (1 + x | g)` (gaussian, 20 groups of
  15, x spread 1e-4 or 1e-5) can move the slope's log sd to about the
  right size while the correlation parameter runs to 265 to 1349. The
  fit stops 2.5 to 6.1 log-likelihood units short (seeds 4 and 5 at
  1e-4, 1 and 2 at 1e-5; `dev/slopescale-verdict.R`), says
  "Boundary (singular) fit: cor_g__Intercept__x is at the limit of its
  range" and gives no warning, once with optimizer code 1.
  `se_edge_cor()` asks only that a move further out changes nothing; a
  move back toward 0 with the rest held would show the gain. The
  default `autoscale` rescales this slope, so only `autoscale = FALSE`
  reaches it.
  CLOSED in the round of 2026-11-16 (lane slopetrig): a correlation
  whose move back toward 0 gains is not at its edge; the 7 boundary
  messages are 0 and each such fit warns (dev/slopetrig-findings.md).
- **LOW. A gradient warning on a large fit with an sd near zero,
  pre-existing, not checked** (dev/slopescale-findings.md).
  `y ~ x + z + (1 + x + z | g)`, 1000 groups of 100, gaussian, seed 2
  (`dev/slopescale-gau1e5.R`), warns "Large maximum absolute gradient
  at the optimum (0.00372 at theta_6) ... may not have converged" on
  0.82.0 and after this lane alike, with the sd of `z` (true value 0)
  at log -6.51. Whether the fit is short, or the warning is wrong, was
  not measured against lme4.
### From lane nlstop2

- **MEDIUM. `bf(y ~ s(x1), sigma ~ s(x2))` stops short of the boundary
  at the sd of `s(x2)` on 3 of 20 seeds, silent.** The F11 design of
  `dev/nlstop2-f11.R` on 0.82.0, seeds 1 to 20: seeds 5, 8 and 14 stop at
  code 0 with no warning 0.532, 0.142 and 0.589 below the fit from the
  sd of `s(x2)` at exp(-10), log sd -0.40, -0.80 and 0.26; the other 17
  are at the best start. A start of that log sd alone at -10 reaches the
  higher value each time. The only test found is a refit per smooth sd,
  about one fit each (0.14 to 0.88 s here); no cheap test was found
  (lane nlstop's probes, `dev/nlstop-dbg1.R`, `-dbg2.R`). A user decision
  on that cost (lane nlstop2).
  CLOSED in the round of 2026-11-22 (lane smoothsd): smooth_sd_refit()
  reruns the optimizer from the stop with each smooth's log sd moved
  across its boundary; seeds 5, 8 and 14 reach the boundary maximum, at
  y * 1, 10 and 100 (dev/smoothsd-findings.md).
- **LOW. The weak-prior ridge stops of 5053 need `restarts = 0` or a
  custom optimizer.** `dev/nlstop2-ridgedbg.R`: the same stops given as
  `start` to the default optimizer (`restarts = 1`) end 3.0e-4, 1.6e-4,
  7.0e-4 and 6.9e-4 short, below `grad_tol`; with `restarts = 0`, psd
  1000 k 80 ends 2.0e-3 short at code 0 with no warning. Newton steps
  from the stop, on its Hessian held or retaken, lose 1.1e-6 to 1154 on
  every stop: straight steps leave the curved ridge, so no step-based
  check sees the gain that a run of the optimizer finds (lane nlstop2).
- **LOW. The pole restart reads only a denominator affine in one
  coefficient.** `EC50^h + x^h` and `1 + exp(b * x)` are not read, and a
  fit far from its band of poles is not restarted: binomial mm 22 of the
  fresh rows stops at the linear limit, -643.501398, where a start
  beyond the poles reaches -638.885255; it warns (standard errors)
  (lane nlstop2).
  CLOSED in the round of 2026-11-16 (lane nlband): `1 + exp(u)` and
  `EC50^h + x^h` (x >= 0) have no zero where the body is defined, so
  there is no wall to read (dev/nlband-5099.R); mm 22 is filed again.
- **LOW. 3359 (degree-8 raw polynomial with an active bound) still stops
  2644, 779 and 2373 short on 0.82.0**, seeds 1 to 3, code 0 with
  `frmtmb_ill_design` and the gradient warning (`dev/nlstop2-rerun.R
  3359`). Rerun only; the fix (a least-squares start with the bound
  coefficient held) is not made (lane nlstop2).
- **LOW, cost. n = 2e4 `y ~ s(x, k = 100) + (1 | g)` gaussian took 1656.6
  s** on 0.82.0 (`dev/nlstop2-rerun.R 2818`, one process beside about 13
  other lanes' work, so the machine's load is in the number). The fit is
  right (mgcv::gamm()'s ML logLik, -14964.054453). Not measured on a
  quiet machine or against `mgcv::gamm()`'s time (lane nlstop2).
- **HIGH. A fit clear of a band of poles is not looked at inside it, and
  stops 591 to 646 short in silence.** `a / (x + b)` with y = 1 / (x - 2)
  + N(0, 0.2), x ~ U(0, 4) without |x - 2| < 0.3, seeds 1 to 3: the
  default fit stops at b 0.386, 0.481, 0.371, logLik -543.82, -525.22,
  -589.07, code 0, no warning, no message, every denominator positive.
  From the start (1, -1.9) the fit reaches 47.73, 66.61, 57.33 at b
  -2.004, -2.011, -2.002, with the pole in the gap of the data. The pole
  restart starts only past the ends of the band, never inside it, and
  this fit is not near a wall, so it does not run. Pre-existing (0.82.0
  the same). Not fixed in the round of 2026-11-13
  (`dev/reviews/nlstop2-review-pole.R` section 8, log
  `dev/reviews/nlstop2-review-out/pole-after.txt`; review of lane nlstop2,
  F4).
  CLOSED in the round of 2026-11-16 (lane nlband): the escape also starts
  in the middle of each hole of the data (`nl_pole_holes()`), whether or
  not a band holds the fit; seeds 1 to 3 and 101 to 120 reach the fit
  from (1, -1.9) with `frmtmb_nl_pole_start` (dev/nlband-findings.md).
- **LOW. Cumulative `a * xp^b` seed 22 of the review's fresh rows stops
  1.03 short at code 0 with no warning**: -408.3803 against the best
  start's -407.3511 (`dev/nlstop2-accsum.R`, `accsum-after2.txt`). The
  body has no denominator, so the pole restart does not reach it; the
  same on 0.82.0 (lane nlstop2).
- **LOW. The Hill body on step data stops 1.8e-3 short at code 0 in
  silence.** `Emax * x^h / (EC50^h + x^h)`, the review's step data (n
  1000, seed 1, start (10, 5, 2)): the profile with h doubled and every
  other parameter optimized gains 1.76e-3, above `grad_tol`; with h times
  1.5 it loses 2.6e-3, times 4 0.147 (`dev/nlstop2-hilldbg.R`). The step
  limit (h to infinity) is lower, so no limit warning is right; the
  short stop is not warned (lane nlstop2).
### From lane priors2

- **MEDIUM. frm() cannot hold a bound on a centered intercept.** brms
  bounds class `Intercept` on its intercept for centered predictors, and
  frmtmb's `Intercept` density reads that intercept too, but frm()'s box
  is on the intercept at zero. Since the round of 2026-11-13 such a
  bound is refused (`centered_bound_refusal()`), and the same gap keeps
  a `uniform()` on a centered intercept unboxed: "NA/NaN gradient
  evaluation" (item 5019, `dev/priors2-bounds.R`, B7 and B10, on both
  builds). Fix route: a box on the centered coordinate, which
  `opt_center()` already builds for an ill-conditioned design, carried
  to every reader of the box (`fit_outer_box()`, `grad_bound_active()`,
  `bound_held_by_step()`, the SE check, profiles) as a linear
  constraint. frm_sample() needs the same.
  Decision (2026-12-30): brms bounds the intercept at the predictors' means,
  so the refusal reads the bound right. The choices are to keep it, to fit
  where the bound does not bind (about 60 lines), or the full linear
  constraint (about 20 readers).
  CLOSED (2026-12-31, user decision): the refusal stays.
- **LOW. summary() of a mixture gives its weights no standard error.**
  `theta1` and `theta2` print with `Est.Error`, `l-95% CI` and
  `u-95% CI` NA, where `vcov(full = TRUE)` has 0.184 for the log ratio
  (`dev/priors2-theta-se.R` on rellib-r21, two gaussian components,
  160 rows, seed 3). brms reports them. A delta-method interval on the
  softmax would close it.
  CLOSED in the round of 2026-12-05 (lane parity4): the weights' rows carry the delta-method SE and the logit-scale interval, fitted(dpar = "theta1")'s to 1e-6.
- **LOW. frm_simulate() draws from no dirichlet() prior.** A `simo`,
  `sbhaz` or `theta` row is now refused with a reason; a simplex of two
  weights used to stop with "No sampler for prior kind 'dirichlet'". A
  draw on the simplex carried to the entry's chart would serve all
  three.
  Read (2026-12-30): refused with a message that names `newparams`. Drawing
  it needs the table of one value per prior to change.
- **LOW. Callers that build their own box keep it closed at an end
  where the prior's density is 0 or infinite.** `open_end_flags()`
  marks such ends on the fit's own box; three callers pass a box of
  their own and so get no open-chart refit: `quad_settle()`'s
  trust-region rounds (`R/fit.R`, the `box` handed to `optimize_obj()`
  near line 2386), the rounds of a nested quadrature fit
  (`R/quadrature-nested.R:875`) and `mo_search()` (`R/fit.R` near line
  4917). Each starts from a converged point inside the box, so none is
  a regression against 0.82.0 (review of lane priors2, L3).
  CLOSED (2026-12-30): a failing case exists (gamma(0.5, 1), lb = 0, nested
  quadrature: a slope of 4.9e-324 at code 0 on 4 of 6 seeds). The three
  callers read the end flags now.
- **LOW. A maximum inside the slack of a bound is said to be held by
  it.** poisson("identity"), `y ~ 0 + x`, an exposure of 1e7 or 1e9 per
  row, `gamma(0.5, 1)` with `lb = 0`: the fit ends at its interior
  maximum, b* = 4.854e-10 (code 0), and warns "Standard errors are not
  available ... x: a bound holds it". The SE check reads a bound as
  active within `sqrt(.Machine$double.eps)` of it by position
  (`grad_bound_active()`), as the first open-end refusal did. The same
  warning comes with `lb = b*/1e4`, and 0.82.0 failed on these fits, so
  it is no regression (`dev/priors2-fix-probe.R`, case H). A slack
  relative to the parameter's own scale would close it.
  CLOSED (2026-12-30): a parameter off its bound whose Newton step does not
  reach the bound is not held by it. 36 of 36 fits have the exact standard
  error.
- **LOW. A bound outside (0, 1) through frmtmb's cauchit link becomes a
  box at 0.5.** The cauchit `linkfun` is `tan()`-based, so it returns
  finite values outside (0, 1), and `internal_bound()` takes them as
  bounds: `lb = -0.5` maps to b = 1.22465e-16 (`linkinv(b)` = 0.5),
  `ub = 1.5` to -1.22465e-16 (0.5), `ub = 2.5` to -2.44929e-16 (0.5)
  and `ub = 2` to 5.44375e+15 (1); `lb = -1` maps to -5.44375e+15
  (5.55112e-17). The same on 0.82.0. No `frm()` path reaches it today:
  no family takes `link = "cauchit"` on a bounded dpar
  (`zero_inflated_poisson(link_zi = "cauchit")` does not exist).
  Checking `v` against the inverse link's range before `linkfun` would
  close it (short review of lane priors2, re-check after fix round 2,
  `dev/reviews/priors2-short-r2b.R`).
  CLOSED (2026-12-30): -Inf below 0, and a bound above 1 is refused, as
  under the logit.
### From lane famend

- LOW. **A right-censored poisson under single-block quadrature still
  costs about 2 MB a row** (dev/famend-quadmem.R, the release review's
  construction at 1440 rows): 2773 MB and 33.4 s after the Horner upper
  sum of this round, against 3380 MB and 64.3 s before and 495 MB at
  0.72.0. The lower sum and the blend of `poisson_cdf_log()` remain,
  and the gamma, negative binomial and incomplete beta pairs keep
  their 140 to 226 times `ppois()`. The residue of the CDF-pair cost
  item of lane cdfs.
  Measured (2026-12-30): 25.1 s and 2.4 GB at 1440 rows with 228 censored,
  2.7 s uncensored. The cost is the pair of distribution functions.
  PARTLY DONE (2026-12-30): the 1440-row fit takes 14.3 s and 2536 MB (22.2
  s and 3470 MB before).
- LOW. **A caller's start where a prior's density is 0, with no bound,
  stops there at code 0 with the objective Inf** (dev/famend-probe-beta22.R,
  `beta(2, 2)` on a slope with `start = list(beta = c(1, 0))`), on
  0.82.0 and after this round alike, with only the gradient warning.
  With a bound the final-stop guard reports code 1; without one it
  does not. The start frmtmb chooses itself now moves inside the
  support (`prior_start_inside()`); a caller's is used as given.
  CLOSED (2026-12-30): code 1, with the warning.
- MEDIUM. **The GEV's tape log density is wrong far into its tails,
  past `|x|` near 1e16** (pre-existing, 0.82.0 and this round alike;
  `dev/reviews/famend-review-gevtail.R`): at `xi = -0.9`, `x = -1e19`
  the tape gives +1e19, a positive log density, against
  `evd::dgev()`'s -1.15e21; at `xi = 0.2`, `x = 1e17`, -1e17 against
  -225. `ad_min(x, m) = x - ad_pos(x - m)` and `ad_max()` cancel to 0
  once `|x|` passes 2^53, so `log1p_ratio()`'s clamp reads 0 and
  returns 1, and the cap of `exp_neg_capped()` reads `exp(0)`. A
  likelihood that rises without bound far off is a runaway an
  optimizer can follow. Owner: the GEV family (`R/families-extreme.R`)
  and the `ad_*` helpers (`R/families.R`).
  CLOSED in the round of 2026-11-30 (lane smallsilent): log1p_ratio() clamps
  with the exact ad_min_far(); 0 of 246 points off evd::dgev() (was 96).
- LOW. **A negbinomial fit at its poisson limit that stops at code 1
  gets the convergence warnings and no limit message** (owner: the SE
  check's limit rule). Under OpenBLAS 0.3.26 LAPACK, the
  `dev/nb2dm-rev-mirror.R` data of seed 4 with `x * (1 + 2e-15 * 9)`
  stop at log shape 24.19, code 1, "false convergence (8)" with a
  Newton gain of 0.00567, on the same flat ridge as the limit fits
  (logLik 6.3e-10 relative from `negbinomial2`'s, which gets the limit
  message); the other 20 roundings get the message
  (`dev/reviews/famend-review-nbpert.R`). The test accepts both endings.
  CLOSED in the round of 2026-11-16 (lane nbrobust): nb_lpmf(); 0 of 84 code 1
  on both BLAS (was 22), all with the message; test-family-fitend.R.
- LOW. **The GEV's tape log survivor at `xi` near 0 or below is `-Inf`
  with a `NaN` gradient far above the location** (pre-existing, 0.82.0
  and this round alike; `dev/reviews/famend-short-xi0.R`, mu 0.3, sigma
  `exp(-0.2)`, `xi` from -1e-4 to 1e-4): at `x` from 744.8 to 1e12
  scale units above the location, `lccdf` is `-Inf` with a `NaN`
  gradient and Hessian (588 rows), and at `x = 694.5` it is finite
  with a `NaN` gradient (1 row). The exact value there is about `-x`.
  On the tape, `log(-expm1(-exp_neg_capped(h)))` is `log(0)` once
  `exp(-h)` underflows; the reader's path has `log_surv_exp_neg()` for
  this, the tape does not. A right-censored row there makes the
  objective infinite. Owner: the GEV family (`R/families-extreme.R`).
  CLOSED in the round of 2026-11-30 (lane smallsilent): log_surv_exp_neg_ad(),
  switch at w = 600; value, gradient and Hessian finite on 590 to 710.
### From lane silent2

- **LOW. `print()` of a draws object lists the parameters in the stored
  order**: `print.frmtmb_draws()` read `x$draws`, whose template order
  pairs a `gp(by = )` term's `sdgp_` and `lscale_` columns by level
  (sdgp_gpxfa lscale_gpxfa sdgp_gpxfb lscale_gpxfb), where
  `variables()` lists brms's order (triage-082 part A, item 1915).
  CLOSED in the round of 2026-11-13 (lane silent2): `print()` reads
  `variables()` order; frmtmb.sample `test-brms-draws-order.R`.
- **MINOR. The extensions' floors outside a support, for an exact
  reader** (what remains of the 0.81.0 item "Floors outside a support
  that a reader still sees"). Kind S, where the exact value is `-Inf`
  and a switch on `exact_support()` would give it: frmtmb.eam's
  `lba_race_lpdf()` at a decision time <= 0 (lba and rdm),
  `gng_lpdf()`'s go rows at y <= ndt, the wiener `allow_unreachable`
  branch and the contaminant outside `crange`; frmtmb.survival's
  `sv_floor_pos`. Each needs `exact_support()` in the sampling API and
  a reader test of its own. Kind U, where the exact value is positive
  and below what the formula resolves, cannot be fixed by a switch:
  the lba and rdm densities and rdm's lcdf floored at 1e-300, gddm's
  grid floor, survival's caps and `sv_squeeze()`; nor can
  `log1m_exp_ad()`, whose floor meets an empty window and an
  unresolved one alike (`dev/silent2-findings.md`, item 5524).
- **LOW. The ordinal-mixture threshold standard-error test needs the
  fit-end covariance.** `mixture_ord_thres_se()` reads
  `se_fit_analysis()`, which a fit with random effects builds at the
  fit only when `se_check_at_fit()` says so; otherwise the degenerate
  check runs without it and a flat threshold passes until the first
  `summary()` (whose standard-error warning then names it). Building
  the covariance for those fits at the fit costs 1.31 and 1.36 times the
  fit (n = 1000, 50 groups, seeds 2 and 3; seed 1 builds it anyway;
  `dev/silent2-recost.R`), so it was not taken. Not measured how often
  an ordinal mixture with random effects defers.
  CLOSED in the round of 2026-11-30 (lane ordmix): with 5582; the threshold test of a waiting fit runs at the first standard-error use (fit_end_defer()); it waited on 92 of 313 default fits of dev/ordstarts-run.R on 0.84.0.
- **LOW. `anova()`'s same-data check does not read `cens()`.** The
  same y under `cens(c1)` and `cens(c2)` are likelihoods of different
  data and compare (review of 2026-11-13, `silent2-review-core.R`).
  CLOSED in the round of 2026-11-30 (lane smallsilent): cens() codes and ends
  and weights() refused by name; test-confint-anova.R.
- **LOW. The ordinal-mixture "collapsed" test still depends on the
  rounding path above 8 ulps** (what remains of 5167). Two thresholds
  1e-12 or 1e-8 apart, with the likelihood of a tie, pass silently where
  the tie and a twin within 8 ulps warn: on the 185 control fits the
  8-ulp band changed no verdict (13 collapsed before and after,
  `dev/silent2-ordcollapsed.R`). A continuous cut on the category's
  cover was measured by ordstart and calls passed fits flat; not built.
- **LOW. A flat direction on an ordinal mixture's `cs()` coefficient is
  not named by the degenerate check.** ordstart's cs_sr_acat seed 4
  (coefficient 325.5) passes it; the standard-error check reports "not
  available for 4 of 15 parameters" there, so the fit is not silent,
  but the message does not say the component is degenerate
  (`dev/silent2-out/ord-sweep-base.tsv`).
  Note from the round of 2026-11-30 (lane ordmix), still open: the instance moved on 0.84.0 (seed 4 now ends at -391.3687 with component 2 a step function, which the degenerate warning names; dev/ordmix-r86-diag.R), but the check did not change, and a flat cs() coefficient short of a step function was not constructed.
### From lane arspat2

- **LOW.** A registered residual term without a `margin` slot gets its
  `mi()` margin from one `whiten()` call per missing value
  (`autocor_seam_margin_cols()`), an `n x m` dense block on the tape.
  `fcor()` and `sar()` have the slot; a term from another package that
  lacks it pays `m` calls of its map per evaluation. Not measured beyond
  the toy term of test-autocor-seam.R (dev/arspat2-findings.md, item 1).
- **LOW.** TMB returns `NaN` from `obj$fn` when building a tape runs out
  of memory (`std::bad_alloc` in `MakeADHessObject2`, printed and
  swallowed), and `frm()` then reports "NA/NaN gradient evaluation" with
  no hint at memory. The `mi()` margin route no longer builds a dense
  inner Hessian in the missing values (peak 2.24 GB at n = 1000,
  m = 200), so it no longer reaches this; any model with a large dense
  inner Hessian can (dev/reviews/arspat2-review-nandiag.R).
- **LOW.** Backlog 4483 (`car()`'s rho flat on its logit, not brms's
  `(flat)` on (0, 1)) needs no new seam slot: car's `natural` slot gives
  `theta_2` type `"prop"` with a unit gradient. The rule "a covariance
  position no class reaches, whose natural row is `prop` with a unit
  gradient, takes `logistic(0, 1)` among `frm_sample()`'s defaults and
  under `prior = "flat"`" closes it. Every line it touches names class
  `"theta"` (`default_prior()`'s `add("theta", coef = )`,
  frmtmb.sample's `default_priors_for()`), which lane priors2 renames in
  this round; do it on the renamed class (dev/arspat2-findings.md,
  item 3).
- **LOW.** Backlog 5256's scope, measured: brms 2.23.0 takes a `cov =
  FALSE` ARMA beside `sar()` (both types) and `fcor()` only, and refuses
  it beside `cosy()`, `unstr()` ("Can only model one time-series term")
  and `ma(cov = TRUE)` (dev/arspat2-out/brms-probe.txt). So the second
  residual slot holds a registered term beside a `cov = FALSE` ARMA. The
  objective's shift loop would read it as is; `fitted()` (the lag SAR's
  `A^-1 (eta + shift)`), `simulate()` (the shift reads earlier draws of
  a joint draw), `predict(newdata =)`, `log_lik()`, priors, names, compat
  rows and the cluster sandwich all read `frame$autocor[[resp]]` as one
  term (33 `autocor_is_cond()` reads in 11 files).
### From lane refits

- **LOW: `y ~ x + w - w` is refused on data without `w`.** brms 2.23.0
  reads only the terms that stay: `standata(y ~ x + w - w)` on data
  without `w` gives the columns Intercept and x (`dev/refits-brms2.R`).
  frmtmb stops with "The model uses `w`, which is not a column of
  `data`". The dot form `y ~ . - w` was fixed in this round by
  expanding the dot without `w`; a formula that writes the column and
  removes it needs the model frame to read only the kept terms. Two
  more cases of the same class (review of 2026-11-13,
  `dev/reviews/2026-11-13-refits.md`, 1567): the FIRST fit of
  `y ~ . - w` (or `.^2 - w`) on data without `w` is refused, with R's
  `terms()` warning "'varlist' has changed ... should no longer
  happen!", where brms fits it (Intercept, x, z, o); and `y ~ . - q`
  with `q` not in the data stops with "invalid type (closure) for
  variable 'q'" (base R's `q()`), where brms fits it.
  CLOSED (2026-12-30): a variable that only a removed term names is not
  read, and its NA drops no row.
- **MEDIUM: an `influence()` deletion refit rebuilds a `gp()` term's
  scale from the kept rows.** `gp_max_dist()` (`R/frame.R`), and the
  center and boundary of the approximate `gp(x, k = )`, are computed
  from the data the frame is built on. Deleting the row at the largest
  `x` moves the distance scale from 2.928603 to 2.919538, and the
  deletion table equals a fresh fit on the n - 1 rows, so a `gp(x, k =
  )` deletion holds a change of basis: the class of defect this round
  fixed for `s()` with `smooth_map` (review of 2026-11-13, 3434).
  CLOSED in the round of 2026-11-30 (lane gp): influence() passes the fit's
  gp() scales (gp_map_of()); deletion table equals the zero-weight refit on
  the fit's scale exactly
- **LOW: after `refit()`, the `marginaleffects_modeldata` of a
  `cbind(Ya, Yb, Yc)` response holds the old raw columns.** `refit()`
  writes the new response into the frame's matrix column (`Y.a` ...
  in the attribute), but the raw variables `Ya`, `Yb`, `Yc`, which the
  attribute carries too, keep the original values (short check of
  2026-11-13, `dev/reviews/refits-short-3188.log`, R9). No estimate
  reads them, since predictions do not read the response.
  CLOSED (2026-12-30): larger than filed. drop1() and update() of a refit()
  read the first response (drop1() AIC 190.2 for 150.6).
- **LOW: `(0 + f || mm(g1, g2, cov = A))` is refused.** brms fits each
  column with its own sd over `A`, as it does for `gr(g, cov = A)`,
  which this round fits (`gr_known_split()`). The multi-membership
  route builds its own design (`mm_member_designs()`) and keeps lme4's
  split of the term, so a factor there has several columns in one
  piece and is refused.
  CLOSED (2026-12-30): one block per column, equal to the fit on numeric
  dummies.
- **MEDIUM: group-level `cs()` (the existing item "Group-level `cs()`")
  is larger than M.** brms 2.23.0 fits `(cs(1) | g)` on `sratio()`,
  `cratio()`, `acat()` and, with its warning, `cumulative()`: one
  random effect per threshold, correlated, added to `mucs[n, k]`
  (`dev/refits-brms.log`, F). It needs a design per threshold for a
  random-effect block in the objective, `fitted()`, `predict()`, the
  new-level draws, frmtmb.sample's `lp_Z()`, brms's names
  (`sd_g__Intercept[1]`) and the priors. Not started.
  CLOSED (2026-12-30): `(cs(x) | g)` fits in every ordinal family, one
  coefficient for each threshold. sratio() gives glmer()'s -971.128 on the
  equivalent stage-wise binary model. Refused with mm(), gr(by =), thres(gr
  =), importance sampling and quadrature.
### From lane parity2

- **LOW (pre-existing). `conditional_effects()` on `y ~ factor(kk) * x`
  with an integer `kk` stops** with R's "factor factor(kk) has new
  levels 1.0505..., ...": the grid reads `kk` as the numeric column and
  varies it (or holds it at its mean) where the model reads only its six
  levels. Same on rellib-r21. Reproducer: `set.seed(21); n <- 200; d <-
  data.frame(x = rnorm(n), kk = sample(1:6, n, TRUE)); d$y <- d$x +
  d$kk * 0.3 + rnorm(n)`, then `conditional_effects(frm(bf(y ~
  factor(kk) * x), family = gaussian(), data = d))`; `effects = "x:kk"`
  stops the same way. brms 2.23.0 fails too, at both calls ("New factor
  levels are not allowed. Levels allowed: '1', ..., '6'. Levels found:
  '3.915'", kk held at its mean; `dev/parity2-brms-factorkk.R`,
  `dev/parity2-out/factorkk.txt`). A better answer than brms's: grid a
  variable that the model reads only through `factor()` at its levels,
  or refuse it by name with "convert kk to a factor in the data".
  CLOSED (2026-12-30): the values are taken one by one, as for a factor
  column.
- **MEDIUM. `conditional_effects(band = "boot")` on a fit has no
  `sample_new_levels = "uncertainty"`**: it is refused by name, and the
  fit keeps `"gaussian"`. A replicate holds each level's conditional
  mode; lending it drops the level's conditional variance. To build it,
  lend the picked level's mode plus a draw from its conditional
  covariance at the replicate, as `fitted(sample_new_levels =
  "old_levels")` accounts for it, and remeasure against brms on
  strong-shrinkage data. Review of the round (F1), 30 groups of 2 rows,
  sd_g 1, sigma 2, data seed 100, band width at x = -1, 0, 1: brms
  2.23.0 "uncertainty" 4.096 3.963 3.922, "gaussian" 4.448 4.367 4.387;
  frmtmb.sample NUTS draws "uncertainty" 3.897 3.703 3.742; the fit's
  boot band (400) lending modes 2.903 2.815 2.787, its gaussian boot
  band 4.036 4.344 4.560, its Wald band 3.967 3.840 3.940
  (dev/reviews/2026-11-13-parity2.md).
  CLOSED (2026-12-30): the boot band takes sample_new_levels = "uncertainty"
  and "old_levels", and the Wald band "old_levels"; terms of one grouping
  factor lend one level.
- **MEDIUM (pre-existing). `conditional_effects(band = "boot",
  re_formula = NULL)` at an OBSERVED level omits the level's conditional
  variance**: the bootstrap of the level's mode is 55 to 61 percent as
  wide as the Wald band of the same fit, in silence, identical on
  0.82.0. On the 30-groups-of-2-rows data above (seed 100), boot 400,
  seed 2, at `conditions = data.frame(g = l)`: level 10 Wald 3.391 3.143
  3.169 against boot 2.077 1.727 1.807; level 3 Wald 3.524 3.327 3.389
  against boot 2.078 1.812 1.942 (dev/reviews/2026-11-13-parity2-short.md).
  CLOSED in the round of 2026-11-30 (lane smallsilent): each replicate redraws
  the term and adds its prediction error; 3.334 3.195 3.157 at level 10.
- **LOW. `conditional_effects()` of a fit refuses `sample_new_levels =
  "old_levels"` on the Wald band**, which could honor it by `fitted()`'s
  route: pick one seen level per call and evaluate at it.
  `fitted(sample_new_levels = "old_levels")` gives that level's fitted
  value and Est.Error (0.8650 0.8019 0.8084 at level 10, seed 7), equal
  on every digit to the Wald display at `conditions = data.frame(g =
  "10")`. Or let the refusal name `conditions = data.frame(<group> =
  <level>)` (dev/reviews/2026-11-13-parity2-short.md).
  CLOSED (2026-12-30): both bands take "old_levels".
- **LOW. `update(fit, bf(y ~ x2))` with a complete `bf()` replaces the
  model**, where brms pools the old parameter formulas into it (the half
  of 1560 not done in the round of 2026-11-13).
  CLOSED in the round of 2026-12-05 (lane parity4): already pooled on rellib-r27: update(fit, bf(y ~ x2)) keeps sigma_zz (dev/parity4-upd2.R); the triage read coef()'s list names mu, sigma.
- **LOW. `bf(y ~ x, sigma ~ z, sigma ~ w)` and `bf(f, sigma ~ w)` on an
  `f` that sets `sigma` are refused** ("Duplicated dpar formula"), where
  brms 2.23.0's `brmsformula()` keeps the later one with "Replacing
  initial definitions of parameters". A later `+ lf()` does that since
  this round (`bform_replace_pars()`); `bf_dots()` does not.
  CLOSED in the round of 2026-12-05 (lane parity4): a repeated parameter, one an nlf() body defines included, replaces the earlier one with brms 2.24.0's message, which names each replaced definition.
- **LOW. The rest of the latent residual bundle (5087, 5300)**: a
  corrected estimate and logLik (Laplace + C, `theta + shift`),
  `get_joint_cov()` on a new row's design, which reads `V` of the outer
  parameters alone, and M7. Only `err[k]` was done (dev/parity2-findings.md).
  Tried (2026-12-30): the correction makes the log-likelihood worse where it
  is large. Open.
- **LOW (decision). `frm(drop_unused_levels = FALSE)` drops the zero
  column of an unused factor level** (`fc` of `y ~ f`), where brms keeps it
  (K = 3, `b_fc` drawn from its prior, improper under brms's flat default).
  A coefficient of a zero column has no maximum likelihood estimate.
  Recommendation: keep the drop. dev/parity2-findings.md, item 5337.
  CLOSED (2026-12-30): the zero column stays dropped by decision, as ?frm
  states.
- **LOW. `conditional_effects()` leaves a factor-smooth's own grouping
  factor out of its default displays** (`s(x, g, bs = "fs")`), where
  brms's `get_all_effects()` lists `g` and `x:g`. frmtmb drops that term
  at the population level, so the display would draw one line per level
  of a term the curve does not read. Kept; recorded for the ledger.
  CLOSED in the round of 2026-12-05 (lane parity4): user decision 2026-12-05, match brms: the default displays are x, g, x:g, and each level reads its own curve, as brms 2.24.0's do.
- **LOW. The default displays of `mo()`, `me()` and `mi()` terms come
  in that order**, where brms lists its special terms in written order. The
  set is brms's; only the order of the list can differ when a formula
  mixes them.
  CLOSED (2026-12-30): brms's order on 6 formulas.
### From lane wcheck2

Record: `dev/wcheck2-findings.md`.

- **HIGH. asym_laplace's Laplace approximation has no maximum with a
  random effect in mu.** The log density is piecewise linear in mu, so
  with mu linear in the effects the data add no curvature: H = 1/sd^2,
  the term -1/2 log H cancels the normalizing constant of the effects'
  prior, and the approximation is `sum_g max_b (sum_i log f(y_i | b) -
  b^2 / (2 sd^2))`, which does not decrease in sd, even at exact inner
  modes. TMB's inner search does not find those modes either. The
  review's runs (`dev/reviews/wcheck2-review-al.R`, no weights, no
  censoring, `y ~ x + (1 | g)`, seeds 20261114 to 20261123, rellib-r21):

  | design | conv 0 of 10 fits | exact-mode Laplace sup minus fit logLik, median (max) | max TMB mode error | quadrature fits with no logLik |
  |---|---|---|---|---|
  | 80 rows, groups of 4 | 0 | 6.63 (11.10) | 0.622 | 8 of 10 |
  | 100 rows, groups of 10 | 0 | 2.90 (3.81) | 0.291 | 5 of 10 |
  | 80 rows, groups of 2 | 0 | 49.24 (63.29) | 2.06 | 4 of 10 |
  | 80 rows, groups of 4, ALD noise (p 0.3) | 0 | 5.35 (9.16) | 0.655 | 7 of 10 |

  At each fit the exact-mode approximation rose along log sd +0 to +8
  in 30 of 30 profiles; every fit ended at "false convergence (8)" with
  a gradient warning; each quadrature failure read "the Gauss-Kronrod
  objective broke down". With `(1 | obs)` and censored rows the inner
  search also leaves each censored row's effect where the complement of
  its CDF underflows (1.4e4 and 6.4e5 sigmas past the bound), and the
  objective rises 8.00 per unit of `-log sigma` where the approximation
  at the modes falls 27.96 to 28.0 (`dev/wcheck2-al-decomp.R`).
  The round of 2026-11-13 ships a refusal (`check_ald_laplace()`, class
  `frmtmb_ald_no_laplace`) under the Laplace approximation of a block
  in mu on the identity link among `(1 | g)`, slopes (correlated or
  not), `cs()`, `homdiag()`, `ar1()`, `gr(cov = )`, `s()`, `t2()` and an
  approximate `gp(k = )`, each profiled first, with no
  `cens()`/`trunc()`, no `mi()`/`me()`, no random effect of the response
  in sigma, quantile or zi, no Student-t block or other package's block
  in the same mu, and no prior on the block's scale; it points to
  `frm_sample()`. What remains: the models it leaves open (another
  link, censored rows, a random effect in sigma, an exact `gp()`, `rr()`
  and the structures not profiled, a Student-t block or another
  package's block anywhere in mu, `mi()`/`me()`)
  still fit with the false-convergence warning; the quadrature breakdown
  is open; a smoothed quantile family that has curvature is planned for
  a later round. Near 3389 (no asym_laplace fit passes the gradient
  check).
  CLOSED in the round of 2026-11-16 (lane alapse): the refusal now covers hetar1, ou, toep, homtoep, homcs, exp, gau, mat and gr(prec = ) (profiled); each other open model decided with its reason, the remainder and the quadrature breakdown filed under lane alapse.
- **LOW. A fit with every row censored has no "estimate does not exist"
  warning under asym_laplace.** `yac | cens(ca) ~ x + (1 | g4)`, all 80
  rows right censored at the minimum (`dev/wcheck2-allcens.R`): gaussian
  warns that the maximum likelihood estimate does not exist and names
  the intercept and sigma; asym_laplace ends at logLik -0, log sigma
  -38.61, conv 1 with the start warning and "false convergence (8)"
  only. 3392's limit rule does not reach it.
  CLOSED in the round of 2026-11-16 (lane alapse): ald_cens_sep() proves it from the data (every row censored on one side, a free intercept in mu) and warns as separation, with and without the group term; dev/alapse-findings.md.
- **LOW. The weights check does not decide two cells of a shape under a
  bounding Intercept prior.** The pair rule (a cell's mean excess above
  another's mean weight, with the centered intercept held) is proved
  for a scale on the log link, where a row loses its weight per unit as
  the scale grows. A shape going to 0 loses at its family's own rate
  (Gamma 1, inverse.gaussian 1/2, von_mises 0, weibull faster than any
  power), not derived, so `shape ~ 1 + fac` under a bounding Intercept
  prior stays "unknown" and fails open.
  (2026-12-30) The 12 fits that looked unbounded all warn. The shape rates
  are not derived. Open.
- **LOW. `dev/wcheck-cases.R` labels an all-censored arm "72 right
  censored".** Its loop over k leaves the data at k = 80, so the arm
  "asym_laplace 72 right censored (1 | g4)" of the 58-case table fits
  every row censored. Relabel it when the table is next regenerated.
- **LOW. The pair rule of the weights check misses a dispersion design
  that is not saturated, or a column whose prior bounds it.** The rule
  tests pairs of row sets with the centered intercept held: the
  distinct rows of a saturated design, else treatment cells and the
  reference level. With `normal(0, 1)` on `facb` of `sigma ~ 1 + fac`
  the best direction moves a and b together against c, which no pair
  is, so the model is let through (7 of 150 configurations of the
  review's grid, slope 13.7 on one, `dev/reviews/wcheck2-review-pair.R`).
  A numeric column beside a factor, or two additive factors, are tested
  on cells alone; no miss was found there (0 of 150 with a numeric
  column), but none is proved absent. The exact rule is a linear
  program over the held columns.
  Decision (2026-12-30): an exact rule needs bounded least squares only. It
  agrees with all 63 refusals and finds 14 more of 240 models, all of which
  warn now, so it turns warned fits into refusals.
  CLOSED (2026-12-31, user decision): the warning stays.
- **LOW. huber with `(1 | g4)` stops at "false convergence (8)" and its
  logLik differs from a fresh evaluation.** In 7 of 10 seeds of the
  review's g4 design the fit ends at code 8, 2 of them with "Standard
  errors are not available for 4 of 4 parameters", and in 5 of 10 the
  reported logLik differs from a fresh object's value at `fit$opt$par`
  by 0.064 to 0.136 (`dev/reviews/wcheck2-review-al.R huber4`). The
  inner modes are found (largest inner gradient 6.09e-11). Not
  diagnosed.
  CLOSED (2026-12-30), not a defect: the Laplace log-likelihood jumps where
  a residual is at huber()'s kink. The help says so.
- **LOW. An identity-link sigma ~ 1 + fac under a normal Intercept prior
  stops at sigma = 0.** With weights giving one cell an excess of 8,
  sigma of that cell ends at 0.4141 - 0.4141 = 0, logLik 136.452, conv 1
  (warned), on rellib-r21 and the lane alike
  (`dev/reviews/wcheck2-review-links.R`). The weights check decides
  only the log link here.
  Measured (2026-12-30): the likelihood has no maximum, and the fit warns. A
  refusal is a decision.
  CLOSED (2026-12-31, user decision): the warning stays.
### From lane gpfield

- **MEDIUM. `gsigma step 40` (`bf(y ~ gp(x), sigma ~ z)`, dev/gpstop-ng.R
  seed 1) stays 1.45 short, silent** (34.412387 against 35.861222 from a
  theta start of sd 0.7552, length scale 0.7996). The higher maximum moves
  sigma's z coefficient (-2.13 against -0.77) as well as the field: at the
  fit's own sigma coefficients the working marginal, exact here, reads the
  fit's theta, and the objective at the other theta with the fit's other
  values reads 6.19, 28 below (dev/gpfield-dbg2.R, dbg3.R). A start for
  the field cannot reach it; a joint start for sigma's coefficients could.
  CLOSED in the round of 2026-11-30 (lane gp): the profile ladder of the
  length scales at the optimum (gp_profile_relin()) moves sigma's
  coefficients with it; 7 of 7 silent short rows of the 150-row gsigma grid
  reached (dev/gp-findings.md, 6390)
- **LOW. The Laplace check (`frmtmb_gp_laplace`) reads one response whose
  random effects all sit in the field's linear predictor**, with no
  residual term and at most 2000 distinct rows of the field's design.
  A field beside a group term of another predictor, or in a multivariate
  model, is not checked (gp_laplace_tk() returns NULL there).
  Decision (2026-12-30): a wider check adds warnings to models that are
  quiet now.
  CLOSED (2026-12-31, user decision): the check stays as it is.
- **LOW. `predict()` under `REML = TRUE` or `profile = TRUE` draws an exact
  field's z to first order** (gp_field_draw_plan() returns NULL there:
  beta is inner and drawn). On the ML route that spread the field at a
  fitted position 1.38 where the noise is 0.2 before the replicate's own
  inner mode was taken; the REML route is not measured.
  CLOSED in the round of 2026-11-30 (lane gp): measured wrong (profile 1.36,
  REML 1.72 at a fitted position where ML reads 0.246, brms 0.242); the
  field's mode is now taken at each replicate's own beta, its deviation given
  beta (gp_field_draw_plan_inner())
- **LOW. `frm_extra_cov_deriv()` refuses a Matern `gp()` term.** Matern
  5/2 has two mean-square derivatives and 3/2 one; their kernels'
  derivatives are not the Hermite polynomials the squared exponential
  takes.
  CLOSED (2026-12-30): matern52 to order 2 and matern32 to order 1. The
  derivatives that do not exist are refused by name.
- **LOW. 5319's remainder: brms's `zgp` as a derived draws column.**
  frmtmb.sample would report `L_b(theta)^-1 L_ff(theta) z` per draw,
  brms's z over its first-appearance order, with the sampled z under an
  internal name and the inverse `L_ff^-1 L_b zgp` (exact: the map is
  orthogonal at fixed theta) for every reader that takes a draw back. Lane
  parity2's `draws_latres_cols()` (extensions/frmtmb.sample/R/draws-brms.R:
  internal = a block's theta and its states, `map` appends the derived
  columns, `inv` takes them back) is that kind of chart, on the same
  `ordinal = c(...)` line this would extend; lane silent2's
  `draws_brms_order()` (sample.R) must place the brms zgp columns. Do it
  after both merge. dev/gpfield-zgp.R measures the gap: one field, the two
  z differ by up to 1.54 elementwise.
- **MEDIUM. The standard-error check does not treat an approximate field
  at its basis's white limit as a limit.** Where `frmtmb_gp_basis` fires,
  sdgp and lscale lie on a flat ridge (only `sdgp^2` times the product of
  the length scales is determined), yet both keep finite standard errors:
  on 13 of 30 gaussian fits of the gpfield review (`se_lost 0` on all 13;
  dev/reviews/gpfield-review-basis.R) a user reads, for example, sdgp 155
  with a standard error as an estimate. The check should give both NaN
  with reason "limit", as 0.82.0 does for a coefficient at the end of its
  range; the warning could then become a message.
  CLOSED in the round of 2026-11-16 (lane gpselimit): the 13 single fields already had NaN ("boundary"); gp(by = ) white sub-GPs had finite SEs and now lose them, on a proof the ridge is level, with a boundary message.
### From lane predraw2

Record: `dev/predraw2-findings.md`.

- **MEDIUM. The draw check's ratio rule misses a weak direction diluted
  by well-identified parameters, and predict() stays silent.** The check
  fires only where the median excess is above 1 AND above 0.15 times
  the law's median drop, median(m) / 2. A block of well-identified
  coordinates adds to m and not to the excess. The short check of the
  fix round (`dev/reviews/2026-11-13-predraw2-short.md`, scripts
  `dev/reviews/predraw2-short-a.R`) took the 18 mixture fits that fire
  alone (gaussian seeds 20 to 40, poisson seeds 5 to 39), each with its
  own test draws:
  - With an exactly quadratic block added, the check stops firing at
    K = 8 on 2 fits, 16 on 4, 32 on 5, 64 on 3 and 128 on 2. Only
    gaussian seeds 23 and 25 (excess 23.5 and 47.3) still fire at
    K = 256.
  - With the 200-level poisson `y ~ 0 + f` block added, 16 of 18 no
    longer fire (ratio 0.037 to 0.119).
  - On real fits (the same data with 5, 10 or 20 noise covariates in
    both components, 54 fits), the ratio alone decides in 7 poisson
    fits (excess 1.07 to 1.62, ratio 0.049 to 0.111). Their predict()
    mean is 18.3 to 32.6 Monte Carlo standard errors from fitted(), with
    no message. With the check forced on, all 7 warn k > 0.7, and the
    error against the truth improves on 3 and worsens on 4: the fits
    lose the warning, not better draws.
  A summed statistic cannot tell this from the 200-level GLM (excess
  2.23 alone, against 2.26 for gaussian seed 29's one weak direction).
  The remedy is a per-direction reading, the excess along each
  eigen-direction of the draw law (or each parameter), firing on one
  steep or flat direction. It costs about 2p extra objective
  evaluations once per fit, about the side law's own cost: from
  section 6 of the record, 0.03 s per evaluation on a poisson GLMM with
  62 parameters and 2000 levels (about 3.7 s), 0.1 s on a zinb GLMM with
  8 (about 1.6 s), and well under a second on a GLM without random
  effects. `?predict.frmtmb_fit` says that such a direction can go
  unflagged.
  CLOSED in the round of 2026-11-16 (lane drawdir): per-direction
  reading (draw_check_dirs()); 18 of 18 at every K, 4 of the 7 real
  fits (the rest filed).
- **LOW, CLOSED. A near-empty mixture component's slope gives predict() a
  heavy tail that no check sees.** `mixture(poisson(), poisson())` on
  one-component data (the sweep generator, seeds 1 and 28): a second
  component of weight about 0.01 has a slope sd of 1.8 to 2.6, its
  draws reach slopes of 5 to 8, and at the largest x a replicate draws
  1e6 to 8e7. The rows' predictive means are 17.8 and 342 from the
  truth on average (fitted(): 0.27, 0.14), on 0.82.0 and on the lane
  build. The likelihood does not rule those draws out (excess -3.3 to
  16 at the five largest replicates), so the draw check does not fire
  (median excess 0.04, -0.04) and reweighting by the likelihood could
  not help: the slope of an empty component is not identified. A prior
  could (`dev/predraw2-probe-p28.R`).
  Replayed 2026-12-30: still so. The filed seeds 1 and 28 give row means of
  1.3e3 and 1.0e6 beside 97.5 percent limits of 12 and 14, with no
  warning. On 30 other data sets (n 200) every row mean more than 1.2 from
  the truth comes with frmtmb_draw_pareto. In the two silent ones a single
  replicate sets the mean, and the likelihood allows it.
  CLOSED (2026-12-30) as documented, not detected. The rule measured: one
  draw holds over half of the absolute deviation of a row's expected
  response over the draws, and the row's mean is outside its 95 percent
  interval. At 1000 draws it fired on 6 of 440 correct fits chosen to be
  hard (all lognormal with a sigma slope), 13 at 200 draws and 9 at 100, on
  none of 225 corpus fits, and on 2 of the 4 mixture fits that are silently
  wrong. It agrees with the earlier decision on the single-draw share (the
  entry "DECIDED NOT TO DETECT"). On the 4 mixture fits the medians
  (`robust = TRUE`) are inside their intervals at every row. The help page
  of predict() names the sign and what to use.
- **LOW. The reweighting evaluates the objective at every draw, every
  call.** On a fit with random effects each is an inner solve: 1000
  draws cost 33.9 s on a poisson GLMM with 2000 levels and 99.8 s on a
  zinb GLMM with 300 (`dev/predraw2-cost.R`). The check fired on no fit
  with random effects in the lane's corpus. No cap, no reuse across
  calls. The check itself adds 20 evaluations once per fit: 0.59 s and
  2.05 s on those fits, beside the side law's 3.73 s and 1.47 s
  (backlog 4924, still open).
  CLOSED in the round of 2026-11-30 (lane drawlaw): the log-likelihood is evaluated once per fit, at a pool of 4000 proposals that grows with ndraws, and each call weights the prefix it reads; a later call evaluates nothing (33.7 s to 7.7 s on the item's GLMM, the rest simulation) (dev/drawlaw-findings.md section 3)
- **LOW. The reweighted draws of a weakly identified mixture mostly
  have Pareto k above 0.7.** 40 of the 44 fired fits of three mixture
  designs (40 seeds each): the warning is the usual outcome there. A
  multivariate t proposal and one adaptation step did not lower k on
  the three backlog-4882 fits (`dev/predraw2-prop.R`). The reweighted
  draws are still nearer the truth than the raw ones on every measure
  taken.
- **LOW. The draw check reads the median, so a law wrong on both sides
  is not seen.** On a random-slope fit (short check design S, slope sd
  0.1, seed 14) 37% of the draws have an excess above 1 (the
  likelihood falls much faster than the law along the slope sd's upper
  side) and 25% are below -0.5 (flat toward a slope sd of 0); the
  median is 0.11 and the check does not fire. These designs cover at
  nominal under the side law, so nothing is lost there today
  (`dev/predraw2-probe-s14.R`).
  CLOSED in the round of 2026-11-16 (lane drawdir): fires by
  direction (46.1); a quantile reading was rejected (fires on 24
  gaussian GLMs).
### From lane hygiene

- **LOW. 31 `local_mocked_bindings()` calls name no `.package`**, in 15
  test files: core's test-brms-parity-defects.R:328,
  test-cold-start.R:73, :107, :117, :158, test-fit-restart.R:95, :115,
  :132, test-gp-multidim.R:281, test-nl-family.R:645, test-nl-start.R:178,
  :333, test-perf.R:118, test-predict-draw-edge.R:274, :276, :294, :307,
  test-quadrature-nested.R:277, test-refit-refcat.R:74,
  test-review-v29.R:511, test-se-limit.R:368; frmtmb.coupling's
  test-coherence.R:441, :448; frmtmb.sample's test-loo-predict.R:147,
  :188, :197, :294, :345 and test-ppcheck-loo.R:66, :119, :120. Each
  passes under `test_check()` and the release runner, which give the
  package, and fails under a bare `test_file()` with "No packages loaded
  with pkgload" (the defect of the ode item, measured on test-ode.R and
  test-structure.R; dev/hygiene-findings.md). The ode item said core and
  frmtmb.sample were cleared; they were not. Counted by
  `dev/hygiene-mockscan.py`, which also lists test-loo.R:827, a match
  inside a comment.
  CLOSED (2026-12-30): 60 calls, all named now.

## Filed at the 0.82.0 release (2026-11-11)

### From lane boundfam

- **LOW. A joint runaway is still called flat** (dev/boundfam-findings.md,
  "Not done"): a poisson fit whose one count is at the largest x
  (`dev/boundfam-repro.R`, case pois1max) runs (Intercept) to -436.5
  and x to 208.8 together, with a code-7 warning that says the stop is
  at the maximum and the "flat" warning. glm() warns "fitted rates
  numerically 0". The limit rule reads one coefficient at a time, and
  each coefficient alone costs likelihood there. The verdict depends
  on the coding (dev/reviews/2026-11-11-boundfam.md, m2): poisson
  `y ~ g` with group a all zero gives (Intercept) -22.3 and gb 23.5
  "flat", while `y ~ 0 + g` gives ga "limit" and the warning that the
  maximum likelihood estimate does not exist; the zero-inflated and
  negbinomial forms of `y ~ g` stay "flat". The treatment-coded
  `zi ~ f` with one level all zero is silent on both builds, with SEs
  of 5374 (dev/reviews/boundfam-short-*).
  CLOSED in the round of 2026-11-13 (lane selimit2): joint ends
  (se_limit_joint_dirs()); pois1max and every coding read "limit".
- **MEDIUM. A zero-inflation probability sent to 1 is called the family's
  limiting case** (dev/reviews/boundfam-short-*, m7): with
  `zi ~ 0 + f` and one level all zero, zi_fa runs to +21.9. The
  column has no negative rows, so `se_limit_separating()` does not
  call it a separation, and the quiet boundary message says the
  probability "drops that part of the model", where it goes to 1. The
  bernoulli analogue warns of quasi-complete separation. The SEs are
  right (zi_fa NaN, zi_fb 2.20 kept; 0.81.0 gave 4665 in silence);
  only the class and the text are wrong. Suggested rule: an end that
  sends zi, hu or zoi to 1 on some rows is a separation.
  CLOSED in the round of 2026-11-13 (lane selimit2): that rule, as
  proposed; the fit warns, zi_fb keeps its SE.
- **LOW. A negbinomial shape at its limit stays "nocurv" behind a
  convergence warning** (dev/boundfam-findings.md, "Fix round"):
  seed 17 of poisson data, log shape 23.2, code 8 and a gradient of
  1.35e-3 above `grad_tol`. The convergence verdict makes the stop
  short, so the standard-error analysis is not applied, and the limit
  rule, which would fire there, is not asked.
  CLOSED in the round of 2026-11-13 (lane selimit2): a level end's
  gradient is left out (se_boundary_stop()); boundary message only.
- **LOW. 3022 and 3037 are family fit-end checks, not the boundary rule**
  (dev/boundfam-findings.md, "Not done"): both stay open as filed.
### From lane quadseam

Lane record: `dev/quadseam-findings.md`.

- **MEDIUM. A skew normal under `quadrature = TRUE` started at the stall can
  end 5.5e-2 short.** wt-skewinit's acceptance seed 6 with `(1 | g)`
  and the stall start: logLik -244.155229735 at alpha 5.008, against
  -244.100465993 at 5.267 from the default start; the Laplace fit
  reaches its maximum from both starts. The same on 0.81.0 and the
  lane build; no escape fires, since the warm start does not stop on
  alpha = 0. The one-block route has no Newton polish
  (`newton_polish()` runs only without `integrate`), and the rule taped
  at the stop reads a gradient below `grad_tol` there
  (`dev/quadseam-escorder.R`, `dev/quadseam-seed6.R`).
  CLOSED in the round of 2026-11-13 (lane quadseam2): misdiagnosed: the stall
  stop had the group sd at exp(-20.4), and the rule was right there to 4e-9
  (dev/quadseam2-snref.R). The sd escape of 4861 restarts it; it ends 3.8e-7
  below the default start's fit.
- **MEDIUM. The Gauss-Kronrod rule's error depends on its anchor, up to
  1e-3.** On the review's 120 fits at the default `grad_tol` (Bernoulli
  groups of 4 and of 2, poisson sd 1 and sd 2;
  `dev/reviews/quadseam-review-acc.R`) the log-likelihood against
  `stats::integrate()` per group at the fit's own estimate has a worst
  error of 1.06e-3 with the rule taped at the estimate (4.48e-2 on
  0.81.0); against 0.81.0 it is worse by more than 1e-6 on 19 fits and
  better on 17. TMB's calibration takes its curvature by differences
  with a step of 1 and stops its mode search at a gain of 1e-2
  (`ytol`), so the rule is not equally good at every anchor.
- **LOW. The nested quadrature route still gives no boundary verdict.** An
  sd at zero under `(1 | ga/gb)` keeps the "flat" warning: the upward
  check needs the rule taped at each probed sd, and the nested rule
  needs the Laplace objective for its anchor, which the fit does not
  keep (`se_edge_probed()`).
  CLOSED (2026-12-30): it gives the Laplace fit's verdict.
- **MEDIUM. `sd_up_escape()` does not run under quadrature.** A quadrature fit
  left with an sd near zero short of an interior maximum (the start at
  exp(-20) of test-se-tier.R) keeps the "flat" warning or the
  convergence warning where the Laplace fit restarts and reaches the
  maximum. The upward probe now works on the one-block route
  (`se_probe_fn()`); the restart would then need `quad_settle()`.
  CLOSED in the round of 2026-11-13 (lane quadseam2): `quad_sd_up_escape()`
  probes rules taped at each larger sd and restarts on a rule taped at the
  start, settled by `quad_settle()`.
- **MEDIUM. Cross-lane (boundfam): a coefficient that runs off under one-block
  quadrature gets a finite SE and no warning.** Poisson with a factor
  level whose counts are all zero, plus `(1 | g)`: under Laplace the
  coefficient (-22.53) has SE NaN and a warning ("toward -Inf" on
  boundfam's build, "flat" on this lane's); under `quadrature = TRUE`
  it has SE 7471 and no word, on both builds
  (`dev/reviews/quadseam-review-limit.R`). boundfam's
  `se_edge_limit()` keeps its own `!isTRUE(fit$quadrature)` gate. On
  the one-block route its direction test can read `se_probe_fn()`;
  its curvature test (`se_limit_curv()`) takes `obj$he()` at a moved
  point, which on the frozen rule is a read away from the anchor and
  would need the Hessian of a rule taped at that point. For the
  consolidation to decide; not done in either lane.
  CLOSED in the round of 2026-11-13 (lane quadseam2): the limit rule runs on
  the one-block route through `se_probe_fn()`, its curvature by differences
  of a rule taped at the moved point: SE NaN and the Laplace warning
  (test-quadrature-defects.R).
### From lane ppdraw

- **MEDIUM. `predict()` on a weakly identified mixture draws from a
  normal law the likelihood does not support.** Lane ppdraw's sweep
  (`dev/ppdraw-sweep.R`, seed 101, 300 rows, 1000 draws) has three
  mixture fits whose `predict()` mean leaves `fitted()` by 7.9 to 21.9
  Monte Carlo standard errors with no parameter at an edge:
  `mixture(gaussian(), gaussian())` and `mixture(poisson(), poisson())`
  on one-component data (z -21.86 and -7.88), and
  `mixture(cumulative(), cumulative())` on two-component data (largest
  category z 9.67). The simulator is right: against the mean of the
  expected response at each drawn parameter vector the same draws give
  z 0.45, 0.12 and a largest category z of 3.21 (`dev/ppdraw-probe3.R`).
  The draw law is not: the log-likelihood falls at the draws by a median
  of 5.68, 11 and 10.2 (99th percentile 85.8, 1182 and 156) where a
  normal law over p parameters says chi2_p / 2, a median of 3.17, 2.18
  and 4.17. On the zero-inflated and hurdle fits of the sweep the two
  agree (median 1.19 against 1.18). Options, not built: importance
  weights `exp(-drop) / normal density` over the draws (one objective
  per draw), or a warning when the median drop exceeds the law's by a
  set factor. Needs a user decision on whether predict() may reweight
  its draws.
  CLOSED in the round of 2026-11-13 (lane predraw2): draw check (median excess drop over 20 or 40 test draws above 1 and above 0.15 times the law's own drop) and PSIS reweighting; fired fits over 40 seeds per design: mean error 2.5 to 3.4 times smaller, 90% coverage 0.950 to 0.906 (gaussian), Pareto k above 0.7 on 40 of 44, warned (dev/predraw2-findings.md sections 2, 3).
- **LOW. `predict()`'s mean and `fitted()` differ by the plug-in gap on
  identified fits, which is not documented.** `fitted()` is the
  expected response at the estimates; `predict()` averages over the
  parameter draws. On the sweep's hurdle_negbinomial and hurdle_poisson
  interior fits the gap is 5.09 and 3.63 Monte Carlo standard errors
  (0.4 to 1 percent of the mean), and the paired reference agrees
  (z -0.43, 0.77 at 400 draws, `dev/ppdraw-probe3.R`). brms's
  `fitted()` is a mean over draws, so brms has no such gap. A sentence
  in `?predict.frmtmb_fit` would say it.
  CLOSED in the round of 2026-11-13 (lane predraw2): `?predict.frmtmb_fit` has a section "predict() and fitted() can disagree on the mean".
- **LOW. predict()'s side law moves one parameter at a time.** It reads
  each side with the other parameters at their estimates, so a joint
  move that no single side shows is not seen: on `zi ~ x` at the
  boundary (3269 data) the intercept's and the slope's steep sides are
  each narrowed, yet together they still draw zi above what brms 2.23.0
  draws (lane ppdraw's fix round, `dev/ppdraw-fix-a14.R` and
  `dev/ppdraw-fix-brms.R`, 4000 draws): P(y = 0) 0.0126 against 0.0098,
  and on `hu ~ x` with no zeros 0.0069 against 0.0033 (0.81.0: 0.4941
  and 0.4907). The means are within 3.2 Monte Carlo standard errors of
  fitted() at 400 draws. Part of the gap is brms's prior on zi. A
  joint reading (the log-likelihood at the draws) is the
  importance-weight question of the item above. With lane boundfam's
  rule the slope is held instead (undefined at that limit).
  CLOSED in the round of 2026-11-13 (lane predraw2): not a defect on 0.82.0; the slope is held, P(y = 0) 0.0048 (brms 0.0098) as in the intercept-only fit, the draw check agrees with the side law; the gap is brms's prior on the probability (dev/predraw2-findings.md section 4).
- **LOW. predict()'s side law costs an inner solve per side on a fit
  with random effects, on its first call.** 3.27 s on a poisson GLMM
  with 62 outer parameters and 2000 levels, where the fit took 13.0 s
  and a second predict() 0.20 s; 1.22 s on a zinb GLMM with 8 (lane
  ppdraw's fix round, `dev/ppdraw-fix-cost.R`). No screen was found
  that can tell from the estimates alone that a side is not steep: the
  standard error is in the parameter's units, and the curvature at the
  estimate is what the normal law already reads.
- **LOW. predict()'s side law has a cliff at `draw_edge_c`.** A side is
  narrowed only when the log-likelihood falls by 2 within one
  conditional sd; just past that it keeps the full normal law. On a
  smooth family of fits (`y ~ x + (1 + x | g)`, 20 groups, the group
  slope scaled by lambda from 0.5 to 2, `dev/reviews/ppdraw-short-cliff.R`,
  logs `-lane.txt`, `-base.txt`), a new level's 98% predictive width at
  x = 2 is 5.17 to 5.19 for lambda up to 1.4 (fall at 1 csd 2.08) and
  steps to 5.56 at 1.5 (fall 1.94), against the reviewer's exact
  reference of about 5.70. Fix route: a continuous scale, such as
  min(1, t2 / (2 csd)) on every side, which needs `draw_edge_c` only as
  a screen. The coverage check that confirmed the law
  (`dev/reviews/ppdraw-short-cov-sum.txt`) has the changed fits at 0.890
  to 0.920 coverage at 90%.
  CLOSED in the round of 2026-11-13 (lane predraw2): full narrowing up to r = 0.4, fading linearly to none at 0.5 (`draw_edge_blend()`); sides in (0.4, 0.5] cover 0.902/0.981, were 0.886/0.974 (dev/predraw2-findings.md section 7).
### From lane wcheck

Record: `dev/wcheck-findings.md`.

- **LOW. The Laplace allowance still costs 1/2 per censored row on the
  other side.** When no constant mean brings every censored row to
  probability 1 (rows censored on both sides, interval rows, `trunc()`,
  a mean formula that does not span the constant, or a prior that
  bounds the mean), each such row takes 1/2 off the excess, and the
  check fails open below that. The measured cost can be far less:
  asym_laplace with 72 of 80 rows right censored and the mean held 2
  below the bound grew with a slope of 8.00 per unit of `-log sigma`,
  where the allowance takes 36 off; the effects' log sd ran to 12.8
  (`dev/wcheck-cens-path.R`). The derivation at a fixed sd gives 1/2
  per such row, so the measurement is not explained. The same with 36
  rows left censored, 36 right and 8 uncensored
  (`dev/reviews/wcheck-review-misc.R`, part cens): the check takes 36
  halves off, so 8 - 18 < 0 is let through, and the objective grows at
  8.00 per unit from log sigma -8 to -14 (quantile free or held at
  0.5); the fit ends at logLik 39.17, log sigma -7.59, conv 1 with a
  gradient of 1.43e6 (warned, not silent), and quadrature ends at
  conv 1 too. Gaussian rows on the other side cost about 1/2 (slopes
  3.7 to 3.9 at an excess of 8 with 8 such rows).
  CLOSED in the round of 2026-11-13 (lane wcheck2): misdiagnosed; 1/2 per row is the Laplace approximation's cost (with each row's inner mode found, both cases fall 27.96 and 28.0 per unit, 8 - 72/2 = -28); the 8.00 is TMB's inner search stopping where the CDF complement underflows, filed under "From lane wcheck2".
- **MEDIUM. hurdle_lognormal and zero_inflated_beta are outside the spike table
  and run away unrefused.** With weights 1.5 and `(1 | obs)`
  (`dev/reviews/wcheck-review-misc.R`, part quad): `hurdle_lognormal`
  reaches a Laplace logLik of 968.909 at log sigma -37.49 (conv 1), and
  `zero_inflated_beta` 2.79e10 at log phi 52.87 (conv 1); under
  `quadrature = TRUE` both stop at a false maximum at conv 0 (-33.1861,
  120.834). Each needs a table entry with its own proof, with the
  hurdle and zero-inflated rows treated as zero_inflated_asym_laplace's
  zeros are (a point mass neither grows nor curves).
  CLOSED in the round of 2026-11-13 (lane wcheck2): hurdle_lognormal, hurdle_gamma, zero_inflated_beta and zero_one_inflated_beta join the table, rows at the point mass left out of the excess; profiled on both sides (slopes rate x E of the other rows: 34, 4, -2; 17, 2, -1).
- **LOW. A free treatment contrast of `sigma ~ 1 + f` under a bounding
  Intercept prior is not decided.** frmtmb puts the Intercept prior on
  the centered intercept, which the contrast moves too, so the check
  returns "unknown" there. With two cells the model is unbounded
  exactly when the mean excess of one cell exceeds the mean weight of
  the other (`dev/reviews/2026-11-11-wcheck.md`, finding 1: weights 0.3
  and 1.5 under `normal(0, 1)` run to logLik 612.75, conv 1, unrefused).
  An exact rule for more cells is a linear program not derived yet.
  CLOSED in the round of 2026-11-13 (lane wcheck2): for a scale on the log link, refused when one row set's mean excess exceeds another's mean weight, the sets being the distinct rows of a saturated design (exact there when every moving column is free: any coding of one factor, a full interaction) or else treatment cells and the reference level (slopes +-0.100 on both sides); held columns, unsaturated designs and shapes are filed under "From lane wcheck2".
- **LOW. An invalid prior meets the weights refusal before its own error.**
  `set_prior(..., class = "b", coef = "Intercept", dpar = "sigma")` on
  a centered dispersion design is refused by frmtmb ("names an
  intercept that this model centers"), but on a weighted model with an
  observation-level effect `frm()` gives the weights refusal first, so
  the user does not see what is wrong with the prior
  (`dev/reviews/wcheck-short-attacks.R`, `wcheck-short-couple-lane.txt`).
  The order predates the round of 2026-11-11.
  CLOSED in the round of 2026-11-13 (lane wcheck2): the check resolves the prior before it refuses, so the prior's own error comes first (also "Prior target not found").
- **LOW. The observation-level warning names a multivariate term with its
  response.** `mvbf(bf(y ~ x + (1 | obs)), ...)` warns "`y 1 | obs`
  gives every observation its own random effect"; the formula writes
  `(1 | obs)`. The block label carries the response prefix, which the
  weights refusal now strips (`block_term_in_response()`).
  CLOSED in the round of 2026-11-13 (lane wcheck2): both structure checks write "`1 | obs` of response y" (and "`1 | one` of response y2" for one level).
- **MEDIUM. asym_laplace with 72 of 80 rows right censored and `(1 | g4)` ends
  at logLik -0 and log sigma -38.61** (conv 1) after "Starting value 0
  for sigma is -Inf through its log link", on rellib-r20 and the lane
  alike (`dev/wcheck-cases.R`, part cens). Not investigated; 3333 (all
  rows censored) is near it.
  CLOSED in the round of 2026-11-13 (lane wcheck2): misdiagnosed; the script's loop left every row censored (k = 80), and with 72 censored the fit ends at logLik -20.715 (3389's code 1); the all-censored stop is filed under "From lane wcheck2".
### From lane priortab

- **MINOR. A user's `lb` at an end where the prior's density is 0 gives
  a closed box with an infinite objective at the end.**
  `set_prior("lognormal(0, 1)", class = "b", coef = "z", lb = 0)` on a
  slope the data want negative (`yneg = y - 0.8 z`, seed 1, n = 120)
  stops at z = 0 with objective Inf; `beta(2, 2)` with `lb = 0` the
  same, and `gamma(0.5, 1)` at -Inf. On 0.81.0 nlminb reported code 0
  there. The round of 2026-11-11 reports such a stop as not converged
  (code 1, "the objective is Inf at the reported optimum"), but the
  value is still the end, not the mode: under `beta(2, 2)` the mode is
  129.8616523 at z = 0.006822082 (`lb = 1e-8`). The cure is a fit-route
  transform of a bounded coefficient (lb + exp(u), a logit for two
  bounds), which changes every bounded fit. Reproducer:
  `dev/reviews/priortab-review-probe2.R` (B1e, B2e) and
  `dev/reviews/priortab-review-probe3.R` (M).
  CLOSED in the round of 2026-11-13 (lane priors2): a box stop on a zero- or infinite-density end is refitted in an open chart (lb + exp(u)); refused only if that refit runs to an infinite-density end.
- **MINOR. A uniform on a centered intercept is not boxed to its
  support.** `uniform(0, 0.5)` on class `"Intercept"` of `y ~ z`, or on
  `sigma`'s Intercept under `sigma ~ x`, still ends in "NA/NaN gradient
  evaluation". The density is on the intercept at the predictor means,
  which no box on the stored intercept bounds; a user's `lb` there boxes
  the stored intercept, a different number (pre-existing). Documented in
  `?set_prior`, Hard bounds. `dev/reviews/priortab-review-probe2.R`
  (B7, B10).
- **LOW. S2. A box on a distributional parameter's own class can land one ulp
  outside the support.** `internal_bound()` maps a support's end through
  the link, and `linkinv()` of the mapped bound can return a value just
  outside the support, where a uniform's log density is -Inf:
  `plogis(qlogis(0.3))` is 0.30000000000000004. Through the logit 37 of
  99 values land outside, through the log 33 of 100. `uniform(0, 0.3)`
  on `zi` stops with code 1 at 168.6664, where a Newton step would still
  gain 4.98; `uniform(0.35, 5)` on `sigma` fails with "NA/NaN gradient
  evaluation". Both are loud, and an explicit `lb`/`ub` there fails the
  same way on 0.81.0. Fix route: move the internal bound inward in
  `internal_bound()` until `linkinv()` lands inside the support. Logs:
  `dev/reviews/priortab-short-*` (`-ulp`, `-zi`).
  CLOSED in the round of 2026-11-13 (lane priors2): internal_bound() moves the bound inward until linkinv() lands inside; zi stops at 0.3 with code 0.
### From lane nlstop

- **LOW. F11 seed 8's higher maximum is at a boundary that only a refit
  reaches** (open since 0.70.0, item "fit_loss2 and F11 seed 8"). On
  0.81.0 `bf(y ~ s(x1), sigma ~ s(x2))` stops at -589.023726, code 0, no
  warning, with the sd of `s(x2)` at exp(-0.80); a refit from that log sd
  at -10 reaches -588.881888 and stays there (`dev/nlstop-f11.R`). A
  probe that does not refit cannot see it: the objective at log sd -10.8
  with the rest held is 0.69 lower than the fit, and one or two Newton
  steps in the other parameters on the fit's Hessian diverge (712.8 and
  2.7e11, `dev/nlstop-dbg2.R`). The only test found is one refit per
  interior sd, about one more fit each, on every model with random
  effects. Not done: the brief prefers a warning to a costly search, and
  there is no cheap warning (lane nlstop).
- **LOW. The quadratic model under-reads a stop on a curved ridge tilted by a
  weak prior.** `c0 + exp(a)^k`, `normal(0.5, 1000)` on k, a stop moved
  along the ridge to k = 50 is 1.225e-3 short at code 0 with no warning:
  `grad_verdict()` reads a headroom of 4.23e-4 (the reparameterized
  Newton step), and `headroom_ritz_flat()` finds no flat column there, so
  the Ritz-flat exception is not what keeps it quiet (`dev/nlstop-dbg3.R`,
  `dev/nlstop-dbg4.R`). With psd 100 and k = 5 the stop is 1.012e-3 short,
  also silent; from 3.16e-3 short every stop warns. The 1.9e-4 stop of the
  0.81.0 Limit is below `grad_tol` and its silence is the rule. The prior's
  gain along the ridge's tangent is exactly the shortfall here, but the
  data-only Hessian's flattest direction carries the gradient across the
  ridge, and a gain read along it was 2.7e7 (lane nlstop).
- **MEDIUM. huber() with a group term stops short in silence on half the fits.**
  `y ~ x + (1 | g)`, 100 rows, 20 groups, t3 noise, seeds 1 to 20
  (`dev/nlstop-huber.R`, against the best of 8 jittered starts): at the
  response scales 1 and 1e3, 11 of 20 fits are short each, 6 and 5 of them
  with no warning, by 0.0074 to 0.272; without the group term 0 of 40. The
  Laplace objective jumps where a residual crosses `k` (lane optrap, m6).
  Under `quadrature = TRUE` the same rows read 0 short at scale 1 and 2
  short at 1e3 (0.0274 and 6.7e-4, `dev/nlstop-huber-quad.R`). Either
  say so on a huber() fit with random effects under the Laplace
  approximation, or document `quadrature = TRUE` as its route (lane
  nlstop). The fix round documented it in `?huber` and added no warning:
  the review found no cheap detector (coordinate probes find 3 of 11
  silent shorts) and a warning on every such fit would fire on 9 of 20
  correct fits at each scale (review of lane nlstop, user question).
  CLOSED in the round of 2026-11-13 (lane nlstop2): documentation only, by the user's decision; ?huber gives the measured shortfalls, quadrature = TRUE for a scalar term in the mean with the identity link (7 to 9 and 39 to 49 times the fit) and its limits; no default changed.
- **MEDIUM. Silent short nonlinear fits left on the review's fresh rows** (425
  rows, 335 fit from the default start; `dev/nlstop-freshsum.R`): binomial
  `Vm * xp / (K + xp)` seeds 11 and 44 stop at code 0 with no warning at
  -623.288529 (K -0.182532) and -626.898840 (K -0.110348), trapped
  between poles inside the data's xp (0.1 to 5); the higher points are
  proper interior maxima outside the covariate's range, -618.966489 at K
  -6.0152 and -625.980024 at K -6.45313, code 0, reached from K starts
  near -6 (8 and 9 of 24 starts), so the defaults are 4.32 and 0.92 short
  of a real maximum (`dev/reviews/nlstop-review-pole.R`). On bernoulli mm
  55, user starts at K = -2.5 end at code 0 with no warning at
  -207.650719 (K -1.00) and -207.001511 (K -2.92), with a pole inside the
  data, 1.38 and 0.73 below the linear limit. Cumulative `a * xp^b` seed
  22 is 1.03 short at code 0; bernoulli `sig4` seed 55 is 2.8e-4 short,
  below `grad_tol` (lane nlstop, corrected in its fix round).
  CLOSED in the round of 2026-11-13 (lane nlstop2): the Michaelis-Menten rows; a restart beyond the poles reaches K -6.0152 and -6.45313, a given start warns; cumulative pow 22 is filed again.
- **The limit check (`frmtmb_nl_limit`) misses two limits it describes.**
  `a * (exp(b * x) - 1)` on linear data (n 1000, seed 2): code 0, no
  warning, a 1.40e4, b 1.44e-4; scaling (a, b) by (1000, 1/1000) raises
  the log-likelihood by 0.003285, above `grad_tol`, but the flattest
  eigenvector of the differenced Hessian in log magnitudes is not exactly
  (1, -1), and the 1000-fold move along it leaves the ridge (gain
  -0.0200), so the check says nothing. The Hill body `Emax * x^h / (EC50^h
  + x^h)` on step data with a gap: h times 1000 overflows to NaN, and the
  quadratic gate reads 9.14 against 1. A fix would re-solve the stiff
  direction after the move (one Newton step across it) and move by
  smaller factors where the body overflows
  (`dev/reviews/nlstop-review-fndebug.R`; review of lane nlstop, MINOR
  1). Neither is a regression:
  0.81.0 is silent on both (lane nlstop).
  CLOSED in the round of 2026-11-13 (lane nlstop2): explin warns after one Newton step across the ridge; the Hill fit has no limit (h to infinity is 0.147 lower), its 1.8e-3 short stop is filed.
- **LOW. `grad_headroom()` on ordinal nl fits (4793), a `frmtmb_control()`
  switch for the sign probe (4931) and the profile at x near 1e-20
  (4856)** were not reached in this round (lane nlstop).
### From lane gpstop

- **0.81.0's own first descent can end at a white-noise field, code 0,
  no warning.** A field in a nonlinear body (and the additive low-count
  poisson body of fitedge's lane96) ends with its length scale far below
  a tenth of the median nearest-neighbour gap on 5 rows, at code 0 with
  no warning and the same with and without the second reading
  (`dev/gpstop-fx-margin.R`, `gpstop-out/fx-margin.txt`): exp_a
  bernoulli n120 s2 at 5.4e-4 of the median gap, lane96 B wig 60 2 at
  0.021, logis_a poisson n40 s1 at 0.031, logis_a bernoulli n120 s2 at
  0.049, lane96 B wig 60 1 at 0.074. The review's MAJOR 2 showed such a field to be a Laplace
  artifact on its row (importance sampling 4 to 11 below). The second
  reading now refuses to move a fit there; nothing yet tells the user
  when the first descent stops there.
  CLOSED in the round of 2026-11-13 (lane gpfield): both bernoulli white fields warn `frmtmb_gp_laplace` (first-order correction 2660 and -23), and so does a third the review found, mm_V bernoulli n40 s1, which the sign probe's refit returned unchecked (now checked on the fit returned; tk 60.2); the three poisson ones are observation-level effects whose Laplace value importance sampling confirms (0.009 to 0.030), and stay quiet.

- **5033 re-described: `student()` with an exact `gp()` on a step field
  is a limit of the Laplace approximation, open.** The default (st80:
  `dev/arstep-ng.R`, seed 1, n 80) stops at the best regular maximum of
  the Laplace objective, 68.5503, code 0, no warning, inner Hessian
  eigenvalue 0.999. The higher Laplace values (79.545, and 207.366 on
  n 160) are spikes: inner eigenvalue 4.17e-8 and 1.82e-5, adding 8.50
  and 5.46, outer gradient 1.3e12 and 2.0e11, each fit warned. But the
  marginal by importance sampling rises from 71.0 to 71.3 at the default
  to 73.5 to 73.9 at the st80 spike (the review's four estimates and
  `dev/gpstop-stis2.R`, 40000 draws), about 2.5 above the default, and
  no check at the default's stop separates this from a correct fit. On
  n 160 the importance-sampling value is lower at the spike (201.9
  against 203.6). `dev/gpstop-findings.md`, item 2;
  `dev/reviews/2026-11-11-gpstop.md`, MAJOR 3.
  CLOSED in the round of 2026-11-13 (lane gpfield): not silent: the first-order Laplace correction reads 3.46 at st80's default (importance sampling 2.72) and frm() warns `frmtmb_gp_laplace`; the limit itself stays, in `?frmtmb-gp`.
- **An approximate `gp(x, k = )` in a nonlinear body stops at a
  degenerate length scale, silent.** The body start and its second
  reading at the optimum cover the exact field only, so the approximate
  field gets no start: `a * exp(b * z)` with `a ~ gp(x, k = 20)` ended at
  a log length scale of -12.43, code 0, no warning, outer Hessian
  eigenvalue 1.4e-8 (the HSGP's sd and length-scale ridge), and with `b ~ gp(x, k = 20)` 1.18 below the best of 8 theta
  starts (100.401246 against 101.584647); `pow_a` gaussian n 120 seed 2
  with `k = 12` at -12.67 (`dev/reviews/gpstop-review-gate.R`,
  `gpstop-review-sweep.R`; review MINOR 7). The gate was not widened.
  CLOSED in the round of 2026-11-13 (lane gpfield): an approximate field gets a grid at the fit's optimum (gp_hsgp_relin()); `b ~ gp(x, k = 20)` and `pow_a` k 12 reach their best starts; `a ~ gp(x, k = 20)`'s white field is the likelihood's maximum and warns `frmtmb_gp_basis`.

- **MEDIUM. The two exact `gp()` rows 0.80.0's Limits name beside `student()` stay
  short, silent:** `pois_mid two 80` 1.59 and `gsigma step 40` 1.45 below
  a theta start that ends at code 0 with no warning, on rellib-r20 and on
  the lane alike (`dev/gpstop-ng.R`, seed 1; `dev/gpstop-findings.md`).
  A candidate, not built or measured: read the mean's working marginal
  again at the fit's optimum, as `gp_body_relin()` reads a body, with each
  row's known noise there (`sigma_i^2` under `sigma ~ z`, `1 / mu_i` under
  poisson). A t-weighted version of that read the fit's own length scale
  on 6 `student()` rows and gained nothing (`dev/gpstop-stproto.R`).
  CLOSED in the round of 2026-11-13 (lane gpfield): the candidate is built (gp_mean_relin()); `pois_mid two 80` reaches -201.011189, the start's maximum; `gsigma step 40` is filed again (its higher maximum moves sigma's z coefficient, which no reading of the field reaches).
- **MEDIUM. `student()` beside an exact `gp()` has Laplace spikes.** Where a row
  sits past `sqrt(nu) sigma`, one eigenvalue of the inner Hessian can
  come near 0, and the Laplace value there gains `-log(ev_min) / 2`
  (4.2e-8 and 1.8e-5 on the rows of 0.80.0's Limits, adding 8.5 and 5.5).
  The fits that reach one warn (code 1, gradient 1e9 to 1e12), so it is
  not silent; a message that names the cause (a near-singular inner
  Hessian) would say more than the gradient warning does.
  CLOSED in the round of 2026-11-13 (lane gpfield): the warning of class `frmtmb_gp_laplace` names the inner Hessian's eigenvalue below 0.01 (st40 seed 1, beside the gradient warning).
### From lane ordstart

- **LOW. The degenerate check's "collapsed" test is exact-double equality,
  so it is path-dependent**: on cum_cum seed 5 of
  `dev/ordstart-starts.R` the default fit (two thresholds the same
  double, warns) and a jittered start's fit (two thresholds 1e-15
  apart, `cover` 2.5e-16, silent) have the same logLik to 1e-10. The
  same holds for `near > 50` along a flat threshold (cum_sratio seed
  16: a threshold at -39.8, the log-likelihood flat to 1e-10 over a
  shift of 10; some starts drift past 50 and warn). 10 percent of the
  fits the rule passes have a category a component gives at most 1e-8
  at every row (`dev/ordstart-out/base40-classes.txt`). The multi-start
  ranks these flat boundaries with proper points for that reason
  (`mixture_starts_pick()`); the warning itself still flags one point
  and not its twin. A cut on `cover` would be continuous; not measured
  for false alarms.
  The same blind spot passes points the jittered starts move to. The
  review's short check (dev/reviews/2026-11-11-ordstart.md, "Short
  check", S3) found 6 of the 15 step-to-proper moves on a flat
  direction the step test and the fit-end check both call proper:
  cs_sr_acat seed 4 (threshold `mu2_Intercept[2]` 325.5, its cs()
  slopes 161.3 and 204.3, all SE NaN; smallest Hessian eigenvalues
  -3.9e-31, -4.1e-15, -2.0e-7; one category at 1.8e-85; a refit from
  the point gains 0.4638 and ends at code 1, so it is not a maximum),
  cs_sr_acat seed 1 (SE 8310, eigenvalue 6.9e-9, the profile 1.09
  higher at t = 2), dpar_formula seed 4 (a threshold at -32.45 with SE
  4443, eigenvalue 5.07e-8, cover 3.2e-8), cum_sratio 14 (SE 5.05e3,
  eigenvalue 3.92e-8, cover 6.6e-7), cum_sratio 18 (SE 5.2e3,
  eigenvalue 3.7e-8, cover 9.1e-9) and acat_cumcll_K7 seed 6 (SE
  8.19e3, eigenvalue 9.8e-9, cover 1.2e-8). Measured as a stricter
  proper test on the 40-fit table (`dev/ordstart-strict.R`,
  `dev/ordstart-strict-sum.R`): an exact-Hessian eigenvalue floor of
  5.1e-8 rejects all 6, but calls 11 of the 28 defaults 0.81.0 passed
  flat (cum_cum 16 and cum_sratio 3 would lose their upward moves), and
  the 5 upward moves (cum_cum 3, 11, 16; cum_sratio 3, 11) land on
  points it rejects; it also rejects cum_cum 15 and cum_sratio 9, whose
  standard errors are 1.33 and 7.55. A cover floor of 1e-8 rejects 1 of
  the 4 of the 6 whose cover was measured (cum_sratio 14 is at 6.6e-7)
  and calls 8 passed defaults flat. Neither separates the six from
  sound fits on these data, so neither was built. A test on the
  standard error in natural units (above 5e3 here, at most 43.6 on the
  other moves) is the next candidate; not measured.
  CLOSED in the round of 2026-11-13 (lane silent2), in part: two
  thresholds within 8 ulps are collapsed, which closes the 1e-15 twin
  of cum_cum seed 5 only, and a threshold with a standard error above
  100 on the latent scale warns, which flags 5 of the six flat moves
  (not cs_sr_acat seed 4); the rest is refiled under "From lane
  silent2" (`dev/silent2-findings.md`).
- **MEDIUM. A flat ordinal-mixture threshold with no warning at all**: cum_sratio
  seed 16 (n = 300, `mixture(cumulative(), sratio())`, `y ~ x + z`)
  fits silently with component 2's first threshold at -39.8, where the
  gradient is 3e-15 and the log-likelihood does not move over a shift
  of 10 (`dev/ordstart-probe16.R`). Neither the degenerate check (near
  33 < 50) nor the SE check warned. Not measured: the standard error
  `summary()` reports for it.
  CLOSED in the round of 2026-11-13 (lane silent2): the degenerate
  check reports a threshold whose standard error is above 100 on
  the latent scale (1.75e7 here); `test-ordinal-mixture.R`,
  `dev/silent2-findings.md`.
- **LOW. Ordinal mixtures with random effects run no jittered starts by
  default**: each start is a Laplace fit, 15 to 23 times the fit in all
  (n = 1000, 50 groups, `dev/ordstart-cost.R`), so `starts = n` opts
  in. How often the answer moves with random effects is not measured.
  Refits from a fit's estimates (bootstrap, `influence()`, `refit()`)
  run none either unless `starts` is set, and `frm_allfit()` runs none.
  CLOSED in the round of 2026-11-16 (lane ordstarts): measured (the starts moved 46 of 320 fits with random effects, 19 short in silence), and by the user's decision no fit runs jittered starts by default and a mixture of two families refits once swapped: 19 to 3 silent shortfalls, none moved down (`dev/ordstarts-findings.md`).
### From lane silent

- **MINOR. The stationary-point escape is one pass, so two declared
  dpars on their point at once leave one there.** `escape_stationary()`
  restarts from each declared dpar moved off its point with the others
  held, and keeps the best optimum; it does not look again. With both
  states of `hmm(2, skew_normal())` started at alpha = 0
  (`dev/silent-hmm-probe.R lane`, seeds 1 to 3) the escape ran 4
  restarts and left one alpha at 0: logLik -1019.45, -985.69 and
  -976.15, against -998.26, -960.60 and -953.59 from the default start.
  `mixture()` of two skew normals has the same code path. The default
  start of the probe's data stalls one state at most. Fix: repeat the
  escape from the kept optimum while it gains and a declared dpar still
  sits on its point, at most once per declaration.
  (`dev/silent-findings.md`, item 857.)
  CLOSED in the round of 2026-11-13 (lane quadseam2): `escape_stationary()`
  asks again from the kept optimum while it gains, at most once per predictor
  on its point; hmm and mixture seeds 1 to 3 reach the default start's fit
  (dev/quadseam2-hmm.R).
- **MINOR. An addition term whose value has the length of the new rows
  by coincidence is read row by row.**
  `vreal(rep_len(c(1, 3), 120))` on a 120-row fit is refused by
  `conditional_effects()` on its default 100-row grid, but accepted at
  `resolution = 120`, where the fitted rows' values pair with grid rows
  they do not describe. Both `ce_aterms()` and `aterms_for_newdata()`
  accept any value of length 1 or n, so `predict(newdata = )` on 120
  rows reads the same way by construction (not run). A value that names
  no column of the new data cannot follow its rows; refusing such a
  term when it has length n and n is not 1 would close it.
  (`dev/silent-ce-probe.R`, `dev/silent-findings.md`, item 720.)
  CLOSED in the round of 2026-11-13 (lane silent2): a value of more
  than one row that reads no column of the new rows is refused by
  `aterms_for_newdata()` and `ce_aterms()`;
  `tests/testthat/test-newdata-aterms.R`.
- **MINOR. `anova()`'s same-data check compares a count of rows, not
  the rows.** A multivariate fit whose responses `subset()` rows 1 to 72
  of 80 and one whose responses take rows 9 to 80 both count 72, and
  `anova()` tests one against the other, on base and after the fix of
  item 1562 alike (`dev/reviews/silent-review-nobs.R`, case E: "ran").
  `loglik_nobs()` already builds the set of rows each fit reads;
  comparing those sets instead of their lengths would close it.
  (`dev/reviews/2026-11-11-silent.md`, MINOR 2.)
  CLOSED in the round of 2026-11-13 (lane silent2): `anova()` compares
  the values each likelihood reads, in row-name order
  (`loglik_rows_key()`); `tests/testthat/test-subset-rate.R`.
### From lane arspat

- **LOW.** `sar()` beside `ar(cov = FALSE)` is still refused, where brms 2.23.0
  fits it (`mu[n] += Err[n, 1:Kar] * ar`, then the SAR density of `Y`;
  `dev/arspat-out/brms-probe.txt`). A response holds one residual term
  (`frame$autocor[[resp]]`), and 33 readers in 11 files branch on
  `autocor_is_cond()` of that one slot, so carrying a `cov = FALSE`
  term beside a registered one is a change of the frame's shape, not
  of `sar()`. The `mi()` half of backlog 3903 is closed; `newdata2`
  stays open too.
  Read (2026-12-30): `frame$autocor` holds one term for each response, and
  33 readers in 11 files branch on it. Open.
- **LOW.** `confint_varcorr()` still gives `sar()`'s rho a raw-scale
  delta-method interval (backlog 3901). An interval on the logit chart
  of the term's bounds needs `lo`/`hi` carried through the five
  places that rbind or back-transform these rows (R/confint.R,
  R/methods-fit.R twice, R/multiple.R, R/autocor-latent.R).
  CLOSED in the round of 2026-11-13 (lane arspat2): type "clamped", the raw Wald interval with its ends held inside (lo, hi); coverage unchanged (0.935 at rho = 0.9, 5 x 5), a logit interval covered 0.665 (dev/arspat2-findings.md).
- **LOW.** On gaussian data a `student()` fit runs nu to about 1e9, where brms's
  program and frmtmb's density part by 1e-5 nats (`se_ar_student` of
  `dev/arspat-out/l1-all.txt`); at df 4 they agree to 1.1e-13. Likely
  Stan's `multi_student_t` head at a large nu (frmtmb uses
  `lgamma_shift_diff()`); not checked against an exact reference.
  CLOSED in the round of 2026-11-11 (lane arspat): not a frmtmb defect.
  At nu = 1e9 the naive `lgamma((nu + k)/2) - lgamma(nu/2)`, Stan's head,
  errs by -5.3e-7 (k = 3) and -1.1e-6 (k = 6) against the asymptotic
  series; `lgamma_shift_diff()` errs by at most 2.1e-14. One error per
  group over 30 groups is 1.5e-5 to 3e-5, the size of the gap
  (dev/reviews/arspat-review-se.log). Nothing goes upstream.
- **LOW.** `skew_normal()` with `se(s, sigma = TRUE)` beside `ar(t, g)` (the
  `cov = FALSE` latent residual) fits in frmtmb, on rellib-r20 and on the
  lane (logLik -89.9534 on `dev/arspat-l1d.R` case `skew_se_ar_cond`),
  where brms 2.23.0 refuses it ("Please set cov = TRUE in ARMA structures
  when including known standard errors"). Under `cov = TRUE` both fit it
  and the log density is identical to brms's program (2.8e-14 for
  `ar()`, 0 for `cosy()`, three points each). Parity question: refuse it
  as brms does, or keep it as a model brms will not write. Reported to
  the coordinator; behavior not changed.
  CLOSED in the round of 2026-11-22 (lane parity3): refused by name as brms refuses it (class frmtmb_autocor_se_latent); the Laplace fit was 5.40 nats above the exact marginal at its optimum, the slope 2.6 SE from the exact maximum (dev/parity3-findings.md).
- **MEDIUM.** `student()` with `fcor()` or `sar()` and `mi()`, plus a random effect
  such as `(1 | h)`: the exact Laplace correction `c(nu, n, m)` is off
  there (`autocor_seam_t_missing()` refuses it beside another integrated
  block), and the error is silent again. With the random-effect sd fitted
  at 2.9e-5, the error is -1.3614 nats, and `mi_laplace_note()` reads
  `tk = -0.927`, under its `|tk| > 1` gate. With a real random effect
  (sd 1.92) it reads -0.789, and the exact value is not known. Fix route:
  a message for this case, or a lower gate. Short check of the round's
  fix (dev/reviews/arspat-short-*).
  CLOSED in the round of 2026-11-13 (lane arspat2): exact; values no other density reads leave the fit, which takes the observed rows' exact margin (also REML, and gaussian with a random effect in sigma), equal to the dense margin to 4e-14 (for fcor() the observed-rows fit), faster than the latent values; 0.82.0 was 0.21 to 45.17 nats off (dev/arspat2-findings.md).
### From lane names

- **LOW. brms's derived `err[k]` columns are not in the draws** of a latent
  residual term (`ar(cov = FALSE)`'s states are brms's `zerr[k]` since
  this round; other latent terms keep `latent_state[k]`). brms saves
  `err` and not `zerr`. Adding them changes the draws' content, not a
  name. The rest of the 5087 bundle (a corrected estimate and logLik,
  `get_joint_cov()` on a new row's design, M7) stays open with it.
  CLOSED in the round of 2026-11-13 (lane parity2): frm_sample() draws carry err[k] (sderr * zerr under cov = FALSE, the residual otherwise); the corrected estimate, get_joint_cov() on a new row and M7 are filed again.
- **LOW. `ranef()` and `coef()` of a fit keep lme4's `levels x coefs`
  shape**, where brms's are `levels x 4 x coefs` summary arrays (the
  draws methods already return brms's). A user decision: the ML modes
  have no posterior summary to fill the 4, though `condVar` could fill
  `Est.Error`.
  CLOSED in the round of 2026-11-22 (lane parity3): levels x 4 x coefs arrays with brms's dimnames; Est.Error the conditional SD from the joint covariance (coef: of the sum), Wald Q columns, probs honored, condVar removed (dev/parity3-findings.md).
- **LOW. `ranef()` and `coef()` of a fit answer for an exact or approximate
  `gp()` term** (the field) and `coef()` of a fit without group-level
  terms returns the coefficient vectors; brms stops on both. Both are
  documented frmtmb behavior, kept.
- **LOW. `variables()` of a fit puts `b_Intercept` first under `0 +
  Intercept`**: brms keeps it in its `b` vector, so on a distributional
  model brms lists `b_sigma_Intercept` before it. Not measured; the rule
  reads the name, not the predictor's centering.
  CLOSED in the round of 2026-11-13 (lane parity2): a 0 + Intercept or center = FALSE intercept keeps its place among the b_, as brms orders it.
- **LOW. An exact `gp()`'s `zgp_<term>[i]` is not elementwise brms's**: z is
  taken in the farthest-first order of the positions, brms's in first
  appearance. An approximate `gp(k = )` keeps `b[i]` (its weights carry
  the spectral density; brms's `zgp` is standardized).
  Documented (2026-12-30) in ?frmtmb-gp. Open.
- **LOW. `insight::get_predicted()` on `multinomial()`** returns flattened
  counts where brms errors (from 3164, not done).
  CLOSED in the round of 2026-11-13 (lane parity2): get_predicted() refuses a multinomial or simplex fit by name (brms fails inside insight).
- **LOW. brms names an ordinal fit's `posterior_epred()` draw margin**
  `"1".."S"`; frmtmb.sample's is `NULL`, and brms's categorical one is
  `NULL` too (gated `test-sampling-ported.R`; dev/names-findings.md).
  The observation margin is `NULL` on both sides since this round.
  CLOSED in the round of 2026-11-13 (lane parity2): an ordinal posterior_epred() names its draw margin "1".."S" as brms; categorical stays NULL.
### From lane sampfront

- **LOW. The `loo_*()` functions refuse a subset of the fitted rows**, which
  `log_lik()`, `loo()`, `waic()`, `psis()`, `loo_model_weights()` and
  `pp_check()`'s `loo_*` types now take. brms computes them on
  `newdata`. Each row's leave-one-out value depends on its own column
  only, so the cut columns of the call without `newdata` would be the
  answer. `dev/sampfront-findings.md`, item 1.
  CLOSED in the round of 2026-11-13 (lane parity2): loo_epred(), loo_linpred(), loo_predict(), loo_predictive_interval() and loo_R2() take a subset of the fitted rows.
- **LOW. `frm(drop_unused_levels = FALSE)` keeps an unused level in the model
  frame only** (core). With `g` of 7 levels, 6 used, and `f` of 3, 2
  used: brms 2.23.0 `make_standata(drop_unused_levels = FALSE)` has
  N_1 = 7 levels of `g` and `y ~ f` has K = 3 columns (Intercept, fb,
  fc, the last all 0); `frm()` has 7 levels of `fit$data$g` but 6
  effects (`length(b)`, `ranef()` rows) and the coefficients Intercept
  and fb. So brms's draws hold `r_g[7,Intercept]`, from its prior, and
  frmtmb's do not; `frm_sample(drop_unused_levels = FALSE)` passes the
  value to `frm()` and inherits this. `dev/review-sampfront-dul.R`,
  `dev/sampfront-dul-probe.R`, `dev/sampfront-findings.md`, item 7b.
  CLOSED in the round of 2026-11-13 (lane parity2): the term keeps the unused level (N_1 = 7, as brms); the zero fixed-effect column stays dropped, filed as a decision.
- **LOW. `log_lik(newdata =)` of draws on a subset computes every fitted
  column, then cuts**: `draws_loglik_matrix()` runs `draws_row_loglik()`
  over all rows per draw and keeps `cols`, so `loo(newdata =
  d[1:10, ])` on a 100,000-row fit costs the whole model per draw. brms
  evaluates the subset rows only. The cut could move into the per-draw
  call. Review 2026-11-11 of lane sampfront, finding 6.
- **MEDIUM. A prediction rebuilds a group-level term's design under the
  session's contrasts, not the fit's** (core, `pred_design()`): fitted
  under `options(contrasts = c("contr.sum", "contr.poly"))`,
  `y ~ f + (1 + f | g)` predicts after the option is reset with
  "Random-effect design for `1 + f | g` does not match the fitted model
  (columns: (Intercept), fb vs (Intercept), f1)". The fixed part reads
  the stored `lp$contrasts`; the group-level `model.matrix()` takes no
  `contrasts.arg`. Found by the fix round's test of
  `test-laplace-draws.R` (case B). `dev/sampfront-findings.md`.
  CLOSED in the round of 2026-11-13 (lane silent2): each group-level
  term stores its contrasts (`re_term_contrasts()`), read by
  `pred_design()`, `mm()` and `re_formula`;
  `tests/testthat/test-predict-newdata.R`.
- **MEDIUM. Laplace draws give `conditional_effects(method =
  "posterior_predict")` an all-NA band** when only a distributional
  parameter carries the group-level term: `sigma ~ (1 | h)` (gaussian,
  student) or `shape ~ (1 | h)` (negbinomial), with `re_formula =
  NULL`. Six "NAs produced" warnings, and no refusal, on base and lane
  alike. The watch of that path reads the expected values, and the
  expected value does not read `sigma` or `shape`, while
  `posterior_predict()` on the same model refuses. Fix: watch the
  distributional parameters in that path, as `posterior_predict()`
  does. Reproducer and logs:
  `dev/reviews/sampfront-short-out/ce-lane.txt`, `ce-base.txt`.
  CLOSED in the round of 2026-11-13 (lane silent2): the watch reads
  every predicted dpar on the grid, as `posterior_predict()`'s does;
  frmtmb.sample `test-laplace-draws.R`.

### From the consolidation

- **`fitted()` of a zero-inflation or hurdle predictor at its end gives NaN
  standard errors with a warning** (MEDIUM, regression against 0.81.0;
  merged-build conflict of lanes boundfam and ppdraw). With `zi ~ x` on
  `zero_inflated_binomial()` (test-predict-draw-edge.R's `pde_zib_data(0)`)
  and `hu ~ x` on `hurdle_poisson()` with no zero response, the intercept
  runs to its limit and the slope is "undefined there". `fitted()` reads
  NaN Est.Error on 195 of 200 and 297 of 300 rows and warns that they
  move along a direction the fit does not determine; 0.81.0 reads 0 NaN
  (median Est.Error 0.1385 and 0.2375). `se_null_drop_held()` keeps the
  SEs only where every lost direction is held, and the slope is not
  held. The same on lane boundfam's own build; lane ppdraw's build alone
  gives 0.81.0's values. `dev/rel082-fitted-held.R`; the two warnings
  escape at test-predict-draw-edge.R:101 in every tier.
CLOSED at the 0.82.0 release (lane boundfam, consolidation fixes): a limit direction is NaN only where the quantity moves along it by more than 1e-6 of its standard error; `zi ~ x` and `hu ~ x` read 0 NaN, no warning.
- **Two student() rows of lane gpstop's sweep move on lane boundfam's
  build** (MEDIUM, to measure). `exp_a_student_n40_s2` falls from
  10.232192 to 9.068636 (code 1 with two warnings before and after) on
  the merged build and on boundfam's alone; `pow_a_student_n120_s2`
  falls from 55.665287 to -4.946904 on boundfam's build alone, and the
  merged build's second reading of the body brings it back to 55.633557
  (0.0317 short). Every other lane's build gives 0.81.0's values.
  `dev/rel082-log/kt/gpstop-out/attrib-sum.txt` (`dev/rel082-keytables.sh
  gpstop-attrib`).
CLOSED at the 0.82.0 release (lane boundfam, consolidation fixes): the quiet limit message has the subclass `frmtmb_limit_fit`, which the nonlinear-start restart counts as a flat direction; both rows read 0.81.0's values.
- **frmtmb.eam and frmtmb.ode have tests that need frmtmb 0.82.0 and
  floors that do not say so** (LOW). eam's test-defects.R (3 failures on
  0.81.0, the limit rule's text) and ode's test-ode.R (1 error, the
  `ranef()` layout) changed this round with no change to either
  package's code, so neither was bumped; a check of either against
  frmtmb 0.81.0 fails its tests.
CLOSED at the 0.82.0 release: frmtmb.eam 0.13.2 and frmtmb.ode 0.7.4 need frmtmb (>= 0.82.0).

- **LOW. Under `quadrature = TRUE` the stationary escape runs twice.** It
  runs on the Laplace objective before the rule is anchored (`quad_fit()`;
  lane quadseam measured that order as needed, item 828) and again on the
  rule (`fit_assembled()`). The second escape's record replaced the
  first's; since the release review the fit keeps both
  (`stationary_escape_keep()`). The cost of the second, measured by
  `dev/rel082-quad-escape.R` (`dev/rel082-log/quad-escape.txt`,
  `quad-escape-stall.txt`): skew_normal() with `(1 | g)`, 200 rows,
  `quadrature = TRUE`; on 40 symmetric data sets the Laplace escape ran on
  4 and the rule's on 0 (0 of 26.4 s of fitting); on 10 fits started at
  the stall (test-quadrature-defects.R's case) the Laplace escape ran on 2
  (gain 24.3 and 23.4) and the rule's on 0. The double cost was not seen;
  a fit whose Laplace escape returns to alpha = 0 would pay 2 restarts on
  the rule.
  CLOSED in the round of 2026-11-13 (lane quadseam2): not a defect. The
  rule's optimum can walk back onto alpha = 0 after the Laplace escape;
  skipping the rule's escape then left 3 of 45 skew normals 1.45 to 6.67
  below 0.82.0 (dev/reviews/quadseam2-review-esc2.R). The second escape
  stays, and on a fit off the point it returns at once.

- **LOW. The warning on an asym_laplace `y ~ x` fit's NaN fitted values
  misdescribes the stop.** On gaussian data the fit stops at false
  convergence (code 8) with every parameter "nocurv"; since lane
  boundfam's `jc_nan_lost()` its 100 of 100 NaN fitted values warn "...
  move along a direction the fit does not determine" (0.81.0: NaN in
  silence). A warning is right, but the curvature is unusable at a stop
  short of the maximum, which is not a direction the fit leaves
  undetermined. That a plain asym_laplace fit stops at code 8 is older than
  this round. `dev/reviews/rel082-short-probe1.R`, `short-p3.log`; release
  review, short check.
  CLOSED in the round of 2026-11-13 (lane selimit2): rows that read only
  "nocurv" parameters get their own words (se_pred_warn()).
- **LOW. `jc_nonest()`'s move test is local to the estimate.** A `zi ~ x`
  fit at zi's end (seed 7, slope -0.32) reads `predict()` at new x = -10
  as 0.099 with a finite standard error 0.049, but any zi slope in about
  (-7, 7) fits the data as well, since zi is about 0 on every observed
  row, and a slope of -3 makes the zero-inflation probability 1 at
  x = -10: the prediction there is not determined. The 1e-6 threshold
  reads the derivative at the estimate only. Rows at x = -30, -60 and -100
  are NaN with the warning. 0.81.0 reads the same. Release review, short
  check (`dev/reviews/rel082-short-probe1.R`, `short-p3.log`).
  CLOSED in the round of 2026-11-13 (lane selimit2): fitted() moves each
  limit direction over its level range (jc_limit_extrap()); x = -10 NaN.

## Filed at the 0.81.0 release (2026-11-10)

Gathered from the lanes' own sections of the round of 2026-11-09
(compat, code8, hollow; translator and support filed none here), then
the reviews' and the consolidation's items left for later. Lane
records: `dev/<lane>-findings.md`, reviews
`dev/reviews/2026-11-10-<lane>.md` (translator:
`dev/reviews/2026-11-09-translator.md`).

### From lane compat

- **MINOR. Two registered addition terms can claim the same key, and
  `frmtmb_register_aterm()` does not refuse it.** A term of arity k
  takes the keys `name1..k`, so `x` (arity 3) beside `x2`: `y | x2(z) +
  x(u, v, w)` lets x's second argument overwrite x2(z) silently (and
  then take x2's coercion); the other order gives a misleading
  "Duplicated addition term `x2()`" refusal. `a` (arity 12) beside `a1`
  does the same at a11 and a12. `frmtmb_register_aterm("reward1")`
  beside reward, or `"vint1"` beside core vint(), is accepted. It
  predates the lane, and no shipped extension collides. Fix:
  `frmtmb_register_aterm()` refuses a name whose keys (`name`, or
  `name1..k`) equal a key of another registered term or a core key
  (`vint<k>`, `vreal<k>`, `trunc_lb`, `trunc_ub`, `cens_y2`,
  `se_sigma`, `mi_sd`, `thres_gr`) (`dev/reviews/2026-11-10-compat.md`,
  round 2, R1).
  CLOSED in the round of 2026-11-11 (lane silent): refused at
  registration as proposed; `tests/testthat/test-parse.R`.

### From lane code8

- **MINOR. A Cholesky row held at its edge loses every entry's SE,
  though the row's direction is determined.** se_edge_cor() holds a row
  of a `us()` block of three or more as a whole when its largest entry
  is past the clamp and doubling the row does not move the
  log-likelihood. On test-brms-names-specials.R's `(1 + poly(x, 2) |
  g)` under `normal(2, 0.001)` on one sd, row 3 stops at (808, 1814),
  and theta_5 and theta_6 both lose their SEs, although the row's
  direction carries cor(Intercept, polyx22) = 0.41, which the data
  determine; only the row's length (its share, going to 0) is at the
  boundary. Reporting it would need the row in polar coordinates
  (direction and length) for the SE (dev/code8-findings.md, fix round;
  review of lane code8, fix round short check, note 1).

- **MINOR. Under a weak prior, two ridge stops just short of the
  maximum lose the gradient warning.** Through the Ritz-flat exception
  of headroom_ritz_flat(), `c0 + exp(a)^k` with `normal(0.5, 1000)` on
  k: stops 1.9e-4 and 1.23e-3 short of the maximum give no gradient
  warning, where 0.80.0 gives one. From 0.00316 short upward every stop
  warns on both builds, and no stop gets the converged-at-maximum
  message. The difference is at the `grad_tol` scale (1e-3)
  (dev/review-code8-fix-ridgeprior.R and -ridgeprior2.R; review of lane
  code8, third fix-round check).

### From lane hollow

- `loo()`, `log_lik()` and the other leave-one-out functions of draws
  refuse `newdata` that is a SUBSET of the fitted rows, where brms gives
  those rows' pointwise values (brms 2.23.0 on its example 6: 20 rows,
  max 3.75e-4 from `loo(fit)`'s rows, the noise of its gp re-prediction).
  The refusal is because rows are matched by value: a subset cannot be
  placed among the fitted rows unambiguously where rows repeat and a
  per-row latent value (`me()`, `mi()`) or an autocorrelation neighbor
  enters. For a model with none of those terms, a match on row names
  (`fit$data[1:10, ]` keeps them) followed by a check of each variable's
  value would place the rows; identical rows then have identical
  `log_lik()` columns. Then the answer is those columns of the fitted
  `log_lik()`. Review `dev/reviews/2026-11-10-hollow.md`, item 3;
  `dev/hollow-findings.md`.
CLOSED in the round of 2026-11-11 (lane sampfront): a subset is placed by row name, or else by
  value on the fitted row equal in every variable the model reads.

### From the reviews and the lanes' records, left for later

- **MINOR. The live-row instrument does not count a conditional row's
  refused half.** `dev/equiv-flow.R` scores "refusal correct" when both
  packages refuse and the live row is "conditional". A conditional row
  whose spec was meant to meet the working half, where both packages
  refuse, then passes without a flag; the reason text names it, the
  summary does not count it. A generated count line would make such
  pairs readable (review of lane compat, round 2, m2 cost note).
  CLOSED in the round of 2026-11-13 (lane hygiene): dev/equiv-summary.R prints a
  generated count of such pairs (0 in the 0.82.0 record).

- **MINOR. Floors outside a support that a reader still sees.** With
  `row_lpdf(exact = TRUE)` in place, the eam floors
  (`wiener-family.R:986`, `:1059`, `:1070`, `:1108`, the contaminant,
  `wiener-gng.R:642`, `lba.R`, `rdm.R`, `gddm.R:1527`), frmtmb.survival's
  `sv_floor_pos` and caps, the ordinal mixture's gap floor
  (`.gap_floor`) and `log1m_exp_ad()`'s window floor can be made exact
  for a reader through `exact_support()` without touching their fits
  (`dev/support-findings.md`, the survey table, rows "not changed").
  CLOSED in the round of 2026-11-13 (lane silent2): the ordinal gap
  floor is exact for a reader; the rest is refiled, narrowed, under
  "From lane silent2" (`dev/silent2-findings.md`, item 5524).

- **Translator gaps the survey still has** (`dev/translator-findings.md`,
  section 9): an mv mixture's `theta_<resp>` (p005), `mo()` outside mu
  (`simo_<dpar>`, p030), an unpredicted `nu` in a multivariate student
  model (p068), `tmp_xi` with a predicted xi, an ordinal mixture with
  shared thresholds (`order = "mu"`), and `gr(by = )`'s sd matrix (the
  audit's by-group branch has no pair to read). The first three agree at
  L4 by the optimizing route.

- **The code-8 message on ubuntu needs CI.** `test-se-reparam.R:554`
  warned "false convergence (8)" at the maximum on every ubuntu job of
  0.80.0; on this machine the fit stops at code 0 under reference BLAS
  and OpenBLAS 0.3.26 alike (`dev/code8-aexp.R`), so the new message
  there is not seen here (`dev/code8-findings.md`, OpenBLAS runs).

- **MINOR. `loo()`, `waic()` and `psis()` of draws stop on a `-Inf`
  cell, by decision.** With the exact reader, a draw that puts a
  `gen_extreme_value()` row outside its support gives `-Inf` in
  `log_lik()`. At the release all three stop with one error of class
  `frmtmb_loglik_not_finite` (`loo_check_finite()` in frmtmb.sample's
  `loo_matrix()`), as brms 2.23.0 stops on its `NaN` there ("NAs not
  allowed in input"). Before that, `loo()` and `psis()` stopped in the
  loo package ("All input values must be finite or -Inf": loo 2.10.1's
  `validate_ll()` refuses the `+Inf` that `-Inf` becomes in the
  importance ratios) and `waic()` gave an elpd of `NaN`
  (`dev/rel081-loo-inf.R`). Seen only on a draws object built by hand
  (`dev/rel081-loo-exact.R`). A sampled scalar `xi` cannot reach it:
  brms's `tmp_xi` chart keeps every fitted row inside the support.
  Where the chart is blocked (a predicted `xi`, a `cens()` or `trunc()`
  term, a second GEV response, a mixture component) the sampler reads
  the fitted objective, which is continuous across the end of the
  support and falls by 1e8 per unit of `t` outside it, so a draw
  outside must lie in a band about 1e-8 wide: 0 of 44,000 draws in 22
  such fits (release review, finding 2). Left: nothing, unless a model
  is found whose draws reach the band.

## Filed at the 0.80.0 release (2026-11-06)

Gathered from the lanes' own sections of the round of 2026-11-06,
then the reviews' items left for later. Lane records:
`dev/<lane>-findings.md`, reviews `dev/reviews/2026-11-06-<lane>.md`.

### From lane ci

- **`grad_headroom()` gives no usable headroom on three ordinal nl fits.**
  In `test-nl-family.R`, the nl fits of `cumulative()`,
  `hurdle_cumulative()` and `acat()` read a maximum gradient of 4.20e-4,
  1.81e-4 and 1.41e-4 with headroom NA (wt-ci-lib, reference BLAS,
  `dev/review-ci-nlhead.R`, log `dev/review-ci-nlhead.log`). The cause is
  `b0`, which is not identified against the thresholds. With NA headroom
  the gradient alone decides the warning, so each fit is a factor of 2.4,
  5.5 or 7 from the `grad_tol` of 1e-3. On ubuntu, hurdle_negbinomial's
  gradient moved by a factor of 4.1 (4.89e-4 here, 0.00201 there) and
  warned. The "Large maximum absolute gradient" warning is not in the
  file's allowed list, so on such a platform it would escape as a WARN
  and fail nothing. The review's suggested fix is in `grad_headroom()`,
  not in the test: measure the headroom off the exact alias. Not fixed
  by lane ci (`dev/reviews/2026-11-06-ci.md`, minor 1).

### From lane latperf

- **A latent residual beside many levels on `hu` or `zi`: `fitted()` costs
  about levels x rows.** The pairs (latent of `mu`, level of the gate) are
  outside the pattern of the factor of `Q_rr`, and each level costs one
  column of `W`. One poisson series, `ar(cov = TRUE)` on `mu`, 32000 rows:
  3.5 s at 500 levels, 6.8 s at 4000, 24.1 s at 16000 (3.25 s at 50). Route
  suggested by the review: add the pairs the rows load to `Q_rr` as
  structural zeros before factoring, so they are in the pattern and the
  selected inverse holds them. Record: `dev/latperf-findings.md`, "Fix
  round".

### From lane fitedge

- **An exact `gp()` in a body multiplicative in the field's parameter stops
  short with no warning.** `a * exp(b * z)` with `a ~ gp(x)`: 12 fresh rows,
  4 short on 0.79.1 and 3 on the lane, worst -44.10 on both (E wig n 120
  seed 1: 29.30 against 73.40), conv 0, no warning. The logistic body
  `a / (1 + exp(-b * (z - c)))`: 2 of 12 short, worst -14.72, both builds.
  `a * exp(b * z)` with `b ~ gp(x)`: 1 of 12, -5.24. The body start
  (`gp_body_start()`) linearizes at the template's zeros, where the field's
  scale `J_a` is not the fit's. Designs: `dev/review-fitedge-designs.R`,
  `set.seed(52000 + 100 seed + n + 10 design + curve)`.
CLOSED in the round of 2026-11-11 (lane gpstop): the body is linearized again at the fit's optimum (`gp_body_relin()`); E wig 120 2 and L wig 120 2 reach the best start (dev/gpstop-findings.md, item 1).
- **`frmtmb_latres_laplace` is decided by rounding.** On 3 of 21 pairs of an
  unread `mi()` response and its weight-0 spelling, it fires on one spelling
  and not the other, every estimate equal to 7 digits (lognormal `ar(t, g)`
  seed 1, Gamma `ma(cov = TRUE)` seed 3, weibull `ar(cov = TRUE)` seed 3;
  `dev/review-fitedge-mi.R`, `set.seed(73000 + seed)`).
- **`frmtmb_latres_laplace` fires on lognormal, where Laplace is exact.**
  `y | mi() ~ x + ar(t, g, cov = TRUE)` and its weight-0 spelling, seeds
  40401, 40403, 40405 (`dev/fitedge-mi-latres.R`): "no curvature to read its
  first-order correction" and "moves log(sderr) or ar[1] by 0.4". The
  correction differences `h3`, `h4` that are 0 in exact arithmetic, against a
  covariance near singular where sigma and sderr trade off.
  CLOSED in the round of 2026-11-13 (lane quadseam2): `latres_quadratic()`
  drops the warning where every row's log density is quadratic in eta:
  lognormal 0 of 10 fits (1 on 0.82.0), bernoulli 3 of 3 kept
  (dev/quadseam2-latres.R).
- **skew_normal with three bodies (mu, sigma, alpha) stops 68 to 86 nats
  short on 3 of 16 rows**, with a false-convergence warning, on 0.79.1 and the
  lane alike; 2 more are 1.2 nats short with only a standard-error warning
  (`dev/review-fitedge-nl.R tri`, `gen(seed * 100 + 7, slope)`, seeds 1 to 4,
  slopes +-0.6).

### From lane nlstart

- **`y ~ x` at y about 1e6 with a `normal(0, 1000)` prior on the slope
  takes the lower of two posterior modes**: -2932.63 against -2462.96 for
  the body spelling `a + b * x` with the same priors, on seeds 6201 to
  6203 and on both rellib-r18 and the lane's build. Not fixed: the linear
  spelling has no restart. `dev/reviews/2026-11-06-nlstart.md`, "Filed,
  not this lane's"; `dev/review-nlstart-prior.R`, rows `apbx 1e6 1000`.
  CLOSED in the round of 2026-11-11 (lane nlstop): a coefficient more than 4 prior scales from its prior's location gets a restart there; the three rows read the body's -2462.96, -2466.22, -2457.56.
- **Profile intervals at x near 1e-20 are `NA`** on the linear and body
  spellings and on both builds (same review).

### From lane bigx

- **A bound on class `Intercept` holds the natural intercept; brms and
  frmtmb's own priors read the centered one.** Present on 0.79.1 and on
  the lane build. `x = z + 10`, `set_prior(..., class = "Intercept", lb =
  3)`: frmtmb holds the natural intercept at 3.0000 and the slope falls
  to 0.1985 from lm()'s 0.4100. brms 2.23.0 declares `real<lower=3>
  Intercept; // temporary intercept for centered predictors`, where the
  bound binds nothing; a normal prior on `Intercept` is on the centered
  intercept in frmtmb too, so the prior and its bound read different
  parameters (dev/reviews/2026-11-06-bigx.md, short check, B1,
  `dev/review-bigx-fx-brms.log`). A brms parity defect. Fixing it also
  removes the case in which a bounded intercept keeps an ill-conditioned
  design in natural coordinates (`opt_coords()`, warning class
  `frmtmb_ill_design`): with `lb = -1e7`, which binds neither intercept,
  poisson `y ~ (x + 1e6) + (1 | g)` is still 6.3 to 7.6 standard errors
  off and 19.6 to 30.9 short, now warned. Not fixed in this round.
  CLOSED in the round of 2026-11-13 (lane priors2): lb/ub on a centered class Intercept is refused (brms bounds the centered one); the centered box itself is filed below.
- **"False convergence (8)" at the maximum: a classed message, not a
  warning, where the fit is known to be at it.** The review of lane
  bigx (dev/reviews/2026-11-06-bigx.md, confirmation) recommends: when
  nlminb stops at code 8, warn only unless the Hessian is usable, every
  standard error is finite and the Newton gain from the stop is below
  1e-5; then give a message of its own class (for example
  `frmtmb_converged_at_max`), and keep the warning whenever the
  curvature is unusable. Its battery (products and powers of shifted
  columns at 1e4 to 1e6, seeds 41 to 45; `y ~ w` at 1e7 to 1e9,
  gaussian and poisson, seeds 901 to 910; the raw polynomials): 29 of
  90 fits stopped at code 8, all at the maximum (4.3e-8 below to 2.3e-5
  above the centered fit), none with another warning, Newton gains
  from 2.0e-9 to 9.9e-6. A bound of 1e-6 would still warn on at least 3
  correct fits; 1e-5 on none. Every short stop in that review's
  batteries carried a gradient or Newton warning, not the code-8 text
  alone. A separate change: it touches every code-8 fit (19 core test
  files name "false convergence"), and needs a battery with a short
  code-8 stop to show the gain test still catches it.

### From the reviews, filed at the release

- **NIT. `design_center()` centers `0 + w1 * w2` at offsets of 1e5 and
  1e6**, a design that does not span the constant, because its absolute
  tolerance (1e-8 per row on the raw columns) counts the constant as in
  that span. The rank decision and the fit are right on all 6 fits
  (seeds 1 to 3, against `lm()`; release review of 0.80.0, short check).
- **MINOR. A nonlinear fit that ends on a ridge to a linear limit can read
  finite standard errors in the body's Jacobian basis, and then nothing
  says it is not a maximum.** binomial `Vm * xp / (K + xp)` (review of
  lane nlstart, fresh row mm 22) slid from K 9.8e7 to 1.1e8 and lost the
  standard-error warning (release review of 0.80.0, item 1). The refit of
  a saddle restart does the same: bernoulli `sig4` seed 55 of the review's
  fresh2 rows reads -189.696351, 2.8e-4 below the best start, silent, where
  0.79.1 warned of its gradient (release review, short check). 0.80.0 keeps
  the second descent off the refit of a sign probe's winner; a ridge test
  that does not go through the standard errors would close the rest.
- **MINOR. Products and powers of columns shifted by 1e6 under an ordinal
  family stop 8.6 to 28.6 short, with warnings** (release review of
  0.80.0, item 2): the thresholds take the intercept's place, so the
  centered rank test and the capped warning do not reach the design.
- **NIT. `nl_local_message()` reads `stats::logLik()`**, which stops under
  REML with a prior on the fixed effects. It is unreachable under any
  prior (release review of 0.80.0, item 9).
  CLOSED in the round of 2026-11-11 (lane nlstop): the message reads logLik_penalized(), which does not stop there.
- **UPSTREAM, for the user. Ask TMB upstream to export `solveSubset()`
  and a tape-size accessor (`info()`); user will raise it later.** 0.80.0
  keeps both reads: `solveSubset()` through `get0()` with a correct
  fallback (latent residuals' selected inverse), `info()` through
  `getFromNamespace()` (nested quadrature's memory guard). Nothing is
  posted.
- **MINOR. A binding `uniform(0, 0.2)` on a slope with no `lb`/`ub` fails
  with "NA/NaN gradient evaluation"**, on 0.79.1 and on 0.80.0 alike.
  With `lb = 0, ub = 0.2` the fit holds the slope at 0.2. brms would want
  the bounds; frmtmb could set them from the uniform's support
  (dev/reviews/2026-11-06-loglik.md, short check, item 2;
  `dev/review-loglik-unifbase.R`).
  CLOSED in the round of 2026-11-11 (lane priortab): boxed where the density is positive at the end.
- **MINOR. A switch in `frmtmb_control()` for the nonlinear sign probe.**
  0.80.0 has `options(frmtmb.nl_sign_probe = FALSE)` only; a control entry
  would travel with the fit (nlstart decision, brief of the 0.80.0
  release).
- **MINOR, cost. `pbeta()` may be cheaper than the summed CDF** for the
  binomial and negative binomial OSA residuals on the tape. Default OSA on
  a 2000-row poisson `(1 | g)` fit took 41.9 s (dev/reviews/2026-11-06-osa.md,
  short check, item 2).
  CLOSED in the round of 2026-11-13 (lane famend): measured and not adopted: RTMB::pbeta() is 12.6 times cheaper per sweep, but on the one-step tape of a binomial (1 | g) fit it gave 704 of 800 non-finite residuals, and its log tail is -Inf at size 2000 (dev/famend-cost.R).
- **MINOR. Fractional weights on a continuous response give `NA`.** The
  one-step CDF of a fresh copy of the row is defined there (`U = 0`) and
  could be returned; for a count `NA` stays right (osa review, item 8).
  CLOSED in the round of 2026-11-13 (lane famend): a continuous response read off its CDF gives the fresh-copy residual for a weight in (0, 1); gaussian rows match qnorm(F(y)) to 2.3e-15, and a count keeps NA (dev/famend-osa.R).
- **MINOR. Nested quadrature: an unsettled fit can carry a
  log-likelihood error of a few 1e-2** (1.7e-2 near separation, 6.2e-2 on
  70 of 72 ones). The lane then made the warning give the rule's own
  error (0.043 on the near-separable design, against 1.7e-2 measured),
  calibrated binomial, lognormal, von_mises and beta_binomial (predicted
  over measured memory 1.22 to 1.61 over 20 families) and refused
  `profile(fit)` with no `parm` by class, after the short check
  (dev/nestquad-findings.md, "Fix round 2"; not reviewed). What remains:
  the error itself (dev/reviews/2026-11-06-nestquad.md, remaining items).
- **MINOR. `fitted()` under a draw on a periodic body:** `y ~ sin(a)^2 + c`
  at `a = 0` with a draw sd of `10 pi` read 0.509 against 1.009, silent,
  on the reviewed build (dev/reviews/2026-11-06-readers.md, confirmation).
  The lane then stepped at irrational multiples (unreviewed); on 0.80.0
  the row reads 0.8826 under `frmtmb_mean_unsettled`. The rule cannot
  integrate `cos(20 pi z)`. Q1 of that review
  stays for the user: the 11-node value under `frmtmb_mean_not_finite`
  reads 222685 on a lognormal mixture at link sd 0.555, where
  brms-style draws read about 2.5.
  CLOSED in the round of 2026-12-05 (lane silent3): Q1 only, by the user's decision: the row reads NA under the warning (BREAKING); the periodic-body part stays open.
- **MINOR. A probe win can return a quieter lower maximum:** bernoulli
  Michaelis-Menten seed 55, 1.84 short at code 0, silent, where 0.79.1
  was 2.29 short with 2 warnings; NEWS says so
  (dev/reviews/2026-11-06-nlstart.md, third short check, MINOR 1).
  CLOSED in the round of 2026-11-11 (lane nlstop): the fit is the linear limit (1.7e-5 below y ~ 0 + xp) and now warns (frmtmb_nl_limit); the "higher maximum" is a pole at K = -max(xp) under false convergence.
- **QUESTION. A user `vcov =` over the coefficients alone holds the
  group-level effects fixed, with a warning** (decided for 0.80.0). The
  alternative is to carry it through `J` with the model's own
  variance-parameter block (dev/reviews/2026-11-06-mfxse.md, m3).
- **QUESTION. Pooled D1 under a prior** runs as a Wald test at the MAP; its
  nominal size is not guaranteed (statistic 1.125 against 2.084 without
  the prior, seed 702). Kept with a caveat for 0.80.0
  (dev/reviews/2026-11-06-loglik.md, short check, remaining).
- **MINOR, CI. stan-next has a 150-minute job limit with a 120-minute
  step limit**, so a wedged identity tier after a slow setup cancels the
  job and skips the gp and methods tiers (dev/reviews/2026-11-06-ci.md,
  fix round, MINOR 1). A cold identity tier that hits its limit saves no
  compiles (same review, NIT).

## Filed at the 0.79.1 release (2026-11-05)

- **`residuals(type = "osa")` on `binomial()` reads NaN with no warning.** 11 of
  150 rows at 10 trials, RTMBdist 1.2.0, seed 9; `poisson()` and `negbinomial()`
  read 0 of 150. `beta_binomial()` read 21 of 150 through RTMBdist 1.2.0's new
  route, so 0.79.1 refuses it. The default `oneStepGeneric` integrates a discrete
  response with no `discrete = TRUE`; `oneStepGaussianOffMode` read 150 of 150
  finite on `beta_binomial()`. Fix both and lift the refusal.
- **The local library held RTMBdist 1.1.0 at the 0.79.0 release; CI took 1.2.0,**
  published 2026-10-31, inside the round. CI went red on it. Compare the library
  with CRAN before the final suites of a round. Reread RTMBdist-5 in
  `dev/upstream-bugs.md` against 1.2.0's NEWS.
- `test-nl-family.R:93`, `hurdle_negbinomial`: large gradient warning, 0.00201 at
  `shape_(Intercept)`, on ubuntu release only. It does not fail the test.
- **pkgcheck reports findings again.** Up to 0.78.0 it stopped in its own summary
  step (`writeLines(md[1:(s_break - 1)])`) before it reported. From 0.79.0 it
  reports. The `frmtmb-gp` page had no `@return` and no `@examples`; fixed after
  0.79.1. Still open: `<<-`, 74 uses in 21 files under `R/`, most of them closures
  that append to a list one row at a time. Replace them with a return value or an
  environment the caller owns. pkgcheck stays red until this is fixed.
- A core test must not skip on an extension. The skip gate fails it, and the gate
  runs only after a check that passes, so 0.79.0's other failures hid
  `test-nl-family.R:270` until 0.79.1.
- test-coverage was cancelled at its 90-minute limit on 0.79.1 twice: apt read
  Azure's Ubuntu mirror at 29 kB/s, so setup took 44 minutes, and "Measure
  coverage" needs 74. Put the limit on that step, not the job.

## Filed at the 0.79.0 release (2026-11-04)

Seven lanes off d5d0056d (frmtmb 0.78.0), merged onto d5d0056d
(`dev/round-20261104.md`). What each lane, its reviewer or the consolidation
filed and did not fix, with the record to read. Nothing was posted upstream.
The list in `dev/upstream-bugs.md` is renumbered: brms-45 to brms-50, RTMBdist-5,
Stan-2 and TMB-5 are not reported.

**Closed by this release**: the survey's D1 to D8 of the 0.78.0 section
(`dev/equiv-findings.md`, section 4), and the exact `gp()` L1 gap, which was the
translator's order of the positions.

### MAJOR

- **First of the next round. `marginaleffects`' `predictions()` and
  `avg_slopes()` standard errors ignore variance components on every model with
  a group-level term.** `avg_predictions()` is off on 77 percent of 168 fits,
  `avg_slopes()` on 52 percent, levels on 67 percent; poisson with `(1 | g)` reads
  .0774 against .2019. The warning `frmtmb_interop_se_part` states it and does not
  fix it. `dev/review-predread-r2-mfxrate.R`.
- **poisson `x + 1e6`: the Laplace slope is off by 5.4 to 9.3 standard errors,
  silent on 2 of 3.** `dev/reviews/2026-11-02-impsamp.md`.
- **bernoulli `residuals_osa` near -3.7.** `dev/reviews/2026-11-02-latres.md`.
- **`b1 (1 - exp(-b2 x))` under gaussian is about 70 nats short at code 0, no
  warning, 5 of 5 seeds; 16 of 450 nl rows are short of random starts (22 before
  the release's restart fix).** -601.79
  against -530.47 at seed 101. brms's 6 starts miss it too.
  `dev/reviews/2026-11-02-nlfix.md`, "Filed, no change asked".
- **`ar()` on a step field is 25.9 nats short, student -11, under the exact
  `gp()`.** Named in NEWS, Limits, by decision. `dev/reviews/2026-11-03-ncgp.md`.

### MINOR and performance

- `fitted()`, `residuals()`, `frm_linpred(se.fit)` on a latent residual are not
  sparse: 984 s at 8000 rows.
- `fitted()` on a new RE level reads below the mean by a factor of 1.649 at sd 1.
- `a * x` with x near 1e-20 is silent: -299.33 against -272.50 on both builds
  (`dev/review-nlfix-c9.R`, seed 6201).
- `avg_slopes()` standard error on a gaussian field.
- The first-order Laplace correction's shift could fit, not warn: median log
  `sderr` error 0.106 to 0.010 on fresh designs. A feature for a later round.
- The marginal tape's Hessian for the SE check: 0.87 s against 11.3 s at 500
  positions.
- A `disc` saddle beside a `mu` ridge: -377.03 at code 1, with its warning, against
  -371.54 from a start.
- `conditional_effects()`'s band for a category under `me()`: 0.197 to 0.296 on
  category 3.
- `se__` of `conditional_effects()` is on the link scale on lognormal and hurdle
  fits, 0.068 against brms's 0.519, and 0.102 against 0.809 on poisson.
- **Move latres's `mi()` refusal after `mi_ml_frame()`**, to fire on
  `length(rows) > 0`, against a test. Its reason is false when every missing row
  is unread, and nobody has measured the case with read rows.
- Nested quadrature: an exact route for more than one RE block
  (0.73.0 refuses it).
- A `me()` term on another predictor than `mu` beside a latent residual on `mu`:
  the `me()` draw on that predictor is not read there. The latent wins, since the
  draw moves those means by 0.01 to 0.1 percent (`R/me.R`, `me_row_loads()`).
- `conditional_effects()` on a body whose `nlpar` reads `me()` stops, a regression
  from 0.78.0: the chain rule through a body is not written.
- Above `frmtmb.latres_dense_rows` rows beside another block, `fitted(newdata)` standard
  errors are `NA`, with a message. A sparse joint covariance would close it.
- `frm_sample()`'s `posterior_epred(newdata, allow_new_levels = TRUE)` refuses a `me(gr =)`
  new level ("cannot predict a grouping level the fit did not see"), where `fitted()` and brms
  answer: 8.051 and 7.979 at one row, seed 7511. It is loud.
- A saved fit after `fitted()` at 2000 rows on a latent is 30 MB, about the dense
  covariance.
- `lognormal`, `me()` on `mu` and `sigma`, sx .8: `Est.Error` 207 against Monte Carlo
  3.56 at one row, with `Estimate` fine; not traced. A latent plus one `me()` on two
  predictors: `hurdle` `Est.Error` .117 against .139, `lognormal` mean -2.5 percent.
- `gp()` in a body: 1.12 nats short of the linear spelling at conv 0 on one of 4
  designs. A body's `Est.Error` is `NA` with no message, a gap against brms.
- `me(x, sx) * me(z, sz)` on a nonlinear link is read at first order; stated in
  `?fitted`.

### From the lanes' records

- refuse: the `lb = 0` of the `sd` and `sigma` class rows (filed at 0.78.0); a
  translator rule for `sigma ~ s(z)` and for `tmp_xi`; class `sd` on `car()` and
  `spde()` keeps its old spelling, `sdcar` stays refused by name.
  CLOSED in the round of 2026-11-11 (lane priortab): the `lb = 0` part only: brms's bounds on both routes.
- impsamp: crossed factors under `importance =` stay refused; a heavy-tail guard
  for hard binary designs (sd 0.67 at 512 draws); poisson `x + 1e5` false
  convergence with NaN SEs, tape condition number 9e18; MCSE by pairs.
- latres: `variables()` on draws lists `latent_state[k]`, where brms has `zerr[n]`
  and `err[n]`; a corrected estimate and logLik (Laplace + C, `theta + shift`);
  `get_joint_cov()` on a new row's design, which reads `V` of the outer parameters
  alone, and M7.
CLOSED in the round of 2026-11-11 (lane names): the names part only: ar(cov = FALSE) states are zerr[k]; err[k], the corrected estimate, get_joint_cov() on a new row and M7 are filed again.
- nlfix: `simulate()` on `beta_binomial()` stops if a fitted mean rounds to 0 or 1;
  `frm_allfit(start_from_mle = FALSE)` reports bobyqa "failed" on a body's fit from
  zeros; `Beta()`, `dirichlet()` and the inflated Beta forms keep raw `lgamma()`
  differences; `a + b * x` at y about 1e6 is -3045.62 against -1658.76 linear, at
  code 0; `frm_curve()` on a linear `cov = FALSE` is an internal error, and on a
  body it omits the shift.
- predread: `posterior_predict()` on draws gives one R warning per draw on a row of
  `NA`; `frm_lp_basis()$extra_var` is finite on a row of `NA` in `x`; `predict()`'s
  `Estimate` reads `NaN` there; `predictions()` gives 9 to 13 warnings of the `me()`
  class, one per perturbation.
- ncgp: the gaussian closed form (a recommendation); the drawn route at `sigma` at
  or below 1e-3 on small n stays unconverged at parity with brms, and
  `laplace = TRUE` is the route there.

## Filed in the pruning round (2026-12-29)

- MEDIUM (speed; Beta with trunc() and a group term): a fit at n 90 to 120
  takes 329 to 368 s with `starts = 0` and 1,608 to 2,142 s on the defaults
  (fuzz plan seeds and rows 20260901/58, 20260901/44, 20260904/39,
  20260902/256; `dev/prune-slow.R`, on a loaded machine). 98 percent of the
  time is in the tape's derivatives: the incomplete beta function under the
  Laplace approximation. The same model with no group term takes 1.7 s at
  n 90. A Gamma with trunc() takes 79 s and 521 s (20260904/217).
CLOSED for the incomplete beta (R/ibeta.R, dev/ibeta-findings.md): 20260901/44
  takes 15 s with `starts = 0` and 96 s on the defaults, 20260902/256 14 s and
  104 s, at the same logLik. The Gamma is open.
  Gamma (2026-12-29): LOW. 20260904/217 takes 27 s with `starts = 0` and 160 s on
  the defaults. A plain truncated Gamma with (1 | g) at n 100 takes 3.3 s, less than
  a truncated Student on the row atomics (4.1 s), so atomics would gain nothing.
- MEDIUM (speed): student() with trunc() and `(1 | g)` at n 200 takes 105 s
  on the defaults, 175 s before R/ibeta.R (`dev/ibeta-fits.R`, case
  student). At n 100 the start check is 53 of 59 s and the quadrature 38
  percent of the profile. At a shape of 1/2 its range is up to 50 logits,
  10 panels; panels that grow away from the peak would need about 4.
  LOWERED to LOW (2026-12-29): at n 100 it takes 4 s with starts = 0 and 42 s
  on the defaults.
- MEDIUM (false alarm): gaussian `y ~ x + (1 + x | g)` on a year column with
  a block of zeros warns at its maximum on 3 of 5 ulp draws, and is quiet on
  2. Measured by c-slope-zeroblock-year.
CLOSED (2026-12-29): the correlation is at -1 on every draw and nlminb stops at
  code 0 or 8 by rounding. The code-8 rule refused any lost standard error, and
  the boundary-stop rule refused a gradient above `grad_tol`, 0.0075 to 0.011
  here by rounding. A stop with a Newton gain within `conv_at_max_tol` and only
  boundary standard errors lost is now a boundary stop
  (`conv_se_boundary_only()`), quiet on 5 of 5 draws.
- MEDIUM (silent; family parameter on a plateau): a fit whose shape stops on
  the plateau past an interior maximum could be called the family's limit,
  with a message and no warning, 6.9 short (d-nb-cens-start30 and -start40
  with a density free of rounding noise).
  CLOSED (2026-12-29): `se_limit_dir()` read the way back at 2 units and at
  zero only. It now walks it, and a higher point there is no limit. The fit
  still stops there: it warns, it does not recover.
- LOW (false alarm): gen_extreme_value(link_xi = "identity") at a true
  maximum, xi = -0.999092, code 0, warns frmtmb_cert_undetermined on 5 of 5
  draws. The near-edge message is not said there. Measured by
  c-gev-near-edge.
  CLOSED (2026-12-30): the flat test asks whether the curvature is real
  along its direction. The near-edge message stays.
- MEDIUM (false alarm; same fit): rounding put 1 of 10 ulp draws 2e-7 from
  the maximum, where the slope in xi reads 0.17, and gev_xi_edge warned. It
  failed the macOS check of d7eea22a (test-family-fitend.R).
  CLOSED (2026-12-29): a slope above 0.1 is read again one Newton step on
  (`dev/gev-edge-slope.R`: at most 0.004 at the maximum, 60 draws; above 34 or
  not finite on 338 edge fits). The warnings of 320 simulated fits are the
  same as before.

### From the backlog workers of 2026-12-30

- MEDIUM. **A plain skew_normal() fit stops at an interior maximum below the
  half-normal limit.** `y ~ x`, 100 seeds each, certified with no warning:
  34 fits at n = 60 and alpha 5 (up to 2.07 below), 33 at alpha 10 (up to
  2.49), 7 at alpha 2; at n = 150, 4 at alpha 5 (up to 3.05) and 23 at alpha
  10; none at n = 400 and alpha 2 or 5. The quadrature routes check for it
  (`skew_limit_check()`). The Laplace route with random effects is not
  measured. Whether to say so is the user's decision.
  CLOSED (2026-12-30): a message where the fit is below the limit, with 0
  false and 0 missed in 680 data sets against a one-dimensional search. Not
  read with a prior, REML, cens(), trunc(), se() or a predictor of alpha.
- LOW. **conditional_effects() stops with "new levels" where a model reads a
  variable both as `factor(v)` and as a number.**
  CLOSED (2026-12-30): such a number is displayed at its data values and
  held at its median data value.
- LOW. **`update(fit, newdata = NULL)` stops with "attempt to set an
  attribute on NULL".**
  CLOSED (2026-12-30): it refits on the fit's data, as in brms.
- LOW. **update() with a new response expression on a refit() of a
  transformed response keeps the old response of the data.**
  CLOSED (2026-12-30): refused, with a request for newdata.
- LOW. **Tied data make each linear program of the asym_laplace() search
  about 10 times slower.** It cycles before the fallback for ties.
  CLOSED (2026-12-30): the first step of length 0 goes to the program with
  broken ties. 9.7 to 14.0 s became 0.57 to 0.63 s, with the same
  log-likelihood on 18 fits.
- LOW. **On 6 skewed-error `quantile ~ z` fits the local polish is not
  proved, so no search runs and the fit warns that it is short.**
  Exponential errors, seeds 1 to 3 and 11, and lognormal, 8 and 9.
  CLOSED (2026-12-30): the likelihood has no maximum on the 6 fits, as it
  rises when the quantile goes to 0. The warning says so.

### From the second set of backlog workers, 2026-12-30

- LOW. **predict() gives a finite Est.Error on a row that fitted() blanks.**
  Where the data lose a direction that is not a boundary (an empty category
  of mo(), two copies of one group term, a flat gp() length scale),
  predict() draws at the estimates for every row, with a warning, and does
  not mark the rows that read the lost direction.
- LOW. **An interaction whose factors change order beside a special term
  keeps the label of the formula.** `f:z` where brms names the coefficient
  `z:f`. The estimates are equal. Found on 1 of 360 formulas compared with
  make_standata().
- LOW. **A mixture of two gaussians with `(1 + x | g)` stops on a Laplace
  spike** on 3 of 10 data sets (n 300, 20 groups), and says that it did not
  converge. In an ordinal mixture the same term is refused.
- LOW. **The corpus case d-slope-prior scores a right standard error as
  wrong.** Its reference says that `theta_3` has none. The standardized fit
  gives 14034.6 by the delta method, and the five draws report 14030 to
  14046. One draw therefore reads SE-WRONG-SILENT. The reference must come
  from the standardized fit.
- LOW. **The asym_laplace() objective is wrong at a quantile below about
  1e-16**: -95 where the limit is -295. No reported fit was there.
- LOW (decision). **A gp() length scale that is flat both ways warns by its
  start.** At a log of exactly 0 the reason is "flat", with a warning; at
  any other start it is "boundary", with none. One label for both adds a
  warning to fits that are silent now.
  CLOSED (2026-12-31, user decision): "boundary" at every start, with a
  message that names the length scale. predict() names the new rows that
  read it.

### Filed at the 0.91.0 release (2026-12-31)

- MEDIUM. **A fit at a correlation limit warns that it is short when it is
  not.** `y ~ z + (1 + z | g)` with group slopes proportional to the group
  intercepts, so that the correlation is 1 (the `slopes()` data of
  test-slope-center.R, binomial and gaussian REML, seeds 4 and 6, eight
  draws of rounding noise each: 32 fits). 4 fits warn, 16 at 0.90.0: "A
  Newton step from the stop would still gain 0.00154". The gaussian seed 6
  fit that warns has the lowest objective of its draws (453.335585; the
  others reach 453.335594), so the gain is not real. The step is computed on
  a curvature that goes to zero along the correlation. The verdict must
  compare the value at the step with the value at the stop.
  CLOSED (2026-12-31), and the cause above was wrong. The correlation is
  held and the curvature is read with it pulled back to the clamp, but the
  gradient was read at the stop, where the two log sds' gradients are
  rounding (5.4 and -5.4 at a parameter of 7800). The gradient is now read
  with the parameter pulled back to 500 (headroom_edge_gradient()). Of 108
  full fits (binomial, poisson, gaussian) 20 warned and none does. Of 193
  stops placed 2e-5 to 1 short beside the limit every one still warns.
  Test: test-edge-gain.R.
- DONE (was MEDIUM). **A covariance of rank one over three terms always
  warns.** Four causes. (1) The optimizer stalls 2e-5 to 1e-3 short: in
  `theta` a Cholesky row runs to infinity along a direction the likelihood
  still reads. `us_edge_refit()` climbs in the scaled factor's entries,
  where the limit is a diagonal entry of 0. (2) se_edge_cor() asked a
  doubled row to change the log-likelihood by 1e-6 at most, and read the
  curvature with the other row still far out. (3) A marked row was called
  "flat" instead of a boundary. (4) joint_cov_marginal() read rounding
  along the marked row as curvature, so a REML coefficient's standard
  error was up to 10 percent high. Against lme4 on 60 tuned fits: no
  warning, the largest gap 6.8e-6. On 220 held-out ones: 4 warnings and 2
  fits more than 2e-5 short, both within `grad_tol` (0.91.0: 185 and 126).
  Singular fits take 1.1 to 1.4 times as long, ordinary ones the same. A
  fit whose optimizer or stopping rule is the user's own is measured and
  not moved.
- DONE (was LOW). **Two held-out singular fits stopped 3.4e-5 and 4.6e-5
  short with the boundary message alone.** The climb dropped a stage that
  was worse at its own bound, 4.9e-4 at 1/200, but 4e-6 from the maximum
  once its rows were moved out. They now end 1.2e-6 short and 4e-7 above
  lmer().
- DONE (was LOW). **A singular three-term covariance with one sd at 0
  warned "flat".** The warning was right: the maximum has that sd at
  exp(-5.3), 1.7e-3 higher. sd_up_escape() asks for a gain above
  `grad_tol` on a grid from 0.01 up, and the climb worked in units of the
  sd it started from. Its units now have a floor, so an sd of 0 is a point
  with a slope.
- DONE, no change (was LOW). **`optimizer = "optim"` can stop short beside
  a singular covariance with no warning.** Of 324 fits with a stop of the
  user's own (optim at four tolerances, lower `iter.max`, looser
  `rel.tol`) no silent one is more than 1e-3 short, which is `grad_tol`:
  the rule frm() has for every fit.
- DONE. **A phantom optimum where two Cholesky rows are far out.** The
  objective of a `us()` block of three terms is rounding there: 0.02 too
  low with rows at 1200 and 1e4, 29 too low with one at 1e16. poisson,
  20 groups of 10 (held-out seed 31): 0.91.0 reported 315.22, with a
  warning, over the maximum at 325.11 that glmer() finds.
  us_edge_refit() replaces such a stop by one where the objective repeats.
  Two faults of that climb showed first under OpenBLAS 0.3.32. Started
  with two rows on the bound it can stall 0.011 short and still record
  the fit as at its maximum: 22 of 103 replayed stops, now 0 of 135, since
  it also starts well inside the bound. And a row at its limit could be
  left at 64, short of the 70.7 that se_edge_cor() looks past, so that the
  fit lost every standard error. The first repair asked for a gain on the
  way out, which is below the rounding there: it passed on two BLAS builds
  by luck, failed on the coverage runner, and on 34 of 80 refits with the
  data moved by a few units in the last place. Such a row is now put past
  70.7 wherever that costs at most 1e-6: 0 of 200. So a test of a fit at a
  limit is run on perturbed data, not only on a second BLAS.
- LOW. **A three-term fit with a correlation at -0.9998 inside its range
  warns.** 3 of 220 held-out fits: a row at 20 to 54, where the whole way
  to the limit is worth 0.01 to 0.1, beside another row at its limit. The
  fits are at their maximum; the curvature along the row is too small to
  measure, or is noise with four terms. 0.91.0 warns on them too. (The
  fourth of the 220 that warns is 9.8e-4 short.) The fit of
  test-review-v29.R "judged a row at a time" is another: row 2 has its
  maximum at 95, and its standard errors match the exact ones.
- LOW. **A singular three-term covariance beside a column 30 or more sds
  from zero warns at its maximum.** gaussian REML, `z` shifted by 30, 100
  and 1000, 3 seeds, rank 1 and 2: 16 of 18 fits warn (6 of 6 in every
  cell at 100 and 1000), as in 0.91.0; at 3 and 10 it is 2 of 12. In the
  raw units the objective does not repeat to 2e-5, so the fit cannot be
  measured to be at its maximum. The centered pre-fit could carry its own
  verdict.
- MEDIUM. **The start check can take most of the fit's time on a small
  singular Poisson fit.** held-out Poisson seeds 1, 3, 7 and 14, at most
  400 rows: 20 to 85 s, of which the fit is 2 s and cert_starts_route()'s
  nlminb() runs 68 s (seed 14). The same in 0.91.0 (seed 1: 54 s).
  Probably runs that follow the singular valley to the iteration limit;
  not traced.

## Reference

Full agent report with per-item repro sketches and issue links:
sourced from glmmTMB/lme4/brms GitHub test suites and NEWS, 2026-08-31.
Key files to mirror: glmmTMB test-predict.R, test-formulas.R,
test-varstruc.R, test-offset.R, test-weight.R, test-NAhandling.R (lme4),
tests.brmsformula.R (brms).
