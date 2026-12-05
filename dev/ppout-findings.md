# Lane ppout, round of 2026-12-03 (match brms 2.24.0)

Brief: `round-briefs/r087-ppout.md`, brms 2.24.0 items #1857, #1923,
#1815 and #1889. Base: 51f65ffe, frmtmb 0.86.0, frmtmb.sample 0.30.1.
This file is kept current while the lane works; a section marked
PENDING is not yet measured.

Libraries: lane `C:/Users/adf44/source/r/wt-ppout-lib`, then
`uplib-r87` (brms 2.24.0), `rellib-r25` (base build), the user
library. Every log header prints the frmtmb and brms it loaded. Logs
are in `dev/ppout-out/` (gitignored); the numbers below are pasted
from them.

## Item 1: posterior_predict(output = ) (#1857), HIGH. Fixed.

### What brms 2.24.0 does (run, not read)

`dev/ppout-brms-probe.R`, log `dev/ppout-out/brms-probe.txt`, on
`brmsfit_example3` (gaussian, 25 draws, 30 rows) and hand-built preps:

- `output = c("random", "probability", "pit", "density", "quantile")`,
  `match.arg()`: a partial `"prob"` is accepted, `"Random"` and a
  vector of two are refused.
- `q` defaults to `Y`. A vector `q` reaches every row whole and is
  recycled over the DRAWS: with `q = 1:30`, draw `s` of every row is at
  `q[s]` (the "q of length nobs" block). `p` the same. Filed
  `brms-ppout-1` in `dev/upstream-bugs.md`.
- `predict(output = "quantile")` always stops, with or without `p`:
  `p` matches `probs`, and `predict.brmsfit()`'s dots go to
  `prepare_predictions()` (`brms-ppout-3`).
- Truncated: `(F(q) - F(lb - 1)) / (F(ub) - F(lb - 1))` for every `q`,
  so -0.195 at `q = 0` and 1.042 at `q = 9` on a poisson `[2, 6]`, and
  -1 at `q = -1` on a gaussian `[0, 1]` (`brms-ppout-2`). The density
  is 0 outside, the lower bound is inclusive (#1923).
- `lower.tail = FALSE, log.p = TRUE` at a gaussian `q = 40` is `-Inf`
  (`log(1 - F)`; `brms-ppout-4`).
- A discrete PIT is `F(q - 1) + v (F(q) - F(q - 1))` with ONE uniform
  per row (`runif(length(q))`, `q` a scalar per row), shared by the
  row's draws.
- `ordbeta` returns random draws for every output (no `output` formal;
  `brms-ppout-7`, first filed by lane ordbeta).
- Refused families: `pp_output_random_only_families` (mv, `_time`,
  sar, fcor, wiener, the compositional ones, mixture).

### What frmtmb does now

New `R/pp-output.R` (core), exported through the sampling API (block
in `R/sampling-api.R`): `pp_output_spec()`, `pp_output_len()`,
`pp_output_support()`, `pp_output_y()`, `pp_output_prep()`,
`pp_output_draw()`, `pp_finite_support()`.

- `posterior_predict.frmtmb_draws()` takes `output, q, p, cores,
  lower.tail, log.p, log` in brms 2.24.0's positions 12 to 18
  (`point_estimate`, `ndraws_point_estimate` after them, as before).
  `predict.frmtmb_draws()` and core's `predict.frmtmb_fit()` take
  `output` after `probs`, in brms's position, and `q`, `p`,
  `lower.tail`, `log.p`, `log` by name after the dots, so `p` reaches
  the quantile (brms's does not).
- Every output is computed per draw from the family's own slots:
  `cdf_log` (with `log_window()`'s base/lmass parts), or `cdf` and
  `lccdf`; the density is `row_lpdf(exact = TRUE)` without the
  truncation terms, then divided by the window mass. A quantile is a
  bracketing and bisection on the truncated CDF, compared on the log
  scale in the tail below one half, geometric halving where the
  bracket spans orders of magnitude. Ordinal and categorical
  responses sum their category densities, as `pordinal()` and
  `pcategorical()` do.
- No family-specific output code except two support rules a
  `valid_y` cannot state (`pp_param_support()`: the `ndt` of
  `shifted_lognormal()` and the bound of `gen_extreme_value()`) and
  the wrap of `von_mises()` (brms's `pvon_mises()` wraps). A family's
  support is read from its `valid_y` slot by bisection once per call
  (`pp_output_prep()`), because some density slots are not defined past
  it: `exponential()`'s density at -5 was positive and `lognormal()`'s
  `NaN` (`dev/ppout-out/parity-edge.txt`).
- Refusals (`pp_output_support()`, by family name, before any draw):
  an extension's family (attribute `frmtmb_package`, as brms refuses
  wiener and cox), a structured family (`sim_ctx`, or a structure whose
  `loglik` does not factor by row), a simplex or count-vector response,
  a residual correlation term (`cov = TRUE`, `cosy`, `unstr`, `fcor`,
  `sar`), and the joint draw of a `set_rescor(TRUE)` model (one
  response with `resp =` is answered). A family with NO CDF slot
  (neither `cdf_log` nor `cdf`) is refused for `"probability"`, `"pit"`
  and `"quantile"` with "frmtmb has no CDF for it" and answers
  `"density"` and `"random"`: today `xbeta()`, `zero_one_inflated_beta()`,
  `tweedie()`, `huber()`. A family that gains a CDF slot (lane
  ordbeta's `ordbeta()`, per main's message of 2026-12-03) answers
  every output with no change here. brms's `cov = FALSE` ARMA form and
  a rowwise `mixture()` with CDF components are answered.
- An argument the output does not read is refused (`q` without an
  output would silently return draws, as in brms).
- Deliberate differences from brms 2.24.0: a vector `q`/`p` is per
  row; 0 and 1 outside a truncation window; tails from the log tails;
  `qdiscrete_weibull(0)` gives 0 where brms gives -1 (`brms-ppout-5`);
  a density at a value `valid_y` refuses is 0 (brms: `NaN` for
  `frechet()` and `inverse.gaussian()` at -5).

### Parity, measured

`dev/ppout-parity.R` (and the printing copy `dev/ppout-parity2.R`),
log `dev/ppout-out/parity-after3.txt`: 40 cases (33 untruncated core
families brms supports, com_poisson, 6 truncated), each a short chain
(`frm_sample(chains = 1, iter = 46, warmup = 40, seed = 7)`, 6 draws x
40 rows, data seed 20261203), and brms's
`posterior_predict.brmsprep()` on a prep built from frmtmb's own
per-draw dpars, the PIT under `set.seed(11)` on both sides. 624
comparisons, 16 errors (all com_poisson on brms's side, see below),
563 within 1e-12 relative. Per variant over the 33 families:

    prob_y       families=33 max_rel=1.871e-12 (skew_normal)
    prob_q       families=33 max_rel=1.123e-12 (skew_normal)
    prob_up_log  families=33 max_rel=1.964e-12 (skew_normal)
    dens_y       families=33 max_rel=3.170e-14 (negbinomial)
    dens_log     families=33 max_rel=7.240e-14 (zero_inflated_beta)
    quant_03     families=33 max_rel=4.474e-08 (von_mises)
    quant_up     families=33 max_rel=5.221e-07 (von_mises)
    quant_logp   families=33 max_rel=2.289e-07 (von_mises)
    pit          families=33 max_rel=1.871e-12 (skew_normal)
    truncated main variants: 54 comparisons, max_rel=5.663e-11 (gaussian_t prob_up_log)
    quantiles, brms closed-form q functions: 90 comparisons max_rel=3.992e-12 (skew_normal quant_03)

The quantile gaps above 1e-11 are brms's numerical inversions:
`qvon_mises()` is `uniroot(tol = 1e-8)`, and `qinv_gaussian()` and
`qexgaussian()` likewise (5e-9, 2e-9). The discrete PIT agrees to
1e-15 under one seed, so frmtmb draws its uniforms from the stream in
brms's order.

Edge variants (`q = -5`, `q = 1e4`, `p = 0`, `p = 1`, `p = 1e-12` in
either tail), same log. Where they differ, which side is right:

- `p = 1e-12`, `lower.tail = FALSE`: frmtmb reads the log survivor;
  brms forms `1 - p`, so its quantile is off by up to 1.5e-5 relative
  (`hurdle_lognormal`), 7.8e-6 (truncated gamma), 6.5e-6 (`frechet`),
  5.6e-6 (`inverse.gaussian`). `hurdle_negbinomial` differs by one
  count on some rows.
- `skew_normal()`, `p = 1e-12`: brms's `qskew_normal()` is Newton with
  an ABSOLUTE tolerance 1e-8 on the CDF, so its tail quantiles are
  wrong (`-Inf` on 40 of 240 cells, 1.0 relative elsewhere). frmtmb's
  `skew_normal_cdf_log()` against `integrate()`
  (`dev/ppout-sncheck.R`): 3.6e-10 relative at `x = -7`, `alpha = 2`,
  where `brms::pskew_normal()` is 1.0 relative off (0 for 1.5e-22).
- `exponential()` and `weibull()`, `p = 1e-12`: 3.3e-5 and 2.0e-5
  relative, and here frmtmb is the less accurate side: their `cdf`
  slots form `1 - exp(-z)`, whose steps near 0 are 1e-16 absolute.
  Filed in the backlog (LOW).
- Truncated cases outside the window: brms outside `[0, 1]`
  (brms-ppout-2); `gaussian_t` at `p = 0` brms gives -5.2e-13, below
  `lb = 0`; at `p = 1e-12` brms forms `p * W + F(lb)` and loses the
  digits (6.5 relative); frmtmb reads `log_window()`.
- com_poisson: brms's prep errors ("!is.null(x)"): frmtmb's
  `compois()` takes the MEAN where brms takes another parameter, so a
  prep needs a conversion; that parameterization is lane compois's
  (#1927). frmtmb's outputs there read `compois_cdf_log()`. Not
  measured against brms.

Ordinal and categorical (`dev/ppout-probe-more.R`, log
`dev/ppout-out/probe-more.txt`): the probability output against the
cumulative sum of frmtmb's own `posterior_epred()` category
probabilities, whose brms parity is the methods tier's: max abs 3.3e-16
(cumulative, sratio, cratio, acat, categorical); density 1.1e-16 to
2.2e-16; quantile at 0.5 identical to the first category whose cumulative
probability reaches it (0 mismatches).

Cost (`dev/ppout-timing.R`, log `dev/ppout-out/timing.txt`, 1000 draws
x 100 rows): random 0.17 s, probability 0.33 s, density 0.28 s, pit
0.32 s, quantile 11.9 s (gaussian); poisson 0.16, 1.05, 0.27, 1.68,
2.72 s. The quantile bisects once per draw; stacking the draws into one
vector would cut the R overhead (backlog, LOW).

### Tests

- `extensions/frmtmb.sample/tests/testthat/test-draws-spellings.R:306`
  ("ten brms-facing methods take brms's arguments in brms's order") is
  the CI failure. Before: `posterior_predict: position 12 is brms's
  output` (log `dev/ppout-out/before-draws-spellings.txt`, pass=99
  fail=1). The file's positional `bayes_R2()` lines were updated to
  brms 2.24.0's positions (item 3).
- New `tests/testthat/test-pp-output.R` (core, no brms needed except
  one skip-gated signature check): stats' functions at the estimates
  (`propagate_error = FALSE`) as the reference, ratio tolerances in
  units of `.Machine$double.eps`. Lane library: pass=93 fail=0. Base
  build: pass=0 fail=3 err=9 (log `t-core-pp-output-before.txt`): the
  signature assertions fail behaviorally, the rest stop on "predict()
  has no argument `output`".
- New `extensions/frmtmb.sample/tests/testthat/test-pp-output.R`:
  brms 2.24.0 at the same draws for gaussian, negbinomial,
  beta_binomial, hurdle_gamma and a truncated poisson (skip below brms
  2.24.0), the PIT's shared uniform, per-row `q`, refusals and their
  absent case, rescor, ordinal, `predict()`. Lane library: pass=57.
  Base build: pass=0 fail=2 err=8 (`before-files`), the positions failing
  behaviorally.

## Item 2: #1923, truncated discrete families, MEDIUM. Already matched.

- `posterior_epred()` and `fitted()`: frmtmb's truncated means already
  use the inclusive lower bound (0.86.0; brms#1903 in the poisson
  `trunc_mean_fn` comment). `dev/ppout-epred-trunc.R`, seed 20261203, 40
  rows, frmtmb's estimates handed to brms's
  `posterior_epred_trunc_<family>()`:

      arm 224 (lane) and base224 (base build), brms 2.24.0, identical:
      EPRED poisson       brms-vs-frmtmb maxrel=3.706e-16
      EPRED negbinomial   brms-vs-frmtmb maxrel=2.876e-15
      EPRED negbinomial2  brms-vs-frmtmb maxrel=2.493e-15
      EPRED geometric     brms-vs-frmtmb maxrel=5.595e-02
      EPRED binomial      brms-vs-frmtmb maxrel=1.490e-15
      arm 223 (base build, brms 2.23.0):
      EPRED poisson       brms-vs-frmtmb maxrel=2.800e-01 | brms-vs-exclusive maxrel=6.987e-16

  The geometric gap is brms's: it caps a finite `ub` above `3 * max(mu)`
  (13.9 here, `ub = 15`); brms against the inclusive mean on `[1, 13]`
  is 2.8e-16 (`dev/ppout-geomcap.R`; `brms-ppout-6`). So no test can be
  seen failing on the base build for the epred bound: there is no
  defect to fail on. The compat rule's text (`R/compat.R`, the
  `trunc()` rows of `negbinomial`, `negbinomial2`, `geometric`,
  `binomial`) said brms "sums from lb + 1"; it now says brms 2.24.0
  does the same and names the cap.
- The family list of the brief: poisson, negbinomial, binomial,
  geometric as above. beta_binomial: brms 2.24.0 has no
  `posterior_epred_trunc_beta_binomial()` and refuses; frmtmb refuses
  too (no `trunc_mean_fn`), unchanged. discrete_weibull: brms refuses,
  frmtmb has `dw_trunc_mean()` (inclusive, the trunc lane's family
  code). com_poisson: lane compois.
- The outputs: frmtmb's never round (#1923's first half), and they
  read the inclusive window; parity in item 1's truncated cases
  (`poisson_t`, `negbinomial_t`, `geometric_t`, `binomial_t`) inside the
  window, max 5.7e-11 relative over 54 comparisons. The convention is
  the trunc lane's (`frmtmb-wt-trunc/dev/trunc-findings.md`, "The
  truncation-bound convention"); nothing of trunc's was duplicated.

## Item 3: bayes_R2 (#1815), MEDIUM. Fixed.

`bayes_R2.frmtmb_draws()` takes `method` third, as brms 2.24.0:
`"model"` (gaussian: `rowMeans(sigma)^2`; bernoulli:
`rowMeans(mu (1 - mu))`), `"residual"`, `NULL` (model for gaussian
and bernoulli, else residual with brms's warning, word for word). A
`"model"` request on another family is refused by name (brms errors
with "object '.var_res_poisson' of mode 'function' was not found").
The model form reads no response, so `newdata` without one is
answered, and a missing `mi()` row no longer makes it `NA` (brms
2.24.0 does not read `y` there either).

`dev/ppout-r2.R`, logs `dev/ppout-out/r2-after.txt` and
`r2-before.txt`: frmtmb's `bayes_R2(summary = FALSE)` against brms
2.24.0's own `.bayes_R2()`, `.var_res_gaussian()` (called on the
frmtmb draws) and `.var_res_bernoulli()` at the same draws (300-draw
chain, seed 7, 80 rows, seed 20261203):

    after:  gaussian, sigma ~ x  maxrel=3.999e-16
            bernoulli            maxrel=6.095e-16
            poisson (fallback)   maxrel=9.830e-16, with brms's warning
    before: gaussian, sigma ~ x  maxrel=1.682e-01 (mean 0.594 vs 0.636)
            bernoulli            maxrel=2.376e-01
            poisson              maxrel=9.830e-16

`bayes_R2.frmtmb_fit()` (`R/loo.R:210`) is a refusal on a
maximum-likelihood fit and has nothing to match; unchanged.

Tests: `test-loo.R` ("is the estimator of Gelman et al, as brms
2.24.0": model and residual forms, and that they differ by more than 1
percent on the fixture so neither passes by reading the other;
newdata without a response), `test-draws-methods.R` (the `mi()` row),
`test-draws-spellings.R` (positions). Base build (`before-files`):
test-loo pass=135 fail=1 err=2, the fail being the model-form value
(behavioral: the base build returns the residual form); test-draws-methods
err=1, test-draws-spellings fail=1 err=1.

## Item 4: kfold_predict() (#1889), LOW. Not provided.

frmtmb and frmtmb.sample have no `kfold_predict()` (grep over `R/`,
`extensions/*/R`, the tests and `dev/*.md`: no hit), and `kfold()` is a
refusal on both a fit and draws (`R/loo-generics.R:177`,
`extensions/frmtmb.sample/R/loo.R`, `kfold.frmtmb_draws`). Nothing done.

## Not done, and why

- com_poisson output parity against brms: parameterization is lane
  compois's.
- No ordbeta code: per main's message, `ordbeta()` is lane ordbeta's;
  it answers every output once it has a CDF slot.
- `sim_trunc_inverse()` (trunc's file) and `pp_quantile_out()` both
  invert a truncated CDF; they were not merged, to keep out of
  `R/families-cdf.R` (backlog, LOW).

## Suites, sessions, OpenBLAS, check

`dev/ppout-driver.sh`, log `dev/ppout-out/driver.log` (15:28 to 23:28
on 2026-12-03): before-files 5 of 5, suite-files 566 of 566, sessions
27 of 27, openblas-files 4 of 4. Every suite log's `lib:` line reads
the lane library and brms 2.24.0 (566 of 566).

One file per process, NOT_CRAN=true, FRMTMB_BRMS_FIT_TESTS=true
(`dev/ppout-out/suite-files/`):

    frmtmb files=365 pass=31698 fail=7 err=0 skip=15 warn=0
    frmtmb.sample files=93 pass=4713 fail=0 err=0 skip=1 warn=0
    frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
    frmtmb.eam files=33 pass=1861 fail=0 err=0 skip=3 warn=0
    frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
    frmtmb.learn files=16 pass=545 fail=0 err=0 skip=2 warn=0
    frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
    frmtmb.survival files=16 pass=569 fail=6 err=0 skip=0 warn=0
    frmtmb.spatial files=8 pass=634 fail=0 err=0 skip=0 warn=0

The 13 failures are other lanes' (main's assignment of 2026-12-03):
test-brms-lik-cdfs.R 1 (censored gradient, trunc), test-brms-likelihood.R
2 (row 22c, ordinal), test-guardrail1.R 1 (ordbeta), test-pooled-anova.R
3 (misc), test-cox-bhaz.R 6 (cox). The skips are opt-in tiers
(FRMTMB_SCALE_TESTS, FRMTMB_DRMTMB_FIT_TESTS).

Sessions (`dev/ppout-out/sessions/`): each of the 9 packages in three
orders gives the same failures as above and nothing else (frmtmb
fail=7 in forward, reverse and preload; frmtmb.survival fail=6; the
other seven fail=0), err=0 and warn=0 everywhere, and no untagged LEAK
line.

OpenBLAS 0.3.26 with LAPACK (`dev/ciharden-openblas.sh 0.3.26 lapack`,
`dev/ppout-out/openblas-files/`): core test-pp-output pass=93,
frmtmb.sample test-pp-output pass=57, test-loo pass=149,
test-draws-spellings pass=101; all fail=0 err=0 warn=0.

Merge note: lane trunc changed core's `log_window()` and the `cdf_log`
tails that `R/pp-output.R` reads, and frmtmb.sample's `R/loo.R`
(`log_lik`, about lines 372 to 662) and NEWS.md, which this lane also
edits (`bayes_R2.frmtmb_draws()` further down `R/loo.R`). Their work
was not merged here. The parity runs (`dev/ppout-parity.R`) and the
1e-10 brms comparisons in frmtmb.sample's test-pp-output.R must be
rerun on the merged tree.

R CMD check: PENDING, `dev/ppout-check.sh`, log `dev/ppout-out/check.log`.

## brms 2.24.0 tests in this lane's area, new or changed against 2.23.0

`diff -r` of the two trees' `tests/` (`dev/brms-suite/`):

- `tests.posterior_predict.R`: 19 new blocks, all on `output`
  (`pp_cdf`, randomized PIT, truncation, `lower.tail`/`log.p`, the
  unsupported families, `p` not matching `probs`, no rounding of
  non-random outputs), one on ordbeta; the new `helper-posterior-predict.R`
  and `helper-distributions.R` back them. They call brms internals
  (`pp_cdf()`, `posterior_predict_<family>()` on a prep), which frmtmb
  has no counterpart of; the public behavior they pin is measured in
  item 1. No ledger row was edited (the ledger is regenerated at
  consolidation).
- `tests.posterior_epred.R`: "truncated discrete posterior_epred keeps
  the lower bound" (item 2, already matched) and ordbeta's.
- `tests.brmsfit-methods.R`: `bayes_R2()` now wrapped in `SW()` (the
  fallback warning) and one call with `method = "residual"` (item 3).

## Consolidation

- Lane trunc's merge (core `log_window()`, the `cdf_log` tails,
  `families-cdf.R`, `families.R`, `ad-env.R`, `families-extreme.R`,
  `objective.R`; frmtmb.sample `R/loo.R` `log_lik` hunks, disjoint from
  this lane's `bayes_R2` hunks; both NEWS files): rerun
  `dev/ppout-parity.R` and both `test-pp-output.R` files on the merged
  tree.
- After that merge, update two records (review finding 7, not changed
  now): the backlog item "`exponential()` and `weibull()` CDF slots form
  `1 - exp(-z)`" (the reviewer measured 2.069e-15 and 2.661e-15 on the
  merged tree, `dev/reviews/ppout-rv-out/parity-merged.txt`), and the
  comment of core `tests/testthat/test-pp-output.R` in the test "a
  continuous quantile inverts the CDF on every core family" that
  explains why `p` starts at 1e-4. Since fix round 1 the outputs of
  these two families take `pexp()`/`qexp()` and `pweibull()`/`qweibull()`
  (`pp_fast()`), so the quantile gap of the item is already gone from
  the outputs in this tree; the item still describes the slots that
  `cens()` and `trunc()` read.
- frmtmb.sample's DESCRIPTION still says `frmtmb (>= 0.85.0)`; it calls
  `pp_output_*()`, so the release must raise the floor to the frmtmb
  that carries them. Not edited here.
- `dev/upstream-bugs.md` brms-ppout-7 duplicates lane ordbeta's brms-54;
  keep one. The `brms-ppout-*` numbers are to be renumbered.

## Fix round 1 (review dev/reviews/2026-12-03-ppout.md)

Answers and numbers: `dev/reviews/2026-12-03-ppout-fix.md`. In short:
count and category quantiles take R's 64-ulp rule (round trips tested);
R's own `p`/`q` functions for 13 families and closed forms for
zero_one_inflated_beta and xbeta (matching brms 2.24.0 within 1e-10);
vectorized category outputs; the gaussian quantile on 4000 x 1000 went
from 138.56 s to 1.70 s installed, the poisson PIT from 42.69 s to
4.17 s. Final checks: core "1 ERROR, 1 NOTE" (other lanes' 7 test
failures; V8 NOTE); frmtmb.sample after the arg_desc and extraDistr
fixes "1 NOTE" (V8). Check logs kept as
`dev/ppout-out/fix1*-00check.log`; the check trees were deleted.
