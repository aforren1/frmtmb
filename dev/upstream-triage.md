# Triage of the upstream bug list

Date: 2026-12-04. Lane: uptriage. Input: `dev/upstream-bugs.md` at
51f65ffe (120 entries), plus 14 new entries in the uncommitted
`upstream-bugs.md` of the worktrees ordbeta, ppout, trunc, cox and compois.
The worktrees gpby and misc add nothing. The worktree ordinal adds no entry,
but it records that 2.24.0 fixed brms-1, -2, -15 and -20. The worktree
compois records the fix of brms-24, and the worktree trunc the fix of brms-33.

The question: does a real user hit each defect, or only an unusual case?

## Method

- brms: I read the 2.24.0 source (`brms:::<fn>`, the Stan chunks) and ran
  `stancode()` and `standata()` under `uplib-r87`. I did not compile or
  sample. Scripts and logs:
  `C:/Users/adf44/AppData/Local/Temp/2/claude/uptriage/` (`src1`, `sc1` to
  `sc4`, `b29`).
- Other packages: cheap repros on the installed versions (`rtmb.R`,
  `misc.R`, `mice.R`, three RTMBode repro scripts), or a source read.
- GitHub: read-only searches and `gh issue view` with package and function
  names only. The search API rate limit stopped one batch. I listed the
  trackers to finish that work.

Installed now: brms 2.24.0 (uplib-r87), mice 3.20.0 with mitml 0.4.5
(uplib-r87), RTMB 2.0, TMB 1.9.25, RTMBdist 1.2.1, tmbstan 1.2.1, rstan
2.32.7, StanHeaders 2.39.1.1, RTMBode 1.0, deSolve 1.42, mgcv 1.9.5,
reformulas 0.4.4, lme4 2.1.0, knitr 1.52, emmeans 2.0.5, marginaleffects
1.0.0, gratia 0.12.1, hmmTMB 1.1.2, ordinal 2026.7.26, MASS 7.3.66, rtdists
0.12.0, quantreg 6.1, covr 3.6.5. Not installed: drmTMB, EMC2, hBayesDM,
pkgcheck, stanli, SparseNUTS, StanEstimators.

### Classes

- **Common**: a default or widely used path on ordinary data.
- **Feature**: ordinary use of a niche feature. Users of that feature hit it
  reliably.
- **Edge**: extreme parameters or data, or a combination nobody writes by
  accident.
- **Tooling**: build, CI, install, test harness, or developer-only problems.

Failure modes: **Silent** (a wrong answer with no message), **Loud** (an
error, a NaN that stops a fit, or a program that does not compile),
**Crash** (the R process ends), **Docs** (a wrong comment, a misleading
message, or a dead link).

Verdicts: **Report** (worth the user's time), **Low** (correct and present,
but few users meet it; report only in a bundle), **Skip**, **Fixed**,
**Reported** (someone filed it), **Check** (verify one thing first).

## Summary

134 distinct entries (brms-ppout-7 is a duplicate of lane ordbeta's
brms-54). The "Already reported upstream" table has 31 more rows; they are
in the last section, outside these counts.

### Counts

| Class | Silent | Loud | Crash | Docs | Total |
|---|---|---|---|---|---|
| Common | 4 | 0 | 0 | 2 | 6 |
| Feature | 38 | 24 | 0 | 5 | 67 |
| Edge | 29 | 12 | 1 | 1 | 43 |
| Tooling | 2 | 13 | 1 | 1 | 17 |
| No defect | | | | | 1 |
| Total | 73 | 49 | 2 | 9 | 134 |

The one "no defect" entry is brms-10, which does not reproduce. Of the 133
real defects, 17 are fixed or filed upstream. Four more have a related
upstream issue (see "Fixed or already reported").

Most entries are Feature or Edge. Only six are Common. Four of these are
silent: brms-29, RTMB-4, reformulas-2 (filed as lme4#196) and brms-3 (fixed
in 2.24.0). The other two Common entries (brms-6, rstan-2) only give
misleading messages. Many Feature entries come
from frmtmb's systematic sweeps of brms families and terms: they are real,
but a user meets them only on that one family, link or term.

### Worth reporting (concrete, present, not filed)

Tier 1, report first:

1. **brms-29** (Common, Silent). If NA rows were dropped, `update()`
   computes `poly()`, `scale()` and `ns()` again on the fewer rows. A plain
   `update(fit, iter = 4000)` then fits another design. On 2.24.0, a 40-row
   fit with 2 NA rows moves its `poly()` columns by 9.4e-3 and its
   `scale()` column by 5.7e-2. Predictions with `newdata` keep the fit's
   basis, so only refits are wrong.
2. **brms-27** (Feature, Silent). `posterior_epred()` and `fitted()` of
   `wiener()` are right only at `bs = 1`, up to 64 percent off elsewhere.
   This affects almost every wiener fit.
3. **brms-5** (Feature, Silent). If a nonlinear parameter has the name
   `mu`, brms drops the body and fits an intercept-only model. Many users
   give that name to a mean or an asymptote. brms refuses the same thing
   for `sigma`.
4. **brms-43** (Feature, Silent), with brms-44 (Loud). A one-`resp` method
   on a student `set_rescor(TRUE)` model reads `nu = 1`, so `log_lik()` and
   `posterior_predict()` are Cauchy. A permuted `resp` stops.
5. **brms-30** (Feature, Silent). `loo_epred(ndraws =)`, `loo_predict()`
   and `loo_R2()` draw two different subsamples. The PSIS weights then
   belong to other draws than the prediction they weight.
6. **brms-26** (Feature, Loud). A fixed-effect `categorical()` model with a
   formula for one category (`mub ~ z`, a documented use) stops in
   `stancode()` with "invalid 'y' type in 'x && y'". The fix is a single
   `isTRUE()`.
7. **brms-39** (Feature, Loud). `posterior_epred()` and `fitted()` fail on
   every `sar(type = "error")` fit. `prepare_draws()` returns a 0-column
   matrix, not NULL.
8. **brms-16 and brms-52** (Feature, Loud), one report. The generated
   line `ordered_logistic_glm_lpmf(Y | X, b, 0)` breaks
   `cumulative(threshold = "sum_to_zero")` with the logit link and
   `bf(center = FALSE)` on `cumulative()`. Compare the closed issue brms#625
   (a regression).
9. **New `output =` feature of 2.24.0**, one bundle. ppout-1: a vector `q`
   is read per draw, not per observation (Silent). ppout-3:
   `predict(output = "quantile")` always stops, because `q`, `p` and the
   tail arguments never reach the quantile (Loud). brms-54 (ordbeta) /
   ppout-7: `output = "pit"` and the others return random draws for
   `ordbeta()` (Silent). Attach ppout-2, -4 and -5 as minor items. The
   feature is new, so the maintainers are likely to act now.
10. **brms-ppout-6** (Feature, Silent). The truncated-count
    `posterior_epred()` replaces a finite `ub` by `3 * max(mu)`, which is
    5.6 percent low on the measured row. This is a separate report: it
    predates 2.24.0.
11. **RTMB-4** (Common, Silent). The `dnbinom_robust()` derivative in the
    size is noise past a log size of about 20. glmmTMB's `nbinom2` and any
    TMB negative binomial use it. A fit that runs to the Poisson limit then
    stops at a random point and gives a false convergence code or gradient
    warnings. adcomp#401 (closed, 2024) fixed the value only.
12. **RTMB-5** (Feature, Silent). `OBS()` keys by the deparsed expression,
    so `OBS(y[[r]])` in a loop gives all responses the same data. Still
    `2 2` on RTMB 2.0.
13. **Stan-1** (Edge, Silent). `neg_binomial_2_log_glm_lpmf()` loses the
    density at a large `phi`. This is brms's default `negbinomial()` code
    when the shape has no formula. It can trap a chain at a positive log
    density of 2e13. No issue was found in stan-dev/math.

Tier 2, worth a report after Tier 1:

- **brms-35** (Feature, Silent). `rdirichlet()` gives NaN rows at a small
  `phi`: 18 and 9328 of 20000 rows at 0.01 and 1e-3 on 2.24.0.
- **brms-37** (Feature, Loud). `sar()` gives complex eigenvalues of a
  row-standardized `W` to Stan. The fit has no draws.
- **brms-34** (Feature, Silent). A censored row under a two-sided
  `trunc()` includes mass from outside the window. Another reporter is
  active in this area (brms#1956, #1948).
- **brms-45 and brms-49** (Feature, Silent). The methods drop the AR mean
  that the Stan program has: latent residuals with `cov = FALSE`, and
  nonlinear formulas. On 2026-11-02 the user decided not to post brms-45.
  Confirm before you file.
- **brms-7** (Feature, Silent). ARMA under a non-identity link: the
  likelihood applies the inverse link before the ARMA terms, and
  `.predictor_arma()` works on the link scale. Read brms#1917 (closed)
  first.
- **RTMBdist-5** (Edge, Silent). A beta-binomial fit on binomial data
  drives `phi` to the limit. There `dbetabinom()` gives -1536 and then 0
  where the true value is -5.69, so the optimizer can run away.
- **TMB-5** (Feature, Silent). A wrong Laplace gradient under the opt-in
  `tmbad.sparse_hessian_compress`. The record says "the user decides".
- **RTMBode-1, -2 (with -3 and -4), and -6** (Feature). On RTMB 2.0,
  RTMBode-1 still fails with "Wrong output length". RTMBode-2 still fails,
  now with "unknown state variable in 'event'", and it hides -3 and -4.
  RTMBode-6 (a frozen `approxfun()`) is silent. Patches and issue text
  are ready.
- **mice-1, filed to mitml** (Feature, Loud). `mice::D1()` hands the work
  to `mitml::testModels()`. Its `.D1()` uses Reiter's `t > 4` formula for
  every `t`. On mice 3.20.0: `m = 3` gives `df2 = NaN`, and `m = 4` gives
  `df2 = 1.06`. Nobody has filed it in the mitml tracker.

### Fixed or already reported

| Entry | State |
|---|---|
| brms-1 | Fixed in 2.24.0 (#1952) |
| brms-2 | Fixed in 2.24.0 (#1962) |
| brms-3 | Fixed in 2.24.0: draws by `qhurdle_negbinomial(runif())`; P(Y = 1 given Y > 0) is 0.3925 against the exact 0.3930 |
| brms-15, brms-20 | Fixed in 2.24.0 (#1962) |
| brms-24 | Fixed in 2.24.0 (#1927) |
| brms-32 | Fixed in 2.24.0 (#1923, filed by another user) |
| brms-33 | Fixed in 2.24.0 (#1899) |
| brms-36 | Filed by another user as brms#1948 (open); it also covers `trunc()` on `cox()` |
| RTMB-8 | Filed by another user as RTMB#93 (closed; the fix is not in CRAN 2.0) |
| RTMB-9 | Partly covered by RTMB#95 (closed) and #100 (open); check RTMB master |
| RTMBdist-3 | Fixed in 1.2.1: `pskewnorm()` and `pvm()` tape |
| tmbstan-1 | Fixed in 1.2.1; kaskr/tmbstan#33, closed |
| Stan-2 | Filed: stan-dev/math#2508, #3153, #3434 (open) |
| rstan-3 | Related: stan-dev/math#3408 (open), #2767 (closed); check before filing |
| reformulas-1 | Same cause as reformulas#18 (open) |
| reformulas-2 | Filed: lme4#196 (open) |
| knitr-1 | Filed: knitr#1753, fixed by #2466 (closed); the regex is still in CRAN 1.52 |
| gratia-1 | Fixed in 0.12.1: `derivative_step()` picks `eps` by order and range |
| pkgcheck-1 | Filed: pkgcheck#444, #465 (open) |
| covr-1 | Related: covr#786 (closed), the same message from another trigger; check covr main |
| brms-10 | Does not reproduce: 2.24.0 writes `bsp[1] * Xme_1[n] * Csp_1[n] + bsp[2] * Xme_1[n] * Csp_2[n]` |

### Not worth reporting

- Not a defect on 2.24.0: brms-10.
- Edge cases with small or no practical effect: brms-11, -14, -18, -25,
  -40, -42, -46, -47, -48, brms-54 (cox), brms-54 (trunc; the 2.24.0 NEWS
  already says that these families are not covered), RTMB-1, RTMB-6,
  TMB-8, TMB-9, R-1, deSolve-1, SparseNUTS-1.
- Docs or messages only: brms-6, -9, -12, -23 (brm() already warns), mgcv-2.
- Deprecated or unconfirmed: brms-51 (the gen_extreme_value family is
  deprecated in 2.24.0), ordinal-1 (cause not found; the repro was in the
  removed fams2 worktree), quantreg-1 (seen once, never reproduced).
  MASS-1 is a Check: test other start values before you decide.
- Environment: rstan-1, hBayesDM-1, CmdStan-1, TMB-2, brms-53.
- Feature requests: marginaleffects-1.

All other entries are Low: correct and present, but few users meet them.
Report them only in a bundle with a Tier 1 or Tier 2 report to the same
package. The tables below list them.

### Could not check

- Need a fitted model: brms-13, -18, -53.
- Not installed: stanli-1 (now relevant, because stanli is a brms 2.24.0
  backend), StanEstimators-1, SparseNUTS-1, drmTMB-1 and -2, EMC2-1,
  hBayesDM-1, pkgcheck-2, covr-1 (needs covr 4.0.0).
- Need a C++ compile, so not rerun (the versions are unchanged): rstan-1,
  -2, -3, Stan-1, Stan-2.
- Not rerun, with TMB 1.9.25 unchanged: TMB-2 to TMB-7. TMB-2 needs a macOS
  runner.
- Taken from the lanes without a rerun: brms-54 (cox), brms-54 (trunc),
  ppout-1, TMB-8. For ppout-2, -4 and -6 I read the source.
- RTMBode-3 to -6: RTMBode-2 hides -3 and -4. I did not rerun -5 and -6.
- marginaleffects-1 and -2: only 1.0.0 is installed.

### Problems in the record

- Number collisions in the worktrees: brms-54 is used by lanes cox,
  ordbeta and trunc, and brms-55 by ordbeta and trunc. This file names
  them by lane.
- brms-10 does not reproduce on 2.24.0 (see above).
- brms-25: on 2.24.0, my repro (one row off by 1e-7 in 300) was refused.
  `all.equal()` averages only over the unequal elements. So brms accepts
  the row only if many other rows carry rounding noise. The entry's
  3.3e-10 does not hold in general.
- mice-1: the defect is in mitml, not mice.
- RTMBode-3: RTMBode lives in the kaskr/RTMB repository, and its tracker has
  no RTMBode issue. The "reported upstream" claim in NEWS is not true.
- rtdists is now 0.12.0; the entry says 0.11-6. The `pnorm()` differences
  are still in `dlba_norm_core()` and `plba_norm_core()`.
- The "Already reported upstream" table has topics that do not match the
  issues: brms#494, lme4#737, glmmTMB#625, glmmTMB#776 and glmmTMB#1278.
  glmmTMB#873 is a release plan, not a defect.

## brms (committed entries)

"Present" means that the defect is in brms 2.24.0, from my check unless
the row names a lane.

| ID | Defect | Class | Mode | Why this class | Status on 2.24.0 | Verdict |
|---|---|---|---|---|---|---|
| brms-1 | hurdle_cumulative logit top category | Feature | Loud | logit hurdle_cumulative with `disc` or `cs()` | Fixed (#1952) | Fixed |
| brms-2 | softit does not compile | Feature | Loud | rare link | Fixed (#1962) | Fixed |
| brms-3 | hurdle_negbinomial draws | Common | Silent | popular zero-heavy count family; every pp_check and predict | Fixed: draws by inversion | Fixed |
| brms-4 | hurdle_cumulative E[Y] off by one | Feature | Silent | default `conditional_effects()` on a rare family; brms warns that the view is likely invalid | Present (`ordinal_probs_continuous()` unchanged) | Low |
| brms-5 | nl parameter `mu` discarded | Feature | Silent | nl formulas are common, and `mu` is a natural parameter name | Present (`mu += Intercept`) | Report |
| brms-6 | `pp_check(re.form)` warns, then honors | Common | Docs | lme4 spelling; the result is what the user asked | Present | Skip |
| brms-7 | ARMA scale under non-identity link | Feature | Silent | `arma()` with a log or logit link | Present (`mu = exp(mu)` before the ARMA loop) | Report |
| brms-8 | `probit_approx` two functions | Feature | Silent | rare link; R side and Stan side differ by the error of `Phi_approx()` | Present (lane ordinal) | Low |
| brms-9 | `cholesky_cor_ar1()` comment | Feature | Docs | comment in generated code | Present | Skip |
| brms-10 | `me(x, sx):f` one coefficient | Feature | none | not a defect on 2.24.0 | Not reproduced: one `bsp` per column | Skip |
| brms-11 | hurdle_negbinomial normalizer at tiny mean | Edge | Silent | `mu = exp(-25)`, 1.5e-7 relative | Present | Skip |
| brms-12 | dead UCLA URL in the multilevel vignette | Tooling | Docs | precompiled vignette | Present (`brms_multilevel.ltx`) | Skip |
| brms-13 | `conditional_effects()` on `gr(g, by = f)` with `g` unset | Feature | Loud | `gr(by =)` with conditions that leave out `g` | Not checked (needs a fit) | Low |
| brms-14 | two unseen `mm()` members share a draw | Edge | Silent | two distinct new members in one row | Present (`data_gr_local()` unchanged) | Skip |
| brms-15 | cratio cloglog disc NaN gradient | Feature | Loud | rare link with modeled `disc` | Fixed (#1962) | Fixed |
| brms-16 | sum_to_zero logit does not compile | Feature | Loud | documented threshold option, default link | Present (`ordered_logistic_glm_lpmf(Y \| X, b, 0)`) | Report (with -52) |
| brms-17 | equidistant in mv or mixture declares `delta` twice | Feature | Loud | equidistant plus mv or mixture | Present (two `real<lower=0> delta;`) | Low |
| brms-18 | new member of `mm(by =)` | Edge | Loud | mm plus by plus new levels | Not checked (needs a fit) | Skip |
| brms-19 | all-TRUE bernoulli coded 0 | Edge | Silent | one-valued response (simulation loops, subsets) | Present (`Y` = 0 0 0 0 0) | Low |
| brms-20 | ordinal mixture NaN gradient | Feature | Loud | ordinal mixtures | Fixed (#1962) | Fixed |
| brms-21 | `incl_thres` on hurdle_cumulative | Feature | Silent | rare family and rare argument | Present (source unchanged) | Low |
| brms-22 | crossing `cs()` thresholds, negative probability | Feature | Silent | `cs()` predictions where thresholds cross | Present (`dcumulative()` gives -0.1086) | Low |
| brms-23 | `brm(threshold =)` dropped | Feature | Docs | old JSS spelling; `brm()` warns | Present (no `delta` in the code) | Skip |
| brms-24 | com_poisson R side is another pmf | Feature | Silent | every `shape != 1` | Fixed (#1927) | Fixed |
| brms-25 | simplex check is a mean | Edge | Loud | only departures of about 1e-8 to 1e-6 pass | Code present; my repro was refused | Skip |
| brms-26 | category formula stops `stancode()` | Feature | Loud | documented `mu<cat> ~` formulas, fixed effects only | Present ("invalid 'y' type in 'x && y'") | Report |
| brms-27 | wiener `posterior_epred()` wrong at `bs != 1` | Feature | Silent | almost every wiener fit | Present (formula unchanged) | Report |
| brms-28 | `logistic_normal()` in `mvbf()` | Feature | Loud | combination | Present (generated quantities read `Llncor`) | Low |
| brms-29 | `update()` recomputes data-dependent bases | Common | Silent | `poly()`, `scale()`, `ns()` plus NA rows plus `update()` | Present (measured; both update paths rebuild from `object$data`) | Report |
| brms-30 | `loo_epred(ndraws =)` mismatched subsamples | Feature | Silent | `loo_*()` with `ndraws` | Present (two `sample()` calls) | Report |
| brms-31 | ZI asym_laplace lccdf at 0 counts the mass | Edge | Silent | right-censored at exactly 0 | Present (chunk unchanged) | Low |
| brms-32 | truncated count epred drops lb | Feature | Silent | truncated counts | Fixed (#1923) | Fixed |
| brms-33 | `inv_gaussian_lccdf()` sign | Feature | Silent | right-censored inverse.gaussian | Fixed (#1899) | Fixed |
| brms-34 | censored row under `trunc()` | Feature | Silent | cens with a two-sided window, or left cens with lb | Present (lane trunc) | Report (Tier 2) |
| brms-35 | `rdirichlet()` underflow | Feature | Silent | small `phi` is a usual estimate | Present (18 and 9328 NaN rows of 20000) | Report (Tier 2) |
| brms-36 | interval-censored `cox()` row is -Inf | Feature | Loud | interval censoring on cox | Present | Reported (#1948) |
| brms-37 | `sar()` complex eigenvalues | Feature | Loud | row-standardized W, the spdep default | Present (`eigenMsar` is complex) | Report (Tier 2) |
| brms-38 | `sar()` with weights, se, cens or trunc does not parse | Feature | Loud | combination | Present (`normal_lagsar_lpdf(Y[n] \| ...)`) | Low |
| brms-39 | `sar(type = "error")` epred and fitted fail | Feature | Loud | every error-SAR fit | Present (0-column matrix, `is.null()` test) | Report |
| brms-40 | `mo()` and `attr(x, "min")` | Edge | Silent | undocumented attribute | Present (fit 1..4, new 0..3) | Skip |
| brms-41 | mv `subset()` plus `mo()` codes new data | Edge | Silent | mv plus subset plus mo plus newdata | Present (code 3 past `Jmo_y = 2`, no refusal) | Low |
| brms-42 | `lb` on class `cor` | Edge | Loud | meaningless input | Present (`cholesky_factor_corr<lower=0>`) | Skip |
| brms-43 | student rescor, one `resp` reads `nu = 1` | Feature | Silent | mv student with rescor, any one-resp method | Present (`pfix$nu <- 1`) | Report |
| brms-44 | permuted `resp` under rescor stops | Edge | Loud | unusual call order | Present (`get_cornames(resp)`) | Low (with -43) |
| brms-45 | `cov = FALSE` latent AR mean dropped | Feature | Silent | `ar(cov = FALSE)` on non-gaussian families | Present (`predictor_ac()` unchanged) | Report (Tier 2; user decision) |
| brms-46 | `mi()` plus `cens()` reads Y | Edge | Loud | combination; 0 draws | Present (`Y[Jevent]`, not `Yl`) | Skip |
| brms-47 | `mm()` weights under one id | Edge | Silent | combination | Present (`W_1_1`, `W_1_2` per group) | Skip |
| brms-48 | `cor` under one id, order decides | Edge | Silent | combination | Present (swapped: no `L_1`) | Skip |
| brms-49 | nl formula drops ARMA | Feature | Silent | nl plus autocor | Present (no `predictor_ac()` call) | Report (Tier 2, with -45) |
| brms-50 | `me()` new data, one latent per predictor | Feature | Silent | shared `me()` across responses or dpars | Present (one `rnorm()` per term) | Low |
| brms-51 | mixture GEV xi over all rows | Feature | Silent | deprecated family | Present (`scale_xi(tmp_xi1, Y, ...)`) | Skip |
| brms-52 | `center = FALSE` cumulative does not compile | Feature | Loud | documented option | Present | Report (with -16) |
| brms-53 | mock backend does not return | Tooling | Loud | rare route, large fits | Not checked | Skip |

## brms (new entries from the round of 2026-12-03, uncommitted)

All entries were seen on 2.24.0 by their lanes.

| ID | Defect | Class | Mode | Why this class | Status on 2.24.0 | Verdict |
|---|---|---|---|---|---|---|
| brms-54 (cox) | `bhaz()` knots read to 15 digits | Edge | Silent | knots typed at the data range to over 15 digits | Lane only | Skip |
| brms-54 (trunc) | far-window `log_lik()` is infinite | Edge | Silent | tails past e^-700; NEWS says these families are not covered | Lane only | Skip |
| brms-55 (trunc) | R `log1m_exp(0)` and `log_sum_exp(Inf, x)` are NaN | Edge | Silent | values at the edges | Present (`NaN NaN NaN`) | Low |
| brms-54 (ordbeta), ppout-7 | `output =` on ordbeta returns draws | Feature | Silent | new family with new feature | Present (not in `pp_output_random_only_families`) | Report (bundle 9) |
| brms-55 (ordbeta) | ordbeta mixture with cens does not compile | Edge | Loud | combination | Present (calls undefined `ordbeta_lccdf()`) | Low |
| brms-56 (ordbeta) | `dordbeta()` tails lose digits | Edge | Silent | cutpoints far from the mean | Present (-Inf for -39.52) | Low |
| brms-ppout-1 | vector `q` read per draw | Feature | Silent | any vector `q` in `output =` | Lane only | Report (bundle 9) |
| brms-ppout-2 | CDF outside [0, 1] beyond a trunc window | Edge | Silent | `q` outside the window; `q = Y` is inside | Present (`pp_cdf()` has no clamp) | Low (bundle 9) |
| brms-ppout-3 | `predict(output = "quantile")` always stops | Feature | Loud | every call | Present (`predict.brmsfit()` has no `q` or `p`) | Report (bundle 9) |
| brms-ppout-4 | `log.p` upper tail is `log(1 - F)` | Edge | Silent | far tails | Present | Low (bundle 9) |
| brms-ppout-5 | `qdiscrete_weibull(0)` is -1 | Edge | Silent | `p = 0`, rare family | Present (`-1 0 0`) | Low (bundle 9) |
| brms-ppout-6 | truncated-count epred caps `ub` at 3 max(mu) | Feature | Silent | finite `ub` above 3 max(mu) | Present (`posterior_epred_trunc_poisson()`) | Report |

## RTMB, RTMBdist and TMB

| ID | Defect | Class | Mode | Why this class | Status now | Verdict |
|---|---|---|---|---|---|---|
| RTMB-1 | non-finite third derivatives of pbeta, pbinom, pnbinom | Edge | Loud | third derivatives; NaN gradient only at x = a/(a+b) exactly | Present on 2.0 (-Inf; NaN at (0.3, 300, 700)) | Skip |
| RTMB-2 | `dbeta(log = TRUE)` NaN gradient at large shapes | Edge | Loud | shapes near 1e4 | Present (NaN at 3e3, 7e3) | Low |
| RTMB-3 | `pnorm(log.p = TRUE)` derivatives in the far tail | Edge | Silent | x below -1e3 | Present (9990923; 3169.6) | Low (draft ready) |
| RTMB-4 | `dnbinom_robust()` size gradient at large sizes | Common | Silent | every NB fit at its Poisson limit, glmmTMB `nbinom2` too | Present (1.22e-2 at log size 30) | Report |
| RTMB-5 | `OBS()` in a loop swaps data | Feature | Silent | `OBS()` on an indexed expression | Present (`2 2`) | Report |
| RTMB-6 | AD `dt()` at large nu | Edge | Silent | nu above 1e6 | Present | Skip |
| RTMB-7 | `ppois(lower.tail = FALSE, log.p = TRUE)` does not tape | Feature | Loud | upper-tail log CDF on the tape | Present | Low |
| RTMB-8 | `pbeta()` shape derivative at whole shapes | Feature | Silent | integer shapes are ordinary | Present on CRAN 2.0 (0 at a = 2) | Reported (RTMB#93) |
| RTMB-9 | `pgamma()` second and third derivatives | Edge | Loud | Laplace on a gamma CDF | Present (90.5 percent finite on 200 points) | Check (RTMB#95, #100) |
| RTMBdist-1 | inverse-Gaussian log upper tail on the probability scale | Edge | Silent | far tail | Present on 1.2.1 (-Inf for -54.49) | Low |
| RTMBdist-2 | `pinvgauss()` NaN at shape/mean above 355 | Edge | Silent | near-gaussian IG | Present (`NaN NaN NaN`) | Low |
| RTMBdist-3 | `pskewnorm()`, `pvm()` do not tape | Feature | Loud | CDFs on the tape | Fixed in 1.2.1 | Fixed |
| RTMBdist-4 | `dexgauss()` switches to a gaussian near lambda sigma 20 | Edge | Silent | near-gaussian exgaussian | Present (-0.9189385 for -0.9214231) | Low |
| RTMBdist-5 | `dbetabinom()` at large shapes | Edge | Silent | reached when a beta-binomial fit meets binomial data | Present on 1.2.1 (-1536, 0 for -5.69) | Report (Tier 2) |
| TMB-1 | taped `tanh()` second derivative NaN at abs(x) >= 711 | Edge | Loud | large arguments | Present (NaN) | Low (one-line fix) |
| TMB-2 | CRAN macOS binaries fail to load on the GitHub runner | Tooling | Loud | CI only | Not checked | Skip |
| TMB-3 | `marginal_gk` one-dimensional, rescaling frozen | Feature | Silent | experimental `integrate` | Not rerun (TMB unchanged) | Low |
| TMB-4 | ADFun finalizer and a lazy-load promise | Edge | Loud | once per session, many tapes | Not rerun | Low |
| TMB-5 | `sparse_hessian_compress` wrong gradient | Feature | Silent | opt-in config | Not rerun (TMB unchanged) | Report (Tier 2; user decides) |
| TMB-6 | `oneStepGeneric` discrete with no `discreteSupport` | Feature | Silent | OSA residuals for counts | Not rerun | Low |
| TMB-7 | `marginal_gk` settings not read from R | Feature | Silent | experimental `integrate` | Not rerun | Low |
| TMB-8 | `compois_calc_logZ()` Laplace branch 2e-6 off | Edge | Silent | mu above 100, error 2e-6 | Lane only | Skip |
| TMB-9 | `compois_calc_logZ()` stops at 1e4 terms | Edge | Silent | nu near 1e-4 | Lane only | Skip |

## Stan-side and samplers

| ID | Defect | Class | Mode | Why this class | Status now | Verdict |
|---|---|---|---|---|---|---|
| tmbstan-1 | samples N(0, 1) against StanHeaders 2.39 | Tooling | Silent | build pairing | Fixed in 1.2.1 | Fixed (#33) |
| Stan-2 | `beta_binomial_lpmf()` at large shapes | Edge | Silent | the binomial limit | Not rerun | Reported (math#2508, #3153) |
| rstan-1 | rstan 2.32.7 and StanHeaders 2.39.1 do not compile | Tooling | Loud | toolchain | Not rerun; versions unchanged | Skip |
| rstan-2 | unknown `control` name returns an empty stanfit | Common | Docs | a typo anyone makes | Not rerun | Low |
| rstan-3 | `gamma_lcdf()` and `gamma_lccdf()` shape gradient | Feature | Silent | censored gamma; no bias shown | Not rerun | Check (math#3408) |
| Stan-1 | `neg_binomial_2_log_glm_lpmf()` at large phi | Edge | Silent | brms default negbinomial meets Poisson-like data | Not rerun | Report |
| stanli-1 | `pars =, include = FALSE` keeps only `lp__` | Feature | Silent | stanli is a brms 2.24.0 backend now | Not checked on 0.27.0 | Check |
| StanEstimators-1 | process exits 127 after a good run | Tooling | Crash | any script that loads it | Not installed | Low |
| SparseNUTS-1 | bare Matrix error, no fallback | Edge | Loud | model with no Laplace mode | Not installed | Skip |

## RTMBode and deSolve

| ID | Defect | Class | Mode | Why this class | Status now | Verdict |
|---|---|---|---|---|---|---|
| RTMBode-1 | failed deSolve call escapes the adjoint node | Feature | Loud | extreme parameters during a fit or a chain | Present on RTMB 2.0 ("Wrong output length") | Report (Tier 2) |
| RTMBode-2 | `events` fail on the AD path | Feature | Loud | any dosing model | Present on RTMB 2.0 ("unknown state variable in 'event'") | Report (Tier 2) |
| RTMBode-3 | `replace` and `multiply` events give wrong gradients | Feature | Silent | hidden by RTMBode-2 | Not reachable | Report (with -2) |
| RTMBode-4 | event times off the output grid | Feature | Loud | hidden by RTMBode-2 | Not reachable | Report (with -2) |
| RTMBode-5 | augmented system outgrows lsoda, NaN gradient | Edge | Silent | 10 or more states | Not rerun | Low |
| RTMBode-6 | forcings unusable, `approxfun()` frozen at t = 0 | Feature | Silent | time-varying inputs | Not rerun | Report (Tier 2) |
| deSolve-1 | lsoda work-array size message | Edge | Docs | 46340 states | Not rerun | Skip |

## Formula, smooth, and post-fit packages

| ID | Defect | Class | Mode | Why this class | Status now | Verdict |
|---|---|---|---|---|---|---|
| mgcv-1 | `PredictMat()` on `re` gives a wrong width at a new level | Feature | Silent | developer API; `predict.gam()` users are not affected | Present on 1.9.5 (2 x 11) | Low |
| mgcv-2 | `t2()` with `re` margin, unclear error | Feature | Docs | developer API | Present ("non-conformable arguments") | Skip |
| reformulas-1 | `splitForm()` drops terms that mention a special | Feature | Silent | `specials =` callers (package developers) | Present (`y ~ x`) | Reported (same cause as #18) |
| reformulas-2 | `x * (1 \| g)` fitted as `x + (1 \| g)` | Common | Silent | a plausible typo | Present | Reported (lme4#196) |
| knitr-1 | `tangle_block()` regex cuts nested calls | Tooling | Loud | pkgdown article build | Regex in CRAN 1.52 | Reported (#1753, fixed by #2466) |
| typetracer-1 | Windows paths pasted into string literals | Tooling | Loud | Windows only | Not rechecked (0.2.5) | Low |
| typetracer-2 | `grepl(tempdir())` without `fixed = TRUE` | Tooling | Loud | Windows only | Not rechecked | Low |
| typetracer-3 | `reload_pkg()` deletes the traced build | Tooling | Silent | autotest runs | Not rechecked | Low |
| typetracer-4 | one failed test stops the run | Tooling | Loud | autotest runs | Not rechecked | Low |
| autotest-1 | matrix parameter stops the run | Tooling | Loud | autotest runs | Not rechecked (0.2.0) | Low |
| emmeans-1 | `ref_grid()` hides the method's error | Feature | Docs | package developers | Present on 2.0.5 (`try(recover_data(...))`) | Low |
| marginaleffects-1 | fixed argument list per class | Feature | Docs | new model classes | Not checked past 1.0.0 | Skip (feature request) |
| marginaleffects-2 | matrix column stops `predictions()` | Feature | Loud | multinomial or cbind responses | Not checked past 1.0.0 | Low |
| gratia-1 | fixed `eps = 1e-7` for second derivatives | Feature | Silent | `derivatives(order = 2)` | Fixed in 0.12.1 | Fixed |

## Model packages and others

| ID | Defect | Class | Mode | Why this class | Status now | Verdict |
|---|---|---|---|---|---|---|
| drmTMB-1 | REML criterion changes with a sigma random effect | Feature | Silent | REML with a random `sigma` | Not installed | Check (0.7.1 or later) |
| drmTMB-2 | `ar(p = 1)` gives an internal error | Feature | Loud | formula spelling | Not installed | Low (with -1) |
| hmmTMB-1 | a column named `state` is read as known states | Feature | Silent | a common column name | Present (1.1.2) | Low (docs) |
| hmmTMB-2 | `ref =` refused with a formula matrix | Feature | Loud | documented argument | Present (1.1.2) | Low |
| ordinal-1 | cauchit `clm()` logLik differs by 0.003 | Feature | Silent | rare link | Not rerun; cause unknown | Skip |
| MASS-1 | cauchit `polr()` stops 2.9 nats short, code 0 | Feature | Silent | rare link | Not rerun | Check (start values) |
| rtdists-1 | LBA density subtracts two normal CDFs | Edge | Silent | tails | Present in 0.12.0 source | Low |
| EMC2-1 | `dWald()`, `pWald()` subtract two normal CDFs | Edge | Silent | tails | Not installed | Low |
| mice-1 | Reiter df NaN at few imputations (owner: mitml) | Feature | Loud | `D1()` with `m = 3` or `4` and a finite `dfcom` | Present (mice 3.20.0, mitml 0.4.5) | Report (Tier 2, to mitml) |
| hBayesDM-1 | 1.2.1 does not install on StanHeaders 2.39.1 | Tooling | Loud | old release | Not rerun | Skip |
| CmdStan-1 | vendored TBB fails under GCC 14.3.0 | Tooling | Loud | Windows toolchain | Not rerun | Skip |
| pkgcheck-1 | markdown report is a list | Tooling | Loud | CI | Open upstream | Reported (#444, #465) |
| pkgcheck-2 | anonymous API request fails the CI check | Tooling | Loud | CI | Not checked; #449 was another cause | Low |
| covr-1 | child with a package copy stops the run | Tooling | Loud | test harness | covr 4.0.0 not installed | Check (#786) |
| quantreg-1 | `rq.fit.br(tau = -1)` crashed once | Edge | Crash | seen once | Not reproduced | Skip |
| R-1 | `dnbinom(mu =)` digits at large size | Edge | Silent | size e^18 to e^26 | Not rerun | Skip |

## Already reported upstream (reported by others)

The class is for the topic as the frmtmb record names it. The state is
from `gh issue view` on 2026-12-04. Nothing here needs a report.

| Issue | Topic in the record | Class | State |
|---|---|---|---|
| brms#391, #734 | nlpar that collides with a column | Feature | closed |
| brms#494 | single-row newdata (issue title is about `reloo`; topic mismatch) | Common | closed |
| brms#1070 | interval censoring at distributional bounds | Feature | closed |
| brms#1716 | `cens()` with dpar formulas | Feature | closed |
| brms#1747 | row order with structured covariances | Feature | closed |
| brms#1828 | `mo()` times a factor of 3 or more levels | Feature | closed 2026-11-06 |
| brms#1903, #1923 | discrete truncation with F(lb - 1) | Feature | closed; fixed in 2.24.0 |
| lme4#144 | rank-deficient designs | Common | merged PR |
| lme4#164, #819 | nlmer newdata; nlmer SEs | Feature | open |
| lme4#180, #682 | non-integer responses | Common | closed 2026-11-21 |
| lme4#196 | `x * (1 \| g)` | Common | open |
| lme4#234 | `(1 \| a * b)` expansion | Feature | open |
| lme4#303 | prediction at an aliased cell | Common | open |
| lme4#156, #464 | grouping factors written as calls | Common | open |
| lme4#616 | numeric against character levels in newdata | Common | open |
| lme4#622 | `anova()` with different n | Common | open |
| lme4#737 | ordinal `simulate()` type (issue title: `simulate()` with NAs; topic mismatch) | Feature | closed |
| lme4#818 | `\|\|` over a factor | Common | open |
| lme4#880 | zero prior weights | Edge | closed 2026-11-24 |
| glmmTMB#402 | data-dependent bases at predict time | Common | closed |
| glmmTMB#439 | non-default contrasts in prediction | Feature | closed |
| glmmTMB#625 | offsets in dpar formulas (issue title: offset with no fixed effects; topic mismatch) | Feature | closed |
| glmmTMB#773, #937 | matrix-attribute responses and offsets | Feature | closed |
| glmmTMB#776 | REML `anova()` (issue title: working residuals; topic mismatch) | Feature | closed |
| glmmTMB#923 | `re.form = NA` without grouping columns | Common | closed |
| glmmTMB#983, #1143 | REML predictions | Feature | open |
| glmmTMB#1082 | tensor-product smooths | Feature | open |
| glmmTMB#1278 | `ar1()` with gapped levels (issue: dropping unused grouping levels) | Feature | open |
| glmmTMB#1317, #1319, #1325 | `cbind()` responses; no free parameters | Edge | closed |
| brms#674, #779; glmmTMB#634, #798, #847, #873, #1120 | regression tags | Feature | all closed except glmmTMB#847; #873 is a release plan |
| kaskr/tmbstan#27 | parallel chains on Windows | Tooling | open (frmtmb records say that they work now) |
