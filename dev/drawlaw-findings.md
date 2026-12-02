# Lane drawlaw: the draw law of predict() (round of 2026-11-30)

Base 00c68f48 (frmtmb 0.84.0 plus tests and CI), branch wt-r86-drawlaw,
library `C:/Users/adf44/source/r/wt-drawlaw-lib`, base build rellib-r23.
Brief `round-briefs/r086-drawlaw.md`: backlog items 5478 (option (c)),
6474, 6486 with 5457 and 6679, and 6494, 5437, 5464, 5497, 5507, 5514,
5471. Logs named here are local (gitignored, `dev/drawlaw-out/`); every
number this record rests on is pasted here from them.

STATUS: done on 0.85.0 (section 9a). Sections 7
and 8 supersede sections 2d, 2e and the first build's pool of 1000
where they disagree.

## Summary

- 5478: option (c) built. Each firing direction's steep side is
  narrowed along the direction, the directions read in turn.
- 6474: open. A check of the Estimate column was built and, after the
  review, dropped: it warned on correct fits (section 7). No change of
  the law can remove the defect.
- 6486: the reweighting resamples from a pool kept with the fit (4000
  proposals since the fix round, growing with `ndraws`).
- 5457: memory bounded (blocks of 32 MB); time not capped.
- 6679: measured; not changed (already once per fit).
- 5471: the product is formed once, the QR not at all.
- 5464: fixed by the pool on the reweighting path; gone on the
  random-slope path.
- 5497: the message names the direction that makes the draws reweight.
- 5514: an unseen level is refused before the draw law is read.
- 6494, 5437, 5507: measured or reasoned, not changed (section 4).

## Scripts

- `dev/drawlaw-run.sh`: runs one R script alone, Rtools at the end of
  PATH, output to a log. `dev/drawlaw-install.sh`, `dev/drawlaw-roxy.R`:
  roxygenise and install into the lane library only.
- `dev/drawlaw-cases.R`: the random-slope fires of 5478 rebuilt from
  their generators (S0.1, S0.2 of `dev/predraw2-cases.R`; slpw, slp10,
  prsp of `dev/reviews/drawdir-review-survey.R`), with the
  known-parameter law of a new level.
- `dev/drawlaw-brms.R`: brms 2.23.0 posteriors on those fits.
- `dev/drawlaw-proto-c.R`, `-c2.R`, `-c3.R`: option (c) prototyped on
  the base build, four variants.
- `dev/drawlaw-fires.R`: the fires on a built library.
- `dev/drawlaw-csum.sh`: widths and MAE against brms's, no R.
- `dev/drawlaw-p28.R`, `dev/drawlaw-brms-mix.R`: 6474 on rellib-r23 and
  in brms. `dev/drawlaw-yk.R`, `dev/drawlaw-ek.R`: two candidate checks
  for 6474 measured on the corpora before building.
- `dev/drawlaw-cost.R`: cost before and after.
- `dev/drawlaw-mixcov.R`: `dev/drawdir-mixcov.R` on rellib-r23, with the
  first predict()'s time.
- `dev/drawlaw-run-tests.R`, `dev/drawlaw-run-par.sh`: lane copies of
  the release runner and driver (FIRE lines carry `warn_only`).

## 1. Backlog 5478, option (c): the steep side narrowed along the direction

### 1a. The reference: brms 2.23.0 posteriors

`dev/drawlaw-brms.R` (log `dev/drawlaw-out/brms-1.txt`), brms 2.23.0
with its default priors on each fit's own data, 4 chains of 6000 after
1000 warmup, seed 11 (one compile per model, then `update(newdata = )`);
the new level from `posterior_predict(allow_new_levels = TRUE,
sample_new_levels = "gaussian")`, 20000 draws, seed 1; coverage under
the law with the parameters known; MAE of `posterior_epred()`'s mean
against the true conditional mean (spaces condensed):

    == S0.1:14 brms 72 s draws 20000 max rhat 1.0008 divergent 0 | mae 0.3167 | new cov90 0.945 w90 5.083 cov98 0.995 w98 7.345
    == S0.1:16 brms 8 s draws 20000 max rhat 1.0013 divergent 0 | mae 0.3080 | new cov90 0.946 w90 5.007 cov98 0.995 w98 7.251
    == S0.1:24 brms 7 s draws 20000 max rhat 1.0008 divergent 5 | mae 0.2902 | new cov90 0.914 w90 4.669 cov98 0.987 w98 6.792
    == S0.2:8 brms 8 s draws 20000 max rhat 1.0011 divergent 2 | mae 0.2488 | new cov90 0.965 w90 5.651 cov98 0.998 w98 8.263
    == slpw:12 brms 81 s draws 20000 max rhat 1.0012 divergent 10 | mae 6.6142 | new cov90 0.856 w90 119.255 cov98 0.961 w98 169.064
    == slpw:14 brms 17 s draws 20000 max rhat 1.0008 divergent 5 | mae 7.1568 | new cov90 0.841 w90 124.203 cov98 0.955 w98 175.853
    == slpw:15 brms 13 s draws 20000 max rhat 1.0009 divergent 2 | mae 7.6331 | new cov90 0.886 w90 131.938 cov98 0.977 w98 188.805
    == slpw:18 brms 16 s draws 20000 max rhat 1.0010 divergent 4 | mae 6.8989 | new cov90 0.946 w90 157.238 cov98 0.994 w98 226.133
    == slp10:10 brms 17 s draws 20000 max rhat 1.0018 divergent 26 | mae 10.2705 | new cov90 0.881 w90 205.219 cov98 0.984 w98 316.032
    == prsp:1 brms 92 s draws 20000 max rhat 1.0013 divergent 4 | mae 0.7290
    == prsp:10 brms 25 s draws 20000 max rhat 1.0007 divergent 4 | mae 0.5261

Every chain set converged (max R-hat 1.0018), with a few divergences on
all but two. This is brms itself, not `frm_sample()` with brms's priors
(the review's arm). ordrs:9 (ordinal) was not run: its epred is per
category, as the review noted.

### 1b. The option as filed, and three variants (prototypes)

Option (c) as filed: along each firing direction (the parameter moved
by its standard deviations, the others by their regression on it: a
unit vector `u` of the deviates), read the log-likelihood through the
side law, find where it falls by `z^2 / 2`, z = 1 to 4, and map each
draw's coordinate `w = u'Z` on that side through `draw_edge_map()` (the
side law's own map and blend). The other side and the rest of the draw
stay the normal law's. Prototyped by patching `draw_reweight()` on
rellib-r23, 20000 draws, seed 1 (`dev/drawlaw-proto-c.R`, log
`dev/drawlaw-out/proto-c-1.txt`; variants in `dev/drawlaw-proto-c2.R`
and `-c3.R`, logs `proto-c2-top.txt`, `proto-c2-par.txt`,
`proto-c3-iter.txt`). Mean |log ratio| of the new level's widths to
brms's, from `dev/drawlaw-csum.sh`:

| variant | several firing directions | w90 | w98 |
|---|---|---|---|
| normal law (0.84.0) | - | 0.085 | 0.286 |
| seq | each mapped in turn, each read under the normal law | 0.093 | 0.091 |
| top | the largest only | 0.066 | 0.126 |
| par | each mapped from the original projections | see below | |
| iter (built) | in turn, each read under the narrowed law | 0.064 | 0.072 |

(normal law and seq over the 8 warn-only fits with a new level; top and
iter over the 6 of them with more than one firing direction. par was
stopped after its first fit, S0.1:14 at 0.918 and 0.915 of brms, as far
as seq.)

- seq narrows one weak combination twice: S0.1:16 went to 0.872 and
  0.861 of brms (normal law 1.107 and 1.678). The firing directions of
  these fits are nearly one: cosines between them 0.724, 0.804, 0.812,
  0.655, 0.789, 0.678 and 0.913 (S0.1:14, :16, :24, slpw:14, :18,
  slp10:10, prsp:10).
- top missed slpw:14: its largest direction (-theta_3, excess 11.3) is
  just over the threshold and blends to 0.054 of a narrowing, while the
  second (+theta_2, 9.0) blends to 0.75; its 98% width stayed 1.407 of
  brms's.
- iter takes the largest first and reads the next under the narrowed
  law: on S0.1:14 the second direction's drop at 1 sd fell from 14.10
  to 0.914 and its blend to 0, so it adds nothing; on slpw:14 the first
  narrows a little and the second most. Built.

### 1c. As built, against brms (`dev/drawlaw-fires.R`)

Log `dev/drawlaw-out/fires-lane.txt`, lane library, 20000 draws, seed
1; "norm" is the same fit with the cached verdict's fire set FALSE (the
normal law and side law: 0.84.0's draws on a warn-only fit). Spaces
condensed:

    S0.1:14   lane  mae 0.3182 (brms 0.3167, ratio 1.005) | w90 5.011 / 5.083 = 0.986 | w98 7.609 / 7.345 = 1.036
    S0.1:14   norm  mae 0.3176 (brms 0.3167, ratio 1.003) | w90 5.199 / 5.083 = 1.023 | w98 10.688 / 7.345 = 1.455
    S0.1:16   lane  mae 0.3117 (brms 0.3080, ratio 1.012) | w90 4.807 / 5.007 = 0.960 | w98 7.602 / 7.251 = 1.048
    S0.1:16   norm  mae 0.3140 (brms 0.3080, ratio 1.019) | w90 5.544 / 5.007 = 1.107 | w98 12.166 / 7.251 = 1.678
    S0.1:24   lane  mae 0.3007 (brms 0.2902, ratio 1.036) | w90 4.650 / 4.669 = 0.996 | w98 7.224 / 6.792 = 1.064
    S0.1:24   norm  mae 0.3023 (brms 0.2902, ratio 1.042) | w90 4.890 / 4.669 = 1.047 | w98 8.220 / 6.792 = 1.210
    S0.2:8    lane  mae 0.2520 (brms 0.2488, ratio 1.013) | w90 5.349 / 5.651 = 0.947 | w98 7.999 / 8.263 = 0.968
    S0.2:8    norm  mae 0.2475 (brms 0.2488, ratio 0.995) | w90 6.105 / 5.651 = 1.080 | w98 12.040 / 8.263 = 1.457
    slpw:12   lane  mae 7.4491 (brms 6.6142, ratio 1.126) | w90 111.795 / 119.255 = 0.937 | w98 161.286 / 169.064 = 0.954
    slpw:12   norm  mae 7.2759 (brms 6.6142, ratio 1.100) | w90 19471.463 / 119.255 = 163.276 | w98 3714752.798 / 169.064 = 21972.465
    slpw:14   lane  mae 7.1376 (brms 7.1568, ratio 0.997) | w90 118.032 / 124.203 = 0.950 | w98 172.966 / 175.853 = 0.984
    slpw:14   norm  mae 7.1324 (brms 7.1568, ratio 0.997) | w90 133.170 / 124.203 = 1.072 | w98 253.249 / 175.853 = 1.440
    slpw:15   lane  mae 7.8512 (brms 7.6331, ratio 1.029) | w90 116.065 / 131.938 = 0.880 | w98 168.520 / 188.805 = 0.893
    slpw:15   norm  mae 7.8704 (brms 7.6331, ratio 1.031) | w90 116.807 / 131.938 = 0.885 | w98 170.719 / 188.805 = 0.904
    slpw:18   lane  mae 7.3965 (brms 6.8989, ratio 1.072) | w90 148.118 / 157.238 = 0.942 | w98 220.279 / 226.133 = 0.974
    slpw:18   norm  mae 7.3011 (brms 6.8989, ratio 1.058) | w90 156.917 / 157.238 = 0.998 | w98 249.877 / 226.133 = 1.105
    slp10:10  lane  mae 10.3068 (brms 10.2705, ratio 1.004) | w90 165.669 / 205.219 = 0.807 | w98 247.243 / 316.032 = 0.782
    slp10:10  norm  mae 10.2731 (brms 10.2705, ratio 1.000) | w90 162.053 / 205.219 = 0.790 | w98 243.882 / 316.032 = 0.772
    prsp:1    lane  mae 0.6989 (brms 0.7290, ratio 0.959)
    prsp:1    norm  mae 0.7004 (brms 0.7290, ratio 0.961)
    prsp:10   lane  mae 0.6228 (brms 0.5261, ratio 1.184)
    prsp:10   norm  mae 0.5661 (brms 0.5261, ratio 1.076)

Over the 8 warn-only fits with a new level (slpw:12 left out, a mixed
fire that is reweighted; log `fires-lane-wo.txt`), mean |log ratio to
brms| at 90% goes 0.085 (normal law) to 0.071 and at 98% 0.286 to
0.072. The prototype's iter numbers are reproduced to every printed
digit.

Reading it:

- The far tail is mended. The normal law's 98% width was 1.21 to 1.68
  times brms's on the four S fits and 1.44 and 1.11 on slpw:14 and :18;
  narrowed it is 0.97 to 1.06 times on the S fits and 0.98 and 0.97 on
  those two. On slpw:15 and slp10:10, where the normal law is already
  narrower than brms (0.90 and 0.77 at 98%), the narrowing is small
  (the blend) and moves them by 1%.
- No overshoot at 90%: 0.947 to 0.996 of brms on the S fits (normal law
  1.023 to 1.107; the reweighting was 0.89 on S0.1:14 and :16 in the
  review). slpw:18 goes from 0.998 to 0.942.
- In-sample MAE: within 1% of the normal law's on 7 of the 10 warn-only
  fits; worse on S0.2:8 (+1.8%), slpw:18 (7.301 to 7.397, +1.3%) and
  prsp:10 (0.566 to 0.623, +10%; brms 0.526). The reweighting was worse
  on 10 of 12, by 2% to 62% (prsp:10 0.918). prsp:10's direction falls
  by 6.4 at half a standard deviation where the law says 0.125, so its
  steep side is cut to 3% of the law's reach: its normal law misreads
  the likelihood even near the estimate.
- slpw:12 (a mixed fire) is reweighted, now from the pool (section 3):
  90% 0.937 and 98% 0.954 of brms, Pareto k 0.775 (the warning), MAE
  7.449 (normal law 7.276, brms 6.614). Before the pool its 90% width
  was 114.8 with k 0.80 (`dev/drawdir-findings.md`).

So option (c) holds up on these fits and is built. It is still a
likelihood-based law: on slpw:15 and slp10:10 brms's prior makes the
posterior wider than the likelihood says, and frmtmb stays at 0.78 to
0.90 of it there, as before.

### 1d. What was built (`R/predict-brms.R`)

- `draw_check_dirs()` returns `ends`, each direction end above the
  threshold (position, side, excess, the share of the distance it was
  read at), cached by `draw_check()` as `chk$ends`.
- `draw_dir_law()` and `draw_dir_law_build()`: on a warn-only fit, the
  ends in order of excess, each read with `draw_edge_reach()` through
  `draw_dir_points()` (the side law) after the maps already built, and
  kept where `draw_edge_blend()` gives it a weight above 0; cached per
  fit. Up to about 60 objective evaluations per end.
- `draw_dir_map()` maps the deviates. `draw_reweight()`'s warn-only
  branch returns the draws of the mapped deviates and says so once per
  fit (`draw_dir_say()`, class `frmtmb_draw_held`). Where no end is
  steep enough to narrow, the 0.84.0 warning (`frmtmb_draw_wide_tail`)
  stays.
- `?predict.frmtmb_fit` and NEWS say it.

## 2. Backlog 6474: a near-empty mixture component's slope

### 2a. Reproduced on rellib-r23 (`dev/drawlaw-p28.R`)

Log `dev/drawlaw-out/p28-base.txt`; the sweep generator, 300 rows,
`mixture(poisson(), poisson())`; predict() 1000 draws, seed 1. "E" is
the expected response of each parameter draw (weights times means,
checked against `fitted()` at the estimates: largest relative
difference 2.4e-15 and 0):

    == seed 1 logLik -560.256293
    predict mae 17.8444 fitted mae 0.2721 | said  | fire FALSE excess 0.037 dir 2.701 (theta1_(Intercept))
    E draws: mae of mean 342.2181 | khat rows median 0.684 max 2.010, > 0.7 on 145 of 300 rows | at the 3 largest x: x 2.65 khat 1.66 mean 6.219e+04 truth 6.018; ...
    == seed 28 logLik -557.7351249
    predict mae 341.6036 fitted mae 0.1401 | said  | fire FALSE excess -0.035 dir 3.322 (mu1_x)
    E draws: mae of mean 2058.7093 | khat rows median 0.941 max 3.720, > 0.7 on 185 of 300 rows | at the 3 largest x: x 2.51 khat 3.72 mean 3.911e+05 truth 5.774; ...

The item's numbers reproduce on 0.84.0 (17.8 and 342; fitted 0.27 and
0.14), with nothing said. Seed 1's near-empty component is the second
(weight logit 4.72, slope 1.97 with standard error 1.83); seed 28's the
first (logit -4.22, slope -2.11, standard error 2.59).

### 2b. The reference: brms 2.23.0 (`dev/drawlaw-brms-mix.R`)

Log `dev/drawlaw-out/brmsmix-1.txt`, default priors, 4 chains of 2000
after 1000 warmup, seed 11:

    == seed 1 brms 577 s draws 8000 max rhat 1.533 divergent 4703 | epred mae 4.137e+300 median-row |err| 2.655e+65 | predict mae 1.277e+285 | khat rows median 4.020 max 17.656 > 0.7 on 300 of 300
      b_mu1_x  1% -235.107  5% -195.422  50% 0.331  95% 240.077  99% 269.439
      b_mu2_x  1% -221.972  5% -146.107  50% 0.304  95% 170.284  99% 247.400
    == seed 28 brms 310 s draws 8000 max rhat 1.748 divergent 5261 | epred mae 1.873e+300 median-row |err| 3.577e+78 | predict mae 4.464e+297 | khat rows median 5.486 max 24.752 > 0.7 on 300 of 300

(quantile rows condensed from the printed table). brms's flat prior on
the coefficients leaves the empty component's slope unbounded: its
posterior reaches slopes of 240, its chains do not mix (R-hat 1.53 and
1.75, about 60% of transitions divergent), and its predictive means are
1e285 and beyond. The brms posterior is no reference that frmtmb could
match here; it is far worse than frmtmb's normal law. As predraw2
found, no likelihood-based law can bound that slope, and brms's default
prior does not either.

### 2c. Two candidate checks, measured before building

`dev/drawlaw-yk.R` (the call's own response draws) and
`dev/drawlaw-ek.R` (the expected response of each replicate), on
rellib-r23, 1000 draws, seed 1, per row the Pareto k of the tail of
|v - median(v)| by `loo::psis()`, a row read where its largest
deviation is above 0.01 of their sum. Logs `dev/drawlaw-out/yk-base-*.txt`,
`ek-base-1.txt`; fits with a row at k > 0.7, per group (awk over the
logs):

- On the response draws: fires on 4 of 10 logit GLMs, 3 of 10 poisson
  GLMs, 5 of 5 negative binomial GLMs, 18 of 30 poisson GLMMs, 13 of 30
  bernoulli GLMMs, 24 of 40 of the mixture design: the ties of
  discrete draws and the families' own tails. Rejected.
- On the expected response: 0 of 455 fits of other designs (G6 40,
  R0.1 50, R0.3 50, S0.1 25, S0.2 25, glm_gaussian, glm_poisson,
  glm_logit 10 each, negbin, gamma, beta, student 5 each, pglmm 30,
  bglmm 30, zip 30, the 25 other sweep fits with a mean, mixg 30 and mixp 30
  (mixtures of two well-identified components), mix40 gaussian 40);
  the largest deviation's share on mixg was at most 0.008. On the 40
  fits of the item's design it fires on 5:

      mix40:mixture_poisson:boundary:1   screened 300 k>0.7 147 max k 1.984 | E mae 342.2 fitted mae 0.2721
      mix40:mixture_poisson:boundary:28  screened 300 k>0.7 187 max k 3.750 | E mae 2059  fitted mae 0.1401
      mix40:mixture_poisson:boundary:8   screened 300 k>0.7 215 max k 1.629 | E mae 2.357 fitted mae 0.1447
      mix40:mixture_poisson:boundary:30  screened 300 k>0.7   5 max k 0.870 | E mae 0.09595 fitted mae 0.0564
      mix40:mixture_poisson:boundary:29  screened  20 k>0.7   1 max k 0.923 | E mae 0.05745 fitted mae 0.07527

  the three furthest from the truth of the 40 (the next, seed 10, is
  0.239 against fitted 0.216), and two at 1 and 5 rows. Built.

### 2d. What was built (`R/predict-brms.R`)

- `predict_simulate(mean_check = )`, set by predict() where the
  Estimate column is a mean of the draws (`summary = TRUE`,
  `robust = FALSE`, no `transform`, `propagate_error = TRUE`).
- `predict_mean_draw()`: each replicate's `response_mean()` at its
  dpars, per row; not read for a category-valued or matrix-valued
  response, a family with no mean, a response with `trunc()` bounds
  (its mean can integrate per row), or under `draw_mean_min` = 100
  draws.
- `predict_report_heavy_mean()`: per row, the screen `10 / ndraws` (a
  light tail's share is about `4 / ndraws`), then `loo::psis()`; a row
  above `draw_pareto_tol` warns, class `frmtmb_draw_heavy_mean`, with
  the count of rows, the first three and the largest k, and names
  `robust = TRUE` and `fitted()`. Without loo nothing is read.
- Takes nothing from the random number stream; one `response_mean()`
  per replicate.

What it does not do: the draws are unchanged, and the mean they give
is still far from the truth; the warning says so. A change of the law
cannot remove it without a prior (2b). The k is read from the call's
own draws, so it can depend on `ndraws` near 0.7, as 5464 described for
the Pareto warning.

### 2e. As built, on the lane library (`dev/drawlaw-hm.R`)

Log `dev/drawlaw-out/hm-lane.txt`: predict() with its summary, 1000
draws, seed 1, on the corpora of 2c plus gglm (108), gglms (20), gri
(96), grs (48) and kd (190). Warnings of class `frmtmb_draw_heavy_mean`:
none on 892 fits outside the item's design (by group from the log:
gglm 108, kd 190, gri 96, grs 48, gglms 20, G6 40, R0.1 50, R0.3 50,
S0.1 25, S0.2 25, glm_* 30, negbin, gamma, beta, student 5 each,
pglmm 30, bglmm 30, zip 30, sweep 30, mixg 30, mixp 30, cumul 10; the
ordinal ones are not read), none on the 40 gaussian mixtures of mix40,
and 5 of the 40 poisson ones:

    mix40:mixture_poisson:boundary:1   rows 147 of 300 k 1.98
    mix40:mixture_poisson:boundary:8   rows 215 of 300 k 1.63
    mix40:mixture_poisson:boundary:11  rows 1 of 300 (row 148)
    mix40:mixture_poisson:boundary:28  rows 187 of 300 k 3.75
    mix40:mixture_poisson:boundary:30  rows 5 of 300 k 0.87

Against 2c's base reading, seed 29 (1 row) no longer warns and seed 11
(1 row) does: both fire the draw check, so their draws are now
resampled from the pool rather than from the call's own proposals. The
first predict() of these 300-row fits took 4.5 to 7.1 s with the check.

## 3. Backlogs 6486, 5457, 5471, 6679: cost

### 3a. Measured (`dev/drawlaw-cost.R`)

Logs `dev/drawlaw-out/cost-base.txt` (rellib-r23) and `cost-lane.txt`,
each in its own process, single runs on a machine shared by six lanes;
the objective evaluations are counted by wrapping `fit$obj$fn`, which
is load-independent:

    base R1 slpw:12 (fires, reweighted)             first predict  0.70 s ( 1091 evals) second  0.43 s ( 1001 evals)
    lane R1 slpw:12 (fires, reweighted)             first predict  0.70 s ( 1091 evals) second  0.17 s (    0 evals)
    base R2 poisson f(60) + x + (1 | g:2000) forced first predict 33.02 s ( 1001 evals) second 33.69 s ( 1001 evals)
    lane R2 poisson f(60) + x + (1 | g:2000) forced first predict 33.50 s ( 1001 evals) second  7.71 s (    0 evals)
    base D1 gaussian y ~ 0 + f(1000) p 1001 dirs  2.95 s | stat 0.03487559308 n 2002
    lane D1 gaussian y ~ 0 + f(1000) p 1001 dirs  0.63 s | stat 0.03487559308 n 2002
    base D2 gaussian y ~ 0 + f(2000) p 2001 dirs 38.07 s | stat 0.02456681209 n 4002
    lane D2 gaussian y ~ 0 + f(2000) p 2001 dirs  7.82 s | stat 0.02456681209 n 4002

(spaces condensed; R1 and R2 at 1000 draws, seeds 1 and 2; R2's verdict
forced to fire after a first call of 20 draws; on R1 the first call
also pays the check and the per-direction reading.)

- 6486: the first call that reweights costs what it did (1001
  evaluations: the pool of 1000 and the estimate); a later call
  evaluates nothing. R2's second call drops from 33.7 s to 7.7 s, the
  simulation of 1000 replicates of 20000 rows, which both builds pay.
- 5471: the per-direction reading at p = 1001 takes 0.63 s where it
  took 2.95 s, and 7.82 s where it took 38.07 s at p = 2001. The
  product with the factor is formed once for both sides of each
  direction, and the QR of the factor's columns is gone: the deviates
  of a direction lie in the span of those columns, so their
  Mahalanobis distance is `(t * draw_edge_k)^2` by construction (an
  identity, so not measured). `stat` and the evaluation count are the
  same to all ten printed digits.
- 5457: the deviates are read in blocks of at most 2^22 doubles (32 MB)
  per matrix, where 0.84.0 held three `p x 2p` matrices and the QR's
  output at once (at p = 5000, 400 MB each). That bound is by
  construction. The instrument meant to measure it did not work:
  `gc()`'s "max used" counts garbage not yet collected (D2: 581 MB above
  the start on the base, 639 MB on the lane, in blocks of 1048
  directions), and at p = 3001 the process's peak working set was set
  by the fit itself (2333 MB before the reading on the base; it rose 44
  MB in a reading of 116.3 s, and 0 MB on the lane in 19.7 s;
  `dev/drawlaw-mem.R`, logs `mem-*-3000.txt`, stat 0.02002700869 on
  both). The time is not capped: the reading still costs 2p
  evaluations, an inner solve each on a fit with random effects. A cap
  on p would drop the reading where dilution is worst (as the drawdir
  record argued), so none was built.
- 6679 (the side law's first-call cost) was already once per fit; not
  changed. The direction law of section 1 adds up to about 60
  evaluations per firing end, once per fit.

### 3b. Values

Where nothing fires, nothing changed: the pool, the direction law and
the mean check sit behind the verdict and the summary flags, and the
first two tests of `test-predict-draw-check.R` that compare with the
mocked arm (`expect_identical`) pass. Where the draws are reweighted,
they are now resampled from the pool, so a call's values differ from
0.84.0's draw for draw; section 3c compares them in distribution.

### 3c. The pool against the per-call reweighting, in distribution

`dev/drawlaw-mixcov.R` (`dev/drawdir-mixcov.R` with the first
predict()'s time) on the three mixture designs, seeds 1 to 40, 1000
draws, predict() seed 1, base (rellib-r23) and lane in separate
processes; summary `dev/drawlaw-mc-sum.R`, log
`dev/drawlaw-out/mc-sum.txt`:


    == mixture_gaussian: 40 seeds with both arms; verdicts differ on 0
      fired n 15 | cov90 base 0.9031 lane 0.9027 | cov98 base 0.9796 lane 0.9795 | w98 base 4.7322 lane 4.7388 | mae base 0.0627 lane 0.0606 | k>0.7 base 15 lane 15 | first predict base 26.6 s lane 26.2 s
      fired: lane mae lower on 8 of 15
      neither n 25: 25 with mae equal to 1e-9 base/lane

    == mixture_poisson: 40 seeds with both arms; verdicts differ on 0
      fired n 23 | cov90 base 0.9612 lane 0.9620 | cov98 base 0.9947 lane 0.9949 | w98 base 7.6807 lane 7.7404 | mae base 0.1258 lane 0.1272 | k>0.7 base 21 lane 21 | first predict base 42.5 s lane 41.8 s
      fired: lane mae lower on 11 of 23
      neither n 17: 17 with mae equal to 1e-9 base/lane

    == mixture_cumulative: 40 seeds with both arms; verdicts differ on 0
      fired n 22 | cov90 base     - lane     - | cov98 base     - lane     - | w98 base     - lane     - | mae base 0.0317 lane 0.0288 | k>0.7 base 20 lane 19 | first predict base 183.5 s lane 183.3 s
      fired: lane mae lower on 16 of 22
      neither n 18: 18 with mae equal to 1e-9 base/lane

The verdicts are the same on all 120 fits, and the 60 unfired fits are
equal to the base build. On the fired ones the pool gives the coverage
of the per-call reweighting to the third decimal, mean errors
of 0.0627 to 0.0606, 0.1258 to 0.1272 and 0.0317 to 0.0288 (lower on
8 of 15, 11 of 23 and 16 of 22), and the same count of k above 0.7
(15 of 15, 21 of 23; 20 to 19 of 22). The first predict(), summed over
the fired fits, costs the same (on these fits without random
effects an evaluation is cheap).
Backlog 6494 stands: 55 of the 60 reweighted mixtures warn.

## 4. Diagnostics: 6494, 5437, 5464, 5497, 5507, 5514

- 5497 (mixed fire names the wrong direction): fixed.
  `draw_check_dirs()` returns `say_stat` and `say_par`, the largest
  firing direction that is not a variance component's where any fires
  (else the largest); `draw_check_said_what()` names it. `dir` and
  `dir_par` keep the largest, for the verdict. On slpw:12 the
  message now names `sigma_(Intercept)` (log `fires-lane.txt`:
  "dir 202.7 (theta_3) say sigma_(Intercept)"). Test "a mixed fire
  names the direction that makes the draws reweight" (a 2-D objective:
  the variance component's direction 25, the coefficient's 9).
- 5514 (the warning before the refusal): fixed.
  `predict_route_check()` routes `newdata` at the estimates through
  `frm_linpred(allow_new_levels = FALSE)` for each dpar before the
  draw law is read, raises only a `frmtmb_new_levels` refusal, and
  restores the random number stream. Its first build re-raised the
  refusal from inside its own `tryCatch()` handler, where the `error`
  handler of the same call caught it and the refusal still came after
  the message; caught and raised outside, it comes first (seen in a
  probe, then in the test). `test-gr-by.R`'s refusal test now asserts
  no warning (`expect_no_warning()`), and the random-slope test of
  `test-predict-draw-check.R` asserts nothing at all is said first.
- 5464 (k depends on `ndraws`): fixed by the pool on the reweighting
  path: test "the weights' Pareto k is the fit's, whatever ndraws is"
  (10 and 2000 draws give the same k; 0.84.0 said "10 draws are too
  few to judge the weights"). On the random-slope path, where the review
  saw it (4 of 8 at 200 draws, 8 of 8 at 20000), those fits are not
  reweighted since 0.84.0's option (b), and now not warned either.
  slpw:12, the one reweighted, reads k 0.775 from its pool.
- 6494 (k > 0.7 on 40 of 44 reweighted mixtures): not changed.
  predraw2 measured a multivariate t proposal and one adaptation step
  and neither lowered k (`dev/predraw2-prop.R`); nothing in this lane
  changes the proposal. The pool makes the verdict one per fit, and
  section 3c counts it again on the three mixture designs.
- 5437 (a weakness spread over many directions): not changed. The
  item's own measurement is that firing would not have helped: with the
  reweighting forced on, the error against the truth was worse on 2 of
  the 3 silent fits. A subspace reading was not tried; a fix that the
  record shows would not improve the predictions is not sound by the
  brief's rule.
- 5507 (a direction non-finite at 1, 0.75 and 0.5 left unread): not
  changed. Reading a non-finite end within 1 marginal sd as a wall would
  reverse FIX 1 of the drawdir round (an inner solve that fails is no
  evidence of a wall), and no fit in this lane's or the review's corpora
  was found to reach it (slpw:12's direction, the only one recorded
  non-finite, is finite at 0.75). Without a fit where a wall within half
  the distance is missed, a rule cannot be shown to fire correctly or
  shown not to fire on correct fits.

## 5. Tests

`tests/testthat/test-predict-draw-check.R`:

- "the weights' Pareto k is the fit's, whatever ndraws is" replaces "too
  few draws to judge the weights is said" (5464).
- "the reweighting evaluates the objective once per fit" (6486): the
  second call's evaluation count is 0 (counted by wrapping
  `fit$obj$fn`), its draws differ from the first call's, and they still
  sit where the likelihood is (median drop under half the normal law's).
- "a random-slope law's steep side is narrowed along its direction"
  replaces "... warns, not reweights" (5478, 5514): nothing is said
  before the refusal of an unseen level; the message "narrowed on that
  side"; the new level's 98% width under 0.85 of the normal law's and
  its 90% width above 0.9 of it, over 2000 draws.
- "a mixed fire names the direction that makes the draws reweight"
  (5497).
- "reading the directions in blocks changes no value" (5457): blocks
  of one direction against all at once, the same `par` and `n`, `stat`
  within 1e-10 relative. A guard of an identity; on rellib-r23 it can
  only fail in the weak form (no `block` argument).
- "a near-empty component's slope is said to drive the means" and "a
  mixture of two well-identified components is not said to" (6474):
  the warning required on the item's seed-1 fit, none with `robust =
  TRUE` or `summary = FALSE`; none on two-component data.

`tests/testthat/test-gr-by.R` (outside this lane's files; its refusal
test only): `expect_no_warning()` around the refusal, where 0.84.0
allowed the draw-law warning.

Seen to fail on rellib-r23 (`DRAWLAW_BASE=1 dev/drawlaw-run-tests.R`,
logs `dev/drawlaw-out/t-test-predict-draw-check-base.txt`,
`t-test-gr-by-base.txt`):

    RESULT test-predict-draw-check.R pass=73 fail=10 err=1 skip=0 warn=2
    DETAIL FAIL [the weights' Pareto k is the fit's, whatever ndraws is] Expected `any(grepl("too few", said, fixed = TRUE))` to be FALSE.
    DETAIL FAIL [the weights' Pareto k is the fit's, whatever ndraws is] Expected `k2000` to be identical to `k10`.
    DETAIL FAIL [the reweighting evaluates the objective once per fit] Expected `cf$n$k` to be identical to `first`. | `actual`: 634 | `expected`: 333
    DETAIL FAIL [a random-slope law's steep side is narrowed along its direction] Expected `said` to have length 0. | Actual length: 1.
    DETAIL FAIL [a random-slope law's steep side is narrowed along its direction] Expected `any(grepl("narrowed on that side", said, fixed = TRUE))` to be TRUE.
    DETAIL FAIL [a random-slope law's steep side is narrowed along its direction] Expected `w(p1, 0.02)/w(p0, 0.02)` < 0.85. | Actual comparison: 1.00 >= 0.85
    DETAIL FAIL [a mixed fire names the direction that makes the draws reweight] Expected `msg` to match string "`b`".
    DETAIL FAIL [a mixed fire names the direction that makes the draws reweight] Expected `grepl("`a`", msg, fixed = TRUE)` to be FALSE.
    DETAIL FAIL [a mixed fire names the direction that makes the draws reweight] Expected `dv$say_par` to be identical to "a". | `actual` is NULL
    DETAIL ERROR [reading the directions in blocks changes no value] unused argument (block = 2 * length(v0))
    DETAIL FAIL [a near-empty component's slope is said to drive the means] expected a warning containing 'the mean of the draws is driv...
    RESULT test-gr-by.R pass=71 fail=1 err=0 skip=0 warn=0
    DETAIL FAIL [new data that cannot be routed is refused by name] Expected `expect_error(...)` not to throw any warnings. | Actually got a <frmtmb_draw_wide_tail>

(messages cut; the two escaped warnings on the base are the 0.84.0
`frmtmb_draw_wide_tail` warning in the random-slope test.) Every new
test fails behaviorally except the blocks guard.

Roundings (`dev/drawlaw-ulp.R`, reference BLAS, log
`dev/drawlaw-out/ulp-ref.txt`; the data times 1 + 2e-15 k, k = 0 to
20), counted with `sort | uniq -c`:

    21 slope    fire TRUE  warn_only TRUE  dir  46.0769 maps 1 | w98 ratio 0.6499 w90 ratio 0.9379
    21 mixheavy rows 147 of 300, k up to 1.98 | fire FALSE
    21 mixgood  none | fire FALSE

One reading per fit on all 21 roundings, and one logLik to ten
decimals on each. The nearest assertion to its bound is the slope
test's 90% ratio, 0.938 against 0.9.

OpenBLAS with LAPACK, core Haswell, 4 threads (`dev/drawlaw-ob.sh`,
outputs `dev/drawlaw-ob-out/`; 0.3.26: Rblas 74 symbols and Rlapack 616
to OpenBLAS; 0.3.32: 76 and 617), the same rounding script and three
test files on each, counted the same way:

    0.3.26 and 0.3.32 (identical lines):
      21 slope    fire TRUE  warn_only TRUE  dir  46.0769 maps 1 | w98 ratio 0.6499 w90 ratio 0.9379
      21 mixheavy rows 147 of 300, k up to 1.98 | fire FALSE
      21 mixgood  none | fire FALSE
    0.3.26  test-predict-draw-check.R pass=86 fail=0 err=0 skip=0 warn=0
    0.3.26  test-predict-draw-edge.R  pass=45 fail=0 err=0 skip=0 warn=0
    0.3.26  test-gr-by.R              pass=72 fail=0 err=0 skip=0 warn=0
    0.3.32  (the same three RESULT lines)

`dev/ciharden-out/` deleted after.

## 6. Suites

Every suite, one file per process, one process at a time (the other
slot ran the measurements), runner `dev/drawlaw-run-tests.R`, driver
`dev/drawlaw-run-par.sh`, job list `dev/drawlaw-jobs-all.lst`, log
`dev/drawlaw-all.log`: ALL ran 553 of 553, no file without a RESULT
line. Per package, summed from the RESULT lines:

    frmtmb           files 353 pass 26756 fail 2 err 0 skip 243 warn 0
    frmtmb.coupling  files  11 pass   551 fail 0 err 0 skip 5 warn 0
    frmtmb.eam       files  33 pass  1855 fail 0 err 0 skip 5 warn 0
    frmtmb.latent    files  13 pass   700 fail 0 err 0 skip 2 warn 0
    frmtmb.learn     files  16 pass   474 fail 0 err 0 skip 13 warn 0
    frmtmb.ode       files  11 pass   549 fail 0 err 0 skip 1 warn 0
    frmtmb.sample    files  92 pass  4286 fail 0 err 0 skip 18 warn 0
    frmtmb.spatial   files   8 pass   551 fail 0 err 0 skip 6 warn 0
    frmtmb.survival  files  16 pass   575 fail 0 err 0 skip 0 warn 0

Every `lib:` line names core from wt-drawlaw-lib (the extensions from
rellib-r23: none calls a changed function). The two failures:

- `test-curve-gratia.R:64`, the known failure of this machine (gratia
  0.12.1 in the user library), as the environment file says.
- `test-conditions-census.R`: "frmtmb raises no bare stop()": the first
  build of `predict_route_check()` re-raised the refusal with `stop(r)`.
  Fixed to `frm_stop(r)`, which takes a condition object; rerun below.

The draw check fired (FIRE lines) only in this lane's two draw test
files. `test-gr-by.R` no longer fires it: its refusal test is now
refused before the draw law is read.

One session per suite, three ways (`dev/release/run-sessions.sh drawlaw
2`, FRMTMB_RELLIB = the lane library, NOT_CRAN; log
`dev/release/drawlaw.log`): DRAWLAW ran 27 of 27.

    SESSION frmtmb forward files=340/353 pass=26757 fail=1 err=0 skip=243 warn=0
    SESSION frmtmb reverse files=340/353 pass=26925 fail=1 err=0 skip=243 warn=0
    SESSION frmtmb preload files=340/353 pass=27031 fail=1 err=0 skip=245 warn=0
    SESSION frmtmb.coupling forward files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
    SESSION frmtmb.coupling reverse files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
    SESSION frmtmb.coupling preload files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
    SESSION frmtmb.eam forward files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
    SESSION frmtmb.eam reverse files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
    SESSION frmtmb.eam preload files=33/33 pass=1855 fail=0 err=0 skip=5 warn=0
    SESSION frmtmb.latent forward files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
    SESSION frmtmb.latent reverse files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
    SESSION frmtmb.latent preload files=13/13 pass=700 fail=0 err=0 skip=2 warn=0
    SESSION frmtmb.learn forward files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
    SESSION frmtmb.learn reverse files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
    SESSION frmtmb.learn preload files=16/16 pass=474 fail=0 err=0 skip=13 warn=0
    SESSION frmtmb.ode forward files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
    SESSION frmtmb.ode reverse files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
    SESSION frmtmb.ode preload files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
    SESSION frmtmb.sample forward files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
    SESSION frmtmb.sample reverse files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
    SESSION frmtmb.sample preload files=87/92 pass=4286 fail=0 err=0 skip=18 warn=0
    SESSION frmtmb.survival forward files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
    SESSION frmtmb.survival reverse files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
    SESSION frmtmb.survival preload files=16/16 pass=575 fail=0 err=0 skip=0 warn=0
    SESSION frmtmb.spatial forward files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
    SESSION frmtmb.spatial reverse files=8/8 pass=551 fail=0 err=0 skip=6 warn=0
    SESSION frmtmb.spatial preload files=8/8 pass=551 fail=0 err=0 skip=6 warn=0

The one failure in each core session is `test-curve-gratia.R`, the
known one. 70 LEAK lines, every one tagged `[with load of ...]` or
`[extension session state]`; none untagged. The 13 core and 5 sample
files with no result are gated whole.

Gated tier: the 47 files whose plain run skipped on the brms or drmTMB
gate (36 core, 1 eam, 1 learn, 7 sample, 2 spatial;
`dev/drawlaw-jobs-gated.lst`), both gates set, two at a time, final
build, log `dev/drawlaw-gated.log`: GATED ran 47 of 47, files 47 pass
4736 fail 0 err 0 skip 0 warn 0; no FIRE line; every `lib:` line the
lane library.

The rendered Rd (`tools::Rd2txt()` into `dev/drawlaw-out/rd.txt`)
shows the changed paragraphs whole.

`R CMD check --as-cran` of core (`dev/drawlaw-check.sh`, built and
checked in `dev/drawlaw-check/`, then deleted; R_LIBS = the lane
library, rellib-r23, the user library; pandoc and TinyTeX on PATH;
`_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`; key lines in
`dev/drawlaw-out/check-status.txt`): Status: 1 NOTE, the V8
math-rendering NOTE on the HTML manual. Tests inside the check: OK (27
min). No extension changed, so none was checked.

After the suite, two source fixes (`frm_stop(r)`; a comma in the
direction law's message) were installed and the files they reach rerun
(logs `dev/drawlaw-out/t2-*.txt`):

    RESULT test-conditions-census.R pass=11 fail=0 err=0 skip=0 warn=0
    RESULT test-gr-by.R pass=72 fail=0 err=0 skip=0 warn=0
    RESULT test-predict-draw-check.R pass=86 fail=0 err=0 skip=0 warn=0
    RESULT test-predict-draw-edge.R pass=45 fail=0 err=0 skip=0 warn=0

## Not done, and why

- 5437, 5507, 6494: measured or reasoned, not changed (section 4).
- 5457's time: not capped (section 3a); filed LOW with the rest.
- 6679: already once per fit; not changed.
- 6474's law: not changed; no law bounds that slope (section 2b). The
  check says so instead.
- ordrs:9 (the ordinal random-slope fire) was not measured against
  brms: its in-sample comparison is per category.
- prsp:10's in-sample MAE gets 10% worse under the direction law
  (filed LOW).

## Files

- `R/predict-brms.R`:
  - `predict.frmtmb_fit()`: `predict_simulate(mean_check = )`, and its
    roxygen (two paragraphs of "When the normal law does not describe
    the likelihood", one in "predict() and fitted() can disagree on the
    mean").
  - `predict_simulate()`: `es` and the mean check in the replicate
    loop; `predict_route_check()` before the drawer. New
    `predict_route_check()`, `predict_mean_draw()`,
    `predict_report_heavy_mean()`.
  - `draw_edge_apply()` now calls new `draw_edge_mapx()`.
  - `draw_reweight()`: the warn-only branch (direction law) and the
    pool; roxygen. New `draw_pool()`, `draw_weights()`,
    `draw_systematic()`; `draw_resample()` through them (same
    interface and stream use).
  - `draw_check()`: `say_dir`, `say_par`, `ends`.
  - `draw_check_dirs(block = )`: blocks, the product once, no QR;
    `say_*` and `ends`.
  - `draw_check_said_what()`: names `say_par`.
  - New `draw_dir_law()`, `draw_dir_law_build()`, `draw_dir_map()`,
    `draw_dir_points()`, `draw_dir_say()`; `draw_tail_say()`'s roxygen.
  - `draw_check_z(seed = )`; `draw_logratio(X, m, fn)`.
  - New constants `draw_pool_n`, `draw_pool_seed`, `draw_dir_block`,
    `draw_mean_min`.
- `man/predict.frmtmb_fit.Rd` (roxygenised).
- `NEWS.md`: a new top section `# frmtmb (development version)`,
  "## Predictions", two BREAKING bullets and four others.
- `tests/testthat/test-predict-draw-check.R`: section 5.
- `tests/testthat/test-gr-by.R` (outside this lane's files): the
  refusal test only.
- `dev/test-backlog.md`: CLOSED lines under 5464, 5471, 5478, 5497,
  5514, 6474, 6486; section "Filed in the round of 2026-11-30", "### From
  lane drawlaw", four LOW items.
- Lane scripts `dev/drawlaw-*.R`, `dev/drawlaw-*.sh`, job lists
  `dev/drawlaw-jobs-*.lst`, and this record.

No extension changed. No file of the previous round's list was touched
(`R/predict.R` was read only). Bump: minor (BREAKING changes to
predict()'s draws on fired fits). Floor: none new; loo stays in
Suggests.

No user decision is needed: option (c) held up (section 1c).

## 7. Fix round 1 (review `dev/reviews/2026-11-30-drawlaw.md`, FIX)

Installed into `C:/Users/adf44/source/r/wt-drawlaw-lib-fr1` (the
reviewer's runs were reading the lane library); measured there.

### 7a. Review 1 (HIGH): the heavy-mean warning fired on correct fits

The review simulated data from fitted models and found the warning on
20 of 20 poisson GLMMs with a group sd of 2 predicting a new level
(k 0.755 to 1.67) and 17 of 20 lognormal fits with n 15 and sigma 2.5,
all converged, no draw check fired. There the tail of the expected
response is the model's own (a lognormal of the new level's effect;
`exp(mu + sigma^2 / 2)` over a well-bounded log sigma), and the warning's
cause ("vcov() reaches parameter values that the data do not bound")
was false.

A rule that fires only where the heavy mean comes from parameter
values the data do not bound was not found:

- Holding the new level's effect out of the expected response (the
  review's suggestion) removes the GLMM case but not the lognormal
  one, whose heavy tail is the parameter draws' own: its expected
  response has no new-level part to hold out.
- The likelihood does not separate them either. 6474's slope draws
  are ones the likelihood allows (their excess at the five largest
  replicates is -3.3 to 16, predraw2), the draw check and the
  per-direction reading do not fire on seeds 1 and 28 (excess 0.04 and
  -0.04, direction 2.70 and 3.32), and brms 2.23.0's posterior is wider
  still (section 2b). What differs from the lognormal case is a matter
  of degree (6474's spread of the log expected response at the largest
  x is several units, the lognormal's about one), and a threshold on
  that degree would be a heuristic set on these few fits, which the
  review's corpus showed is how the first rule went wrong.

So the warning is dropped, as the coordinator's brief allows, and
backlog 6474 stays open (its CLOSED line removed). Removed:
`predict_simulate(mean_check = )`, `predict_mean_draw()`,
`predict_report_heavy_mean()`, `draw_mean_min`, the two tests, the NEWS
bullet. `?predict.frmtmb_fit` keeps a paragraph that says a few draws
can decide the mean, why nothing warns of it, and that `robust = TRUE`
gives the median. Sections 2c to 2e stay as the measurements of the
rejected rules.

The review's cases on the fr1 library (`dev/reviews/drawlaw-rv-heavy.R`,
logs `dev/drawlaw-out/fr1-heavy-*.txt`):
no `frmtmb_draw_heavy_mean` (it no longer exists) on any of the 180
fits (pglmm, lognormal2, lognormal, gamma, negbin, poisx, weibull,
zinb, zip, 20 each). What is said, counted with `sort | uniq -c`:

    131 fire FALSE | in-sample none | newdata -
     40 fire FALSE | in-sample none | newdata none
      8 fire TRUE | in-sample frmtmb_draw_pareto | newdata -
      1 fire FALSE | in-sample frmtmb_draw_held | newdata -

(the 8 are the zinb fits the review's first run also saw fire, now
warned from the pool; the one side-law message is the side law's own.)
On the first build pglmm and lognormal2 warned on 20 and 17 of 20.

### 7b. Review 2 (HIGH): the copy of the draws matrix per replicate

Gone with the check (the matrix and its assignment were the check's).
An unfired fit costs what the base costs (`dev/drawlaw-big.R`, driver
`dev/drawlaw-big.sh`, logs `dev/drawlaw-out/big-*.txt`; poisson GLM,
`predict(ndraws = 1000)` with its summary, two calls per process, a
fresh process per arm and n; spaces condensed):

    base n 5000 call 1 summary predict 2.43 s | gc max used 369 MB | peak working set 481 MB (before 294) | est sum 14230.524000
    base n 5000 call 2 summary predict 2.16 s | gc max used 357 MB | peak working set 481 MB (before 481)
    fr1 n 5000 call 1 summary predict 2.44 s | gc max used 369 MB | peak working set 471 MB (before 294) | est sum 14230.524000
    fr1 n 5000 call 2 summary predict 2.20 s | gc max used 358 MB | peak working set 471 MB (before 471)
    base n 20000 call 1 summary predict 7.86 s | gc max used 744 MB | peak working set 953 MB (before 376) | est sum 56717.834000
    base n 20000 call 2 summary predict 8.53 s | gc max used 745 MB | peak working set 954 MB (before 953)
    fr1 n 20000 call 1 summary predict 7.78 s | gc max used 744 MB | peak working set 952 MB (before 376) | est sum 56717.834000
    fr1 n 20000 call 2 summary predict 8.78 s | gc max used 745 MB | peak working set 975 MB (before 952)
    base n 50000 call 1 summary predict 18.83 s | gc max used 1405 MB | peak working set 1480 MB (before 426) | est sum 142254.648000
    base n 50000 call 2 summary predict 19.87 s | gc max used 1407 MB | peak working set 1488 MB (before 1480)
    fr1 n 50000 call 1 summary predict 19.87 s | gc max used 1405 MB | peak working set 1521 MB (before 426) | est sum 142254.648000
    fr1 n 50000 call 2 summary predict 19.64 s | gc max used 1407 MB | peak working set 1562 MB (before 1521)

`gc()`'s "max used" is the same to the megabyte at every n, the times
within the machine's noise of each other, and the estimates' sums equal
(no fire on any). The review's 20000-row case on the first build was
57.4 and 59.0 s at 1975 MB.

### 7c. Reviews 3 and 4 (MEDIUM): the pool's k and its size

`dev/drawlaw-poolk.R` (log `dev/drawlaw-out/poolk.txt`, the first lane
library, whose pool functions are unchanged): per fit, 8 pool seeds
(20261130 + 0 to 7), 4000 proposals each, read on their first 1000,
2000 and 4000:

    slpw:12                        n 1000 k mean 0.838 sd 0.163, > 0.7 on 6 of 8 | n 4000 mean 0.864 sd 0.111, > 0.7 on 8 of 8 (min 0.738)
    mix101 (pdc_mix_fit)           n 1000 k mean 0.999 sd 0.166, 8 of 8        | n 4000 mean 1.029 sd 0.100, 8 of 8 (min 0.807)
    mix40 poisson boundary 5       n 1000 k mean 1.025 sd 0.221, 8 of 8        | n 4000 mean 1.047 sd 0.137, 8 of 8 (min 0.880)
    mix40 gaussian boundary 20     n 1000 k mean 1.054 sd 0.191, 8 of 8        | n 4000 mean 0.992 sd 0.081, 8 of 8 (min 0.898)
    mix40 cumulative interior 12   n 1000 k mean 0.777 sd 0.150, 5 of 8        | n 4000 mean 0.775 sd 0.118, 5 of 8 (min 0.591)

(condensed from the printed lines, which also give every seed's k and
effective sample size.) A pool of 4000 lowers the spread by about a
third but does not settle a fit whose k sits near 0.7 (cumulative 12:
5 of 8 at both sizes). So two changes:

- `draw_pool_n` = 4000 (also brms's default number of draws), and k is
  read once, on the pool's first 4000 proposals.
- `draw_pool_k_margin` = 0.2: from the pool, the message needs k at most
  0.5, about two of those deviations below 0.7. Every seed of every
  one of the five fits is above 0.5 at 4000 (the smallest 0.591), so
  each gets the warning on every seed.

Review 4: the pool now grows with the call. A call for more draws than
the pool holds adds that many proposals from the same private stream
(its first columns are the pool's own), each evaluated once, the
weights recomputed over all of them; k is not recomputed. So a call
draws from as many proposals as 0.84.0 drew for it. The message
and the warning give the effective sample size, which sets the scale of
the Monte Carlo error of every interval of the draws.

On the fr1 library, the review's pool probe (`dev/reviews/drawlaw-rv-pool.R`,
log `dev/drawlaw-out/fr1-pool.txt`, first build's values from the
review in parentheses):

    slpw12 pool p 6 n 4000 strata 1 ess 132.1 k 0.752     (n 1000, ess 51.7, k 0.775)
    slpw12 ndraws 20000: distinct parameter draws 7020    (576)
    slpw12 param draws seeds 5 vs 6: distinct in 5 305 of 400, in 6 305, columns shared 82
    mix pool p 5 n 4000 strata 1 ess 26.3 k 0.972         (n 1000, ess 14.8, k 1.001)
    mix ndraws 20000: distinct parameter draws 3441       (393)
    mix param draws seeds 5 vs 6: distinct in 5 181 of 400, in 6 181, columns shared 139   (147, 146, 131)
    slpw12 rep 1 to 8 (pool seeds): k 0.752 0.883 0.998 0.961 0.987 0.854 0.742 0.738 | w98 157.4 to 165.4 before, 159.1 to 163.4 now

The same seed twice is identical, the stream after a call is the
review's (sums 29538316883 and -56365636695), a saved fit keeps its
pool (0.59 and 0.58 MB), `update()` starts without one. Every pool seed
gives slpw:12 the warning (k at least 0.738, above 0.5). Two calls of
400 draws still share draws: they resample one pool, as brms's calls
read one set of posterior draws; the effective sample size in the
message says how many distinct draws the intervals rest on. slpw:12's
new level at 20000 draws (`dev/drawlaw-fires.R`, log `fr1-fires.txt`):
w90 113.5 and w98 163.4, 0.952 and 0.967 of brms's (first build 0.937
and 0.954), k 0.752, the warning.

Cost of the first reweighted call (`dev/drawlaw-cost.R` R1 and R2 on
fr1, log `dev/drawlaw-out/fr1-cost.txt`):

    R1 slpw:12 (fires, reweighted)  first predict   1.45 s (4091 evals) second 0.28 s (0 evals)
    R2 poisson GLMM, 2000 levels    first predict 115.98 s (4001 evals) second 9.00 s (0 evals)

(base: 0.70 and 0.43 s at 1091 and 1001 evaluations; 33.0 and 33.7 s at
1001 each.) On the 2000-level GLMM the first reweighted call costs 3.5
times 0.84.0's default call, once per fit; filed LOW. Reweighting fired
on no GLMM with many levels in any corpus of this round or the last.

### 7d. Review 7 and 8 (LOW)

- The direction law's message has its own class,
  `frmtmb_draw_narrowed`; the random-slope test reads that class.
- The k test reads `fit$cache[["draw_pool"]]$k` after each call, so its
  comparison is unconditional, and also asserts that a call for more
  draws than the pool holds grows it and leaves k as it was.
- The evaluation test compares parameter draws: a second call's draws
  are columns of the pool, and a call past the pool adds exactly as
  many evaluations as proposals (plus the one at the estimate) and
  draws from the new ones.
- The NEWS bullet with "455 fits" is gone with the check.

### 7e. Tests on the fr1 library

Logs `dev/drawlaw-out/fr1-t-*.txt`:

    RESULT test-predict-draw-check.R pass=85 fail=0 err=0 skip=0 warn=0
    RESULT test-predict-draw-edge.R pass=45 fail=0 err=0 skip=0 warn=0
    RESULT test-gr-by.R pass=72 fail=0 err=0 skip=0 warn=0
    RESULT test-conditions-census.R pass=11 fail=0 err=0 skip=0 warn=0

On rellib-r23 (`fr1-t-draw-check-base.txt`): pass=65 fail=9 err=3
warn=2. The reworked tests fail there behaviorally: "too few to judge
the weights" is said at 10 draws, and a second call evaluates the
objective again (634 against 333); their other errors are the weak form
(`draw_pool_n` absent; no pool to compare columns with).

Still to run, once the coordinator frees the lane library: the install
there, the touched tests, every suite one file per process, the
sessions, the gated tier and R CMD check, in one detached driver.

## 8. Fix round 2 (short review `dev/reviews/2026-11-30-drawlaw-short.md`, FIX)

The final driver of fix round 1 was stopped (this lane's processes
only, matched on the worktree path and on `drawlaw-run-par`) before the
build changed. From here on the lane library is installed directly.

- MEDIUM, a call's draws depended on the fit's call history (a 400-draw
  call's draws up to 25.4 apart, Estimates 7.7%, after a 6000-draw call;
  `dev/reviews/drawlaw-rv-hist-*`). Fixed as the review proposed: a
  call of n draws resamples from the pool's first max(4000, n)
  proposals, with weights over that prefix (`draw_reweight()`; the pool
  keeps `lw` for every proposal and no longer stores weights); k is
  still read once on the first 4000. Test "a call's draws do not depend
  on the calls before it": the same seed and ndraws give identical
  parameter draws before and after a call that grows the pool, on a
  fresh fit, and after `saveRDS()` and `readRDS()` of the grown fit. Seen
  failing on the fr1 library (`dev/drawlaw-out/fr2-t-draw-check-on-fr1.txt`):

      DETAIL FAIL [a call's draws do not depend on the calls before it] Expected `par_draws(a, 400L, 5)` to be identical to `first`.
      DETAIL FAIL [a call's draws do not depend on the calls before it] Expected `par_draws(b, 400L, 5)` to be identical to `first`.
      RESULT test-predict-draw-check.R pass=88 fail=2 err=0 skip=0 warn=0

  On the lane library: pass=90 fail=0 err=0 skip=0 warn=0
  (`fr2-t-draw-check.txt`). (Its first spelling passed the fresh fit as
  a lazy argument after `set.seed()`; `pdc_mix_fit()` sets its own seed,
  so the fresh fit is now built first.)
- LOW, recorded: the k <= 0.5 margin is a heuristic, not a proof (the
  4000-proposal k differed from a 16000-proposal reference by more than
  0.2 on 17 of 56 fits; mixture_poisson:boundary:20 read 0.467 against
  0.887 and gets the message). `?predict.frmtmb_fit`, the roxygen of
  `draw_pool_k_margin` and NEWS now say so, and NEWS states the first
  call's cost (116 s on the 2000-level GLMM). Filed LOW, with the
  direction law's order dependence (reversing the ends moves the 98%
  width by -12% on S0.1:16), the slpw fires' coverage (0.871 and 0.974
  against the normal law's 0.904 and 0.985), and the GLMM fires' 90%
  width at 0.83 to 0.86 of brms's.

The final driver (`dev/drawlaw-final.sh`) was restarted on this build;
its log is `dev/drawlaw-out/final-driver.txt`.

## 9. On frmtmb 0.85.0 (the move to cdef52b7)

Main fast-forwarded the branch to cdef52b7 and merged this lane's
edits; `R/predict-brms.R` was not touched by 0.85.0.

- `tests/testthat/test-gr-by.R`: 0.85.0 changed its `ranef()` and
  `coef()` shape assertions (lines 160 to 231, parity3's brms shape);
  this lane changed only the refusal test (lines 269 to 275). The two
  sets of hunks are apart, and the merged file holds both (compared with
  `git show cdef52b7:tests/testthat/test-gr-by.R` and its parent, no
  `git diff`).
- Semantic reach: the draw law reads `fit_draw_space()`, `vcov(full =
  TRUE)` and `fit$obj$fn`, the same as the 0.84.0 checks; nothing of it
  reads `ranef()` or `coef()`. slopecenter's centered random slope
  (autoscale) keeps its centered tape for its own readers
  (`centered_tape` in the cache) and leaves `fit$obj` on the user's
  coordinates. Probe `dev/drawlaw-center.R` (log
  `dev/drawlaw-out/center.txt`, lane library on 0.85.0): the 5644 fit
  as it is and with x shifted by 5, so that the slope is centered:

      shift 0 | fire TRUE warn_only TRUE dir 46.08 (theta_3) maps 1
        near the estimate, excess on the full scale: max |.| 3.3316 over 12 ends
        new level: law w90 5.047 w98 7.875 | normal w90 5.238 w98 10.724 | finite TRUE
      shift 5 | cache: centered_tape | fire TRUE warn_only FALSE dir NA (NA) maps -
        near the estimate, excess on the full scale: max |.| 6.8831 over 12 ends
        new level: law w90 4.988 w98 7.147 | normal w90 8.176 w98 29.943 | finite TRUE

  (condensed). Read at 0.05 of its distance, every direction's excess
  is a few hundredths of a log unit (3.3 and 6.9 after the 400-fold
  rescale to the full distance), so the law and the objective are in
  the same coordinates on the centered fit too; a mismatch would show
  the gradient's linear term there. On the shifted fit the summed check
  fires (the parameterization moves the correlation), so the draws are
  reweighted from the pool. No change was needed.
- Wording, as main asked: NEWS and the help say the log-likelihood is
  evaluated once per fit and each call weights the proposals it reads;
  "as many proposals as 0.84.0 drew"; weights above the margin are
  "treated as not reliable"; the effective sample size "sets the scale
  of" the Monte Carlo error; calls with different seeds resample the
  same proposals. Backlog: binomial(10), and 0.15 to 0.22 at 1000.
- Core and all 8 extensions reinstalled from this tree into the lane
  library (frmtmb 0.85.0; `dev/drawlaw-out/install-085.txt`, 9 DONE).
- Final driver `dev/drawlaw-final085.sh` (job list
  `dev/drawlaw-jobs-085.lst`, 558 files), log
  `dev/drawlaw-out/final085-driver.txt`: done (9a).

### 9a. The final pass on 0.85.0 (`dev/drawlaw-final085.sh`)

Log `dev/drawlaw-out/final085-driver.txt`, ended `10:18:14 FINAL DONE`;
lane library with core 0.85.0 and the 8 extensions from this tree.

Every suite, one file per process (`dev/drawlaw-jobs-085.lst`, 558
files; all 358 core test files of the tree), log `dev/drawlaw-all.log`:
ALL ran 558 of 558, no file without a RESULT line.

    frmtmb           files 358 pass 28025 fail 0 err 0 skip 243 warn 0
    frmtmb.coupling  files  11 pass   551 fail 0 err 0 skip 5 warn 0
    frmtmb.eam       files  33 pass  1855 fail 0 err 0 skip 5 warn 0
    frmtmb.latent    files  13 pass   700 fail 0 err 0 skip 2 warn 0
    frmtmb.learn     files  16 pass   474 fail 0 err 0 skip 13 warn 0
    frmtmb.ode       files  11 pass   549 fail 0 err 0 skip 1 warn 0
    frmtmb.sample    files  92 pass  4286 fail 0 err 0 skip 18 warn 0
    frmtmb.spatial   files   8 pass   551 fail 0 err 0 skip 6 warn 0
    frmtmb.survival  files  16 pass   575 fail 0 err 0 skip 0 warn 0

No failure: `test-curve-gratia.R` passes on 0.85.0. Gated tier (the 47
files whose plain run skipped on the brms or drmTMB gate), log
`dev/drawlaw-gated.log`: GATED ran 47 of 47, pass 4737 fail 0 err 0
skip 0 warn 0. Every `lib:` line of both runs (605) names core from the
lane library.

Sessions three ways, log `dev/release/drawlaw.log`: DRAWLAW ran 27 of
27, fail 0, err 0, warn 0 in every session:

    SESSION frmtmb forward files=345/358 pass=28025 skip=243
    SESSION frmtmb reverse files=345/358 pass=28193 skip=243
    SESSION frmtmb preload files=345/358 pass=28299 skip=245
    SESSION frmtmb.coupling (3 ways) files=11/11 pass=551 skip=5
    SESSION frmtmb.eam      (3 ways) files=33/33 pass=1855 skip=5
    SESSION frmtmb.latent   (3 ways) files=13/13 pass=700 skip=2
    SESSION frmtmb.learn    (3 ways) files=16/16 pass=474 skip=13
    SESSION frmtmb.ode      (3 ways) files=11/11 pass=549 skip=1
    SESSION frmtmb.sample   (3 ways) files=87/92 pass=4286 skip=18
    SESSION frmtmb.survival (3 ways) files=16/16 pass=575 skip=0
    SESSION frmtmb.spatial  (3 ways) files=8/8 pass=551 skip=6

(the extension rows condense three identical printed lines each). 70
LEAK lines, every one tagged; none untagged. The 13 core and 5 sample
files with no result are gated whole.

`R CMD check --as-cran` of core (full log kept in
`dev/drawlaw-out/final085-check-full.txt`, the check tree deleted):
Status: 1 NOTE, "checking HTML version of manual ... NOTE / Skipping
checking math rendering: package 'V8' unavailable". Tests inside the
check: OK (18 min).

STATUS of the lane: done on 0.85.0; idle until the rel086
consolidation.
