# Lane gpdraw: gp() field draws in predict() (round of 2026-12-05)

Base 259949fc (frmtmb 0.87.1), brms 2.24.0. Before arm: rellib-r27.
After arm: `C:/Users/adf44/source/r/wt-gpdraw-lib` (core only; the
extensions load from rellib-r27). Every log is under `dev/gpdraw-out/`
(gitignored); the lines below are pasted from them with `grep`. Each log
starts with a `lib:` line naming the library and `packageVersion()` of
frmtmb (0.87.1) and brms (2.24.0).

Status: READY.

- The second fix round (two-stage draw) is accepted.
- The allocation change (the kernel taken once per draw) is measured.
- The sections before "## Fix round" are the first round's record.
  Where a fix round changed a number, the fix-round sections, NEWS and
  the commit message hold the current one.

- Item 5478 is fixed.
- Item 5490 is misdiagnosed: there is no defect.
- Every suite is green, except test-codemeta.R, which also fails in the
  base. Details are in "## Final runs" below.
- R CMD check: Status: 1 NOTE (V8, expected).
- Nothing is committed.

Bump: minor (a BREAKING change to predict()'s draws). No new dependency
or version floor.

## Item 5478 (MEDIUM): REML / profile keep the first-order field draw
## beside another random effect

Verdict: FIXED. The same change fixes a smaller defect of the same kind
on every route (the field's deviation law), measured below.

### Why the second-order draw was not used

gp_field_newton_plan() returned `NULL` unless the exact gp() block was
the model's ONLY random-effect block (`length(bks) != 1L`). Under REML or
profile the plan then fell to `NULL`, and predict_b_drawer() kept the
first-order draw of z, `z_hat + x - Q_rr^-1 Q_rd delta`, linear in the
drawn parameters, where the field's mode in z is not linear (z is the
field over `sd L(theta)`). The restriction had one reason: the Newton
steps read the predictor without the field from
`eval_dpars(fs, b = NULL)`, which drops EVERY random effect, so it was
the right predictor only when the field was the only one.

### The change (R/predict-brms.R, functions this lane owns)

- gp_field_newton_plan(): one exact gp() block among any others (`k` is
  its index); the other conditions are unchanged (one response, no
  autocor, no me(), no mi(), a linear predictor that is no nonlinear
  body's, each row reading at most one position).
- gp_field_newton(fs, nt, bc, draw): the predictor without the field is
  `eval_dpars()` at the replicate's own group effects `bc` with the
  field's z set to 0. The replicate's kernel factor is computed first and
  put on the block, so the zero field reads it and costs no second
  factor. With `draw = TRUE` the field is a draw from its law at the
  mode with the replicate's own kernel and curvature,
  `(C^-1 + W)^-1`, by Matheron's rule
  `f + f0 - C (C + W^-1)^-1 (f0 + e)`, `f0 ~ N(0, C)`,
  `e ~ N(0, W^-1)`, from the Cholesky factor of `C + W^-1` the last
  Newton step already took.
- gp_field_draw(): on every route where the Newton plan applies, the
  field is that draw. The old ML Newton route added the joint deviation
  `xn` drawn once from the joint precision at the estimates; the old
  REML/profile route drew it from the field's rows of that precision.
  Both read a deviation in z at the estimates through the replicate's
  own `sd L(theta)`. Where Newton does not apply or fails, ML keeps the
  tape's inner solve plus `xn` and REML/profile keep the first-order
  draw, as before.
- predict_b_drawer(): passes `bc`, the replicate's draw of every
  group-level block (re_governed_b() and gp blocks), also the ones
  `re_formula` drops, so that dropping a term from the prediction does
  not drop its share of the field's uncertainty.
- gp_field_draw_plan_inner() is gone: the joint precision is no longer
  read for the field.
- predict()'s help (`@section` on re_formula / gp()): the cost sentence
  now says which models take the tape and that REML/profile there keep
  the first-order draw; the timing re-measured (below).

### The reference

`dev/gpdraw-probe.R <arm> <design> <ndraws>`. The parameters are drawn
from predict()'s own law (predict_par_drawer(), set.seed(2)). For each
draw, b given the parameters is EXACT: the fixtures are gaussian with the
identity link, so the joint log density is quadratic in b; the tape's b
rows of `spHess()` are the conditional precision and one Newton step from
any b is the conditional mean. Each reference replicate draws b from that
law, reads mu at the rows and adds N(0, sigma) noise. That is the law
predict() approximates (parameters from their asymptotic law, then the
group effects from their conditional law given them), with no
approximation in the second step. Checked at the estimates, where the
conditional mean must be the fit's b and the precision the joint
precision's b rows (REFCHK lines, every design and route): max |m - b|
4.4e-16 to 3.8e-14, max |P - Q_bb| / max |Q_bb| 5.5e-17 to 2.0e-16.

predict(): newdata = the fit's own rows (their x and g) and x = 60,
ndraws 4000, set.seed(1). `ratio` = predict() sd / reference sd at the
rows; `cov` = the share of the reference's draws inside predict()'s
central 95 percent interval (the interval's coverage of the reference
law); `far` = predict() sd at x = 60.

Designs (all gaussian):

- d0: `y ~ gp(x)`, the 6403 data (set.seed(9200), 30 rows), rows 5, 15.
- d1: `y ~ gp(x) + (1 | g)`, the item's fixture (d0 plus 5 levels with
  effects N(0, 0.5)), rows 5, 15.
- d2: `y ~ gp(x) + (1 | g)`, set.seed(5478), 60 rows, 10 levels with
  effects N(0, 0.7), `1.5 cos(x) + N(0, 0.3)`, rows 5, 30.
- d3: `y ~ z + gp(x) + (1 + z | g)`, set.seed(5479), 60 rows, 6 levels,
  intercepts N(0, 0.6), slopes N(0, 0.4), noise 0.25, rows 5, 30.

Before (rellib-r27, `probe-base-<d>-4000.txt`; d1's REML and profile
sds are the backlog item's 1.636 1.619 and 1.285 1.310 to the digit):

    DRAW base d0 ml | sd 0.263 0.242 far 3.894 | ref 0.235 0.227 | ratio 1.121 1.068 | cov 0.975 0.964 | mean 1.721 -1.945 ref 1.723 -1.939 | 8.1s w []
    DRAW base d0 reml | sd 0.258 0.240 far 5.078 | ref 0.232 0.224 | ratio 1.112 1.069 | cov 0.971 0.964 | mean 1.728 -1.934 ref 1.728 -1.931 | 8.3s w []
    DRAW base d0 profile | sd 0.269 0.242 far 3.894 | ref 0.235 0.227 | ratio 1.146 1.065 | cov 0.974 0.964 | mean 1.723 -1.941 ref 1.723 -1.939 | 7.8s w []
    DRAW base d1 ml | sd 0.309 0.277 far 3.787 | ref 0.254 0.256 | ratio 1.216 1.083 | cov 0.983 0.968 | mean 1.242 -2.411 ref 1.239 -2.418 | 11.9s w []
    DRAW base d1 reml | sd 1.636 1.619 far 4.986 | ref 0.252 0.253 | ratio 6.495 6.409 | cov 1.000 1.000 | mean 1.406 -1.925 ref 1.247 -2.407 | 7.4s w []
    DRAW base d1 profile | sd 1.285 1.310 far 3.787 | ref 0.254 0.256 | ratio 5.066 5.126 | cov 1.000 1.000 | mean 1.399 -1.946 ref 1.239 -2.418 | 6.9s w []
    DRAW base d2 ml | sd 0.440 0.385 far 2.167 | ref 0.333 0.335 | ratio 1.322 1.149 | cov 0.987 0.979 | mean 1.580 -0.097 ref 1.557 -0.116 | 24.2s w []
    DRAW base d2 reml | sd 2.836 2.485 far 4.791 | ref 0.336 0.333 | ratio 8.438 7.455 | cov 1.000 1.000 | mean 1.929 0.388 ref 1.530 -0.118 | 11.0s w []
    DRAW base d2 profile | sd 0.818 0.683 far 2.167 | ref 0.333 0.335 | ratio 2.457 2.037 | cov 1.000 1.000 | mean 1.637 -0.062 ref 1.557 -0.116 | 11.1s w []
    DRAW base d3 ml | sd 0.280 0.277 far 2.426 | ref 0.252 0.250 | ratio 1.113 1.108 | cov 0.967 0.970 | mean 0.675 -0.852 ref 0.669 -0.851 | 18.3s w []
    DRAW base d3 reml | sd 2.960 2.946 far 4.153 | ref 0.252 0.251 | ratio 11.733 11.753 | cov 1.000 1.000 | mean 1.204 -0.170 ref 0.663 -0.849 | 9.7s w []
    DRAW base d3 profile | sd 0.831 0.809 far 2.426 | ref 0.252 0.250 | ratio 3.305 3.231 | cov 1.000 0.999 | mean 0.740 -0.699 ref 0.669 -0.851 | 10.1s w []

After (lane, `probe-lane-<d>-4000.txt`):

    DRAW lane d0 ml | sd 0.236 0.231 far 3.894 | ref 0.235 0.227 | ratio 1.008 1.020 | cov 0.960 0.954 | mean 1.723 -1.940 ref 1.723 -1.939 | 8.4s w []
    DRAW lane d0 reml | sd 0.235 0.228 far 5.078 | ref 0.232 0.224 | ratio 1.011 1.020 | cov 0.957 0.954 | mean 1.728 -1.933 ref 1.728 -1.931 | 9.1s w []
    DRAW lane d0 profile | sd 0.236 0.231 far 3.894 | ref 0.235 0.227 | ratio 1.008 1.020 | cov 0.960 0.954 | mean 1.723 -1.940 ref 1.723 -1.939 | 9.0s w []
    DRAW lane d1 ml | sd 0.254 0.245 far 3.787 | ref 0.254 0.256 | ratio 1.000 0.959 | cov 0.947 0.947 | mean 1.237 -2.415 ref 1.239 -2.418 | 9.5s w []
    DRAW lane d1 reml | sd 0.252 0.242 far 4.986 | ref 0.252 0.253 | ratio 1.002 0.956 | cov 0.947 0.948 | mean 1.245 -2.404 ref 1.247 -2.407 | 10.1s w []
    DRAW lane d1 profile | sd 0.254 0.245 far 3.787 | ref 0.254 0.256 | ratio 1.000 0.959 | cov 0.947 0.947 | mean 1.237 -2.415 ref 1.239 -2.418 | 10.2s w []
    DRAW lane d2 ml | sd 0.342 0.328 far 2.167 | ref 0.333 0.335 | ratio 1.028 0.978 | cov 0.953 0.944 | mean 1.561 -0.115 ref 1.557 -0.116 | 12.6s w []
    DRAW lane d2 reml | sd 0.344 0.328 far 4.791 | ref 0.336 0.333 | ratio 1.023 0.983 | cov 0.951 0.950 | mean 1.543 -0.121 ref 1.530 -0.118 | 12.7s w []
    DRAW lane d2 profile | sd 0.342 0.328 far 2.167 | ref 0.333 0.335 | ratio 1.028 0.978 | cov 0.953 0.944 | mean 1.561 -0.115 ref 1.557 -0.116 | 13.0s w []
    DRAW lane d3 ml | sd 0.250 0.248 far 2.426 | ref 0.252 0.250 | ratio 0.995 0.992 | cov 0.944 0.947 | mean 0.669 -0.850 ref 0.669 -0.851 | 11.6s w []
    DRAW lane d3 reml | sd 0.251 0.249 far 4.153 | ref 0.252 0.251 | ratio 0.994 0.993 | cov 0.946 0.950 | mean 0.666 -0.847 ref 0.663 -0.849 | 12.7s w []
    DRAW lane d3 profile | sd 0.250 0.248 far 2.426 | ref 0.252 0.250 | ratio 0.995 0.992 | cov 0.944 0.947 | mean 0.669 -0.850 ref 0.669 -0.851 | 13.1s w []

In words: under REML and profile beside a group term the ratio was 2.04
to 11.75 with the interval covering 99.9 to 100 percent of the exact law;
it is 0.956 to 1.028 with 94.4 to 95.3 percent. The first-order draw also
moved the mean (d3 REML 1.204 against 0.663). On the ML route and on d0
the ratio was 1.065 to 1.322 (coverage 96.4 to 98.7 percent), and is now
0.956 to 1.028. The far point (x = 60, kriged past the data) reads the
same on both arms on the ML route and is unchanged.

d1 row 15 read 0.956 to 0.959 at 4000 draws. At 16000 draws
(`probe-lane-d1-16000.txt`, same seeds) it is Monte Carlo:

    DRAW lane d1 ml | sd 0.256 0.249 far 3.816 | ref 0.253 0.249 | ratio 1.012 1.002 | cov 0.950 0.951 | mean 1.230 -2.425 ref 1.240 -2.412 | 41.6s w []
    DRAW lane d1 reml | sd 0.255 0.246 far 5.039 | ref 0.251 0.246 | ratio 1.013 1.002 | cov 0.950 0.951 | mean 1.238 -2.414 ref 1.248 -2.401 | 42.3s w []
    DRAW lane d1 profile | sd 0.256 0.249 far 3.816 | ref 0.253 0.249 | ratio 1.012 1.002 | cov 0.950 0.951 | mean 1.230 -2.425 ref 1.240 -2.412 | 38.8s w []

### A poisson field, where the Newton steps iterate

`dev/gpdraw-pois.R <arm> <m> [ndraws]`: set.seed(5480), m distinct x,
10 groups with effects N(0, 0.4), `y ~ Poisson(exp(1 + sin(x) + u))`,
`y ~ gp(x) + (1 | g)`, rows 10 and m / 2, set.seed(1). The law of b
given the parameters is not normal, so the reference is importance
weighted (`dev/gpdraw-isref.R`): per parameter draw (set.seed(2)), Newton
steps on the tape's joint density in b alone to b's mode, the Laplace
proposal, K = 20 proposals, one b resampled by weight. ESS of the 20
weights: mean 15.4 (m 60) and 17.7 (m 200).

A response draw carries the poisson noise, which hides the field at 1000
draws, so the clean comparison is `predict(output = "probability")`,
P(Y <= q | the replicate's mu) at q = 17, 1 (m 60) and 2, 1 (m 200),
whose spread is mu's spread alone (`dev/gpdraw-pois2.R <arm> <m> 4000`,
set.seed(1); reference ISREFP lines of `dev/gpdraw-isref.R lane 60 4000
20` and `lane 200 2000 20`, set.seed(2)):

    ISREFP 60 ml | P(Y <= 17,1) sd 0.2572 0.1421 mean 0.5425 0.5981
    ISREFP 60 reml | P(Y <= 17,1) sd 0.2589 0.1415 mean 0.5318 0.6066
    ISREFP 60 profile | P(Y <= 17,1) sd 0.2584 0.1427 mean 0.5428 0.5965
    POISP base 60 ml | P(Y <= 17,1) sd 0.3134 0.1662 mean 0.4893 0.5623
    POISP base 60 reml | P(Y <= 17,1) sd 0.3544 0.1979 mean 0.5748 0.5502
    POISP base 60 profile | P(Y <= 17,1) sd 0.3433 0.1823 mean 0.5585 0.5470
    POISP lane 60 ml | P(Y <= 17,1) sd 0.2581 0.1460 mean 0.5091 0.5795
    POISP lane 60 reml | P(Y <= 17,1) sd 0.2581 0.1454 mean 0.5048 0.5852
    POISP lane 60 profile | P(Y <= 17,1) sd 0.2581 0.1461 mean 0.5089 0.5787
    ISREFP 200 ml | P(Y <= 2,1) sd 0.1006 0.0928 mean 0.6318 0.6072
    ISREFP 200 reml | P(Y <= 2,1) sd 0.1022 0.0919 mean 0.6288 0.6158
    ISREFP 200 profile | P(Y <= 2,1) sd 0.1005 0.0929 mean 0.6316 0.6071
    POISP lane 200 ml | P(Y <= 2,1) sd 0.1020 0.0967 mean 0.6312 0.6026
    POISP lane 200 reml | P(Y <= 2,1) sd 0.1021 0.0961 mean 0.6308 0.6100
    POISP lane 200 profile | P(Y <= 2,1) sd 0.1020 0.0967 mean 0.6309 0.6024
    POISP base 200 ml | P(Y <= 2,1) sd 0.1230 0.1153 mean 0.6248 0.5945
    POISP base 200 reml | P(Y <= 2,1) sd 0.1479 0.1465 mean 0.6393 0.5670
    POISP base 200 profile | P(Y <= 2,1) sd 0.1316 0.1314 mean 0.6417 0.5684

The spread over the reference: at 60 positions the base read 1.17 to
1.40 (ML 1.22 1.17, REML 1.37 1.40, profile 1.33 1.28) and the lane reads
0.997 to 1.028; at 200 positions the base read 1.22 to 1.59 (ML 1.22
1.24, REML 1.45 1.59, profile 1.31 1.41) and the lane reads 0.999 to
1.046.

The mean is not the reference's at 60 positions: at row 10 (counts near
17) the lane's P reads 0.505 to 0.509 against 0.532 to 0.543, 4.7 to 5.8
Monte Carlo standard errors (0.0058 for the difference), and its mean
response 17.78 against 17.50, so its mu is about 0.3 (1.7 percent) high;
the base reads 0.489 (ML), farther off on ML and on the other side under
REML and profile. The lane draws the field from a normal law at the mode
given the parameters (Laplace), and the reference corrects that law by
importance weights; for a log-link poisson the conditional law of the
field is skewed, so its mean sits below its mode. That is the same
approximation predict_b_drawer() makes for every group effect (its law
is read from the joint precision at the mode), not this change; filed
LOW below. At 200 positions (counts near 2) the means agree within 2.2
standard errors.

A response draw at 4000 draws (`pois-lane-60-4000.txt`, against the
ISREF lines at 4000):

    POIS lane 60 ml | sd 5.479 1.284 | mean 17.782 1.473 fitted 17.638 1.337 | 12.46s w []
    POIS lane 60 reml | sd 5.503 1.277 | mean 17.849 1.449 fitted 17.705 1.305 | 12.53s w []
    POIS lane 60 profile | sd 5.478 1.286 | mean 17.787 1.476 fitted 17.639 1.339 | 12.21s w []
    ISREF 60 ml | sd 5.496 1.245 | mean 17.496 1.389 | draws 3998 failed 2 | ess of 20: mean 15.4 min 2.1
    ISREF 60 reml | sd 5.454 1.278 | mean 17.452 1.413 | draws 3983 failed 17 | ess of 20: mean 15.4 min 2.4
    ISREF 60 profile | sd 5.473 1.254 | mean 17.483 1.390 | draws 3998 failed 2 | ess of 20: mean 15.4 min 2.1

and the base at 1000 draws (`pois-base-60.txt`): sd ML 9.489 1.508,
REML 17.220 8.231, profile 11.055 2.031. "failed" counts the parameter
draws where the reference's Newton steps in b did not settle; they are
left out of the reference.

### Two exact fields: not fixed, filed

`dev/gpdraw-probe.R lane d5 4000`: `y ~ gp(x) + gp(w)`, set.seed(5483),
40 rows, `2 sin(x) + cos(w) + N(0, 0.25)`, rows 5 and 20. The Newton
plan does not apply (two exact blocks), so the base and the lane take
the same route (ML: the tape's inner solve plus the deviation at the
estimates; REML/profile: first order), `probe-lane-d5-4000.txt`:

    DRAW lane d5 ml | sd 0.422 0.412 far 1.754 | ref 0.265 0.264 | ratio 1.593 1.565 | cov 0.999 0.996 | mean -0.783 0.288 ref -0.778 0.291 | 19.7s w []
    DRAW lane d5 reml | sd 0.835 0.895 far 1.968 | ref 0.266 0.265 | ratio 3.136 3.369 | cov 1.000 1.000 | mean -0.608 0.395 ref -0.778 0.292 | 13.3s w []
    DRAW lane d5 profile | sd 0.584 0.611 far 1.755 | ref 0.265 0.264 | ratio 2.205 2.319 | cov 1.000 1.000 | mean -0.683 0.313 ref -0.778 0.291 | 12.5s w []

Filed MEDIUM below: a joint Newton over both fields is a larger change
than this item.

### Tests

`tests/testthat/test-gp-draw-inner.R`, two new blocks:

- "a field beside a group term is pinned where beta is inner": d1's
  data; REML and profile, predict() at rows 5 and 15 (ndraws 2000,
  set.seed(3)): sd under 3 sigma, and the profile fit's sd within
  `exp(0.1)` of the ML fit's (the profile fit has the ML estimates).
- "the field's draw is its exact law at the replicate's parameters":
  d0's data, ML and REML; predict_b_drawer() with a replicate whose
  log sd moves +0.5 and log length scale -0.3, 3000 draws (set.seed(5));
  the field's variance and mean at positions 5 and 15 against the exact
  gaussian law `(C^-1 + W)^-1` there, each within 4 Monte Carlo standard
  errors (`sqrt(2 / N)` relative for the variance, `sqrt(V / N)` for the
  mean). No absolute tolerance.

Seen to fail on rellib-r27 (`test-inner-base.txt`, the worktree's file
run against the base build through `dev/release/run-tests.R` with
`FRMTMB_RELLIB` = rellib-r27) and pass on the lane
(`test-inner-lane.txt`):

    lib: frmtmb 0.87.1 C:/Users/adf44/source/r/rellib-r27; frmtmb 0.87.1 C:/Users/adf44/source/r/rellib-r27
    DETAIL FAIL [a field beside a group term is pinned where beta is inner] Expected `max(apply(p, 2L, stats::sd))` < `3 * sigma`. | Actual comparison: 1.7 >= 0.6 | Difference: 1.1 >= 0
    DETAIL FAIL [a field beside a group term is pinned where beta is inner] Expected `max(apply(p, 2L, stats::sd))` < `3 * sigma`. | Actual comparison: 1.35 >= 0.61 | Difference: 0.74 >= 0
    DETAIL FAIL [a field beside a group term is pinned where beta is inner] Expected `max(abs(log(r)))` < 0.1. | Actual comparison: 1.6 >= 0.1 | Difference: 1.5 >= 0
    DETAIL FAIL [the field's draw is its exact law at the replicate's parameters] Expected `abs(v/V[j, j] - 1)/sqrt(2/N)` < 4. | Actual comparison: 806.8 >= 4.0 | Difference: 802.8 >= 0
    DETAIL FAIL [the field's draw is its exact law at the replicate's parameters] Expected `abs(mean(Fd[, j]) - m[j])/sqrt(V[j, j]/N)` < 4. | Actual comparison: 10.8 >= 4.0 | Difference: 6.8 >= 0
    DETAIL FAIL [the field's draw is its exact law at the replicate's parameters] Expected `abs(v/V[j, j] - 1)/sqrt(2/N)` < 4. | Actual comparison: 34.9 >= 4.0 | Difference: 30.9 >= 0
    DETAIL FAIL [the field's draw is its exact law at the replicate's parameters] Expected `abs(v/V[j, j] - 1)/sqrt(2/N)` < 4. | Actual comparison: 850.6 >= 4.0 | Difference: 846.6 >= 0
    DETAIL FAIL [the field's draw is its exact law at the replicate's parameters] Expected `abs(v/V[j, j] - 1)/sqrt(2/N)` < 4. | Actual comparison: 37.7 >= 4.0 | Difference: 33.7 >= 0
    RESULT test-gp-draw-inner.R pass=7 fail=8 err=0 skip=0 warn=0
    lib: frmtmb 0.87.1 C:/Users/adf44/source/r/wt-gpdraw-lib; frmtmb 0.87.1 C:/Users/adf44/source/r/wt-gpdraw-lib
    RESULT test-gp-draw-inner.R pass=15 fail=0 err=0 skip=0 warn=0

Every failure is behavioral (no missing symbol: the base has every
function the test calls with the arguments it passes). The second block
fails on the base on both routes: the deviation drawn at the estimates
and read through the moved sd and length scale has 21.8 to 23.0 times
the exact variance at position 5 (806.8 and 850.6 times
`sqrt(2 / 3000)`, plus 1) and is 0.90 to 0.97 of it off at position 15
(the statistic is an absolute value, so the sign there is not read).

Over 20 perturbations of the response, `y * (1 + 2e-15 k)`, k = 1..20
(`dev/gpdraw-ulp.R`, `ulp-lane.txt`), every assertion of the two blocks:

    ULPSUM ref pinned reml pass 20 of 20
    ULPSUM ref pinned profile pass 20 of 20
    ULPSUM ref profile = ml pass 20 of 20
    ULPSUM ref law var ml pass 40 of 40
    ULPSUM ref law mean ml pass 40 of 40
    ULPSUM ref law var reml pass 40 of 40
    ULPSUM ref law mean reml pass 40 of 40

The largest statistics over the 20 (awk over `ulp-lane.txt`): variance
0.52 and mean 1.17 against 4; sd / (3 sigma) 0.426; the profile and ML
sds agree exactly (|log ratio| 0 on all 20), because the profile fit has
the ML estimates and the same draw law, so the assertion carries no
Monte Carlo noise.

### Cost

`dev/gpdraw-time.R <arm>` (field alone, ML, predict() of 200 draws,
best of 3, beside the same call with gp_field_draw_plan() returning
`NULL`, which takes no factor): the Matheron draw costs little on top of
the Newton steps (`time-base.txt`, `time-lane.txt`):

    TIME base poisson m 300 | own 4.34s held 2.51s ratio 1.73
    TIME base gaussian m 500 | own 10.31s held 13.00s ratio 0.79
    TIME lane poisson m 300 | own 4.70s held 2.54s ratio 1.85
    TIME lane gaussian m 500 | own 10.55s held 13.06s ratio 0.81

predict()'s help said "0.9 to about 2 times"; both arms measure 0.79 to
1.85 here, so it now says "0.8 to 1.9".

Beside `(1 | g)` on ML the field's mode now comes from Newton steps on
numbers instead of the tape's inner solve: predict() of 1000 draws at
200 positions took 109.37 s on the base and 10.20 s on the lane
(`pois-base-200.txt`, `pois-lane-200.txt`, best of 2).

## Item 5490 (LOW): under REML the group effects' deviation is drawn from
## the joint draw over beta and b

Verdict: MISDIAGNOSED; there is no such defect. Pinned by the existing
test, which is now seen to fail against the law the item describes.

Under REML and profile, fit_draw_space() puts `beta` first in the drawn
set, so predict_b_drawer()'s `pos_d` holds beta's rows of the joint
precision and `pos_r` holds only b's: the deviation is drawn from
`Q_rr^-1` = b given beta and the outer parameters, and the mean shift
`-Q_rr^-1 Q_rd delta` includes beta's own delta. That is the
conditional law given the replicate's drawn beta, not a joint draw over
beta and b. The item's premise for the field ("the field's own rows of
the joint precision fixed it there") is an identity, not a fix: with the
field the only block, `pos_r` IS the field's rows (QROWS: d0 REML
`b=30 beta=1 betad=1 theta=2`, draw comps `beta,betad,theta`), so the
two factors drew from one law; what fixed 6403 was the Newton mode at
the replicate's own beta.

`dev/gpdraw-5490.R <arm>`: test-predict-re-uncertainty.R's fixture
(set.seed(4), 6 levels by 4, set.seed(1), N 8000), the real drawer and a
mutant that moves beta's rows from `d` to `r` (b drawn JOINTLY with
beta, the law the item describes), `stat` = the existing test's
statistic `|C11 - v| / (C11 sqrt(2 / N))`, bound 4. Lane
(`5490-lane.txt`):

    POSD ML rows d: beta=2 betad=1 theta=1 | rows r: b=6
    RE ML real | var b1 0.11391 analytic 0.11482 stat 0.50 | predict sd 0.8607 0.8743
    RE ML mutant | var b1 0.17737 analytic 0.11482 stat 22.30 | predict sd 0.9503 0.9614
    POSD REML rows d: beta=2 betad=1 theta=1 | rows r: b=6
    RE REML real | var b1 0.12505 analytic 0.12605 stat 0.50 | predict sd 0.8852 0.8984
    RE REML mutant | var b1 0.21025 analytic 0.12605 stat 25.33 | predict sd 0.9953 1.0070
    POSD profile rows d: beta=2 betad=1 theta=1 | rows r: b=6
    RE profile real | var b1 0.11391 analytic 0.11482 stat 0.50 | predict sd 0.8607 0.8743
    RE profile mutant | var b1 0.17737 analytic 0.11482 stat 22.30 | predict sd 0.9503 0.9614
    GP REML real | predict sd 0.2417 0.2487
    GP REML mutant | predict sd 0.2419 0.2478
    GP profile real | predict sd 0.2442 0.2518
    GP profile mutant | predict sd 0.2447 0.2508

So the law the item describes would widen a `(1 | g)` prediction by 12
percent under REML, and the existing block "the group-effect draw is the
analytic conditional law" of test-predict-re-uncertainty.R rejects it
(stat 22.3 to 25.3 against 4) while the real drawer reads 0.50. On the
gp() fit the field no longer reads the joint precision at all, and the
`(1 | g)` part of the mutant moves the prediction by under 1 percent.
Base arm (`5490-base.txt`): the `(1 | g)` lines are identical to the
lane's to the digit (the drawer is unchanged for a fit with no exact
field), and on the gp() fit the base keeps its first-order field draw:

    GP REML real | predict sd 1.6394 1.6161
    GP REML mutant | predict sd 3.5692 3.5558
    GP profile real | predict sd 1.2885 1.3068
    GP profile mutant | predict sd 2.7125 2.7170

No test added for 5490: the existing block pins it, as shown, and the
new "a field beside a group term" block pins the gp() fit's REML and
profile spread.

## Filed (dev/test-backlog.md, "### From lane gpdraw")

- MEDIUM: two exact `gp()` fields, every route (d5 above).
- LOW: the draw is centered at the conditional mode, not the mean
  (poisson, 60 positions, above).

Not filed: on the poisson fixture `profile = TRUE` reads logLik
-127.276374 against ML's -127.272783 (60 positions) and -390.006715
against -390.005843 (200). That is documented: `?frmtmb_control` says
profile is an approximation whose estimates differ slightly from the
exact fit (beta is integrated by Laplace, exact only for a gaussian
mean, where the probe's fixtures agree to the printed digit).

## What I did not do

- Two exact fields, a field in a nonlinear body, or a multivariate fit
  keep their old draw (filed above for two fields).
- The group effects other than the field keep the first-order draw with
  the precision at the estimates (predict_b_drawer()'s documented
  design); on d1 the prediction reads 1.002 to 1.013 of the exact law at
  16000 draws, so no change there.
- The frequentist coverage of a new observation over refits (a
  simulation study) was not run; the coverage reported is the interval's
  coverage of the exact law given the same parameter law.
- No brms run: the defect and the fix are in the frequentist draw's
  second step, which the exact conditional law settles; brms 2.24.0's
  posterior also integrates over the parameters with priors, a different
  first step.

## Final runs

`dev/gpdraw-final.sh` (log `dev/gpdraw-out/final.txt`), started
2026-12-05 19:16, `FINAL DONE Sun Dec  6 04:41:12 EST 2026`. Every
per-file log's `lib:` line names frmtmb 0.87.1 at
`C:/Users/adf44/source/r/wt-gpdraw-lib` (579 of 579 plain files, 27 of 27
sessions).

OpenBLAS with LAPACK (`dev/ciharden-openblas.sh <v> lapack`). The R copy
was deleted afterwards ("openblas scratch removed: yes"):

    0.3.26: RESULT test-gp-draw-inner.R pass=15 fail=0 err=0 skip=0 warn=0
    0.3.26: RESULT test-gp-predict-draw.R pass=7 fail=0 err=0 skip=0 warn=0
    0.3.26: RESULT test-predict-re-uncertainty.R pass=71 fail=0 err=0 skip=0 warn=0
    0.3.32: RESULT test-gp-draw-inner.R pass=15 fail=0 err=0 skip=0 warn=0
    0.3.32: RESULT test-gp-predict-draw.R pass=7 fail=0 err=0 skip=0 warn=0
    0.3.32: RESULT test-predict-re-uncertainty.R pass=71 fail=0 err=0 skip=0 warn=0

The 20 ulp perturbations also ran under each build
(`final-ob-<v>-ulp.txt`). Every ULPSUM line passes, 20 of 20 or 40 of
40.

Every suite, one file per process, two at a time
(`dev/release/gpdraw-plain.log`, "GPDRAW-PLAIN ran 579 of 579"). The
totals are summed from its RESULT lines:

    PLAIN frmtmb files 376 pass 29903 fail 1 err 0 skip 253 warn 0
    PLAIN frmtmb.coupling files 11 pass 551 fail 0 err 0 skip 5 warn 0
    PLAIN frmtmb.eam files 34 pass 1859 fail 0 err 0 skip 5 warn 0
    PLAIN frmtmb.latent files 14 pass 704 fail 0 err 0 skip 2 warn 0
    PLAIN frmtmb.learn files 16 pass 474 fail 0 err 0 skip 13 warn 0
    PLAIN frmtmb.ode files 11 pass 549 fail 0 err 0 skip 1 warn 0
    PLAIN frmtmb.sample files 93 pass 4397 fail 0 err 0 skip 18 warn 0
    PLAIN frmtmb.spatial files 8 pass 551 fail 0 err 0 skip 6 warn 0
    PLAIN frmtmb.survival files 16 pass 833 fail 0 err 0 skip 0 warn 0

The one failure is in test-codemeta.R, the test "codemeta.json carries
the version of DESCRIPTION": codemeta.json says 0.87.0 and DESCRIPTION
says 0.87.1. The failure is also in the base (259949fc). This lane
changes neither file.

The gated brms files that fit gp() or read its draws ran with
`FRMTMB_BRMS_FIT_TESTS=true` (`dev/release/gpdraw-gated.log`, "ran 6 of
6"). Nothing was skipped:

    RESULT test-brms-agreement.R pass=191 fail=0 err=0 skip=0 warn=0
    RESULT test-brms-formula-priors.R pass=213 fail=0 err=0 skip=0 warn=0
    RESULT test-brms-lik-gp-exact.R pass=74 fail=0 err=0 skip=0 warn=0
    RESULT test-brms-likelihood.R pass=572 fail=0 err=0 skip=0 warn=0
    RESULT test-brms-parity-defects.R pass=172 fail=0 err=0 skip=0 warn=0
    RESULT test-brms-draws-order.R pass=39 fail=0 err=0 skip=0 warn=0

Sessions (`dev/release/gpdraw-sess.log`, "GPDRAW-SESS ran 27 of 27"):

- Every SESSION line has fail=0 err=0 warn=0, except the three core
  sessions (forward, reverse, preload). Each of those has fail=1, the
  same test-codemeta.R failure.
- Every LEAK line carries `[with load of ...]` or
  `[extension session state]`. A grep for LEAK lines with neither tag
  prints nothing.
- One of those lines is `test-simulators.R compat rules: 1 -> 5 entries
  [with load of frmtmb.latent frmtmb.survival]` (frmtmb.sample, reverse
  order). It is tagged: the file loads those two extensions, and their
  `.onLoad()` adds the entries. This diff touches no registry, so it did
  not cause the line.

R CMD check --as-cran of core (`dev/gpdraw-check/check.txt`). R_LIBS was
the lane library, then rellib-r27, then the user library;
`_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE` was set, and pandoc and TinyTeX
were on PATH. The tests took 59 min.

    * checking HTML version of manual ... [33s] NOTE
    Skipping checking math rendering: package 'V8' unavailable
    Status: 1 NOTE

That NOTE is the expected V8 math-rendering one. It is not new.

Provenance grep over the 231 lines this lane adds to shipped files
(R/predict-brms.R, man/predict.frmtmb_fit.Rd,
tests/testthat/test-gp-draw-inner.R, NEWS.md). The grep is
case-insensitive, for `dev/`, `gpdraw`, `lane`, `5478`, `5490`, `round`,
`rellib`, `backlog` and `review`: 0 hits. No added line is over 80
columns, and no added line has an em dash.

## Fix round (review dev/reviews/2026-12-06-gpdraw.md)

DONE. The final driver `dev/gpdraw-fix1-final.sh` ended with
`FIX1 FINAL DONE Sun Dec  6 09:32:16 EST 2026` (log
`dev/gpdraw-out/fix1-final.txt`). Its results are in "### Final runs of
the fix round" below. NEWS and the commit message are rewritten. One
open result needs a decision ("### Open: the poisson mean").

### Finding 1 (MEDIUM): re_formula = NA under-covered: fixed

The review's scripts, rerun on the build before this fix
(`dev/gpdraw-fix1-rerun.sh`), reproduce its numbers to the digit:

    RENA lane d1 ml   ratio 0.940 0.924 cov 0.939 0.930      (rv-renA-pre-d1.txt)
    RENA lane d1 reml ratio 0.943 0.932 cov 0.935 0.931
    RENA lane d2 ml   ratio 0.933 0.915 cov 0.929 0.927      (rv-renA-pre-d2.txt)
    RENA lane d2 reml ratio 0.828 0.816 cov 0.915 0.912
    MOVE lane ml theta_1 +2se | lane var 0.0633 0.0598 closed 0.1365 0.1305   (rv-renA3-pre-d2.txt)

Cause: the field was drawn given the other group effects at their
first-order draw, whose variance is read once at the estimates.

The fix (R/predict-brms.R, gp_joint_plan(), gp_joint_hess(),
gp_joint_full(), gp_joint_draw()): beside other blocks, every random
effect is drawn together from its law at the replicate's parameters.
Newton steps run on the tape's own joint density in b (its gradient and
spHess() at the replicate's full parameter vector, beta held at the
draw under REML and profile), starting from the field's numbers-Newton
mode and the other effects' draw. Then comes a normal draw with the
precision at the mode. One step is exact for a gaussian mean with the
identity link. The plan proves the tape reads the fit's coordinates: at
the estimates the Newton step must be under 1e-3 conditional sds. The
symbolic factor of the Hessian is analysed once per fit and updated per
step (Matrix::update). The fallback where a step fails is the previous
route.

After, the same scripts on the fixed build (`fix1-*.txt`, measurement
driver `dev/gpdraw-fix1-measure.sh`):

    RENA lane d1 ml   ratio 1.004 0.974 cov 0.952 0.943
    RENA lane d1 reml ratio 1.003 0.978 cov 0.952 0.943
    RENA lane d2 ml   ratio 1.018 0.973 cov 0.955 0.949
    RENA lane d2 reml ratio 0.998 0.960 cov 0.955 0.954
    MOVE lane ml theta_1 +2se | lane var 0.1394 0.1347 closed 0.1365 0.1305
    MOVE lane reml theta_1 +2se | lane var 0.1529 0.1482 closed 0.1497 0.1451

New-level rows (`dev/gpdraw-newlev.R`, the renA reference plus the new
level's N(0, sd_g), allow_new_levels = TRUE, 4000 draws):

    NEWLEV lane d1 ml   ratio 0.991 0.966 cov 0.947 0.940
    NEWLEV lane d1 reml ratio 0.991 0.968 cov 0.947 0.940
    NEWLEV lane d2 ml   ratio 0.994 0.979 cov 0.948 0.939
    NEWLEV lane d2 reml ratio 0.989 0.974 cov 0.944 0.945

### Finding 3 (LOW): d2 REML residual: same cause, fixed

`dev/reviews/gpdraw-rv-closed.R lane d2 4000`, re = full. Before
(`rv-closed-pre-d2.txt`): REML var z pooled 1.085, rows 1.033 to 1.186,
max |mean| 6.8 se. After (`fix1-closed-d2.txt`): REML var z pooled
0.996, rows 0.945 to 1.035, max |mean| 2.4 se; re = NA 1.012 (it was
2.448). d1 after (`fix1-closed-d1.txt`): every route pooled 0.992 to
1.006, max |mean| 1.8 se. Nothing to file.

### Finding 2 (LOW): tests tightened

- "a field beside a group term is pinned where beta is inner" now
  bounds |log(sd / ML sd)| by 0.1 for REML and profile, where it used
  `3 sigma`. A spread 1.11 times too wide fails.
- New block "a field and a group term are drawn from their joint law":
  d1 data, ML and REML, a replicate with the field log sd +0.3, the
  length scale -0.2 and the group log sd +0.6. The drawer runs 3000
  times with `re_formula = NULL` and `NA`. The latent mean at rows 5 and
  15 is compared with a closed form built from the data alone (u in, or
  integrated out). Each bound is 4 Monte Carlo se: about 10 percent in
  variance, so a spread of 0.95 fails.
- Runs of `tests/testthat/test-gp-draw-inner.R`:

| Arm | Log | Result |
|---|---|---|
| Lane | `fix1-test-lane.txt` | pass=30 fail=0 |
| rellib-r27 | `fix1-test-base.txt` | pass=9 fail=21 |
| Lane with gp_joint_plan() returning NULL, which is the draw the review measured | `fix1-test-prefix.txt` | pass=22 fail=8 |

  The 8 failures in the last arm are all in the new block: variance
  statistics 22.3 to 23.7 and mean statistics 5.6 to 8.1, against 4.

### Finding 4 (LOW): poisson mean item rewritten

The filed backlog item now carries the review's numbers and cause: +2.9
percent at counts near 1.3 and 0.8 to 1.4 percent at 200 positions. The
cause is the normal draw's exp(v / 2) on the log scale; the exact mean of
mu sits at the mode's mu. Not in scope to fix. The final driver reruns
the review's sampler script on the fixed build.

### Finding 5 (LOW): wording

- "2.0 to 11.8" now replaces "2.0 to 11.7" in the CLOSED line and in
  NEWS (NEWS is pending, see above).
- ?predict now lists the cases that keep the old draw: a nonlinear body,
  a distributional parameter other than the mean, a second exact field,
  more than one response, autocor, me() and mi().
- The commit message will cite behavior and numbers only.

### Finding 6 (LOW): cost

The joint draw costs one sparse Hessian of the tape per Newton step plus
the field's numbers-Newton start. At 500 positions beside `(1 | g)`:

| Measurement | Script and log | ML | REML |
|---|---|---|---|
| Review timing script, before the factor reuse | `dev/reviews/gpdraw-rv-time.R`, `fix1-time-500.txt` | 0.555 s per draw | 1.373 s per draw |
| Rprof over 20 draws, after the factor reuse | `dev/gpdraw-prof.R`, `fix2-prof-500.txt` | 0.616 s | 0.530 s |

- Under Rprof, `env$spHess` takes 81 and 80 percent of the time, and
  `chol` (the numbers start) 20 percent.
- On the ML route this is the 0.87.1 cost (the review's base, 31.31 s
  for 50 draws); the first round's field-only draw took 0.056 s.
- A field alone keeps the numbers route. Its dense work per draw is
  1.33 s at 2000 positions (`dev/reviews/gpdraw-rv-chol.R 2000`,
  `fix1-chol-2000.txt`).
- ?predict now states both costs.
- Per-draw allocations moved to the plan: the Newton diagonal index and
  the Hessian's symbolic factor.

### Final runs of the fix round

Numbers are from `dev/gpdraw-out/fix1-final.txt` and the logs it names.
Every per-file `lib:` line of the plain tier names
`C:/Users/adf44/source/r/wt-gpdraw-lib` (380 of 380).

**OpenBLAS 0.3.26 and 0.3.32 with LAPACK** (`fix1-ob-<v>-*.txt`):
- All 22 core `test-gp*.R` and `test-predict*.R` files pass: fail 0,
  err 0, warn 0.
- test-gp-draw-inner.R reads pass=30 on both builds.
- The only skips are test-gp-by.R's 3 gated brms blocks.
- The OpenBLAS copy was removed afterwards.

**The review's scripts on the fixed build:**
- renA (`fix1f-renA-d*.txt`): the same lines as the measurement driver
  above. Ratio 0.960 to 1.018, coverage 0.943 to 0.955.
- renA3 (`fix1f-renA3-d2.txt`): the same MOVE lines as above.
- closed (`fix1f-closed-d*.txt`): var z pooled 0.992 to 1.012 on every
  route and both re settings, rows 0.942 to 1.038, max |mean| 2.5 se.
- New level (`fix1f-newlev-d*.txt`): ratio 0.966 to 0.994, coverage
  0.939 to 0.948.
- Timing at 500 positions beside `(1 | g)` (`fix1f-time-500.txt`):

| Route | Per draw | predict(ndraws 50) | Allocations of 1e5 B or more in one draw |
|---|---|---|---|
| ML | 0.5696 s | 31.00 s | 63, 116.9 MB |
| REML | 0.5566 s | 29.72 s | 65, 118.4 MB |

**Core plain tier plus frmtmb.sample's 4 gp files**
(`dev/release/gpdraw-fix1.log`, "ran 380 of 380"):

    frmtmb        files 376 pass 29918 fail 1 err 0 skip 253 warn 0
    frmtmb.sample files   4 pass   485 fail 0 err 0 skip 0   warn 0

The one failure is test-codemeta.R: codemeta.json says 0.87.0 and
DESCRIPTION says 0.87.1. The same failure is in the base.

**R CMD check --as-cran of core** (`dev/gpdraw-check/check.txt`):
`checking HTML version of manual ... NOTE` with "Skipping checking math
rendering: package 'V8' unavailable", then `Status: 1 NOTE`. That is
the expected V8 NOTE.

**"Removed empty directory 'frmtmb/tests/testthat/_snaps'" in the
build.** No test wrote a snapshot:
- The directory is empty and untracked; `git ls-files` lists nothing
  in it.
- No test calls `expect_snapshot()`. The only "snapshot" under
  tests/testthat is a comment in helper-reference.R.
- The same empty directory is in main's checkout (dated Oct 21) and in
  8 of the 10 lane worktrees.
- testthat leaves it behind when it runs a file, and R CMD build drops
  it because it is empty.

**Provenance grep** over the lines this lane adds to
R/predict-brms.R, tests/testthat/test-gp-draw-inner.R, NEWS.md and
man/predict.frmtmb_fit.Rd. It is case-insensitive, for `dev/`,
`gpdraw`, `lane`, `5478`, `5490`, `round`, `rellib`, `backlog` and
`review`: 0 hits. No added line is over 80 columns.

### Open: the poisson mean

The review's elliptical slice sampler on the fixed build
(`fix1f-pois-ess-*.txt`): ML estimates, the drawer at the estimates,
8000 draws, sampler 3e6 iterations.

| Positions | Row | Drawer | Exact | Excess | Monte Carlo se | sd ratio |
|---|---|---|---|---|---|---|
| 60 | 30 | 1.3989 | 1.3343 | +4.8 percent | 12.7 | 1.071 |
| 60 | 10 | 17.9833 | 17.6670 | +1.8 percent | 7.7 | 1.024 |
| 200 | 10 | 2.1859 | 2.1449 | +1.9 percent | 8.7 | 1.030 |
| 200 | 100 | 1.3817 | 1.3591 | +1.7 percent | 6.3 | 1.024 |

The review measured the first round's draw at +2.9, +0.5, +0.8 and +1.4
percent, with sd ratios 0.993 to 1.040. So on a log-link field the joint
normal law is worse than drawing the field by its own Laplace law given
the group effects. On a gaussian mean both are exact.

- The likely fix: draw the group effects from the joint law, then draw
  the field given them with gp_field_newton(draw = TRUE). For a gaussian
  mean this keeps the joint law exactly.
- I did not make the fix: it needs new R runs, and this round excluded
  them.
- The backlog item is raised to MEDIUM and carries these numbers.
- Needs the coordinator: ship this round with the item filed, or run one
  more round for that change.

## Second fix round: two-stage joint draw

The coordinator asked for this change, from "### Open: the poisson
mean" above. gp_joint_draw() keeps the other effects of the joint normal
draw and draws the field again given them with
gp_field_newton(draw = TRUE), which is the field's own law at its mode.
For a gaussian mean the pair keeps the joint law exactly: u comes from
its exact marginal, then f from f | u.

gp_field_newton() gained a `cache` argument. The second call at one
replicate's theta then reuses the kernel factor of the first.
`tests/testthat/test-gp-draw-inner.R` on the installed build: pass=30
fail=0 (`fix3-smoke.txt`).

Acceptance, as the coordinator set it, against the review's exact-law
references:
- the gaussian checks stay in their current bands: renA, renA3, closed
  and the new-level rows;
- the poisson mean is no worse than the first-round draw (+0.5 to 2.9
  percent), and the sd ratio is in band;
- coverage with `re_formula = NA` stays at 94 to 96 percent.

If the two-stage draw fails a gaussian check or `re_formula = NA`, the
previous joint draw stays, and the poisson item is filed MEDIUM with
both sets of numbers.

The ulp perturbations skipped before now run in `dev/gpdraw-ulp2.R`: the
joint-law block and the REML-against-ML bound, on the reference BLAS and
on OpenBLAS 0.3.26 and 0.3.32.

Driver: `dev/gpdraw-fix2-final.sh`. Log `dev/gpdraw-out/fix2-final.txt`,
which ends `FIX2 FINAL DONE Sun Dec  6 14:16:33 EST 2026`.

### Acceptance: met on every point; the two-stage draw stays

Logs are `fix1f-*` (the first fix round's joint draw) and `fix2-*` (the
two-stage draw).

**renA, `re_formula = NA` (predict sd over the exact law; coverage):**

| Fixture and route | Joint draw | Two-stage draw |
|---|---|---|
| d1 ML | 1.004 0.974; 0.952 0.943 | 0.994 0.969; 0.951 0.943 |
| d1 REML | 1.003 0.978; 0.952 0.943 | 0.992 0.972; 0.950 0.944 |
| d2 ML | 1.018 0.973; 0.955 0.949 | 1.017 0.979; 0.956 0.950 |
| d2 REML | 0.998 0.960; 0.955 0.954 | 0.999 0.965; 0.953 0.953 |

The band 0.960 to 1.018 becomes 0.965 to 1.017. Coverage with
`re_formula = NA` is 94.3 to 95.6 percent.

**renA3** (2000 draws, group log sd +2 se):
- ML: lane var 0.1417 and 0.1292 against closed 0.1365 and 0.1305.
- REML: lane var 0.1557 and 0.1444 against closed 0.1497 and 0.1451.
- Over every move, the row-5 variance is 1.6 to 5.2 percent above
  closed and the row-30 variance 0.0 to 2.0 percent below. The
  variance's Monte Carlo se at 2000 draws is 3.2 percent, so the
  largest gap is 1.6 se. The moves share one seed.
- Means: |z| 0.4 or less on every move.

**closed** (4000 draws, every route, re = full and NA):

| | Joint draw | Two-stage draw |
|---|---|---|
| var z pooled | 0.992 to 1.012 | 0.996 to 1.010 |
| var z per row | 0.942 to 1.038 | 0.921 to 1.054 |
| max \|mean\| | 2.5 se | 2.4 se |

The per-row se is 0.022, so the extremes over 30 to 60 rows per setting
sit 3.6 and 2.5 se from 1.

**New-level rows:** ratio 0.964 to 0.990, coverage 0.939 to 0.950. The
joint draw read 0.966 to 0.994 and 0.939 to 0.948.

**Poisson** (the review's exact-law sampler, ML estimates, 8000 draws,
sampler 3e6 iterations; excess of the drawn mean of mu, sd ratio):

| Positions, row | First round | Joint draw | Two-stage draw |
|---|---|---|---|
| 60, row 30 | +2.9 percent, 1.040 | +4.8 percent, 1.071 | +2.87 percent (7.8 se), 1.037 |
| 60, row 10 | +0.5 percent, 1.015 | +1.8 percent, 1.024 | +0.57 percent (2.5 se), 0.995 |
| 200, row 10 | +0.8 percent, 0.993 | +1.9 percent, 1.030 | +1.13 percent (5.2 se), 1.025 |
| 200, row 100 | +1.4 percent, 1.015 | +1.7 percent, 1.024 | +1.24 percent (4.8 se), 1.014 |

The two-stage draw is within the first round's +0.5 to 2.9 percent, and
its sd ratios 0.995 to 1.037 are within the first round's 0.993 to
1.040.

**ulp perturbations** (`fix2-ulp2-*.txt`, 20 perturbations): every
ULP2SUM line passes on the reference BLAS and on OpenBLAS 0.3.26 and
0.3.32. That is REML and profile against ML, 20 of 20, and the
joint-law block's variance and mean for ML and REML, re NULL and NA, 40
of 40 each.

**Tests and check:**
- OpenBLAS 0.3.26 and 0.3.32: all 22 core gp and predict files pass.
  The only skips are test-gp-by.R's 3 gated blocks.
- Plain tier (`dev/release/gpdraw-fix2.log`, 380 of 380, every `lib:`
  line the lane library):

      frmtmb        files 376 pass 29918 fail 1 err 0 skip 253 warn 0
      frmtmb.sample files   4 pass   485 fail 0 err 0 skip 0   warn 0

  The failure is test-codemeta.R, which also fails at the base.
- R CMD check: Status: 1 NOTE, the V8 math-rendering one.

**Timing at 500 positions beside `(1 | g)`** (`fix2-time-500.txt`):

| Route | Per draw | Allocations of 1e5 B or more | Peak |
|---|---|---|---|
| ML | 0.5912 s | 71, 132.2 MB | 908 MB |
| REML | 0.5810 s | 73, 133.7 MB | 1266 MB |

The joint draw read 0.5696 s and 0.5566 s, with 116.9 and 118.4 MB.

### Allocations per draw (coordinator's item 2)

- **Hoisted:** the second field call reuses the replicate's kernel `K`
  as well as its factor; both are taken at one theta. Before this
  change, gp_corr() ran twice per draw.
- **Attribution:** `dev/gpdraw-alloc.R` assigns each allocation of
  1e5 B or more in one draw to the function that makes it, on the fix2
  build and after the change. It also compares 5 draws bitwise.
- **Driver:** `dev/gpdraw-fix3-final.sh` (Git Bash PID 2344971, Windows
  PID 34420) also reruns the timing, the gp and predict files and R CMD
  check. Log `dev/gpdraw-out/fix3-final.txt`, last line
  `FIX3 FINAL DONE <date>`.
- Result: `FIX3 FINAL DONE Sun Dec  6 15:46:09 EST 2026`.

Allocations of 1e5 B or more in one draw, by the function that makes
them (`fix3-alloc-before.txt`, `fix3-alloc-after.txt`; ML, REML the
same rows plus `..subscript.2ary` 2 / 1.5 MB):

    function           before        after
    EvalADFunObject    15  27.7 MB   15  27.7 MB
    chol.default       14  26.7 MB   14  26.7 MB
    chol               12  22.9 MB   12  22.9 MB
    f                  11  21.0 MB   11  21.0 MB
    gp_corr             8  15.3 MB    4   7.6 MB
    gp_field_newton     5   9.5 MB    5   9.5 MB
    gp_factor           2   3.8 MB    2   3.8 MB
    diag<-              1   1.9 MB    1   1.9 MB
    sytrisol            1   1.9 MB    1   1.9 MB
    .updateCHMfactor    2   1.5 MB    2   1.5 MB
    total ML           71 132.2 MB   67 124.6 MB
    total REML         73 133.7 MB   69 126.1 MB

Taking K once removes 4 allocations and 7.6 MB per draw.

    BITWISE after vs before ml: 5 of 5 draws identical
    BITWISE after vs before reml: 5 of 5 draws identical

Timing (`fix3-time-500.txt`):

| Route | Per draw | Allocations of 1e5 B or more | Peak |
|---|---|---|---|
| ML | 0.6054 s | 67, 124.6 MB | 912 MB |
| REML | 0.5628 s | 69, 126.1 MB | 1240 MB |

Over every measurement this round, a draw beside `(1 | g)` at 500
positions took 0.53 to 1.37 s.

What is left cannot be hoisted with a small change:
- R's chol() makes 26 allocations, 49.6 MB. These are three m x m
  factors per draw: the kernel's, and C + W^-1 in each of the two field
  calls.
- The objective's sparse Hessian and gradient (EvalADFunObject, f) make
  26 allocations, 48.7 MB.
- For a gaussian mean the second call's C + W^-1 equals the first's, so
  its factor could be reused. That is a change to the Newton loop's
  interface, so it is filed LOW, without a driver this round.

Filed LOW in the lane's backlog section.

Gp and predict files (`dev/release/gpdraw-fix3.log`, 22 of 22): all
pass, fail 0, err 0, warn 0. The only skips are test-gp-by.R's 3 gated
blocks. R CMD check: Status: 1 NOTE, "Skipping checking math rendering:
package 'V8' unavailable". The build line "Removed empty directory
'frmtmb/tests/testthat/_snaps'" is the same empty, untracked directory
as before; no test writes a snapshot.

## Files touched

- `R/predict-brms.R` (predict()'s help paragraph on gp() draws,
  gp_joint_plan(), gp_joint_hess(), gp_joint_full(), gp_joint_draw(),
  predict_b_drawer(), gp_field_draw_plan(), gp_field_newton_plan(),
  gp_field_newton(), gp_field_draw(); gp_field_draw_plan_inner()
  removed)
- `man/predict.frmtmb_fit.Rd` (roxygen)
- `tests/testthat/test-gp-draw-inner.R` (header, three blocks, one
  bound tightened)
- `NEWS.md` (new "# frmtmb (development version)" section, one bullet)
- `dev/test-backlog.md` (two CLOSED lines, filed items)
- `dev/gpdraw-*` (scripts, this file)

## Commit message

    frmtmb: draw an exact gp() field from its law at each predict() draw

    predict() drew an exact gp() field beside another group-level term to
    first order under REML = TRUE and profile = TRUE. The Newton steps
    that take the field's mode at each draw's own parameters applied only
    where the field was the model's only random effect, because they read
    the predictor without the field from eval_dpars(b = NULL), which drops
    every random effect. They now read it at the draw's own group effects
    with the field set to zero.

    The field is drawn from its law at the mode with the draw's own
    kernel C and curvature W, (C^-1 + W)^-1, by Matheron's rule from the
    factor of C + W^-1 the last Newton step took. Before, its deviation
    was drawn once from the joint precision at the estimates and read
    through each draw's own sd and length scale.

    Beside other group-level terms, those terms are drawn from their joint
    law with the field at the draw's parameters: Newton steps on the
    objective's own gradient and sparse Hessian in b (beta held at the
    draw under REML and profile), then a normal draw with the precision
    there. The field is then drawn again given them by its own law as
    above. For a gaussian mean the pair is the exact joint law. The terms
    re_formula drops are drawn too, so dropping one keeps its share of the
    field's uncertainty. The plan checks that the objective reads the
    fit's coordinates (at the estimates the Newton step is under 1e-3
    conditional sds) and analyses the Hessian's pattern once per fit; the
    second field draw reuses the draw's kernel and its factor.

    Two alternatives were measured and dropped. The field drawn given the
    group effects at their first-order draw, whose variance is read once
    at the estimates, made re_formula = NA too narrow: 0.82 to 0.94 of the
    exact law, and with the group log sd 2 se up the exact variance of the
    intercept plus the field doubled (0.0649 to 0.1365) where that draw
    stayed at 0.0633. The field kept from the one joint normal law put a
    poisson field's mean of mu 1.7 to 4.8 percent high (sd ratio up to
    1.071), against 0.6 to 2.9 percent for the draw that ships.

    Measured against the exact law given each parameter draw, gaussian
    fits, predict() ndraws 4000, set.seed(1), reference set.seed(2):
    - 0.87.1, REML and profile beside (1 | g) or (1 + z | g), three
      fixtures (set.seed(9200), 30 rows; set.seed(5478), 60 rows;
      set.seed(5479), 60 rows): predict sd over exact 2.0 to 11.8, the
      95 percent interval holding 99.9 to 100 percent of the law.
    - 0.87.1, routes that took the field's mode (ML on those fixtures,
      every route on the field alone): 1.06 to 1.32.
    - 0.87.1, re_formula = NA beside (1 | g): ML 1.06 to 1.23, REML 5.4
      to 6.0.
    - Now, y ~ gp(x) + (1 | g), the first two fixtures, ML and REML:
      re_formula = NA 0.965 to 1.017, coverage 94.3 to 95.6 percent; a
      new level 0.964 to 0.990 (93.9 to 95.0 percent); every term kept,
      the variance of the drawn mean at each row over the exact law's
      0.921 to 1.054, pooled 0.996 to 1.010 (set.seed(11)); with one
      parameter moved 2 se, the variance at a row within 5.2 percent of
      the exact law (2000 draws, Monte Carlo se 3.2 percent). The field
      alone: 1.008 to 1.020.
    - A poisson field beside (1 | g) at the ML estimates, against a long
      elliptical slice sampler of the exact law of (f, u) (set.seed(5480),
      60 and 200 positions, 8000 draws): the drawn mean of mu is 0.57 to
      2.87 percent high (2.5 to 7.8 se), its sd 0.995 to 1.037 of the
      law's. This is the normal draw's exp(v / 2) on the log scale; filed
      LOW.

    Cost per draw: beside (1 | g) at 500 positions 0.53 to 1.37 s over
    five measurements (0.61 s ML and 0.56 s REML in the last, 125 MB
    allocated per draw, about half in R's chol() and half in the
    objective's Hessian; filed LOW), the 0.87.1
    level under ML (0.63 s); a field alone, dense work 1.33 s at 2000
    positions, and 0.8 to 1.9 times a draw with no field factor at 300 to
    500 positions. predict()'s help states both and lists the cases that
    keep the old draw: a nonlinear predictor, a distributional parameter
    other than the mean, two exact fields, more than one response,
    autocor, me() and mi().

    tests/testthat/test-gp-draw-inner.R, three blocks: the REML and
    profile spread within exp(0.1) of ML's; the field alone against its
    exact law at a moved sd and length scale; the field and (1 | g)
    against their exact law at a moved group sd, with re_formula NULL and
    NA, ML and REML, each bound 4 Monte Carlo se. On 0.87.1: 21 failures
    (|log ratio| 1.8 and 1.6 against 0.1; variance statistics up to
    850.6 and mean statistics up to 408.8 against 4). With the field drawn
    given the group effects' first-order draw: 8 failures, all in the
    third block (variance 22.3 to 23.7). The fixed build passes 30 of 30
    on the reference BLAS and on OpenBLAS 0.3.26 and 0.3.32 with LAPACK,
    and every assertion of the three blocks passes 20 ulp perturbations
    of the response on all three.

    Validated: the core gp and predict test files, 22 of 22 with fail 0,
    on the reference BLAS; on OpenBLAS 0.3.26 and 0.3.32 with LAPACK one
    step earlier, before the kernel was taken once per draw, a change
    that left 5 of 5 draws bitwise unchanged on ML and REML. The core
    plain tier: 376 files, only test-codemeta.R failing, as at the base.
    R CMD check --as-cran: 1 NOTE (V8).

    BREAKING in NEWS. No user decision was needed.

    The backlog's companion item (under REML the group effects drawn
    jointly with beta) is not a defect: beta's rows of the joint precision
    are among the conditioning ones, so b is drawn given beta. A mutant
    drawing b jointly with beta fails the existing analytic-law block of
    test-predict-re-uncertainty.R (statistic 22.3 to 25.3 against 4; the
    real drawer 0.50).

    Not fixed, filed: two exact gp() fields (sd over exact 1.6 to 3.4 on
    every route); the poisson mean above.
