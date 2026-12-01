# Short check of lane nlpole, fix round 1 (2026-11-24)

Build `wt-nlpole-lib` (install 14) against `rellib-r23`. Scripts and
logs: `dev/reviews/nlpole-short-*`. The review's scripts were rerun on
the build into `nlpole-short-rerun-<name>.log`. At most 2 R processes; no
install; no package code touched. User decisions in force: keep a pole
maximum that one or two rows carry, and warn; no every-gap search.

## Verdict: FIX

Findings 1, 3, 6 and 7 of the review are fixed, and 2 and 8 are
addressed as the user decided. Two new defects: the carried warning
fires on true pole models (Poisson 11 of 12, the lane's own loose-hole
design 19 of 21), and the two-point certificate still certifies
separation falsely under a Cauchy prior when the fit stopped short.

## (1) Review findings against my scripts

- F1, fixed. `nlpole-short-rerun-sepprior.log`: the 12 SP rows are
  identical to the review's before arm (seed 2 code 0, standard errors
  0.97 and 0.389, no warning; 11 at code 1 with the convergence
  warnings). `nlpole-short-rerun-sep.log`: "SEP prior" and "SEP bound"
  rows as on rellib-r23. The far-start separated fits still warn
  (`nlpole-short-sepcert-after.log`, flatfar seeds 1, 3, 4).
- F2, addressed per decision (a). `nlpole-short-rerun-outlier.log`:
  outliers of 40 and 75 sd warn `frmtmb_nl_pole_carried` (3 of 3 moved
  fits), 20 sd unchanged. `nlpole-short-rerun-heavy.log`: the 6 changed
  t2 fits warn; the other 34 rows have no warning and no message.
- F3, fixed. `nlpole-short-rerun-binnear.log`: binomial 5 and bernoulli
  2 and 5 warn `frmtmb_nl_pole_wall`; the 7 rows with a maximum are
  unchanged and silent.
- F4, filed, not fixed: I agree. I built no case either (180 gaussian
  fits in the review, 0 TRUE).
- F5, not changed: I accept the reasoning, with the bound in (4) below.
- F6, fixed. `nlpole-short-rerun-code1.log`: dense seeds 1, 2, 4 (code
  1) now say `frmtmb_converged_at_max` (a Newton step gains 2.57e-14,
  2.74e-14, 7.03e-15); seed 5 (code 0) does not.
- F7, fixed: test "a body spelled a / (x + b)^2 has its poles read".
- F8, fixed: the `nl_starts` text gives the cap, the remedy and the
  outlier case. It says the carried warning is for "an outlying row";
  per finding 1 below it also fires on gap fits with no outlier.

## Findings

### 1. MEDIUM: the carried warning fires on true pole models

`nlpole-short-carried.R` (logs `-a` to `-d`). "pole" designs are drawn
from a pole model whose pole is the truth; "row" designs are pole-free
plus one outlying row. The shares are recomputed from the two fits that
`nl_pole_carried()` is given (traced).

| design | truth | fits | kept | warned |
|---|---|---|---|---|
| loose60 (the nlband loose-hole test design, noise seeds 501 to 530) | pole | 30 | 21 | 19 |
| poisson log, `a / (x + b)`, mu = exp(0.1 / (x - 2)), n 200 | pole | 15 | 12 | 11 |
| dense n 15, sd 1 | pole | 15 | 8 | 3 |
| dense n 20, sd 1 | pole | 15 | 8 | 1 |
| dense n 15, 20, 30, sd 0.2; n 30, sd 1 | pole | 60 | 51 | 0 |
| two clusters around the pole, n 60 | pole | 15 | 15 | 0 |
| student, dense n 100, t3 noise | pole | 15 | 15 | 0 |
| binomial band, 20 trials | pole | 15 | 15 | 0 |
| poisson `c + a / (x + b)`, one count of 60 | row | 10 | 10 | 10 |
| student `c + a / (x + b)`, one 40 sd row | row | 10 | 0 | 0 |

No miss was seen: every kept one-row fit warns. The false warnings have
two causes:

- No scale parameter. Under Poisson the rows beside a true pole have
  huge counts that no smooth fit reaches, so they carry the gain: top
  row 0.41 to 0.84. Under the gaussian outlier, the share is spread by
  the fall of sigma, which is what the 1/3 was tuned on.
- A gain at the level of noise. In loose60 the gain is 0.027 to 8.5,
  and some rows lose, so the top row's share is 0.19 to 26.8: the
  statistic has no meaning there. On 13 of the 19 warned fits the top
  row is 6.6 to 16.7 median gaps from the pole, so "the maximum puts
  the pole of the body beside that row to fit it" is false.

The nlband test "a hole fit is kept where the data place its pole
loosely" asserts a warning that is not right. Its data come from the
pole model. Its pole sits in the hole, 11.3 median gaps from the warned
row (seed 513, `-a` log). The standard error of b is 0.29, so the fit is
not a spike.

Fix: decide "carried" by refitting without the top one or two rows
(from both fits), and warn only if the kept fit then no longer beats the
other by more than `nl_probe_gain()`. As a cheap guard, also require the
top row to be one of the two rows whose walls bound the pole's gap. Then
the loose-hole test asserts no warning.

### 2. MEDIUM: the two-point certificate is false under a Cauchy prior

`nlpole-short-sepcert.R`: separated bernoulli band data with
`cauchy(0, 1)` on a, seed 4 (`set.seed(804)`). The fit stops at code 1.
The penalized objective along a, at 1, 2, 10, 100, 1000 and 1e4 times
the estimate, is 18.90, 9.31, 7.96, 12.56, 17.16, 21.77. Both sampled
points are below the end, but the ray has a minimum near 10 times the
estimate and rises without end beyond it, so the penalized fit has a
maximum. After: `frmtmb_separation`, with no standard error. Before:
`frmtmb_conv_code` + `frmtmb_conv_gradient`, the true verdict.

It happened on 1 of 16 prior fits (`cauchy(0, 1)` 1 of 4,
`cauchy(0, 5)` 0 of 4, `student_t(3, 0, 2.5)` 0 of 8). A bound between
2x and 1000x (`ub = 100`, `ub = 1e4`) gave no false certificate. It also
gave no missed one, since there the prior makes the objective rise at
2x.

Fix: also require the objective at 1000x to be no worse than at 2x
(seed 4: 17.16 against 9.31, so no certificate), or require it to be
non-increasing over 2, 10, 100 and 1000x. Add seed 804 as a test.

### 3. LOW: a level-both end, the refit and `nl_hole_se()`

I did not build a silent wrong case. An end level toward both walls to
`up_tol` has a cut curvature H with H (d/2)^2 / 2 < 1e-10 |f0| (d is
the distance to the wall). The inverse Hessian's diagonal is at least
1 / H_jj, so the standard error is at least d / sqrt(8e-10 |f0|).
`nl_hole_se()` therefore refuses the end unless |f0| is above
1.25e9 (d / span)^2. On band data (d / span about 0.1) that bound is
about 1e7, so the refusal is a proof there. In a dense gap (d / span
about 0.002) the bound is about 5e3, a size a large fit can reach; I did
not test it. Only an end the certificate or the warnings miss in that
range could be silent.

### 4. Answers to (5): `frmtmb_converged_at_max`

It is passed on only through `check_convergence()`'s code-8 test on the
refit: a Newton gain within `conv_at_max_tol`, no other verdict, and
every standard error finite. It is said only when that refit is the fit
returned (`say(pe$held)`). It is not passed on from a caller's start.
The checks I ran agree: dense 1, 2 and 4 only, each at code 1 with a
gain of 1e-14; no fit at code 0 got it.
