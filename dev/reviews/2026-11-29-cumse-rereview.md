# Re-review of lane cumse, fix round 2 (option (a)), 2026-11-29

Scope: `se_axis_remeasure()` and its four constants, the wrapper
`cov_from_hessian()` over `cov_from_hessian0()`, the `se_tier3()`
empty-row floor, and the `par_est_se()` muffle. Lane build `wt-cumse-lib`
(built 2026-11-24 12:32 UTC; `R/se-check.R` last edited 07:32 local, so
the build is current), read only; base `rellib-r23`. The restored user
library loaded on every run. Scripts and logs `dev/reviews/cumse-rr-*`
(logs gitignored). My earlier scripts (`cumse-short-*`) were rerun with
their logs named `cumse-rr-*`. At most two R processes, every probe
below 1 GB, no watcher loop.

Verdict: **SHIP.** S1 and the earlier HIGH (draws k = 2 and 7) are
fixed against my RTMB reference. The rule changed no covariance on 10
fits of my choice (bit for bit) or on my flat cases, and I found no
silent wrong value. The rule's three blind spots (R1 to R3) leave a
weakly curved threshold lost, with NaN and a warning: the round-1
behavior, better than base, not a regression. File them.

## (1) S1 and the earlier HIGH

`cumse-short-cum7.R lane 1:2` (`cumse-rr-cum7-lane.txt`) and
`cumse-short-cum7.R lane 1 "c(2,7)"` (`cumse-rr-ulp-lane.txt`), against
the RTMB REML marginal reference:

| case | lost | coef pkg/marg | fitted max rel | Vf max rel |
|---|---|---|---|---|
| seed 1 | none | 1.001 | 3.858e-04 | 2.655e-03 |
| seed 2 | none | 0.9999 to 1.0000 | 4.023e-05 | 1.085e-04 |
| seed 1, k = 2 | none | 1.003 | 6.435e-04 | 5.380e-03 |
| seed 1, k = 7 | none | 0.9988 | 2.956e-04 | 2.570e-03 |

The short check had NaN for seeds 1 and 2 (S1). Base and round 1 had
k = 2 at 0.15 to 0.22 and k = 7 at 0.044 to 0.17 of the marginal, with
fitted() 0.135 and 0.139 off. conditional_effects(): 0 of 300 NaN now;
the finite rows are as in the short check (`RESULT-d`).

## (2) The trigger

The noise estimate is the largest off-diagonal asymmetry in the row. My
test case was a cumulative REML of x..x^7, no intercept, x in [1, 2],
with K categories and optionally `(1 | g)`. Script
`cumse-rr-small.R <arm> <K> <group> <seeds> <ks>`, against an RTMB
reference (`cumse-rr-small-*.txt`). Diagnosis by `cumse-rr-why.R`.

- **R1 (MEDIUM): one outer parameter, no noise estimate.**
  - Case: K = 2 without a group term. The only outer parameter is the
    threshold, so `E` is 1 x 1 and equals 0; `ne > 0` fails and the rule
    never asks.
  - Result: tau_raw_1 is lost "flat" on 32 of 32 draws (seeds 1 to 5,
    k = 0 to 3 or 0 to 9), with coefficients NaN.
  - Reference outer curvature: 1.32e-9 to 1.65e-9, so the true SEs are
    finite.
  - Base gives the round-0 F1 values there, 5e-5 to 0.30 of the marginal
    (`cumse-rr-small-base-K2g0.txt`). The lane's NaN with a warning is
    better than base, but the rule does not reach this case.
  - The same blindness applies wherever `E` is NULL: sdr_rescue_hessian()
    passes `E` only when its `H` is the cached one (`same`).
- **R2 (MEDIUM): `se_axis_rel` reads small-scale Hessians as rough.**
  - Case: K = 2 with `(1 | g)`, seed 2. The largest diagonal is theta's,
    2.77e-2, so a threshold row with noise 5.1e-8 is 1.8e-6 of it, above
    1e-6. It is not asked although its diagonal is 3 times its noise
    (`cumse-rr-why-K2g1-s2k1.txt`).
  - Over the 20 ulp draws: 12 lost "flat" with NaN coefficients; 8 asked
    and measured, within 0.05 percent of the marginal. So the verdict is
    decided by rounding. I diagnosed only k = 1. k = 8 is a diagonal 161
    times its noise, which se_axis_mult does not ask, so not every loss
    is this gate's.
  - Base loses all of these draws with held SEs at 0.087 to 0.22 of the
    marginal.
  - The gate should measure precision relative to the row's own scale,
    or to the noise of the other rows, not relative to the largest
    diagonal.
- **R3 (MEDIUM): the whole-vector check rejects a good measurement.**
  - Case: K = 3 without a group term, seed 3. The diagonal measurement is
    excellent: w_i against the objective -3.1e-05, half step 9.8e-05.
  - But the cross term -1.787e-8 reads -1.808e-8 at the half step, which
    gives max(abs(w - w2)) / max(abs(w)) = 0.0116, above 0.01, so the row
    is left. Here the cross term is the largest entry of w.
  - tau_raw_1 is lost on 4 of 4 draws. Base is held at 0.15 to 0.45.
  - Fix: judge each cross term against its own scale (for example
    sqrt(H_ii H_jj)), or keep the measured diagonal and the old cross
    term when only a cross term disagrees.
- **Can a truly flat row be misread? Not found.** Every flat case reads
  NA and prints the same lines as in the short check, digit for digit:
  - gaussian sd at 0 with x..x^5;
  - cumulative sd at 0;
  - 4915;
  - cumulative x..x^5 nonfinite;
  - correlation at its bound;
  - the aliased two-term design.

  Logs: `cumse-rr-flat-lane-*.txt`, `cumse-rr-alias-lane.txt`.
- **Can a truly curved row be misread? Only as lost.** In R1 to R3, a
  true curvature of 1.3e-9 to 1.9e-9 is lost with a warning; it is never
  given a wrong finite value. Of 72 lane draws in this section, every one
  either was measured (pkg/marg 0.998 to 1.001) or lost the threshold
  with NaN and a warning. None kept a curvature that was only noise.

## (3) The measurement: can it take a secant?

On a real likelihood: no. The checks bound a secant whose curvature
changes monotonically in the step. `cumse-rr-secant.R` runs
se_axis_remeasure() itself on a mock fit:

- With `C x^2 / 2 + D x^4` and D = 1e-17 to 1e-14, every measurement is
  rejected.
- **R4 (LOW): a non-monotone curvature can pass.** With
  `C x^2 / 2 - A (1 - cos(kappa x))`, where the probe's step 4096 and half
  step 2048 land on whole periods, every check passes. The rule then
  returns 3e-9 where the curvature at the estimate is 1.5e-9, a factor of
  2.
  - The checks prove that the curvature at step s and at s/2 agree. They
    do not prove that either is the curvature at the estimate.
  - With steps up to 4096 along a weak direction, the probe reads the
    objective far from the mode.
  - I could not build this on a real model. The lane's 43.45 read as
    36.93 needed a well-curved row, which the `se_axis_rel` and diagonal
    gates now keep out.
  - Note it in the function's comment.

## (4) Ten fits of my own choice

`cumse-rr-ident.R <base|lane>`, then `cmp` (`cumse-rr-ident-cmp.txt`).
The fits were:

- gaussian ML and REML with `(1 | g)`;
- poisson `(1 | g)`;
- bernoulli `(1 + x | g)` (correlation lost at its bound);
- gaussian REML on data with no group effect;
- cumulative REML;
- negbinomial;
- Gamma(log) REML;
- REML x..x^5 raw polynomial;
- gaussian REML `(1 + x | g)`.

On every fit, cov.fixed, vcov(full = TRUE) and vcov() are `identical()`
to base, maximum relative difference 0. The rule changed no Hessian
(hook count 0 on all ten). Fit plus sdr_of() time, base against lane:
0.89/0.92, 0.11/0.12, 0.04/0.06, 0.36/0.36, 0.07/0.04, 0.16/0.17,
0.16/0.14, 0.08/0.08, 0.09/0.09, 0.06/0.08 s.

## (5) The muffled "NaNs produced"

`cumse-rr-muffle.R 1` (`cumse-rr-muffle.txt`): on the F1 design, where
the rule measures and nothing is lost, sdreport()'s own SEs have 6 of 7
`beta` entries NaN (2 "NaNs produced"). par_se_beta_joint() replaces
them, and summary() shows 0 NaN.

- **R5 (LOW): the muffle can hide a NaN that stays.** The muffle keys on
  `cov_fixed_prop`, not on whether the NaN is then replaced.
  par_se_beta_joint() replaces `beta` only where joint_cov_held() holds,
  that is, only where get_joint_cov() repaired. Where joint_cov_repair()
  returns NULL (a natural `Qrr` that does not invert, or a size
  mismatch), a NaN coefficient SE would show in summary() with no
  warning and nothing lost. I could not construct it.
  - Fix: after par_se_beta_joint(), warn once if any shown SE is NaN
    while nothing is lost.
- **R6 (LOW): diagnose() contradicts the SEs.** On the same fit,
  diagnose() prints "Hessian positive definite: FALSE" (sdreport()'s
  `pdHess` of the Hessian before the measurement), beside finite SEs and
  no warning. It should say that the row was measured again, or report
  the measured Hessian.

## (6) Cost where the rule reads flat

`cumse-rr-ask.R` (`cumse-rr-ask*.txt`) times se_axis_remeasure() on the
fit-time Hessian with an evaluation counter. On the gaussian REML x..x^5
fit with the sd at 0 the theta row is asked (diagonal 14 to 39 times its
noise) and reads not quadratic:

| fit | objective evaluations | seconds |
|---|---|---|
| n = 300, 30 groups (seeds 1, 2) | 9 | 0.00 and 0.02 |
| n = 30000, 3000 groups | 9 | 0.23 (one evaluation 0.02 s) |

The x-only and negatively correlated designs (n up to 40000) are not
asked: the row resolves (diagonal 470 to 1300 times its noise). The
cost is 9 inner solves per asked row that reads flat, small beside the
2 x np gradients of the Hessian itself. Nothing else measured was
slower (section 4). The lane's 0.84 s to 5.04 s in test-se-reparam-reml.R
comes from its 20 measured rows.

## Findings

| # | severity | finding | recommendation |
|---|---|---|---|
| R1 | MEDIUM | With one outer parameter (or `E` NULL) the rule cannot ask: 32 of 32 draws lose a curvature of about 1.5e-9 | A noise estimate that does not need an off-diagonal, for example the difference of two steps; file |
| R2 | MEDIUM | `se_axis_rel` against the largest diagonal skips a row of a small-scale Hessian: 12 of 20 draws lost, decided by rounding | Gate on the row's own scale or the other rows' noise; file |
| R3 | MEDIUM | The whole-vector agreement rejects a good diagonal because of a 1.2 percent cross term: 4 of 4 draws lost | Judge cross terms on their own scale; file |
| R4 | LOW | The checks prove agreement of secants at s and s/2, not with the curvature at the estimate (mock: factor 2) | Document |
| R5 | LOW | The muffle keys on `cov_fixed_prop`, not on the NaN being replaced | Warn if a shown SE is still NaN with nothing lost |
| R6 | LOW | diagnose() prints "Hessian positive definite: FALSE" on a fit the rule repaired | Report the measured Hessian or say it was measured |

R1 to R3 are refusals with a warning, the same as round 1 and better
than base (finite SEs 0.05 to 0.45 of the marginal there). None blocks.
