# Short check of lane cumse, fix round 1, 2026-11-24

Scope: the "Fix round 1" section of `dev/cumse-findings.md` and its code
(joint_cov_lift(), jc_coef_lost(), joint_cov_marginal(), fd_null_exact(),
the jcs_psd_factor() condition switch, the scaled solve in jcs_fd_root()).
Lane build `wt-cumse-lib` (built 2026-11-24 06:37 UTC, after the last
source edit); base `rellib-r23`. Scripts and logs `dev/reviews/cumse-short-*`
(logs gitignored); the review's own scripts were rerun on this build with
their logs named `cumse-short-*`. At most two R processes; no watcher loop.

Verdict: **SHIP**. F1, F2 and F3 are fixed against my own references.
joint_cov_marginal() reproduces the RTMB reference and does not fire on
any truly flat direction I built. What is left is over-refusal (NaN with a
warning where the reference is finite), which the lane already put to the
user, and pre-existing items.

## 1. The review's findings

### F1: fixed

`cumse-short-cum7.R lane 1:2` (`cumse-short-cum7-lane.txt`), against the
RTMB REML reference of the review:

| seed | summary() x1..x7 | ref marginal x1, x7 |
|---|---|---|
| 1 | NaN 7 of 7 | 134939.7, 1872.8 |
| 2 | NaN 7 of 7 | 120178.1, 1731.1 |

Round 0 gave 0.024 to 0.168 of the marginal, finite. hypothesis() and
fixef() of seed 1 (`cumse-short-cum7d-lane.txt`): x1 and x7 NaN, with
"2 of 2 hypotheses move along a direction the fit does not determine (a
parameter without a standard error: tau_raw_1)". No finite, too-small
coefficient SE is left on this design.

### F2: fixed

Same logs, fitted() in-sample against the reference's marginal SE:

| seed | NaN | max rel | median rel | > 1e-3 |
|---|---|---|---|---|
| 1 | 0 of 900 | 3.858e-04 | 3.296e-05 | 0 |
| 2 | 0 of 900 | 4.760e-05 | 6.617e-06 | 0 |

Round 0: NaN in 900 of 900. Base (`cumse-short-cum7-base.txt`): max rel
1.048e+04 and 1.565e+03.

### F3: fixed

`cumse-review-qrsolve.R lane <0|3|8>`, one setting per process
(`cumse-short-qrsolve-lane-s{0,3,8}.txt`); the round-0 numbers are the
review's:

| log-scale sd | J scale | round 0 max rel err; Vrest < 0 | fix round 1 max rel err; Vrest < 0 |
|---|---|---|---|
| 8 | 1 | 4.04e+12; 10 | 5.12e-13; 0 |
| 8 | 1e2 | 3.68e+12; 14 | 5.82e-10; 0 |
| 8 | 1e4 | 3.81e+17; 26 | 1.14e-05; 0 |
| 3 | 1e4 | 3.82e+03; 5 | 1.24e-05; 0 |
| 0 | 1e4 | 2.1e-05; 0 | 7.63e-06; 0 |

No draw stops and no draw is negative.

## 2. joint_cov_marginal()

Right where it fires (`cumse-short-cum7-lane.txt`). Against the RTMB
outer Hessian `he` and its inverse, in the package's order (theta_1,
tau_raw_1, tau_raw_2):

| seed | U | curvature, pkg vs ref u'Hu | W = H U, pkg | W, ref | max abs(Vf pkg / Vf ref - 1) |
|---|---|---|---|---|---|
| 1 | (0, 1, 0) | 1.3069e-09 vs 1.3101e-09 | 6.3944e-07 1.3066e-09 3.3058e-06 | 6.3960e-07 1.3101e-09 3.3057e-06 | 2.655e-03 |
| 2 | (0, -5323, 0) | 0.047469 vs 0.047465 | 4.3736e-03 -8.9175e-06 -1.6222e-02 | 4.3737e-03 -8.9173e-06 -1.6223e-02 | 5.014e-05 |

The fit-time Hessian's column along U at seed 1 was 3.6432e-07,
-3.7549e-07, 3.3150e-06: the lane's reason for re-measuring W holds.

Does not fire on a truly flat direction (`cumse-short-flat.R lane <case>`,
`cumse-short-flat-lane-*.txt`; "change" is max abs(Vf_marginal -
cov_fixed_prop) over the largest variance). In every case se_obj_curv()
returns NA, the change is 0, and the SEs are unchanged from round 0:

| case | lost | change | fitted max rel | summary rel | reference |
|---|---|---|---|---|---|
| gaussian sd 0, x (g1, seeds 1, 4) | theta_1 boundary | 0 | 6.9e-08, 1.8e-07 | 7.7e-08, 4.0e-10 | lm() |
| gaussian sd 0, x..x^5 (g5, seeds 1, 2) | theta_1 boundary | 0 | 3.1e-08, 1.2e-08 | 2.0e-10, 3.0e-10 | lm() |
| cumulative sd 0, x (c1, seeds 1, 3, 4) | theta_1 boundary | 0 | 7.2e-08 to 1.5e-07 | at most 1.0e-09 | RTMB, no group |
| 4915, seed 2 | theta_1 nonfinite | 0 | 1.822e-05 | 4.813e-05 | RTMB, no group |
| cumulative x..x^5, seed 3 | theta_1 nonfinite | 0 | 3.503e-05 | 8.84e-05 | RTMB, no group |
| `(1 + x1 \| g)`, correlation at its bound (the lane's test design, seed 2) | theta_3 boundary | 0 | 9.496e-03 | 9.384e-03 | ML fit (also loses theta_3) |

The last row's 0.9 percent is REML against ML, not an error.

A curved flat ridge (`cumse-short-alias.R`): `y ~ x + (1 | g) + (1 | g2)`,
with g2 a relabeled copy of g, so only sd_g^2 + sd_g2^2 is identified.
At seed 2 it loses theta_1 and theta_2 "flat". se_obj_curv() is NA (a
straight step off the ridge rises at fourth order, outside the
quadratic window [3, 5.5]), so the marginal does not fire (change 0). The
quadratic test is what protects these cases; I found no flat direction
that passes it.

## 3. The boundary rule (a boundary component is held, not lifted)

No defect. Where a boundary column has J at all (whitened fits), it moves
the coefficients by 4e-09 to 6e-09 of their SE per unit (g5 seed 1, and
the correlation case), and by 2e-12 to 6e-11 at g5 seed 2. Held, the
coefficients agree with lm() to 3e-10 (g5), with the RTMB reference to
1e-09 (c1), and with the ML fit, which holds the same component, to 0.9
percent (correlation case). A coefficient that moves with a held boundary
direction by a non-negligible amount did not occur. Analytically, at a
variance component's boundary the mode's derivative along it vanishes in
the package's parameterization (O(sd^2) for a log sd).

## 4. The lane's pre-existing HIGH (ulp draws k = 2, 7 of seed 1)

Confirmed pre-existing and unchanged (`cumse-short-cum7.R <arm> 1
"c(2,7)"`, `cumse-short-ulp-{base,lane}.txt`): nothing lost on either arm,
identical outputs:

| k | summary pkg/marg | fitted max rel | tau_raw_1 variance pkg vs ref |
|---|---|---|---|
| 2 | 0.1503 to 0.2186 | 1.354e-01 | 1.67768e+07 vs 7.61405e+08 |
| 7 | 0.04374 to 0.16563 | 1.393e-01 | 1.02381e+06 vs 7.67112e+08 |

Base and lane print the same digits. The cause is the fit-time check,
which keeps a direction whose Hessian curvature is noise. The lane's
change does not touch it and does not make it worse. joint_cov_marginal()
runs only on lost directions, so it does not reach these draws.

## 5. conditional_effects(): 59 of 300 se__ NaN

Over-refusal, and harmless. At seed 1 the 59 NaN rows have estimate__
between 1.7e-320 and 1, and reference SE 0 to 3.0e-10 (seed 2: 2 NaN
rows, estimate 1, reference SE 8.6e-10 to 1.6e-9). These are saturated
probabilities, which conditional_effects() reaches because it moves x1
with x2..x7 held at their means, off the data. A finite answer is about
0; the warning names tau_raw_1. The finite rows agree where the SE means
anything. With reference SE above 1e-3: 3 rows within 0.48 percent at
seed 1, 15 rows within 3.6 percent at seed 2. The worst relative errors,
5.9 and 7.3 percent, sit on rows with SE near 1e-7, where they are
difference noise.

## Findings

- S1 (MEDIUM, open user question, not a blocker). On the F1 fits the
  package now holds the marginal variance along the lost threshold, to
  2.7e-3 of the reference, and fitted() reads it. Yet the coefficients
  (reference marginal SE 134940 for x1), tau_raw_1 itself, and saturated
  conditional_effects() rows are NaN, and the fit's warning still says
  tau_raw_1 has no standard error. That is internally inconsistent; it
  refuses rather than giving a silent wrong value. The lane's proposal
  (let the check confirm a lost direction by the objective) resolves it;
  I agree with it.
- S2 (LOW, pre-existing). On the aliased design at seed 2, fitted
  through one of the two aliased terms (re_formula = ~ (1 | g)) gives a
  finite 0.31 on base and lane alike, for a split the data do not
  identify. The lift leaves group-effect rows held by design. File it.
- S3 (LOW). fixef() printed NaN without its own warning in
  `cumse-short-cum7d-lane.txt`, after hypothesis() had warned in the same
  session. This is probably the once-per-fit vcov() warning; if fixef()
  is meant to warn on its own, check that.
