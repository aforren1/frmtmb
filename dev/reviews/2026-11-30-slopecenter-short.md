# Short check of lane slopecenter: fix round 4

Reviewer: short check, 2026-11-30. Lane build `r4`
(`C:/Users/adf44/source/r/wt-slopecenter-lib`, installed 12:02:58, after
the last source edit at 11:59:46). Base: rellib-r23. Script
`dev/reviews/slopecenter-rr4-short.R` (parts `mfx`, `sand`, `reml`,
`cmp`) and `slopecenter-rr3-cost.R`; logs `dev/reviews/slopecenter-rr4-*`.
Each Rscript ran alone in its own shell command, with at most two of
mine at once. No git operations.

## Verdict: SHIP

G1 to G3 hold on my checks. The marginaleffects change shows the
centered names in `get_coef()` only; that is a documented BREAKING
change, and every other output keeps its names. The results match the
twin to within 1e-5 at every spread and beat 0.84.0 where 0.84.0 was
accurate. Fits without centering are `identical()` to 0.84.0. Route (b)
under REML and profile reports the user's objective exactly, with no
silent loss. The cost claim is confirmed.

## 1. marginaleffects (`slopecenter-rr4-mfx-{after,before}.log`)

Fits `y ~ x + (1 + x | g)`, seed 11, x = 2000 + 3 z, 2000 + 1 z,
40 + 10 z (age) and 2000 + 0.1 z. SEs are compared with the twin on the
standardized column, with slopes scaled by sd(x).

**Names.**
- `get_coef()` on a centered fit gives `centered.(Intercept)`,
  `centered.x`, `centered.sigma_(Intercept)`,
  `centered.b.1 + x | g.1.(Intercept)` and so on. This is the BREAKING
  NEWS item.
- Every other output keeps 0.84.0's labels:
  - `hypotheses(fit)` terms (`conditional_(Intercept)`,
    `conditional_x`, ...);
  - `avg_comparisons()` and `avg_slopes()` terms (`x`);
  - positional `hypotheses(fit, "b2 = 0")`.
- `hypotheses(fit, "x = 0")` and `predictions(vcov = vcov(fit))` (a
  2 x 2 matrix) fail identically on 0.84.0 and on the twin. Those are my
  calls' errors (label and size), not the lane's.
- I did not test a user matrix of the right size, or the values of
  `inferences()`: it ran on both builds, but my script did not read its
  SE column.

**Values.** SE against the twin:

| Call | Lane, every spread | 0.84.0 at s = 3 | 0.84.0 at s = 1 |
|---|---|---|---|
| `avg_comparisons(x = 1)` | 1.0e-9 to 1.7e-8 | 8.5e-6 | 2.4e-4 |
| `avg_slopes()` | 5.9e-6 to 9.3e-6 | 1.7e-4 | 2.9e-3 |
| `hypotheses("b2 = 0")` | 1.2e-9 to 6.2e-9 | 9.2e-6 | 1.2e-4 |

There were no NaN results. The only warning is marginaleffects' own
note on the order of estimates.

**No centering, no change.** On x = z (no `outer_re_basis()`),
`get_coef()`, `get_vcov()`, in-sample `predictions()`, `avg_slopes()`
and `hypotheses("b2 = 0")` are `identical()` to 0.84.0
(`slopecenter-rr4-cmp.log`).

## 2. Route (b) under REML and profile (`slopecenter-rr4-reml-after2.log`)

Designs: a year at s = 1 and 0.1; a slope sd near 0 and a correlation
near 1 in centered coordinates, where the pre-fit is unsound; and a
plain x = s z as the uncentered reference. Seed 3, 24 groups.

**Year (route (b) taken).**
- Fitted values within 2.5e-9 to 2.0e-6 of the twin, fitted SEs within
  4e-12, no warning.
- The reported log-likelihood equals the plain fit's on the same data to
  every printed digit, under both REML and profile. The affine change
  has determinant 1, so the two are the same criterion.
- Under REML, `logLik()` equals `-fn(par)` exactly.
- Under profile, the gap is 6.5e-9 and 6.1e-7. That is the user tape's
  noise beside the pre-fit's exact objective.

**Every row.** `AIC()` equals 2k - 2 logLik exactly. `anova()` works
under profile, and under REML it refuses, as 0.84.0 does for different
fixed effects (my second model drops x).

**Sd near 0 and correlation near 1.** Route (b) is not taken. Every fit
warns "false convergence (8)", the twin stops at a boundary, and
`fitted()` adds its warning on 5 of the 8. Not silent. The twin is
itself at a boundary there, so a changed optimum cannot be judged from
it.

## 3. cluster_scores_at() (`slopecenter-rr4-cmp.log`)

`vcov_cluster(fit, ~ g)` and `vcov_cluster(fit, ~ g, full = TRUE)` on
three non-centered fits (x = z at seeds 11 and 12; x = 5 + 3 z, ratio
below 2) are `identical()` to 0.84.0. `sandwich::sandwich(fit)` fails
the same way on both builds, so the results are identical.

## 4. Cost (`slopecenter-rr4-cost-after.log` against `-rr3-cost-before.log`)

Median of 3 runs, other lanes' sessions on the machine:

| Case | 0.84.0 | Lane |
|---|---|---|
| First `fitted()`, 6000 rows | 2.80 to 3.27 s | 0.59 to 0.61 s |
| Total, 6000 rows | 3.6 to 4.1 s | 1.2 to 1.5 s |
| `autoscale = FALSE`, year at n = 300, `frm()` | 0.11 s | 0.35 s |
| `autoscale = FALSE`, year at n = 6000, `frm()` | 0.79 s | 0.81 s |

The lane's 6000-row figure holds. The `autoscale = FALSE` cost is a
fixed cost of taping the centered model, about 0.24 s here, and does
not grow with the data. It buys the outer Hessian in centered
coordinates: on item 5074's year design, 0.84.0's sd SEs were 19
percent low and its correlation SE NaN, and fix round 3 measured 1.6e-2
on an `autoscale = FALSE` fit at s = 1 with the user tape's Hessian. It is the honest price of correct
SEs, and NEWS states it.

## Not checked

- A user vcov matrix of the right size.
- `inferences()` values.
- The three-order session runs, which the lane is running now.
