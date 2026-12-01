# Short check of lane quadanchor, fix round 1, 2026-11-29

This is a check of the "Fix round 1" section of
`dev/quadanchor-findings.md` and of the changed code in `R/fit.R` and
`R/families.R`, against the review `2026-11-24-quadanchor.md`.

- New scripts are `dev/reviews/quadanchor-short-*`. Their logs are in
  `dev/reviews/quadanchor-short-log/`, and file copies are in
  `dev/reviews/quadanchor-short-files/`.
- I reused two review scripts unchanged: `quadanchor-review-repro.R`
  and `quadanchor-review-exactB.R`. Their output went to the short log
  directory.
- All runs used the reference BLAS and the lane library read-only.
  OpenBLAS figures come from the lane's `sw-fr4-0.3.*` logs.

## Verdict: FIX

The fix round does what it claims on its own terms:

- No fit is silent and short.
- The pnorm tails are right.
- score() is memoized and does not leak.

The same round makes SYMSMALL fits much worse in value. Every such fit
warns, but a pulled-back point now often sits off the profile, and
quad_settle() cannot leave it (finding 1).

## Findings

### 1. MEDIUM. Stage 3 of the pullback keeps points far below the profile

The supremum is the half-normal limit: -85.13571698 for SYMSMALL and
-74.54871708 for WEAK (review, `profile-*.txt`). The table below
compares the shortfall from it, over 63 fits per case (three BLAS
builds), in the lane's `sw-final-*` logs (the build I reviewed) and
`sw-fr4-*` logs:

| | Median | 75th percentile | Max | More than 0.03 below |
|---|---|---|---|---|
| SYMSMALL, reviewed build | 0.0032 | 0.0135 | 0.0566 | 12 of 63 |
| SYMSMALL, fix round | 0.0276 | 0.0563 | 0.2908 | 31 of 63 |
| WEAK, reviewed build | 0.0009 | 0.0051 | 0.0318 | 7 of 63 |
| WEAK, fix round | 0.0014 | 0.0059 | 0.0328 | 10 of 63 |

Every one of these fits now warns.

My own refit confirms this (`quadanchor-short-log/repro-k156.txt` and
`exact-k156.txt`, exact method B):

| SYMSMALL, reference BLAS | Fix round | Reviewed build |
|---|---|---|
| k = 6 | -85.42670, 0.291 below | 0.0017 below, silent |
| k = 5 | -85.27259, 0.137 below | 0.056 below |
| k = 1 | -85.16352, 0.028 below | 0.0024 below, silent |

**Cause.** For k = 5 and k = 6 the kept point is a stage-3 point: the
pullback's returned `f` (86.96166, 86.05417) is the frozen objective of
the best point on the run, alpha 2.4 for k = 5. A stage-3 point lies
on the straight segment between two points of the run, so every
parameter is interpolated, not alpha alone. The other parameters are
then off the profile, and quad_settle() rejects every step from there:
one round, gain 0, rule gradient 5.6 and 8.1. The fit keeps the point
with code 1 and four warnings.

**Fix.** Before quad_settle() runs, re-optimize the other parameters
with alpha held at the kept point's value, on a rule taped there.
Alternatively, let quad_settle()'s rejected-step retry box only the
coordinate that ran off. The gain available this way was measured at
1.15e-2 and 1.08e-2 on the finite-design draws below (`cond_gain`),
and at 0.056 on the stall's own alpha ray. The lane's "short" column
shows the growth (max 0.2908), but its text does not mention it.

### 2. LOW. The run-off warning is true wherever I could check it

- **SYMSMALL and WEAK.** All 126 fits warn `frmtmb_quad_runoff`, and
  the exact profile rises monotonically to the limit, so the warning
  is true on each. ALPHAX accounts for 27 of its 63 fits warning; I
  did not check those, because ALPHAX has two alpha coefficients and
  no profile.
- **Designs with true alpha 4 and 8** (`quadanchor-short-finite.R`,
  logs `finite-a4.txt` and `finite-a8.txt`, 12 fits started at the
  stall):
  - 3 fits warn run-off. On each, the exact maximum at the limit lies
    above the estimate, by 2.2e-3 to 1.2e-2, so the warning is true.
  - The 9 fits that end at a finite alpha (2.4 to 29.9) give no
    warning at all. So I found 0 false warnings.
  - Caveat: none of those 9 reached the rule's escape (`pulled 0`). A
    fit that is pulled back and then reaches a finite maximum did not
    occur in 12 draws, so that case is not constructed.

### 3. No defect. A rule that reads low near the edge cannot be kept

A rule that reads the log-likelihood 9.7 too low gives a high score,
so it never wins the minimum. The risk is a rule that reads high.

- Bisection points are not candidates (checked in the code).
- In fr4, 1 of 126 SYMSMALL and WEAK fits reports a value above the
  supremum: WEAK under OpenBLAS, by 3.95e-4, and it warns.
- The largest reported-minus-exact difference is 0.039 (ALPHAX), and
  it warns.
- No fit is silent.

### 4. Agree: LOW for the "two rules agree" branch

The cases measured with non-stationary ends (SYMSMALL k = 12, WEAK
k = 3) are now run-off fits, and every such fit warns. The branch
still stops on a rule gradient above `grad_tol`. No case outside a
run-off was measured, so filing it rather than changing it is right.

### 5. LOW. Cost is bounded per restart but not in data size; cut the ALPHAX test to one rounding

**Bound.** Each run-off restart costs at most this many rule tapes:

- stage 1: floor(log2 n) + 2;
- stage 2: ceil(log2 of the gap between the two scanned points);
- stage 3: 6.

quad_settle() then adds at most 10 rounds plus rejections. That is a
fixed count, about 40 tapes per fit. Each tape's cost grows with the
data, and it has been measured only on 60 to 80 rows (1.26 s each).

**Measured.** The memoization works (`fr4-dup-k0.txt`,
`fr4-dup-k5.txt`): 2 to 3 repeated points per fit, 0.0 s spent on
them. Test files on base and lane (`tt-fr4-*`):

| Test file | Base | Lane |
|---|---|---|
| test-quad-escape-record.R | 12.3 s | 166.3 s |
| test-quad-anchor.R | 9.5 s (the file fails on base) | 67.1 s |
| test-quadrature-defects.R | 31.6 s | 43.2 s |

**Coverage risk.** The coverage job's measure step has a 105-minute
limit. Recent runs of the whole coverage job took 49 and 73 minutes,
and 106 minutes on b255350e (`gh run list`, read only). About 2.5
minutes more before covr instrumentation is a real risk.

**Fix.** Cut the ALPHAX test to one rounding, k = 9. That is the
rounding on which 0.83.0 failed under all three local builds, so it
pins the defect on every BLAS. Move k = 0 to the lane's dev script for
rounding perturbations (`dev/quadanchor-testulp.R`), or gate it behind
the opt-in scale tier.

### 6. Checked, fixed (review findings 2 to 6)

- **Review finding 2.** `stationary_escape` carries `pulled` and
  `kept_pulled`, and the warning follows `kept_pulled`. quad_settle()
  still replaces the pulled point's code, but the record and the
  warning now carry the signal.
- **Review finding 3** (`fr1b-pnorm.txt`):
  - At w = 1e200 the value is 0.
  - Below -1000 the value equals R's to the last digit, except a
    1.2e-16 relative difference at -1100 (-1e6 differs by 6.1e-5,
    the rounding of a value near -5e11).
  - The derivative matches the Mills ratio exactly.
  - At y = +Inf and y = -Inf the density is -Inf, as dskewnorm2()
    gives.
  - At w = +Inf and w = -Inf the function is NaN, and this is
    documented.
  - In the code, the new terms are exactly 0 inside the clamp:
    `1/cap^2 - 1/(0 - cap)^2` is 0, `q` is 0, and
    `e = w + 40 * 0 / 1`.
  - Inside the clamp the function is identical to RTMB: 10005 of
    10005 values and first derivatives, 2000 of 2000 second
    derivatives.
- **Review finding 4** (`fr2-sncmp.txt`): the change in fits with
  random effects is at the 1e-13 level, as the lane's NEWS now says.
- **Review finding 5.** The memoization holds (above), and there is
  still no leak (`fr4-leak-sym1.txt`, 8 of 8 identical).
- **Review finding 6.** Test 3 bounds the gap by `1e-4` of the
  escape's gain, a ratio.
- escape_pullback() keeps its state in an environment and no longer
  uses `<<-`.
- **Review finding 1 as claimed.** In fr4, no SYMSMALL or WEAK fit is
  more than 1e-3 below the supremum without a warning, under any of
  the three BLAS builds: 0 of 126.
