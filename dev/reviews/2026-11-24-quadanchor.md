# Review of lane quadanchor (round of 2026-11-22), 2026-11-24

Adversarial review of the uncommitted change in `frmtmb-wt-quadanchor`
(base 00c68f48). Scripts, logs and file copies are
`dev/reviews/quadanchor-review-*` (logs in
`dev/reviews/quadanchor-review-log/`, file copies and merge results in
`dev/reviews/quadanchor-review-files/`). All runs used the reference
BLAS. The OpenBLAS copies were not built: the build writes
`dev/ciharden-out/` and downloads OpenBLAS, both outside what this
review may write. Where an OpenBLAS number is quoted, it comes from the
lane's own logs (`dev/quadanchor-log/sw-final-0.3.*`).

## Verdict: FIX

The change does what it claims. Item 5259's inflated values are gone:
I reproduced them independently and checked them against an exact
reference written separately from the lane's. score() leaks no state,
the new warnings fire on no ordinary fit, and the merge is clean.
Nothing blocks the release. The fixes needed are small:

- Record the remaining silent ends below the supremum (finding 1).
- Fix the upper clamp's cancellation (finding 3).
- Narrow the bitwise claim (finding 4).

## Findings

### 1. MEDIUM. Silent ends below the supremum, two of them not stationary

The lane calls a fit "wrong" when its reported value is more than 1e-3
from the exact value at its own estimate. That test does not check
whether the estimate is a maximum.

**Evidence.** The exact profile over alpha (`quadanchor-review-exact.R
profile`, logs `profile-sym.txt` and `profile-weak.txt`) rises
monotonically at every alpha:

| Alpha | SYMSMALL | WEAK |
|---|---|---|
| 20 | -85.33755 | -74.77676 |
| 1e3 | -85.13812 | -74.55104 |
| 1e5 | -85.13582 | -74.54880 |
| half-normal limit | -85.13572 | -74.54872 |

There is no finite maximum, and the supremum is the half-normal limit.

Measured against that supremum, using the lane's own `sw-final` logs:

- SYMSMALL: 7, 4 and 4 of 21 fits (reference BLAS, OpenBLAS 0.3.32,
  OpenBLAS 0.3.26) end more than 1e-3 below it with code 0 and no
  warning. Alpha at these ends runs from 202 to 56720, and the worst is
  0.0117 below.
- WEAK: 5, 5 and 5 of 21 fits do the same, at most 0.0068 below.

I also maximized the exact likelihood over the four other parameters,
holding alpha fixed (`quadanchor-review-cond.R`, logs
`cond-sym.txt`, `cond-sym2.txt`, `cond-weak.txt`):

- 7 of the 9 silent ends checked are stationary in everything but
  alpha (gain at most 1.2e-5).
- SYMSMALL k = 12 (reference BLAS, alpha 56720) gains 1.81e-3 when the
  intercept moves by 0.011.
- WEAK k = 3 (reference BLAS, alpha 69220) gains 8.9e-4.

Both of these have code 0 and no warning. quad_settle() declared them
settled through its "two rules agree" branch. For k = 12 the rule's
gradient there is 9.1e-3 (settle record in `repro-lib-sym2.txt`),
which means the rule reads the right value near a wall but the wrong
gradient.

This is not a regression. Before the change, every fit reported 0.21
to 0.41 above the supremum.

**Fix.** Add a "short of the supremum" column to the 5259 table in the
findings. File a LOW or MEDIUM item for silent ends that are not
stationary at alpha above 5e4. It extends the lane's filed LOW item
"The rule where it tapes near a wall is off", which covers the value
error only.

### 2. LOW. quad_settle() erases the pullback's code and message

**Evidence.** All 14 lane fits I reran (k = 0..6, SYMSMALL and WEAK)
took a pullback. On 11 of them, a later round of quad_settle()
replaced the pullback's code 1 and its message with the round's own
result ("relative convergence (4)"). The `PULLBACK` and `msg` lines in
`repro-lib-{sym,weak}.txt` show this. After that, nothing in `opt`
says that a restart ran past where rules tape.

For two silent SYMSMALL ends, the user still sees the standard-error
check's `limit` verdict on alpha. vcov() prints "Boundary fit:
alpha_(Intercept) is at the end of its range" (`laplace.txt`,
`leak-sym1.txt`). WEAK k = 6 (alpha 1550, SE 28617) gets no verdict.

**Fix.** Record the number of pullbacks in `stationary_escape`, for
example `c(starts, gain, pulled)`, so that diagnose() and tests can
see it.

### 3. LOW. pnorm_log_tape()'s upper clamp fails for very large w

**Evidence** (`quadanchor-review-pnorm.R`, log `pnorm.txt`):

- For w above about 1e19, the expression `w - h` cancels: at w = 1e200
  the function returns log(0.5), where the correct value is 0.
- At w = +Inf and w = -Inf it returns NaN, where pnorm() gives 0 and
  -Inf.
- The family density at y = +Inf or y = -Inf is NaN, where
  dskewnorm2() gives -Inf.
- Below -1000, the continuation drops the 1/w^2 term, so its value is
  off by up to 1.0e-6 per row (-9.98e-7 at w = -1e4). Its first
  derivative is right to 2e-12 relative.

At -1000 the first derivative jumps by 5e-8 and the second by 5e-5.
This is RTMB's own derivative noise at -1000 (RTMB reads -0.99995
where the true value is -0.999999), not a bug in the lane's
continuation.

**Fix.** Evaluate pnorm at `e + 40 * h / (1 + h)` instead of `e`.
Inside the clamp h is exactly 0, so nothing changes there; above it,
the argument reads at least about 40, where the log is -0. Guard or
document non-finite w. Optionally, cancel the 1e-6 offset by adding a
term in `d` that is 0 when d is 0.

### 4. LOW. "Bitwise unchanged" holds for the density, not for fits with random effects

**Evidence.** I ran eight ordinary skew-normal fits three times: base,
lane, base (`quadanchor-review-snfits.R`, comparison `sncmp.txt`). The
two base runs are identical to the bit.

- Lane against base: the fixed, dpars, cens, weights and outlier fits
  are identical to the bit.
- The Laplace `(1 | g)` fit with alpha 7 moves by 4.5e-16 relative in
  its parameters and 4.2e-14 in its standard errors.
- The same fit with quadrature moves its logLik by 1.1e-13.
- One outlier row puts |alpha z| past 1000 in `outlier_re` (alpha
  -2502). There logLik moves by 7.6e-9 and the standard errors by
  3.2e-3 relative.

The likely cause is the third derivatives through the abs() nodes;
the lane checked only up to second derivatives.

The NEWS wording ("the density's value and its first two derivatives")
is correct. The ulp-level change in fits with random effects is not
recorded anywhere.

**Fix.** State it in the findings, section 3.

### 5. LOW. Cost, including skew-normal fits that do not run off

**Evidence.** Each file ran on base and lane side by side
(`quadanchor-review-testtime.sh`, logs `tt-q-*`).

| Test | Base | Lane |
|---|---|---|
| "the rule's escape takes alpha off its point on every rounding" | 11.6 s | 84.3 s |
| "the stationary-point escape runs before the rule is anchored" | 4.7 s | 10.5 s |
| "a quadrature sd stuck near zero is restarted from a larger sd" | 3.9 s | 8.1 s |
| test-quadrature-nested.R | 35.4 s | 36.4 s |
| test-quadrature-defects.R, other tests | within 0.5 s | within 0.5 s |
| test-quad-anchor.R (whole file; test 3 is 39.2 s) | not applicable | 47.7 s |

- The second and third rows are skew normals that escape their
  stationary point but do not run off. The lane's text says such fits
  pay "one score per restart plus one"; measured, they take 2.1 to 2.2
  times as long.
- Non-skew quadrature fits are unchanged.

Inside two run-off SYMSMALL fits (`quadanchor-review-dup.R`, logs
`dup-k0.txt` and `dup-k5.txt`), score() made 11 rule tapes, which took
6.1 to 6.8 s of fits lasting 16 to 23 s. Two to three of those tapes
repeated a point already scored, about 1.7 s. The lane's profile names
the other costs: settle rounds, and fit-end probes that now tape rules
because the estimate is tapeable.

**Fix.**

- Memoize score() by point, as quad_reanchored_fn() does.
- Consider a coarser pullback scan.
- Note the added suite time (about 2 min, before coverage
  instrumentation), given the history of coverage timeouts.

### 6. LOW. Tests

- Test 3 uses an absolute tolerance, `2 * quad_settle_tol`. It is the
  package's own resolution constant, but the lane rules ask for a
  ratio.
- Test 8 is robust to rounding: 21 of 21 roundings of seed 1 raise
  `frmtmb_quad_kinked` (`quadanchor-review-ald.R ulp`, log
  `ald-ulp.txt`).
- On base, the new file fails as the lane recorded: pass 9, fail 12,
  error 4 (`tt-q-base-test-quad-anchor.txt`). On the lane it passes
  42 of 42.
- Test 6 checks structure (it counts probes); the lane says so.

## Checked and clean

- **Reproduction.** On k = 0..6 of SYMSMALL and WEAK
  (`quadanchor-review-repro.R`), every lane value equals the lane's
  reference-BLAS log to the last printed digit.
  - Base: 0.266 and 0.443 high, code 1, and 9 of 14 fits with no
    warning (`exact-fits.txt`).
  - Lane: within 1e-3 of the exact value at the estimate on 13 of 14.
    The exception is WEAK k = 6, 9.6e-4 high and silent.
- **Exact reference** (`quadanchor-review-exact.R`). It splits the
  integral at each row's true wall (`z = 0`, not `y - mu`). Method B
  adds breakpoints in the boundary layer.
  - Method B matches the lane's values to 1e-8 at alpha 7377.
  - At alpha 56720 the two differ by 9e-5. That is below every
    threshold used here.
  - Method A, which splits at the walls only, is off by up to 9e-5
    at large alpha.
- **Pullback and stationarity (question 2).**
  - No pulled-back point was reported with code 0 and no warning.
  - Where quad_settle() could not leave the point, the fit keeps code
    1 and raises `frmtmb_conv_code` (SYMSMALL k = 5).
  - Every reported value equals the rule taped at the reported point.
    At k = 1, score, `opt$objective` and `-logLik` agree to 1e-12.
  - The remaining case, silent ends that are not stationary, is
    finding 1.
- **State leak from score()** (`quadanchor-review-leak.R`, log
  `leak-sym1.txt`).
  - I reran the escape after scoring three foreign points, one of them
    at alpha 1e7. The result and the objective's state are identical.
  - After five more scores, logLik, vcov, fn, gr, last.par,
    last.par.best, fitted and ranef are all identical.
- **No false positives.**
  - `quadanchor-review-fp.R`: 48 poisson, bernoulli and gaussian
    `(1 | g)` quadrature fits with sd 0 and 0.05 give no warning on
    either arm, and their logLik values agree to 8 decimals.
  - `quadanchor-review-zald.R`: asym_laplace with the random effect in
    sigma never raises the kinked class (0 of 5).
- **5128.** The kinked error is raised only where every calibration
  point broke down.
  - asym_laplace: seeds 1 to 10 give 9 of 10 `frmtmb_quad_kinked`
    (`ald-seeds.txt`).
  - zero_inflated_asym_laplace: 4 of 5 `frmtmb_quad_kinked`
    (`zald.txt`).
  - quantile_elf() with quadrature fits all 10 seeds with code 0 and
    no warning, so the error's advice holds.
- **pnorm_log_tape inside ±1000.** It is identical to RTMB's pnorm on
  10005 of 10005 values and first derivatives, and on 2000 of 2000
  second derivatives. Only skew_normal_lpdf() calls it, and no other
  family or extension calls dskewnorm2().
- **Merge** (`quadanchor-review-files/`).
  - R/fit.R, R/families.R and R/se-check.R merge cleanly with
    slopecenter, aldglobal, nlpole, cumse, smoothsd and parity3,
    pairwise and in sequence.
  - The only conflict in the sequential merge is in se_sd_move()
    (R/se-check.R), between slopecenter and smoothsd. This lane is not
    involved.
  - NEWS.md conflicts with every lane on the new top heading only.
  - No other lane changes escape_stationary, escape_track,
    quad_settle, se_limit_ranges, se_probe_fn, the skew normal or
    ald_laplace_families.
  - parity3's hunk in the `?frm` block merges cleanly.
