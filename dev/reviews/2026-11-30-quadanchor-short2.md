# Short check 2 of lane quadanchor, fix round 2, 2026-11-30

This check covers the "Fix round 2" section of
`dev/quadanchor-findings.md` and the changed code in `R/fit.R`:
`quad_fit()`'s new `out$hold`, `stationary_coef_idx()`, and the new
`hold =` argument of `escape_stationary()`.

- I compared the code against my fix-round-1 copy
  (`dev/reviews/quadanchor-short2-files/`). I ran no git command.
- Scripts are `dev/reviews/quadanchor-short2-*`. Logs are in
  `dev/reviews/quadanchor-short2-log/`.
- Each Rscript call ran alone, through `quadanchor-short2-run.sh`, with
  at most 2 R processes at a time. All runs used the reference BLAS.
- The lane arm used `wt-quadanchor-lib`. The base arm, which the cost
  question needs, used rellib-r23 read-only. It loads frmtmb 0.84.0.

## Verdict: FIX

- The hold does what the lane says. The shortfall numbers hold on my own
  refits, and other families pay nothing.
- Two things block SHIP:
  - On a second design, the rule's escape leaves fits on alpha's
    stationary point, 3.4 to 4.7 below a reachable value (finding 1).
  - Moving k = 0 out of the test removes the only rounding the CI
    runner ever failed on (finding 3).
- The cost also grows with the size of the data, and part of it falls on
  every skew-normal quadrature fit (finding 2).

## Findings

### 1. MEDIUM. A restart that ends where a rule tapes but misreads leaves the fit on the stall

**Evidence.** I used WEAK's layout (10 groups of 5, group sd 1.5) with
true alpha 3, 10 and 30, seeds 1 to 6, started at the stall
(`quadanchor-short2-finite.R`, log `finite-weak.txt`). Three of the 18
fits end at alpha 0 to rounding (-8.6e-16, 3.5e-15, 5.7e-15) with code 0.

The script `quadanchor-short2-stall.R` (logs `stall-lib.txt`,
`stall-base.txt`) gives these exact values at each estimate:

| Case | Lane | Base |
|---|---|---|
| Alpha 10, seed 4 | -58.684 | -54.649 (alpha 6.2e5) |
| Alpha 30, seed 2 | -64.407 | -59.689 |
| Alpha 30, seed 4 | -61.575 | -58.047 |

- The lane's ends are 3.5 to 4.7 lower than base's.
- For alpha 30, seed 4, the lane fit from the default start also stops
  at alpha -0.0012, with exact -61.575. Base reached -58.043 from that
  start.

**Cause** (`quadanchor-short2-trace2.R 10 4`, log `trace2-a10s4.txt`):

- The Laplace escape reaches alpha 5.3.
- quad_keep_best() then keeps the cold template's stationary stall,
  objective 58.684. This is the part of item 5259 that the lane did not
  change.
- The rule's escape sends its two restarts to alpha 9.9e6 and 6.6e6.
  score() is finite there, 134.65 and 170.58, about 80 to 116 worse than
  the true objective, which is about 54.6 on base's ending.
- Because the score is finite, no pullback runs, both ends lose to the
  stall, and the escape records gain 0.

So a rule can tape at a run-off end and still read it badly wrong. The
pullback catches only ends where no rule tapes.

**Is it warned?** Not by any run-off class. The only warning is the
standard-error check's generic `frmtmb_warning`: "alpha_(Intercept) (at
-8.552e-16, toward +Inf, where the log-likelihood rises by a further
3.4) ... the fit stopped on the way up and not at a maximum"
(`stall2-lib.txt`). The other two fits read 4.1 and 3.4 in the same
message.

**Comparison with base.** Base left the stall on all three, but it
reported values 31.6 and 81.6 too high in two of them. The lane's report
is right at its estimate; the estimate is what got worse.

**Fix.** Run the stage-1 scan of escape_pullback() on every restart
that leaves the stationary point's window, not only on unscored ends.
Keep the end only when it scores best among the scanned points. This
costs about log2(n) tapes on restarts that run far. Here the run's
middle (alpha 5 to 1e4) would read about 55.

### 2. MEDIUM. Cost reaches fits without a run-off and grows with the data

**Other families pay nothing.** On the no-change set
(`quadanchor-short2-time.R`, logs `time-base.txt` and `time-lib.txt`,
minimum of 3 runs, arms run side by side), logLik is identical to 10
digits in every case:

| Fit | Base | Lane |
|---|---|---|
| poisson `(1 \| g)` quadrature | 0.19 s | 0.19 s |
| bernoulli `(1 \| g)` quadrature | 0.28 s | 0.28 s |
| gaussian `(1 \| g)` quadrature | 0.22 s | 0.20 s |
| nested `(1 \| h/g)` quadrature | 0.39 s | 0.42 s |
| skew normal, fixed effects | 0.02 s | 0.01 s |
| skew normal, Laplace | 0.09 s | 0.12 s |

**Skew-normal quadrature fits do pay**, even without a run-off:

- A skew-normal quadrature fit with no escape takes 0.76 s on base and
  2.09 s on the lane.
- A stall that the Laplace stage escapes, with no pullback, takes
  0.55 s on base and 1.10 s on the lane.
- The density is the main cause. In one lane process, with RTMBdist's
  `dskewnorm2()` put back in place of `skew_normal_lpdf()`, the same fit
  takes 1.10 s against 2.11 s, with identical logLik
  (`quadanchor-short2-dens.R`, log `dens.txt`).
- pnorm_log_tape() adds about 20 tape nodes per row, and quadrature
  evaluates them at every node of the rule.

**Run-off fits scale with data size.** I copied SYMSMALL's 15 groups 1,
2 and 4 times, which keeps the profile without a finite maximum
(`quadanchor-short2-scale2.R`, logs `scale2-lib.txt`, `scale2-base.txt`;
the 1-copy lane row is `scale-lib.txt`):

| Rows | Lane | Base | Rule tapes (lane) |
|---|---|---|---|
| 60 | 31.0 s | 2.0 s | 40 |
| 120 | 72.9 s | 3.2 s | 46 |
| 240 | 115.9 s | 4.2 s | 44 |

The number of tapes stays near 40, but each tape and each rule
evaluation costs time in proportion to the rows. So 277.8 s (ALPHAX
k = 10, 80 rows) is not a bounded worst case.

**Cheap caps.**

- Hold only the best pulled restart. WEAK holds both of its two.
- Try the 1/16 shrink first, and fall back to 1/4 only when 1/16 does
  not tape.
- Slim pnorm_log_tape(). The `1/w^2` correction buys 1e-6 per row for
  about 5 nodes.

### 3. MEDIUM. The k = 0 move drops the only CI evidence

- k = 0 is the data the ubuntu-26.04 runner failed on.
- 0.83.0 passed k = 0 under every local BLAS: "0.83.0 passes k = 0
  locally (it escapes there under every local BLAS) and fails k = 9"
  (`dev/quadesc-findings.md`, Test, optional items).
- The runner's kernel (Cooperlake AVX-512, Ubuntu's amd64v3 OpenBLAS
  0.3.32, gcc 15) cannot be run on this machine.
- So `dev/quadanchor-testalphax.R` k = 0, run locally, cannot catch a
  regression on that data. Only ubuntu-next can, and the test no longer
  runs it there.

**Fix.** Keep k = 0 in the test, the rounding CI failed on, and move
k = 9 to the dev script. That rounding fails locally on all three
builds, so the script pins it there. The cost is the same one fit. As
an alternative, run k = 0 only where `extSoftVersion()` reports
OpenBLAS.

### 4. LOW. A stale comment at the hold's call site

At the call site in escape_stationary(), the comment says "the run-off
coordinates held where the pullback left them". The code holds them at
1/4 and 1/16 of the way from the stall, as `?frm` and quad_fit()'s
comment say.

## Checked and sound

**Shortfall from the half-normal limit, my seeds** (k = 0..6, reference
BLAS; `quadanchor-review-repro.R` and `quadanchor-review-exactB.R`; logs
`repro-{sym,weak}.txt` and `exact-{sym,weak}.txt`):

| Case | Median | Max | Exact vs reported |
|---|---|---|---|
| SYMSMALL | 0.0008 | 0.0016 | within 1.2e-4 |
| WEAK | 0.0008 | 0.0022 | within 1.6e-4 |

- Every fit warns `frmtmb_quad_runoff`.
- On fix round 1, SYMSMALL k = 6 was 0.291 below and k = 5 0.137
  below. They are now 0.0015 and 0.0016 below.

**Hold soundness.**

- The hold fixes only the coefficients of predictors whose dpar
  declares a stationary point (stationary_coef_idx()). It runs only on
  a pulled-back point. It is kept only when it gains more than
  `quad_settle_tol` on the score.
- quad_settle() then runs free.
- A held point always has `kept_pulled` 1, so it always warns run-off:
  14 of 14 of my fits. No held fit is reported as a maximum without
  that warning.
- SYMSMALL k = 0 and WEAK k = 6 keep the held point itself (code 1,
  settle 0 rounds). They warn run-off but not `frmtmb_conv_code`.

**"Pulled back, then finite."** Still not built.

- WEAK's layout, true alpha 3, 10 and 30, seeds 1 to 6: 18 fits, 1
  pulled.
- The pulled one (alpha 3, seed 4) has a monotone exact profile:
  -66.028 at alpha 5, -65.646 at 20, -65.520 at 100, -65.492 at 1000,
  and -65.489 at the limit. Its warning is true (7.9e-4 below the
  limit).
- With the lane's 32 and my 12 from short check 1, that makes 62 tries
  and no case found.
