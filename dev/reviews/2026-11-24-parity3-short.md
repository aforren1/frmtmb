# Short check of lane parity3, fix round 1, 2026-11-24

Against the review `dev/reviews/2026-11-24-parity3.md` and the "Fix
round 1" section of `dev/parity3-findings.md`. Lane build
`wt-parity3-lib`. Scripts and logs `dev/reviews/parity3-short-*`; the
review's own scripts rerun where named. At most 2 R processes, all
ended; no tool denied an action; no git write.

Correction to the review: the ten-model brms comparison has 28 arrays,
not 40. On the fix round all 28 have identical dimnames
(`parity3-short-cmp.txt`).

## Verdict

FIX, one MEDIUM and two LOW items. All three are in the new sparse
route, and each is a few lines. R1 to R8 are fixed. The sparse route
equals the dense joint covariance to 2e-14 on every fit it should take.
It does not on a REML or `profile = TRUE` fit on a whitened design
(S1).

## R1 to R8 against the review's scripts

| item | status | evidence |
|---|---|---|
| R1 | fixed | `parity3-review-perf.R` rerun (`parity3-short-perf.txt`): ranef()/coef() 0.30/0.31 s and 214/225 MB at 5000 levels, 0.66/0.67 s and 240/240 MB at 10000, 4.07/4.01 s and 266/318 MB at 50000 (was 1663/2412 MB at 10000). `parity3-review-cache.R` (`parity3-short-cache.txt`): saveRDS 2.5 MB before, 2.9 MB after ranef(), `Vjoint` 0.0 MB. |
| R2 | fixed | both compat rows reworded; NEWS, `?frm` say "quadrature = TRUE, nested or not, or importance =". |
| R3 | fixed but incomplete | see S3. |
| R4 | fixed | `parity3-review-frm.R` and `-cmp.R` rerun: 28 of 28 dimnames IDENTICAL, `grby` included. |
| R5 | fixed | no `gp_field_condsd` in R/. |
| R6 | fixed | `parity3-review-arse.R` rerun (`parity3-short-arse.txt`): gaussian and student refusals now `frmtmb_autocor_se_latent`; the refusal set still equals brms's. |
| R7 | fixed | two decimals plus "a second set of seeds moved them by up to 0.08"; "not correct for the data". |
| R8 | fixed | R/fit.R block within 80 columns; `ranef(condVar = TRUE)` refused with class `frmtmb_ranef_condvar` naming the Est.Error column, also on `frm_multiple()`. |

## The sparse route

`parity3-short-route.R` replaces `re_cov_ctx()` in the loaded namespace,
in that process only, by one that always returns get_joint_cov()
(route "jc"). Then it compares every Est.Error cell of ranef() and
coef() on the same fit (`parity3-short-route.txt`). Largest |sparse /
dense - 1|:

- sleepstudy ML, REML and `profile = TRUE`: 1.1e-15, 8.9e-16, 5.6e-16.
- cumulative thresholds 2.2e-16; acat with cs() 2.2e-16 (144 cells).
- `(1 | g)` in mu and sigma: 1.1e-15.
- autoscaled slope (x times 1000): 4.4e-16.
- rr(): 2.2e-16. Exact gp() beside (1 | g): 1.9e-14. esicar: 7.3e-15.
- frm_multiple() pooled coef(): 2.2e-16.
- Fits that lost an SE or hold a factor (poisson slope at a boundary,
  ML raw polynomials) take route "jc": 0.

(2c) With `frmtmb.ranef_dense_max = 5`, the rows that read several
modes are NA, never a number, and carry the `frmtmb_ranef_dense`
warning: exact gp() 59 of 66 cells, esicar 16 of 16. The cells left
finite equal the unguarded ones exactly. rr() and positionwise blocks
read one mode per row and stay exact.

### S1 (MEDIUM). On a whitened design, REML or profile = TRUE, coef() takes the sparse route and loses digits that the factor keeps

The beta whitener (`sdr_unwhiten()`) keeps `sdr$joint_root`, because
inverting the natural joint precision "would lose the digits the factor
keeps" (its own roxygen). `re_cov_ctx()` tests `se_lost` and
`cov_fixed_root` only. Below `joint_root_limit()` these fits have
neither, so they take the sparse route and solve the natural `Q` for
`Cov(beta, b)`. ranef() stays exact, because `diag.cov.random` of b is
fine. coef() drifts from the dense factor route, and the prediction
path agrees with the dense route exactly
(`parity3-short-scan.txt`, `parity3-short-white.txt`, seed 77,
`y ~ poly(x, d, raw = TRUE) + (1 | g)`, 20 groups of 10, REML):

| design | coef() max \|sparse/dense - 1\| | Intercept column: sparse / fitted() - 1 | dense / fitted() - 1 |
|---|---|---|---|
| d = 6 on [0, 10] | 2.8e-10 | | |
| d = 8 on [0, 30] | 4.8e-06 | 1.0e-06 | 0 |
| d = 9 on [0, 30] | 3.0e-05 | 6.1e-06 | 0 |
| d = 9 on [0, 100] | 1.2e-04 | 2.6e-05 | 0 |
| d = 10 on [0, 10] | 9.9e-04 | 3.2e-04 | 0 |

`profile = TRUE` behaves the same (d = 7: 1.0e-07). The error grows with
the condition number and there is no warning. Fix: send a fit with
`sdr$joint_root` (or `fit$beta_whiten`) to route "jc". Below the limit
the dense root already exists in the sdreport; above it
get_joint_cov() is sparse in the whitened coordinates. The other fix is
to do the solves in `sdr$joint_precision_white` and map back with `W`.
Test: a d = 9 REML fit whose coef() Est.Error equals fitted()'s at x = 0
to 1e-10.

### S2 (LOW). The route test is narrower than the repair test

`get_joint_cov()` repairs whenever `sdr$cov_fixed_prop` is set
(`joint_cov_repair()`). Its comment names a case with nothing lost where
`solve(Q)` gave a prediction SE of 0 (`se_span_remeasure()`).
`re_cov_ctx()` sends such a fit to the sparse route. In 40 fits I scanned
(raw polynomials of degree 5 to 8 on three ranges, ML, REML and
bernoulli, mixed scales, negbin, student), every fit with
`cov_fixed_prop` also had `se_lost` or `cov_fixed_root`, so I could not
build the case. Fix: add `!is.null(sdr$cov_fixed_prop)` to `repaired`,
so that the two tests are the same. Also, `Matrix::Cholesky(ctx$Q)` in
`re_sparse_rowvar()` has no error handler: a joint precision that does
not factor would make ranef() fail instead of giving NA. I did not
construct such a fit.

### S3 (LOW). R3 on ordinal and cs() fits: NA where the docs say NaN or the fixed-effect SE

`parity3-short-r3.R` (`parity3-short-r3.txt`, seed 5) runs quadrature
and `importance =` on these models: `(1 | g)`, slope-only
`(0 + x | g)`, `gr(g, by = f)`, `mo()`, poisson, cumulative, and acat
with `cs(x)`. The columns that read a mode are exactly the NaN ones, and
every other column equals fixef()'s Est.Error, except on the ordinal
models. There every threshold column is NA, not NaN, and on acat the
`cs()` columns `x[1]` to `x[3]` are NA, although no group varies them.
The cause: on the "nob" route `jpos` is empty, so each ordinal extra is
marked `unknown`, and `S[, unk] <- NA_real_` runs after the R3
assignment. Fix: mark `unknown` only when there is a joint vector to
read (`length(jc$names) > 0`), or apply the `unk` step before the
`no_b` step.

## Tests and the ledger

- test-bracket-access.R on the lane build: 36 pass, 0 fail
  (`parity3-short-test-bracket.txt`). test-ranef-brms-shape.R: 34 pass,
  0 fail (`parity3-short-test-shape.txt`). Both are the files that read
  `ctx`. The six other files the lane reran (`fix3b/`) I did not rerun.
- brms suite 811 and 814: the lane's `fix-core` log of
  test-brms-suite-methods.R has 160 pass, 2 fail. Both failures read
  "now HOLDS but is recorded as 'divergence' ... Change its row in
  dev/brmsport-verdicts.tsv and regenerate". The manual rows (lines 32
  and 33 of `dev/brmsport-verdicts-manual-fit.tsv` at HEAD) are deleted
  in the tree. The only remaining step is regenerating the ledger.
