# Second short check of lane parity3, fix round 2, 2026-11-24

Against `dev/reviews/2026-11-24-parity3-short.md` and the "Fix round 2"
section of `dev/parity3-findings.md`. Lane build `wt-parity3-lib`.
Scripts and logs `dev/reviews/parity3-short2-*`; the first short check's
scripts are rerun with their output under `parity3-short2-*`. At most 2 R
processes at a time, all ended. No tool denied an action and no git
write. In one shell loop, 5 Rscript starts segfaulted at launch before
they wrote anything; I reran the same files in one process and they
passed (below).

## Verdict

FIX, one MEDIUM item (T1), a small change. S1, S2 and S3 are fixed and
every value is right. Route "jc" now also takes the whitened fits below
`joint_root_limit()`, and there it forms the dense V on every call. The
cost is bounded but steep: 13 s for ranef() at 4000 parameters, against
0.2 s at 5000.

## (1) S1 to S3

- S1 fixed. `parity3-short-white.R` rerun (`parity3-short2-white.txt`):
  REML, degree 8 to 10 raw on [0, 10] to [0, 100], all route jc.
  ranef() and coef() against the dense covariance give
  max |s/d - 1| = 0, and the Intercept column against fitted() gives 0.
  On fix round 1 these were 4.8e-6 to 9.9e-4 and 1.0e-6 to 3.2e-4.
  `parity3-short-route.R` rerun (`parity3-short2-route.txt`): the
  poly7 REML and profile fits now take jc, with 0. Every fit that
  should stay sparse stays sparse with the same agreement as before
  (1.1e-15 at most, 1.9e-14 on gp). The size guard behaves as before
  (gp 59 of 66 NA, esicar 16 of 16, with `frmtmb_ranef_dense`).
- S2 fixed in code: `cov_fixed_prop` is in the route test, and
  `Matrix::Cholesky()` sits in `tryCatch()` with "jc" as the fallback.
  Neither case was constructed, as before.
- S3 fixed. `parity3-short-r3.R` rerun (`parity3-short2-r3.txt`). Under
  quadrature, cumulative thresholds are NaN; acat thresholds are NaN and
  its `x[1]` to `x[3]` equal fixef()'s SE. Under importance, cumulative
  thresholds are NaN. The other models are unchanged: exactly the
  columns that read a mode are NaN.

## (2) Whitened fits on route "jc": time and memory

`parity3-short2-bigwhite.R`, `y ~ poly(x, 7, raw = TRUE) + (1 | g)`,
gaussian, 3 rows per level, seed 7. Peak R heap from `gc()`. ranef() runs
on a fit whose sdreport is formed; coef() runs on a fresh fit, so its
time includes the first sdreport. Logs `-bigwhite-reml.txt`,
`-bigwhite-profile.txt`, `-bigwhite-reml2.txt`.

| levels (P) | mode | held sparse | ranef() | coef() |
|---|---|---|---|---|
| 1000 (1010) | REML | no | 0.17 s, 215 MB | 0.52 s, 281 MB |
| 3990 (4000) | REML | no | 13.32 s, 570 MB | 34.12 s, 848 MB |
| 5000 (5010) | REML | yes | 0.21 s, 261 MB | 1.11 s, 286 MB |
| 5000 (5010) | profile | yes | 0.22 s, 261 MB | 1.14 s, 286 MB |
| 20000 (20010) | REML | yes | 2.41 s, 485 MB | 9.60 s, 443 MB |

Above `joint_root_limit()` (4000) the fit is held sparse in the whitened
coordinates. The memory bound holds, `Vjoint` does not stay in the
cache, and coef() matches fitted() to 2.2e-16 with no NA cell.

### T1 (MEDIUM). Below the limit, route "jc" forms V = root root' on every call

Rprof of coef() at 3990 levels (`parity3-short2-prof.R`, log
`-prof.txt`, 21.9 s sampled):

- 12.7 s: the first sdreport (`sdr_unwhiten()`: `chol`, `backsolve`).
  Any SE method pays this once per fit.
- 7.9 s: `tcrossprod` in `joint_cov_whole()`, called from
  `get_joint_cov()` and `re_joint_cov()`. This forms the dense V from
  the factor.
- 1.3 s: the row variances.

`re_joint_cov()` removes `Vjoint` from the cache afterwards, by design
(R1), so each ranef() or coef() call forms V again. On this route
`jc_rowvar()` reads `jc$root` and never `jc$V`, and `jc_nan_lost()`
returns before reading V when nothing was lost, so V is not needed.

The memory bound holds (P is at most 4000, so V is at most 128 MB, and
the peak was 848 MB). The time is a cliff: 13 s for ranef() where 10
more levels above the limit cost 0.2 s, and the 50000-level fit without
a whitener costs 4 s.

Fix: when the fit carries `sdr$joint_root` with no `attr(, "rows")` and
nothing was repaired, build the jc context from the root
(`list(names, root, V = NULL, lost_pos = integer(0), ...)`) without
`tcrossprod()`, or make `joint_cov_whole()` skip V when `root` is
returned. A check: ranef() at 3990 levels under 1 s on a formed
sdreport.

## (3) The S3 change on fits WITH modes

`parity3-short2-ordlost.R` (`-ordlost.txt`, seeds 21 to 23) uses data
where category 4 occurs only above a cut of x. On acat with `cs(x)`,
seeds 22 and 23 lose `tau_raw_3` and `bcs2_3` and take route jc:

- `Intercept[3]` (reads the mode) is NaN on 20 of 20 levels, and so is
  `x[3]` (fixef SE NaN).
- `Intercept[1]`, `Intercept[2]`, `x[1]` and `x[2]` are finite.
- The call warns `frmtmb_se_lost_prediction`.

So the threshold and cs() columns that read a lost parameter are still
NaN on a fit with a joint vector. The cumulative fits lost nothing and
stay finite. Seed 21's acat has an SE of 1.2e5 that the SE check does
not mark lost. That is not this lane's code.

## (4) Test files outside the lane's 12 that read these columns

Ran on the lane build, one process (`-test-core.txt`, `-test-car.txt`,
`-test-frailty.txt`). All pass, 0 fail, 0 err, 0 warn:

- test-gp-noncentered.R 76: the gp field's Est.Error.
- test-v14.R 81: Est.Error and the tidy forms.
- test-latres.R 305: coef() on latent-residual fits, held route.
- test-id-kron.R 61.
- test-nl.R 92.
- frmtmb.spatial test-car.R 132: esicar's projected diagonal at 1e-12,
  sparse route.
- frmtmb.survival test-frailty.R 30.

Not run here, for consolidation:

- test-brms-methods.R (gated; dimnames against brms).
- test-brms-suite-methods.R (generated; rows 811 and 814 wait for the
  ledger).
- frmtmb.sample test-draws-methods.R and test-sampling-ported.R (they
  read the fit-side shape).
- frmtmb.ode test-ode.R.
- frmtmb.survival test-rp-floored.R.
- The full core and extension suites, the three-order sessions and
  R CMD check, which the lane did not rerun this round.

No other test file reads `re_cov_ctx()`; only R/methods-fit.R and
test-se-tier.R name it.
