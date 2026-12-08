# Lane parity4 findings (round of 2026-12-05, base 259949fc, frmtmb 0.87.1)

Worktree `frmtmb-wt-parity4`, branch `wt-r88-parity4`, library
`wt-parity4-lib` (core and frmtmb.sample installed from the worktree),
base `rellib-r27`. brms 2.24.0 from the user library. Logs are under
`dev/parity4-out/` and `dev/release/parity4-*` (local, gitignored); every
number below is pasted from them.

## Item 1 decision (user's rule, 2026-12-05): reverted

The user's rule: profile, keep the accurate density only at 1.5 times a
fit or less with accuracy no worse than `RTMB::dbeta()` at any `phi` and
the 1e-14 gain at large `phi`; otherwise revert the four families to
`RTMB::dbeta()`, keep `xbeta()` on its 0.87.1 form, and file. It does not
reach the rule, so it is reverted: `R/families-ordbeta.R` is the base file
again, and `R/families.R` differs from the base only by the two CDF slots
of item 4 (`diff` against `git show HEAD:`). The digit loss and
dirichlet's are filed MEDIUM with the cost.

Profile (`dev/parity4-prof.R <n>`, `Beta()` with `(1 | g)`, 20 groups,
seed 20261205, one process, the density swapped in the namespace between
arms, two rounds each; logs `dev/parity4-out/prof-1000.log`,
`prof-10000.log`). `ops_1row` is the length of the printed tape of one
row of the density; `fit_s` the minimum over the two rounds:

| arm | what it is | ops_1row | fit n 1000 | fit n 10000 | ratio n 10000 |
|---|---|---|---|---|---|
| rtmb | `RTMB::dbeta()` | 53 | 0.83 s | 15.14 s | 1.000 |
| lean | `log_dbeta_ad()` as built | 537 | 5.63 s | 76.86 s | 5.077 |
| noseries | lean, bd0 by the direct form | 385 | 3.50 s | | |
| lgm | lean, Binet's remainder from `lgamma()` | 297 | 3.69 s | | |
| bare | both simplifications | 145 | 1.72 s | 21.82 s | 1.441 |

- Not more iterations: nlminb took 23 iterations, 36 function and 24
  gradient evaluations on every arm at n 1000, and 31, 45 and 32 at
  n 10000, with the same logLik (1289.353696, 12862.38842). The cost is
  the tape: 537 operations a row against 53.
- Where the operations go: Binet's remainder, three calls a row, 537 -
  297 = 240 (its two branches, the blend weight and the clamps of each);
  the bd0 series, two calls, 537 - 385 = 152. Every branch is taped and
  evaluated whatever `phi` is, so a blend never saves work; the remainder
  of `phi` itself is per row because `phi`'s predictor is per row.
- The one arm inside the rule, `bare` (1.44 times at n 10000), does not
  keep the digits: `lgamma()` of a large shape is the same loss
  (`dev/parity4-bareacc.R`, p 0.3, 20 draws, seed 20261205, against
  256 bits; bare / `RTMB::dbeta()` on the tape): phi 1e2 1.5e-14 / 8.1e-15,
  1e4 8.3e-12 / 4.5e-12, 1e6 3.3e-11 / 3.2e-10, 1e8 3.5e-9 / 4.7e-9. It is
  worse than `RTMB::dbeta()` at 1e2 and 1e4.
- Any accurate form needs Binet's series for a large shape and the bd0
  series near the mean, so it sits between `bare` (145, 1.44 times, not
  accurate) and `lean` (537, 5.1 times). A cheaper remainder or an atomic
  would be needed; filed.

The earlier measurement that led here, kept as the record. The accurate
density, against rellib-r27 (`dev/parity4-fitcost.R`, seed 20261205,
minimum of 5 fits, 3 for the random-effect fit; control 0.03 s in both
processes):

   | fit | n | rellib-r27 | lane | ratio |
   |---|---|---|---|---|
   | `Beta()`, `y ~ x` | 1000 | 0.04 s | 0.25 s | 6.3 |
   | `Beta()`, `y ~ x + (1 | g)` | 1000 | 0.86 s | 4.45 s | 5.2 |
   | `zero_one_inflated_beta()`, `y ~ x` | 1000 | 0.09 s | 0.29 s | 3.2 |
   | `Beta()`, `y ~ x` | 10000 | 0.90 s | 4.12 s | 4.6 |
   | `Beta()`, `y ~ x + (1 | g)` | 10000 | 14.09 s | 70.39 s | 5.0 |
   | `zero_one_inflated_beta()`, `y ~ x` | 10000 | 0.95 s | 4.00 s | 4.2 |

   logLik of the random-effect fit: 1289.3536956684 on both at n = 1000;
   12862.3884206137 against 12862.3884206135 at n = 10000. One gradient
   of a 1000-row objective: 1218.8 us against 3617.2 us, ratio 2.968, a
   control arm (the old density taped twice) 1.192
   (`dev/parity4-betacost.R`). The lane's first version, 0.87.1's blend
   of the written-out and deviance forms with `bd0_ad()` added, cost 9.2
   times on the random-effect fit (11.40 s against 1.24 s in one process,
   `dev/parity4-lean.R cost`), so the lean form is about half of that.
   An `xbeta()` fit's cost was not measured; it read the 0.87.1 blend,
   which has the 11-step remainder, so it should not get dearer.

## Needs the user

Nothing. (The cost question of item 1 was decided by the user's rule
above.)

## Item 1. Beta digits (MEDIUM): built, measured, reverted; filed

What follows describes the form that was built and measured and is no
longer in the tree.

`Beta()`, `zero_inflated_beta()`, `zero_one_inflated_beta()` and
`ordbeta()` read `RTMB::dbeta()`. On the tape that is TMB's written-out
`lgamma()` form, which cancels terms of about `phi log 2`.

Change (`R/families.R`, `R/families-ordbeta.R`):

- `log_dbeta_ad(z, zc, p, q, phi)` replaces 0.87.1's `log_dbeta_blend()`.
  It is the deviance form alone at every `phi` (no written-out branch, no
  blend in `phi`):
  `-phi (bd0(p, z) + bd0(q, zc)) - log(z zc) + log(p q phi / 2 pi) / 2 -
  m(p phi) - m(q phi) + m(phi)`.
- `bd0_ad(x, m)`: the deviance term `x log(x / m) + m - x`. 0.87.1 formed
  it as `z (r log r + 1 - r)` with `r = p / z`, whose rounding of `r` left
  1.9e-13 at `phi` 1e7 (`dev/parity4-out/betadigits-base.log`,
  `log_dbeta_blend()` column, 1.0e+07 row). Now R's `bd0()` series in
  `v = (x - m) / (x + m)` for `|v| < 0.1` (nine terms, `x - m` exact
  there), blended with the direct form over `0.05 < |v| < 0.1`. `x / m`
  overflowed for a subnormal `z` (rbeta draws at small `phi`): the log
  ratio is taken in two steps through `m` held at 1e-300. Without that,
  `log_dbeta_blend()` returned NaN at 0.87.1 for `z` near 1e-320 at
  `phi` 1e-8 to 0.56 (`dev/parity4-out/bd0proto.log`, the "dev2 Inf"
  lines and the NaN `cur` column).
- `lgamma_binet_any(x)`: Binet's remainder from `lgamma()` below 8 and
  an eight-term series above 10 (`lgamma_binet8()`), blended; 0.87.1
  carried the six-term series down from `x + 12` by 11 `log1p()` steps.
  Dropping the written-out branch and the carry-down brought the cost
  from 9.2 to 3.6 times in one process: the lane's first version 11.40 s,
  this one 4.45 s, `RTMB::dbeta()` 1.24 s, on the same random-effect fit
  (`dev/parity4-lean.R cost`, minimum of three interleaved rounds).
- A shape of exactly 0 (a mean that rounds to 0 or 1, as `plogis(40)`
  does off the tape) gives -Inf, as `RTMB::dbeta()` does, and not NaN:
  every term reads its inputs held at the smallest double and the -Inf
  comes from `log((a / max(a, tiny)) (b / max(b, tiny)))`, which is
  exactly 0 with a gradient of 0 at positive shapes.

Accuracy against 256 bits (`dev/parity4-betadigits.R <lib>`, seed
20261205): `p` in {1e-12, 1e-9, 1e-6, 1e-3, 0.1, 0.3, 0.5, 0.7, 0.9 and
the complements}, `z` on a grid from 1e-300 to `1 - 1e-9` plus 10
draws from the beta per cell, every pair `p + q = 1` and `z + zc = 1`
exactly in doubles (below 2^-54 the complement is 1 and the reference
takes it exactly); error `|err| / max(1, |ref|)`, maximum per `phi`.
`old_tape` is `RTMB::dbeta()` with the shapes on the tape, `old_dbl` it
on doubles (R's `dbeta()`), `new_tape` `log_dbeta_ad()` on the tape (on
doubles it is the same to the last digit: `worst new_dbl` equals `worst
new_tape`). Log `dev/parity4-out/betadigits-new.log`:

| phi | points | old_tape | old_dbl | new_tape |
|---|---|---|---|---|
| 1.0e-08 | 169 | 4.4e-15 | 6.0e-15 | 3.2e-15 |
| 3.2e-08 | 169 | 3.0e-15 | 4.8e-15 | 5.3e-15 |
| 1.0e-07 | 167 | 5.2e-15 | 2.2e-15 | 4.0e-15 |
| 3.2e-07 | 171 | 3.4e-15 | 4.2e-15 | 2.5e-15 |
| 1.0e-06 | 178 | 2.0e-15 | 1.6e-15 | 1.7e-15 |
| 3.2e-06 | 181 | 3.7e-15 | 4.0e-15 | 4.0e-15 |
| 1.0e-05 | 181 | 1.9e-15 | 4.1e-15 | 1.9e-15 |
| 3.2e-05 | 183 | 1.9e-15 | 2.3e-15 | 3.5e-15 |
| 1.0e-04 | 177 | 9.6e-16 | 1.5e-15 | 1.2e-15 |
| 3.2e-04 | 178 | 1.8e-15 | 1.7e-15 | 2.5e-15 |
| 1.0e-03 | 191 | 3.7e-15 | 3.7e-15 | 2.5e-15 |
| 3.2e-03 | 196 | 2.3e-15 | 2.9e-15 | 2.1e-15 |
| 1.0e-02 | 199 | 1.9e-15 | 1.9e-15 | 3.9e-15 |
| 3.2e-02 | 201 | 3.1e-15 | 4.1e-15 | 2.2e-15 |
| 1.0e-01 | 206 | 2.6e-15 | 2.7e-15 | 1.6e-15 |
| 3.2e-01 | 217 | 1.1e-15 | 1.5e-15 | 1.5e-15 |
| 1.0e+00 | 220 | 4.9e-15 | 1.4e-15 | 1.7e-14 |
| 3.2e+00 | 222 | 2.3e-15 | 1.9e-15 | 2.1e-15 |
| 1.0e+01 | 224 | 3.5e-15 | 2.1e-15 | 1.8e-14 |
| 3.2e+01 | 226 | 1.1e-14 | 2.4e-15 | 4.6e-15 |
| 1.0e+02 | 231 | 1.0e-13 | 5.0e-15 | 4.1e-15 |
| 3.2e+02 | 230 | 1.1e-13 | 3.9e-15 | 1.3e-14 |
| 1.0e+03 | 230 | 1.9e-12 | 4.7e-15 | 3.5e-15 |
| 3.2e+03 | 231 | 1.8e-12 | 5.0e-14 | 3.9e-15 |
| 1.0e+04 | 233 | 1.0e-11 | 7.1e-15 | 7.6e-16 |
| 3.2e+04 | 237 | 2.8e-11 | 1.2e-13 | 2.9e-15 |
| 1.0e+05 | 238 | 2.5e-11 | 3.0e-14 | 1.8e-15 |
| 3.2e+05 | 240 | 1.9e-10 | 8.3e-14 | 1.2e-15 |
| 1.0e+06 | 240 | 4.4e-10 | 6.0e-14 | 8.0e-15 |
| 3.2e+06 | 240 | 1.4e-09 | 2.9e-10 | 1.7e-15 |
| 1.0e+07 | 243 | 9.7e-09 | 5.1e-11 | 8.1e-16 |
| 3.2e+07 | 241 | 2.6e-08 | 4.7e-11 | 8.0e-16 |
| 1.0e+08 | 249 | 3.4e-08 | 3.5e-11 | 1.2e-15 |

Worst: new 1.819023e-14 (tape and doubles); old tape 3.383777e-08; old
doubles (R's `dbeta()`) 2.947572e-10. The gradient is finite at every
one of the 429 cells on both. "No worse than the current form
anywhere" holds per `phi` against the old tape above `phi` 31.6 and to
within the 1e-14 noise below; per cell the new tape is above the old
tape in 134 of 429 cells, every one of them at or below 1.8e-14, and the
largest excess is at `phi` 1 and 10 (1.7e-14 and 1.8e-14 against 7.3e-16
and 5.6e-16 for the old). Those two cells are where Binet's remainder
from `lgamma()` near `x` = 8 to 10 rounds; the 11-step carry-down of
0.87.1 holds them to about 8e-15 but cost the most of the tape. I did
not take the extra digit at that price.

Boundaries (`dev/parity4-betaedge.R base|<lib>`, compared by
`dev/parity4-betaedge-cmp.R`, log `dev/parity4-out/betaedge-cmp.log`):
the family densities of all four families at `y` in {1e-320, 1e-20, 0.3,
1 - 2^-53}, logit `eta` in {+-800, +-740, +-720, +-700, +-40, 0}, `phi`
in {1e-8, 1, 1e4, 1e8}, 704 cases, on the tape (eta and log phi on the
tape), on doubles with `.eta_mu`, and on doubles from `mu` alone:

- tape: 160 -Inf on both (a shape of exactly 0), 544 finite on both; new
  worse than base by more than 2 times and 1e-14 in 0; better in 54; max
  error base 0.00081, lane 0.00081 (both at a subnormal `p`, whose own
  digits are gone).
- doubles from `.eta_mu`: 160 -Inf on both, 128 -Inf on base and finite on
  the lane (R's `dbeta()` at a shape that underflowed to a subnormal:
  the lane's values agree with the reference there), 416 finite on both,
  0 worse.
- doubles from `mu`: 512 -Inf on both, 16 -Inf on base and finite on the
  lane, 176 finite on both, 0 worse.
- finite gradient: 288 on both, the same cases.

Gradient accuracy (`dev/parity4-betacost.R`, d/dp with `q = 1 - p` and
d/dphi against Rmpfr's digamma, 5 draws per (phi, p), p in {0.1, 0.5,
0.9}), relative to `max(1, |ref|)`:

| phi | new d/dp | old d/dp | new d/dphi | old d/dphi |
|---|---|---|---|---|
| 1e+00 | 6.1e-16 | 2.0e-16 | 7.2e-16 | 6.7e-16 |
| 1e+01 | 7.5e-15 | 2.1e-15 | 1.9e-15 | 1.4e-16 |
| 1e+02 | 1.3e-14 | 1.9e-14 | 2.0e-17 | 9.0e-16 |
| 1e+03 | 3.6e-15 | 2.6e-13 | 3.5e-18 | 6.1e-16 |
| 1e+04 | 2.8e-15 | 5.2e-14 | 1.1e-19 | 7.4e-16 |
| 1e+05 | 2.3e-14 | 2.2e-12 | 1.9e-20 | 1.4e-15 |
| 1e+06 | 4.2e-14 | 5.2e-13 | 8.6e-20 | 2.0e-15 |
| 1e+07 | 1.6e-13 | 4.8e-12 | 1.9e-20 | 2.5e-15 |
| 1e+08 | 3.5e-13 | 3.5e-11 | 9.6e-22 | 2.3e-15 |

The 1000-row objective moved by -1.29603e-11 (value 1251.705) and its
gradient agreed to the 7 printed digits (`dev/parity4-out/betacost.log`).

Not done:
- **4971** (`1 - mu` by subtraction under cloglog and probit on the
  doubles paths): the edit does not reach it. It is in
  `dpar_complement()`, which the post-fit doubles paths call without
  `.eta_mu`. Left open.
- **1605** (third derivatives inside `log_pbeta_ad()`'s tie blend): not
  trivial (the CDF side). Left open.
- **dirichlet()** (9136's other part): measured, not changed, filed
  MEDIUM. K = 3, p = (0.2, 0.3, 0.5), 20 draws per phi, seed 20261205
  (`dev/parity4-dirdigits.R`, log `dev/parity4-out/dirdigits.log`):
  2.2e-12 at phi 1e4, 4.7e-10 at 1e6, 1.7e-8 at 1e8, the same on the tape
  and on doubles. Its fix is the same deviance form plus a term
  `phi (sum(y) - 1)` (rows sum to 1 only within 1.5e-8, and brms reads the
  written-out form at the given y), at a similar cost, which the user's
  rule rejects for the beta families; not done.
- After the revert, `xbeta()` reads 0.87.1's `log_dbeta_blend()` unchanged,
  with its subnormal-`z` NaN (filed LOW).

## Item 2. frmtmb.sample `rhat()` / `neff_ratio()` dots: fixed (BREAKING)

Both now call `frm_check_dots(..., .allow = "inc_warmup")`
(`extensions/frmtmb.sample/R/methods-draws.R`), and the roxygen of
`variable` and `...` says so (`man/draws-diagnostics.Rd`). brms 2.24.0's
`rhat.brmsfit()` passes `variable = pars, ...` to `as_draws_array()`, so
`variable` in the dots is R's "matched by multiple actual arguments"; any
other name reaches `.as_draws_list()`'s dots and is ignored. frmtmb refuses
every name but `inc_warmup`, as its other draws methods do.

Test `test-draws-no-stanfit.R`, "rhat() and neff_ratio() refuse an
argument they do not have": rellib-r27 fail=3 (the three
`expect_error()`s: `rhat(ds, variable = "b_x")`, `neff_ratio(ds, variable
= "b_x")`, `rhat(ds, nosuch = 1)` returned values) and an escaped
posterior warning "The ESS has been capped"; lane pass=27 fail=0
(`dev/parity4-out/t-base-nosf.log`, `t-wt-parity4-lib-nosf.log`).

## Item 3. 5264 brms#1828 `mo(x) * f`: compared, doc and test updated

brms 2.24.0 (`dev/parity4-mofac.R`, log `dev/parity4-out/mofac.log`,
three-level `f`, 300 rows, seed 1): `stancode(y ~ mo(x) * f)` writes
`mu[n] += (bsp[1]) * mo(simo_1, Xmo_1[n]) + (bsp[2]) * mo(simo_2,
Xmo_2[n]) * Csp_1[n] + (bsp[3]) * mo(simo_3, Xmo_3[n]) * Csp_2[n]`, with
`Csp_1` the indicator of `fb` (90 ones) and `Csp_2` of `fc` (97 ones);
its simo names `mox1`, `mox:fb1`, `mox:fc1` and bsp `mox`, `mox:fb`,
`mox:fc` are frmtmb's labels and fixef names (`Intercept fb fc mox mox:fb
mox:fc`). `mo(x):f` gives `Csp_1..3` for `fa, fb, fc` and `f + mo(x):f`
`fa:mox, fb:mox, fc:mox`, frmtmb's too. So 2.24.0 fits frmtmb's model.
`mo_term_entries()`'s doc (`R/frame.R`) now describes 2.24.0;
`test-mo-factor-re.R` checks the log density against brms's own program
for `mo(x) * f` and `mo(x):f` (gated) and the simo names on the three-level
factor directly (the two-level stand-in is gone). No behavior changed, so
no test can fail on rellib-r27; the gated tier runs it (below).

## Item 4. 5200 xbeta / zoib CDF slots: added

brms 2.24.0's `.family_xbeta()` and `.family_zero_one_inflated_beta()`
have `ad = c("weights", "subset", "index")`: brms refuses `cens()` and
`trunc()` on both. So `accepts_aterms` stays `"weights"`, and the direct
terms are refused by the acceptance check (the message is now "the
addition term `cens()` is not supported for this family" where it was
"need a family with a CDF"). The slots (`R/families-cdf.R`):

- `zoib_cdf_log()`: brms's `pzero_one_inflated_beta()`, `F = zoi (1 - coi)
  + (1 - zoi) B(q)` on [0, 1), each tail as its own mass plus its own beta
  tail.
- `xbeta_cdf_log()`: betareg's `pxbeta()`, which brms reads, the latent
  beta at `(q + kappa) / (1 + 2 kappa)` through `log_ibeta_two()`, with
  the complement formed on its own.

What reads them: an `xbeta()` component of a censored `mixture()` (a
mixture refuses `zero_one_inflated_beta()`, and `trunc()` on a mixture
is refused, so the zoib slot is read by no model), and the one-tail
slots `frmtmb_family()` derives. brms 2.24.0 has no model for the
censored mixture: its program calls `xbeta_lcdf()`, which it does not
define (review of 2026-12-06). The reviewer's check of the censored
mixture with interval rows: logLik -98.3791334573 against a reference
from `betareg::pxbeta()`/`dxbeta()`, 7.7e-15 relative.
`posterior_predict(output = )` keeps its closed forms on R's `pbeta()`.
Compat rows changed: `cens()` and `trunc()` on `xbeta` and
`zero_one_inflated_beta` (status `refused` unchanged; the reason text no
longer says "The family has no CDF").

Tests: `test-xbeta-zibb-hurdle-cum.R` "xbeta's CDF is pxbeta(), with the
mass at 0 in F(0)" and "a censored mixture() takes an xbeta() component"
(logLik within 1e-10 of a likelihood written from `stats::pbeta()`,
`dbeta()` and the brms reference density); `test-hurdle-nb-zoib.R`
"zero_one_inflated_beta's CDF is brms's pzero_one_inflated_beta()". On
rellib-r27: errors ("attempt to apply non-function", and the mixture's
"cens()/trunc() need a family with a CDF, and 'mixture(xbeta, beta)'
supplies none"); lane pass (counts below).

Accuracy, as measured. The tests' bound is 1000 x 64 ulps (1.42e-11)
relative on the log scale at their three parameter sets each. Against
the review's independent 384-bit reference over a wide grid
(`dev/reviews/parity4-rv-cdf.R`, `parity4-rv-blend.R`, logs
`dev/reviews/parity4-rv-out/cdf.log`, `blend.log`): xbeta worst 3.5e-11
relative (mu 1e-4, phi 1e-3, kappa 0.01, lF = -1.0e-4; 52 of 1680 points
above 1.42e-11), zoib worst 3.15e-9 relative on lF = -9.99e-11 (zoi
0.999, coi 1e-10, q near 1; 53 of 504 above), and the shared
`log_ibeta_two()` 1.2e-9 on the large tail at phi 1e4 (lS = -1.05e-8,
base code that `Beta()`'s slot reads too). Every one is below 1e-14
absolute in the log. My rerun of `parity4-rv-cdf.R` was stopped after
10 of its 120 blocks (about a minute a block under the round's load,
against 15 s on the review's run); the numbers above are the review's.

Fix round (review L7): `xbeta_cdf_log()` gave NaN for both tails at
q = 0 with kappa held at exactly 0 (`bf(kappa = 0)`), where kappa 1e-320
was finite. With a constant kappa of 0 a row at q <= 0 is now below the
support: lF = -Inf, lS = 0. Test "xbeta's CDF at 0 with kappa held at
exactly 0 is the beta's": fail=2 on the pre-fix lane build, pass after.

## Item 5. frmtmb.sample `test-pp-output.R` xbeta fixture: replaced

The xbeta comparison with brms now fits data drawn from xbeta (`mu =
plogis(0.2 + 0.6 x)`, phi 6, kappa 0.15, the 30 rows of `ppo_data()`,
seed 20261203), and `ppo_fit_draws(quiet = FALSE)` lets a warning of the
fit reach the test (the sampler's short run still warns and stays
quiet). The fit over 21 ulp perturbations of the interior `y` (`y (1 +
2e-15 k)`, k = 0..20, `dev/parity4-xbfix.R`, log
`dev/parity4-out/xbfix-r3.log`): "warned: 0 of 21 ; ll range
1.048051e-12". The fit barely places phi and kappa (the review's
`parity4-rv-xbfix.R`: phi 89.27 with a standard error of 2283.72, kappa
2.17 with 33.97; logLik -9.141 at kappa 0.15, -8.763 at the optimum), so
the test's comment says that: it is an interior point that rounding
does not move, which is what the comparison with brms needs.

## Item 6. 7701 `conditional_effects()` and `s(x, g, bs = "fs")`: fixed (BREAKING, user decision 2026-12-05: match brms)

brms 2.24.0 first (`dev/parity4-fsce.R`, 240 rows, three levels, seed
7701, `brm()` 2 chains of 1500, log `dev/parity4-out/fsce-base.log`):
default displays `x g x:g`; its `x:g` curve is each level's own curve,
its `g` display each level at the mean of `x` (0.527: -0.1523 -0.0882
0.1088), and `x` holds `g` at level a. Against frmtmb's ML fit of the
same data, at x = 0.1, 0.5, 0.9:

| level | brms x:g | frmtmb x:g (effects = "x:g") |
|---|---|---|
| a | 0.1065 0.0029 -0.4204 | 0.1160 0.0087 -0.4206 |
| b | 0.5915 0.0877 -0.2717 | 0.5976 0.0855 -0.2703 |
| c | 1.3131 0.3248 -0.3359 | 1.3142 0.3289 -0.3394 |

(posterior means against the ML estimate; the curves are the same
quantity). frmtmb listed `x` alone. `ce_lp_effects()` and `ce_lp_vars()`
(`R/conditional-effects.R`) no longer drop a smooth's grouping factor, so
the defaults are `x g x:g`, in brms's order. Tests:
`test-ce-default-effects.R` "a factor-smooth lists its factor, and each
level reads its curve" (rellib-r27: fail on the names and an error on the
`g` display; lane pass; both runs on the data of seed 7701, the test now
draws them with seed 20261205 so that no backlog number sits in a
shipped file, and the driver's run is the lane's result on it) and
`test-smooth-population.R`, whose assertion that `subject` is not offered
is flipped to brms's list.

## Item 7. Small parity

- **5177** fixed: `conditions = NULL` and `int_conditions = NULL` are the
  defaults of `conditional_effects()` on a fit and on draws, as in brms.
  Test `test-ce-options.R` "conditions = NULL and int_conditions = NULL
  are brms's defaults": rellib-r27 error (the refusal); lane pass.
- **5057** fixed: `smooth_newdata_levels()` (`R/predict.R`) turns a
  character grouping column of an `fs` or `re` smooth into a factor with
  the fitted levels (an unseen level keeps its own level, for
  `allow_new_levels = TRUE`). Test `test-smooth-population.R` "a
  character grouping column reads the fitted levels": rellib-r27 error
  "'names' attribute [2] must be the same length as the vector [1]"; lane
  pass. brms 2.24.0 was not rerun (the backlog's record of its `standata()`
  for the `re` case is the evidence).
- **7404** fixed: `summary()`'s mixture weights carry the delta-method SE
  and the logit-scale Wald interval mapped back (`summary_simplex_se()`,
  `R/methods-fit.R`). Two-component gaussian mixture, 160 rows, seed 3
  (`dev/parity4-theta.R`, log `dev/parity4-out/theta-r3.log`): theta1
  0.4313839, Est.Error 0.04819767, interval 0.3404425 to 0.5272002, from
  `fitted(dpar = "theta1")` as from `summary()`; the log odds' SE in
  `vcov(full = TRUE)` is 0.1964911. Test
  `test-mixture-weight-se.R` "summary() gives the weights fitted()'s SE
  and interval" (K = 2 and 3, within 1e-6 of `fitted()`): rellib-r27 fail
  (NA) and error; lane pass.
- **7684** already fixed: `update(fit, bf(y ~ x2))` keeps the stored
  `sigma ~ zz` on rellib-r27 (fixef `Intercept sigma_Intercept x2
  sigma_zz`, `dev/parity4-upd.R` and the triage's own spelling
  `dev/parity4-upd2.R`). The triage's evidence was `names(coef(f1))`,
  which is the list names `mu sigma`. `formula(f1)` prints `y ~ x2` alone;
  not followed up.
- **7687** fixed (BREAKING): a parameter given twice in `bf()` (formula,
  constant or equation, inside one call or on a built formula) replaces
  the earlier one with brms's message. brms 2.24.0 (`dev/parity4-brmsbf.R`):
  "Replacing initial definitions of parameters 'sigma'" for each of
  `bf(y ~ x, sigma ~ z, sigma ~ w)`, `bf(bf(y ~ x, sigma ~ z), sigma ~ w)`,
  `bf(bf(y ~ x, sigma = 1), sigma = 2)`, `bf(y ~ x, sigma = 1, sigma ~ w)`
  and `bf(y ~ x, sigma ~ z, sigma = 1)`, keeping the later; the lane gives
  the same message and definitions. Fix round (review M2, L5): a
  parameter that an `nlf()` body defines is replaced too, and the body
  dropped, as brms 2.24.0 does ("Replacing initial definitions of
  parameters 'b'", leaving a ~ 1 and b ~ 1) and as `+ lf(b ~ 1)` already
  did; and the message lists every replaced definition by brms's rule
  (`duplicated(fromLast = TRUE)` over the earlier, then the new
  definitions), so three formulas of `sigma` give "'sigma', 'sigma'" as
  brms gives (the review's `parity4-rv-brms.R`, which I reran before the
  fix: `dev/parity4-out/rv-brms-lane.log`). `sigma + sigma ~ x` is one
  name with no message, as brms reads the left side with `all.vars()`.
  Tests `test-brms-formula-priors.R` (fail=2 error=1 on the pre-fix lane
  build, pass=229 after), `test-distributional.R` and FN-8 of
  `test-portability.R`.
- **5153**: the stop "incorrect number of dimensions" is replaced by a
  refusal before the fit (`R/frame.R`), naming the `gp()` term and the
  level, which "has one distinct position, so it has no length scale to
  estimate". The first fix kept the 1 x 1 shape in `gp_corr()`, and the
  review showed that "fit" is its start point: level c's log length scale
  starts at -Inf, nlminb stops after 1 iteration and 2 evaluations, every
  sdgp is 1.33 with NaN standard errors, and levels a and b are never
  fitted (`parity4-rv-gp.R`, rerun: `dev/parity4-out/rv-gp.log`). The
  `gp_corr()` hunk is reverted (`R/covstruct.R` is the base file). brms
  2.24.0 fits the model from the length scale's prior (`Nsubgp_1 = 15 15
  1`); real support is filed MEDIUM for the gp owner with the review's
  diagnosis. `tests/testthat/test-gp-one-position.R` tests the refusal and
  that level c at x = 4, 5, 6 converges (code 0, logLik 11.9095504466):
  on the pre-fix lane build fail=1 error=1 (the model ran), after pass=6.

## Defects found, not fixed (filed)

- MEDIUM the beta families' digit loss on the tape (item 1), with the
  measured cost of the accurate form.
- MEDIUM `dirichlet()` digits (above).
- LOW 0.87.1's `log_dbeta_blend()` (xbeta's interior density) is NaN
  where `z` is subnormal at a small phi (`dev/parity4-bd0proto.R`, the
  `cur` column); xbeta meets it only at a subnormal kappa.
- LOW `lbeta_ad(2^-1074, 1)` is NaN: the ordering its weight sets to 0
  overflows `b / a` inside `lgamma_shift_diff()` (`dev/parity4-nanprobe.R`
  on rellib-r27).
- MEDIUM `gp(by =, scale = FALSE)` cannot fit a level with one distinct
  position (refused; brms fits it), with the review's diagnosis.
- Base issue, not filed and not edited: `test-codemeta.R` fails because
  `codemeta.json` says 0.87.0 and DESCRIPTION 0.87.1; main's tree is the
  same (`"version": "0.87.0"` beside `Version: 0.87.1`). Consolidation
  regenerates `codemeta.json`.

## Files touched

Core: `R/families.R` (the two CDF slots only, after the revert),
`R/families-cdf.R`, `R/pp-output.R` (doc), `R/compat.R` (two reasons),
`R/conditional-effects.R`, `R/predict.R`, `R/methods-fit.R`, `R/bf.R`,
`R/parse.R` (comment), `R/frame.R` (doc, and the one-position gp
refusal in the gp block build, gpjoint's area), `man/conditional_effects.Rd`,
`NEWS.md`; tests `test-xbeta-zibb-hurdle-cum.R`, `test-hurdle-nb-zoib.R`,
`test-mo-factor-re.R`, `test-ce-default-effects.R`,
`test-smooth-population.R`, `test-ce-options.R`,
`test-mixture-weight-se.R`, `test-brms-formula-priors.R`,
`test-distributional.R`, `test-portability.R`, new
`test-gp-one-position.R`. `R/covstruct.R` is back to the base file.
frmtmb.sample:
`R/methods-draws.R`, `R/conditional-effects-draws.R`,
`man/draws-diagnostics.Rd`, `NEWS.md`, tests `test-draws-no-stanfit.R`,
`test-pp-output.R`. `dev/test-backlog.md` (closed lines and the lane's
subsection). Lane scripts `dev/parity4-*`. `R/families-ordbeta.R` is
back to the base file.

## Runs

Single files, one per process, `dev/parity4-runtest.R` (lane library
first, then rellib-r27), all fail=0 error=0 warning=0: before the
revert test-ce-default-effects.R 20, test-smooth-population.R 43,
test-ce-options.R 34, test-ce-levels.R 108, test-gp-one-position.R 4,
test-mixture-weight-se.R 31, test-brms-formula-priors.R 221,
test-distributional.R 30, frmtmb.sample test-draws-no-stanfit.R 27;
after the revert test-xbeta-zibb-hurdle-cum.R 652,
test-hurdle-nb-zoib.R 107.

The first driver was stopped (the user's instruction, to save machine
hours) after 142 of its 580 ungated files, on the accurate density;
their logs are kept in `dev/parity4-out/ungated-r1/`. The only failure
among them was test-codemeta.R (base issue above).

Full driver `dev/parity4-drv.sh` on the final code of 2026-12-05 19:31
(the revert in), ended 2026-12-06 02:58:07 (log `dev/parity4-out/drv.log`):

- Ungated, one file per process, two at a time, `NOT_CRAN=true`,
  "PARITY4-UNGATED ran 580 of 580" (`dev/release/parity4-ungated.log`;
  the `lib:` lines read the lane's frmtmb, and the lane's frmtmb.sample):

  | package | files | pass | fail | err | skip | warn |
  |---|---|---|---|---|---|---|
  | frmtmb | 377 | 29958 | 4 | 0 | 253 | 0 |
  | frmtmb.coupling | 11 | 551 | 0 | 0 | 5 | 0 |
  | frmtmb.eam | 34 | 1859 | 0 | 0 | 5 | 0 |
  | frmtmb.latent | 14 | 704 | 0 | 0 | 2 | 0 |
  | frmtmb.learn | 16 | 474 | 0 | 0 | 13 | 0 |
  | frmtmb.ode | 11 | 549 | 0 | 0 | 1 | 0 |
  | frmtmb.sample | 93 | 4403 | 0 | 0 | 18 | 0 |
  | frmtmb.spatial | 8 | 551 | 0 | 0 | 6 | 0 |
  | frmtmb.survival | 16 | 833 | 0 | 0 | 0 | 0 |

  The four core failures: test-codemeta.R 1 (base issue above);
  test-message-uniqueness.R 2 ("duplicated message templates: Replacing
  initial definitions of parameters ''", the lane's second copy of the
  message beside `bform_replace_pars()`'s); test-portability.R 1 (FN-8,
  `expect_error(bf(y ~ x, sigma + sigma ~ x), "Duplicated")`, which the
  lane's replacement rule no longer refuses). The last three are the
  lane's and are fixed (below).
- Gated (`FRMTMB_BRMS_FIT_TESTS=true`), "PARITY4-GATED ran 6 of 6", all
  fail=0 err=0 skip=0 warn=0: test-mo-factor-re.R 48 (brms's own program
  for `mo(x) * f` and `mo(x):f`), test-xbeta-zibb-hurdle-cum.R 652,
  test-ordbeta.R 89, frmtmb.sample test-pp-output.R 71 (the new xbeta
  fixture against brms), test-draws-methods.R 179,
  test-draws-no-stanfit.R 27.
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32, the same on both:
  test-xbeta-zibb-hurdle-cum.R pass=652 fail=0 error=0 warning=1,
  test-hurdle-nb-zoib.R 107, test-ordbeta.R 89, test-mixture-weight-se.R
  31, test-gp-one-position.R 4, test-cdfs.R 243, test-ce-default-effects.R
  20, test-smooth-population.R 43, each warning=0. The one warning, in
  "xbeta fits a precise response, with its ends": "Large maximum absolute
  gradient at the optimum (0.138 at (Intercept))". The lane does not
  change xbeta's density or fit (after the revert it differs from the base
  by the `cdf_log` slot only). rellib-r27 under OpenBLAS 0.3.26 gives the
  same warning, "(0.138 at (Intercept))", in the same test (second
  driver below), so it is pre-existing.
- Sessions, "PARITY4-SESSIONS ran 27 of 27": frmtmb forward / reverse /
  preload pass 29958 / 30132 / 30242, fail 4 each (the same four
  files), err 0, warn 0; coupling 551, eam 1859, latent 704, learn 474,
  ode 549, sample 4403, survival 833, spatial 551 in all three orders,
  fail 0 err 0 warn 0. Every LEAK line carries "[with load of ...]" or
  "[extension session state]"; none is untagged.
- R CMD check --as-cran (`dev/parity4-check/`):
  - frmtmb: "Status: 1 ERROR, 2 NOTEs". ERROR: the tests, "FAIL 1 | WARN 0
    | SKIP 289 | PASS 29695", the one failure test-portability.R:220 FN-8
    (the lane's, fixed below). NOTE 1: examples with elapsed time over 5 s
    (frm_hazard_reads 20.95 s, ps 5.58 s, dharma_residuals 6.25 s); none
    of the three reads the code the lane changed, and lane-rules.md
    records this NOTE as load on this box. NOTE 2: the HTML manual's
    skipped V8 math check, the expected one.
  - frmtmb.sample: "Status: 1 NOTE", the V8 one.

The fix of the three core failures (`R/bf.R`): one message site,
`message_replaced_pars()`, which `bf_dots()` and `bform_replace_pars()`
both call; and `bf_dots()` reads a left side's names with `unique()`,
as brms's `validate_par_formula()` reads them with `all.vars()`, so
`bf(y ~ x, sigma + sigma ~ x)` is `sigma ~ x` with no message. FN-8 now
asserts that (`expect_silent()`, one pform named sigma). NEWS says it.

Second driver `dev/parity4-drv2.sh` on the fixed code, 2026-12-06
03:00:07 to 05:10:59 (log `dev/parity4-out/drv2.log`):

- brms 2.24.0 on `bf(y ~ x, sigma + sigma ~ x)`: 0 messages, one pform
  `sigma ~ x` (`dev/parity4-brmsbf2.R`), which the lane now gives.
- The bf() files on the lane, all fail=0 error=0 warning=0:
  test-portability.R 98, test-message-uniqueness.R 6,
  test-brms-formula-priors.R 221, test-distributional.R 30, test-nlf.R 83,
  test-update-pool.R 21, test-brms-surface-mixed.R 32.
- rellib-r27 under OpenBLAS 0.3.26 LAPACK, test-xbeta-zibb-hurdle-cum.R:
  pass=628 fail=0 error=3 warning=1. The warning is the 0.138 gradient
  warning above, so it comes with the base. The three errors are the
  lane's new tests, which need the lane's code: "cens(), trunc(), cs()
  with thres(gr = ) and osa are refused" (the base gives "need a family
  with a CDF" where the test now asks for the acceptance check's message),
  "xbeta's CDF is pxbeta(), with the mass at 0 in F(0)" ("attempt to apply
  non-function": the base has no `cdf_log` slot) and "a censored mixture()
  takes an xbeta() component" (the base refuses the model). They are the
  same three errors the base gave on R's reference BLAS when the tests were
  seen failing; not pre-existing failures.
- Core, one file per process, "PARITY4-CORE2 ran 377 of 377": pass 29961,
  fail 1, err 0, skip 253, warn 0; the one failure test-codemeta.R (base
  issue).
- R CMD check --as-cran of core (`dev/parity4-check2/`): "Status: 1 NOTE",
  the HTML manual's skipped V8 math check. The tests ran clean ("Running
  'testthat.R' [62m]", no failure), and the examples took 63 s with no
  timing NOTE: the earlier one is gone, as lane-rules.md expects of a NOTE
  that measures the machine's load.

The other eight packages' runs from the first full driver stand: the fix
is in `R/bf.R` alone, every extension reaches `bf()` through the same
function, and their suites and sessions already ran with the replacement
rule in (fail 0 in every one). frmtmb.sample's check ("1 NOTE", V8)
stands for the same reason.

Third driver `dev/parity4-drv3.sh`, fix round of the review of
2026-12-06, 06:25:21 to 12:07:46 (log `dev/parity4-out/drv3.log`):

- Records: `dev/parity4-xbfix.R` "warned: 0 of 21 ; ll range
  1.048051e-12" (`xbfix-r3.log`); `dev/parity4-theta.R` theta1 0.4313839
  0.04819767 0.3404425 0.5272002, log odds' SE 0.1964911
  (`theta-r3.log`).
- The changed files on R's reference BLAS, all fail=0 error=0 warning=0:
  test-xbeta-zibb-hurdle-cum.R 659, test-gp-one-position.R 6,
  test-brms-formula-priors.R 229, test-message-uniqueness.R 6,
  test-portability.R 98, test-distributional.R 30.
- The same under OpenBLAS 0.3.26 and 0.3.32 with LAPACK: the same counts,
  fail=0 error=0, and warning=0 except test-xbeta-zibb-hurdle-cum.R
  warning=1 on both, the pre-existing "Large maximum absolute gradient at
  the optimum (0.138 at (Intercept))" in "xbeta fits a precise response,
  with its ends" (rellib-r27 gives it under 0.3.26, second driver).
- Core, one file per process, "PARITY4-CORE3 ran 377 of 377": pass 29978,
  fail 1, err 0, skip 253, warn 0; the failure is test-codemeta.R.
- Core sessions, "PARITY4-SESSIONS3 ran 3 of 3": forward pass 29978,
  reverse 30152, preload 30262, fail 1 each, err 0, warn 0. Each
  session's one DETAIL FAIL is test-codemeta.R ("codemeta.json carries
  the version of DESCRIPTION", 0.87.0 against 0.87.1); there is no other
  failure, and no LEAK line without "[with load of ...]" or "[extension
  session state]".
- frmtmb.sample, one file per process, "PARITY4-SAMPLE3 ran 93 of 93":
  pass 4403, fail 0, err 0, skip 18, warn 0. Gated test-pp-output.R
  ("PARITY4-GATED3 ran 1 of 1"): pass 71, fail 0, err 0, skip 0, warn 0.
- R CMD check --as-cran of core (`dev/parity4-check3/`): "Status: 2
  NOTEs".
  - NOTE 1, examples over 5 s elapsed: `frm_hazard_reads` user 3.19,
    system 0.22, elapsed 10.75; `ps` user 2.28, system 0.15, elapsed
    5.22. CPU time (3.41 s and 2.43 s) is below 5 s for both; only the
    wall clock is over, so it is the machine's load. The same two
    examples across this lane's three checks (`frmtmb-Ex.timings`, user /
    system / elapsed): `frm_hazard_reads` 3.20 / 0.47 / 18.92, 3.29 /
    0.27 / 3.60, 3.04 / 0.38 / 12.09; `ps` 2.44 / 0.08 / 5.24, 2.62 /
    0.18 / 2.80, 3.15 / 0.11 / 7.59. The second check, on nearly the
    same code, had no NOTE. `frm_hazard_reads()` reads the package's
    source for `$` reads and touches none of the lane's code. The `ps()`
    example calls `bf()` and so runs `bf_dots()`, but with no repeated
    parameter, where the lane's code does what the base did; its CPU time
    moved by 0.7 s between checks while its wall clock moved by 4.8 s.
  - NOTE 2: the HTML manual's skipped V8 math check, the expected one.
  - The tests ran clean.

The other packages' runs from the first full driver stand for this
round's changes too: `R/bf.R`, `R/frame.R` (a refusal of a model that did
not fit), `R/families-cdf.R` (xbeta's CDF at a constant kappa of 0),
`R/compat.R` (reason text) and NEWS. Every extension reaches the first
three through the same functions, and their suites ran clean with the
replacement rule in; frmtmb.sample is rerun above.

## Commit message

```
frmtmb: xbeta/zoib CDFs, fs smooth displays, bf() repeats, brms parity

xbeta() and zero_one_inflated_beta() had no CDF slot, so a mixture()
with an xbeta() component and cens() stopped with "cens()/trunc() need a
family with a CDF, and 'mixture(xbeta, beta)' supplies none". They get
cdf_log slots: betareg's pxbeta(), which brms reads, the latent beta's
tails at (q + kappa) / (1 + 2 kappa) with the mass at 0 in F(0), and
brms's pzero_one_inflated_beta(), each tail its own point mass plus its
own beta tail. Against an independent 384-bit reference over 1680 xbeta
and 504 zoib points the worst errors are 3.5e-11 and 3.15e-9 relative on
the log scale, every one below 1e-14 absolute (the latter on a log CDF of
-1e-10); the tests hold 1.42e-11 relative at their parameter sets. The
censored mixture's logLik is within 1e-10 relative of a likelihood
written from pbeta() and dbeta() (400 rows, seed 41). brms 2.24.0 has no
model for it: its program calls xbeta_lcdf(), which it does not define.
A kappa held at exactly 0 gave NaN at q = 0; it now gives F(0) = 0.
brms 2.24.0 refuses cens() and trunc() on the two families alone (ad =
weights, subset, index), and frmtmb still does; the refusal now names
the addition term.

BREAKING: conditional_effects() left a smooth's grouping factor out of
its default displays. brms 2.24.0 lists it: x, g and x:g for s(x, g, bs
= "fs"), x and g for s(x) + s(g, bs = "re"), x, g and x:g for t2(x, g,
bs = c("tp", "re")), and x, z, g, x:z, x:g, z:g for s(x, z, g, bs =
"fs"); frmtmb now lists the same, and each level reads its own curve,
since re_formula = NA keeps every smooth. User decision 2026-12-05:
match brms. brms 2.24.0 (2 chains of 1500, 240 rows, seed 7701), x:g at
x = 0.1, 0.5, 0.9, level a: 0.1065, 0.0029, -0.4204; the frmtmb fit
0.1160, 0.0087, -0.4206.

conditional_effects() refused conditions = NULL and int_conditions =
NULL ("must be a named list, ... not NULL"), brms's defaults; both are
now the defaults, on a fit and on draws.

A character grouping column of an s(g, bs = "re") or s(x, g, bs = "fs")
smooth in newdata stopped mgcv with "'names' attribute [2] must be the
same length as the vector [1]"; it is now a factor with the fitted
levels, an unseen level kept for allow_new_levels = TRUE, as brms 2.24.0
reads it by label.

summary() of a mixture printed the weights with Est.Error and both
bounds NA. They now carry the delta-method SE and the logit-scale Wald
interval, fitted(dpar = "theta1")'s to 1e-6: on two gaussian components,
160 rows, seed 3, theta1 0.4313839, SE 0.04819767, 0.3404425 to
0.5272002.

gp(x, by = g, scale = FALSE) where a level of g has one distinct value
of x stopped with "incorrect number of dimensions". Keeping the block's
1 x 1 shape let the model run, but only to its start: the level's log
length scale started at -Inf, nlminb stopped after 1 iteration, and no
level was fitted. It is now refused before the fit, naming the term and
the level, which has no length scale to estimate. brms 2.24.0 fits it
from the length scale's prior (Nsubgp = 15 15 1); support is filed.

BREAKING: bf() refused a parameter given twice ("Duplicated dpar
formula"). brms 2.24.0's brmsformula() keeps the later definition with
"Replacing initial definitions of parameters 'sigma'", for a formula, a
constant, an equation or a parameter an nlf() body defines, inside one
bf() or on a built one, and names each replaced definition (three
formulas of sigma give 'sigma', 'sigma'); bf() now does the same, from
the one message site that + lf() uses too. The tests pin brms 2.24.0's
definitions and messages for the spellings measured on brms (five
repeats, three repeats in and on a built bf(), and the nlf() body). A
name repeated on one left side, sigma + sigma ~ x, is one
name, as brms reads it with all.vars().

brms 2.24.0 fixed brms#1828: its program for mo(x) * f with a
three-level f is bsp[1] mo(simo_1) + bsp[2] mo(simo_2) Csp_1 + bsp[3]
mo(simo_3) Csp_2 with Csp_1, Csp_2 the fb and fc indicators, which is
frmtmb's model and names. The doc and the test now compare the log
density with brms's own program for the factor.

The beta families stay on RTMB::dbeta(), which on the tape is 1.0e-11
off at phi 1e4 and 3.4e-8 at 1e8 against 256 bits (seed 20261205). A
deviance form at every phi with R's bd0() series held 1.8e-14 from phi
1e-8 to 1e8, but it tapes 537 operations a row against 53, and a Beta()
fit with (1 | g) took 5.1 times as long at n 10000 (76.86 s against
15.14 s, the same 31 iterations). The user's rule, 2026-12-05: keep it
only at 1.5 times a fit or less with the digits kept. The one cheap form
under that, 145 operations and 1.44 times, loses the same digits
(8.3e-12 at phi 1e4 against 4.5e-12), so the four families keep
RTMB::dbeta(), xbeta() its 0.87.1 form, and the digit loss and
dirichlet()'s (2.2e-12 at phi 1e4, 1.7e-8 at 1e8) are filed MEDIUM.

frmtmb.sample: BREAKING: rhat() and neff_ratio() took an argument they
do not have and ignored it: rhat(x, variable = "b_x") returned every
variable, where brms's rhat.brmsfit() errors (it passes variable = pars
and the dots to as_draws_array()). Both now call frm_check_dots() with
inc_warmup allowed, as the other draws methods do. test-pp-output.R
fitted xbeta() to a Beta(2, 3) with 0s and 1s put in, whose fit ran
along the ridge where phi and kappa grow together; it is now drawn from
xbeta (phi 6, kappa 0.15, seed 20261203). Those 30 rows barely place phi
(89, standard error 2284), but the fit stops at one interior point with
no warning over 21 ulp perturbations of y, logLik range 1.0e-12.
conditional_effects() on draws takes conditions = NULL and
int_conditions = NULL.
```
