# Lane ordbeta: answers to the review of 2026-12-03

Review: `dev/reviews/2026-12-03-ordbeta.md` (SHIP, 7 LOW). Lane build
`wt-ordbeta-lib`, brms 2.24.0. Logs under `dev/ordbeta-out/`.

The new assertions were run on the lane build before the fix
(`dev/ordbeta-out/t-ordbeta-prefix2.txt`): FAIL 5, one for each of
items 1, 2 (two designs), 3 and 5. The absent case of item 2 passed.
After the fix (`dev/ordbeta-out/fix2/`), every run below is fail 0,
error 0, warn 0: test-ordbeta 81 pass, test-weights-unbounded 210,
test-bracket-access 36, test-message-uniqueness 6, test-compat 889,
frmtmb.sample test-default-priors-dpar 68.

1. **Weight-0 rows.** Fixed. `ordbeta_fit_check()` now counts only rows
   with a positive weight (`pos`), for the 0s, the 1s and the interior
   rows that the proof reads. Test: "the no-1 warning counts only rows
   with a positive weight" (weight 0 on every row at 1). It failed
   before the fix.

2. **Designs without a constant column.** Fixed with exact conditions;
   no heuristic.
   - No 1: the check warns when some direction `d` of `kappa`'s fixed
     coefficients gives `X d > 0` on every positive-weight interior row
     (`ordbeta_rising()`). A row at 0 does not read `kappa`, and an
     interior row's probability rises with its own `kappa` under every
     link of `kappa`'s set. So the log-likelihood rises along `d` at
     every point and for ever. The candidates are the least-squares `d`
     of `X d = 1`, which gives exactly 1 for an intercept and for a
     factor coded without one, and each column and its negative, which
     covers a covariate of one sign. Each candidate is checked on the
     rows with a margin, `min > 1e-8 max`, so a warning is a proof.
   - No 0: the check warns when `xi` can fall by `u > 0` on every
     positive-weight row while `kappa` rises by the same `u` for every
     step (`ordbeta_xi_falls()`). The rows at 1 then keep
     `xi + kappa`, and every interior row gains. Under identity links
     this holds when `u` (the least-squares fit of 1 in `xi`'s design)
     is positive and lies in `kappa`'s column space. Under a log,
     softplus or squareplus `kappa`, `kappa`'s design must be saturated
     in its rows and `u` constant on them. Under a log1p `xi`, the
     rows of `xi`'s design must also be constant within those rows.
     The old condition, two constant columns, was not a proof for
     `kappa ~ 1 + x` under the log link: `kappa + t` is not reachable
     there. That design now gives no warning.
   - Undecided designs, such as a positive combination of two
     mixed-sign columns, give no warning. The fit's boundary message
     still names the parameter. This is documented in `?ordbeta`
     ("Data with no 0 or no 1") and in the check's own doc.
   - Tests: `kappa ~ 0 + g` and `kappa ~ 0 + xp` with `xp > 0` warn;
     both failed before the fix. `kappa ~ 0 + x` with `x` of both signs
     gives no ordbeta warning (the absent case). The earlier absent
     cases still pass: both ends present, `kappa` held, `xi` held.

3. **log1p xi.** Fixed. The message says "xi runs to -1, the end of its
   log1p link". Test: "under a log1p link xi runs to -1". It failed
   before the fix with "runs to -Inf".

4. **Probit and cloglog tails.** The wording is fixed; the code is
   unchanged. The points come from `dev/ordbeta-probe10.R`:
   - `mu` rounds to 1 from eta 8.2924 (probit) and 3.6225 (cloglog).
   - `1 - mu` is below the smallest double from 38.4674 (probit) and
     6.6136 (cloglog).

   NEWS now says that the rows at 0 and 1 stay exact however far `mu`
   saturates. A row between 0 and 1 stays finite from 8.29 to 38.47
   (probit) and from 3.62 to 6.61 (cloglog), and is `-Inf` beyond, as
   in brms.

   I did not take the log-shape beta density. It is cheap to write,
   `lgamma(1 + b) - log(b)` with `log(b)` from `pnorm(-eta, log.p)`.
   But it changes the interior density at every point, including at
   `phi` 1e8, where the lgamma terms are about 1e9, and proving it
   exact there needs its own 200-bit sweep. Not cheap and exact, so
   only the wording changed.

5. **Variance digit loss.** Fixed, not filed. `var_fn` is now the law
   of total variance over the three parts, with every term
   nonnegative:
   `pc mu q / (1 + phi) + p0 m1^2 + p1 (p0 + pc q)^2 + pc (mu p0 - p1 q)^2`.
   Here `q = 1 - mu` comes from the predictor or from `1 - mu`, which
   is exact for `mu >= 1/2`. Test: the review's case, `mu = 1 - 1e-12`,
   `xi = -1`, `kappa = 1e-300`, against `p0 (1 - p0)` to 1000 ulps.
   Before the fix the relative error was 1.48e-4. The integral test of
   the variance still passes.

6. **Documentation.**
   - `?ordbeta`, section "Addition terms", and NEWS now say that a
     `mixture()` with an ordbeta component takes `cens()` when its
     other components do. The help also gives the convention: left
     `P(Y <= y)` includes the mass at 0; right `P(Y > y)` excludes the
     mass at 1. It also says that brms 2.24.0 accepts the model but
     cannot compile it.
   - The compat note on `cens()` and `trunc()` × ordbeta now reads:
     "The family's CDF is read only for cens() on a mixture() with an
     ordbeta() component, which brms 2.24.0 accepts and cannot compile;
     trunc() on a mixture() is refused."
   - `?frm_sample`, "Default priors": the `kappa` row names `ordbeta()`
     beside `xbeta()`; a new row gives `xi` of `ordbeta()`
     `student_t(3, 0, 2.5)` (natural); a paragraph gives the formula
     case and the mixture exception.
   - The banner "brms 2.23 defaults" is not changed. brms 2.24.0's
     default priors differ from 2.23.0's only by ordbeta's hook:
     `priors.R` changes only docs and `set_prior()`'s argument check,
     and `family-lists.R` adds only ordbeta. With this lane's change,
     frmtmb.sample's defaults are 2.24.0's in this tree. Two other
     lanes still move them. Lane compois edits `sample.R`: it drops the
     `nu` to `shape` class mapping because the dispersion takes brms's
     name. Lane misc's `refcat = NA` mixtures have brms defaults
     (`logistic(0, 1)` on each `theta<k>` intercept), and that lane
     left the case as an open decision. The banner should change at
     consolidation, once both are in.

7. **Mixture components and the exact tail.** Filed LOW in
   `dev/test-backlog.md`, "From lane ordbeta": "A `mixture()`
   component gets no linear predictor, so it loses the exact tail of
   its mean". It cites probe H; the owner is the mixture objective.

## Files changed by these fixes

`R/families-ordbeta.R` (fit-end check, `ordbeta_rising()`,
`ordbeta_all_pos()`, `ordbeta_xi_falls()`, `var_fn`, help sections, a
long line), `man/ordbeta.Rd`, `NEWS.md`, `R/compat.R` (the note),
`extensions/frmtmb.sample/R/sample.R` and `man/frm_sample.Rd` (the
table), `tests/testthat/test-ordbeta.R` (four tests),
`dev/test-backlog.md`, `dev/ordbeta-probe10.R`, this file.

## Round 2 (answers to the short check of 2026-12-04)

The four new assertions were run on the lane build before this round's
fix (`dev/ordbeta-out/t-ordbeta-prefix3.txt`): FAIL 4, seeds 31 and 32,
and both priors. After it (`dev/ordbeta-out/fix3/`), every run is fail
0, error 0, warn 0: test-ordbeta 89 pass, test-weights-unbounded 210,
test-bracket-access 36, test-message-uniqueness 6, test-compat 889, and
frmtmb.sample test-default-priors-dpar 68.

1. **Group-level terms (MEDIUM, fixed).** `ordbeta_xi_falls()` returns
   `FALSE` in its non-identity branch unless `kappa`'s predictor is its
   fixed design alone. Under a log1p `xi`, the same applies to `xi`.
   `ordbeta_lp_plain()` decides that: no group-level `Z` columns, no
   offset, no smooth, gp(), mo(), me(), mi() or cs() part.
   - The identity-identity branch keeps its proof with any of these:
     the move is `-t u` on `xi` and `+t u` on `kappa` through the fixed
     coefficients, linear, whatever the other terms hold.
   - Offsets are excluded with the group-level terms. With
     `kappa = exp(X b + off)`, a constant added to `kappa` within a
     design row needs a different `b` per row, the same gap.
   - `ordbeta_rising()` needs no such condition, and it has none. A
     fixed shift `d` with `X d > 0` on every interior row raises every
     row's linear predictor by `t (X d)_i`, whatever the group-level
     terms, offsets or smooths add. Every link of `kappa`'s set is
     increasing, a row at 0 does not read `kappa`, and an interior row
     rises with its own `kappa`. So the log-likelihood rises along `d`
     from any point, for any value of the random effects. The
     reviewer's table agrees, `kappa ~ 1 + offset(off)` included.
   - Tests: the reviewer's probe K data, seeds 31 and 32
     (`bf(y ~ x, kappa ~ 1 + (1 | g))`, no row at 0): no ordbeta
     warning. Both failed before the fix.
   - `?ordbeta` now names this case as undecided, with its finite
     maximum.

2. **Priors (MEDIUM, fixed).** The check resolves `fit$prior` with
   `resolve_prior_input()` and skips the no-1 warning when an entry
   with a proper density or a finite bound
   (`ordbeta_prior_acts()`: every kind but `"flat"`, or a finite `lb`
   or `ub`) covers any coefficient of `kappa`. The no-0 warning is
   skipped for `kappa` or `xi`.
   - The rule counts any coefficient of the parameter, not only those
     the direction moves. frmtmb's Intercept prior is on the centered
     intercept, `b0 + means_X'b`, which a move of any column changes.
     Reading the direction's support coefficient by coefficient would
     need that centering in the check. Skipping on a prior elsewhere
     on the parameter can only miss a warning; it cannot give a false
     one.
   - A flat `""` prior gives no entry, so it does not skip
     (`dev/ordbeta-probe11.R`, `dev/ordbeta-out/probe11.txt`).
   - Tests: no row at 1 with `set_prior("normal(1, 0.5)", class =
     "kappa")`, and with that density on `kappa`'s intercept: no
     warning, and a finite standard error of `kappa`. Both failed
     before the fix. The absent case, a prior on `mu`'s slope only,
     still warns.
   - `?ordbeta` says that `frm()` fits such data through a prior, as
     brms does, without the warning.

3. **Cost (LOW, fixed).** The row keys are now exact integer codes
   (`ordbeta_row_groups()`): `match()` on each column's doubles,
   combined and renumbered a column at a time. `dev/ordbeta-timing.R`
   (log `dev/ordbeta-out/timing.txt`), n = 1e5, `kappa ~ 0 + f` with 50
   levels, `xi ~ 1`, the old and new code interleaved in one process,
   minimum of 3 rounds:

   | case | old | new | same answer | same partition |
   |---|---|---|---|---|
   | log link | 13.98 s | 0.920 s | yes | yes, 50 groups |
   | log1p `xi` | 15.60 s | 0.610 s | yes | yes, 50 groups |

   The control, new against new, read 0.78 and 1.49. At these sizes
   that is the machine's load. The check is now under 1 s against the
   fit's 218 s.

Files changed in this round:
- `R/families-ordbeta.R`: `ordbeta_fit_check()`, `ordbeta_xi_falls()`,
  the new `ordbeta_row_groups()`, `ordbeta_lp_plain()` and
  `ordbeta_prior_acts()`, and the help section.
- `man/ordbeta.Rd`.
- `tests/testthat/test-ordbeta.R`: 2 tests.
- `dev/ordbeta-probe11.R`, `dev/ordbeta-timing.R`, this file.
