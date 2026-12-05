# Lane ordbeta: brms 2.24.0's ordbeta family (round of 2026-12-03)

Base 51f65ffe (frmtmb 0.86.0). Brief:
`C:/Users/adf44/source/r/round-briefs/r087-ordbeta.md`. brms NEWS item
#1852. Libraries: lane `C:/Users/adf44/source/r/wt-ordbeta-lib` (core
and frmtmb.sample from this worktree), then `uplib-r87` (brms 2.24.0),
`rellib-r25`, the user library. Every log is under `dev/ordbeta-out/`
(gitignored); the numbers below are copied from those logs, and every
script is `dev/ordbeta-*.R`.

## Where it lives

Core, `R/families-ordbeta.R`. Under `dev/core-boundary.md` the rule's
question 2 decides it: a general family for a response in `[0, 1]`,
which users of every field meet, beside `Beta()`, `xbeta()` and
`zero_one_inflated_beta()` in core. No extension needed.

## What brms 2.24.0 does (measured, `dev/ordbeta-probe1.R`, log `probe1.txt`)

- dpars `mu`, `phi`, `xi`, `kappa`; `mu` links logit (default),
  probit, probit_approx, cloglog, cauchit; softit, identity and log
  refused. `link_phi` and `link_kappa` the positive set (default log),
  `link_xi` `"identity"` (default) or `"log1p"`; `link_xi = "log"`
  refused.
- Density (`fun_ordbeta.stan`, `dordbeta()`): `m = logit(mu)` whatever
  the link; `P(0) = plogis(xi - m)`, `P(1) = 1 - plogis(xi + kappa - m)`,
  interior `(plogis(xi + kappa - m) - plogis(xi - m)) dbeta(y, mu phi,
  (1 - mu) phi)`. Mean `pr_cont mu + pr_one`. Draws: one uniform picks
  the part, then `rbeta()` for the interior rows.
- Addition terms `weights`, `subset`, `index`; `cens`, `trunc` and `mi`
  refused ("Argument 'cens' is not supported for family
  'ordbeta(logit)'"). `mixture(ordbeta, ordbeta)` and
  `mixture(ordbeta, gaussian)` build; `nl = TRUE` builds; `mi()` as a
  predictor builds.
- Default priors: scalar `xi` `student_t(3, 0, 2.5)`, scalar `kappa`
  `gamma(0.01, 0.01)`, `phi` `gamma(0.01, 0.01)`; with a formula the
  intercept of `xi` (either link) and of a log-link `kappa` takes
  `student_t(3, 0, 2.5)`, of an identity-link `kappa`
  `gamma(0.01, 0.01)`. In a mixture the family's hook is not read:
  `xi1` `normal(0, 2.5)`, `kappa1` `gamma(2, 0.01)` (probe7).

## Item 1: the family (fixed: new)

`ordbeta()` with every slot: tape density, CDF (`pordbeta()`), mean,
variance, draws, starts, the fit-end check, links as brms's. Changes
outside the new file, each on its own line: registry line in
`R/families.R`; `osa_point_mass_families` (`R/predict.R`); the
weights check's three tables (`R/weights-unbounded.R`); compat rows
(`R/compat.R`, below); `R/links-brms.R` regenerated; `_pkgdown.yml`;
`R/links.R` (doc tables only).

The density is written on the log scale with the interior probability
as the exact product `plogis(b) (1 - plogis(a)) (1 - exp(-kappa))`,
`a = xi - m`, `b = a + kappa`. `m`, `mu` and `1 - mu` are read from the
linear predictor on the tape where the link has an exact form (logit,
probit_approx through `robust_logit()`, cloglog `1 - mu = exp(-exp(eta))`,
probit `pnorm(-eta, log.p = TRUE)`), and from `mu` elsewhere, held to
`+-1e300` off the tape so that `mu == 1` gives brms's limits.

Found and fixed during the lane, both seen before the fix:

- The first version read `m = qlogis(mu)` from `mu` and weighted the
  beta term by `1 - ib` on every row: at `mu == 1` (cloglog predictor
  above 3.6, probit above 8.3) every row was `NaN` where brms gives 0 at
  a row at 1 and `-Inf` elsewhere (`probe3.txt` before the fix: cloglog,
  14 rows at `mu == 1`, all `NaN`). Now the beta term is added on the
  interior rows only, and the logs come from the predictor.
- A `log1p` `xi` started below -1 from the shares, outside the link's
  range: "Starting value -1.642112 for xi is NaN through its log1p link"
  (`probe2.txt`). The start is now at least -0.5 under that link.

### Accuracy against brms and against 200-bit arithmetic

`dev/ordbeta-probe5.R`, seed 101, 2000 rows per link (600 at 0 or 1),
predictor sd 3, log `probe5.txt`. "Differ" is
`|ours - brms| / max(|brms|, 1) > 1e-10`:

| link | rows finite in both | differ | frmtmb max error vs 200-bit | brms max error vs 200-bit | brms `-Inf`, frmtmb finite |
|---|---|---|---|---|---|
| logit | 2000 | 0 | | | 0 |
| probit | 1989 | 39 | 3.03e-16 | 2.73e-03 | 6 (frmtmb error 1.98e-16) |
| probit_approx | 1971 | 56 | 2.21e-16 | 1.57e-03 | 16 (frmtmb error 5.19e-08) |
| cloglog | 1810 | 1 | 1.91e-16 | 3.44e-10 | 0 |
| cauchit | 2000 | 0 | | | 0 |

On every row where the two differ, frmtmb is the closer (39 of 39, 56 of
56, 1 of 1). Where brms is `-Inf` and frmtmb finite the 5.2e-08 is a
subnormal `mu` (below about 1e-300) read through `log()`; those rows
were measured before `p = mu` replaced `exp(log(mu))` and are not
rerun. brms's loss is filed as brms-58. At moderate draws
(`probe2.txt`, predictor sd 1.5): max relative difference 1.1e-13
(logit), 2.0e-12 (probit), 3.8e-13 (cauchit); means 7.6e-14 or less;
CDF 3.3e-16 or less, at q = -0.1, 0, 0.3, 0.7, 1, 1.2.

Tail case (`probe2.txt`): `mu = 0.5, phi = 5, xi = 40, kappa = 3,
y = 0.5`: frmtmb -39.52182, brms `-Inf`; exact
`-40 + log1p(-exp(-3)) + dbeta(0.5, 2.5, 2.5, log = TRUE)`, asserted in
test-ordbeta.R to 8 ulps.

Taped objective against the density written out from `eta` in doubles
(`probe3.txt`, seed 303, n = 200, intercept shifted by 0, 4, 9, 40):
relative difference 0 to 6e-16 at every finite point, gradient finite;
probit at +40 and cloglog at +9 and +40 are `-Inf` in both (`1 - mu`
below the doubles, so the beta term's second shape is 0).

### Draws

`ordbeta()$sim` at seed 7 is identical to `brms::rordbeta()` at seed 7,
1000 rows (`probe2.txt`), and test-ordbeta.R asserts it against the
algorithm written out.

## Item 2: vocabulary (fixed)

- `brms_vocabulary$families` gains `"ordbeta"` (own line), and the doc
  says brms 2.24.0. brms 2.24.0's other vocabulary, diffed against
  2.23.0's NAMESPACE and `family-lists.R`: no new `resp_*()` export (no
  new addition term), no new special; `links_dpars()` unchanged;
  `.family_*()` gains `ordbeta` only. The new exports are distribution
  functions (`dordbeta`, `pordbeta`, `qordbeta`, `rordbeta`,
  `dzero_one_inflated_beta`, `pzero_one_inflated_beta`, and `q*` / `r*`
  for twelve more families), which no vocabulary list covers: frmtmb
  exports no brms distribution functions. Not added.
- `R/links-brms.R` regenerated with `dev/famlink-gen-links.R` against
  brms 2.24.0 (`FRMTMB_BRMS_LIB`, a new override of the script's
  library path): the diff is the header's version, `ordbeta =
  "ordbeta"` in `brms_mu_link_source`, and ordbeta's set. No other
  family's set changed; `brms_no_mixture` unchanged (ordbeta may be a
  mixture component).
- `test-guardrail1.R`: test renamed "brms 2.24.0's", floor
  `skip_if_not_installed("brms", "2.24.0")`. Seen to fail on rellib-r25
  with brms 2.24.0 (`t-guardrail1-base.txt`): `test-guardrail1.R:170`,
  `Absent: "ordbeta"`, FAIL 1 PASS 41. Lane: PASS 42, FAIL 0
  (`t-guardrail1.txt`); the child process loaded the lane build (it
  resolved `brmsfamily('ordbeta')`).

## Item 3: parity (measured, tested)

### Log density identity with brms 2.24.0's Stan program (gated rows)

`tests/testthat/test-brms-likelihood.R` rows 16n and 16o (lane: 16h, 16i) (new),
`brms_lp_check()`, flat priors, rstan log_prob at frmtmb's estimate
(`t-brmslik-rows.txt`, `options(frmtmb.brms_lp_report = TRUE)`):

| row | model | brms lp minus frmtmb | frmtmb value | max gradient |
|---|---|---|---|---|
| 16n | `y ~ x, phi ~ x`, logit, seed 19, n = 300 | 2.84e-14 | -214.4279931 | 1.65e-04 |
| 16o | `y ~ x + (1 | g), kappa ~ x`, probit, joint, seed 20 | -2.84e-14 | -221.0599152 | 9.81e-14 (z block) |

### A brms fit of the same model (`dev/ordbeta-brmsfit.R`, log `brmsfit.txt`)

Seed 202, N = 600, 30 groups, `bf(y ~ x + (1 | g), phi ~ x)`; data
13.8% at 0, 24.0% at 1. brms 2.24.0, rstan, 4 chains of 2000, seed 1,
default priors (155.9 s). frmtmb ML fit of the same model.

1. `log_lik()` of the brms fit, 4000 draws x 600 rows, against
   frmtmb's density at each draw's `mu`, `phi`, `xi`, `kappa`: max
   absolute difference 5.33e-15, max relative 1.51e-15.
2. Estimates, frmtmb minus posterior mean, in posterior sd:

   | | frmtmb | posterior mean | sd | z |
   |---|---|---|---|---|
   | Intercept | 0.2603 | 0.2671 | 0.1152 | -0.058 |
   | x | 0.6724 | 0.6729 | 0.0401 | -0.012 |
   | phi_Intercept | 1.8905 | 1.8822 | 0.0716 | 0.116 |
   | phi_x | 0.4859 | 0.4825 | 0.0676 | 0.050 |
   | xi | -1.8275 | -1.8230 | 0.1311 | -0.034 |
   | kappa | 3.4006 | 3.3983 | 0.1500 | 0.015 |
   | sd(g) | 0.5476 | 0.5826 | 0.0899 | -0.390 |

   The sd shortfall is the ML shrinkage of a variance at 30 groups
   plus the posterior's right skew; not a finding.
3. `fitted()` against the posterior mean of `posterior_epred()`, in
   posterior sd per row: |z| median 0.025, max 0.127, mean z 0.005.
4. Predictive distribution, share at 0, share at 1, interior quantiles
   0.1 / 0.25 / 0.5 / 0.75 / 0.9: brms `posterior_predict()`
   0.1405, 0.2400, 0.1714, 0.3500, 0.5637, 0.7428, 0.8587; frmtmb
   `simulate(nsim = 400, seed = 9)` at the estimate 0.1372, 0.2374,
   0.1746, 0.3533, 0.5644, 0.7416, 0.8548. frmtmb's draws are at the
   point estimate, brms's over the posterior.

A first run of this script passed frmtmb's `bf()` to `brm()` (frmtmb
was attached after brms), and brms fitted a scalar `phi`
(`brmsfit-maskedbf.txt`); that run is not used. The script now calls
`brms::bf()`.

### brms defects found (filed in `dev/upstream-bugs.md`)

- brms-56: `posterior_predict(output = "probability" | "pit" |
  "density" | "quantile")` returns random draws for `ordbeta`
  (`probe7.txt`: values 0, 1 and in between where
  `pordbeta(0.5, ...)` = 0.323161 is expected).
- brms-57: a censored mixture with an ordbeta component writes calls to
  `ordbeta_lccdf()` / `ordbeta_lcdf()`, which it never defines
  (`probe7.txt`).
- brms-58: `dordbeta()` and `ordbeta_lpdf()` lose digits in the tails
  (table above).

## Item 4: mixtures, mi(), cens(), trunc()

| case | brms 2.24.0 | frmtmb |
|---|---|---|
| `cens()`, `trunc()` | refused | refused by the family's allow-list, compat rows `refused` |
| `y | mi()` | refused | refused in brms's words ("Argument 'mi' is not supported for family 'ordbeta'") |
| `mixture(ordbeta, ordbeta)` | builds | fits; log-likelihood equals the weighted sum of the components' densities to 1e-8 (test-ordbeta.R) |
| `mixture(ordbeta, gaussian)` with `cens()` | Stan code that does not compile (brms-57) | fits through ordbeta's CDF (`probe2.txt`; all rows uncensored there) |
| `ar()` (latent, post-link) | builds | refused by name, as for `Beta()`: "the AR part adds to the mean after the inverse link ..." (`probe8.txt`); `frm_sample()` samples it |
| `nl = TRUE` | builds | works (compat row, test-nl-family.R) |
| `weights()` | allowed | works; a weight of 2 equals a duplicated row (test-ordbeta.R) |
| `subset()` | allowed | works (test-ordbeta.R) |

The censored mixture is a case where frmtmb fits a model brms cannot
compile. The CDF is brms's own `pordbeta()`; I kept it rather than
refuse, because a refusal would need either removing the family's CDF,
which frmtmb's other post-fit outputs can read, or a mixture-specific
rule. Needs the user only if they want the brms behavior matched as
"refused".

## The weights check (found, fixed)

`ordbeta()` with `(1 | obs)` in `mu` and weights 1.2 ran away
(`dev/ordbeta-spike.R`, seed 20261203, n = 80, 12 rows at 0 and 24 at
1, log `spike.txt`, lane build before the weights edit): logLik
3.66586e+41 with `phi`'s log intercept at 124, one gradient warning;
`Beta()` on the same design is refused. Profile at weights 1.2, the
Laplace logLik at log phi 2, 4, ..., 12: -70.4586, -60.1806, -50.3264,
-41.3304, -32.5022, -23.6984; the last steps rise 4.40 per unit, the 44
interior rows' excess 8.8 times the rate 1/2. At weights 0.9 the fit is
finite (-53.277). ordbeta now joins `unbounded_spike_dpar` (`phi`),
`unbounded_point_mass` (`c(0, 1)`) and `unbounded_spike_rate`
(`phi = 0.5`); the refusal's point-mass sentence no longer says the
mass "reads neither mu nor" the spike dpar, which ordbeta's does not
hold for mu. test-ordbeta.R asserts the refusal at 1.2 and a finite fit
at 0.9; test-weights-unbounded.R passes (210).

## The fit-end check

With no row at 1 the likelihood rises with every row's `kappa`; with no
row at 0 it rises as every row's `xi` falls with `xi + kappa` held.
Since the review (`dev/reviews/2026-12-03-ordbeta-fix.md`, items 1 to
3) the check counts only positive-weight rows and warns only on an
exact direction of rise: for `kappa`, some `d` with `X d > 0` on every
interior row; for `xi`, a fall `u > 0` that `kappa`'s design can add
back for every step (identity links: `u` in its column space;
otherwise a saturated `kappa` design with `u`, and under log1p `xi`'s
rows, constant within its rows). The first version's condition (two
constant columns) was not a proof for `kappa ~ 1 + x` under the log
link, and missed `kappa ~ 0 + g` and `kappa ~ 0 + xp`. Under log1p the
message says `xi` runs to -1. test-ordbeta.R asserts the warnings
(intercepts, weight-0 rows at 1, `kappa ~ 0 + g`, `kappa ~ 0 + xp`,
log1p) and the absent cases (both ends present, `kappa` held, `xi`
held, `kappa ~ 0 + x` of both signs).

Round 2 of the review (same record, "Round 2"):
- The no-0 proof's non-identity branch now requires a plain `kappa`
  predictor (and, under log1p, a plain `xi`): no group-level term,
  offset or smooth. Seeds 31 and 32 of the review's probe K have a
  finite maximum and gave a false warning before this.
- A prior with a density or a finite bound on `kappa` (or `xi`, in the
  no-0 case) skips the warning.
- The row keys are integer codes: at n = 1e5 with a 50-level factor
  the check takes 0.61 s to 0.92 s, against 13.98 s to 15.60 s before
  (`dev/ordbeta-out/timing.txt`).

`var_fn` is now the law of total variance with nonnegative terms
(review item 5): the review's case `mu = 1 - 1e-12`, `xi = -1`,
`kappa = 1e-300` had relative error 1.48e-4 before, and is within
1000 ulps of `p0 (1 - p0)` now.

## frmtmb.sample

`brms_family_prior()` gains ordbeta's hook (own lines). Seen to fail
with the base frmtmb.sample and the lane core
(`t-sample-dpd-basesample.txt`): FAIL 4, e.g. "kappa: brms gamma(0.01,
0.01), frmtmb gamma(2, 0.01)" and "xi: brms student_t(3, 0, 2.5),
frmtmb normal(0, 2.5)". Lane: PASS 68, FAIL 0 (`t-sample-dpd.txt`).
Roxygenising frmtmb.sample on this machine rewrites
`man/frmtmb-draws-deprecated.Rd` (`posterior_samples(model, ...)`, from
brms 2.24.0's generic); that change is not this lane's and was
restored to HEAD.

## Ported brms-suite rows (not edited; for the regeneration)

New in brms 2.24.0's tests for ordbeta: tests.families.R (links,
`link_phi`, `print()`, `$closed`, `$ybounds`, `$type`, `$dpars`,
`$include`), tests.log_lik.R:583, tests.posterior_epred.R:232,
tests.posterior_predict.R:234, tests.stancode.R:999. On frmtmb's
`ordbeta()` (`dev/ordbeta-probe9.R`, `probe9.txt`): the link rows,
`link_phi` and `print()` pass; `$dpars` passes; `$closed`, `$ybounds`,
`$include` are `NULL` and `$type` is `"continuous"`, the same
"cannot transfer" as xbeta's rows families:107 to 122 of brms 2.23.0.
Filed in `dev/test-backlog.md` for the ledger run.

## Not done, and why

- No brms distribution functions (`dordbeta()` and so on): frmtmb
  exports none for any family.
- The equivalence survey (`dev/equiv-data/`) was not remeasured: no
  recorded pair involves ordbeta, and nothing else in the lane changes
  an existing family's likelihood.
- `latres_mu_range()`'s unit list does not name ordbeta: `frm()`
  refuses the post-link AR part for it, and under `frm_sample()` a
  mean outside (0, 1) is `NaN` through `m = log(mu) - log1p(-mu)` on
  every row, with no constant-zero weight that RTMB could fold.

## Tests (counts generated from the logs; full suites below)

Run one file per process before the driver (lane build, brms 2.24.0,
logs `dev/ordbeta-out/t-*.txt` and `dev/ordbeta-out/aff/`), all fail 0,
error 0, warn 0: test-ordbeta 74 pass; test-guardrail1 42;
test-weights-unbounded 210; test-simulate-density 644; test-nl-family
336; test-mi-families 195; test-brms-families 1304; test-compat 889;
test-families 252; test-optstart 69; test-newdata-aterms 67;
test-hurdle-nb-zoib 89; test-cdfs 234; test-compat-extensions 2;
test-registry-helper 10; test-xbeta-zibb-hurdle-cum 606;
test-brms-suite-families 0 (ungated, skips at file level);
frmtmb.sample test-default-priors-dpar 68. Gated rows 16n and 16o (lane: 16h, 16i):
4 and 3 pass.

### Driver 1 (`dev/ordbeta-driver.sh`, 2026-12-03 15:12 to 22:23)

Per-file tier, core and all eight extensions, ungated
(`dev/release/ordbeta-par.log`): 565 of 565 files ran; pass 38158,
fail 16, error 0, skip 295, warn 0. The 16 failures:

- mine, 4, fixed below: test-bracket-access.R 2 (`$` reads on a
  local named `lp` in `fam_ordbeta()`, a hazard container name), and
  test-message-uniqueness.R 2 (my `valid_y` message had zoib's template
  ": response must be in [0, 1]").
- other lanes' (the CI failures at fa9d0a46 with brms 2.24.0):
  test-brms-likelihood.R row 22c 2 (ordinal), test-pooled-anova.R 3
  (misc), frmtmb.sample test-draws-spellings.R 1 (ppout),
  frmtmb.survival test-cox-bhaz.R 6 (cox).

Sessions (`dev/release/ordbeta-sess.log`), 27 of 27: every package
fails 0 but core 9 (the same four files as above, mine 4 of them),
frmtmb.sample 1 (draws-spellings) and frmtmb.survival 6 (cox-bhaz), in
each of the three orders; warn 0 everywhere. Core counts files=352/365:
the 13 not counted are the file-level gated files (the ten
test-brms-suite-*.R, test-latres-newrow-brms.R,
test-linpred-layers-brms.R, test-me-newdata-brms.R), which give 0
tests in the per-file tier too. No LEAK line is untagged.

OpenBLAS with LAPACK: test-weights-unbounded 210, test-simulate-density
644, test-nl-family 336, all clean on 0.3.26 and 0.3.32. test-ordbeta
74 pass but WARN 1 on both: "Standard errors are not available for 2 of
11 parameters. xi2_(Intercept), kappa2_(Intercept)" from the mixture
test (line 300). Under R's reference BLAS the same fit does not warn.
The second component's cutpoints run out along a flat direction, so
whether the SE check calls it flat is the rounding. The test now
allows that one warning (fixed below).

Gated tier (`dev/release/ordbeta-gated.log`), 5 of 5:
test-brms-likelihood 561 pass, 2 fail (row 22c, ordinal);
test-brms-suite-families 84; test-guardrail1 42; frmtmb.sample
test-default-priors-dpar 68 and test-brms-suite-families 84; skip 0,
warn 0.

R CMD check --as-cran (`dev/ordbeta-check/check-core.txt`,
`check-sample.txt`): core "Status: 1 ERROR, 1 NOTE": the tests, FAIL 6
(test-bracket-access.R:200, mine; test-brms-likelihood.R:1675 and :1676,
row 22c; test-pooled-anova.R:57, :59, :68); the NOTE is the V8
math-rendering note on the HTML manual. frmtmb.sample "Status: 1 ERROR,
1 NOTE": FAIL 1, test-draws-spellings.R:306 (ppout); the same NOTE.

### Fixes after driver 1, and their reruns

- `R/families-ordbeta.R`: every list read is `[[ ]]`, the local `lp`
  is `pr`; the response message is "ordbeta: the response must be in
  [0, 1], where 0 and 1 are read through the cutpoints".
- `test-ordbeta.R`: the mixture fit is wrapped in
  `allow_warnings(..., "Standard errors are not available for")`.
- Reruns, lane build (`dev/ordbeta-out/fix/`): test-ordbeta 74,
  test-bracket-access 36, test-message-uniqueness 6, test-guardrail1 42,
  all fail 0, warn 0. OpenBLAS 0.3.26 and 0.3.32 with LAPACK
  (`dev/ordbeta-out/openblas2-*`): test-ordbeta 74, fail 0, warn 0.
- PENDING: `dev/ordbeta-driver2.sh`, R CMD check --as-cran of core
  again (`dev/ordbeta-check/check-core2.txt`). frmtmb.sample is not
  rechecked: none of the fixes touches it or anything it reads.

## Lane misc's stanli question

Lane misc's item 5 ("stanli backend: NOTHING TO ADD",
`frmtmb-wt-misc/dev/misc-findings.md`) found no frmtmb vocabulary list
of brms backends, and its worktree has no change to
`R/brms-vocabulary.R`. This lane's change to that file is the
`ordbeta` line and the doc's version only.
