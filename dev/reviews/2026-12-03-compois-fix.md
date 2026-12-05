# Lane compois: fix round 1, answers to the review of 2026-12-04

The review is `dev/reviews/2026-12-03-compois.md`. Logs are in
`dev/compois-out/fix1/` (gitignored) unless named otherwise. "Pre-fix"
is the lane build the review read; the probe
`dev/compois-fix1-prefix.R` loads the current lane build and puts the
pre-fix function back, so a new test is seen failing on the code it
fixes.

## HIGH 1. Lower-tail windows of small mass returned the floor: fixed

`compois_cdf_sum()` (`R/families-cdf.R`) now takes each tail's own sum
where that tail is the small one, and the other tail as its complement:

- below the median, `log F` is the sum of the masses `0..q`, normalized
  by the window's total where the window covers the upper mass, and
  `log S = log1m_exp(log F)`, which keeps the digits of a small `F`;
- above the median, `log S` is the upper sum (the share of the total
  where the window covers, otherwise the old blend), and
  `log F = log1m_exp(log S)`.

A smooth weight on `log F` between `log 0.4` and `log 0.6` joins them;
both forms are exact there.

The reviewer's rows (`compois-rv-d.R`, `rv-d-after.txt`), against the
long series:

| row | reference | pre-fix | now |
|---|---|---|---|
| compois (5, 50), left y = 1, trunc(1, 16) | -100.765881 | -690.775528 | -100.765881 (-9.3e-12) |
| compois (5, 50), interval (0, 1] | -100.765881 | -690.775528 | -100.765881 (-9.3e-12) |
| com_poisson (5, 50), left y = 1, trunc(1, 16) | -83.206205 | -690.775528 | -83.206205 (0) |
| com_poisson (5, 50), interval (0, 1] | -83.206205 | -690.775528 | -83.206205 (-1.4e-14) |

All 40 rows of the probe (both families, four parameter sets, five
windows) are within 9.3e-12 (compois) and 1e-13 (com_poisson). Inside
RTMB's Laplace region (`compois-rv-e.R`, `rv-e-after.txt`, mean/mode
150, dispersion 10, interval `(lo, lo + 1]`):

| lo | 0.86.0 (compois) | pre-fix (compois / com_poisson) | now (compois / com_poisson) |
|---|---|---|---|
| 120 | -1.03e-6 | -2.9e-7 / -8.6e-10 | -2.85e-7 / -1.0e-12 |
| 115 | -1.08e-6 | -4.8e-4 / 4.5e-5 | -3.35e-7 / -1.0e-12 |
| 110 | -1.13e-6 | -633 / -634 | -3.84e-7 / 9.9e-14 |

com_poisson is now exact. compois keeps 3.8e-7: its distribution is
defined by TMB's rate solve (`calc_loglambda()`, which reads the
Laplace constant's derivative), and the reference solves for the exact
mean. The row is exact for frmtmb's own mass function.

Lane trunc's rule. `log_window_two()` in `frmtmb-wt-trunc` (read, not
edited) takes a window in the small tail at the lower edge: `S(lo) -
S(hi)` where `S(lo) <= 1/2`, `F(hi) - F(lo)` otherwise. The base takes
the large tail. Each needs, in the lower tail, either `log F` exact
(trunc) or `log S` near 0 with the digits of `-F` (base), and in the
upper tail the mirror. The new slots give all four.
`dev/compois-fix1-truncrule.R` puts trunc's function into the lane
build: the reviewer's 40 rows are within -9.34e-12 to 9.95e-14
(`trunc-d.txt`), the Laplace rows are the same as above
(`trunc-e.txt`), and test-compois.R (77) and test-com-poisson.R (72)
pass with no failure (`trunc-t1.txt`, `trunc-t2.txt`).

Tests: "compois's lower-tail windows keep their digits"
(`test-compois.R`) and "com_poisson's lower-tail windows keep their
digits" (`test-com-poisson.R`), with the reviewer's rows and the
`(110, 111]` row at 150, 10. On the pre-fix code each fails all 3 of its
assertions (`prefix-compois.txt`, `prefix-com-poisson.txt`).

## MEDIUM 1. The broad upper-tail survivor: fixed

The window is now `40 sqrt(max(q))` terms, at least 100 and at most
4000, from the data `q` of the call: about 6 sd for a dispersion down to
0.02, which is what a survivor of 1e-3 needs past `q`. The geometric
bound stays as the remainder, and the share form is used only where it
is below 1e-14 of the sum. `rv-e-after.txt`:

| family | mu | dispersion | max abs error in log S (pre-fix) | now | brms 2.24.0 |
|---|---|---|---|---|---|
| com_poisson | 3000 | 0.05 | 9.87e-3 | 6.0e-14 | 9.5e-13 |
| com_poisson | 1000 | 0.15 | | 5.3e-14 | 6.2e-13 |
| com_poisson | 100 | 0.02 | 8.63e-4 | 1.1e-10 | 9.7e-13 |
| com_poisson | 20 | 0.01 | | 3.3e-9 (S 7.6e-3, the complement) | 9.9e-13 |
| compois | 3000 | 0.05 | 9.54e-3 | 1.1e-9 | n/a |

compois at mean 3000, nu 0.05, q 4225 on 0.86.0: 4.96e-3
(`dev/compois-fix1-surv.R`, `surv-before.txt`); now 1.14e-9
(`surv-after.txt`). At mean 100, nu 3, q 117 (the Laplace region):
5.8e-4 on 0.86.0, 3.5e-7 now (TMB's rate solve, as in HIGH 1).

Cost, measured (`dev/compois-fix1-cost.R`, `cost-before.txt`,
`cost-after.txt`; 400 rows, 200 right-censored, compois, nu 0.5):

| counts near | window | tape | 20 objectives | 20 gradients |
|---|---|---|---|---|
| 20 (max q 38) | 100 / 247 | 0.14 s / 0.23 s | 0.02 s / 0.02 s | 0.28 s / 0.34 s |
| 3000 (max q 3921) | 100 / 2505 | 2.23 s / 3.48 s | 0.05 s / 0.16 s | 2.50 s / 4.47 s |

(0.86.0 / now.) The cap of 4000 terms is the cost cap. Above it, or for a
dispersion below about 0.02, the geometric bound covers the rest: the
backlog item that said "LOW 1.27e-4" is replaced by one that states
this cap and its cost (`dev/test-backlog.md`, "From lane compois").

Tests: "compois's survivor of a broad distribution is its upper sum"
and "com_poisson's survivor of a broad distribution is brms's" (mean or
mu 3000, dispersion 0.05, q 3500, 4000, 4225). Each fails its one
assertion on the pre-fix code.

## MEDIUM 2. A compois() mixture component took student's nu prior: fixed

`brms_dpar_class()` (`extensions/frmtmb.sample/R/sample.R`) now reads
the component's family from `component_families` before the compois
rule. `rv-e-after.txt`: `mixture(compois(), compois())` gives `nu1` and
`nu2` `gamma(0.01, 0.01)`, as brms 2.24.0 gives `shape1` and `shape2`
of `mixture("com_poisson", "com_poisson")`. The test in
`test-default-priors-dpar.R` compares the two tables; on the pre-fix
function it fails its 1 assertion (`prefix-dpd.txt`). frmtmb.sample's
R code now differs from the base; its NEWS says so.

## LOW

1. NEWS names no frmtmb version. The survivor bullet says where each
   form applies (each tail's own sum where it is the small one; the
   share form where the window's bound is below 1e-14), and its numbers
   are compois's, in the mean form: 5.8e-4 at mean 100, nu 3, q 117 and
   5.0e-3 at mean 3000, nu 0.05, q 4225 before.
2. `?frmtmb-families`: "the same maximum only when `mu` and the
   dispersion each have an intercept and nothing else".
3. com_poisson has a `var_fn` from its mass function
   (`cmp_var(com_poisson_probs())`). Test: "com_poisson has the
   variance of its mass function", within 1e-10 of the long series at
   (3, 2), (3, 0.3), (20, 3).
4. The support (`com_poisson_support()`, which both families' draws and
   variances read) stops at `2^23` counts and warns there, from a
   silent 262144. `lgamma()` over `2^23` counts takes 0.43 s. The test
   lowers the cap to 1000 and requires the warning. compois draws on
   distinct pairs read TMB's rate in place of a bisection over the
   support: 2000 pairs at mean 1000 take 0.56 s, from 25.3 s
   (`surv-before.txt`, `surv-after.txt`). Nothing filed.
5. `dev/compois-findings.md` is rebuilt as one copy. It agrees with the
   ledger on `log_lik:302` ("cannot transfer", class "reference"), and
   its cens x trunc list adds the left-censored row under `lb` (frmtmb
   -1.2e-6, brms +2.767 at mu 0.8, shape 2, y 5, lb 2).
6. `dev/equiv-nl-sweep.R` has a com_poisson data case and maps compois
   to no brms family.
7. The com_poisson cens() compat row begins "brms 2.24.0's reading of
   the bound" and describes the new tails; the other families of the
   loop keep "brms 2.23.0's". `compois_cdf_sum()`'s comments are
   rewritten as one doc block.
8. Recorded in the findings' Consolidation section: measure
   `posterior_predict(output = )` for com_poisson against brms 2.24.0
   after ppout is merged.

## Rerun

`dev/compois-round4-driver.sh`, log `dev/compois-out/round4-driver.txt`:
the 50 files of round 3, OpenBLAS 0.3.26 and 0.3.32 with LAPACK on six
COM-Poisson files, and R CMD check of frmtmb and frmtmb.sample.
Results:

- 50 of 50 files ran (`dev/compois-out/round4.log`), gated, one process
  each. Every file fail=0 err=0 warn=0 except frmtmb.survival
  test-cox-bhaz.R fail=6 (lane cox), as in rounds 2 and 3.
  test-compois.R 77, test-com-poisson.R 72, test-default-priors-dpar.R
  68.
- OpenBLAS with LAPACK (`ob4-0.3.26.log`, `ob4-0.3.32.log`): 6 of 6 each,
  counts identical to the reference-BLAS run and to each other, all
  fail=0 err=0 warn=0: test-compois 77, test-com-poisson 72, test-cdfs
  243, test-cens-windows 38, test-tmb-examples 34, test-simulate-density
  640. `dev/ciharden-out/` deleted by the driver.
- R CMD check --as-cran (`dev/compois-check4/`): frmtmb "1 ERROR,
  1 NOTE", frmtmb.sample "1 ERROR, 1 NOTE". The NOTE is the V8
  math-rendering one. The ERRORs, none this lane's:
  - frmtmb test-brms-likelihood.R:1634 and :1635, "row 22c: brms 2.23.0
    cannot compile its own softit program" (lane ordinal);
  - frmtmb test-guardrail1.R:170, "frmtmb's brms vocabulary is brms
    2.23.0's" (lane ordbeta);
  - frmtmb test-pooled-anova.R:57, :59, :68, "D1 and D2 match mice on a
    poisson GLM" (lane misc, mice 3.20.0);
  - frmtmb.sample test-draws-spellings.R:306, "ten brms-facing methods
    take brms's arguments in brms's order" (lane ppout).
- Reviewer probe C rerun (`dev/reviews/compois-rv-c.R`,
  `dev/compois-out/fix1/rv-c-after.txt`, against the review's `c.txt`):
  - full-support scan: max relative log S error 1.08e-12 (was 3.62e-4 at
    mu 2000, shape 0.1) and 1.89e-14 at mu 700, shape 0.3 (was 4.78e-5);
    max |F + S - 1| 2.2e-16 (was 3.98e-7); no monotonicity violation;
  - broad, Laplace region: worst absolute log S error 3.64e-12 (mu 3000,
    shape 2); the review's worst, 5.26e-3 at mu 3000, shape 0.1, is now
    below the eight listed (all at most 3.6e-12);
  - across the v/w blend at mu 600..800, shape 0.3, q 845: max error
    1.26e-13 (was 3.81e-4);
  - tape gradient at mu 700, shape 0.3, q 845: relative 5.0e-11 and
    7.8e-11 (was 1.3e-4 and 5e-5); the other four points unchanged;
  - compois (mean form) survivor at mean 100, nu 3 etc.: unchanged, up
    to 6.6e-7, which is TMB's rate solve (HIGH 1 of the fix file).

