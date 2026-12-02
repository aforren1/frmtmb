# Review of lane smallsilent (round of 2026-11-30)

Verdict: FIX. There is one MEDIUM finding (6084: a band of NaN Hessian
entries just below the switch at `w = 700`), with a fix of one constant
plus a test. The other findings are LOW record fixes. 6062, 6128 and
6254 hold against every reference I built.

Base build rellib-r23 (0.84.0), lane build wt-smallsilent-lib. I made
the diffs with `git show 00c68f48:<path>` and
`diff --strip-trailing-cr`, saved as
`dev/reviews/smallsilent-rv-diff-*.txt`.

Runs:

- Driver `dev/reviews/smallsilent-rv-all.sh`, log
  `smallsilent-rv-all.log`, last line "SMALLSILENT-RV done Mon Nov 30
  13:28:45 EST 2026". Per-job outputs:
  `smallsilent-rv-out-chain{A,B}-<n>.txt`. 14 of 18 jobs exited 0.
- The 4 failures were my own script errors:
  `smallsilent-rv-same.R` base and lane (`posterior_predict()` is not
  exported by core), and `smallsilent-rv-gev.R` base and lane (an
  `NA` guard). I fixed both scripts and reran them through
  `smallsilent-rv-drv.sh`: all 4 exited 0 (`-out-reA-*`, `-reB-*`).
- Then two probes: `smallsilent-rv-ls700.R` (`-out-ls-*`) and
  `smallsilent-rv-mixdiag.R` (`-out-mix-1`), both exit 0.

## 6254: the boot band at an observed level

### Coverage

`dev/reviews/smallsilent-rv-cover.R`: coverage of the realized
conditional mean at level 5 by 95 percent bands. Data seeds r =
1..200, boot 100 with seed r, three x values. Every run had 0 fit
failures and 0 warnings.

| design | build | Wald covered | boot covered | median boot/Wald width | boot band midpoint minus estimate, in widths |
|---|---|---|---|---|---|
| many: 15 x 8, `(1 \| g)` | lane | 182 182 182 | 174 177 185 | 0.965 0.958 0.958 | 0.000 |
| slope: 20 x 6, `(1 + x \| g)`, x = -2, 0, 2 | lane | 180 187 180 | 176 186 174 | 0.976 0.969 0.961 | 0.002 |
| slope | base | 180 187 180 | 150 166 148 | 0.756 0.852 0.774 | 0.03 |
| crossed: `(1 \| g) + (1 \| h)`, 15 x 10, g and h set | lane | 193 193 190 | 190 189 190 | 0.958 0.958 0.960 | 0.000 |
| partial: the same data, `re_formula = ~ (1 \| g)` | lane | 187 190 194 | 183 184 188 | 0.960 0.950 0.961 | 0.001 |
| rr: `y ~ 0 + trait + rr(0 + trait \| g, d = 1)`, 20 g, 3 traits | lane | 183 189 188 | 188 190 192 | 1.074 1.063 1.066 | 0.006 |
| rr | base | 183 189 188 | 175 181 181 | 0.900 0.911 0.923 | 0.006 |
| pois: poisson `(1 \| g)`, 20 x 5 | lane | 187 186 186 | 183 180 176 | 1.010 1.037 1.038 | 0.19 |

### Against brms 2.23.0

`smallsilent-rv-brms.R`: data seed 1, 4 chains of 2000 kept draws,
seed 1; frmtmb boot 400 with seed 2.

| design | brms/Wald width | boot/brms width |
|---|---|---|
| slope | 1.02 1.04 1.01 | 1.08 1.00 0.95 |
| pois | 0.95 0.94 0.95 | 0.96 0.92 0.91 |
| crossed | 1.02 1.02 1.02 | 0.91 0.98 0.99 |
| partial | 1.10 1.09 1.09 | 0.91 0.90 0.86 |
| mixed (30 x 2, observed level 10 and a new level in one call), observed rows | 0.95 0.94 0.96 | 1.11 1.13 1.10 |
| mixed, new rows | 0.99 0.99 0.99 | 1.02 1.14 1.17 |

On every design the lane's band matches the Wald band and brms, within
the noise of one data set and 400 refits. The base band was short
wherever I ran it.

### Other callers are unchanged

`smallsilent-rv-same.R` (`-out-reA-2.txt`) runs each call on base and
lane with the same seeds. These are `identical()`:

- `frm_bootstrap()` under `NA` (two fits) and under `NULL`.
- `simulate()` under `NULL`, under `NA`, and under `NULL` with new
  levels.
- The boot band for the population (default and `NA`) and for a new
  level.

Only the observed-level band differs, as intended.

### The removed refusal is safe

The new-level rows of a mixed call are `identical()` to those of the
call with only those rows. The observed rows give a valid band, but
not the bits of the call with only the observed rows (LOW-6, not a
lane defect).

## 6128: anova()

`smallsilent-rv-anova.R` (`-out-chainB-3`, `-4`). On the lane:

- All 13 same-data pairs run. They cover:
  - cens codes as character, numeric, factor, prefix and logical;
  - y2 off the interval rows given as `NA` or 999;
  - integer and double weights; `scale = TRUE` on `w` and on `2w`;
    an integer weight of 1 against no weights;
  - reversed rows with cens and weights;
  - `mi()` with weights.
- All 5 pairs with other weighting or censoring are refused, each
  naming the right term:
  - `weights(w)` against `weights(w, scale = TRUE)`;
  - `w` against `2w`;
  - left/right censoring against right-only censoring;
  - in an `mvbf`, weights on one response, and cens on one response.
- Pairs that differ only in `offset`, `trunc` bounds or `trials`
  compare, as the lane records.

The base build refuses none of the 5. No false refusal, and no
warnings.

## 6062 and 6084: the GEV

`smallsilent-rv-gev.R` (`-out-reB-1`, `-2`) checks the tape `lpdf`,
`cdf` and `lccdf`, with gradient and Hessian in (mu, log sigma, log1p
xi), against 512-bit Rmpfr with central differences. Grid: 12 values
of xi from -0.9 to 2 (including 0 and +-1e-8) and 25 values of x out to
+-1e40, inside the support, 207 rows per slot. Rows where the mpfr
reference itself overflows (`exp(1e19)`) are left out.

lpdf:

- Base: 32 values off by more than 1e-9 (max relative error 8e286).
- Lane: 0 values off. Max relative error 3.4e-14; gradient 3.5e-14.
- Lane, Hessian: off by more than 1e-5 only at xi = 0 with x = 1e16
  and 1e17 (2.4e-4 and 2.4e-2). There the reference's second
  difference has a step error of about `(1e-18)^2 x^4`, so the error
  is in the reference.

cdf:

- Base: 16 values off.
- Lane: 3 values off, at xi = 0 and x <= -1e19. The cdf reads
  `exp(-1)` where it is 0, and the lpdf reads `+x`. This is the
  `exp_neg_capped()` loss that the lane filed (LOW-4).

lccdf:

- Base: 50 rows non-finite.
- Lane: 1 row non-finite (finding 1).

Censored fits: the GEV fit with and without censoring and the
censored Frechet fit (n 300, seed 7) are `identical()` on base and
lane, in par, logLik and SE.

At the exact tie `xi x = 1` (identity link on xi, xi = 2^-k):

- The lane Hessian is non-finite in 1 entry at k = 346 and 360, the
  same as on base. It is finite at k = 40 to 340.
- The lane lccdf there is finite; on base it was `-Inf`.
- `ad_min_far()` at a tie has gradient 0 and Hessian 0 (m = 1, 0.69,
  700).

## Findings

1. **MEDIUM (6084).** A band of non-finite Hessian entries remains
   just below the switch at `w = 700`.
   - Evidence (`smallsilent-rv-ls700.R`, `-out-ls-1.txt`, lane): the
     GEV lccdf at mu 0, sigma 1 has 3 of its 9 Hessian entries
     non-finite at x = 699 for xi = 0, 1e-8 and -1e-8, and at x = 700
     for xi = 1e-8. They are finite at x <= 695 and at x >= 701. The
     512-bit grid shows the same at xi 1e-8, x 700, where the value
     -699.99755 and the gradient are exact.
   - Cause: below 700 the tape reads the old
     `log(-expm1(-exp(-w)))`, whose second derivative
     `-1 / exp(-w)^2` overflows and meets the xi channel. In `w`
     alone the Hessian is 0 (`W 699 ... hess 0`).
   - Base has the same entries at 699 to 701 (`-out-ls-2.txt`), so
     this is not a regression. But the record's claim "0 of 1607
     rows non-finite (value, gradient or Hessian)" does not hold. A
     right-censored row in this band gives NaN standard errors.
   - Fix: lower the switch to 600, for example. The value stays bit
     for bit the old one: `exp(-600) / 2 = 1e-261` is below half an
     ulp of 600, so `-w - exp(-w) / 2` is `-w` in doubles for
     `w >= 600`. Add a test that the GEV lccdf Hessian is finite for
     x in [690, 700] at xi in {0, +-1e-8}.
2. **LOW.** The backlog CLOSED line for 6062 says "ad_min()/ad_max()
   exact on both sides". That is the withdrawn first form. In the
   shipped form both are unchanged, and the new `ad_min_far()` has
   one caller, `log1p_ratio()`.
3. **LOW.** The comparison "3131 of 3140 rows bit-identical"
   (`smallsilent-callers-cmp2.R`) tells nothing about 26 of the 27
   families. It rebinds only `ad_min_far()` and `ad_max_far()`, and
   only the GEV calls them. It also does not cover the Frechet lccdf
   change. That change has a finite Hessian at `w` from 600 to 710
   (`FRECHET ... hess nonfinite 0`), but no test pins it.
4. **LOW.** NEWS, the GEV bullet:
   - Change "past about 1e16 scale units" to "where `xi x` passes
     about 1e16".
   - "now returns the bound exactly" is not true at |xi| < 1e-16. At
     xi = 0 and x = -1e19 the tape lpdf is still +1e19 and the cdf is
     `exp(-1)` (`-out-reB-2.txt`, rows 244 to 251). The lane filed
     this as LOW, and NEWS should not claim it is fixed.
   - "every other family is unchanged" conflicts with the Frechet
     change in the next bullet.
5. **LOW.** On Poisson data the boot band covers 2 to 5 points less
   than the Wald band (183 180 176 against 187 186 186 of 200). Its
   midpoint is 0.19 widths above the estimate, and on one data set
   it is 0.91 to 0.96 of brms's width. On the gaussian designs the
   gap is 0 to 4 points. This is not a regression: the base band is
   narrower still. But the percentile pivot `fit + err` was not tested
   against `fit - err` on a skewed error. Record it.
6. **LOW, pre-existing.** `boot_refits()` evaluates `t0 = FUN(fit)`
   after `set.seed(seed)`, and on a grid with new levels `FUN` draws
   those levels. So the simulation stream, and with it the band at
   the observed rows, depends on which other rows the call contains.
   With seed 6 and boot 30, four row sets give upper ends at x = 1 of
   4.30, 3.86, 4.63 and 4.85 (`smallsilent-rv-mixdiag.R`). This is
   Monte Carlo noise, not a wrong value, but the band does not
   reproduce across grid composition. Take `t0` off the stream, or
   file it.
7. **LOW.** Style: one `test_that` line in `test-ce-levels.R` is 82
   characters.
8. **LOW (record).** `trials()` departs from brms's `hash_response()`,
   as `se()` does. Neither NEWS nor the roxygen says so.
9. **LOW, pre-existing.** Add these to the lane's filed `ad_*` item.
   `smallsilent-rv-farcdf.R` compares the tape cdf and lccdf against
   R; base and lane are identical.
   - negbinomial cdf and lccdf are NaN, with non-finite gradients, at
     q = 1e17 and 1e19.
   - student (nu 3) cdf and lccdf are NaN at |q| = 1e300.
   - The exponential and Weibull tape cdf are 0 at q = 1e-17 and
     1e-300. That is precision loss, not the `ad_*` class.
   - The gaussian, Gamma and poisson rows of that script are invalid:
     I passed the `stats` families.

## Withdrawn

- My earlier "rr() latent-space shift" (MEDIUM, suspected). The lane
  band covers 188 190 192 of 200 against Wald's 183 189 188, centered
  within 0.006 widths. A refit starts at the fit, so the loading's
  sign does not flip.
- My earlier "`ad_min_far()` Hessian of about 1e100 at a tie". The
  measured gradient and Hessian there are 0.

## Tests and NEWS

I did not rerun the lane's new assertions on rellib-r23 or their ulp
checks myself. I relied on the lane's logs (`t-*-base.txt`,
`ce-perturb-*.txt`, `ob*-summary.txt`). Every new tolerance is
relative or a ratio.

The two BREAKING NEWS bullets are accurate. NEWS has no lane names,
no `dev/` paths and no em dashes, and uses US English.
