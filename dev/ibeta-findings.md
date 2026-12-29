# The incomplete beta as an atomic (2026-12-29)

`log_ibeta_two()` was two continued fractions of 101 terms and two
`RTMB::pbeta()` calls per tail, blended. It is now one `RTMB::ADjoint()`
atomic per row and derivative order (`R/ibeta.R`). `log_ibeta_half()`,
`log_ibeta_cf()`, `log_ibeta_pre()`, `ibeta_shape()` and `log_pbeta_ad()`
are deleted.

## Method

At a fixed x, `log int_0^x t^(a-1) (1-t)^(b-1) dt` is a cumulant generating
function of `(log t, log(1-t))`, so one quadrature gives every derivative in
the shapes. The derivatives in `logit(x)` follow in closed form.

## Time per row, both tails (us, 20 rows, shapes 1 to 6)

| x | code | value | gradient | Hessian | third |
|---|---|---|---|---|---|
| data | before | 16 | 39 | 285 | 2,962 |
| data | atomic (prototype) | 9 | 47 | 84 | 126 |
| on the tape | before | 22 | 50 | 399 | 6,000 |
| on the tape | atomic (prototype) | 11 | 71 | 83 | 175 |

A gradient alone costs more than before. No fit measured is slower.

## Fits (`dev/ibeta-fits.R`, defaults, both builds at the same time)

| Fit | before (s) | after (s) |
|---|---|---|
| student, trunc, `(1 \| g)`, n 200 | 174.9 | 105.0 |
| negbinomial, trunc, `(1 \| g)`, n 200 | 16.5 | 4.8 |
| xbeta, `(1 \| g)`, n 200 | 4.2 | 3.4 |
| xbeta, no group term, n 1600 | 2.1 | 2.0 |
| Beta, trunc, no group term, n up to 1600 | 9.2 | 2.9 |
| Beta, trunc, fuzz 20260901/44 | 1,876 | 96 |
| Beta, trunc, fuzz 20260902/256 | 1,966 | 104 |

The first five agree in logLik to 1e-8 and in estimates and SEs to 6 or
more digits. The two fuzz models agree in logLik to 9 digits; their
"before" times are from an earlier run on a loaded machine.

## Accuracy

- Value: 2.4e-15 at most from `stats::pbeta(log.p = TRUE)` where the log is
  above -600 (20,000 points, shapes 1e-3 to 1e7). The quadrature alone is
  within 2.3e-13 of the value (`dev/ibeta-acc.R`).
- `stats::pbeta(log.p = TRUE)` is not the reference far out: 7.9e-4 off at
  (0.99; 1e5, 7), and `-Inf` with a warning further out.
- Derivatives to the fourth order: 1e-11 of the closed forms at b = 1 and
  a = 1, scaled by the shape (`tests/testthat/test-ibeta.R`).
- Two roundings found on the way: the slope in `logit(x)` as a difference of
  logs, and `log(y)` of a rounded `1 - x` times a shape of 1e7 (4.1e-10).
- A shape that runs off: `psigamma(a) - psigamma(a + b)` and `log(x)` at `x`
  near 1 lose digits as the shape grows, and the chain rule multiplies them
  by the shape. The first build had this; the corpus found it
  (d-nb-cens-start30 stopped at code 8 with a made-up standard error, where
  the fraction gave code 0 and none). Both are now formed without a
  difference. Worst error of the slope in the log shape of a negative
  binomial tail, against 80 digits (6 cases per row):

  | log shape | fraction | first build | now |
  |---|---|---|---|
  | 8 | 1.1e-14 | 4.0e-12 | 4.1e-14 |
  | 16 | 1.2e-14 | 2.5e-8 | 4.3e-14 |
  | 30 | 4.1e-14 | 1.8e-2 | 3.4e-14 |
  | 38 | 1.3e-14 | 31 | 6.5e-14 |
