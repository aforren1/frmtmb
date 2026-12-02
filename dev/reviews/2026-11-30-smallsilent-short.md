# Short review of lane smallsilent, fix round 1 (2026-11-30)

Verdict: SHIP.

The fix round claims are those in "Fix round 1" of
`dev/smallsilent-findings.md`. They address MEDIUM-1 and the LOW
record items of `dev/reviews/2026-11-30-smallsilent.md`. I checked
them against my own reference. The lane build is the reinstalled
`wt-smallsilent-lib`, and the base is rellib-r23. Every run went
through `dev/reviews/smallsilent-rv-drv.sh`, one R process at a
time, and every job exited 0.

## The Hessian near the switch, against an independent reference

Script: `dev/reviews/smallsilent-rv-ls600.R`. Logs:
`smallsilent-rv-out-ls600-1.txt` (base) and `-2.txt` (lane).

- Method:
  - The script compares the tape lccdf (value, gradient and Hessian)
    against a 512-bit Rmpfr reference.
  - The reference is the exact `log(1 - exp(-exp(-w)))`, not `-w`.
  - It uses central differences with steps of 1e-40 for the gradient
    and 1e-30 for the Hessian.
- Range:
  - The GEV at mu 0, sigma 1, x = 590..710 in steps of 1 (121
    points).
  - xi in {0, +-1e-8, +-1e-6, +-1e-4}, in the log1p chart.
  - The Frechet at nu 2, w = 590..710.

| case | base non-finite of 121 | lane non-finite of 121 | lane max relative error: value, gradient, Hessian |
|---|---|---|---|
| GEV xi 0 | 13 | 0 | 0, 1.7e-16, 3.5e-14 |
| GEV xi 1e-8 | 13 | 0 | 1.9e-16, 4.5e-16, 3.3e-14 |
| GEV xi -1e-8 | 13 | 0 | 1.9e-16, 5.0e-16, 4.8e-14 |
| GEV xi 1e-6 | 13 | 0 | 1.9e-16, 4.7e-16, 2.7e-14 |
| GEV xi -1e-6 | 13 | 0 | 1.9e-16, 4.2e-16, 3.2e-14 |
| GEV xi 1e-4 | 0 | 0 | 2.0e-16, 8.4e-15, 1.8e-13 |
| GEV xi -1e-4 | 37 | 0 | 1.9e-16, 1.0e-14, 2.1e-13 |
| Frechet | 7 | 0 | 0, 1.9e-16, 5.0e-14 |

Relative errors are taken against the largest reference entry.

Below the new switch the tape still reads the old form.
`smallsilent-rv-ls600c.R` checks x = 20..600 in steps of 0.5 (1161
points) at xi in {0, +-1e-8, +-1e-6, +-1e-4, +-0.01}. The gradient and
Hessian are finite at every point.

## Values are unchanged

- In every case of the table except xi = -1e-4, the lane's tape value
  is `identical()` to base at all 121 points.
- At xi = -1e-4 it is identical at 101 of 121. The 20 others are
  where `h` lies between 716.0 and 736.5 (`smallsilent-rv-ls600b.R`).
- In that range base was off by up to 8.4e8 eps, and the lane agrees
  with Rmpfr to 1.9e-16.
- Every point with `h <= 715` is identical.

This agrees with the NEWS text "unchanged bit for bit up to
`w = 710`".

## The new test

The new test is "the tape's log survivors have a finite Hessian near
w = 700" in `test-families-extreme.R`.

- Its tolerances are relative: 8, 64 and 4096 eps times the largest
  entry of the reference value, gradient or Hessian (`rel()`).
- The references are tapes of `-h` and `-w`. These are exact in
  doubles past w = 590.
- It pins the Frechet below the switch (w = 5, 40 and 599.5) with
  `identical()`.

I did not rerun it on the base or the 700 build. I relied on the
lane's logs: base fails 68, the 700 build fails 14, and the 600 build
passes 481 and fails 0.

## Record and NEWS

- The NEWS GEV bullet:
  - It now says "where `xi x` passes about 1e16".
  - It names the remaining wrong case: xi within about 1e-16 of 0, x
    more than about 6e18 below the location.
  - It no longer claims that every other family is unchanged.
- The log survivor bullet names the Hessian band and the switch at
  600. Both are accurate against the measurements above.
- The `anova()` bullet now records how brms reads `se()` and
  `trials()`.
- The top section of NEWS has:
  - no em or en dashes (a byte grep counted 0);
  - no `dev/` paths and no lane names;
  - US spelling;
  - no line over 80 columns.
- The backlog CLOSED lines for 6062 and 6084 now describe the shipped
  forms. One names `ad_min_far()` in `log1p_ratio()`; the other names
  the switch at 600 with a finite Hessian on 590 to 710.
- The comments of `ad_min_far()` and `log_surv_exp_neg_ad()` match
  what I measured:
  - at a tie, `ad_min_far()` has gradient 0 and Hessian 0;
  - `log_surv_exp_neg_ad()` is bit-identical on [590, 710] wherever
    the old form is finite.

## Not checked here

The lane's verification driver (OpenBLAS, the sessions and
`R CMD check`) was still running when I wrote this. Its results are
not part of this verdict.
