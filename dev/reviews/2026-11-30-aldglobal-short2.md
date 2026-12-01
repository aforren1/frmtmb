# Second short review of lane aldglobal: fix round 2

Reviewer, 2026-11-30. Final build in `wt-aldglobal-lib` (restored user
library), base `rellib-r23`. Scripts and logs: `dev/reviews/aldglobal-short2-*`,
and earlier review scripts rerun unchanged with output in
`aldglobal-short2-*.txt`. One Rscript at a time, lane library only,
nothing installed, no git.

## Verdict: SHIP

S1 to S5 of the short review are fixed or answered. My own probes find
no new silent-wrong path. What remains open is cost, which the user has
decided on (the scan stays always on), and the ALD bootstrap cost, which
the lane filed MEDIUM. Neither is a correctness defect. The one test
failure (test-curve-gratia.R:64, gratia 0.12.1 after the library
restore) fails the same on base. As the coordinator asked, it is not
part of this verdict.

## S1: a quantile at the end of its range (both searches)

- `aldglobal-short-pend.R lane 1:40` (`-short2-pend.txt`) on 9-row data:

      const: n 40 | global 4  | global with quantile within 1e-3 of an end 0 | still rising 0
      scale: n 40 | global 29 | global with quantile within 1e-3 of an end 0 | still rising 0

  Before (`-short-pend.txt`) these were 7 and 2 global fits with no
  maximum. This is the lane's `fr2-pend.txt` to the digit.
- New probe for the other direction (`aldglobal-short2-endq.R 1:5`,
  `-short2-endq.txt`). Is "no maximum" ever said on a model that has a
  maximum? The data are asymmetric Laplace with true quantile 0.01,
  0.03, 0.97 and 0.99, n 30 and 200, 5 seeds, constant sigma and
  `sigma ~ z`. A maximum exists when the reference's best over
  [1e-4, 1 - 1e-4] is above both limits (the profile at 1e-10 and
  1 - 1e-10) by more than 1e-6:

      const: 7 global, all with a maximum | 17 "no maximum", none with a maximum | 16 local (other reasons), none with a maximum
      scale: 7 global, all with a maximum | 22 "no maximum", none with a maximum | 11 local (other reasons), none with a maximum

  There is no false refusal, no global claim without a maximum, and no
  global fit below the inner maximum. The 27 local fits for other reasons
  fail the local proof with the quantile run near the end (warned, code
  1). This is 0.84.0's behavior, as in the short review's skew designs.
- The check is a measurement at one point. The lane says so: it does not
  prove that no interior quantile comes within tol of the limit. A false
  refusal needs the profile to be within tol over [p_b / 2, p_b] around
  a real interior peak. None of the 80 fits here does that.

## S2: the re-optimizations at +-0.5 always run

- My seeds (`aldglobal-short-elfcount.R`, `-short2-elfcount.txt`):

      h 0.10: short 16 | silent short 3 | warned 13 (not short 0) | first build found, now silent, short > 0.1: 0
      h 0.25: short 7  | silent short 1 | warned 7 (not short 1)  | 0
      h 0.50: short 2  | silent short 2 | warned 0                | 0
      h 1.00: short 0  | silent short 0 | warned 0                | 0

  Silent short is 3, 1, 2, 0, against 7, 2, 2, 0 in fix round 1. This is
  what the short review predicted, and it is the lane's
  `fr2-short-elfcount.txt`. None of the first build's warned fits is now
  silent. The one warning at 0.25 that neither profile shows short names
  the scan's own higher point (held +0.2308), so it is a proof. The
  lane's seeds report 2, 1, 0, 0 (`fr2-elfcount2-lane.txt`). I did not
  rerun them this round.
- Cost, in separate processes (`aldglobal-review-elf.R lane 1,2,3`,
  `-short2-elf.txt`). Times in seconds:

  | rows | model | smoothing | base | fix round 1 | now |
  |---|---|---|---|---|---|
  | 1000 | (1 + x \| g1) + (1 \| g2) | 0.25 | 0.22 | 1.36 | 2.22 |
  | 5000 | (1 + x \| g1) + (1 \| g2) | 0.25 | 2.90 | 6.81 | 10.79 |
  | 5000 | (1 \| g1) + (1 \| g2) | 0.25 | 1.25 | 3.22 | 5.02 |
  | 5000 | (1 + x \| g1) + (1 \| g2) | 1 | 2.09 | 4.91 | 6.99 |
  | 100, bootstrap nsim 40 | (1 \| g) | | 1.45 | 1.46 | 1.21 |

  This is 2.5 to 10 times base per fit, near the lane's 0.70 to 6.99
  times the fit for the scan alone in one process. The scan is not run
  in refits, so the elf bootstrap stays at base cost. This is the cost of
  the user's always-on decision, so it is not a finding.
- The bound cases of F1 still give only the bound's SE clause
  (`-short2-elf.txt`, first part).

## S3 to S5

- S3: heavyE seed 3 (`dev/aldglobal-heavy3msg.R lane`,
  `-short2-heavy3msg.txt`) is code 1 and says "0.291 higher at a point
  the search found, where sigma is below the rounding of the residuals
  on some rows (a spike that floating-point arithmetic cannot reach)".
  The change is wording only, inside a local verdict, so no proof
  changes.
- S4: the findings now call tinyE seed 3 a correction. That agrees with
  `-short-tiny3.txt`.
- S5: `dev/aldglobal-nlscan.R lane` (`-short2-nlscan.txt`). The linear
  and `a + b * x` models are scanned once (code 1, warned). For
  `a + exp(lb) * x` the sign probe's refit replaces the scanned fit, and
  `elf_scan_late()` scans the returned fit (2 calls, no tooth on it,
  code 1 from the multistart). The `elf_scanned` mark is set beside the
  scan in `fit_assembled()`. smoothsd's cache reset (base R/fit.R near
  line 1971) runs before that point, so the merge does not lose the
  mark.

## No new silent-wrong path

- The end check only turns global into local ("no maximum"). The endq
  probe shows it agrees with an independent reference on all 80 fits.
- The +-0.5 re-optimizations and `elf_scan_late()` only add a warning
  and code 1, and every point they read is inside the box (F1 cases
  still clean).
- `check_convergence()` is unchanged since fix round 1. Rerun
  (`-short2-announce.txt`): gaussian `(1|g)`, quantile_elf without a
  group term and the `iter.max = 3` stops keep `conv_code` and
  `conv_gradient`. `update()` in 4 spellings and both imputations of
  `frm_multiple()` are scanned and warned. `refit()` is not scanned, by
  design.

## Open, not blocking

- The ALD bootstrap: 18.72 s against base 0.99 s (1000 rows,
  `sigma ~ z`, estimated quantile, nsim 20; `-short2-elf.txt`). The lane
  filed it MEDIUM.
- quantreg and SparseM in the restored user library were built under
  R 4.6.2, so every probe prints a warning about it. That is
  reference-side only.
