# Third short check of lane parity3, fix round 3 (T1), 2026-11-29

Against `dev/reviews/2026-11-24-parity3-short2.md` and the "Fix round 3"
section of `dev/parity3-findings.md`. Lane library `wt-parity3-lib`,
read-only. Scripts and logs `dev/reviews/parity3-short3-*`. At most 2 R
processes at a time, all ended. No tool denied an action and no git
write.

Before any run, a fit and `ranef()` on the restored user library worked
(Matrix 1.7.6, TMB 1.9.25). One Rscript start segfaulted at launch,
before it wrote its log, when it was started beside a background
Rscript from the same shell command. This is the same symptom as in the
second short check. Run alone, the same script exited 0.

## Verdict

SHIP. T1 is fixed, no value changed, the "nothing repaired" test is
complete, and the new structural test tells the two builds apart.

## (1) T1 at 3990 levels

`parity3-short3-check.R` (log `-check.txt`) uses the
`parity3-short2-bigwhite.R` design: REML,
`poly(x, 7, raw = TRUE) + (1 | g)`, P = 4000, seed 7. The fit takes
route jc from the root, and the root has no `rows` attribute. Peak R
heap from `gc()`:

| step | time | peak heap |
|---|---|---|
| first `sdr_of()` (paid once by any SE method) | 19.95 s | 559 MB |
| ranef() on the formed sdreport | 1.41 s | 565 MB |
| coef() | 2.04 s | 582 MB |
| ranef() again | 1.36 s | 562 MB |

A counting wrapper on `joint_cov_whole()` saw 0 calls during the three
methods. Before the fix, ranef() on a formed sdreport took 13.32 s
(570 MB). coef()'s Intercept Est.Error equals fitted()'s at x = 0 on 50
levels (max |ratio - 1| = 0), with no NA cell.

## (2) Values

`parity3-short-white.R` and `parity3-short-route.R` were rerun
(`-white.txt`, `-route.txt`). `diff` against
`parity3-short2-white.txt` and `parity3-short2-route.txt` gives no
difference on any line.

## (3) Is "nothing repaired" complete?

The root route requires `se_lost` empty, `cov_fixed_root` NULL and
`cov_fixed_prop` NULL. That is a superset of `joint_cov_repair()`'s
entry test, which is `cov_fixed_prop` alone. With these conditions,
`get_joint_cov()` takes the same unrepaired root through
`joint_cov_whole()`, so the two give the same root. Four whitened fits
(`-check.txt`, section 3; coef() Intercept against fitted(), which reads
the repaired `get_joint_cov()`):

| fit | se_lost | cov_fixed_prop | cov_fixed_root | route | coef / fitted |
|---|---|---|---|---|---|
| REML, no group variance (seed 81) | theta_1 | yes | no | jc, repaired V | max \|r-1\| 0, NaN 0 vs 0 |
| REML, `sigma ~ poly(x2, 6, raw)` (seed 82) | none | yes | yes | jc, repaired V | 0, NaN 0 vs 0 |
| profile, sd 0.5, degree 8 (seed 83) | none | no | no | jc, root | 0 |
| profile, no group variance (seed 84) | none (the sd was not lost) | no | no | jc, root | 0 |

The lost-SE fit and the held-factor fit (each also with
`cov_fixed_prop`) do not reach the root route. Both read the repaired
covariance and agree with fitted() exactly. I found no fit that has
`cov_fixed_prop` with nothing lost and no factor, as in the first short
check. The test sends such a fit to the repaired route anyway.

## (4) The structural test against the fix-round-2 code

In this process only, I put the fix-round-2 `re_cov_ctx()` (its text
from my second short check) back into the namespace. I replaced
`joint_cov_whole()` by a stop, on the test's own fit (degree 9 on
[0, 100], REML, seed 77, sdreport formed):

- fix round 2: ranef() Est.Error all finite FALSE; coef() equal to
  fitted() at 1e-10 FALSE. The stop is caught and the columns come out
  NA, as the lane's `f3-old` log records.
- lane (fix round 3): TRUE and TRUE.

So the test fails on the fix-round-2 behavior for the reason it names.

## Not checked here

The lane reports that the three-order sessions and R CMD check of
frmtmb did not run on this build, because the user library was hollow
on 2026-11-29. The lane is running them now; I did not run or wait for
them.
