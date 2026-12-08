# Re-review of the seremeas guards, 2026-12-06

Scope: the two guards that the fix round added to `se_axis_remeasure()`
(R/se-check.R, uncommitted on wt-r88-seremeas, base 259949fc = 0.87.1).

1. Guard 1: a fit with `outer_re_basis(fit)` non-NULL is not re-measured.
2. Guard 2: a row is not replaced when, for some `j != i`,
   `|w_j - w2_j| / sqrt(|w_ii| |d_j|) > se_axis_agree * (1 - |r_ij|)`.

Arms: lane = `wt-seremeas-lib` first on `.libPaths()` (built 20:29, after
the last edit of R/se-check.R at 20:28); base = `rellib-r27` (0.87.1).
Scripts are in `dev/reviews/`: `seremeas-guards-g1.R` (guard 1),
`seremeas-guards-g2.R` and `seremeas-guards-patch.R` (guard 2 mocks, and
an instrumented copy of the lane's function put in the session's
namespace; no shipped file changed), `seremeas-guards-inv.R`
(invariance). Logs are in `dev/reviews/seremeas-guards-out/`. I ran one R
process at a time.

## Verdict: FIX (two MEDIUM, one LOW; no regression against 0.87.1)

Nothing that I measured is worse than 0.87.1. Invariance holds on every
design that I ran. But guard 1's stated reason is false on a natural fit,
and that fit's SE is wrong where a re-measurement in the centered
coordinates makes it right on 20 of 20 draws. Guard 2 is the correct
bound for one correlated partner only. If the coordinator prefers to
ship, the minimum is to correct the guard 1 comment and file MEDIUM 1 and
MEDIUM 2.

## Findings

### MEDIUM 1. Guard 1 hides a wrong SE that a centered re-measurement fixes; its comment is false there

Design (`seremeas-guards-g1.R`): the earlier review's rv-6 design
(cumulative REML, K = 4, x..x^6, x in [1, 2], seed 1) plus
`(1 + v | g)`. The "yr" arm has v = 2000 + 3 z, which qualifies for
`outer_re_basis()`. The "twin" arm has v = 3 z. That is the same model
(the random intercept and slope covariance is an exact reparameterization),
and `tau_raw_1` is the same parameter in both arms. Ulp draws k = 0..19
move x by `1 + 2e-15 k`.

| Arm | tau_raw_1 lost | tau_raw_1 SE (finite draws) | Remeasured |
|---|---|---|---|
| twin, lane | 0 of 20 | 4309.28 to 4309.35 (max/min 1.000016) | 20 of 20 |
| twin, Richardson of the AD gradient (step 1e-2) | | 4306.1 to 4311.2 | |
| yr, lane | 11 of 20 "flat", false warning | 3801.6 to 5506.6 (0.88 to 1.28 of 4309), no warning | 0 of 20 |
| yr, base (0.87.1) | identical to the lane on 20 of 20 draws (objective, verdicts, 7-digit SEs) | | 0 of 20 |
| yr, re-measured in the centered coordinates (probe) | 0 of 20 | 4312.2 to 4313.3 (max/min 1.00025) | |

- The FD Hessian's diagonal for tau_raw_1 on the yr arm reads 4.0e-8 to
  9.3e-7. The curvature is 5.44e-8 (Richardson of the twin). Its
  `|d| / noise` is 4e-6 to 1.3e-4: the row is pure noise. Guard 1's comment
  says "The centered differences are the measurement there". On this fit
  they are off by a factor of 0.73 to 17.
- The probe (`cprobe` in `seremeas-guards-g1.R`) does what the function
  does along the same axis: the gradient's central difference at the step
  that `se_obj_curv()` took (1024). Then it maps that column into the
  centered Hessian by `J'` (the threshold is not in a block, so its axis
  is also a centered axis) and takes `J Hq^-1 J'`. The secant `w_ii` is
  5.4281e-8 to 5.4306e-8 on every draw. That is 0.15 percent from the
  twin's Richardson value. The SE with `w` and the SE with the half step
  `w2` agree within 2.7e-4.
- Removing guard 1 alone does not fix it (`patch=noguard1,log`,
  `g1-lane-yr-noguard1.log`). On 19 of 20 draws the existing checks
  against the objective refuse the row: `|w_ii / c0 - 1| <= se_axis_agree`
  on 15 draws, and the quarter-step `c4` on 4. `c0` (second differences of
  the objective on the user's tape) reads 5.475e-8 to 5.523e-8, 0.9 to 1.7
  percent above the secant. On the one draw that
  passes (k = 8), the reported SE does not change (4117.97 both ways):
  the covariance of a centered fit is not read from the natural Hessian
  that the function returns. So the natural-axis route is the wrong
  place for the fix. Guard 1 does not cause the defect, and it is not the
  only obstacle to a fix.
- Coverage against 0.87.1: no loss. On the yr design, 0.87.1 gives the
  same results on 20 of 20 draws. In the lane's first trace
  (`dev/seremeas-trace-out/`), 0.87.1's gate asked 27, 43 and 12 rows in
  test-ranef-centered.R, test-slope-center.R and test-design-offset.R.
  The 10 percent keep rule (the same acceptance as 0.87.1) changed none
  of them.
- The yr arm's objective also varies by up to 7.3e-5 across draws
  (338.905297 to 338.905372). On the twin it varies by 1.1e-9. This is
  the same on base. I did not diagnose it.
- Fix:
  - Now: correct the comment. Say that the noise of a centered fit's
    natural Hessian is a mapped bound, that the natural axes are not the
    coordinates that its covariance is read in, and that an unresolved
    row there is not re-measured (a known gap), not that the centered
    differences are accurate.
  - File as a pre-existing silent-wrong SE (11 of 20 false "flat"
    warnings, 9 of 20 silent SEs 0.88 to 1.28 off).
  - The fix that the probe supports: re-measure in the coordinates
    that `fit_outer_hessian()` used. Take the gradient through
    `outer_re_coords()$grad` (or the centered tape), judge noise
    against `Eq`, not the mapped `E`, and replace the row of `Hq`. That
    removes the special case. This is the same rule in the coordinates
    where the curvature is measured.

### MEDIUM 2. Guard 2 is the right bound for one partner, not for a row; it reads the partner's noisy diagonal

Derivation. In the unit-diagonal metric let `R` be the Hessian and
`V = R^-1`. A symmetric error `delta` in `R_ij` changes the variance of
parameter `k` by `dV_kk = -2 V_ki V_jk delta`. For the SE of `i` the
relative error is about `|V_ij| delta`.

- With one partner (2 x 2), `V_ij = -r / (1 - r^2)`. Then the SE error is
  `|r| delta / ((1 - |r|)(1 + |r|))`. With `delta <= 0.01 (1 - |r|)` it is
  at most `0.01 |r| / (1 + |r|) <= 0.5` percent. Under Taylor's model the
  error of the step's secant is about `(4/3) |w - w2|`, so the bound is
  about 0.67 percent. For this case the guard is a derived property, and
  0.01 gives a stated SE tolerance.
- With more parameters, `V_ij` depends on the multiple correlation of
  `i` on all the others, not on `r_ij`. Pairwise `1 - |r_ij|` can be 0.3
  while `V_ij` is in the hundreds. The guard then lets through an error
  that is a large multiple of its 0.5 percent target. The check also
  bounds only the SE of `i`. `dV_kk` moves every other SE too.
- `r_ij` is formed with `d_j`, the neighbor's old FD diagonal. When `j`
  is itself an asked row, `d_j` is the noise the gate found, `|r_ij|` can
  exceed 1, and `1 - |r_ij| < 0` refuses row `i` even with zero
  measurement noise.

Measured on mock objectives (`seremeas-guards-g2.R`,
`g2-mock.log`). These are constructed, like the lane's own cos() mock.
I did not find a real model that does either in the time.

- A, accepted and wrong: row 1 has curvature 1e-8, with `r12 = r13 = 0.7`
  and `r23 = -0.01` (variance inflation 99). The term
  `c x1^3 (x2 + x3)` is zero at the estimate. It adds `c s^2` to each
  secant cross term at the step (s = 1024). With `c = 2.5e-13`,
  noise/sj is 0.0020 and the bound is 0.0030, so the row is replaced. The
  SEs after replacement are 193421, 13.76, 13.76 against the true
  99498.7, 7.106, 7.106: 1.94 times on all three, with no flag. With
  `c = 1e-13` they are 1.19 times. The FD Hessian that was handed in was
  also wrong (7053), so the guard turns one wrong answer into another one.
- B, refused although exact: rows 1 and 2 both have curvature 1e-8, with
  `r12 = 0.3`. The objective is exactly quadratic, so every secant is
  exact (noise 0).
  - FD diagonals (2e-8, 1e-11): row 1 is refused (`r12` read 9.49
    through `d_2`). Row 2 is replaced. The SEs are 7236 and 10233
    against 10483: the first is 0.69 of the truth, silently. The Hessian
    that was handed in had NaN.
  - (1e-11, 1e-11): both rows are refused. The SEs stay NaN.
  - (-5e-10, 2e-8): one row is replaced. The SEs are 0.98 and 0.69 of
    the truth.
- Fix, a property with the scale of the SE itself:
  1. Measure every asked row first.
  2. Judge each row against the Hessian that holds the other measured
     rows (their `w_jj`, not `d_j`).
  3. Replace a row only where the SEs of every parameter from the
     Hessian with column `w` and from the Hessian with column `w2` agree
     within the tolerance (`se_axis_agree / 2`, or 1e-3 for the
     invariance target).
  - This costs two `np x np` inverses for each row. It includes the
    pairwise rule.
  - It refuses mock A: by hand, `r` with `w2` is 0.70066, which gives
    V11 = 122 against 374 with `w`, an SE ratio of 1.75.
  - It refuses the design-offset row, where the slope SE moved by 6600
    times.
  - It accepts the yr probe above (2.7e-4).
  - I did not run it on the suites.

### LOW 3. Guard 1 keys on the basis, not on the route the Hessian took

`autoscale_sdreport()` sets `U <- NULL` and falls back to `optimHess()` in
natural units when `fit_outer_hessian()` does not give a kept Hessian.
`outer_re_basis()` is still non-NULL there, so guard 1 still returns
NULL, for a Hessian that did not come through the centered basis. I did
not reach this branch. A check on the Hessian's own record
(`!is.null(hc$U)` or `hc$J`) would follow the route.

## Checked and found sound

- Invariance, lane, 20 ulp draws each, every outer SE (`cov.fixed`) and
  every coefficient SE (`summary()`):

  | Design | Worst max/min | Lost | Remeasured |
  |---|---|---|---|
  | K = 3, `(1 \| g)`, x..x^7, seed 1 (the design whose draw 14 the first form of guard 2 accepted) | 1.000142 | 0 of 20 | 20 of 20 |
  | K = 2, `(1 \| g)`, seed 2 | 1.000175 | 0 of 20 | 20 of 20 |
  | K = 4, x..x^6, seed 1 (the earlier review's design) | 1.000017 | 0 of 20 | 20 of 20 |

  - The second fix-round logs (`dev/seremeas-fix2-out/`, the same build)
    agree. small2 K2g0 s1, K2g1 s2, K3g0 s3 and K3g1 s1 have a worst
    coefficient max/min of 1.000177. rv-6 K = 4 has tau_raw_1 max/min
    1.000017 (seed 1) and 1.000000 (seed 2), at 0.99987 to 1.00017 of
    Richardson. Every draw meets the earlier review's 1 + 1e-3 target.
- Guard 2 on the real designs: on the yr fit with guard 1 removed, the
  theta_3 row passes guard 2 on every draw: noise/sj is at most 3.8e-4
  against bounds of 0.0074 or more, with `|r|` up to 0.26. The weak
  threshold row passes it on the one draw that reaches it (noise/sj at
  most 3.3e-4, `|r|` at most 0.083). The design-offset refusal (r within 1e-12
  of 1) is what guard 2 is right for.
- Merge with slopes2: guard 1 still selects the same fits. In the two
  worktrees, `autoscale_re_basis()`, `outer_re_basis()`,
  `outer_re_coords()`, `fit_outer_hessian()`, `prefit_outer_hessian()`
  and `centered_tape()` are textually identical.
  - slopes2's `autoscale_re_basis()` still calls
    `autoscale_plan(frame, base = FALSE)` with `robust = FALSE`. So the
    ratio test that defines the basis is unchanged, whichever start
    (mean or bulk centering) the multi-start keeps.
  - A slope that slopes2 centers at a ratio of 2 or below has no basis.
    It is re-measured on the natural route, as on the lane.
  - The sparse centered route (`jcs_center_wanted()`, `jcs_joint_cov()`)
    reads the joint precision for predictions. It carries a repaired
    `Vf` through `K^-1`. With guard 1, no re-measured `Vf` from a
    centered fit reaches it, so the two changes do not compose in a new
    way.
  - I did not build or run a merged library.

## Not done

- No real model was found for guard 2's failure modes. Both are shown on
  mocks only.
- I did not run the proposed centered re-measure or the SE-agreement rule
  inside the function on the suites. The probe computes the centered
  replacement outside the function.
