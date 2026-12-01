# Third re-review of lane slopecenter: fix round 3

Reviewer: adversarial re-review, 2026-11-30. Lane build `fix3d`
(`C:/Users/adf44/source/r/wt-slopecenter-lib`, installed 04:07:24,
after the last source edit at 04:06:19). Base: rellib-r23. Scripts and
logs: `dev/reviews/slopecenter-rr3-*`. Each Rscript ran alone in its
own shell command. At most two of my R processes ran at once, and only
one during the cost runs. Other lanes had 18 to 22 R processes running
on the machine, which I did not touch. No git operations.

## Verdict: FIX (narrow)

I found no silent wrong value on my designs. F1 to F4 and F6 hold up,
and so does F5 for priors.

The remaining defects are a refusal on correct answers, a false warning
and a cost. The lane rules treat a refusal or warning on a correct fit
as worse than none, so each needs a measured gate:

- the cancellation gate returns NaN for marginaleffects averages that
  are accurate to 1e-7 (G1);
- the lossy warning fires on every REML fit with a slope ratio above 2,
  including fits accurate to 1e-10 (G2);
- `fitted()` costs 2.4 to 2.8 times 0.84.0 at 6000 rows, and
  `autoscale = FALSE` fits now pay a centered tape (G3).

## Findings

### G1 (MEDIUM): the kappa > 1e9 gate is not a proof; it refuses accurate answers

`slopecenter-rr3-mfx.R`, `y ~ x + (1 + x | g)`, x = 2000 + s z, default
fits. As built, `get_vcov()` returns NaN where kappa exceeds 1e9. With
the gate switched off in the session, the SE error against the twin:

```
s     kappa       in-sample predictions()   datagrid (3 rows)    avg_predictions()   built
0.3   4.2e8-5.2e8  4.0e-5 to 8.5e-5          1.4e-5 to 4.1e-5     4.2e-9 to 1.6e-7    values
0.1   3.8e9-4.7e9  1.7e-4 to 2.6e-4          4.1e-5 to 1.2e-4     1.1e-8 to 1.1e-6    NaN
0.03  4.2e10-5.0e10 4.8e-4 to 8.0e-4         1.1e-4 to 4.6e-4     9.7e-8 to 4.1e-6    NaN
```

The table covers three designs (the base design, the response times
1000 plus 5000, and 100 groups) and seeds 11 and 12.

- `kappa` is one number per fit, from the fit's in-sample rows, but the
  error marginaleffects makes depends on the load it differentiates.
- The average of the in-sample predictions is accurate to 1e-7 to
  4e-6 at s = 0.1 and 0.03, and is refused.
- datagrid rows at s = 0.1 are mostly within the lane's own 1e-4 and
  are refused.
- Only in-sample rows at s <= 0.1 cross 1e-4, and those by at most 2.6
  times.
- The warning is said once per fit, so later NaN calls on the same fit
  are silent NaN.
- Not a regression against 0.84.0: its fits at s <= 0.1 were short or
  warned.

Fix: give marginaleffects coordinates in which no cancellation exists.
`get_coef()`/`set_coef()` in the centered coefficients, with the
centered covariance, makes its Jacobian well conditioned whatever s
is, and needs no gate. Otherwise gate on the load actually formed:
measure on the call's own rows, and never refuse an average whose
measured error is below the tolerance.

The 1e-5 lossy threshold (`centered_root_lossy()`) is a measurement on
the fit's own rows, and I accept it as such. It does not cover datagrid
rows. I saw no case where it mattered.

### G2 (MEDIUM): REML fits warn `frmtmb_joint_lossy` whatever their accuracy

The lossy warning stays unconditional for REML, `profile`, bounds and
quadrature. `slopecenter-rr3-acc.R C` (REML, seeds 11 and 12; twin under
REML, which is the same criterion up to a constant):

```
ratio   fitted() SE error       vcov(x) SE    hypothesis SE   fitted() warns
7       1.8e-10, 1.8e-10        1e-13          1e-12           yes, yes
70      4.1e-7, 8.0e-8          4.0e-8         4.0e-8          yes, yes
700     4.3e-6, 7.0e-7          8.2e-8         8.2e-8          yes, yes
6900    3.4e-3, 6.2e-3          3.9e-6         3.9e-6          yes, yes
69000   1.0, 3.0                4.8e-2, 5.1e-4 the same        yes (fit also warns twice)
```

- At ratios 7 to 700 the warning is false: errors from 1.8e-10 to
  4.3e-6, all below the lane's own 5e-6. Any REML fit with an age-like
  slope hits this.
- At ratio 6900 the warning is right (3.4e-3 to 6.2e-3).
- `vcov()` and `hypothesis()` under REML read `sdr_of(fit)$jointPrecision`
  directly (`R/methods-fit.R` 1687, `R/confint.R` 3583, and
  `R/brms-shapes.R` 488 for the draw space). They never warn. They are
  accurate where quiet (5.2e-6 at ratio 7000), and at ratio 69000 the
  fit itself warns.

Fix: measure before warning. Two routes:
1. Under REML, `joint_probe()`'s comparison against an exact
   reference. A REML centered tape is the same model up to
   log|det A| for the affine change of X, so the lane's own "same
   model" argument extends.
2. An a-priori bound from cond(T) per level.

Warn only above `joint_probe_tol`. Route the three direct readers
through the same check.

### G3 (MEDIUM): fitted() costs 2.4 to 2.8 times 0.84.0 at 6000 rows; autoscale = FALSE pays a centered tape

`slopecenter-rr3-cost.R`, before and after, one process each, run in
turn. Elapsed seconds, median of 3; the machine carried other lanes'
load in both runs:

```
design          autoscale   0.84.0: frm / summary / fitted / total   lane
age 40 +- 10    default     0.08 / 0.02 / 0.02 / 0.12                0.08 / 0.03 / 0.02 / 0.13
n = 300         FALSE       0.07 / 0.02 / 0.00 / 0.09                0.07 / 0.01 / 0.02 / 0.10
age, n = 6000   default     0.53 / 0.06 / 3.27 / 3.86                0.77 / 0.11 / 7.50 / 8.38
                FALSE       0.42 / 0.06 / 3.16 / 3.64                0.61 / 0.11 / 8.75 / 9.47
year s = 3      default     0.14 / 0.01 / 0.01 / 0.16                0.12 / 0.02 / 0.03 / 0.17
n = 300         FALSE       0.11 / 0.01 / 0.02 / 0.14                0.34 / 0.05 / 0.01 / 0.40
year, n = 6000  default     1.14 / 0.07 / 2.88 / 4.09                0.89 / 0.09 / 7.79 / 8.77
                FALSE       0.79 / 0.08 / 2.80 / 3.67                0.93 / 0.09 / 8.47 / 9.49
```

- The lane's grid figure (median 1.20, 90th 2.00) times `frm()` only,
  and does not measure this.
- At 6000 rows the first `fitted()` costs 7.5 to 8.8 s against 2.8 to
  3.3 s. The added work is the centered tape and joint precision at the
  first reader, the reader probes over up to 1000 rows per predictor,
  and the cancellation measurement.
- `autoscale = FALSE` fits pay too: `frm()` 0.34 s against 0.11 s on
  the year at n = 300, and 9.5 s against 3.6 s in total at n = 6000.
  The lane records this itself (median F fit 0.08 against 0.07 s).
  Those fits gain correct SEs from it (F3), but the cost is not in
  NEWS or the findings' cost table.

Fix: profile `fitted()` at n = 6000 (Rprof) and record the result. Keep
the probes to what a reader needs: one probe per fit, the cancellation
only when marginaleffects asks. State the cost for `autoscale = FALSE`
in NEWS.

### G4 (LOW): priors: accurate where the fit reaches the maximum; tight sd priors at small spreads stop in noise, with warnings

`slopecenter-rr3-acc.R B`. The priors are carried exactly to the twin:
`normal(0, tau)` on the slope's coefficient becomes `normal(0, tau sx)`,
and `student_t(3, 0, sig)` on the slope's sd becomes `sig sx`. Route (b)
does not engage under a prior.

- **Silent and small:** at s = 3, `b` priors with tau from 100 to 0.01
  give fitted SEs within 1.3e-7 to 7.0e-6, with no warning. The largest
  silent errors anywhere are fitted SEs of 2.1e-5 (sd prior 0.005,
  s = 3), 2.4e-5 and 1.2e-5 (s = 0.3).
- **Warned:** every case with a large gap (a log-likelihood difference
  from 7e-4 to 1.5 against the twin) warns at the fit, "false
  convergence (8)". These are sd priors at s <= 3 and b priors at
  s <= 0.3. That is the noisy-tape item of round 1, unchanged, because
  route (b) cannot run under a prior.
- No silent loss. Record in the backlog item that priors keep the
  present route's false-convergence stops.

### G5 (LOW): the eigenvalue gate of F3

`slopecenter-rr3-acc.R A`, route (b) as built and off:

- The quadratic in a year (seeds 7 to 9) keeps the user tape's route,
  with fitted SEs within 2.9e-6 to 6.7e-6 and no warning.
- The correlation near 1 and the sd near 0 at s = 1 keep it too. There
  the twin itself stops at a boundary ("Boundary (singular) fit"); the
  user fit is 5.6e-4 to 2.1e-3 above it and warns (false convergence).
  Not silent.
- Two slopes at s = 0.3 without route (b): a fitted SE 1.7e-4 apart,
  with no warning, at a point 8e-7 above the twin. That is the point,
  as the lane says, not the curvature.
- I found no silent loss on a fit that keeps the user tape.

### G6 (merge note)

- `jcs_joint_cov()`, `joint_precision()`, `ranef(condVar = TRUE)`,
  `smooth_edf()`, `cov_held_as_factor()` and
  `interop_joint_centered()` read through `sdr_joint_of()`.
- Direct `sdr_of()` readers of `jointPrecision` remain:
  `R/methods-fit.R` 1687 (vcov(full)), `R/confint.R` 3583
  (hypothesis), `R/brms-shapes.R` 488 (draw space), and
  `coef_vcov_root()` (`R/interop.R` 706).
- They are reached only under REML or `profile`, where no centered tape
  exists. They are accurate where quiet (G2), but they miss the lossy
  warning that `fitted()` gives.
- The lane's note for parity3 (read through `sdr_joint_of()`; probe or
  centre the sparse route above `joint_root_limit()`) is correct and
  complete as far as I can see.

## Checks that passed

1. **F1** (`slopecenter-rr3-mfx.R`, gate as built, s = 0.3): no NaN and
   no warning, in-sample SEs within 8.5e-5 of the twin. The age-slope
   case of round 2 gives finite values (lane log `rr2-mfx3-fix3d.log`;
   not re-run by me).
2. **F2** (`interop_joint_centered()`): the cluster joint block is
   exact; what is left is G1's gate.
3. **F3**: route (b) off, at s = 1 and 0.3, fitted SEs within 4.2e-6
   where the point is the twin's (`-rr3-acc-A.log`; `sd0` seed 2 and
   `two` seed 5).
4. **F5**: `b` priors at s = 3 within 7e-6 and quiet. I saw no lossy
   warning on any accurate prior fit.
5. **F6**: the quadratic in a year within 2.9e-6 to 6.7e-6, as round 1.
