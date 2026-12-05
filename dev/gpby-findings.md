# Lane gpby, round of 2026-12-03 (brms 2.24.0)

Branch `wt-r87-gpby`, worktree `frmtmb-wt-gpby`, base 51f65ffe (frmtmb
0.86.0). Library `wt-gpby-lib`. Arms: "after" = `wt-gpby-lib`,
`uplib-r87` (brms 2.24.0), `rellib-r25`; "before" = `uplib-r87`,
`rellib-r25` (frmtmb 0.86.0, brms 2.24.0); "brms223" = `rellib-r25` and
the user library (frmtmb 0.86.0, brms 2.23.0). Scripts are
`dev/gpby-r87-*.R` and `.sh`; logs are in `dev/gpby-r87-out/` (local,
gitignored). Nothing is committed.

STATUS: fix round 1 done; dev/reviews/2026-12-03-gpby-fix.md is the record
of it (the joint maximum is now a second start beside the base start,
from the best 3 steps of the joint sweep; 660-fit union grid; warning
changes; L1 to L5). Where item 2 below differs from it (the start
replaced by the joint maximum, m = 1, "no fit ended lower", "no warning or
code changed", the floor), the fix round supersedes it.

## Item 1. brms #1979: gp(by = factor) predictions beside other gp() terms

**Verdict: already matched.** frmtmb never had the defect; brms 2.23.0
did, and brms 2.24.0 now agrees with frmtmb. No package code changed. A
gated test pins the parity (it fails on brms 2.23.0).

**What brms changed.** `diff` of `R/predictor.R` between the two trees:
brms 2.23.0's `predictor_gp()` did `eta[, Igp] <- .predictor_gp(gp[[j]])`
for each level of a factor `by`, which ASSIGNS the level's field to its
rows and so drops every gp() term that came before the by-term in the
loop; brms 2.24.0 writes `eta[, Igp] <- eta[, Igp] + ...`. A by-term
written first, or alone, was right in brms 2.23.0 too. No brms test was
added or changed for #1979 (`diff -r` of the two `tests/` trees: the only
gp() lines are in a new `update()` basis test of `tests.brm.R`). No
ledger row (`dev/brmsport-*`) or frmtmb parity test held a gp() model
beside a by-term, so nothing compared against brms 2.23.0's wrong values.

**Why frmtmb was right.** Each sub-GP of `gp(x, by = f)` is its own block
(`R/gp-by.R`), and `pred_design()` (`R/predict.R`) gives each block its
own columns of the random design, zero off its level's rows; the blocks
add through the design product. There is no per-term assignment.

**Measured.** `dev/gpby-r87-pred2.R` (seed 19790, n 90, three levels; log
`dev/gpby-r87-out/pred2-<arm>.log`). Per model: frmtmb's
`frm_linpred()`, `fitted()`, `conditional_effects("x:g")`, and brms's
`posterior_epred()` and `conditional_effects()` of a Fixed_param brmsfit
whose draws are frmtmb's estimates (`brms_fixed_fit()`,
`tests/testthat/helper-brms-methods.R`), all against a direct sum of each
block's own field (Hilbert-space basis rebuilt from the block's
coefficients; exact field at seen positions, kriging mean at unseen ones
from a squared exponential kernel written in the script). Each number is
`max |a - direct| / max |direct|`; at new data the exact form's brms
value is the mean of 4000 conditional draws, with its largest z-score
against the kriging mean. Abridged from the two logs by `awk`
(`dev/gpby-r87-out/pred2-excerpt.txt`), nothing typed:

    [before]
    ARM before | frmtmb 0.86.0 at .../rellib-r25/frmtmb | brms 2.24.0 at .../uplib-r87/brms
    == hs_z_by y ~ gp(z, k = 20) + gp(x, by = g, k = 20)
        in-sample  frm_linpred vs direct rel 2.779e-16
      in-sample  brms epred (draw 1) vs direct rel 1.985e-16 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 1.929e-16
      CE x:g     frm estimate vs direct rel 0.000e+00 | brms estimate vs direct rel 1.146e-16
    == hs_by_z y ~ gp(x, by = g, k = 20) + gp(z, k = 20)
        in-sample  frm_linpred vs direct rel 3.176e-16
      in-sample  brms epred (draw 1) vs direct rel 1.787e-16 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 1.929e-16
      CE x:g     frm estimate vs direct rel 1.146e-16 | brms estimate vs direct rel 4.584e-16
    == hs_x_by y ~ gp(x, k = 20) + gp(x, by = g, k = 20)
        in-sample  frm_linpred vs direct rel 1.148e-16
      in-sample  brms epred (draw 1) vs direct rel 1.148e-16 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 2.274e-16
      CE x:g     frm estimate vs direct rel 6.076e-17 | brms estimate vs direct rel 1.215e-16
    == hs_by_x y ~ gp(x, by = g, k = 20) + gp(x, k = 20)
        in-sample  frm_linpred vs direct rel 2.296e-16
      in-sample  brms epred (draw 1) vs direct rel 2.296e-16 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 2.274e-16
      CE x:g     frm estimate vs direct rel 6.076e-17 | brms estimate vs direct rel 1.215e-16
    == ex_z_by y ~ gp(z) + gp(x, by = g)
        in-sample  frm_linpred vs direct rel 1.261e-16
      in-sample  brms epred (draw 1) vs direct rel 9.059e-12 | draws identical TRUE
      newdata    brms epred mean over 4000 draws vs direct: max |z| 1.379 | max |diff| / max |direct| 9.324e-03
      CE x:g     frm estimate vs direct rel 9.706e-17 | brms estimate vs direct rel 5.666e-06
    == ex_by_z y ~ gp(x, by = g) + gp(z)
        in-sample  frm_linpred vs direct rel 1.260e-16
      in-sample  brms epred (draw 1) vs direct rel 8.675e-12 | draws identical TRUE
      newdata    brms epred mean over 4000 draws vs direct: max |z| 2.51 | max |diff| / max |direct| 1.724e-02
      CE x:g     frm estimate vs direct rel 2.067e-16 | brms estimate vs direct rel 9.770e-06
    == ex_x_by y ~ gp(x) + gp(x, by = g)
        in-sample  frm_linpred vs direct rel 2.048e-16
      in-sample  brms epred (draw 1) vs direct rel 5.901e-12 | draws identical TRUE
      newdata    brms epred mean over 4000 draws vs direct: max |z| 1.696 | max |diff| / max |direct| 3.121e-03
      CE x:g     frm estimate vs direct rel 1.050e-16 | brms estimate vs direct rel 4.373e-06
    == ex_by_x y ~ gp(x, by = g) + gp(x)
        in-sample  frm_linpred vs direct rel 2.048e-16
    [brms223]
    ARM brms223 | frmtmb 0.86.0 at .../rellib-r25/frmtmb | brms 2.23.0 at .../win-library/4.6/brms
    == hs_z_by y ~ gp(z, k = 20) + gp(x, by = g, k = 20)
      in-sample  brms epred (draw 1) vs direct rel 3.196e-01 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 3.892e-01
      CE x:g     frm estimate vs direct rel 0.000e+00 | brms estimate vs direct rel 1.450e-01
    == hs_by_z y ~ gp(x, by = g, k = 20) + gp(z, k = 20)
      in-sample  brms epred (draw 1) vs direct rel 1.787e-16 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 1.929e-16
    == hs_x_by y ~ gp(x, k = 20) + gp(x, by = g, k = 20)
      in-sample  brms epred (draw 1) vs direct rel 2.042e-09 | draws identical TRUE
      newdata    brms epred (draw 1) vs direct rel 1.641e-09
      CE x:g     frm estimate vs direct rel 6.076e-17 | brms estimate vs direct rel 1.490e-09
    == hs_by_x y ~ gp(x, by = g, k = 20) + gp(x, k = 20)
      in-sample  brms epred (draw 1) vs direct rel 2.296e-16 | draws identical TRUE
    == ex_z_by y ~ gp(z) + gp(x, by = g)
      in-sample  brms epred (draw 1) vs direct rel 4.601e-01 | draws identical TRUE
      newdata    brms epred mean over 4000 draws vs direct: max |z| 1.96 | max |diff| / max |direct| 5.043e-04
      CE x:g     frm estimate vs direct rel 9.706e-17 | brms estimate vs direct rel 1.048e+00
    == ex_by_z y ~ gp(x, by = g) + gp(z)
      in-sample  brms epred (draw 1) vs direct rel 8.675e-12 | draws identical TRUE
    == ex_x_by y ~ gp(x) + gp(x, by = g)
      in-sample  brms epred (draw 1) vs direct rel 1.502e-01 | draws identical TRUE
      newdata    brms epred mean over 4000 draws vs direct: max |z| 25.4 | max |diff| / max |direct| 3.975e-05
      CE x:g     frm estimate vs direct rel 1.050e-16 | brms estimate vs direct rel 1.541e-01

(The brms 2.23.0 block drops the frmtmb lines, which are the same
numbers as in the first block, and the lines that equal brms 2.24.0's.)
brms 2.23.0's exact new-data path read the kriging mean on `gp(z) +
gp(x, by = g)` (|z| 1.96) where its in-sample path did not; that path
of brms 2.23.0 was not studied further.

The exact form uses its own data on a coarse grid of positions: on
continuous positions (`dev/gpby-r87-pred.R`, `pred1-before.log`) brms
2.24.0 read 1.8e-3 of the field off, because brms rebuilds the field
from `zgp` through its own kernel factor and the kernel's condition
(up to 2e18 here) amplifies the two programs' rounding and nugget; the
by-term is not involved (the same 1.2e-3 on `gp(x) + gp(x, by = g)`
either way round). The exact `conditional_effects()` of brms at 5.7e-6
is the median of its draws at a held `z`.

`y ~ gp(x, by = g) + gp(x)` (exact) could not be compared: the test
helper cannot start brms at that fit, whose by-level sds are 7e-5 and
whose plain gp(x) lscale is 3.7e-143 (rstan: "no more scalars to read",
`dev/gpby-r87-byx.R`, `byx2.log`). The Hilbert-space form of that order
is compared above.

**Test.** `test-gp-by.R`, "a gp(by = ) term's field adds to the gp()
terms beside it" (gated, `FRMTMB_BRMS_FIT_TESTS`): frmtmb against brms
2.24.0 in-sample and at new data on `gp(z, k = 20) + gp(x, by = g, k =
20)` and `gp(x, k = 20) + gp(x, by = g, k = 20)` (bound `1e-10 *
max|brms|`), and in-sample on the exact `gp(z) + gp(x, by = g)` (bound
`1e-6 * max|brms|`, measured 9.1e-12). Seen failing on rellib-r25 with
brms 2.23.0 (`GPBY_ARM=brms223`, `t-gpby-brms223.log`): all 5 of its
assertions, 0.894, 0.896, 4.0e-9, 3.2e-9 and 0.810 against their
bounds. It passes on rellib-r25 with brms 2.24.0 (`t-gpby-before.log`),
since frmtmb did not change. It needs brms >= 2.24.0 (see Floor).

**Found, not mine.** frmtmb's `conditional_effects()` refuses
`conditions = NULL` ("must be a named list"), brms's default; filed LOW.
On the base build the exact `y ~ gp(z) + gp(x, by = g)` and `y ~ gp(x,
by = g) + gp(z)`, the same model, end at -16.65865 and -16.90076, the
second with `frmtmb_gp_white` (warned, not silent); see item 2 for the
lane build.

## Item 2. Backlog: gp(by = g) fits stop silently short

**Verdict: fixed** (the mechanism found; the start now reaches the
maximum on the item's grid, numbers below).

**Mechanism.** `dev/gpby-r87-short.R` on the item's worst row, class
`byc` (`bf(y ~ g + gp(x, by = g))`, `wig 80 1`), log
`dev/gpby-r87-out/short-byc1.log` (base) and `short-byc1-after.log`:

    ROW byc wig 80 1 | lane -95.845431 conv 0 w [] | best -25.096163 | gap -70.7493 | 0.8s
      lane theta -0.40410  1.38246 -0.73975  0.34921 | betad -0.30651
      best theta  0.068214 -1.366363  0.075973 -1.339663 | betad -3.9924
      marginal start value -95.84543126 theta -0.40410  1.38246 -0.73975  0.34921 | alts 0
      marginal at lane -95.84543126 | at best -25.09616254

The fit ends exactly where the marginal start (`gp_marginal_max()`) put
it: a local maximum of the gaussian marginal with both levels' length
scales long (4.0 and 1.4 in x units, sigma 0.74), where the maximum has
0.25 and 0.26 (sigma 0.018). The descent is not at fault; the start is.
`gp_marginal_opt()` sweeps one exact block's length scale at a time and
holds the blocks not yet swept at a quarter of their largest distance.
The two levels share sigma, so while level a's length scale is swept,
level b's long field leaves its rows to the noise, the best noise ratio
is high, and a long length scale wins for level a too; level b is then
swept against level a's long field, with the same result. Every cell
descended from has both fields long. The profile start (6390) does not
reach it: it only runs where another parameter's predictor varies
(`sigma ~ z`), and from a long-field optimum.

**Fix.** `gp_marginal_joint()` (R/gp-start.R): after the one-at-a-time
sweep, a sweep that moves every exact block's length scale at once, each
at `2^-k` of its own largest distance (k 0 to 10, with the same noise
ratios, sd scales and AR coefficients as the other sweep), and its best
cell is descended from as well. The cells and descents of the old sweep
are unchanged, and the best descent is kept, so the start can only be
the old one or a higher maximum of the marginal. It runs where the
model has two or more exact gp() blocks, on every route that calls
`gp_marginal_opt()`: the gaussian marginal start, the working response
of other families (`gp_start_working()`) and the relinearization at the
fit's optimum (`gp_mean_relin()`). On the worst row the start now reads
-25.09616254 and the fit ends there (`short-byc1-after.log`).

**The grid, before and after.** `dev/gpby-r87-scope.R` (the item's data:
seed 74000 + 31 seed + n, five curves, n 40 and 80, seeds 1 to 4; per
row the default fit and the best of 10 theta starts per gp() block) on
both arms at once (`dev/gpby-r87-scope-driver.sh g1 byc,by,twoc,two,byp
1:4`), summarized by `dev/gpby-r87-scopesum.R`
(`dev/gpby-r87-out/scope-g1-sum.txt`, pasted). Short = more than 1e-3
below the best of both arms' fits and references; silent = code 0 and no
warning. The classes beside the item's two: `twoc` = `bf(y ~ gp(x) +
gp(x2))`, `two` = the same with `sigma ~ z`, `byp` = `bf(y ~ g + gp(x,
by = g))`, poisson, log mean `f / 2 + 1`: models the change reaches (two
or more exact blocks) and a family that takes the working-response route.

    rows before 200 after 200 joined 200
    SUM by   rows 40 | before short 7 silent 7 worst 40.050 | after short 2 silent 2 worst 7.303 | moved up 5 down 0 | warn/code changed 0 | ref equal 40 of 40 | wall after/before 1.051 (39.5 / 37.6 s)
      ROW by step 80 2 | before -29.939160 conv 0 [] | after -29.939160 conv 0 [] | best -22.635875
      ROW by step 80 4 | before -35.297625 conv 0 [] | after -35.297625 conv 0 [] | best -35.136568
      ROW by two 40 2 | before -16.340890 conv 0 [] | after -13.139743 conv 0 [] | best -13.139743
      ROW by two 40 3 | before -20.541270 conv 0 [] | after -17.282226 conv 0 [] | best -17.282226
      ROW by wig 40 3 | before -50.376216 conv 0 [] | after -32.233297 conv 0 [] | best -32.233297
      ROW by wig 40 4 | before -42.589286 conv 0 [] | after -27.672928 conv 0 [] | best -27.672928
      ROW by wig 80 4 | before -83.506393 conv 0 [] | after -43.456097 conv 0 [] | best -43.456097
    SUM byc  rows 40 | before short 14 silent 14 worst 70.749 | after short 1 silent 1 worst 4.092 | moved up 13 down 0 | warn/code changed 0 | ref equal 40 of 40 | wall after/before 1.202 (23.3 / 19.4 s)
      ROW byc mix 40 2 | before -68.445427 conv 0 [] | after -28.263045 conv 0 [] | best -28.263045
      ROW byc step 80 4 | before -39.249277 conv 0 [] | after -39.249277 conv 0 [] | best -35.157407
      ROW byc two 40 2 | before -17.441494 conv 0 [] | after -13.328638 conv 0 [] | best -13.328638
      ROW byc two 40 3 | before -21.396013 conv 0 [] | after -17.484200 conv 0 [] | best -17.484200
      ROW byc two 80 1 | before -32.258401 conv 0 [] | after -13.031057 conv 0 [] | best -13.031057
      ROW byc two 80 2 | before -37.533298 conv 0 [] | after -28.187964 conv 0 [] | best -28.187964
      ROW byc two 80 3 | before -39.230485 conv 0 [] | after -20.990722 conv 0 [] | best -20.990722
      ROW byc two 80 4 | before -37.659532 conv 0 [] | after -27.695133 conv 0 [] | best -27.695133
      ROW byc wig 40 3 | before -50.377650 conv 0 [] | after -32.528426 conv 0 [] | best -32.528426
      ROW byc wig 40 4 | before -43.303162 conv 0 [] | after -27.691886 conv 0 [] | best -27.691886
      ROW byc wig 80 1 | before -95.845431 conv 0 [] | after -25.096163 conv 0 [] | best -25.096163
      ROW byc wig 80 2 | before -90.161946 conv 0 [] | after -41.203038 conv 0 [] | best -41.203038
      ROW byc wig 80 3 | before -88.589505 conv 0 [] | after -33.820291 conv 0 [] | best -33.820291
      ROW byc wig 80 4 | before -83.653694 conv 0 [] | after -43.468165 conv 0 [] | best -43.468165
    SUM byp  rows 40 | before short 4 silent 4 worst 1.098 | after short 4 silent 4 worst 1.098 | moved up 0 down 0 | warn/code changed 0 | ref equal 40 of 40 | wall after/before 1.280 (30.7 / 23.9 s)
      ROW byp smooth 80 1 | before -171.730126 conv 0 [] | after -171.730126 conv 0 [] | best -170.632591
      ROW byp step 80 3 | before -159.745028 conv 0 [] | after -159.745028 conv 0 [] | best -159.625419
      ROW byp two 80 1 | before -171.551258 conv 0 [] | after -171.551258 conv 0 [] | best -171.225961
      ROW byp wig 40 3 | before -91.717703 conv 0 [] | after -91.717703 conv 0 [] | best -90.911070
    SUM two  rows 40 | before short 1 silent 0 worst 1.707 | after short 1 silent 0 worst 1.707 | moved up 0 down 0 | warn/code changed 0 | ref equal 40 of 40 | wall after/before 1.058 (156.0 / 147.4 s)
      ROW two wig 40 3 | before -30.316291 conv 0 [frmtmb_warning] | after -30.316291 conv 0 [frmtmb_warning] | best -28.609648
    SUM twoc rows 40 | before short 0 silent 0 worst 0.000 | after short 0 silent 0 worst 0.000 | moved up 0 down 0 | warn/code changed 0 | ref equal 40 of 40 | wall after/before 1.122 (42.5 / 37.9 s)

The item's counts reproduce on the base: byc 14 of 40, worst
70.749; by 7 of 40, worst 40.050. After: byc 1, by 2, all three on the
`step` curve at n 80, at the same values as before. No row of the 200
moved down, no warning or code changed, and the control (the reference,
which a theta start computes without the start scan) is equal on every
row. The classes `twoc`, `two` and `byp` did not move at all: there is
no grid on which nothing is short, but on these 120 rows nothing changed
value. The wall ratios are from two processes run side by side on a
shared machine; the cost is measured properly below.

**The three rows left.** `dev/gpby-r87-short.R after byc step:80:4`
(`short-step-after.log`): the start is again a local maximum of the
marginal (length scales 1.09 and 0.77, sigma 0.25) where the maximum has
0.27 and 0.21 (sigma 0.025). Descending from the best cell of more
length-scale steps of the joint sweep (`dev/gpby-r87-jointk.R`,
`jointk1.log`: m = 1, the build, then 2, 3 and all 11) reaches it on
`byc step 80 4` only at m = 11, and never on the two `by` rows (`sigma ~
z`, whose start is the working response's and the relinearization's):

    JOINTK byc step 80 4 | m 1 -39.249277 conv 0 [] 1.90s | m 2 -39.249277 conv 0 [] 0.71s | m 3 -39.249277 conv 0 [] 1.14s | m 11 -35.157407 conv 0 [] 1.29s
    JOINTK by step 80 2 | m 1 -29.939160 conv 0 [] 2.03s | m 2 -29.939160 conv 0 [] 2.07s | m 3 -29.939160 conv 0 [] 2.11s | m 11 -29.939160 conv 0 [] 3.07s
    JOINTK by step 80 4 | m 1 -35.297625 conv 0 [] 2.44s | m 2 -35.297625 conv 0 [] 2.27s | m 3 -35.297625 conv 0 [] 2.70s | m 11 -35.297625 conv 0 [] 3.30s

So the step rows are another mechanism, the step curve's short stops that
the single gp() also has (dev/gp-findings.md), not the shared noise. I
kept m = 1 and filed them with the 4 poisson rows (backlog, "From lane
gpby"). No warning was built: I found no condition that tells these
stops from a maximum without the descents that find the maximum.

**Test.** `test-gp-by.R`, "the levels of gp(x, by = f) find their length
scales together": the row `wig 80 1`, frmtmb's maximum against the
closed-form gaussian marginal of the test file's own reference
(`gpby_ref_cov()`, frmtmb's nugget), descended by `optim()` from short
length scales and from the fit's own point; bound `1e-6 * |reference|`.
Seen failing on rellib-r25 (brms 2.24.0), the final file, rerun in fix
round 1 (`fix1-l3-before.log`; the earlier `t-gpby-before.log` was of a
version that read `op$value`): "Actual
comparison: 69.28491 >= 0.00003". On `y * (1 + 2e-15 k)`, k 0 to 20
(`dev/gpby-r87-ulp.R`, `ulp-<arm>.log`): `ULPSUM after pass 21 of 21`
(gap 2.9e-13 to 3.3e-13, the identity of the closed form at the fit's
point), `ULPSUM before pass 0 of 21` (gap 6.928e+01 on every k).

**Cost.** `dev/gpby-r87-cost-joint.R byc,by,twoc,byp 1:2` (one process;
per row the build and gp_marginal_joint() mocked to return no cell, each
twice in rotated order, the faster kept; `costj.log`, summed by `awk`
into `costj-sum.txt`):

    COSTJCLASS by lane 21.24 off 21.67 ratio 0.980 | ll lane>off 1 lane<off 0
    COSTJCLASS byc lane 11.13 off 8.39 ratio 1.327 | ll lane>off 6 lane<off 0
    COSTJCLASS byp lane 21.50 off 17.38 ratio 1.237 | ll lane>off 0 lane<off 0
    COSTJCLASS twoc lane 20.00 off 18.34 ratio 1.091 | ll lane>off 0 lane<off 0
    COSTJSUM by 40 lane 5.32 off 4.96 ratio 1.073
    COSTJSUM by 80 lane 15.92 off 16.71 ratio 0.953
    COSTJSUM byc 40 lane 2.98 off 2.28 ratio 1.307
    COSTJSUM byc 80 lane 8.15 off 6.11 ratio 1.334
    COSTJSUM byp 40 lane 5.49 off 4.56 ratio 1.204
    COSTJSUM byp 80 lane 16.01 off 12.82 ratio 1.249
    COSTJSUM twoc 40 lane 5.17 off 4.28 ratio 1.208
    COSTJSUM twoc 80 lane 14.83 off 14.06 ratio 1.055

So 1.0 to 1.3, stated in NEWS and `?frmtmb-gp`. On the rows the fix does
not move, both arms read the same logLik in one process, so the mock is
the base's start.

## Item 3. Backlog: the cost of the gp() profile start off the gaussian

**Verdict: measured, not changed** (the item is "if time"; the one cut
the measurements support is small, and checking it needs the 150-row
gsigma grid, the `sigma ~ s(z)` grid and the Gamma grid again).

`dev/gpby-r87-cost3.R gamma 1:4 "c(40, 80)"` (the review's
`gp-rv-cost3.R` with this lane's libraries, lane build; arms real, an
instrumented copy, early, and the start mocked off, interleaved in one
process; `cost3-gamma.log`), summed by `dev/gpby-r87-cost3sum.R`
(`cost3-gamma-sum.txt`, pasted):

    GAMMASUM n 40 rows 20 | wall real 21.30 off 7.66 ratio 2.781 | prof 12.67 (0.595 of real) | ladders 22 steps 177 evals 2191: first steps 898, later 1293, down past 6th 211 | rows moved 2 (real above off by 1e-3)
    GAMMASUM n 80 rows 20 | wall real 95.55 off 25.85 ratio 3.696 | prof 68.97 (0.722 of real) | ladders 21 steps 193 evals 2437: first steps 968, later 1469, down past 6th 323 | rows moved 1 (real above off by 1e-3)
    GAMMASUM n all rows 40 | wall real 116.85 off 33.51 ratio 3.487 | prof 81.64 (0.699 of real) | ladders 43 steps 370 evals 4628: first steps 1866, later 2762, down past 6th 534 | rows moved 3 (real above off by 1e-3)
      MOVED two 40 2 | real 13.341088 off 9.462002 | ladders 2 steps 12 evals 159
      MOVED two 40 3 | real 3.677070 off 0.895223 | ladders 2 steps 12 evals 188
      MOVED two 80 3 | real 38.042365 off 18.813550 | ladders 2 steps 13 evals 178
    lane short of off: 0

What this says:

- The ratio reproduces the item's (2.78 and 3.70 here against 3.06 and
  4.03 on 0.85.0), and 0.70 of the wall is inside gp_profile_relin():
  the ladder, not the descents after it, is the cost.
- Each ladder is 2 steps up and up to 8 or 9 down (the room down to half
  the median gap), and a fit the ladder moves runs a second ladder from
  its new optimum. Every evaluation is a Laplace objective with its
  inner solve.
- The three rows the start fixes found their higher point at steps d4,
  d5 and d4 (at evaluations 4, 7 and 1 of the step; step logs in
  `cost3-gamma.log`). Down steps past the 6th hold 534 of 4628
  evaluations (0.115): a cap of 6 down steps would cut about a tenth of
  the ladder, the ratio from 3.49 to about 3.2. On the gsigma grid the
  higher maxima sat up to 1/8 below the fit's length scale
  (dev/gp-findings.md, 6390), which 6 steps of 1.5 (1/11.4) still reach;
  that is what to check on all three grids before such a cap. The first
  steps (1866 evaluations) cannot be cut soundly (dev/gp-findings.md,
  short check: the `sigma ~ s(z)` row).
- A lower cap than 5 iterations on the later steps is not safe on this
  evidence: one fixed row read above the fit at its 7th evaluation.

Left open in the backlog with a pointer to these numbers; no change.

## Final runs (dev/gpby-r87-final.sh, 15:28 to 19:57)

Log `dev/gpby-r87-out/final-driver.log`; every per-file and session log
shows `wt-gpby-lib` frmtmb and brms 2.24.0 from `uplib-r87` (564 of 564
files; 6 of 6 sessions).

- Suites, one file per process, `NOT_CRAN=true` (`suite.log`, `SUITE
  ran 564 of 564`), summed per package by `awk`:

      PKG frmtmb pass 28496 fail 6 err 0 skip 244 warn 0
      PKG frmtmb.coupling pass 551 fail 0 err 0 skip 5 warn 0
      PKG frmtmb.eam pass 1855 fail 0 err 0 skip 5 warn 0
      PKG frmtmb.latent pass 700 fail 0 err 0 skip 2 warn 0
      PKG frmtmb.learn pass 474 fail 0 err 0 skip 13 warn 0
      PKG frmtmb.ode pass 549 fail 0 err 0 skip 1 warn 0
      PKG frmtmb.sample pass 4285 fail 1 err 0 skip 18 warn 0
      PKG frmtmb.spatial pass 551 fail 0 err 0 skip 6 warn 0
      PKG frmtmb.survival pass 569 fail 6 err 0 skip 0 warn 0

  All 13 failures are the ones lane-env-r087.md lists for brms 2.24.0
  and mice 3.20.0, each with another owner: test-brms-likelihood.R row
  22c (2, ordinal), test-guardrail1.R:170 (1, ordbeta),
  test-pooled-anova.R:57, :59, :68 (3, misc), test-draws-spellings.R
  (1, ppout), test-cox-bhaz.R (6, cox). frmtmb.sample's
  test-gp-by-draws.R: pass 20.
- Core's 17 `test-*gp*.R` with `FRMTMB_BRMS_FIT_TESTS=true` (`gated.log`,
  `GATED ran 17 of 17`): 0 fail, 0 error, 0 skip, 0 warn.
- OpenBLAS with LAPACK, 0.3.26 and 0.3.32, both the same:
  test-gp-by.R 72 pass, 3 skip (the gated blocks); test-gp-start.R 251;
  test-gp-profile.R 18; test-gp-ar-start.R 49; 0 fail, 0 warn.
- Sessions (`sessions.log`, `SESSIONS ran 6 of 6`): core forward,
  reverse and preload fail 6 (the core failures above), frmtmb.sample
  fail 1 (test-draws-spellings.R), warn 0; 0 LEAK lines without a
  `[with load of ...]` or `[extension session state]` tag.
- R CMD check --as-cran of core (`dev/gpby-r87-check/check.log`): Status:
  1 ERROR, 1 NOTE. The ERROR is the tests: `[ FAIL 4 | WARN 0 | SKIP 636
  | PASS 22289 ]`, the 4 failures test-guardrail1.R:170 (ordbeta) and
  test-pooled-anova.R:57, :59, :68 (misc). The NOTE is "Skipping
  checking math rendering: package 'V8' unavailable".

## Floor and bump

- brms floor: the new gated test "a gp(by = ) term's field adds to the
  gp() terms beside it" needs brms >= 2.24.0 (it fails on 2.23.0 by
  design). DESCRIPTION does not have that floor: Suggests lists `brms` with
  no version (DESCRIPTION:44). The consolidation adds `brms (>= 2.24.0)`;
  the lane does not edit DESCRIPTION.
- Bump: minor (fitted values change on a class of models; no new API).

# Lane gpby (round of 0.68.0): `gp(x, by = f)` and exact `gp()` prediction at new positions

Branch `wt-gpby`, worktree `frmtmb-wt-gpby`, base 9e902909 (frmtmb
0.67.0). Library `wt-gpby-lib`; the "before" arm is `rellib-r5`. Nothing
is committed.

Every number below comes from a script in `dev/gpby-*.R` and the log
beside it (`dev/gpby-*.txt`, gitignored, local). Counts were pasted from
the logs, not typed.

## Punch round 1 (review `dev/reviews/2026-10-05-gpby.md`)

One entry per item. Scripts are `dev/gpby-p1-*.R`, logs beside them.
The reviewer's oracle stands as the record for the band itself: with
the hyperparameters held at the truth, 200 seeds, the simultaneous band
covers 192/200 on the lane against 188/200 on base, and its `"Sigma"`
equals the closed-form posterior covariance to 6.6e-7 relative.

### B1. `frm_curve_deriv(order = 2)` differenced the extra covariance

**Fixed by building the derivative from its sources.** New export
`frm_extra_cov_deriv()` (`R/extra-deriv.R`) returns the covariance of
the `order`-th derivative of the part that is not coefficient
uncertainty. An exact `gp()`'s kriging residual takes the squared
exponential kernel's closed form (`d^o k = (-1)^o He_o(u) / l^o k`,
`d^o d^o' k = (-1)^o He_2o(u) / l^2o k`, probabilists' Hermite
polynomials), minus `g K^-1 g'`. An unseen level differences the rows
`M` of its draw's design with the stencil and forms `(L M) S (L M)'`,
so no covariance is ever differenced. frmtmb.spline's
`frm_curve_deriv()` and `frm_curve_feature()` take it from there
(`sp_extra_deriv()`, `R/curve-cov.R`); the stencil matrix `L` is gone
from `R/curve-deriv.R`. Order 1 goes through the same function, and
the feature code's value and peak standard errors read the extra
variance at the root rows and `frm_extra_cov_deriv(order = 1)`.

The review's constructions on the final build:

| | before | after | reference |
|---|---|---|---|
| exact gp past data, order-2 `.se` at 3.0, 4.2, 4.8, 5.5 | 0, 0, 0, 0.875 | 0.284941, 0.691987, 0.830147, 0.958588 | eps 6e-3: 0.284936, 0.691976, 0.830138, 0.958580 |
| same, simultaneous crit on [3.5, 5.5] | 19.34 | 2.4994 | |
| same, order-1 `.se` | 0.115711, 0.454307, 0.615145, 0.650162 | 0.115697, 0.454314, 0.615238, 0.650127 | |
| `y ~ t + (1 + t \| g)` unseen level, order-2 `.se` | 0 to 1.495 | 0 to 0 | 0 |
| same, order-1 `.se` / closed form | [0.999849, 1.000159] | [1.000000, 1.000000] | 1 |

Logs `dev/gpby-p1-deriv2b-lane.txt` (the reviewer's
`dev/gpby-rev-deriv2b.R`) and `dev/gpby-p1-deriv2-lane.txt`
(`dev/gpby-rev-deriv2.R`; its GP half stencils `extra_cov` itself in
the reviewer's own code and stops, since `extra_cov` is no longer the
matrix it indexed). The order-1 `.se` moved by up to 1.5e-4 relative:
the order-1 stencil on the extra covariance was itself off by up to
0.4 percent of that part at the default step (the review's step table,
`dev/gpby-rev-deriv2.txt`), and the closed form replaced it.

Tests (`extensions/frmtmb.spline/tests/testthat/test-deriv.R`, two new
`test_that` blocks): the review's gp construction against a hand
closed form of `v1`, `v2` from the fitted theta (`.se^2 >= v2`, stable
to 1e-4 under a 4 times larger step, a 21-point simultaneous band with
`.se > 0` and crit below twice the pointwise one, and
`frm_extra_cov_deriv()`'s diagonal equal to `v1`, `v2` to 1e-8 of the
prior derivative variance, `s2 / l^2` and `3 s2 / l^4`: inside the
data `v1` is 1.7e-6 and both formulas lose it to the cancellation
against the prior variance, measured 8.4e-12 absolute,
`dev/gpby-p1-dbg1.R`); and the unseen-level construction (order 1
against `vcov(t, t) + VarCorr` to 1e-6, order 2 below 1e-6 of the
order-1 `.se`, the extra part below 1e-12 of its square). On the
pre-fix build: pass=39 fail=5 error=2
(`dev/gpby-p1-deriv-prefix.txt`); now pass=48 fail=0.

### m1. The fit-route chain that sticks is not a flat-prior chain

Both fixtures of `test-gp-by-draws.R` sample from the formula route
now, `frm_sample(bf(...), family = gaussian(), data = d, chains = 1,
iter = 300, refresh = 0, seed = 4)`, and the fixture's fit is `ds$fit`.

**Whether the fit route's sticking is a defect: yes, filed, and the
lane's first explanation was wrong.** Since frmtmb.sample 0.43.0 the
fit route applies brms's defaults too; on the review's construction
(`y ~ gp(x)`, 60 points, data seed 5) `prior_summary()` is the same
four rows on both routes, `student_t(3, 0.5, 2.5)` Intercept,
`student_t(3, 0, 2.5)` sigma and sdgp, `inv_gamma(1.804861, 0.108106)`
lscale (`dev/gpby-p1-m1.txt`). The fit route at `chains = 1,
iter = 600, seed = 4` has step size NaN, acceptance 0, 300 of 300
transitions divergent and every draw at one point, on rellib-r5 and on
the lane alike; the formula route on the same data and seed samples,
acceptance 0.97 (lane) and 0.92 (base), `dev/gpby-p1-m1b.R`,
`dev/gpby-p1-m1b-{lane,base}.txt`. It is pre-existing and not gp-by;
it is in `dev/test-backlog.md`, Open - medium, with the repro.

### m2. The kriging draw and the nugget

The draw now uses exactly the law the fit gives the latent values: the
smooth conditional covariance plus `gp_nugget * sd^2` as white noise
per DISTINCT position (`gp_krig_factor()`, `R/predict.R`). Two rows at
one position draw one value. The nugget value is unchanged at `1e-6`.

#### Nugget decision (decided by the user, 2026-10-06: keep 1e-6)

`dev/gpby-p1-nugget.R <nugget>` fits five designs with
`assignInNamespace("gp_nugget", ...)` before `frm()`;
`dev/gpby-p1-nugget-brms.R <nugget>` reruns `dev/gpby-brms-epred2.R`
(1500 draws of brms's own `y ~ gp(x, by = f)`) with that nugget. brms
2.23.0 jitters `K` by `1e-12` in the fit and adds `1e-8` to the
predictive variance; `1e-8` is measured as the middle value.

Fits (logs `dev/gpby-p1-nugget-{1e-6,1e-8,1e-12}.txt`):

| design | 1e-6 | 1e-8 | 1e-12 |
|---|---|---|---|
| `gp(x)`, 60 rows | conv 0, pdHess, logLik -63.511402, kappa(K) 1.4e7 | conv 0, pdHess, -63.511402, 1.4e9 | false convergence, max grad 8.1e-2, -63.511127, 1.4e13 |
| `gp(x, by = f)` | conv 0, pdHess, -30.762849 | conv 0, pdHess, -30.762862 | false convergence, no pdHess, -30.762624 |
| `gp(x1, x2)`, 2-D | conv 0, pdHess, -55.840858 | conv 0, pdHess, -55.840862 | conv 0, pdHess, -55.840862 |
| `gp(x)`, 200 rows 0.01 apart | conv 0, pdHess, -59.806187, kappa 9.9e7 | conv 0, pdHess, -59.806188, 9.9e9 | false convergence, no pdHess, -59.808650, 1.0e14 |
| `gp(x)`, 10 position pairs 1e-9 apart | conv 0, pdHess, -20.543721 | conv 0, pdHess, -20.543721 | false convergence, no pdHess, -20.542947 |

`chol(K)` succeeded at every fitted optimum, all three values. On
`gp(x)`, 60 rows, `se.fit` at 2.55, 6.5, 7.5 is 0.172941, 0.414199,
0.511395 at `1e-6`; 0.172941, 0.414134, 0.511420 at `1e-8`; and
0.173453, 0.363052, 1.889262 at `1e-12`, the last from the
unconverged fit. Two rows `1e-9` apart take draws whose difference has
sd 5.7e-4, 5.7e-5 and 5.8e-7 (the nugget's `sqrt(2 nugget) sd`): at
`1e-6` that is 0.27 percent of the field's conditional sd past the data
and larger than the conditional sd inside it (4.6e-4).

Against brms, at the same 1500 draws, per row (x, level): the
sampled field's sd across draws, frmtmb's over brms's, kriging draw on:

| row | 1e-6 | 1e-8 | 1e-12 |
|---|---|---|---|
| 2.55 a | 1.0002 | 1.0000 | 1.0000 |
| 6.50 a | 0.9946 | 0.9952 | 0.9950 |
| 7.50 a | 0.9784 | 0.9857 | 1.0161 |
| 2.55 c | 1.0011 | 1.0011 | 1.0001 |
| 6.50 c | 0.9817 | 0.9832 | 1.0185 |
| 7.50 c | 0.9829 | 0.9901 | 1.0179 |

and the per-draw conditional sd of the field given brms's own draw,
medians in units of the row's posterior sd (brms, then frmtmb):

| row | brms | 1e-6 | 1e-8 | 1e-12 |
|---|---|---|---|---|
| 6.50 a | 6.28e-3 | 7.37e-2 | 2.87e-2 | 6.38e-3 |
| 7.50 a | 1.07e-1 | 3.63e-1 | 2.35e-1 | 1.09e-1 |
| 6.50 c | 5.54e-4 | 2.21e-2 | 5.73e-3 | 4.68e-4 |
| 7.50 c | 1.30e-2 | 1.38e-1 | 6.23e-2 | 1.22e-2 |

Reading: per draw, only `1e-12` reproduces brms's conditional law
(the nugget conditions on noisy latent values and widens it, 3 to 40
times at `1e-6`); across draws all three are within 2.2 percent of
brms's spread, which is what an interval is made of. `1e-12` fails to
converge on four of five maximum-likelihood fits and gives an
unconverged `se.fit` of 1.89 against 0.51; `1e-8` converges on all
five, agrees with `1e-6` on logLik to 1.3e-5 and on `se.fit` to 5e-5
relative, and halves the per-draw gap to brms. The choice is the
user's.

**Decided 2026-10-06: the user keeps `1e-6`**, as the review
recommended (its r1, 180 fits: `1e-6` converges on 45 of 45 per
design set, `1e-8` warns on 6 of 45 and `1e-12` converges on none).
Recorded at the 0.68.0 release (`dev/round-20261005.md`) and in
`dev/round-handoff.md`. If per-draw parity with brms is wanted later,
the place for it is a sampled fit with brms's `1e-12` jitter, not a
maximum-likelihood fit.

### m3. Rows at one unseen position

Fixed in code: the draw is made once per distinct position and copied
(`gp_krig_factor()`'s `idx`). Rows 2 and 3 of the review's construction
(`dev/gpby-p1-krigdraw.R`, 300 draws): max |diff| 0.000e+00,
`identical()` TRUE, sd of the row 0.454. It was 1.498e-08.

### m4. The cost of the kriging draw

The per-draw eigen decomposition was replaced first by a dense
Cholesky, then by a pivoted Cholesky that builds only the kernel
columns it pivots on and stops once every remaining conditional
variance is below `gp_krig_tol = 1e-12` of the prior variance; what
remains joins the white part, so each row's variance is still
`extra_var`. The covariance, the draw and `extra_var` now share one
arithmetic, `P = Ks R^-1` with `R' R = K`, stored by `pred_design()`
in `krig$P` and its row sums in `krig$rs`; with two formulas the
pivots divided one's rounding by the other's, 5.0e-12 against
5.2e-13 now. Accuracy of the factor against `gp_krig_cov()`
(`dev/gpby-p1-krigfactor.R`):

    past     rows 300 | rank  10 | max |C - S| / sd^2 5.194e-13 | diag max rel 1.010e-11 | 0.80 ms per factor
    inside   rows 300 | rank  17 | max |C - S| / sd^2 3.785e-14 | diag max rel 1.053e-09 | 0.80 ms per factor
    neardup  rows   6 | rank   3 | max |C - S| / sd^2 2.040e-16 | diag max rel 6.675e-11 | 0.00 ms per factor

`posterior_epred()` at 300 unseen rows over 300 draws, CPU seconds,
three runs each, with a control of 300 rows at observed positions
(`dev/gpby-p1-krigdraw.R lane|lane dense|base`):

| arm | 300 unseen rows, CPU s | median | control, median |
|---|---|---|---|
| lane, pivoted factor | 0.75 0.78 0.88 | 0.78 | 0.18 |
| lane, dense Cholesky of `gp_krig_cov()` | 4.89 5.83 5.76 | 5.76 | 0.24 |
| base (conditional mean, no draw) | 0.59 0.73 0.63 | 0.63 | 0.38 |

The review measured 7.85 s against 0.47 s for the eigen version. The
machine is shared with other lanes, so CPU time is reported beside the
wall time in the logs and only same-session numbers are compared; an
earlier session put the dense draw at 3.44 s against 0.71 s pivoted,
before `gp_krig_cov()` was rebuilt for memory (m5). Timed one at a
time, 300 times, the steps of a dense draw cost 2.31 s, of which
`exp()` of the `n x n` kernel is 1.03 s, the Cholesky 0.38 s and the
kriging product 0.34 s (`dev/gpby-p1-krigparts.txt`); the pivoted
factor does none of the three at `n x n`.

Counts: 900 calls of `gp_krig_draw()` over three runs of 300 draws,
one factor each, 0 on the control; rank 7 to 15, median 10, over the
300 draws. Per draw the factor allocates `n x r` and vectors of `n`;
the `n x n` kernel and its `n^3` factorization are gone. Test: "the
kriging draw's factor is the conditional covariance"
(`tests/testthat/test-gp-multidim.R`, anisotropic and isotropic 2-D,
past, inside, a repeated and a near-duplicate position): `L L' + white`
equals `gp_krig_cov()` to `4 * gp_krig_tol * sd^2`, and the repeated
position draws one value. It errors on rellib-r5, which has no
`gp_krig_factor()`.

### m5. Memory of `extra_cov`

`extra_cov` is built from blocks (`extra_cov_assemble()`): nothing is
allocated when no source contributes (an empty `sparseMatrix`), a
sparse matrix when the blocks cover at most a quarter of it, dense
otherwise. `gp_krig_cov()` fills its result in column blocks of about
4 MB, upper triangle mirrored, so the result is the only `n x n` it
holds (it was seven: `outer()` alone makes three).
`frm_extra_cov_deriv()` returns the same kinds. Peaks on a 2000-row
grid, gc's max Vcells since a reset less what was in use then; gc
samples at collections, so a peak carries uncollected garbage and
moves between runs (`dev/gpby-p1-mem.R`, `dev/gpby-p1-mem2.R`,
`dev/gpby-p1-mem3.R`, one `n x n` is 30.5 MB):

| call | base | lane, review | lane, final |
|---|---|---|---|
| `frm_lp_basis(gp, extra_cov = TRUE)` | (no argument) | 386 MB peak | 73 to 106 MB own, result 31 MB |
| `frm_lp_basis(s(x), extra_cov = TRUE)` | (no argument) | 2 dense `n x n` | 3.4 MB own, empty sparse |
| `frm_curve(gp, nsim = 1000)` | 192 to 199 MB | 398 MB peak | 223 to 255 MB own |
| `frm_curve(s(x), nsim = 1000)` | 191 MB | 332 MB peak | 199 MB own |
| `frm_curve_deriv(s(x), nsim = 1000)` | 467 MB | | 467 MB own |

The gp curve's remaining excess over base is the kriging covariance
the band now carries and its sum with `A V A'`.

### m6. Band numbers on the final build

`dev/gpby-crit.R lane` (`dev/gpby-p1-crit-lane.txt`):

    GRID [1.0, 5.0] r in [0.00026, 0.00045] | frm_curve crit 2.66513 | A V A' self-standardized 2.66127 | ratio 1.00145
    GRID [5.5, 6.5] r in [0.00011, 0.00207] | frm_curve crit 2.28036 | A V A' self-standardized 2.27772 | ratio 1.00116
    GRID [7.0, 12.0] r in [0.01255, 0.69521] | frm_curve crit 2.43076 | A V A' self-standardized 2.33046 | ratio 1.04304

The first two grids move between builds (recorded 2.6654, 2.2812; the
review's build 2.6698, 2.2880) with the `A V A'` column beside them,
which no extra-covariance change reaches (2.66473 to 2.66127): on a
near-singular covariance the eigen basis of `crit_of()` rotates under
rounding-level changes of the design (the kriging weights now come
through `chol(K)`), and with it which 20000 draws are taken. The grid
past the data, where the band's change matters, is 2.43076 against the
review's 2.4308.

`dev/gpby-cov-band.R lane` over seeds 1 to 400, then
`dev/gpby-cov-summarise.R` (`dev/gpby-p1-cov-summary.txt`):

    == arm lane (lib: C:/Users/adf44/source/r/wt-gpby-lib/frmtmb C:/Users/adf44/source/r/wt-gpby-lib/frmtmb.spline )
      seeds 1 to 400, 400 distinct, 400 fitted, 0 failed
      simultaneous whole-curve coverage 324 / 400 = 0.8100, binomial mcse 0.0196, Wilson 95% (0.7687, 0.8454)
      pointwise per-point coverage 0.8866
      critical value: median 2.8038, range (2.5797, 3.0783)
    == paired on 400 seeds: crit lane / base median 1.0383, range (0.9962, 1.0994); covered by lane only 13, by base only 0; pointwise identical on 400

frmtmb.spline's NEWS carries 2.431.

### m7. BREAKING marks in NEWS

Core `NEWS.md`, Breaking changes: `get_prior()` lists no class `"sd"`
rows for a `gp()` term; `summary()$gp` lengthscale rows take brms's
names (`lscale(gpxzx)` for `lscale(gpxz[1])`; the `sdgp(gpx)` row was
already brms's, `dev/gpby-p1-sumgp-{lane,base}.txt`). New features:
`frm_extra_cov_deriv()`, and `extra_cov`'s sparse, empty and dense
forms (the `extra_white` element is gone). frmtmb.spline `NEWS.md`,
Breaking changes: `"Sigma"` is the whole covariance, `A V A'` plus
`extra_cov`; `frm_curve_deriv()` leaves out the nugget and takes the
extra part's derivative from `frm_extra_cov_deriv()`. frmtmb.sample
`NEWS.md`: the draw's nugget and its cost.

### m8. The class-`"sd"` refusal's separator

On `y ~ gp(x)` with `set_prior(class = "sd")` the message now ends
"This model has no random-effect standard deviations. A gp() term's
standard deviation is class "sdgp", as in brms", and with a group term
beside it "... (no resp, dpar or nlpar). A gp() term's standard
deviation is ..." (`dev/gpby-p1-m8.txt`).

### m9. Absolute correlation bounds

`test-gp-by-draws.R`: a variance ratio within four Monte Carlo
standard errors, `4 * sqrt(2 / (n - 1))`; a correlation of two
different fields within `4 / sqrt(n)`; one field's correlation within
`4 * (1 - rho^2) / sqrt(n)` of `rho` read off `extra_cov`.
`test-gp-by.R` (the scaled range of a sub-GP's inputs): within eight
ulps of the 1 it is scaled to.

### m10. The `test-fd-chain.R` reference

The reference is now the per-coefficient route at step 1e-7
(`fdc_plain()`), truncation about 1e-9 and rounding about 2e-9, with
the bound `fdc_tol <- 1e-7` derived from those in the comment. The
review's fixture, `gp(x) + (1 | g)` at a seen level, is in the second
test: the coefficient part of the chain route's `Est.Error`,
`sqrt(Est.Error^2 - (dP/deta)^2 extra_var)`, against `fdc_plain()`
within 1e-6. pass=11 fail=0.

### m11. Check C on `gp()` in sigma and in a multivariate model

`tests/testthat/helper-brms.R`: brms's dpar-suffixed GP data names
(`Kgp_sigma_1`, `Dgp_`, `Igp_`, `dmax_`), a block's prefix matched by
its dpar or by its response (`brms_prefix_is()`), and response-
suffixed latent names (`zgp_y_1_1`) in `brms_inner_pat`. New gated
test in `test-gp-by.R`: `ysig ~ x, sigma ~ gp(x, by = f, k = 6)`,
`mvbf(y ~ gp(x, by = f, k = 8), y2 ~ gp(x, k = 6))` and both with
`by = f`, `set_rescor(FALSE)`, each `brms_lp_check(joint = TRUE)` on
the review's data. Gated `test-gp-by.R`: pass=82 fail=0.

### Found, not mine: `disc ~ 0 + gp(x)`

Not local to gp: `disc ~ 0 + (1 | g)` stops the same way, while
`disc ~ 0 + s(x)` (it keeps a fixed column), `sigma ~ 0 + gp(x)` and
`sigma ~ 0 + (1 | g)` work. `est$betad` is NULL when `disc` has no
fixed column, and `lp_eta_design()` multiplies by it
(`dev/gpby-p1-disc.R`, `dev/gpby-p1-disc2.R`, `.txt`). Filed in
`dev/test-backlog.md`, Open - medium.

### For consolidation

The fixes lane's `s()` basis (`diagonal.penalty = TRUE`) moves the
truncation error of references on smooth fixtures. On the merged tree,
rerun: `test-fd-chain.R` (the `fdc_tol` bound on the `s()` cells),
`test-predict-re-uncertainty.R` (the three `sqrt(eps)` bounds),
`test-emmeans.R`, `test-brms-suite-emmeans.R`, `test-prior-compat.R`,
`test-brms-priors.R`, `test-get-prior-route.R` and frmtmb.eam's
`test-family.R`. The new tests of this round use `gp()` and group
terms only and do not reach `s()`.

### Tests and checks on the final build

Affected files one per process, gated (`dev/gpby-p1-tests.sh`,
`dev/gpby-p1-tests-b/`): test-brms-likelihood 543, test-emmeans 56,
test-fd-chain 11, test-gp-by 82, test-gp-multidim 52,
test-predict-re-uncertainty 78, test-prior-compat 198, frmtmb.sample
test-gp-by-draws 20, frmtmb.spline test-curve 68, test-deriv 48,
test-difference 61, test-new-levels 57; all fail=0 error=0 warn=0.

Plain tier of every file, `dev/gpby-suite.sh plain lane`
(`dev/gpby-suite-plain-lane/SUMMARY.txt`):

    tier plain arm lane, 341 files
    frmtmb files=204 pass=14173 fail=0 error=0 skip=171 warn=0
    frmtmb.coupling files=11 pass=542 fail=0 error=0 skip=5 warn=0
    frmtmb.eam files=29 pass=1743 fail=0 error=0 skip=3 warn=0
    frmtmb.latent files=10 pass=359 fail=0 error=0 skip=2 warn=0
    frmtmb.learn files=15 pass=429 fail=0 error=0 skip=13 warn=0
    frmtmb.ode files=11 pass=547 fail=0 error=0 skip=1 warn=0
    frmtmb.sample files=46 pass=2319 fail=0 error=0 skip=4 warn=0
    frmtmb.spline files=15 pass=566 fail=0 error=0 skip=1 warn=0

Gated tier of frmtmb.sample, frmtmb.spline and core's
`test-brms-suite-*.R` (`dev/gpby-p1-gated.sh`,
`dev/gpby-p1-gated/SUMMARY.txt`):

      BAD RESULT test-brms-suite-emmeans.R pass=10 fail=1 error=0 skip=0 warn=0
      BAD RESULT test-brms-suite-methods.R pass=161 fail=1 error=0 skip=0 warn=0
    frmtmb files=10 pass=431 fail=2 error=0 skip=0 warn=0
    frmtmb.sample files=46 pass=2535 fail=0 error=0 skip=1 warn=0
    frmtmb.spline files=15 pass=566 fail=0 error=0 skip=1 warn=0

The two failures are the two stale "now HOLDS" verdicts of section 5,
unchanged.

`R CMD check --as-cran` on the final tree, `dev/gpby-check.sh`, logs
`dev/gpby-p1-check-{core,frmtmb.spline,frmtmb.sample}.log`: core
Status: 1 NOTE, frmtmb.spline Status: 1 NOTE, both "Skipping checking
math rendering: package 'V8' unavailable"; frmtmb.sample Status: OK.

## 1. What brms 2.23.0 does, read off its own code and output

`dev/gpby-brms-explore.R` (log `dev/gpby-brms-explore.txt`) runs
`stancode()`, `standata()` and `default_prior()` on nine designs, and
`dev/gpby-brms-newlevel.R` (log `dev/gpby-brms-newlevel.txt`) runs
`posterior_epred()` on brms's stored `brmsfit_example6`.

* `gp(..., by = NA, k = NA, cov = "exp_quad", iso = TRUE, gr = TRUE,
  cmc = TRUE, scale = TRUE, c = 5/4)`. **`iso = TRUE` is the default**:
  `gp(x, z)` declares `vector[1] lscale_1`. frmtmb's default was
  `iso = FALSE` with a comment calling that brms's; it was wrong.
* A factor `by` is `Kgp` sub-GPs, one per column of
  `model.matrix(~ 0 + byval)` (`cmc = TRUE`) or `~ 1 + byval`
  (`cmc = FALSE`). Sub-GP `j` sees only rows `Igp_j = which(Cgp != 0)`,
  is multiplied by `Cgp`, and is scaled (`dmax`), centered and bounded
  (`L`) over those rows alone; `gr = TRUE` groups them to distinct
  positions (`Jgp`). Each has its own `sdgp_1[j]` and `lscale_1[j]`.
  A numeric `by` is one GP multiplied by `Cgp` on every row.
* Names: `sdgp_<sfx1>`, `lscale_<sfx2>`, `zgp_<sfx1>[i]`, with
  `sfx1 = "gp" + rename(vars) + rename(by) + level` (`gpxfa`,
  `gpxfIntercept` under `cmc = FALSE`) and, for a non-isotropic term,
  `sfx2 = outer(sfx1, covars, paste0)`, levels varying fastest
  (`lscale_gpxzfax`, `lscale_gpxzfbx`, ...). `summary()$gp` rows are
  the same names with `sdgp(...)` and `lscale(...)`.
* Defaults: `sdgp` takes `def_scale_prior`, `student_t(3, 0, 2.5)` on
  this data; `lscale` takes `inv_gamma` per sub-GP from
  `def_lscale_prior()`, tuned to that sub-GP's scaled distances.
* **A by-level the fit never saw is refused**, by `validate_newdata()`:
  "New factor levels are not allowed. Levels allowed: '0', '1'. Levels
  found: '0', '1', '2'", with or without `allow_new_levels = TRUE`. A
  missing `by` column is refused too.
* **Prediction at a new position draws the field**: on fit6, the same
  five draws of `posterior_epred()` at three new `Age` values under two
  seeds differ by up to 1.567822 (`dev/gpby-brms-newlevel.txt`), so
  brms draws from the conditional (`brms:::.predictor_gp_new()`, an
  `rmulti_normal()` of `K** - v'v + 1e-8`), not its mean.

## 2. `gp(x, by = f)` in core

**What changed.** `parse_gp_call()` (`R/parse.R`) takes brms's argument
list, exact names only (`aa$c` would partial-match `cmc`). The frame
(`R/frame.R`, the gp section of the component builder) builds one gp or
hsgp block per sub-GP from `gp_sub_terms()` (`R/gp-by.R`): its rows,
its multiplier, its own `dmax` (1 under `scale = FALSE`), center and
boundary over its own rows (distinct ones under `gr = TRUE`), brms's
`sfx1`/`sfx2` and the written term it belongs to (`gp_brms`). The
objective, the Laplace step and the sampler need no change: the blocks
are independent. Prediction (`pred_design()`, `R/predict.R`) reads the
multiplier off newdata with `gp_by_mult()`, which refuses an unseen
level with brms's message. `gp_brms_terms()` and `gp_brms_values()`
give brms's names and values to `variables()`, `hypothesis()` (through
`hyp_env_vals()`) and `summary()$gp` (`summary_gp_frame()`).

**Likelihood, against brms's Stan program.** Check C of
`dev/brms-likelihood-tests.md`: brms's `log_prob` at frmtmb's estimates
(flat priors) against frmtmb's joint density, and brms's gradient in its
latent `zgp`. `dev/gpby-lpcheck.R`, log `dev/gpby-lpcheck.txt`:

    RES y ~ gp(x, by = f, k = 8) | const -2.842e-14 | max_grad 2.776e-15 | ours -76.853269
    RES y ~ gp(x, by = w, k = 8) | const 0.000e+00 | max_grad 9.992e-16 | ours -83.245140
    RES y ~ gp(x, by = f, k = 8, cmc = FALSE) | const -2.842e-14 | max_grad 9.215e-15 | ours -76.998211
    RES y ~ gp(x, by = f, k = 8, gr = FALSE) | const -2.842e-14 | max_grad 1.887e-15 | ours -76.863579
    RES y ~ gp(x, z, by = f, k = 5, iso = FALSE) | const -2.842e-14 | max_grad 2.554e-14 | ours -105.394090
    RES y ~ gp(x, z, by = f, k = 5) | const 0.000e+00 | max_grad 1.416e-14 | ours -105.809134

The same check is a test (`test-gp-by.R`, gated) for the first two. The
translator in `tests/testthat/helper-brms.R` now maps `Kgp > 1`
(`brms_gp_term()`, per-sub-GP `dmax_<i>_<j>`, `zgp_<i>_<j>`), and
declares one lengthscale for an isotropic multi-dimensional term, which
it did not (the old rule repeated it per dimension and only ever ran in
one dimension).

The EXACT form cannot pass check C, for the nugget divergence already
recorded (frmtmb `1e-6` on the correlation, brms `1e-12` absolute). Its
validation is structural against brms's `standata()` (each sub-GP's
`Igp`, `Xgp` scaled to unit range, and for the Hilbert-space form the
basis rows and `slambda`, all equal to 1e-12) and against the closed
form: the gaussian marginal likelihood of independent sub-GPs with
frmtmb's nugget equals `-logLik()` to 1e-8 relative, and an `optim()`
of it from a perturbed start finds no better value (factor `by`,
numeric `by`, `cmc = FALSE`; `test-gp-by.R`).

**Names.** `variables(y ~ gp(x, by = f))` is `b_Intercept, sdgp_gpxfa,
sdgp_gpxfb, sdgp_gpxfc, lscale_gpxfa, lscale_gpxfb, lscale_gpxfc,
sigma`, and `summary()$gp` rows are `sdgp(gpxfa)` ... `lscale(gpxfc)`;
the lengthscale divided by each level's own largest distance, to 1e-12.
A plain `gp(x)` fit now lists `sdgp_gpx` and `lscale_gpx`; on 0.67.0
`variables()` listed neither.

**Priors.** Classes `"sdgp"` and `"lscale"` are native (`R/priors.R`,
`resolve_gp_class()` in `resolve_priorlist()`), with `coef` brms's sub-GP
name, on brms's natural scales with the log-Jacobian. The lengthscale
density sits at `theta - log(dmax)` through a constant entry `shift`
(`entry_offset()`, and `prior_draw_to_internal()` for `frm_simulate()`).
The MAP objective of a fit with a `normal()` on one sub-GP's lscale and
an `exponential()` on another's sdgp is the likelihood less the
hand-computed log densities to 1e-8 relative (`test-gp-by.R`). Class
`"sd"` no longer reaches a gp block, as in brms. `get_prior()` lists
brms's rows. frmtmb.sample's defaults are brms's: `dev/gpby-priors.R`
(log `dev/gpby-priors.txt`) compares every `sdgp`/`lscale` row of brms's
`default_prior()` with `get_prior(route = "sample")` on nine designs:

    ROWS 63 compared, 0 differ

(brms writes an empty string on a per-coefficient row with no prior and
frmtmb `(flat)`; the comparison reads both as flat.) `def_lscale_prior()`
calls `nleqslv`, which frmtmb.sample does not import;
`brms_lscale_prior()` solves the same two equations by Newton's method
with step halving, and every inv_gamma above agrees to brms's six
printed decimals.

**`conditional_effects()`.** A `y ~ gp(x)` fit had "No plottable
predictors found for dpar 'mu'" on 0.67.0 (`dev/gpby-ce.R`). `gp()`
covariates and the `by` variable are now effects and a multi-variable
term adds its pairs, as brms's `get_all_effects_type(x, "gp")` does:
`x`, `f`, `x:f` for `gp(x, by = f)`; the `x:f` display is each level's
own curve (`test-gp-by.R`).

**Sampling.** `frm_sample()` on `gp(x, by = f)` runs, and its draws carry
`sdgp_gpxfa`, `lscale_gpxfa`, ... on brms's scales (`gp_brms_natural()`,
exported for frmtmb.sample beside `brms_par_labels()`), equal to
`exp(theta)` and `exp(theta) / dmax` to 1e-12 (`test-gp-by-draws.R`).
`zgp` is not mapped: frmtmb samples the field itself, `b[i]`, which is
not brms's standardized `zgp`.

## 3. The joint covariance of the predicted field (item 2)

**The seam.** `frm_lp_basis(extra_cov = TRUE)` returns `extra_cov`, the
`n x n` covariance over the rows of everything in `extra_var`, and
`extra_white`, the nugget's share. `pred_design()` keeps each exact
sub-GP's kriging pieces (`krig`: the unseen rows, their positions, the
weights, the cross kernel, in correlation units); `gp_krig_cov()` forms
`sd^2 (k(X, X) - Xw Ks')` times the multipliers; `lp_extra_cov()` adds
every new level's `M S M'` over the rows its `extra_var_blocks()` key
reaches (the `new_key` grouping), so one unseen level is one draw and two
are two. Its diagonal is set to `lp_extra_var_vec()`, so a band and
`se.fit` read the same number to the bit. Two rows at one position get
the same residual exactly (`S[same] <- s`), which is what makes a
difference at one position cancel to the bit rather than to a rounding.
Rows at an observed position now carry the indicator exactly instead of
kriging weights that equal it to roundoff.

**(a) The simultaneous band.** `frmtmb.spline` draws from
`A V A' + extra_cov` and standardizes by its diagonal.
`dev/gpby-crit.R` rebuilds the R9 table of
`dev/reviews/2026-09-08-diffcurve.md` (whose data generator was not
kept), `y ~ fac + gp(x)`, 60 points on [0, 6], noise 0.2,
`nsim = 20000`, seed 1. Logs `dev/gpby-crit-base.txt` and
`dev/gpby-crit-lane.txt`:

    base GRID [1.0, 5.0]   r in [0.00026, 0.00045] | frm_curve crit 2.66436 | A V A' self-standardized 2.66473 | ratio 0.99986
    base GRID [5.5, 6.5]   r in [0.00011, 0.00207] | frm_curve crit 2.28636 | A V A' self-standardized 2.28660 | ratio 0.99990
    base GRID [7.0, 12.0]  r in [0.01255, 0.69521] | frm_curve crit 2.02211 | A V A' self-standardized 2.33046 | ratio 0.86769
    lane GRID [1.0, 5.0]   r in [0.00026, 0.00045] | frm_curve crit 2.66538 | A V A' self-standardized 2.66473 | ratio 1.00024
    lane GRID [5.5, 6.5]   r in [0.00011, 0.00207] | frm_curve crit 2.28116 | A V A' self-standardized 2.28660 | ratio 0.99762
    lane GRID [7.0, 12.0]  r in [0.01255, 0.69521] | frm_curve crit 2.42491 | A V A' self-standardized 2.33046 | ratio 1.04053

Extrapolating, the shipped critical value was 0.868 of the reviewer's
lower bound (it was 0.851 on the review's data, 1.17485 inverted), and
the new one is 1.0405 of it, above it as the review predicted, since a
residual that decorrelates faster than the mean pushes the maximum up.

**Coverage.** `dev/gpby-cov-band.R`: per seed, the true field is one
draw of the model's own GP (sd 1, lengthscale 1) at 60 observed
positions on [0, 6] and 25 grid points on [4, 9] jointly;
`y = 0.5 + f + N(0, 0.2^2)`; the band covers when the truth is inside
at all 25 points. 400 seeds per arm, 4 processes of 100, `nsim = 4000`
with the seed as the simulation seed. `dev/gpby-cov-summarise.R`, log
`dev/gpby-cov-summary.txt`, pasted verbatim:

    == arm base (lib: C:/Users/adf44/source/r/rellib-r5/frmtmb C:/Users/adf44/source/r/rellib-r5/frmtmb.spline )
      seeds 1 to 400, 400 distinct, 400 fitted, 0 failed
      simultaneous whole-curve coverage 311 / 400 = 0.7775, binomial mcse 0.0208, Wilson 95% (0.7342, 0.8155)
      pointwise per-point coverage 0.8866
      critical value: median 2.6976, range (2.5598, 2.8123)
    == arm lane (lib: C:/Users/adf44/source/r/wt-gpby-lib/frmtmb C:/Users/adf44/source/r/wt-gpby-lib/frmtmb.spline )
      seeds 1 to 400, 400 distinct, 400 fitted, 0 failed
      simultaneous whole-curve coverage 324 / 400 = 0.8100, binomial mcse 0.0196, Wilson 95% (0.7687, 0.8454)
      pointwise per-point coverage 0.8866
      critical value: median 2.7996, range (2.5787, 3.0753)
    == paired on 400 seeds: crit lane / base median 1.0379, range (0.9958, 1.0983); covered by lane only 13, by base only 0; pointwise identical on 400

Paired, the change only adds coverage: 13 seeds the new band covers and
the old did not, none the other way, and the pointwise band is
identical on all 400 (it already carried the variance). The rest of the
shortfall from 0.95 is not the band's: the pointwise band covers 0.887
per point, which is plug-in maximum likelihood on two GP
hyperparameters from 60 points, and a band built on those estimates
inherits it. This design was chosen to be the band's own failure mode
(half the grid past the data); I did not run a design that separates
the band from the plug-in error, such as known hyperparameters, and
the coverage numbers should be read as before against after, not as
calibration. The lane arm was run twice; the first run overlapped a
core reinstall into the lane library, so it was discarded and rerun
on a stable library, with identical counts.

**(b) A difference at different exact positions** is computed from one
call on the stacked grid: `E11 + E22 - E12 - E21`. `sp_same_latent()`
is deleted. Against the closed form built from the fitted kernel by
hand, `test-difference.R` asserts agreement to 1e-6 at shifts 0.05 and
1, and on the mirrored grid (kriging variances equal to 1.11e-16,
different draws) where the residual's share is real. A shift of 1e-10
differs from the one-position difference by exactly the two nuggets,
`2e-6 sd^2` in variance (to 1e-3 relative): the nugget is white noise
and does not cancel between two positions. The by-factor smooth beside
a `gp()`, which the old predicate refused, differences to the
coefficient part alone to 1e-10. The same seam removes the refusal of
every route under `allow_new_levels = TRUE` (`sp_new_level_stop()` is
deleted): two different unseen levels add their variances to 1e-10, one
unseen level on both sides cancels, a random intercept leaves the
derivative's standard error unchanged (1e-6) and a random slope adds its
variance to it (1e-4 against the slope variance read off `extra_var` at
three values of `t`).

The derivative and a peak's standard error use `extra_cov - extra_white`:
the nugget is white noise and a finite difference of it divides
`2e-6 sd^2` by `4 e^2`, which with `e = 1e-6` of the range is enormous.

**emmeans.** `emm_basis_grid()` adds each part's `extra_cov` to `V`, and
`emm_check_part()` no longer refuses an exact `gp()` at an unseen
position. A mean at `mean(x)`, which no observation holds, has
`frm_linpred()`'s standard error to 1e-8, and the contrast between two
levels at that position has `sqrt(vcov()["fB", "fB"])` to 1e-8
(`test-emmeans.R`; refused on 0.67.0).

**(c) The finite-difference `Est.Error`.** `fit_fd_se()` takes
`b_chain`: for a smooth, `gp()` or `hsgp()` block the derivative of the
output in the block's coefficients is `(d out / d eta) Z`, and
`d out / d eta` on every row is ONE pair of evaluations with that
predictor's `eta` moved by the step (`fit$eta_shift`, read in
`lp_eta_design()`). The same derivative carries `extra`, the kriging and
new-level variance, which this route left out. The batched, chain and
per-coefficient columns now mix in one quadratic form (before, one
unbatched coefficient sent every coefficient to the per-coefficient
route). `dev/gpby-fdcost.R` counts every call of the fitted value,
estimate included, on the cells of `dev/resmooth-batchcost.R` with
their seeds (logs `dev/gpby-fdcost-base.txt`, `dev/gpby-fdcost-lane.txt`):

    base A gp(x) n_b=160, newdata 3 NEW positions, NA evals  330 | 1.8700 s | Est.Error[1, 2, 1] 0.08182400254
    base B gp(x) n_b=160, in sample, NA               evals   12 | 0.0256 s | Est.Error[1, 2, 1] 0.09957996612
    base C gp(x) n_b=160, newdata 3 observed, NA      evals   12 | 0.0391 s | Est.Error[1, 2, 1] 0.09957996612
    base D s(x,k=8)+(1|g) 40 lv, in sample, NULL      evals   26 | 0.1525 s | Est.Error[1, 2, 1] 0.09224894051
    base E s(x,k=8)+(1|g) 40 lv, in sample, NA        evals   24 | 0.1587 s | Est.Error[1, 2, 1] 0.03776644314
    base F hsgp(x) k=12, in sample, NA                evals   34 | 0.0484 s | Est.Error[1, 2, 1] 0.07602082
    base CONTROL x+(1|g) 40 lv, in sample, NULL       evals   12 | 0.0525 s | Est.Error[1, 2, 1] 0.05414304746
    lane A gp(x) n_b=160, newdata 3 NEW positions, NA evals   12 | 0.1156 s | Est.Error[1, 2, 1] 0.08182412751
    lane B gp(x) n_b=160, in sample, NA               evals   12 | 0.0222 s | Est.Error[1, 2, 1] 0.09957996612
    lane C gp(x) n_b=160, newdata 3 observed, NA      evals   12 | 0.0203 s | Est.Error[1, 2, 1] 0.09957996612
    lane D s(x,k=8)+(1|g) 40 lv, in sample, NULL      evals   16 | 0.0750 s | Est.Error[1, 2, 1] 0.09224894051
    lane E s(x,k=8)+(1|g) 40 lv, in sample, NA        evals   14 | 0.0563 s | Est.Error[1, 2, 1] 0.03776644314
    lane F hsgp(x) k=12, in sample, NA                evals   12 | 0.0184 s | Est.Error[1, 2, 1] 0.07602082
    lane CONTROL x+(1|g) 40 lv, in sample, NULL       evals   12 | 0.0459 s | Est.Error[1, 2, 1] 0.05414304746

330 is resmooth's 329 plus the estimate's own call. Cells B to F and the
control print the same `Est.Error` to 10 digits on both arms, so the
chain rule is the per-coefficient derivative there (the test asserts
1e-6 relative). Cell A moves in the seventh digit, which is the kriging
variance at three positions inside the data; past the data it is not
small: on `test-fd-chain.R`'s fixture at `x = 2.6` and `3.2`, 0.67.0's
`Est.Error` is 8 percent short of `sqrt(plain^2 + (dp/deta)^2 extra_var)`
with `dp/deta` written out for the cumulative logit, and the lane's
agrees with it to 1e-5. The wall clock in cell A, 1.87 s to 0.116 s, is
still 2.3x 0.64.0's 0.0497 s (the count is 12 against 0.64.0's 11 for
the same reason as the 330: one call more than that record counted).
The analytic route `ord_prob_se()`, which `conditional_effects()` takes
for an ordinal family, had the same missing term and now adds it.

**Against brms's posterior predictive.** `dev/gpby-brms-epred2.R` fits
`y ~ gp(x, by = f)` in brms (2 chains of 1500, 750 warmup, seed 2026,
the test data) and maps every one of its 1500 draws into frmtmb's
parameters (`theta = log sdgp, log(lscale * dmax)`, `b = L zgp` with
brms's own kernel). frmtmb.sample's per-draw predictor now draws the
field at an unseen position from its conditional law
(`fit$krige_draw`, set by `draws_fit_at()`). Log
`dev/gpby-brms-epred2.txt`, the spread across the same 1500 draws:

    row 1 x 2.55 f a | 0.39523 | 0.39526 | 1.0001 | 0.39523 | 1.0000
    row 2 x 6.50 f a | 0.57846 | 0.57648 | 0.9966 | 0.56727 | 0.9806
    row 3 x 7.50 f a | 0.93147 | 0.90733 | 0.9741 | 0.80167 | 0.8607
    row 4 x 2.55 f c | 0.38052 | 0.38069 | 1.0004 | 0.38066 | 1.0004
    row 5 x 6.50 f c | 0.48870 | 0.48671 | 0.9959 | 0.46664 | 0.9549
    row 6 x 7.50 f c | 0.63475 | 0.63774 | 1.0047 | 0.57599 | 0.9074

(columns: brms `posterior_epred()` less its intercept | frmtmb with the
draw | ratio | frmtmb with the conditional mean only, the 0.67.0 route |
ratio). With the draw the spread is 0.974 to 1.005 of brms's; without it
0.861 to 1.000. Draw by draw the two conditional LAWS are not the same,
and the cause is the nugget divergence again: in units of brms's
posterior sd at the row, the conditional sd at `x = 7.5`, `f = a` is a
median 0.107 in brms and 0.363 in frmtmb, and the conditional means
differ by a median 0.157. A `1e-12` nugget lets a long-lengthscale
field be extrapolated from components that `1e-6` treats as noise. The
two move spread between the mean and the draw and agree on the total.
The test pins frmtmb's own law instead: 1500 repetitions of one draw
have the conditional variance `frm_lp_basis()` reports to 0.15 (four
relative standard errors of a variance from 1500 draws) and the
correlation of two positions of one field to 0.1
(`test-gp-by-draws.R`). On 0.67.0 the variance across repetitions was
exactly zero.

A side fix found here: kriging solved `K` with the sd in it, so a
sampled draw whose sd underflows (seen on a fit-route chain that stuck;
Punch round 1, m1) made the
solve exactly singular. The weights are computed in correlation units
now.

## 4. Tests seen to fail on rellib-r5

Logs `dev/gpby-base-tests/*.txt` (lane logs `dev/gpby-core-tests/`,
`dev/gpby-spline-tests/`). Behavioral failures on base, by test:

* `test-gp-by.R` "variables() lists a gp() term's sdgp_ and lscale_":
  `variables(f0)` was `b_Intercept, sigma`. "conditional_effects()
  draws a gp() term's covariates": "No plottable predictors found". The
  other blocks of the file fail on base at `gp(x, by = f)` itself, the
  weak form.
* `test-gp-multidim.R`: the default `gp(x1, x2)` fit had logLik
  different from the `iso = TRUE` fit and three `confint_varcorr()`
  terms instead of two.
* `test-fd-chain.R`: 250 and 34 evaluations against 12 and 12; and the
  kriging term, `Est.Error` 0.07994 relative short of the closed form,
  not above the plain route.
* `test-emmeans.R`: "emmeans cannot use this reference grid: an exact
  gp() term is predicted at a position the fit did not see".
* frmtmb.spline `test-curve.R` (new block): `sqrt(diag(Sigma))` 0.448
  relative away from `.se`, and the critical value 2.02 below the bound
  2.28. `test-difference.R`: both new blocks refused by the
  `sp_same_latent()` message. `test-new-levels.R`: "a difference across
  two unseen levels" refused; the "every route" block errors on
  `extra_cov` (weak form; its behavioral failure is the record in
  `dev/reviews/2026-09-29-splinecurve.md`, Finding A).
* frmtmb.sample `test-gp-by-draws.R` "a plain gp() draws the field past
  its positions too": the variance across 1500 repetitions of one draw
  was 1.00 relative short of the conditional variance, that is zero.

## 5. Ledger rows

`dev/brmsport-verdicts.tsv` is not edited. The fixture fit6 of both
`helper-brms-suite.R` files is now brms's own formula,
`volume ~ Trt + gp(Age, by = Trt, gr = TRUE)`. The gated run (section
6) shows exactly two stale verdicts, both "now HOLDS":

* `brmsfit-methods:991` (`lscale_volume_gpAgeTrt0`,
  `lscale_volume_gpAgeTrt1` in `variables(fit6)`), recorded "cannot
  transfer ... needs gp(Age, by = Trt)".
* `emmeans:42` (`emmeans(fit6, "Age", by = "Trt", epred = TRUE)`),
  recorded "cannot transfer ... the kriging covariance between two grid
  points is not available".

No other row that reads fit6 changed its outcome.

## 6. Suites

`dev/gpby-suite.sh` runs every test file of core and the seven
extensions, one R process per file, through `dev/gpby-runtest.R` (which
sums `failed` and `error` and prints `BAD` lines). Sibling extensions
I did not change load from `rellib-r5` with this lane's core first,
which the `lib:` lines show. Summaries generated by the script, pasted:

Plain tier (`NOT_CRAN=true`), `dev/gpby-suite-plain-lane/SUMMARY.txt`:

    tier plain arm lane, 341 files
    frmtmb files=204 pass=14161 fail=3 error=0 skip=170 warn=0
      BAD RESULT test-predict-re-uncertainty.R pass=75 fail=3 error=0 skip=0 warn=0
    frmtmb.coupling files=11 pass=542 fail=0 error=0 skip=5 warn=0
    frmtmb.eam files=29 pass=1743 fail=0 error=0 skip=3 warn=0
    frmtmb.latent files=10 pass=359 fail=0 error=0 skip=2 warn=0
    frmtmb.learn files=15 pass=429 fail=0 error=0 skip=13 warn=0
    frmtmb.ode files=11 pass=547 fail=0 error=0 skip=1 warn=0
    frmtmb.sample files=46 pass=2319 fail=0 error=0 skip=4 warn=0
    frmtmb.spline files=15 pass=556 fail=0 error=0 skip=1 warn=0

The three failures were three assertions that two finite-difference
routes agree to 8 or 100 ulps. The chain rule is a different central
difference of the same derivative, and the measured gaps are 4.6e-11,
6.8e-11 and 2.7e-10 relative, the square of the 1e-5 step; the
defects those tests pin were 0.676, 0.52 and several-fold. The bound
is now `sqrt(.Machine$double.eps)` relative, with the reason in each
comment; rerun alone, `test-predict-re-uncertainty.R` pass=78 fail=0.

Gated tier (`FRMTMB_BRMS_FIT_TESTS=true` too),
`dev/gpby-suite-gated-lane/SUMMARY.txt`:

    tier gated arm lane, 341 files
    frmtmb files=204 pass=16451 fail=2 error=0 skip=14 warn=0
      BAD RESULT test-brms-suite-emmeans.R pass=10 fail=1 error=0 skip=0 warn=0
      BAD RESULT test-brms-suite-methods.R pass=161 fail=1 error=0 skip=0 warn=0
    frmtmb.coupling files=11 pass=542 fail=0 error=0 skip=5 warn=0
    frmtmb.eam files=29 pass=1743 fail=0 error=0 skip=3 warn=0
    frmtmb.latent files=10 pass=359 fail=0 error=0 skip=2 warn=0
    frmtmb.learn files=15 pass=500 fail=0 error=0 skip=2 warn=0
    frmtmb.ode files=11 pass=547 fail=0 error=0 skip=1 warn=0
    frmtmb.sample files=46 pass=2535 fail=0 error=0 skip=1 warn=0
    frmtmb.spline files=15 pass=556 fail=0 error=0 skip=1 warn=0

The two failures are the stale verdicts of section 5, which are
expected. The skips are `test-drmtmb-agreement.R` (13, its own gate,
`FRMTMB_DRMTMB_FIT_TESTS`), `test-fuzz.R` (1) and the extensions'
`test-scale.R` files (the scale tier's gate). Run with its gate,
`test-drmtmb-agreement.R` gives pass=131 fail=0 skip=0
(`dev/gpby-core-tests/test-drmtmb-agreement.txt`). The plain tier ran
before the three tolerances were changed and the gated tier after.

## 7. Not done, and found but not fixed

* **`cov = "matern32"`, `"matern52"`, `"exponential"`.** brms's other
  kernels are refused by name. The exact form needs the kernel in
  `gp_corr()` and `gp_cross_cov()`; the Hilbert-space form needs brms's
  spectral densities (`spd_gp_matern32()` and the rest, in
  `R/formula-gp.R`). Not started.
* **The exact `gp()` nugget** (`1e-6` on the correlation against brms's
  `1e-12`) is unchanged: it is the maintainer's decision recorded in
  `dev/brms-likelihood-tests.md`, and section 3 measures what it does to
  a prediction at a new position.
* **`zgp` is not a draw name.** frmtmb samples the field, `b[i]`, and
  brms its standardized `zgp`; mapping one to the other is the change of
  variables `L^-1 b`, which a draw column cannot be renamed into.
* **The draws' column order** puts each sub-GP's `sdgp` beside its
  `lscale` (template order); brms puts every `sdgp` first. Names match,
  order does not, because the sampler reads columns by position.
* **Core `predict()`** (the maximum-likelihood predictive draws) holds a
  `gp()` curve at its mode and draws neither its coefficients nor the
  kriging residual (`predict_b_drawer()` says so on purpose). brms's
  `predict()` draws both; core's interval past the positions is
  therefore narrower than brms's. Not changed here.
* **A fit-route chain on `gp(x)` can stick.**
  `frm_sample(fit, chains = 1, iter = 300, seed = 2)` on
  `y ~ gp(x)` (40 points, seed 9) returned every draw at `sdgp = 0`,
  `lscale = 3.1e56`, `sigma = 2.9e79`; seed 4 sampled. The reason
  given here first, that the fit route keeps flat priors, is wrong:
  Punch round 1, m1, measures the same priors on both routes and a
  step size of NaN on the fit route, and files it.
* A nonlinear body still refuses a contributing exact `gp()` at an
  unseen position (`lp_basis_nl()`); `extra_cov` is returned there as
  the diagonal the route allows, zero.

## 8. R CMD check

`dev/gpby-check.sh`, `R CMD check --as-cran` once per changed package,
built and checked in `dev/gpby-check/<pkg>/`, `R_LIBS` the lane library,
then `rellib-r5`, then the user library,
`_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`, pandoc and TinyTeX on PATH:

* frmtmb: `Status: 1 NOTE` (the HTML manual's "Skipping checking math
  rendering: package 'V8' unavailable", the expected one).
* frmtmb.spline: `Status: 1 NOTE`, the same V8 note.
* frmtmb.sample: `Status: OK`.

## 9. Versions

Core needs a MINOR bump: new arguments to `gp()` and `frm_lp_basis()`,
new prior classes, a new sampling-API export, and two breaking defaults.
frmtmb.sample and frmtmb.spline each need a minor bump and a floor on
the development version of core (`gp_brms_natural()`, prior classes
`"sdgp"`/`"lscale"`, `krige_draw`; `frm_lp_basis(extra_cov = TRUE)`).
Their `DESCRIPTION` floors are not edited, per the brief.

## At the 0.68.0 release (2026-10-06)

The consolidation closed the review's remaining findings
(`dev/round-20261005.md`, "Small changes"):

- **r1, the nugget**: kept at `1e-6` by the user (above).
- **r2, the high-rank factor**: `gp_krig_factor()` now takes the dense
  route (the whole conditional covariance over the distinct positions
  and LAPACK's pivoted Cholesky, `gp_krig_factor_dense()`) once its
  pivoted loop passes a quarter of the positions. Measured on the
  release build, `dev/rel068-krig-rank.R` (`dev/rel068-log/krig-rank.txt`),
  interleaved arms, each the minimum of 5 rounds of blocks over 1.2 s,
  with a control that times the lane's function against a copy of
  itself:

  | length scale | rows | rank | lane | release | release / lane | control |
  |---|---|---|---|---|---|---|
  | 1.48 (fitted) | 1000 | 23 | 0.0054 s | 0.0059 s | 1.10 | 0.88 |
  | 0.05 | 100 | 100 | 0.0026 s | 0.0012 s | 0.45 | 0.98 |
  | 0.05 | 400 | 400 | 0.0709 s | 0.0195 s | 0.28 | 1.02 |
  | 0.05 | 1000 | 499 | 0.2925 s | 0.1612 s | 0.55 | 1.03 |

  The low-rank row runs the same code on both arms; its 1.10 is inside
  the control's spread at 5 ms (0.88). The law is unchanged: `L L' +
  diag(white)`, scaled, equals `gp_krig_cov()` to 8.8e-13 of `sd^2` on
  the dense route and 8.5e-13 on the pivoted one.
- **r3, stale text**: frmtmb.spline's `frm_curve` x `gp` row said 2.425;
  the release build gives 2.43076 (`dev/gpby-crit.R` with the release
  library, `dev/rel068-log/crit.txt`), so it says 2.431, as the NEWS
  does. The two flat-prior phrases above are corrected.
- **r4, the fixture chain**: the formula-route chain that
  `test-gp-by-draws.R` samples is poorly mixed (on the m1b construction,
  `iter = 600`, one chain: 215 transitions over the maximum tree depth
  and R-hat 1.56, `dev/gpby-p1-m1b-lane.txt`). Its assertions read the
  kriging law at one fixed draw, not the posterior, so they are not at
  risk; a later test that reads posterior summaries off that fixture
  must not trust it. Filed in `dev/test-backlog.md`.

