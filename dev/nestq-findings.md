# Lane nestq (round R1, release 0.89.0): the nested-quadrature logLik above the maximum

Status: DONE after the review punch list of 2026-12-10 (closed-form limit references, sections 3, 4, 4.1, 5.1, 8, backlog and commit message regenerated).

Brief: `C:/Users/adf44/source/r/round-briefs/r089-nestq.md`. Backlog item (HIGH, d089,
"### From lane dstarts"): "A nested-quadrature fit that escape_stationary() moves
reports a log-likelihood above the maximum, and says the stop is fine."

Scripts copied (source path recorded in each header):
- `dev/nestq-dstarts-nest.R` from `C:/Users/adf44/source/r/frmtmb-wt-dstarts/dev/dstarts-nest.R`
  (only change: the library comes from `NESTQ_LIB`, so one script runs on both builds).

Own scripts: `dev/nestq-mech.R` (mechanism), `dev/nestq-ref.R` (reference maxima),
`dev/nestq-variants.R` (variants of the fix), `dev/nestq-design.R`,
`dev/nestq-design2.R` (test design search), `dev/nestq-run.sh` (runner),
`dev/nestq-install.sh`, `dev/nestq-roxy.R`.

## 1. Mechanism (base build rellib-r29, `dev/nestq-mech.R`, log `dev/nestq-mech-r29.log`)

skew_normal, `y ~ x + (1 | ga/gb)`, `quadrature = TRUE`, start alpha = 0, the five
data seeds of the dstarts script. Per seed, at the Laplace warm start (the anchor) and
at the reported point: the frozen nested tape (the fit's `obj`), the nested rule
anchored afresh there at the fit's 11 x 15 nodes and at 21 x 21 and 31 x 31 (on
doubles), the Laplace objective, and the independent integral (stats::integrate,
rel.tol 1e-9). All values are -logLik.

Generated (grep of the log, `dev/nestq-mech-summary.txt`):

```
[1] "quad_nest_fit"
[1] "escape_stationary"
seed 20261209 (3.6s): nested rounds 0 settled TRUE, nodes 11x15
  Laplace warm start (anchor): alpha 7.2393e-15  code 0 
  escape call 1 on a tape with 0 random: in 147.9091244352 (alpha 7.239e-15) -> out 141.2639294118 (alpha 1.552e+07), record starts=2.000 gain=6.645 pulled=0.000 kept_pulled=0.000 
     point    alpha      frozen         rule_fit_nodes rule_21       
[1,] anchor   7.2393e-15 147.9091244352 147.9091244352 147.9091244352
[2,] reported 15522989   141.2639294118 242.7385153809 239.9701128270
[1,] 147.9091244352 147.9091244352 147.9091244383
[2,] 236.8333342856 257.1786345722 143.1916011334
  reported objective 141.2639294118 
  Laplace fit from alpha = 0: alpha 5.1312 objective 143.9662433391 code 0 integral there 143.5928244581
seed 20261210 (3.2s): nested rounds 0 settled TRUE, nodes 11x15
  Laplace warm start (anchor): alpha 2.8007e-16  code 0 
  escape call 1 on a tape with 0 random: in 153.1516522746 (alpha 2.801e-16) -> out 146.1211566493 (alpha 2.278e+07), record starts=2.00 gain=7.03 pulled=0.00 kept_pulled=0.00 resc
     point    alpha      frozen         rule_fit_nodes rule_21       
[1,] anchor   2.8007e-16 153.1516522746 153.1516522746 153.1516522746
[2,] reported 22776347   146.1211566493 275.0430403020 271.6768890053
[1,] 153.1516522746 153.1516522746 153.1516522743
[2,] 267.7664158534 294.8496655806 147.3782845349
  reported objective 146.1211566493 
  Laplace fit from alpha = 0: alpha 4.1906 objective 148.8932763986 code 0 integral there 148.2388842567
seed 20261211 (3.3s): nested rounds 0 settled TRUE, nodes 11x15
  Laplace warm start (anchor): alpha -1.43e-13  code 0 
  escape call 1 on a tape with 0 random: in 157.9550684841 (alpha -1.43e-13) -> out 147.5619538247 (alpha 2.4e+06), record starts= 2.00 gain=10.39 pulled= 0.00 kept_pulled= 0.00 re
     point    alpha     frozen         rule_fit_nodes rule_21       
[1,] anchor   -1.43e-13 157.9550684841 157.9550684841 157.9550684841
[2,] reported 2399576   147.5619538247 252.8594487285 249.3362173628
[1,] 157.9550684841 157.9550684841 157.9550684841
[2,] 245.5732772312 273.3156583214 150.7010792251
  reported objective 147.5619538247 
  Laplace fit from alpha = 0: alpha 5.6626 objective 151.4274738774 code 0 integral there 150.7353989226
seed 20261212 (1.7s): nested rounds 0 settled TRUE, nodes 11x15
  Laplace warm start (anchor): alpha 9.3089e-16  code 0 
  escape call 1 on a tape with 0 random: in 159.1652064377 (alpha 9.309e-16) -> out 154.6521871214 (alpha 7.97), record starts=2.000 gain=4.513 pulled=0.000 kept_pulled=0.000 resca
     point    alpha      frozen         rule_fit_nodes rule_21       
[1,] anchor   9.3089e-16 159.1652064377 159.1652064377 159.1652064377
[2,] reported 7.9696     154.6521871214 154.6519705617 154.6518095644
[1,] 159.1652064377 159.1652064377 159.1652064384
[2,] 154.6517969038 155.9834499821 154.6517966990
  reported objective 154.6521871214 
  Laplace fit from alpha = 0: alpha 4.5689 objective 155.3510400774 code 0 integral there 154.8697914295
seed 20261213 (3.6s): nested rounds 0 settled TRUE, nodes 11x15
  Laplace warm start (anchor): alpha 4.1505e-15  code 0 
  escape call 1 on a tape with 0 random: in 162.7301651102 (alpha 4.151e-15) -> out 153.6197164201 (alpha 2.185e+06), record starts=2.00 gain=9.11 pulled=0.00 kept_pulled=0.00 resc
     point    alpha      frozen         rule_fit_nodes rule_21       
[1,] anchor   4.1505e-15 162.7301651102 162.7301651102 162.7301651102
[2,] reported 2185153    153.6197164201 222.0740432166 219.7267010399
[1,] 162.7301651102 162.7301651102 162.7301650361
[2,] 217.1386199422 232.3570408842 155.1567026913
  reported objective 153.6197164201 
  Laplace fit from alpha = 0: alpha 12.874 objective 156.7835471685 code 0 integral there 155.9177808559
```

The frozen tape against the integral as alpha alone moves (other parameters at the
reported point), alpha 30 and 1000 (generated):

```
20261209     alpha 30         frozen 142.8987029621 integral 143.1296325260 frozen - integral -0.23093
20261209     alpha 1000       frozen 141.8400212634 integral 143.1914697761 frozen - integral -1.35145
20261210     alpha 30         frozen 147.1141061516 integral 147.4303695701 frozen - integral -0.31626
20261210     alpha 1000       frozen 146.5529894312 integral 147.3782089842 frozen - integral -0.82522
20261211     alpha 30         frozen 149.2982681384 integral 150.7364832930 frozen - integral -1.43822
20261211     alpha 1000       frozen 148.4427690818 integral 150.7009922935 frozen - integral -2.25822
20261212     alpha 30         frozen 154.8694591399 integral 154.7240914939 frozen - integral +0.14537
20261212     alpha 1000       frozen 155.1370017936 integral 154.7608527787 frozen - integral +0.37615
20261213     alpha 30         frozen 155.1631168963 integral 155.2741341977 frozen - integral -0.11102
20261213     alpha 1000       frozen 154.2236342674 integral 155.1564103017 frozen - integral -0.93278
```

What this shows, per step of the nested route of 0.88.0:

1. `quad_nest_fit()` runs the Laplace warm start from the user's alpha = 0 and does
   NOT escape the stationary point there (the one-block route, `quad_fit()`, does).
   The Laplace optimizer stays at alpha 1e-16 to 1e-13 on all five seeds.
2. The nested rule is anchored there. It is stationary at its anchor, so the loop
   makes 0 rounds and calls itself settled. At the anchor every objective agrees
   (frozen = re-anchored at 11 x 15, 21 x 21, 31 x 31 = Laplace, and the integral to
   3e-9 to 7e-8).
3. `fit_assembled()` then runs `escape_stationary()` on the frozen nested tape (0
   random effects; trace "escape call 1"), with no `score` (the one-block route
   passes one), and, after the move, does NOT re-anchor: the re-settle runs only
   when `is.null(qnest)`.
4. The frozen tape is a rule for the integral only near its anchor. Away from alpha
   = 0 it reads the likelihood too high on 4 of 5 seeds (0.11 to 1.44 at alpha 30,
   0.83 to 2.26 at alpha 1000); the escape's restarts climb that error and stop at
   alpha 2.2e6 to 2.3e7. The reported objective is the frozen tape there: 1.26 to
   3.14 below the integral at the same point (the reported logLik too high).
5. Re-anchoring at that point does not rescue the number: the rule anchored at
   alpha near 1e7 reads 222 to 275 (11 x 15) and 217 to 268 (31 x 31), the Laplace
   objective 232 to 295, against the integral 143 to 155. The Laplace Gaussian does
   not fit an integrand with a near-step edge, so no rule anchored there integrates
   the model. The escaped point is not where any of the package's objectives is
   right.
6. Seed 20261212 is the exception that confirms it: there the frozen rule reads
   the likelihood too LOW away from the anchor (+0.15 at alpha 30, +0.38 at 1000),
   so the escape stops at alpha 7.97, where the frozen tape is 3.9e-4 from the
   integral.

So the reported logLik is from a different objective than the maximized one: the
frozen rule, evaluated far from its anchor, where it does not integrate the model.
The design's hypothesis ("R1's fix of escape_stationary on the nested route") is
right in where it acts; the cause is two missing steps that the one-block route has:
the escape on the Laplace objective before the rule is anchored, and the re-anchoring
(with a gain test on the re-anchored rule) after a restart moves the estimate.

The Laplace route from the same start (quadrature = FALSE) escapes on the Laplace
objective and ends at alpha 4.2 to 12.9 (last line of each seed).

## 2. The fix

Files: `R/quadrature-nested.R` (`quad_nest_fit()`, own lane area), `R/fit.R`
(`fit_assembled()`, three small hunks: the `score` argument of the rule's escape, a
re-anchoring block after the restarts, and the deferred unsettled warning).
`escape_stationary()` itself is not changed: it already takes a `score`, and the fix
gives it one on the nested route.

1. `quad_nest_fit()` escapes the stationary point on the Laplace objective before
   the rule is anchored (`escape_stationary(lap_obj, lap_opt, ...)`), exactly as
   `quad_fit()` does on the one-block route, and records that escape in
   `opt$stationary_escape` (fit_assembled() then keeps it as
   `stationary_escape_laplace`, as it does for the one-block route).
2. `quad_nest_fit()` returns three closures beside the fit:
   - `score(par)`: the nested rule anchored at `par`, on doubles (no tape),
     memoized, NA where none anchors. fit_assembled() passes it to the rule's
     escape on the nested route too (before: one-block only), so the escape ranks
     its endings on the rule anchored at each, not on the frozen rule.
   - `gains(par)`: whether `score(par)` is no worse than the loop's own value,
     with the loop's own acceptance tolerance (1e-8 relative).
   - `settle(opt)`: the re-anchoring loop again from `opt$par`, keeping the
     restarts' records (`stationary_escape`, `stationary_escape_laplace`,
     `mo_search`, `nonfinite_trials`).
   The loop body is unchanged; it moved into `rounds_from()` so it can run twice.
   The tape is not kept in the closures' frame (`finish()`), and fit_assembled()
   drops its own reference before `settle()` builds the next tape, so two tapes are
   never alive at once (the loop's own memory rule).
3. fit_assembled(), nested route, when a restart (the rule's escape or
   `mo_search()`) moved the estimate: if `gains()` the tape is released and
   `settle()` re-anchors from the moved point; otherwise the fit returns to the
   loop's estimate, with the rule escape's record kept at gain 0.
4. The `frmtmb_quad_unsettled` warning text is built by the loop and raised by
   fit_assembled() after the restarts, once, for the loop that produced the
   reported estimate (before: raised inside quad_nest_fit(), which a later
   re-settle would have left stale). Same class, same text; only the point where
   it is raised moved. This is not a new raise of a class in the design's rename
   table, but the consolidation should know the raise site moved to R/fit.R.

Why both 1 and 2-3 (`dev/nestq-variants.R`, log `dev/nestq-variants-1.log`, seed
20261209, start alpha = 0; temporary options switched the parts off in a lane
build and are removed from the final code):

```
seed 20261209 full   rounds=9 code=0 alpha=15.259 obj=143.1293441 true=143.1082656 true-obj=-0.02108 61.6s esc=starts=2.000 gain=3.943 pulled=0.000 kept_pulled=0.000 rescanned=0.000
seed 20261209 noLap  rounds=3 code=0 alpha=41.468 obj=144.1582879 true=143.1510623 true-obj=-1.00723 9.2s esc=starts=2.000 gain=3.751 pulled=0.000 kept_pulled=1.000 rescanned=1.000
seed 20261209 guard  rounds=0 code=0 alpha=7.2393e-15 obj=147.9091244 true=147.9091244 true-obj=+0.00000 3.9s esc==NULL
```

- `full` (1 + 2 + 3): the Laplace escape reaches alpha 5.13, the loop takes 9
  rounds to alpha 15.26: the same fit as the default start (reported 143.1293441,
  the default arm's 143.129343 in the dstarts log), 0.021 BELOW the integral at its
  point.
- `noLap` (2 + 3 only): the rule's escape, scored, keeps a pulled-back point, and
  the re-settle ends at alpha 41.5 unsettled with a warning, 1.0 short.
- `guard` (3 alone, no score): the run-off ending fails `gains()` and the fit
  returns to alpha = 0, 4.80 short, with the SE check's warning that a step along
  alpha raises the log-likelihood. Honest, but short.
So the Laplace escape is what reaches the maximum; the gain test is what keeps the
reported value the rule anchored at the reported estimate on any path that still
reaches the rule's escape (the loop ending on the point after the Laplace escape
left it).

## 3. Reference maxima (`dev/nestq-ref2.R`, `dev/nestq-limit.R`; logs `dev/nestq-ref-a.log`, `dev/nestq-ref-b.log`, `dev/nestq-limit.log`)

Corrected after review (2026-12-10). The first limit was the integral with alpha held at
1e6, maximized by Nelder-Mead capped at 100 iterations (code 1). It is replaced by the
reviewer's closed form, ported into `dev/nestq-limit.R`: at alpha = +infinity the inner
effect integrates to a truncated Gaussian. It is maximized to code 0 by BFGS, then
Nelder-Mead, then BFGS. `dev/nestq-ref.R`'s first run died (an optim result named `pi`
masked `base::pi`); `dev/nestq-ref2.R` is the same script, with integrate() errors read as
1e10 inside the optimizers.

Routes:
- Q: the nested rule at 31 x 31, anchored afresh at every point (on doubles, no
  frm() loop), maximized by BFGS from the default start's fit.
- I: the independent integral `true_v()` (`dev/nestq-truev.R`; the dstarts
  `true_nll()` vectorized, equal to all printed digits at two points,
  `dev/nestq-reftime.log`), BFGS from Q's point, 25 iterations at most.
- L: the closed-form limit.
- Reference = the lower -logL of I's end and L.

Generated (route lines of the ref logs; then the limit log):

```
seed 20261209
  default fit: objective 143.1293434602  integral at it 143.1082673019 
  route Q (rule 31x31 re-anchored, BFGS): value 143.0908277477  code 0  integral at its point 143.0880114475  (144s) 
  route I (integral, BFGS from Q):        value 143.0873492156  code 1  fn evals 51  (564s) 
  Q - I at Q's point: 0.002816   I's polish gain: 0.0006622 
  SETTLED 20261209 FALSE 
seed 20261210
  default fit: objective 147.3990288067  integral at it 147.3581480538 
  route Q (rule 31x31 re-anchored, BFGS): value 147.3181194218  code 0  integral at its point 147.3038002087  (159s) 
  route I (integral, BFGS from Q):        value 147.2642641923  code 1  fn evals 45  (585s) 
  Q - I at Q's point: 0.01432   I's polish gain: 0.03954 
  SETTLED 20261210 FALSE 
seed 20261211
  default fit: objective 150.2321824153  integral at it 150.2074005774 
  route Q (rule 31x31 re-anchored, BFGS): value 150.1626054207  code 0  integral at its point 150.1521150789  (161s) 
  route I (integral, BFGS from Q):        value 150.1447235703  code 1  fn evals 53  (618s) 
  Q - I at Q's point: 0.01049   I's polish gain: 0.007392 
  SETTLED 20261211 FALSE 
seed 20261212
  default fit: objective 154.6519276034  integral at it 154.6517534520 
  route Q (rule 31x31 re-anchored, BFGS): value 154.6517477539  code 0  integral at its point 154.6517475488  (142s) 
  route I (integral, BFGS from Q):        value 154.6517475488  code 0  fn evals 6  (24s) 
  Q - I at Q's point: 2.051e-07   I's polish gain: 1.421e-13 
  SETTLED 20261212 TRUE 
seed 20261213
  default fit: objective 155.3043296693  integral at it 155.1952865980 
  route Q (rule 31x31 re-anchored, BFGS): value 155.0951571578  code 0  integral at its point 155.0587750908  (195s) 
  route I (integral, BFGS from Q):        value 155.0114687308  code 1  fn evals 47  (500s) 
  Q - I at Q's point: 0.03638   I's polish gain: 0.04731 
  SETTLED 20261213 FALSE 

seed 20261209: limit 143.1613541846 (codes 0 0 0, 9.8s); true_v at alpha 1e6 there          NA (diff NA)
  interior (route I) 143.0873492156; limit - interior +0.07400
  point: -0.307150226  0.536085266 -0.069724438 -0.128068231 -0.527171777 
  REFERENCE 20261209 143.0873492156 interior 
seed 20261210: limit 147.2359930826 (codes 0 0 0, 15.6s); true_v at alpha 1e6 there 147.2363809154 (diff +3.88e-04)
  interior (route I) 147.2642641923; limit - interior -0.02827
  point: -0.155807856  0.566920309 -0.047525704 -0.231873365 -0.315540129 
  REFERENCE 20261210 147.2359930826 limit 
seed 20261211: limit 150.1192652902 (codes 0 0 0, 14.4s); true_v at alpha 1e6 there 150.1195500927 (diff +2.85e-04)
  interior (route I) 150.1447235703; limit - interior -0.02546
  point:  0.104349422  0.501121696  0.044859199 -0.769391346 -0.369736881 
  REFERENCE 20261211 150.1192652902 limit 
seed 20261212: limit 154.6475739075 (codes 0 0 0, 11.4s); true_v at alpha 1e6 there 154.6476839964 (diff +1.10e-04)
  interior (route I) 154.6517475488; limit - interior -0.00417
  point:  0.122207398  0.565946351  0.082915361 -0.603480468 -0.305397063 
  REFERENCE 20261212 154.6475739075 limit 
seed 20261213: limit 154.9522475866 (codes 0 0 0, 20.1s); true_v at alpha 1e6 there 154.9525685386 (diff +3.21e-04)
  interior (route I) 155.0114687308; limit - interior -0.05922
  point:  0.289602264  0.481786975  0.098598453 -0.320807179 -0.462946943 
  REFERENCE 20261213 154.9522475866 limit 
```

- Seeds 20261210, 20261211, 20261212, 20261213: the supremum is the half-normal limit
  (alpha -> infinity), higher than I's interior end by 0.0283, 0.0255, 0.0042 and
  0.0592. Seed 20261211 is the reviewer's correction: it is not interior.
- Seed 20261209: interior (alpha 20.8 at I's end), 0.074 above the limit.
- The closed form agrees with the lane's general integral at alpha 1e6 at each end to
  1.1e-4 to 3.9e-4 (alpha 1e6 is not infinity). On seed 20261209 the general integral
  failed there.
- Seed 20261212's interior local maximum is settled (Q and I agree to 2.1e-7) at
  154.6517475. The limit is 154.6475739, 4.17e-3 higher; `true_v()` at alpha 1e6 at the
  limit end gives 4.06e-3.
- I hit its iteration cap on seeds 20261209, 20261210, 20261211 and 20261213 (code 1),
  and Q differs from I there by 0.003 to 0.036. Only seed 20261209's reference is
  interior, so only it rests on a capped I. Every reference is an attained value of an
  integral, so the true supremum is at least as high. "Reported above the reference"
  therefore never misses a run that is truly above.

## 4. Acceptance: `dev/nestq-dstarts-nest.R` on both builds

Logs `dev/nestq-dstarts-r29.log`, `dev/nestq-dstarts-lane.log`, scored by
`dev/nestq-acc.R` (log `dev/nestq-acc.log`) against section 3's references.
above = reference - reported -logL (positive: the reported logLik is above the
reference); counted above when > 1e-4.

```
references (-logLik):
     20261209      20261210      20261211      20261212      20261213 
143.087349216 147.235993083 150.119265290 154.647573908 154.952247587 

per run, data seeds (above = reference - reported objective):
 build     seed     arm         alpha  reported       ref         above right
   r29 20261209  alpha0 1.5522989e+07 141.26393 143.08735  1.8234192156 FALSE
   r29 20261209 default 1.5258709e+01 143.12934 143.08735 -0.0419907844 FALSE
   r29 20261210  alpha0 2.2776347e+07 146.12116 147.23599  1.1148330826 FALSE
   r29 20261210 default 1.5204696e+01 147.39903 147.23599 -0.1630369174 FALSE
   r29 20261211  alpha0 2.3995758e+06 147.56195 150.11927  2.5573152902 FALSE
   r29 20261211 default 1.5662604e+01 150.23218 150.11927 -0.1129147098 FALSE
   r29 20261212  alpha0 7.9695932e+00 154.65219 154.64757 -0.0046160925 FALSE
   r29 20261212 default 7.9893533e+00 154.65193 154.64757 -0.0043560925 FALSE
   r29 20261213  alpha0 2.1851535e+06 153.61972 154.95225  1.3325275866 FALSE
   r29 20261213 default 2.0505918e+01 155.30433 154.95225 -0.3520824134 FALSE
  lane 20261209  alpha0 1.5259050e+01 143.12934 143.08735 -0.0419907844 FALSE
  lane 20261209 default 1.5258710e+01 143.12934 143.08735 -0.0419907844 FALSE
  lane 20261210  alpha0 1.4421739e+01 147.39753 147.23599 -0.1615369174 FALSE
  lane 20261210 default 1.5204697e+01 147.39903 147.23599 -0.1630369174 FALSE
  lane 20261211  alpha0 1.3017784e+01 150.63962 150.11927 -0.5203547098 FALSE
  lane 20261211 default 1.5662604e+01 150.23218 150.11927 -0.1129147098 FALSE
  lane 20261212  alpha0 7.9893982e+00 154.65193 154.64757 -0.0043560925 FALSE
  lane 20261212 default 7.9893533e+00 154.65193 154.64757 -0.0043560925 FALSE
  lane 20261213  alpha0 2.0506221e+01 155.30433 154.95225 -0.3520824134 FALSE
  lane 20261213 default 2.0505918e+01 155.30433 154.95225 -0.3520824134 FALSE

counts (above by > 1e-4 / right within 1e-3), by build and set:
  r29  seeds seed 20261209: runs  2, above  1 (max above +1.8234), right  0
  r29  seeds seed 20261210: runs  2, above  1 (max above +1.1148), right  0
  r29  seeds seed 20261211: runs  2, above  1 (max above +2.5573), right  0
  r29  seeds seed 20261212: runs  2, above  0 (max above -0.0044), right  0
  r29  seeds seed 20261213: runs  2, above  1 (max above +1.3325), right  0
  r29  ulp   seed 20261209: runs 20, above 20 (max above +1.8234), right  0
  r29  ulp   seed 20261212: runs 20, above  0 (max above -0.0046), right  0
  lane seeds seed 20261209: runs  2, above  0 (max above -0.0420), right  0
  lane seeds seed 20261210: runs  2, above  0 (max above -0.1615), right  0
  lane seeds seed 20261211: runs  2, above  0 (max above -0.1129), right  0
  lane seeds seed 20261212: runs  2, above  0 (max above -0.0044), right  0
  lane seeds seed 20261213: runs  2, above  0 (max above -0.3521), right  0
  lane ulp   seed 20261209: runs 20, above  0 (max above -0.0420), right  0
  lane ulp   seed 20261212: runs 20, above  0 (max above -0.0044), right  0
ACCEPT r29: 5 seeds x 2 arms + 20 ulp draws of 20261209 = 30 runs, reported logLik above the reference on 24 (max +2.5573)
ACCEPT lane: 5 seeds x 2 arms + 20 ulp draws of 20261209 = 30 runs, reported logLik above the reference on 0 (max -0.0044)
RIGHT: right on r29 0; of them right on the lane 0
ulp seed 20261212: right on r29 0 of 20, right on lane 0 of 20

interior local maxima (route I):
     20261209      20261210      20261211      20261212      20261213 
143.087349216 147.264264192 150.144723570 154.651747549 155.011468731 
  vs interior: r29  seeds seed 20261209: runs  2, above  1, within 1e-3  0 (|gap| 0.042 to 1.8)
  vs interior: r29  seeds seed 20261210: runs  2, above  1, within 1e-3  0 (|gap| 0.13 to 1.1)
  vs interior: r29  seeds seed 20261211: runs  2, above  1, within 1e-3  0 (|gap| 0.087 to 2.6)
  vs interior: r29  seeds seed 20261212: runs  2, above  0, within 1e-3  2 (|gap| 0.00018 to 0.00044)
  vs interior: r29  seeds seed 20261213: runs  2, above  1, within 1e-3  0 (|gap| 0.29 to 1.4)
  vs interior: r29  ulp   seed 20261209: runs 20, above 20, within 1e-3  0 (|gap| 1.8 to 1.8)
  vs interior: r29  ulp   seed 20261212: runs 20, above  0, within 1e-3 20 (|gap| 0.00044 to 0.00044)
  vs interior: lane seeds seed 20261209: runs  2, above  0, within 1e-3  0 (|gap| 0.042 to 0.042)
  vs interior: lane seeds seed 20261210: runs  2, above  0, within 1e-3  0 (|gap| 0.13 to 0.13)
  vs interior: lane seeds seed 20261211: runs  2, above  0, within 1e-3  0 (|gap| 0.087 to 0.49)
  vs interior: lane seeds seed 20261212: runs  2, above  0, within 1e-3  2 (|gap| 0.00018 to 0.00018)
  vs interior: lane seeds seed 20261213: runs  2, above  0, within 1e-3  0 (|gap| 0.29 to 0.29)
  vs interior: lane ulp   seed 20261209: runs 20, above  0, within 1e-3  0 (|gap| 0.042 to 0.042)
  vs interior: lane ulp   seed 20261212: runs 20, above  0, within 1e-3 20 (|gap| 0.00018 to 0.00018)
done
```

- Acceptance 1: on the lane, 0 of 30 runs (5 seeds x 2 arms + 20 ulp draws of
  20261209) are above the reference; closest -0.0044. On rellib-r29, 24 of 30, by
  1.11 to 2.56. The 20 ulp draws of 20261212: 0 of 20 above on both builds.
- Acceptance 2: against the reference no run on either build is within 1e-3, so it
  is vacuous there. Against the interior local maximum, the runs right on rellib-r29
  are seed 20261212's 2 arms and 20 ulp draws (|gap| 1.8e-4 to 4.4e-4). All 22 stay
  right on the lane (1.8e-4). Against the limit they are 4.4e-3 to 4.6e-3 short on
  rellib-r29 and 4.4e-3 on the lane, with no warning on either build (backlog item
  below, R2 scope).
- Every other lane run is short of the reference by 0.042 to 0.52 and warns
  `frmtmb_quad_unsettled` and `frmtmb_conv_gradient` (both arms of seeds
  20261209, 20261210, 20261211, 20261213). The default start gives the same
  warnings on both builds.
- 0.88.0: on 4 of 5 seeds the alpha = 0 arm was 1.11 to 2.56 above the reference,
  with code 1. On 3 of those 4 it warned `frmtmb_conv_code` that the stop gains
  less than grad_tol; seed 20261209 gave no warning.

### 4.1 Runs that change class on the lane's design search (the reviewer's section 4)

The reviewer reran four designs of `dev/nestq-design2.R`, with the integral at each end
(`dev/nestq-rev-near0.R`, logs `dev/nestq-rev-near0-{base,lane}.log`, the reviewer's):

```
design             base alpha0 (silent)         lane alpha0 (warned)                   short by
6x4 al=2 seed 3    34.24339566 alpha  0.322     34.24345966 alpha  0.092 SE alpha      6.4e-5
8x4 al=2 seed 3    39.23207556 alpha -0.315     39.23218697 alpha -0.153 SE alpha      1.1e-4
8x4 al=3 seed 4    42.22019413 alpha  0.270     42.22023011 alpha  0.166 SE alpha      3.6e-5
6x4 al=5 seed 2    33.54576580 alpha  2.404     33.54603379 alpha  2.379 SE theta_2    2.7e-4
```

On these four, a silent alpha = 0 fit on the base build (CORRECT-QUIET) becomes a
warned fit on the lane (CORRECT-WARNED: the SE check names a flat direction). It is
3.6e-5 to 2.7e-4 lower, all within 1e-3. The lane's alpha = 0 arm now ends where the
default start ends on both builds, with the same warning. The nested loop takes 0
rounds at the Laplace end, where the rule is flat in alpha near 0. The default start
already behaved this way on 0.88.0. Filed LOW below.

## 5. The core test

New test in `tests/testthat/test-quadrature-nested.R`: "a restart off alpha = 0
reports the nested rule anchored there". Data: skew normal over `(1 | ga/gb)`, 6 x 2
groups of 2 rows (24 rows), drawn with shape 3, seed 2 (`quad_nest_sn_data()`), the
smallest design of the search in which the base build runs off on 20 of 20 ulp
draws (`dev/nestq-design2.R`, `dev/nestq-ulpcand.R`, logs `dev/nestq-design2-*.log`,
`dev/nestq-ulpcand-*.log`). Its ga:gb sd is at 0 (theta_2 -8.8), which the SE check
names; that one warning is allowed by its text. Per ulp draw k = 0..19, start alpha
= 0: the logLik equals the nested rule anchored at the estimate (ratio 1e-8, the
existing test's tolerance), and on draw 0 it is not above an independent integral
(stats::integrate with brms's skew-normal density, written in the test) by more
than 1e-6 of it. `skip_on_cran()` (20 fits of about 4.5 s).

Design candidates over 20 ulp draws (generated):

```
base  A: |gap| > 1e-6 on 20 of 20; seconds total 25.3 max 1.4
base  B: |gap| > 1e-6 on 20 of 20; seconds total 68.1 max 3.9
lane  A: |gap| > 1e-6 on 0 of 20; seconds total 91.3 max 5.2
lane  B: |gap| > 1e-6 on 0 of 20; seconds total 145.5 max 8.0
```

Candidate A, draw 0 (`dev/nestq-candA.R`, logs `dev/nestq-candA-*.log`), -logLik:

```
r29  alpha0: 1.0s rounds 0 settled TRUE code 1
r29    reported 30.52611636 rule_at 41.75826243 rule_31 39.48913278 integral 32.81017857  integral - reported +2.28 (rel 0.0696)
r29  default: 2.9s rounds 3 settled TRUE code 0
r29    reported 32.50257639 rule_at 32.50257639 rule_31 32.50217034 integral 32.50217030  integral - reported -0.000406 (rel -1.25e-05)
lane  alpha0: 4.2s rounds 3 settled TRUE code 0
lane    reported 32.50257638 rule_at 32.50257638 rule_31 32.50217033 integral 32.50217029  integral - reported -0.000406 (rel -1.25e-05)
lane  default: 3.6s rounds 3 settled TRUE code 0
lane    reported 32.50257639 rule_at 32.50257639 rule_31 32.50217034 integral 32.50217030  integral - reported -0.000406 (rel -1.25e-05)
```

Base build: the alpha = 0 fit reports 30.526 at alpha 2291 where the integral is
32.810 and the default start's fit has 32.502 (integral): the reported logLik is
1.976 above the best point found. Lane build: both arms report 32.50258, the
integral there is 32.50217 (reported below it by 4.06e-4).

The test on each build (`dev/nestq-testfile.R` with `desc`, logs
`dev/nestq-newtest-*.log`):

```
r29  RESULT test-quadrature-nested.R pass=20 fail=21 error=0 skip=0 warning=40 seconds=31.7
lane  RESULT test-quadrature-nested.R pass=41 fail=0 error=0 skip=0 warning=0 seconds=92.0
```

Base build: 21 failures, the consistency assertion on 20 of 20 draws (relative gap
0.359 to 0.375 on the 9 draws the reporter prints before its display limit) and the integral assertion (0.0696 > 1e-6).

### 5.1 After review (2026-12-10): the test split

Draw 0 is now its own test with no skip: "a restart off alpha = 0 reports the nested
rule anchored there". It checks the rule anchored at the estimate and the
independent integral. Draws 1 to 19 are "the anchored rule is reported on every
rounding of the data", behind `skip_on_cran()`. Shared helper: `quad_nest_sn_fit(k)`.
Runs (`dev/nestq-testfile.R`, one process each; logs named):

```
nestq-draw0-lane.log: RESULT test-quadrature-nested.R pass=3 fail=0 error=0 skip=0 warning=0 seconds=6.4
nestq-draw0-r29.log: RESULT test-quadrature-nested.R pass=1 fail=2 error=0 skip=0 warning=2 seconds=6.7
nestq-ob-draw0.log: RESULT test-quadrature-nested.R pass=3 fail=0 error=0 skip=0 warning=0 seconds=7.1
nestq-file-lane2.log: RESULT test-quadrature-nested.R pass=92 fail=0 error=0 skip=0 warning=0 seconds=126.3
build exit 0 after 46 s
total 54 s
Actual comparison: 0.36795202 >= 0.00000001
Actual comparison: 0.069614 > 0.000001
```

- The unskipped draw-0 test takes 6.4 s on the lane and 7.1 s under OpenBLAS
  0.3.26 with LAPACK (`dev/nestq-ob-draw0.sh`; build plus test 54 s,
  `dev/ciharden-out/` removed). Both pass.
- On rellib-r29 it fails both assertions (relative gap 0.368 to the anchored rule,
  0.0696 above the integral).
- The whole file on the lane: pass 92, fail 0 (126.3 s). It had 111 expectations
  before, because the sweep no longer repeats the `quad_nested` check and the
  integral.

## 6. Suites, OpenBLAS, check

Driver `dev/nestq-driver.sh`, log `dev/nestq-driver.log` (generated lines):

```
2026-12-09 17:59:34 DRIVER START pid 3078867
2026-12-09 17:59:34 S1 start
2026-12-09 18:13:05 S1a ref done
2026-12-09 18:20:20 S1b dstarts base done
2026-12-09 19:36:19 S1b dstarts lane done
2026-12-09 19:39:39 S1b cost runs done
2026-12-09 19:39:39 S1 done
2026-12-09 19:39:39 S2 start
2026-12-09 19:39:39 S2 jobs 378
NESTQ-CORE ran 378 of 378
2026-12-09 23:10:50 S2 done: NESTQ-CORE ran 378 of 378
2026-12-09 23:10:50 S3+S4 start
2026-12-09 23:11:36 S4 build 0.3.26 exit 0
2026-12-09 23:13:06 S4 test 0.3.26: RESULT test-quadrature-nested.R pass=41 fail=0 error=0 skip=0 warning=0 seconds=88.7
2026-12-09 23:13:52 S4 build 0.3.32 exit 0
2026-12-09 23:15:22 S4 test 0.3.32: RESULT test-quadrature-nested.R pass=41 fail=0 error=0 skip=0 warning=0 seconds=89.3
2026-12-09 23:15:24 S4 ciharden-out removed
2026-12-10 00:32:12 S3 session done: SESSION frmtmb forward files=378/378 pass=33974 fail=0 err=0 skip=15 warn=0
2026-12-10 00:32:12 S3+S4 done
2026-12-10 00:32:12 S5 start
2026-12-10 01:12:49 S5 done: Status: 1 NOTE
2026-12-10 01:12:49 DRIVER DONE
```

Core, one file per process, 2 jobs (`dev/release/nestq-core.log`, lane library first; summed by awk):

```
files 378 pass 33974 fail 0 err 0 skip 15 warn 0
RESULT test-importance.R pass=346 fail=0 err=0 skip=0 warn=0
RESULT test-quad-anchor.R pass=62 fail=0 err=0 skip=0 warn=0
RESULT test-quad-escape-record.R pass=22 fail=0 err=0 skip=0 warn=0
RESULT test-quadrature-defects.R pass=99 fail=0 err=0 skip=0 warn=0
RESULT test-quadrature-nested.R pass=111 fail=0 err=0 skip=0 warn=0
```

Core in one session (`dev/nestq-session.log`): the SESSION line above; LEAK lines without a tag: 0.

OpenBLAS 0.3.26 and 0.3.32 with LAPACK, the new test alone: the two S4 test lines above (fail 0, warning 0). `dev/ciharden-out/` removed.

R CMD check --as-cran (`dev/nestq-check-00check.log`, copied out of `dev/nestq-check/` before that tree was removed):

```
76:* checking HTML version of manual ... [29s] NOTE
77-Skipping checking math rendering: package 'V8' unavailable
--
81:Status: 1 NOTE
```

The NOTE is environmental: "checking HTML version of manual ... NOTE / Skipping checking math rendering: package 'V8' unavailable". V8 is not installed in any library on the path; it is not about the package.

Extensions: none reaches the nested route (grep in section 8), so no extension suite was run and no extension changed.

## 7. Cost

Generated from the logs named.

`dev/nestq-dstarts-nest.R`, wall time from the driver log (S1b lines): base 17:59:34 to 18:20:20 (20.8 min), lane 18:20:20 to 19:36:19 (76.0 min). Per-arm `frm()` seconds summed over the 5 seeds (awk over the per-arm lines):

```
r29: alpha0 arms 16.9 s, default arms 318.2 s
lane: alpha0 arms 314.7 s, default arms 326.9 s
```

The alpha = 0 arm now costs what the default start costs (it takes the same path after the Laplace escape). The ulp part of the script runs 40 such fits, hence most of the 55 extra minutes.

`tests/testthat/test-quadrature-nested.R`:

```
nestq-cost-orig-r29.log: RESULT test-quadrature-nested.R pass=70 fail=0 error=0 skip=0 warning=0 seconds=28.3
nestq-cost-orig-lane.log: RESULT test-quadrature-nested.R pass=70 fail=0 error=0 skip=0 warning=0 seconds=27.2
nestq-cost-nested-r29.log: RESULT test-quadrature-nested.R pass=90 fail=21 error=0 skip=0 warning=40 seconds=63.4
nestq-cost-nested-lane.log: RESULT test-quadrature-nested.R pass=111 fail=0 error=0 skip=0 warning=0 seconds=134.7
nestq-newtest-r29.log: RESULT test-quadrature-nested.R pass=20 fail=21 error=0 skip=0 warning=40 seconds=31.7
nestq-newtest-lane.log: RESULT test-quadrature-nested.R pass=41 fail=0 error=0 skip=0 warning=0 seconds=92.0
2026-12-09 23:13:06 S4 test 0.3.26: RESULT test-quadrature-nested.R pass=41 fail=0 error=0 skip=0 warning=0 seconds=88.7
2026-12-09 23:15:22 S4 test 0.3.32: RESULT test-quadrature-nested.R pass=41 fail=0 error=0 skip=0 warning=0 seconds=89.3
```

- The file as it was at bb39de74 (copied with the helpers to a scratch directory, since removed): 28.3 s on rellib-r29, 27.2 s on the lane. The existing tests cost the same.
- The new test alone: 92.0 s on the lane (88.7 s and 89.3 s under OpenBLAS), 31.7 s on rellib-r29, where it fails. It is behind `skip_on_cran()`: 20 fits of about 4.5 s (`dev/nestq-ulpcand-lane.log`, candidate A: 91.3 s over 20 draws, max 5.2 s).
- The whole file now: 134.7 s on the lane; 63.4 s on rellib-r29 (with the new test failing).

## 8. Not done, and defects found but not fixed

- Out of scope, filed MEDIUM below. Lane dstarts recorded this and did not file
  it. The nested rule does not settle on skew normals whose maximum has a large
  alpha. With the fix the alpha = 0 arm costs what the default start costs. On
  run-off designs it ends with `frmtmb_quad_unsettled` and `frmtmb_conv_gradient`
  (design search, `dev/nestq-design2-*.log`: 14 of the 16 base-build fits whose
  reported value is more than 0.1 below the rule anchored at their estimate; awk
  over the two logs). Those fits are warned. Their reported value is the rule
  anchored at the estimate, which can lie on EITHER side of the integral there,
  within the rule error the warning states. Seed 20261209 (both arms): 0.021
  below. Seed 20261211, alpha = 0 arm: reported -logLik 150.639615 against the
  integral 150.661205 at its own point, so the logLik is 0.0216 ABOVE it (lane
  log, "true - reported 0.02159"). That arm warns unsettled, with a rule error "of
  the order of 0.03" (the reviewer's `dev/nestq-rev-lane.log`), and
  `frmtmb_conv_gradient`. It is still 0.52 short of the reference (section 4).
  Correction (review 2026-12-10): this item said "BELOW the integral there where
  measured", which was false.
- Seen in the design search, not run down: `ng=8 nt=4 al=5 seed 3`
  (`dev/nestq-design2-lane.log`) ends at alpha -0.109 with 0 rounds after the
  Laplace escape and an SE warning; the base build ran it off to alpha -5.0e7.
  Whether the integral's supremum there is at alpha -> -infinity (the fit then
  short, warned by the SE check) is not measured.
- `quad_runoff_warn()` (the one-block warning for a kept pulled-back point) is not
  raised on the nested route: its text names the Gauss-Kronrod rule. A pulled-back
  point is reached on the nested route only when the loop ends on the stationary
  point after the Laplace escape left it, which no run here did; in the `noLap`
  variant such a point was re-settled and warned `frmtmb_quad_unsettled`.
- Extension suites not run: by grep no extension reaches the nested route (the
  only `quadrature = TRUE` in extension tests are refusals, `test-hmm.R:777`,
  `test-lca.R:523`; no extension R code calls frm() with quadrature or reads
  `quad_nested`), and every changed line in R/fit.R is gated on `!is.null(qnest)`
  except the `score` argument, which differs from 0.88.0 only on that route.
- `dev/release/run-tests.R` and `run-session.R` were not edited; the driver puts the
  lane library and rellib-r29 ahead of their hard-coded rellib-r28 through
  `FRMTMB_RELLIB`.

## Backlog lines

For `dev/test-backlog.md`, section "## Filed in design round d089 (2026-12-08)",
"### From lane dstarts":

Under the item titled "A nested-quadrature fit that escape_stationary() moves
reports a log-likelihood above the maximum, and says the stop is fine.":

  CLOSED in round R1 (lane nestq): quad_nest_fit() escapes on the Laplace objective before anchoring and a later restart is kept only where the rule anchored at its end gains (then re-settled); dstarts-nest.R: 0 of 30 runs above the reference (0.88.0: 24 of 30), new core test pins it on 20 ulp draws.

New items, section "## Filed in round R1", "### From lane nestq" (the consolidation
places them):

- MEDIUM. **The nested rule does not settle on a skew normal whose maximum has
  alpha above about 10.** skew_normal over `(1 | ga/gb)`, the dstarts-nest.R data
  (96 rows). From the default start, and after the R1 fix also from alpha = 0, 4
  of 5 data seeds end with `frmtmb_quad_unsettled` and `frmtmb_conv_gradient`
  (rule gradient 0.035 to 0.51 after 7 to 12 rounds), at 16 to 84 s a fit. The
  reported value is 0.042 to 0.52 short of the reference, the higher of an
  interior maximum of the independent integral and its closed-form half-normal
  limit. It is never above the reference. The reported value is the rule
  anchored at the estimate, which can sit on either side of the integral at that
  point within the warned rule error. Seed 20261211 (alpha = 0 arm): the logLik
  is 0.0216 above the integral at its own point, with a stated rule error of
  about 0.03. At alpha 20 to 50 the 31 x 31 rule itself reads 0.003 to 0.036 off
  the integral. In the R1 design search, 14 of 16 run-off designs end the same
  way. The Laplace Gaussian anchors the rule poorly near the density's
  near-step edge.
- MEDIUM, R2 scope (the start check). **A skew-normal fit stops quietly at an
  interior local maximum when the supremum is the half-normal limit (alpha ->
  infinity).** dstarts-nest.R, seed 20261212, quadrature = TRUE: every fit from
  either start, on both builds (2 arms and 20 ulp draws), ends at alpha 7.99 with
  code 0 and no warning. The integral's interior maximum is 154.6517475 (two
  routes agree to 2e-7). The closed-form limit is 154.6475739, 4.17e-3 higher;
  the general integral at alpha 1e6 there gives 4.06e-3. The fits are 4.4e-3 to
  4.6e-3 short of it. Seeds 20261210, 20261211 and 20261213 also have their
  supremum at the limit; those runs are short and warned. Why R2: the stop is a
  regular interior local maximum, not flat. B1's flat test and the local
  verdicts correctly certify it as local, and only agreement of starts (A2/B2)
  can see a higher point at the limit (review 2026-12-10, section 10). Not tested
  whether the Laplace route does the same.
- LOW. **The nested loop settles after 0 rounds at the Laplace end where the rule
  is flat in alpha near 0, and the fit is warned.** Four designs of the R1 design
  search (`y ~ x + (1 | ga/gb)`, skew normal: 6x4 shape 2 seed 3, 8x4 shape 2
  seed 3, 8x4 shape 3 seed 4, 6x4 shape 5 seed 2). The alpha = 0 arm was silent
  on 0.88.0. After R1 it ends where the default start ends on both builds: the
  SE check names alpha (theta_2 on the fourth), and the fit is 3.6e-5 to 2.7e-4
  lower, all within 1e-3 (CORRECT-QUIET -> CORRECT-WARNED). The default start
  already did this on 0.88.0.
- LOW. **One nested skew-normal design stops at alpha -0.109 after the Laplace
  escape, where the frozen rule had run off to -5.0e7.** `y ~ x + (1 | ga/gb)`,
  8 x 2 groups of 2 rows, shape 5, seed 3 (the lane's design search): 0 rounds and
  an SE warning. Not measured: whether the integral's supremum there is at alpha
  -> -infinity, which would leave the fit short.

## Commit message

```
frmtmb: nested quadrature escapes on Laplace, re-anchors after restarts

A quadrature = TRUE fit over (1 | ga/gb) started on a family's
stationary point reported the nested rule frozen at that point, read
far from it. quad_nest_fit() ran the Laplace warm start without the
stationary escape quad_fit() runs, anchored the rule at alpha = 0 and
called it settled after 0 rounds; fit_assembled() then ran
escape_stationary() on the frozen tape with no score, and re-anchored
after a move only on the one-block route. The frozen rule reads the
likelihood too high away from its anchor (skew normal, 12 x 2 groups,
96 rows, data seeds 20261209 to 20261213: by 0.11 to 1.44 at alpha 30
and 0.83 to 2.26 at alpha 1000 on 4 of 5 seeds); the escape climbed
that error to alpha 2.2e6 to 2.3e7 and the fit reported -logLik
141.264, 146.121, 147.562, 153.620 where the independent integral
(stats::integrate, rel.tol 1e-9) at the same point is 143.192,
147.378, 150.701, 155.157. Seed 20261209 raised no warning. The rule
re-anchored there reads 222 to 275: no rule anchored at such a point
integrates the model.

quad_nest_fit() now escapes on the Laplace objective before anchoring,
as quad_fit() does, and returns the rule anchored at a point (score,
on doubles), a gain test against the loop's value, and the loop
itself. The rule's escape is scored by it on the nested route too. A
restart's end (escape or mo_search) is kept only where the rule
anchored there gains, as the loop accepts a round, and the loop then
goes on from it; otherwise the fit returns to the loop's estimate. The
unsettled warning is raised once, after the restarts.

Against references from the independent integral (an interior maximum
from a 31 x 31 re-anchored rule polished on the integral, or the
closed-form alpha -> infinity limit where higher, which it is on 4 of 5
seeds), over the five seeds x {alpha = 0, default start} and 20 ulp
draws (y * (1 + 2e-15 k)) of seed 20261209: 0.88.0 reported a logLik
above the reference on 24 of 30 runs, by 1.11 to 2.56; now on 0 of 30.
The fits within 1e-3 of the interior maximum on 0.88.0 (seed 20261212,
2 arms and 20 ulp draws, 1.8e-4 to 4.4e-4) stay within it (1.8e-4);
that seed's supremum is the limit, 4.17e-3 higher, which no start
reaches. The other runs end short of the reference by 0.042 to 0.52
with frmtmb_quad_unsettled and frmtmb_conv_gradient. An unsettled
value is the rule anchored at the estimate, on either side of the
integral within the warned rule error (seed 20261211: 0.0216 above it,
rule error about 0.03).

New tests, 24 rows: draw 0 runs on CRAN (6.4 s); 0.88.0 fails both of
its checks (the reported value is 0.368 off the rule anchored at the
estimate, relatively, and 0.0696 above the integral). Ulp draws 1 to
19 (skip_on_cran) failed on 0.88.0 on every draw (20 of 20 before the
split). The alpha = 0 arm costs what the default start costs: 16.9 s
over the 5 seeds before, 314.7 s after; the earlier nested tests take
28.3 s before and 27.2 s after.
```
