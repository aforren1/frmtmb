# Lane flat (round R1, release 0.89.0): the flat-direction test

Status 2026-12-09 21:55: every item and the punch list done; every run
ended (sections 6 and "Punch list"). Worktree `frmtmb-wt-flat`, branch wt-r89-flat at bb39de74. Library
`wt-flat-lib` over `rellib-r29` (frmtmb 0.88.0 at bb39de74). Every
number below is in a generated block (`bash dev/flat-paste.sh` fills
each block from the log it names) or is quoted from one.

## 1. The function (scope item 1)

`R/cert-flat.R` (new): `cert_flat_check(fit, hess = NULL)`, the interface
of lane-env-r089.md, unchanged: `list(run, ratio, flat, pars, source,
seconds)`. Helpers: `cert_flat_tol` (1e-6), `cert_flat_load` (0.1),
`cert_flat_hessian()`, `cert_flat_jacobian()`, `cert_flat_names()`.
It does not wire itself into frm().

- The point: `fit$opt$par`. The objective's state (`last.par`,
  `last.par.best`, `value.best`, ...) is saved and restored
  (`obj_state_save()`); `dev/flat-state.R` shows it identical after the
  check (block "state"). Qualified by the review (finding 8): one thing
  stays. On a fit without random effects whose AD Hessian the fit never
  built, the check builds RTMB's `ADGrad` tape and keeps the Hessian in
  `.frmtmb_he` (20 of 1415 draws, all d-prior-start-zero-density). The
  doc comment now says so.
- The Hessian, as lane dcert's `fc_hess_ad()`: without random effects
  the AD Hessian through `obj_he_cached()` (so the AD Hessian the fit-time
  SE check already built is read, not built again); with random effects,
  or where RTMB's AD Hessian errors or is not finite, the Richardson
  Jacobian of the AD gradient. `cert_flat_jacobian()` is
  `numDeriv::jacobian(method = "Richardson")` at its defaults written out
  (numDeriv is only in Suggests); it is `identical()` to numDeriv on
  d-alias-ri-reml and c-ber-rs-a draw 0 (`dev/flat-explore.R`, log
  `dev/flat-explore.log`: "identical to numDeriv: TRUE" twice), when
  both start from the same objective state. From another state (numDeriv
  first evaluates `func(x)`, and TMB keeps its inner solve between
  calls) the review measured up to 1.5e-6 in log10 (finding 8), so the
  doc comment no longer says "bit for bit" without that condition.
  Difference from fc_hess_ad(): where the AD Hessian exists but is not
  finite, fc_hess_ad() kept it (dcert: ratio NA), this function falls
  back to Richardson. On the measured draws this changed nothing: "ratio
  NA here vs dcert: 0" in the join block.
- Scaling: `D^-1/2 H D^-1/2`; `ratio = min(eigen) / max(|eigen|)`; flat
  when `ratio` is in `[-1e-6, 1e-6)`.
- Non-finite Hessian (or a supplied one that is not a numeric np x np
  matrix): `run = FALSE`, `ratio = NA`.
- A diagonal entry <= 0: the scaling does not exist. As in lane dcert's
  probe (`eig_min_rel = -Inf`), `run = TRUE`, `ratio = -Inf`, not flat.
  This is on purpose: such entries occur on correct fits (the controls
  c-ald50-glm-a, c-ald80-glm-a, c-ber-rs-a, c-ber-rs-b, c-poi-rs-a in
  dcert's probe rows, `h_note` "a diagonal entry <= 0"), so reading a
  zero diagonal as flat would false-alarm. 225 draws read -Inf here and
  225 in dcert's rows (join block). Corrected by the review (finding 2):
  the random-slope ones are Richardson Jacobians that are noise, not a
  rounding of a real curvature; under the punch list they read
  `run = FALSE` (Punch list, item 2). A `-Inf` blinds the test on the
  whole fit, not only on that coordinate (finding 8; record only).
  **Interface note for lane cert:** `ratio` can be `-Inf` with
  `run = TRUE`. That is within the interface (a numeric scalar); cert
  must not read `-Inf` as "not computable".
- One parameter: the scaled matrix is 1 x 1, `ratio = 1`, never flat.
  This is a property of the scaled reading (the design's B1), not a
  special case.
- No outer parameters: `run = FALSE` (a real fit,
  `y ~ 0 + offset(log(e))`, poisson, in the test file).
- `pars`: the outer parameters whose projection onto the span of the
  flat eigenvectors (every eigenvector with scaled ratio below 1e-6,
  unit length in the scaled coordinates) is above 0.1 (the corpus's
  `null_load`). Measured margin on all 103 flagged draws: the smallest
  projection of a named parameter is 0.707 and the largest of an unnamed
  one 0.0746 (on d-nl-ridge-weakprior; every other case at most 2.5e-9),
  so any threshold in (0.075, 0.70) names the same parameters (join
  block, "loading margin"). Stated plainly (review finding 4): 0.1 is the
  reference's own rule and sits only 1.34 above the largest unnamed
  projection (0.0746) and 7.1 below the smallest named one (0.707); a
  cut of 0.25 to 0.3 would center it. I kept 0.1, the corpus's rule. Names: `outer_par_labels()` (what confint()
  prints) with brms's name where a covariance parameter has one of its
  own (`par_alias_index()`: `sd_g__Intercept`). On d-alias-ri-reml:
  `sd_g__Intercept;sd_g2__Intercept` on 20 of 20 draws. First build:
  where `par_alias_index()` had no name the confint() name stayed
  (`theta_5;theta_6` on d-gp-hbypois, `theta_3;theta_4` on
  d-gp-hsgp-sigz, 40 of the 77 silent flags). Fixed under the punch
  list (item 3): gp() hyperparameters now take the names summary()
  prints (`sdgp(...)`, `lscale(...)`).
- `seconds`: elapsed time of the whole check, Hessian included.

## 2. Acceptance against lane dcert's [CERT 6.4] draws

`dev/flat-accept.R` (one R process per case, `dev/flat-accept-driver.sh`,
two at a time): the 34 DEFECT cases of `frmtmb-wt-dcert/dev/dcert-1b/defect-ids.txt`
at every draw and the 158 CONTROL and NOREPRO cases of `control-ids.txt`
at draws 0 to 4, on the corpus copy `dev/flat-corpus/` (copied from
`frmtmb-wt-dcorpus/dev/fitcorpus/`, unchanged; only `fc_root()` is
redefined in each script to point at the copy). `dev/flat-join.R` joins the
rows to `baseline-088.tsv` with the cohorts of dcert's
`dev/dcert-rev-1b-alt.R`, and to dcert's probe rows draw by draw.
1455 rows; 40 are fit errors (d-nb-cens-start40, d-wt-reml-scale1e-3, 20
each, refusals; the same draws are errors in dcert's rows: "status fit
here and not in dcert: 0 ; dcert fit and not here: 0").

Result (block "join", "Acceptance"): the function flags **77 of 197**
silent wrong draws in **4** cases (d-alias-ri-reml, d-gp-hbypois,
d-gp-hsgp-sigz, d-nl-ridge-weakprior), **0 of 44** right DEFECT draws and
**0 of 755** control draws, exactly dcert's counts. Draw by draw over all
1415 fit draws the verdict equals dcert's `eig_flat6` on every draw
(103 flagged by both, 1312 by neither, 0 differ), so there is no
difference to explain. The ratios agree with dcert's to a median
|log10| of 2.9e-16 and at most 2.2e-6 (fresh processes on a hybrid CPU;
rtmb-pitfalls item 21).

The 26 flagged draws outside the silent cohort are warned already:
d-nl-pole-ownside SHORT-WARNED (18), d-nl-ridge-weakprior SHORT-WARNED
(3), n-skewn-three-bodies CORRECT-WARNED (5, a NOREPRO case, not in any
cohort; its three nonlinear bodies' parameters are named).

<!-- BEGIN join -->
```
rows 1455 cases 192  status: error 40 fit 1415 
joined 1455 
check errors: 0 
fn_same FALSE: 15 of 1415 
status fit here and not in dcert: 0 ; dcert fit and not here: 0 

== Acceptance ([CERT 6.4] draws)
cohorts: wrong 570 silent 197 right 44 control 755 
own    silent 77/197   silent cases 4  right 0/44   control 0/755   control cases 0  wrong 98/570
se     silent 77/197   silent cases 4  right 0/44   control 0/755   control cases 0  wrong 133/570
dcert  silent 77/197   silent cases 4  right 0/44   control 0/755   control cases 0  wrong 98/570
own silent cases hit: d-alias-ri-reml, d-gp-hbypois, d-gp-hsgp-sigz, d-nl-ridge-weakprior 
own flagged draws by case and outcome:

     d-alias-ri-reml SE-WRONG-SILENT FALSE 
                                        20 
           d-gp-hbypois SHORT-SILENT FALSE 
                                        20 
         d-gp-hsgp-sigz SHORT-SILENT FALSE 
                                        20 
       d-nl-pole-ownside SHORT-WARNED TRUE 
                                        18 
d-nl-ridge-weakprior SE-WRONG-SILENT FALSE 
                                         5 
   d-nl-ridge-weakprior SHORT-SILENT FALSE 
                                        12 
    d-nl-ridge-weakprior SHORT-WARNED TRUE 
                                         3 
  n-skewn-three-bodies CORRECT-WARNED TRUE 
                                         5 

own vs dcert, draw by draw (all fit draws):
       dcert
own     FALSE TRUE
  FALSE  1312    0
  TRUE      0  103
ratio own/dcert on 1149 draws with both finite: log10 |own/dcert| quantiles
      0%      50%      90%      99%     100% 
0.00e+00 2.89e-16 1.71e-14 6.65e-08 2.21e-06 
ratio NA here vs dcert: 0  NA in dcert not here: 0  -Inf here: 225  -Inf dcert: 225 
source: ad 540 richardson 875 

== pars
d-alias-ri-reml draws 20 flat 20 pars == sd_g__Intercept;sd_g2__Intercept: 20 
flagged draws 103 ; pars per case:

                                d-alias-ri-reml sd_g__Intercept;sd_g2__Intercept 
                                                                              20 
                                                    d-gp-hbypois theta_5;theta_6 
                                                                              20 
                                                  d-gp-hsgp-sigz theta_3;theta_4 
                                                                              20 
                                   d-nl-pole-ownside a_(Intercept);b_(Intercept) 
                                                                              18 
                 d-nl-ridge-weakprior c0_(Intercept);a_(Intercept);k_(Intercept) 
                                                                              20 
n-skewn-three-bodies s1_(Intercept);s2_(Intercept);a1_(Intercept);a2_(Intercept) 
                                                                               5 
loading margin on flagged draws: min named 0.707  max not named 0.0746  flat eigenvectors per draw: 1 78 2 25 
  d-alias-ri-reml          named min 0.707  others max 6.51e-11
  d-gp-hbypois             named min 0.707  others max 2.54e-09
  d-gp-hsgp-sigz           named min 0.707  others max 7.41e-10
  d-nl-pole-ownside        named min 0.707  others max 4.51e-10
  d-nl-ridge-weakprior     named min 0.814  others max 0.0746
  n-skewn-three-bodies     named min 0.707  others max 2.46e-15

== Hessian reuse (own vs the SE check's Hessian as hess =), all fit draws
both run 1374 of 1415 ; own run only 0 ; se run only 0 
source ad         draws  540  verdict agree 540  flat own 23 se 23  own-only 0 se-only 0
source richardson draws  834  verdict agree 799  flat own 80 se 115  own-only 0 se-only 35
verdict disagreements:
                      id  k   kind         outcome warned            own_ratio
1321       d-slope-prior  0 DEFECT    SHORT-WARNED   TRUE -0.99210535872711836
1322       d-slope-prior  1 DEFECT    SHORT-WARNED   TRUE -0.98507980656031191
1324       d-slope-prior 11 DEFECT    SHORT-WARNED   TRUE -0.99343605094711018
1326       d-slope-prior 13 DEFECT    SHORT-WARNED   TRUE                 -Inf
1327       d-slope-prior 14 DEFECT    SHORT-WARNED   TRUE -0.99678591923400928
1329       d-slope-prior 16 DEFECT    SHORT-WARNED   TRUE -0.99236576249678066
1330       d-slope-prior 17 DEFECT    SHORT-WARNED   TRUE -0.99438863277687783
1331       d-slope-prior 18 DEFECT    SHORT-WARNED   TRUE -0.99267045347678196
1332       d-slope-prior 19 DEFECT    SHORT-WARNED   TRUE -0.90303582957664719
1333       d-slope-prior  2 DEFECT    SHORT-WARNED   TRUE -0.99753690286269658
1334       d-slope-prior  3 DEFECT    SHORT-WARNED   TRUE -0.98888844251983399
1335       d-slope-prior  4 DEFECT    SHORT-WARNED   TRUE -0.99662316922979632
1336       d-slope-prior  5 DEFECT    SHORT-WARNED   TRUE -0.97273780042130276
1339       d-slope-prior  8 DEFECT    SHORT-WARNED   TRUE -0.99733946190177014
1340       d-slope-prior  9 DEFECT    SHORT-WARNED   TRUE -0.98095685455394599
1341 d-slope-smooth-flat  0 DEFECT SE-WRONG-WARNED   TRUE -0.99999856678771126
1342 d-slope-smooth-flat  1 DEFECT SE-WRONG-WARNED   TRUE -0.99999970045280151
1343 d-slope-smooth-flat 10 DEFECT SE-WRONG-WARNED   TRUE -0.99999982017401534
1344 d-slope-smooth-flat 11 DEFECT SE-WRONG-WARNED   TRUE -0.99999984978589773
1345 d-slope-smooth-flat 12 DEFECT SE-WRONG-WARNED   TRUE  -0.9999987498199906
1346 d-slope-smooth-flat 13 DEFECT SE-WRONG-WARNED   TRUE -0.99999927325465687
1347 d-slope-smooth-flat 14 DEFECT SE-WRONG-WARNED   TRUE  -0.9999996352646392
1348 d-slope-smooth-flat 15 DEFECT SE-WRONG-WARNED   TRUE -0.99999942890995031
1349 d-slope-smooth-flat 16 DEFECT SE-WRONG-WARNED   TRUE -0.99998791429261291
1350 d-slope-smooth-flat 17 DEFECT SE-WRONG-WARNED   TRUE -0.99999948652566095
1351 d-slope-smooth-flat 18 DEFECT SE-WRONG-WARNED   TRUE -0.99999746052455996
1352 d-slope-smooth-flat 19 DEFECT SE-WRONG-WARNED   TRUE -0.99999783855651081
1353 d-slope-smooth-flat  2 DEFECT SE-WRONG-WARNED   TRUE  -0.9999996261411862
1354 d-slope-smooth-flat  3 DEFECT SE-WRONG-WARNED   TRUE -0.99999911200180347
1355 d-slope-smooth-flat  4 DEFECT SE-WRONG-WARNED   TRUE -0.99999969320877335
1356 d-slope-smooth-flat  5 DEFECT SE-WRONG-WARNED   TRUE -0.99999941251193836
1357 d-slope-smooth-flat  6 DEFECT SE-WRONG-WARNED   TRUE -0.99999964501128191
1358 d-slope-smooth-flat  7 DEFECT SE-WRONG-WARNED   TRUE -0.99999961161638984
1359 d-slope-smooth-flat  8 DEFECT SE-WRONG-WARNED   TRUE -0.99999930515134183
1360 d-slope-smooth-flat  9 DEFECT SE-WRONG-WARNED   TRUE -0.99999953123027763
                   se_ratio own_source
1321 1.5261383453534067e-10 richardson
1322 1.5218430189499242e-10 richardson
1324 1.5248208963601998e-10 richardson
1326 1.5240538133770223e-10 richardson
1327 1.5291622421430383e-10 richardson
1329 1.5189164806474343e-10 richardson
1330 1.5239985856936997e-10 richardson
1331 1.5203827165724994e-10 richardson
1332 1.5227635519211971e-10 richardson
1333 1.5243506310575878e-10 richardson
1334 1.5262291002671677e-10 richardson
1335 1.5251011650627268e-10 richardson
1336 1.5243295703013375e-10 richardson
1339 1.5243486778635887e-10 richardson
1340  1.089513397446199e-10 richardson
1341 4.4599798235645784e-11 richardson
1342 4.4600594954968631e-11 richardson
1343  4.459814503750176e-11 richardson
1344 4.4600407228875378e-11 richardson
1345 4.4599885947170752e-11 richardson
1346 4.4602083131087506e-11 richardson
1347 4.4599737225408827e-11 richardson
1348 4.4598384363560139e-11 richardson
1349 4.4597827542937656e-11 richardson
1350 4.4599596730261733e-11 richardson
1351  4.459889688446768e-11 richardson
1352 4.4602347118521434e-11 richardson
1353 4.4597111087664956e-11 richardson
1354 4.4599554881226792e-11 richardson
1355 4.4598743656215768e-11 richardson
1356  4.459855153673239e-11 richardson
1357 4.4598170491636048e-11 richardson
1358 4.4599527434752583e-11 richardson
1359 4.4601086249604968e-11 richardson
1360 4.4600027398639866e-11 richardson
se Hessian, silent: own 77/197  se 77/197
se Hessian, right: own 0/44  se 0/44
se Hessian, control: own 0/755  se 0/755
richardson draws with both ratios finite: 672 ; -Inf own 225  -Inf se 213 
  |se - own| / max(|own|, 1e-12) quantiles:
      0%      50%      90%      99%     100% 
1.43e-14 8.28e-08 8.25e-07 1.00e+00 1.00e+00 
  on own-flat draws, se/own ratio quantiles:
   0%   25%   50%   75%  100% 
 0.97  1.00  1.00  7.50 27.50 
  per case on own-flat draws: own max ratio, se max ratio
  d-alias-ri-reml          own [4.3e-09, 4.39e-09]  se [1.18e-07, 1.18e-07]
  d-gp-hbypois             own [1.35e-08, 1.35e-08]  se [1.35e-08, 1.35e-08]
  d-gp-hsgp-sigz           own [1.08e-09, 1.08e-09]  se [1.08e-09, 1.08e-09]
  d-nl-ridge-weakprior     own [-7.53e-08, 6.66e-07]  se [-7.37e-08, 6.68e-07]

time, summed over both-run draws (s): own 104.4  se (hess + check) 0.9861  frm 984.1 
  ad         own 0.09408  se 0.04695  saved 0.04713  (kept at fit time 540 of 540)  own/frm summed 0.001 se/frm 0.000
      kept=TRUE  draws  540 own 0.09408 se 0.04695
  richardson own 104.3  se 0.9392  saved 103.3  (kept at fit time 833 of 834)  own/frm summed 0.118 se/frm 0.001
      kept=TRUE  draws  833 own 104.2 se 0.9205
      kept=FALSE draws    1 own 0.06607 se 0.01867
controls (5 draws each): (frm+own)/frm summed 1.206 median 1.075; (frm+se)/frm summed 1.001 median 1.002

== Nearest the threshold (own ratio)
controls, smallest ratio at or above 1e-6: 
                   id k    kind       outcome              own_ratio
 c-ext-surv-rp-bc-df3 2 CONTROL CORRECT-QUIET 4.6742049784772205e-05
 c-ext-surv-rp-bc-df3 4 CONTROL CORRECT-QUIET 4.6742049784807401e-05
 c-ext-surv-rp-bc-df3 3 CONTROL CORRECT-QUIET 4.6742049784820052e-05
 c-ext-surv-rp-bc-df3 0 CONTROL CORRECT-QUIET 4.6742049784825094e-05
 c-ext-surv-rp-bc-df3 1 CONTROL CORRECT-QUIET 4.6742049784831592e-05
       c-ext-eam-lba3 1 CONTROL CORRECT-QUIET 0.00093045404513830612
               se_ratio own_source
 4.6742049784772205e-05         ad
 4.6742049784807401e-05         ad
 4.6742049784820052e-05         ad
 4.6742049784825094e-05         ad
 4.6742049784831592e-05         ad
 0.00093045404513830612         ad
controls, ratio below -1e-6, nearest -1e-6: 
         id k    kind       outcome            own_ratio se_ratio own_source
 c-poi-rs-a 4 CONTROL CORRECT-QUIET -0.38502036269497525     -Inf richardson
 c-poi-rs-a 1 CONTROL CORRECT-QUIET -0.49352986285599226     -Inf richardson
 c-poi-rs-a 3 CONTROL CORRECT-QUIET -0.56940270085417211     -Inf richardson
 c-poi-rs-a 0 CONTROL CORRECT-QUIET -0.86486709599079448     -Inf richardson
 c-ber-rs-b 1 CONTROL CORRECT-QUIET -0.91074263884086248     -Inf richardson
 c-ber-rs-b 3 CONTROL CORRECT-QUIET -0.98864773618372292     -Inf richardson
DEFECT not flagged, smallest ratio at or above 1e-6: 
              id  k   kind      outcome              own_ratio
 d-nl-cumpow-s22 10 DEFECT SHORT-SILENT 0.00081890618920062359
 d-nl-cumpow-s22  9 DEFECT SHORT-SILENT 0.00081890618920172958
 d-nl-cumpow-s22  6 DEFECT SHORT-SILENT 0.00081890618920238227
 d-nl-cumpow-s22 11 DEFECT SHORT-SILENT 0.00081890618920338874
 d-nl-cumpow-s22  1 DEFECT SHORT-SILENT 0.00081890618920340283
 d-nl-cumpow-s22  2 DEFECT SHORT-SILENT 0.00081890618920344783
               se_ratio own_source
 0.00081890618920062359         ad
 0.00081890618920172958         ad
 0.00081890618920238227         ad
 0.00081890618920338874         ad
 0.00081890618920340283         ad
 0.00081890618920344783         ad
flagged draws, largest ratio (nearest 1e-6 from below): 
                   id  k   kind      outcome              own_ratio
 d-nl-ridge-weakprior 10 DEFECT SHORT-SILENT 6.6553528611632993e-07
 d-nl-ridge-weakprior  1 DEFECT SHORT-SILENT 6.6200613618199265e-07
 d-nl-ridge-weakprior  7 DEFECT SHORT-SILENT 6.5460851050716808e-07
 d-nl-ridge-weakprior  4 DEFECT SHORT-SILENT 6.5283985755529953e-07
 d-nl-ridge-weakprior 16 DEFECT SHORT-SILENT 6.4891408862790426e-07
 d-nl-ridge-weakprior 19 DEFECT SHORT-SILENT 6.4846715549940892e-07
               se_ratio own_source
 6.6792373670820214e-07 richardson
 6.6421731049279428e-07 richardson
 6.5671944220097043e-07 richardson
 6.5376552949224091e-07 richardson
 6.5250054693435513e-07 richardson
  6.494376278995655e-07 richardson
flagged draws, smallest ratio (nearest -1e-6 from above): 
                   id  k    kind        outcome               own_ratio
 n-skewn-three-bodies  3 NOREPRO CORRECT-WARNED -6.7171997435876726e-07
 n-skewn-three-bodies  1 NOREPRO CORRECT-WARNED -6.7171997325520646e-07
 d-nl-ridge-weakprior 13  DEFECT   SHORT-WARNED -7.5260267714874065e-08
 n-skewn-three-bodies  2 NOREPRO CORRECT-WARNED -5.6829210099781579e-08
 d-nl-ridge-weakprior  2  DEFECT   SHORT-WARNED -5.2803814184179183e-08
 n-skewn-three-bodies  4 NOREPRO CORRECT-WARNED -1.4160702336363255e-08
                se_ratio own_source
 -6.7171997435876726e-07         ad
 -6.7171997325520646e-07         ad
 -7.3703755729493528e-08 richardson
 -5.6829210099781579e-08         ad
  -5.120819866516526e-08 richardson
 -1.4160702336363255e-08         ad
JOIN DONE
```
<!-- END join -->

## 3. The SE check's Hessian (scope item 2)

On every draw above the script also ran `cert_flat_check(fit, hess = H)`
with `H = fit_outer_hessian(fit)$H`, the Hessian the SE check reads
(kept from the fit-time check when it built one, else built then).

- Without random effects (540 draws) it is the same AD Hessian: verdict
  agrees on 540 of 540, and the time saved is nil, because the test
  already reads the AD Hessian the SE check kept (`obj_he_cached()`):
  0.094 s summed over 540 draws.
- With random effects (834 draws with both run) the verdict agrees on
  799; the SE Hessian flags 35 more: d-slope-prior (15 SHORT-WARNED
  draws) and d-slope-smooth-flat (20 SE-WRONG-WARNED). On the cohorts
  the counts are equal (silent 77/197, right 0/44, control 0/755 both
  ways), because those 35 draws are already warned. `dev/flat-sediff.R`
  (block "sediff"): both cases have a block differenced on centered
  coordinates (`outer_re_basis()` not NULL), and the SE check's Hessian
  there reads 1.5e-10 and 4.5e-11. The first version of this section
  said the user-scale Hessian there "is indefinite (-0.99 and -1)".
  WITHDRAWN (review finding 2): the user-tape Richardson Jacobian on
  those fits is noise, with asymmetry 0.89 and 0.95 at unit diagonal,
  and its diagonal moves by a factor of 100 between steps of 1e-3 and
  1e-4 (`dev/flat-rev-probe5.log`), so it is not a reading of the
  likelihood. The SE check's Hessian there is consistent across steps,
  and d-slope-smooth-flat is at its maximum with a smooth sd near 0, so
  a flat reading there may well be right. Nothing measured shows the 35
  extra flags are wrong. Under the punch-list build the test's own
  reading on those fits is `run = FALSE` (Punch list, item 2).
- On the alias the SE check's `fd_hessian()` reads 1.18e-7 against
  Richardson's 4.3e-9: 27 times larger, a margin to 1e-6 of 8.5 instead
  of 230. The threshold was set on the Richardson reading.
- Time with random effects: own 104.3 s against 0.94 s summed over 834
  draws, 0.118 against 0.001 of frm()'s time; the SE check had kept its
  Hessian at fit time on 833 of the 834.
- Cost bound (section 4 below): with its own Hessian the check costs
  1.321 times frm() summed on the 151 controls, against the bound 1.98.

**Recommendation: lane cert calls `cert_flat_check(fit)` (its own
Hessian), not `hess =`.** It rests on two measurements. First, the
alias margin: the SE check's one-step differences read the REML alias
at 1.18e-7, which leaves a margin of 8.5 to the threshold where the
Richardson reading leaves 230. The threshold and every acceptance count
were measured on the Richardson reading. Second, the cost: the check
with its own Hessian costs 1.321 times frm() summed on the controls,
inside the bound of 1.98, so the cheaper route (1.002) buys nothing the
round needs. The 35 extra `hess =` flags on centered-coordinate blocks
are NOT a reason: nothing shows them wrong (see above). Without random
effects the function already reads the SE check's AD Hessian. If a
later round must cut the cost, it is a design question for main: on
centered-coordinate blocks the SE check's Hessian may be the better
reading, and that needs its own corpus run.

For main: design section 2.2 says "on the user tape the Hessian at the
moved point is indefinite on d-slope-grbyz and d-slope-yz30 (scaled
eigenvalue -0.48 to -0.99)". At frm()'s point the user-tape Richardson
Jacobian of d-slope-grbyz has asymmetry 0.97 (`dev/flat-rev-asym.log`),
so that design statement may rest on the same artifact (d-slope-yz30:
2.2e-5, within the bound).

<!-- BEGIN state -->
```
frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-flat-lib/frmtmb 
d-slope-grbyz 2 state identical after check: TRUE; fn twice: 467.5305263625358 467.53052636253597 same FALSE; fn from the saved state again 467.5305263625358 same as first TRUE
d-slope-prior 2 state identical after check: TRUE; fn twice: 547.31426890779437 547.31426891780507 same FALSE; fn from the saved state again 547.31426890779437 same as first TRUE
d-slope-smooth-flat 5 state identical after check: TRUE; fn twice: 467.25808114336888 467.25808114661567 same FALSE; fn from the saved state again 467.25808114336888 same as first TRUE
```
<!-- END state -->

<!-- BEGIN sediff -->
```
frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-flat-lib/frmtmb 
d-slope-prior k=0 centered=TRUE at==opt$par TRUE  own -0.992  se 1.53e-10  user-tape fd -0.0626  prefit FALSE
d-slope-smooth-flat k=0 centered=TRUE at==opt$par TRUE  own -1  se 4.46e-11  user-tape fd -1  prefit FALSE
d-alias-ri-reml k=0 centered=FALSE at==opt$par TRUE  own 4.3e-09  se 1.18e-07  user-tape fd 1.18e-07  prefit FALSE
c-poi-rs-a k=0 centered=FALSE at==opt$par TRUE  own -0.865  se -Inf  user-tape fd -Inf  prefit FALSE
```
<!-- END sediff -->

The 15 `fn_same FALSE` draws of the join (all Laplace fits) are the
harness, not the check: `dev/flat-state.R` shows the saved state is
`identical()` after the check, and that two calls of `obj$fn(p)` in a
row differ in the last digits on those draws (the inner solve starts from
the previous call's mode), while a call from the restored state returns
the first value again (block "state").

## 4. Cost on the [JOIN] controls

`dev/flat-timing.R` (interleaved in one process, the method of lane
dsynth's `dev/dsynth-timing.R`; driver `dev/flat-timing-driver.sh`) on
the 151 CONTROL cases at draw 0: 3 rounds of frm() (a), the check with
its own Hessian, the check with the SE check's Hessian, frm() (b);
minimum over rounds. Block "timing": the timing control frm_a/frm_b is
1.010 summed (median 1.012); the check costs **1.321 times frm()
summed, 1.176 median** (the design's arm "C flat": 1.32 and 1.23). The
bound is 1.32 x 1.5 = 1.98 summed: met. With the SE check's Hessian:
1.002 summed. The largest per-case cost is 2.30 (c-real-inhaler,
Richardson on a random-effect fit of 0.18 s).

<!-- BEGIN timing -->
```
cases 151 of 151 ; missing:  
with a fit: 151 ; source: ad 56 richardson 95 
timing control frm_a/frm_b: summed 1.010 median 1.012 range [0.852, 1.219]
own (test's own Hessian): (frm + check)/frm summed 1.321 median 1.176 max 2.302
se  (SE check's Hessian): (frm + check)/frm summed 1.002 median 1.003 max 1.032
bound: 1.32 * 1.5 = 1.98 summed
  ad         n  56 own summed 1.002 median 1.011; se summed 1.001 median 1.005
  richardson n  95 own summed 1.376 median 1.257; se summed 1.002 median 1.002
largest own cost:
               id     source      frm_a      frm_b        own           se
   c-real-inhaler richardson 0.20045781 0.17529202 0.22815609 0.0001349449
       c-cum-ri-a richardson 0.06758189 0.06626701 0.04182100 0.0001039505
 c-ext-ode-theoph richardson 7.32044697 7.05197501 4.33435202 0.0001349449
  c-ber-crossed-a richardson 0.05612898 0.05373001 0.03191304 0.0001049042
        c-bb-ri-a richardson 0.11372304 0.11163187 0.06520200 0.0001029968
       c-cum-ri-b richardson 0.06008697 0.05538392 0.03221583 0.0001139641
 cost_own  cost_se
 2.301577 1.000770
 1.631098 1.001569
 1.614630 1.000019
 1.593952 1.001952
 1.584080 1.000923
 1.581682 1.002058
TIMING SUM DONE
```
<!-- END timing -->

## 5. The platform question (scope item 3)

`dev/flat-openblas.sh`: `dev/ciharden-openblas.sh <ver> lapack` for
0.3.26 and 0.3.32, then `dev/flat-accept.R` on the draws nearest the
threshold in the reference run (join block, "Nearest the threshold"):

- flagged, nearest 1e-6 from below: d-nl-ridge-weakprior (largest
  6.66e-7, margin 1.50);
- flagged, nearest -1e-6 from above: n-skewn-three-bodies (-6.72e-7,
  margin 1.49) and d-nl-ridge-weakprior (-7.5e-8);
- the other flagged cases: d-alias-ri-reml (4.3e-9), d-gp-hbypois
  (1.35e-8), d-gp-hsgp-sigz (1.08e-9), d-nl-pole-ownside;
- controls, nearest above 1e-6: c-ext-surv-rp-bc-df3 (4.67e-5, margin
  47), c-ext-eam-lba3 (9.3e-4); below -1e-6: c-poi-rs-a (-0.385);
- unflagged DEFECT nearest: d-nl-cumpow-s22 (8.2e-4).

and the test file under each build. Margin: for a flagged draw
1e-6 / ratio (or -1e-6 / ratio below 0), for an unflagged one
|ratio| / 1e-6.

Result (block "ob", `dev/flat-ob-join.R`): under both OpenBLAS builds
the verdict and `pars` agree with the reference BLAS on 80 of 80 draws,
and the test file passes (8 tests, 470 expectations, 0 fail, 0 error,
0 warning). The margins on each side:

- Flagged side, the thin margins: d-nl-ridge-weakprior 1.51 (reference
  1.50) below +1e-6, and n-skewn-three-bodies 1.49 (reference 1.49)
  above -1e-6. Both are a factor of 1.5 from losing the flag.
  d-nl-ridge-weakprior's 17 silent draws are among them: the test
  catches that case by a factor of 1.5 on every build measured.
- The other flagged cases: d-alias-ri-reml 227, d-gp-hbypois 74,
  d-gp-hsgp-sigz 922, d-nl-pole-ownside 7.5e3.
- Unflagged side: c-ext-surv-rp-bc-df3 46.7 (the nearest control of the
  whole run), c-ext-eam-lba3 930; c-poi-rs-a is indefinite or -Inf on
  every draw (draw 4 reads +0.22 under OpenBLAS against -0.39 on the
  reference: the Richardson Hessian of an sd near 0 is noise there, far
  from the threshold either way). Unflagged DEFECT nearest above:
  d-nl-cumpow-s22 819. On the whole reference run the nearest unflagged
  draw below -1e-6 is d-alias-slope-cor draw 8 at -2.97e-5 (a right
  DEFECT draw, CORRECT-WARNED; margin 29.7; not rerun under OpenBLAS),
  and no draw reads in (1e-6, 4.67e-5) or (-2.97e-5, -1e-6) (awk over
  `dev/flat-out/accept/*.tsv` column own_ratio).
- `|ob/ref - 1|` reaches 18.7 only where a ratio near 0 changes sign
  (n-skewn-three-bodies draw 0: +2.1e-7 reference, -6.7e-7 OpenBLAS,
  both flagged) or on c-poi-rs-a.

**The threshold stays 1e-6 (main's decision on review finding 5).**
On the measured draws the gap runs from 6.66e-7 (flagged) to 4.67e-5
(unflagged) above 0 and from -6.72e-7 to -2.97e-5 below 0; 1e-6 sits
1.5 from the flagged side. The first version of this section suggested
5e-6. WITHDRAWN as unsupported: the empty interval is a property of
this sample, not of the mechanism. An exact alias reads at the stop's
error (Punch list, item 1), and the review measured true aliases inside
the interval: the ML alias at 1.26e-6 to 5.03e-6 and -1.59e-6 to
-2.31e-6 (5e-6 would still miss data seed 18 at 5.03e-6), and
n-skewn-three-bodies' product alias at -1.17e-6 and -2.13e-6
(`dev/flat-rev-probe2.log`, `dev/flat-rev-probe4.log`). On the other
side, d-nl-ridge-weakprior over 20 data seeds reads 1.97e-6 to 8.61e-6
on seeds whose status the corpus does not know. The next step is a
gradient-aware reading, which is a design change for main (backlog
line below), not a new constant.

<!-- BEGIN ob -->
```
== OpenBLAS 0.3.26  ( frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-flat-lib/frmtmb  pid 26884  )
draws 80  verdict agree 80  pars agree 80 
  c-ext-eam-lba3         draws  5 flat ob  0 ref  0  ratio ob [0.0009305, 0.0009305] ref [0.0009305, 0.0009305]  smallest margin ob 930 ref 930
  c-ext-surv-rp-bc-df3   draws  5 flat ob  0 ref  0  ratio ob [4.674e-05, 4.674e-05] ref [4.674e-05, 4.674e-05]  smallest margin ob 46.7 ref 46.7
  c-poi-rs-a             draws  5 flat ob  0 ref  0  ratio ob [-Inf, 0.2236] ref [-Inf, -0.385]  smallest margin ob 2.24e+05 ref 3.85e+05
  d-alias-ri-reml        draws 20 flat ob 20 ref 20  ratio ob [4.311e-09, 4.403e-09] ref [4.296e-09, 4.393e-09]  smallest margin ob 227 ref 228
  d-gp-hbypois           draws  5 flat ob  5 ref  5  ratio ob [1.35e-08, 1.35e-08] ref [1.35e-08, 1.35e-08]  smallest margin ob 74 ref 74
  d-gp-hsgp-sigz         draws  5 flat ob  5 ref  5  ratio ob [1.085e-09, 1.085e-09] ref [1.085e-09, 1.085e-09]  smallest margin ob 922 ref 922
  d-nl-cumpow-s22        draws  5 flat ob  0 ref  0  ratio ob [0.0008189, 0.0008189] ref [0.0008189, 0.0008189]  smallest margin ob 819 ref 819
  d-nl-pole-ownside      draws  5 flat ob  5 ref  5  ratio ob [-1.34e-10, -1.026e-10] ref [-1.171e-10, -8.326e-11]  smallest margin ob 7.46e+03 ref 8.54e+03
  d-nl-ridge-weakprior   draws 20 flat ob 20 ref 20  ratio ob [-5.827e-08, 6.62e-07] ref [-7.526e-08, 6.655e-07]  smallest margin ob 1.51 ref 1.5
  n-skewn-three-bodies   draws  5 flat ob  5 ref  5  ratio ob [-6.717e-07, -4.063e-09] ref [-6.717e-07, 2.113e-07]  smallest margin ob 1.49 ref 1.49
  |ob/ref - 1| on finite ratios: max 18.7
  test file:
  BLAS:   La_library:  
  file test-cert-flat.R  tests 8  pass 470  fail 0  error 0  skip 0  warning 0 

== OpenBLAS 0.3.32  ( frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-flat-lib/frmtmb  pid 86944  )
draws 80  verdict agree 80  pars agree 80 
  c-ext-eam-lba3         draws  5 flat ob  0 ref  0  ratio ob [0.0009305, 0.0009305] ref [0.0009305, 0.0009305]  smallest margin ob 930 ref 930
  c-ext-surv-rp-bc-df3   draws  5 flat ob  0 ref  0  ratio ob [4.674e-05, 4.674e-05] ref [4.674e-05, 4.674e-05]  smallest margin ob 46.7 ref 46.7
  c-poi-rs-a             draws  5 flat ob  0 ref  0  ratio ob [-Inf, 0.2236] ref [-Inf, -0.385]  smallest margin ob 2.24e+05 ref 3.85e+05
  d-alias-ri-reml        draws 20 flat ob 20 ref 20  ratio ob [4.311e-09, 4.403e-09] ref [4.296e-09, 4.393e-09]  smallest margin ob 227 ref 228
  d-gp-hbypois           draws  5 flat ob  5 ref  5  ratio ob [1.35e-08, 1.35e-08] ref [1.35e-08, 1.35e-08]  smallest margin ob 74 ref 74
  d-gp-hsgp-sigz         draws  5 flat ob  5 ref  5  ratio ob [1.085e-09, 1.085e-09] ref [1.085e-09, 1.085e-09]  smallest margin ob 922 ref 922
  d-nl-cumpow-s22        draws  5 flat ob  0 ref  0  ratio ob [0.0008189, 0.0008189] ref [0.0008189, 0.0008189]  smallest margin ob 819 ref 819
  d-nl-pole-ownside      draws  5 flat ob  5 ref  5  ratio ob [-1.34e-10, -1.026e-10] ref [-1.171e-10, -8.326e-11]  smallest margin ob 7.46e+03 ref 8.54e+03
  d-nl-ridge-weakprior   draws 20 flat ob 20 ref 20  ratio ob [-5.827e-08, 6.62e-07] ref [-7.526e-08, 6.655e-07]  smallest margin ob 1.51 ref 1.5
  n-skewn-three-bodies   draws  5 flat ob  5 ref  5  ratio ob [-6.717e-07, -4.063e-09] ref [-6.717e-07, 2.113e-07]  smallest margin ob 1.49 ref 1.49
  |ob/ref - 1| on finite ratios: max 18.7
  test file:
  BLAS:   La_library:  
  file test-cert-flat.R  tests 8  pass 470  fail 0  error 0  skip 0  warning 0 

OB JOIN DONE
```
<!-- END ob -->

## 6. Tests (scope item 4)

`tests/testthat/test-cert-flat.R` (new), 8 tests: the aliased pair of
variances built in the test (REML, two labels of one factor; flat and
both named on 20 ulp draws), the same model with one grouping term (not
flat, Richardson, 20 draws), a well-determined gaussian without random
effects (AD; ratio equal to the AD Hessian's own reading; 20 draws),
Richardson against the AD Hessian (relative to the Hessian's largest
entry, 1e-8), one parameter (exponential, 20 draws), no outer
parameters, a supplied Hessian (equal, exactly flat pair, non-finite,
wrong size, non-matrix, a zero diagonal), and the objective's state
left as found. No absolute tolerance: every comparison is against the
threshold or a matrix the run measures.

This is a new function, so no assertion is "seen to fail" on rellib-r29
behaviorally; there it fails on the missing function (weak form only).

<!-- BEGIN test -->
```
Warning message:
package 'testthat' was built under R version 4.6.2 
frmtmb 0.88.0 lib: C:/Users/adf44/source/r/wt-flat-lib/frmtmb 
BLAS:   La_library:  
file test-cert-flat.R  tests 8  pass 470  fail 0  error 0  skip 0  warning 0 
TEST DONE
```
<!-- END test -->

First build (before the punch list). Runs of the test file: one file
per process on the reference BLAS (block "test"), and under OpenBLAS
0.3.26 and 0.3.32 with LAPACK (section 5): 8 tests, 470 expectations,
0 fail, 0 error, 0 skip, 0 warning each time. R CMD check --as-cran of
core (`dev/flat-check.sh frmtmb`, logs kept in
`dev/flat-check-first/`): `Status: 1 NOTE`, the HTML manual's "Skipping
checking math rendering: package 'V8' unavailable" (environmental). Its
test run (every core file in one session, alphabetical) ended
`[ FAIL 0 | WARN 0 | SKIP 289 | PASS 30929 ]` in 59 minutes.

Core session run with LEAK lines on the first build
(`dev/flat-session.sh`, one session, alphabetical,
`dev/flat-run-session.R`, a copy of `dev/release/run-session.R` with
the base library rellib-r29), block "session": 366 of 379 files, pass
31194, fail 0, err 0, warn 0; test-cert-flat.R pass 470. It has 10 LEAK
lines in three files, every one tagged `[with load of <extension>]`,
and no untagged line. By the runner's own rule (its comment: "a LEAK
line without 'with load of' is the test's own") a tagged line is an
extension's `.onLoad()` registering, in the file that first loads it.

The base gives the same lines (main's request). `dev/flat-session-base.sh`
ran the same session on rellib-r29 with the base tests (tests/testthat
without the new file, `dev/flat-basetests/`), block "base": 365 of 378
files, pass 30724 (31194 minus test-cert-flat.R's 470), fail 0, and the
same 10 LEAK lines, word for word, including the two main named
(`test-families-extreme.R aterm registry: dec ndt_group` and
`frame checks: 0 -> 2 entries`, both `[with load of frmtmb.eam]`). They
are the base's, not this lane's. Earlier rounds record the same
test-families-extreme.R lines (`dev/cdfs-findings.md`, its session
block). No backlog item is needed: the runner tags them by design, and
the item that asked for the tagging is closed (`dev/test-backlog.md`,
"Extensions' once-per-session state ... CLOSED in the round of
2026-11-13 (lane hygiene)").

<!-- BEGIN session -->
```
rc=0
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/wt-flat-lib
lib: frmtmb.coupling 0.6.2 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.eam 0.16.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.learn 0.8.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.ode 0.7.5 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.sample 0.32.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.survival 0.5.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.spatial 0.5.2 C:/Users/adf44/source/r/rellib-r29
SESSION frmtmb forward files=366/379 pass=31194 fail=0 err=0 skip=253 warn=0
LEAK test-arg-refusal.R compat features: 1 -> 2 entries [with load of frmtmb.sample]
LEAK test-arg-refusal.R compat rules: 0 -> 1 entries [with load of frmtmb.sample]
LEAK test-arg-refusal.R prior defaults: 0 -> 1 entries [with load of frmtmb.sample]
LEAK test-cox-home.R compat features: 2 -> 4 entries [with load of frmtmb.survival]
LEAK test-cox-home.R compat rules: 1 -> 2 entries [with load of frmtmb.survival]
LEAK test-cox-home.R aterm registry: bhaz [with load of frmtmb.survival]
LEAK test-families-extreme.R compat features: 4 -> 6 entries [with load of frmtmb.eam]
LEAK test-families-extreme.R compat rules: 2 -> 4 entries [with load of frmtmb.eam]
LEAK test-families-extreme.R aterm registry: dec ndt_group [with load of frmtmb.eam]
LEAK test-families-extreme.R frame checks: 0 -> 2 entries [with load of frmtmb.eam]
RESULT test-cert-flat.R pass=470 fail=0 err=0 skip=0 warn=0
SESSION DRIVER DONE
```
<!-- END session -->

<!-- BEGIN base -->
```
rc=0
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
SESSION frmtmb forward files=365/378 pass=30724 fail=0 err=0 skip=253 warn=0
LEAK test-arg-refusal.R compat features: 1 -> 2 entries [with load of frmtmb.sample]
LEAK test-arg-refusal.R compat rules: 0 -> 1 entries [with load of frmtmb.sample]
LEAK test-arg-refusal.R prior defaults: 0 -> 1 entries [with load of frmtmb.sample]
LEAK test-cox-home.R compat features: 2 -> 4 entries [with load of frmtmb.survival]
LEAK test-cox-home.R compat rules: 1 -> 2 entries [with load of frmtmb.survival]
LEAK test-cox-home.R aterm registry: bhaz [with load of frmtmb.survival]
LEAK test-families-extreme.R compat features: 4 -> 6 entries [with load of frmtmb.eam]
LEAK test-families-extreme.R compat rules: 2 -> 4 entries [with load of frmtmb.eam]
LEAK test-families-extreme.R aterm registry: dec ndt_group [with load of frmtmb.eam]
LEAK test-families-extreme.R frame checks: 0 -> 2 entries [with load of frmtmb.eam]
BASE SESSION DONE
```
<!-- END base -->

The punch-list build's runs are under "## Punch list".

## 7. What I did not do

- No frm() wiring, no condition, no NEWS bullet: the function is
  internal and changes nothing a user sees until lane cert calls it.
  Proposed NEWS text for the consolidation (under cert's certificate
  bullet): "The certificate's flat-direction test reads the outer
  Hessian at the reported point scaled to unit diagonal (AD without
  random effects, else a Richardson Jacobian of the AD gradient) and
  flags a smallest-over-largest eigenvalue in [-1e-6, 1e-6), naming the
  parameters that load on that direction."
- No corpus `run.R` run: the acceptance is dcert's probe draws (brief).


## Files

Shipped (new, untracked, uncommitted): `R/cert-flat.R`,
`tests/testthat/test-cert-flat.R`. No other package file changed.
Dev: `dev/flat-findings.md`, `dev/flat-*.R`, `dev/flat-*.sh`,
`dev/flat-ids-*.txt`, logs `dev/flat-*.log`, rows `dev/flat-out/`, check
logs `dev/flat-check/frmtmb/` and `dev/flat-check-first/`.
`dev/flat-corpus/` (a 9.7 MB copy of the corpus) and
`dev/flat-basetests/` (a copy of the base tests for the base session
run) are scratch: NOT to be committed; they stay untracked and go at
cleanup. The reviewer's `dev/reviews/2026-12-09-flat.md` and
`dev/flat-rev-*` are not mine and were not edited.

## Punch list

Review `dev/reviews/2026-12-09-flat.md` (MERGEABLE AFTER PUNCH LIST),
main's decisions of 2026-12-09. Every fix is in `R/cert-flat.R` and
`tests/testthat/test-cert-flat.R`; the build was reinstalled after the
session run ended (`dev/flat-punch.sh`, log block "punch").

1. **Alias mechanism (finding 1, MEDIUM).** The doc comment now says an
   exact alias reads at the first-order error of the stop (the
   curvature along the level set of the identified combination is the
   likelihood's derivative in that combination times the level set's
   curvature), with the reviewer's numbers: REML alias 4e-9 at max
   |gradient| 3e-6; ML misses 7 of 20 data seeds (|ratio| 1.3e-6 to
   5e-6, max |gradient| 5e-5 to 3.6e-4), all 7 warned by the SE check;
   polishing seed 1's stop to max |gradient| 8.7e-6 moves 2.2e-6 to
   -5.6e-8 (`dev/flat-rev-probe2.log`). "At 1e-9 ... the noise of the
   differences" is gone. The test says why it uses REML. Filed below
   (MEDIUM). The 5e-6 suggestion of section 5 is WITHDRAWN as
   unsupported (main's decision on finding 5; counter-example ML seed
   18 at 5.03e-6); the threshold stays 1e-6.
2. **Noise Jacobians (finding 2, MEDIUM).** New `cert_flat_read()`: the
   asymmetry at unit diagonal (half the largest `|H - H'|`, scaled by
   `|diag|`, over the largest absolute eigenvalue), read before
   symmetrizing; above `cert_flat_asym = 1e-3` the result is
   `run = FALSE`, `ratio = NA`. On the [CERT 6.4] draws with the new
   build (`dev/flat-accept2-driver.sh`, `dev/flat-join2.R`, block
   "join2"): still **77/197 silent in 4 cases, 0/44 right, 0/755
   control**, verdict identical to the first build on all 1415 fit draws
   (103 flagged both times, 0 differ); no flag lost; the largest
   asymmetry of a flagged draw is 3.25e-6 (d-gp-hbypois). 206 draws move
   to `run = FALSE`, none of them flagged before: 15 control (c-ber-rs-a,
   c-ber-rs-b, c-poi-rs-a, 5 each), 31 right DEFECT (d-alias-slope-cor
   20, d-slope-facyear 7, d-slope-bnd-prop 3, d-slope-grbyz 1), 150
   wrong and warned, 10 NOREPRO (n-ar-cov-yrslope, n-slope-neg-reml);
   0 silent (per case and cohort: `dev/flat-moved.R`, log
   `dev/flat-moved.log`). Every one had read
   indefinite or `-Inf` before. `-Inf` draws: 225 before, 95 after.
   Ratios on the 1168 draws run both times are identical. The bound's
   margin on these draws: the largest asymmetry read at or below it is
   1.5e-4 (d-gau1e5-sdzero), the smallest above it 1.8e-3
   (d-alias-slope-cor), so 1e-3 sits 6.6 above the one and 1.8 below
   the other. That gap is empty of draws but not of cases:
   d-gau1e5-sdzero straddles it (3 of its 5 fitted draws run, 2 are
   above the bound at 1.87e-3 and 1.96e-3). It reads a ratio of -0.126
   on all 5 draws, so its verdict is not flat either way and the fit is
   already warned; its `run` is decided by rounding, and lane cert
   should word "not computable" and "indefinite" so that the user does
   not see that difference (review, "Punch verification"). A bound of 1e-6 would drop d-gp-hbypois's 20 silent flags
   (the reviewer's trade, for main). Section 3 is rewritten: the
   `hess =` recommendation stands on the alias margin (8.5 against 230)
   and on cost, and "the user-scale Hessian is indefinite" is withdrawn.
   The doc comment's "-Inf" paragraph no longer calls the random-slope
   noise a rounding.
3. **gp names (finding 3, MEDIUM).** New `cert_flat_gp_names()` maps a
   gp() block's theta positions to summary()'s `$gp` row names through
   `gp_brms_terms()` (the map summary() itself uses, available in core).
   On the flagged draws (join2 block): d-gp-hbypois and d-gp-hsgp-sigz
   now name `sdgp(gpx2);lscale(gpx2)` on 20 of 20 draws each (were
   `theta_5;theta_6`, `theta_3;theta_4`); the 40 changed `pars` are
   exactly those. New test "a gp() block's parameters are named as
   summary() prints them" (theta positions set-equal to
   `rownames(summary(fit)$gp)`).
4. **pars margin (finding 4, LOW).** Section 1 and the comment of
   `cert_flat_load` state it: 0.1 sits 1.34 above the largest unnamed
   projection (0.0746, d-nl-ridge-weakprior) and 7.1 below the smallest
   named one (0.707); unchanged on the new build (join2 block).
5. **State test (finding 6, LOW).** The test now snapshots every
   non-function, non-environment value of `fit$obj$env` and `fit$cache`,
   and `fit$opt`, before and after (the reviewer's `snap()`), so a field
   `obj_state_save()` misses would fail it.
6. **Cost on wide designs (finding 7, LOW).** Filed below with the
   reviewer's numbers; the doc of `cert_flat_jacobian()` says the cost
   grows with the number of outer parameters faster than the fit's.
7. **Qualified claims (finding 8).** Doc comment: the state is
   restored except RTMB's Hessian tape, built and kept on a fit without
   random effects whose AD Hessian the fit never built (20 of 1415
   draws, d-prior-start-zero-density); `cert_flat_jacobian()` equals
   numDeriv "from the same objective state" only; a `-Inf` makes the
   test say nothing on the whole fit. Section 1 says the same.
8. **dev/flat-corpus/** stays untracked (Files, above).

Runs on the punch-list build (block "punch"):

- test-cert-flat.R, one file per process, reference BLAS: 9 tests, 480
  expectations, 0 fail, 0 error, 0 skip, 0 warning.
- The same under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
  (`dev/flat-openblas-test.sh`): 9 tests, 480, 0 fail, 0 error, 0
  warning, each.
- R CMD check --as-cran of core: `Status: 1 NOTE` (V8, as before); its
  one-session test run `[ FAIL 0 | WARN 0 | SKIP 289 | PASS 30939 ]` in
  61 minutes (`dev/flat-check/frmtmb/testthat.Rout.log`).
- [CERT 6.4] counts: 77/197, 0/44, 0/755 (item 2).
- The LEAK lines of the session run are the base's (section 6).

<!-- BEGIN punch -->
```
== install 20:09:07
** testing if installed package keeps a record of temporary installation path
* DONE (frmtmb)
== test file 20:10:16
frmtmb 0.88.0 lib: C:/Users/adf44/source/r/wt-flat-lib/frmtmb 
file test-cert-flat.R  tests 9  pass 480  fail 0  error 0  skip 0  warning 0 
== accept2 20:10:22
DRIVER DONE 192 case files
JOIN2 DONE
== openblas and check 20:26:37
dgesv 2000 (s): 0.12 
0.3.32 test rc=0 frmtmb 0.88.0 lib: C:/Users/adf44/source/r/wt-flat-lib/frmtmb  file test-cert-flat.R  tests 9  pass 480  fail 0  error 0  skip 0  warning 0  
OPENBLAS TEST DONE
== frmtmb build 20:26:38
== frmtmb check frmtmb_0.88.0.tar.gz 20:33:43
Status: 1 NOTE
CHECK DONE 21:46:24
rc=0
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
SESSION frmtmb forward files=365/378 pass=30724 fail=0 err=0 skip=253 warn=0
LEAK test-arg-refusal.R compat features: 1 -> 2 entries [with load of frmtmb.sample]
LEAK test-arg-refusal.R compat rules: 0 -> 1 entries [with load of frmtmb.sample]
LEAK test-arg-refusal.R prior defaults: 0 -> 1 entries [with load of frmtmb.sample]
LEAK test-cox-home.R compat features: 2 -> 4 entries [with load of frmtmb.survival]
LEAK test-cox-home.R compat rules: 1 -> 2 entries [with load of frmtmb.survival]
LEAK test-cox-home.R aterm registry: bhaz [with load of frmtmb.survival]
LEAK test-families-extreme.R compat features: 4 -> 6 entries [with load of frmtmb.eam]
LEAK test-families-extreme.R compat rules: 2 -> 4 entries [with load of frmtmb.eam]
LEAK test-families-extreme.R aterm registry: dec ndt_group [with load of frmtmb.eam]
LEAK test-families-extreme.R frame checks: 0 -> 2 entries [with load of frmtmb.eam]
BASE SESSION DONE
PUNCH DONE 21:46:24
```
<!-- END punch -->

<!-- BEGIN join2 -->
```
rows new 1455 old 1455  cases new 192 
lib line of a new log: frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-flat-lib/frmtmb  pid 130652  
joined 1455  check errors: 0 

== Acceptance on the new build
cohorts: wrong 570 silent 197 right 44 control 755 
new  silent 77/197 cases 4  right 0/44  control 0/755  wrong 98/570
old  silent 77/197 cases 4  right 0/44  control 0/755  wrong 98/570
silent cases flagged: d-alias-ri-reml, d-gp-hbypois, d-gp-hsgp-sigz, d-nl-ridge-weakprior 
verdict new vs old, draw by draw:
       old
new     FALSE TRUE
  FALSE  1312    0
  TRUE      0  103

== Moved to run = FALSE by the asymmetry bound (old run TRUE, new run FALSE)
draws moved: 206  of which old-flagged: 0 
cohort
     control      norepro        right wrong-warned 
          15           10           31          150 
by case (old ratio range):
  c-ber-rs-a                 control       draws  5 of  5  old ratio [-Inf, -0.999]  asym [0.74, 0.918]
  c-ber-rs-b                 control       draws  5 of  5  old ratio [-Inf, -0.911]  asym [0.835, 0.998]
  c-poi-rs-a                 control       draws  5 of  5  old ratio [-Inf, -0.385]  asym [0.567, 0.78]
  d-alias-slope-cor          right         draws 20 of 20  old ratio [-0.0077, -2.97e-05]  asym [0.00181, 0.00871]
  d-cs-slope-corlim          wrong-warned  draws 20 of 20  old ratio [-Inf, -0.963]  asym [0.545, 0.982]
  d-gau1e5-sdzero            wrong-warned  draws  2 of  5  old ratio [-0.125, -0.125]  asym [0.00187, 0.00196]
  d-nl-pole-reslope          wrong-warned  draws 19 of 20  old ratio [-Inf, -1]  asym [0.575, 0.999]
  d-slope-bnd-prop           wrong-warned  draws 20 of 20  old ratio [-Inf, -1]  asym [0.716, 0.981]
  d-slope-corclamp-short     wrong-warned  draws 20 of 20  old ratio [-Inf, -Inf]  asym [0.0367, 0.526]
  d-slope-facyear            right         draws 20 of 20  old ratio [-Inf, -Inf]  asym [0.694, 0.996]
  d-slope-grbyz              wrong-warned  draws 20 of 20  old ratio [-Inf, -0.994]  asym [0.92, 1]
  d-slope-prior              wrong-warned  draws 20 of 20  old ratio [-Inf, -0.903]  asym [0.649, 0.912]
  d-slope-smooth-flat        wrong-warned  draws 20 of 20  old ratio [-1, -1]  asym [0.722, 0.964]
  n-ar-cov-yrslope           norepro       draws  5 of  5  old ratio [-Inf, -Inf]  asym [0.692, 0.786]
  n-slope-neg-reml           norepro       draws  5 of  5  old ratio [-Inf, -0.985]  asym [0.676, 0.936]
other run changes: old FALSE new TRUE 0 
ratios on draws run both times: identical 1168 of 1168 
-Inf: old 225  new 95 

== Asymmetry
flagged draws: max asym 3.25e-06  (case d-gp-hbypois )
draws by asym band and source:
               source
band             ad richardson
  [-Inf,1e-09)  493        436
  [1e-09,1e-06)  12        139
  [1e-06,0.001)   0         53
  [0.001, Inf)    0        206
  <NA>           35         41
smallest asym above 1e-3: 0.00181 
largest asym at or below 1e-3: 0.000151  ( d-gau1e5-sdzero )

== pars on flagged draws

                                d-alias-ri-reml sd_g__Intercept;sd_g2__Intercept 
                                                                              20 
                                            d-gp-hbypois sdgp(gpx2);lscale(gpx2) 
                                                                              20 
                                          d-gp-hsgp-sigz sdgp(gpx2);lscale(gpx2) 
                                                                              20 
                                   d-nl-pole-ownside a_(Intercept);b_(Intercept) 
                                                                              18 
                 d-nl-ridge-weakprior c0_(Intercept);a_(Intercept);k_(Intercept) 
                                                                              20 
n-skewn-three-bodies s1_(Intercept);s2_(Intercept);a1_(Intercept);a2_(Intercept) 
                                                                               5 
pars changed from old on flagged draws: 40 
loading margin: min named 0.707  max not named 0.0746 
JOIN2 DONE
```
<!-- END join2 -->

## Backlog lines

No filed item is closed by this lane. New items (for "## Filed in round
R1", "### From lane flat"):

- MEDIUM. **The flat test reads an exact alias at the first-order error
  of the stop.** The test file's own alias construction (two labels of
  one factor) under ML, data seeds 1 to 20, draw 0: missed on 7 of 20
  (ratio 1.26e-6 to 5.03e-6 and -1.59e-6 to -2.31e-6, max |gradient|
  5e-5 to 3.6e-4); REML is flagged on 20 of 20. All 7 misses are warned
  by the SE check ("the likelihood is flat along them"). Polishing seed
  1's stop (objective change 7.2e-11, max |gradient| 8.7e-6) moves its
  ratio from 2.175e-6 to -5.6e-8. A bilinear alias reads a ratio
  proportional to the stop's gradient (max |g| 0.824 to 8.1e-7: 2.3e-3
  to 1.3e-9). n-skewn-three-bodies over data seeds 107 to 126: 16 of 20.
  A gradient-aware tolerance or a reading at a polished point is a
  design change for main; raising the constant is not supported (ML
  seed 18 reads 5.03e-6). Evidence: review `dev/reviews/2026-12-09-flat.md`
  finding 1, `dev/flat-rev-probe2.log`, `dev/flat-rev-probe4.log`.
- LOW. **The flat test's Richardson Jacobian costs 8 Laplace gradients
  per outer parameter.** Poisson, n = 4000, `(1 | g)` with 200 levels,
  ML: 10 covariates (np 12) 0.65 s against frm()'s 1.02 s (0.64 times);
  40 covariates (np 42) 5.17 s against 1.86 s (2.78 times). The corpus
  controls (np at most 20) cost 1.321 times frm() summed, inside the
  round's bound, so wide random-effect designs are where it exceeds it.
  Evidence: review finding 7, `dev/flat-rev-probe.log`.

For main, not filed: design section 2.2's "on the user tape the Hessian
at the moved point is indefinite on d-slope-grbyz and d-slope-yz30" may
rest on the noise of the Richardson Jacobian (asymmetry 0.97 on
d-slope-grbyz at frm()'s point; section 3).

## Commit message

frmtmb: flat-direction test of the fit certificate

cert_flat_check(fit, hess = NULL) (R/cert-flat.R) reads the outer
Hessian at the reported point, scaled to unit diagonal, and calls the
fit flat when its smallest eigenvalue over its largest lies in
[-1e-6, 1e-6). The Hessian is the AD Hessian without random effects
(the one the SE check keeps) and the Richardson Jacobian of the AD
gradient with them. Where the asymmetry at unit diagonal is above 1e-3
the reading is not trusted and the test does not run: on the measured
draws the bound falls between 1.5e-4 and 1.8e-3, and only random-slope
Jacobians whose readings vary by orders of magnitude over ulp draws lie
far above it; one case reads a stable ratio at 1.9e-3, so some readings
above the bound are real. It names the outer parameters whose projection onto the
flat eigenvectors is above 0.1, by the name summary() prints for a gp()
hyperparameter and brms's name for another covariance parameter. It is
not yet called by frm(): the certificate calls it.

Measured on the fit corpus draws of the design's candidate tests (34
DEFECT cases x 20 ulp draws, 158 CONTROL and NOREPRO cases x 5, on
0.88.0 at bb39de74): it flags 77 of the 197 draws that are silently
wrong (d-alias-ri-reml, d-gp-hbypois, d-gp-hsgp-sigz,
d-nl-ridge-weakprior), 0 of 44 right DEFECT draws and 0 of 755 control
draws, and agrees with the design's probe on all 1415 fitted draws. The
asymmetry bound moves 206 draws to "not run", none flagged before and
none silently wrong (largest flagged asymmetry 3.25e-6; smallest above
the bound 1.8e-3). It names both aliased variances on d-alias-ri-reml
on 20 of 20 draws; the naming cut of 0.1 sits 1.34 above the largest
unnamed projection (0.0746) and 7.1 below the smallest named (0.707).
Its cost on the 151 controls, interleaved with a frm()/frm() timing
control (1.010), is 1.321 times frm() summed and 1.176 median.

An exact alias reads at the first-order error of the stop, not at
zero: the REML alias reads 4e-9, the same model under ML is missed on
7 of 20 data seeds (ratio up to 5.03e-6, all warned by the SE check).
The threshold stays at the design's 1e-6.

The SE check's own Hessian was measured in its place (hess =) and not
adopted: it saves about 0.32 of frm() summed on controls, but its
one-step differences read the aliased variances at 1.2e-7 against
Richardson's 4.3e-9 (margin 8.5 to the threshold instead of 230), and
the cost with the test's own Hessian is inside the bound.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
