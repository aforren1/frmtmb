# startchk findings (round R2)

Status: the user's starts_disagree text, N1 and N2 done on install17
(section "The user's starts_disagree decision"). Before: re-review
punch list (R1 to R6), fit_20 and the starts_disagree
counts done on install16 (sections "Re-review punch list", "habit
fit_20", "starts_disagree counts"); R CMD check 2 NOTEs, tests 0 fail,
0 warn; join-m8 differs from join-m7 in one row. Before: review punch
list done (see "Review punch list"); drive10 reran the vignette cost
and R CMD check on install15: 2 NOTEs, tests 0 fail, 0 warn. Before the review: the user kept 16 starts (no early stop; "Decision" in
Cost); the cost is documented under `starts` and in NEWS. drive8
(19:36:03 to 22:15:02, dev/startchk-out/drive8.log, install14):
test-cert-starts.R pass 176, 0 fail, 0 warn; R CMD check 2 NOTEs (ps
example 10.48 s, V8), tests FAIL 0, WARN 0, SKIP 289, PASS 34123;
COSTMED 0 and the new cost text in the tarball's frmtmb_control.Rd.
No process left running. drive7 (15:40:15 to 19:21:36, log
dev/startchk-out/drive7.log). Causes A to E,
main's B2 rule change, the no-maximum rule (without gp_white and
nl_pole_refused), the refused gap in route B, the refit template's
mark and each start's end in the evidence are in (install13).
join-m6: right 78, at the maximum 100, silent 16, 0 worse; against
join-m5 only d-nl-pole-reslope's collision warning is gone. R CMD
check on install13: 2 NOTEs (ps example 10.22 s, V8), tests 0 fail,
0 warn; COSTMED 0 in the tarball. The exact levers are in "Levers,
exact" (Cost); none is implemented, the default stays 16.
History: drive4 ran install11 and the vignette cost, then was stopped at
11:17 during its [JOIN] (join-m4, which ran on). drive5 was stopped at
11:53: cost2's lines went into knitr's output, and join-m4 showed the
no-maximum rule skipping 8 draws. dev/startchk-drive6.sh (started
12:21:26, bash PID 856187, log dev/startchk-out/drive6.log) ran cost2
on case-studies and habit (cost2-*.checks), levers.R on join-m5
(levers-m5.log), R CMD check (check4.log,
dev/startchk-check/frmtmb/check.log, the COSTMED line), OpenBLAS
(tests4/openblas-*.log), files (tests/files4.log) and sessions
(tests/session4.log); its R CMD check did not run (a stray Rplots.pdf),
so drive7 ran it.

## Design corrections

Step 0 rechecked Appendix B on rellib-r31 (RTMB 3.0). Script:
`dev/startchk-s0.R`; summary `dev/startchk-out/s0-sum.log`.

- 51 of 55 draws moved, the same draws as Appendix B.
- The "indefinite Hessian" reading of sections 2.2 and 8 is noise, not
  a saddle, on every case but two:
  - d-slope-grbyz: Richardson asymmetry 0.71 to 0.85; ratio -0.96 to
    -0.99 (-Inf on one draw); finite-difference value Hessian ratio
    0.058; the line test rises on both sides (0.0036 to 0.011).
  - d-slope-yz30: asymmetry 0.92 to 0.98; ratio -0.99 to -0.88; value
    Hessian ratio 0.16; line test rises on both sides (0.0033 to
    0.0035).
  - On these two the AD Hessian of the gradient is asymmetric; the
    value Hessian is positive definite. The point is a minimum along
    the line; the fit is short, not at a saddle.
  - Every other case has asymmetry at most 1.4e-5. The gp flat cases
    (d-gp-hbypois, d-gp-hsgp-sigz) are flat to about 1e-8 and 1e-10.
- Route B on rellib-r31: certified 22, edge 20, short 5 (ald), error 4
  (d-nl-ridge-weakprior; a harness double start, not a package error).
- Correction: sections 2.2 and 8 must say "short", not "indefinite";
  the indefinite sign comes from the asymmetric AD Hessian on two slope
  cases. The design file is not edited.

## Changes so far

Package (core):
- `R/cert-starts.R` (new): the start check, route B, held conditions,
  admissible region reading.
- `R/cert.R`: tiers read from declarations (`cert_family_tier`,
  `cert_block_tier`); cens()/trunc() move T1 to T2; reasons
  starts_moved (moved, message), starts_refit and starts_disagree
  (short, warning); scope "searched"; evidence `starts`; print line.
- `R/families.R`: `frmtmb_family(tier =, admissible =)`;
  `family_tiers`, `family_t1_links`; `ald_admissible` (scale floor
  1e-8 times the median scale, declared, not measured).
- `R/covstruct.R`, `R/covstruct-seam.R`: gp and hsgp are T3;
  `frmtmb_register_covstruct(tier =, admissible =)`.
- `R/fit.R`: the tier gate before the fit; held conditions; route B.
- `vignettes/diagnostics.Rmd`: steps 4 and 7.
- `R/structure.R` (?frmtmb-extension-api): a family without `tier =`
  reads U.
- `man/frmtmb_family.Rd`, `man/frmtmb_register_covstruct.Rd`
  (roxygen).

Outside the lane's area:
- `extensions/frmtmb.survival/R/cox-family.R`,
  `extensions/frmtmb.survival/R/royston-parmar.R`: `tier = "T2"`.
  Survival then needs frmtmb >= 0.90.0 (DESCRIPTION not yet changed).
- `R/ald-fixed.R`: `ald_cert$nomax`, set where the search reads the
  likelihood still rising toward a limit (the no-maximum rule).
- `NEWS.md`, `vignettes/diagnostics.Rmd`, the docs in `R/fit.R` and
  `R/cert.R` (and their Rd files).
- Tests (the pins of cause C and the census exemptions):
  test-ald-fixed, test-autoscale, test-bcm-mpt, test-brms-layout,
  test-cert-flat,
  test-conditions-census, test-diagnostics-ux, test-families-quantile,
  test-fit-restart, test-gp-ar-start, test-gp-kernels, test-gp-profile,
  test-gp-start, test-latres-newrow,
  test-mo-coding, test-nl-family, test-nl-start, test-nl-starts-control,
  test-quadrature-defects, test-review-v29, test-se-check, test-se-conv,
  test-se-flags, test-se-lost-re-predict, test-slope-center.

## r2cases cases copied (read-only source)

29 cases from frmtmb-wt-r2cases/dev/fitcorpus (cases/<id>.R, data/refs/<id>.*,
their rows of data/references.tsv) into dev/startchk-corpus. The harness of
r2cases differs from fitcorpus only in fc_setup (same as this copy).
refs table before the append: data/references.tsv.pre-r2cases.
`dev/startchk-smoothsd.R` is r2cases' script with corpus paths changed.
`dev/startchk-drive2.sh` (not started) runs them: new controls draw 0 both
libraries; the R2 item cases 20 draws both; smooth_sd_refit on and off;
d-sn-nest-limit 5 draws; d-alias-ri-reml and n-alias-ri-ml8 with
frmtmb_control(starts = 16), 20 draws, this build (dev/startchk-run-fs.R,
opt-in evidence; closes nothing).

NEWS drafted (core and survival), cost text pending. man pages of
frm, frmtmb_control and frmtmb-certificate need roxygen again.

## smooth_sd_refit

Kept. The design asked to retire the path if its design cases are at
the maximum with it off; the answer is no. r2cases measured it on
rellib-r31 (reported by main): with the path on, CORRECT-QUIET on 100 of
100 draws; off, SHORT-SILENT on 100 of 100, gaps 0.53, 0.14, 0.59, 0.11
and 0.092, the same on every draw. The five c-ssr cases are T2, so the
default start check does not run on them. This build: drive2 step C
(dev/startchk-out/ssr/onoff.tsv), to run; it confirms nothing changes.

## Observations so far

- Tier of ordinal, categorical and multinomial fits (certlow's finding,
  relayed by main). dev/startchk-out/probe3-base.log: rellib-r31 reads
  T2 at 12 of the T1 pairs (cumulative, sratio, cratio at logit, probit,
  cloglog; acat at logit; categorical and multinomial at logit).
  Two causes: an ordinal family keeps mu's link as the identity and its
  real link in `ord_link`; categorical and multinomial keep identity
  links, and their linear predictors (muB, muC) read as distributional
  submodels. Fixed by family_mu_link_name() and by reading the family's
  primary dpars in cert_tier(). dev/startchk-out/probe3-new2.log:
  mismatches 0. This fix covers lane certlow's report that a
  cumulative fit read its link as the identity. Core ordinal mixtures read U, so the start check does
  not run on them.
- First build's [JOIN] (dev/startchk-out/score.log): right 74, at the
  maximum 95, silent 16, controls 151 of 151 quiet, REF-BEATEN 0; one
  draw worse than rellib-r31, n-nl-linbody-y1e6 k0, CORRECT-QUIET to
  CORRECT-WARNED (starts_disagree, reach 1). Main: silent 16 accepted
  as the design's 15 plus d-cs-slope-corlim k2, which the RTMB 3.0
  library makes silent (lane base3) and which the check does not touch;
  the target was set on the old library, and on rellib-r31 the same rule
  reads 16. Main did not accept the n-nl-linbody-y1e6 warning.
- n-nl-linbody-y1e6: the box of plus or minus 2 in raw coordinates held
  every start 1387 below the fit (dev/startchk-out/probe4-lin.log, raw);
  with the box in each parameter's par_units and the runs made by the
  fit's own runner (optimize_obj(), nlminb in par_units) all 16 starts
  reach the fit (same log, units). par_units, not the SE: it is what the
  fit's own optimizer steps in, it exists on a short fit, and it does not
  depend on the point the check is judging.
- d-cum6-centered-se cost (dev/startchk-out/probe4-cum6.log): the fit
  runs 2 iterations and 8 evaluations from its start; a start from the
  box runs 12 to 548 iterations, and an evaluation costs about 20 to 30 ms far
  from the fit against 1 ms at it (the inner Laplace problem). 7 of 16
  starts stop with false convergence 0.029 to 0.034 above the fit after
  109 to 217 iterations, and one runs to the 1000-evaluation limit (29 s).
  par_units are all 1 here, so the units change does not move it. The
  evaluation cap is set from the traces of the uncapped run.

- The units change, measured (dev/startchk-out/score-m-vs-new.log, the
  [JOIN] arm join-m against the first build): with the box in par_units
  and the runs scaled, n-nl-linbody-y1e6 is quiet, but 10 draws lost:
  d-gp-by-step k0 to k4 (CORRECT-QUIET to SHORT-SILENT), d-nl-hill3-
  probe-hole19 k0 and k3 (to SHORT-WARNED, a lower move), and
  d-nl-ridge-weakprior k1 to k3 (refit lost, gain Inf: the fit's value
  read NaN after runs that left the inner modes where they failed).
  dev/startchk-out/probe5-c.log and probe5-d.log separate the parts on
  draw 0: the par_units of gp-by-step (0.125) and hill3 (0.0078) shrink
  the box, and the starts that found the higher maximum fall outside it.
  A box of 2 * max(1, par_units) with the scaled runs ("mrun") keeps 3
  moves on gp-by-step, the 33.47 move on hill3 and 16 reaches on
  linbody, and changes no other probed case. The build now uses it, and
  restores the fit's state before every run and before the values are
  read.
- A mixture() read T2 on rellib-r31 and on the first two builds, and T3
  with a random slope: the family is named "mixture(cumulative,
  cumulative)", and the table keyed "mixture". d-mix-cum-reslope (a
  DEFECT, UNSCORED on both libraries) ran the start check in join-new
  and join-m, against main's rule that no check runs on U. Fixed:
  cert_family_tier() reads a family with a `mix` slot as U; a test pins
  it with a random slope.
- The cap, from join-m's traces (dev/startchk-out/cap-m.log): over 2816
  starts, the first evaluation within 1e-3 of the fit is at most 360. A
  cap of 400 evaluations cuts 192 starts and loses no reaching start; it
  leaves 1618 of the 1834 seconds in starts. The time is in three cases
  whose evaluations are slow away from the fit (d-gau1e5-sdzero, 100000
  rows; d-cum6-centered-se; d-mix-cum-reslope, now U), not in long
  runs. To be read again on join-m2.

- join-m2, the build with all three fixes (dev/startchk-out/score-m2.log):
  right 79, at the maximum 100, silent 16, controls 151 of 151 quiet,
  REF-BEATEN 0, ERROR 0; 0 draws worse than rellib-r31;
  n-nl-linbody-y1e6 CORRECT-QUIET. Against the first build
  (score-m2-vs-new.log) every reached draw stays right; d-nl-hill3-probe-
  hole19 k0 and k3 go from CORRECT-QUIET to CORRECT-WARNED (the same
  move, gain 33.47, now with reach 1). No code has changed since but
  comments and the cap's reason, so join-m2 is the final [JOIN] arm.
- The cap (dev/startchk-out/cap-m2.log): 2736 starts; the first
  evaluation within 1e-3 of the fit is at most 427 (d-nl-ridge-
  weakprior k2). A cap of 400 loses 2 reaching starts on 2 draws; 500
  loses none and saves 7 percent of the time in starts. Main's decision:
  keep 1000, 2.3 times the latest first reach; the margin of 1.17 at 500
  buys too little on data the corpus does not hold.
- The cost base (dev/startchk-out/tbase.log): this build with the check
  off against rellib-r31, side by side in two rounds: gated summed
  1.008, median 0.993; controls summed 1.002, median 0.992. So the
  a/b/c timing's base (the check off) is rellib-r31's time.
- Per fit (dev/startchk-out/budget-m2.log, medians over draws): the
  largest ratio is d-cum6-centered-se, 30.1 (2.57 s to 80.5 s); the
  largest added time is d-gau1e5-sdzero, 133.9 s on 100000 rows (85.0 s
  on rellib-r31). Over 63 gated cases the ratio has median 1.73 and 90th
  percentile 7.62.
- A budget tied to the fit's time (stop launching starts once they have
  spent c times the fit's own time): c = 50 loses nothing and cuts
  nothing; c = 20 loses a reaching start on 2 moved draws; c = 2 on 30;
  no c at or above 2 lowers the largest added time (150.4 s). Main's
  decision: no budget. A time budget makes the verdict depend on the
  machine, and every c that cuts the expensive cases loses moves.
  ?frmtmb_control names the two kinds of model where the cost is
  largest, and starts = 0.
- test-cert-starts.R, first runs: the custom family built in the tests
  read as frmtmb's own (the tests run in the namespace), the density
  used stats::dnorm on taped values, and the starts = 1 case reached the
  fit (reach 2). Fixed: the family is built off the namespace, the
  density is RTMB::dnorm, and the starts = 1 case starts in the lower
  basin (b = 3), where the one start moves and no second point confirms
  it (dev/startchk-out/probe6.log: 21 of 21 draws moved, reach 1,
  short). dev/startchk-out/tests/cert-starts-3.log: pass 132, fail 0,
  with NOT_CRAN; the file takes 3.9 s.

## Fixes after drive3 (main's decisions on causes A to E)

Build: install10 (dev/startchk-out/install10.log). Every probe log
prints RTMB 3.0. Each test file below was rerun alone with
dev/startchk-probe13.R, which prints one STARTCHK line per check (the
first fit's and the reported fit's log-likelihood, the evidence and the
records). Logs: dev/startchk-out/probe13-*.log and
dev/startchk-out/p13/*.log.

### A. The starts run on the centered tape

- Before (probe9.log): two_slopes seed 2; the fit at 474.5582; all 16
  starts end 42 to 55 below it on both tapes; reach 1; the check warns.
- Change (R/cert-starts.R): on a model with a centered tape, no prior
  and no finite bound, the starts run on `centered_tape()$obj` from a
  cold start made on the autoscaled frame (`autoscale_frame()`), with
  units 1. A higher end maps back through `raw_tpl()`. The user's
  bounds keep the user's tape.
- The first try mapped the user's cold start to the centered tape. That
  start put a slope's log sd at 1371, and every start from it ended 9.5
  to 10.2 below the fit (probe10.log). The cold start is now made on the
  autoscaled frame.
- After (probe10b.log): two_slopes reach 16; the nested, grby2, grby7
  and fac2 cases reach 17; none warns. probe11.log: the centered cold
  start with plain nlminb reaches the fit exactly.
- Test: "a centered fit's starts run where the fit was found"
  (test-cert-starts.R): no warning, tape "centered", no move, reach of
  at least 2, certified, and logLik equal to the standardized twin's
  within 1e-8 relative.

### B. Change to the design's B2 agreement rule

The rule was: fewer than two of the fit and the k ends at the highest
point warns starts_disagree. It is now: starts_disagree warns only where
an end is higher than the fit by more than the agreement tolerance
(1e-3) and no other point reaches it. Starts that all end below the fit
say nothing. `fit$cert$evidence$starts` keeps `reach`, `agree`, the
fit's value (`value`) and the ends' values (`values`).

Evidence (for main to mark dev/design-certification.md):

- Reach 1 caught nothing on the corpus. dev/startchk-out/score3.log
  (join-m2, the old rule): 29 draws had agree FALSE without a move. None
  changed outcome against rellib-r31; all 29 were already warned or
  unscored there, and none was silent on rellib-r31.
- It warns on correct fits in the suite. drive3: 151 escaped warnings
  in the frmtmb suite, from the ALD scale models, nonlinear pole fits,
  gp() fits, brms-layout and the centered fits of cause A.
- Recount after the change (score3-m3.log, join-m3, build with A and B):
  right 79, at the maximum 100, silent 16 (join-m2 16, rellib-r31 41),
  controls 151 of 151 quiet, REF-BEATEN 0, ERROR 0, no draw worse.
  Outcomes changed against join-m2: 0. The check ran on 171 draws,
  moved 75; agree FALSE 38; agree FALSE without a move 12 (29 in
  join-m2), which now say nothing: d-slope-prior k0 to k4 stay
  SHORT-WARNED (by their own verdicts), and 7 are UNSCORED.
- Test: "starts that all end below the fit say nothing against it"
  (mocked check: reach 1, no move; no condition, level certified, the
  values kept).

### C. Fixtures, by class

Class 1 (pin): the test's subject is a short stop, or a fit used only
for its frame, which the check now moves. Each pin is `starts = 0` with
a comment that says why.
Class 2 (pin and file): the move shows a defect outside this lane's
area. The fixture is pinned with a comment, and the defect is a backlog
line.
Class 3 (rule): the no-maximum rule below, not a pin.

| File | Class | What moves |
|---|---|---|
| test-se-conv.R | 1 | curved-valley fits r |
| test-se-check.R | 1 | the `short` fit |
| test-se-flags.R | 1 | the flat sd fit |
| test-diagnostics-ux.R | 1 | three flat_peak fixtures |
| test-mo-coding.R | 1 | the `short` gap fit |
| test-nl-family.R | 1 | "point no restart leaves", both fits (the given-start one moves 41.8, reach 6); fit_msgs(starts =) |
| test-ald-fixed.R | 1 and 3 | "a stop the proof does not cover"; the no-maximum fits (rule) |
| test-quadrature-defects.R | 1 | f1, whose escape record is the subject |
| test-review-v29.R | 1 | the theta = 2000 start |
| test-autoscale.R | 1 | best_of k == 1; the correlation run out at a short stop |
| test-nl-start.R | 1 | a given start; `off`; the refit that did not settle |
| test-nl-starts-control.R | 1 | given-start on and off; sign-probe off |
| test-gp-profile.R | 1 | `off` |
| test-families-quantile.R | 1 | smoothing 0.25 fits and f |
| test-slope-center.R | 1 | the `short` control (iter.max 8): the check reaches 5.55 higher, reach 14 |
| test-gp-ar-start.R | 1 | setup() reads only the frame; 3 fits move 0.19 to 502 |
| test-gp-kernels.R | 1 | one kernel's fit moves 0.025, reach 1 |
| test-bcm-mpt.R | 1 | the false-convergence MPT fit moves 0.53, to another code 1 stop (reach 1) |
| test-gp-start.R | 1 | "a second reading of the body keeps only a regular maximum": both student() fits move 3.2 and 3.5, to code 1 stops |
| test-latres-newrow.R | 1 | seed 7332's gp() + ar() fit moves 0.15 (reach 3), where the Est.Error ratio is 0.87 against the test's 0.9 |
| test-fit-restart.R | 1 and 3 | every `nl_starts = FALSE` reference (16) and 4 short-stop fixtures; the pole wall, refused gap and ridge fits (rule) |
| test-cert-flat.R | 2 | ys fits: 14 of 16 starts end 0.154 higher, where ys's fields reach the white limit too |
| test-brms-layout.R | 2 | skew normal fa and fs: 6.58 higher, alpha runs out, false convergence |
| test-se-lost-re-predict.R | 2 | autoscale = FALSE alias fits: 15.7 (seed 1) and 41.1 (seed 2) below the maximum, reach 16; there the one-term SE reads finite |
| test-fit-restart.R, "a hole fit is kept where the data place its pole loosely" | 2 | from the hole fit and from `off`, the check reaches -127.6529, 0.29 above the hole fit, outside the hole (reach 1 each) |
| test-se-conv.R, "a stop at a correlation's limit is measured as the maximum" | 2 | brms example 1 (student, mo(), s(), arma): the check reaches 0.40 above the held boundary fit, code 1 with a large gradient, reach 1 |
| frmtmb.sample test-mo-simplex-draws.R, "as_tmbstan() leaves a MAP fit's priored simplex out" | 2 | the MAP fit of ls ~ mo(income) under dirichlet(c(2, 2, 2)): certified at code 0, the check reaches a mode 0.50 higher (reach 1) and warns (probe19-i12.log) |

test-gp-start's moves (main asked; probe15.log, the file under a
location reporter, 28 moves on install11):

- 25 of 28 are fits with a user `start =`: the reference helpers
  gs_best() and gs_ll() fit from a grid of theta starts (sdgp 0.3 to 3,
  length scale 0.15 to 5), in "what the marginal's gate refuses reaches
  the maximum all the same" (14), "a link-scale response starts where
  its working response reads" (3), "the body start reads every
  coefficient, in one step" (7) and "the body is linearized again only
  for its field" (1). From a long length scale start, the
  first fit stops at code 0 with no record, length scale 3.6 to 10.9.
  The check reaches 17.3 to 176.0 higher (reach 5 to 10). The refit
  reaches the gain read in each case (reported minus first equals the
  gain), ends at code 0, and has no record but starts_moved. Its length
  scale is 0.57 to 0.93 and its sdgp 0.15 to 5.2: inside the parameter
  space, and not at the white limit (no gp_white or gp_basis record).
  They are real maxima. The fits under test (no start) pass their
  `logLik(fit) >= gs_best() - 1e-3` checks, so the default path reaches
  the maximum. On a user start with `starts = 0` (and on rellib-r31),
  such a fit stops quietly 17 to 176 short. Filed MEDIUM (main: a
  supported path).
- "a link-scale response", the student() row's default fit: the check
  moves it 4.65, from code 0 to code 1 with a large gradient, reach 1
  (code, gradient, starts_moved, starts_disagree). sdgp 6.90 to 4.59,
  length scale 0.99 to 0.92. Warned, not silent. Whether that point is a
  maximum is not probed (student nu is not in the probe's output).
- "the working response takes each family's edge" (frame only): a
  poisson fit moves 0.0021 from sdgp 1.8e-4 to 0.27 at length scale
  0.011, reach 1, with starts_disagree. "the warning at the nugget names
  it": 0.013, code 1 before and after, reach 10.

Logs: probe13-fr5.log (test-fit-restart, 0 failures, 0 warnings),
probe13-ald3.log, p13/b-test-slope-center.log,
p13/b-test-se-lost-re-predict.log, p13/b-test-brms-layout.log,
p13/b-test-gp-ar-start.log, p13/b-test-gp-kernels.log. These ran before
the pins in them; the reruns with the pins are drive4's files run.

### D. iter.max = 0

`cert_starts_count()` returns 0 under `optCtrl = list(iter.max = 0)`.
Test: "iter.max = 0 runs no start check" (no evidence, b stays at 3).

### E. A gain the refit does not reach

- probe12.log: test-quadrature-nested's skew normal over (1 | ga/gb)
  has its fit at -logLik 32.50258. The frozen rule read 4 ends 1.168 to
  1.176 higher, at alpha 8e6 to 5.9e7. Anchored at each end, the rule
  reads them 51 to 89 lower; Laplace reads them 41 to 77 lower.
- Change 1: a quadrature fit reads each end with the rule anchored there
  (`cert_quad_value_fn()`, the reading of rule_at() in the fit's own
  loop; tape "anchored").
- probe14.log: on that reading an end reads 12.73 higher, and the refit
  ends at 32.502574, the first fit's value. The 4 highest ends differ
  from the fit only in the ga:gb log sd (-6.6 to -9.4 against -8.83).
  The check's anchored reading puts them 12.73, 0.89, 0.03 and 0
  higher; the test's quad_nest_at() (the same rule without inner.control)
  reads them 125 to 165 lower on 11 x 15 or 31 x 41 nodes; the test's
  stats::integrate reference reads all 4 at the fit's value, to 4e-4.
  The single anchor misreads near a zero inner sd, either way.
- Change 2 (route B): the refit decides. A refit that ends above the
  first by more than 1e-3 is kept, and the message gives the gain the
  refit reached. A refit within 1e-3 of the first is "unreached": the
  first fit is reported with its held conditions, and neither
  starts_moved nor starts_disagree is raised. On tape "anchored", a
  refit that ends below is "unreached" too. Elsewhere it stays "lost"
  (short).
- After (p13/a-test-quadrature-nested.log): every skew normal check
  reads gain 12.73, refit "unreached", no records; the file has 0
  failures and 0 warnings. The bernoulli case reads reach 17.
- Test: "a gain the refit does not reach is not evidence" (mocked
  check; user tape with the refit at the first fit, anchored with the
  refit at the first fit and below it: no records, refit "unreached";
  user tape with the refit below: starts_refit and starts_disagree,
  "lost").

### The no-maximum rule (main's decision)

A fit whose own verdicts say it has no maximum runs no start check, and
its verdict stands. `cert_starts_nomax_reasons`:

- separation: "the likelihood rises without end and the maximum
  likelihood estimates do not exist" (separation_held is a different
  reason, and is not included);
- frechet_nu_edge: "the edge, not a maximum, stopped the fit";
- ordbeta_no_max: "The likelihood has no maximum in the cutpoints";
- prior_unbounded_local: "no maximum exists";
- nl_pole_wall: "the gap has a supremum and no maximum";
- nl_limit: the fit is "on a ridge that can run to a limit of the
  body", and "their standard errors describe no maximum";
- ald_local, only where the ALD's search read the likelihood still
  rising toward a limit: a new flag `ald_cert$nomax` in R/ald-fixed.R
  (the three "the likelihood has no maximum" texts set it).

Taken off after join-m4 (main's request: a reason whose skip turned a
draw from right to not right comes off). score3-m4.log against join-m3:
8 draws lost their check to the rule, and probe16.log reads their
reasons:

- gp_white (d-gp-hbypois k0 to k4, CORRECT-QUIET to SHORT-SILENT). The
  first fit has gp_basis and gp_white on one by-level block; in join-m3
  the check moved it 1.62 (reach 13) to the reference maximum. The
  verdict is that the likelihood is level along that block's length
  scale, not that the model has no maximum.
- nl_pole_refused (d-nl-pole-reslope k0, k2, k4, CORRECT-WARNED to
  SHORT-WARNED). The first fits (code 1, ll -26.99 or -567.10) carry it:
  the refused gap fit reached ll -21.17, -21.09 or -20.95 with an NaN
  SE. The case's reference (the exact marginal) is ll -9.81, which the
  check reached in join-m3 (gains 17.19, 557.29, 17.18; centered tape;
  reach 3). So a maximum exists above the refused gap.

No other draw of the [JOIN] lost its check to the rule (every draw with
evidence in join-m3 has evidence in join-m4 but these 8), so the other
reasons changed no outcome there. Their evidence is the suite: the
test-ald-fixed and test-fit-restart fits they hold
(probe13-ald3.log, probe13-fr5.log).

The refused gap in route B (main's decision, in place of the
nl_pole_refused skip): where the refit ends above the first fit in a gap
that a nonlinear body's poles leave and frm()'s own pole check refuses
it (the standard error of the gap's coefficient is not below the span of
the poles, nl_hole_se(), the test nl_pole_escape() applies),
`cert_starts_gap_refused()` returns the gap and the route reports the
first fit with its own records, refit "refused", no starts records.
Test: "a start that ends in a refused pole gap is not reported" (y = 1
for x > 2 on the band data, seed 2: a fit with `nl_starts = FALSE`, a
gap fit from b = -2 more than 1 higher, the mocked check returns the
gap point; refit "refused", the first fit, no records). test-cert-starts
172 passes, 0 warnings (p13/r2-test-cert-starts.log); test-fit-restart
326 passes, 0 failures, 0 warnings with starts on
(p13/r-test-fit-restart.log), including "a hole run that rises without
end is not kept". probe17.log: on that test's seeds 2, 3 and 4 the check
moves (gain 178.8, 193.4, 182.1; reach 2), the refit ends in b's gap
(-2.38, -1.66) or the like with an SE of 3.2e133 or NaN against a span
of about 3.96, and the refit is "refused". So the test passes through
the new rule, not because the check misses the gap.

Reported and not included:

- limit (a family's limiting case): its supremum is the limit model's
  maximum, which can be below another. test-fit-restart's student()
  band data: hole runs with the clear fit's boundary message at log nu's
  limit stopped 16.2 to 44.0 below the maximum.
- gev_xi_edge: one of its two texts says only that xi is within 1e-3 of
  the edge.
- quad_runoff: "may have no finite maximum".
- open_end_stop: "not shown to rise without bound".
- gp_white_short: a maximum exists; the fit stopped short of it.
- boundary, nlev_1, latres_dispersion: a maximum on the boundary exists.

Test: "a fit with no maximum runs no start check and keeps its verdict":
complete separation with starts = 16; a mocked check records whether it
ran. It did not run, the separation verdict is said, there is no
evidence$starts, and `cache$cert_starts_nomax` is "separation". The
same test reads the ALD flag and a boundary record. test-ald-fixed's
"a quantile that runs out to 0 or 1 has no maximum" and
test-fit-restart's pole-wall and ridge tests now pass
(probe13-ald3.log, probe13-fr5.log); its refused-gap test passes
through route B's "refused" (above).

### The [JOIN] on the final build (join-m5)

Build: install12 (no-maximum list without gp_white and
nl_pole_refused, the refused gap in route B). Driver:
dev/startchk-drive-m5.sh, 11:59:07 to 12:20:59, 363 rows.
score-m5.log: right 78, at the maximum in value 100, silent 16 (rellib-r31:
22, 44, 41); controls 151 of 151 quiet; REF-BEATEN 0; ERROR 0; 0 draws
worse than rellib-r31; 61 changed, not worse. The check ran on 171
draws, moved 74, refit kept 74, failed 0, lost 0; agree FALSE 38. No
draw's refit was "refused". Silent: d-cs-slope-corlim x1, d-gp-zby-step
x5, d-nl-cumpow-s22 x5, d-nl-hill-step x5.
score3-m5.log against join-m3: one outcome changed, d-nl-ridge-weakprior
k3 CORRECT-WARNED to SE-WRONG-WARNED (not moved, reach 11). Its first
fit is 0.0012 to 0.0020 short on the other draws, at the 1e-3 tolerance,
so whether an end counts as higher depends on rounding; no rule touches
it. d-nl-pole-reslope k0 to k4: CORRECT-WARNED, gap 1e-13 to 3e-11 to
the reference (-9.81), gains 17.19, 11.66, 557.29, 5.54, 17.18.
d-gp-hbypois k0 to k4: CORRECT-QUIET, gain 1.62, reach 13.
cap-m5.log: 2736 starts, evaluations median 47, 90th percentile 138,
max 1019, 32 at the 1000 limit; the latest first reach of the fit is
959 evaluations (d-nl-ridge-weakprior k3, the draw that flips; join-m3
had 427), so the cap of 1000 has a margin of 1.04 there. A cap of 400
loses 1 reaching start on 1 draw; 1000 loses none. These are the
per-start data the levers read.

### The [JOIN] with each start's end recorded (join-m6)

Build: install13 (join-m5's build plus each start's end value and
admissibility in `runs`, and the refit template's mark). Driver:
dev/startchk-drive-m6.sh, 18:39:23 to 19:00:27, 363 rows; all 199 logs
print RTMB 3.0. score-m6.log: right 78, at the maximum in value 100,
silent 16; controls 151 of 151 quiet; REF-BEATEN 0; ERROR 0. The check
ran on 171 draws, moved 74, kept 74; agree FALSE 38.

Against join-m5 (dev/startchk-m5m6.sh, m5m6.log: outcome, warning
classes, policy warning classes, message classes and level, draw by
draw): 363 rows, 5 differ, all d-nl-pole-reslope (k0 to k4). Each loses
one `frmtmb_warning`: the name-collision warning of route B's refit,
which install13 removes (`a / (x + b)` with `b ~ 1` and random effects
in `a`, so the template's `b` read as `start$b`). k0, k1, k2 and k4 go
from CORRECT-WARNED to CORRECT-QUIET; k3 stays CORRECT-WARNED by its
`frmtmb_cert_short`. The start evidence (every field of `starts_ev` but
the seconds) and the gap to the reference are identical on all 363
rows, so recording the ends changed nothing. cap-m6.log: 2736 starts,
32 at the 1000 limit, latest first reach 959, as in join-m5; 871.8 s in
starts (880.4 in join-m5; load).

## Cost (vignettes and examples, install11 to install13)

The numbers on install15, the final build, are under "Review punch
list", M3 (a). The analysis below holds on them; habit_hier's refit is
now irregular (M1), so its gain is the end's, not the refit's.

Script: dev/startchk-cost.R, run once with the check on (the default)
and once off (the default number of starts set to 0, what
`starts = 0` does). The two modes ran side by side (drive4, 10:45:51
to 11:15:36), so both carry the same load. Each vignette is knitted in
a copy of vignettes/ (chunks with eval = FALSE stay off); each example
runs from tools::Rd2ex() without \dontrun or \donttest, as R CMD
check's examples step. "checks" counts the fits that entered the start
check's route (a fit with a no-maximum verdict enters and returns at
once); "check s" is the time in it. Table: dev/startchk-out/cost-sum.log
(from cost-on.tsv and cost-off.tsv by dev/startchk-cost-sum.sh).

| Vignette | on (s) | off (s) | ratio | checks | check (s) | share |
|---|---|---|---|---|---|---|
| case-studies | 913.79 | 126.51 | 7.22 | 11 | 788.68 | 0.86 |
| habit | 801.84 | 162.81 | 4.93 | 119 | 651.85 | 0.81 |
| spectral | 14.34 | 4.69 | 3.06 | 4 | 10.35 | 0.72 |
| diagnostics | 7.19 | 6.61 | 1.09 | 3 | 0.90 | 0.13 |
| frmtmb | 1.88 | 1.19 | 1.58 | 5 | 1.01 | 0.54 |
| reinforcement-learning | 16.06 | 17.73 | 0.91 | 0 | 0 | 0 |
| compatibility | 1.58 | 1.81 | 0.87 | 0 | 0 | 0 |
| curve-inference | 1.81 | 1.97 | 0.92 | 0 | 0 | 0 |
| total (11 files) | 1758.7 | 323.6 | 5.44 | 142 | 1452.8 | 0.83 |

bayesian-cognitive-modeling, brms-migration and inputs evaluate no fit
(under 0.15 s either way).

Examples: 19 fits in 14 examples run the check. Summed, 24.0 s on and
14.3 s off (ratio 1.67); the check's share is 0.49. The `ps` example
takes 10.93 s on and 2.06 s off, 9.20 s of it in its one check, so R CMD
check's examples NOTE stays. Every other example is under 3 s either
way; the largest ratios are num_factor (0.44 s against 0.05 s) and
frmtmb-gp (0.77 s against 0.22 s).

Reading: the check makes the vignettes 5.4 times as long, nearly all
of it in case-studies (11 fits, 789 s) and habit (119 fits, 652 s). The
default is unchanged: measured first, then kept by the user's decision
("Decision" below the exact levers).

### Per fit (case-studies and habit)

Script: dev/startchk-cost2.R, on install12, the two vignettes side by
side (drive6, 12:21:26 to 12:36:05; those lines are now
cost2-<vignette>.checks-install12). The tables below are from that
run. drive7 reran it on install13 (to 19:16:02), with each start's end
value, vfit and admissibility added, for the exact levers: the same 11
and 119 checks, 0 and 33 moved; case-studies 761.3 s (ps() fit 623.1),
habit 776.6 s (habit_hier 716.5 against 637.0; load). Each start check
is one line in
dev/startchk-out/cost2-<vignette>.checks: the route's seconds, k, tier,
moved, gain, reach, refit, the seconds of the starts, the reading and
the refit, and per start its evaluations, first reach and seconds.
Summaries: cost2-<vignette>.sum (dev/startchk-cost2-sum.sh). Knitting
took 877.9 s (case-studies) and 836.6 s (habit). Every check is T3,
k 16; no fit was skipped by the no-maximum rule; no start reached the
1000-evaluation cap.

case-studies, all 11 checks (none moved; every check reach 17, so all 16
starts end at the fit):

| s | starts s | read s | evals max | model |
|---|---|---|---|---|
| 634.69 | 634.27 | 0.42 | 115 | `hgt ~ int + exp(amp) * ps(age + shift, k = 15)`, nl, (1 \| id) in int and shift |
| 47.47 | 47.34 | 0.13 | 43 | von Mises `angle ~ s(hour, bs = "cc")`, kappa ~ s(hour, bs = "cc") |
| 45.88 | 45.52 | 0.36 | 129 | `value ~ 0 + trait + (0 + trait \| gr(id, cov = A))`, sigma ~ 0 + trait |
| 34.52 | 34.17 | 0.35 | 79 | the same with cov = I |
| 0.78 | 0.77 | 0.01 | 66 | `y ~ s(t) + s(t, by = x) + (1 + t \| subject)` |
| 0.39 | 0.38 | 0.01 | 67 | mvbf mass, tarsus, (1 \| p \| nest), rescor |
| 0.36 | 0.36 | 0.00 | 169 | the same without rescor |
| 0.05 | 0.05 | 0.00 | 162 | `ls ~ mo(income) * z` |
| 0.05 | 0.05 | 0.00 | 74 | `ls ~ mo(income) + z` |
| 0.03 | 0.03 | 0.00 | 27 | `angle ~ 1` |
| 0.03 | 0.03 | 0.00 | 78 | `rt ~ x` |

Total 764.2 s: starts 763.0, read 1.3, refit 0. The four checks over
10 s hold 762.6 s; the ps() fit alone 634.7 s (0.83).

habit, 119 checks: 637.01 s in one (habit_hier, the vignette's
hierarchical fit from `start = start_habit`), 50.8 s in the other 118.

| group | checks | s | moved | gain (min, median, max) |
|---|---|---|---|---|
| habit_hier | 1 | 637.01 (starts 613.01, read 4.22, refit 19.11) | 1, reach 1 | 5.272 |
| habit_model (per participant, `start = start_habit`) | 60 | | 24 | 0.0032, 1.06, 17.24 |
| nohabit_model (per participant, `start = start_nohabit`) | 58 | | 8 | 0.076, 0.64, 8.93 |
| the 118 | 118 | 50.8 (the slowest 1.87; 26 between 1 and 10 s, 92 under 1 s) | 32 | |

Total 687.8 s: starts 633.6 (169.3 in starts that reach the fit, 464.2
in starts that never do), read 4.4, refit 38.5, rest 11.3.

What dominates: a few fits, not many. Two checks, the ps() growth
curve (634.7 s) and habit_hier (637.0 s), are 1271.7 of the 1452.0 s
(0.88) of the check in both vignettes. Their starts are not long: at
most 115 and 196 evaluations (mean 98 and 102), none at the cap. Each
evaluation is slow: 634.27 s over 1574 evaluations (0.40 s) and 613.01 s
over 1633 (0.38 s). Refits are small: 0 in case-studies, 38.5 s in
habit (19.1 of it habit_hier's). So the time is 16 starts times about
100 evaluations of an expensive objective. The 118 per-participant
habit checks average 0.43 s.

Not a cost finding, for main: the habit vignette's results change. 23
of the loop's 58 per-participant habit fits and 8 of its 58 no-habit
fits from the vignette's own starts are moved 0.003 to 17.24 (31 in
all; of the 60 habit_model checks, fit_one repeats the loop's first
participant and pooled_20 is not moved), so the per-subject
`dAIC` table and its group means change. habit_hier moves 5.27 with
reach 1, so it warns starts_disagree (the vignette suppresses
warnings). On rellib-r31, and with `starts = 0`, 24 of the 31 moved
per-participant fits and fit_20 stop quietly short (probe18.log).
Backlog line below.

### Levers, exact (nothing implemented)

Main asked for each lever exactly, from each start's end value. Method:

- join-m6 records, per start and in start order, its end value (in the
  check's own coordinates) and whether the end is admissible.
  dev/startchk-levers2.R reads the check that the first L starts give,
  as cert_start_check() reads it: moved, the best end, and agree.
- A lever is a rule for L. "k = 4, 8, 12" run the first 4, 8 or 12
  starts. "stop after m reach" stops after the m-th start whose end
  reaches the fit (admissible, at or below the fit's value plus 1e-3).
  "first m all reach" stops after m starts when all m reach, else runs
  all 16. The starts are counted in their real order.
- A draw whose check reads the same on the prefix (not moved, or moved
  to the same best end with the same agree) keeps its join-m6 outcome.
  Each start runs from the fit's own state, so a prefix of the 16 is
  the check with k = L (the first L of the 16 points are the points of
  k = L). Every other draw (346 rows over the 8 levers) was refitted
  with only its first L starts (dev/startchk-levers2-replay.sh,
  FC_PREFIX in dev/startchk-corpus/run.R; dev/startchk-out/lev/).
- Check of the method (dev/startchk-levers2-verify.R,
  levers2-verify.log): on all 346 replayed rows the replay's moved and
  reach equal what the prefix of the join-m6 record predicts. 0
  mismatches.
- Scored against join-m5 (levers2-score.log), on the [JOIN] sample
  (DEFECT k 0 to 4, CONTROL k0, NOREPRO k0). "worse" is the
  dev/startchk-score.R rule: right lost, at the maximum lost, silent
  gained, quiet-right lost, or REF-BEATEN or ERROR gained.
- Seconds saved are the seconds of the starts the lever skips. [JOIN]:
  871.8 s in starts over 171 checks (cap-m6.log; d-gau1e5-sdzero holds
  640.4 s of them). Vignettes: cost2 rerun on install13 with each
  start's end (cost2-<vignette>.checks-install13; case-studies 760.0 s in starts
  over 11 checks, habit 716.2 s over 119; levers2-vig.log).

16 starts as shipped (join-m5 and join-m6): right 78, at max 100,
silent 16, controls quiet 151 of 151.

| lever | right | at max | silent | controls quiet | worse | [JOIN] saved (s of 871.8) | case-studies saved (s of 760.0) | habit saved (s of 716.2) | habit moved checks lost (of 33) |
|---|---|---|---|---|---|---|---|---|---|
| k = 4 | 49 | 73 | 26 | 151 | 34 | 660.4 | 571.6 | 507.3 | 5 (habit_hier one) |
| k = 8 | 65 | 87 | 21 | 151 | 13 | 442.3 | 352.3 | 354.8 | 3 |
| k = 12 | 72 | 94 | 21 | 151 | 11 | 214.6 | 177.0 | 111.5 | 0 |
| stop after 2 reach | 47 | 72 | 31 | 151 | 41 | 681.1 | 672.1 | 247.2 | 3 |
| stop after 3 reach | 53 | 77 | 26 | 151 | 25 | 625.5 | 620.1 | 56.3 | 2 |
| stop after 4 reach | 60 | 82 | 21 | 151 | 18 | 536.6 | 571.6 | 15.5 | 2 |
| first 2 all reach | 55 | 79 | 26 | 151 | 33 | 652.2 | 672.1 | 15.7 | 2 |
| first 4 all reach | 67 | 89 | 21 | 151 | 11 | 73.7 | 571.6 | 11.8 | 2 |

Controls stay 151 of 151 quiet under every lever. No replay is missing.

The draws each lever makes worse (levers2-score.log):

| case (draws) | 16 starts | made worse by |
|---|---|---|
| d-gp-byiso-step (5) | CORRECT-WARNED | k 4, 8, 12; stop after 2, 3 reach: SHORT-SILENT |
| d-gp-by-step (5) | CORRECT-QUIET | k 4; stop after 2, 3, 4 reach; first 2, 4 all reach: SHORT-SILENT |
| d-gp-hsgp-sigz (5) | CORRECT-WARNED | stop after 2 reach; first 2 all reach: SHORT-SILENT |
| d-nl-pole-ownside (5) | CORRECT-QUIET | every lever: SHORT-WARNED (k = 12: CORRECT-WARNED) |
| d-ald-qz-sigz (5) | CORRECT-WARNED | k 4; stop after 2, 3, 4 reach; first 2 all reach: SHORT-WARNED |
| d-slope-corclamp-short (5) | CORRECT-QUIET | k 4; stop after 2 reach; first 2 all reach: CORRECT-WARNED |
| d-slope-yz30 (5) | CORRECT-QUIET | stop after 2 reach; first 2 all reach: CORRECT-WARNED |
| d-nl-pole-reslope (1 to 5) | CORRECT-WARNED | k 4 (5); k 8, 12 (k3); stop after m reach, first m all reach (k2): SHORT-WARNED |
| d-nl-hill3-probe-hole19 (2) | CORRECT-WARNED | k 4, 8; stop after 2, 3, 4 reach: SHORT-WARNED |
| d-nl-ridge-weakprior (2 or 3) | CORRECT-WARNED | k 4; stop after 2, 3 reach; first 2 all reach: SE-WRONG-WARNED |

Habit, the other changes (levers2-vig.log; a move kept to the same
value by another start is not counted): k = 4 moves 3 checks to a lower
end and takes agree from 3; k = 8 takes agree from 3; k = 12 from 2;
stop after 2 reach: 3 lower, 5 agree; stop after 3: 3, 3; stop after 4:
2, 2; first 2 all reach: 2, 5; first 4 all reach: 2, 0. case-studies:
no check changes under any lever (none moved; all 16 starts reach the
fit on every check).

Reading:

- Every lever costs right draws on the [JOIN]. The least, 11 worse,
  are k = 12 (right 72, silent 21, 214.6 s saved on the [JOIN], 288.5 s
  in the two vignettes) and "first 4 all reach" (right 67, silent 21,
  73.7 s on the [JOIN], 583.4 s in the vignettes). Both make
  d-gp-byiso-step or d-gp-by-step silent (5 draws).
- The draws a lever loses are moves found by a late start: the start
  that ends higher is after the stop. d-nl-pole-ownside is lost by
  every lever, d-gp-by-step by every early stop.
- "stop after m reach" saves the most where all starts agree
  (case-studies' ps() fit: 672.1 of 760.0 s for m = 2), and the least
  where few starts reach (habit_hier's first reaching start is the 7th:
  247.2 s for m = 2, 15.5 s for m = 4). On the [JOIN] it loses 18 to 41
  draws.
- "first m all reach" is a gate on agreement among the first starts.
  m = 4 saves case-studies' 571.6 s, but on habit and the [JOIN] the
  first 4 rarely all reach (11.8 s, 73.7 s), and it still loses
  d-gp-by-step and d-nl-pole-ownside.
- Vignette time is the two slow fits. case-studies' ps() fit
  (623.1 s in this run) has all 16 starts at the fit, so any lever
  saves there without a change. habit_hier (716.5 s) is moved by its
  7th start: k = 4 loses that move; the other levers keep it and save
  at most 247.2 s of habit.

### Decision (the user, through main): keep 16 starts

The default stays at 16 starts on T3, and no early-stop lever is
implemented. Why:

- Every lever in the table loses right draws on the [JOIN]: the least,
  k = 12 and "first 4 all reach", make 11 draws worse each and 5 more
  silent (silent 21 against 16). The moves they lose are found by one
  of the last starts.
- The habit vignette MEDIUM (backlog) is the evidence that what a lever
  would lose is silent-wrong on a supported path: 24 of the 31 moved
  per-participant first fits stop quietly at code 0 (probe18.log), so
  without the check, or with too few starts, nothing tells the user.

The cost is documented in plain terms instead (`starts` in
frmtmb_control's docs, R/fit.R, and a NEWS bullet): the check makes a
fit several times as long, most where one evaluation is slow; for a
slow model that the default check did not move, a smaller `starts` or
`starts = 0` speeds later fits; fewer starts search less, since a
higher maximum was often found only by one of the last starts; where
the check moved the fit, fewer starts can return the short fit again,
silently (the habit case). The old paragraph's numbers (4.2 times at
the median, about 30 times on a cumulative random slope) are taken out
of the docs and NEWS: no corpus numbers in shipped files.

## Review punch list (dev/reviews/2026-12-14-startchk.md)

Main decided each item. Driver: dev/startchk-drive9.sh (22:59 to
02:42:54, log dev/startchk-out/drive9.log, install15); the cap replay
ran on install14 before it (cap2-*.log). Every log prints RTMB 3.0.

- M1, done. Route B keeps a refit only where its own local checks, the
  ones frm() runs on every fit, place it at a maximum:
  cert_starts_irregular() reads check_convergence()'s `conv_classes`
  ("code", "gradient", "gradient_nonfinite"), the sdreport's
  `pdHess`, and the Laplace verdicts ("laplace_sawtooth",
  gp_laplace_message()). Otherwise the refit is "irregular": the first
  fit is reported with its own verdicts plus starts_disagree, whose
  text names the failing checks. The refused-gap test runs first. A
  stop that frm() itself certifies at the maximum (conv_at_max, an
  ALD's own criterion) passes, so of the 12 kept refits with code 1
  in join-m6 only d-nl-pole-four k3 (false convergence with a code
  verdict) turns "irregular" in join-m7; its outcome stays
  SHORT-WARNED. Test: "a higher refit that its own checks do not
  place at a maximum is not reported" (code, gradient, pdHess FALSE;
  and the same refit at a regular maximum is kept).
  Pins: test-se-conv's brms example 1 and test-bcm-mpt are unpinned
  and pass with the check on, 0 warn (p15/test-se-conv.log 59 pass,
  p15/test-bcm-mpt.log 15 pass). test-gp-start's student case is
  unpinned; its fits now return the first fit and warn "not at a
  maximum by its own checks (it did not converge; the Laplace
  approximation does not hold there)", which the test now allows
  (257 pass, 0 warn, p15/test2-gp-start.log). Two pins stay, with a
  why comment: test-brms-layout (the layout is the subject; the check
  reaches a point 4.96 higher where alpha runs out, not converged, and
  its starts_disagree turns the boundary verdict into a warning) and
  test-gp-ar-start's frame-only setup (three fits move 1.33 and 497
  to points that do not converge, and one disagrees). Unpinned, they
  passed with 2 and 3 escaped warnings (p15/test-brms-layout.log,
  p15/test-gp-ar-start.log); pinned, 61 and 49 pass, 0 warn.
- M2, done. "unreached" is now only the anchored case. On the user and
  centered tapes a refit that does not end above the first is "lost"
  (starts_refit, short). join-m7 has no "lost" and no "unreached"
  (refit: none 97, kept 73, irregular 1), as join-m6 had no
  "unreached": the corpus never reaches this path. The suite: R CMD
  check's tests FAIL 0 (below); no suite test failed from M2. Test:
  "a gain the refit does not reach is evidence only off an anchored
  rule" (anchored: unreached, nothing said; user and centered: lost).
- M3 (a), done. The cost was retimed on install15 (timing2/, 186 cases,
  02:21 to 02:42): on the gated draws the check makes a fit 4.17 times
  as long at the median and 3.11 times summed (score-m7.log; the old
  3.9 and 4.2 came from the first build's timing/). drive10 reran the
  vignette cost on install15 (02:43 to 03:28, both modes side by side;
  cost15-sum.log): vignettes 1732.1 s on, 330.3 s off (5.24), 142
  checks, 1429.6 s in them (0.83); examples 23.9 s on, 14.0 s off
  (1.71). Per check (cost2-15-case-studies.sum, cost2-15-habit.sum):
  the ps() growth curve 655.91 s and habit_hier 700.25 s are 1356.2 of
  the 1557.2 s of the check in both vignettes (0.87), at 0.416 and
  0.413 s an evaluation (1574 and 1633 evaluations), no start at the
  cap. The commit message now cites these.
- M3 (b), done. join-m6: 32 of 2736 starts reach the 1000-evaluation
  cap, on 11 draws of 3 cases (d-slope-prior k0 to k4, 4 or 5 each;
  d-slope-grbyz k0 to k4, 1 or 2 each; d-nl-ridge-weakprior k3, 1).
  They hold 16.2 s of the 871.8 s in starts (0.019) and of the check's
  895.0 s (0.018) (cap2-plan.log). Each capped start of d-slope-prior
  ends 253 to 501 above the fit; those of d-slope-grbyz end with no
  readable value; the one of weakprior ends at the fit (code 0, at 1019
  evaluations). Replayed with a cap of 2000 (FC_CAP, all 16 starts,
  dev/startchk-cap2-replay.sh; cap2-score.log): all 11 draws keep
  their outcome, level and warning classes (right 5, at max 6, silent
  0 either way); moved, gain and the capped starts' ends are unchanged
  but one (d-slope-prior k2's start 2 ends 6.98 above the fit, not
  253.7, still far below); the starts take 36.7 s against 26.2 s. The
  default cap stays (main decides). The cert_starts_eval_max comment
  now says what was measured, without numbers.
- M3 (c), done. The cert_starts_default comment now gives the lever
  result as its why, without numbers.
- M4: main's, at release. Nothing here.
- m1: main's, in the design doc. Nothing here.
- m2, done. cert_start_check() returns `comparable = FALSE` and moves
  nothing where the fit's own value is not finite; the route records
  "starts_unread" (level undetermined, a warning) with no gain in its
  text. The reason is registered in cert_reasons; the evidence carries
  `comparable`. Test: "a fit whose own value cannot be read moves
  nothing" (the objective made NaN at the fit's point only).
- m3, done. cert_tier() returns "U" for a block whose structure states
  tier "U"; the `tier` doc of frmtmb_register_covstruct() says so.
  Test: in "a registered block declares its tier and region".
- m4, done. The ald_admissible() roxygen block is moved above its
  function; fam_asym_laplace() has its own block back.
- m5, done. R/cert-starts.R's comments keep their why without dev
  numbers or test names (default, width, eval cap, cold start, the
  centered tape, the box, the anchored rule, the records, the
  no-maximum list, the route).
- m6, done. NEWS marks BREAKING the held conditions (a kept refit drops
  the first fit's warnings; a handler sees them after the starts) and
  the tier scope changes (ordinal, categorical, multinomial T1; mixture
  U; both change `fit$cert$scope`). The first bullet lists "lost" and
  the irregular refit among the "short" cases. New bullets: the
  irregular refit, the unreadable value, and the anchored-only
  "unreached".
- m7, done. The `starts` doc gives the box as plus or minus
  `2 * max(1, u)` with `u` the parameter's `par_units` (2 centered units
  on a centered model); the cost advice is for refits to the same data,
  and says that each new data set, such as a bootstrap or simulation
  replicate, can need its own check. Long sentences are split; the
  short cases are a list.
- m8, done. 31 per-participant habit fits move (23 of the loop's 58
  habit fits, 8 of its 58 no-habit fits; fit_one repeats the loop's
  first participant and pooled_20 does not move), in the commit message
  and the backlog line.
- m9, done. test-cert-starts on install15 under OpenBLAS 0.3.26 and
  0.3.32: 205 pass, 0 fail, 0 warn each (p15/openblas-*.log). The
  dev/ciharden-out copies are deleted.
- m10: covered by M1; test-latres-newrow and test-se-lost-re-predict
  stay pinned.
- m11, done. The skip's docs (`starts`, NEWS, the roxygen of
  cert_starts_nomax_reasons and the route's comment) say that the
  verdict is about a limit or an edge, that a start would only follow
  the fit there, and that the verdict stands; none claims that no
  higher maximum exists. runoff and thres_unplaced are not added.

join-m7 (install15, 363 rows, all 199 logs RTMB 3.0; score-m7.log):
right 78, at the maximum 100, silent 16, controls 151 of 151 quiet,
REF-BEATEN 0, ERROR 0, 0 draws worse than rellib-r31. The check ran on
171 draws, moved 74, kept 73, irregular 1; agree FALSE 38.
- Against join-m6 (m6m7.log: outcome, warning, policy and message
  classes, level, refit): 1 of 363 differs, d-nl-pole-four k3, refit
  kept to irregular (M1): its message class `frmtmb_cert_moved` goes,
  outcome SHORT-WARNED and level short stay. score3-m7-m6.log:
  outcomes changed 0.
- Against join-m5 (m5m7.log): 6 differ. d-nl-pole-four k3 as above;
  d-nl-pole-reslope k0 to k4 lose the refit's name-collision warning
  (install13's fix, as in join-m6; k0, k1, k2, k4 CORRECT-WARNED to
  CORRECT-QUIET, k3 stays CORRECT-WARNED).
- cap-m7.log: 2736 starts, 32 at the cap, latest first reach 959,
  896.5 s in starts.

M1 in the vignettes, for main: habit_hier's fit_20 in the habit vignette
(the only irregular refit in either vignette; cost2-habit.checks against
cost2-habit.checks-install13, all other 118 checks unchanged) is no
longer moved. dev/startchk-probe-hier.R (probe-hier.log, RTMB 3.0,
721.7 s): its refit from the end 2.83 higher reaches 5.27 higher
(objective 2566.83 against 2572.10) but stops at nlminb's false
convergence (8), with frm()'s "code" and "gradient" verdicts. So the
vignette now prints the first fit's fixef and VarCorr, as on rellib-r31,
with a starts_disagree warning (level short) that its
suppressWarnings() hides. The 31 moved per-participant fits keep their
refits (all kept). Whether the vignette should start fit_20 elsewhere
or say so is main's.

Tests on install15 (p15/):
- test-cert-starts 205 pass, 0 fail, 0 warn; test-cert 1161 pass, 0
  warn; test-se-conv 59; test-bcm-mpt 15 (2 skips: the Stan tier);
  test-fit-restart 326; test-conditions-census 11; test-gp-start 257,
  test-brms-layout 61, test-gp-ar-start 49 (test2-*.log, after the
  allowance and the two pins). All 0 fail, 0 warn.
- R CMD check (check7.log; build 23:20:36, check to 01:59:54): Status
  2 NOTEs (the `ps` example 10.3 s; V8). Tests FAIL 0, WARN 7, SKIP
  289, PASS 34155 (97 min). The 7 warnings are the three files above
  before their allowance and pins (the build copied them at 23:20, the
  edits came at 23:22): brms-layout 2, gp-ar-start 3, gp-start 2.
  COSTMED 0. drive10 reran the check on the final files (check8.log,
  03:28 to 06:06): Status 2 NOTEs (the `ps` example 10.32 s; V8), tests
  FAIL 0, WARN 0, SKIP 289, PASS 34155 (97 min), vignettes 28 min,
  COSTMED 0 in the tarball of 03:57:01.

## The user's starts_disagree decision, N1 and N2 (2026-12-15)

- The user kept starts_disagree as a warning: no gain threshold, no
  change for a regular refit, level and class as before. Its text now
  states only what the starts know, in two forms:
  - where the refit was kept: "The start check moved the fit to a
    higher maximum that only one of its 16 starts around the default
    start reached (within 0.001 in log-likelihood). The search may be
    thin there: another start may find a higher point";
  - otherwise: "Only one of the 16 starts of the start check around
    the default start reached its highest point (within 0.001 in
    log-likelihood). The search may be thin there: another start may
    find a higher point".

  The `starts` roxygen (a paragraph of its own, out of the list of
  cases where the first fit is returned, which it never was for a kept
  refit), the "short" item of ?frmtmb-certificate, the frm() warning
  summary and the NEWS bullet say the same and that it does not say
  the fit is wrong. The commit message gives the why: the 13 right
  draws against the 5 loose-pole draws, nothing in the fit's state
  tells them apart, a gain cut would be fit to 5 draws.
- N1, done. The boundary test draws `d$x1` again before `y`, and under
  se = TRUE asserts `isFALSE(bnd$cache$sdr$pdHess)`.
  dev/startchk-n1.R (n1.log, install17): with install15's rule (pdHess
  read) mocked back in, 3 of 9 expectations fail; with the installed
  rule, 0 of 9.
- N2, done. test-bcm-mpt's comment says the five settings agree, but a
  start elsewhere stops 0.529 higher, unconverged too. The pin stays.
- No test expectation matches the starts_disagree text (grep: only
  test-cert-starts names the reason). install17 (drive13, p17/):
  test-cert-starts 218, test-bcm-mpt 15 (2 skips), and the files where
  the suite tracer saw starts_disagree: test-ald-fixed 317,
  test-fit-restart 326, test-gp-start 257; all 0 fail, 0 warn. R CMD
  check and the [JOIN] are not rerun (main: the text changes no class;
  consolidation reruns both).

## Re-review punch list (2026-12-15)

Main decided each item. Built as install16 (drive11, 06:37:18).

- R1, done. cert_starts_irregular() no longer reads pdHess: a refit is
  irregular only on a code, gradient or gradient_nonfinite verdict, a
  laplace_sawtooth or gp_laplace_message(). NEWS, the `starts` roxygen,
  the internal docs and the commit message no longer say "a
  positive-definite Hessian". New forced test, "a higher refit on a
  boundary is reported, with or without SEs": the reviewer's sin(b * x)
  + a model with a group sd at 0, its default-start fit (at the
  boundary) as the refit of the start-from-b = 3 fit; under se = FALSE
  and se = TRUE the route keeps it.
- R2, done. An irregular refit is recorded as starts_refit, whose text
  names the failed check; the generic starts_disagree still skips it.
- R3, done. The refit is irregular only where it fails a check that the
  first fit passes (`all(why %in% cert_starts_irregular(fit))` keeps
  it). Where the first fit fails the same checks, the higher fit is
  reported with its own verdicts. Tests: a first fit with a code verdict
  and a refit with one: kept; a first fit with a code verdict and a
  refit with a Laplace verdict: irregular.
- R4, done. ?frmtmb-certificate's undetermined item names starts_unread;
  its short item adds a refit that did not end above the first ("lost")
  or is not at a maximum by its own checks ("irregular").
- R5, done. The `starts` docs and the cert_starts_eval_max comment say
  that the cap is nlminb's iter.max and eval.max, not a hard limit on
  the evaluations, which can exceed it.
- R6, done. The commit message says "a quadrature fit, where the end is
  read with the rule anchored at it" and "runs to a limit or an edge".

R3 in the suite: test-bcm-mpt's "the MPT covariance block has no
finite standard error" failed on install16 (p16/test-bcm-mpt.log: 14
pass, 1 fail). Its default-start fit stops at false convergence; the
check's refit, 0.529 higher, stops at false convergence too, so under R3
it is reported, and its worst gradient is not in the covariance block.
The test's claim is about the default-start stop, so it is pinned again
(starts = 0, with a why comment): 15 pass, 0 fail (p16/test2-bcm-mpt.log).

join-m8 (install16, 363 rows, 199 logs RTMB 3.0; score-m8.log): right
78, at the maximum 100, silent 16, controls 151 of 151 quiet,
REF-BEATEN 0, ERROR 0, 0 worse than rellib-r31. Moved 74, kept 74,
irregular 0, lost 0; agree FALSE 38. Against join-m7 (m7m8.log) 1 of
363 rows differs: d-nl-pole-four k3, refit irregular to kept (R3: the
first fit stops at false convergence with a code verdict, as the refit
does). It now reports the higher fit (singular convergence (7), gap
238.06 against 532.94, gain 294.875), with frmtmb_cert_moved, as k0 to
k2 and k4 do; outcome SHORT-WARNED stays (score3-m8-m7.log: 0 outcomes
changed). cap-m8.log: 2736 starts, 32 at the cap, max 1019
evaluations, latest first reach 959.

The habit vignette on install16 (cost2-16-habit.log): 841.9 s beside the
suite tracer, 119 checks, all as on install15 (habit_hier irregular,
now starts_refit); it knits.

Tests on install16 (p16/): test-cert-starts 217, test-cert 1161,
gp-start 257, se-conv 59, brms-layout 61, gp-ar-start 49, bcm-mpt 15
(2 skips; after the pin), fit-restart 326, conditions-census 11; all
0 fail, 0 warn. R CMD check alone (check9.log, 09:18 to 11:28): Status
2 NOTEs (the `ps` example 10.32 s; V8); tests FAIL 0, WARN 0, SKIP 289,
PASS 34167; COSTMED 0. The suite tracer's full run (NOT_CRAN) had one
failure, test-codemeta (codemeta.json says 0.89.0, DESCRIPTION 0.89.1):
not this lane's, and R CMD check does not run it.

## habit fit_20 (main's item 1)

dev/startchk-probe-hier2.R (probe-hier2.log, install15, RTMB 3.0) ran
the vignette up to fit_20, kept the start check's refit, and fit again
from it by the vignette's own means (each without the check, to see
where it lands):

| start, control | objective | code | frm()'s verdicts | s |
|---|---|---|---|---|
| the vignette (start_habit, default) | 2572.10368 | 0 | short: refit irregular (starts_disagree on install15, starts_refit since R2) | 650.9 |
| the refit's whole estimates | 2566.83147 | 1, false convergence (8) | code, gradient | 26.7 |
| the same, optCtrl 5000 and 5000, restarts 5 | 2566.57736 | 1, false convergence (8) | code, gradient | 40.8 |
| again from that fit's estimates | 2566.57736 | 1, false convergence (8) | code, gradient | 30.0 |
| the refit's beta only | 2572.10514 | 1, false convergence (8) | code, lost_se | 23.9 |
| the refit's beta to 2 decimals | 2572.10373 | 0 | certified | 17.9 |
| start_habit, optCtrl 5000 and 5000, restarts 5 | 2572.10368 | 0 | certified | 19.5 |

No start or control reaches a converged fit at or above 2566.83. The
point keeps rising slowly and never converges. At the refit, two of the
covariance block's correlation parameters are at 25.4 and 6.66
(probe-hier3.log), so the 4 by 4 block's correlations run toward a
limit. A start from the beta alone returns to the first fit. So the
vignette now shows the warning: suppressWarnings() is gone around
fit_20, and one sentence after the chunk says that the warning is the
start check's, that the fit from the higher point does not converge,
and that frm() reports the fit from start_habit. The prose holds no
numbers. The habit vignette was rebuilt on install16 by drive11
(cost2-16-habit.log).

## starts_disagree counts (join-m7, for a user decision)

Main asked, no code change. Where starts_disagree fires is read from
join-m7's results.tsv (moved TRUE with agree FALSE and refit kept,
failed or lost, or refit irregular); each draw's reasons and ends come
from dev/startchk-probe-disagree.R (probe-disagree.log, install15, RTMB
3.0), which refits the seven cases and reproduces every join-m7 row
read here (gain, reach, refit, warning classes).

It fires on 26 draws of 7 cases:

| draw | outcome | reasons with a warning | gain | refit's own state |
|---|---|---|---|---|
| d-gp-byiso-step k0 to k4 | CORRECT-WARNED | starts_disagree only | 5.26 | code 0, pdHess TRUE, 1 of 9 SEs NaN (a theta at 12.6) |
| d-gp-hsgp-sigz k0 to k4 | CORRECT-WARNED | starts_disagree only (gp_basis is an edge message) | 35.5 | code 0, pdHess TRUE, 2 of 7 SEs NaN (a theta at -11.5: an sd near 0) |
| d-nl-hill3-probe-hole19 k0, k3 | CORRECT-WARNED | starts_disagree only | 33.5 | code 0, pdHess TRUE, all SEs finite |
| d-nl-pole-reslope k3 | CORRECT-WARNED | starts_disagree only | 5.54 | code 0, pdHess TRUE, all SEs finite (the maximum k0, k1, k2, k4 reach with reach 3) |
| d-nl-loose-pole k0 to k4 | SHORT-WARNED (gap 6.68) | starts_disagree only | 0.175 | code 0, pdHess TRUE, all SEs finite |
| d-nl-hill3-probe-dense14 k0, k3, k4 | SHORT-WARNED (gap 452) | nl_pole, starts_disagree | 0.568 | code 0, pdHess TRUE, all SEs finite |
| d-nl-pole-four k0, k1, k2, k4 | SHORT-WARNED (gap 238) | lost_se, nl_pole, starts_disagree | 294.9 | code 0, pdHess TRUE, 2 of 6 SEs NaN (two coefficients near 1e9: a pole) |
| d-nl-pole-four k3 | SHORT-WARNED (gap 533) | code, gradient, starts_disagree | 294.9 | irregular (false convergence (8)); the first fit is reported |

Every higher end is admissible (all 16 ends admitted on every draw)
and is reached by one start only (reach 1). No end is NA except one on
d-nl-pole-reslope k3.

- (a) 13 of the 78 right draws are warned by starts_disagree alone
  (byiso-step 5, hsgp-sigz 5, hole19 2, pole-reslope k3 1). Without it
  they are CORRECT-QUIET.
- (b) 5 short draws have starts_disagree as their only warning
  (d-nl-loose-pole k0 to k4); without it they go silent (silent 16 to
  21). The other 8 short draws keep a warning (nl_pole, lost_se, code).
  No at-max draw that is not right has it.
- (c) The 13 right draws' ends against the 5 of (b):
  - Where the end sits: byiso-step's refit has one parameter with a NaN
    SE (a theta far out, no edge reason); hsgp-sigz's has an sd near 0
    with 2 NaN SEs and frm()'s gp_basis edge message; hole19 and
    pole-reslope k3 are interior regular maxima (all SEs finite,
    pdHess TRUE, code 0). loose-pole's refit is an interior regular
    maximum too. So no reading of the end's own state (admissible,
    code, pdHess, SE, edge reasons) tells hole19 and pole-reslope k3
    from loose-pole.
  - Only the gain separates them: 5.26 to 35.5 on the right draws,
    0.175 on loose-pole. A rule "warn only where the gain is below g",
    for any g in (0.175, 5.26], gives on these 26 draws: right warned
    by disagree alone 0 (13 to CORRECT-QUIET), silent 16 (no change),
    and every short draw keeps a warning: loose-pole (0.175) keeps
    starts_disagree, and dense14 and pole-four keep nl_pole, lost_se or
    code wherever the rule drops theirs. The threshold rests on 4 right cases and 1 short one, so
    it is fit to this corpus; it is measured, not proposed.
  - A rule "say nothing where the kept refit is regular by frm()'s
    checks" gives right 13 more quiet and silent 21 (loose-pole).

On join-m8 (install16, R1 to R3) the same 26 draws fire it: d-nl-pole-four
k3's higher fit is now reported (R3), with starts_disagree beside its
own verdicts, as on k0 to k2 and k4; no outcome changes.

The suite (dev/startchk-suite-disagree.R, install16, NOT_CRAN, all 370
files: suite-disagree.tsv; test names from the five files again:
suite-disagree2.tsv). Besides test-cert-starts's own mocked routes,
records fire in 5 files, 8 tests (an irregular refit is starts_refit
since R2; under join-m7's rules it was starts_disagree, so it is listed
too):

| file: test | fits | record | gain | how the test treats the fit |
|---|---|---|---|---|
| se-conv: a stop at a correlation's limit is measured as the maximum | 1 | irregular (starts_refit) | 0.399 | as the maximum; its checks on warning text ("short of the maximum", "curvature at the stop") do not match the starts_refit text, so it passes (brms example 1) |
| ald-fixed: every row censored on one side has no estimate | 1 | starts_disagree | 0.388 | the guard's absent case, "a finite estimate"; it asserts ald_no_se and no separation, not the level |
| ald-fixed: one exact row above every censoring point has no maximum | 1 | starts_disagree | 0.0035 | the guard's absent case, a fit with convergence warnings it allows |
| bcm-mpt: MPT_2 to MPT_5 are one hierarchical fit | 1 | starts_disagree (refit kept, R3) | 0.529 | a false-convergence fit, warnings suppressed; it reads the estimates |
| fit-restart: a prior that gives the objective a maximum is not separation | 6 of 12 seeds | starts_disagree | 0.0022 to 10.5 | fits with the optimizer's code verdict, which the test asserts |
| gp-start: the working response takes each family's edge | 1 | starts_disagree | 0.0021 | frame only |
| gp-start: a link-scale response starts where its working response reads | 1 | irregular (starts_refit) | 1.61 | where the fit starts; the warning is allowed |
| gp-start: a second reading of the body keeps only a regular maximum | 2 | irregular (starts_refit) | 1.13 | the first fit is the subject's verdict; the warning is allowed |

So one suite fixture that a test treats as at the maximum is warned
(se-conv, brms example 1: starts_refit now, starts_disagree under
join-m7), and one more is read as a regular estimate without a level
assertion (ald-fixed's absent case). The others are fits that the test
itself treats as not converged, or reads only for their frame or start.
The pins in brms-layout, gp-ar-start, latres-newrow and
se-lost-re-predict hide further firings (see their why comments).

## Suite run on the final build (drive6, reruns in drive7)

Driver: dev/startchk-drive6.sh (12:21:26 to 15:40:03, log
dev/startchk-out/drive6.log), on install12. Every log prints RTMB 3.0.

- OpenBLAS (tests4/openblas-*.log): on 0.3.26 and on 0.3.32,
  test-cert-starts.R gives pass 172, fail 0, and test-cert.R gives pass
  1160, fail 0. Neither has an error or a warning.
- Files (tests/files4.log, run-par N=2): 587 of 587 ran. frmtmb: 383
  files, pass 34382, fail 2, err 1, warn 8. Every file but four is clean:
  - test-cert-starts 1/1/0: the two tests added after install12 ran
    against install12. On install13 the file gives pass 176, 0 fail,
    0 warn (p13/r3-test-cert-starts.log).
  - test-gp-start 0/0/8: the refit's name collision (below). On
    install13, pass 257, 0 warn (p13/r3-test-gp-start.log).
  - test-codemeta 1/0/0: the base's codemeta.json says 0.89.0 against
    DESCRIPTION 0.89.1. Not the lane's.
  - frmtmb.sample: test-gev-tmp-xi warn 1 (the known BFMI warning) and
    test-mo-simplex-draws warn 1 (pinned below; on install13, pass 40,
    0 warn, p13/r3-test-mo-simplex-draws.log). coupling, eam, latent,
    learn, ode, spatial and survival: 0 fail, 0 err, 0 warn.
- Sessions (tests/session4.log): 9 of 9 ran. frmtmb ran 370 of 383
  files (as on the earlier session run), pass 34383, fail 3, err 1,
  warn 8, the same causes; frmtmb.sample ran 88 of 93, as before; the
  others are clean.
- test-fit-restart on install13: pass 326, 0 fail, 0 warn, with the
  check on (p13/r3-test-fit-restart.log).
- R CMD check: drive6's did not run. dev/startchk-check.sh refused the
  build because of a stray ./Rplots.pdf (11:15:36, the cost run of
  drive4), so its "1 ERROR, 2 NOTEs" and "COSTMED 1" lines read the old
  tarball of 01:06. drive7 removed Rplots.pdf and ran the check alone
  on install13 (dev/startchk-out/check5.log,
  dev/startchk-check/frmtmb/check.log): build 16:00:17 to 16:29:13,
  check to 18:39:23. Status: 2 NOTEs.
  - The tests: FAIL 0, WARN 0, SKIP 289, PASS 34123, in 97 min (158 min
    in drive3's check). The vignettes rebuild in 29 min (38 min there).
  - NOTE 1 is the examples: `ps` takes 10.22 s elapsed (15.5 s in
    drive3's check, 1.87 s in lane runoff's).
  - NOTE 2 is the V8 note.
  - COSTMED: 0 in the new tarball's man/frmtmb_control.Rd
    (frmtmb_0.89.1.tar.gz of 16:29:13).

Fixes after drive6 (install13):

- The refit's template read as a name collision. In test-gp-start every
  move of `a * exp(b * z)` warned that `start$b` sets the random-effect
  vector: route B passes the whole template of the higher end as the
  start, and make_start() read its component `b` as a named nonlinear
  coefficient. Route B now marks the template (attribute
  `frmtmb_whole_template`) and make_start() reads it as components
  (R/cert-starts.R, R/fit.R). Test: "the check's refit template is not
  read as a name collision" in test-cert-starts.R.
- frmtmb.sample's test-mo-simplex-draws: the MAP fit of "as_tmbstan()
  leaves a MAP fit's priored simplex out" is moved 0.50 by its 4th start
  (probe19.log), with a disagree warning; the test is about the stan
  object, so its fit passes `starts = 0`
  (extensions/frmtmb.sample/tests/testthat/test-mo-simplex-draws.R,
  outside the lane's area). Backlog line below.
- Each start's end in the evidence: `runs` holds its value and whether
  it is admissible (columns 5 and 6). Evidence only; join-m6 shows the
  outcomes, warnings and levels unchanged (below).

## Suite run (drive3, before the fixes)

Driver: dev/startchk-drive3.sh. Log: dev/startchk-out/drive3.log
(00:26:28 to 08:34:19). Every log prints RTMB 3.0.

- OpenBLAS: on 0.3.26 and on 0.3.32, test-cert-starts.R gives pass 132
  and fail 0, and test-cert.R gives pass 1160 and fail 0. Neither has
  an error or a warning.
- Files: dev/startchk-out/tests/files.log, with run-par N=2. 587 of 587
  files ran. The count is 587, not 586, because of the new file
  test-cert-starts.R. Totals:
  - frmtmb: 383 files, pass 34000, fail 294, err 6, skip 254, warn 151.
  - frmtmb.sample: 93 files, pass 4401, warn 3. One of the 3 is the
    known BFMI warning of test-gev-tmp-xi.
  - coupling, eam, latent, learn, ode, spatial and survival: 0 fail,
    0 err, 0 warn.
- Sessions: dev/startchk-out/tests/session.log, forward order. 9 of 9
  ran, and frmtmb gives the same totals as the files run.
  - The LEAK lines are extension registries loaded by a test (sample,
    survival, eam, latent, ode), extension session state (ode, eam
    gd_cache) and envvars (rxTempDir, GDAL_DATA). None comes from the
    certificate or the start check.
- R CMD check (dev/startchk-check/frmtmb/check.log): 1 ERROR and 2
  NOTEs. The tarball was stale: its frmtmb_control.Rd still had the
  COSTMED placeholder, because roxygen ran after the build began.
  - The ERROR is the tests: FAIL 298, WARN 151, SKIP 290, PASS 33737.
  - NOTE 1 is the examples. The `ps` example takes 15.5 s, against
    1.87 s in lane runoff's check.
  - NOTE 2 is the V8 note.
  - Times against lanes certlow and runoff: the tests take 158 min
    (58 and 63 min there), the vignettes 38 min (409 and 373 s), and
    the build 40 min (00:26:32 to 01:06:09).
- Roxygen is current. A new run (dev/startchk-out/roxy6.log) left all
  136 Rd files, NAMESPACE and DESCRIPTION byte-identical. Survival's
  Rd files date from 2026-12-13 20:06, before its build at 04:29, and
  its check is 1 NOTE.

Files with failures, errors or escaped warnings, by cause. Each count is
fail/err/warn from files.log.

1. starts_disagree on fits at the maximum. The cause is a defect of the
   check: on a fit with a centered tape, the starts run nlminb on the
   user's tape, in the user's coordinates. That is not how the fit ran:
   its run was in the centered coordinates, by autoscale's pre-fit.
   - dev/startchk-out/probe9.log (two_slopes seed 2, from
     test-slope-center.R): the fit is at 474.5582. All 16 starts end
     between 516.73 and 529.998, at least 42 worse, and 15 of them say
     code 0. The values on the two tapes agree to 0.015 (probe8: the
     map to the centered tape is exact at the fit). So no start reaches
     the fit, the reach is 1, and the check warns on a fit that the test
     shows to be at the maximum (it matches the centered twin to 1e-8).
   - Files: test-slope-center 5/0/8, test-autoscale (the warnings, 5),
     test-se-lost-re-predict 6/0/3. Also, probably, test-ald-fixed 25/1
     (wclass starts_disagree in place of ald_no_se; the ALD likelihood
     is not smooth) and the warn-only gp files (gp-ar-start 7, gp-by 5,
     gp-field 4, gp-kernels 1, gp-start 23, gp-profile 1), plus
     test-brms-layout 2, test-fit-restart 68 (nonlinear pole fits) and
     frmtmb.sample's test-flat-prior and test-mo-simplex-draws (1
     each). For these the cause is not probed: the starts never come
     within 1e-3 of the fit, whose own run used restarts, sign probes
     or a gp profile start that a start does not use.
   - Evidence that the disagree verdict alone adds nothing
     (dev/startchk-out/score3.log, [JOIN]): of 29 draws with agree
     FALSE and no move, none changed outcome against rellib-r31 (all
     29 were already warned or unscored), and none was silent on
     rellib-r31.
2. Fixtures that need a short stop, which the check now moves (the
   check works, and the test's premise is gone). This is read from the
   failure texts; the files were not probed one by one, and some may
   belong to cause 1 or 4. The files are test-se-conv
   6/1 (the curved valley), test-autoscale's "best of its starts" and
   "correlation run out at a short stop" (12), test-nl-start 4,
   test-nl-starts-control 2, test-nl-family 5/3 (a local maximum, a
   saddle, the restart's naming), test-se-flags 5, test-se-check 3,
   test-diagnostics-ux 9, test-families-quantile 2 (the sawtooth
   scan), test-mo-coding 2, test-quadrature-defects 1/1,
   test-gp-profile 1, test-gp-start 1, test-bcm-mpt 1,
   test-review-v29 1, test-latres-newrow 1, test-fit-restart 40 and
   test-cert-flat 160.
   - test-cert-flat's ys fits move to a point where ys's own gp()
     fields reach the basis's white limit too, so the level is "edge"
     and gp_basis names the label twice. Whether that point is higher
     or a ridge is not probed.
3. iter.max = 0 (test-nl-family, "iter.max = 0 reads the objective at
   the start"). The check runs, moves the fit and reports b at 0.90 and
   0.86 in place of the start's 0, 0. fit_of() already skips restarts
   under iter.max = 0 for this reason; the start check does not.
4. Route B, where the refit from the higher end does not end above the
   first fit. test-quadrature-nested 0/0/20: higher by 1.17 or 1.18 on
   every rounding, refit not above. test-autoscale: higher by 4.9. On
   nested quadrature, the start's value is probably not the fit's
   criterion (the anchor of the rule). Not probed.
5. test-conditions-census 1: cert_replay() re-raises the held
   conditions with bare warning() and message(). Fixed: two exemptions,
   with their reason, in tests/testthat/test-conditions-census.R (that
   file is outside the lane's area).
6. Base: test-codemeta 1 (codemeta.json says 0.89.0) and
   frmtmb.sample's test-gev-tmp-xi (the BFMI warning).

## Left open

Numbers from dev/startchk-out/score2.log (drive2, 20 draws per item).

- d-sn-nest-limit: the start check does not reach it. All starts stop
  at the interior maximum, 0.004354 below the supremum (reach 17).
  SHORT-SILENT on rellib-r31 and on this build.
- d-nl-cumpow-s22, d-nl-hill-step: 20 of 20 SHORT-SILENT, unchanged, as
  the design predicted.
- d-nl-ridge-band: 20 of 20 SHORT-WARNED, unchanged. The check does not
  move it; whether a higher point exists is undetermined.
- The alias items: T2, so the check does not run. The alias16 opt-in
  run (starts on T2) changed no verdict; it closes nothing.

## Backlog lines

Close or change (to apply after the suite fixes land and the suites
pass; numbers from the [JOIN] and drive2 on this build):

- CLOSE "LOW. `cert_tier()` keeps censored and truncated responses in
  T1." cens() and trunc() now move a T1 model to T2 (BREAKING, NEWS).
- CLOSE "MEDIUM. A short gp() fit reads, at its point, as a field at its
  basis's white limit." The start check moves both cases: d-gp-hbypois
  20 of 20 CORRECT-QUIET, d-gp-hsgp-sigz 20 of 20 CORRECT-WARNED
  (score2.log). Before: 40 draws silent.
- CLOSE "LOW. The natural reading misses the same nonlinear ridge on
  other data." d-nl-ridge-weakprior, seed 78 and seed 79: 20 of 20
  CORRECT-WARNED each (score2.log).
- CHANGE "MEDIUM. autoscale_starts() keeps a default fit 2.27 below
  another start because the default warned once." The start check
  reaches the higher maximum: d-slope-grbyz 19 CORRECT-QUIET and 1
  CORRECT-WARNED of 20 (score2.log). The rule in autoscale_starts() is
  unchanged. Keep the line as LOW, the rule's cause, or close it
  (main's decision).
- CHANGE "LOW, R2. A fit at a correlation limit with a
  non-positive-definite Hessian and a wrong standard error reads edge
  with no warning." On rellib-r31 (RTMB 3.0) this draw is one of the 16
  silent draws; the start check does not move it. Keep it open, with
  the note that the target of 15 was set on the old library, and on
  rellib-r31 the same rule reads 16.
- KEEP, with the R2 note replaced by this round's result: "A
  skew-normal fit stops quietly at an interior local maximum when the
  supremum is the half-normal limit." The start check does not reach
  the limit: all starts stop at the interior maximum, 0.004354 below
  the supremum (reach 17); SHORT-SILENT on both libraries.
- KEEP d-nl-cumpow-s22, d-nl-hill-step (20 of 20 SHORT-SILENT) and
  d-nl-ridge-band (20 of 20 SHORT-WARNED, no move). KEEP the alias
  items (T2; the check does not run there).
- Ordinal, categorical and multinomial tiers (lane certlow's finding):
  fixed here (family_mu_link_name(), primary dpars). If certlow filed
  a line, close it with probe3-new2.log (0 mismatches against 12 on
  rellib-r31).

New:

- MEDIUM. **The nested quadrature rule anchored at one point misreads
  it where an inner sd is near 0.** probe14 (test-quadrature-nested's
  skew normal over (1 | ga/gb)): 4 ends that differ from the fit only in
  the ga:gb log sd (-6.6 to -9.4 against -8.83) read 12.73, 0.89, 0.03
  and 0 above the fit with the check's anchored reading, 125 to 165
  below with the test's quad_nest_at(), and equal to the fit, to 4e-4,
  with stats::integrate. quad_nest_anchor() is outside the start check.
  The start check now treats an anchored gain as "unreached" unless the
  refit ends above the first fit, so it does not warn on this.
- MEDIUM. **A prediction through one of two aliased centered
  random-slope blocks reads a finite SE at the maximum.**
  test-se-lost-re-predict, y ~ 1 + (1 + x | g) + (1 + x | g2) with g2 a
  relabel of g, autoscale = FALSE: the fit stops 15.7 (seed 1) and 41.1
  (seed 2) below the maximum that 16 starts reach. On the moved fit the
  one-term SE is finite and no warning is said, where the test expects
  NaN and one warning. Not probed: the alias may be a different null at
  the maximum. The fixture is pinned to starts = 0.
- MEDIUM. **A skew normal with random effects in alpha and sigma stops
  quietly 6.58 below a point where alpha runs out.** test-brms-layout,
  bf(ys ~ (1 | h), alpha ~ (1 | g), sigma ~ (1 | ga)): the first fit
  (code 1) is quiet; the start check reaches 6.58 higher, with false
  convergence and a gradient of 3.9e8 in alpha's intercept. The same
  half-normal limit as the KEEP line above. The fixture is pinned.
- MEDIUM. **brms example 1 held at its correlation limit is 0.40 below
  another point.** test-se-conv, "a stop at a correlation's limit is
  measured as the maximum": the boundary fit (code 1, -logLik 109.3200)
  is judged as converged; the start check reaches 108.9211 (code 1, a
  large gradient, reach 1). Whether that point is a maximum or a stop
  on the way to the same limit is not probed. Pinned to starts = 0.
- LOW. **The hole fit of "a hole fit is kept where the data place its
  pole loosely" is not the highest maximum.** test-fit-restart: from
  the hole fit (-127.9431) and from the fit with nl_starts = FALSE
  (-129.4054), the start check reaches -127.6529, outside the hole
  (reach 1 each). Pinned to starts = 0.
- LOW. **test-cert-flat's ys fits stop 0.154 below a point 14 of 16
  starts reach**, where ys's own gp() fields reach the basis's white
  limit too; there gp_basis names the label twice (a label two
  responses' fields share). Pinned to starts = 0.
- LOW. **gp() with ar(), ma() or arma() residuals: the likelihood
  appears to rise without bound as the noise reaches the gp() nugget
  (not probed).** test-gp-ar-start's frame-only fits: the start check
  moves 3 of them 0.19 to 502 higher, two with false convergence and the
  nugget message. No verdict of the first fits says "no maximum", so the
  check runs there and reports the run-off with its warnings.
- MEDIUM. **An exact gp() fit from a user theta start at a long length
  scale stops quietly 17.3 to 176.0 below the maximum.**
  test-gp-start's reference helpers gs_best() and gs_ll(): 25 fits from
  starts with length scale 1.5 or 5 stop at code 0 with no record at
  length scale 3.6 to 10.9. The start check reaches the maximum (reach
  5 to 10; the refit reaches the gain, code 0, no record, length scale
  0.57 to 0.93, not at the white limit). Silent only where the user
  gives `start =` and `starts = 0` (or on rellib-r31); the default
  control moves it, and default fits in the same tests reach the
  maximum. MEDIUM (main): a user start is ordinary use, and starts = 0
  is the documented way to turn the check off, so this is silent-wrong
  on a supported path.
- MEDIUM. **The habit vignette's categorical nonlinear fits stop 0.003
  to 17.24 below a higher point from the vignette's own starts.**
  cost2-habit.checks-install12: 23 of the loop's 58 per-participant habit fits
  (start = start_habit; gain up to 17.24) and 8 of its 58 no-habit fits
  (start_nohabit; up to 8.93) are moved, 31 in all (fit_one repeats the
  loop's first participant; pooled_20 is not moved), refit kept; the hierarchical
  fit_20 is moved 5.27 with reach 1. The per-subject `dAIC` table and
  its group means change with the check on, and `starts = 0` (or
  rellib-r31) reproduces the short fits. probe18.log (each fit with
  starts = 0 and its warnings shown, outside the vignette): 31
  per-participant fits move, every first fit at code 0; 24 of the 31
  first fits are quiet (gains up to 3.88: 20day e2-12 3.88, minimal
  e1-12 2.71, e1-24 2.59), and 7 warn only that standard errors are
  not available for 1 or 2 parameters (gains up to 17.24). The
  hierarchical fit_20's first fit is quiet at code 0 (logLik
  -2572.1037). So silent-wrong on a supported path, by the gp() line's
  rule. The precomputed habit-hierarchical.csv
  (several starts per fit) is not rechecked.
- MEDIUM. **A MAP fit of a mo() term under a dirichlet prior is certified
  0.50 below a higher mode.** frmtmb.sample test-mo-simplex-draws, ls ~
  mo(income) on mo_strong_data() with dirichlet(c(2, 2, 2)) on
  simo_moincome1: with starts = 0 the fit ends at objective 331.6128,
  code 0, gradient 2.3e-5, level certified; the check reaches 331.1090
  (code 0, gradient 6.7e-5), the simplex's zeta from (-0.160, -0.543)
  to (-0.125, -0.107), reach 1 (only the 4th of 16 starts ends
  there), and warns (probe19.log). The first fit says nothing: silent on
  rellib-r31 and with starts = 0. Pinned to starts = 0 (the test's
  subject is as_tmbstan()'s messages).
- LOW. **A student() gp() fit on a link-scale row moves 4.65 to a code 1
  point (not probed).** test-gp-start, "a link-scale response starts
  where its working response reads": the default fit (code 0, quiet)
  is moved to code 1 with a large gradient, reach 1, and warns. Whether
  that point is a maximum or a run-off in nu is not read. Since the
  irregular-refit rule, the first fit is reported with starts_refit.
- LOW. **The habit vignette's fit_20 is short of a point it cannot
  converge at.** The refit from the start check's higher end rises
  5.27 and more but stops at false convergence (8), its covariance
  block's correlations running toward a limit; no start or control
  tried converges there. The vignette now shows the warning and says
  why. Whether that block should be simplified or the point is a limit
  of the model is not read.

Decided by the user, no line filed (2026-12-15): starts_disagree stays
a warning with no gain threshold and no change for a regular refit;
its text says only that one start found the point (section "The
user's starts_disagree decision").

Decided by main, no line filed: a kept move that no second start
reaches still warns starts_disagree (26 draws of join-m3 moved with
reach 1; in the suite, test-gp-kernels and the brms-layout and
gp-ar-start run-offs). nl_pole_refused was first kept in the no-maximum
list, then taken off on join-m4's evidence (section "The no-maximum
rule"); a refused gap's refit is now "refused" in route B.

Decided by the user, no line filed: the start check keeps 16 starts on
T3, and no early stop is added. Of the measured levers (k = 4, 8, 12;
stop after 2, 3 or 4 starts reach the fit; stop if the first 2 or 4 all
reach), every one makes 11 to 41 [JOIN] draws worse and 5 to 15 more
silent (section "Levers, exact"); the habit MEDIUM above shows that
such a loss is silent on a supported path. The cost is documented
instead (`starts` in frmtmb_control's docs; NEWS). If the vignettes'
build time needs a cut, that is a vignette decision (an already-checked
fit with `starts = 0`), not a default; it was not made here.

## Commit message

Final numbers: join-m8 (score-m8.log; outcomes as join-m7), timing2
(install15), drive10 (cost15-sum.log, cost2-15-*.sum) and the lever
replay on join-m6. R CMD check on install16: 2 NOTEs, tests 0 fail, 0
warn.

    frmtmb: a start check on T3 fits, and tiers from declarations

    frm() fits a T3 model (nonlinear bodies, gp(), mo(), the ALD) and
    then runs 16 starts (the cold start and 15 Halton points within
    2 * max(1, par_units) of it) with the fit's own nlminb, capped at
    1000 iterations and 1000 evaluations as nlminb counts them. On a
    model that autoscale centers, the starts run on the centered tape,
    where the fit itself was found: on the user's tape all 16 ended 42
    to 55 below a fit at the maximum. Where an end
    is higher by more than 1e-3, frm() fits again from it and reports
    that fit with its own verdicts, but only where frm()'s own checks
    place it at a maximum: a converged code and gradient, and a Laplace
    approximation that holds. Where the refit fails one of these checks
    and the first fit passes it, the first fit is reported with its own
    verdicts and starts_refit, which names the check; where both fail
    it, the higher is reported. A Hessian that is not positive definite
    does not count: frm() rates it at se or edge, and the sdreport that
    shows it exists only once the standard errors are read.
    Where the refit lands in a gap of a nonlinear body's poles that
    frm() itself refuses (the data do not place the pole), the first
    fit is reported with its own verdicts. Where the refit only returns
    to the first fit, the start check warns that the fit is short
    (starts_refit), except on a quadrature fit, where the end is read
    with the rule anchored at it: there the gain is not evidence and
    nothing is said, since such a rule read 12.7 higher where an
    independent integral read the fit's value. Where the fit's own
    value cannot be read, no end is compared with it and the level is
    undetermined (starts_unread). An end higher than the fit that no
    second point reaches warns starts_disagree, which says only that one
    start found that point, so the search may be thin there and another
    start may find a higher one. It also warns where the fit it reports
    is the maximum: on the corpus it is the only warning on 13 right
    draws, and on 5 draws short of the maximum, which would go silent
    without it. Nothing in the fit's own state (admissibility, code,
    Hessian, standard errors, edge verdicts) tells those apart, and a
    cut on the gain would be fit to those 5 draws. Starts that all end
    below the fit say nothing, since that verdict caught no draw of the
    corpus and warned on fits at the maximum in the suite.

    A fit whose own verdict says it runs to a limit or an edge
    (separation, a Frechet nu at its edge, ordbeta cutpoints, a prior's
    infinite end, a pole wall, a ridge to a limit of the body, an ALD quantile that runs
    out) runs no start check, and neither does iter.max = 0. A gp()
    length scale at its white limit and a pole gap the data do not
    place are not such verdicts: on the corpus the check moved fits that
    carried them 1.62 and 17.2 to 557 to the maximum. The conditions of
    the first fit are held until the check chooses the fit. starts = 0
    turns the check off; k > 0 runs it on T1, T2 and T3; U never runs it.

    The certificate's evidence holds, per start and in start order, its
    evaluations, code, seconds, end value and whether that end is
    admissible: what an early stop would need, measured before any is
    chosen. The refit passes the higher end as a whole template, so a
    nonlinear coefficient named like a template component (`b`) no
    longer warns of a name collision there.

    Tiers are now declared: frmtmb_family(tier =) and
    frmtmb_register_covstruct(tier =). An extension family without one
    reads U. cens() and trunc() move a T1 model to T2. Ordinal,
    categorical and multinomial fits read T1 (they read T2 through mu's
    identity link), and mixture() reads U. A fit with a random-effect
    block whose structure declares tier U reads U.

    On the corpus (rellib-r31, RTMB 3.0): right 78, at the maximum 100,
    silent 16 (41 without the check), controls 151 of 151 quiet, no
    draw worse. The target of 15 silent was set on the old library; on
    rellib-r31 the same rule reads 16. Cost: on the corpus's timed
    draws 4.2 times the fit at the median, 3.1 summed; the vignettes
    take 5.2 times as long, 0.87 of the check's time there in two fits
    whose objective is slow (0.41 to 0.42 s an evaluation). The latest
    first reach of the fit is 959 evaluations, on one draw.
    smooth_sd_refit is kept: off, its five design cases are 20 of 20
    SHORT-SILENT; on, 20 of 20 CORRECT-QUIET.

    The default stays at 16 starts, and no early stop is added, because
    every cheaper rule loses maxima that only the last starts find.
    From each start's recorded end, replayed exactly on the corpus:
    k = 12 saves 0.25 of the starts' time and makes 11 draws worse
    (right 72, silent 21); k = 8 saves 0.51, 13 worse; k = 4 saves
    0.76, 34 worse; stopping after 2, 3 or 4 starts reach the fit saves
    0.62 to 0.78 and makes 18 to 41 worse; stopping when the first 2 or
    4 starts all reach saves 0.75 or 0.08 and makes 33 or 11 worse.
    What a rule loses is silent: in the habit vignette the check moves
    31 per-participant fits from the vignette's own starts, 0.003 to
    17.24 higher, so its dAIC table changes with the check; with
    starts = 0 those first fits stop at code 0, 24 of the 31 with no
    warning at all. The cost is documented under `starts` instead: a
    smaller `starts`, or 0, for a slow model the default check did not
    move.

    The habit vignette no longer hides fit_20's warnings: its start
    check finds a higher point, but the fit from there does not
    converge, so frm() reports the fit from the vignette's start as
    short, and the vignette says why.

    Test fixtures whose subject is a short stop, a fit read only for its
    frame, or a layout whose higher point frm() does not place at a
    maximum run with starts = 0, each with its reason. Fixtures whose
    pin only hid a refit that is not at a maximum run with the check.

    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
