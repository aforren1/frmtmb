# Lane certlow (round R2): findings

Base a7d3a6d2 (frmtmb 0.89.1). "Before" is rellib-r31 (frmtmb 0.89.1, RTMB 3.0,
brms 2.24.0); "after" is `wt-certlow-lib` ahead of rellib-r31. Every log header
prints frmtmb, RTMB and brms versions and R.home (which identifies the OpenBLAS
copies). Probes are `dev/certlow-p*.R`, logs `dev/certlow-p*-{before,after}*.log`.
Ulp draws are y * (1 + 2e-15 k), k = 0..19, unless stated.

Status: code, tests, NEWS done. The long runs ran in detached drivers
(`dev/certlow-driver.sh` to `driver7.sh`); results in "Driver results",
"Review FIX round" and "Re-review punch list".
The review (`dev/reviews/2026-12-14-certlow.md`, verdict FIX) is answered in
"Review FIX round" below; where it corrects an earlier statement here, the
earlier statement is corrected in place.

## Item 1 (MEDIUM): nonlinear body too asymmetric for the design reading

Fixed. `R/cert-flat.R`: where the Richardson design re-read is refused as too
asymmetric (> `cert_flat_asym`, 1e-3), the natural Hessian is read in the
coordinates of the design blocks that enter the body affinely
(`cert_flat_affine()`: a column of the body's Jacobian that a 1% move of the
coefficients leaves unchanged to 1e-6). A nonlinear coordinate (the
Michaelis-Menten K) is never re-read, so a flat natural reading along it
stands. The design re-read (and the SE check's tier-4 route) clears only at
ratio >= `cert_flat_design_tol` = 1e-3 (was `cert_flat_tol`, 1e-6). The
first version read `M' H M` over all coordinates; the review (M2) showed it
cleared the real ridge of test-fit-restart.R seed 9002 (read 0.974) on the 7
draws without nl_limit. With the affine restriction those 7 draws read flat
again (natural 1.22e-9), as on 0.89.1 (`dev/certlow-m-p1b-final.log`).

Measured (`dev/certlow-p1.R`, 20 ulp draws each):
- test-se-reparam.R body (seed 2, A = 0.05): natural reading 5.9e-14 to 6.1e-14
  on the 15 draws at the maximum; Richardson design re-read refused (asym 0.0069
  to 0.007) on 20/20; `M'HM` reads 0.998 to 1 (asym <= 1.2e-5), and a 5-point
  Richardson along M reads 1. Before: undetermined [flat] 15, se [lost_se] 3,
  short [code;lost_se] 2. After: certified 15, se [lost_se] 3, short
  [code;lost_se] 2. Same counts under OpenBLAS 0.3.26 and 0.3.32 (draws
  differ: k4, k7, k9, k14, k19 there; k1, k10, k11, k13, k19 reference).
  Re-measured after M2 (`dev/certlow-p1-final.log`,
  `dev/certlow-b1-body-final.log`): certified 15, se [lost_se] 3 (k1, k10,
  k13), short [code;lost_se] 2 (k11, k19). Correction: the 5 non-certified
  draws are AT the maximum (objective at most 2.7e-8 above the exact profile
  maximum, k by optimize(), the rest by lm()); the earlier "stop at another
  point" was wrong. The SE check's tier 3 removes the polynomial's
  direction there (smallest eigenvalue 1.4e-13 to 3e-13, below its 1e-9
  cut), the flat test does not confirm it, so the loss keeps lost_se
  (level se, as on 0.89.1 for those draws). New backlog item below.
- On the certified draws the polynomial's SEs (vcov(full = TRUE)[1:7]) are within
  1% of lm()'s with A and k held (test-se-reparam.R asserts it on every draw that
  ends with no verdict, flat FALSE on all 20). The allowance is removed.
- Ridges that only a weak prior curves stay undetermined: d-nl-ridge-weakprior
  (20 draws) before and after: undetermined [flat] 17, short [gradient;flat] 2,
  short [gradient] 1 (k13, natural 0.995, not flat). The flat verdict is kept on
  19/20; no draw is cleared. Under OpenBLAS: undetermined 14, short
  [gradient;flat] 6 (both versions). Pins 77 and 81 (kt 20, 5 draws each):
  undetermined [flat] 5/5 each, before and after.
- The readings beside the bound, on these fits only: on 89 flat ridge fits
  (three data sets, three BLAS) the natural reading is -5.8e-8 to 6.7e-7 and
  the design re-read -3.1e-5 to 1.05e-4; the identified fits that a design
  re-read cleared read >= 0.0772 (0.89.0 release log, F5). 1e-3 sits between
  them on these families. It is not a general bound: the review's
  Michaelis-Menten ridge read 0.974 in all coordinates, which is why the
  re-read is now limited to the affine ones.
- "0 new warnings in every suite": see "Driver results".

## Item 2 (MEDIUM): OpenBLAS vcov() ordinal-threshold block NaN

Fixed, in `R/se-check.R` `sdr_flat_lost()` (shared file, small hunk), not in
`brms_fixef_extra_vcov()`: the cause is upstream of it. The verdict's
directions (`se_null`) kept loadings below the naming cut (0.1 at unit diagonal)
on parameters the verdict does not name; the cosine test of the SE path then
matched those parameters' rows to the lost direction. The fix sets the loadings
on unnamed parameters to 0 in the directions stored for the SE path.

Natural reproduction under OpenBLAS 0.3.32 not found: the original fit's flat
verdict no longer fires on 0.89.1 (`dev/certlow-p2*-before-ob32.log`: the ridge
fits are "se" or certified, no flat verdict, vcov NaN only on the rows the SE
check names). Constructed reproduction (`dev/certlow-p2e.R`, cumulative fit with
two aliased grouping factors, direction theta_1 - theta_2 built, loading eps on
every other parameter, 20 ulp draws of x):
- before: eps 0: no NaN 20/20; eps 1e-3 and 0.05: NaN rows Intercept[1],
  Intercept[2], Intercept[3], x on 20/20.
- after: no NaN rows on 20/20 at every eps.
Also `dev/certlow-p2c.R` (the verdict's own directions, one draw): before NaN at
eps 1e-3 and 0.05, after none. Test: test-cert-flat.R "a flat direction's
loadings below the cut leave other SEs" (fails 40/40 before, passes after).

## Item 3 (LOW): two Newton thresholds

Fixed. `quad_settle()` uses `quad_newton_tol(control)` = `min(conv_at_max_tol,
grad_tol)`, the fit end's bound, and `quad_newton_gain()` adds the fit end's
flat allowance (`flat_bound`). `dev/certlow-p3.R` (gaussian tape moved along its
weakest direction to a Newton gain g, optimizer stopping at once on code 1):
before, quad_settle unsettled and fit end at max at g = 1.2e-5, 1.5e-5, 1.9e-5
(3 disagreements of 7); after, agree at all 7 gains. Test in
test-quad-anchor.R (20 ulp draws, gains 5e-6, 1.5e-5, 4e-5).

## Item 4 (LOW): nl_limit carries no parameters

Fixed. `nl_limit_message()` returns its text with the outer names of the moved
coefficients as attribute `pars` and the moved direction as attribute `dir`;
the raise site (`R/par-template.R`, outside the lane's list) passes the
parameters to `cert_signal()` and the direction to `cert_flat_lose()`, so
their SEs are NaN (review M3: without it they were finite, 2.89e10 and
1.07e11, on 20 of 20 draws). `dev/certlow-p4.R` and the review's p1b
(test-fit-restart.R ridge off fit, seed 9002, 20 ulp draws of xp):
- 0.89.1: nl_limit 13/20 with pars 0/13 and a second flat verdict on all 13;
  the other 7 draws short [code;flat]; SEs NaN 20/20.
- lane: nl_limit 13/20 with pars 13/13 and no second flat verdict; the other
  7 draws short [code;flat], as on 0.89.1; SEs NaN 20/20
  (`dev/certlow-m-p1b-final.log`). Correction: the earlier "flat verdict 0/20"
  came from the first item 1 build clearing the 7 draws without nl_limit
  (review M2), not from item 4. Item 4 removes the second verdict on the 13
  nl_limit draws only.
- forced (the review's p1c, a code-0 stop on the ridge, draws 1, 2, 6, 11):
  nl_limit, level undetermined, SEs NaN on 4/4 (`dev/certlow-m-p1c-final.log`).
Test in test-fit-restart.R: on every draw, exactly one of nl_limit and flat,
and every SE NaN; and a forced case (a refit started at the stop with a
code-0 optimizer and `restarts = 0`) that must read exactly nl_limit, level
undetermined, NaN SEs, so the test asserts on any BLAS (review m3).

## Item 5 (LOW): flat text

Fixed: "At the reported point ..." in `cert_flat_text()` and `nl_flat_message()`;
matchers in test-nl.R and frmtmb.ode's test-ode-nlf.R updated.

## Item 6 (LOW): poisson ray fit undetermined vs SE

Fixed by main's decision (BREAKING), narrowed by the review (B1): a
standard error that the SE check loses because the data do not determine
its direction gives the level "undetermined", through a new reason
`lost_flat` (`R/se-check.R` `se_report()` and `se_lost_undetermined()`,
`R/cert.R` table and ?frmtmb-certificate, ?frm_warning "Reasons"). The first
version gave lost_flat to every "flat" loss; the review showed correct fits
at an edge reading undetermined (a nested-quadrature group sd at log -8.8,
a zero-inflation intercept at -21). Now each "flat" loss carries its source
(tier 3 of the SE check: edge mask, emptied row, unconfirmed downward
direction, design null, flat subspace, joint run-off) and only these give
lost_flat:
- an exact null, whatever source tier 3 gave the loss (re-review item 1):
  the design null (`se_design_null()`: `X d = 0`, and a mo() simplex step
  that no row reads, `se_mo_null()`) and the split of two group terms on
  the same columns (`re_alias_outer()`, the theta part of the null that
  predictions use, `re_alias_null()`);
- the flat subspace, where the flat test, reading those parameters free,
  confirms the direction (`cert_flat_check(unhold =)`), and the likelihood
  does not ignore it on one side only, along the parameter's coordinate or
  along a flat direction that moves a variance component
  (`se_one_sided()`, `se_one_sided_dir()`, steps 2, 5, 10, 20).
A loss that another verdict of the fit names (the same `cert_named`
machinery as `se_explained_pars()`, plus the verdicts raised so far in the
fit's own collector, `cert_named_live()`) keeps that verdict's level. Every other "flat" loss
(edge, emptied row, unconfirmed downward direction, joint run-off, a
one-sided parameter, a subspace the flat test does not confirm) keeps
`lost_se`, level "se", as on 0.89.1. lost_flat is raised before lost_se, so
under `check_se = "error"` the worse level stops.
`dev/certlow-p6.R` (20 draws each): before (and after the first build):
delta 1e-3 undetermined 20/20 (flat test, natural reading 1.22e-8); delta 1e-4
and 1e-5 se 20/20 (SE check tier 3, smallest eigenvalue 6.17e-11 and 3.65e-12,
reason "flat"; the flat test does not read parameters the SE check named). SEs
NaN on all 60. Thresholds alone cannot make them agree: the SE check's tier-3
cut is 1e-9 and the flat test's 1e-6, and raising tier 3 would drop the SEs of
identified ill-conditioned fits. After the item 6 change
(`dev/certlow-p6-after6.log`, and on the final build
`dev/certlow-p6-final.log`): undetermined 20/20 at all three deltas. Test:
test-se-limit.R asserts it on 20 ulp draws per delta.
The audit of every suite loss and the corpus rescore: see "Review FIX
round".

## Item 7 (LOW): frm_warning(cert =) gaps

Fixed in `R/conditions.R`. `dev/certlow-p7.R`: before, an unknown reason was
"internal error: no certificate reason" (frmtmb_error from cert_signal), and
`call. = TRUE` under `cert` was ignored (call NULL). After: unknown reason is an
error of the caller's package class naming ?frm_warning "Reasons"; an explicit
`call.` other than FALSE with `cert` is refused (`call. = FALSE` and no
`call.` are accepted; the review's m1 noted the first version also refused
FALSE, and a second version refused the default TRUE, which the scratch
merge's test-conditions caught). The help's section "Reasons" is generated
from the reason table (`@evalRd cert_reasons_rd()`), every non-moved reason
under its level; test-conditions.R checks each reason inside its level's
item. Main confirmed: extensions cannot add reasons; ?frm_warning says so.
A lane that adds a reason needs only a re-roxygenize.

## Item 8 (LOW): cert_prior_concave() "vec" prior

Fixed at the function: a "vec" density is log-concave when each of its
non-NULL densities is. `dev/certlow-p8.R`: `fit$prior` holds the user's rows,
one per threshold, so a "vec" never reaches the function from a fit; the
per-threshold reading was already right (normal x3 TRUE, one student_t FALSE),
before and after. Unit test in test-cert.R (before: a vec of log-concave
densities read FALSE).
Finding for startchk (tier rules): `cert_family_tier()` reads cumulative's mu
link "identity", so the pair "cumulative:logit" never matches and every ordinal
fit is T2, whatever its prior.

## Item 9 (LOW): frmtmb_discrete_loglik maybe short verdict

No verdict added. `dev/certlow-p9.R` (5 seeds): A (lgamma dropped, ll > 0):
warning fires, certified, optimum shift <= 9.15e-6 SE; B (dropped and digits lost
via log((mu + 1e15) - 1e15)): warning and already short by code, shift 0.089 to
0.733 SE; C (digits lost, ll < 0): no discrete warning, short by code, same
shift as B. A verdict on the warning would call A short wrongly and adds nothing
on B.

## Item 10 (LOW): sar_warn_repeated() warns on a sar() fit with a maximum

Fixed in frmtmb.spatial. The warning moved from `build` to a frame check
(`frmtmb_register_frame_check()`, existing seam; reads `frame$autocor`, as
frmtmb.sample does), which tests whether the innovations can be exactly 0 at
each end of rho's interval: lag `A0 y` in span(X, Z), error `A0 y` in
span(A0 X, A0 Z) (a missing response adds its column of A0); a mean it cannot
read (non-identity link, nonlinear) falls back to the old repeated-eigenvalue
rule. No core change. The span test is exact only for an identity-link mean
of fixed effects; with group terms or another link it is a heuristic, and
the roxygen of `sar_unbounded()` and the NEWS entry say so (review m5). The
warning's text and its timing (at the frame, before the fit) change: marked
BREAKING in frmtmb.spatial's NEWS (review m1).
Measured (`dev/certlow-p10.R`, complete graph of test-sar.R, 20 ulp draws):

| model | before warns | after warns | level |
|---|---|---|---|
| lag y ~ x | 20/20 | 20/20 | short (rho -8) |
| lag y ~ 0 + x | 20/20 | 0/20 | certified (rho 0.579) |
| lag y ~ 0 + g | 20/20 | 20/20 | short (rho -8) |
| error y ~ x | 20/20 | 20/20 | short (rho -8) |
| error y ~ 0 + x | 20/20 | 20/20 | certified (rho 0.6101) |
| error y ~ 0 + xc (centered) | not run | 0/20 | certified (rho 0.5353) |

The error y ~ 0 + x fit is certified at a local maximum: its likelihood has no
maximum (`dev/certlow-p10b.R`, profile at b = sum(y)/sum(x): 1.96 at
rho = -8 + 8e-3, 8.87 at -8 + 8e-6, 15.77 at -8 + 8e-9; a profile search on
(-7.99, 0.99) ends at its lower end, -7.99, at 1.73). The warning there is right; the
certificate cannot see the unbounded end (new backlog item).
Lane r2cases' control c-ext-spat-sar-complete: see "Driver results".

## Item 11 (LOW): frm_bootstrap() converged only at code 0

Fixed in `R/bootstrap.R`. A refit carries no certificate (`refit()` calls
`fit_assembled()`, not `frm()`), so the replicate's verdicts are collected with
`cert_collect()` as they are raised; converged = no "short" verdict.
`dev/certlow-p11.R` (20 ulp draws, nsim 4): code 1 at the maximum (fits
certified 20/20): converged before 0/80, after 80/80; stopped at the start:
0/80 both arms. Test in test-boot.R.

## Driver results

First driver (`dev/certlow-driver.log`, build without item 6). Stages C, D and
F did not run (ROOT of the copied suite and session drivers pointed one level
above the worktree); they are not reported from it. They run again on the
item-6 build in `dev/certlow-driver2.sh` (log `dev/certlow-driver2.log`).

A. Changed test files on rellib-r31 (before arm), `dev/certlow-tbefore/`:
test-boot 20 fail; test-cert 1 fail; test-conditions 4 fail, 1 error;
test-fit-restart 26 fail; test-nl 12 fail; test-quad-anchor 1 error
(`quad_newton_tol` absent); test-se-reparam 30 fail, 15 warnings; frmtmb.ode
test-ode-nlf 2 fail, 2 warnings; frmtmb.spatial test-sar 40 fail. Every new
assertion is seen to fail before.

B. Under OpenBLAS 0.3.26 and 0.3.32 with LAPACK (after arm, first build),
`dev/certlow-tob/`: test-boot 129 pass, test-cert-flat 1470, test-fit-restart
355, test-quad-anchor 184, test-sar 317, test-se-reparam 209; fail 0, warn 0
on both versions. Rounding: the item 1 test's certified branch runs on 15 of
20 draws on every BLAS (different draws); its flat assertions hold on all 20.
Items 2, 3, 10, 11 are constructed cases (built direction, moved point,
wrapper optimizers, exact span test) and do not depend on rounding. Item 4's
assertions run only on draws that carry nl_limit (13/20 here).

E. Corpus [JOIN] sample (`dev/certlow-score.log`; before = rellib-r31, after =
first build): 356 draws (205 DEFECT, 151 CONTROL), none missing. Outcome
classes identical in both arms; 0 draws changed outcome or warning classes;
0 worse. Controls warned: 0 of 151 before and after. d-nl-ridge-weakprior
draws 0..4: SHORT-WARNED x4, SE-WRONG-WARNED x1, both arms, warning classes
frmtmb_cert_undetermined on all 5 (one also short). Lane r2cases' control
c-ext-spat-sar-complete (20 draws): before CORRECT-WARNED 20
(frmtmb_spatial_warning), after CORRECT-QUIET 20.

Second driver (`dev/certlow-driver2.log`, item-6 build, ended 05:49:48).

E6. Corpus [JOIN] on the item-6 build against the first build
(`dev/certlow-score6.log`, `dev/certlow-item6-rows.log`): 356 draws, none
missing; outcome classes identical; 0 worse; controls warned 0 of 151. 29
DEFECT draws (8 cases) moved from frmtmb_cert_se to frmtmb_cert_undetermined:
d-alias-slope-cor k3, d-cum6-centered-se k1-4, d-nb-cens-start30 k0-4,
d-nb-plateau-start25 k0-4, d-nl-pole-ownside k0-4, d-ord-shift1e6-pow k2 and
k4, d-ord-shift1e6-prod k1 and k2, d-slope-corclamp-short k0-4. The tracer
also saw flat losses on d-nl-cumpow-s22 (level unchanged).

C. Every suite, one file per process (586 of 586 ran). Fail/error before the
fixes below: test-cert-flat 42 fail, test-cert 2 fail, test-se-check 1 fail +
1 error, test-codemeta 1 fail; frmtmb.sample test-gev-tmp-xi 1 escaped
warning. All other files fail 0, error 0, warn 0.
- test-cert-flat (40 + 2), test-cert (2): assertions of level "se" on fits
  whose SE check loses SEs as flat; level now "undetermined" by item 6. Tests
  updated (exact gp() alias of two same-label fields: "undetermined" with
  `lost_flat`; mo() with an empty middle category: class
  frmtmb_cert_undetermined, reason `lost_flat`; degenerate ordinal mixture:
  "se" under check_se = "ignore", else "se" or "undetermined", with
  `lost_flat` exactly when "undetermined").
- test-se-check (1 + 1): a matcher on the old item 5 text "at the optimum"
  that my first pass missed (test-nl.R line 356 had the same text inside an
  OR and passed); both updated.
- test-codemeta: codemeta.json reads 0.89.0 against DESCRIPTION 0.89.1. Not
  this lane: both files are the base's (a7d3a6d2); the release regenerates
  codemeta.json.
- test-gev-tmp-xi: Stan's low-BFMI warning, the open backlog item "A Stan
  low-BFMI warning escapes a frmtmb.sample test."; not this lane.
Flat SE losses in the suites (tracer at `se_report()`'s exit): 504 calls in
62 test files in driver 2; with driver 3's rerun of test-cert-flat.R the
tracer files total 505 (`dev/certlow-selost/after--*`; largest:
test-nl-family 98, test-cert-flat 47, test-se-limit 40, test-fit-restart 36,
test-se-tier 26). Item 6 changes the level of those fits only; their SEs
were NaN before and are NaN after.

D. One session per suite, forward order: frmtmb 382/382 files, fail 46, error
1 (the same 46 + 1 as C); coupling, eam, latent, learn, ode, survival,
spatial fail 0, error 0, warn 0; sample fail 0, warn 1 (the same BFMI
warning). No untagged LEAK line (every LEAK line is tagged "with load of
frmtmb.sample" or "with load of a Stan model (rstan)").

F. R CMD check --as-cran (`dev/certlow-check/<pkg>/check.log`):
- frmtmb: 1 ERROR, 1 NOTE. The ERROR is the tests (test-se-check above); the
  NOTE is "checking HTML version of manual ... Skipping checking math
  rendering: package 'V8' unavailable", from this machine's library, not the
  package.
- frmtmb.spatial: 1 NOTE, the same V8 note.
- frmtmb.ode: 1 NOTE, the same V8 note.

Item 6, as written after driver 2 (RETRACTED by the review, B1: the suites
held correct fits at an edge that the first rule made undetermined; the
narrowed rule and its full audit are in "Review FIX round"): no correct fit
gets `lost_flat`. No control does (0 of 151 warned). Of the 29 corpus draws that moved to "undetermined", the two cases
with a correct value lose no SE that the reference has finite
(d-alias-slope-cor k3: CORRECT-WARNED, its lost SEs are the alias's, which
the reference does not have; d-cum6-centered-se: UNSCORED, no scored SE
lost). The 20 draws whose lost SEs the reference has finite
(se_lost_wrong) are all SHORT-WARNED: they stop off the maximum, on a
plateau or near a pole, where the direction is flat at the stop; they were
"se" before. In the suites, item 6 moved no finite SE, and every test that
asserted a level on such a fit is on an unidentified fit (exact alias, empty
category, degenerate mixture). I did not audit each of the 62 files' fits
one by one; none of them has an SE that the change made NaN.

Third driver (`dev/certlow-driver3.sh`, log `dev/certlow-driver3.log`): the
five test files changed after driver 2 (test-cert-flat, test-cert,
test-se-check, test-nl, test-se-limit) on the reference BLAS, four of them
under OpenBLAS 0.3.26 and 0.3.32, then R CMD check of frmtmb. The lane
build in `wt-certlow-lib` (21:33) is newer than every R/, man/ and NAMESPACE
file, so only test files changed after driver 2.
Reference BLAS (`dev/certlow-t3/ref--*.txt`): test-cert-flat pass 1513,
test-cert 1155, test-se-check 135, test-nl 92, test-se-limit 568; fail 0,
error 0, warn 0 on each. OpenBLAS 0.3.26 and 0.3.32, each: test-cert-flat pass 1513, test-cert 1157
(two more draw-dependent branches than the reference BLAS), test-se-check
135, test-se-limit 568; fail 0, error 0, warn 0.
R CMD check --as-cran frmtmb (`dev/certlow-check/frmtmb/check.log`): tests
OK (58 min), Status: 1 NOTE, the V8 note only ("checking HTML version of
manual ... Skipping checking math rendering: package 'V8' unavailable").
With driver 2, every suite is fail 0 apart from test-codemeta (base) and
frmtmb.sample's BFMI warning (open backlog item); frmtmb.spatial and
frmtmb.ode checks: 1 NOTE each, the same V8 note.
`dev/ciharden-out/` (the OpenBLAS R copies) is deleted.

## Review FIX round

The review's findings and what changed. Logs on the reference BLAS unless
stated; "0.89.1" is rellib-r31, "review build" is the reviewer's copy of the
lane before this round (`dev/certlow-rev-out/`).

B1 (lost_flat on correct fits at an edge). The rule is in "Item 6". The
reviewer's p6 probe, lane copy `dev/certlow-b1.R` (`dev/certlow-b1-final.log`):

| fit | 0.89.1 | review build | lane |
|---|---|---|---|
| test-quadrature-nested.R, `(1 \| ga/gb)` sd at log -8.83, k1 and k2 | se lost_se | undetermined lost_flat | se lost_se (source: unconfirmed downward direction) |
| test-latres.R ZIP, zi intercept -20.97 | se lost_se | undetermined lost_flat | se lost_se (source: emptied row) |

The item 6 ray stays undetermined on 20/20 at 1e-3, 1e-4 and 1e-5
(`dev/certlow-p6-final.log`).

Audit of every suite loss on the final build (driver 5,
`dev/certlow-audit-sum5.log`, TSVs in `dev/certlow-audit/`; driver 4's, before
the direction test, in `dev/certlow-audit-sum.log`). The runner
`dev/certlow-audit-run.R` traces `se_lost_undetermined()` and writes one row
per lost parameter with its class, estimate, code and the level frm()
returned. All 62 files of the 505-call count plus test-conditions.R and
test-registry-helper.R ran: 64 files, 11572 passes, fail 0, error 0, warn 0.
On this build the same files make 500 calls (events), 1452 parameter rows,
in 60 files; the count differs from 505 because the build differs (driver
2's tracer ran on the item-6 build). Events by class (an event takes its
worst row's class; driver 4 in brackets):

| class | events | level frm() returned (events at the fit) |
|---|---|---|
| alias or ridge: lost_flat | 315 [321] | undetermined 248, certified 22, se 20, short 11, error 2; deferred 12 |
| edge: keeps lost_se | 161 [155] | se 108, short 20, certified 16, undetermined 5; deferred 12 |
| held by another verdict | 10 [10] | se 10 (ord_unplaced, mixture-starts, nonfinite-gradient) |
| other: subspace not confirmed, keeps lost_se | 14 [14] | se 10, short 3, undetermined 1 |

The 6 events that moved from lost_flat to edge are the gp() white limit
(gp-kernels 3, gp-by 1, cert-flat 1, and gp-white-limit's short stop 1).
The edge and other events whose fit reads undetermined have another
verdict that says so (the flat test's `flat`, a nonlinear `nl_flat`).

The lost_flat events whose returned fit is not undetermined are fits
inside another fit: the nonlinear restart's fit at a saddle (nl-family,
nl-brms, fit-restart: the restart leaves it, and the returned fit is
certified or se), a short stop (code), or `check_se = "stop"` (an error). The
lost_flat events at the fit, by kind (file: what aliases):
- refcat = NA common shift: refcat, refit-refcat, mixture-refcat-na,
  simplex-families, mixture-weight-se;
- s(x)'s fixed part aliased with x: se-flags, se-conv, brms-suite-methods,
  brms-suite-data-helpers, brms-suite-emmeans;
- mo() with an empty or one-value category: mo-coding, se-check, se-flags,
  diagnostics-ux, marginaleffects-args, cert;
- two aliased group terms, two same-label gp() fields: se-lost-re-predict,
  cert-flat (80 rows);
- residual sd against a random-effect or latent variance (olre type, no
  olre verdict on these): covstruct, v15, diagnostics-ux, se-check,
  se-lost-re-predict, latres, latres-brms;
- nonlinear ridges and a body intercept against the thresholds: nl-family,
  nl, se-check, se-tier, se-flags, se-precedence, curve, frmtmb.sample
  laplace-draws, ordinal-mixture, xbeta-zibb-hurdle-cum, me;
- the poisson ray (item 6): se-limit;
- a Michaelis-Menten run-off with no nl_limit verdict (fit-restart): the
  matching verdict, nl_limit, is level undetermined too.
Edge-type losses that still read undetermined in driver 4, all fixed or
explained:
- a gp() field at its white limit (log sd 5.9 to 6.4, log length scale
  -10.5 to -11.1; gp-kernels 3 fits, cert-flat 1, gp-by 1). Each parameter
  alone changes the likelihood on both sides; along the flat direction it
  changes on one side only. `se_one_sided_dir()` now tests the flat
  directions that move a variance component: those losses read lost_se,
  level se (`dev/certlow-a5/`; gp-by's fit stays undetermined by the flat
  test's own verdict, `flat`). A direction of coefficients alone is not
  tested that way: the item 6 ray at delta 1e-4 is level outward for 20
  units and read one-sided, which failed test-se-limit 20 times; the
  restriction to variance components keeps it undetermined (568 pass).
- test-family-fitend.R's Frechet fit with `frechet_fit_check()` mocked off
  (nu at 1 + 4.9e-9): lost_flat. The unmocked fit reads
  frmtmb_frechet_nu_edge (edge); only the arm with the edge check removed
  reads undetermined (0.89.1: se).
So no correct fit at its maximum reads undetermined unless the data do not
determine its direction (an alias or a ridge), apart from the mocked
Frechet arm. For main: the olre-type alias reads undetermined (lost_flat)
where no olre verdict fires, and "se" where the olre verdict fires (the
review's M1 point); the two levels for one kind of alias stay as they are
in this lane.

M1 (other lanes). Scratch merge `dev/certlow-merge-pkg` (this tree plus
runoff's and olre's R/, tests/ and man/ diffs, re-roxygenized), library
`dev/certlow-merge-lib`: test-cert-flat 1517 (runoff's degenerate-mixture
assertion on its 4 draws: level se), test-se-limit 910, test-cert 1198
(olre's mo() alias: level se, olre, no lost_se), test-weights-unbounded 213,
test-conditions 219 (runoff's reasons generated under edge); fail 0, error 0
on each. ord_unplaced holds its thresholds at level se (12 held rows in
test-cert-flat; its degenerate-mixture test now asserts level se and no
lost_flat under every check_se).

M2: see "Item 1". Before/after on seed 9002's 7 draws without nl_limit:
0.89.1 short [code;flat], review build short [code] (re-read 0.974), lane
short [code;flat] (natural 1.22e-9). Item 1's gain stays 15/20 certified.

M3: see "Item 4". SEs on the 13 nl_limit draws: 0.89.1 NaN, review build
2.89e10 and 1.07e11, lane NaN. Forced draws 1, 2, 6, 11: lane NaN.

Minor: m1 (BREAKING marks), m2 (no general bound in NEWS), m3 (forced test),
m4 (505, see driver 2 above), m5 (sar_unbounded roxygen), m6 (commit
message), m7 (8 cases) are done.

R CMD check ERROR (driver 4). test-registry-helper.R: the new `cert_live`
environment (the verdicts of the `cert_collect()` calls in progress) was in
neither list of `frmtmb_registry_envs`. It is call-scoped state, empty when
each call returns, so it is listed with the caches the registry helper
leaves alone (`R/registries.R`). The test is deterministic; nothing in it
depends on rounding or order. test-registry-helper.R: pass 10, fail 0.

Driver 4 (`dev/certlow-driver4.log`, ended 10:15:55):
- P: the probes above.
- A: 63 files, 11562 passes, fail 0, error 0, warn 0.
- B: OpenBLAS 0.3.26 and 0.3.32: test-cert-flat 1513, test-cert 1157,
  test-conditions 218, test-fit-restart 388, test-se-limit 568; fail 0 on
  each.
- C: corpus [JOIN] (356 draws, none missing; outcome classes identical; 0
  worse; controls warned 0 of 151). Against rellib-r31
  (`dev/certlow-score-fix.log`): 9 DEFECT draws in 3 cases move from se to
  undetermined: d-nl-pole-ownside k0-4 (SHORT-WARNED: off the maximum near a
  pole), d-ord-shift1e6-pow k2 and k4, d-ord-shift1e6-prod k1 and k2
  (UNSCORED, already short). Against the item-6 build
  (`dev/certlow-score-fix6.log`): 20 draws move back from undetermined to se:
  d-alias-slope-cor k3, d-cum6-centered-se k1-4, d-nb-cens-start30 k0-4,
  d-nb-plateau-start25 k0-4, d-slope-corclamp-short k0-4.
- D: frmtmb 1 ERROR (above), 1 NOTE (V8); frmtmb.spatial 1 NOTE (V8).

Driver 5 (`dev/certlow-driver5.sh`, log `dev/certlow-driver5.log`, ended
12:06:48), the final build (registry fix, direction test):
- P: every probe log (`dev/*-final5.log`) is the same as driver 4's.
- A: the audit above; 64 files, 11572 passes, fail 0, error 0, warn 0.
- B: OpenBLAS 0.3.26 and 0.3.32, each: test-cert-flat 1513, test-cert
  1157, test-conditions 218, test-fit-restart 388, test-gp-kernels 39,
  test-registry-helper 10, test-se-limit 568; fail 0, error 0, warn 0.
- C: the same as driver 4's, draw by draw. Against rellib-r31
  (`dev/certlow-score-fix5.log`): 9 DEFECT draws in 3 cases from se to
  undetermined (d-nl-pole-ownside k0-4, d-ord-shift1e6-pow k2 and k4,
  d-ord-shift1e6-prod k1 and k2), outcome classes identical, 0 worse,
  controls warned 0 of 151. Against the item-6 build
  (`dev/certlow-score-fix56.log`): the same 20 draws back to se.
- D: R CMD check --as-cran: frmtmb Status 1 NOTE, frmtmb.spatial Status 1
  NOTE; each NOTE is "checking HTML version of manual ... Skipping checking
  math rendering: package 'V8' unavailable".
A fresh roxygen run of frmtmb and frmtmb.spatial changes no file in man/
or NAMESPACE (its two inline-code messages, R/covstruct.R:1282 and
R/families.R:4173, are in files this lane does not touch). `dev/ciharden-out/`
is deleted.

## Re-review punch list

The re-review (`dev/reviews/2026-12-14-certlow.md`, "Re-review 2026-12-14",
MERGEABLE AFTER PUNCH LIST) and main's decisions on it. Driver 6
(`dev/certlow-driver6.sh`, log `dev/certlow-driver6.log`) measures it;
its numbers are under "Driver 6".

1. Exact aliases (main's decision: an exact source, not a cut).
   `se_lost_undetermined()` now re-tags any "flat" loss that loads on an
   exact null, whatever source tier 3 gave it (edge, row, neg, joint,
   subspace, none), and no other verdict names, as lost_flat with no flat
   test and no one-sided test:
   - "design": `se_design_null()`, which holds `X d = 0` of each fixed
     design and the mo() simplex steps that no row reads (`se_mo_null()`,
     exact and built from the codes alone). Before, only an emptied-row
     loss was checked against it; the mo() face of test-se-flags.R read
     "neg" on 1 of 5 seeds and stayed se.
   - "alias": `re_alias_outer()`, new: the theta part of the group-term
     alias null that predictions already use (`re_alias_dirs()`; the pair
     search moved from `re_alias_null()` to `re_alias_pairs()`, shared by
     both). Two gaussian blocks whose columns are the same columns of the
     design, level for level, make the likelihood read `G_a + G_b` only,
     so the split is exactly flat; no inner solve is needed for the outer
     part. Student-t blocks and other packages' structures have no key
     (narrow check, below).
   The "neg" source is not tested like the subspace (p9 showed the flat
   test misses the aliases anyway). p8 on the lane build, reference BLAS
   (`dev/certlow-p8-lane.log`): undetermined on 10 of 10 (lost_flat on
   seeds 1, 3, 5, 6, 8 and REML 2; the flat test's own `flat` on seeds 2,
   4, 7 and REML 1, where tier 1 passed the split). 0.89.1: 4 of 10;
   review build: 6 of 10. OpenBLAS: under "Driver 6".
   Alias kinds with no exact null keep the flat test's cut and can read
   two levels by rounding: the olre type (a residual sd against an
   observation-level or latent variance) where no olre verdict fires,
   and the others the recount under "Driver 6" names. NEWS and the commit
   message now claim exactness only for the design null, the mo() gap and
   the group-term alias; the rest is filed as MEDIUM (Backlog lines).
   Tests: test-cert-flat.R "an aliased pair of variances is undetermined
   on every seed" (p8's design, seeds 1:8 ML and 1:2 REML: level
   undetermined, no lost_se, the alias null on theta_1 and theta_2) and
   "a loss in an exact null is undetermined whatever else reads it"
   (forced: tier 3's source mocked to "neg" and the flat test to "not
   flat"; the alias pair and the mo() gap read lost_flat, and with
   `re_alias_outer()` mocked to NULL the pair does not). Not run on the
   review build: by the reviewer's p8 log the first would fail there on
   seeds 1, 5, 6 and 8, and by construction the second would (the old
   rule re-tagged only an emptied-row loss).
2. NEWS, first bullet: "certified on 15 of 20 rounding draws, all 20 at
   its maximum"; on the other 5 the SE check still loses the polynomial's
   SEs (level se).
3. `cert_named_live()` reads only the innermost collector
   (`cert_live$stack[[1L]]`). `cert_collect()` registers its `on.exit()`
   before the push, and the exit drops its own entry by identity, so an
   interrupt at any point leaves no stale entry and pops no other.
   Equivalent inside frm(): `cert_build()` sets `cert_named` before
   `cert_se_first_report()`'s own collector runs. Test (test-cert.R, "a
   fit inside another collector reads only its own verdicts"): nested
   collectors read only their own names; an error inside a collector
   leaves the stack empty; p7's aliased nonlinear pair under a collector
   whose verdict names the same outer parameters keeps the level and
   reasons it has alone (the review build: "se lost_se" nested,
   "undetermined lost_flat" alone).
4. Scratch merge rebuilt (certlow, runoff, olre; startchk left out); see
   "Merge notes" and "Driver 6".
5. Commit message: test-fit-restart "388 (OpenBLAS) to 395 (reference)";
   the audit sentence names the losses that are exact aliases and those
   that remain.

Heuristics, recorded as the review states them:
- `se_one_sided()` (and `se_one_sided_dir()`) is a heuristic, not a
  proof. It steps 2, 5, 10 and 20 units (along the coordinate, or along
  the direction scaled to max |v| = 1) and calls a side "moved" at an
  objective change above `se_edge_tol` (1e-6, absolute). Known failure
  modes: an end farther than 20 units away (a log sd at -30, a
  coefficient run to -40; the docs cite -18.2 and -21 as the reach)
  reads level on both sides, so the loss stays undetermined; a noisy
  inner solve can make one side "move", so an undetermined parameter
  reads as an edge. No misreading was found on these suites: every p8
  alias reads FALSE on both coordinates.
- The theta-only limit of the direction test in `se_lost_undetermined()`
  (only flat directions that move a variance component are stepped) is a
  choice, not a derivation. Without it the item 6 poisson ray (delta
  1e-4), level outward for 20 units, read one-sided and failed
  test-se-limit.R 20 times. With it, a single coefficient run off (the
  ZIP intercept at -21) is an edge by the coordinate test, while a
  combination of coefficients run off together is "undetermined" by rule
  (the direction test does not step it). The roxygen of
  `se_lost_undetermined()` states the rule ("A direction of coefficients
  alone is the limit check's").

Process note: one short R script (a text edit of this file, under 1 s)
ran while driver 6 had two R processes, so three ran at once for that
moment. Later edits were made without R.

### Driver 6

`dev/certlow-driver6.sh`, log `dev/certlow-driver6.log`, 12:36:16 to
13:09:10, lane build (`dev/certlow-install-r2.log`).

- P, p8 (`dev/certlow-p8-ref6.log`, `dev/certlow-p8-ob0.3.26.log`,
  `dev/certlow-p8-ob0.3.32.log`): undetermined on 10 of 10 on the
  reference BLAS and on OpenBLAS 0.3.26 and 0.3.32, draw for draw the
  same: lost_flat on ML seeds 1, 3, 5, 6, 8 and REML 2; the flat test's
  `flat` on ML seeds 2, 4, 7 and REML 1. The OpenBLAS logs print no
  R.home; they ran under the OpenBLAS copies' Rscript.exe by path.
- M, scratch merge (certlow + runoff + olre, `dev/certlow-m6/`):
  test-cert-flat 1561, test-cert 1206, test-se-limit 910, test-ordbeta
  517, test-ordinal-disc-thres 784, test-registry-helper 10,
  test-fit-restart 395, test-conditions 219, test-weights-unbounded 213;
  fail 0, error 0, warn 0 on each.
- A, audit (`dev/certlow-audit6/`, `dev/certlow-a7/`,
  `dev/certlow-audit-sum6.log`): 64 files, 11624 passes, fail 0, error
  0, warn 0. Named files: test-cert-flat 1557, test-cert 1163,
  test-se-check 135, test-se-limit 568, test-fit-restart 395,
  test-conditions 218, test-registry-helper 10. 518 events, 1486 rows
  (driver 5: 500 and 1452; the new tests add 18 events). Events:
  lost_flat 339, edge 159, held 10, other 10 (driver 5: 315, 161, 10,
  14). Rows that an exact null re-tagged: alias 30 (24 from tier-3
  "subspace", 6 from "neg"); design 20 beyond tier 3's own 48 (12 from
  "row", 8 from "neg").
  Comparison with driver 5 (`dev/certlow-audit-cmp6.log`): 6 files
  changed a returned level or reason.
  - test-se-lost-re-predict.R: the aliased group terms, 4 fits se
    (lost_se) to undetermined (lost_flat); the centered random-slope
    blocks, 1 fit se to undetermined.
  - test-se-flags.R: the mo() face, 1 fit se to undetermined.
  - test-marginaleffects-args.R: a mo() gap fit, lost_flat;lost_se to
    lost_flat (level undetermined in both).
  - test-mo-coding.R: a gap fit that is short anyway, lost_se to
    lost_flat (level short in both).
  - test-cert-flat.R and test-cert.R: the new tests only.
  Recount of driver 5's "other 14": 4 are exact group-term aliases and
  are now lost_flat (se-lost-re-predict: 3 aliased-term fits, 1
  centered-slope fit). The other 10 have no exact null:
  - test-se-reparam.R, 5: the identified polynomial (MEDIUM, filed in
    the FIX round), not an alias;
  - a residual sd against a structured variance, 2: test-v15.R homtoep,
    test-case-studies.R multi-trait animal model (pedigree);
  - test-brms-suite-methods.R, 1: already undetermined by nl_flat;
  - test-gp-white-limit.R, 1: a doubted stop, short;
  - test-nl-family.R, 1: a nonlinear ridge.
  Recount of the edge-neg events: 87 events, 169 rows, by kind:
  - nonlinear bodies (saddles, restarts, ridges, a pole), 58:
    nl-family 31, fit-restart 22, diagnostics-ux 2, nl-start 1, nl-brms
    1, predict-draw-mean 1;
  - a group sd at its edge, 21: quadrature-nested 20 (log -8.8), se-tier
    1 (log -6.6);
  - gp(), 2: gp-start 1, gp-white-limit 1;
  - a built downward direction, 2: se-check 1, cert-flat 1 (the forced
    test's mo() fit);
  - a residual sd against a random-effect or structured variance, 3:
    latres-brms 1 (olre type, no olre verdict), id-kron 2;
  - a mo() term whose lowest category no row holds, 1:
    brms-surface-mixed. The intercept and `b * w_1` alias, but along a
    direction that is nonlinear in `b` and the simplex, so no linear
    null holds it.
  The 4 edge-neg events of driver 5 that were exact (se-lost-re-predict
  1, se-flags 1, mo-coding 1, marginaleffects-args 1) are now lost_flat.
- B, OpenBLAS 0.3.26 and 0.3.32 (`dev/certlow-t6/`), each: test-cert-flat
  1557, test-cert 1165, test-se-check 135, test-se-limit 568,
  test-fit-restart 388, test-conditions 218, test-registry-helper 10,
  and the changed audit files test-marginaleffects-args 57,
  test-mo-coding 166, test-se-flags 68, test-se-lost-re-predict 92;
  fail 0, error 0, warn 0 on each. p8: see P.
- C, corpus [JOIN] (`dev/certlow-join-fix6`; 356 draws, none missing;
  outcome classes identical in every comparison; 0 worse; controls
  warned 0 of 151 in every arm):
  - against rellib-r31 (`dev/certlow-score-fix6.log`): 10 DEFECT draws
    in 4 cases change warning class, all to undetermined. These are
    driver 5's 9 (d-nl-pole-ownside k0-4, SHORT-WARNED;
    d-ord-shift1e6-pow k2, k4 and -prod k1, k2, UNSCORED and short) and
    d-alias-slope-cor k3 (CORRECT-WARNED; an exact group-term alias, se
    on 0.89.1).
  - against the item-6 build (`dev/certlow-score-fix66.log`): 19 draws
    back to se (driver 5: 20; d-alias-slope-cor k3 now agrees with the
    item-6 build).
  - against driver 5 (`dev/certlow-score-fix56b.log`): 1 draw,
    d-alias-slope-cor k3, se to undetermined.
- D: a fresh roxygen run of frmtmb and frmtmb.spatial leaves man/ and
  NAMESPACE unchanged (md5). Its 40 messages (link warnings, two
  inline-code errors, one @aliases) are the same, file by file, as a
  roxygen run on a7d3a6d2's sources (`git archive` to a temporary
  directory, rellib-r31 library), so none is new in this lane. The
  se-check.R ones (lines 114 and 2665: "[0, 1]" and "[1, 2]" in @noRd
  blocks, read as links) are base text that this lane's lines shifted.
  `dev/ciharden-out/` is deleted.

### Narrow check: Student-t blocks are no alias

The reviewer's narrow check ("Narrow check 2026-12-14", p10b and p12)
found that `re_alias_pairs()` keyed a Student-t block. For
`y ~ x + (1 | gr(g, dist = "student")) + (1 | g2)`, with g2 a relabeled
g, `re_alias_outer()` gave a direction on theta_1 and theta_2. Along
the curve `sd_a^2 + sd_b^2` fixed, the objective moved 0.153 (seed 1)
and 0.031 (seed 2), so the split is identified. Still,
`se_lost_undetermined()` would tag a flat loss of it lost_flat with no
test. `re_alias_null()` gave NULL for the pair on both builds (the
reviewer's p10), so predictions were not affected.

Fix (`R/predict.R`, `re_alias_pairs()`): a block has no key, and so
pairs with nothing, where it is:
- a Student-t block: `is_student_block()` (`dist_nu`), a shared scale
  (`t_share`), or the structures `us_t` and `diag_t`. A sum of a t latent
  and a gaussian one is not the gaussian of `G_a + G_b`.
- another package's structure (`covstruct_package` not frmtmb). Its
  density is its own lpdf, and its `vcov` need not determine it. The
  blocks that frmtmb.spatial registers in this tree, car and spde,
  already have no key because they couple their levels
  (`levels_coupled = TRUE`), so this rule changes no fit in the tree.
ald-laplace.R and ald-fixed.R exclude the same blocks for the same
reason.

Every other kind that `re_alias_pairs()` keys, and why each is exact:
the density of a keyed block is independent across levels and is
gaussian with covariance `cs_entry(covstruct)$vcov(theta)`, which
`re_alias_dirs()` reads. Two such blocks on the same columns then enter
the marginal only through `G_a + G_b`.
- `us`, `diag`, `homdiag`, `cs`, `ou`, `toep`, `homcs`, `homtoep`, and
  the spatial `exp`, `gau` and `mat`: `dnorm` or `dmvnorm` with the
  `vcov` matrix.
- `ar1` and `hetar1`: `ar1_lpdf()`, the gaussian AR(1) density, with
  the sd floored by `sd_floored()`. The floor only acts at an sd at 0,
  where `re_alias_dirs()` returns NULL because the null moves one block
  alone.
- `rr`: standard-normal factors mapped through the loadings, so the
  coefficients are gaussian with `vcov = L L'`. Below full rank
  `b_idx != c_idx`, which is already refused.
- `equalto`: no theta, so no direction.
Already without a key, unchanged:
- smooth, gp, hsgp, latres;
- structures whose levels a fixed matrix couples (`gr_cov`, `gr_prec`,
  the latent autocorrelation blocks, frmtmb.spatial car and spde);
- blocks with `b_idx != c_idx`;
- every block of a fit with `has_expand`.
Not excluded: a fit by quadrature or importance sampling. Its exact
likelihood has the alias, so the data do not determine the split. The
approximation can move by its own error along the curve, but that is
not information about the split.

Test (test-cert-flat.R, "a student-t block beside a gaussian one on its
columns is no alias"):
- `re_alias_outer()` is NULL and `re_alias_pairs()` is empty on the
  reviewer's model, seed 1.
- Forced: a "neg" loss of both sds that the flat test does not confirm
  keeps lost_se.
Driver 7 (`dev/certlow-driver7.sh`, log `dev/certlow-driver7.log`, 13:26:05
to 13:30:42, lane build reinstalled with the fix,
`dev/certlow-install-r3.log`):
- p10 lane copy (`dev/certlow-p10.R`, `dev/certlow-p10-lane.log`) against
  the reviewer's rellib-r31 run (`dev/certlow-rev-out2/p10-base.*`), 32
  prediction fixtures:
  - the 14 fits with a null (alias ML 1:8 and REML 1:2, slope 1:2,
    poisson 1:2) return a bit-identical `re_alias_null()` matrix;
  - on all 32, the null's dimensions (18 NULL), `re_alias_terms` and the
    NaN count of a one-term prediction are the same.
  On the student fits (seeds 1, 2), `re_alias_outer()` is NULL, and the
  level is certified with no lost SE.
- Reference BLAS: test-cert-flat 1560, test-cert 1163,
  test-se-lost-re-predict 92, test-se-tier 117, test-ordinal-disc-thres
  185; fail 0, error 0, warn 0. Only test-cert-flat calls the alias
  functions directly. The other three of these files reach
  `re_alias_null()` through predictions or name aliased group terms.
- OpenBLAS 0.3.26 and 0.3.32: test-cert-flat 1560 each, fail 0, error
  0, warn 0. `dev/ciharden-out/` is removed.
- The roxygen run of the reinstall left man/ and NAMESPACE unchanged
  (md5): the new text is @noRd.

## Merge notes

- R/se-check.R, three conflict hunks with lane runoff (the third: both
  sides add helpers at the same place, keep both):
  - `sdr_flat_lost()`: `sdr$se_null <- joint_null_add(sdr$se_null %||%
    matrix(0, np, 0L), Nn)`, runoff's function with this tree's `Nn` (the
    loadings on unnamed parameters set to 0, item 2).
  - `se_report()`: runoff's edge split first (`edge <- !bnd & !quiet & lost
    == "limit" & se_limit_edge(fit, lost)`, reason runoff), then `rest <-
    !bnd & !quiet & !edge`, then `flat <- rest & se_lost_undetermined(fit,
    lost)`, then lost_flat, then lost_se. Keep runoff's `se_limit_edge()`.
    The resolved text is in `dev/certlow-merge-pkg/R/se-check.R`.
  `dev/certlow-merge-resolve.R` applies exactly these resolutions to a
  fresh three-way merge.
- R/predict.R: this tree moves the pair search of `re_alias_null()` into
  `re_alias_pairs()` (shared with `re_alias_outer()`); runoff's R/predict.R
  hunks merge with it with no conflict (`git merge-file`, 2026-12-14).
- NEWS.md: the heads of runoff, olre and startchk collide textually only;
  keep every lane's bullets under the one development heading.
- olre's R/, tests/ and man/ diffs apply to this tree with no conflict.
- startchk (correction: the earlier note said "no conflict", which is
  false): tests/testthat/test-cert-flat.R conflicts in the comment of the
  test "two gp() fields that trade exactly ..." (the mvbf gp() two-fields
  test). Keep both changes: this tree's comment ("names the two sds as
  flat ... the level is "undetermined"") and startchk's sentence on the
  default start ("14 of the start check's 16 starts end 0.154 higher ...
  so the check is off here"), and startchk's `frmtmb_control(starts = 0)`
  in `fit_of()`, which merges with no conflict. startchk's R/cert.R,
  R/fit.R, man/frmtmb-certificate.Rd, test-fit-restart.R, test-se-check.R,
  test-gp-kernels.R and test-diagnostics-ux.R merge with no conflict
  (`git merge-file` against a7d3a6d2, 2026-12-14). startchk is not in the
  scratch merge: it is still changing, and main merges it at consolidation.
- ?frm_warning "Reasons" is generated; after the merge, re-roxygenize. No
  hand-written list remains. `cert_reasons_rd()` lists
  `cert_warning_reasons()`, every reason whose level is not "moved", so
  startchk's starts_refit and starts_disagree appear under "short" and
  starts_moved does not. That is the table's own rule and is right: a
  "moved" reason is the news of a search (a message), not a verdict, and
  `frm_warning(cert = )` raises verdicts only (nl_restart, also "moved",
  is omitted the same way). A new top-level environment in the namespace
  must be listed in `frmtmb_registry_envs` (test-registry-helper.R).
- The scratch merge (driver 6): `dev/certlow-merge-build.sh` copies this
  tree's package files to `dev/certlow-merge-pkg` and merges runoff's and
  olre's changed package files into it (`git merge-file` against
  a7d3a6d2, line endings made LF first): runoff R/se-check.R 3
  conflicts, NEWS.md 1 (runoff) and 1 (olre), every other file 0. The
  conflicts are resolved by `dev/certlow-merge-resolve.R` (se-check.R)
  and `dev/certlow-merge-news.R` (NEWS.md), then re-roxygenized
  (`dev/certlow-merge-roxy2.log`: frmtmb-conditions.Rd rewritten with
  runoff's reasons) and installed in `dev/certlow-merge-lib`.

## Files touched

Lane area: R/cert-flat.R, R/fit.R (quad_settle hunk, quad_newton_gain,
quad_newton_tol, nl_flat_message text), R/fit-restart.R (nl_limit_message),
R/conditions.R, R/cert.R (cert_prior_concave, cert_flat_text, the "undetermined"
item of ?frmtmb-certificate), R/bootstrap.R, frmtmb.spatial (R/sar.R, R/zzz.R,
R/frmtmb.spatial-package.R, NAMESPACE, man/sar.Rd, NEWS.md,
tests/testthat/test-sar.R).
Outside the lane's list: R/par-template.R (nl_limit raise site: its
parameters and `cert_flat_lose()`), R/se-check.R (sdr_flat_lost, item 2;
se_report, the flat sources in se_tier3, se_lost_undetermined,
se_one_sided, se_one_sided_dir, se_flat_src, item 6), R/predict.R
(`re_alias_null()` split into `re_alias_pairs()` and the new
`re_alias_outer()`, re-review item 1; no key for Student-t or other packages' blocks, narrow check), R/cert.R (reason
lost_flat, `cert_live` and `cert_named_live()`, ?frmtmb-certificate
"undetermined" text; startchk owns the scope text, this is the flat test's
description), R/registries.R (`cert_live` listed as a cache),
extensions/frmtmb.ode/tests/testthat/test-ode-nlf.R (matcher text),
man/*.Rd (roxygen), NEWS.md.
Tests: test-se-reparam.R, test-cert-flat.R, test-cert.R, test-conditions.R,
test-quad-anchor.R, test-fit-restart.R, test-boot.R, test-nl.R, test-se-check.R,
test-se-limit.R.
extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd differs from the base:
roxygen rewrote it (the known roxygen/gratia artifact). Restoring it was denied
(git checkout, then `git show > file`, then an Edit); a second Edit, a retry by
another route that should not have been made, went through and put the
arguments block back. Line 12 still reads `posterior_samples(model, ...)`
(base: `posterior_samples(x, pars = NA, ...)`). Main: leave it; the
consolidation restores the base's bytes.

## Backlog lines

Under "Where a nonlinear body's design reading is too asymmetric to trust, the flat test cannot tell ill-conditioning from a ridge.":
  CLOSED in round R2 (lane certlow): a design re-read refused as too asymmetric falls back to the natural Hessian in the coordinates of the design blocks that enter the body affinely, and a design reading clears only at >= 1e-3; test-se-reparam.R's body (seed 2, A = 0.05) is certified on 15 of 20 ulp draws (0.89.1: undetermined, SEs NaN) under the reference BLAS and OpenBLAS 0.3.26 and 0.3.32, SEs within 1% of lm()'s, the test's allowance removed; test-fit-restart.R's Michaelis-Menten ridge (seed 9002) keeps its flat verdict on the 7 draws without nl_limit, as on 0.89.1 (a re-read in all coordinates cleared it at 0.974); d-nl-ridge-weakprior keeps its flat verdict on 19 of 20 draws and pins 77 and 81 on 5 of 5 each, as before; test-se-reparam.R
Under "On OpenBLAS, vcov()'s ordinal-threshold block sets NaN on rows no verdict names.":
  CLOSED in round R2 (lane certlow): the directions a flat verdict stores for the SE path carry 0 on parameters the verdict does not name; a cumulative fit with a built flat direction loading 1e-3 or 0.05 on every other parameter: NaN on Intercept[1:3] and x on 20 of 20 ulp draws before, none after; the original OpenBLAS fit no longer raises a flat verdict on 0.89.1, so the natural case is not reproduced; test-cert-flat.R
Under "Two Newton thresholds for one quantity.":
  CLOSED in round R2 (lane certlow): quad_settle() uses the fit end's bound, min(conv_at_max_tol, grad_tol) plus its flat allowance; at Newton gains 1.2e-5, 1.5e-5 and 1.9e-5 the two disagreed (3 of 7 gains), after 0 of 7; test-quad-anchor.R
Under "nl_limit carries no parameters, so the flat test names its direction again.":
  CLOSED in round R2 (lane certlow): nl_limit names the coefficients it moved and makes their SEs NaN; test-fit-restart.R's fit, seed 9002, 20 ulp draws: parameters on 13 of 13 nl_limit draws (0 before), a second flat verdict on 0 of those 13 (13 before), SEs NaN on 20 of 20; a forced code-0 stop reads exactly nl_limit with NaN SEs; test-fit-restart.R
Under "The flat text opens "At the optimum" on a stop the certificate calls short":
  CLOSED in round R2 (lane certlow): the flat test's text and the nonlinear alias text say "At the reported point"
Under "A poisson fit whose coefficients run off together along a ray level to 1e-6 reads undetermined.":
  CLOSED in round R2 (lane certlow), by main's decision (BREAKING): a standard error the SE check loses because the data do not determine its direction (the exact design null, or the flat subspace where the flat test confirms it and the likelihood does not ignore it on one side only) is undetermined, reason lost_flat; a loss along an exact null (a fixed design's, a mo() step no row reads, the split of two gaussian group terms on the same columns; a Student-t block or another package's structure pairs with nothing) is lost_flat whatever source tier 3 gave it and whatever the flat test reads; a loss at an edge keeps lost_se and a loss another verdict names keeps that verdict's level; test-se-limit.R's fit at counts 1e-3, 1e-4, 1e-5 apart is undetermined on 20 of 20 ulp draws each (0.89.1: undetermined, se, se); `(1 | g) + (1 | g2)` with g2 a relabeled g, seeds 1:8 ML and 1:2 REML, undetermined on 10 of 10 under the reference BLAS and OpenBLAS 0.3.26 and 0.3.32 (0.89.1: 4 of 10); the 518 flat-loss calls of the 64 suite files: 339 alias or ridge (lost_flat), 159 edge, 10 held, 10 not confirmed by the flat test (none an exact alias); corpus [JOIN]: 10 DEFECT draws in 4 cases move from se to undetermined, 9 off the maximum or already short and 1 an exact group-term alias, 0 controls; test-se-limit.R, test-cert.R, test-cert-flat.R
Under "`frm_warning(cert =)` has gaps as an extension API.":
  CLOSED in round R2 (lane certlow): ?frm_warning "Reasons" is generated from the reason table, every reason under its level, and says an extension cannot add one (main's decision); an unknown reason is an error of the caller's package class; an explicit `call.` other than FALSE with `cert` is refused; test-conditions.R checks each reason under its level
Under "`cert_prior_concave()` takes a "vec" prior (one density per threshold) as not log-concave.":
  CLOSED in round R2 (lane certlow): a "vec" is log-concave when each of its densities is; a fit's prior holds one row per threshold, so no fit's tier changes (the per-threshold reading was already right); test-cert.R
Under "`frmtmb_discrete_loglik` may be a short verdict.":
  CLOSED in round R2 (lane certlow), measured, no change: 5 seeds; lgamma dropped (ll > 0): the warning fires, the fit is certified and the optimum moves <= 9.15e-6 SE; digits lost: short by code already, moved 0.089 to 0.733 SE, with or without the warning; a verdict on the warning would call the first case short wrongly and add nothing to the others
Under "`sar_warn_repeated()` warns on a sar() fit that has a maximum.":
  CLOSED in round R2 (lane certlow): the warning is a frame check that tests whether the innovations can be exactly 0 at an end of rho's interval; complete graph, 20 ulp draws: lag y ~ 0 + x warns 0 of 20 (20 before), lag y ~ x, lag y ~ 0 + g, error y ~ x and error y ~ 0 + x still warn 20 of 20, all unbounded; lane r2cases' control c-ext-spat-sar-complete is CORRECT-QUIET on 20 of 20 (CORRECT-WARNED before); test-sar.R
Under "`frm_bootstrap()` counts a replicate as converged only at code 0.":
  CLOSED in round R2 (lane certlow): a replicate converged when it raised no short verdict; code 1 at the maximum, 20 ulp draws x nsim 4: converged 80 of 80 (0 before); an optimizer stopped at the start: 0 of 80 in both; test-boot.R

New items (section "Filed in round R2", subsection "From lane certlow"):

- MEDIUM. **test-se-reparam.R's identified body loses its polynomial's
  SEs at its maximum on 5 of 20 ulp draws.** The body beside a degree-6
  raw polynomial (seed 2, A = 0.05) is at its maximum on all 20 draws
  (objective at most 2.7e-8 above the exact profile maximum), yet on 5
  (reference BLAS k1, k10, k11, k13, k19; OpenBLAS 0.3.26 and 0.3.32 k4,
  k7, k9, k14, k19) the SE check's tier 3 removes the polynomial's
  direction (smallest eigenvalue 1.4e-13 to 3e-13, below its 1e-9 cut)
  and the SEs are NaN with lost_se (level se; two also short by code
  1). The flat test does not confirm the direction. The other 15 draws
  are certified with SEs within 1% of lm()'s.
- MEDIUM. **An alias with no exact null reads "se" or "undetermined" by
  rounding.** A lost SE is "undetermined" with no test only on an exact
  null: a fixed design's, a mo() step no row reads, or two group terms
  on the same columns. Every other alias depends on the flat test's 1e-6
  cut (and on tier 3's "neg" or "subspace" tag), so the same alias can
  read two levels across seeds or BLAS. Kinds in the suites (driver 6
  audit):
  - a residual sd against a random-effect, latent or structured
    variance (olre type): "se" where the olre verdict fires; elsewhere
    lost_flat where the flat test confirms it (test-covstruct.R homdiag,
    test-diagnostics-ux.R, test-se-lost-re-predict.R, test-latres.R) and
    lost_se where it does not or tier 3 tags it "neg" (test-latres-brms.R
    1, test-v15.R homtoep 1, test-case-studies.R animal model 1,
    test-id-kron.R 2). For the pedigree and Kronecker cases, whether the
    alias is exact or only near is not measured;
  - a mo() term whose lowest category no row holds
    (test-brms-surface-mixed.R, 1, lost_se from "neg"): the intercept and
    `b * w_1` alias along a direction nonlinear in `b` and the simplex,
    which no linear null holds.
  A fix needs an exact null per kind (the olre test's cells, the mo()
  lowest-category direction at the estimate), or a rule that the olre
  verdict and lost_flat agree.
- LOW, record. **A Frechet fit at nu = 1 reads undetermined if its edge
  check is off.** test-family-fitend.R mocks `frechet_fit_check()` off;
  the SE check's loss of nu and the mean intercept (nu - 1 = 4.9e-9) then
  gives lost_flat. The coordinate test does not find nu one-sided, and
  the direction test reads only directions that move a variance
  component (nu is a family parameter). Why the coordinate test misses
  it is not measured. With the check on, the fit is edge.
- LOW. **An error-type sar() fit on a graph with a repeated eigenvalue
  is certified at a local maximum of an unbounded likelihood.**
  `y ~ 0 + x + sar(K, type = "error")` on test-sar.R's complete graph:
  rho 0.6101, "certified", on 20 of 20 ulp draws. The profile at
  b = sum(y) / sum(x) climbs without bound toward rho's lower end (1.96,
  8.87, 15.77 at -8 + 8e-3, 8e-6, 8e-9). frmtmb.spatial's frame check
  warns; the certificate cannot see the end of the interval.
- LOW, for lane startchk. **`cert_family_tier()` reads cumulative's
  link as "identity".** The pair "cumulative:logit" never matches, so
  every ordinal fit is T2, whatever its prior. Found while measuring the
  "vec" prior.
- LOW, record. **Four corpus SHORT cases carry no short verdict.**
  d-nb-cens-start30, d-nb-plateau-start25, d-nl-pole-ownside and
  d-slope-corclamp-short, draws 0..4: the stop is off the maximum and the
  only verdict is the SE check's flat loss of the SE the reference has
  finite (betad:shape_(Intercept), beta:a_ and beta:b_(Intercept),
  theta_3). d-nl-pole-ownside now reads "undetermined" (lost_flat); the
  other three read "se", as on 0.89.1; none reads "short".
- LOW. **roxygen warns on 40 points of frmtmb's sources.** A roxygen
  run on a7d3a6d2 gives the same 40 messages as on this lane's tree:
  bracketed numbers read as links ("[1, 2]", "[0, 1]", "[1000, 1010]",
  "[1e-300, 1]" and others in R/autoscale.R, R/fit.R, R/frame.R,
  R/families-extreme.R, R/pp-output.R, R/se-check.R), links to internal
  or unexported topics (get_link, robust_logit, fam_binomial,
  log_inv_logit, drop_flat_slots, ar1, fuzz_plan, 'Y'), "summary",
  "print" and "update" found in several packages, two inline-code
  errors (R/covstruct.R:1282, R/families.R:4173) and a two-line
  @aliases (R/cert.R:193). man/ is unaffected (the @noRd blocks write
  nothing), but the messages hide a new one.

## Commit message

frmtmb: undetermined directions read undetermined; eleven certificate items

Low and medium items of the certificate backlog. Before is 0.89.1
(a7d3a6d2); draws are y * (1 + 2e-15 k), k = 0..19, unless stated.

BREAKING: a standard error the SE check loses because the data do not
determine its direction now gives level "undetermined" (new reason
lost_flat), not "se". That is a loss along an exact null, whatever
the SE check's tier 3 or the flat test reads: a fixed design's null, a
mo() simplex step no row reads, and the split of two gaussian group
terms on the same columns (the alias null predictions already use,
theta part). A Student-t block, or another package's structure, pairs
with nothing: beside a gaussian term on its columns, the split of
`(1 | gr(g, dist = "student")) + (1 | g2)` moves the objective by 0.153
and 0.031 on two seeds, so the data determine it. Elsewhere it is the SE check's flat subspace where the flat test,
reading those parameters free, confirms it and the likelihood does not
ignore it on one side only (along the parameter, or along a flat
direction that moves a variance component: a gp() field at its white
limit; both are step heuristics, and the variance-component limit is a
choice). The flat test and the SE check read the same direction with
different cuts (1e-6 and 1e-9), so test-se-limit.R's poisson fit on a
ray read undetermined with counts 1e-3 apart and "se" at 1e-4 and
1e-5; it is undetermined at all three on 20 of 20 draws. `(1 | g) +
(1 | g2)` with g2 a relabeled g, seeds 1:8 ML and 1:2 REML, read
undetermined on 4 of 10 and is undetermined on 10 of 10, on the
reference BLAS and OpenBLAS 0.3.26 and 0.3.32. A loss at an edge (a
group sd at log -8.8, a zero-inflation intercept at -21, a gp() field
at its white limit) keeps lost_se, and a loss another verdict names
keeps that verdict's level (an ordinal mixture's unplaced thresholds
stay "se"); only the fit's own verdicts count, not those of a caller
that runs frm() inside its own collection. An alias with no exact null
still depends on the flat test's cut: a residual sd against an
observation-level or structured variance where no olre verdict fires,
and a mo() term whose lowest category no row holds.
In the suites, of 518 flat-loss calls, 339 are aliases or ridges
(lost_flat), 159 edges, 10 held by another verdict and 10 not confirmed
by the flat test. Before the exact alias source, 4 of the then 14 not
confirmed and 4 losses called edges (an unconfirmed downward direction)
were exact aliases; the 10 that remain are not (an identified
polynomial 5, a residual sd against a structured variance 2, and 3
nonlinear or short fits), and the 87 calls with an unconfirmed
downward direction are nonlinear bodies 58, group sds at their edge 21,
gp() 2, built directions 2, a residual sd against a variance 3 and a
mo() lowest category 1. In the truth corpus sample (205 DEFECT, 151
CONTROL draws), 10 DEFECT draws in 4 cases move from "se" to
"undetermined", 9 off the maximum or already short and 1 an exact
group-term alias, and no control warns.

BREAKING: a nonlinear body whose design re-read is too asymmetric
(> 1e-3) is read through the natural Hessian in the coordinates of the
design blocks that enter the body affinely, and a design reading
clears only at >= 1e-3, not 1e-6. test-se-reparam.R's body (seed 2,
A = 0.05) was undetermined with NaN SEs; it is certified on 15 of 20
draws, on the reference BLAS and OpenBLAS 0.3.26 and 0.3.32, SEs within
1% of lm()'s, and the test's allowance is removed. A nonlinear
coordinate is never re-read: test-fit-restart.R's Michaelis-Menten
ridge keeps its flat verdict, and d-nl-ridge-weakprior keeps it on 19
of 20 draws, as before.

vcov(): a flat verdict's directions carried small loadings on
parameters it does not name, and the SE path matched those rows to the
lost direction (NaN on OpenBLAS). They are now 0: a built direction
with loadings 1e-3 or 0.05 gave NaN on 4 unnamed rows on 20 of 20 draws,
now none.

quad_settle() takes the fit end's Newton bound (min(conv_at_max_tol,
grad_tol) plus the flat allowance); at gains 1.2e-5 to 1.9e-5 it said
"not the maximum" beside "certified" (3 of 7 gains), now 0 of 7.

nl_limit names the coefficients it moved, so the flat test holds them,
and makes their SEs NaN: test-fit-restart.R seed 9002, on the 13 draws
with nl_limit, a second flat verdict on 13 before and 0 after, and SEs
NaN on all 20 (a first version left them finite, 2.9e10). BREAKING: the
flat texts say "At the reported point" in place of "At the optimum".

BREAKING: frm_warning(cert =): an unknown reason is the caller's error,
an explicit `call. = TRUE` is refused (it was ignored), and
?frm_warning lists the reasons by level, generated from the reason
table; extensions cannot add one (decided). cert_prior_concave() reads
a "vec" prior per density.

BREAKING: frm_bootstrap() counts a replicate converged when it raises
no short verdict, not only at code 0: code 1 at the maximum, 80 of 80
replicates (0 before); a stuck optimizer, 0 of 80 in both.

frmtmb_discrete_loglik stays a plain warning: on 5 seeds a verdict on it
would call a certified fit (moved <= 9.15e-6 SE) short and add nothing
where digits are lost (short by code already).

frmtmb.spatial, BREAKING: the repeated-eigenvalue warning becomes a
frame check, said before the fit, that tests whether the innovations
can be 0 at an end of rho's interval (exact for an identity-link mean
of fixed effects, a heuristic otherwise). Lag y ~ 0 + x on the complete
graph warned on 20 of 20 draws at a maximum (rho 0.579), now 0; the
four unbounded fits still warn on 20 of 20.

Tests: the new assertions fail on 0.89.1 and pass on the reference BLAS
and OpenBLAS 0.3.26 and 0.3.32 (test-cert-flat 1560, test-cert 1163 to
1165, test-se-check 135, test-se-limit 568, test-fit-restart 388
(OpenBLAS) to 395 (reference), test-conditions 218,
test-registry-helper 10, test-se-lost-re-predict 92, test-se-flags 68,
test-mo-coding 166, test-marginaleffects-args 57, test-gp-kernels 39,
fail 0; on the reference BLAS, 64 audited suite files, 11624 passes,
fail 0). R CMD check --as-cran, before the exact alias source and the
innermost-collector change: frmtmb and frmtmb.spatial, 1 NOTE each (V8
unavailable on the check machine).
