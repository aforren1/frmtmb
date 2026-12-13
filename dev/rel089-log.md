# Running log of the 0.89.0 consolidation (design round d089 and round R1)

Release tree `C:/Users/adf44/source/r/frmtmb-wt-rel089` (branch `wt-rel089`, off
BASE `bb39de74` = 0.88.0 plus two test fixes), library
`C:/Users/adf44/source/r/rellib-r30`, base `rellib-r29` (bb39de74). brms 2.24.0
and mice 3.20.0 come from the user library. Machine output in `dev/rel089-log/`
(gitignored). The record will be `dev/round-20261209.md`.

## Stage 1: merge, build, semantic steps (2026-12-10)

Lane records digested by five read-only subagents into
`dev/rel089-log/digest-<lane>.md` (gitignored).

### The d089 branches (`dev/rel089-d089.sh`, `dev/rel089-d089-backlog.pl`)

Each of the five commits is one commit on bb39de74 and adds files under dev/
only, plus one hunk of `dev/test-backlog.md` (four of them). Files taken with
`git show <sha>:<path>`: cecd0b06 882, 2c972b8d 56, b7185a07 428, 9ca0e136 72,
2baaff07 32 (1470; no path in two commits, none in the release tree before).
Backlog: the four subsections (dcorpus 100 lines, dstarts 90, dcert 96, dcond
58) concatenated under one "## Filed in design round d089 (2026-12-08)", just
above "## Filed at the 0.88.0 release (2026-12-07)"; the script checks that
each commit's file is the base plus its section alone.

### The R1 lanes: paths and overlap (`dev/rel089-list.sh`, `lists/`)

Every lane on `wt-r89-<lane>` at bb39de74. Paths beyond HEAD, the corpus
copies, flat's base-test copies and nestq's base copies aside (the merge
skips them, as the commit script does): flat 43, hmmst 19, nestq 36, cert 110
(its stub R/cert-flat.R included), sedrop 35. No lane deletes a path. No lane
edits `dev/test-backlog.md` or `dev/upstream-bugs.md` (each gives "## Backlog
lines" instead).

| path | lanes |
|---|---|
| NEWS.md | cert, nestq, sedrop |
| R/fit.R | cert, nestq, sedrop |
| R/se-check.R | cert, sedrop |
| R/fit-end.R | cert, sedrop |
| R/families.R | cert, sedrop |
| R/families-extreme.R | cert, sedrop |
| R/cert-flat.R | cert (stub), flat |
| tests/testthat/test-quadrature-nested.R | cert, nestq |

Against the brief's list: R/families-ordbeta.R and R/thres.R are sedrop's
alone (cert does not change them: their warnings had no class to rename);
extensions/frmtmb.latent is hmmst's alone (cert's extension edits are tests of
frmtmb.sample, frmtmb.spatial and frmtmb.survival).

### Merge (`dev/rel089-merge.sh flat hmmst nestq cert sedrop`)

Every order tried (`dev/rel089-trial.sh`, four orders) gives the same three
conflict hunks. Order: flat first (new files only; its R/cert-flat.R taken
whole, cert's stub skipped by name), hmmst (one extension, no overlap), nestq
(three small hunks in fit_assembled(), 200 lines from cert's), cert (the
renames over many files), sedrop last, so that each conflict is sedrop's small
hunk against cert's code and the review's resolution rule applies to it.

Result: 242 paths, 3 conflicts, each one hunk, resolved by hand:
- R/fit.R, the nl_flat_message() caller: cert's `cert_signal(flat_msg,
  "nl_flat", pars = ...)` and sedrop's `se_explain(fit, attr(flat_msg,
  "pars"))`; cert's `fit$cache$se_explained <- "nl_flat"` dropped (none left in
  R/).
- R/fit-end.R: sedrop's (the warning handler removed; cert's renamed line in
  it goes with it).
- R/families-extreme.R, frechet's edge: sedrop's `se_explain()` above cert's
  `cert_say()`.
The convergence switch is cert's `isTRUE(chk$short > 0L)` (sedrop did not
change 0.88.0's line, so the merge took cert's without a conflict).

After the merge: frechet and GEV verdicts name sedrop's outer coefficient
names (`se_lp_pars()`) in `pars`: frechet's edge the names it drops (mu, nu),
the near-edge nu's; GEV's two edge forms mu, sigma and xi (the names it drops,
the edge being mu - sigma / xi), the near-edge and nonregular messages xi's.

### Install (`dev/rel089-install.sh`, `install-1.txt`)

Core roxygen moved one file, man/frmtmb-certificate.Rd (this consolidation's
edit of `?frmtmb-certificate`): every lane's man/ and NAMESPACE edit equals
roxygen's output. Extension roxygen rewrote frmtmb.latent's hmm_starts.Rd
(this consolidation's edits) and frmtmb.sample's frmtmb-draws-deprecated.Rd
(gratia; restored to the base blob). Versions still 0.88.0 at this install.

### Semantic step 1 (cert + sedrop)

Done as above. The pin test (test-se-precedence.R, gev identity xi seed 621)
detected the short verdict by the prefix `frmtmb_conv_`, gone under cert;
renamed to `frmtmb_cert_short` and the edge to the reason "gev_xi_edge" in any
condition (folded or not). Result: see the focus tier.

### Semantic step 2 (separation_held)

Code: `separation_check()` returns the hits no prior holds as before
(message, pars, named) and the held hits apart in `held` (their own text,
`sep_verdict()`); check_convergence() raises "separation" (edge) for the first
and "separation_held" (undetermined, warning) for the second, sets
`se_explained_sep`, `se_sep_named` and `sdr_sep_lost()` from both, and returns
early only for unheld separation at a non-zero code (`sep_inf` replaces every
`is.null(sep)` guard). `conv_classes` gets "separation_held" for held hits,
not "separation": the two verdicts stay apart for its readers, and
`gp_stop_doubted()` reads both (a held direction is no maximum the gp()
white-limit condition can certify); autoscale_fit_boundary() reads any entry,
as before. `cert_reasons` has the row; `?frmtmb-certificate` says it under
"undetermined".

Probe `dev/rel089-ms2-sepheld.R` (d-sep-linear-prior's data, seed 801, 20 ulp
draws per scale; `ms/ms2-r30.txt`):

| prior on z | merged build (20 of 20 each) | sedrop's build |
|---|---|---|
| normal(0, 1e3) | code 0, certified, no condition, SEs finite | same |
| normal(0, 1e5) | code 0, undetermined, one `frmtmb_cert_undetermined{separation_held}`, no edge, both SEs NaN | `frmtmb_separation` |
| normal(0, 1e7) | code 1, undetermined, one `frmtmb_cert_undetermined{separation_held}`, no edge, both SEs NaN | `frmtmb_separation` |
| none | code 1, edge, `frmtmb_cert_edge{separation}`, SEs NaN | `frmtmb_separation` |

The brief expects `frmtmb_cert_short` (code) beside the undetermined warning at
1e7. It does not fire: every draw stops at "singular convergence (7)" with z at
776.011 and the largest gradient 1.26e-8, and `se_boundary_stop()` takes the
stop as one whose lost directions a boundary explains (`se_boundary_stop =
TRUE`, `ms/ms2b-r30.txt`), so the code verdict does not run. Not tuned; the
test asserts what is measured; filed LOW for main.

test-separation-prior.R (1e5 and 1e7 assertions rewritten; separation read by
reason) seen failing: rellib-r29 pass 60 fail 222 err 3; sedrop's library
pass 211 fail 81 err 1 (`ms/r29-separation-prior.txt`,
`ms/sedrop-separation-prior.txt`).

### Semantic step 3 (flat replaces the stub)

`dev/rel089-ms3-flat.R` (`ms/ms3-r30.txt`):
- d-gp-hbypois draws 0 to 19: level "undetermined" on 20 of 20, one
  `frmtmb_cert_undetermined{flat+gp_basis+gp_white}`, no message; flat ratio
  1.35e-08, pars sdgp(gpx2), lscale(gpx2); their SEs NaN. Cert's PENDING
  CLOSED line is closed in the backlog.
- d-gau1e5-sdzero draws 0 to 4: run FALSE on draws 0 and 2 (asymmetry above
  1e-3), TRUE on 1, 3, 4 (ratio -0.126, -0.126, -0.127). Every draw: level
  "short", the same warning text, "flat" among the checks; only
  `evidence$flat` differs. Flat's rule holds.

### Semantic step 4 (renames)

hmmst: `hmm_starts()` keys its grouping on the class vector and the
certificate reasons (`hmm_cert_reason()`, which reads the condition as core's
internal `cert_reason()` does); "warned" is a certificate level other than
"certified" and "edge" (`hmm_starts_doubted()`), for the refits and the
original, and `hmm_starts_pick()` takes the original's flag (an original the
certificate doubts is displaced by a candidate refit that is not warned, and
keeps its place among warned candidates); the re-raised text, print() and the
roxygen say "certified"; helper-warnings.R is frmtmb.spatial's merged copy;
the tests rename `frmtmb_conv_gradient` and `frmtmb_boundary_fit` and test the
grouping by reason and the original's flag. `?hmm` clause: `dev/rel089-ms4-hmmdoc.R`
(`ms/ms4-r30.txt`): the D4 fit is "Certified (local: code, gradient, se,
flat)", tier U, max|grad| 7.00027e-04 under grad_tol 1e-3; the clause now says
that.
sedrop's tests: `frmtmb_separation`, `frmtmb_boundary_fit` and the
`frmtmb_conv_` prefix replaced by reasons. Grep of the 28 old class names over
R/, tests/, man/, vignettes/, inst/, every extension, README, _pkgdown.yml and
DESCRIPTION: 0 hits (`oldhits-2.txt`); NEWS.md: 15 in the 0.89.0 rename list,
51 in released sections; extension NEWS 0.

### Semantic step 5 (nestq's unsettled warning)

The raise stays `frm_warning(qf$msg, class = "frmtmb_quad_unsettled")` in
fit_assembled() (merged as nestq wrote it; cert routes nothing there).
`dev/rel089-ms5-nestq.R` (`ms/ms5-r30.txt`), quad_nest_sn_fit() of the test
on all 20 draws: one condition, `frmtmb_cert_se{lost_se}`, level "se", which
the allowance text matches; no short verdict. The allowance hides nothing.

### Semantic step 6

`cert_prior_concave()` takes a density of kind "flat" as log-concave. The kind
is frmtmb.sample's spelling of brms's (flat) (`set_prior("flat")` does not
parse in core), so the test passes the object. "vec" filed LOW for R2.

### Semantic step 7

No lane changed the scorer: cert and sedrop say so (`policy_classes =
c("frmtmb_ald_no_se")` stays); flat, nestq and hmmst ran no corpus scorer.
None ported.

### Semantic step 8 (the lanes' asks)

- cert, merge notes: done (step 1). Weak-prior rerun: step 2. Flat SE NaN for
  the undetermined pars (F:390-393): measured, not decided, see below.
  Review: separation_held in gp_stop_doubted() (done); the "se" level of "the
  MLE does not exist" recorded (backlog LOW); extension suites rerun (scan).
- flat: "not computable" and "indefinite" read the same (step 3).
  Appendix B / section 2.2 claim: for the record's R2 list.
- hmmst: its consolidation section done (step 4); the hmm_starts_scale()
  question filed LOW, not measured.
- nestq: raise site kept (step 5).
- sedrop: separation_held (step 2); NEWS nit already fixed in its NEWS; its
  commit message keeps "but flat and but a" (verbatim).

`dev/rel089-ms3b-flatse.R` (`ms/ms3b-r30.txt`): the flat verdict leaves the
named SEs finite on d-alias-ri-reml (sd_g, sd_g2; ratio 4.3e-9) and
d-nl-ridge-weakprior (c0, a, k) on draws 0 to 4; `?frmtmb-certificate` says
"not finite".

### Focus tier (`dev/rel089-stage1.sh`, 44 files, 3 at a time)

44 of 44 ran; every lib: line rellib-r30, brms 2.24.0, mice 3.20.0. Not clean:
test-cert.R (2 fails: assertions of the stub; 1 error: `set_prior("flat")` in
my step-6 test; both fixed), test-codemeta.R (expected before the version
step), and the flat test's verdict in 9 files (below).

## The flat test on the merged build: a semantic conflict

Wired into frm(), `cert_flat_check()` turns fits that the existing tests pin as
right into "undetermined" (backlog HIGH, consolidation):
- identified but ill-conditioned designs, whose SEs the SE check resolves:
  test-se-reparam.R 7 tests (a covariate far from zero, ratio 2.29e-12; a
  degree-8 raw polynomial; an ill-conditioned ordinal design; a nonlinear
  body's Jacobian coordinates; an sd near zero), test-se-flags.R ("a
  direction below double precision is resolved, not lost", x1 to x8, ratio
  -2.16e-17), test-se-tier.R ("an ill-conditioned but identified design keeps
  every SE"; "a weak but identified direction keeps its SE off
  stationarity");
- edge verdicts on the same direction, now folded into the undetermined
  warning: test-gp-white-limit.R (a field proved at its basis's white limit,
  ratio 1.74e-9), test-family-fitend.R (Frechet nu run to 1, 1.2e-11),
  test-separation-prior.R (separation with a prior on another coefficient, 40
  checks), test-se-check.R (`1 | id` confounded with the residual sd,
  3.76e-8), test-se-precedence.R (the coi family case);
- an SE "limit" verdict on the same direction: test-se-limit.R (22 draws, two
  warnings where the test expects one).
The whole-suite scan (`dev/rel089-scan1.sh`) measures the reach.

### The whole-suite scan (`dev/rel089-scan1.sh`, plain, 3 at a time)

586 of 586 files (core 382, extensions 204, counts from the directories);
every lib: line rellib-r30. Not clean: 12 core files, every extension clean
(frmtmb.latent's test-hmm-starts.R pass 492). Besides test-codemeta.R
(codemeta.json not yet regenerated), all 11 are the flat test's verdict
(failed expectations): test-se-limit.R 49, test-optrap.R 7 ("an
ill-conditioned fixed-effect fit reaches lm()'s maximum", "a near-collinear
fit with a group term"), test-se-reparam.R 7, test-mixture-refcat-na.R 5,
test-slope-center.R 4 (a raw quadratic in a year, slopes near their
intercept's span, a year slope proportional to its intercept),
test-design-offset.R 3 (a bernoulli GLMM on x + 1e5; a column 1e8 from zero;
products of shifted columns; autoscale = TRUE on x + 1e5), test-se-tier.R 3,
test-gp-white-limit.R 3, test-family-fitend.R 2, test-se-check.R 2,
test-se-flags.R 2: 87 expectations. test-cert-flat.R passes 480 but lets 20
warnings escape (its fits now raise the verdict through frm()). The files the
consolidation changed pass: test-cert.R 932, test-separation-prior.R 611,
test-se-precedence.R 204 (the gev pin among them), test-quadrature-nested.R
92.

Hand-back 1 to main: the flat conflict needs a decision before the full
tiers, the corpus and the survey.

## Flat fix (2026-12-10)

Brief `round-briefs/rel089-flatfix.md` (main chose option 1). Scripts and rows
in `dev/rel089-flatfix/`; the files before the fix are kept there
(`cert-flat-before.R`, `cert-before.R`, `se-check-before.R`,
`test-cert-flat-before.R`, `NEWS-before.md`). Installed core only into
rellib-r30 (`dev/rel089-install.sh ... core`, after `dev/rel089-rox.R
frmtmb`, which wrote only `man/frmtmb-certificate.Rd`).

### What the 87 failures were (`probe-tests.R`, `probe-driver.sh base`)

`cert_build()` traced at its exit over the 11 files and test-cert-flat.R
(`out/base/`): the failed counts reproduce (49, 7, 7, 5, 4, 3, 3, 3, 2, 2, 2).
Per flagged fit, the SE check's fit-time analysis and the other records:
- kind A: SE tier 4 (the design route, every curvature measured real) on
  most ill-conditioned designs; tier 1 on a degree-3 raw polynomial (2.9e-7),
  the year slopes of test-slope-center.R (Richardson, 2.8e-7 to 6.9e-7) and
  two optrap fits; deferred (no analysis) on two x1..x8 fits;
- kinds B and C: SE tier 3 with the flagged parameters lost (limit, flat,
  boundary, separation), or named by another record (nl_flat, separation,
  frechet_nu_edge, lost_se, the OLRE verdict through se_explained_pars());
- the true flags (`probe-corpus.R`, `out/corpus-base.log`): d-alias-ri-reml
  and d-nl-ridge-weakprior tier 1, no lost, no other record;
  d-gp-hsgp-sigz and d-gp-hbypois tier 3 with the flagged sdgp/lscale lost
  as "boundary" (kind gpwhite) and a gp_basis edge record.

`probe-gp.R` (`out/probe-gp.log`): test-gp-white-limit.R's first fit (a field
proved at its basis's white limit, which the test pins as an edge) and
d-gp-hsgp-sigz / d-gp-hbypois are the same locally: gp_basis edge "at the
white limit of its basis", the field's sdgp and lscale lost as boundary of
kind "gpwhite", `gp_basis_white()` and `gp_white_ridge()` TRUE, flat ratio
1.74e-9 / 1.08e-9 / 1.35e-8 on exactly those two parameters. No reading at
the point tells them apart; the corpus cases are short of a higher maximum
elsewhere.

### The rule (R/cert-flat.R, R/cert.R `cert_build()`, R/se-check.R)

1. One direction, one verdict (kinds B, C). `cert_flat_explained()`: the
   SE check's lost parameters (any reason), se_explained_pars() (fit-end
   verdicts, separation), and the parameters of the certificate's other
   records except "short" and "moved", which cert_build() keeps on the fit
   (`cache$cert_named`). The test reads the Hessian of the rest, those held.
2. Kind A, read where the fit and the SE check judge a direction, only when
   the natural reading is flat and the fit's own Hessian is read (not a
   supplied `hess`): the SE check's tier-4 eigenvalues where it took the
   designs' coordinates; else `cert_flat_design()`, the first-pass
   `reparam_hessian(rich_all = TRUE)` along `reparam_basis()` with every
   full-rank design whitened (`cert_flat_kappa = 1`); last, a direction the
   SE check's tiers 3 or 4 kept (none of the named parameters lost) is
   resolved. `coords` ("natural", "design", "se") says which reading stood.
   Not the refined pass (reparam_hessian_refined()): its second pass scales
   a weak direction to unit curvature by its noise, which makes a flat one
   read curved. Not a Richardson Jacobian along M: on y ~ w1 * w2 at 1e5
   its asymmetry was 0.0107, while reparam_hessian() and M' H_ad M read
   0.999 and 0.985 (`debug-design.R`).
3. SE NaN: `cert_flat_lose()` se_explain()s the named outer parameters and
   keeps them and the flat directions on the fit (`se_flat_named`,
   `se_flat_null`); `sdr_rescue()` (and a kept `cache$sdr`) applies the new
   `sdr_flat_lost()`: NaN rows in what vcov() and summary() show, reason
   "flat", the flat directions added to `se_null`, the propagation
   covariance kept. A first version held the parameters at their estimates
   (sdr_sep_lost(), unit null columns): test-se-lost-re-predict.R then
   lost the SE of a prediction through both aliased terms (2 failures);
   with the directions it keeps it (92 pass).
4. `check_se = "ignore"` skips the flat test (test-se-check.R's waiting
   check builds its fits that way and lets nothing through).
5. `cert_flat_check(fit, hess = NULL)` keeps lane flat's signature (lane
   cert's mocks in test-cert.R call it so; a first version that passed
   `explained =` from cert_build() made test-cert.R fail 3 and error 2).
   It gains an optional `explained`, a result field `coords`, and `pars`
   attributes `outer` and `null`.
6. Withdrawn after measurement: not reading the SE analysis at a stop the
   certificate calls short. It moved two SHORT-WARNED ridge draws back to
   flagged, and made three suites let a flat warning through that the
   first build did not (test-gp-white-limit.R's doubted stop beside a
   gp_basis_undetermined field, test-nl-family.R's bilinear b1 * b2,
   frmtmb.coupling's test-coherence.R at eta 16), scan2 below.

### Deviation for main (decided)

d-gp-hbypois and d-gp-hsgp-sigz: their flat parameters are the ones the
gp_basis edge and the SE check's gpwhite boundary name, so the flat test
does not fire and the level is "edge" with the "Boundary fit" message, as
on 0.88.0. test-gp-white-limit.R pins the same reading as a correct edge,
and no local reading separates the two (`probe-gp.R`). Main decided on
2026-12-10: "one direction, one verdict" stands; the two cases go to the
backlog (MEDIUM, "short of a maximum elsewhere", for R2).

### Measurements

Driver 1 (`driver.sh`, 09:30 to 10:44): accept.R on lane dcert's [CERT 6.4]
draws (`out/accept/`), timing.R on the 151 controls (`out/timing/`), the
whole-suite scan at 2 (`dev/release/rel089-flatfix-scan.log`). Driver 2
(`driver2.sh`, the withdrawn short-stop build): focus files, accept2, scan2.
Driver 3 (`driver3.sh`, final build): the 25 files where the flat test acts
(`focus4.jobs`), and accept.R on the six cases whose verdict the fix changes
or names (`out/accept3/`): verdicts and pars identical to `out/accept/` on
every draw both have (n-skewn-three-bodies ran 20 draws there, 5 in
`out/accept/`). The counts below are `join.R` on `out/accept/`
(`join.log`); kind A is `gap.R` (`gap.log`) on the probe rows of the final
build (`probe-driver.sh v3`).

<!-- BEGIN join -->
```
rows 1455 cases 192  status: error 40 fit 1415 
cohorts: wrong 570 silent 197 right 44 control 755 
new  silent 37/197   cases 2  right 0/44   control 0/755   wrong 38/570
old  silent 77/197   cases 4  right 0/44   control 0/755   wrong 98/570
without the two gp cases (40 silent draws): new silent 37/157, old 37/157
gp_basis_undetermined among the reasons, fitted draws: 0 
silent flags by case (new / old):
  d-alias-ri-reml            20 / 20 of 20
  d-gp-hbypois                0 / 20 of 20
  d-gp-hsgp-sigz              0 / 20 of 20
  d-nl-ridge-weakprior       17 / 17 of 17
new vs old, every fitted draw:
       old
new     FALSE TRUE
  FALSE  1312   65
  TRUE      0   38
flags the fix drops, by case, with the reasons the certificate gives:

              d-gp-hbypois SHORT-SILENT natural gp_basis;gp_white 
                                                               20 
                     d-gp-hsgp-sigz SHORT-SILENT natural gp_basis 
                                                               20 
        d-nl-pole-ownside SHORT-WARNED natural nl_restart;lost_se 
                                                               18 
               d-nl-ridge-weakprior SHORT-WARNED natural gradient 
                                                                1 
                    d-nl-ridge-weakprior SHORT-WARNED se gradient 
                                                                1 
n-skewn-three-bodies CORRECT-WARNED natural nl_multistart;lost_se 
                                                                4 
     n-skewn-three-bodies CORRECT-WARNED se nl_multistart;lost_se 
                                                                1 
levels of the silent draws the old function flagged, under the fix:

     d-alias-ri-reml undetermined                 d-gp-hbypois edge 
                               20                                20 
              d-gp-hsgp-sigz edge d-nl-ridge-weakprior undetermined 
                               20                                17 
coords of the fixed reading, flagged by the old function:

natural      se 
    101       2 

== SE of the named parameters (fixed build)
d-alias-ri-reml draws 0-4: flagged 5, named SEs not finite 2,2,2,2,2 of 2,2,2,2,2 named, other SEs finite 1,1,1,1,1 of 1,1,1,1,1
d-nl-ridge-weakprior draws 0-4: flagged 4, named SEs not finite 3,3,NA,3,3 of 3,3,0,3,3 named, other SEs finite 3,3,NA,3,3 of 3,3,NA,3,3

== cost
controls 151  timing control frm_a/frm_b summed 1.001  median 1.004 
fixed test:  (fit + test)/fit summed 1.315 median 1.176
before fix:  (fit + test)/fit summed 1.322 median 1.175
JOIN DONE
```
<!-- END join -->

<!-- BEGIN gap -->
```
fits the before-fix function flagged in the 11 files: 135 
flagged on the final build: 1 
by the reading that stood:
         run
coords    FALSE TRUE
  design      0   63
  natural     0   36
  se          0    1
  <NA>       35    0
design reading: ratio range [ 1.22e-08 , 1 ] on 63 fits
resolved by the standard-error check (ratio stays the natural one):
                  file                                    model        ratio
 test-se-reparam.R.tsv y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b 6.060819e-14
natural reading kept, not flat (explained parameters held): 36  ratio range [ 0.00241 , 1 ]
not run (every parameter explained, or asymmetric): 35 
true flags on the corpus (final verdict): ratio range [ 4.3e-09 , 6.66e-07 ] in |ratio| on 38 draws of d-alias-ri-reml, d-nl-ridge-weakprior 
gap: smallest kind A design ratio / largest true-flag |ratio| = 0.0183 
GAP DONE
```
<!-- END gap -->

The one fit gap.R counts as flagged on the final build is test-se-limit.R's
poisson `y ~ x` with two counts 1e-3 apart at x = 15, coefficients that run
off together along a ray level to 1e-6 (a finite maximum): 1.22e-8 in the
design's coordinates, "undetermined", with (Intercept) and x NaN; at a
difference of 1e-4 and 1e-5 the SE check loses the same two as "flat"
(review F3). An earlier version of this paragraph named the file's
asym_laplace() fixture; that one reads -Inf (zero AD diagonal) and is
"edge".

The gap, corrected (review F5). Kind A fits cleared by the design reading
read at least 0.0772 there (test-slope-center.R, `y ~ 1 + (1 + x | g)`; awk
over `out/v3/`). Every true flag on the corpus stands in natural
coordinates (38 draws: 20 d-alias-ri-reml, 18 d-nl-ridge-weakprior at most
6.66e-7), so the factor 1.2e5 an earlier version gave compares two
different readings. In the design's coordinates the reviewer's true
aliases read at most 1.15e-7 in absolute value (alias seeds 2, 4, 7 ML and
5 ML with a zero-variance term, `review/out/probe2.log`): against 0.0772 a
gap of 6.7e5 on that small set, same reading on both sides. The "se"
route has no ratio of its own; after the punch list it clears only where
the SE check's own spectrum has no eigenvalue below 1e-6. 1e-6 is not
moved.

Tests on the build before the punch list: the 11 files and the other files
where the flat test acts (`dev/release/rel089-flatfix-focus4.log`, 25
files): fail 0 err 0 on all 25; five let a correct flat verdict through.
The whole-suite scan of the final build is the consolidator's full tiers
(driver 1's scan, 586 of 586, and scan2 on the withdrawn build ran before
the last edits).

## Flat fix: punch list (review dev/reviews/2026-12-10-flatfix.md)

Main's decisions of 2026-12-10, items 1 to 8.

1. HIGH (F1). "Kept by tiers 3/4" clears a flat reading only where the SE
   check's own spectrum (`an$ev`, at unit diagonal) has no eigenvalue below
   `cert_flat_tol` of its largest. The reviewer's probe6 construction (the
   alias plus `(1 | h)`, h a 12-level factor without variance):
   `dev/rel089-flatfix/punch-probe6.log`, 6 of 6 fits "undetermined"
   (REML seeds 3, 4, 6 and ML 3, 6; ratios 8.72e-9 to -7.74e-11), sd_g and
   sd_g2 named and NaN; ML seed 4 "se" (tier 3 lost the pair itself).
   Pinned in test-cert-flat.R ("an alias beside a group sd at zero is still
   flat", seed 3 REML, 20 ulp draws). test-se-reparam.R's nearly
   unidentified nonlinear body now reads "undetermined" (natural 6.06e-14,
   the SE check's tier-3 spectrum 6.01e-14, its design reading refused for
   asymmetry). The objective along the flat eigenvector
   (`dev/rel089-flatfix/punch1.R`, `punch1.log` (a)) is not constant: it
   rises by 0.51 at 1 percent of the step one reported SE spans, 51 at 10
   percent, 5125 at the full step (relative 8.0e-5, 8.0e-3, 0.80). The
   direction is curved: the verdict there is wrong. Main's instruction for
   this case: stop and report. Not resolved here; the file's allowance is
   not changed, and its fit lets the undetermined warning through.
2. MEDIUM (F2). `sdr_flat_lost()` gives the parameters not otherwise lost
   the inverse of the verdict's Hessian with the flat directions removed
   (`flat_kept_cov()`, `W (W' H W)^-1 W'`, W the complement of the
   directions at unit diagonal), shown and propagated, and a factor where
   the sdreport had one. d-nl-ridge-weakprior draw 0 (`punch1.log` (b)):
   theta_1 0.3048 (0.305 in the review; 15.77 before), c0_x 0.03297, sigma
   0.08333, c0, a and k NaN. d-alias-ri-reml draws 0 to 4 (`punch1.log`
   (c)): sigma 0.04311, theta_1 and theta_2 NaN, fitted() through both
   terms 0.1655 0.16432 0.16694 0.17189 (the review's stub-build values),
   through `(1 | g)` alone NaN, with no group term 0.13077 0.12902 0.13211
   0.13895.
3. LOW (F3). The backlog line names the poisson two-count fit (above and
   below).
4. LOW (F4). NEWS: the folded-edge bullet says a short gp() fit loses the
   "Boundary fit" message only where a check says it is short. The
   "Boundary fit" item in `dev/test-backlog.md` is reopened under its
   CLOSED line.
5. LOW (F5). The gap statement above.
6. LOW (F6). `?frmtmb-certificate` and NEWS no longer say the SE check
   "measured as curved"; R/cert.R's lines reflowed; the step comments in
   `cert_flat_check()` say why; `?frmtmb-certificate` says NA in
   summary()'s random-effect table.
7. The whole-suite scan of the final build is the consolidator's full
   tiers.
8. The five files' allowances add the flat verdict's text
   ("the data do not determine a combination"), each with a comment
   saying why: test-se-lost-re-predict.R, test-se-conv.R, test-cs-factor.R
   (its comment corrected: the middle monotonic step shifts every
   threshold for m >= 3 alike, which cs(mc) spans), test-ordbeta.R,
   test-fit-restart.R. The flat test may or may not fire by platform on
   ordbeta, so the allowances allow and do not require.

Runs of the punch-list build: `dev/rel089-flatfix/driver5.sh`
(`driver5.log`; the 25 files, `dev/release/rel089-flatfix-focus5.log`;
accept.R on the six cases, `out/accept5/`): see the V1 to V3 section.

### Backlog lines

- MEDIUM. **A short gp() fit reads, at its point, as a field at its
  basis's white limit.** d-gp-hbypois and d-gp-hsgp-sigz (40 silent
  draws, short of a maximum 1.6 and 35.5 higher elsewhere) give the
  gp_basis edge and the boundary (gpwhite) on exactly the sdgp and lscale
  that the flat test reads at 1.35e-8 and 1.08e-9; test-gp-white-limit.R
  pins the same reading as a correct edge. Nothing at the point separates
  them; a search from other starts would (R2).
- LOW. **A poisson fit whose coefficients run off together along a ray
  level to 1e-6 reads undetermined.** test-se-limit.R's `y ~ x`, two
  counts 1e-3 apart at x = 15: a finite maximum, 1.22e-8 in the design's
  coordinates, (Intercept) and x NaN; at 1e-4 and 1e-5 apart the SE check
  loses the same two as "flat" and the level is "SE". Defensible; the two
  verdicts should agree.
- LOW. **nl_limit carries no parameters, so the flat test names its
  direction again.** test-fit-restart.R's binomial Michaelis-Menten fit
  (Vm 3.1e7, K 1.1e8, code 1): one condition with nl_limit (pars empty)
  and the flat verdict on Vm and K (1.22e-9). nl_limit should name its
  parameters so the flat test holds them (review F8).
- LOW. **The verdict on an exact alias depends on the start.**
  d-alias-ri-reml from log sd_g2 starts of -4, -8, -12 reaches the same
  objective (281.72031059) and ends "certified" (sd_g2 0.018, ratio
  3.06e-4, theta_2 SE 5583), "edge" and "edge" (sd_g2 3e-4 and 6e-6)
  (review question 1, `review/out/probe1.log`). A limit of the 1e-6
  reading near a boundary (R2).
- LOW. **The flat text opens "At the optimum" on a stop the certificate
  calls short** (test-fit-restart.R's pole carried by one row). Say "At
  the reported point".

## Flat fix: the objective route (main's choice (a), 2026-12-10; WITHDRAWN, see V1 below)

`cert_flat_confirm()` (R/cert-flat.R), run only where the design reading
was refused for its asymmetry alone (`cert_flat_read()`'s asym above
1e-3). Along each of the m weakest eigenvectors of that reading (m = the
number of directions the natural reading found flat; at unit diagonal in
the design's coordinates, mapped to natural units), `obj$fn` (inner
problem re-solved from the fit's mode each time) at x and x +/- t w,
x +/- (t/2) w; ratio = (f+ + f- - 2 f0) / s^2 / big. Accepted only if every
ratio is >= 1e-6, the ratios at t and t/2 agree within 10 percent of the
larger (`cert_flat_agree`), and all four rises are positive and finite;
otherwise the natural reading stands. t = min(1, sqrt(2 * 400 * noise /
(1e-6 * big))), noise = 64 eps max(1, |f0|): a curvature at the threshold
rises 400 times above rounding at t and 100 times at t/2, so rounding moves
such a ratio by at most 0.5 and 2 percent, inside the 10 percent; a
fourth-power rise (an alias's) quarters the ratio. Why not the natural
flat directions: `sd-probe.R` / `sd-debug.R` (an exact alias rises by the
fourth power of the step, ratios 0.055 to 1.8e4). Why this route works:
`sd-design.R` (the body's design reading 0.983 to 1 at unit diagonal, the
objective 1.037 and 0.992 at steps 1e-3 to 1).

Measured on the build with the route (`driver6.sh`, `driver6.log`):
- test-se-reparam.R's body: "certified", coords "objective", ratio 0.9916
  (smallest of three), 13 evaluations, 0.034 s against frm() 0.75 s
  (`confirm-quick.log`); the A = 1 body (seed 1) unchanged, "design" 1.
  test-se-reparam.R: 81 pass, warn 0.
- The 25-file focus set (`dev/release/rel089-flatfix-focus6.log`): 25 of
  25 fail 0 err 0 warn 0.
- probe6 (`punch-probe6b.log`): unchanged, 5 "undetermined" and ML seed 4
  "se".
- The 11 files and test-cert-flat.R (`probe-driver.sh v6`, `out/v6/`): the
  route runs on 1 fit (the body); test-cert-flat.R's 40 flags (the two
  alias pins) stand; test-se-limit.R's poisson two-count fit stays
  "undetermined", 1.22e-8 in the design's coordinates (that reading is
  trusted, so the route does not run).
- Controls (`out/accept6c/`, 158 CONTROL and NOREPRO cases at draws 0 to
  4, 790 draws): the route runs on 0.
- accept.R on the six cases (`out/accept6/`) with every other case from
  `out/accept/` and the controls from `out/accept6c/` (`joinF.log`):
  silent 37/197 (d-alias-ri-reml 20/20, d-nl-ridge-weakprior 17/17),
  right 0/44, control 0/755. The route runs on 19 of
  d-nl-ridge-weakprior's 20 draws (5 evaluations when it rejects at the
  first direction, 9 when it confirms): it rejects on all 17 silent draws
  and confirms on the two SHORT-WARNED draws 2 and 17 (ratios 0.0123 and
  0.0119), which were flagged before. The check costs 0.36 s summed over
  the 20 draws against 11.9 s of frm().

## Flat fix: punch verification V1 to V3 (main's decisions, 2026-12-10)

Review "Punch verification" in `dev/reviews/2026-12-10-flatfix.md` (NOT
MERGEABLE; probe7.R, probe8.R).

- V1: `cert_flat_confirm()`, `cert_flat_rise`, `cert_flat_agree`, the
  "objective" coords value, and their docs and NEWS text are withdrawn
  (R/cert-flat.R is back to `dev/rel089-flatfix/cert-flat-punch1.R` plus
  V2; the withdrawn file is kept as `cert-flat-confirm.R`). The section
  above, "the objective route", is the record of what was withdrawn and
  why: its probed eigenvectors of an asymmetric reading lie 1 to 9 degrees
  off the flat subspace, so it cleared the exact ridge (review V1).
  test-se-reparam.R's body reads "undetermined" again. Main's question,
  checked (`dev/rel089-flatfix/body-se.R`, `body-se.log`): along each of
  the three flat directions the SE check's kept covariance implies the
  objective's own curvature (v' V^-1 v against the second difference at
  t = 1e2 to 1e4: ratios 1, 1 and 0.993), and the SEs it kept for b0 to b6
  (7.32, 30.7, 53.3, 48.7, 24.8, 6.68, 0.741) are within 0.6 percent of
  lm()'s with A and k held (7.36, 30.9, 53.5, 49.0, 25.0, 6.71, 0.745).
  The SEs are not too large; punch1's "one SE" step was the largest
  se_i / |v_i| of the flat test's own inverse, not the SE along v. So the
  warning is the test's limit, and the test's allowance says so, citing
  the natural ratio 6.1e-14.
- V2: a design re-read (and the SE check's tier-4 spectrum) clears the
  natural flat reading only at a ratio at or above `cert_flat_tol`; below
  it, negative included, the natural reading stands (a flat re-read still
  names its own directions).
- Pins in test-cert-flat.R ("a nonlinear ridge is undetermined whatever
  its re-read says"): probe8's construction, data seeds 77 and 81 at
  kt = 20, two ulp draws each: "undetermined" on 4 of 4, natural ratios
  1.45e-7 and 1.30e-7 (seed 77), 1.23e-7 (seed 81). The file: 14 tests,
  858 pass, 0 warnings (`out/cf7.log`).
- Runs: `driver7.sh` (`driver7.log`). The 25-file focus set
  (`dev/release/rel089-flatfix-focus7.log`): 25 of 25 fail 0 err 0; one
  warning in test-fit-restart.R, "a fit beyond a band is restarted past
  its other end on any ridge". Its `off` fit stops 267 below the maximum
  on the ridge where only a / sinh(b) is determined (b -16.2; the
  objective moves by 3e-5 to 5e-4 for b moved by 0.5 to 2 with a / sinh(b)
  held); natural 6.18e-8, design re-read -Inf, which cleared it before
  V2; the function before the fix flags it the same (`restart-probe.R`,
  `restart-probe.log`). A correct verdict: the test's allowance adds it,
  with a comment. Rerun (`dev/release/rel089-flatfix-focus8.log`):
  test-fit-restart.R 326 pass warn 0, test-cert-flat.R 858 pass warn 0;
  the ridge pin takes 1.26 s for its four draws (`pin-time.log`).
  accept.R on the six cases (`out/accept7/`) is the same as `out/accept5/`
  on every draw; with the rest (`joinG.log`): silent 37/197
  (d-alias-ri-reml 20/20, d-nl-ridge-weakprior 17/17), right 0/44, control
  0/755. The 11 files (`out/v7/`): flagged only test-se-limit.R's poisson
  two-count fit (1.22e-8, design) and test-se-reparam.R's body (6.06e-14,
  natural; its allowance changed); test-cert-flat.R 48 flags (the alias,
  probe6 and ridge pins).

Backlog lines added below.

### Backlog lines (V1 to V3)

- MEDIUM. **Where a nonlinear body's design reading is too asymmetric to
  trust, the flat test cannot tell ill-conditioning from a ridge.**
  test-se-reparam.R's identified body beside a degree-6 raw polynomial
  (seed 2, A = 0.05) reads 6.1e-14 in its coefficients' coordinates, and
  its design re-read is refused (asymmetry 6.6e-3); it is called
  undetermined, and its correct SEs (within 0.6 percent of lm()'s with A
  and k held) become NaN. The same refusal on d-nl-ridge-weakprior's ridge
  is right. A probe along the asymmetric reading's weakest eigenvectors
  confirmed the body and also cleared the ridge (review V1: directions 1
  to 9 degrees off the flat subspace). R2.
- LOW. **The natural reading misses the same nonlinear ridge on other
  data.** d-nl-ridge-weakprior's construction at data seeds 78 and 79,
  stopped at k = 20 to 80 (review probe7 (b)): 31 fits "certified",
  natural ratios 2.1e-6 to 8.9e-5, the same as the function before the
  fix. The corpus case is one point of a family the 1e-6 reading covers
  only in part. R2.

## After the reboot (2026-12-11)

The machine rebooted on 2026-12-10 at 23:34. Chain A had finished port,
plain (586 of 586), gated (586 of 586), newbase (47 of 47), ob (4 x 24 of
24) and the 27 plain sessions (`sessions-rel0.89.0-sum.txt`); it died in
the gated sessions, 8 of 27 done (all fail 0 err 0; frmtmb forward and
reverse warn 5 each), frmtmb preload stopped at
test-marginaleffects-re.R (23:29:35) and frmtmb.latent forward at
test-scale.R (23:28:40). Logs: `dev/release/rel0.89.0g-sessions-reboot/`.
Chain C never ran. Chain B had finished (16:40).

Checked at 05:50: no R process of mine; rellib-r30 intact (10 package
directories, each with a DESCRIPTION; frmtmb 0.89.0; frmtmb.rdb
2026-12-10 14:12:54, the reinstall at the new versions, before the
chains started at 14:17); rellib-r29 intact.

frmtmb.sample 88/93 in the plain sessions: the five
test-brms-suite-*.R files call skip_unless_brms_suite() at top level,
which skips without FRMTMB_BRMS_FIT_TESTS=true before any test_that(), so
those files leave no row in the results and the SESSION line counts 88
of 93 files as run. The same holds at 0.88.0 (88/93 plain); with the gate
on, sedrop's sessions read 93/93. frmtmb's 369/382 is the same thing:
13 files that skip whole without a gate.

Restart `dev/rel089-chaind.sh` (05:52): every R step failed within two
minutes on a missing package (knitr, fs, yaml, generics, tmbstan). The
user library is hollow: 205 of its 412 package directories are empty
(BH to zoo, among them brms, mice, testthat, rlang, Rcpp, RTMB, TMB,
knitr), all with mtimes 2026-12-10 23:30:25 to 23:30:28, four minutes
before the reboot; ZZZ-canary.txt (2026-10-19) is still there. The
signature of the losses in `dev/machine-library.md`. I stopped my
driver (its children only). The survey's RECORD=1 step had rewritten
dev/equiv-data/results.tsv with failed rows; restored from HEAD (the
merge does not touch it; CRLF; no diff left; the failed copy is
`rel089-log/results-tsv-failed-restart.tsv`). The failed outputs are
renamed `*-libloss*`. Not restored by me: a restore installs CRAN's
current binaries into the user's library (`dev/release/restore-library.R`),
and the evidence needs brms 2.24.0; that is main's or the user's call.
Once the library is back, `bash dev/rel089-chaind.sh` reruns gated
sessions, check, docs, survey and chain C unchanged.

### Library restore and rerun (2026-12-11, the user's OK)

Evidence first (`rel089-log/loss10-evidence.txt`), then
`dev/release/restore-library.R` unchanged: 205 of 205 from CRAN binaries,
no warning. CRAN serves brms 2.24.1; brms 2.24.0 reinstalled from
`dev/brms-suite/brms_2.24.0.tar.gz` (sha256 as recorded). Verified
(`rel089-log/loss10-verify.txt`): brms 2.24.0, mice 3.20.0, rstan 2.32.7,
StanHeaders 2.39.1.1, tmbstan 1.2.1, Makevars gnu++17 line present, 0
hollow, 0 00LOCK, all 411 namespaces load; the R2 acceptance script on
rellib-r30 gives output identical to its pre-loss run. Manifest
regenerated beside the library. Entry "The tenth loss" in
`dev/machine-library.md`. `bash dev/rel089-chaind.sh` restarted detached at
06:04:05 (msys PID 992); its first session lines name rellib-r30, brms
2.24.0 and mice 3.20.0.

## The rerun after the restore (2026-12-11, `dev/rel089-chaind.sh`, 06:04 to 14:30)

- Gated sessions 27 of 27; all lib: lines rellib-r30, brms 2.24.0, mice
  3.20.0; 0 untagged LEAK lines. frmtmb warn 6 per order: the five flat
  warnings of the plain and gated tiers (test-gp-by.R 2, test-nl-starts-
  control.R 2, test-nonfinite-gradient.R 1) and test-quadrature-defects.R's
  unsettled-rule warning. frmtmb.sample fail 1 per order:
  test-stan-control.R:341 (divergences 39 against 7).
- Per file, after the restore (`dev/ciharden-log/r089-postrestore.sum`): the
  same two results on rellib-r30; on rellib-r29
  (`r089-postrestore-r29.sum`) the same two again, plus two failures of the
  new test at line 336 on the old build. They come from the restored
  library.
- The three flat warnings were absent from both of the flat fix's
  whole-suite scans; its final build (V1 to V3) was scanned on 25 focus files
  only. OpenBLAS (all four runs): test-cert.R:159 (the construction ends at
  code 0), test-se-reparam.R:386 and 389 (flat names theta_1 and all nine
  coefficients), test-fit-restart.R warn 2 (flat, 1.18e-7 and 1.22e-9).
  Reported; nothing changed.
- R CMD check: frmtmb, latent, spatial, survival 1 NOTE (V8); sample 1 ERROR
  (test-stan-control.R), 1 NOTE.
- Docs: failed on `?frmtmb-certificate` missing from `_pkgdown.yml`'s
  reference index (a release defect: the topic is new). Added under
  "Inference and diagnostics"; the docs phase alone rerun
  (`chain-run-docs2.txt`): check_pkgdown() clean for nine, build-docs exit 0,
  9 of 9 sites, search.json at the root. Roxygen moved 0; installed code
  equals the tree (frmtmb 3031 functions, 0 differ).
- Survey: headline 89.3, Wald [84.8, 93.9]; 0 of 172 verdicts changed;
  frames 0 moves; audit 132 of 132, 0 blind. Per-pair seconds summed 4182
  against 952; p072 alone afterwards 4 s (`p072-alone.txt`): first-run cost
  of the restored library.
- Chain C: bin 2 exit 0, 0 test files regenerated; ledger diff 0 rows moved in
  either ledger.
- Commit script: dry run 1 stopped on three cert test files I reflowed
  (test-family-fitend.R, test-se-flags.R, test-se-tier.R: line wraps only),
  now in CONS_EDITS; dry run 2 on flat's R/cert-flat.R, which the flat fix
  rewrote, now in MULTI_EXEMPT.
- Provenance grep: 101 shipped paths, 0 WIDE; PROV only "the package's
  corpus of fits" in R/fit.R and man/frm.Rd (reviewed text, no case id).
  The 28 renamed or removed classes: 0 hits outside NEWS.md (66 there).
- Lane commit messages: flat names corpus cases (d-alias-ri-reml,
  d-gp-hbypois, d-gp-hsgp-sigz, d-nl-ridge-weakprior); cert says "round
  d089", "lane dcert's run R1", "its own lane", "R1", "[JOIN]",
  d-gp-hbypois, and its gp() and flat numbers are the lane build's; sedrop
  names d-sep-linear-prior. No dev/ path in any. Verbatim, as the brief
  asks; for main.

## Flat fix: the tier findings (2026-12-11, main's items 1 and 2)

Probes (`dev/rel089-flatfix/`): `tier-probe2.R` (item 1, reference BLAS),
`ob-probe.R` (item 2, `ob-probe-ob32.log` and `ob-probe-ref.log`),
`ob-reparam.R`, `ob-repro.sh` (the three item-2 files on OpenBLAS 0.3.32
with LAPACK, CORETYPE unset, 4 threads: the same five results as the
tiers). Shared code `probe-lib.R`. "Steps" are unit-diagonal steps (one
step: each parameter's conditional SE); "pre-punch" is the rule before
the punch list (`cert-flat-punch0.R`), "pre-V2" the punch-list rule.

What changed them: not V2. Every flagged fit reads the same under the
pre-V2 rule. The punch list's F1 (tiers 3/4 clear only where their own
spectrum is above the threshold) exposed gp-by 296, nl-starts 101,
nonfinite 69 and fit-restart 248: the pre-punch rule cleared each by
route "se" (tier 3 lost none of the named). gp-by 510 and fit-restart
1152 read flat under every rule; gp-by 510 is gated (both whole-suite
scans were plain), and fit-restart 1152's verdict rides inside the
nl_limit warning on the reference BLAS.

### Item 1 (reference BLAS)

- test-gp-by.R:296, `gp(x, z, by = f, iso = FALSE, k = 5)`: RIGHT. Levels
  a and b end at the white limit of their x length scales (1.7e-5,
  9.8e-5; the same data without z: 2.1e-5 and 9.5e-8, an edge), where
  only sdgp^2 times the length scales is determined. The SE check (tier
  3) names a and c; no gp verdict is raised for this 2-d term; the flat
  test names level b (1.23e-8). Objective along the two flat directions
  at 1 step: 4.6e-6 and 2.0e-3 (most curved: 1.08 to 2.61). Plain
  sdreport SEs 1628 (sdgp) and 3245 (lscale x) on the log scale.
  Allowance: the flat text added, comment rewritten.
- test-gp-by.R:510, `fm` (mvbf, `y2 ~ gp(x, k = 6)`): RULE DEFECT. The
  gp_basis edge record names the term ("gp(x, k = 6)"), and its text says
  sdgp and the length scale have no SE; cert_flat_explained() does not
  map a term label to the term's sdgp and lscale, so the flat test names
  the same direction again (8.74e-9; objective -8e-9 at 10 steps along
  it: level). The univariate reference fit `y2 ~ gp(x, k = 6)` reads
  "edge" only because its SE check ran at the fit and lost theta_1 and
  theta_2; the mvbf fit's SE check waits (no analysis at cert time), so
  nothing holds them out. Not changed; for main.
- test-nl-starts-control.R:101/104, `off` (nl_starts = FALSE): RIGHT.
  A short stop (code 8) on the ridge to the linear limit: b1 5.24e5, b2
  1.81e-6, b1 b2 0.949; b2 / 1000 with the product held changes the
  objective by -1.4e-4. Flat 9.94e-7; objective 1.7e-3 at 1 step along it
  (most curved 1.08). The reference maximum (probe on) is 71.3 higher,
  b1 -0.73 (SE 0.136), b2 -1.12 (0.092). Short records explain nothing,
  by the rule. Allowance: the flat text added to `stop8`, allowed and not
  required (its reading is at the threshold).
- test-nonfinite-gradient.R:69: RULE DEFECT. Component 1 is a step
  function (doubling its latent distances: +3.4e-6 in log-likelihood;
  scaled by 2: objective -3.4e-6), which the ord_unplaced warning names
  in its text, but its record carries no pars and, because a threshold
  is unplaced, mixture_ord_degenerate_check() does not se_explain the
  component. The flat test names mu1_x, mu1_Intercept[1] and the first
  log threshold gap (8.9e-8); the scaling direction lies in its two flat
  directions (projection 0.996). Not changed; for main.

### Item 2 (OpenBLAS, all four runs; reproduced on 0.3.32)

- test-se-reparam.R:386/389, `reparam_edge_fit(8, 1)`: RULE DEFECT, a
  wrong verdict. lm() gives every coefficient a finite SE, and the
  reference BLAS reproduces them to 2.6e-7. se_check_at_fit() needs
  4 * 11 / 0.25 = 176 evaluations: the reference fit took 187 (the SE
  check runs at the fit, names the sd at its boundary, the flat test
  holds it out, design re-read 1, asym 2.3e-6), the OpenBLAS fit 166 (the
  check waits; nothing is held out). With the boundary sd in, the design
  re-read is refused for asymmetry (0.090; 0.052 on the reference BLAS),
  so the natural reading -6.6e-17 stands and all nine coefficients lose
  their SEs. With theta_1 held out on OpenBLAS the re-read is 1, asym
  1.8e-6. Not changed; for main.
- test-fit-restart.R:248 (a * (exp(b x) - 1)): RIGHT. On OpenBLAS the
  stop is short (code 8, gradient record on b) at a 6605, b 3.05e-4, a b
  2.014; a x 1000 with a b held: objective -0.0054. Flat 1.18e-7,
  objective 2.5e-5 at 1 step. On the reference BLAS the flat verdict is
  also raised (4.07e-8) but shares the undetermined warning with
  nl_limit. Allowance: the flat text added.
- test-fit-restart.R:1152, off fit seed 9002: RIGHT. Vm 3.09e7, K 1.14e8,
  Vm / K 0.2705; both x 1000: objective -5.7e-7; flat 1.22e-9. On
  OpenBLAS the stop is short (code 7) and nl_limit does not fire, so the
  flat verdict is its own warning; on the reference BLAS it rides the
  nl_limit warning. Seed 9001: the SE check names the pair, no flat.
  Allowance: the flat text added.
- test-cert.R:159: not the flat test. The construction depends on
  rounding: codes on draws 0 to 4 are 1 0 0 0 0 on the reference BLAS
  and 0 0 1 0 1 on OpenBLAS 0.3.32; every draw is certified, at_max where
  the code is 1. Construction: `expect_true(any(codes != 0L))`.

### Reruns (`dev/rel089-flatfix/driver9.sh`, the six files, every gate on)

After the four test changes (test-gp-by.R:296, test-nl-starts-control.R,
test-fit-restart.R 248 and 1152, test-cert.R:159); R/ unchanged.
Reference BLAS (`dev/ciharden-log/flatfix-six-ref.sum`): all fail 0 err 0;
warn 1 each in test-gp-by.R (514, the gp_basis defect) and
test-nonfinite-gradient.R (69, the step-function defect). OpenBLAS 0.3.32
(`flatfix-six-ob32.sum`): the same two warnings; test-se-reparam.R:386 and
389 still fail (the deferred-SE defect); test-cert.R 934 pass,
test-fit-restart.R warn 0. The OpenBLAS R copy is left in
`dev/ciharden-out/` for the reruns after main's decision.

## Which package moved (2026-12-11, bisection in scratch libraries)

Scratch libraries in `C:/Users/adf44/source/r/bisect-r089/` (outside the
repository; `build*.sh`, `runarms*.sh`, `*probe.R`, logs there), each put
ahead of rellib-r30 and the user library; the user library only read.
Pre-loss versions: the ninth restore (2026-11-29) took CRAN's binaries of
that day, so a restored package published after it moved: TMB 1.9.25 to
1.9.27 (2026-12-09; 1.9.25 is also what the 0.88.0 round's findings cite),
Matrix 1.7-6 to 1.7-7, nlme 3.1-172 to 3.1-173, RcppEigen 0.3.4.0.2 to
0.5.0.1-1 (Eigen 3.4 to Eigen 5.0.1). Every compiled binary in the library
was rebuilt by CRAN on 2026-12-10 under R 4.6.2, against those headers,
with the version number unchanged (RTMB 2.0, tmbstan 1.2.1, rstan 2.32.7).

| arm (scratch library) | quadrature :377 warning | stan-control :341 |
|---|---|---|
| restored library alone | yes | fail (39 vs 7) |
| old: RcppEigen, Matrix, TMB, nlme old, RTMB built on them | no | fail |
| old2: old plus tmbstan built on them | no | pass |
| eig: old RcppEigen, TMB 1.9.27, RTMB built on them | yes | fail |
| tmb: TMB 1.9.25, RTMB built on it (new Eigen) | no | fail |
| tmbonly: TMB 1.9.25's R code and DLL, RTMB as restored | yes | |
| rtmbold: RTMB built on TMB 1.9.25 headers, TMB 1.9.27 at run time | no | |
| mat: Matrix 1.7-6 | yes | fail |
| nlme: nlme 3.1-172 | yes | fail |
| eig2: eig plus tmbstan built on old Eigen | | pass |
| tmb2: tmb plus tmbstan built on TMB 1.9.25, new Eigen | | fail |
| stonly: tmbstan alone built on old Eigen and TMB 1.9.25 | | pass |

**test-quadrature-defects.R:377: TMB 1.9.27's headers compiled into
RTMB.** Not TMB's R code (tmbonly warns), not Eigen (eig warns). With
RTMB built on 1.9.27 the fit from the bad start (`quadprobe.R`) restarts
(sd_escape gain 0.0548 both) and nlminb then stops after 4 iterations at
"false convergence (8)" (old: 27 iterations, "relative convergence (4)").
quad_settle()'s round finds no step and a non-zero code, takes the "stuck"
branch, and warns that "the reported estimate is not the maximum". It is
at the maximum: logLik -244.1004663063 against the default start's
-244.1004659869 (1.3e-9 relative) and the old build's -244.1004663445; the
parameters differ by 1e-3 along alpha and log sd_g, a nearly flat
direction. The rule's gradient there is 0.005 (grad_tol 1e-3). The
assertions pass on both builds; only the warning escapes. So the verdict
is path-dependent (which code nlminb returns at a nearly flat point), and
its text is wrong here; not a regression of the estimate.

**test-stan-control.R:341: RcppEigen 0.5 (Eigen 5) compiled into
tmbstan.** tmbstan built on Eigen 3.4 passes with everything else
restored (stonly, eig2); built on Eigen 5 it fails whatever TMB (tmb2).
The sampler's floating point moves, so every chain takes another path.
`stanprobe.R`, seeds 11 to 50, divergences summed at adapt_delta 0.8 and
0.99: Eigen 3.4 build 376 and 7 (seeds 11 to 18: 202 and 1; seed 11 alone
195, seed 31 125); Eigen 5 build 42 and 69 (seeds 11 to 18: 7 and 39; the
high arm has 6 seeds with 6 to 27). Median step ratio high/low 0.32 and
0.28 (seeds 11 to 18: 0.39 and 0.38). The "funnel" (6 groups of 3, group
sd 0.05) does not diverge reliably: the 0.88.0 pass rested on two seeds.
The divergence assertion is fragile; the step-size assertion holds on both
builds.

CI installs current CRAN, so its tmbstan and RTMB are built on Eigen 5 and
TMB 1.9.27: expect the stan-control failure there (Linux compiles from
source against the same headers); the quadrature warning depends on
platform rounding too and may or may not show.

## Flat fix: main's defect decisions (2026-12-11)

Code (installed core only into rellib-r30, 15:36):
- gp term: `cert_flat_explained()` maps a record's gp() term label
  (`group_name`, else `term_label`, as gp_basis_message() and
  gp_exact_white_message() name it) to that block's sd and length scales
  (`cert_flat_gp_terms()`, covstruct "gp" and "hsgp").
- Step-function component: `mixture_ord_degenerate_check()` gives the
  ord_unplaced record the parameters its directions move: a step
  function's mu, disc and thresholds, the other degenerate components'
  thresholds. `se_explain()` is called exactly as before.
- Waiting SE check: `cert_flat_check()` runs `se_fit_analysis(force =
  TRUE)` when its natural reading is flat, the Hessian is its own and
  `fit_se_waits()`; then it reads again without what the analysis names.
  Field `se_first` (TRUE where that ran). The report still waits.
- Docs: `?frmtmb-certificate` (precedence item), NEWS (one-verdict
  bullet), roxygen moved only man/frmtmb-certificate.Rd.

Before and after (`defect-vcov.R`, logs `defect-vcov-{before,after2}-{ref,ob32}.log`):
- gp-by mvbf: undetermined, then edge (flat 0.0926); sdgp(y2_gpx) and
  lscale(y2_gpx) NaN both before and after (the gp verdict's own).
- Mixture: undetermined, then se (flat 0.278). vcov(), reference BLAS:
  mu1_Intercept[1] NaN to 1.75e5, [2] NaN to 8.58e4, mu1_x NaN to 4.79e4,
  the rest equal. OpenBLAS: mu1 thresholds NaN to 1.96e4, 2.93e4, 3.78e4,
  mu1_x NaN to 1.64e4, mu2_Intercept[1] NaN to 1.07, mu2_x NaN to 0.902,
  the rest equal. These are the SE check's own values, which the warning
  says mean nothing.
- reparam_edge_fit(8, 1): on OpenBLAS undetermined (all nine coefficients
  NaN) to not flat, design 1, se_first TRUE, SEs within 1.4e-7 of lm();
  flat test 0.050 s against 0.034 s. On the reference BLAS unchanged.

Reruns (`driver10.sh`): the six files and test-cert-flat.R on OpenBLAS
0.3.32 all fail 0 err 0 warn 0 (test-cert-flat.R 1028 pass); on the
reference BLAS the six fail 0 err 0 warn 0 (test-cert-flat.R ran before
a fix to its new gp test; rerun in the gated scan).
Driver 11 (`driver11.sh`, msys PID 884, from 15:42): plain scan 586 of
586, fail 0 err 0; warn 1 in test-quadrature-defects.R (unsettled rule)
and frmtmb.sample test-gev-tmp-xi.R (Stan BFMI), neither the flat test.
Gated scan, accept.R (all 34 DEFECT at 20 draws, 158 controls at 5,
`out/acceptH/`), probe6, probe8 and probe9 (`out/d-probes/`) still
running at the hand-back. probe9.R rewrites
`review/out/v3/probe9.tsv`; the reviewer's copy is
`out/d-probes/probe9-reviewer-v3.tsv`.

### Driver 11 results (ended 19:07:14)

- Plain 586 of 586 and gated 586 of 586 (`dev/ciharden-log/flatfix-{plain,gated}.sum`):
  fail 0 err 0 everywhere; warn 1 in two files in both tiers, neither the
  flat test: test-quadrature-defects.R:377 (unsettled rule) and
  frmtmb.sample test-gev-tmp-xi.R:106 (Stan BFMI).
- accept.R, all 192 cases (`out/acceptH/`, `joinH.log`): silent 37/197
  (d-alias-ri-reml 20/20, d-nl-ridge-weakprior 17/17, both gp cases 0/20),
  right 0/44, control 0/755, wrong 39/570; new flags the old function did
  not raise: 0. Same as `joinG.log`; the row count differs only because
  n-skewn-three-bodies ran 5 draws here (20 in accept7). `new_se_first`
  TRUE on 0 of 1415 fitted rows (`se-first-count.log`): no control and no
  corpus draw takes the waiting-SE path.
- probe6 identical to the reviewer's v2 log; probe9's table byte-identical
  to the reviewer's v3 table (restored in place; the new copy is
  `out/d-probes/probe9-new.tsv`). probe8 failed on the withdrawn
  cert_flat_confirm() (a script error); rerun as `probe8d.R` with the call
  guarded: seeds 77 (kt 20, 160) and 81 (kt 20, 40) all undetermined, as
  the V1 to V3 pins say (v2 was the withdrawn objective build: certified).
- dev/ciharden-out/ removed.

## Quadrature settle fix (2026-12-11, main's go-ahead after the flat worker's hand-back)

Cause ("Which package moved"): with RTMB built on TMB 1.9.27's headers,
nlminb stops test-quadrature-defects.R:377's skew normal (restarted off a
zero group sd) at "false convergence (8)" after 4 iterations, at the
maximum, and the stuck branch of `quad_settle()` warned
`frmtmb_quad_unsettled`. Fix in R/fit.R: in both stuck exits (no step;
two rules within `quad_settle_tol`), a non-zero code is settled when
`quad_newton_gain(fz, par, units)` = g'H^-1 g / 2 on the rule taped at the
estimate (AD Hessian, else `fd_hessian()`, in the optimizer's units) is at
most `quad_settle_tol` (1e-5); NA (g or H not finite, chol() fails) stays
unsettled. `info$newton` recorded; `opt$quad_settle` unchanged. NEWS: one
bullet under "Quadrature". Installed core only into rellib-r30 at 19:10
(on top of the flat worker's 15:36 install; R/ held its changes).

Probe (`C:/Users/adf44/source/r/bisect-r089/qsprobe3.R`, installed rule,
every quad_settle() call printed; before, `qsprobe2.R` with the original
and the proposed rule loaded into the namespace, identical numbers):

| fit | restored library (1.9.27 headers) | lib-rtmbold (1.9.25 headers) |
|---|---|---|
| sn f0 | -244.1004659869, conv 0, quiet | -244.1004659748, quiet |
| sn f1, old rule | 1 round, stuck, grad 0.005, warns | 0 rounds, quiet |
| sn f1, new rule | 1 round, settled, Newton 3.19e-7, quiet, -244.1004663063 (unchanged) | -244.1004663445, quiet (rule not reached) |
| mi() k 0 to 14 | 15 of 15 unsettled, warn; Newton 5.26e8 to 4.66e9 on k 3, 10, 11, 12, 14, NA on 10 | 15 of 15 unsettled, warn; Newton 8.4e8 to 2.09e9 on k 3, 4, 11, NA on 8, 4 other branches |

hurdle_lognormal runaway: now refused by the weights check ("no
maximum"), so it no longer reaches the rule on either build.

test-quadrature-defects.R gated with lib-rtmbold ahead: pass 99, fail 0,
warn 0.

Driver `C:/Users/adf44/source/r/bisect-r089/qsfix.sh` (log `qsfix.txt`,
QSFIX END 21:10:26), on rellib-r30 after the install:

- The 55 test files that name quadrature (`bisect-r089/quad.jobs`, with
  test-fuzz.R), `dev/ciharden-log/qsfix-{gated,plain}.sum`: gated 55 of
  55, pass 8554, fail 0, err 0, warn 0; plain 55 of 55, pass 8510, skip
  9, fail 0, err 0, warn 0. test-quadrature-defects.R pass 99 warn 0 in
  both (line 377 quiet on the restored library); test-quad-escape-record.R
  pass 23; test-quadrature-nested.R pass 92.
- The flat worker's files, gated (`qsfix-flat.sum`): test-cert-flat.R
  pass 1028, test-gp-by.R 97, test-nonfinite-gradient.R 5; fail, err and
  warn 0.
- dstarts-nest (`dev/rel089-kt/out/nestq-qsfix-acc.txt`): lane 0 of 30
  runs above the reference (max -0.0044), as before the fix; r29 24 of 30.

Commit script: CONS_EDITS gains tests/testthat/test-nl-starts-control.R,
MULTI_EXEMPT cert:R/families.R and sedrop:R/families.R (the flat worker's
`comp_pars()` rewrote their ord_unplaced lines; both lanes' additions are
in it, refactored); REL_PATHS 1860 (17 flat-fix scripts, test-gp-by.R,
test-stan-control.R); message paragraphs for the flat defect decisions
and this fix. Dry runs 5 to 7 stopped on those guards; dry run 8 exit 0,
main can fast-forward, index sha256 of all 7 trees unchanged.

## Flat fix: review 4 punch list (2026-12-11)

Main's decisions on `dev/reviews/2026-12-11-flatfix-defects.md`: P1, P2,
P3 fix; Q1 fix only if local; P4, Q2, Q3 to the R2 backlog. The
consolidator held the tree, so everything below was prototyped in a
scratch copy of R/, tests/, man/, inst/ and NEWS.md with its own library
(scratch lib first, then rellib-r30). The tree's R/, man/, tests/ and
NEWS.md were not touched in this phase. Scripts, outputs, the patch
against the tree (`r4.diff`) and the changed files are in
`dev/rel089-flatfix/r4/`.

### What changed (prototype)

- P1. `cert_signal()` and `se_boundary_act()` take `held`, outer names
  kept on the record (`rec$held`, set only when non-empty).
  `gp_basis_message()` and `gp_exact_white_message()` put the judged
  blocks' `theta_k` there (`gp_block_outer()`); `cert_build()` adds
  `held` to `cert_named`. The label mapping (`cert_flat_gp_terms()`)
  is removed.
- P1 follow-on. With the label hold gone, the reviewer's collision fit
  with the check waiting read flat, SE first ran, its analysis named the
  ys sds, and the fit read "edge" at frm() and "SE" after (the solo
  fits read "certified" then "SE"). Main's pin says the fit must not
  read edge or certified, so the SE-first report is now given at the
  fit (`cert_se_first_report()` in `cert_build()`: `se_report()` on the
  analysis' lost list under `cert_collect()`, `se_deferred` cleared).
  Deferred family checks still run at the first use (`sdr_of()` already
  runs them when `se_deferred` is NULL). This replaces "its report still
  waits" in the docs. Flag for main: a rule change beyond the letter of
  P1.
- P2. `cert_flat_lose(fit, outer, N, H, why = "flat")`: unit directions
  when no `N`; `cache$se_flat_why` keeps each name's reason;
  `sdr_flat_lost()` writes that reason, and relabels a "nocurv", "flat"
  or "limit" the Hessian gave a parameter another verdict names (as
  `sdr_sep_lost()` does for separation; never for the flat verdict's
  own). `cert_flat_explained()` treats only reason-"flat" names as the
  flat verdict's own. `mixture_ord_degenerate_check()` calls
  `cert_flat_lose(.., why = "degenerate")` on each step component's mu,
  disc and thresholds, on both the record and the warning path. New SE
  reason text "degenerate" in `se_lost_clauses()`.
- P3. `mixture_ord_degeneracy()` returns attribute `ends` (per component:
  thresholds no row is within 50 of, a tied pair, the closed pair);
  `mixture_ord_thres_se()` returns attribute `each` (each threshold's
  SE). A non-step component's record holds those raw thresholds only
  (raw j is threshold j where the family maps one to one; else all).
- Q1. Local: in `brms_fixef_extra_vcov()` a row with a nonzero design
  row and a variance not above 0 is NaN, as `sdr_nan_nonpos()` treats
  `cov.fixed`. No other number moves (scan below).
- Tests: test-cert-flat.R gp test rewritten (collision construction, 20
  draws, at the fit and waiting; forms test now uses gp_block_outer() and
  a gp(x)/gp(x) collision); mixture pin extended (record set, placed
  thresholds free, "degenerate" reason, NaN for component 1, NaN never 0
  for mu3_Intercept[1], finite placed rows); SE-first pin expects the
  edge at the fit.
- Docs: ?frmtmb-certificate roxygen (R/cert.R), NEWS bullet rewritten,
  two Standard errors bullets (P2, Q1). man/ not yet regenerated.

### Measurements (scratch build, reference BLAS and OpenBLAS 0.3.32)

- Collision construction (`probes/probec.R`), 20 ulp draws x {at fit,
  waiting} x 2 BLAS = 80 fits: level "se" on 80, se state "checked" on
  80, se_first TRUE on the 40 waiting; the reading with y2's block held
  and the ys blocks free is -9.51e-7 or -9.52e-7, flat on 80; ys's
  length scales never named. Before: "edge" (waiting) through the
  label hold (0.932).
- probe13 (reviewer's, scratch lib): s2 mv waiting "se" at the fit
  (was "edge"); s1 and s2 solo waiting "se" at the fit (was
  "certified"); every at-fit case unchanged.
- probe15: vcov(), fixef(), summary(), confint() give NaN for
  mu1_Intercept[1..3] and mu1_x on both BLAS (were 1.75e5 to 7.28e135
  ref, 1.64e4 to 3.78e4 ob32); mu3_Intercept[1] NaN on both (was 0 and
  a zero-width interval on ref); placed rows unchanged (mu2_x 0.90202 /
  0.90204, mu2_Intercept[1] 1.0747 both).
- probe16 and probepm: record pars mu1_x, tau_raw1_1..3, tau_raw2_3,
  tau_raw3_1; flat reading 0.01618 on both BLAS (reviewer's target
  0.0162); free set mu2_x, mu3_x, theta1, theta2 and the four placed
  thresholds. summary() clause names the four with "degenerate".
- probem4 (4 ulp draws): the SE check itself lost tau_raw1_1/1_2 "flat"
  on 2 of 4 draws per BLAS; after the relabel they read "degenerate".
- probe12: outer diag mu2_x 0.8136/0.8137, mu2_Intercept[1] 1.155;
  vcov mu2_x finite on OpenBLAS too (Q2 hidden on this fit only).
- probe14 (Q3, backlog): at the fit 59 certified, 20 se, 1 undetermined
  on both BLAS (reviewer's v4: 61, 18, 1); the two se_first fits now
  read "se" at the fit. Q3 itself unchanged.
- probe11 (guarded copy `probe11d.R`, since it calls the removed
  `cert_flat_gp_terms()`): A, B, C on both BLAS as expected; D on ref
  identical to the reviewer's `probe11-ref-D.log` (D needs the tree as
  cwd for dev/fitcorpus/lib.R).
- test-cert-flat.R: 1412 pass, 0 fail, 0 err on both BLAS.
- Plain scan of 117 files (every test file that reads SEs of an ordinal,
  cs or mixture fit, plus test-gp*, test-nonfinite-gradient,
  test-mixture*, test-ordinal*, test-cert*, test-se-check*), both BLAS:
  fail 0, err 0 on all 234 runs; reference-BLAS pass counts identical to
  flatfix-plain.sum for all 117.

Main's decision (2026-12-11): keep cert_se_first_report() at the fit;
the analysis is already computed, and holding its verdict to the first
use showed a wrong level at frm(). The scratch NEWS bullet and
?frmtmb-certificate roxygen now say it in one sentence ("When the
flat-direction test runs the waiting standard-error check, the check's
report comes at the fit."); r4/files/ updated. The commit message edit
for dev/rel089-commit.sh is drafted in r4/commit-para.txt and goes in
with the apply, so it does not race the consolidator. Step 4 adds
test-se-check*.R and test-cert.R on both BLAS.

## Checks after the defect fixes (2026-12-11, 21:11 to 23:06)

After the flat defect decisions and the quadrature settle fix, on
rellib-r30 (driver `C:/Users/adf44/source/r/bisect-r089/checks2.sh`; the
earlier logs kept as `dev/rel089-log/*-before-defects.txt`).

R CMD check --as-cran (`dev/rel089-check.sh`, all nine packages;
`dev/rel089-log/check.txt`, `dev/rel089-check/<pkg>/check.log`):

| package | status | tests |
|---|---|---|
| frmtmb 0.89.0 | 1 NOTE | 53 min, OK |
| frmtmb.latent 0.9.0 | 1 NOTE | OK |
| frmtmb.eam 0.16.0 | 1 NOTE | OK |
| frmtmb.ode 0.7.5 | 1 NOTE | OK |
| frmtmb.survival 0.5.1 | 1 NOTE | OK |
| frmtmb.spatial 0.5.3 | 1 NOTE | OK |
| frmtmb.coupling 0.6.2 | OK | OK |
| frmtmb.sample 0.32.1 | 1 NOTE | OK |
| frmtmb.learn 0.8.0 | OK | OK |

Every NOTE is "checking HTML version of manual ... Skipping checking math
rendering: package 'V8' unavailable"; no WARNING, no ERROR. frmtmb and
frmtmb.latent are as before the fixes (1 NOTE each); frmtmb.sample is the
1 NOTE of the stan-control rerun.

Docs (`dev/rel089-docs-check.sh`, `dev/rel089-log/docs-check.txt`):
roxygen moved 0 files; installed code equals the tree (frmtmb 3033
functions, 0 differ: two more than before, quad_newton_gain() and
cert_flat_gp_terms(); every extension 0); check_pkgdown OK for all nine;
build-docs exit 0, 9 of 9 sites, 812 s.

### Apply to the tree (main's go, 2026-12-11 23:06)

- Before the copy, the tree's 8 files matched the base of `r4.diff`
  (only main's wording edit differed). Backups of the tree's
  pre-copy files: `dev/rel089-flatfix/r4/before/`.
- Copied `r4/files/` into the tree with each file's line endings kept
  (brms-shapes.R, gp-start.R, se-check.R, NEWS.md CRLF; the rest LF).
  Diff stat against the pre-copy tree: R/brms-shapes.R +5 -0,
  R/cert-flat.R +25 -30, R/cert.R +38 -6, R/families.R +68 -15,
  R/gp-start.R +39 -11, R/se-check.R +32 -6,
  tests/testthat/test-cert-flat.R +86 -15, NEWS.md +21 -6,
  dev/rel089-commit.sh +31 -4 (REL_PATHS untouched).
- dev/rel089-commit.sh: the "Three defects" paragraph's gp() and SE-first
  sentences and a new "Review 4" paragraph (`r4/commit-edit.R`);
  `bash -n` clean.
- Roxygen (`dev/rel089-rox.R frmtmb`): only man/frmtmb-certificate.Rd
  changed (md5 f65fc8c1 to e3fb160f); NAMESPACE unchanged.
- Core installed into rellib-r30 (23:08).
- `r4/driver-tree.sh` (23:08 to 23:42), both BLAS, outputs in
  `r4/tree-out/`: the 118 files of the scratch scan (list1.txt: every
  file reading SEs of an ordinal, cs or mixture fit, test-cert-flat,
  test-cert, test-se-check, test-gp*, test-nonfinite-gradient,
  test-mixture*, test-ordinal*) fail 0, err 0 on all 236 runs; pass
  counts identical to the scratch build's on both BLAS; reference-BLAS
  counts identical to flatfix-plain.sum except test-cert-flat (1028 to
  1412, the new pins). One warning, OpenBLAS only, as on the scratch
  build: test-xbeta-zibb-hurdle-cum.R:454, an xbeta convergence warning
  (gradient 0.138), not a certificate or SE path.
- Probes on the tree install, both BLAS: 12, 13, 14, 15, 16, pm and c
  identical to the scratch logs; m4 now shows tau_raw1_1/1_2
  "degenerate" (the scratch m4 log predates the relabel); 11d runs to
  the end with the tree as cwd (A, B, C as in scratch; D identical to
  the reviewer's; C5 nonlinear ridge waiting: se_first TRUE, flat TRUE,
  "undetermined" at the fit, se state "checked").

## Checks after review 4 (2026-12-11 to 12, stopped)

Commit script after the flat worker's review-4 punch list: SPEC,
EXCLRE and OUTDIR now leave out dev/rel089-flatfix/r4/files/,
r4/before/ (copies of R/ and test sources; r4.diff records them) and
review/ob/ (the OpenBLAS build's scripts); the header says so.
dev/test-backlog.md rebuilt (`perl dev/rel089-backlog.pl 2026-12-11`,
exit 0, 10483 lines; the three new entries of rel089-backlog-cons.md
added). r4/out/, r4/tree-out/, review/out/v4/, commit-para.txt and
list1*.txt are gitignored (*.log, *.txt, *-out/), so no commit takes
them. Dry run 9 stopped on "the HEAD listing and the index listing
disagree" (EXCLRE lacked the new excludes); with them, a debug copy
passed every guard but the count. REL_PATHS = 1901 (41 new: R/brms-shapes.R,
r4 scripts, diffs and probes, review probe11 to 20 and driver-v4*/v5,
the two review notes). Dry run 10: every guard passed, then "takes 1902
paths, the record expects 1901": dev/rel089-flatfix/r5/f1.diff appeared
while it ran. The count is final only once the flat worker and the
reviewer stop writing.

R CMD check of frmtmb and frmtmb.latent and the docs build started at
23:44 (`bisect-r089/checks3.sh`) and were stopped at main's request
during core's tests (F1 makes them stale); no result.

## Flat fix: review 5 (F1) (2026-12-11 to 12)

The reviewer's re-check of review 4 (dev/reviews/2026-12-11-flatfix-r4.md)
was MERGEABLE with three items. Prototyped in the flat worker's scratch
copy, then applied at main's go. Files and logs: dev/rel089-flatfix/r5/.

### What changed

- F1 (MEDIUM). `mixture_ord_degenerate_check()` gave a plain
  `frm_warning()` where no threshold's SE named the component, so it
  left no record. Under `check_se = "ignore"`, probe19's step-function
  mixture read "certified" while it warned that its estimates run off.
  The verdict is now `cert_signal()` on every path: "ord_unplaced" as
  before, else the new reason "ord_degenerate" (level SE). Both hold the
  same `held` parameters. There is no `check_se` special case.
- F1, general part. `fit_end_deferred_checks()` now adds the records of
  a deferred fit-end check to `cache$cert_late`, as
  `se_deferred_report()` does. Main accepted this.
- Level choice: "se", as ord_unplaced and as probe19 reads under the
  default. The warning explains (hides) the lost_se verdict it accounts
  for. "edge" would print "Certified, edge".
- The "0.88.0 read se" in the review is a print artifact. rellib-r29 has
  no certificate, and `cat("level", NULL, "se", NULL)` prints
  "level se". No rel089 change caused the defect: the plain branch left
  no record from the start of the certificate, and the flat test skips
  "ignore".
- F2 (LOW). The `comp_pars()` comment now says what the code relies on:
  one raw parameter per threshold (lengths match); for cumulative, raw
  j > 1 is the log gap below threshold j.
- F3 (LOW). `wr <- tryCatch(` in R/gp-start.R (the space was lost in
  review 4).
- NEWS: one bullet in the certificate section. Pin: test-cert-flat.R,
  "a degenerate mixture component is an SE verdict under every
  check_se" (probe19's data under "ignore", "warning" and the default).
- Commit message: paragraph "Review 5 of the flat fix" in
  dev/rel089-commit.sh. REL_PATHS not changed.

### Apply to the tree (main's go, 2026-12-12)

- Files: R/families.R, R/cert.R, R/fit-end.R, NEWS.md,
  tests/testthat/test-cert-flat.R copied from scratch (line endings
  kept: LF, LF, CRLF, CRLF, LF). R/gp-start.R edited in place (CRLF).
  The tree diff against the files before is identical to r5/f1.diff.
- Roxygen: man/ and NAMESPACE unchanged (r5/r5-man-{before,after}.md5).
- Core installed into rellib-r30 at 00:11:51.

### Results on the tree install (00:13 to 00:28)

probe19 (r5/tree-out/probe19-{ref,ob32}.log), same on both BLAS and the
same as the scratch build:

| check_se | level | se | reasons |
|---|---|---|---|
| ignore | se | ignored | ord_degenerate |
| warning | se | checked | ord_unplaced, lost_se |
| default | se | checked | ord_unplaced, lost_se |

Component 1 is NaN with reason "degenerate" in all three runs.

Test files, reference BLAS and OpenBLAS 0.3.32 (r5/driver-r5.log): fail
0, err 0, warn 0 on all 26 runs. Pass counts are the same as the r4 tree
run, except:

- test-cert-flat: 1430 (was 1412; the new pin adds 18).
- test-cert: 935 and 937 (was 932 and 934; the new reason adds 3).

Fits with a deferred fit-end check (r5/driver-r5b.log, reference BLAS).
The only registration is `mixture_ord_degenerate_check()`, so the run
took the 17 test files with an ordinal mixture (16 core, 1 in
frmtmb.sample). A trace on `fit_end_deferred_checks()` logs the level
from the records before and after each deferred run; "before" is what
the old code left. All 17 files: fail 0, err 0, and the same pass counts
as the r4 tree run where r4 ran the file (test-cumulative-cs,
test-predict-draw-edge and test-ordinal-mixture-draws were not in r4).

| Test file | Deferred runs | Level change |
|---|---|---|
| test-ordinal-mixture | 5 | edge to se (2), certified to se (1), edge unchanged (2) |
| the other 16 | 0 | none from the fit-end change |

The three changed fits each get ord_unplaced at the first SE use. A
first trace read the level with `fit_cert()`, which calls `sdr_of()`,
which runs a pending deferred check itself; its "added" column was
wrong (r5/tree-out/defer-perturbed.log). The trace in r5/run1-trace.R
reads the records only.

The same run logs each ord_degenerate record (r5/tree-out/defer.log):
17 records in 7 files. These fits used to get the plain warning and no
record:

- test-mixture-starts: 7.
- test-ordinal-mixture: 5.
- test-family-fitend: 2.
- test-cert-flat, test-linpred-layers, test-optima and
  test-ordinal-mixture-draws: 1 each.

The level those fits had without the record was not measured. No test
in them asserts a level that changed.

The flat worker stops writing in dev/rel089-flatfix/ here (63 files in
r5/).

## Final runs (2026-12-12, 00:29 to 05:31)

On rellib-r30 with core installed at 00:11:51 (after review 5). Driver
`C:/Users/adf44/source/r/bisect-r089/final.sh`, output `final.txt` there;
at most two R processes. The earlier logs are kept as
`dev/rel089-log/*-before-final.txt`.

- Plain scan (`CIHARDEN_UNGATED=true`, `dev/ciharden-log/final-plain.sum`):
  586 of 586 files, pass 44265, fail 0, err 0, skip 303, warn 1.
- Gated scan (`final-gated.sum`): 586 of 586, pass 48198, fail 0, err 0,
  skip 0, warn 1.
- The warning, in both: frmtmb.sample test-gev-tmp-xi.R:106, "There were
  1 chains where the estimated Bayesian Fraction of Missing Information
  was low". Not a certificate or SE path; seen since the library restore.
- accept.R (34 DEFECT cases at 20 draws, 158 CONTROL and NOREPRO cases at
  5, `dev/rel089-flatfix/out/acceptI/`): 192 files, every rc 0. join.R
  (`dev/rel089-flatfix/joinI.log`): rows 1455 (error 40, fit 1415); new
  silent 37/197 (2 cases), right 0/44, control 0/755, wrong 39/570;
  d-alias-ri-reml 20, d-nl-ridge-weakprior 17. The same as joinH.
- R CMD check --as-cran (`dev/rel089-log/check.txt`): frmtmb 0.89.0,
  frmtmb.latent 0.9.0, frmtmb.sample 0.32.1: 1 NOTE each (V8 math
  rendering); no WARNING, no ERROR.
- Docs (`dev/rel089-log/docs-check.txt`): roxygen moved 0 files; frmtmb
  3034 functions compared, 0 differ (one more than at 23:06); every
  extension 0; check_pkgdown OK for all nine; build-docs exit 0, 9 of 9
  sites, 811 s.
- Dry runs 11 and 12: 11 stopped at "takes 1908 paths, the record
  expects 1901" (the 7 review-5 files of `dev/rel089-flatfix/r5/`); the
  driver then set REL_PATHS to 1908 and dry run 12 ended exit 0. The
  release review (F3) rejected that automatic write; see "Release review
  fixes".

## Release review fixes (2026-12-12, the consolidator's items)

Review `dev/reviews/2026-12-12-rel089.md` (FIX, then SHIP). The flat
worker has F1, L1 and L3 to L5; F4 (NEWS) and L7 (vignette) wait for the
coordinator's go.

- F2. `dev/rel089-commit.sh` no longer leaves out `dev/*-log/**`: SPEC
  and EXCLRE drop the pattern, and OUTDIR keeps it with a new OUTKEEP
  (`^dev/brmsport-log/`) that the OUTDIR guard lets through. Every
  tracked file under the excluded patterns was checked: only
  dev/brmsport-log/ has tracked files (73, 14 modified by the ledger
  regeneration, none deleted; tracked since 57574f95, 0.66.0). No lane
  tree has changes there. Header comment updated.
- F3. `bisect-r089/final.sh` no longer writes REL_PATHS; no other driver
  of the consolidator's does (grep). REL_PATHS is set by hand. The
  list-only copy
  `bisect-r089/commit-list.sh` (the count check off, the drift guard
  reported but not fatal) wrote `take-rel089.txt` at 06:22: 1926 paths.
  Against the reviewed list (1908): added the 14 dev/brmsport-log/ run
  logs (F2) and 7 paths of the F1 work in progress (R/fit-open-ends.R,
  man/frmtmb_family.Rd, test-ordinal-disc-thres.R, test-quad-anchor.R,
  test-xbeta-zibb-hurdle-cum.R, frmtmb.survival R/royston-parmar.R and
  test-rp-floored.R, all written 06:12 to 06:19); removed the three
  uncited copies (L9). REL_PATHS = 1919 (1908 + 14 - 3), with that
  arithmetic in the script. The same F1 work makes the drift guard report
  8 lane paths (cert: R/conditions.R, R/fit-restart.R, man/frm.Rd,
  man/frmtmb-conditions.Rd, test-ordinal-mixture.R,
  test-quadrature-defects.R; sedrop: R/families-ordbeta.R, R/thres.R).
  After F1 ends: those 8 into CONS_EDITS, its paths and the review copy
  counted, and a real dry run to exit 0. Dry run 13 (F2 only):
  "takes 1922 paths, the record expects 1908", exit 1, as expected.
- L9. The three copies of R sources that no record cites
  (`dev/rel089-flatfix/cert-flat-mid.R`, `cert-punch0.R`,
  `se-check-punch0.R`) are left out (SPEC, EXCLRE, OUTDIR, header);
  `cert-flat-punch0.R` stays, since `probe-lib.R` reads it and the log
  names it. `dev/nestq-rev-lane.prof` stays: the nestq review cites it
  for its cost section (`dev/reviews/2026-12-10-nestq.md`, section 6).
  Release message: the broken sentence of the "Three defects" paragraph
  is split; that paragraph no longer says the gp() record holds blocks
  by outer name, and the "Review 4" paragraph says the defect fix
  matched by label and review 4 by identity; "main" is "the release
  coordinator" (4 places); the flat paragraph states the cost as 1.312
  against 0.88.0 (not lane flat's 1.315 overhead) and the body fit as a
  false alarm; the "Shipped below" paragraph drops 0.983 and 1.056.
- F5. `dev/round-20261209.md`: the cost is 1.312 summed, median 1.204,
  max 1.91 (costsum.log), and 0.983, 1.056 and 0.98 are removed with the
  reason (corpus-score.R timed the two libraries in different slots on a
  loaded machine); the same in `dev/round-handoff.md` and the release
  message. The R1 table names its build (V1 to V3, 2026-12-10) and cites
  joinI for the final build. Decisions: main's of 2026-12-11 (defects,
  stan-control, quadrature settle go-ahead, review 4 with the SE report
  at the fit, P2 NaN and Q1, review 5 with ord_degenerate under every
  check_se and cert_late) and the user's of 2026-12-12 (fix F1 before
  release). Reviews 4 and 5 described; the Files lists completed.
  Verification rewritten: the final build's numbers, the 21:11 run, and
  the tiers that ran only before the defect fixes. Q2 added to the R2
  table. "Not clean" replaced by what was found and how it was fixed.
- L2. The record, the backlog's HIGH and MEDIUM entries and the release
  message call test-se-reparam.R's body fit "identified"; the record and
  backlog mark it as a known exception to "a check must not warn on a
  correct fit", main's decision, to be reported to the user.
- L10, L11, Q1. `dev/rel089-backlog-cons.md`: Q1 HIGH filed as CLOSED;
  new subsection "From the release review": the BFMI escape, the 17
  ord_degenerate records' earlier level, frm_bootstrap()'s
  `converged = code == 0` against D2, cert_tier() and cens()/trunc().
  `dev/test-backlog.md` rebuilt (`perl dev/rel089-backlog.pl 2026-12-11`,
  exit 0, 10529 lines, was 10483).

## Release review F1 (2026-12-12)

The release review (F1) found that a family's fit-end warning that says
an MLE or SE does not exist left no certificate record, so the fit read
"certified" beside the warning. The user decided to fix it before the
release. Done in the tree; run files in the flat worker's scratch
directory `rf1/` (not under dev/, to keep the path count stable).

### What changed

Rule: a warning that says an estimate does not exist, runs off, or has
an SE that means nothing is `cert_signal()`/`cert_say()` with a row in
`cert_reasons` and the parameters it explains. Records are collected at
the fit (`cert_collect`) or through `fit_end_deferred_checks()`, as for
ord_degenerate. No `check_se` special case. Warning texts unchanged;
a class a site had stays in front (subclass).

| Site | Reason | Level | Pars |
|---|---|---|---|
| ordbeta (R/families-ordbeta.R) | ordbeta_no_max | se | `se_lp_pars()` of the run-off cutpoints |
| zoib no 0 or no 1 (R/families.R) | zoi_coi | se | the zoi/coi coefficients named |
| xbeta kappa (R/families.R) | xbeta_kappa | se | kappa's coefficients |
| ordinal disc intercept (R/families.R) | ord_disc_intercept | se | disc intercept, thresholds, b |
| mixture not told apart (R/families.R) | ord_mix_unidentified | se | outer parameters |
| mixture hurdle (R/families.R) | ord_mix_hurdle | se | the hurdle and theta coefficients |
| mixture order by mu (R/families.R) | ord_mix_order_mu | se | theta's coefficients |
| thres() empty category (R/thres.R) | thres_unplaced | se | the thresholds bounding only empty categories |
| observation-level RE (R/fit.R) | olre | se | its sd and sigma's coefficients |
| one-level group factor (R/fit.R) | nlev_1 | edge | its sd |
| quadrature unsettled (R/fit.R) | quad_unsettled | short | none |
| quadrature unanchored (R/fit.R) | quad_unanchored | short | none |
| quadrature run-off (R/fit.R) | quad_runoff | short | none |
| MAP local mode (R/fit-open-ends.R) | prior_unbounded_local | short | none |
| MAP stop at an infinite-density end (R/fit-open-ends.R) | open_end_stop | short | none |
| royston_parmar floored (frmtmb.survival) | rp_floored | short | none |

Level decisions:

- se, not edge, for ordbeta and thres: the run-off cutpoints'
  standard errors stay finite numbers (thres: 8870 for Intercept[3]),
  where "Certified, edge" says the boundary parameter's SE does not
  exist. The other se sites say the SEs mean nothing (zoi, xbeta, disc,
  mixtures) or are NaN for flatness (olre). To make edge true for
  ordbeta and thres, the run-off SEs would need NaN as separation sets
  them (follow-up, not done).
- edge for nlev_1: the sd is at 0 and its SE is NaN with reason
  boundary, which is what "Certified, edge" says.
- short for the quadrature verdicts, the two MAP verdicts and
  rp_floored: each says the point is not shown to be the maximum of the
  objective the model defines.
- open_end_stop sets code 1, but check_convergence() certifies any
  non-zero code at a stop whose Newton step gains nothing (max_8), so
  the plain warning could leave the fit "certified". Routed.
- `check_re_structure()` (nlev_1, olre) runs before the fit's
  `cert_collect`; its records are collected separately and merged; a
  path that ends before a fit emits them on exit.
- Extensions cannot reach `cert_signal()`: `frm_warning()` takes `cert`
  and `pars` (documented). A verdict given this way has the classes of
  its level, not the extension's subclass. The fit_check contract in
  `?frmtmb_family` says to use it.

Sites of the same kind left plain (grep of every `frm_warning()` in R/
and extensions/*/R/; scan in `rf1/scan.tsv`):

- royston_parmar's rise warning: the estimate is the model likelihood's
  maximum; the warning is about the baseline's shape.
- sar repeated eigenvalue: a pre-fit warning on the formula.
- discrete_loglik: digits lost in a sum, not the estimate.
- latres_laplace bias, gp_nugget, gp_laplace, mi_laplace_error,
  importance coverage, compois limits, hmm symmetric start,
  cross_wishart df, cox knots, ode steady state: approximations,
  inputs or starts; none says the estimate is not the maximum or that
  an SE means nothing.
- Post-fit warnings (confint, predict, interop, me, curve,
  se_lost_prediction, "Some standard errors are not finite"): not of
  the fit.
- frmtmb.sample MCMC warnings: not of the MLE.

Lower items:

- L1: `?frm` says 8 T3 cases fail silently on some draw (was 9).
  From `dev/rel089-log/corpus-score.txt`: 8 cases with a silent draw,
  all gp() or nonlinear; d-alias-ri-reml and d-nl-ridge-weakprior are
  0 in 0.89.0.
- L3: the Newton gain bound's comment in R/fit.R states the why (the
  code is the optimizer's stopping rule; the gain measures where it
  stopped) in place of the decision date. Two other provenance comments
  (R/predict-brms.R:31, frmtmb.sample R/methods-draws.R:987) were not
  in scope and are unchanged.
- L4: R/fit-restart.R comment: any non-zero code that
  check_convergence() measured at the maximum is as good as code 0.
- L5: `cert_build()` keeps a flat-test error in
  `evidence$flat$error`, and the print says "flat test failed (...)".
  No internal-error reason exists. The error is not an undetermined
  record, so frmtmb's own defect does not make a correct fit warn (the
  same as "not computable here", which does not change the level).
- T2 in `?frmtmb-certificate`: "The local checks passed: the
  optimizer's code, the gradient, a Newton step from the stop, the
  standard-error check and the flat-direction test." The vignette is
  the consolidator's.
- NEWS: one BREAKING bullet (se, edge, short lists and the
  `frm_warning()` addition) and one bullet for the flat-test error.
  The F4 bullets are untouched.
- Commit message paragraph not written (the consolidator's script).

Pins (each checks the level is not "certified", the reason and its
pars): test-ordbeta.R; test-xbeta-zibb-hurdle-cum.R (zoib none, zoib
one end, xbeta); test-ordinal-disc-thres.R (disc, thres);
test-ordinal-mixture.R (three); test-cert.R (olre, nlev_1 also under
`dry_run = "frame"`, prior_unbounded_local, L5 by a mocked flat test,
subclass list); test-quadrature-defects.R (unsettled);
test-quad-anchor.R (unanchored); test-prior-bounds-ends.R
(open_end_stop); frmtmb.survival test-rp-floored.R (rp_floored).
test-se-precedence.R:82 expected the zoib coi warning not to be of
class `frmtmb_cert_se`; it now checks level se, reason zoi_coi and no
lost_se record (the routing makes the old assertion false by design).

Diff stat against the files before (CR stripped), 25 files, +556 -154:

- NEWS.md +23 -0
- R/cert.R +60 -11
- R/conditions.R +21 -1
- R/families-ordbeta.R +12 -6
- R/families.R +83 -65
- R/fit-open-ends.R +19 -14
- R/fit-restart.R +2 -2
- R/fit.R +47 -18
- R/thres.R +18 -12
- extensions/frmtmb.survival/R/royston-parmar.R +8 -2
- extensions/frmtmb.survival/tests/testthat/test-rp-floored.R +23 -0
- tests/testthat/test-cert.R +58 -4
- tests/testthat/test-ordbeta.R +16 -0
- tests/testthat/test-ordinal-disc-thres.R +24 -0
- tests/testthat/test-ordinal-mixture.R +26 -0
- tests/testthat/test-prior-bounds-ends.R +5 -2
- tests/testthat/test-quad-anchor.R +3 -0
- tests/testthat/test-quadrature-defects.R +20 -0
- tests/testthat/test-se-precedence.R +5 -1
- tests/testthat/test-xbeta-zibb-hurdle-cum.R +32 -0
- R/fit-end.R +2 -1
- man/frm.Rd +6 -4
- man/frmtmb-certificate.Rd +21 -9
- man/frmtmb-conditions.Rd +18 -1
- man/frmtmb_family.Rd +4 -1

### Install and runs

- Roxygen: man/frm.Rd, man/frmtmb-certificate.Rd,
  man/frmtmb-conditions.Rd, man/frmtmb_family.Rd; NAMESPACE unchanged.
- Core and frmtmb.survival installed into rellib-r30 at 06:15:59 (the
  main run), then at 07:05:26 after the T2 edit, open_end_stop and the
  se-precedence pin (roxygen moved only frmtmb-certificate.Rd).
- Main run (06:23:31 to 07:02:14, `rf1/driver.sh`, `rf1/big/`): 128
  core files (the touched families, test-cert*.R, test-se-check*.R, the
  ordinal and mixture set, test-quadrature-defects.R,
  test-quad-escape-record.R and the rest of list1) and 16
  frmtmb.survival files, reference BLAS and OpenBLAS 0.3.32 in
  parallel, with a trace of each fit's level with and without the new
  records (`big/level-{ref,ob32}.log`, 4100 fits each).
  - Every file fail 0 err 0 on both BLAS except test-se-precedence.R
    (20 fails at :82, the pin above, fixed and rerun).
  - Against `dev/ciharden-log/final-{plain,gated}.sum`, the counts
    differ only in the pinned files (test-cert 935 to 996 ref / 998
    ob32, test-ordbeta 89 to 93, test-ordinal-disc-thres 179 to 185,
    test-ordinal-mixture 155 to 164, test-quad-anchor 62 to 64,
    test-quadrature-defects 99 to 103, test-xbeta-zibb-hurdle-cum 659
    to 668, rp-floored 81 to 86) and in OpenBLAS counts seen before
    (test-importance 345, test-se-reparam-reml 649, xbeta warn 1: the
    same in r4's driver-tree.log).
- Rerun after the second install (`rf1/driver2.sh`, `rf1/big2/`):

  - test-se-precedence.R: pass 244, fail 0, both BLAS (final 204; +2 per
    draw).
  - test-prior-bounds-ends.R: pass 87, fail 0, both BLAS (85 before;
    the open_end_stop pin).
  - test-cert.R: pass 999 ref, 1001 ob32, fail 0 (3 more than the main
    run: the loop over every reason covers open_end_stop).
  - Level changes the same as in the main run for these files.

### Level changes by file (fits, old -> new [reason]; ref and ob32 the same unless noted)

- test-cert.R certified->edge [nlev_1]: 1
- test-cert.R certified->se [olre]: 1
- test-cert.R certified->short [prior_unbounded_local]: 1
- test-covstruct-seam.R certified->se [olre]: 1
- test-diagnostics-ux.R certified->edge [nlev_1]: 1
- test-diagnostics-ux.R certified->se [olre]: 1
- test-families-extreme.R certified->short [quad_unsettled]: 1
- test-hurdle-nb-zoib.R certified->se [zoi_coi]: 3
- test-ordbeta.R certified->se [ordbeta_no_max]: 8
- test-ordinal-disc-thres.R certified->se [ord_disc_intercept]: 6
- test-ordinal-disc-thres.R certified->se [thres_unplaced]: 1
- test-ordinal-mixture.R certified->se [ord_mix_hurdle]: 3
- test-ordinal-mixture.R certified->se [ord_mix_order_mu]: 2
- test-ordinal-mixture.R certified->se [ord_mix_unidentified]: 5
- test-ordinal-mixture.R certified->se [thres_unplaced]: 1
- test-prior-bounds-ends.R certified->short [prior_unbounded_local]: 2
- test-review-v29.R certified->se [olre]: 1
- test-se-check.R certified->se [olre]: 1
- test-se-precedence.R edge->se [zoi_coi]: 20 (the coi fit had read "Certified, edge" from the group sd's boundary)
- test-smooth-sd-refit.R certified->short [prior_unbounded_local]: 1
- test-thres-refit.R certified->se [thres_unplaced]: 6
- test-thres.R certified->se [thres_unplaced]: 1
- test-weights-unbounded.R certified->se [olre]: 15
- test-xbeta-zibb-hurdle-cum.R certified->se [ord_disc_intercept]: 2
- test-xbeta-zibb-hurdle-cum.R certified->se [thres_unplaced]: 1
- test-xbeta-zibb-hurdle-cum.R certified->se [xbeta_kappa]: 5
- test-xbeta-zibb-hurdle-cum.R certified->se [zoi_coi]: 2
- test-quad-anchor.R, ob32 only: edge->short [quad_runoff]: 1 (on the reference BLAS that fit was already short)
- No fit of frmtmb.survival changed level; test-rp-floored.R's pin fit is short before and after (rp_floored added beside code and gradient).
- Reasons added to fits already not certified (level unchanged): olre and quad_unsettled (test-quadrature-defects, test-quad-escape-record, test-quadrature-nested, test-quad-anchor), nlev_1 (test-se-check), olre (test-weights-unbounded, 2), thres_unplaced (test-ordinal-mixture, 1).

## Release review: F4, L7, G2 and the F1 commit paragraph (2026-12-12, the consolidator)

- F4, NEWS.md 0.89.0 section rewritten for ASD-STE100 sentence length (at
  most 25 words; lists for long enumerations); no fact dropped, older
  sections unchanged (diff of everything from "# frmtmb 0.88.0" on is
  empty), CRLF. BREAKING added to the flat-direction test, "Hessian is
  not positive definite" no longer stopping the SE check, the
  step-function component's NaN SEs and the lost threshold's NaN. One
  cost line in the flat-test bullet: about 1.31 times 0.88.0's time
  summed over 151 well-determined models, median 1.20, nearly all of it
  the test. L6: `level` has five values ("certified", "edge", "short",
  "undetermined", "se"), as `?frmtmb-certificate` gives them; a refusal
  is an error that returns no fit. The flat worker's F1 bullets kept,
  edited for length only. Backup: `bisect-r089/NEWS.before-F4.md`.
- L7: vignettes/diagnostics.Rmd lists the flat-direction test among the
  local checks and `mo()` terms under T3 (CRLF).
- G2: frmtmb.survival's NEWS (0.5.1) says that the code needs frmtmb
  0.89.0 (`frm_warning(cert =)`), with a BREAKING bullet for the floored
  `royston_parmar()` fit that now reads "short". The record's "Versions
  and floors" and the release message's opening paragraph say the same.
- Commit script: CONS_EDITS takes R/conditions.R, R/families-ordbeta.R,
  R/fit-restart.R, R/thres.R, man/frm.Rd, man/frmtmb-conditions.Rd,
  test-ordinal-mixture.R, test-quadrature-defects.R,
  test-prior-bounds-ends.R (in no lane) and vignettes/diagnostics.Rmd
  (test-se-precedence.R was there already); the multi-lane F1 paths are
  exempt already (NEWS.md, man/, MULTI_EXEMPT for R/fit.R, R/families.R,
  R/fit-end.R). New release-message paragraph "Release review fix: family
  fit-end warnings". REL_PATHS unchanged (1919).
- Backlog: HIGH for R2, the run-off cutpoints of ordbeta() and thres()
  keep finite SEs under "se"; LOW for R2, the `frm_warning(cert =)` API
  gaps and `frmtmb_discrete_loglik` as a possible short verdict.
  `dev/test-backlog.md` rebuilt, 10552 lines.
- The final runs' driver is written, not started:
  `C:/Users/adf44/source/r/bisect-r089/final2.sh` (header lists phases).

### Follow-up (the coordinator's decisions, 2026-12-12)

- NEWS: BREAKING on the ord_degenerate bullet, the `check_se = "stop"`
  error-class bullet and the code-next-to-separation bullet. The last
  changes values, not only text: with `se_explained = "convergence"`
  (0.88.0, set by the separation's entry) `se_check()` dropped its
  analysis and kept sdreport()'s standard errors (R/se-check.R, the
  `short` branch); now the analysis applies, so an SE it loses is NaN,
  and the group's boundary is a reason. The bullet says so.
- frmtmb.survival 0.5.1 to 0.6.0 (breaking change): DESCRIPTION, NEWS
  heading, the record's "Versions and floors", the release message,
  `dev/round-handoff.md`. Floor stays `frmtmb (>= 0.89.0)`. No other file
  pins 0.5.1 (grep of tracked and untracked files outside dev/; no
  extension depends on a survival version). codemeta.json is frmtmb's
  alone and names no survival version, so it was not regenerated.

### Provenance comments (the coordinator's follow-up)

Comments and roxygen in R/ and extensions/*/R/ that cited a decision
date, the user, a case id or the backlog now state the why. Grep of
comment lines for "decided", "user", "lane", "main's", "dev/", "R1",
"R2", "review", "decision of", ISO dates and "backlog":

- R/predict-brms.R:31 (drawn seen-level effects give brms's intervals)
  and :723 (the dropped-replicate warning).
- extensions/frmtmb.sample/R/methods-draws.R:183 (laplace refusal),
  :987 (`hurdle_cumulative()` incl_thres refusal, roxygen: Rd
  posterior_epred.Rd regenerated), :3898 (deprecated accessors).
- R/autoscale.R:2305, R/fit-restart.R:1123 and :1658, R/fit-smooth-sd.R:45,
  R/frame.R:3317, R/interop.R:1913, R/mixture-starts.R:56, :327, :443,
  R/priors.R:4250, :4839, :5006, R/re-formula.R:153,
  R/simulate-newdata.R:45, frmtmb.survival R/rp-check.R:322: dated user
  decisions, restated.
- R/brms-postfit.R:340: "the re-check of 2026-10-07, n1" (case id) removed.
- R/fit-open-ends.R:19, R/fit.R:7001, R/frame.R:1074: "backlog" removed.
- Left: "lane" in R/covstruct.R:2183 and :2389 (the prior lane, a code
  path), "R2" in frmtmb.sample loo (the statistic), test-review-v29.R
  (a shipped test file name), frmtmb.eam R/wiener-family.R:491, :568,
  :577 ("an independent check of 2026-09-24": a dated measurement, not
  a decision; changing it needs an eam Rd regeneration), the StanHeaders
  CRAN date in frmtmb.sample R/sample.R:4677 (a fact),
  R/re-formula.R:151 ("a decision of 0.63.0", a version).
- Roxygen: core man/ unchanged; frmtmb.sample man/posterior_epred.Rd
  (frmtmb-draws-deprecated.Rd rewritten by roxygen, restored from a copy
  taken before). Core installed 07:12:40, frmtmb.sample 07:13:11.
- Reference BLAS (`rf1/run3.sh`, `rf1/out3/`), all fail 0 err 0 and the
  same counts as final-plain.sum: test-predict-draw-check 94,
  test-predict-draw-edge 45, test-predict-draw-mean 164,
  test-predict-lp-basis 30, test-predict-newdata 26,
  test-predict-re-uncertainty 71, test-brms-postfit 78 (there is no
  test-predict-brms*.R; these cover R/predict-brms.R); frmtmb.sample
  test-draws-methods 179, test-incl-thres-draws 43, test-laplace-draws
  132, test-draws-spellings 101.

## Release review G1 (2026-12-12)

The reviewer's re-check: the olre verdict fired on identified models,
and nlev_1 on `y ~ 0 + x + (1 | g1)`, whose sd is estimated.

### What changed (R/fit.R, check_re_structure())

- olre fires (warning and record) only where `olre_one_variance()`
  holds: weights absent or all equal; sigma's predictor one free
  intercept (`betad`, one column, constant), no offset that differs by
  row, no term of its own (random effect, smooth, gp, mo, me, mi, cs),
  no nonlinear body; and an identity link on the predictor the effect
  enters. Otherwise each row's variance is tau^2 + sigma_i^2 / w_i and
  both are identified.
- Decisions per way sigma can vary: a predictor, a row-varying offset,
  a term on sigma: not confounded. A constant offset (`sigma ~ 1 +
  offset(c)`): confounded (absorbed by the intercept). An offset only
  (`sigma ~ 0 + offset()`): no free sigma, not confounded. Fixed by a
  prior: frmtmb has no constant() prior ("Unsupported prior
  distribution 'constant'"); a constant dpar (`bf(sigma = c)`) was
  already skipped. Equal weights (all 0.5): confounded.
- Families: student() removed from the check. Its tails separate the
  two (probe: `y ~ x + (1 | obs)` student, check_olre = "ignore": nu SE
  0.312, sigma SE 0.073, the sd at its boundary). gaussian(link = "log"):
  identified (sd SE 1.37), so a link other than identity is not
  checked. A family whose variance depends on the mean is not in the
  check's set (gaussian, lognormal), so not reached.
- nlev_1 fires only where the term's one Z column lies in the span of
  its predictor's fixed design (`re_col_in_fixed()`, a QR rank test):
  an intercept, or a factor coded without one. `y ~ 0 + x + (1 | g1)`:
  certified, sd 1.0065 (SE 0.71). `y ~ 0 + f + (1 | g1)` and a term on
  sigma beside its intercept: edge, nlev_1.
- `?frmtmb_control` (check_nlev_1, check_olre) says both; roxygen moved
  man/frmtmb_control.Rd only. NEWS: one sub-bullet under the BREAKING
  F1 bullet ("Fewer warnings: ...").
- Pins: test-cert.R "a structure's verdict is given only where it
  confounds": `y ~ x + (1 | obs)` and equal weights 0.5 read se [olre]
  with pars sd_obs__Intercept and sigma_(Intercept); the reviewer's
  weighted fit and `sigma ~ 0 + offset(lsig)` read certified with no
  olre warning or record; `y ~ x + (1 | g1)` and `y ~ 0 + f + (1 | g1)`
  read edge [nlev_1]; `y ~ 0 + x + (1 | g1)` reads certified with no
  warning and sd 1.0065. test-weights-unbounded.R:481 (two gaussian
  responses, weights that differ, sum below n) expected the olre
  warning; it now expects no warning, level edge and the boundary
  message (both sds at 0).
- Probe (`rf1/g1/probe1.R`, `probe1.log`, reference BLAS): A
  `y ~ x + (1|obs)` se [olre]; B weighted certified; C weights all 2
  refused (sum(w) > n, as before); D `sigma ~ 0 + offset(lsig)`
  certified; E `sigma ~ 1 + offset(const)` se [olre]; F `sigma ~ 1 +
  offset(varying)` certified; G `sigma ~ x` edge [boundary]; H lognormal
  se [olre]; I student certified; J `0 + x + (1|g1)` certified; K
  `x + (1|g1)` edge [nlev_1]; L `0 + f + (1|g1)` edge [nlev_1]; M
  `sigma ~ 1 + (1|g1)` edge [nlev_1].
- sar (check only, `rf1/g1/probe0.log`): the complete graph of
  test-sar.R with `y ~ x + sar(K)` reads short [code, gradient] beside
  the sar warning, so not certified; no change. `y ~ 0 + x + sar(K)`
  warns too but has a maximum (rho SE 0.845) and reads certified: the
  warning is conditional on an intercept that `build` cannot see.

### Install and runs

- Core installed into rellib-r30 at 07:17:42, then 07:18:33 (a link is
  a list with `$name`; the first build read every link as not
  identity, so olre never fired). Spatial not changed, not installed.
- Both BLAS (`rf1/driver3.sh`, `rf1/big3/`, 07:19 to 07:26), fail 0
  err 0 except test-weights-unbounded.R:481 (the pin above, fixed;
  rerun `rf1/driver4.sh`: pass 211 on both): test-cert 1020 ref / 1022
  ob32, test-cert-flat 1430, test-covstruct-seam 276,
  test-diagnostics-ux 134, test-review-v29 187, test-se-check 135,
  test-v15 41, test-case-studies 31, test-formula-cmc 49, test-id-kron
  61, test-quadrature-defects 103, test-quadrature-nested 92,
  test-se-lost-re-predict 92; frmtmb.spatial test-sar 179 (skip 4);
  frmtmb.sample test-weights-unbounded 5.
- Level changes against the F1 run (`big/` against `big3/` and
  `big4/`, the same on both BLAS):
  - test-weights-unbounded.R, the 17 fits with an olre record (15 that
    had read certified, 2 already se): 6 certified; 3 edge [boundary],
    the observation-level sd at 0 (the edge the coordinator asked
    about); 6 se [olre], no weights or equal ones (confounded); 2 se
    [lost_se], a prior bound holds the intercept (were se by olre and
    that bound).
  - test-covstruct-seam, test-diagnostics-ux, test-review-v29,
    test-se-check: no change (their olre and nlev_1 fits are
    confounded).
  - test-cert.R: the 7 new fits of the pin; the other fits unchanged.

### After G1 and the provenance sweep (the consolidator, 2026-12-12)

- Commit script: CONS_EDITS adds R/autoscale.R, R/mixture-starts.R and
  man/frmtmb_control.Rd (cert lane paths) and, for the record, the other
  swept files (R/predict-brms.R, R/fit-smooth-sd.R, R/frame.R,
  R/interop.R, R/priors.R, R/re-formula.R, R/simulate-newdata.R,
  R/brms-postfit.R, R/fit-open-ends.R, frmtmb.sample R/methods-draws.R
  and man/posterior_epred.Rd, frmtmb.survival R/rp-check.R,
  test-weights-unbounded.R); R/fit.R is MULTI_EXEMPT, R/fit-restart.R
  and test-cert.R are in already. The release message's F1 paragraph
  states the narrowed olre and nlev_1 verdicts and the sweep; its count
  of 73 changed fits is marked as before the re-check.
- frmtmb.sample 0.32.1 (already bumped in this release): its NEWS says
  the behavior is unchanged and only comments and `?posterior_epred`'s
  wording changed (it said the code was unchanged). No further bump.
- Backlog: LOW, `sar_warn_repeated()` on `y ~ 0 + x + sar(K)`.
  `dev/test-backlog.md` rebuilt, 10559 lines.

- 2026-12-12 07:30: release coordinator reinstalled frmtmb.survival 0.6.0 alone into rellib-r30 (R CMD INSTALL --no-multiarch), so the install matches R/rp-check.R after the provenance sweep (07:11:54) before final2's docs check.

### final2.sh stopped for H1 (2026-12-12)

Started 07:30:07 (msys PID 273308), stopped at the coordinator's request
when the reviewer found H1 (the olre gate misses `sigma ~ g`). Phase 1
had 64 of 192 accept files (4 of 34 DEFECT, 60 of 158 controls); no
later phase ran. The stopped run's files moved to
`dev/rel089-flatfix/out/acceptJ-stopped/` and `acceptJ-log-stopped/`,
the driver log to `bisect-r089/final2-stopped.txt`, so the restart
starts clean. No R process left. While waiting: NEWS's G1 sentence and
the two quadrature sentences split; the record's frmtmb.sample line
names the comment and `?posterior_epred` changes; backlog LOW items for
student() out of the olre check and nlev_1's one-predictor test
(`dev/test-backlog.md` 10572 lines).

## Release review H1 (2026-12-12)

The reviewer's second re-check: after G1, olre did not fire on
`bf(y ~ x + (1 | obs), sigma ~ g)`, where each cell identifies only
tau^2 + sigma_g^2 at every beta.

### What changed

- R/fit.R: `olre_one_variance()` is replaced by `olre_confounded()`.
  It fires where sigma's fixed design is saturated over its distinct
  rows (QR rank of X equals the number of distinct rows: an intercept,
  factors and their interactions), sigma has no term of its own, and
  `w * exp(-2 * offset)` is the same on every positive-weight row of a
  cell (relative range 1e-12). The identity-link condition and the
  family set (gaussian, lognormal) are kept from G1. `sigma ~ 0 +
  offset()` (no column) is not confounded, as before.
- A term of sigma's own (random effect, smooth, gp, mo, me, mi, cs)
  stays "not confounded". For `sigma ~ 1 + (1 | h)`, moving tau^2
  changes each log sigma_h by a different amount, so the u_h move off
  their normal law: the likelihood is not flat, but the split rests
  only on that law (weak, like student). mo() is the one term that can
  be saturated over its levels and trade inside its constraints; LOW,
  for R2 with student.
- `?frmtmb_control` (check_olre) states the cell rule; roxygen moved
  man/frmtmb_control.Rd only. NEWS: the G1 sub-bullet (as the
  consolidator split it) now says sigma constant within cells of its
  factors, with no term of its own, and weights and the sigma offset
  that do not differ inside a cell.
- Pins (test-cert.R, the G1 test): `sigma ~ g` and `sigma ~ 0 + g` read
  se with olre, pars sd_obs__Intercept and the three sigma
  coefficients; `sigma ~ x` and `sigma ~ g` with weights that differ
  inside a cell (0.7 w, so no cell's weights sum above its rows; the
  first try with w was refused by the weights check) give no olre
  warning or record. The G1 pins are kept.

### Runs

- The reviewer's `spot/sigfac.R` lacked the closing `invisible(f)` and
  `}` of `show()`; the copy that runs is `rf1/h1/sigfac.R`. Before (G1
  build): `sigma ~ g` and `sigma ~ 0 + g` se [lost_se, flat on the three
  sigmas and the sd], `sigma ~ x` edge [boundary]. After: the two
  factor fits se [olre] with the same pars and SEs, `sigma ~ x` edge
  [boundary] (`rf1/h1/sigfac-{before,after}.log`).
- Core installed into rellib-r30 at 07:36:39.
- Both BLAS (`rf1/driver5.sh`, `rf1/big5/`, 07:37 to 07:45; test-cert
  again after the weights fix, `rf1/driver5b.sh`, `big5b/`), fail 0 err
  0: test-cert 1030 ref / 1032 ob32, test-weights-unbounded 211,
  test-covstruct-seam 276, test-diagnostics-ux 134, test-review-v29 187,
  test-se-check 135, test-cert-flat 1430, and the files with a sigma
  formula and an observation-level term: test-brms-names 138,
  test-case-studies 31, test-methods 68, test-nl 92,
  test-predict-lp-basis 30, test-quadrature-defects 103,
  test-quadrature-nested 92, test-tmb-examples 34, test-v14 81 (the six
  not run before match final-plain.sum).
- Level changes against the G1 run (same on both BLAS):
  - test-weights-unbounded.R: 1 fit, edge [boundary] -> se [olre]:
    `y | weights(w) ~ x + (1 | obs), sigma ~ 1 + fac` with the weights
    constant within fac (0.8, 1.05) and a prior on the Intercept
    (around :606). G1 read it as identified; it is confounded per cell.
  - test-cert.R: the 4 new fits of the pin.
  - No change: test-covstruct-seam, test-diagnostics-ux,
    test-review-v29, test-se-check, test-cert-flat, test-case-studies,
    test-quadrature-defects, test-quadrature-nested; test-brms-names
    and test-tmb-examples against the F1 run. test-methods, test-nl,
    test-predict-lp-basis and test-v14 have no earlier trace; none of
    their fits has an olre record now.
- A trace that called `formula(fit)` inside cert_build() (used once to
  name the changed fit) made two warning-count tests of
  test-weights-unbounded fail; that run is a probe only and not a
  result.

### After H1 (the consolidator, 2026-12-12)

- Backlog LOW for R2: olre does not look at random effects on sigma, or
  at mo() terms on sigma. `dev/test-backlog.md` rebuilt, 10581 lines.
- Drift guard: R/fit.R is MULTI_EXEMPT; test-cert.R and
  man/frmtmb_control.Rd are in CONS_EDITS already; NEWS.md is exempt as
  a multi-lane NEWS. The release message's F1 paragraph states the cell
  rule (sigma constant within the cells of its factors, weights and the
  sigma offset equal inside a cell).
- final2.sh restarted unchanged on core 07:36:39 (see below).
  Restarted 2026-12-12 07:49:45, msys PID 274627, log `bisect-r089/final2.txt` (core 07:36:39, frmtmb.survival 07:30:40).

## Corpus: "worse: 11" is the library (2026-12-12)

final2 phase 2 (`dev/rel089-log/corpus-score-final.txt`, run dir
`dev/rel089-corpus/r30f/`) gives "worse: 11" against
`dev/fitcorpus/data/baseline-088.tsv`; the run of 2026-12-10
(`corpus-score.txt`, `dev/rel089-corpus/r30/`) gave 0. The 11, all in
four gaussian correlated-slope cases: d-cs-slope-corlim k2 (wrong-warned
to silent); d-slope-bnd-prop k1, k3, k8 (right-quiet to wrong-warned);
d-slope-facyear k6, k8, k12, k13, k15, k16 (right-warned to
wrong-warned); d-slope-grbyz k8 (right-warned to short-warned, gap 2.27,
the known MEDIUM local maximum of autoscale_starts()).

Cause: the user library's RTMB build, not this release. The restore of
2026-12-11 installed CRAN's RTMB 2.0 binary (built 2026-12-10 under R
4.6.2, against TMB 1.9.27's headers). The baseline and the run of
2026-12-10 used an RTMB built against TMB 1.9.25's headers. Evidence
(scratch: `C:/Users/adf44/source/r/bisect-r089/det/`, one R process at
a time beside final2):
- Deterministic: the four cases twice on rellib-r30 and twice on
  rellib-r29 give the same outcome on every draw, equal to r30f.
- 0.88.0 (rellib-r29) on the current library gives the same 11.
- Arms of old packages ahead of the user library, on rellib-r29: the old
  RTMB alone restores baseline-088 on every draw of the four cases (also
  the arm of all old packages, and RTMB with the old TMB). The old TMB
  runtime alone, the old Matrix, the old nlme, and an RTMB built against
  TMB 1.9.27's headers with the old RcppEigen keep the new pattern. The
  trigger is the TMB headers RTMB is built against, the same as the
  restore's false nlminb convergence.
- rellib-r30 with the old RTMB ahead equals the run of 2026-12-10 on every
  draw of the four cases: 0 worse, 0 better. No change between the two
  builds (reviews 4 and 5, quad_newton_gain, F1, G1, H1, the comment
  edits) moves these draws.
- Over the whole corpus, r30f differs in rank from the run of 2026-12-10
  only in these four cases: 11 worse, 8 better.

A draw multiplies the response by 1 + 2e-15 k, so the build moves which
draws fall in which outcome. Net per case against the baseline:
d-slope-facyear 2 worse (right-warned 7 to 5: 6 worse, 4 better);
d-cs-slope-corlim 1 worse (silent 0 to 1); d-slope-bnd-prop (3
right-quiet, k4, k12, k17 now) and d-slope-grbyz (1 right-warned, k6
now) unchanged. The final run's silent counts, 161 (9 of 41 cases) and
41 on [JOIN], include corlim k2, which 0.88.0 also gives on the current
library; without it they are the run of 2026-12-10's 160, 8 and 40.

corlim k2: gap 2.4e-7, Hessian not positive definite, theta_3's SE NaN
(right at the limit), theta_2's SE 13 percent off; the fit reads edge
and raises `frmtmb_cert_edge` as a message only, which the corpus scores
as silent. The other 19 draws warn `frmtmb_cert_short`. Filed LOW
(`dev/rel089-backlog-cons.md`). The coordinator accepted the 11 as
library-induced; no rescore. The release message states this.

## final2: phases 7 and 8, FINAL2 END 2026-12-12 21:39:09

- Phase 7, plain scan (NOT_CRAN, one file per process, 10:18:48): 586 of
  586 files, pass 44442, fail 0, err 0, warn 1, skip 303. Gated scan
  (11:12:19): 586 of 586, pass 48375, fail 0, err 0, warn 1, skip 0. The
  one warning in both: frmtmb.sample's test-gev-tmp-xi.R, Stan's low-BFMI
  warning (filed LOW). Logs `dev/ciharden-log/final2-plain.sum`,
  `final2-gated.sum`. Against the final runs of 00:29 to 05:31: 177 more
  expectations in each tier, no new failure.
- Phase 8, sessions plain (rel0.89.0f, 13:27:44) and gated (rel0.89.0fg,
  15:32:33): 27 of 27 each. The 3 sessions in each tier with a count not
  0 are frmtmb.sample forward, reverse and preload, warn=1 each, the same
  BFMI warning; fail 0 and err 0 everywhere. lib: lines 243 per tier, all
  naming rellib-r30; upstream: lines 27, all brms 2.24.0 and mice 3.20.0.
  LEAK lines 70 plain and 227 gated (148 of them a Stan model load), 0
  without a tag, 0 naming package:emmeans. Summaries
  `dev/rel089-log/sessions-rel0.89.0f-sum.txt`,
  `sessions-rel0.89.0fg-sum.txt`.
- The round record's Verification, "The final runs after the release
  review", holds phases 1 to 8.
