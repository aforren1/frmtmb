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

