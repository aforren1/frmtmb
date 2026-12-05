# Running log of the 0.87.0 consolidation (round of 2026-12-03, brms 2.24.0)

Release tree `C:/Users/adf44/source/r/frmtmb-wt-rel087` (branch `wt-rel087`, off
BASE `51f65ffe` = 0.86.0 `fa9d0a46` plus the CI pin and a backlog line), library
`C:/Users/adf44/source/r/rellib-r26`, base `rellib-r25` (0.86.0). brms 2.24.0 and
mice 3.20.0 are read from `uplib-r87` in every R process (the user library holds
brms 2.23.0 and mice 3.19.0). Machine output in `dev/rel087-log/` (gitignored).
The record is `dev/round-20261203.md`.

## Lane records read (2026-12-04)

Per-lane digests by one read-only subagent, `dev/rel087-log/digest-<lane>.md`
(gitignored). The last verdict of each lane, SHIP for all eight: compois
`2026-12-03-compois.md`, cox `2026-12-03-cox.md`, gpby `2026-12-03-gpby.md` (S1
to S3 done, `-fix.md`), misc `2026-12-03-misc.md` ("SHIP with item 1 done at the
release": the frmtmb.latent floor), ordbeta `2026-12-03-ordbeta.md` (round 2
short check, one LOW), ordinal `2026-12-03-ordinal.md` (round 3), ppout
`2026-12-03-ppout.md`, trunc `2026-12-03-trunc.md` (review SHIP; its short check
FIX on S1; the fix record says S1 is done; no re-review followed; a grep and
md5 check confirm the fix is in the tree).

Lane paths (`dev/rel087-list.sh`, against HEAD's tree; `dev/rel087-log/lists/`):
compois 66, cox 59 (14 skipped: `dev/reviews/cox-rv-base/`), gpby 53, misc 76,
ordbeta 68, ordinal 101, ppout 69, trunc 50. No lane deletes a path. Every lane
HEAD is 51f65ffe on `wt-r87-<lane>`.

Stan cache: the union of the eight lanes' caches (564 to 902 programs each),
945 programs, copied without overwriting; `dev/brms-suite/` from compois.

## Overlap table (paths two or more lanes change)

From `dev/rel087-log/overlap.txt`; hunks by function in `dev/rel087-log/hunks.txt`
(`dev/rel087-hunks.sh`).

| path | lanes |
|---|---|
| NEWS.md | all eight |
| dev/test-backlog.md | all eight |
| dev/upstream-bugs.md | compois, cox, ordbeta, ordinal, ppout, trunc |
| R/families.R | compois, cox, misc, ordbeta, ordinal, trunc |
| R/compat.R | compois, ordbeta, ppout, trunc |
| extensions/frmtmb.sample/NEWS.md | compois, ordbeta, ppout, trunc |
| R/links.R | compois, ordbeta, ordinal |
| man/frmtmb-links.Rd | compois, ordbeta, ordinal |
| R/families-cdf.R | compois, trunc |
| R/fit.R | gpby, misc |
| R/links-brms.R | compois, ordbeta |
| R/predict.R | misc, ordbeta |
| NAMESPACE | ordbeta, ppout |
| dev/famlink-gen-links.R | compois, ordbeta |
| extensions/frmtmb.sample/R/loo.R | ppout, trunc |
| extensions/frmtmb.sample/R/sample.R | compois, ordbeta |
| extensions/frmtmb.sample/man/frm_sample.Rd | compois, ordbeta |
| extensions/frmtmb.sample/tests/testthat/test-default-priors-dpar.R | compois, ordbeta |
| extensions/frmtmb.sample/tests/testthat/test-loo.R | ppout, trunc |
| man/frmtmb_family.Rd | cox, trunc |
| tests/testthat/test-brms-likelihood.R | ordbeta, ordinal |
| tests/testthat/test-nl-family.R | compois, ordbeta |
| tests/testthat/test-simulate-density.R | compois, ordbeta |

Against the brief's list: R/families.R also cox; R/links.R also ordbeta; R/compat.R
also ordbeta and ppout; R/predict.R is misc and ordbeta. No lane changes
`extensions/frmtmb.sample/R/methods-draws.R` but ppout. `dev/release/run-tests.R`
and `run-session.R` are ordbeta's alone.

## Merge (2026-12-04)

`bash dev/rel087-merge.sh trunc compois ordinal ordbeta misc cox gpby ppout`
(`dev/rel087-log/merge/`). Order: trunc first, as owner of `R/families-cdf.R`
and of the truncation paths that compois's sums and ppout's outputs read;
compois next (its `compois_cdf_sum()` sits under trunc's `log_window_two()`);
ordinal before ordbeta (owner of `R/links.R`'s `logit_eta`); ppout last (it reads
the families and CDF slots the others add). A trial (`dev/rel087-trial.sh`) gave
1 conflict in this order and in the two others tried. Result: 528 paths, one
conflict: `tests/testthat/test-brms-likelihood.R`, where ordinal and ordbeta each
insert a block after base line 480, both named "row 16h". Resolved by keeping
both, ordinal's first, and renaming ordbeta's rows 16h and 16i to 16n and 16o
(16h to 16m are taken, by ordinal's row here and by the dirichlet rows of
`test-simplex-brms.R`). No generated file conflicted. The markers the grep
reports in `dev/rel070-resolve.R` to `dev/rel073-resolve.R` are tracked marker
strings, unchanged.

Union merges: `dev/rel087-unioncheck.sh` checks that every lane block is in the
merged file. It found that the upstream list lost "- Status: not reported." and
its blank line at the end of ordbeta's last entry and of cox's entry (the union
keeps one copy of a shared suffix); both restored. NEWS and the backlog lost no
lane line (blank lines before five NEWS headings aside).

## Consolidation edits (2026-12-04)

- NEWS (`dev/rel087-news.sh`, `dev/rel087-news-ext.pl`): `# frmtmb 0.87.0`, a lead
  bullet (frmtmb now matches brms 2.24.0), the three "Families" sections in one,
  sections grouped; "BREAKING: A fit" lowercased; "brms #N" spelled "brms#N".
  Extensions: the development heading takes the version and a "Needs frmtmb
  0.87.0" line; frmtmb.sample's four preambles in one, bullets grouped;
  survival's one line over 80 columns rewrapped. frmtmb.spatial 0.5.2: one
  bullet (its help names brms 2.24.0).
- Versions and floors (`dev/rel087-release-fix.sh`): frmtmb 0.87.0;
  frmtmb.eam 0.15.0, latent 0.8.0, sample 0.31.0, survival 0.5.0 (each with a
  BREAKING item; each floor `frmtmb (>= 0.87.0)`); spatial 0.5.2 (help only;
  floor unchanged); coupling, learn and ode unchanged. Suggests `brms (>= 2.24.0)`
  in core, frmtmb.sample and frmtmb.survival; mice keeps no floor.
- CI (`dev/rel087-ci.sh`): the 12 workflows equal fa9d0a46's blobs, file by file;
  no pin left.
- Run scripts: `dev/release/run-tests.R` and `run-session.R` name rellib-r26;
  brms 2.24.0 is reached with `FRMTMB_RELLIB=C:/Users/adf44/source/r/uplib-r87`.
  They and `dev/ciharden-run1.R` print `upstream: brms ...` and `upstream: mice
  ...` lines after the `lib:` line.
- Upstream list (`dev/rel087-upstream.pl`, `dev/rel087-renum.sh`): trunc keeps
  brms-54 and -55; ordbeta's 54 to 56 are 56 to 58; cox's 54 is 59; ppout's
  brms-ppout-1 to -6 are brms-60 to -65; brms-ppout-7 is merged into brms-56. The
  lanes' references are rewritten by each lane's map (R/pp-output.R, findings,
  reviews, `dev/ppout-dwq.R`). Triage Status lines (`dev/rel087-triage.pl`):
  confirmed by a source read and stancode() in `dev/rel087-log/triage/`.
- misc LOWs: `optim_lbfgsb_names()` read by `optim_lbfgsb_ctrl()` and
  `allFit()`; `restart_rel_tol()` no longer reads `reltol` under optim; two
  tests in test-optim-ctrl.R.
- The "2.23" sweep (a subagent; 69 edits of the version in user-facing text,
  R/compat.R most). It converted 20 CRLF files to LF; all restored to CRLF and
  checked against a lane checkout with `git ls-files --eol`. Two compat notes and
  the cs() warning (`dev/rel087-compat-fix.pl`).
- ordbeta round-2 LOW, doc half (`dev/rel087-ordbeta-low.pl`).
- ppout: the test comment in test-pp-output.R; backlog CLOSED line.
- Backlog (`dev/rel087-backlog.pl`).

## Install (2026-12-04, `dev/rel087-install.sh`)

Core roxygen under brms 2.24.0 moved no file beyond the lanes' own man edits:
every lane's hand-merged man/ and NAMESPACE equal roxygen's output. Extension
roxygen moved one file, `extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd`
(usage `posterior_samples(model, ...)`): that is gratia's generic, not brms's
(brms 2.23.0 and 2.24.0 both define `posterior_samples(x, pars = NA, ...)`), so
BASE's bytes are kept, as at 0.86.0. Second install (`install-2.txt`) after the
edits: frmtmb 0.87.0, eam 0.15.0, latent 0.8.0, ode 0.7.5, survival 0.5.0,
spatial 0.5.2, coupling 0.6.2, sample 0.31.0, learn 0.7.4, drmTMB 0.7.0, brms
2.24.0 and mice 3.20.0 from uplib-r87.

Merge step 2, static: `dev/rel087-globals.R` on rellib-r26: 0 calls that resolve
nowhere.

## Runs

- Chain `bash dev/rel087-chain.sh 0 1 2 8 9 10 7`, started 2026-12-04 10:02.
  Phase 0: focus 68 of 68 on rellib-r26, pass 9002, fail 0, err 0, skip 0, warn
  0; on rellib-r25 34 of 68 files fail or err, fail 277, err 95, warn 2. Every
  `upstream:` line brms 2.24.0 and mice 3.20.0 from uplib-r87.
- Key-table queue `bash dev/rel087-kt/run-queue.sh` (78 items, one R process),
  started 2026-12-04.

## Main's answers (2026-12-04) and the re-keying of the port

- Main: port classification as proposed (com_poisson and
  distributions_analytical 2P; distributions_relations and numeric-helpers
  3I); headline twice (full 2.24.0 set; files that existed in 2.23.0). The
  censored ordbeta mixture (brms-57) is kept as a deliberate extension.
  trunc S1 verified by main on the merged tree (R/families-cdf.R:1561).
- ordbeta's renamed rows: `dev/ordbeta-findings.md` and
  `dev/reviews/2026-12-03-ordbeta.md` now say 16n and 16o (lane: 16h, 16i).
- Re-keying (a subagent; dev/ only, no R): `dev/rel087-linemap.py --apply`
  once on 13 files (manual 10, manual-fit 68, own 6, notes 1, bin2 manual 60,
  manual-2p 12, rel071 10, rel072 4, rel073 1, rel081 1, verdicts-2p 32,
  verdicts-2t 4), and the bare numbers by hand (`dev/rel087-log/rekey-hand.tsv`;
  `bin2_policy_unported` in `dev/brmsport-bin2-adapters-spec.R` too).
  Originals in `dev/rel087-log/rekey-before/`. 311 re-keyed ids, text equal in
  both trees (`dev/rel087-log/rekey-verify.tsv`); 119 unmoved ids equal. The line
  map paired five repeated `expect_true(length(res) == n)` lines of
  tests.distributions.R to the wrong row (164, 174, 185, 200, 210 to 192, 206,
  221, 245, 263); corrected to 190, 204, 219, 241, 259 by their `res <- p...()`
  line, in the files and in `dev/rel087-log/brms-linemap.tsv` (the original is
  `brms-linemap-orig.tsv`). Two ids whose text changed are re-keyed with a
  note and wait for their verdicts: brmsfit-methods:471 to 477 (2.24.0 tests
  `loo_compare$elpd_diff[2]`, so the "upstream" verdict of frmtmb.sample no
  longer holds) and distributions:111 to 136 (2.24.0 tests a
  `pinv_gaussian(qinv_gaussian(p))` round trip; the "row holds" claim needs
  `qinv_gaussian()`).

## Key tables (queue ended 2026-12-04 11:58:07)

`dev/rel087-kt/run-queue.sh`, 78 items, compared against
`dev/rel087-kt/expected.md` by a read-only subagent
(`dev/rel087-log/kt-compare.md`): SAME 58, MOVED-EXPECTED 20, MOVED 0, FAILED 0,
MISSING 0 (`compois-surv-before` exit 1 and `cox-rvfixgddm-before` FAIL 2 by
design). Every header: 0.87.0 from rellib-r26 (0.86.0 from rellib-r25 on base
arms), brms 2.24.0 from uplib-r87. Open: the trunc #1956 sweep's 23 com_poisson
cases error in the probe (`dev/reviews/trunc-rv-cases.R` passes `nu = 1.3`; the
merged com_poisson takes `shape`), so com_poisson is not measured there; rerun
with `shape = 1.3`. The trunc base gradient table of the findings is from an
older script (frm and brms columns reproduce). gpby class byhn cost m3 1.706
against 1.430 (short rows; read as timing noise).

## The ported suite (started 2026-12-04 12:09)

`bash dev/rel087-port.sh`: a copy of the release tree at
`C:/Users/adf44/source/r/rel087-porttree` (no .git, the release tree's Stan
cache), so that the port's gen step does not rewrite the test files the chain
reads; one R process; `dev/rel087-ledger.sh all`, then `dev/rel087-bin2.sh all`.
The changed files are copied back after the chain ends.
- First pass (12:09 to 12:11): classify and gen0 exit 0; bin 1 14 files, 14
  RESULT lines, every one fail 0; the ledger stopped on 18 rows of 2.24.0 that
  have no verdict; bin 2 stopped at its release check. Cause of the second:
  `brms_suite_version` (`dev/brmsport-suite.R`) is `read.dcf()[1L, 1L]`, which
  keeps the field name "Version", so `identical()` against the unnamed
  `format(packageVersion("brms"))` was FALSE for brms 2.24.0 itself
  (`dev/rel087-log/probe/vcheck.R`). Fixed with `unname()`; the check still
  refuses any other release.
- The 18 rows (14 ids) get verdicts in `dev/brmsport-verdicts-manual.tsv`,
  each on its own line: families:120, 121, 122 (brms-internal) and 137 (stan),
  ordbeta's fields, as xbeta's rows 117 to 119 and 136; data-helpers:41 and 42
  (brms-internal) and 44, 51, 56, 60, 66 (stan): an empty brm() fit of an mrf
  smooth over a factor matrix (brms#1935), whose frmtmb rule
  test-mrf-newdata.R tests; priors:167 and 173 (divergence, class: a
  frmtmb_priorlist pairs coef and resp element-wise, as brms 2.24.0) and
  priors:176 (divergence, policy): `set_prior()` with argument lengths 2 and
  3 is refused by both, but frmtmb recycles lengths that divide the longest
  (2 and 4 give 4 rows) where brms 2.24.0 refuses
  (`dev/rel087-log/probe/setprior.R`). Filed in the backlog.
- Second pass `bash dev/rel087-port2.sh` (12:13): ledger exit 0, "Bin 1
  passes: 413 of 521 (79.3%)" (pass 413, divergence 49, cannot transfer 59;
  0.86.0: 400, 46, 48 of 494); frmtmb.sample 156 of its 180 runs; gen and guards
  exit 0, "70 of 70 guards behave"; bin 2 running.
- Bin 2 (`dev/rel087-port3.sh`, `bin2.sh post`, four passes 12:16 to 12:22):
  - 2T: brms 2.24.0 has 61 assertions; the two new ones are bayes_R2()'s
    fallback warning and `method = "residual"` (brmsfit-methods:117 and 121,
    texts `expect_warning(` and `expect_no_warning(`, no 2.23.0
    counterpart). Added to the targets, and on the ML fit to the no-draws
    rows beside 124, 127, 129 (`dev/brmsport-bin2-verdicts-2t.R`).
  - 2P: 20 rows of brms 2.24.0's new q functions (von_mises, exgaussian,
    inv_gaussian, the zero-inflated and hurdle families) and the hurdle r
    functions: cannot transfer, no-quantile and absent (SPEC.md:153-154),
    with distributions:136 (re-keyed from :111). log_lik:462 and :478 hold
    as value checks; their verdicts are dropped by
    `dev/rel087-bin2-moves.R`, sourced after the earlier releases' moves
    (`dev/rel087-bin2-verdicts.pl`). brmsfit-methods:477 on draws holds
    (2.24.0 reads `$elpd_diff`); its "upstream" verdict is gone.
    distributions:291 (2.23.0's :238) note: frmtmb is now NaN only where
    brms's probability is negative (3 of 15 mismatches, 5 at 0.86.0).
  - Result: every bin-2 file fail 0; "Bins 1 and 2 pass: 653 of 1084
    (60.2%)"; "653 of 831 pass (78.6%)" over every assertion but the 253
    with no counterpart by decision; 0.86.0: 638 of 823 (77.5%), 638 of 723
    (88.2%). The 87 "not ported (cost)" rows are brms 2.24.0's new bin-2P
    blocks in files that existed in 2.23.0. On the files of 2.23.0 only (the
    84 rows of tests.com_poisson.R and tests.distributions_analytical.R are
    all no-counterpart): 653 of 1000 (65.3%), 653 of 831 (78.6%).
  - Diffs (`ledger-diff.txt`, `bin2-diff.txt` in the copy): bin 1 0.86.0
    400 / 48 / 46 of 494, 0.87.0 413 / 59 / 49 of 521; 0 rows only before, 27
    only after (brms 2.24.0's new rows); no shared row's outcome or class
    moved (two reasons re-worded: brmsfit-methods:175, 814). Bin 2: 2 rows
    only before (brmsfit-methods:471 and distributions:111, re-keyed to 477
    and 136), 220 only after; one shared row moved, log_lik:302 divergence
    (parameterization) to cannot transfer (reference), as compois's
    findings say; value checks log_lik:462 and :478 moved to holds.

## The chain's results (2026-12-04 10:02 to 19:47)

Directory counts: core 376, extensions 203, 579 test files.
- Plain (phase 1): 579 of 579, pass 39778, fail 1, err 0, warn 0, skip 303.
  Gated (phase 2): 579 of 579, pass 43666, fail 1, err 0, warn 0, skip 0.
  The one failure in both: test-codemeta.R:33, codemeta.json still 0.86.0
  (regenerated after the chain; `dev/rel087-codemeta.R`). Every lib: line
  rellib-r26; every upstream: line brms 2.24.0 and mice 3.20.0 (uplib-r87).
- The five CI failures of fa9d0a46, gated: test-draws-spellings.R pass 101,
  test-cox-bhaz.R pass 396, test-guardrail1.R pass 42,
  test-brms-likelihood.R pass 572, test-pooled-anova.R pass 65; fail 0 each.
  test-brms-lik-cdfs.R gated pass 84, fail 0 (its line 87 holds).
- OpenBLAS (phase 8), 62 files each of 0.3.26, 0.3.26 Haswell, 0.3.32,
  0.3.32 Haswell: pass 7198, fail 0, err 0, warn 0 in all four.
- Sessions plain (phase 9) and gated (phase 10): 27 of 27 each, untagged LEAK
  0; fail only test-codemeta.R in frmtmb's three sessions of each tier.
- Phase 7 (R CMD check) did not run: `dev/rel087-check.sh` refused the tree
  ("STRAY FILES, not building:
  ./extensions/frmtmb.eam/tests/testthat/testthat-problems.rds"), which the
  key-table queue's by-design failing item left (10:32). Deleted; the check
  runs in the post-chain driver.

## After the chain (2026-12-04 evening)

- Port outputs copied back (112 paths, `dev/rel087-log/port-changes.txt`),
  line endings unchanged against a lane checkout; the copy deleted.
- `set_prior()` (main's decision, no LOW): refuses argument lengths other
  than 1 or the common one, in brms 2.24.0's words (R/priors.R); test in
  test-brms-formula-priors.R (seen to fail on rellib-r25: fail 1, err 1);
  NEWS BREAKING under "Priors"; the priors:176 verdict removed; bin 1 now
  414 of 521, bins 1 and 2 654 of 1084 (60.3%), 654 of 831 (78.7%).
- frmtmb.sample NEWS: parity "within 2e-12" (main-variant maximum 1.964e-12).
- trunc #1956 for com_poisson with `shape = 1.3`
  (`dev/rel087-kt/trunc-sweep-cp.R`, `trunc-sweep-cp-check.R`): 23 rows, tape
  against doubles 0, against a direct sum of brms's dcom_poisson() 3.46e-14,
  finite gradients 23 of 23.
- gpby byhn cost rerun (`gpby-byhn-rerun.txt`): m1 1.280, m3 1.399, m11 2.114
  (lane 1.430 at m3; the queue's 1.706 was noise).
- Merge step 3 (`dev/rel087-kt/ms3-probe.R`, `ms3-chain.R`): com_poisson (shape
  2 and 0.3, with and without trunc [1, 8]), compois(), ordbeta(), truncated
  poisson and gaussian: every output within 5e-12 of a direct computation or
  brms where brms is right; quantiles exact. New upstream entry brms-66
  (truncated quantile at p = 1 above ub). Backlog MEDIUM: a truncated
  com_poisson fit to clamped data ran to mu 1.9e-318 at code 0.
- Post driver `bash dev/rel087-post.sh` (started 19:53): port (bin 1 priors,
  ledger, gen, guards, bin 2 post, every step exit 0), focus2 (17 files: plain
  pass 217, gated pass 892, fail 0), OpenBLAS on the 17 (4 runs, pass 892 each,
  fail 0); then check, sessions of frmtmb and frmtmb.sample, docs, survey,
  audit.
- The clamped com_poisson fit (main's request; `dev/rel087-kt/cpclamp.R`,
  `out/cpclamp-r26.txt`, `out/cpclamp-r25.txt`): frm() warns
  (`frmtmb_conv_gradient_nonfinite`), code 0 "X-convergence (3)", logLik
  -82.9394741875, mu 1.85e-318, shape 6.50e-5, intercept SE NaN. No finite
  maximum: the limit family exp(c y) on 1..8 has logLik -82.9392732186
  (c = -0.0477), the profile of the direct mode-form likelihood rises to it
  as shape falls (1e-2: -82.9706; 1e-4: -82.9395813; 1e-7: -82.9392735), and
  brms's dcom_poisson() at the fit's parameters gives the fit's logLik to
  every printed digit. compois() on the same data: "Boundary fit:
  nu_(Intercept) ... toward -Inf" (a message), logLik -82.9392732268, the
  same on rellib-r25 and rellib-r26. Correct but degenerate, and not
  silent; the backlog item is LOW (name the boundary for the mode form).

## The post driver (2026-12-04 19:53 to 2026-12-05 02:29) and the records

- R CMD check --as-cran: frmtmb, eam, latent, sample, spatial, survival: Status
  1 NOTE each (HTML manual math, V8); tests FAIL 0 (`dev/rel087-log/checklogs/`).
- Sessions rerun (frmtmb, frmtmb.sample; three orders): plain and gated fail 0,
  untagged LEAK 0. Docs: 0 roxygen moves, check_pkgdown OK x9, 9 of 9 sites,
  installed code 3715 functions, 0 differ. Survey: 89.3 [84.8, 93.9], 0 of 172
  verdicts changed. Audit: 132 pairs, 0 BLIND.
- Records: `dev/round-20261203.md`, `dev/round-handoff.md`. Commit script
  `dev/rel087-commit.sh` with CONS_EDITS (30) and MULTI_EXEMPT (5) from
  `dev/rel087-consedits.sh`; REL_PATHS 719 (the release list less
  `dev/rel087-kt/out/`, which the pathspec excludes). `dev/rel087-progress.md`
  removed (the work it tracked is done).

## Fix round after the release review (2026-12-05)

F1, F2, F3 and L1 to L5 of `dev/reviews/2026-12-05-rel087.md`; see the record,
"After the release review". REL_PATHS 722; MULTI_EXEMPT gains trunc:R/families.R
(L4 changed a roxygen line of trunc's); dry run `commit-dry-4.txt`, exit 0, index
sha256 of all 10 trees unchanged.
