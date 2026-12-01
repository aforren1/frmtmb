# Running log of the 0.85.0 consolidation (round of 2026-11-22)

Release tree `C:/Users/adf44/source/r/frmtmb-wt-rel085` (branch `wt-rel085`, off
`00c68f48`), library `C:/Users/adf44/source/r/rellib-r24`, base `rellib-r23` (0.84.0).
Machine output in `dev/rel085-log/` (gitignored). The record is `dev/round-20261122.md`.

## Lane records read (2026-11-30)

Per-lane digests by four read-only subagents, `dev/rel085-log/digest-<lane>.md`
(gitignored). The last verdict on disk in each lane tree's `dev/reviews/`, all SHIP:
gratia `2026-11-30-gratia-short3.md`, cumse `2026-11-29-cumse-rereview.md`,
slopecenter `2026-11-30-slopecenter-short.md`, parity3 `2026-11-29-parity3-short3.md`,
smoothsd `2026-11-30-smoothsd-short3.md`, aldglobal `2026-11-30-aldglobal-short2.md`,
nlpole `2026-11-30-nlpole-short5.md`, quadanchor `2026-11-30-quadanchor-short3.md`.

Lane paths (`dev/rel085-list.sh`, `dev/rel085-log/lists/`): gratia 42, cumse 69,
slopecenter 124, parity3 128, smoothsd 76, aldglobal 65, nlpole 109, quadanchor 145;
no lane deletes a path. Every lane HEAD is 00c68f48 on `wt-r85-<lane>`.

Stan cache: the release tree had 536 programs; 18 that lanes compiled after the
2026-11-29 library restore (17 in slopecenter, parity3, smoothsd, aldglobal and
quadanchor, 1 in parity3 only) were copied from parity3's cache: 554.

## Merge (2026-11-30)

`bash dev/rel085-merge.sh` (`dev/rel085-log/merge/`). Skipped as extracted copies:
`dev/reviews/quadanchor-review-files/` and `quadanchor-short{,2,3}-files/` (copies of
base and lane files, 22 MB; no review cites them as evidence to keep).

Result: gratia 42 paths, cumse 69, slopecenter 124 (2 conflicts), parity3 128 (1),
smoothsd 76 (1), aldglobal 65, nlpole 109, quadanchor 90 (55 skipped). No generated
file conflicted. Conflicts, resolved by hand:
- `R/se-reparam.R` `joint_cov_whole()` (slopecenter over cumse): cumse's structure
  (`joint_cov_held()`, then `joint_cov_inverse()` memoized, then
  `joint_cov_inverse_of()`), with slopecenter's reads: the defaults of
  `joint_cov_whole()` and `joint_cov_inverse()` are `Q = joint_precision(fit)`, and
  `joint_cov_inverse_of()` reads `sdr_joint_of(fit)$joint_root` (merge step 2).
- `R/methods-fit.R` `vcov_estimated()` REML branch (slopecenter over cumse): cumse's
  `jw <- joint_cov_whole(object, Q)` with `Q <- joint_precision(object)`.
- `R/methods-fit.R` `ranef()` condVar block (parity3 over slopecenter): parity3's
  deletion kept; slopecenter's intent there (`sdr_joint_of()` and
  `joint_lossy_warn()`) moved into `re_cov_ctx()` (below).
- `R/se-check.R` after `se_sd_scale()` (smoothsd over slopecenter): both,
  slopecenter's `se_sd_move()` then smoothsd's `se_sd_on_y_scale()` (merge step 1).

Semantic edits after the merge (merge step 2 and beyond the brief's list):
- `re_cov_ctx()` (parity3) reads `sdr_joint_of(object)` and calls
  `joint_lossy_warn()` where `joint_lossy`; on a centered fit its "sparse" route
  factors the centered precision `Qc` and solves `V = K Qc^-1 K'`
  (`re_sparse_rowvar()` takes `K` from the context). Measured by
  `dev/rel085-joint-probe.R`.
- `emm_basis.frmtmb_fit()` `held` (cumse's new `joint_root` term),
  `par_se_beta_joint()` (cumse, new) and `jcs_white_wanted()` (base) read
  `sdr_joint_of()`: a centered fit fills `joint_root` and drops the user tape's
  whitened precision at its first reader, so these answers hung on the call order.
- `tests/testthat/test-slope-center.R:351` read `attr(ranef(fd, condVar = TRUE)$g,
  "condSD")`, which parity3 refuses: now `ranef(fd)$g[, "Est.Error", ]`.
- slopecenter's text naming `ranef(condVar = TRUE)`: `joint_lossy_warn()`'s message
  and doc (`R/autoscale.R`), `?frmtmb_control` `autoscale` (`R/fit.R`), and the NEWS
  bullet now name the `Est.Error` of `ranef()` and `coef()`.
- Remaining direct readers of `jointPrecision`, `joint_root`, `diag.cov.random`,
  `joint_center` (`dev/rel085-log/readers.txt`, 43 lines), each with its route, are
  listed in `dev/round-20261122.md`.

NEWS (`dev/rel085-news.R`): core 52 bullets, 21 BREAKING, 9 sections; spatial 0.5.1
(parity3's bullet and the floor), sample 0.30.1, ode 0.7.5, survival 0.4.1 (a
"Needs frmtmb 0.85.0" paragraph each). Backlog (`dev/rel085-backlog.R`): heading
"## Filed at the 0.85.0 release (2026-11-30)", 6 blank lines restored before
subsections, both gratia MEDIUMs closed, "### From the consolidation" (3 LOW, 1
MEDIUM pointer); section HIGH 4, MEDIUM 15, LOW 34, CLOSED 10; 37 CLOSED lines of
the round in the file. `dev/upstream-bugs.md` equals quadanchor's (the only lane
that edits it; two "Also" paragraphs, no new id).
Versions (`dev/rel085-release-fix.sh`): frmtmb 0.85.0; spatial 0.5.1, sample 0.30.1,
ode 0.7.5, survival 0.4.1, each floor `frmtmb (>= 0.85.0)`; run-tests.R and
run-session.R name rellib-r24.
Install (`dev/rel085-install.sh`, `install-1.txt`, 15:17 to 15:19): frmtmb 0.85.0,
eam 0.14.0, latent 0.7.5, ode 0.7.5, survival 0.4.1, spatial 0.5.1, coupling 0.6.2,
sample 0.30.1, learn 0.7.4, drmTMB 0.7.0 (copied from rellib-r23), all in rellib-r24.
Focus tier started 15:2x (`dev/rel085-focus.sh`, 62 files, 2 R processes).

## Merge steps 2 and 3 measured (`dev/rel085-joint-probe.R`, log `joint-probe2.txt`)

Year design `y ~ x + (1 + x | g)`, x = ratio + z, 20 groups of 15, seeds 1 to 3,
against the standardized twin mapped exactly (b = A b'):
- A (default limit): every centered fit carries `cov_fixed_root`, so `re_cov_ctx()`
  takes route "jc" (get_joint_cov(), centered). ranef() Est.Error within 1.04e-6 of
  the twin at ratio 7 (seeds 1, 2: the two fits' own optimizer stops; 4.4e-16 on seed
  3), within 7.0e-14 at ratio 70, 4.8e-14 at 700, 6.2e-14 at 7000; coef() alike. No
  warning.
- B (joint_root_max = 10): route "jc", within 1.4e-12 at 70, 1.6e-10 at 700, 2.6e-8
  at 7000; one `frmtmb_joint_lossy` (ratio 7000 seed 3, whose values are within
  1.2e-8). CORRECTED after the release review (F2): `joint_root_max` does not choose
  `re_cov_ctx()`'s route (`cov_fixed_root` does; the size limit there is
  `re_dense_max()`, 8000), so this is route "jc" with the dense factor dropped, not
  an autoscaled fit above the limit. That measurement is the review's (F1): 3000
  groups x 4, 6006 joint parameters, ranef() 32.61 s and 1203 MB on route "jc",
  the sparse branch 0.00 s at 1.82e-9; 300 groups x 6 under ranef_dense_max = 500,
  NA 600 of 600 with a wrong-cause `frmtmb_ranef_dense`.
- C (the "sparse" route forced, cov_fixed_root and joint_root removed): the centered
  solves (`V = K Qc^-1 K'`) and parity3's Cholesky of the mapped Q both give the jc
  route's values at every ratio here. As first written no default fit reached this
  branch (every centered fit carries `cov_fixed_root`); the review's F1 opened it.
- D (merge step 3, `y ~ s(w) + x + (1 + x | g)`, ratio 7 and 70, seeds 1 to 3,
  smooth_sd_refit TRUE and FALSE): code 0 on all 12; logLik minus the twin's within
  4.2e-10; slope SE within 1.2e-7; fitted() SE within 1.4e-6; route (b)'s
  `prefit_point` kept on 4 of 6 per arm; the refit moved nothing (both arms identical).
- E: emmeans() SE identical before and after fitted() filled the centered joint.

## Focus tier and the axis rule (2026-11-30)

- Focus (`dev/rel085-focus.sh`, 62 changed test files, every gate on, rellib-r24):
  ran 62 of 62, pass 8462, fail 0, err 0, skip 0, warn 0; 62 lib: lines rellib-r24.
- Base (the same 62 files on rellib-r23): 56 of 62 files fail or err, fail 444,
  err 137, warn 50 (pass 6260); 62 lib: lines rellib-r23. Per file in
  `dev/ciharden-log/r085-focus-r23.sum`.
- Axis rule (`dev/rel085-axis.sh`, cumse's trace hook): CUMSE-AXIS lines 20 in
  test-se-reparam-reml.R (the positive control, cumse's own count), 0 in
  test-slope-center.R, test-autoscale.R, test-smooth-sd-refit.R, test-se-reparam.R,
  test-predfix.R, test-se-check.R, test-se-limit.R, test-ranef-brms-shape.R. The rule
  does not reach a route-(b) fit there, so the tier-3 wrapper never drops
  prefit_cov()'s factor in those files.
- codemeta.json regenerated (`dev/rel085-codemeta.R`, codemetar read the README URL
  and topics from the GitHub API, as at 0.84.0): version 0.85.0, gratia ">= 0.12.1";
  CRLF restored.
- Key tables: `dev/rel085-kt/` (51 script copies by a subagent, paths and libraries
  only; `expected.md`), queue `bash dev/rel085-kt/run-queue.sh` started 15:41 (one R
  process), log `dev/rel085-log/kt-queue.txt`, final line "KT END".
- Chain `bash dev/rel085-chain.sh` started 15:46 (PID 833045, 2 R processes), log
  `dev/rel085-log/chain.txt`, final line of `chain-run.txt` "CHAIN DRIVER END".

## Key tables on rellib-r24 (2026-11-30, `dev/rel085-kt/`, logs `dev/rel085-log/kt/`)

Queue 15:41:58 to 17:24:47, 83 items, every exit 0, no error or halt. Every item that
loads frmtmb names rellib-r24 (0.85.0); the four before arms (slopecenter cost-before,
rr4-mfx-before, rr4-sand-before, quadanchor ident-base) name rellib-r23 (0.84.0). The
driver's "(none printed)" on 12 items: 7 load no frmtmb (rr4-cmp, grid-sum, rbcmp,
nomove-sum, identcmp, accsum, quadanchor-table); the 4 calib items and oos print
"frmtmb 0.85.0 lib: .../rellib-r24" in a form the driver's grep misses. Compared
against `dev/rel085-kt/expected.md` and the lanes' own logs by a read-only subagent
(`dev/rel085-log/kt-compare.md`, diff of each log against the lane's with timing and lib
fields removed); spot-checked by hand (accsum, identcmp, grid-sum, cost-after).
- slopecenter: acc-C (G2 part C), rr3-mfx, g1meas (G1), rr4 mfx/sand/reml/cmp
  identical to the lane's fix-round-4 logs; calib x4 and oos identical in every
  non-time column to the lane's r3 TSVs; grid-sum "short D 0 (max 5.88e-05)", "12 of
  1920 (engaged 11)", "11 of 1200", D/F median 1.18, 90th 1.83; rbcmp short 4, silent 2,
  warn at max 13, min -3.97e-08. MOVED against fix-round-3 logs, as G1 predicts:
  rr2-mfx3 (F1) 1.1e-7 to 5.9e-7 / 3.6e-7 to 4.6e-6, NaN 0 of 300, no warning (were
  4.4e-7 to 6.0e-6), equal to g1meas-fix4d's in-sample rows; r3mfx (F1/F2) s <= 0.1 now
  finite and quiet (were NaN with frmtmb_cov_products), max 2.9e-6, ~g 1.1e-5, emmeans
  1.2e-6. Cost: first fitted() at 6000 rows after 0.61/0.55 s (age), 0.40/0.42 s (year),
  totals 1.17 to 1.44 s; before 2.59 to 3.07 s. The year figure is faster than the
  lane's 0.57 to 0.60 s (after/before 0.14 to 0.16 against the lane's 0.19 to 0.20):
  machine state, not code (the release review, F5: the lane library and rellib-r24
  interleaved in one driver agree within 0.02 s); NEWS keeps the lane's 0.57 to
  0.64 s.
- cumse: 4915 tables (ref-cum 6.673e-05; 1.072e-05 / 2.572e-08 ...; ref4915 1.822e-05,
  4.813e-05; cumlost 0 of 900) and ulp k = 2, 7 identical; one warning text is cumse's
  own final wording.
- parity3: route table identical to short3-route (no route changed, autoscale x*1000
  included); 10000 levels ranef/coef 0.72/0.72 s, 240/241 MB.
- aldglobal: proved-below-ref 0 on every line, 396 of 411 global; multistart counts
  equal; pend global 4 and 29; elfcount tables as the short check (the lane's seeds).
- nlpole: loose60 30 fits, 21 kept, 12 warned; false warnings 16 of 241, misses 0 of 28;
  survey "ALL rows 2555 differ 0", COSTSUM evals 4099561 both arms.
- smoothsd: no-move "200 16 184 of 184", moved and identical 0; add8 logLik on = off
  on 3 seeds, t_on/t_off 4.47, 4.72, 5.09 (lane 3.8 to 5.3); medians about 20 percent
  slower than the lane's on a loaded machine, ratio unchanged (2.08 against 2.10).
- quadanchor: "TOTAL fits 144 identical 144 differ 0" (ratio 1.02); the three
  reference-BLAS sweep logs equal fr16's FIT lines (0 silent, 48 of 63 run-off, 0
  unanchored); table ref rows equal fr16. The OpenBLAS arms run in chain phase 8.
- gratia (0.12.1 arms): FRM_CURVE 2.963456; fac 2.99540, 2.92315; seeds 20 of 20 held.
No count, flag, standard error or log-likelihood moved through the merge.

## The chain (2026-11-30 15:46 to 2026-12-01 04:56, `dev/rel085-chain.sh`)

- Phase 1, plain (NOT_CRAN only): ran 557 of 557, pass 37439, fail 0, err 0, warn 0,
  skip 293; 557 lib: lines rellib-r24. Per suite (files, pass, skip): frmtmb 357,
  27898, 243; coupling 11, 551, 5; eam 33, 1855, 5; latent 13, 700, 2; learn 16, 474,
  13; ode 11, 549, 1; sample 92, 4286, 18; spatial 8, 551, 6; survival 16, 575, 0.
- Phase 2, gated (every gate on): ran 557 of 557, pass 41257, fail 2, err 0, skip 0,
  warn 0; 557 lib: lines rellib-r24. The 2 failures: test-brms-suite-methods.R rows
  brmsfit-methods:811 and :814 "now HOLDS but is recorded as 'divergence'": the
  generated file of 0.84.0, which phase 3 regenerates (parity3: "rows 811 and 814
  wait for the ledger"). Per suite gated pass: frmtmb 31142; coupling 557; eam 1879;
  latent 706; learn 559; ode 551; sample 4654; spatial 634; survival 575.
  test-curve-gratia.R pass 17, fail 0 in both tiers.
- Phase 3, ported brms suite: bin 1 14 files, ledger, gen, guards exit 0 ("70 of 70
  guards behave"). Bin 2 STOPPED: "HOLDS but has manual verdict 'divergence':
  brmsfit-methods:136, 140, 142 in frmtmb ... the ledger was not written". parity3
  deleted those rows from `dev/brmsport-bin2-verdicts-manual.tsv`, but
  `dev/brmsport-bin2-verdicts-2t.R` writes that file and still added them. Fixed at
  consolidation: the three `add()` calls removed from the script (a comment says
  why); `bash dev/rel085-ledger-fix.sh` (`ledger-fix.txt`) reran bin 2 (exit 0;
  the manual tsv now equals parity3's; bin-2 verdicts 136, 140, 142 frmtmb
  divergence -> pass, the ML restatement, recorded and not counted), then
  test-brms-suite-methods.R gated alone: pass 162, fail 0, err 0. Ledger
  (`ledger-diff.txt`): pass 398 -> 400, divergence 48 -> 46 of 494; rows that moved: 2,
  brmsfit-methods:811 and :814, divergence / policy -> pass (the two the brief
  expects). Bin 2 (`bin2-diff.txt`): 308 rows, 0 rows and 0 value checks moved in
  the counted ledger. Bins 1 and 2: 638 of 823 (77.5%), 638 of 723 (88.2%), against
  636 (77.3%) and 636 (88.0%) at 0.84.0.
- Phase 3, docs: second roxygen over nine packages moved 1 file,
  `extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd`, back to its 00c68f48 text
  (the install's first roxygen of frmtmb.sample ran before the other extensions were in
  rellib-r24, so a cross-package link resolved otherwise; the tree now equals base
  there, and the installed help page of that topic is the first run's). Installed code
  against the tree: 0 functions differ in all nine (frmtmb 2815 compared, sample 335,
  eam 194, latent 67, survival 51, learn 47, spatial 45, ode 38, coupling 24).
  check_pkgdown OK for all nine; build-docs 9 of 9 sites.
- Phase 4, survey (RECORD=1, rellib-r24;rellib-r23): 172 pairs, 172 lib: lines
  rellib-r24 (0.85.0); headline **89.3, Wald [84.8, 93.9]** (bootstrap [84.5, 93.5]),
  no defect 93.0 [89.2, 96.8]: as 0.84.0. `dev/rel085-equiv-delta.R`: 0 verdicts
  changed; l1_const, l1_grad, l2_metric, l4_z moved on 0 pairs. Compat frames
  (`frame-diff-r23-r24.txt`): 12116 pairs both, 0 status moves, 12 note-only changes
  (the importance and quadrature `group:post_fit` rows, parity3).
- Phase 5, floors (each extension built in rellib-r24 over rellib-r23's 0.84.0 core,
  floor lowered to load): spatial 2 of 8 files fail (test-car.R 2 fail 10 err,
  test-spde.R 1 fail); sample 2 of 92 (test-brms-pins.R 2 err, test-sampling-ported.R
  1 err); ode 1 of 11 (test-ode.R 1 err); survival 2 of 16 (test-frailty.R 1 err,
  test-rp-floored.R 1 err). Each needs 0.85.0.
- Phase 6, translator audit: 132 pairs, 132 with a result, 66 with latent blocks,
  130 blocks, 2 untestable, 0 BLIND, 0 seen by less than 100 x tol; 132 lib: lines
  rellib-r24.
- Phase 7, R CMD check --as-cran (R_LIBS rellib-r24): frmtmb 0.85.0, spatial 0.5.1,
  sample 0.30.1, ode 0.7.5, survival 0.4.1: each "Status: 1 NOTE", the NOTE "checking
  HTML version of manual ... Skipping checking math rendering: package 'V8'
  unavailable"; tests [ FAIL 0 | WARN 0 ] in each (frmtmb PASS 27633 SKIP 279, spatial
  483/7, sample 4272/26, ode 545/2, survival 536/4).
- Phase 8, OpenBLAS (31 files, every gate on, 4 threads): 0.3.26 and 0.3.32 with
  LAPACK, CORETYPE unset and Haswell: each ran 31 of 31, pass 4191, fail 0, err 0,
  skip 0, warn 0; 31 lib: lines rellib-r24 per run; blas lines name
  Rob0.3.26-lapack and Rob0.3.32-lapack. quadanchor's OpenBLAS sweep arms
  (`kt/quadanchor-ob-sweep.txt`): the 5259 table equals fr16 row for row (ref alphax
  3/0, symsmall 1/0 4/0, weak 0/0 3/0; 0.3.32 and 0.3.26 alphax 1/0 0.0033, symsmall
  2/0 3/0 0.0083, weak 0/0 1/0 0.0007); shortfall symsmall median 0.0004 max 0.0033,
  weak 0.0003 max 0.0048, 0 of 63 above 0.03, 0 silent. `dev/ciharden-out/` deleted.
- Phase 9, sessions plain: 27 of 27, every SESSION line fail 0 err 0 warn 0; 243 of
  243 lib: lines rellib-r24; LEAK 70 (46 package load, 24 extension session state,
  0 untagged). frmtmb 27898, 28066, 28172 (forward, reverse, preload), files 344 of 357:
  13 files skip whole at file level without FRMTMB_BRMS_FIT_TESTS (test-brms-suite-
  brm, -brmsfit-helpers, -brmsformula, -brmsterms, -data-helpers, -emmeans, -families,
  -methods, -priors, -standata, test-latres-newrow-brms, test-linpred-layers-brms,
  test-me-newdata-brms); sample 4286 x3, files 87 of 92: its five test-brms-suite-*
  files (brmsformula, brmsterms, families, helper-copy, methods), the same gate.
- Phase 10, sessions gated: 27 of 27, every SESSION line fail 0 err 0 warn 0; 243 of
  243 lib: lines rellib-r24; LEAK 221 (194 package load, 142 of them Stan model loads;
  27 extension session state; 0 untagged). frmtmb 31144, 31312, 31418, files 357 of 357
  (preload skip 2: test-cox-home.R and test-families-extreme.R skip the case "names
  frmtmb.survival / frmtmb.eam when it is not loaded", which preload loads); sample
  4654 x3, 92 of 92. test-brms-suite-methods.R pass 162 in all three (after phase 3's
  regeneration).

## Records and the dry run (2026-12-01)

- `dev/round-20261122.md` written (the stub replaced); `dev/round-handoff.md` gains the
  0.85.0 section, and its header now says the library was lost nine times.
- Scratch removed: `dev/rel085-check/` (check logs and testthat.Rout copied to
  `dev/rel085-log/checklogs/`), `dev/docsci-site-rel085/`, `dev/ciharden-out/` (by the
  OpenBLAS script), the floors' scratch library (by its script),
  `dev/rel085-progress.md`. 44 GB free.
- `bash dev/rel085-commit.sh --dry-run` (`dev/rel085-log/commit-dry.txt`), exit 0:
  "drift guard: 8 lane counts as merged; 645 single-lane paths equal the release tree
  (consolidation edits aside); 27 multi-lane lane-path pairs merge into the release
  copy unchanged, 0 of them by a replay of the merge (31 exempt)"; lanes take 42, 69,
  124, 128, 76, 65, 109, 90 paths; wt-rel085 791; quadanchor leaves its four
  reviewer-copy folders untracked; main's only uncommitted path is
  dev/machine-library.md; fast-forward possible; "index sha256 of all 10 trees
  unchanged". The script reads no wt-r86 tree or branch (one comment names them).

## After the release review (2026-12-01, `dev/reviews/2026-12-01-rel085.md`, FIX)

Edits:
- F1, `R/methods-fit.R` `re_cov_ctx()`: `centered` (joint_center$Qc present, no
  se_lost, no cov_fixed_prop, no beta_whiten) keeps `cov_fixed_root` and the dense
  `joint_root` out of `other`, so a centered fit with nothing repaired takes the
  centered sparse route; the dense-limit warning's cause now "repaired it or holds it
  as a factor, or its joint precision does not factor"; the noRd doc of
  `re_cov_ctx()` and `?ranef` (a sentence on centered fits) updated.
- F1 test: `tests/testthat/test-ranef-centered.R` (new): route "sparse" and Est.Error
  of ranef() and coef() against the standardized twin at s = 1 and 0.1; finite with
  no warning under `options(frmtmb.ranef_dense_max = 10)`; 20 ulp draws (skip_on_cran).
  On the pre-fix rellib-r24 build (`dev/ciharden-log/r085-centered-prefix.sum`): pass
  49, fail 30; 28 are the defect (route "jc" on 2 + 20 draws; NA 40 of 40 with
  `frmtmb_ranef_dense`, 6), 2 were a line of the test itself (it read joint_center
  from sdr_of() before the first joint reader), corrected after.
- F1 filing: MEDIUM "get_joint_cov() on a fit with a centered random slope is slow"
  under "From the consolidation"; the slopecenter MEDIUM pointer gains the review's
  s = 0.03 flat-smooth design (3 of 4 warn, code 1 on 4 of 4).
- F1 NEWS (`dev/rel085-news.R`, rerun): the ranef bullet gains "A fit with a random
  slope that autoscale centers holds its covariance as a factor of the centered
  coordinates; where nothing was repaired, it reads the centered joint precision by
  sparse solves too." With F1 its "Memory grows with the number of levels, not its
  square" holds for centered fits too. Core 52 bullets, 21 BREAKING.
- F4, `R/interop.R` `emm_basis.frmtmb_fit()`: `sdr_of()` first; `sdr_joint_of()` only
  where neither `cov_fixed_root` nor `joint_root` is there and the joint is pending.
- F2: this log's part B, `dev/round-20261122.md` merge step 2 and
  `dev/round-handoff.md` corrected; the measurement above the limit is the review's.
- F3: quantreg-1 in `dev/upstream-bugs.md` (new "## quantreg" section before
  "## R (stats)"). `dev/upstream-bugs.md` added to CONS_EDITS of the commit script.
- F5: "not explained" replaced by the review's interleaved measurement.
- Line endings: `dev/test-backlog.md`, `dev/upstream-bugs.md`,
  `dev/round-handoff.md` back to CRLF throughout (Git Bash awk had dropped CRs).

Reruns: `nohup bash dev/rel085-review-fix.sh > dev/rel085-log/review-fix.txt 2>&1 &`
(msys PID 864, started 05:33), final line "REVIEW FIX END".

First rerun (`dev/rel085-review-fix.sh`, 05:33 to 05:48): 19 of 19 files pass on
rellib-r24, the 4 OpenBLAS arms pass, rellib-r23 fails as expected; but part D gave
route "sparse" with ranef() at 35.69 s and 1914 MB, part H the first emmeans() at
35.96 s, and the dry run stopped ("DRIFT wt-parity3 man/ranef.Rd").
- Part D: `dev/rel085-ranef-prof.R` (`ranef-prof.txt`): sdr_joint_of() 3.30 s,
  re_cov_ctx() 31.62 s on route "sparse", ranef() after it 0.00 s. The 31.6 s is
  `joint_precision()`'s once-per-fit `joint_reader_check()`, which measures a reader
  that inverts the mapped Q in user coordinates; the sparse route reads Qc and
  inverts nothing. Fixed: on a centered fit `re_cov_ctx()` reads the centered
  sdreport's `jointPrecision` directly (the lost-centering warning is said above it
  through `joint_lossy_warn()`).
- Part H: `dev/rel085-emm-prof.R` (`emm-prof.txt`): first emmeans() 36.82 s, of the
  profiled 23.0 s `emm_basis_grid` -> `get_joint_cov` -> `joint_precision` 22.6,
  `joint_reader_check` 20.6 (`joint_probe` 20.0, `solve_joint_precision` 0.66),
  `sdr_joint_of` 2.0; the second emmeans() 0.01 s, SE equal. So F4 takes effect in
  `emm_basis()`, but the grid route itself forms the joint and runs the check through
  `get_joint_cov()`: F4 saves nothing on such a fit (it is correct and kept). The
  review's premise that a population-level grid does not read the joint does not hold.
  The filed MEDIUM now names the cause (joint_reader_check()'s probe).
- Dry run: `man/ranef.Rd` (parity3 only) added to CONS_EDITS with a comment.
Second rerun: `nohup bash dev/rel085-review-fix2.sh > dev/rel085-log/review-fix2.txt
2>&1 &` (msys PID 445, driver bash 448, 05:53), final line "REVIEW FIX2 END".

Second rerun (`dev/rel085-review-fix2.sh`, 05:53 to 06:05, `review-fix2.txt`),
final line "REVIEW FIX2 END 2026-12-01 06:05:29":
- Roxygen moved no man file; core reinstalled ("DONE (frmtmb)").
- The 19 files on rellib-r24, every gate on: 19 of 19, pass 2204, fail 0, err 0,
  skip 0, warn 0 (test-ranef-centered.R 79, test-ranef-brms-shape.R 38,
  test-slope-center.R 132, test-autoscale.R 290, test-emmeans.R 110,
  test-interop.R 45, spatial test-car.R 132). The first rerun's rellib-r23 arm: 15
  of 19 files fail or err (test-ranef-centered.R pass 1, fail 2, err 3).
- OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE unset and Haswell, the four
  named files: each 4 of 4, pass 539, fail 0, err 0, skip 0, warn 0; 35 of 35 lib:
  lines over both steps name rellib-r24; copies deleted.
- ranef() profile (`fix2-ranef-prof.txt`): sdr_joint_of() 3.28 s, re_cov_ctx() 0.00 s
  on route "sparse", ranef() 0.00 s, coef() 0.00 s. Review part D: route "sparse",
  3.30 s, 1890 MB, NA 0 (was 35.69 s, 1914 MB). Part B: route "sparse", NA 0 of 600,
  no warning, as the twin. Part H: first emmeans() 35.88 s; sdr_joint_of() 2.64 s,
  then emmeans() 32.42 s; SE equal. emmeans() profile (`fix2-emm-prof.txt`): 37.04 s
  elapsed, of 23.28 profiled s `joint_reader_check()` 20.80 (`joint_probe()` 20.20),
  `sdr_joint_of()` 1.98; the second emmeans() 0.00 s.
- Dry run (`commit-dry-3.txt`) exit 0: 8 lane counts as merged; 645 single-lane
  paths equal the release tree; 27 multi-lane pairs clean, 31 exempt; lanes 42, 69,
  124, 128, 76, 65, 109, 90; wt-rel085 805 paths; main's only uncommitted path
  dev/machine-library.md; fast-forward possible; index sha256 of all 10 trees
  unchanged.
- frmtmb.sample's installed help: reinstalled from the tree in the first rerun
  ("DONE (frmtmb.sample)"), so it now has the tree's text.

## After the short check (2026-12-01, `dev/reviews/2026-12-01-rel085-short.md`, SHIP)

User: fix L1 and L2 before the commit, file L3.
- L1, `R/autoscale.R` `joint_lossy_warn()`: names "the Est.Error of ranef() and
  coef()" only where `re_centered_exact()` is FALSE; doc updated. New helper
  `re_centered_exact()` in `R/methods-fit.R` (the centered condition of
  `re_cov_ctx()`, plus no latent residual), used by both. Tests matching the
  message: none by text; `test-slope-center.R` by class (lines 410, 417). NEWS
  quotes only the class: unchanged.
- L2, `tests/testthat/test-ranef-centered.R`: new test "above joint_root_limit()
  ranef() skips the reader check" (joint_root_max = 10; s = 1, 0.1; route,
  joint_root NULL, joint_checked unset after ranef(), Est.Error against the twin; a
  later fitted() sets joint_checked and its warnings do not name ranef(); lossy
  warning required at s = 0.1). Not run on a pre-(b) build; by
  `ranef-prof.txt` (pre-(b): re_cov_ctx() 31.62 s, the check ran) it would fail there.
- L3: LOW filed under "From the consolidation".
Rerun: `nohup bash dev/rel085-review-fix3.sh > dev/rel085-log/review-fix3.txt 2>&1 &`
(msys PID 913, 06:15), final line "REVIEW FIX3 END".
Result (`review-fix3.txt`, "REVIEW FIX3 END 2026-12-01 06:20:33"): roxygen moved no
man file; core reinstalled. On rellib-r24, gated: test-ranef-centered.R pass 98,
test-slope-center.R 132, test-message-uniqueness.R 6, test-conditions-census.R 11;
fail 0, err 0, skip 0, warn 0. OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE
unset and Haswell: test-ranef-centered.R pass 98, fail 0 in each of the four; 8 of 8
lib: lines rellib-r24; copies deleted. Dry run (`commit-dry-4.txt`) exit 0: 8 lane
counts as merged, 645 single-lane paths equal, 27 multi-lane pairs clean (31
exempt), wt-rel085 809 paths, main's only uncommitted path dev/machine-library.md,
index sha256 of all 10 trees unchanged.

## Before the commit (2026-12-01)

- Short check 2 (`dev/reviews/2026-12-01-rel085-short2.md`): SHIP. Its N1 added to
  the L3 entry of `dev/test-backlog.md` (a multi-lane exempt path; no new exemption).
- Dry run (`commit-dry-5.txt`) exit 0: 8 lane counts as merged, 645 single-lane
  paths equal, 27 multi-lane pairs clean (31 exempt); wt-rel085 813 paths; main's only
  uncommitted path dev/machine-library.md; index sha256 of all 10 trees unchanged.
- The real run of `dev/rel085-commit.sh` was not made by the consolidating agent: the
  OK came relayed through the coordinator, not from the user directly, and the user's
  standing rule is no git operation without their say-so. It waits for the user.

## The first real run of the commit script (2026-12-01, by the coordinator)

`bash dev/rel085-commit.sh` (`commit-real.txt`) stopped at the first lane, gratia:
`git add -A` exited 1, "The following paths are ignored by one of your .gitignore
files: dev/brms-suite". No commit was made; wt-gratia's index holds the 42 staged
paths.
- Cause (scratch repo under the session scratchpad, `dev/rel085-log/addrepo.txt`, git
  2.51.0): an exclude pathspec whose literal prefix names an ignored directory
  (`:(exclude,glob)dev/stan-cache/**`, `dev/brms-suite/**`) makes `git add -A` exit 1
  although it stages the rest; wildcard excludes of ignored names
  (`dev/review-*-out*/**`, `dev/*.progress`) do not. The 0.84.0 script had neither.
- Patch: the two excludes dropped from SPEC (both folders are gitignored, so `git
  add -A` never takes them); a check that each is ignored in every tree
  (`git check-ignore -q`, read-only) stops the script otherwise; OUTDIR still names
  them. In the scratch repo the patched SPEC's `git add -A` exits 0 and stages exactly
  what `git ls-files --others --exclude-standard` with the same SPEC lists; a second
  add on the staged index exits 0 and stages the same.
- A rerun from the start is NOT safe while wt-gratia's index holds the 42 staged
  paths: take_list reads untracked and modified paths against the index, so it now
  lists none for gratia, and the script stops ("wt-gratia: the list of paths to commit
  is empty"; the dry run `commit-dry-6.txt` exits 1 there). The index must first be
  put back to HEAD's (`git -C <wt-gratia> reset -q`, which keeps the working tree), a
  git write the consolidating agent did not make.
