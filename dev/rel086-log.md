# Running log of the 0.86.0 consolidation (round of 2026-11-30)

Release tree `C:/Users/adf44/source/r/frmtmb-wt-rel086` (branch `wt-rel086`, off
BASE `f4dddeef` = 0.85.0 `cdef52b7` plus the mitml test fix), library
`C:/Users/adf44/source/r/rellib-r25`, base `rellib-r24` (0.85.0). Machine output
in `dev/rel086-log/` (gitignored). The record is `dev/round-20261130.md`.

## Lane records read (2026-12-01)

Per-lane digests by four read-only subagents, `dev/rel086-log/digest-<lane>.md`
(gitignored). The last verdict in each lane tree's `dev/reviews/`, all SHIP:
smallsilent `2026-11-30-smallsilent-short.md`, ordmix `2026-11-30-ordmix-short.md`,
drawlaw `2026-11-30-drawlaw-short2.md`, gp `2026-12-01-gp-short4.md` (after fix
round 3, `2026-12-01-gp-fix3.md`; main's message of 2026-12-01 said SHIP).

Lane paths (`dev/rel086-list.sh`, `dev/rel086-log/lists/`). The list reads every
path against HEAD's tree, not the index (main moved the lanes onto 0.85.0; an
index could lag). At the merge every lane's index equaled its HEAD (ls-files -s
against ls-tree: 0 lines differ in all five trees). smallsilent 79 (66 taken, 13
skipped), ordmix 76 (69, 7), drawlaw 69 (64, 5), gp 87 (87, 0). Skipped: the
reviewers' copies of base files (`dev/reviews/ordmix-rv-base/`,
`dev/reviews/*-rv-base-*`). No lane deletes a path; no lane path is under
`extensions/`. Every lane HEAD is cdef52b7 on `wt-r86-<lane>`.
`extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd` in the smallsilent
tree equals cdef52b7's bytes, so the HEAD-based list does not name it and
nothing was taken from it.

Stan cache: each lane has 553 programs, the same 553 names in all four; copied
from ordmix with `dev/brms-suite/` (both gitignored, checked).

## Merge (2026-12-01)

`bash dev/rel086-merge.sh smallsilent ordmix drawlaw gp` (the brief's order but
smallsilent first: it shares no file with drawlaw and one hunk-separate file each
with ordmix and gp; `dev/rel086-log/merge/`). Result: smallsilent 66 paths,
ordmix 69, drawlaw 64, gp 87; 0 conflicts; no generated file conflicted. The
markers the script's grep reports are in `dev/rel070-resolve.R` to
`dev/rel073-resolve.R` (tracked, unchanged; they hold marker strings as code).

Hunks of the multi-lane files against cdef52b7 (`dev/rel086-hunks.sh`,
`dev/rel086-log/hunks/hunks.txt`), each in its own functions:
- `R/fit.R`: ordmix in fit_assembled() (frm()'s objective scale, lane 1768),
  sdr_of() (3094), frmtmb_control()'s `starts` help (3488), optimize_obj(),
  opt_fn_scale(), frame_weight_scale() (4206 to 4353), newton_polish() (5711 to
  5843); gp in check_convergence() (7561, 7745).
- `R/se-check.R`: ordmix se_deferred_report() and se_flush_deferred() (4098,
  4128); gp se_edge_sd() (630) and se_boundary_names() (3650).
- `R/families.R`: smallsilent ad_pos(), ad_min(), ad_max() and the new far
  helpers (3891 to 3898); ordmix from ord_cumulative_logpmf() (4926) to
  mixture_ord_degenerate_check() (7355).
- `R/frame.R`: smallsilent loglik_rows_key() and the new loglik_aterms_key()
  (2296 to 2326); gp from smooth_map_of() (2902) to assemble_frame() (4935).
- `R/predict-brms.R`: drawlaw 185 to 2534 (base lines; the brief's "2210" is
  where draw_check_dirs() starts in the lane tree, its last edit is in
  draw_limit_restore() at base 2534); gp gp_drawn_b() to gp_field_draw() (2668
  to 2831).

NEWS: the union merge gave one `# frmtmb (development version)` heading with the
lanes' sections; renamed `# frmtmb 0.86.0`, a blank line restored before
`## Fitting`, `## Predictions` and `## Gaussian processes`, and one version
number as provenance replaced (drawlaw: "as many proposals as 0.84.0 drew for
it" now "as a call drew for it before"). Sections: Families, Model comparison,
Conditional effects (smallsilent); Fitting, Ordinal mixtures (ordmix);
Predictions (drawlaw); Gaussian processes (gp). No line above 80 columns.

Backlog (`dev/rel086-backlog.pl` on an LF copy, written back CRLF): the union
merge gave one section "Filed in the round of 2026-11-30" with the four
`### From lane` subsections (smallsilent 6 LOW, ordmix 6 LOW, drawlaw 7 LOW, gp 1
HIGH, 1 MEDIUM, 3 LOW); renamed "## Filed at the 0.86.0 release (2026-12-01)";
"### From the consolidation" added (the se_edge_sd() LOW); a CLOSED line under
the 0.85.0 L3/N1 entry. 23 CLOSED lines of the round (ordmix 6, drawlaw 6,
smallsilent 4, gp 7), all kept. `dev/upstream-bugs.md`: no lane edits it.

## Consolidation edits

- 0.85.0 short checks L3 and N1 (`R/methods-fit.R` re_centered_exact(), one
  function): TRUE only where `joint_center$K` has the joint precision's
  dimensions and `Qc` factors. A fit without them takes a not-centered fit's
  routes in re_cov_ctx() (route "jc" through the factor, or the sparse route on
  the mapped `Q` read through joint_precision() with its reader check), and
  joint_lossy_warn() reads the same answer. Test: test-ranef-centered.R "a
  centered joint that cannot be read exactly is not route sparse" (K removed;
  Qc negated).
- Versions (`dev/rel086-release-fix.sh`): frmtmb 0.86.0; no extension bumped
  (none changed); run-tests.R and run-session.R name rellib-r25.
- codemeta.json (`dev/rel086-codemeta.R`): version 0.86.0, mitml in
  softwareSuggestions (BASE's test fix), file size; CRLF kept.

## Install (2026-12-01 11:05, `dev/rel086-install.sh`, `install-1.txt`)

frmtmb 0.86.0 and eam 0.14.0, latent 0.7.5, ode 0.7.5, survival 0.4.1,
spatial 0.5.1, coupling 0.6.2, sample 0.30.1, learn 0.7.4, drmTMB 0.7.0 (copied
from rellib-r24), all in rellib-r25. Core roxygen moved no file beyond the lanes'
own man edits: `man/frmtmb-gp.Rd` from R/gp-by.R is byte-identical to lane gp's
hand-edited copy (git hash-object 0b3367e5 both); conditional_effects.Rd,
frmtmb_control.Rd, mixture.Rd and predict.frmtmb_fit.Rd equal their lanes'.
Extension roxygen, run after all eight were installed, moved one file:
`extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd` (usage
`posterior_samples(model, ...)`, gratia's generic, and the `...` item order),
as lane smallsilent saw. Restored to cdef52b7's bytes and frmtmb.sample
reinstalled; filed LOW under "From the consolidation".

## The probes and the first focus tier (2026-12-01 11:27 to 11:40)

Chain `bash dev/rel086-chain.sh` (phases 0 to 10 without 5) and the key-table
queue `bash dev/rel086-kt/run-queue.sh` (built by a subagent: 40 script copies,
paths and libraries only; `dev/rel086-kt/expected.md`) started 11:27.
- Merge step 2 (`dev/rel086-gpdefer.R`, `kt/cons-gpdefer-r2{5,4}.txt`):
  gpw_row(3, seed 2 and 4), at-fit and with the check forced to wait
  (se_check_np_free and se_check_share set to 0): on rellib-r25 every arm says
  one message at frm(), `frmtmb_gp_white/frmtmb_gp_basis`, and nothing at the
  first summary(), the second, or vcov(); `waits TRUE` on the deferred arm; the
  length scale's SE NaN in all four. rellib-r24: no condition, seed 2's SE
  437.7 (the defect gp fixes) in both arms.
- Merge step 3 (`dev/rel086-gpdraw.R`, `kt/cons-gpdraw-r2{5,4}.txt`): 9 gp()
  fits (gp(x) + (1 | g) on 30 rows, poisson gp(x) on 40, gp(x) with sigma ~ z),
  seeds 1 to 3, predict(ndraws = 4000): identical answers and conditions on both
  builds; no fit reweighted (no pool), one `frmtmb_draw_held`, one
  `frmtmb_draw_wide_tail` (small seed 2: its variance-component direction
  fires and the side is too near the threshold to narrow), none narrowed.
  Times 2.2 to 5.8 s on rellib-r25, 2.1 to 5.5 s on rellib-r24.
- Merge step 6 (`dev/rel086-ce-slope.R`, `kt/cons-ce-slope.txt`): the raw-year
  fit is centered (`joint_center` TRUE, Qc TRUE, K 46x46 = Q 46x46); the
  hand-centered arm has none. boot/Wald 0.987 0.971 1.040 (raw) and 0.887 1.021
  0.977 (centered by hand), the lane's numbers.
- Focus tier on rellib-r25: 33 of 33 files, pass 3298, fail 2, warn 2: both in
  the consolidation's new test of test-ranef-centered.R. Cause: `cen$K` with
  `K` removed matched `Ki` by partial matching, so re_centered_exact() still
  said TRUE and route "sparse" solved with `Ki`; and CHOLMOD warns before it
  fails on a Qc that is not positive definite. Fixed: `cen[["K"]]` in
  re_centered_exact() and re_cov_ctx() (whose K line now reads K only on a fit
  re_centered_exact() passed), and the Cholesky's warning caught. Base (the same
  33 files on rellib-r24): 13 files fail or err, fail 127, err 15, warn 5.
- The chain and the queue were stopped at 11:40 (their R processes matched on
  this tree's path), core reinstalled (`install-2.txt`), test-ranef-centered.R
  alone: pass 104, fail 0, warn 0. The aborted logs are in
  `dev/rel086-log/aborted-1/`. Both restarted 11:42 from the start.
- Focus rerun (11:42 to about 12:05): rellib-r25 33 of 33 files, pass 3300,
  fail 0, err 0, skip 0, warn 0; rellib-r24 13 of 33 files fail or err, fail 127,
  err 15, warn 5 (pass 2983).

## Key tables and the second gp() draw probe (2026-12-01)

- Queue (`dev/rel086-kt/run-queue.sh`, 11:42 to 13:40, `kt/queue.txt`): 93 items
  exit 0, "KT END". Compared against `dev/rel086-kt/expected.md` by a read-only
  subagent (`dev/rel086-log/kt-compare.md`): 88 lane items SAME 84,
  MOVED-EXPECTED 4, MOVED 0, MISSING 0. Lane arms read rellib-r25 (0.86.0),
  base arms rellib-r24 (0.85.0). The four: ordmix llobj 11 of 422 (record 38 of
  422 from its first build, which divided every weighted fit; max rel 1.12e-15);
  ordmix defer lane block 320 fits (the lane ran 240), 0 errors, HIDDEN 0, FALSE
  ALARMS 0, seed 38 said at summary(), the 240 in common identical; the new
  cum_sratio slope1000 lane design 40 / 0 / 2 as base; drawlaw fires-wo numbers
  identical, `said` reads `frmtmb_draw_held,frmtmb_draw_narrowed` on 5 of 10
  (as hist-fr2 on the lane's SHIP build).
- Cost ratios rerun at one process beside the chain's two: gp grid 2.448 (lane
  2.457), per n 1.822 / 2.054 / 2.567 (lane 2.061 / 2.082 / 2.560); scope sz
  2.257 / 2.359 (2.116 / 2.335); gamma 3.049 / 3.723 (3.059 / 4.029); drawlaw R1
  first 1.966 (2.071), R2 2.785 (3.512), D1 0.200 (0.214), D2 0.187 (0.205).
- Second gp() draw probe (`dev/rel086-gpdraw2.sh`, `gpdraw2.txt`, "GPDRAW2
  DRIVER END 2026-12-01 13:48:56"): design small, seeds 4 to 40, both builds
  give identical answers and conditions; 4 `frmtmb_draw_held`, 1 fit warning,
  none narrowed, no pool; predict(ndraws = 4000) median 4.43 s (rellib-r25)
  against 4.40 s (rellib-r24).
- Backlog, ordmix's LOW "A fit's objective is the scaled one multiplied back"
  (main's instruction, 2026-12-01): its numbers now the merged build's, 11 of
  422 weighted fits, at most 1.12e-15 relative (`kt/ordmix-llobj.txt`), with one
  line saying the earlier 38 of 422 came from the lane's first build, which
  divided every weighted fit.
- For the record: `ordmix-nan3-base` prints no lib line (the lane's script
  prints none), so its log does not show the library it read; the queue gave it
  rellib-r24 only.

## The chain (2026-12-01 11:42 to 23:09, `dev/rel086-chain.sh`)

Phases 0 focus, 1 plain (564 of 564, pass 38037, fail 0), 2 gated (564 of 564,
pass 41857, fail 0), 3 ledger (0 rows moved; bin 2 0 rows, 0 value checks) and
docs (roxygen moved 0 files, the draws-deprecated Rd included; installed code
0 functions differ; check_pkgdown OK x9; build-docs 9 of 9), 4 survey (89.3
[84.8, 93.9], 0 verdicts changed; frames 0 moves), 6 audit (132 pairs, 0 BLIND),
7 check (frmtmb 0.86.0 Status: 1 NOTE, V8; tests FAIL 0 WARN 0 SKIP 279 PASS
28231), 8 OpenBLAS (4 runs x 34 files, pass 3386 each, fail 0), 9 and 10 sessions
(27 of 27 each, fail 0, untagged LEAK 0). Every lib: line rellib-r25. Details in
`dev/round-20261130.md`. `dev/rel086-ledger-diff.R` and `dev/rel086-bin2-diff.R`
were run after the chain (not part of it). Scratch removed: `dev/rel086-check/`
(check logs in `dev/rel086-log/checklogs/`), `dev/docsci-site-rel086/`,
`dev/ciharden-out/` (by the OpenBLAS script).

## Records and the dry run (2026-12-01)

- `dev/round-20261130.md` written; `dev/round-handoff.md` gains the 0.86.0
  section and header date.
- `bash dev/rel086-commit.sh --dry-run` (`dev/rel086-log/commit-dry.txt`), exit 0:
  "drift guard: 4 lane counts as merged; 268 single-lane paths equal the release
  tree (consolidation edits aside); 10 multi-lane lane-path pairs merge into the
  release copy unchanged, 0 of them by a replay of the merge (8 exempt)"; lanes
  take 66, 69, 64, 87 paths, leaving only the reviewers' base copies untracked;
  wt-rel086 364 paths; main clean, fast-forward possible; "index sha256 of all 6
  trees unchanged". Not run for real.

## The fix round after the release review (2026-12-02)

See `dev/reviews/2026-12-02-rel086-fix.md` (changes with file:line, results)
and `dev/round-20261130.md`, "After the release review". Driver
`dev/rel086-fix.sh`, log `dev/rel086-log/fix.txt`, "FIX DRIVER END 2026-12-02
00:28:56". The release tree's path count, read from `dev/rel086-list.sh`
less the pathspec's excludes: 376 (`dev/rel086-log/rel-paths.txt`), now
`REL_PATHS` in the commit script. `dev/docsci-site-rel086/` and
`dev/ciharden-out/` removed.
- Dry run (`commit-dry-2.txt`): the first attempt stopped on DRIFT in 3
  single-lane paths that the fix round edited. `CONS_EDITS` and
  `MULTI_EXEMPT` now list them. The rerun exited 0: 268 single-lane paths
  equal, 8 multi-lane pairs clean (10 exempt), "wt-rel086: takes 376 paths,
  as the record expects", the index sha256 of all 6 trees unchanged.
- Short check (`dev/reviews/2026-12-02-rel086-short.md`) SHIP: its LOW (the
  M1 call before any gp() test) is filed under "From the consolidation";
  REL_PATHS 378 (the short check and its probe5.R added); dry run
  `commit-dry-3.txt`.
- The user decided 0.86.0 ships as is (2026-12-02); MEDIUM on the gp() profile start's cost on classes that are not gaussian filed under "From the consolidation" and in the record's next-round list; dry run `commit-dry-4.txt`.
