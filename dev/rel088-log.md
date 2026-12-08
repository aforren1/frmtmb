# Running log of the 0.88.0 consolidation (round of 2026-12-05)

Release tree `C:/Users/adf44/source/r/frmtmb-wt-rel088` (branch `wt-rel088`, off
BASE `259949fc` = 0.87.1 plus the dev/ cleanup), library
`C:/Users/adf44/source/r/rellib-r28`, base `rellib-r27` (0.87.1). brms 2.24.0 and
mice 3.20.0 come from the user library. Machine output in `dev/rel088-log/`
(gitignored). The record will be `dev/round-20261205.md`.

## Stage 1: the nine-lane merge (2026-12-06)

Lanes merged: aldglobal2, compoisk, gpdraw, gpjoint, nlpole2, parity4, port224,
silent3, slopes2. seremeas is not merged yet and its tree was not read.

Lane records digested by three read-only subagents into
`dev/rel088-log/digest-<lane>.md` (gitignored).

Lane paths (`dev/rel088-list.sh`, against HEAD's tree; `dev/rel088-log/lists/`):
aldglobal2 82, compoisk 74, gpdraw 45, gpjoint 73, nlpole2 60, parity4 82,
port224 55, silent3 61, slopes2 61; 552 distinct paths; no lane deletes a path;
no path matched the skip pattern. Every lane HEAD is 259949fc on
`wt-r88-<lane>`.

Stan cache: the union of the nine lanes' caches (540 to 924 programs each), 924
programs; `dev/brms-suite/` from slopes2.

### Overlap table (`dev/rel088-log/overlap.txt`, hunks in `hunks.txt`)

| path | lanes |
|---|---|
| NEWS.md | all nine |
| dev/test-backlog.md | all nine |
| R/families.R | aldglobal2, compoisk, parity4, port224 |
| R/fit.R | aldglobal2, gpjoint, silent3, slopes2 |
| R/compat.R | aldglobal2, parity4, silent3 |
| R/families-cdf.R | compoisk, parity4, port224 |
| R/frame.R | parity4, port224, silent3 |
| R/predict.R | parity4, silent3, slopes2 |
| R/autoscale.R | aldglobal2, slopes2 |
| R/bootstrap.R | aldglobal2, gpjoint |
| R/conditional-effects.R | parity4, silent3 |
| R/gp-start.R | aldglobal2, gpjoint |
| R/interop.R | silent3, slopes2 |
| R/parse.R | parity4, silent3 |
| R/predict-brms.R | gpdraw, slopes2 |
| dev/upstream-bugs.md | compoisk, port224 |
| man/frm_bootstrap.Rd | aldglobal2, gpjoint |
| man/frmtmb-families.Rd | aldglobal2, compoisk |
| tests/testthat/test-mixture-weight-se.R | parity4, silent3 |

Against the brief's list: R/se-check.R, R/confint.R and test-confint-anova.R
are silent3's alone among the nine (seremeas pending); R/par-template.R is
nlpole2's alone; NAMESPACE is slopes2's alone; the extension NEWS files are
one lane each (eam and learn silent3, sample parity4). parity4 does not touch
R/predict.R's prediction code beyond smooth_newdata_check() and
smooth_newdata_levels(). Not in the brief: R/compat.R, R/autoscale.R,
R/bootstrap.R, R/conditional-effects.R, R/gp-start.R, R/parse.R, two man
files and test-mixture-weight-se.R.

### Merge

`bash dev/rel088-merge.sh port224 compoisk parity4 aldglobal2 gpjoint slopes2
nlpole2 gpdraw silent3` (`dev/rel088-log/merge/`). Every order tried
(`dev/rel088-trial.sh`, three orders) gave one conflict hunk, the same one.
Order: the owners of the family and CDF code first (port224's truncation
edges, then compoisk's COM-Poisson CDFs, then parity4's xbeta and zoib CDF
slots); aldglobal2 before gpjoint (both touch R/gp-start.R and
R/bootstrap.R; small hunks first); gpjoint before slopes2, so the one
conflict is resolved on slopes2's recursive call; nlpole2 and gpdraw touch no
file another lane changes in code but predict-brms.R (slopes2, 3 lines);
silent3 last, as the lane with the most small hunks in shared files.

Result: 593 path merges, one conflict: `R/fit.R`, the signature of
`fit_assembled()`, where gpjoint adds `gp_relin = NULL` and slopes2
`multistart = TRUE` on the same line. Resolved with both arguments, and
slopes2's recursive `fit_assembled()` call in the multi-start now passes
`gp_relin = gp_relin`. Without it the inner call reads `gp_relin` as NULL
and falls back to `gp_body && announce_start && cold_start`; on today's
callers both give the same answer (refit() with a start passes FALSE and no
announce), so this changes no result, but the caller's choice now reaches
every start. Union merges:
`dev/rel088-unioncheck.sh`: 72 blocks, 0 missing. The nine lanes' shared
NEWS heading and backlog section merged into one each. Upstream list: no
number collision (brms-66 0.87.0, brms-67 port224, brms-68 compoisk, TMB-8
and TMB-9 compoisk updates).

Checks: every path one lane changed equals that lane's file (LF-normalized),
533 of 533, but the test file edited below; every modified tracked file is
CRLF as checked out (109 of 109, `git ls-files --eol`).

### Install (`dev/rel088-install.sh`, `install-1.txt`)

Core roxygen moved no file (`rox-core-before.txt` equals `rox-core-after.txt`):
every lane's man/ and NAMESPACE edit equals roxygen's output, gpjoint's
hand-edited `man/frmtmb-gp.Rd`, `man/refit.Rd` and `man/frm_bootstrap.Rd` and
slopes2's two NAMESPACE lines among them. Extension roxygen moved no file
(108 files). Versions still 0.87.1 (the bump waits for seremeas).

### Merge step 1 (silent3 alias, slopes2 sparse centered route)

`re_alias_null()` sits on the dense route of `get_joint_cov()`; slopes2 sends
every centered fit to `jcs_joint_cov()`, which returns first. On the merged
build, a centered two-block alias (y ~ 1 + (1 + x | g) + (1 + x | g2), g2 a
relabeled g, x = 2000 + 3 z; `dev/rel088-ms1-alias.R`, seeds 1 to 3) held no
alias null: the held null had 4, 5, 4, 5, 3 columns where silent3's own build
(dense route) has 8, 7, 7, 7, 6; with autoscale = FALSE seeds 1 and 2, the
one-term SE was 0.27 with no warning (`ms/ms1-before.txt`). Fixed in
R/predict.R: `jcs_alias_add()` adds `re_alias_null()`'s columns to the
sparse return of a centered fit, with `J = K_rr J_c K_ff^-1` from the sparse
route's own solve (`re_alias_null()` gains `J =`); `joint_null_add()` is the
one place both routes add the columns. After (`ms/ms1-after.txt`): every arm
equals silent3's lane build digit for digit (`ms/ms1-silent3lane.txt`); the
alias columns from the natural precision lie in the held null to 1.2e-10 to
1.9e-10. New test in test-se-lost-re-predict.R; its assertions over 40 draws
(seeds 1, 2; y * (1 + 2e-15 k), k 0..19): 40 of 40 hold
(`ms/ms1-ulps-after.txt`).

The default arm at seeds 1 to 3 keeps a finite one-term SE with no warning on
both builds: the fit's correlations run to theta -880 and the alias direction
moves the prediction by a cosine of 2.1e-7, under `se_pred_tol` 1e-6
(`ms/ms1-debug2-1def.txt`). Not a merge defect; to be filed.

The new test seen failing: on rellib-r27, `test-se-lost-re-predict.R` fail 26
(20 in silent3's alias test, 6 in the new one;
`ms/r27-se-lost-re-predict.txt`); on the merged build before the fix, the
probe above. Merged build: pass 92, fail 0.

silent3's alias sweep (`dev/rel088-kt/silent3-silent3-alias-perturb.R`, out
`dev/rel088-kt/out/silent3-alias-perturb.txt`): "PERTURB draws 168 lost 105
silent 0 bad 0", as the lane's.

### Focus tier (`dev/rel088-log/focus1.sh`, plain, 2 at a time)

46 core files built from the merged tree's directory at run time (merge
steps 1 and 3 to 6: the alias, centered-slope, autoscale, census, restart,
every test-gp-*.R, test-nl*.R, test-predict-draw-*.R, the cens/trunc, CDF and
COM-Poisson files, the registry, mixture-weight and codemeta files): 46 of 46,
pass 4302, fail 1, err 0, skip 16, warn 0. The one failure is
test-codemeta.R (codemeta.json 0.87.0; regenerated after the bump). Every lib:
line rellib-r28; every upstream line brms 2.24.0 and mice 3.20.0.

### Merge step 3 (quadrature refusal class)

`dev/rel088-ms3-refusals.pl` over R/quadrature-nested.R, R/ps.R,
R/structure.R, R/fit.R (`ms/ms3-refusals.txt`): every refusal of a
quadrature route carries `frmtmb_quad_refused` (fit.R 11, quadrature-nested.R
16, ps.R 1, structure.R 1). The quadrature-related calls without it are not
route refusals: `quad_nested_refuse_profile()` (a post-fit method), the
`quad_nodes` argument check, `quad_fit()`'s breakdown after an attempt (class
`frmtmb_quad_kinked`), and REML / profile / importance conflicts. No other
lane adds a stop() in those files or a quadrature refusal anywhere in R/
(added-line grep of every lane's R files). test-conditions-census.R pass 11.

### Merge step 4 (nlpole2 far start, slopes2 multi-start)

Call order: frm() -> fit_of() -> nl_fit_probed(run) -> run() ->
fit_assembled(), whose multi-start (autoscale_starts()) runs inside each
run(). The sign probe and the pole escape call run() again with their start,
and each of those runs is multi-started again from that start; the escape
then compares whole runs. Neither drops the other's result: each keeps the
higher maximum of what it compares. Probe `dev/rel088-ms4-nlslope.R` (band
body a / (x + b), `a ~ 1 + (1 + t | g)`, t = 2000 + 3 z, seeds 1 to 3) on
four builds (`ms/ms4-nlslope*.txt`): the default fit is the same on the
merged build, nlpole2's, slopes2's and 0.87.1 (seed 2 -546.153326, seed 3
-611.187079; seed 1 -26.992291 merged and nlpole2, -27.003228 slopes2 and
0.87.1). The multi-start runs 3 to 5 times per default fit and the pole
escape once. On every build the default stops 556 to 623 below the hole
start's maximum (b = -1.9: -9.811533, 15.179955, 11.619482), with code 1 or
a gradient warning (not silent). With autoscale = FALSE, seed 1 reaches
-9.811533 on 0.87.1 and slopes2 but -26.898463 on nlpole2 and the merged
build (code 1, warned): nlpole2's change, not the merge. Filed.
test-fit-restart.R 326, test-autoscale.R 304, test-nl*.R 11 files, fail 0.

### Merge step 5 (gp)

gpjoint changes the start code (R/gp-start.R, `gp_relin`); gpdraw's draw
(R/predict-brms.R) reads `gp_block_lp()` and `gp_laplace_exact()`, which no
lane changed. parity4's one-position refusal is in R/frame.R before any gp
start. test-gp-one-position.R pass 6 (its logLik pin 11.9095504466 holds
after gpjoint's start); every test-gp-*.R (17 files), test-gp-draw-inner.R
30, test-predict-draw-*.R (3 files) fail 0. The reproducer
(`dev/rel088-kt/parity4-parity4-rv-gp.R`) now stops at frm() with the
refusal by name, as parity4 intends.

### Merge step 6 (truncated and censored COM-Poisson)

`dev/rel088-ms6-cptrunc.R` (`ms/ms6-cptrunc.txt`): row_lpdf() of
brmsfamily("com_poisson") and compois() at two dispersions, 64 rows
(fractional and whole-number trunc windows, interval, left and right
censoring, right censoring inside a fractional window): worst relative error
2.66e-16 against the family's own untruncated masses, 8.28e-14 against
brms's dcom_poisson(); every fractional window equals its whole-number
twin. test-cens-trunc.R 118, test-com-poisson.R 141, test-compois.R 89,
test-cdfs.R 243, test-cens-windows.R 38, fail 0.

Consolidation edit: test-cens-trunc.R's test name "truncated count draws by
inversion stay inside a fractional window" was 81 columns; now "stay in a".

### Merge step 7 (each lane's asks), stage 1 part

- aldglobal2: no consolidation section; test-conditions-census.R passes on
  the merged build (11). Its record notes that the new mm() refusal also
  applies to an explicit `quadrature = TRUE` in every family and NEWS has no
  bullet of its own for it: for the NEWS merge.
- compoisk: `"compois_cache"` is in `frmtmb_registry_envs` (R/registries.R:20);
  test-registry-helper.R pass 10. brms-68 and TMB-8/9 merged, no collision.
- gpjoint: roxygen leaves its three hand-edited Rd files unchanged (core
  roxygen moved no file). Grid rerun waits for the ten-lane build.
- parity4: test-gp-one-position.R and the reproducer rerun after gpjoint
  (above). codemeta.json and frmtmb.sample's bump wait for the version
  step.
- silent3: alias sweep 168 / 105 / 0 silent. Floors of eam and learn, the
  marginaleffects check, wait for the version step and the key tables.
- slopes2: the alias null on the sparse return, done above. seremeas's
  tests on a centered fit with `cov_fixed_prop` wait for seremeas.
- nlpole2, gpdraw, port224: their asks (OpenBLAS of the last test, full
  suites, the ledger) are on the ten-lane build.

Commit messages (from the digests; to check again at the commit script):
port224 cites `dev/port224-probe-*` paths and "Item 4984"; aldglobal2
"Backlog: closes 5900, 6508, 6791, 6796"; nlpole2 "Backlog 6027 and 6037",
"backlog 6614" and "lane nlstop2". compoisk, gpdraw and parity4 have no
Co-Authored-By line.

Provenance grep of the nine-lane merge (`dev/rel088-provgrep.sh`,
`provgrep-1.txt`): 102 shipped paths, 7108 added lines, 0 dev/ paths, lane
names, review labels or backlog ids, 0 em dashes, 0 `<<-`; over 80 columns:
5 strings in R/compat.R's rule table (the table's convention: 409 such lines
at 259949fc) and the test name above, fixed.

## Stage 1, second part (2026-12-06, after main's message)

User decision (2026-12-06): marginaleffects refuses a row whose expected
response is infinite: an error of class `frmtmb_interop_mean_na` names the
rows, in place of the once-per-call warning; `interop_said()` is gone;
`S3method(marginaleffects::sanitize_model_specific, frmtmb_fit)` is new.
silent3 made the change after the first merge; nlpole2, port224 and
aldglobal2 rewrote their commit messages, and nlpole2 a backlog item.

Paths a lane changed after its merge (`dev/rel088-list.sh` again, the lists
in `lists/<lane>-v2.txt`, and every lane file against the release copy and
its merge stamp): silent3 NEWS.md, R/compat.R, R/interop.R, NAMESPACE,
tests/testthat/test-predict-draw-mean.R, dev/silent3-findings.md and five
new dev/silent3-* scripts; nlpole2 dev/test-backlog.md,
dev/nlpole2-findings.md and two new dev/nlpole2-ms4*.R; aldglobal2 and
port224 their findings. nlpole2's R/fit-restart.R and the man files whose
times moved hold the merged bytes. silent3's R/predict.R, R/se-check.R,
test-se-lost-re-predict.R and the other files main named did not change.

The multi-lane paths were rebuilt from 259949fc with every lane's current
file in the merge order (`dev/rel088-remerge.sh`; the copies before in
`dev/rel088-log/remerge/`): NEWS.md (silent3's refusal bullet, BREAKING),
dev/test-backlog.md (nlpole2's order-luck note), R/compat.R (one rule
string), R/interop.R (silent3's hunks only; slopes2's
`interop_joint_from_outer()` hunk unchanged), NAMESPACE (one line). No
conflict; line endings kept (CRLF). The single-lane files were copied. No
reference to `interop_said()` is left in R/ or tests/. My R/predict.R edits
are untouched (silent3's R/predict.R did not change).

Install (`install-3.txt`): roxygen moved no core file (NAMESPACE as
merged); extension roxygen rewrote frmtmb.sample's
frmtmb-draws-deprecated.Rd (gratia) and the script restored the base blob
(hash equal to 259949fc's).

Consolidation backlog (dev/test-backlog.md, "### From the consolidation" at
the end of "## Filed in the round of 2026-12-05"): the alias at a
correlation limit (LOW, silent) and the nonlinear pole body with a
centered slope (MEDIUM, warned, also on 0.87.1).

Rerun after the re-merge (`dev/rel088-log/focus2.sh`, plain, 2 at a time):
the 22 core files that call marginaleffects, test-interop.R and
test-se-lost-re-predict.R, 24 of 24, pass 3258, fail 0, err 0, skip 0, warn
0 (test-predict-draw-mean.R 164, test-marginaleffects-re.R 59,
test-interop.R 45, test-se-lost-re-predict.R 92). Every lib: line
rellib-r28. Provenance grep again (`provgrep-2.txt`): no hit beyond R/compat.R's
rule strings.

## Stage 2 (2026-12-07): seremeas, versions, evidence

- seremeas merged (`dev/rel088-merge.sh seremeas`): 108 paths, 0
  conflicts; union check 84 blocks, 0 missing; every modified path CRLF.
  R/predict.R: seremeas's failed-repair NaN block sits in the dense route's
  `joint_cov_inverse()` branch; `joint_null_add()` and `jcs_alias_add()`
  unchanged. Stan cache: seremeas's adds none (924).
- Versions: frmtmb 0.88.0; frmtmb.eam 0.16.0 and frmtmb.learn 0.8.0, each
  `frmtmb (>= 0.88.0)` with a "Needs frmtmb 0.88.0" line; frmtmb.sample
  0.32.0 (BREAKING in its NEWS; its floor is decided by its suite on
  0.87.1's core, chain C). codemeta.json regenerated (`dev/rel088-codemeta.R`):
  version 0.88.0. Core NEWS: one `# frmtmb 0.88.0` section, 16 topics, 46
  bullets, verified by a sorted-line diff (`dev/rel088-log/news/`).
- Backlog: "## Filed at the 0.88.0 release (2026-12-07)", the lanes'
  subsections, "### From the consolidation" last (5 items).
- Install (`install-4.txt`): roxygen moved no file; versions as above.

### Merge step 2 and main's checks a and b (`dev/rel088-stage2a.sh`, `s2a/`)

- Step 2: a centered fit and a held latent block cannot meet:
  `jcs_center_wanted()` is FALSE on any fit with a latent residual, and
  seremeas's held block is a latent `ar(cov = TRUE)` block. Probe
  `dev/rel088-ms2-heldcenter.R` (ar plus `(1 + yr | g)`, yr = 2000 + 3 z):
  center FALSE on all 6 fits, dense route, no repair. Those fits stop short
  (code 1, warned) and keep finite fitted() SEs with no prediction warning,
  0.00 to 1.04 of the standardized twin, as on 0.87.1: filed MEDIUM.
- Check a (`dev/rel088-kt/seremeas-seremeas-rv-2.R`): lrb theta_2 lost
  "flat", in-sample fitted() SE ratio to (1 | g) 1.0000 to 1.0000, 0 of 150
  NaN, new group 0.13379 against 0.13379 (0.87.1: NaN); osa nothing lost,
  1.0000 to 1.0046 (as 0.87.1), new group 0.18339 against 0.18342.
- Check b (`dev/rel088-chkb-run.R`, `-compare.R`): every fit of the nine
  files traced on both builds, matched by position, formula and rows. 20
  fits have re-measured rows (test-gp-start 9, test-optrap 4, test-gp-
  noncentered 2, test-importance 2, test-se-limit 2, test-flat-prior 1;
  test-ce-bands, test-brms-names-specials 0; test-stan-identity no frm()
  fit). 19 of 20: every SE within 1 +- 1e-3 of 0.87.1 (worst 0.9997133,
  test-gp-noncentered fit 27). The one flagged: test-flat-prior's
  `y ~ x + (1 + x + z | g)`, theta_6 NaN ("flat") on 0.87.1, 143.6 now;
  the Richardson reference is indefinite (eigenvalue -11.1), so it does
  not decide; filed LOW.

### Runs started 2026-12-07 02:30

- Chain A `dev/rel088-chain.sh` (msys PID 2580991): port (bin 1: "Bin 1
  passes: 414 of 521 (79.5%)", gen and guards exit 0, 70 of 70 guards;
  bin 2 stopped: its log folder was missing), then plain, gated, newbase,
  ob, sess, check, docs, survey. Directory counts: core 378, extensions
  204.
- Chain B `dev/rel088-chainb.sh` (msys PID 2580993): key tables
  (`dev/rel088-kt/run-queue.sh`, 154 items), then the alias sweep.
- Chain C `dev/rel088-chainc.sh` (msys PID 2581969): waits for A, then bin
  2 with the generated test files hashed before and after, then
  frmtmb.sample's suite on 0.87.1's core.

### Results (chains ended 2026-12-07: A 16:48:58, B 05:14:35, C 16:57:37)

The tables are in the record, `dev/round-20261205.md` ("Verification", "Key
tables", "The survey", "The ported brms suite"). In short: plain 582 of 582
pass 40631 fail 0; gated 582 of 582 pass 44564 fail 0; OpenBLAS 91 of 91 in
four configurations, pass 11796 fail 0, one pre-existing escaped warning each
(test-xbeta-zibb-hurdle-cum.R:454, also on 0.87.1: `dev/rel088-obfix.sh`,
`dev/rel088-obfix2.sh`); sessions 27 of 27 both tiers, untagged LEAK 0; R CMD
check frmtmb, eam, sample 1 NOTE (V8), learn OK; docs 0 moves, pkgdown 9 OK,
3791 functions 0 differ; survey 0 of 172 changed, headline 89.3 [84.8, 93.9];
audit 0 blocks under 100 x tol; ledger 732 of 1084, 732 of 825 (88.7%), 0
flips beyond port224's 87; key tables SAME 146, MOVED-EXPECTED 8; frmtmb.sample
on 0.87.1's core 93 of 93 pass (floor kept).

After the chains: the port regeneration had put a dev/ citation back into
test-brms-suite-methods.R; taken out of its source rows and the test restored
(gated pass 162). Main closed the test-flat-prior theta_6 item (numbers in
the record). seremeas's findings and `dev/seremeas-fp.R` copied again (the
lane's stale osa sentence fixed). Check trees, the doc sites and the copies
deleted. `dev/rel088-progress.md` removed.

## Stage 3 (2026-12-08): lane routeb

Merged, cost edits, reruns, survey, check, docs and the commit script with
routeb's commit: see the record, "Lane routeb, merged after the ten-lane
build". Final dry run `commit-dry-7.txt`, exit 0, REL_PATHS 815. Check trees
and doc sites deleted. `dev/rel088-log/preroutb-rel/` must stay until the
commit is made.
