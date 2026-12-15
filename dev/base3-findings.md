# Lane base3 (round R2): the corpus baseline of 0.89.1 on rellib-r31

No package code. Deliverables: `dev/fitcorpus/data/baseline-089.tsv` (new), one
line in `dev/fitcorpus/README.md`'s file table, this file. No NEWS, no R CMD check,
no OpenBLAS run: nothing shipped changes.

## What ran

- `dev/base3-corpus/`: a copy of `dev/fitcorpus/` at a7d3a6d2 (line endings kept).
  Changes to the copy: every `dev/fitcorpus` path in its `.R` and `.sh` files reads
  `dev/base3-corpus`; `fc_setup()` (`lib.R`) takes several libraries separated by
  `;` and prints RTMB's, TMB's and brms's versions and paths and `.libPaths()` in
  every log header. The scorer, the cases and the references are unchanged.
  The consolidation can port the `fc_setup()` header (every lane needs the RTMB
  line); the path change is not for porting.
- `dev/base3-install088.sh`: frmtmb 0.88.0 and its eight extensions from
  `git archive bb39de74` into `C:/Users/adf44/source/r/wt-base3-lib`, with RTMB 3.0
  and TMB 1.9.27 resolved from rellib-r31, 9 of 9 DONE. The first install (20:10,
  log `dev/base3-install088-first.log`) took the extracted tree as an argument
  and did not record the commit. Review MINOR 2: the script now extracts
  `git archive <commit>` itself and logs the full hash and each package's
  version. It was rerun from bb39de74 at 21:11 into the same library (log
  `dev/base3-install088.log`: "source: git archive of
  bb39de746d63207a158caf7f91651e05928cd7c8", frmtmb 0.88.0, eam 0.16.0, coupling
  0.6.2, latent 0.8.0, learn 0.8.0, ode 0.7.5, sample 0.32.0, spatial 0.5.2,
  survival 0.5.0). The r88on31 runs used the first install of the same commit.
  The review's `dev/base3-rev-pkgsrc.R` found that install's namespace equal to
  bb39de74's R code, 3031 of 3031 functions.
- `dev/base3-driver.sh` (log `dev/base3-out/driver.log`, 2026-12-13 20:12:36 to
  20:55:58, two R processes): the full corpus with `run-all.sh` on rellib-r31 alone
  (`dev/base3-out/r31/`); `summarize.R` (`dev/base3-out/r31/summary.md`);
  `compare-runs.R` against baseline-088; `dev/base3-diffids.R` (the cases with a
  differing draw); those 7 cases on 0.88.0 over RTMB 3.0 (`dev/base3-out/r88on31/`).
- `dev/base3-tables.R` (no fit; log `dev/base3-out/tables.log`) writes every table
  below. The generated blocks are pasted from that log.

Log headers (`dev/base3-headers.R`, log `dev/base3-out/headers.log`):

```
== r31: 199 case logs
 199  brms 2.24.0 at C:/Users/adf44/AppData/Local/R/win-library/4.6/brms
 199  frmtmb 0.89.1 at C:/Users/adf44/source/r/rellib-r31/frmtmb
 199  libPaths C:/Users/adf44/source/r/rellib-r31 ; C:/Users/adf44/AppData/Local/R/win-library/4.6 ; C:/Program Files/R/R-4.6.1/library
 199  RTMB 3.0 at C:/Users/adf44/source/r/rellib-r31/RTMB
 199  TMB 1.9.27 at C:/Users/adf44/source/r/rellib-r31/TMB
logs with exactly one frmtmb header: 199 of 199
logs with a RUN DONE line: 199 of 199
== r88on31: 7 case logs
   7  brms 2.24.0 at C:/Users/adf44/AppData/Local/R/win-library/4.6/brms
   7  frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-base3-lib/frmtmb
   7  libPaths C:/Users/adf44/source/r/wt-base3-lib ; C:/Users/adf44/source/r/rellib-r31 ; C:/Users/adf44/AppData/Local/R/win-library/4.6 ; C:/Program Files/R/R-4.6.1/library
   7  RTMB 3.0 at C:/Users/adf44/source/r/rellib-r31/RTMB
   7  TMB 1.9.27 at C:/Users/adf44/source/r/rellib-r31/TMB
logs with exactly one frmtmb header: 7 of 7
logs with a RUN DONE line: 7 of 7
```

## 1. Every case and draw ran

Main asked about the 43 minutes. The rows are complete. From `tables.log`: baseline-088
3965 rows, 199 cases; r31 3965 rows, 199 cases. 0 baseline draws are missing from r31,
and r31 has 0 draws that are not in the baseline. Columns are identical and in the
same order (53). Status: fit 3925, refused 40. ERROR outcomes: 0. `summarize.R`: 0
cases short of their own draw count. All 199 case logs end in `RUN DONE`
(`headers.log`). Summed
`frm()` wall time was 2859 s on r31 against 2199 s in baseline-088, and `summary()`
took 104 s against 85 s. So the run took 43 minutes because two processes ran at a time
and no references were computed, not because draws were missing. The
control `fit_sec` ratio r31 / baseline-088 is 1.361. That is not a cost measurement:
the arms are different runs on different libraries and nothing interleaves them.

`baseline-089.tsv` is `dev/base3-out/r31/results.tsv` byte for byte (`cmp`), with the
same CRLF line endings in the worktree as baseline-088.tsv.

## 2. The outcome table (0.89.1 on rellib-r31)

- Silent wrong DEFECT draws: 161 (SHORT-SILENT 160, SE-WRONG-SILENT 1). For
  comparison: 197 in baseline-088, and 161 in 0.89.0's final run on the RTMB 2.0
  library.
- DEFECT cases with a silent draw: 9 of 41 (baseline-088: 10). The 9 cases:
  d-cs-slope-corlim, the five d-gp-* cases, d-nl-cumpow-s22, d-nl-hill-step and
  d-nl-loose-pole.
- Controls warned: 0 of 3020 (0.89.0: 0). 40 control draws carry only the policy
  class `frmtmb_ald_no_se`. Controls not CORRECT-QUIET: 0. REF-BEATEN outcomes, all
  kinds: 0.
- No scorer change was needed. Every 0.89.1 warning class scores as it is.

The full tables by kind, mechanism, family, extension and method are in
`dev/base3-out/r31/summary.md`. The kind table, from `tables.log`:

```
== outcomes by kind (draws)
-- DEFECT 
             CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
baseline-088            16              20             28              25
0.89.1 r31              36              20             46               1
             SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED
baseline-088              95          172          278      151
0.89.1 r31                81          160          290      151
             WRONG-REFUSED-RIGHTLY
baseline-088                    20
0.89.1 r31                      20
-- CONTROL 
             CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
baseline-088          3020               0              0               0
0.89.1 r31            3020               0              0               0
             SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED
baseline-088               0            0            0        0
0.89.1 r31                 0            0            0        0
             WRONG-REFUSED-RIGHTLY
baseline-088                     0
0.89.1 r31                       0
-- NOREPRO 
             CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
baseline-088            80               0             40               0
0.89.1 r31              80               0             40               0
             SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED
baseline-088              20            0            0        0
0.89.1 r31                20            0            0        0
             WRONG-REFUSED-RIGHTLY
baseline-088                     0
0.89.1 r31                       0

silent DEFECT draws: baseline-088 197, 0.89.1 r31 161 (SHORT-SILENT 160, SE-WRONG-SILENT 1)
DEFECT cases with a silent draw: baseline-088 10, 0.89.1 r31 9 of 41
  0.89.1 r31: d-cs-slope-corlim, d-gp-by-step, d-gp-byiso-step, d-gp-hbypois, d-gp-hsgp-sigz, d-gp-zby-step, d-nl-cumpow-s22, d-nl-hill-step, d-nl-loose-pole 
controls warned: baseline-088 0, 0.89.1 r31 0 of 3020; policy class only (r31): 40
controls not CORRECT-QUIET (r31): 0; REF-BEATEN outcomes (r31, all kinds): 0
```

## 3. Draw by draw against baseline-088: library or code

`compare-runs.R`: of 199 cases, 192 have the same outcome on every draw, and 195 have
the same set of outcome classes. 76 draws in 7 cases differ. Each differing draw was
refit on 0.88.0 over RTMB 3.0. The verdict is "library" where 0.88.0 on RTMB 3.0
already gives 0.89.1's outcome, and "code" where it gives baseline-088's outcome. No
draw needed a third verdict. Counts: code 57, library 19.

- **Library, 19 draws, in 4 gaussian correlated-slope cases**
  - d-cs-slope-corlim: 1 draw.
  - d-slope-bnd-prop: 6 draws.
  - d-slope-facyear: 10 draws.
  - d-slope-grbyz: 2 draws.

  Compared with `dev/rel089-log.md` ("Corpus: 'worse: 11' is the library", CRAN's
  RTMB 2.0 binary), these draws are 11 worse and 8 better by rank. That log names
  the case and k of all 11 worse draws, and of 4 of the 8 better draws
  (d-slope-bnd-prop k4, k12, k17; d-slope-grbyz k6). It gives d-slope-facyear's 4
  better draws as a count only, and its run directory no longer exists. So 15 of
  the 19 draws match by case and k, and the other 4 match by per-case count.
  RTMB 3.0, also built against TMB 1.9.27, moves draws the same way as far as that
  record shows. On the 140 rerun draws, 0.88.0 on RTMB 3.0 differs from
  baseline-088 on 19, which are these.
- **Code, 57 draws, in 3 cases, all toward right or warned. Each is a fix that
  R1 shipped.**
  - d-alias-ri-reml: 20 draws, SE-WRONG-SILENT to CORRECT-WARNED.
  - d-sep-linear-prior: 20 draws, SE-WRONG-WARNED to CORRECT-QUIET.
  - d-nl-ridge-weakprior: 17 draws, silent to warned in the same class.

```
== draws whose outcome differs from baseline-088 (library or code)
differing draws 76 in 7 cases; moved_by: code=57 library=19
| case | draw | baseline-088 | 0.88.0 on RTMB 3.0 | 0.89.1 on RTMB 3.0 | moved by |
|---|---|---|---|---|---|
| d-alias-ri-reml | 0 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 1 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 2 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 3 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 4 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 5 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 6 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 7 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 8 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 9 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 10 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 11 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 12 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 13 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 14 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 15 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 16 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 17 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 18 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-alias-ri-reml | 19 | SE-WRONG-SILENT | SE-WRONG-SILENT | CORRECT-WARNED | code |
| d-cs-slope-corlim | 2 | SE-WRONG-WARNED | SE-WRONG-SILENT | SE-WRONG-SILENT | library |
| d-nl-ridge-weakprior | 0 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 1 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 3 | SE-WRONG-SILENT | SE-WRONG-SILENT | SE-WRONG-WARNED | code |
| d-nl-ridge-weakprior | 4 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 5 | SE-WRONG-SILENT | SE-WRONG-SILENT | SE-WRONG-WARNED | code |
| d-nl-ridge-weakprior | 6 | SE-WRONG-SILENT | SE-WRONG-SILENT | SE-WRONG-WARNED | code |
| d-nl-ridge-weakprior | 7 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 8 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 9 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 10 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 11 | SE-WRONG-SILENT | SE-WRONG-SILENT | SE-WRONG-WARNED | code |
| d-nl-ridge-weakprior | 12 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 14 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 15 | SE-WRONG-SILENT | SE-WRONG-SILENT | SE-WRONG-WARNED | code |
| d-nl-ridge-weakprior | 16 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 18 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-nl-ridge-weakprior | 19 | SHORT-SILENT | SHORT-SILENT | SHORT-WARNED | code |
| d-sep-linear-prior | 0 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 1 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 2 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 3 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 4 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 5 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 6 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 7 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 8 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 9 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 10 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 11 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 12 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 13 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 14 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 15 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 16 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 17 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 18 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-sep-linear-prior | 19 | SE-WRONG-WARNED | SE-WRONG-WARNED | CORRECT-QUIET | code |
| d-slope-bnd-prop | 1 | CORRECT-QUIET | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-bnd-prop | 3 | CORRECT-QUIET | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-bnd-prop | 4 | SE-WRONG-WARNED | CORRECT-QUIET | CORRECT-QUIET | library |
| d-slope-bnd-prop | 8 | CORRECT-QUIET | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-bnd-prop | 12 | SE-WRONG-WARNED | CORRECT-QUIET | CORRECT-QUIET | library |
| d-slope-bnd-prop | 17 | SE-WRONG-WARNED | CORRECT-QUIET | CORRECT-QUIET | library |
| d-slope-facyear | 2 | SE-WRONG-WARNED | CORRECT-WARNED | CORRECT-WARNED | library |
| d-slope-facyear | 3 | SE-WRONG-WARNED | CORRECT-WARNED | CORRECT-WARNED | library |
| d-slope-facyear | 6 | CORRECT-WARNED | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-facyear | 7 | SE-WRONG-WARNED | CORRECT-WARNED | CORRECT-WARNED | library |
| d-slope-facyear | 8 | CORRECT-WARNED | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-facyear | 9 | SE-WRONG-WARNED | CORRECT-WARNED | CORRECT-WARNED | library |
| d-slope-facyear | 12 | CORRECT-WARNED | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-facyear | 13 | CORRECT-WARNED | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-facyear | 15 | CORRECT-WARNED | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-facyear | 16 | CORRECT-WARNED | SE-WRONG-WARNED | SE-WRONG-WARNED | library |
| d-slope-grbyz | 6 | SHORT-WARNED | CORRECT-WARNED | CORRECT-WARNED | library |
| d-slope-grbyz | 8 | CORRECT-WARNED | SHORT-WARNED | SHORT-WARNED | library |

per case, moved_by counts:
                      
                       code library
  d-alias-ri-reml        20       0
  d-cs-slope-corlim       0       1
  d-nl-ridge-weakprior   17       0
  d-sep-linear-prior     20       0
  d-slope-bnd-prop        0       6
  d-slope-facyear         0      10
  d-slope-grbyz           0       2

0.88.0 on RTMB 3.0 vs baseline-088 on the 140 rerun draws: same 121, differ 19
0.88.0 on RTMB 3.0 vs 0.89.1 on RTMB 3.0 on those draws: same 83, differ 57
```

## 4. R2's acceptance numbers on this build ([JOIN] sample, no new fit)

[JOIN] is DEFECT draws 0 to 4 (205) and CONTROL draw 0 (151), read from r31. The
targets are from the design, section 7, "Round R2". All columns come from
`dev/base3-tables.R`.

- "0.88.0 (baseline-088)" is the old library. It equals the design's 0.88.0
  numbers (11, 44, 49).
- "0.88.0 on RTMB 3.0" (review MINOR 3) is baseline-088 with the 140 rows of the 7
  rerun cases replaced by r88on31's rows. It assumes that the other 192 cases,
  which were not refit on 0.88.0, keep baseline-088's outcome on RTMB 3.0. Their
  0.89.1 outcome on RTMB 3.0 equals baseline-088's on every draw, but a library move
  that a code move cancels would not show.

The library alone moves the 0.88.0 column by +1 right and +1 silent. The draws are
d-cs-slope-corlim k2, d-slope-bnd-prop k1, k3 and k4, and d-slope-facyear k2 and
k3. So against the library users get, the change from 0.88.0 to 0.89.1 on [JOIN] is
right 12 to 22 and silent 50 to 41.

| measure | R2 target | 0.88.0 (baseline-088) | 0.88.0 on RTMB 3.0 | 0.89.1 on rellib-r31 |
|---|---|---|---|---|
| DEFECT draws right (value and SEs) | at least 58 | 11 | 12 | 22 |
| DEFECT draws at the maximum in value | at least 91 | 44 | 44 | 44 |
| silent DEFECT draws | at most 15 | 49 | 50 | 41 |
| controls quiet | 151 of 151 | 151 | 151 | 151 |
| REF-BEATEN (DEFECT; CONTROL) | 0 | 0; 0 | 0; 0 | 0; 0 |

These numbers are not judged here. 0.89.0's final run on the RTMB 2.0 library gave 41
silent on [JOIN] (`dev/rel089-log.md`), the same as 0.89.1 here.

```
== [JOIN] sample: DEFECT draws 0 to 4, CONTROL draw 0
0.88.0 on RTMB 3.0 arm: 140 draws from r88on31 (7 cases), 3825 from baseline-088
baseline-088: DEFECT draws 205; right 11; at the maximum in value 44; silent 49; controls 151, quiet 151; REF-BEATEN DEFECT 0, CONTROL 0
0.88.0 on RTMB 3.0: DEFECT draws 205; right 12; at the maximum in value 44; silent 50; controls 151, quiet 151; REF-BEATEN DEFECT 0, CONTROL 0
0.89.1 r31: DEFECT draws 205; right 22; at the maximum in value 44; silent 41; controls 151, quiet 151; REF-BEATEN DEFECT 0, CONTROL 0
[JOIN] DEFECT outcomes:
                CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
baseline-088                5               5              6               6
0.88.0 RTMB 3.0             4               5              8               7
0.89.1 r31                  9               5             13               1
                SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED
baseline-088                 27           43           71       37
0.88.0 RTMB 3.0              25           43           71       37
0.89.1 r31                   21           40           74       37
                WRONG-REFUSED-RIGHTLY
baseline-088                        5
0.88.0 RTMB 3.0                     5
0.89.1 r31                          5
```

## 5. The platform question: the 7 multi-outcome DEFECT cases

- 5 of the 7 cases have the same counts on rellib-r31 as in baseline-088:
  d-nl-hill3-probe-dense14, d-nl-hill3-probe-hole19, d-nl-pole-ownside,
  d-slope-bnd-prop and d-slope-grbyz. In d-slope-bnd-prop and d-slope-grbyz, other
  draws hold those outcomes (library).
- d-slope-facyear moves from CORRECT-WARNED 7 to 5 (library).
- d-nl-ridge-weakprior loses its silent draws (code, R1).
- d-cs-slope-corlim becomes an eighth multi-outcome case on rellib-r31: SE-WRONG-WARNED
  19, SE-WRONG-SILENT 1 (draw 2, library). This is the LOW item filed at 0.89.0
  (`frmtmb_cert_edge` as a message only).

```
== the 7 multi-outcome DEFECT cases of baseline-088
cases with more than one outcome: baseline-088 7, r31 8
| case | baseline-088 | 0.89.1 on rellib-r31 |
|---|---|---|
| d-nl-hill3-probe-dense14 | SHORT-WARNED=9 UNSCORED=11 | SHORT-WARNED=9 UNSCORED=11 |
| d-nl-hill3-probe-hole19 | CORRECT-QUIET=11 SHORT-WARNED=9 | CORRECT-QUIET=11 SHORT-WARNED=9 |
| d-nl-pole-ownside | CORRECT-QUIET=2 SHORT-WARNED=18 | CORRECT-QUIET=2 SHORT-WARNED=18 |
| d-nl-ridge-weakprior | SE-WRONG-SILENT=5 SHORT-SILENT=12 SHORT-WARNED=3 | SE-WRONG-WARNED=5 SHORT-WARNED=15 |
| d-slope-bnd-prop | CORRECT-QUIET=3 SE-WRONG-WARNED=17 | CORRECT-QUIET=3 SE-WRONG-WARNED=17 |
| d-slope-facyear | CORRECT-WARNED=7 SE-WRONG-WARNED=13 | CORRECT-WARNED=5 SE-WRONG-WARNED=15 |
| d-slope-grbyz | CORRECT-WARNED=1 SHORT-WARNED=19 | CORRECT-WARNED=1 SHORT-WARNED=19 |
r31 multi-outcome cases: d-cs-slope-corlim, d-nl-hill3-probe-dense14, d-nl-hill3-probe-hole19, d-nl-pole-ownside, d-nl-ridge-weakprior, d-slope-bnd-prop, d-slope-facyear, d-slope-grbyz 
```

## For main

- No decision needed. No scorer change, no new case, no reference change.
- Compare every R2 lane's corpus arm with `baseline-089.tsv` or with a rellib-r31
  arm, not with baseline-088. The 19 draws above are the library's moves among the
  draws whose outcome class differs. The other 192 cases were not refit on 0.88.0,
  so two kinds of move are not measured: a library move that a code move cancels,
  and a library move inside a class (gap, SEs, warning classes).
- `dev/base3-corpus/` (9.7 MB, a copy with refs) and `dev/base3-out/` are scratch.
  Do not commit them. Port the `fc_setup()` header print if every lane should have
  it.
- `C:/Users/adf44/source/r/wt-base3-lib` holds frmtmb 0.88.0 and its extensions
  (bb39de74). Remove it at cleanup.

## Backlog lines

None closed. No new items. d-cs-slope-corlim draw 2 (silent on the CRAN RTMB builds)
is already filed LOW at the 0.89.0 release.

## Commit message

```
dev: corpus baseline of 0.89.1 on RTMB 3.0 (baseline-089.tsv)

baseline-088.tsv was measured on an RTMB built against TMB 1.9.25's
headers; CI and users get CRAN's RTMB 3.0 (TMB 1.9.27), which moves corpus
draws. data/baseline-089.tsv is the full corpus (199 cases, 3965 draws,
the rows and columns of baseline-088) on frmtmb 0.89.1 (a7d3a6d2) with
RTMB 3.0, TMB 1.9.27 and brms 2.24.0.

Against baseline-088, 76 draws in 7 cases change outcome. Refitting
0.88.0 (bb39de74) on RTMB 3.0 sorts them: 19 are the library (the four
gaussian correlated-slope cases: the same 11 worse draws by case and k,
and the same per-case counts, as the 0.89.0 release found on RTMB 2.0),
57 are the code (d-alias-ri-reml 20, d-sep-linear-prior 20,
d-nl-ridge-weakprior 17, each toward right or warned).

On 0.89.1: silent DEFECT draws 161 (baseline-088 197), cases with a
silent draw 9 of 41, controls warned 0 of 3020. On the [JOIN] sample:
right 22, at the maximum in value 44, silent 41, controls quiet 151 of
151, REF-BEATEN 0 (0.88.0 on RTMB 3.0: 12, 44, 50; R2's targets: at
least 58, at least 91, at most 15, 151, 0).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
```
