# Lane dsynth (design round d089): the design document's record

Base bb39de74 (frmtmb 0.88.0), library `rellib-r29` (read-only).
Brief: `round-briefs/d089-dsynth.md`. Deliverable:
`dev/design-certification.md`. This file is the running log: inputs
read, every run with its counts, what is not settled, defects found.

STATUS: done, punch list applied (section "Punch list"). Drivers:
"DSYNTH DRIVE DONE jobs=218 nonzero=0 10:35:02" and "DSYNTH DRIVE2 DONE
jobs=50 nonzero=0 11:29:46". `dev/design-certification.md`: 1385 lines,
widest 80 columns, ASCII only. Nothing needs the user beyond the
decision itself and the four open questions of the document's section 8.

## Inputs read (read-only, each in its lane's worktree)

- dcorpus: `dev/dcorpus-findings.md`, `dev/fitcorpus/README.md`,
  `data/baseline-088.tsv` (md5 dd240fc1b6a966df7225f026dac7d761, 3965
  rows), review `dev/reviews/2026-12-09-dcorpus.md` (MERGEABLE).
- dstarts: `dev/dstarts-findings.md` (sections 1 to 8),
  `dev/dstarts-1b-out/policy-all.tsv`, `policy-cold/`, review
  (MERGEABLE; notes on the user-start box and the five
  centered-reference cases).
- dcert: `dev/dcert-findings.md` (sections 1 to 6.6),
  `dev/design-d089/dcert-*.tsv`, `dev/dcert-1b/probe/`, `probe-abs/`,
  review (MERGEABLE).
- dcond: `dev/dcond-findings.md` (summary, sections 4 and 5), review
  (MERGEABLE, notes N1 and N2 for this lane).
- Each lane's `dev/test-backlog.md` section "Filed in design round d089".

### Numbers of main's summary, checked against the records

Each line: the summary claim; the record; whether it holds.

- 199 cases, 41 DEFECT, 151 CONTROL, 7 NOREPRO; 174 references fully
  settled. dcorpus findings, "Punch round 1 rerun": "settled 174;
  value settled 189". Holds.
- 10 of 41 defect cases silent; 0 of 3020 control false alarms
  without the policy class. Baseline summary. Holds.
- 94 classes, 21 fired. dcert 6.1 block (23 counting `frmtmb_warning`
  and `simpleWarning`). Holds.
- A convergence warning switched the SE check off on 72 of 120
  wrong-SE draws. dcert 6.3; its review. Holds.
- Scaled flat test at 1e-6: 77 of 197 silent draws, 4 of 10 cases.
  dcert 6.4 `eig_flat6`; 0 of 44 right DEFECT, 0 of 755 control. Holds.
- The absolute reading catches one more case and false-alarms alone.
  dcert 6.4 `abs_flat`: 80 of 197, 31 of 44 right, 40 of 755. Holds.
- 3 jittered restarts catch about 30% of silent draws. dcert 6.4
  `ss3w`: 60 of 197 (54 reached the reference). Holds.
- No global conditioning rule helps (20 to 24 SHORT against 23). dcond
  section 5 block `rules`. Holds; 18 (`pkg_B`) after the package.
- 16 of 35 measured defect cases not conditioning failures. dcond
  block `join-counts`. Holds.
- A whitened SE step under the boundary verdicts costs one control.
  dcond block `mask`: `c-poi-rs-a`. Holds.
- 54 paths in 10 groups, 14 acceptance rules. dstarts section 3.
  Holds.
- H_16: 23 of 45 silent-short draws; every sampled draw in 21 of 33
  scored defect cases (0.88.0: 7); 0 of 40 control false alarms;
  summed 4.9x / 9.2x / 21.7x. dstarts 8.5 summary3. Holds (H summed
  4.94 / 9.17 / 21.7).
- Only `smooth_sd_refit` a retirement candidate. dstarts 8.4. Holds.

## Runs

All on rellib-r29; each log header prints `packageVersion("frmtmb")`
and `find.package("frmtmb")` (lines "frmtmb 0.88.0 at
C:/Users/adf44/source/r/rellib-r29/frmtmb").

### Smoke tests (foreground)

- `dev/dsynth-policy.R c-gau-ri-b 0` (log `dev/dsynth-test-pol.log`):
  H_gap -4.83169060316868e-12 for K = 4, 8, 16, the same 17 digits as
  lane dstarts's row of that draw in `policy-all.tsv`; H_reach 5 / 9 /
  17 against dstarts's 5 / 9 / 17.
- `dev/dsynth-se.R d-cs-slope-corlim 0` (log `dev/dsynth-test-se.log`):
  `se_explained` "convergence"; the package's reported SEs score
  SE-WRONG (finite SE on theta_3, whose reference SE is infinite), as the
  baseline. The analysis that 0.88.0 skips, when not skipped, loses
  (Intercept), x, theta_1, theta_2 as "flat" and theta_3 as "boundary":
  four SEs lost whose reference SE is finite.

### The driver (detached)

`dev/dsynth-drive.sh` (log `dev/dsynth-drive.log`, per-job logs
`dev/dsynth-out/logs/`), started 09:53:28 on 2026-12-09. Driver
process: MSYS PID 3054401, Windows PID 104128 (its parent 3054398 /
Windows 170312 is the shell that launched it). Job list
`dev/dsynth-out/jobs.lst`, built by the driver from the baseline: 218
jobs = 41 DEFECT policy jobs (draws 0 to 4) + 7 NOREPRO (draw 0) + 151
CONTROL (draw 0) + 19 SE jobs (every DEFECT and NOREPRO case with a draw
at its maximum, all its draws: `dev/dsynth-out/se-ids.lst`). Expected
final line: "DSYNTH DRIVE DONE jobs=218 nonzero=<m> <time>".
See the section "Driver result".

### Driver result

`dev/dsynth-drive.log` ends "DSYNTH DRIVE DONE jobs=218 nonzero=0
10:35:02" (driver exited 10:35:18). Counted from results, not launches:
199 files in `dev/dsynth-out/policy/` (1089 rows = 363 draws x K in 4,
8, 16), 19 files in `dev/dsynth-out/se/` (365 rows). Every per-job log
ends with its "DSYNTH ... CASE DONE" line (grep of
`dev/dsynth-out/logs/*.log`: 0 files without it).

### The join (`dev/dsynth-join.R`, log `dev/dsynth-join.log`, no fit)

Checks (verbatim from the log):

```
rows in both: 756 | H_gap within 1e-6: 756 | H_reach equal: 756
draws in both: 328 | flat6 equal: 328 | flat6 here: 26 | flat6 dcert: 26
at-maximum draws: 304 in 19 cases; reported SEs reproduce the baseline's SE verdict on 304
```

So [POL] reproduces lane dstarts's H_k on every shared row, the flat
reading reproduces lane dcert's, and [SE]'s reported SEs reproduce the
baseline's SE verdict on every at-maximum draw.

The arms, their rules and their tables are in the script header and in
`dev/design-d089/dsynth-arms.tsv`, `dsynth-cases.tsv`,
`dsynth-cost.tsv`; the document's tables are generated from them by
`dev/dsynth-tables.R` (log `dev/dsynth-tables.log`) and pasted by
`dev/dsynth-paste.R` ("DSYNTH PASTE DONE blocks 11 of 11 | widest line
78"). Lane dcert's probe rows cover 328 of the 363 sampled draws (its
probe skipped the unscored and refused DEFECT cases); arm W3 treats a
draw with no row as arm C.

Headline numbers ([JOIN], DEFECT draws 0 to 4, 205 draws; table
`arms-defect` of the document):

First version (superseded by the punch list; values copied from the
generated table `arms-defect` of the first document): at the maximum
/ silent wrong / controls warned or wrong of 151 / control cost summed
and median:

- 0.88.0: 11 / 49 / 0 / 1 and 1.
- C (flat test): 11 / 30 / 0 / 1.32 and 1.23.
- T3 k=16 (the first recommendation): 57 / 15 / 0 / 1.38 and 1.25.
- T3+U k=16: 57 / 15 / 1 (mvn-vvv REF-BEATEN) / 10.99 and 1.36.
- all k=16: 78 / 15 / 1 / 14.33 and 5.56.
- all k=16, agreement replaces conv warnings: 78 / 25 / 1.
- T3+U ss3w: 32 / 23 / 1 / 4.10 and 1.02 (dcert timing).

Cost a T3 fit pays (all 126 sampled T3 draws, every kind): k = 16
summed 3.44, median 2.67 (q1 1.72, q3 4.83, max 86.1); k = 8 2.34 /
1.94; k = 4 1.67 / 1.49. U fits: k = 16 6.98 / 5.79. Timing control
(second frm() over first, controls): median 0.0678, so frm()'s time is
the warm second fit, as in lane dstarts; ratios are good to about a
factor 1.5.

Findings of the join:

1. **H_16 without a guard reports a degenerate point on one control.**
   c-ext-lat-mvn-vvv (tier U) draw 0: a start ends 14.4912652 below the
   settled reference (REF-BEATEN), largest parameter `sigmaraw2`
   26.75, smallest absolute eigenvalue -166. The corpus README names
   this region a degenerate limit (component collapse). Lane dcert's
   ss3w moves the same control there.
2. **A curvature guard is ruled out.** Of 67 moved draws that reach the
   maximum (starts on every fit), 15 have a negative scaled eigenvalue
   below -1e-6 at the new point (d-slope-grbyz 5, d-slope-yz30 5 on the
   user's tape; d-ald-qz-sigz 5, a kink): a "no negative curvature"
   guard refuses them.
3. **Agreement replacing the convergence warnings makes 10 SE-wrong
   draws silent** (d-cs-slope-corlim 5, d-gau1e5-sdzero 5, both T2;
   `dev/dsynth-check-b3.R`, log `dev/dsynth-check-b3.log`); on T3 and U
   it changes no draw.
4. **More starts can silence a case:** d-nl-hill-step is warned at k = 4
   and silent at k = 16 (5 of 17 points agree 0.719 short; its tape is
   NaN at the maximum).
5. **The agreement rule warns on 3 draws 0.88.0 gets right quietly:**
   d-slope-bnd-prop draws 1 and 3 (centered-reference case), and
   n-nl-linbody-y1e6 draw 0.

### The SE run ([SE])

From the log: of 90 DEFECT at-maximum draws with the switch
`se_explained = "convergence"` on, 72 are SE-wrong in 0.88.0. The
package's own analysis, run anyway, makes 13 of them right, all on
d-slope-facyear, and 0 right draws wrong. The 13 are not a gain: the
analysis loses all 10 parameters of that fit as "flat", and the corpus
scores d-slope-facyear on 2 keys (`an_n` 2). On d-cs-slope-corlim and
d-slope-bnd-prop it loses SEs as "flat" whose reference SE is finite.
So removing the switch is ruled out (document, option B4). On the 194
at-maximum draws without the switch the analysis and the reported SEs
differ on 20, all d-sep-linear-prior: the analysis is right (relative
error 4.2e-15) and the reported SEs are lost by the separation verdict
under a prior.

### Retirement tables (`dev/dsynth-retire.R`, log `dev/dsynth-retire.log`)

Paths: KEEP 42 (6,564 lines with helpers), FOLD 5 (904), KEEP-FIX 3
(1,021), RETIRE-IF 4 (1,149). Classes: 27 renamed into 5 certificate
classes, 1 removed (`frmtmb_converged_at_max`), 7 kept as subclasses of
`frmtmb_cert_edge`, 59 kept (45 out of scope by lane dcert's `scope`
column, 14 in scope). Each fate is typed in the script with its reason;
the corpus columns are joined from the lanes' tables.

## The recommendation (brief)

(After the punch list.) Starts: 0.88.0's route, plus 16 starts around
the cold start on models the gate selects (a core nonlinear body, a
gp() term or any random slope on a family not of tier U, or a T3 or
T4 family), and route B (frm()
from the moved point) where a start ends more than 1e-3 lower.
Certificate: one `fit$cert` with six levels; a flat test at 1e-6
(scaled) at the reported point on every fit; agreement of the starts on
gated models; route B's verdicts over agreement; every verdict class a
subclass of `frmtmb_cert`. No global conditioning rule. Tiers T1, T2,
T3 (the gate), U, NC. Rounds: R1 certificate (useful alone), R2 the
start check with new corpus cases and the admissible-region interface,
R3 retire the gp searches and autoscale_starts, R4 tier U opt-in.

## What I could not settle

- Route B on a case that passes its own `start` (d-nl-ridge-weakprior,
  4 draws NOT-RUN): how frm() takes a user start and a moved point is
  an R2 interface question.
- A guard for tier U and for T3 families with a degenerate region:
  the admissible-region interface is proposed, not measured.
- The flat test's cost when it reads the SE check's own Hessian, not a
  second one: not measured.
- Agreement read on the centered tape: not measured.
- The false-alarm rate of the start check rests on 29 gated controls
  (21 random slopes, 8 T3/T4 families), 4 NOREPRO and 5 DEFECT draws
  that 0.88.0 gets right; the corpus has no gp control.
- Whether the flat test's 1e-6 holds by platform: not measured off this
  machine.
- B4 (removing the convergence switch): 13 draws better by the corpus's
  rule, held as an open question for the user.

## Defects found

None filed. The two package behaviors the runs show are already
corpus cases or filed: the separation verdict under a prior is
d-sep-linear-prior (its mechanism, measured here: the package's own
analysis has the right SEs on 20 of 20 draws, recorded in the
document); the degenerate mixture end is a property of the model,
which 0.88.0 does not reach. The analysis that 0.88.0 skips calls
identified coefficients "flat" (d-cs-slope-corlim, d-slope-bnd-prop),
but 0.88.0 never reports that analysis there, by design.

## Files

- `dev/design-certification.md`: the deliverable.
- `dev/dsynth-findings.md`: this record.
- Scripts: `dev/dsynth-lib.R`, `dev/dsynth-policy.R`, `dev/dsynth-se.R`,
  `dev/dsynth-drive.sh`, `dev/dsynth-join.R`, `dev/dsynth-check-b3.R`,
  `dev/dsynth-retire.R`, `dev/dsynth-tables.R`, `dev/dsynth-paste.R`;
  punch list: `dev/dsynth-gate.R`, `dev/dsynth-gate-probe.R` (a look at
  the spec's random-effect terms), `dev/dsynth-seu.R`,
  `dev/dsynth-timing.R`, `dev/dsynth-drive2.sh`, `dev/dsynth-join2.R`.
- Tables (tracked): `dev/design-d089/dsynth-arms.tsv`,
  `dsynth-cases.tsv`, `dsynth-cost.tsv` (first version),
  `dsynth-arms2.tsv`, `dsynth-cases2.tsv`, `dsynth-cost2.tsv`,
  `dsynth-gate.tsv`, `dsynth-se.tsv`, `dsynth-retire-paths.tsv`,
  `dsynth-retire-classes.tsv`.
- Local (gitignored): `dev/dsynth-out/` (policy, se, seu, timing, logs,
  logs2, jobs lists, tables.md, the first document as
  design-certification-v1.md), `dev/dsynth-*.log`.

## Punch list (review `dev/reviews/2026-12-09-dsynth.md`)

The review's verdict: MERGEABLE AFTER PUNCH LIST, 11 findings. Each is
fixed below; none is rebutted. The review's files (`dev/reviews/`,
`dev/dsynth-rev-*`) are not edited.

### New runs

- `dev/dsynth-gate.R` (log `dev/dsynth-gate.log`, "DSYNTH GATE DONE";
  table `dev/design-d089/dsynth-gate.tsv`): the gate as a rule on each
  case's spec (`dry_run = "spec"`, draw 0), 199 cases, 0 spec errors.
  Rule: a core nonlinear body (not an extension body of tier U: the ODE
  bodies of frmtmb.ode, read from the case's packages as a proxy for the
  body's class), a gp() term, a random-effect term whose left side has
  a non-intercept term label (any random slope), or a family of lane
  dcert's family tier T3 or T4. Gated: 29 CONTROL, 28 DEFECT, 7
  NOREPRO; with the ODE bodies (`gate_all`): 34 CONTROL. Against lane
  dcert's tiers: all 34 of its T3 cases gated, plus 25 of its T2 (random
  slopes), 4 T4 and 1 U (d-mix-cum-reslope).
- Detached driver `dev/dsynth-drive2.sh` (log `dev/dsynth-drive2.log`),
  started 11:15:38, MSYS PID 3058493 (Windows 43464), ended "DSYNTH
  DRIVE2 DONE jobs=50 nonzero=0 11:29:46". Jobs: 16 of
  `dev/dsynth-seu.R` (route A and route B at every point the gated start
  check moves to at k = 16: 74 draws; a copy of the reviewer's
  `dev/dsynth-rev-seu.R` with route B timed; smoke test
  `dev/dsynth-test-seu.log`) and 34 of `dev/dsynth-timing.R` (every
  control of `gate_all`; interleaved timing with a frm()/frm() control;
  smoke test `dev/dsynth-test-timing.log`). Counted from results: 16
  files in `dev/dsynth-out/seu/` (74 rows), 34 in
  `dev/dsynth-out/timing/`.
- `dev/dsynth-join2.R` (log `dev/dsynth-join2.log`, "DSYNTH JOIN2
  DONE"): the arms again on the computed gate, moved points scored by
  route B; tables `dev/design-d089/dsynth-arms2.tsv`,
  `dsynth-cases2.tsv`, `dsynth-cost2.tsv`. It sources
  `dev/dsynth-join.R` up to its arms section, so the checks and the SE
  block are the first version's, unchanged. A first run of join2 gated
  the ODE bodies; it gave the same DEFECT outcome, controls 149 of 151
  quiet at k = 4 and 8 (c-ext-ode-lincmt-re and c-ext-ode-ode-re
  warned), 151 of 151 at k = 16, and cost 10.39 summed on controls; that
  rule is now arm G16_ode.
- `dev/dsynth-retire.R` rerun with a condition-type column; tables
  regenerated by `dev/dsynth-tables.R` ("DSYNTH TABLES DONE 15
  blocks") and pasted ("DSYNTH PASTE DONE blocks 15 of 15 | widest line
  80").

Checks (log `dev/dsynth-join2.log`): the reviewer's arm REV16 (gate =
lane dcert's T3 label plus the 18 controls matching -rs-|slope|orthodont
and the 4 T2 slope DEFECT cases, moved points not SE-scored) gives 62
at the maximum, 15 silent, 151 of 151 controls quiet, control cost 2.00
summed and 1.35 median: the reviewer's numbers. [ROUTE] finds the
moved point again on 74 of 74 draws (gap within 1e-6 of [POL]'s).

### Item 1 (HIGH): the gate is computable

Fixed. The gate is the [GATE] rule above; the document's sections 2.1,
2.4, 4 and 5 state it, and section 5 says that lane dcert's "random
slope far from zero" rows are labels. Every arm table and cost is
regenerated on it (arm G16 = "gate k=16"). On DEFECT draws 0 to 4:
value and SEs right 58 (0.88.0 11), at the maximum in value 91 (44),
silent 15 (49), 4 NOT-RUN (d-nl-ridge-weakprior draws 0, 1, 2, 4).
Controls 151 of 151 quiet. Control cost 2.06 summed, 1.36 median
([POL]); with route B 3.72 summed and 3.50 median on the 176 gated
draws. The reviewer's 62 / 15 / 151 / 2.00 / 1.35 reproduce as arm
REV16; the computed rule differs from the reviewer's set by 3 more
random-slope controls (c-gau-uncorr-a, -b, c-real-sleep-uncorr), the 4
T4 controls and d-mix-cum-reslope, which change no outcome (G16 without
route B: 62 at the maximum, 15 silent) and cost 2.06 against 2.00.

### Item 2 (HIGH): the SE route at a moved point

Fixed. The design names route B: frm() fits again from the moved point,
and that fit (value, SEs, verdicts) is reported; on an optimizer error
the first fit is reported, warned. [ROUTE] on the 51 gated draws moved
to the maximum in value: route A SE-wrong 24 of 51, not positive
definite 14 of 51 (the reviewer: 24 of 46 and 14 of 46; the 5 extra
draws are d-slope-corclamp-short, route A right); route B 37
CORRECT-QUIET, 10 CORRECT-WARNED (`frmtmb_ald_local` on d-ald-qz-sigz 5,
an unclassed warning on d-nl-pole-reslope 5), 4 not run. Route B costs
a median 0.505 times frm() (q1 0.127, q3 0.824, max 12) on the 74 moved
draws; with it the gated-fit cost is 3.72 summed and 3.50 median (3.62
and 3.07 without it). Headline scored on value and SEs for every arm,
with "at the maximum in value" as the second line: 0.88.0 11 and 44;
G16 58 and 91; the first version's arm 11 and 90 (the review's 90
against 44). Level 1's text now says the SEs are those of the
package's route at the reported point. The precedence of a folded
verdict over agreement is stated (option B2), and d-ald-qz-sigz shows
it (5 of 5 draws warned). The rule for an indefinite Hessian at the
reported point is stated in B1. Gated DEFECT draws with no warning:
40, of which 25 right and 15 short (the reviewer's 25 to 20: 5 ald
draws now warned, 5 corclamp-short draws now gated and right).

### Item 3 (MEDIUM): B4's numbers

Fixed. B4 is reported as measured: 72 SE-wrong to 59, 13 made right
(all d-slope-facyear), 0 made wrong. The rejection is restated as a
judgment with its reason (on the cases where the switch decides, the
analysis calls determined coefficients "flat"; d-slope-facyear scores 2
keys), and B4 is open question 4. "Worse than sdreport()'s inverse" is
deleted.

### Item 4 (MEDIUM): the agreement rule's warn rate

Fixed. Of the 38 gated draws that 0.88.0 scores CORRECT-QUIET (29
controls, 4 NOREPRO, 5 DEFECT), G16 warns on 3 (d-slope-bnd-prop draws
1 and 3, n-nl-linbody-y1e6 draw 0; one agreeing point). Stated in
sections 2.2, 4 and 5. Agreement is read on the centered tape where the
package has one; that rule is stated as unmeasured.

### Item 5 (MEDIUM): the admissible region on T3

Fixed. Measured exposure: 0 REF-BEATEN of the 176 gated draws under
G16; d-nl-pole-four moves to a largest |parameter| of 2.47e5 on 5 of 5
draws and stays short and warned under route B. R2 now adds the
admissible-region interface and ships it without a measured region; the
two T3 regions the corpus README names are not reached on the sample.
R2's acceptance keeps 0 REF-BEATEN.

### Item 6 (MEDIUM): condition-type changes

Fixed. `dev/dsynth-retire.R` adds `new_kind` and `type_change`. The
edge level keeps each class's 0.88.0 type (warning stays warning:
`frmtmb_separation`, the Frechet and GEV edges,
`frmtmb_latres_dispersion`), so no class changes from warning to
message. Changes left (log): `frmtmb_nl_local` message to warning (no
corpus case, unmeasured), `frmtmb_nl_pole_refused` message to warning
(20 wrong draws, all SHORT-WARNED in the baseline already: d-nl-pole-four
1, d-nl-pole-reslope 19, from the baseline's `mcls` and `warned`), and
`frmtmb_converged_at_max` removed (never fired). Precedence of "edge"
with a "not certified" level: the not-certified condition fires and
names the edge parameters; the edge condition does not fire (section
4), with the gp() "Boundary fit" draws as the corpus case.

### Item 7 (MEDIUM): R1 acceptance for its three fixes

Fixed. R1's acceptance adds: lane dstarts's `dev/dstarts-nest.R`
reports no logLik above the best true value (0.88.0: 1.24 to 2.65 above
on 4 of 5 seeds); lane dcert's run R3 (`dev/dcert-repro-hmm.R`, arm
"tight"): the `frmtmb_conv_gradient` of refits 5 and 6 reaches the
caller; lane dcert's run R2 (`dev/dcert-repro.R`): the sd's boundary
verdict fires on 20 of 20 ulp draws beside the alias warning (0.88.0: 0
of 20).

### Item 8 (LOW): T4

Fixed. T4 families are gated with T3 (the gate's family clause). On the
4 T4 controls the start check warns on none; control cost 2.06 with
them against 2.02 without (arm G16_t3). "Certified" on T4 means
"searched".

### Item 9 (LOW): seven centered-reference cases

Fixed. The list comes from the reference meta files (`ref_tape` in
`dsynth-gate.tsv`): 7 DEFECT cases. The table without them has 170
draws (27 unscored); Appendix A marks all 7 (`cen`).

### Item 10 (LOW): statements the rows contradicted

Fixed. B3 now cites k = 4 (32 silent against 20) and k = 16 (25 against
15) on the computed gate. C3: "a net gain of 2 draws (+4, -2) at one
control". `dev/dsynth-join.R`'s header says lane dcert's rows cover 328
of 363 draws. The guard text says the user-tape curvature guard is
ruled out and route B's own fit is right at those points.

### Item 11 (LOW): timing control and structure

Fixed. [TIME] carries a control: frm()/frm() median 0.977 (range 0.605
to 1.16) on the 29 gated controls; there the start check costs 5.68
summed and 4.95 median, against [POL]'s 5.05 and 4.53 on the same
controls (13 percent and 10 percent apart); the 1.5 margin of R1 and R2
now cites this. Every option of section 2 states its interface and
cost (C2, C3, D0, D2, B3, B4 added; D0 points to arm "all k=16", D2
says no arm implements it). Section 4's list adds `?frm`'s exact-gp
start-scan text. This record's wide tables are now lists; lines over
80 columns remain only in pasted log lines.

### Numbers that changed against the first version

- Headline: right 58 (was "57 at the maximum", SEs not scored); at the
  maximum in value 91 (was 90 for the label gate); silent 15 (same);
  NOT-RUN 4 (new).
- Control cost 2.06 / 1.36 (was 1.38 / 1.25); gated-fit cost 3.72 /
  3.50 with route B (was 3.44 / 2.67 on the label's T3 cases).
- Right-quiet gated draws warned by agreement: 3 of 38 (was "3 draws"
  with no rate).

### Punch verification (residuals N1 to N3 of the review's second pass)

The second pass reproduced the headline independently and left three
text residuals. The item texts above keep the numbers of the first
punch pass; this section supersedes them where they differ.

- **N1 (MEDIUM): fixed by changing the gate.** `dev/dsynth-gate.R` now
  applies the three structure clauses (nonlinear body, gp(), random
  slope) only to a family that is not of tier U (column `nonU`); the
  family clause is unchanged. Rerun: "DSYNTH GATE DONE". The only case
  that changes is d-mix-cum-reslope (gate TRUE to FALSE; checked by a
  diff of the gate columns against the previous table, copy kept as
  `dev/dsynth-out/dsynth-gate-pv0.tsv`). Gated now: 29 CONTROL, 27
  DEFECT, 7 NOREPRO; against lane dcert's tiers: 34 T3, 25 T2, 4 T4, 0
  U. `dev/dsynth-join2.R`, `dev/dsynth-tables.R` ("DSYNTH TABLES DONE
  15 blocks") and `dev/dsynth-paste.R` ("DSYNTH PASTE DONE blocks 15 of
  15 | widest line 80") rerun. Numbers that moved (previous copies
  `dev/dsynth-out/arms2-pv0.tsv`, `cost2-pv0.tsv`, `cases2-pv0.tsv`,
  `dsynth-join2-pv0.log`; `diff` of the new tables against them):
  - every row of `dsynth-arms2.tsv`: unchanged (the case is unscored on
    every draw in every arm);
  - control costs (151 controls): unchanged (no control changes);
  - gated draws 176 to 171; gated moved draws 74 to 69;
  - gated-fit cost with route B 3.72 / 3.50 (q1 2.50, q3 6.81) to 3.35
    / 3.43 (q1 2.49, q3 6.30); without route B 3.62 / 3.07 (q1 2.34, q3
    5.72) to 3.30 / 3.02 (q1 2.33, q3 5.26); max unchanged (95.2,
    87.0);
  - G4 on gated draws 1.69 / 1.64 to 1.64 / 1.62 (q3 2.41 to 2.50);
    G8 2.42 / 2.20 to 2.20 / 2.17 (q3 3.64 to 3.48);
  - route B over frm() on the gated moved draws: median 0.505 to 0.503,
    q1 0.127 to 0.129, q3 0.824 to 0.808, max 12;
  - [ROUTE] reproduces the moved point on 69 of 69 gated draws (was 74
    of 74 including d-mix-cum-reslope);
  - route B's optimizer failures among gated draws: 4 to 2 (only
    d-slope-grby3-noscale draws 2 and 4);
  - unchanged: right 58, at the maximum in value 91, silent 15, NOT-RUN
    4, controls 151 of 151 quiet, control cost 2.06 / 1.36, gated
    controls 5.05 / 4.53 ([POL]) and 5.68 / 4.95 ([TIME]), route A 24 of
    51 wrong, right-quiet warned 3 of 38, gated no-warning 40 (25 / 15).
  The document's sections 2.1, 2.4, 5, 7 and 8 state the clause and use
  the new numbers (summary, A2's cost, the R2 bound, open question 2).
- **N2 (LOW): fixed.** `dev/dsynth-join2.R` prints "scored gated draws
  ...: 159 | UNSCORED gated draws: 12 | of them moved: 5 (cases:
  d-slope-grby3-noscale) | REF-BEATEN among the scored: 0". The document
  says "0 of the 159 scored gated draws" in section 2.1 ("What the
  tables say") and section 7 (R2), with the 12 unscored draws and the 5
  that move.
- **N3 (LOW): fixed.** R4's bound reads "21.9 times summed over all 34
  controls of the gate with the ODE bodies (A2's 29 and the 5 ODE
  controls)", and says that [TIME] has no figure for the 5 ODE controls
  alone. R2's control-cost bound (2.06 summed) now carries the margin
  of 1.5 like the other bounds.

## Commit message

dev: d089 dsynth, design of the start and certification framework

Lane dsynth of design round d089 writes dev/design-certification.md,
the design of the start and certification framework, from the four
phase 1 records and new measurements on rellib-r29, with its review's
punch list and second-pass residuals applied: the H_k start policy on
every control and on DEFECT draws 0 to 4 with the flat test read at the
reported point (1089 rows, reproducing lane dstarts on 756 of 756
shared rows); the SE analysis that 0.88.0 skips after a convergence
warning (365 draws: 13 draws better by the corpus's rule, all on one
case it scores on 2 keys); the start check's gate as a rule on the
model's spec; route A and route B at the moved points (sdreport() at
the point wrong on 24 of 51 at the maximum, frm() from the point right
on 47 of 47 run); interleaved timing with a control; a no-fit join into
design arms. Recommended: 16 starts around the cold start on models
whose family is not of tier U and that have a core nonlinear body, a
gp() term or a random slope, or whose family has several maxima; route
B at a moved point; a flat test at 1e-6 on every fit; one certificate
object with six levels and frmtmb_cert_* classes; no global
conditioning rule. Predicted on DEFECT draws 0 to 4: value and SEs
right 11 to 58, at the maximum in value 44 to 91, silent wrong 49 to
15; 151 of 151 controls quiet; 2.06 times frm() summed on controls,
3.35 on gated fits. Four paths retire after acceptance tests that need
new corpus cases; 28 classes retire (BREAKING).
