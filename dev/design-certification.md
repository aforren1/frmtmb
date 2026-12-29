# Design: start and certification framework (round d089)

Status: proposal for the user's decision, revised after the review of
2026-12-09 (`dev/reviews/2026-12-09-dsynth.md`). Base bb39de74 (frmtmb
0.88.0). Lane dsynth of design round d089. This document changes no
package code. The implementation rounds in section 7 change the code
after the user decides.

This is an explanation document with a reference appendix. It tells
why the design is as it is, and it gives the measurements behind each
part. The running record of the lane is `dev/dsynth-findings.md`; its
section "Punch list" lists each change of this revision.

## How to read the numbers

Every corpus number in this document comes from one of these
measurements. A number that is a prediction for a design that does not
exist yet says so, and names its measurement.

- [BASE]: the 0.88.0 baseline of the fit corpus, 3965 draws.
  `frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv`,
  `dev/dcorpus-findings.md`.
- [STARTS]: lane dstarts's join, switch-off runs and k-start policies.
  `frmtmb-wt-dstarts/dev/dstarts-findings.md`, section 8.
- [CERT]: lane dcert's class join and candidate tests.
  `frmtmb-wt-dcert/dev/dcert-findings.md`, section 6.
- [COND]: lane dcond's instrument at the references and its rule arms.
  `frmtmb-wt-dcond/dev/dcond-findings.md`, sections 4 and 5.
- [POL]: this lane's start policy run with the certificate's readings.
  `dev/dsynth-policy.R`, rows in `dev/dsynth-out/policy/`.
- [SE]: this lane's run of the SE analysis that 0.88.0 skips.
  `dev/dsynth-se.R`, rows in `dev/dsynth-out/se/`.
- [GATE]: the start check's gate, a rule computed from each case's
  spec. `dev/dsynth-gate.R`, table `dev/design-d089/dsynth-gate.tsv`.
- [ROUTE]: route A (sdreport() at the moved point) and route B (frm()
  started at the moved point) at every point the gated start check
  moves to, with route B's time. `dev/dsynth-seu.R`, rows in
  `dev/dsynth-out/seu/`.
- [TIME]: interleaved timing of the start check on the gated controls,
  with a timing control. `dev/dsynth-timing.R`, rows in
  `dev/dsynth-out/timing/`.
- [JOIN]: this lane's no-fit join of the rows above into design arms.
  `dev/dsynth-join2.R`, log `dev/dsynth-join2.log`, tables
  `dev/design-d089/dsynth-arms2.tsv`, `dsynth-cases2.tsv`,
  `dsynth-cost2.tsv`. The first version (`dev/dsynth-join.R`, the
  review's object) stays as the record.

A design arm in [JOIN] is a rule applied to measured rows. It is not a
new fit, except at the moved points, where [ROUTE] ran the fit that
the design runs. So a prediction of [JOIN] is as good as the measured
rows and the stated rule, and no better. Section 8 lists what the rows
cannot show.

The [JOIN] sample is the [POL] sample: DEFECT cases draws 0 to 4 (41
cases, 205 draws), NOREPRO cases draw 0 (7 draws), and CONTROL cases
draw 0 (151 draws).

Checks of the measurements, all in `dev/dsynth-join2.log`:

- [POL] repeats lane dstarts's recipe. On the 756 rows that both lanes
  ran, the best value of each policy agrees within 1e-6 on 756 and the
  count of agreeing ends on 756. The flat test that [POL] reads at
  0.88.0's point agrees with lane dcert's on all 328 draws that both
  read; both flag 26.
- [ROUTE] finds the moved point again on 69 of 69 gated moved draws
  (gap equal to [POL]'s within 1e-6). It ran 74 draws: the 5 more are
  d-mix-cum-reslope, which an earlier gate selected (found again on 5
  of 5; `dev/dsynth-findings.md`, "Punch verification").
- The reviewer's arm (gate: lane dcert's T3 label plus the 22 random
  slope cases by name, moved points not SE-scored) is arm REV16:
  62 draws at the maximum, 15 silent, 151 of 151 controls quiet,
  control cost 2.00 summed and 1.35 median. These are the reviewer's
  numbers.

### How a draw is scored

Each draw gets one outcome by the corpus's rules: CORRECT (value and
SEs right), SE-WRONG (value right, an SE wrong), SHORT, refused, or
UNSCORED; each but the refusals is WARNED or SILENT or QUIET. Two
counts summarize an arm:

- **right**: value and SEs right (CORRECT-QUIET plus CORRECT-WARNED).
  This is the headline.
- **at the maximum in value**: right, plus SE-WRONG, plus points at the
  maximum whose SEs were not computed (CORRECT-SEU, arms that do not
  refit a moved point). This is the second line.

## Summary

The recommendation has four parts.

1. **Starts.** Keep 0.88.0's route. On a model that the gate selects,
   add 16 starts spread around the cold start. The gate is a rule that
   frm() evaluates from the model's spec before it fits: a core
   nonlinear body, a gp() term or any random slope on a family that is
   not of tier U, or a family whose maxima are not unique
   (asym_laplace, skew_normal, student, the
   zero-inflated families). Where a start's end is more than 1e-3 below
   frm()'s point, frm() fits again from that end (route B), and that
   fit, with its own SEs and verdicts, is the one reported.
2. **Certificate.** One verdict object per fit, with six levels (section
   4). It adds two tests to 0.88.0's local verdicts: a flat-direction
   test at the reported point (all fits), and agreement of the starts
   (gated models). Every verdict class becomes a subclass of
   `frmtmb_cert`.
3. **Conditioning.** No global conditioning rule. Keep autoscale.
4. **Support tiers.** Tiers by model class decide which checks run and
   what "certified" means. The searched tier is the gate's rule.

Prediction for parts 1 and 2 together ([JOIN], arm "gate k=16", DEFECT
draws 0 to 4):

- right (value and SEs): 58 draws, against 11 for 0.88.0;
- at the maximum in value: 91, against 44;
- silent wrong: 15, against 49;
- 4 draws not scored: route B could not run (d-nl-ridge-weakprior
  draws 0, 1, 2, 4; the case passes its own `start`);
- controls: 151 of 151 quiet;
- cost on controls: 2.06 times 0.88.0's summed frm() time, 1.36 times
  per draw (median);
- cost on a gated fit: 3.35 times frm() summed, 3.43 times per draw
  (median), route B included ([POL] and [ROUTE]). The interleaved
  timing run gives 5.68 and 4.95 on the 29 gated controls ([TIME];
  [POL] gives 5.05 and 4.53 on the same controls).

The design retires 4 paths (1,149 lines with helpers) after acceptance
tests that need new corpus cases, folds 5 paths into the certificate,
and retires 28 condition classes: 27 renamed into 5 certificate classes
and 1 removed (all BREAKING). The corpus does not support more
retirements: most paths have no case of their class, or their trigger
never fires on the corpus (section 6).

## 1. The problem in numbers

### What 0.88.0 gets wrong

The corpus has 199 cases: 41 DEFECT, 151 CONTROL, 7 NOREPRO. Each case
runs 20 ulp draws (one case runs 5). [BASE]:

- CONTROL: 3020 of 3020 draws CORRECT-QUIET. The policy class
  `frmtmb_ald_no_se` fires on 40 draws and is not counted as a warning.
- DEFECT, 805 draws: 16 CORRECT-QUIET, 28 CORRECT-WARNED, 20
  CORRECT-REFUSED, 278 SHORT-WARNED, 172 SHORT-SILENT, 95
  SE-WRONG-WARNED, 25 SE-WRONG-SILENT, 20 WRONG-REFUSED-RIGHTLY, 151
  UNSCORED.
- 10 of 41 DEFECT cases have a silent wrong draw. The silent short
  draws are a median 5.26 log-likelihood units short (range 0.002 to
  35.5).

### By mechanism

The silent failures, [BASE] and [CERT] 6.4:

- gp length scales: 5 cases, 100 short draws. Another maximum, except
  d-gp-hbypois (a plateau coordinate, absolute curvature 9.6e-7).
- Nonlinear body: 2 cases, 40 short draws. d-nl-cumpow-s22 has no
  maximum; the tape of d-nl-hill-step is NaN at its maximum.
- Nonlinear poles: 1 case, 20 short draws. Another maximum (barrier
  49).
- Ridge under a weak prior: 1 case, 12 short and 5 SE-wrong draws. A
  stop short on a ridge.
- Aliased random-effect sds: 1 case, 20 SE-wrong draws. A direction the
  data do not determine.

Three facts set the design:

- **Most silent failures are other maxima.** A gradient, a Newton
  decrement or an eigenvalue test at 1e-9 flags no silent draw outside
  d-nl-ridge-weakprior, and these tests false-alarm on 31 of 44 right
  DEFECT draws [CERT 6.4]. A certificate on local tests alone is ruled
  out.
- **They are not conditioning failures.** At the reference maxima, 16
  of 35 measured DEFECT cases have no badly measured direction in the
  package's three coordinate systems, among them all five gp cases
  [COND 4]. No global rule moves the count of SHORT cases far from
  0.88.0's 23: 20 to 24 when a rule replaces the package, 18 when a
  whitened refit follows it [COND 5].
- **A warning switches the SE check off.** 195 of 570 wrong DEFECT
  draws, 72 of the 120 SE-wrong draws among them, carry
  `se_explained = "convergence"`, so the SE check said nothing [CERT
  6.3].

### What it costs

- The code that chooses, changes or judges a start or a stop is about
  9,800 lines: 54 paths and 131 helpers (9,638 lines) plus 16 start
  hooks (135 lines) [STARTS 3]. Four family-specific searches (group
  G7) are 2,915 lines.
- On controls, 0.88.0's frm() takes a median 0.0367 s, and a median
  2.63 times one bare nlminb() run with sdreport() on the same tape
  [BASE "Cost"].
- Of 94 condition classes, 21 fired on the corpus [CERT 6.1]. The
  fit-correctness warnings that fire most have no class of their own
  (the lost-SE warning, "Hessian is not positive definite") [CERT 3].

## 2. Options

Each part has at least two options. For each option: the mechanism,
the interface, what it retires, the cost and the predicted outcome.

### 2.1 Part 1: the start framework

**Option A0: 0.88.0 as it is.** 54 paths; each family class has its
own searches. Outcome: [BASE]. Kept here as the reference arm.

**Option A1: k starts on every fit.** After frm()'s own route, run k
nlminb() starts on the tape: the cold start and k - 1 points of a
shifted Halton sequence in the cold start plus or minus 2 on every
outer parameter, clipped into the fit's bounds. Report the best of the
k + 1 points if it is more than 1e-3 below frm()'s point, else frm()'s
point. A user start stays frm()'s start; the k starts ignore it,
because starts around a user start stay on its plateau [STARTS 8.5:
d-nb-cens-start30 and d-nb-plateau-start25 short on 5 of 5 draws from
the user's box, at the maximum on 5 of 5 from the cold box]. A refusal
by the model or input check stays a refusal.

- Interface: no family or block supplies anything. `frm()` gains
  `frmtmb_control(starts = k)`. The user sees a message when another
  start's point is reported (`frmtmb_cert_moved`).
- Retires: what A2 retires.
- Cost: arm "all k=16", 14.33 times frm() summed over the 151
  controls, 5.56 times per draw (median) [JOIN], without route B (not
  measured at its moved points).

**Option A2 (recommended): k starts on gated models, route B at a
moved point.** As A1, but only on a model the gate selects, and a
moved point is refit.

- The gate, evaluated by frm() from the spec before the fit (section
  5): a nonlinear body of the core, a gp() term in any parameter, a
  random-effect term with a column other than the intercept (any random
  slope, whatever the data), or a family whose registry entry states
  several maxima (asym_laplace, skew_normal, student, the zero-inflated
  families). A nonlinear body supplied by an extension of tier U (the
  ODE bodies of frmtmb.ode) waits for that extension to declare its
  tier (round R4). The first three clauses apply only to a family that
  is not of tier U; a tier-U family (the mixture, hmm and lca families,
  the extension families) waits for round R4 whatever its structure.
- Route B: at a moved point, frm() fits again with `start` set to that
  point. The design reports that fit: its value, its SEs and its own
  verdicts. If it stops with an optimizer error, the design reports
  frm()'s first fit, warned ("a higher point was found; its refit
  failed").
- Interface: a family declares its tier (a `tier` field in the family
  registry). frm() reads the other three conditions from the spec. The
  user sees `frmtmb_cert_moved` when route B's fit is reported.
- Retires (section 6): `gp_start_scan`, `gp_second_descent` and
  `autoscale_starts` in round R3, and `smooth_sd_refit` in R2, each
  after an acceptance test; the classes of the start paths that report
  another start's point (`frmtmb_autoscale_starts`,
  `frmtmb_nl_multistart`, `frmtmb_nl_restart`, `frmtmb_nl_pole_start`,
  `frmtmb_mixture_step_start`, `frmtmb_mixture_swap`,
  `frmtmb_prior_multistart`) become `frmtmb_cert_moved`.
- Cost: on the 151 controls, 2.06 times summed and 1.36 median [JOIN].
  On the 171 gated draws of every kind, 3.35 times summed and 3.43
  median with route B, 3.30 and 3.02 without it (table below). Route B
  costs a median 0.503 times frm() (q1 0.129, q3 0.808, max 12) on the
  69 gated moved draws [ROUTE]: a fit started at a maximum stops soon.

[GATE] selects these cases:

<!-- BEGIN gate -->
```
   kind gated not_gated gated_with_ode
CONTROL    29       122             34
 DEFECT    27        14             27
NOREPRO     7         0              7
```
<!-- END gate -->

By reason (a case counts under each reason that selects it):

<!-- BEGIN gate-why -->
```
      reason CONTROL DEFECT NOREPRO
          gp       0      5       0
          nl       0      8       2
nl+family T3       0      0       1
    nl+slope       0      1       0
       slope      21     12       3
T3/T4 family       8      1       1
```
<!-- END gate-why -->

Every case lane dcert calls T3 is gated. The rule gates 29 more: 25
random-slope cases that lane dcert calls T2 (21 controls and 4 DEFECT
cases) and 4 T4 controls. No case of a tier-U family is gated: the
three structure clauses (nonlinear body, gp(), random slope) apply
only to a family that is not of tier U. So d-mix-cum-reslope (a
`mixture(cumulative, cumulative)` with a random slope, unscored on
every draw) waits for round R4 with the other U families. Column
`gated_with_ode` adds the 5 ODE controls of frmtmb.ode.

**Option A3: A2 and the ODE bodies of tier U.** The same rule with the
ODE bodies gated (arm "+ODE k=16"). Same DEFECT outcome; 10.39 times
summed on the controls against 2.06 [JOIN]; on the 34 gated controls
of the timing run, 21.9 times summed and 4.96 median against 5.68 and
4.95 on the 29 of A2 [TIME]. Rejected for cost, with no gain on the
corpus. With the mixture families gated too (A3 as the first version
had it), a start ends in a gaussian mixture component's collapse on
c-ext-lat-mvn-vvv, 14.49 below the settled reference (REF-BEATEN; arm
"all k=16" [JOIN]).

**Option A4: three restarts at the fit.** Lane dcert's `ss3w`: three
nlminb() runs from the reported point plus 3 standard deviations of
noise in the optimizer's units, on the gated models.

- Interface: as A2. Cost: 1.14 times summed and 1.02 median on the
  controls, on lane dcert's timing [JOIN].
- It reaches the maximum on fewer draws than A2 and leaves more silent
  ones (table below).

**Option A5: generic starts replace the package's route.** Lane
dstarts's A_16: the 16 starts alone, with none of 0.88.0's paths.
Ruled out by [STARTS 8.5]: on the 48 DEFECT and NOREPRO draws that
0.88.0 gets right, A_16 reaches 30; on 40 controls it warns on 3. The
random-slope cases that autoscale solves are lost.

**Predicted outcomes** ([JOIN], DEFECT draws 0 to 4). Columns: `ok`
right (value and SEs), `value` at the maximum in value, `seu` of them
at a moved point whose SEs no fit computed (arms without route B),
`quiet` at the maximum with no warning, `shW`/`shS` short and warned or
silent, `seW`/`seS` SE wrong and warned or silent, `notrun` route B not
run, `refus` refusals (right or wrong), `beat` REF-BEATEN, `unsc`
unscored, `silent` = shS + seS. Arms: "gate k=4/8/16" option A2 at k
(route B only at k = 16; at k = 4 and 8 the moved points are `seu`),
"+ODE" option A3, "noT4" A2 without the T4 families, "k16 rep" option
B3, "all" option A1, "gate ss3w" option A4, "v1" the first version's
arm (gate = lane dcert's T3 label, no route B).

<!-- BEGIN arms-defect -->
```
      arm ok value seu quiet shW shS seW seS notrun refus beat unsc silent draws
   0.88.0 11    44   0     5  71  43  27   6      0    10    0   37     49   205
   C flat 11    44   0     5  84  30  33   0      0    10    0   37     30   205
 gate k=4 11    73  29    10  65  20  33   0      0    10    0   37     20   205
 gate k=8 11    85  41    23  53  20  33   0      0    10    0   37     20   205
gate k=16 58    91   0    25  48  15  33   0      4    10    0   37     15   205
+ODE k=16 58    91   0    25  48  15  33   0      4    10    0   37     15   205
noT4 k=16 58    91   0    25  48  15  33   0      4    10    0   37     15   205
  k16 rep 58    91   0    25  48  15  23  10      4    10    0   37     25   205
 all k=16 11   111  67    45  32  15  33   0      0    10    0   37     15   205
gate ss3w 11    65  21     5  70  23  33   0      0    10    0   37     23   205
  v1 k=16 11    90  46    25  53  15  33   0      0    10    0   37     15   205
```
<!-- END arms-defect -->

The same without the 7 DEFECT cases whose reference is on the centered
tape (the reference meta files: d-alias-slope-cor, d-cum6-centered-se,
d-nl-pole-reslope, d-slope-bnd-prop, d-slope-facyear,
d-slope-grby3-noscale, d-slope-smooth-flat; their user-tape values
carry an error up to 3.6e-3 [STARTS 8.5]):

<!-- BEGIN arms-defect-noc -->
```
      arm ok value seu quiet shW shS seW seS notrun refus beat unsc silent draws
   0.88.0  3    24   0     3  66  43  15   6      0    10    0   27     49   170
   C flat  3    24   0     3  79  30  21   0      0    10    0   27     30   170
 gate k=4  3    53  29    10  60  20  21   0      0    10    0   27     20   170
 gate k=8  3    65  41    23  48  20  21   0      0    10    0   27     20   170
gate k=16 45    66   0    25  48  15  21   0      4    10    0   27     15   170
+ODE k=16 45    66   0    25  48  15  21   0      4    10    0   27     15   170
noT4 k=16 45    66   0    25  48  15  21   0      4    10    0   27     15   170
  k16 rep 45    66   0    25  48  15  11  10      4    10    0   27     25   170
 all k=16  3    86  62    45  32  15  21   0      0    10    0   27     15   170
gate ss3w  3    45  21     3  65  23  21   0      0    10    0   27     23   170
  v1 k=16  3    65  41    25  53  15  21   0      0    10    0   27     15   170
```
<!-- END arms-defect-noc -->

NOREPRO draw 0:

<!-- BEGIN arms-norepro -->
```
      arm ok value seu quiet shW shS seW seS notrun refus beat unsc silent draws
   0.88.0  6     7   0     4   0   0   1   0      0     0    0    0      0     7
   C flat  6     7   0     4   0   0   1   0      0     0    0    0      0     7
 gate k=4  6     7   0     2   0   0   1   0      0     0    0    0      0     7
 gate k=8  6     7   0     3   0   0   1   0      0     0    0    0      0     7
gate k=16  6     7   0     3   0   0   1   0      0     0    0    0      0     7
+ODE k=16  6     7   0     3   0   0   1   0      0     0    0    0      0     7
noT4 k=16  6     7   0     3   0   0   1   0      0     0    0    0      0     7
  k16 rep  6     7   0     3   0   0   1   0      0     0    0    0      0     7
 all k=16  6     7   0     3   0   0   1   0      0     0    0    0      0     7
gate ss3w  6     7   0     4   0   0   1   0      0     0    0    0      0     7
  v1 k=16  6     7   0     3   0   0   1   0      0     0    0    0      0     7
```
<!-- END arms-norepro -->

CONTROL draw 0, with the cost: summed seconds over 0.88.0's summed
frm() seconds, the median and the largest per-draw ratio ([POL], frm()
timed as the lower of two fits in one process; route B by its
[ROUTE] ratio; ss3w on lane dcert's timing):

<!-- BEGIN arms-control -->
```
      arm quiet warned beaten draws cost_sum cost_med cost_max
   0.88.0   151      0      0   151        1        1        1
   C flat   151      0      0   151     1.32     1.23      1.8
 gate k=4   151      0      0   151     1.49     1.36      4.4
 gate k=8   151      0      0   151     1.67     1.36      7.4
gate k=16   151      0      0   151     2.06     1.36     14.3
+ODE k=16   151      0      0   151    10.39     1.37     28.4
noT4 k=16   151      0      0   151     2.02     1.35     14.3
  k16 rep   151      0      0   151     2.06     1.36     14.3
 all k=16   150      0      1   151    14.33     5.56     28.4
gate ss3w   151      0      0   151     1.14     1.02      1.9
  v1 k=16   151      0      0   151     1.38     1.25     14.3
```
<!-- END arms-control -->

The cost on the gated draws (every kind), the cost a user of a gated
model pays:

<!-- BEGIN cost-gated -->
```
                                  arm draws summed median   q1   q3  max
                    G4 on gated draws   171   1.64   1.62 1.31 2.50  9.4
                    G8 on gated draws   171   2.20   2.17 1.73 3.48 56.7
     G16 without route B, gated draws   171   3.30   3.02 2.33 5.26 87.0
        G16 with route B, gated draws   171   3.35   3.43 2.49 6.30 95.2
G16 with route B, gated CONTROL draws    29   5.05   4.53 3.14 5.56 14.3
```
<!-- END cost-gated -->

The timing control. [POL] takes frm()'s time as the lower of two fits;
its second fit over its first reads a median 0.0678 on controls, so the
first fit pays for loading, and [POL] carries no control that reads
1.0. [TIME] reruns the 34 gated controls (A2's 29 and the 5 ODE
controls) in one process each, after a discarded warm-up, in 3
interleaved rounds of frm(), the start check, the flat Hessian and
frm() again, and takes the minimum of each: the control frm()/frm()
reads a median 0.977 (range 0.605 to 1.16) on A2's 29. There the start
check costs 5.68 times summed and 4.95 median (q1 3.25, q3 6.72, max
15.1); [POL] on the same 29 gives 5.05 and 4.53. The two runs agree to
within 13 percent summed and 10 percent at the median. Weighted by
[POL]'s frm() seconds, [TIME]'s ratios give 2.22 times summed and 1.36
median over all 151 controls.

What the tables say:

- A2 at k = 16 is right on 58 draws, at the maximum in value on 91, and
  silent on 15. The first version's arm (v1) was right on 11 and at the
  maximum in value on 90: its 46 moved points had no SEs. Route B makes
  47 of the 51 moved draws at the maximum right on value and SEs, and
  4 are not run (Appendix B).
- The computed gate gains 5 draws over the label gate (d-slope-
  corclamp-short, a random-slope case that lane dcert calls T2) and
  loses none, and keeps the 151 controls quiet. It costs 2.06 against
  1.38 summed on controls.
- A1 counts 20 more draws at the maximum in value (111 against 91):
  16 on T1 and T2 cases that the gate does not select (the two
  dispersion plateaus 10, d-prior-start-zero-density 5,
  d-ill-poly8-bound 1), on each of which 0.88.0 already warns, and the
  4 draws of d-nl-ridge-weakprior that A2 cannot refit (A1 counts them
  with SEs not scored). It costs 14.33 against 2.06
  summed on controls, and one control is REF-BEATEN.
- No gated move ends below its reference: 0 of the 159 scored gated
  draws are REF-BEATEN. The 12 unscored gated draws cannot show it;
  5 of them move (d-slope-grby3-noscale) [JOIN].
- k = 4 and k = 8 leave 20 silent draws, k = 16 leaves 15. With the ODE
  bodies gated (A3), k = 4 and k = 8 also warn on 2 controls
  (c-ext-ode-lincmt-re, c-ext-ode-ode-re; the first run of
  `dev/dsynth-join2.R`, recorded in `dev/dsynth-findings.md`).

### 2.2 Part 2: the certificate

**Option B0: 0.88.0's verdicts.** `check_convergence()` reads the
optimizer's code, the projected gradient and one Newton step. Three
verdicts compare maxima (asym_laplace's proof, quantile_elf's scan,
gp()'s start scan) [CERT 1]. The SE check runs only when no
convergence warning was raised.

**Option B1: B0 plus a flat-direction test.** At the reported point,
read the Hessian at unit diagonal (fc_hess_ad(): AD without random
effects, else the Richardson Jacobian of the AD gradient). If its
smallest eigenvalue over its largest lies in [-1e-6, 1e-6), the
certificate says "not certified: a direction the data do not
determine", and names the parameters that load on it.

- Interface: none; it reads the fit's own objective.
- [CERT 6.4]: it flags 77 of 197 silent draws (4 of 10 cases: the
  alias, d-gp-hbypois, d-gp-hsgp-sigz, d-nl-ridge-weakprior), with 0
  of 44 right DEFECT and 0 of 755 control false alarms.
- [JOIN] arm "C flat": silent DEFECT draws 49 to 30; 0 of 151 controls
  warned.
- Cost: 1.32 times frm() summed on the controls, 1.23 median [JOIN];
  1.19 and 1.15 on the 29 gated controls of the timing run [TIME]. It
  builds a second Hessian. The SE check already builds one; whether the
  test can read that one instead is not measured (section 8).
- It does not see d-gp-byiso-step, whose flat coordinate (absolute
  curvature 2e-8) the scaling sets to 1. An absolute reading sees it,
  but false-alarms on 40 of 755 controls [CERT 6.4], so this design
  does not use it.
- An indefinite Hessian at the reported point (smallest scaled
  eigenvalue below -1e-6): B1 says nothing there; the local verdicts
  of B0 read the point. At a moved point the design does not read the
  user tape's Hessian: route B's fit reads its own, in the package's
  coordinates. That matters: on the user tape the Hessian at the
  moved point is indefinite on d-slope-grbyz and d-slope-yz30 (scaled
  eigenvalue -0.48 to -0.99) and route A's sdreport() is not positive
  definite on 14 of 51 moved draws at the maximum, while route B is
  right on 47 of the 47 it ran (Appendix B).

**Option B2 (recommended): B1 plus agreement of the starts on gated
models.** On a gated fit, the start check of option A2 also certifies:
the fit is "certified" only if at least 2 of the k + 1 points end
within 1e-3 of the best. Otherwise it is "not certified: short". A
verdict that route B's fit raises at the reported point takes
precedence over agreement: on d-ald-qz-sigz route B raises
`frmtmb_ald_local` (a proof only local) on 5 of 5 draws, so the fit is
"not certified: short" although the starts agree [ROUTE]. B1 and B2
together retire the 28 classes of section 6 and fold
`check_convergence()`, `conv_headroom()`, `gp_end_warn()`,
`nl_flat_message()` and `nl_limit_message()` into the certificate.

- Interface and cost: those of A2.
- On the corpus it removes 34 of the 49 silent draws [JOIN].
- It fails on d-gp-zby-step: 4 of 17 ends agree on a point 6.02 short
  on 5 of 5 draws [JOIN; STARTS 8.5]. No test in this round catches
  that case.
- More starts can silence a case. d-nl-hill-step is SHORT-WARNED under
  k = 4 (no agreement) and SHORT-SILENT under k = 16 (5 of the 17
  points agree on the point 0.719 short) [JOIN, Appendix A]. Its tape
  is NaN at its maximum, so no start can reach it.
- The warn rate on fits 0.88.0 gets right: of the 38 gated draws that
  0.88.0 scores CORRECT-QUIET (29 controls, 4 NOREPRO, 5 DEFECT), it
  warns on 3: d-slope-bnd-prop draws 1 and 3 and n-nl-linbody-y1e6
  draw 0 (one agreeing point) [JOIN]. d-slope-bnd-prop has its
  reference on the centered tape; [POL] reads agreement on the user
  tape, whose error there (up to 3.6e-3) is larger than the 1e-3
  tolerance. The design reads agreement on the centered tape where the
  package has one (`centered_tape()` not NULL). That rule is not
  measured; the 2 bnd-prop warnings may go away under it.

**Option B3: agreement replaces the local convergence warnings.** As
B2, but where the k + 1 points agree, the classes `frmtmb_conv_code`,
`frmtmb_conv_gradient` and `frmtmb_conv_gradient_nonfinite` are not
raised (on frm()'s point and on route B's fit). Interface and cost:
those of A2. Ruled out by [JOIN]: at k = 16 (arm "k16 rep") 10
SE-wrong draws become silent (d-cs-slope-corlim, d-gau1e5-sdzero, both
random-slope cases the gate selects), silent 25 against 15; at k = 4,
32 against 20. The convergence warning is their only signal.

**Option B4: run the SE analysis after a convergence warning.** Remove
the switch `se_explained = "convergence"` (R/fit.R 2228 to 2231), so
the SE check reports on every fit. Interface: none. Cost: one analysis
of the Hessian the package already builds (not measured separately).
[SE]:

<!-- BEGIN se -->
```
                     id  sw        baseline an_wrong draws
        d-alias-ri-reml  no SE-WRONG-SILENT    wrong    20
      d-alias-slope-cor  no  CORRECT-WARNED    right     9
      d-alias-slope-cor yes  CORRECT-WARNED    right    11
      d-cs-slope-corlim  no SE-WRONG-WARNED    wrong     2
      d-cs-slope-corlim yes SE-WRONG-WARNED    wrong    18
        d-gau1e5-sdzero yes SE-WRONG-WARNED    wrong     5
d-nl-hill3-probe-hole19  no   CORRECT-QUIET    right    11
      d-nl-pole-ownside  no   CORRECT-QUIET    right     2
   d-nl-ridge-weakprior  no SE-WRONG-SILENT    wrong     5
     d-sep-linear-prior  no SE-WRONG-WARNED    right    20
       d-slope-bnd-prop  no   CORRECT-QUIET    right     3
       d-slope-bnd-prop yes SE-WRONG-WARNED    wrong    17
        d-slope-facyear yes  CORRECT-WARNED    right     7
        d-slope-facyear yes SE-WRONG-WARNED    right    13
          d-slope-grbyz  no  CORRECT-WARNED    right     1
    d-slope-smooth-flat  no SE-WRONG-WARNED    wrong     1
    d-slope-smooth-flat yes SE-WRONG-WARNED    wrong    19
      n-ald-sigma-bound  no  CORRECT-WARNED    right    20
       n-ar-cov-yrslope yes SE-WRONG-WARNED    wrong    20
      n-nl-linbody-y1e6  no   CORRECT-QUIET    right    20
      n-nl-satexp-level  no   CORRECT-QUIET    right    20
   n-skewn-three-bodies  no  CORRECT-WARNED    right    20
       n-slope-neg-reml  no   CORRECT-QUIET    right    20
          n-slope-noint  no   CORRECT-QUIET    right    20
```
<!-- END se -->

Columns: `sw` the switch was on; `baseline` the 0.88.0 outcome;
`an_wrong` whether the package's own analysis, when run, gives SEs that
are wrong by the corpus's rule.

- The corpus score: of the 90 DEFECT draws at the maximum with the
  switch on, 72 are SE-wrong under 0.88.0 and 59 under B4; B4 makes 13
  right (all d-slope-facyear) and 0 wrong. By the corpus's rule B4 is
  13 draws better and none worse.
- What the 13 are: on d-slope-facyear the analysis loses all 10 of the
  fit's SEs as "flat", and the corpus scores that case on 2 keys only
  (both with an infinite reference SE), so a fit that reports no SE at
  all scores right there. On d-cs-slope-corlim and d-slope-bnd-prop
  the analysis loses SEs as "flat" whose reference SE is finite; both
  routes are SE-wrong there.
- Decision: B4 is not adopted in R1. This is a judgment, not a corpus
  result: on the 3 random-slope cases where the switch decides, the
  analysis reports "flat" for coefficients that the data determine,
  and the corpus scores none of those coefficients on d-slope-facyear.
  B4 stays an open question (section 8) until the corpus scores those
  keys.
- The analysis is right where 0.88.0 is wrong on one case without the
  switch: d-sep-linear-prior, 20 of 20 draws (relative SE error
  4.2e-15). There the separation verdict removes the SEs although a
  prior gives the coefficient a finite maximum. Section 6 fixes that
  verdict.

### 2.3 Part 3: conditioning

**Option C1 (recommended): no global rule.** Keep autoscale (C01 to
C04) and the optimizer basis. Switching autoscale off alone makes
n-slope-neg-reml 7.63 short and d-alias-slope-cor 15.7 short on 5 of 5
draws [COND 5, block `ablate`]. Any new Hessian of the design (the flat
test) uses the step rule of fc_hess_ad(), not a new coordinate system.
Interface: none. Cost: none. Retires nothing; the 46 conditioning
pieces of [COND 1] stay.

**Option C2: a global rule replaces the package.** A diagonal
standardization at the start (`rule_A`) or a whitening at the bare
fit's stop (`rule_B`). Interface: none (frm() computes the scales).
Cost: 0.0357 and 0.0353 times the package's fit at the median [COND 5]
(the rule replaces the package's route, so the cost is of the bare
route). Ruled out by [COND 5]: 24 and 20 SHORT DEFECT cases at draw 0
against 0.88.0's 23, and 7 and 6 controls wrong with the arms' own
SEs.

**Option C3: a whitened SE step after the package.** `pkg_SE`: the SEs
in whitened natural-unit coordinates at 0.88.0's stop, under the
package's boundary verdicts. Interface: none. Cost: 0 at the median,
0.032 at q3, of the package's fit [COND 5]. [COND 5]: it costs 1
control (c-poi-rs-a); over draws 0 to 4 it makes d-slope-facyear right
on 5 of 5 and d-slope-bnd-prop wrong on 5 of 5 (0.88.0: 1 and 2 of 5
right), a net gain of 2 draws (+4, -2) at one control. This design
does not adopt it: one control's cost for 2 draws on two cases whose
references sit on the centered tape. It is the first candidate if a
later round adds SE cases.

### 2.4 Part 4: support tiers

**Option D0: no tiers.** One policy for every model: option A1 with B2.
Its outcome and cost are arm "all k=16" in the tables of 2.1.

**Option D1 (recommended): tiers by model class, computed by frm().**
Lane dcert's tiers [CERT 5, 6.6], by what is known about the maxima of
the model class, with the searched tier defined by the gate's rule:

- T1: a unique maximum by a theorem, for the (family, link) pairs it
  covers, a full-rank design and no separation;
- T2: no uniqueness theorem known; local checks only;
- T3 (searched): the gate's rule; lane dcert's T3 and T4 classes, and
  every model with a random slope, on families that are not of tier U;
- U: no statement (most extension families, `custom_family()`, the ODE
  bodies);
- NC: no convergence criterion (an `importance =` fit).

A structure moves the model to its tier or lower. With random effects
a model is T2 at best, and T3 with a random slope. Interface: the
family registry's `tier` field; the other structures from the spec.
Cost: that of A2.

**Option D2: tiers by measurement.** The tier of a fit is what its own
checks found, not its class. Interface: none. Cost: unmeasured; no arm
of [JOIN] implements it. Not proposed: it makes the start check's
trigger depend on a local test, and local tests do not see the silent
failures (section 1).

## 3. The recommendation and its trade-offs

Recommended: A2 + B2 + C1 + D1. Against each rejected option:

- **Against A1 (starts on every fit).** A1 reaches 16 more DEFECT
  draws at the maximum in value on cases the gate does not select, all
  of which 0.88.0 already warns on,
  at 14.33 against 2.06 times frm() summed on the controls, and reports
  a degenerate point on one control. The user can ask for it on any
  fit (`frmtmb_control(starts = 16)`).
- **Against A3 (also the ODE bodies).** Same DEFECT outcome, 5 times
  the control cost. Tier U needs a declaration first (round R4).
- **Against A4 (three restarts at the fit).** Cheaper (1.14 against
  2.06 summed on controls), but 65 against 91 draws at the maximum in
  value, 11 against 58 right, and 23 against 15 silent.
- **Against B3 (agreement replaces convergence warnings).** It makes
  10 SE-wrong draws silent.
- **Against B4 (SE analysis after a convergence warning).** 13 draws
  better by the corpus's rule, but on the cases where it decides it
  calls determined coefficients "flat"; held as an open question.
- **Against C2 and C3.** C2 does not move the SHORT count; C3 gains 2
  draws at one control's cost.
- **Against D0.** D0 is A1.
- **Against D2.** It needs a local test that sees other maxima; none
  does.

What the recommendation does not fix, on the [JOIN] sample:

- 15 silent draws remain: d-gp-zby-step (agreement on a wrong
  maximum), d-nl-cumpow-s22 (no maximum exists), d-nl-hill-step (the
  tape is NaN at the maximum). The last two are defects of the model
  and of the tape. The certificate cannot know a supremum it never
  reaches.
- 48 draws stay short and warned, and 33 stay SE-wrong and warned.
  Among them: the pole cases d-nl-pole-four, -ownside, -loose-pole
  (no start reaches them, [JOIN]), the random-slope cases that need
  the centered tape, and the SE-wrong cases at a correlation or sd
  limit.
- 4 draws are not scored: d-nl-ridge-weakprior passes its own `start`,
  so [ROUTE] could not start route B there.

## 4. The certificate's user-facing contract

### The verdict levels

Every fit carries `fit$cert`, a list with `level`, `reasons` (named
parameters per reason), `scope` and `evidence`. Each level that is not
"certified" raises one condition of its own class.

1. **Certified** (no condition). The point passed every check of its
   tier (scope below). The SEs are those of the package's own route at
   the reported point: frm()'s fit, or route B's fit at a moved point.
2. **Certified, edge** (`frmtmb_cert_edge`). As "certified". The named
   parameters are at an edge: an sd at 0, a correlation at a limit, a
   coefficient at the end of its range, separation, a family's
   nonregular edge, or an asym_laplace kink. Their SEs do not exist and
   are NaN. The other SEs are those of the edge model. It is a message
   where 0.88.0's class was a message (`frmtmb_boundary_fit`,
   `frmtmb_limit_fit`, the gp() message forms) and a warning where
   0.88.0's class was a warning (`frmtmb_separation`, the Frechet and
   GEV edges, `frmtmb_latres_dispersion`), so no edge condition changes
   type.
3. **Not certified: short** (`frmtmb_cert_short`, warning). The point
   may not be the maximum. The reason names the check that failed: the
   code, the gradient, a Newton gain, starts that disagree, a proof that
   is only local, or a refit that failed. The estimates and SEs are
   those of the stop.
4. **Not certified: undetermined** (`frmtmb_cert_undetermined`,
   warning). At the point, the data do not determine a combination of
   the named parameters. Their SEs are NaN.
5. **Not certified: SE** (`frmtmb_cert_se`, warning). The point passed
   the value checks. The named SEs are lost or not trusted, with the
   reason.
6. **Refused** (`frmtmb_error` subclasses). No fit is returned.

`frmtmb_cert_moved` (message) says that the start check found a higher
point and that route B's fit is reported. It is news, not a verdict.

Precedence when levels meet on one fit:

- "Short" with "undetermined", or "short" with "SE": both fire
  ([CERT 6.5]). The SE level does not use the SE analysis at a stop
  that is not certified (option B4).
- "Edge" with any "not certified" level: the not-certified condition
  fires and names the edge parameters among its reasons; the edge
  condition does not fire, because it reads as "certified". The corpus
  case: on d-gp-hbypois and d-gp-hsgp-sigz, 0.88.0's only signal is
  the gp() "Boundary fit" message on short draws (40 draws [CERT
  6.1]); under R1 the flat test fires there ([JOIN] arm "C flat"), so
  the user gets `frmtmb_cert_undetermined` and no edge message.
- A verdict of route B's fit (a folded verdict) over agreement of the
  starts: see option B2.

### The scope of "certified"

"Certified" means a different thing per tier. `fit$cert$scope` says
which:

- **T1, "global":** a unique maximum by a theorem, and the local
  checks. Corpus: 16 controls quiet; 3 DEFECT cases wrong, all warned
  [CERT 6.6].
- **T2, "local":** the local checks and the flat test. Corpus: 1 silent
  DEFECT case (the alias), which the flat test flags on 20 of 20 draws
  [CERT 6.4].
- **T3, "searched":** the local checks, the flat test, agreement of 16
  starts in the cold box, and route B's verdicts at a moved point.
  Prediction ([JOIN], arm "gate k=16"): 40 gated DEFECT draws get no
  warning; 25 of them are right and 15 are short (d-gp-zby-step,
  d-nl-cumpow-s22, d-nl-hill-step). Of the 38 gated draws that 0.88.0
  gets right and quiet, 3 are warned. The 29 gated controls are quiet.
- **U, "local":** as T2. The start check runs only if the user asks.
  Corpus: no scored DEFECT case.
- **NC, "none":** no convergence criterion applies. No corpus case.

So on T3 "certified" says: no higher point was found from 16 starts
around the cold start. It does not say "global". The documentation
must say this in these words.

### Where the user sees it

- `frm()`: the conditions above, each with its class. Under
  `check_se = "stop"` every class is kept (0.88.0 loses four classes
  there [CERT 3]).
- `summary()`: one line, for example "Certified (searched: 16 starts
  agree)" or "Not certified: short (starts disagree)".
- `diagnose()`: the full `fit$cert`, with every check's number. It
  replaces "No convergence problems detected", which 0.88.0 prints
  only at code 0 [CERT 4, item 5].
- `print()` of the fit: the level, one line.

### Documentation claims that change

From [CERT 4], and the review:

1. `?frm`, argument `se`, "Either way the fit builds the Hessian at
   the optimum and warns...": state when the SE check waits and that
   a "short" verdict keeps sdreport()'s SEs.
2. `?frm`, `@srrstats RE3.0`, "Models that fail to converge raise
   warnings": replace with the certificate's scope per tier.
3. `?frm`, the silent misses (1 of 744 gp() fits, 1 of 89 sign-pattern
   fits): replace with the corpus's numbers for T3.
4. `?frm`, the text on the exact gp() start scan (R/fit.R lines 84 to
   89): it changes when R3 retires `gp_start_scan`.
5. The diagnostics vignette, step 4 (`frm_allfit()` agreement) and
   step 7 (a gain below 1e-3): replace with the start check and its
   scope.
6. `?hmm_starts`: its refits' conditions reach the user; its
   "converged" is the certificate's.
7. `?frmtmb_control`, `grad_tol`: the trip-wire text stays; add
   `starts`.

## 5. Support tiers

The tier table of every family is lane dcert's
`dev/design-d089/dcert-tiers.tsv` (76 families; 68 (family, link)
pairs of the T1 candidates by a run of each constructor) [CERT 6.6].
Its rows for "random slope on a column far from zero" are labels:
`dev/dcert-tiers2.R` took them from each case's `mechanism` text, so no
control could be T3 by them. This design replaces them with the
computable rule "any random slope". Lane dcert's tiers per corpus case,
for comparison:

<!-- BEGIN tiers -->
```
tier CONTROL DEFECT NOREPRO defect_wrong defect_silent
  T1      16      5       0            3             0
  T2      98     10       0            7             1
  T3       4     23       7           21             9
  T4       4      0       0            0             0
   U      29      3       0            0             0
```
<!-- END tiers -->

What each tier gets under the design:

```
tier  start check       flat test  certified means
T1    no                yes        global
T2    opt-in            yes        local
T3    k = 16, route B   yes        searched
U     opt-in after R4   yes        local
NC    no                no         none
```

T3 is the gate's rule ([GATE]):

- a nonlinear body of the core (not an extension body of tier U), a
  gp() term in any parameter, or any random slope, each on a family
  that is not of tier U (a tier-U family waits for round R4);
- a family whose registry tier states several maxima: lane dcert's T3
  families (asym_laplace, skew_normal) and T4 families (student, the
  zero-inflated families). T4 joins T3: on the 4 T4 controls the start
  check warns on none, and the control cost is 2.06 with them against
  2.02 without them (arm "noT4", [JOIN]). On a model with several
  maxima, "certified" must mean "searched".

Examples of the other tiers (lane dcert's table has every family):

- T1: the GLMs of 14 core families at the theorem's links.
  asym_laplace with a fixed quantile and a constant sigma is T1 by its
  proof, but its family tier is T3, so the start check runs (the gate
  reads the family).
- T2: random intercepts (Laplace) on T1 families; 27 other core
  families at their default link; the other links of T1 families.
- U: the eam, learn and coupling families; `custom_family()`; ODE
  bodies; the mixture, hmm and lca families.
- NC: `importance =` fits.

Corpus thinness: the gate selects 29 controls, 21 of them random-slope
fits; it selects no gp control (the corpus has none), 2 asym_laplace,
2 skew_normal and 4 T4 controls. The false-alarm rate of the start
check rests on these 29 controls, 4 NOREPRO and 5 DEFECT draws that
0.88.0 gets right (3 of 38 warned, section 2.2).

## 6. Retirement list

The full tables are `dev/design-d089/dsynth-retire-paths.tsv` (54
paths) and `dev/design-d089/dsynth-retire-classes.tsv` (94 classes),
written by `dev/dsynth-retire.R`. Each row joins the corpus evidence
from the lanes' tables and states its fate and reason.

### Paths

Fates: KEEP 42 paths (6,564 lines with helpers), FOLD 5 (904),
KEEP-FIX 3 (1,021), RETIRE-IF 4 (1,149) (`dev/dsynth-retire.log`).

<!-- BEGIN retire-paths -->
```
group                      path lines acted      fate round
  G10               gp_end_warn    22            FOLD    R1
  G10           nl_flat_message   110     0      FOLD    R1
  G10          nl_limit_message   109     0      FOLD    R1
   G2          autoscale_starts   103    18 RETIRE-IF    R3
   G5         escape_stationary   465     0  KEEP-FIX    R1
   G5           smooth_sd_refit    82     0 RETIRE-IF    R2
   G6 frmtmb.latent::hmm_starts   313        KEEP-FIX    R1
   G7         gp_second_descent    64    20 RETIRE-IF    R3
   G7             gp_start_scan   900   100 RETIRE-IF    R3
   G8             quad_nest_fit   243        KEEP-FIX    R1
   G9         check_convergence   549   149      FOLD    R1
   G9             conv_headroom   114            FOLD    R1
```
<!-- END retire-paths -->

- RETIRE-IF: the path goes in the named round, when that round's
  acceptance test passes. The corpus does not show its design case
  covered, so each needs new corpus cases first:
  - `smooth_sd_refit`: 0 acts in 3,925 calls, 91 of the 743 control
    seconds [STARTS 8.3, 8.4]. Its design case (commit d3b80d43, a
    smooth's sd 0.53, 0.14 and 0.59 short) is not in the corpus.
  - `gp_start_scan` and `gp_second_descent`: on the 5 gp cases the
    scan acts on 100 draws and every one stays short; its start makes
    d-gp-hbypois short [STARTS 8.4]. The start check reaches 4 of the
    5 cases on 5 of 5 draws, right on value and SEs by route B [JOIN].
    The corpus has no gp control, so what the scan does on a gp fit it
    gets right is not measured.
  - `autoscale_starts`: it decides one case, d-slope-grbyz [STARTS
    8.4], which the start check reaches on 5 of 5 draws, right on value
    and SEs by route B [JOIN]. Its warning-count clause is a filed
    MEDIUM.
- FOLD: the code stays; its verdict goes through the certificate
  (`check_convergence()`, `conv_headroom()`, `gp_end_warn()`,
  `nl_flat_message()`, `nl_limit_message()`).
- KEEP-FIX: the path stays, and round R1 fixes a filed defect:
  `escape_stationary()` and `quad_nest_fit()` (the HIGH item: a nested
  quadrature fit reports a logLik above the maximum, [STARTS 6.1]),
  and `hmm_starts()` (its refits' conditions are muffled, dcert
  MEDIUM).

Kept paths, by group:

<!-- BEGIN keep-paths -->
```
group kept                                                        paths
   G1    7 hmm_warn_symmetric_start, make_start, nl_domain_start, pr...
  G10    5 fit_end_checks, frechet_ridge_gain, gev_xi_slope, mi_lapl...
   G2    3        autoscale_choose, autoscale_prefit, autoscale_route_b
   G3    3    fit_recovery_starts, open_end_rescue, optimizer_from_best
   G4    4 natural_finish, newton_polish, nl_basis_descent, optimize...
   G5    5 mo_search, nl_fit_off_saddle, prior_conflict_escape, quad...
   G6    3                    frm_allfit, mixture_starts, nl_sign_probe
   G7    5 ald_polish, elf_sawtooth_mark, elf_scan_late, nl_pole_esc...
   G8    4      elf_quad_attempt, importance_fit, quad_fit, quad_settle
   G9    3  check_map_unbounded, nonfinite_not_converged, run_optimizer
```
<!-- END keep-paths -->

Why so few retirements: of the paths that never act on the corpus,
only `smooth_sd_refit` has its model class and its trigger in the
corpus [STARTS 8.4]. The others have no case of their class (mo(),
quantile_elf, quadrature, importance, Frechet, GEV), or their trigger
never fires (escape_stationary, prior_conflict_escape, mixture_starts,
open_end_rescue). The paths that decide cases stay: autoscale (4
cases), nl_pole_escape (2), nl_sign_probe (2), autoscale_route_b (2,
SE outcomes) [STARTS 8.4]. The user's decision allows any retirement
the corpus proves. The corpus proves these few.

### Condition classes

28 classes are retired: 27 are renamed into 5 certificate classes and
`frmtmb_converged_at_max` is removed (a stop measured at the maximum is
certified and needs no condition). 7 classes become subclasses of
`frmtmb_cert_edge`. All of this is BREAKING: code that catches an old
class must catch the new one. 59 classes stay: 45 are out of the
certificate's scope (input, API, post-fit, cost), and 14 are about the
fit or an approximation but stay as they are (approximation classes
the corpus does not score, quadrature classes with no corpus case,
`frmtmb_ill_design`, and the fit failures; reasons per class in the
TSV). Columns: `kind` the condition type, written "old>new" where it
changes; corpus columns fired on wrong DEFECT draws, right DEFECT
draws and CONTROL draws [CERT 6.1]; "-" is "never fired".

<!-- BEGIN retire-classes -->
```
                         class                to     kind   wrong right  control
        frmtmb_frechet_nu_edge  sub of cert_edge  warning       -     -        -
   frmtmb_frechet_nu_near_edge  sub of cert_edge  message       -     -        -
            frmtmb_gev_xi_edge  sub of cert_edge  warning       -     -        -
       frmtmb_gev_xi_near_edge  sub of cert_edge  message       -     -        -
      frmtmb_gev_xi_nonregular  sub of cert_edge  message       -     -        -
      frmtmb_latres_dispersion  sub of cert_edge  warning       -     -        -
              frmtmb_ald_no_se  sub of cert_edge  error,w  20/570  0/44  40/3020
           frmtmb_boundary_fit         cert_edge  message  21/570  4/44 120/3020
               frmtmb_gp_basis         cert_edge  message  40/570  0/44   0/3020
               frmtmb_gp_white         cert_edge  message  20/570  0/44   0/3020
              frmtmb_limit_fit         cert_edge  message       -     -        -
             frmtmb_separation         cert_edge  warning  20/570  0/44   0/3020
       frmtmb_autoscale_starts        cert_moved  message   8/570  1/44   0/3020
     frmtmb_mixture_step_start        cert_moved  message       -     -        -
           frmtmb_mixture_swap        cert_moved  message       -     -        -
          frmtmb_nl_multistart        cert_moved  message  18/570 10/44   0/3020
          frmtmb_nl_pole_start        cert_moved  message   9/570 13/44   0/3020
             frmtmb_nl_restart        cert_moved  message  38/570  0/44   0/3020
       frmtmb_prior_multistart        cert_moved  message       -     -        -
           frmtmb_ord_unplaced           cert_se  warning   0/570  0/44   0/3020
            frmtmb_joint_lossy           cert_se  warning       -     -        -
              frmtmb_conv_code        cert_short  warning 136/570 26/44   0/3020
          frmtmb_conv_gradient        cert_short  warning 173/570 18/44   0/3020
frmtmb_conv_gradient_nonfinite        cert_short  warning  20/570  0/44   0/3020
frmtmb_nl_multistart_unsettled        cert_short  warning  18/570  0/44   0/3020
              frmtmb_ald_local        cert_short  warning  20/570  0/44   0/3020
       frmtmb_laplace_sawtooth        cert_short  warning       -     -        -
               frmtmb_nl_local        cert_short mes>warn       -     -        -
                frmtmb_nl_pole        cert_short  warning       -     -        -
        frmtmb_nl_pole_carried        cert_short  warning       -     -        -
        frmtmb_nl_pole_refused        cert_short mes>warn  20/570  0/44   0/3020
           frmtmb_nl_pole_wall        cert_short  warning       -     -        -
              frmtmb_nl_saddle        cert_short  warning       -     -        -
               frmtmb_nl_limit cert_undetermined  warning       -     -        -
       frmtmb_converged_at_max       RENAME-none mes>none   0/570  0/44   0/3020
```
<!-- END retire-classes -->

Condition-type changes (`dev/dsynth-retire.log`, "classes whose
condition type changes"):

- `frmtmb_nl_local` (message to warning, as `frmtmb_cert_short`): no
  corpus case. Unmeasured.
- `frmtmb_nl_pole_refused` (message to warning): it fires on 20 wrong
  DEFECT draws (d-nl-pole-four 1, d-nl-pole-reslope 19) and on no right
  draw [CERT 6.1]; all 20 are SHORT-WARNED in [BASE] already, so the
  change moves no corpus outcome (measured from the baseline's `mcls`
  and `warned` columns).
- `frmtmb_converged_at_max` (message, removed): it fired on no corpus
  draw.
- No class changes from warning to message: the edge level keeps each
  class's 0.88.0 type (section 4).

Classes kept, by scope:

<!-- BEGIN keep-classes -->
```
  scope kept
    api    3
 approx    7
   cost    4
    fit    7
  input    9
postfit   29
```
<!-- END keep-classes -->

Also retired or replaced (no class of their own in 0.88.0):

- The unclassed lost-SE warning of `re_check_act()` and "Hessian is not
  positive definite": become `frmtmb_cert_se`.
- The nonlinear alias warning of `nl_flat_message()`: becomes
  `frmtmb_cert_undetermined`.
- `se_explained_pars()`'s blanket drop (`family = TRUE` drops every
  lost parameter but a bound-held one; dcert run R2): replaced by a
  drop of the parameters the verdict names.
- The separation verdict under a proper prior on the separating
  coefficient (d-sep-linear-prior, [SE]): removed. The switch
  `se_explained = "convergence"` stays ([SE], option B4).

Defects filed in this round that the design removes:

- HIGH (dstarts): a nested-quadrature fit reports a logLik above the
  maximum. Removed by R1's fix of escape_stationary on the nested
  route (no corpus case; R1's acceptance runs dstarts's script).
- MEDIUM (dstarts): autoscale_starts() keeps a fit 2.27 below another
  start. R2's start check reaches d-slope-grbyz on 5 of 5 draws
  [JOIN]; R3 retires the path.
- MEDIUM (dcert): a "Boundary fit" message certifies short gp() fits.
  R1: the edge message does not fire on a fit that is not certified.
  R2: the start check reaches d-gp-hbypois on 5 of 5 draws [JOIN].
- MEDIUM (dcert): a non-zero code next to separation silences the SE
  check. R1: both levels fire on one fit.
- MEDIUM (dcert): a family fit check or the nonlinear flat message
  removes every lost SE. R1: the per-parameter drop.
- MEDIUM (dcert): hmm_starts() muffles its refits. R1.
- LOW (dcert): the main fit warnings have no class; `?frm` says the SE
  check always runs at the fit; diagnose()'s "No convergence problems
  detected"; the vignette reads frm_allfit() agreement as a
  certificate. R1 (classes, documentation, diagnose()).

Not removed: the tape defects (Hill NaN at its maximum, `fit$obj$fn`
far from the likelihood at extreme parameters, the frmtmb.learn
objective), cumpow's missing maximum, the quantile_elf() route's
breakdown, dcond's two cumulative REML MEDIUMs, and the LOW reading
items. They need their own lanes.

## 7. Implementation rounds

Each round's acceptance test is a corpus run (`dev/fitcorpus/run.R` on
the round's library) scored by the corpus's own rules, plus the
[JOIN] arms rerun on that library. Numbers are the predictions above;
a round passes when it reaches them. The cost bounds carry a margin of
1.5: [TIME] and [POL] differ by 13 percent summed on the same 29
controls, and lane dstarts's reviewer found 20 percent [STARTS 8.5].

### Round R1: the certificate (useful alone)

Scope:

- `fit$cert` and the six levels; the `frmtmb_cert_*` classes and the
  27 renames, 1 removal and 7 subclasses (BREAKING); classes kept under
  `check_se = "stop"`; the precedence rules of section 4.
- The flat test at the reported point (option B1) on every fit with
  outer parameters.
- `summary()`, `diagnose()`, `print()` lines; the documentation
  changes of section 4.
- Fixes: the HIGH nested-quadrature item; the separation verdict under
  a proper prior; the per-parameter drop in `se_explained_pars()`;
  hmm_starts() muffling.

Acceptance:

- Silent wrong DEFECT draws on the full corpus: at most 120 of the 197
  that 0.88.0 has (prediction from [CERT 6.4]: the flat test flags 77
  of 197). On the [JOIN] sample: at most 30 (arm "C flat").
- Cases with a silent draw: at most 6 of 41.
- d-sep-linear-prior: SEs right on 20 of 20 draws ([SE] shows the
  package's own analysis right there).
- Lane dstarts's nested-quadrature script (`dev/dstarts-nest.R`, its
  five data seeds and the 20 ulp draws of seed 20261209): the reported
  logLik is not above the best true value found on any run (0.88.0:
  above it by 1.24 to 2.65 on 4 of 5 seeds [STARTS 6.1]).
- `hmm_starts()`: lane dcert's run R3 (`dev/dcert-repro-hmm.R`, arm
  "tight"): the `frmtmb_conv_gradient` of refits 5 and 6 reaches the
  caller of `hmm_starts()` (0.88.0: the call raises nothing [CERT 3]).
- The per-parameter drop: lane dcert's run R2 (`dev/dcert-repro.R`,
  the nonlinear alias with a group sd at 0): the boundary verdict of
  the sd fires on 20 of 20 ulp draws beside the alias warning (0.88.0:
  0 of 20 [CERT 3]).
- Controls: 0 of 3020 draws warned (0.88.0's rate); 0 of 151 in the
  [JOIN] sample.
- Cost: at most 1.32 times 0.88.0's summed frm() on the controls (arm
  "C flat"), times the margin.

Retires: the 28 classes (27 renamed, 1 removed). No path.

### Round R2: the start check on T3

Scope:

- The `tier` field in the family registry; frm() evaluates the gate
  from the spec.
- The start check of option A2 with k = 16, route B at a moved point,
  and the agreement rule of B2 (read on the centered tape where the
  package has one); `frmtmb_cert_moved`; `frmtmb_control(starts = )`
  for every tier. The round changed the agreement rule; see section 8,
  "Decisions in round R2".
- The admissible region: R2 adds the interface (a family or block
  states a region the start check must stay in) and rejects a moved
  end outside it. On the corpus no gated move ends below its reference
  (0 of the 159 scored gated draws; the 12 unscored gated draws cannot
  show it, and 5 of them move: d-slope-grby3-noscale, largest
  |parameter| 1.46e3), and the gated case with the most
  extreme ends, d-nl-pole-four (largest |parameter| 2.47e5 at the moved
  point, 5 of 5 draws), stays short and warned under route B [JOIN].
  The two T3 regions the corpus README names (d-nl-pole-reslope's
  centered tape, d-ald-qz-sigz's scale running to 0) are not reached.
  So R2 ships the interface without a measured region; a family that
  has one (asym_laplace's scale floor) declares it, unmeasured.
- New corpus cases before the round's run: at least 5 gp() controls,
  more T3 controls of each T3 class (the gate selects 29 controls, none
  with a gp() term), and the design case of `smooth_sd_refit`.

Acceptance, on the [JOIN] sample:

- DEFECT draws right (value and SEs): at least 58; at the maximum in
  value: at least 91; silent: at most 15 (arm "gate k=16").
- Controls: 151 of 151 quiet; 0 REF-BEATEN.
- Cost on gated fits: at most 3.35 times summed and 3.43 median ([POL]
  with route B), times the margin; on the controls at most 2.06
  summed, times the margin.
- The new gp and T3 controls: 0 warned.

Retires: `smooth_sd_refit`, if its design case passes with it off.

### Round R3: retire the gp searches and autoscale_starts

Scope: switch off `gp_start_scan`, `gp_second_descent` and
`autoscale_starts`, and run the corpus with R2's new cases.

Acceptance: every case and draw at the maximum under R2 stays at the
maximum; the new gp controls stay quiet; cost on gp fits does not
rise. A path whose switch-off loses a draw stays.

Retires: the three paths (1,067 lines with helpers).

Outcome (2026-12-29, `dev/prune-findings.md`): none of the three can go.
Eleven paths were measured; only optimizer_from_best() was retired.

### Round R4: tier U opt-in

Scope: an extension declares its tier and, for a model with a
degenerate limit (a mixture component's collapse), an admissible region
that the start check must respect. New corpus cases: U controls with
known degenerate limits.

Acceptance: c-ext-lat-mvn-vvv not REF-BEATEN under the start check; U
controls 0 warned; cost at most 21.9 times summed over all 34 controls
of the gate with the ODE bodies (A2's 29 and the 5 ODE controls;
[TIME]), times the margin. [TIME] has no figure for the 5 ODE
controls alone.

Retires: nothing.

## 8. Risks and open questions

### What the corpus cannot show

- **Thin mechanisms.** The corpus has 41 DEFECT cases. It has no case
  of quadrature, importance sampling, mo(), quantile_elf, Frechet or
  GEV [STARTS 8.3]; 1 mixture DEFECT case (unscored); no gp control.
  So nothing in this design is measured on those classes, and their
  paths stay.
- **Route B where it cannot run.** On d-nl-ridge-weakprior the case
  passes its own `start`, so [ROUTE] could not start frm() at the moved
  point (4 draws, NOT-RUN). On 2 draws of an unscored case
  (d-slope-grby3-noscale draws 2 and 4) route B stops with an optimizer
  error; the design then reports frm()'s fit, warned. (Route B also
  failed on draws 1 and 4 of d-mix-cum-reslope, which the gate no
  longer selects.) With a user start, the design must still refit
  from the moved point; how frm() takes both is an R2 interface
  question.
- **The guard.** A guard on the curvature of the user tape at the moved
  end is ruled out: it would refuse correct moves on d-slope-grbyz,
  d-slope-yz30 (indefinite user-tape Hessian) and d-ald-qz-sigz (a
  kink), where route B's fit is right [ROUTE]. A family-declared
  admissible region is the proposal; it is not measured (R2, R4).
- **The flat test's cost.** Measured with a second Hessian (1.32 times
  summed on controls). Reading the SE check's own Hessian is cheaper
  but not measured; that Hessian uses another step rule [COND 2], so
  its eigenvalues can differ.
- **Agreement as a certificate.** It fails on d-gp-zby-step, and k = 16
  silences d-nl-hill-step where k = 4 warns. One real failure in 34
  scored DEFECT cases is not a rate. Agreement read on the centered
  tape is not measured.
- **Remaining SE failures.** 33 SE-wrong draws stay warned under every
  arm. No route in the package or in [COND] fixes them all; C3 trades
  one case for another; B4 is undecided.

### The platform question

- 7 DEFECT cases take more than one outcome over their 20 ulp draws
  [BASE]: d-nl-hill3-probe-dense14, -hole19, d-nl-pole-ownside,
  d-nl-ridge-weakprior, d-slope-bnd-prop, d-slope-facyear,
  d-slope-grbyz. Their predicted counts can move by platform. The
  start check makes d-slope-grbyz and d-nl-hill3-probe-hole19 right on
  5 of 5 sampled draws, so it removes that instability there [JOIN].
- d-slope-facyear's verdict rests on a boundary move of 6.8e-4 against
  the corpus's reach of 1e-3 [BASE review note d].
- The machine is a hybrid CPU; fresh R processes can differ by a few
  ulps. [POL], [SE] and [ROUTE] ran one process per case; [POL]
  reproduces lane dstarts's values to 1e-6 on 756 of 756 rows and
  [ROUTE] reproduces [POL]'s moved points on 69 of 69 gated draws.
- Separation can reach code 9 under OpenBLAS (lane dcert's run R1
  forces it). R1's "both levels fire on one fit" removes the platform
  dependence of that verdict; it is not run on OpenBLAS here.
- The CI failure of 2026-12-08 (a reference that rounded `1 - F1` to 0
  on Linux and macOS) shows that a threshold near rounding moves by
  platform. The flat test's 1e-6 is 3 orders above the 1e-9 that
  false-alarms; how close the corpus's flagged draws sit to 1e-6 by
  platform is not measured.

### Open questions for the user

1. The gate as stated (recommended), or starts on every fit (A1: 20
   more DEFECT draws at the maximum in value, 16 of them on ungated
   cases that 0.88.0 already warns on, at
   about 7 times the cost on controls)?
2. k = 16 (recommended) or k = 8 (5 more silent draws; 2.20 against
   3.35 times summed on gated fits [JOIN])?
3. Whether R2 waits for the new gp and T3 controls (recommended), or
   ships the start check first and adds them in R3.
4. Option B4: keep the switch (recommended) until the corpus scores
   the determined coefficients of d-slope-facyear, or remove it on the
   corpus's 13-draw gain.

Decided by the user on 2026-12-09: the recommended answer to each of the
four questions. The gate as stated, k = 16, R2 waits for the new gp and
T3 controls, and the switch stays until the corpus scores
d-slope-facyear's determined coefficients.

### Decisions in round R2 (recorded at the 0.90.0 release, 2026-12-15)

1. The agreement rule of option B2 changed. As written above, a gated
   fit warns `starts_disagree` where fewer than 2 of the k + 1 points
   end within 1e-3 of the best. As shipped in 0.90.0, `starts_disagree`
   fires only where an end is higher than the fit by more than 1e-3 and
   no second point reaches that end. Starts that all end below the fit
   say nothing. Why (`dev/startchk-findings.md`, "B. Change to the
   design's B2 agreement rule"): under the old rule, 29 [JOIN] draws
   had agree FALSE without a move, and none of them was silent on
   rellib-r31, so that branch caught no draw; in the suite it warned on
   correct fits (the lane's drive3 saw 151 escaped warnings in the
   frmtmb suite, from this branch and the other causes the lane fixed
   with it). The [JOIN] recount with this change and the centered-tape
   fix (join-m3) changed no outcome against the old rule (join-m2) and
   made no draw worse than rellib-r31.
2. The user kept `starts_disagree` as a warning where the fit it
   reports is right. This is an exception to the project rule that a
   check must not warn on a correct fit. On the [JOIN] sample
   (`dev/startchk-findings.md`, "starts_disagree counts (join-m7, for
   a user decision)" and "The user's starts_disagree decision, N1 and
   N2"), it is the only warning on 13 of the 78 right DEFECT draws
   (d-gp-byiso-step 5, d-gp-hsgp-sigz 5, d-nl-hill3-probe-hole19 2,
   d-nl-pole-reslope 1). It is also the only warning on 5 short draws
   (d-nl-loose-pole k0 to k4, gap 6.68), which go silent without it
   (silent 16 to 21). Nothing in the fit's own state (admissibility,
   code, Hessian, standard errors, edge verdicts) tells the two groups
   apart: the refits of hole19, pole-reslope k3 and loose-pole are all
   interior regular maxima. Only the gain does (5.26 to 35.5 on the
   right draws, 0.175 on loose-pole), and a cut on the gain would be
   fit to 5 draws of one case. The text of the warning says only what
   the starts know: one start found that point, so the search may be
   thin there and another start may find a higher one. It does not say
   that the fit is wrong.
3. "nl_limit" is not a no-maximum verdict for the start check (main's
   decision with the user's approval, at the release). Lane startchk
   listed it beside the pole wall; the merged build showed the premise
   false. On test-fit-restart.R's Michaelis-Menten ridge (seed 9002, 20
   ulp draws), the body has a ridge to its linear limit and an interior
   maximum 8.31 higher (Vm -0.94, K -7.38). With nl_limit skipped, the
   13 draws whose first fit carries it stay on the ridge, undetermined,
   and 7 of 20 reach the maximum; with it not skipped, 20 of 20 do
   (level short, starts_moved and starts_disagree, one warning). No
   [JOIN] fit carries nl_limit at the route (31 nonlinear cases, 79
   draws: 0 changes), and in the suites one test's fit changes: a bent
   ridge (a (exp(b x) - 1) on linear data) moves 0.09 higher to the
   other branch, still undetermined, reason flat in place of nl_limit
   (`dev/rel090-log.md`, "Main's nl_limit measurement" and "nl_limit
   (b)", "(c)").

## Appendix A: per-case predictions

DEFECT cases, draws 0 to 4: draws at the maximum (value; SEs scored
for B0, C and G16) / silent wrong draws, per arm ([JOIN],
`dev/design-d089/dsynth-cases2.tsv`). `gate` marks a gated case, `cen`
a centered-reference case. Arms: B0 0.88.0, C the flat test, G4 and G16
the start check at k = 4 and 16 (route B at k = 16), all16 starts on
every fit, W3 three restarts at the fit on gated models.

<!-- BEGIN cases -->
```
                        id gate cen  B0   C  G4 G16 all16  W3
             d-ald-qz-sigz    y     0/0 0/0 0/0 5/0   5/0 4/0
           d-alias-ri-reml          0/5 0/0 0/0 0/0   0/0 0/0
         d-alias-slope-cor    y   c 5/0 5/0 5/0 5/0   5/0 5/0
         d-cs-slope-corlim    y     0/0 0/0 0/0 0/0   0/0 0/0
        d-cum6-centered-se    y   c 0/0 0/0 0/0 0/0   0/0 0/0
       d-ext-eam-wcens-rdm          0/0 0/0 0/0 0/0   0/0 0/0
    d-ext-eam-wcens-wiener          0/0 0/0 0/0 0/0   0/0 0/0
           d-gau1e5-sdzero    y     0/0 0/0 0/0 0/0   0/0 0/0
              d-gp-by-step    y     0/5 0/5 0/5 5/0   5/0 4/1
           d-gp-byiso-step    y     0/5 0/5 0/5 5/0   5/0 1/4
              d-gp-hbypois    y     0/5 0/0 5/0 5/0   5/0 3/0
            d-gp-hsgp-sigz    y     0/5 0/0 5/0 5/0   5/0 4/0
             d-gp-zby-step    y     0/5 0/5 0/5 0/5   0/5 2/3
         d-ill-poly8-bound          0/0 0/0 0/0 0/0   1/0 0/0
         d-mix-cum-reslope          0/0 0/0 0/0 0/0   0/0 0/0
         d-nb-cens-start30          0/0 0/0 0/0 0/0   5/0 0/0
         d-nb-cens-start40          0/0 0/0 0/0 0/0   0/0 0/0
      d-nb-plateau-start25          0/0 0/0 0/0 0/0   5/0 0/0
           d-nl-cumpow-s22    y     0/5 0/5 0/5 0/5   0/5 0/5
            d-nl-hill-step    y     0/5 0/5 0/0 0/5   0/5 0/5
  d-nl-hill3-probe-dense14    y     0/0 0/0 0/0 0/0   0/0 0/0
   d-nl-hill3-probe-hole19    y     3/0 3/0 3/0 5/0   5/0 3/0
           d-nl-loose-pole    y     0/5 0/5 0/0 0/0   0/0 0/5
            d-nl-pole-four    y     0/0 0/0 0/0 0/0   0/0 0/0
         d-nl-pole-ownside    y     0/0 0/0 0/0 0/0   0/0 0/0
         d-nl-pole-reslope    y   c 0/0 0/0 0/0 5/0   5/0 0/0
      d-nl-ridge-weakprior    y     0/4 0/0 4/0 0/0   4/0 2/0
        d-ord-shift1e6-pow          0/0 0/0 0/0 0/0   0/0 0/0
       d-ord-shift1e6-prod          0/0 0/0 0/0 0/0   0/0 0/0
d-prior-start-zero-density          0/0 0/0 0/0 0/0   5/0 0/0
        d-sep-linear-prior          0/0 0/0 0/0 0/0   0/0 0/0
          d-slope-bnd-prop    y   c 2/0 2/0 2/0 2/0   2/0 2/0
    d-slope-corclamp-short    y     0/0 0/0 5/0 5/0   5/0 0/0
           d-slope-facyear    y   c 1/0 1/0 1/0 1/0   1/0 1/0
     d-slope-grby3-noscale    y   c 0/0 0/0 0/0 0/0   0/0 0/0
             d-slope-grbyz    y     0/0 0/0 5/0 5/0   5/0 0/0
             d-slope-prior    y     0/0 0/0 0/0 0/0   0/0 0/0
       d-slope-smooth-flat    y   c 0/0 0/0 0/0 0/0   0/0 0/0
              d-slope-yz30    y     0/0 0/0 5/0 5/0   5/0 1/0
       d-wt-reml-scale1e-3          0/0 0/0 0/0 0/0   0/0 0/0
d-wt-sigma-identity-excess          0/0 0/0 0/0 0/0   0/0 0/0
```
<!-- END cases -->

## Appendix B: routes at the moved points

The 51 gated draws that the start check moves to the maximum in value
at k = 16 ([ROUTE]). `A_wrong` route A's SEs wrong by the corpus's
rule, `A_notpd` its Hessian not positive definite, `B` route B's
outcome (ERROR: not run, the case passes its own start), `B_cost`
route B's median seconds over frm():

<!-- BEGIN routes -->
```
                     id draws A_wrong A_notpd                B B_cost
          d-ald-qz-sigz     5       0       0 CORRECT-WARNED 5   0.74
           d-gp-by-step     5       0       0  CORRECT-QUIET 5   0.05
        d-gp-byiso-step     5       5       0  CORRECT-QUIET 5   0.08
           d-gp-hbypois     5       0       0  CORRECT-QUIET 5   0.16
         d-gp-hsgp-sigz     5       5       0  CORRECT-QUIET 5   0.13
d-nl-hill3-probe-hole19     2       0       0  CORRECT-QUIET 2   0.88
      d-nl-pole-reslope     5       0       0 CORRECT-WARNED 5   0.10
   d-nl-ridge-weakprior     4       4       4          ERROR 4   0.85
 d-slope-corclamp-short     5       0       0  CORRECT-QUIET 5   0.51
          d-slope-grbyz     5       5       5  CORRECT-QUIET 5   0.44
           d-slope-yz30     5       5       5  CORRECT-QUIET 5   0.53
```
<!-- END routes -->

Route A is SE-wrong on 24 of 51 and not positive definite on 14 of 51;
route B is right on value and SEs on 47 of the 47 it ran (37
CORRECT-QUIET, 10 CORRECT-WARNED: `frmtmb_ald_local` on d-ald-qz-sigz,
an unclassed warning on d-nl-pole-reslope) [ROUTE]. The design names
route B.

## Appendix C: measurements of this lane

- Start policy with the certificate's readings: `dev/dsynth-policy.R`,
  run by `dev/dsynth-drive.sh`. 1089 rows in 199 cases (363 draws, 3
  values of k each). Driver line "DSYNTH DRIVE DONE jobs=218 nonzero=0
  10:35:02".
- SE analysis without the switch: `dev/dsynth-se.R`, same driver. 365
  draws in 19 cases.
- The gate: `dev/dsynth-gate.R`, log `dev/dsynth-gate.log`, line
  "DSYNTH GATE DONE"; 199 cases, 0 spec errors.
- Routes at the moved points and the timing run: `dev/dsynth-seu.R`
  (adapted from the reviewer's `dev/dsynth-rev-seu.R`, with timing) and
  `dev/dsynth-timing.R`, run by `dev/dsynth-drive2.sh`: 16 route jobs
  (74 draws) and 34 timing jobs. Driver line "DSYNTH DRIVE2 DONE
  jobs=50 nonzero=0 11:29:46".
- Arms join: `dev/dsynth-join2.R`, log `dev/dsynth-join2.log`, line
  "DSYNTH JOIN2 DONE". The first version: `dev/dsynth-join.R`, log
  `dev/dsynth-join.log`.
- Retirement tables: `dev/dsynth-retire.R`, log
  `dev/dsynth-retire.log`, line "DSYNTH RETIRE DONE".
- Document tables: `dev/dsynth-tables.R`, then `dev/dsynth-paste.R`,
  lines "DSYNTH TABLES DONE 15 blocks" and "DSYNTH PASTE DONE".

Every table in this document between BEGIN and END marks is generated;
`dev/dsynth-paste.R` copies it from `dev/dsynth-out/tables.md`.
