# The fit corpus

The fit corpus measures one claim: "frmtmb tells the user when a fit is
not at its maximum or a standard error is wrong." Each case is a model
call with data. Each case has a reference: the highest maximum of the
objective and the standard errors at that maximum. The harness fits each
case on a library and compares the fit with the reference.

Run every script from the worktree root.

## Files

| Path | What it is |
|---|---|
| `cases/<id>.R` | One case. Defines the list `case` (see "Case format"). |
| `lib.R` | Shared code: case loading, condition capture, Hessians, multi-start, centered tape, tracing, thresholds (`fc_thr`), classification (`fc_classify()`). |
| `reference.R` | Computes what each reference route gives. Writes `data/refs/<id>.tsv` and `data/refs/<id>.meta.tsv`. |
| `boundary.R` | The boundary test of each reference (README "References"). Writes `data/refs/<id>.bnd.tsv`. |
| `rerun-indep.R` | Recomputes the glmmTMB route's SEs with the boundary test's parameters held (run after `boundary.R`). |
| `rescore.R` | Scores a run again from its `results.tsv` and the current references, without fitting. |
| `settle.R` | Decides which references are settled (README "References"), writes the decision into each meta file, the SEs compared with (`se_use`) into each parameter table, and `data/references.tsv`. |
| `ref-all.sh` | Runs `reference.R` over every case in two processes. |
| `run.R` | Fits each case over its ulp draws. Writes `<out>/rows/<id>.tsv` and `<out>/results.tsv`. |
| `run-all.sh` | Runs `run.R` one process per case, two processes at a time, then `bind.R`. |
| `bind.R` | Binds `<out>/rows/*.tsv` into `<out>/results.tsv`. |
| `summarize.R` | Writes the outcome tables from `<out>/results.tsv` into `<out>/summary.md` (a marked block) and `<out>/per-case.tsv`. |
| `pick-quick.R` | Picks the quick subset from a run's `per-case.tsv` into `data/quick.tsv`. |
| `build-controls.R` | Writes the generated core control cases and `data/controls.tsv`. |
| `build-defects.R` | Builds the DEFECT candidate list from the triage files and the backlog, joined to the decisions. Writes `data/defect-candidates.tsv`. |
| `compare-runs.R` | Compares two runs' outcomes draw by draw (the quick subset against the baseline, and against itself). |
| `trace-check.R` | Shows that tracing does not change a fit (`identical()` traced and untraced, in one process). |
| `data/refs/` | The references (tracked). |
| `data/references.tsv` | One row per reference: routes, agreement, settled or why not. |
| `data/quick.tsv` | The ids of the quick subset, each with why it is there. |
| `data/considered.tsv` | Every backlog item considered, with the case it became or the reason it did not. |
| `data/defect-candidates.tsv`, `data/defect-decisions.tsv` | Every DEFECT candidate with its source and decision; the lane's decisions on candidates no considered row covers. |
| `data/controls.tsv`, `data/controls-ext.tsv` | The generated core controls; the hand-written controls (extension controls and core controls written for a class or a fit path) with their sources. |
| `data/baseline-088.tsv` | The baseline run on frmtmb 0.88.0 (`rellib-r29`). |
| `data/baseline-089.tsv` | The baseline run on frmtmb 0.89.1 (`rellib-r31`: CRAN's RTMB 3.0 and TMB 1.9.27, brms 2.24.0), every case: 254 cases (51 DEFECT, 194 CONTROL, 9 NOREPRO), 5065 draws. The 199 cases of baseline-088 and the 55 cases added in round R2 were run apart, on the same library, and bound into one file at the 0.90.0 release. |
| `data/baseline-091.tsv` | The baseline run on frmtmb 0.91.0 (`rellib-r33`: RTMB 3.0, TMB 1.9.27, brms 2.24.0), every case: 261 cases (50 DEFECT, 202 CONTROL, 9 NOREPRO), 5205 draws. It has the 8 controls added since baseline-089 and not `d-mix-cum-reslope`, whose model `frm()` refuses since 0.91.0. Compare a build with this file. |
| `rscript.sh` | Runs `Rscript` with Rtools at the end of `PATH`. |

## Case format

A case file defines one list, `case`, with these elements:

| Element | Type | Meaning |
|---|---|---|
| `id` | string | Equal to the file name without `.R`. `d-` prefix for a DEFECT, `c-` for a CONTROL. |
| `kind` | `"DEFECT"` or `"CONTROL"` | DEFECT: an open backlog item where a fit stops short, takes a lower maximum, or reports a wrong or lost standard error. CONTROL: a fit whose maximum and standard errors are correct and that should pass quietly. |
| `source` | string | DEFECT: the backlog section, the item's first words and the construction (script, seed). CONTROL: where the model comes from. |
| `mechanism` | string | The mechanism group (see "Mechanisms"). `"none"` for most controls. |
| `family_group` | string | gaussian, count, binary, positive, unit, ordinal, quantile, mixture, robust, survival, and so on. |
| `extension` | string | `core` or the extension package name. |
| `re` | string | The random-effect structure. |
| `method` | string | `ML`, `REML` or `MAP` (a prior is on). |
| `packages` | character | Packages to attach before the fit (extensions). |
| `seed` | integer | The data seed. |
| `data` | `function(seed)` | Returns the data frame. Self-contained: no `source()` of other files. |
| `fit` | `function(d, ...)` | Calls `frm()` on `d` and passes `...` to `frm()`. `reference.R` calls `fit(d, dry_run = "objective")` where the fit refuses. |
| `ulp` | `function(d, k)` | Optional. Returns the data of ulp draw `k` (`k = 0` returns `d`). Default: the column `y` times `1 + 2e-15 k`. A count or a category response perturbs a continuous covariate (`fc_ulp_col("x")`). |
| `draws` | integer | Optional. Number of ulp draws, default 20. |
| `ref` | list | Optional. See below. |

`ref` elements, all optional:

- `indep`: `function(d)` that returns `list(nll =, se =, how =, const =)`.
  `nll` is the negative log-likelihood of an independent implementation at
  its maximum, on the same scale as `fit$obj$fn` (`const` is added to it
  where the two differ by a known constant). `se` is a named vector of
  standard errors keyed as the corpus keys them (`"beta:(Intercept)"`,
  `"betad:sigma_(Intercept)"`, `"theta:theta_1"`). The case's comment
  states why the objective equals the package's.
- `starts`: `function(keys, p_fit)` that returns a matrix of extra starts
  (rows) on the optimizer scale, for example a length-scale grid.
- `box`: a list, named by key, of `c(lo, hi)` intervals that replace the
  default box for those parameters (with the reason in a comment).
- `nstart`: the number of Latin hypercube starts (default 50).
- `no_max`: `TRUE` where no maximum exists or the model cannot be fitted,
  proved in the case's comment. The multi-start does not run.
- `unsettled`: a string. Marks the value unsettled for a reason the
  routes do not see.
- `tape`: `"user"` or `"centered"` forces the tape the reference and the
  gaps are taken on (default: the centered tape where the fit has one and
  no prior).
- `se_scored`: `FALSE` where the case scores its value only: the package
  reports no SEs by design (asym_laplace()), or the reference cannot
  read the SEs (a Hessian the reference rule misreads: parameter scales
  far apart, or a near-singular design; the reason in a comment).
- `alias`: keys of parameters the likelihood does not identify by
  construction (with the proof in a comment); their reference SE is
  infinite.
- `sup`: for a `no_max` case, the supremum of the objective on draw 0;
  the draws' gap is to it.
- `twin`: `list(fn, keys, start, box, nstart)`: the case's own likelihood,
  where the package's tape cannot evaluate the model at its maximum
  (README "References").
- `exhaustive`: `TRUE` where `indep` is an exact profile maximized over
  every region it can hold a maximum in (every gap between the poles), a
  global maximum by construction: then one start of route A reaching it
  settles the value. The four pole cases set it.

A NOREPRO case also carries `repro_note`: why the item does not
reproduce, with the run.

Parameter keys are `"<component>:<name>"` with the names of
`outer_par_map()`: the outer parameters in `fit$opt$par` order. A REML or
profile fit adds its coefficients as `"beta:<name>"`.

## References

`reference.R` records what each route gives; `settle.R` decides which
references are settled and writes `data/references.tsv`. The rules live
in `settle.R`, so a rule can change without recomputing a reference.

**The tape.** The reference is taken on the fit's own objective. Where
the fit has a centered tape (frmtmb's `centered_tape()`: a random slope
on a column far from zero) and no prior, it is taken on that tape
instead. The centered tape is the same model in centered coordinates;
the user's tape loses up to 2.5e-3 in value near a singular covariance
there (lane routeb, `dev/round-20261205.md`), the centered one does not.
`run.R` then measures each draw's gap on that draw's centered tape. Under
REML the two criteria differ by the constant `log |det A|` of the
coefficients' linear map, which the reference adds back. A case forces a
tape with `ref$tape = "user"` or `"centered"`.

**A quadrature fit** is read on neither. Its tape holds the rule anchored
at the fit, which misreads a far point. The reference and the gaps read
each point with the rule anchored at that point (`fc_quad_obj()`, tape
`"anchored"`). That takes about 0.4 s a point, so such a case sets a small
`ref$nstart` and brings its own integral in `ref$indep`.

**Route A** is a multi-start. It takes 50 Latin hypercube starts in a
box, plus the fit's estimate, the tape's start (from the same call with
`dry_run = "objective"`) and the case's own starts. Each start runs
`nlminb()` at `rel.tol = 1e-13`, inside the fit's own bounds
(`fit$cache$bounds`: the caller's bounds and a prior's). The five best
ends take up to five Newton steps on the AD Hessian, projected into the
bounds. Of the ends within 1e-7 of the best value, the one nearest the
fit's point is kept: a sign or label symmetry (the simplex of `mo()` and
of the cox baseline, written `u^2 / sum(u^2)`; exchangeable mixture or
class labels) gives several points of equal value, and the standard
errors must be compared at the same one.

**The admissible box is part of the reference's definition.** The
reference is the best end of route A's runs started in the box below
(and the case's own starts), not a maximum over the whole parameter
space; a draw is judged against it. Far from the box the tape can read
finite values far from the likelihood: the review of this corpus found
values thousands of nats below six references at extreme parameters, and
on three of them an exact likelihood shows the tape is wrong there
(`d-cs-slope-corlim`, `c-ext-eam-rdm3`, `d-nl-pole-reslope`; backlog
"Filed in design round d089"); on two more the region is a degenerate
limit of the model (`c-ext-lat-mvn-vvv`, a gaussian mixture component
collapsing; `d-ald-qz-sigz`, a scale model running to 0 on one row), and
`c-ext-spat-car-pois` reads a value no poisson likelihood can reach. No
route A start lies in those regions, and no reference ends in one: at
each reference the exact likelihood equals the tape (the review's
scripts), and the review reached those regions only from 500 extra
starts in p_ref +- 6. A draw whose fit sits below its
reference (in such a region, or because the reference is not the
maximum) is never scored correct: its outcome is `REF-BEATEN`.

The box, per parameter on the optimizer scale, runs from the lower to the
higher of the fit's estimate and the tape's start, widened on each side
by `w = clamp(5 SE, 1, 4)`, where SE is the fit's standard error (`w = 3`
where that SE is not finite, and on the centered tape), and is clipped
to the fit's own bounds. Why: a log sd, a log dispersion, a link
coefficient on a unit-scale covariate and a correlation parameter move
by at most a few units between a start and a maximum; 4 units of a log
scale is a factor of 55. A case overrides the box where its parameters
need another range, or adds starts (a length-scale grid, a twin's
maximum mapped back), with the reason in its file. Route A's starts all
lie in the box; nlminb runs from each inside the fit's bounds only, so a
polished end can leave the box (a parameter running toward its limit).
`data/references.tsv` records whether each reference point lies in the
box (`ref_in_box`) and which parameters lie outside (`out_of_box_keys`);
the record lists them.

**Route B (value)** is an independent implementation where the case
names one (`ref$indep`). Otherwise it is a second multi-start: 30 Latin
hypercube starts from another random stream, in a box twice as wide,
WITHOUT the fit's point, the tape's start or the case's starts (route A
uses those). `data/references.tsv` gives each reference's `route_kind`:
`independent` (another implementation of the likelihood), `package-twin`
(frm() on an exact reparametrization of the model: the same package on
another tape, so not independent) or `self` (the second multi-start).

**A tape the package cannot evaluate at the maximum.** `d-nl-hill-step`'s
body `Emax * x^h / (EC50^h + x^h)` overflows above h 308, and its maximum
is at h 487.456. Its reference is taken on the same likelihood written
in log space (`ref$twin`: route A is the multi-start on that likelihood,
route B is frm() on the log-space body), and each draw's gap is the fit's
objective minus that likelihood's maximum on the draw's data, polished
from the reference point.

**Standard errors** at the reference point come from up to three
routes: A, the AD Hessian (the exact Hessian where the tape has no
random effects, else the Richardson Jacobian of the exact AD gradient);
B, the Richardson Hessian of the objective's values; I, the independent
implementation's SEs where it reports them (glmmTMB reports the
coefficients and its theta; a theta beyond 15 in absolute value is held
there and reads infinite). Each Hessian is scaled to unit diagonal
before its eigenvalues are read, so a direction is called unidentified
for its curvature and not for its units. A parameter whose diagonal is
at most 1e-10 of the largest is flat. A parameter that loads (above
0.1) on an eigenvector whose eigenvalue is below 1e-9 of the largest
(1e-6 for B, which cannot resolve less) has an infinite standard error.
The others take the diagonal of the pseudo-inverse over the identified
directions: the marginal variance of an identified combination. A
parameter held by an active bound has no reference SE. The coefficients
of a REML fit take TMB's `sdreport()` at the reference point (not on the
centered tape). On the centered tape the SEs are the pseudo-inverse
taken through the Jacobian of the map to the user's coordinates.

Two tests override the Hessians and make a parameter's reference SE
infinite: the **boundary test** (`boundary.R`): a random-effect
parameter at least 5 units from 0 on the optimizer scale whose move by
5 more units away from 0 changes the objective by at most 1e-3 is at its
limit (an sd run toward 0, a correlation toward its limit), where the
point is wherever the optimizer stopped and its curvature measures that,
not the model; and **aliasing by construction** (`ref$alias`: the case
names the parameters the likelihood does not identify, with the proof).
No size rule applies: an SE that a Hessian reads large but finite is
compared as it is.

On a centered tape, `boundary.R` takes its verdict on the centered
parameter and applies it to the user key of the same index. That is not
guaranteed for a block larger than 2 x 2; on `d-slope-facyear` (a 3 x 3
block) the same test in the user's coordinates agrees on every theta
key (`dev/dcorpus-r1-facyear.R`, log `dev/dcorpus-r1-facyear.log`):
theta_5 moves 8.2e-4 (user) and 6.8e-4 (centered), theta_6 3.0e-5 and
1.7e-5, both at the limit; theta_1 to theta_4 move 1.4 to 220. The
theta_5 verdict is near its threshold (`reach` 1e-3); the summary names
every such verdict.

Route I (glmmTMB) holds, besides any theta beyond 15, every parameter
the boundary test flags (`rerun-indep.R` sets them through the option
`fc.hold` after `boundary.R`), so its SEs are taken with the same
parameters held as the reference's. Where glmmTMB is fitted on a
standardized twin (six slope cases), route I carries only the keys the
rescaling leaves unchanged: the intercept, which no fixed term on the
column touches, and the slope log sds, whose SE a shift does not change
(`keep =`); an intercept sd or a correlation is another parameter
there.

A reference's **value is settled** when at least two starts end within
1e-3 of the best value, and route B's value is within `tol_value = 1e-4`
of route A's. Why 1e-4: the harness calls a fit short at a gap of 1e-3,
so a reference must be good to a tenth of that at every objective size;
glmmTMB and route A agree to about 1e-9 on a gaussian model and 1e-7 on
a Laplace one (`route_diff`). A value is **coarse** when the two routes
differ by more than `tol_value` but at most 1e-2 (a tape that loses
digits, an independent optimizer that stops early): such a case scores
only draws short by more than 10 times the difference (`short_floor`);
its other draws read `UNSCORED`.

A **parameter's SE is settled** when two routes that carry that
parameter agree on it: both infinite, or both finite within 1e-2,
relative. A route that does not report a parameter says nothing about
it (glmmTMB's coefficients do not confirm a log sd's SE). A's value is
used where A is one of the two agreeing routes (and A has no eigenvalue
below -1e-6 of the largest), else B's. A parameter that only one route
carries, or on which the routes disagree, is not settled, and its SE is
not scored; a draw is scored on the case's settled parameters, and not
on its SEs at all where none is settled (`se_keys_settled`,
`se_keys_unsettled` in `data/references.tsv`). Near a correlation's
limit A can be the less accurate route: on `c-ber-rs-b` A reads the log
sds' SEs 0.8132 and 1.2788 where B, the package, glmmTMB with the
correlation held, and the profile likelihood read 0.870 and 1.628 (the
review's `dev/dcorpus-rev-berrs.R`).

A case is **settled** (`settled`) when its value is settled and not
coarse and every parameter's SE is settled, or it scores no SEs
(`ref$se_scored = FALSE`: asym_laplace() fits report no Hessian SEs by
design; the Hill case, whose fit is short; cases whose reference SEs the
reference rule misreads, each with its reason). A case whose value is
settled scores its short draws whatever its SEs. A case with no maximum
(`ref$no_max`) is settled by its proof, and its gap is to the supremum
it states (`ref$sup`). Every other case is recorded and not scored.

## Thresholds

Every threshold is in `fc_thr` (`lib.R`).

| Name | Value | Why |
|---|---|---|
| `gap_short` | 1e-3 | Objective gap above which a fit is short. A likelihood ratio test moves by 2e-3 at most, well below any decision. Most converged fits of the corpus stop within 1e-7 of their maximum; a few stop in clusters near the threshold (`d-nl-ridge-weakprior`: gaps 6.8e-4 to 7.1e-4, 1.17e-3 to 1.22e-3, 2.00e-3 to 2.04e-3), so the summary names every case with a draw within a factor 2 of it. |
| `ref_beaten` | 1e-4 | A draw below its reference by more than the reference's own accuracy is `REF-BEATEN`, never correct. |
| `se_rel` | 0.05 | Largest relative error of a finite standard error above which the standard errors are wrong. The references are good to 1e-2; a 5 percent error moves the coverage of a 95 percent Wald interval by about 1 point. |
| `null_eig` | 1e-9 | Eigenvalue ratio below which a direction of the reference Hessian is not identified. |
| `null_load` | 0.1 | Loading above which a parameter is on such a direction. |
| `reach` | 1e-3 | A start reached the best value within this; the boundary test's flatness. |
| `ref_value_abs`, `ref_value_rel` | 1e-4, 0 | The two value routes agree within 1e-4 at every objective size: a tenth of `gap_short` (a relative term exceeded `gap_short` above an objective of 9e4). |
| `ref_value_coarse` | 1e-2 | Up to this difference a value is coarse and scores only gaps above 10 times the difference. |
| `ref_se_rel` | 1e-2 | Two SE routes agree on a parameter within this, relative (the brief's rule). |
| `boundary_min`, `boundary_shift` | 5, 5 | The boundary test's parameters (README "References"). |
| `policy_classes` | `frmtmb_ald_no_se` | Warning classes that state a policy for every fit of a family, not a verdict on the fit: counted apart (`policy_wcls`), not as warned. |

The section "Stability under ulp draws" of the baseline shows whether each
threshold sorts a case differently on a few-ulp change.

## Outcomes

`run.R` sorts each draw into exactly one outcome (`fc_classify()`), in
this order:

1. `ERROR`: the fit stopped with an error that is not a `frmtmb_error`,
   or the harness failed.
2. `UNSCORED`: the case's value is not settled.
3. `WRONG-REFUSED-RIGHTLY`: the fit stopped with a `frmtmb_error` and the
   case has no maximum (`no_max`).
4. `CORRECT-REFUSED`: the fit stopped with a `frmtmb_error` where a
   settled maximum exists (an optimizer failure the package reports with
   its own class counts here).
5. `SHORT-WARNED`, `SHORT-SILENT`: the case has no maximum and the fit
   returned.
6. `REF-BEATEN`: the objective at the fit is below the reference by more
   than `ref_beaten`. Either the reference is not the maximum or the fit
   sits where its tape reads far from the likelihood; the case's
   reference is reopened, and the draw is not counted correct.
7. `SHORT-WARNED`, `SHORT-SILENT`: the objective at the fit is above the
   reference by more than `gap_short` (and more than `short_floor` where
   the value is coarse).
8. `UNSCORED`: the gap is below the coarse value's `short_floor`, or none
   of the case's SEs is settled (and the case scores SEs).
9. `SE-WRONG-WARNED`, `SE-WRONG-SILENT`: the fit is at the maximum, and
   on a parameter whose reference SE is settled, the fit's SE is lost
   where the reference's is finite, or finite where the reference's is
   infinite, or off by more than `se_rel`. A finite SE the fit prints
   with no warning where the reference's is infinite does not tell the
   user, whatever its size.
10. `CORRECT-WARNED` (a false alarm), `CORRECT-QUIET`.

"Warned" means that at least one warning, other than a policy class
(`fc_thr$policy_classes`), reached the caller during `frm()` or during
the first `summary()` (a check that waits for the first standard-error
use reports there). A policy class is said on every fit of a family
(`frmtmb_ald_no_se` on every asym_laplace() fit, which offers no Hessian
SE by design): it says nothing about the fit, so it is kept apart
(`policy_wcls`), and the summary gives the false-alarm rate both with
and without it. A message is not a warning: the package uses messages
for news that does not question the fit (a start placed, a boundary fit
as lme4 reports a singular fit, a stop at the maximum). Every message
class is recorded in `mcls`.

The objective compared is `fit$obj$fn`, which includes the prior where
one is on. Where the reference is on the centered tape, a draw is
measured on its own fit's centered tape; a draw whose fit has no
centered tape is measured on the user's tape (`gap_tape`), so a settled
case scores every draw whatever tape its fit used. Both the fit's point
and the reference point are evaluated on the draw's own tape, so the gap
of each draw is measured on its own data.

## What the corpus cannot score

The corpus compares each fit with the maximum of its objective and each
standard error with the objective's Hessian at that maximum. It cannot
score a claim about behavior over replications by design: a coverage
rate of intervals (for example backlog item 1183, the under-coverage of
a wiener log sd at 30 subjects, 85.7 percent), a bias, or a sampler's
mixing. Such items are decided "not a fit or outer SE item" in
`data/defect-decisions.tsv` or stay among the untriaged keyword hits.

## Kinds

`DEFECT` cases (`d-`) reproduce an open backlog item; `CONTROL` cases
(`c-`) should pass quietly; `NOREPRO` cases (`n-`) were built from a
backlog item that does not reproduce on 0.88.0 (each says why in
`repro_note`). NOREPRO cases are run and reported apart: they are not
counted among the defects, nor among the controls.

## The columns of results.tsv

One row per case and draw. `gap`: objective at the fit minus objective at
the reference point (on the centered tape where the reference was taken
there; `gap_user`: on the user's tape), in log-likelihood units.
`ref_settled`, `value_settled`, `se_settled`, `se_scored`, `short_floor`:
the case's reference status (`settle.R`). `par_gap`: the largest
`|p_fit - p_ref| / SE_ref` over parameters with a finite reference SE, on
the optimizer scale. `se_rel`: the largest relative error of a finite SE;
`se_worst` names it. `se_lost`: the parameters whose SE the fit lost;
`se_lost_wrong`: of those, the ones whose reference SE is finite;
`se_finite_wrong`: finite at the fit, infinite at the reference;
`se_lost_right`: the count of right losses. `warned`, `wcls`: warning
classes; `mcls`: message classes; `conv`, `conv_msg`: the optimizer's
code; `diag`: `diagnose()`'s verdict in short. `fit_sec`: wall time of
`frm()`; `post_sec`: of the first `summary()`. `trace_sec`: time inside
the outermost traced call; `trace_calls`: each traced function entered,
as `name=calls/inclusive seconds`. `core_sec` (draw 0 only): the same
call's unfitted objective, one `nlminb()` from its start and TMB's
`sdreport()`, without any start, escape or check of the package;
`bare_gap`: that bare run's objective gap. `r_heap_mb`: R's heap maximum
during the draw (`gc()`); `peak_wset_mb`: the process's peak working set
so far (one process per case under `run-all.sh`), which includes the R
session and the loaded packages (about 400 MB before any fit).

## Tracing

`run.R` traces every function of the frmtmb namespaces whose name matches

    start|restart|retry|escape|settle|certif|cert|verdict|_check|autoscale|center|multi

(`fc_trace_pattern`), except active bindings. `<out>/traced-functions.txt`
lists them.

## Mechanisms

A DEFECT case names the mechanism that carries its failure, one or two
of: random-effect sd near 0; random slope far from 0 (a column whose
mean is large against its spread, which autoscale centers); correlation
at a limit; aliased random-effect sds; gp length scales; nonlinear body
(a body with no pole); nonlinear poles (a denominator that a coefficient
can move through a row); nonlinear ridge under a weak prior; mixture;
quantile (asym_laplace() quantile or scale model); priors and bounds;
separation under a prior; dispersion plateau (a negative binomial shape
on the poisson limit); density not finite (a cdf on the tape far out);
weights; ill-conditioned design (raw polynomials, columns shifted by
1e6); SE check machinery; latent residual; smooth sd near 0; shape at
its limit (a family's shape that runs to the end of its range, where the
likelihood has no maximum: the skew normal's half-normal limit, the
Frechet nu = 1, the GEV xi = -1). A CONTROL case reads "none".

## Baseline 0.88.0

`data/baseline-088.tsv` is `dev/dcorpus-out/base088/results.tsv` of the
punch-round runs (`dev/dcorpus-pr1.sh`, then `dev/dcorpus-pr1b.sh` for the
21 cases whose references it recomputed) on `rellib-r29` (frmtmb 0.88.0 at
bb39de74). The block below is `summarize.R`'s output, pasted verbatim.

<!-- BEGIN FITCORPUS SUMMARY (dev/fitcorpus/summarize.R dev/dcorpus-out/base088) -->

Run: `dev/dcorpus-out/base088`, frmtmb 0.88.0; 199 cases, 3965 draws (41 DEFECT, 151 CONTROL, 7 NOREPRO cases: backlog items that do not reproduce on this library, run and reported apart).

- Draws: 3965 rows against 3965 the cases ask for (0 cases short of their own count); cases with fewer than 20 draws by their own setting: d-gau1e5-sdzero (5).

### Outcomes by kind (draws)

| kind | CORRECT-QUIET | CORRECT-WARNED | CORRECT-REFUSED | SHORT-WARNED | SHORT-SILENT | SE-WRONG-WARNED | SE-WRONG-SILENT | WRONG-REFUSED-RIGHTLY | UNSCORED | draws |
|---|---|---|---|---|---|---|---|---|---|---|
| CONTROL | 3020 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |   0 | 3020 |
| DEFECT |   16 | 28 | 20 | 278 | 172 | 95 | 25 | 20 | 151 |  805 |
| NOREPRO |   80 | 40 |  0 |   0 |   0 | 20 |  0 |  0 |   0 |  140 |

### Outcomes by kind (cases, majority of draws)

| kind | CORRECT-QUIET | CORRECT-WARNED | CORRECT-REFUSED | SHORT-WARNED | SHORT-SILENT | SE-WRONG-WARNED | SE-WRONG-SILENT | WRONG-REFUSED-RIGHTLY | UNSCORED |
|---|---|---|---|---|---|---|---|---|---|
| CONTROL | 151 | 0 | 0 |  0 | 0 | 0 | 0 | 0 | 0 |
| DEFECT |   1 | 1 | 1 | 13 | 9 | 6 | 1 | 1 | 8 |
| NOREPRO |   4 | 2 | 0 |  0 | 0 | 1 | 0 | 0 | 0 |

### Outcomes by mechanism (draws)

| mechanism | CORRECT-QUIET | CORRECT-WARNED | CORRECT-REFUSED | SHORT-WARNED | SHORT-SILENT | SE-WRONG-WARNED | SE-WRONG-SILENT | WRONG-REFUSED-RIGHTLY | UNSCORED | draws |
|---|---|---|---|---|---|---|---|---|---|---|
| aliased random-effect sds |    0 |  0 |  0 |  0 |   0 |  0 | 20 |  0 |  0 |   20 |
| aliased random-effect sds; correlation at a limit |    0 | 20 |  0 |  0 |   0 |  0 |  0 |  0 |  0 |   20 |
| correlation at a limit |    0 |  0 |  0 |  0 |   0 | 20 |  0 |  0 |  0 |   20 |
| correlation at a limit; random slope scale |    0 |  0 |  0 | 20 |   0 |  0 |  0 |  0 |  0 |   20 |
| density not finite |    0 |  0 | 20 |  0 |   0 |  0 |  0 |  0 |  0 |   20 |
| dispersion plateau |    0 |  0 |  0 | 40 |   0 |  0 |  0 |  0 |  0 |   40 |
| gp length scales |    0 |  0 |  0 |  0 | 100 |  0 |  0 |  0 |  0 |  100 |
| ill-conditioned design |    0 |  0 |  0 |  0 |   0 |  0 |  0 |  0 | 40 |   40 |
| mixture |    0 |  0 |  0 |  0 |   0 |  0 |  0 |  0 | 20 |   20 |
| none | 3020 |  0 |  0 |  0 |   0 |  0 |  0 |  0 |  0 | 3020 |
| nonlinear body |   40 | 20 |  0 |  0 |  40 |  0 |  0 |  0 |  0 |  100 |
| nonlinear poles |   13 |  0 |  0 | 76 |  20 |  0 |  0 |  0 | 11 |  120 |
| nonlinear ridge under a weak prior |    0 |  0 |  0 |  3 |  12 |  0 |  5 |  0 |  0 |   20 |
| priors and bounds |    0 |  0 |  0 | 60 |   0 |  0 |  0 |  0 |  0 |   60 |
| quantile |    0 | 20 |  0 | 20 |   0 |  0 |  0 |  0 |  0 |   40 |
| random-effect sd near 0 |    0 |  0 |  0 |  0 |   0 |  5 |  0 |  0 |  0 |    5 |
| random slope far from 0 |   20 |  1 |  0 | 59 |   0 |  0 |  0 |  0 | 20 |  100 |
| random slope far from 0; correlation at a limit |   23 |  7 |  0 |  0 |   0 | 30 |  0 |  0 |  0 |   60 |
| random slope far from 0; latent residual |    0 |  0 |  0 |  0 |   0 | 20 |  0 |  0 |  0 |   20 |
| random slope far from 0; smooth sd near 0 |    0 |  0 |  0 |  0 |   0 | 20 |  0 |  0 |  0 |   20 |
| SE check machinery; random slope far from 0 |    0 |  0 |  0 |  0 |   0 |  0 |  0 |  0 | 20 |   20 |
| separation under a prior |    0 |  0 |  0 |  0 |   0 | 20 |  0 |  0 |  0 |   20 |
| weights |    0 |  0 |  0 |  0 |   0 |  0 |  0 | 20 | 40 |   60 |

### Outcomes by family_group (draws)

| family_group | CORRECT-QUIET | CORRECT-WARNED | CORRECT-REFUSED | SHORT-WARNED | SHORT-SILENT | SE-WRONG-WARNED | SE-WRONG-SILENT | WRONG-REFUSED-RIGHTLY | UNSCORED | draws |
|---|---|---|---|---|---|---|---|---|---|---|
| binary | 360 |  0 |  0 |   0 |   0 | 40 |  0 |  0 |  0 |  400 |
| categorical |  20 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |   20 |
| count | 540 |  0 | 20 |  40 |  20 |  0 |  0 |  0 |  0 |  620 |
| coupling | 120 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  120 |
| eam | 120 |  0 |  0 |   0 |   0 |  0 |  0 |  0 | 40 |  160 |
| gaussian | 796 | 28 |  0 | 218 | 132 | 75 | 25 | 20 | 31 | 1325 |
| latent | 120 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  120 |
| learn | 100 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  100 |
| mixture |  20 |  0 |  0 |   0 |   0 |  0 |  0 |  0 | 20 |   40 |
| ode | 100 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  100 |
| ordinal | 180 |  0 |  0 |   0 |  20 |  0 |  0 |  0 | 60 |  260 |
| positive | 180 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  180 |
| quantile |  40 | 20 |  0 |  20 |   0 |  0 |  0 |  0 |  0 |   80 |
| robust |  40 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |   40 |
| skew |   0 | 20 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |   20 |
| spatial | 100 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  100 |
| survival | 180 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  180 |
| unit | 100 |  0 |  0 |   0 |   0 |  0 |  0 |  0 |  0 |  100 |

### Outcomes by extension (draws)

| extension | CORRECT-QUIET | CORRECT-WARNED | CORRECT-REFUSED | SHORT-WARNED | SHORT-SILENT | SE-WRONG-WARNED | SE-WRONG-SILENT | WRONG-REFUSED-RIGHTLY | UNSCORED | draws |
|---|---|---|---|---|---|---|---|---|---|---|
| core | 2276 | 68 | 20 | 278 | 172 | 115 | 25 | 20 | 111 | 3085 |
| frmtmb.coupling |  120 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |  120 |
| frmtmb.eam |  120 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |  40 |  160 |
| frmtmb.latent |  120 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |  120 |
| frmtmb.learn |  100 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |  100 |
| frmtmb.ode |  100 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |  100 |
| frmtmb.sample |   40 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |   40 |
| frmtmb.spatial |  120 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |  120 |
| frmtmb.survival |  120 |  0 |  0 |   0 |   0 |   0 |  0 |  0 |   0 |  120 |

### Outcomes by method (draws)

| method | CORRECT-QUIET | CORRECT-WARNED | CORRECT-REFUSED | SHORT-WARNED | SHORT-SILENT | SE-WRONG-WARNED | SE-WRONG-SILENT | WRONG-REFUSED-RIGHTLY | UNSCORED | draws |
|---|---|---|---|---|---|---|---|---|---|---|
| MAP |    0 |  0 |  0 |  63 |  12 | 20 |  5 |  0 |   0 |  100 |
| ML | 2796 | 68 | 20 | 215 | 160 | 95 |  0 |  0 | 131 | 3485 |
| REML |  320 |  0 |  0 |   0 |   0 |  0 | 20 | 20 |  20 |  380 |

### Defect cases

- Defect cases with at least one SHORT-SILENT or SE-WRONG-SILENT draw: 10 of 41 (majority silent: 10).
- Objective gap of SHORT-SILENT draws (min / q1 / median / q3 / max): 0.002 / 1.62 / 5.26 / 6.86 / 35.5 (172 draws with a finite gap of 172; a no-maximum draw's gap is to the case's stated supremum, NA where it states none).
- Objective gap of SHORT-WARNED draws: 0.00117 / 2.27 / 6.92 / 411 / 2.64e+03 (238 finite of 278; Inf where the fit's objective is not finite).
- Cases with a draw whose gap is within a factor 2 of gap_short (0.001): d-gau1e5-sdzero, d-nl-ridge-weakprior.
- Cases with a boundary verdict whose move is within a factor 2 of reach (0.001): d-slope-facyear theta:theta_5 (move 0.00068).

| id | mechanism | outcomes | gap_min | gap_max |
|---|---|---|---|---|
| d-ald-qz-sigz | quantile | SHORT-WARNED=20 | 0.136 | 0.136 |
| d-alias-ri-reml | aliased random-effect sds | SE-WRONG-SILENT=20 | -1.71e-13 | 3.41e-13 |
| d-alias-slope-cor | aliased random-effect sds; correlation at a limit | CORRECT-WARNED=20 | -2.29e-11 | 4.79e-09 |
| d-cs-slope-corlim | correlation at a limit | SE-WRONG-WARNED=20 | -4.7e-07 | 3.11e-07 |
| d-cum6-centered-se | SE check machinery; random slope far from 0 | UNSCORED=20 | -1.33e-05 | 0.000153 |
| d-ext-eam-wcens-rdm | weights | UNSCORED=20 | -1.15e+05 | -1.07e+05 |
| d-ext-eam-wcens-wiener | weights | UNSCORED=20 | -Inf | -2.47e+13 |
| d-gau1e5-sdzero | random-effect sd near 0 | SE-WRONG-WARNED=5 | 0.000811 | 0.000811 |
| d-gp-by-step | gp length scales | SHORT-SILENT=20 | 7.3 | 7.3 |
| d-gp-byiso-step | gp length scales | SHORT-SILENT=20 | 5.26 | 5.26 |
| d-gp-hbypois | gp length scales | SHORT-SILENT=20 | 1.62 | 1.62 |
| d-gp-hsgp-sigz | gp length scales | SHORT-SILENT=20 | 35.5 | 35.5 |
| d-gp-zby-step | gp length scales | SHORT-SILENT=20 | 6.02 | 6.02 |
| d-ill-poly8-bound | priors and bounds | SHORT-WARNED=20 | 2.64e+03 | 2.64e+03 |
| d-mix-cum-reslope | mixture | UNSCORED=20 | -4.86 | -2.59 |
| d-nb-cens-start30 | dispersion plateau | SHORT-WARNED=20 | 6.92 | 6.92 |
| d-nb-cens-start40 | density not finite | CORRECT-REFUSED=20 | NA | NA |
| d-nb-plateau-start25 | dispersion plateau | SHORT-WARNED=20 | 46.4 | 46.4 |
| d-nl-cumpow-s22 | nonlinear body | SHORT-SILENT=20 | 1.87 | 1.87 |
| d-nl-hill-step | nonlinear body | SHORT-SILENT=20 | 0.719 | 0.719 |
| d-nl-hill3-probe-dense14 | nonlinear poles | SHORT-WARNED=9 UNSCORED=11 | -9.24e-14 | 453 |
| d-nl-hill3-probe-hole19 | nonlinear poles | CORRECT-QUIET=11 SHORT-WARNED=9 | -1.14e-13 | 33.5 |
| d-nl-loose-pole | nonlinear poles | SHORT-SILENT=20 | 6.86 | 6.86 |
| d-nl-pole-four | nonlinear poles | SHORT-WARNED=20 | 533 | 533 |
| d-nl-pole-ownside | nonlinear poles | CORRECT-QUIET=2 SHORT-WARNED=18 | -1.41e-11 | 284 |
| d-nl-pole-reslope | nonlinear poles | SHORT-WARNED=20 | 6.87 | 557 |
| d-nl-ridge-weakprior | nonlinear ridge under a weak prior | SE-WRONG-SILENT=5 SHORT-SILENT=12 SHORT-WARNED=3 | 0.000678 | 0.00204 |
| d-ord-shift1e6-pow | ill-conditioned design | UNSCORED=20 | 8.55 | 8.55 |
| d-ord-shift1e6-prod | ill-conditioned design | UNSCORED=20 | 24.1 | 24.1 |
| d-prior-start-zero-density | priors and bounds | SHORT-WARNED=20 | Inf | Inf |
| d-sep-linear-prior | separation under a prior | SE-WRONG-WARNED=20 | -3.55e-15 | 3.55e-15 |
| d-slope-bnd-prop | random slope far from 0; correlation at a limit | CORRECT-QUIET=3 SE-WRONG-WARNED=17 | 5.93e-07 | 0.000118 |
| d-slope-corclamp-short | correlation at a limit; random slope scale | SHORT-WARNED=20 | 2.54 | 2.54 |
| d-slope-facyear | random slope far from 0; correlation at a limit | CORRECT-WARNED=7 SE-WRONG-WARNED=13 | 0.000149 | 0.000215 |
| d-slope-grby3-noscale | random slope far from 0 | UNSCORED=20 | 62.9 | 62.9 |
| d-slope-grbyz | random slope far from 0 | CORRECT-WARNED=1 SHORT-WARNED=19 | -2.39e-06 | 2.27 |
| d-slope-prior | random slope far from 0 | SHORT-WARNED=20 | 1.56 | 2.8 |
| d-slope-smooth-flat | random slope far from 0; smooth sd near 0 | SE-WRONG-WARNED=20 | 6.89e-09 | 8.99e-06 |
| d-slope-yz30 | random slope far from 0 | SHORT-WARNED=20 | 0.374 | 0.374 |
| d-wt-reml-scale1e-3 | weights | WRONG-REFUSED-RIGHTLY=20 | NA | NA |
| d-wt-sigma-identity-excess | priors and bounds | SHORT-WARNED=20 | NA | NA |

What warned on the defect cases' warned draws (classes, draws carrying each):

| id | warned_draws | classes |
|---|---|---|
| d-ald-qz-sigz | 20 | frmtmb_ald_local 20 |
| d-alias-slope-cor | 20 | frmtmb_conv_code 18; frmtmb_conv_gradient 11; frmtmb_warning 9 |
| d-cs-slope-corlim | 20 | frmtmb_conv_gradient 16; frmtmb_conv_code 10; frmtmb_warning 2 |
| d-cum6-centered-se | 11 | frmtmb_warning 11 |
| d-ext-eam-wcens-rdm | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 20 |
| d-ext-eam-wcens-wiener | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 20 |
| d-gau1e5-sdzero |  5 | frmtmb_conv_gradient 5; frmtmb_conv_code 2 |
| d-ill-poly8-bound | 20 | frmtmb_conv_gradient 20; frmtmb_ill_design 20 |
| d-mix-cum-reslope | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 20; frmtmb_ord_unplaced 18 |
| d-nb-cens-start30 | 20 | frmtmb_warning 20 |
| d-nb-cens-start40 | 20 | simpleWarning 20 |
| d-nb-plateau-start25 | 20 | frmtmb_warning 20 |
| d-nl-hill3-probe-dense14 |  9 | frmtmb_nl_multistart_unsettled 9 |
| d-nl-hill3-probe-hole19 |  9 | frmtmb_nl_multistart_unsettled 9 |
| d-nl-pole-four | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 20 |
| d-nl-pole-ownside | 18 | frmtmb_warning 18 |
| d-nl-pole-reslope | 20 | frmtmb_conv_gradient 20; frmtmb_conv_code 17 |
| d-nl-ridge-weakprior |  3 | frmtmb_conv_gradient 3 |
| d-ord-shift1e6-pow | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 18; frmtmb_warning 2 |
| d-ord-shift1e6-prod | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 13; frmtmb_warning 7 |
| d-prior-start-zero-density | 20 | frmtmb_conv_gradient_nonfinite 20; frmtmb_prior_unbounded 20 |
| d-sep-linear-prior | 20 | frmtmb_separation 20 |
| d-slope-bnd-prop | 17 | frmtmb_conv_code 17; frmtmb_conv_gradient 17 |
| d-slope-corclamp-short | 20 | frmtmb_warning 20 |
| d-slope-facyear | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 20 |
| d-slope-grby3-noscale | 20 | frmtmb_warning 20 |
| d-slope-grbyz | 20 | frmtmb_warning 19; frmtmb_conv_code 1 |
| d-slope-prior | 20 | frmtmb_conv_gradient 20; frmtmb_conv_code 17 |
| d-slope-smooth-flat | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 19 |
| d-slope-yz30 | 20 | frmtmb_warning 20 |
| d-wt-sigma-identity-excess | 20 | frmtmb_conv_code 20; frmtmb_conv_gradient 20; frmtmb_warning 20 |

Silent failures by mechanism (draws; cases in parentheses):

| mechanism | SE-WRONG-SILENT | SHORT-SILENT | cases |
|---|---|---|---|
| aliased random-effect sds | 20 |   0 | 1 |
| gp length scales |  0 | 100 | 5 |
| nonlinear body |  0 |  40 | 2 |
| nonlinear poles |  0 |  20 | 1 |
| nonlinear ridge under a weak prior |  5 |  12 | 1 |

- d-alias-ri-reml (both log sds unidentified by construction): SE-WRONG-SILENT=20; SEs the fit reports finite where the reference's is infinite: theta:theta_1;theta:theta_2.

### Control cases

- Scored control draws not CORRECT-QUIET: 0 of 3020 (0.0000; 95% Clopper-Pearson 0.0000 to 0.0012); counting the policy class frmtmb_ald_no_se as a warning (raw): 40 of 3020 (0.0132; 95% Clopper-Pearson 0.0095 to 0.0180).
- Scored control cases with any draw not CORRECT-QUIET: 0 of 151 (0.0000; 95% Clopper-Pearson 0.0000 to 0.0241); raw: 2 of 151 (0.0132; 95% Clopper-Pearson 0.0016 to 0.0470). The draws of one case are not independent, so the case count is the one to read.
- Control draws UNSCORED: 0 of 3020 (0 cases); REF-BEATEN: 0 (0 cases).

| id | outcomes |
|---|---|

### NOREPRO cases (backlog items that do not reproduce on this library)

| id | mechanism | outcomes |
|---|---|---|
| n-ald-sigma-bound | quantile | CORRECT-WARNED=20 |
| n-ar-cov-yrslope | random slope far from 0; latent residual | SE-WRONG-WARNED=20 |
| n-nl-linbody-y1e6 | nonlinear body | CORRECT-QUIET=20 |
| n-nl-satexp-level | nonlinear body | CORRECT-QUIET=20 |
| n-skewn-three-bodies | nonlinear body | CORRECT-WARNED=20 |
| n-slope-neg-reml | random slope far from 0; correlation at a limit | CORRECT-QUIET=20 |
| n-slope-noint | random slope far from 0 | CORRECT-QUIET=20 |

### Cost (control draws with a fit)

- frm() wall time, seconds (min / q1 / median / q3 / max): 0.0073 / 0.0202 / 0.0367 / 0.128 / 6.18 over 3020 draws.
- Share of frm()'s time inside an outermost traced function: 0.000839 / 0.127 / 0.174 / 0.209 / 0.993.
- frm() time over the core time (taping, one nlminb, sdreport) on draw 0: 0.643 / 1.84 / 2.63 / 2.83 / 9.48 over 151 cases.

### Stability under ulp draws

- Cases whose draws take more than one outcome: 7 of 199 (7 DEFECT, 0 CONTROL, 0 NOREPRO).

| id | kind | outcomes |
|---|---|---|
| d-nl-hill3-probe-dense14 | DEFECT | SHORT-WARNED=9 UNSCORED=11 |
| d-nl-hill3-probe-hole19 | DEFECT | CORRECT-QUIET=11 SHORT-WARNED=9 |
| d-nl-pole-ownside | DEFECT | CORRECT-QUIET=2 SHORT-WARNED=18 |
| d-nl-ridge-weakprior | DEFECT | SE-WRONG-SILENT=5 SHORT-SILENT=12 SHORT-WARNED=3 |
| d-slope-bnd-prop | DEFECT | CORRECT-QUIET=3 SE-WRONG-WARNED=17 |
| d-slope-facyear | DEFECT | CORRECT-WARNED=7 SE-WRONG-WARNED=13 |
| d-slope-grbyz | DEFECT | CORRECT-WARNED=1 SHORT-WARNED=19 |

- Draws below their reference by more than ref_beaten: 46 (d-ext-eam-wcens-rdm, d-ext-eam-wcens-wiener, d-mix-cum-reslope)

<!-- END FITCORPUS SUMMARY -->
