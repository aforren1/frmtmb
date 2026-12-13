# Lane sedrop (round R1, release 0.89.0): findings

Base bb39de74 (frmtmb 0.88.0), worktree `frmtmb-wt-sedrop`, branch
`wt-r89-sedrop`, lane library `wt-sedrop-lib` (core only), base build
`rellib-r29` (read-only). "Before" = rellib-r29 alone; "after" = the lane
library ahead of rellib-r29. Every block marked `gen:` is written by
`dev/sedrop-gen.sh` from the logs in `dev/sedrop-out/` and the
`dev/sedrop-*.log` files; no number in it is typed.

Status: items 1 and 2 fixed and tested; item 3 read, nothing new to
file. The first round of long runs (the [JOIN] sample, every suite one
file per process and one session per suite, R CMD check) ran in
`dev/sedrop-driver.sh` (log `dev/sedrop-out/driver.log`, "DRIVER DONE
01:13:57" on 2026-12-10).

Review punch list (`dev/reviews/2026-12-10-sedrop.md`), section 6 below:
the weak-prior case fixed (`sep_held()`), the kept convergence switch
pinned and given a NEWS bullet, two backlog lines, the test-file fixes.
The reruns those changes need run in `dev/sedrop-driver2.sh` (log
`dev/sedrop-out/driver2.log`, started 2026-12-10 01:46:29, MSYS pid
3247088, final line "DRIVER2 DONE <time>"; a first start at 01:39:08
was stopped before the bounded-above rule, log
`dev/sedrop-out/driver2-stopped.log`). The acceptance list below is
of the first round, except where section 6 replaces it.

Acceptance, each from a block below:
- Run R2: boundary message beside the alias warning on 20 of 20 (lane)
  against 0 of 20 (rellib-r29) (section 1).
- d-sep-linear-prior: CORRECT-QUIET 20 of 20 (lane) against
  SE-WRONG-WARNED 20 of 20 (rellib-r29); the no-prior twin and the
  prior-on-w twin warn separation 20 of 20 on both builds (section 2).
- [JOIN]: 0 draws worse than 0.88.0's; 5 draws changed, all
  d-sep-linear-prior SE-WRONG-WARNED -> CORRECT-QUIET; controls warned 0
  of 151 on both builds (section 5).
- Every suite one file per process: 584 of 584 files with a RESULT
  line, fail 0 and error 0 on every one; one session per suite: 9 of 9
  fail 0 err 0 warn 0 (section 4).
- Core tests seen to fail on rellib-r29 on 20 ulp draws and to pass
  on the lane build, every condition caught (section 4); OpenBLAS 0.3.26
  and 0.3.32 with LAPACK: both new files pass on the lane build.
- R CMD check --as-cran of core: Status: 1 NOTE, "checking HTML version
  of manual ... NOTE / Skipping checking math rendering: package 'V8'
  unavailable": V8 is not installed in this R library. That is the
  environment; the package is not the cause.
- Provenance grep: no hit (block in section 4).

The last install before the driver changed only the line layout of
`nl_flat_message()`'s `paste0()` (to keep lines within 80 columns); run
R2 and the two new test files were rerun on it (the blocks below), the
corpus case, its twins and the OpenBLAS runs were on the install before
it, whose code is otherwise the same.

## 1. The per-parameter drop (item 1): fixed

**Defect.** `se_explained_pars()` returned `family = TRUE` whenever a
family's fit-end check warned (the handler in `fit_end_checks()` set
`fit$cache$se_explained` to the family's name on ANY warning of the
hook) or the nonlinear flat-direction warning fired (`fit.R` set it to
`"nl_flat"`). `se_report()` then dropped every lost parameter but a
bound-held one, so a second verdict on the same fit, such as a group
sd's boundary message, was not given.

**Change.**
- `se_explain(fit, pars)` (new, `R/se-check.R`) records the outer
  parameter names a verdict is about in `fit$cache$se_explained_named`;
  `se_explained_pars()` returns them with the separation's names and
  the structural checks' names (no `family` field any more), and
  `se_report()` drops exactly those.
- `nl_flat_message()` returns its message with attribute `pars`, the
  outer names of the coefficients it names (the ones the SE check lost
  as flat), and the caller in `frm()` passes them to `se_explain()`.
- Each core family fit-end warning calls `se_explain()` with the
  parameters it is about, just before it warns (`se_lp_pars()` maps a
  response's dpars, or a linear predictor's columns, to outer names):
  - `frechet_fit_check()`: the coefficients of mu and nu ("mu and nu
    run to the edge together, and neither has a standard error");
  - `gev_fit_check()`, both warnings: the coefficients of mu, sigma and
    xi (the edge is the support's end `mu - sigma / xi`);
  - `ordbeta_fit_check()`: the dpars that run off (xi and/or kappa);
  - `zoi_beta_fit_check()`: coi; with no 0 and no 1, every outer
    parameter (its text: "no standard error of the fit is usable");
  - `xbeta_fit_check()`: kappa;
  - `thres_fit_check()`: the unplaced thresholds' internal parameters
    (flexible), or the whole threshold block (other structures, where
    every internal parameter moves every threshold);
  - `ord_fit_check()` (disc intercept): the disc intercept columns,
    and, where no prior pins the scale, the thresholds and mu's
    coefficients (its text says these have no usable SE);
  - `mixture_ord_ident_check()`: every outer parameter (no predictor
    anywhere), hu and theta (hurdle), theta (shared thresholds);
  - `mixture_ord_degenerate_check()`: the named components' mu, disc
    and thresholds, except where it raises `frmtmb_ord_unplaced`, which
    the old handler already left unexplained.
- `fit_end_checks()` no longer catches the hook's warnings. A hook that
  does not call `se_explain()` (another package's family; also
  frmtmb.survival's Royston-Parmar check, whose two warnings are about
  the pseudo-likelihood and not about standard errors) now explains no
  parameter; under 0.88.0 its warning hid every lost-SE verdict of the
  fit.
- One side effect, by reading: the old handler OVERWROTE
  `se_explained = "convergence"` (set by `check_convergence()` before
  `fit_end_checks()` runs) with the family's name, so a fit with both a
  convergence warning and a family warning ran the SE check against the
  convergence switch. It no longer does: such a fit keeps the switch,
  as every other fit with a convergence warning does (the switch is the
  user's decision, design option B4). No test pins either behavior: no
  file of the 584 failed on the lane build, and I added no test for the
  combination. No [JOIN] draw changed outcome through it (section 5:
  the only changed draws are d-sep-linear-prior's).

**Run R2 of lane dcert** (`dev/dcert-repro.R` of
`frmtmb-wt-dcert`, its R2 section copied unchanged into
`dev/sedrop-repro-r2.R`; the whole script is copied as
`dev/sedrop-repro.R`). Seed 79 (the first of 77 to 96 whose control
gets the boundary message), 20 ulp draws of x. Acceptance: the sd's
boundary verdict on 20 of 20 beside the alias warning.

<!-- gen:r2-before -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
== R2 nonlinear alias + group sd at 0
seed 77 control w=[] m=[] 
seed 78 control w=[] m=[] 
seed 79 control w=[] m=[frmtmb_boundary_fit] 
R2 seed: 79 
alias   obj=101.1147038
control obj=101.1147038
alias warning class: frmtmb_warning,warning,condition 
  text: The coefficients a_Intercept, b_Intercept of the nonlinear parameters 'a', 'b' are not identified: at the optimum the likelihood is flat along a combination of  
alias lost: a_(Intercept):flat b_(Intercept):flat theta_1:boundary 
alias named: NULL 
alias model, 20 ulp draws:
tA
w=[frmtmb_warning] m=[] se_explained=nl_flat lost=boundary/flat 
                                                             20 
control model, 20 ulp draws:
tC
w=[] m=[frmtmb_boundary_fit] 
                          20 
R2 boundary beside the alias warning: 0 of 20 
done
```
<!-- /gen:r2-before -->

<!-- gen:r2-after -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
== R2 nonlinear alias + group sd at 0
seed 77 control w=[] m=[] 
seed 78 control w=[] m=[] 
seed 79 control w=[] m=[frmtmb_boundary_fit] 
R2 seed: 79 
alias   obj=101.1147038
control obj=101.1147038
alias warning class: frmtmb_warning,warning,condition 
  text: The coefficients a_Intercept, b_Intercept of the nonlinear parameters 'a', 'b' are not identified: at the optimum the likelihood is flat along a combination of  
alias message: frmtmb_boundary_fit : Boundary (singular) fit: sd_g__a_Intercept is at zero. The likelihood does not change as it moves further that way, so it has no standard error (NaN in summary( 
alias lost: a_(Intercept):flat b_(Intercept):flat theta_1:boundary 
alias named: a_(Intercept) b_(Intercept) 
alias model, 20 ulp draws:
tA
w=[frmtmb_warning] m=[frmtmb_boundary_fit] se_explained=NULL lost=boundary/flat 
                                                                             20 
control model, 20 ulp draws:
tC
w=[] m=[frmtmb_boundary_fit] 
                          20 
R2 boundary beside the alias warning: 20 of 20 
done
```
<!-- /gen:r2-after -->

**A family verdict beside a group sd at 0** (`dev/sedrop-probe2.R`,
zero_one_inflated_beta with exact 0s and no 1, `y ~ x + (1 | g)`, no
group effect, seeds 1 to 6, one draw each, with a control that has 1s):

<!-- gen:zoib-before -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
zoib seed 1    0.89s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit theta_1:boundary named=
ctrl seed 1    0.30s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 2    0.42s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit named=
ctrl seed 2    0.30s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 3    0.43s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit theta_1:flat named=
ctrl seed 3    0.35s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 4    0.78s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit theta_1:boundary named=
ctrl seed 4    0.59s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 5    0.59s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit named=
ctrl seed 5    0.33s w=[] m=[] lost= named=
zoib seed 6    0.73s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit named=
ctrl seed 6    0.33s w=[] m=[] lost= named=
```
<!-- /gen:zoib-before -->

<!-- gen:zoib-after -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
zoib seed 1    0.88s w=[frmtmb_warning] m=[frmtmb_boundary_fit] lost=coi_(Intercept):limit theta_1:boundary named=coi_(Intercept)
ctrl seed 1    0.29s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 2    0.44s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit named=coi_(Intercept)
ctrl seed 2    0.31s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 3    0.44s w=[frmtmb_warning,frmtmb_warning] m=[] lost=coi_(Intercept):limit theta_1:flat named=coi_(Intercept)
ctrl seed 3    0.27s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 4    0.64s w=[frmtmb_warning] m=[frmtmb_boundary_fit] lost=coi_(Intercept):limit theta_1:boundary named=coi_(Intercept)
ctrl seed 4    0.39s w=[] m=[frmtmb_boundary_fit] lost=theta_1:boundary named=
zoib seed 5    0.52s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit named=coi_(Intercept)
ctrl seed 5    0.19s w=[] m=[] lost= named=
zoib seed 6    0.46s w=[frmtmb_warning] m=[] lost=coi_(Intercept):limit named=coi_(Intercept)
ctrl seed 6    0.18s w=[] m=[] lost= named=
```
<!-- /gen:zoib-after -->

Seeds 1 and 4: the boundary message of theta_1 is back. Seed 3: the
group sd is not at 0 there (theta_1 = -5.79, lost as "flat", not as a
boundary), and the lane build now gives the lost-SE warning for it,
which the coi warning does not mention; with coi held at 0.5 the same
data put theta_1 at -4.28 and lose nothing (`dev/sedrop-probe3.R`):

<!-- gen:zoib-seed3 -->
```
WARNING: zero_one_inflated_beta: the response has exact 0s but no 1, so coi goes to 0 and its standard error is not usable. Use zero_inflated_beta() on y, or hold coi at a value with bf(coi = ) 

WARNING: Standard errors are not available for 1 of 6 parameters. theta_1: the likelihood is flat along it, or too nearly flat for its curvature to be measured, at the estimates, so the data do not determine it there (a standard deviation at 0 does this, and so do a mo() simplex split by a category no row is in and parameters that enter only through a combination). The other standard errors are kept, and a prediction that moves along these directions gets none; summary() and diagnose() list them. See the 'Convergence problems' section of vignette('diagnostics') 

       beta        beta       betad       betad       betad       theta 
  0.3061304   0.5607049   1.3186116  -2.1972246 -15.6736676  -5.7904698 
[1] 0
coi_(Intercept)         theta_1 
        "limit"          "flat" 
      beta       beta      betad      betad      theta 
 0.3062275  0.5608536  1.3188323 -2.1972246 -4.2829893 
```
<!-- /gen:zoib-seed3 -->

## 2. Separation under a proper prior (item 2): fixed

**Defect.** `sep_certificate()` (linear predictors) proved separation
from the data alone, so on `y ~ z`, `y = z > 0`, with `normal(0, 2)` on
the slope (corpus case d-sep-linear-prior, seed 801) it warned
`frmtmb_separation` and dropped both standard errors, although the
penalized objective the fit maximizes has a maximum there, the fit
converged at code 0, and the package's own SE analysis is right. The
nonlinear certificate (`sep_certificate_nl()`) already reads the
penalized objective.

**The rule.** A prior stops a separating direction when its density is
proper AND its log density is bounded above (`sep_prior_stops()`), on
the coefficient's own scale (`scale = "internal"`, the only scale a
mean coefficient of a binomial-type predictor carries). The kinds a
coefficient can carry, from `prior_base_logdens()` and
`prior_end_density()`:
- bounded above, stop: normal, student_t, cauchy and logistic
  (maximum at the location); exponential (log rate at 0); inv_gamma and
  lognormal (zero at 0); uniform (constant inside); gamma with shape at
  least 1; beta with both shapes at least 1;
- infinite at an end of the support, so not bounded above, do not
  stop: gamma with shape below 1 (at 0); beta with shape1 below 1 (at
  0) or shape2 below 1 (at 1);
- improper, does not stop: flat;
- not in `sep_prior_kinds` (lkj, dirichlet, the internal "vec" and
  "trans"), do not stop: none of these is a mean coefficient's.

d-sep-linear-prior's `normal(0, 2)` is in the first group, which the
test "a prior infinite at an end of its support holds no separation"
asserts with `sep_prior_stops()`. Its corpus outcome is unchanged
(section 6.6). A candidate direction is a certificate only if no
stopping prior entry's argument
moves along it; the candidates are therefore taken in the null space of
those entries' linear maps (`sep_prior_free()`): an entry on a
coefficient of the predictor is the unit row of that coefficient, and a
centered Intercept's entry adds its offset weights on the other
coefficients. The estimate's own direction and each null-space
candidate are projected onto that null space before the exact check on
every row, the eigen search of `sep_null_space()` adds the constraints
(`G0`), and the single-column search for wide designs skips every
column an entry reads. Where the constraints leave no direction, no
certificate is sought.

**Proof.** Let `d` be a direction the certificate accepts on the data:
every observation it moves (`(X d)_i != 0`) moves toward its own
outcome (all trials successes or all failures), and an observation with
both outcomes does not move. Along `beta(t) = beta_hat + t d`, `t >= 0`:

1. The log-likelihood is strictly increasing and bounded above. A moved
   observation's log mass is `log F(eta_i + t m_i)` or
   `log(1 - F(eta_i + t m_i))`, `F` the inverse of a link in
   `sep_links` (logit, probit, cloglog, cauchit, loglog), which rises
   strictly toward 0 in the direction of the move; an unmoved one is
   constant. So `l(t) < l(0) + sum_moved(-log p_i(0))` for every `t`,
   and the supremum is not attained.
2. The log prior along `d` is `sum_k log pi_k(u_k + t v_k)`, `u_k` the
   argument of entry element `k` and `v_k` its linear map applied to
   `d`.
   - If `v_k = 0` for every stopping element, every remaining term is
     either constant along `d` (a `flat` density is constant
     everywhere) or a density that is infinite at an end of its
     support. The verdict then keeps its claim, which is the claim of
     0.88.0: with a constant prior the objective is `l(t)` plus a
     constant, strictly increasing, with no maximum along `d`. With an
     infinite density the objective has no maximum either, though not
     by a run to infinity along `d`; see below.
   - If `v_k != 0` for some stopping element, its argument goes to plus
     or minus infinity. normal, student_t, cauchy and logistic have
     `log pi -> -Inf` at both ends; exponential, gamma, inv_gamma and
     lognormal at `+Inf`, and at the other end the argument leaves the
     support `[0, Inf)` at a finite `t`; uniform and beta leave their
     bounded support at a finite `t`. Outside the support the log
     density is minus infinity, and `support_box()` boxes the
     coefficient at an end where the density is finite. That log
     density is bounded above, and so is `l(t)` (item 1). The
     objective therefore goes to minus infinity along `d` or is cut off
     at a finite `t`, and its supremum along `d` is attained at a finite
     point: `d` proves nothing. Being bounded above is what makes the
     maximum finite. A density infinite at an end of its support (gamma
     or beta with a shape below 1, approached from inside) fails it: the
     objective can grow without bound as `t` nears that finite point.
     That is why such a prior does not stop a direction.
   - Infinite densities. `gamma(0.5, 1)` on the separating slope, no
     bound: the objective is unbounded as the slope nears 0 (-3.80 at
     1e-64 against 13.40 at the fit, section 6.4). This is not a run to
     infinity along `d`, so the separation text is wrong for it.
     Nothing else in the package catches it either: `box_end_density()`
     and the open-end rescue act only where a bound sits at that end.
     The rule above keeps 0.88.0's warning on that fit, so the fit is
     warned and not silent, but the warning's text is wrong. The real
     defect (no check for an infinite-density prior, and a fit that
     can stop at a local mode) is filed as a MEDIUM backlog item.
3. So separation of the objective along `d` holds exactly when the data
   certificate holds AND every stopping element has `v_k = 0`, which is
   the null-space restriction. This is the claim the warning makes
   ("the likelihood rises without end ... set a prior on it to keep it
   finite").

Not changed: with random effects the certificate reads the linear
predictor at the modes of the group effects, as before; the separation
names every coefficient of the separated predictor (its `pars`), as
before; a bound the user sets (lb/ub with no density) is not treated as
stopping the direction, as before (not in this brief).

**Corpus case d-sep-linear-prior** (the corpus copied to
`dev/sedrop-corpus/`, run with its own `run.R`, all 20 draws, scored by
its own rules; references unchanged):

<!-- gen:sep-corpus -->
```
0.88.0 (rellib-r29):
frmtmb 0.88.0 at C:/Users/adf44/source/r/rellib-r29/frmtmb 
d-sep-linear-prior                         6.8 s  SE-WRONG-WARNED=20
     20 SE-WRONG-WARNED wcls=frmtmb_separation se_lost_wrong=beta:(Intercept);beta:z
lane build:
frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
d-sep-linear-prior                         5.7 s  CORRECT-QUIET=20
     20 CORRECT-QUIET wcls=NA se_lost_wrong=NA
lane build, se_rel over the 20 draws (min, max):
4.21884749357559e-15
1.35447209004269e-14
```
<!-- /gen:sep-corpus -->

0.88.0's 20 draws in `data/baseline-088.tsv` are the same,
SE-WRONG-WARNED with `frmtmb_separation` on 20 of 20.

**Where the condition is absent** (`dev/sedrop-sep-twin.R`, the case's
20 ulp draws): twin "flat", the same call with no prior; twin "other",
`y ~ z + w` with a standard normal `w` (seed 1801) and `normal(0, 2)` on
w only, which the separating direction does not move. The verdict must
still fire:

<!-- gen:sep-twin -->
```
0.88.0 (rellib-r29):
frmtmb 0.88.0 at C:/Users/adf44/source/r/rellib-r29/frmtmb 
separation on twin flat: 20 of 20 
separation on twin other: 20 of 20 
separation on the case (prior on the slope): 20 of 20 
lane build:
frmtmb 0.88.0 at C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
separation on twin flat: 20 of 20 
separation on twin other: 20 of 20 
separation on the case (prior on the slope): 0 of 20 
```
<!-- /gen:sep-twin -->

**One draw of each prior arrangement** (`dev/sedrop-probe1.R`, seed
801): a prior on the centered Intercept alone, `y ~ x`, still warns,
because the direction that holds the centered intercept fixed (eta
moves with `x - 1.989`) separates these data; priors on the slope and
the intercept both leave no free direction; cauchy and student_t priors
did not warn on 0.88.0 either.

<!-- gen:probe1 -->
```
0.88.0:
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
normal(0,2) on b             conv=0 est=-0.0458272, 5.4988800 se=NaN,NaN warn=[frmtmb_separation]
no prior                     conv=1 est=  -11.2033,23885.8976 se=NaN,NaN warn=[frmtmb_separation]
b + Intercept priors         conv=0 est=-0.0448357, 5.4985907 se=NaN,NaN warn=[frmtmb_separation]
Intercept prior only, y~x    conv=1 est=-3081.89, 1549.16 se=NaN,NaN warn=[frmtmb_separation]
prior on w only, y~z+w       conv=1 est=-7.15774e+00, 1.21722e+03, 1.01306e-05 se=NaN,NaN,NaN warn=[frmtmb_separation]
cauchy(0,1) on b             conv=0 est=-0.437605,16.154518 se=0.9635,9.1502 warn=[]
student_t(3,0,10) on b       conv=0 est=-0.444201,16.581571 se=0.9738,7.4240 warn=[]
lane build:
frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
normal(0,2) on b             conv=0 est=-0.0458272, 5.4988800 se=0.4896,1.1509 warn=[]
no prior                     conv=1 est=  -11.2033,23885.8976 se=NaN,NaN warn=[frmtmb_separation]
b + Intercept priors         conv=0 est=-0.0448357, 5.4985907 se=0.4872,1.1508 warn=[]
Intercept prior only, y~x    conv=1 est=-3081.89, 1549.16 se=NaN,NaN warn=[frmtmb_separation]
prior on w only, y~z+w       conv=1 est=-7.15774e+00, 1.21722e+03, 1.01306e-05 se=NaN,NaN,NaN warn=[frmtmb_separation]
cauchy(0,1) on b             conv=0 est=-0.437605,16.154518 se=0.9635,9.1502 warn=[]
student_t(3,0,10) on b       conv=0 est=-0.444201,16.581571 se=0.9738,7.4240 warn=[]
```
<!-- /gen:probe1 -->

## 3. Other verdicts with a blanket drop (item 3): none new

Read every writer of `fit$cache$se_explained`, `se_explained_sep`,
`se_sep_named`, `warned_nonfinite_cov`, `conv_classes` and every early
return of `se_check()` / `se_report()`, in core and the eight
extensions:

- `se_explained = "convergence"` (fit.R, any convergence warning but a
  lone measured-at-maximum one): skips the whole SE check. That is the
  switch the user kept (design option B4), and its silencing next to a
  separation with a non-zero code is lane dcert's filed item
  (precedence, lane cert). Not refiled.
- The separation explains every coefficient of the separated predictor,
  named or not (`separation_check()`'s `pars`): per predictor, with the
  reason in its roxygen (separated rows carry no curvature). Not a
  whole-fit drop.
- `latres_limit_par()`, `ald_se_report()`, the structural checks'
  `se_explained` frame attribute: per parameter.
- `gp_stop_doubted()` skips the gp() white-limit messages on a fit
  with separation or a convergence warning: a whole-fit skip of a
  verdict, but its reason (no maximum to certify) applies to the whole
  fit. Not an SE drop; not filed.
- frmtmb.survival's Royston-Parmar `fit_check` warnings hid every
  lost-SE verdict under 0.88.0 through the same handler; closed by item
  1 (no fixture built: by reading).

## 4. Tests, OpenBLAS, suites, check

New core tests, each on 20 ulp draws, no warning escaping (every
condition is caught and asserted):

- `tests/testthat/test-se-precedence.R`: the nonlinear alias with a
  group sd at 0 (run R2's data, x perturbed) gives exactly one warning,
  the alias, and the boundary message naming `sd_g__a_Intercept`; the
  zero_one_inflated_beta coi verdict with a group sd at 0 (seed 1, the
  inner y perturbed) gives one warning and the boundary message;
  `se_explained_pars()` returns exactly what `se_explain()` recorded.
- `tests/testthat/test-separation-prior.R`: `normal(0, 2)` on the
  separating slope gives no warning, code 0 and the SEs of the
  penalized logistic Hessian (`X'WX + diag(0, 1/4)`) to a ratio within
  1e-6; with no prior, with a prior on w only, and with a prior on the
  centered Intercept alone, `frmtmb_separation` on each draw (and z
  named); `sep_prior_free()` on priors on both coefficients leaves no
  direction, on the slope alone projects onto the intercept.

Seen to fail on rellib-r29 (behavioral failures, plus the missing
helpers in the two unit tests), and passing on the lane build:

<!-- gen:tests -->
```
-- before prec
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
RESULT test-se-precedence.R pass=82 fail=120 error=1 skip=0 warn=0 18.3s
      1   [expectation_error] a verdict explains only the parameters it records: Error in `se_explain(fit, c("a_(Intercept)", "b_(Intercept)"))`: could not find functio
     20   [expectation_failure] a family's verdict on coi leaves a group sd's boundary message: Expected `got$value$cache$se_explained_named` to be identical to "coi_(I
     20   [expectation_failure] a family's verdict on coi leaves a group sd's boundary message: Expected `prec_has(got$m, "frmtmb_boundary_fit")` to be TRUE.
     20   [expectation_failure] a family's warning leaves a stop short to its convergence warning: Expected `got$value$cache$se_explained` to be identical to "convergen
     20   [expectation_failure] a family's warning leaves a stop short to its convergence warning: Expected `is.finite(fixef(got$value)[1L, "Est.Error"])` to be TRUE.
     20   [expectation_failure] the nonlinear alias warning leaves a group sd's boundary message: Expected `prec_has(got$m, "frmtmb_boundary_fit")` to be TRUE.
     20   [expectation_failure] the nonlinear alias warning leaves a group sd's boundary message: Expected `prec_text(got$m, "sd_g__a_Intercept")` to be TRUE.
-- before sepp
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
RESULT test-separation-prior.R pass=300 fail=181 error=2 skip=0 warn=0 5.7s
      1   [expectation_error] a prior infinite at an end of its support holds no separation: Error in `sep_prior_stops(dg)`: could not find function "sep_prior_stops"
      1   [expectation_error] priors on every coefficient leave no direction to certify: Error in `sep_prior_free(fit, lp, c(1, 1))`: could not find function "sep_prior
     20   [expectation_failure] a prior infinite at an end of its support holds no separation: Expected `all(vapply(got$w, inherits, NA, unb))` to be TRUE.
     20   [expectation_failure] a prior infinite at an end of its support holds no separation: Expected `max(abs(fe[, "Est.Error"]/se_ref - 1))` < 1e-06.
     20   [expectation_failure] a prior too weak to measure holds nothing the fit can report: Expected `got$w` to have length 0.
     40   [expectation_failure] a prior too weak to measure holds nothing the fit can report: Expected `grepl("Only the prior", conditionMessage(got$w[[1L]]), fixed = T
     20   [expectation_failure] a prior too weak to measure holds nothing the fit can report: Expected `max(abs(fe[, "Est.Error"]/se_ref - 1))` < 1e-06.
     20   [expectation_failure] a proper prior on the separating slope keeps its standard errors: Expected `all(is.finite(se))` to be TRUE.
     20   [expectation_failure] a proper prior on the separating slope keeps its standard errors: Expected `got$w` to have length 0.
     20   [expectation_failure] a proper prior on the separating slope keeps its standard errors: Expected `max(abs(se/se_ref - 1))` < 1e-06.
      1   [expectation_failure] priors on every coefficient leave no direction to certify: Expected `got$w` to have length 0.
-- after prec
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib
RESULT test-se-precedence.R pass=204 fail=0 error=0 skip=0 warn=0 17.6s
-- after sepp
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib
RESULT test-separation-prior.R pass=491 fail=0 error=0 skip=0 warn=0 5.4s
```
<!-- /gen:tests -->

OpenBLAS with LAPACK (`dev/ciharden-openblas.sh 0.3.26 lapack` and
`0.3.32 lapack`, `OPENBLAS_NUM_THREADS=4`), the two new files on the
lane build; `dev/ciharden-out/` deleted afterwards:

<!-- gen:openblas -->
```
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.26-lapack  BLAS:   LAPACK:  
RESULT test-se-precedence.R pass=163 fail=0 error=0 skip=0 warn=0 17.6s
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.26-lapack  BLAS:   LAPACK:  
RESULT test-separation-prior.R pass=166 fail=0 error=0 skip=0 warn=0 2.9s
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.32-lapack  BLAS:   LAPACK:  
RESULT test-se-precedence.R pass=163 fail=0 error=0 skip=0 warn=0 19.0s
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.32-lapack  BLAS:   LAPACK:  
RESULT test-separation-prior.R pass=166 fail=0 error=0 skip=0 warn=0 3.2s
```
<!-- /gen:openblas -->

Every suite, one file per process, two at a time, `NOT_CRAN=true`,
`FRMTMB_BRMS_FIT_TESTS=true` (`dev/sedrop-files.sh`, job list built
from the test directories at run time):

<!-- gen:files -->
```
frmtmb           files=380 pass=34262 fail=0 error=0 skip=15 warn=0
frmtmb.coupling  files=11 pass=551 fail=0 error=0 skip=5 warn=0
frmtmb.eam       files=35 pass=1869 fail=0 error=0 skip=3 warn=0
frmtmb.latent    files=14 pass=704 fail=0 error=0 skip=2 warn=0
frmtmb.learn     files=16 pass=550 fail=0 error=0 skip=2 warn=0
frmtmb.ode       files=11 pass=549 fail=0 error=0 skip=1 warn=0
frmtmb.sample    files=93 pass=4783 fail=0 error=0 skip=1 warn=0
frmtmb.spatial   files=8 pass=634 fail=0 error=0 skip=0 warn=0
frmtmb.survival  files=16 pass=833 fail=0 error=0 skip=0 warn=0
FILES DONE ran 584 of 584
lib lines not naming the lane's frmtmb:
0
```
<!-- /gen:files -->

Every suite in one session, forward order (`dev/release/run-session.R`
with `FRMTMB_RELLIB` = the lane library then rellib-r29):

<!-- gen:sessions -->
```
frmtmb SESSION frmtmb forward files=380/380 pass=34262 fail=0 err=0 skip=15 warn=0
frmtmb.coupling SESSION frmtmb.coupling forward files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam SESSION frmtmb.eam forward files=35/35 pass=1869 fail=0 err=0 skip=3 warn=0
frmtmb.latent SESSION frmtmb.latent forward files=14/14 pass=704 fail=0 err=0 skip=2 warn=0
frmtmb.learn SESSION frmtmb.learn forward files=16/16 pass=550 fail=0 err=0 skip=2 warn=0
frmtmb.ode SESSION frmtmb.ode forward files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample SESSION frmtmb.sample forward files=93/93 pass=4783 fail=0 err=0 skip=1 warn=0
frmtmb.spatial SESSION frmtmb.spatial forward files=8/8 pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival SESSION frmtmb.survival forward files=16/16 pass=833 fail=0 err=0 skip=0 warn=0
LEAK lines without a bracketed tag (with load of ..., extension session state):
0
LEAK lines in all (each tagged):
81
LEAK lines from the two new test files:
0
frmtmb lib lines in the sessions:
      9 lib: frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib
```
<!-- /gen:sessions -->

R CMD check --as-cran of core (`dev/sedrop-check.sh`, in
`dev/sedrop-check/frmtmb/`):

<!-- gen:check -->
```
* checking HTML version of manual ... [29s] NOTE
Status: 1 NOTE
```
<!-- /gen:check -->

The NOTE's next line in `check.log` reads "Skipping checking math
rendering: package 'V8' unavailable". V8 is not installed in the user
library, so the cause is this machine, not the package.

Provenance: every line the lane adds to a shipped file (diff against
bb39de74, line endings stripped, plus the two new test files) grepped
for dev/ paths, the lane name, round and design labels, backlog
wording, the corpus and the case id (`dev/sedrop-out/provenance.log`).
Every hit is the word "rounding":

<!-- gen:provenance -->
```
added lines: 689
hits for dev/|sedrop|lane|round|r089|r89|d089|dcert|backlog|corpus|d-sep|item N|run R2|B4|JOIN:
R/se-check.R: >            "flat to rounding where it holds them: the standard-error check ",
R/se-check.R: > #' the less of its curvature is left: the likelihood is flat to rounding
R/se-check.R: >     # a candidate that lay in the stopped directions leaves rounding
tests/testthat/test-se-precedence.R: > # data by a few ulps, so the assertions hold on every rounding.
tests/testthat/test-separation-prior.R: >   # every s, but from s = 1e5 the likelihood is flat to rounding there and
(re-checked after the test comment edit: the corpus hit is gone)
```
<!-- /gen:provenance -->

## 5. The [JOIN] sample

DEFECT draws 0 to 4 (205) and every CONTROL at draw 0 (151), run with
the corpus copy's `run-all.sh` on the lane build (`FC_MAX_DRAWS` 5 and
1, tracing off), scored by its own rules, compared draw by draw with
`data/baseline-088.tsv` (`dev/sedrop-join-compare.R`; "worse" ranks
CORRECT-QUIET > CORRECT-WARNED > SE-WRONG-WARNED = SHORT-WARNED =
refusals > SE-WRONG-SILENT = SHORT-SILENT, and lists any move to or from
ERROR, UNSCORED or REF-BEATEN). Scorer: unchanged; the copy's only
edits are its paths (`dev/fitcorpus` -> `dev/sedrop-corpus`) and
`fc_setup()` reading a ";"-separated library list. Acceptance: no draw
worse than 0.88.0's, 0 of 151 controls warned.

<!-- gen:join -->
```
frmtmb versions in the lane rows: 0.88.0 

== DEFECT 205 draws (0.88.0 rows 205 , lane rows 205 )
               outcome 0.88.0 lane
         CORRECT-QUIET      5   10
       CORRECT-REFUSED      5    5
        CORRECT-WARNED      6    6
       SE-WRONG-SILENT      6    6
       SE-WRONG-WARNED     27   22
          SHORT-SILENT     43   43
          SHORT-WARNED     71   71
              UNSCORED     37   37
 WRONG-REFUSED-RIGHTLY      5    5

== CONTROL 151 draws (0.88.0 rows 151 , lane rows 151 )
       outcome 0.88.0 lane
 CORRECT-QUIET    151  151

== changed draws: 5 
                 id k     outcome.088  outcome.lane          wcls.088 wcls.lane
 d-sep-linear-prior 0 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 1 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 2 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 3 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 4 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>

== draws worse than 0.88.0's (or moving to or from an unranked outcome): 0 

== controls warned: 0.88.0 0 of 151 ; lane 0 of 151 
JOIN COMPARE DONE
```
<!-- /gen:join -->

## 6. The review's punch list (2026-12-10)

### 6.1 A prior too weak to measure (punch item 1): fixed

**Defect** (the review's `dev/sedrop-rev-weak.R`, d-sep-linear-prior's
data, `normal(0, s)` on the separating slope). The rule of section 2 is
right: the penalized maximum exists at every `s`. But from `s = 1e5` on,
the likelihood is flat to rounding at that maximum, and the only
curvature along the slope is the prior's `1 / s^2`. The SE check lost
the slope as "limit" and kept the intercept's standard error, under a
warning that said the other standard errors were kept. That standard
error was 1.6e-3 off at 1e5, -1.9e-2 at 1e6, -0.894 at 1e7 and -0.988
at 1e8 (code 1 from 1e7 on). These numbers are the `rel_int` column of
the review's log of the previous lane build,
`dev/sedrop-rev-weak-lane.log`. 0.88.0 named both coefficients and
dropped both standard errors.

**Design** (`sep_held()`, `R/se-check.R`). When a proper prior blocks
every certificate of a predictor (`sep_certificate()` returns NULL), the
data-only certificate is sought too (`sep_certificate(prior = FALSE)`).
If one exists, the SE analysis runs (`se_fit_analysis(force = TRUE)`,
the same analysis se_check() builds, cached). If it loses a coefficient
that the data's direction moves as "flat", "limit" or "nocurv", the hit
is a separation, flagged `held`. It then takes the separation's path:
`frmtmb_separation` names the direction's coefficients, and
`sdr_sep_lost()` drops their standard errors. The message says that only
the prior gives the objective a maximum that way and that the likelihood
is flat where the prior holds them. Its remedy is a narrower prior, or
removing or merging the predictor. The reason: a coefficient that loads
on a direction whose curvature cannot be measured has an unmeasured
variance. The check measured exactly that on one coefficient of the
direction. Under `check_se = "ignore"` no analysis runs, and no held
verdict is given.

What it costs: the data-only certificate is computed for every
binomial-type linear predictor that a proper prior blocks, and the
analysis is built only when that certificate exists. At s = 1e5 and
1e6 the intercept's standard error, which was right to 2 percent, is
now dropped with an explanation. That is the price of not keeping the
89 to 99 percent wrong ones at 1e7 and 1e8, since the check cannot tell
these apart from the fit.

Numbers: the review's scale scan, copied as `dev/sedrop-weak.R` with
the named coefficients added, 5 ulp draws per scale (draw 0 shown for
each scale, plus the verdict counts):

<!-- gen:weak -->
```
rellib-r29:
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
 scale k conv  est_z   ref_z se_int ref_se_int se_z  ref_se_z rel_int
 1e+03 0    0 230.01  230.01    NaN      10.03  NaN 3.994e+02     NaN
 1e+04 0    0 405.66  405.65    NaN      75.34  NaN 3.110e+03     NaN
 1e+05 0    0 594.51  589.50    NaN     625.00  NaN 2.620e+04     NaN
 1e+06 0    0 778.47  777.55    NaN    5442.00  NaN 2.300e+05     NaN
 1e+07 0    1 776.01  968.11    NaN   48770.00  NaN 2.072e+06     NaN
 1e+08 0    1 776.01 1160.30    NaN  445500.00  NaN 1.900e+07     NaN
fits with frmtmb_separation: 30 of 30
fits with a lost-SE warning (frmtmb_warning): 0 of 30
fits naming (Intercept) and z: 30 of 30
lane build:
frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
 scale k conv  est_z   ref_z se_int ref_se_int   se_z  ref_se_z  rel_int
 1e+03 0    0 230.01  230.01  10.03      10.03  399.4 3.994e+02 8.54e-09
 1e+04 0    0 405.66  405.65  75.34      75.34 3111.0 3.110e+03 2.74e-05
 1e+05 0    0 594.51  589.50    NaN     625.00    NaN 2.620e+04      NaN
 1e+06 0    0 778.47  777.55    NaN    5442.00    NaN 2.300e+05      NaN
 1e+07 0    1 776.01  968.11    NaN   48770.00    NaN 2.072e+06      NaN
 1e+08 0    1 776.01 1160.30    NaN  445500.00    NaN 1.900e+07      NaN
fits with frmtmb_separation: 20 of 30
fits with a lost-SE warning (frmtmb_warning): 0 of 30
fits naming (Intercept) and z: 20 of 30
```
<!-- /gen:weak -->

So s = 1e3 and 1e4 stay quiet and right (8.5e-9 and 2.7e-5). From 1e5
on, the separation verdict names (Intercept) and z and drops both. The
corpus case (s = 2) stays CORRECT-QUIET on 20 of 20, and its twins are
unchanged (sections 2 and 6.6).

**What lane cert's build should show at s = 1e7 and 1e8.** Both stop at
code 1 with the slope at 776, short of the maximum at 968 and 1160. On
this build, `check_convergence()` returns at the separation verdict when
the code is not 0, so no convergence warning is raised. That is the
precedence item that lane cert owns. Under cert's certificate the fit
should carry both levels: the separation, as here, and the short level
for the stop at code 1. It must not be certified.

Test: `test-separation-prior.R`, "a prior too weak to measure holds
nothing the fit can report", s in {1e3, 1e5, 1e7}, 20 ulp draws each.
At 1e3: no warning, and the SEs are the penalized Hessian's to a ratio
of 1e-6. At 1e5 and 1e7: exactly one warning, frmtmb_separation with the
held text; named (Intercept) and z; both SEs NaN.

This single warning is how THIS build behaves; it is not the shipped
behavior. The user chose a new reason, "separation_held" at level
undetermined. The consolidation implements it on top of `sep_held()`:
a held separation will no longer return early from
`check_convergence()`, so the `normal(0, 1e7)` fit reads short plus
undetermined. The consolidation must therefore change this test's
`expect_length(got$w, 1L)` and class assertions at 1e5 and 1e7. The
dropped standard errors and the named coefficients stay. NEWS promises
only that the fit is told and that the SEs are dropped.

### 6.2 The kept convergence switch (punch item 2)

NEWS: a BREAKING bullet. Test: `test-se-precedence.R`, "a family's
warning leaves a stop short to its convergence warning". It uses the
gev identity-xi fixture of `test-families-extreme.R` (seed 621, 60 rows)
on 20 ulp draws of y. On every draw with a convergence warning it
asserts `se_explained == "convergence"` and a finite intercept SE. It
also asserts that some draw carries both the convergence warning and
the edge warning; all 20 do. rellib-r29 fails it on 20 of 20 draws
(se_explained "gen_extreme_value", intercept SE NaN); see the tests
block in section 4. The review measured 0.1092494 on this build.

### 6.3 Test-file fixes (punch item 4)

`test-separation-prior.R`: in "priors on every coefficient", the fit's
warnings are captured and asserted absent (no `suppressWarnings()`).
`sepp_data(k)` now perturbs x as well as z, so the centered-Intercept
sub-test fits new data on each draw. `test-se-precedence.R`: spacing.

### 6.4 Two pre-existing cases (punch items 3 and 5)

`dev/sedrop-gamma.R`, d-sep-linear-prior's data, both builds:

<!-- gen:gamma -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
A gamma(0.5, 1): conv 0  warnings [ frmtmb_prior_unbounded,frmtmb_separation ]
             Estimate Est.Error
Intercept -0.07622237       NaN
z          6.18892349       NaN
  objective (negative log posterior) at the fit: 13.404544
  slope 1      best objective 35.229201
  slope 0.01   best objective 67.077023
  slope 0.0001 best objective 65.276820
  slope 1e-08  best objective 60.676742
  slope 1e-16  best objective 51.466402
  slope 1e-64  best objective -3.795640
A2 gamma(2, 1): conv 0  warnings [ frmtmb_prior_unbounded,frmtmb_separation ] objective 10.01311425 
            Estimate Est.Error
Intercept -0.1104679       NaN
z          6.9296412       NaN
B uniform(-5, 5)         conv 0 est -0.02543934, 5.00000000 se NaN,NaN objective 9.630537903 warnings [frmtmb_prior_unbounded,frmtmb_prior_unbounded,frmtmb_separation]
B flat, lb = -5, ub = 5  conv 0 est -0.02543934, 5.00000000 se NaN,NaN objective 7.327952810 warnings [frmtmb_separation]

frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib/frmtmb 
A gamma(0.5, 1): conv 0  warnings [ frmtmb_prior_unbounded,frmtmb_separation ]
             Estimate Est.Error
Intercept -0.07622237       NaN
z          6.18892349       NaN
  objective (negative log posterior) at the fit: 13.404544
  slope 1      best objective 35.229201
  slope 0.01   best objective 67.077023
  slope 0.0001 best objective 65.276820
  slope 1e-08  best objective 60.676742
  slope 1e-16  best objective 51.466402
  slope 1e-64  best objective -3.795640
A2 gamma(2, 1): conv 0  warnings [ frmtmb_prior_unbounded ] objective 10.01311425 
            Estimate Est.Error
Intercept -0.1104679  0.562852
z          6.9296412  1.896985
B uniform(-5, 5)         conv 0 est -0.02543934, 5.00000000 se 0.4621379,      NaN objective 9.630537903 warnings [frmtmb_prior_unbounded,frmtmb_prior_unbounded,frmtmb_warning]
B flat, lb = -5, ub = 5  conv 0 est -0.02543934, 5.00000000 se NaN,NaN objective 7.327952810 warnings [frmtmb_separation]
```
<!-- /gen:gamma -->

- A, `gamma(0.5, 1)` on the slope: both builds stop at code 0 at slope
  6.189 with objective 13.40. Holding the slope and re-fitting the
  intercept, the objective at slope 1e-64 is -3.80, below the fit's:
  the penalized objective is unbounded as the slope nears 0, where the
  density is infinite.
  - The lane build before the bounded-above rule gave no verdict there
    (finite SEs 0.5265 and 1.7025; the review's
    `dev/sedrop-rev-probe-lane.log`). That moved the fit from warned to
    silent, a regression.
  - With the rule (`sep_prior_stops()` refuses a density infinite at an
    end), the lane build gives 0.88.0's separation verdict again, both
    SEs NaN, as the block above shows for both builds. Its text is
    still wrong for this fit; the defect is filed MEDIUM.
- A2, `gamma(2, 1)` on the slope (zero at 0, bounded): the lane build is
  quiet apart from the prior's lower-bound note, at code 0, slope 6.930,
  with SEs 0.5629 and 1.8970. 0.88.0 warns separation, both SEs NaN.
  The test checks those SEs against the penalized Hessian on 20 draws.
- B, `uniform(-5, 5)` and a flat prior with `lb = -5, ub = 5`: the same
  objective up to the constant `log 10` (9.6305 against 7.3280), the
  same estimates (slope at the bound 5). The lane build gives uniform()
  the bound verdict (intercept SE 0.4621) and the flat-with-bounds
  spelling the separation verdict (both SEs NaN). 0.88.0 gives both the
  separation verdict. Filed LOW: the lane made the two spellings
  disagree.

### 6.5 Reruns (driver 2)

The [JOIN] sample on the final build:

<!-- gen:join2 -->
```
frmtmb versions in the lane rows: 0.88.0 

== DEFECT 205 draws (0.88.0 rows 205 , lane rows 205 )
               outcome 0.88.0 lane
         CORRECT-QUIET      5   10
       CORRECT-REFUSED      5    5
        CORRECT-WARNED      6    6
       SE-WRONG-SILENT      6    6
       SE-WRONG-WARNED     27   22
          SHORT-SILENT     43   43
          SHORT-WARNED     71   71
              UNSCORED     37   37
 WRONG-REFUSED-RIGHTLY      5    5

== CONTROL 151 draws (0.88.0 rows 151 , lane rows 151 )
       outcome 0.88.0 lane
 CORRECT-QUIET    151  151

== changed draws: 5 
                 id k     outcome.088  outcome.lane          wcls.088 wcls.lane
 d-sep-linear-prior 0 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 1 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 2 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 3 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>
 d-sep-linear-prior 4 SE-WRONG-WARNED CORRECT-QUIET frmtmb_separation      <NA>

== draws worse than 0.88.0's (or moving to or from an unranked outcome): 0 

== controls warned: 0.88.0 0 of 151 ; lane 0 of 151 
JOIN COMPARE DONE
```
<!-- /gen:join2 -->

Every core test file, one process each:

<!-- gen:files2 -->
```
frmtmb files=380 pass=34628 fail=0 error=0 skip=15 warn=0
FILES DONE ran 380 of 380
lib lines not naming the lane's frmtmb:
0
```
<!-- /gen:files2 -->

Every suite in one session:

<!-- gen:sessions2 -->
```
frmtmb SESSION frmtmb forward files=380/380 pass=34628 fail=0 err=0 skip=15 warn=0
frmtmb.coupling SESSION frmtmb.coupling forward files=11/11 pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam SESSION frmtmb.eam forward files=35/35 pass=1869 fail=0 err=0 skip=3 warn=0
frmtmb.latent SESSION frmtmb.latent forward files=14/14 pass=704 fail=0 err=0 skip=2 warn=0
frmtmb.learn SESSION frmtmb.learn forward files=16/16 pass=550 fail=0 err=0 skip=2 warn=0
frmtmb.ode SESSION frmtmb.ode forward files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample SESSION frmtmb.sample forward files=93/93 pass=4783 fail=0 err=0 skip=1 warn=0
frmtmb.spatial SESSION frmtmb.spatial forward files=8/8 pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival SESSION frmtmb.survival forward files=16/16 pass=833 fail=0 err=0 skip=0 warn=0
LEAK lines without a bracketed tag:
0
LEAK lines from the two new test files:
0
frmtmb lib lines in the sessions:
      9 lib: frmtmb 0.88.0 C:/Users/adf44/source/r/wt-sedrop-lib
```
<!-- /gen:sessions2 -->

OpenBLAS with LAPACK, the two changed test files:

<!-- gen:ob2 -->
```
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.26-lapack  BLAS:   LAPACK:  
RESULT test-se-precedence.R pass=204 fail=0 error=0 skip=0 warn=0 13.7s
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.26-lapack  BLAS:   LAPACK:  
RESULT test-separation-prior.R pass=491 fail=0 error=0 skip=0 warn=0 4.7s
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.32-lapack  BLAS:   LAPACK:  
RESULT test-se-precedence.R pass=204 fail=0 error=0 skip=0 warn=0 12.8s
R: C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/ciharden-out/Rob0.3.32-lapack  BLAS:   LAPACK:  
RESULT test-separation-prior.R pass=491 fail=0 error=0 skip=0 warn=0 4.6s
```
<!-- /gen:ob2 -->

R CMD check --as-cran of core:

<!-- gen:check2 -->
```
Status: 1 NOTE
* checking HTML version of manual ... [29s] NOTE
Skipping checking math rendering: package 'V8' unavailable
--
Status: 1 NOTE
```
<!-- /gen:check2 -->

### 6.6 Earlier acceptance rerun on the final build

After the `sep_held()` install, these were rerun: d-sep-linear-prior
(CORRECT-QUIET 20 of 20, `sep-corpus` block in section 2), the twins
(`sep-twin`), `dev/sedrop-probe1.R` (`probe1`), run R2 (`r2-after`), and
both new test files on both builds (`tests`). Each block was regenerated.

## Class names

No new raise of a class in the design's rename table. The nonlinear
alias warning and the family warnings keep their classes (none of their
own); lane cert renames.

## What I did not do

- Option B4 (the convergence switch): out of scope, kept.
- A user bound (lb/ub with no density) on a separating coefficient is
  still not read as stopping the direction; the brief asks about priors.
- No fixture for the Royston-Parmar check beside a group sd at 0.
- The extension suites ran against the base build's extensions, which
  this lane does not change; no extension was reinstalled.
- OpenBLAS: the two new files ran on the lane build only. The rellib-r29
  arm was not rerun under OpenBLAS; its failures are shown under the
  reference BLAS (section 4).
- Item 3 was settled by reading the code. I ran no fit for it, because
  the reading found no whole-fit drop of SE verdicts besides the ones
  already listed (the B4 switch and lane dcert's separation-with-code
  item).

## Files

Shipped:
- `R/se-check.R`: `se_explained_pars()`, `se_report()`, new
  `se_explain()`, `se_lp_pars()`; `sep_certificate()`,
  `sep_column_cert()` (`skip`), `sep_null_space()` (`G0`), new
  `sep_prior_free()`, `sep_prior_stops()`, `sep_prior_kinds`, new
  `sep_held()` (and `sep_certificate(prior = )`); `separation_check()`'s
  roxygen, its call of `sep_held()` and its message for a held
  separation.
- `R/fit.R` (shared; lane cert owns `nl_flat_message()`): the caller of
  `nl_flat_message()` in `frm()` (2 lines) and `nl_flat_message()`'s
  return (`msg <-` with the continuation lines re-indented, and the
  `structure(msg, pars = )` return).
- `R/fit-end.R`: `fit_end_checks()`'s hook call.
- `R/families.R`: `zoi_beta_fit_check()`, `xbeta_fit_check()`,
  `ord_fit_check()`, `mixture_ord_ident_check()`,
  `mixture_ord_degenerate_check()` (one `se_explain()` call each before
  the warning).
- `R/families-extreme.R`: `frechet_fit_check()`, `gev_fit_check()`.
- `R/families-ordbeta.R`: `ordbeta_fit_check()`.
- `R/thres.R`: `thres_fit_check()`.
- `NEWS.md`: a new top `# frmtmb (development version)` section,
  "Standard errors", three BREAKING bullets.
- `tests/testthat/test-se-precedence.R`,
  `tests/testthat/test-separation-prior.R` (new).

dev/ (not shipped): `dev/sedrop-*` scripts and logs, `dev/sedrop-out/`,
`dev/sedrop-corpus/` (the corpus copy), `dev/sedrop-check/`.

## Backlog lines

Under "## Filed in design round d089 (2026-12-08)", "### From lane
dcert", item **"A family fit check or the nonlinear flat message
removes every lost-SE verdict, not only its own parameters."**:

    CLOSED in round R1 (lane sedrop): each verdict records the parameters it names (se_explain()) and se_report() drops only those; run R2 boundary message 20 of 20 beside the alias (0.88.0: 0 of 20).

Under "## Filed at the 0.85.0 release (2026-11-30)", "### From lane
nlpole", item **"MEDIUM. The linear separation certificate ignores a
prior."**:

    CLOSED in round R1 (lane sedrop): the certificate is sought only among directions no proper prior moves (sep_prior_free()); d-sep-linear-prior CORRECT-QUIET on 20 of 20 (0.88.0: SE-WRONG-WARNED 20 of 20); no-prior twin still warns 20 of 20.

New items, under "## Filed in round R1" (placement as the consolidation
decides), "### From lane sedrop":

- MEDIUM. **A prior whose density is infinite at an edge of its
  support has no check: the penalized objective is unbounded, and the
  fit can stop at a local mode.** `bernoulli()` `y ~ z`, `y = z > 0`
  (100 rows, seed 801), `gamma(0.5, 1)` on the slope, no bound: code 0
  at slope 6.189, objective 13.40. With the slope held at 1e-64 and the
  intercept re-fitted, the objective is -3.80, and it falls without
  bound as the slope nears 0 (log density `-0.5 log b`).
  `box_end_density()` and the open-end rescue act only where a bound
  sits at that end. On these data the fit is warned only because the
  separation verdict fires (0.88.0, and this round's rule, which leaves
  such a prior out of `sep_prior_stops()`), and that warning's text
  (the likelihood rises without end) is wrong for it. On data that are
  not separated, nothing is said. Pre-existing; not caused by this
  round.
- LOW. **A flat prior with `lb`/`ub` on a separating coefficient and
  `uniform()` with the same bounds get different verdicts.** Same data,
  slope bounded to [-5, 5]: the objectives differ by the constant
  `log 10` (9.6305 against 7.3280), and both fits stop at slope 5.
  `uniform(-5, 5)` gets the bound verdict (intercept SE 0.4621, slope
  "bound"). `set_prior("", class = "b", lb = -5, ub = 5)` gets the
  separation verdict, with both SEs NaN. The separation certificate
  reads a prior's density but not a user's bound.

Not a new item: scope item 3 (other verdicts with a blanket drop),
read in core and the eight extensions (section 3), with no fit run for
it: the only whole-fit drops of SE verdicts left are
`se_explained = "convergence"` (option B4, which the user kept) and the
separation with a non-zero code (lane dcert's MEDIUM item, already
filed, lane cert's). The Royston-Parmar fit-end warnings also dropped
every SE verdict under 0.88.0, through the same handler. That is a case
of the item closed above, closed by the same change. No fit was run for
it, so it gets no line of its own.

## Commit message

    frmtmb: a verdict explains only its own SEs; separation reads priors

    se_explained_pars() returned family = TRUE whenever a family's
    fit-end check warned, or the nonlinear warning that coefficients are
    not identified fired, and se_report() then dropped every lost
    standard error but a bound-held one, so a second verdict on the same
    fit was not given. y ~ a + b + c * x, a ~ 1 + (1 | g), no group
    effect (seed 79, 240 rows, 15 groups, 20 ulp draws of x): the alias
    warning and no boundary message for sd_g__a_Intercept on 20 of 20
    draws; now the boundary message on 20 of 20 beside the alias
    warning, the same as the model without the alias. Each verdict now
    records the outer parameters it is about (se_explain()):
    nl_flat_message() returns the coefficients it names, and each core
    family fit-end warning (frechet, gen_extreme_value, ordbeta,
    zero_one_inflated_beta, xbeta, thres() thresholds, ordinal disc,
    ordinal mixtures) names its dpars, thresholds or, where its text
    says no standard error of the fit is usable, every parameter.
    zero_one_inflated_beta() with 0s and no 1 and a group sd at 0
    (seeds 1 and 4 of 1 to 6): the boundary message is back. A hook
    that names nothing (another package's family; frmtmb.survival's
    Royston-Parmar check) explains nothing.

    The linear separation certificate proved separation from the data
    alone. With normal(0, 2) on the slope of y ~ z, y = z > 0 (100
    rows, seed 801), the penalized objective has a maximum and the fit
    converges at code 0, but it warned frmtmb_separation and dropped
    both standard errors on 20 of 20 ulp draws of z (corpus case
    d-sep-linear-prior: SE-WRONG-WARNED 20 of 20). A direction along
    which a proper prior's density moves, where that log density is
    bounded above, gives the objective a finite maximum along it: the
    log-likelihood stays below its limit, and the log density goes to
    minus infinity or leaves its support. Such priors are every density
    but flat and but a gamma or beta with a shape below 1, which is
    infinite at an end; a centered Intercept's offset counts. So the
    certificate is now sought only among the directions no such prior
    moves (sep_prior_free(), sep_prior_stops()). gamma(0.5, 1) on the
    slope still gets the separation warning, as on 0.88.0: its objective
    is unbounded as the slope nears 0 (-3.80 at slope 1e-64 against
    13.40 at the stop, 6.19). gamma(2, 1) is quiet at code 0, its SEs
    those of the penalized Hessian on 20 of 20 draws. The case is CORRECT-QUIET on
    20 of 20, its SEs within 4.2e-15 to 1.4e-14 of the reference. With
    no prior, with normal(0, 2) on another coefficient w only, or with a
    prior on the centered Intercept alone, the warning stays (20 of 20
    each).

    A prior can hold a separation too weakly to measure. With
    normal(0, s) on that slope, from s = 1e5 the likelihood is flat to
    rounding at the penalized maximum, and the standard-error check lost
    the slope as "limit". It kept the intercept's standard error, 89
    percent low at s = 1e7 and 99 percent at 1e8, under a warning that
    said the other standard errors were kept (0.88.0 dropped both under
    separation). Where a prior blocks every certificate but the data
    alone certify one, and the check finds no curvature on a coefficient
    that direction moves, the fit is now told that only the prior holds
    those coefficients (sep_held()), and their standard errors are
    dropped. Over 5 ulp draws per scale, s = 1e3 and 1e4 stay quiet with
    standard errors within 8.5e-9 and 2.7e-5 of the penalized Hessian's;
    s = 1e5 to 1e8 name (Intercept) and z and drop both, on 20 of 20.

    The old fit-end hook handler set se_explained to the family's name
    on any warning. That overwrote the convergence switch, so a fit that
    stopped short had its standard errors checked anyway, and every one
    was dropped as "explained". gen_extreme_value(link_xi = "identity"),
    seed 621: the intercept's standard error was NaN beside the
    convergence warning. It is now the stop's, 0.1092494, with
    se_explained "convergence", pinned on 20 ulp draws.
