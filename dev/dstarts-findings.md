# Lane dstarts: start, restart and escape paths (design round d089)

Base bb39de74 (frmtmb 0.88.0). Phase 1a (static, sections 1 to 7) and
phase 1b (the join to lane dcorpus's corpus, section 8) are done.
Sections 1 to 7 are readings of the code or counts a script made from
it, plus the runs of section 6.1 and the reviewer's runs where cited;
a sentence there that says a path "can" do something is a reading.
Section 8 is runs.

## Files

| file | what | tracked |
|---|---|---|
| `dev/dstarts-inventory.R` | parses 169 R files of core and the 8 extensions; functions, call graph, sites, seeds, start slots | yes |
| `dev/dstarts-closure.R` | first look at the optimizer closure (superseded by the cut in dstarts-inventory.R) | yes |
| `dev/dstarts-heads.R` | first roxygen sentence of each candidate, for the triage | yes |
| `dev/dstarts-triage.R` | one decision per candidate; the completeness rules | yes |
| `dev/dstarts-merge.R` | joins the triage, the read rows and the measured columns | yes |
| `dev/dstarts-rules.R` | the replacement rules from the `concludes` column (punch round 1) | yes |
| `dev/dstarts-recur-table.R` | the recursion table from the reviewer's trace() logs (punch round 1) | yes |
| `dev/dstarts-nest-probe.R` | parameter names; independent skew-normal density check (punch round 1) | yes |
| `dev/dstarts-nest.R` | nested-quadrature runs against an independent integral (punch round 1) | yes |
| `dev/dstarts-nest-check.R` | accuracy of that integral at the escaped point (punch round 1) | yes |
| `dev/design-d089/dstarts-triage.tsv` | 551 decisions: path, helper, hook or out (with reason) | yes |
| `dev/design-d089/dstarts-rows-{A,B,C1,C2,D}.tsv` | the read columns of the 54 paths | yes |
| `dev/design-d089/dstarts-row-brief.md` | the brief the rows were read to | yes |
| `dev/design-d089/dstarts-inventory.tsv` | THE INVENTORY: 54 rows, 26 columns | yes |
| `dev/design-d089/dstarts-groups.tsv` | the taxonomy table | yes |
| `dev/dstarts-out/` | functions, edges, sites, candidates, hooks, logs | no (gitignored) |
| `dev/dstarts-{inventory,triage,merge}.log` | the logs the numbers below come from | no |

Rebuild, from the worktree root, each Rscript alone in its command:
`Rscript dev/dstarts-inventory.R`, `Rscript dev/dstarts-triage.R`,
`Rscript dev/dstarts-merge.R`, `Rscript dev/dstarts-rules.R`. These read
no library; base R only, plus read-only `git log -S` and
`git show bb39de74:dev/test-backlog.md`. `dev/dstarts-nest.R` and
`dev/dstarts-nest-check.R` fit models on rellib-r29.

## Punch round 1 (review `dev/reviews/2026-12-09-dstarts.md`, FIX)

| item | what changed |
|---|---|
| 1 MAJOR | the nested-quadrature item reproduced by my own runs against an independent integral (section 6.1) and refiled HIGH |
| 2 | the quantile_elf() item states what the reviewer's runs showed (section 6) |
| 3 | rule 6 "decides that a stop is final"; se_boundary_stop, grad_verdict, grad_headroom, separation_check, ald_cens_sep, ald_local_message are helpers of check_convergence(), autoscale_fit_boundary of autoscale_route_b() |
| 4 | out reasons of update() and drop1() corrected: cold full fits (also section 4.3) |
| 5 | mixture_swap_inner, _candidates, _assignments, _signal are helpers of mixture_starts(); G6 and totals regenerated |
| 6 | "six thresholds" replaced by the generated list of 14 replacement rules (section 3) |
| 7 | the recursion claim replaced by the measured table (section 4.2) |
| 8 | column count corrected to 26 |

## 1. How the list was built, and why it is complete

### The parse (dev/dstarts-inventory.R, log dev/dstarts-inventory.log)

- 169 files (core 96; coupling 6, eam 16, latent 7, learn 14, ode 5,
  sample 13, spatial 5, survival 7). 3876 top-level functions, no
  duplicate `package::name`. 10793 call edges (9639 calls, 1154
  references by name or string), resolved to the caller's own package
  first, then core.
- Sites inside functions: 12 optimizer calls (`nlminb`, `optim`,
  `optimize`, `nloptr`, `bobyqa`, `uniroot`, ... ; 9 functions), 6
  `optimHess` calls, 17 tape builds (`MakeADFun`), 139 objective
  evaluations (`x$fn(`, `x$gr(`, `x$he(`), 205 start assignments (a
  target named `par`, `start*`, `init*`, `last.par*`, ...), 263 calls of
  a function-valued formal argument (a closure such as `run()`), 24
  writes of a stop's code or of route (b)'s reported point
  (`x$convergence <-`, `convergence =`, `x$prefit_point <-`).
- Parse coverage: 242 `function` keywords lie outside every listed
  top-level definition. All are lambdas in tables (covstruct.R 109,
  links.R 66, ad-env.R 20, start-ls.R 17, spatial car.R 10 and spde.R 9,
  sample.R 4, autocor-seam.R 3, eam lba.R 2 and rdm.R 2). The script
  checks every optimizer call, `optimHess` and `MakeADFun` in every file
  against the listed definitions: no site is unattributed.

### The seeds (union = 521 candidates)

| seed | functions |
|---|---|
| name matches `start\|restart\|retry\|escape\|settle\|multi\|jitter\|probe\|refit\|second\|anchor\|pole\|wall` | 199 |
| direct optimizer call | 9 |
| reaches an optimizer call, closure of callers cut at frm() and fit_assembled() | 100 |
| start assignment | 132 |
| objective evaluation | 82 |
| tape build | 15 |
| calls frm() or fit_assembled() | 13 |
| calls a function-valued formal | 144 |
| writes a stop's code or route (b)'s point | 16 |

The cut matters: without it every caller of frm() joined the closure
(470 functions), and with `optimHess` counted as an optimizer every
post-fit Hessian reader joined (388).

### The triage (dev/dstarts-triage.R, log dev/dstarts-triage.log)

Every candidate gets exactly one decision; the script stops on an
undecided one. 12 functions the seeds did not reach were added by
reading (check_convergence, check_map_unbounded, gp_end_warn,
fit_end_checks, open_end_failed, open_end_hold, obj_state_at,
mo_search_terms, autoscale_decide, autoscale_note_unscaled,
elf_quad_route, prior_conflict_message), and 9 helpers the row readers
found (ald_quantile_search, ald_scale_search, ald_global_case,
ald_case_one, gp_marginal_joint, gp_marginal_alts, quad_keep_best,
frechet_fit_check, gev_fit_check). Punch round 1 added 9 more: the 5
stop-final verdicts check_convergence() reads and route (b)'s boundary
verdict (se_boundary_stop, grad_verdict, separation_check,
ald_cens_sep, ald_local_message, autoscale_fit_boundary) and four
mixture swap helpers (mixture_swap_inner, which writes the inner start
`last.par.best` at R/mixture-starts.R:543, mixture_swap_candidates,
mixture_swap_assignments, mixture_swap_signal); grad_headroom moved
from out to a helper of check_convergence(). Result: 54 paths, 131
helpers, 16 start-hook functions, 350 out with a reason (551 rows).

### Completeness rules (generated, dev/dstarts-triage.log)

```
rule 1, direct optimizer call: 9 functions, 9 in the inventory, 0 out, 0 undecided
rule 2, calls optimize_obj() or run_optimizer(): 21 functions, 20 in the inventory, 1 out, 0 undecided
rule 3, calls a fit closure: 13 functions, 10 in the inventory, 3 out, 0 undecided
rule 4, tape build: 15 functions, 6 in the inventory, 9 out, 0 undecided
rule 5, callers of frm() or fit_assembled(): 13 functions, 3 in the inventory, 10 out, 0 undecided
check_convergence() verdict callees: separation_check, keep_missing, ald_cens_sep, se_boundary_stop, conv_headroom, grad_verdict
rule 6, decides that a stop is final: 22 functions, 19 in the inventory, 3 out, 0 undecided
```

Rule 6 (punch round 1): a function that writes a stop's code or route
(b)'s reported point (the 24 `code_set` sites, 16 functions), and every
function check_convergence() calls on the right of an assignment to one
of its verdicts (`sep`, `bstop`, `ald_ok`, `room`, `at_max`, `gp_ok`,
`v`), found by parsing check_convergence(). Its 3 outs: keep_missing()
(an error handler), print.frmtmb_allfit() and diagnose(), which copy a
code and decide nothing.

The one "out" of rule 2 is fit_assembled() itself (the orchestrator,
section 4). Rule 3's outs are two ODE solvers (`run` is an ODE step)
and boot_refits() (a user-level bootstrap). Rule 4's outs are sampler
objectives, post-fit tapes and two SE-check tapes. Rule 5's outs are
user-level refits (anova, influence, refit with a template; update and
drop1 as cold full fits; frm_multiple; the sampler's assembly) and two
name references. So every call to the
outer optimizer, every tape build, every whole-model refit and every
closure refit is reached from a listed path or is out with a reason.

What the rules cannot see: a start chosen by a table entry that a path
calls through a slot. Those are counted separately (section 2.3).

### Scope boundary (a choice; the reviewer may contest it)

- In: anything that chooses or changes the outer start, refits from
  another point, decides which point and code a stop reports, or probes
  the objective at the end of a fit and warns that the fit is short
  (G10). The brief names "probes a boundary or a limit"; G10 holds the
  fit-end probes. The SE check's own probes (R/se-check.R, 18
  candidates) are out and left to lane dcert, because they move no fit.
- Out: optimizer coordinates and units (opt_basis, opt_coords,
  *_units; lane dcond), standard errors (lane dcert), user-level refits
  (anova, influence and refit pass a template and switch some paths
  off; update and drop1 run cold full fits through every path; section
  4.3), and the sampler's initial values.
- check_convergence() and conv_headroom() are in G9 only for the part
  that decides a stop is final; lane dcert owns the verdicts.

## 2. The inventory

`dev/design-d089/dstarts-inventory.tsv`, one row per path, 26 columns.
Measured columns: group, key, file_line, lines, helpers, lines_with_helpers,
helper_names, callers, classes_raised (string constants `frmtmb_*` in
the path's and its helpers' bodies, base classes excluded), n_classes,
tests_by_grep (test files of core and the extensions naming the path, a
helper or one of its classes), n_test_files, added_in (`git log -S'<name>
<- function' --reverse`), open_backlog_by_grep (items of
`git show bb39de74:dev/test-backlog.md` naming the path or a helper and
carrying no closing word; 512 of 1068 items pass that text rule, a
superset of the 179 open the 2026-12-05 triage counted, so this column
over-reports). Read columns: trigger_code, trigger_words, searches,
concludes, reports, model_classes, tests_read, origin,
open_residues_read, assumes, undoes, notes.

The read columns were filled by five readers (one per group set) to
`dev/design-d089/dstarts-row-brief.md`; each cites file:line. I checked
by reading the claims filed in section 6; the rest are the readers'.

### 2.1 Per path (generated, dev/dstarts-merge.log)

Columns: group, path, own lines, lines with helpers, classes, test files
by grep, open backlog items by grep.

```
G1 frmtmb.latent::hmm_warn_symmetric_start 21 21 0 0 0
G1 make_start 139 217 0 4 1
G1 nl_domain_start 69 69 0 0 0
G1 prior_nl_starts 15 15 0 1 0
G1 prior_start_inside 26 26 0 0 1
G1 start_ls_plan 11 108 0 2 0
G1 unit_theta_start 26 26 0 0 0
G2 autoscale_choose 59 72 3 9 3
G2 autoscale_prefit 49 214 2 4 2
G2 autoscale_route_b 75 229 0 1 1
G2 autoscale_starts 75 103 4 9 0
G3 fit_recovery_starts 52 115 1 3 0
G3 open_end_rescue 51 208 0 1 0
G3 optimizer_from_best 25 25 0 1 0
G4 natural_finish 23 23 0 1 0
G4 newton_polish 235 235 0 3 5
G4 nl_basis_descent 44 44 0 1 0
G4 optimize_obj 127 186 0 12 1
G5 escape_stationary 284 465 0 4 0
G5 mo_search 140 181 0 4 2
G5 nl_fit_off_saddle 142 259 1 4 1
G5 prior_conflict_escape 70 84 1 2 0
G5 quad_sd_up_escape 17 17 0 0 0
G5 sd_up_escape 19 61 0 3 0
G5 smooth_sd_refit 65 82 0 1 0
G6 frmtmb.latent::hmm_starts 164 313 1 2 0
G6 frm_allfit 61 106 2 9 1
G6 mixture_starts 206 502 2 5 2
G6 nl_sign_probe 158 321 8 24 3
G7 ald_polish 238 992 0 1 0
G7 elf_sawtooth_mark 10 132 0 0 0
G7 elf_scan_late 15 15 1 1 1
G7 gp_second_descent 64 64 0 0 0
G7 gp_start_scan 132 900 0 4 3
G7 nl_pole_escape 248 789 7 17 1
G7 nl_pole_escape_on 23 23 0 0 0
G8 elf_quad_attempt 27 33 0 1 0
G8 importance_fit 157 339 0 1 1
G8 quad_fit 224 237 2 6 3
G8 quad_nest_fit 134 243 2 3 1
G8 quad_settle 150 167 2 3 2
G9 check_convergence 252 549 2 14 6
G9 check_map_unbounded 33 33 1 1 0
G9 conv_headroom 66 114 0 0 0
G9 nonfinite_not_converged 14 14 0 1 0
G9 run_optimizer 38 82 0 1 0
G10 fit_end_checks 44 44 1 2 0
G10 frechet_ridge_gain 34 70 2 1 0
G10 gev_xi_slope 14 58 2 0 0
G10 gp_end_warn 22 22 1 2 1
G10 mi_laplace_note 74 74 1 2 0
G10 mixture_ord_degenerate_check 98 98 1 0 0
G10 nl_flat_message 110 110 0 1 0
G10 nl_limit_message 109 109 0 1 0
```

Paths no test file names by grep (name, helper or class): 11,
hmm_warn_symmetric_start, nl_domain_start, prior_start_inside,
unit_theta_start, quad_sd_up_escape, elf_sawtooth_mark,
gp_second_descent, nl_pole_escape_on, conv_headroom, gev_xi_slope,
mixture_ord_degenerate_check. A test can still reach them through frm();
the readers' `tests_read` column names the behavioral tests where they
found one.

A class count of 0 means no `frmtmb_*` class string in the bodies: the
path is silent, writes a field on `fit$opt`, or raises a condition
through another function (escape_stationary, for example, reports
through `opt$stationary_escape`). Several warnings carry only the base
class (nl_flat_message's at R/fit.R:2201, check_map_unbounded's code-1
warning, the importance ESS warning; rows-D reader). Lane dcert counts
these.

### 2.2 Packages

52 of the 54 paths are in core. The extensions contribute two
(frmtmb.latent: hmm_starts, user-invoked; hmm_warn_symmetric_start) and
otherwise only start slots (2.3). No extension calls the optimizer: the
9 direct optimizer sites are all in core.

### 2.3 Start hooks: starts chosen by a table

16 hook functions (135 lines): thres_start, ordbeta_starts,
dm_phi_start, simplex_phi_start, mixture_mu_start,
mixture_ord_start_spread, mixture_ord_shared_start, autocor_start,
gp_start, hsgp_start, rr_start, car_start, sar_start, spde_start,
ddm_ndt_init_time, ddm_st_init_time.

Slots named in a call (`slot = ...`), all files (generated,
dev/dstarts-out/hooks.tsv):

```
      init_dpars            inits          restart            start 
              62                8                1               55 
start_degenerate     start_spread      start_swaps           starts 
               1                1                1                3 
      stationary 
               6 
```

This is a raw count of the argument name, so it over-counts: some
`start` slots are index layouts (`thres_layout`) and `restart` is
diagnose()'s. The start-choosing ones: 62 family `init_dpars` (50 core
families and 12 extension families), 8 frmtmb.learn `inits` (passed on
as `init_dpars`), 23 block `start` slots in registry tables (covstruct.R
19, autocor-seam.R 1, spatial 3), the ordinal mixture's
`start_spread`, `start_degenerate` and `start_swaps`, and 3 of the 6
`stationary` slots, which drive escape_stationary(): skew_normal's
declaration (R/families.R:4835) and the two that pass it on, mixture()
(R/families.R:7035) and hmm() (frmtmb.latent hmm.R:525). The other 3
are quad_fit()'s record and the hidden Markov chain's stationary
distribution. make_start() reads the
`init_dpars`, `stationary` and `start_spread` slots; the block `start`
slots and `extra_pars` (thresholds) are read at frame build
(R/frame.R:5728, 5737, 4279-4280) into `frame$par_template`, which
make_start() copies (rows-A reader).

## 3. Taxonomy

Generated (dev/dstarts-merge.log, dev/design-d089/dstarts-groups.tsv).
`lines` counts the paths and their helpers; `classes` counts distinct
`frmtmb_*` classes named in those bodies.

| group | mechanism | paths | helpers | lines | classes | paths |
|---|---|---|---|---|---|---|
| G1 | cold start from the data | 7 | 4 | 482 | 0 | frmtmb.latent::hmm_warn_symmetric_start, make_start, nl_domain_start, prior_nl_starts, prior_start_inside, start_ls_plan, unit_theta_start |
| G2 | warm start through a change of scale | 4 | 12 | 618 | 6 | autoscale_choose, autoscale_prefit, autoscale_route_b, autoscale_starts |
| G3 | recovery after an optimizer failure | 3 | 6 | 348 | 1 | fit_recovery_starts, open_end_rescue, optimizer_from_best |
| G4 | same-point restart, second descent, Newton polish | 4 | 4 | 488 | 0 | natural_finish, newton_polish, nl_basis_descent, optimize_obj |
| G5 | directional escape (stationary point, boundary) | 7 | 12 | 1149 | 2 | escape_stationary, mo_search, nl_fit_off_saddle, prior_conflict_escape, quad_sd_up_escape, sd_up_escape, smooth_sd_refit |
| G6 | dispersed multi-start | 4 | 25 | 1242 | 13 | frmtmb.latent::hmm_starts, frm_allfit, mixture_starts, nl_sign_probe |
| G7 | family-specific global search | 7 | 46 | 2915 | 8 | ald_polish, elf_sawtooth_mark, elf_scan_late, gp_second_descent, gp_start_scan, nl_pole_escape, nl_pole_escape_on |
| G8 | integration-rule re-anchoring | 5 | 11 | 1019 | 4 | elf_quad_attempt, importance_fit, quad_fit, quad_nest_fit, quad_settle |
| G9 | stop acceptance | 5 | 9 | 792 | 3 | check_convergence, check_map_unbounded, conv_headroom, nonfinite_not_converged, run_optimizer |
| G10 | fit-end probe that reports only | 8 | 2 | 585 | 7 | fit_end_checks, frechet_ridge_gain, gev_xi_slope, gp_end_warn, mi_laplace_note, mixture_ord_degenerate_check, nl_flat_message, nl_limit_message |
| total | | 54 | 131 | 9638 | 40 | |

Plus the 16 hook functions (135 lines). So about 9,800 lines of the
package choose, change or judge an outer start or stop. G7 alone, four
family-specific searches (gp, nonlinear poles, asym_laplace, the
quantile_elf sawtooth), is 2,915 lines, 30 percent.

### Two paths that do one thing for different model classes (by reading)

- **Log sd up from near zero, three times.** sd_up_escape() (Laplace),
  quad_sd_up_escape() (one-block quadrature; shares sd_up_start()) and
  smooth_sd_refit() (a smooth's sd, which log_sd_theta_index() also
  hands to sd_up_escape()). Acceptance differs: any decrease for the
  two escapes, a gain above grad_tol for the smooth refit (rows-B).
  importance_fit() runs sd_up_escape() on its Laplace warm start only.
- **Jittered multi-start, twice.** mixture_starts() (in the fit; private
  stream, seed 20261111, sd 0.5 in design units, default 0 starts) and
  hmm_starts() (user-invoked; session random stream, sd 2 in standard
  errors, default 8 whole refits through update(); rows-C1).
- **Re-anchoring an integration rule, three times.** quad_settle()
  (absolute 1e-5, radius Inf, 10 rounds), quad_nest_fit()'s loop
  (relative 1e-8, radius 1 doubling, 25 rounds) and importance_fit()
  (move below 1e-3 or gradient below grad_tol) (rows-D).
- **Choose among scale routes, twice, with two thresholds.**
  autoscale_choose() keeps the seeded fit on a relative gain of 1e-8;
  autoscale_starts() asks a start for an absolute gain of grad_tol =
  1e-3 (rows-A).
- **Refit a nonlinear model from other starts, three times.**
  nl_fit_off_saddle() (deterministic saddle starts), nl_sign_probe()
  (every sign pattern) and nl_pole_escape() (beyond each pole). All go
  through `run()` = fit_assembled(); they are gated differently
  (`options(frmtmb.nl_sign_probe)` gates only the sign probe; the pole
  escape reads `nl_starts`; rows-C1).
- **Restart from the best point seen, twice.** optimizer_from_best()
  (TMB's last.par.best, on an optimizer error) and escape_track() (the
  lowest finite point of an escape run).
- **Run again from the stop in other coordinates, three times.** The
  restart loop of optimize_obj() (same coordinates), natural_finish()
  (natural coordinates after "false convergence" in the basis) and
  nl_basis_descent() (a basis that whitens the body's Jacobian).

### The acceptance rules

Generated by `dev/dstarts-rules.R` (log `dev/dstarts-rules.log`) from
the `concludes` column: each rule is a pattern typed in the script, and
the paths that state it are found by the script. 14 acceptance rules,
every one carried by at least one path. Rules 1 to 11 decide when a
later point replaces a fit; rules 12 to 14, and check_convergence()
under rule 11, replace nothing (12 relabels a restart's code, 13 ends a
loop, 14 orders candidates before any gain rule, and check_convergence()
accepts a stop):

```
 1. any decrease (strict, or a tie kept): natural_finish, optimize_obj, escape_stationary, mo_search, quad_sd_up_escape, sd_up_escape, nl_sign_probe, gp_start_scan
 2. 1e-10 relative: nl_basis_descent, optimize_obj, mo_search, gp_second_descent
 3. 1e-8 relative: autoscale_choose, nl_fit_off_saddle, quad_nest_fit
 4. Newton step: predicted gain > 1e-6 x fs: newton_polish
 5. grad_tol (1e-3) absolute: autoscale_starts, smooth_sd_refit, frm_allfit, elf_sawtooth_mark, elf_scan_late
 6. grad_tol x mean case weight: mixture_starts
 7. nl_probe_gain = max(1e-2, 1e-9 |f|): prior_conflict_escape, nl_sign_probe, nl_pole_escape
 8. quad_settle_tol = 1e-5 absolute: quad_fit, quad_settle
 9. 10 x the tape noise (route (b)): autoscale_route_b
10. grad_tol^2 x max(|ll0|, 1) (hmm_starts): frmtmb.latent::hmm_starts
11. min(conv_at_max_tol = 2e-5, grad_tol) plus 1e-12 relative (ald_polish): ald_polish, check_convergence
12. restart relabel: rel.tol x max(1, |f|) and x.tol move: optimize_obj
13. importance re-anchoring ends: move < imp_move_tol = 1e-3: importance_fit
14. tier before likelihood (mixture degeneracy tiers): autoscale_choose, mixture_starts
```

Rules 1 to 11 are the reviewer's list; 12 to 14 are the restart's
relabel, the importance loop's end and the mixture tiers. Matches that
replace nothing: frm_allfit() and the two elf scans use grad_tol to
mark a fit, check_convergence() uses rule 11 to accept a stop, and rules
12 to 14 as above. So 11 replacement rules, 14 acceptance rules. Paths
of G2 to G8 that state no rule: autoscale_prefit, fit_recovery_starts,
open_end_rescue, optimizer_from_best, nl_pole_escape_on and
elf_quad_attempt (each keeps the first run that returns, or keeps by a
rule of the path it calls).

## 4. Order and interaction

### 4.1 The call order of one frm() call (R/fit.R, by reading)

```
frm()                                              R/fit.R:1002
 |- elf_quad_route() -> elf_quad_attempt(fit_of)   G8 quantile_elf: rule first,
 |                                                    Laplace on frmtmb_quad_refused
 '- fit_of(): no nonlinear body -> run(start)       1176-1188
             nonlinear body -> nl_fit_probed(run)  R/par-template.R:1583
                 nl_fit_off_saddle  -> run() x (1 + saddle rounds)     G5
                 nl_sign_probe      -> run() from the best pattern     G6
                 nl_pole_escape_on  -> nl_pole_escape -> run() x <= 4  G7
                 nl_limit_message                                      G10
             then gp_end_warn (again), elf_scan_late                   G10, G7

run() = fit_assembled()                            R/fit.R:1392
  1 autoscale_starts_plans -> autoscale_starts     G2  each start = fit_assembled()
                                                       again (multistart = FALSE); RETURNS
  2 autoscale_decide -> autoscale_prefit           G2  a whole fit_assembled() on the
       verdict "choose" -> autoscale_choose            standardized frame; "choose" runs
                                                       two more fit_assembled(); RETURNS
       verdict TRUE -> template = pre-fit's point
  3 make_start (cold start, if no template)        G1  init_dpars, start_ls_plan,
                                                       unit_theta_start, prior_start_inside,
                                                       nl_domain_start, prior_nl_starts
  4 tape; one of
     a importance_fit                              G8  Laplace optimize, sd_up_escape,
                                                       re-anchor loop
     b Laplace:
        gp_start_scan                              G7  moves obj$par (gp() only)
        optimize_obj                               G4  run_optimizer (G9), on error
                                                       optimizer_from_best (G3), restart
                                                       loop, natural_finish, open_end_rescue
          on error: fit_recovery_starts -> optimize_obj per start        G3
        gp_second_descent                          G7
        nl_basis_descent      (not whitened beta, not a probe's refit)   G4
        prior_conflict_escape (cold start, announced, not whitened)      G5
     c quad_nest_fit                               G8
     d quad_fit: Laplace optimize, escape_stationary on Laplace,         G8
                 quad_settle
  5 if not importance:
        escape_stationary                          G5
        mo_search                                  G5
        qf$settle (one-block quadrature, if moved) G8
        newton_polish (Laplace only)               G4
  6 autoscale_route_b (pre-fit kept, plain Laplace, no prior, no bound,
                       nlminb)                     G2
  7 check_map_unbounded, nonfinite_not_converged   G9
  8 one-block quadrature: quad_sd_up_escape        G5
  9 Laplace: smooth_sd_refit -> newton_polish      G5, G4
             sd_up_escape    -> newton_polish      G5, G4
             mixture_starts  -> newton_polish      G6, G4
             prior_conflict_message
 10 ald_polish                                     G7 (also G4 and G9, rows-C2)
 11 announced, Laplace: nl_flat_message            G10
    se = TRUE: sdreport
    announced, Laplace: elf_sawtooth_mark          G7 (marks code 1, moves nothing)
 12 check_convergence (conv_headroom)              G9
 13 fit_end_checks (frechet, gev, ordinal mixture, ...), latres reports,
    gp_end_warn, mi_laplace_note, se_check         G10
```

### 4.2 Recursion and cost (runs by the reviewer)

By reading, a nonlinear model's fit is up to `1 + saddle rounds + 1 + 4`
calls of fit_assembled() from nl_fit_probed(), and each call can run the
autoscale starts or the pre-fit and its choice. Measured by the
reviewer with trace() counters (`dev/dstarts-rev-recur.R`,
`dev/dstarts-rev-recur2.R`, logs of the same names); the table is
generated from those logs by `dev/dstarts-recur-table.R` (log
`dev/dstarts-recur-table.log`). Counts per frm() call:

| fit (reviewer's run) | fit_assembled() calls | max depth | nlminb runs | autoscale pre-fits | autoscale choices |
|---|---|---|---|---|---|
| mm-binomial-seed11 (pole escape) | 2 | 1 | 11 | 0 | 0 |
| mm-binomial-seed11 nl_starts=FALSE | 1 | 1 | 1 | 0 | 0 |
| exp-gaussian-seed101 (sign probe) | 5 | 1 | 21 | 0 | 0 |
| mm-binomial-seed11 + (1\|g) on Vm, xb on K | 1 | 1 | 22 | 0 | 0 |
| linear control: y ~ x + z gaussian | 1 | 1 | 1 | 0 | 0 |
| exp-gaussian-seed101 + b1 ~ zs (zs sd 1e-4; autoscale) | 18 | 2 | 56 | 5 | 4 |
| mm-binomial-seed11 + K ~ xs (xs sd 1e-4; autoscale) | 4 | 2 | 24 | 2 | 0 |
| linear + zs autoscale control | 2 | 2 | 2 | 1 | 0 |

So the product happens when autoscale fires inside the nonlinear
refits (18 fit_assembled() calls and 56 nlminb runs against 5 and 21
without the badly scaled covariate). Without autoscale the nonlinear
fits made 1 to 5 fit_assembled() calls at depth 1 and 11 to 22 nlminb
runs; the linear control made 1. The product is not observed otherwise.
Phase 1b measures it per corpus case.

### 4.3 Gates that switch paths off for warm starts

`cold_start` (no `start`, no template) and `announce_start` (the user's
own call) gate prior_conflict_escape, the gp relinearized starts and the
mixture jitter's center (R/fit.R:1403-1416, 1864, 1903, 2148-2154).
refit(), influence(), anova()'s ML refit and frm_allfit() hand a
template or a start, so these do not run there. update() and drop1()
do not: they call frm() with no start unless the user or the original
call gave one (R/confint.R:3239-3240, 2689-2704), so each is a cold
full fit that runs every path (review item 4). Readers found the
comment at R/fit.R:1404-1415 broader than the code:

- gp_start_scan()'s marginal maximum, working start and units scan run
  on every Laplace fit with a gp() block, refits and the pre-fit
  included; only the relinearized starts are gated (rows-C2).
- frm_allfit(start_from_mle = FALSE) on a fit with no start hands
  neither start nor template, so `starts_cold` and `multistart` are TRUE
  and the autoscale starts and pre-fit can run inside each refit; the
  refits also skip frm(), so a nonlinear model gets no sign probe or
  pole escape there (rows-C1). Whether a plan is built for a given model
  is not settled by reading.
- ald_polish() has no `announce_start` gate: refit() and bootstrap
  replicates pay for its global search (backlog 6575 at bb39de74;
  rows-C2).

### 4.4 Which path can undo another (by reading, rows A to D)

| later path | can replace or undo | note |
|---|---|---|
| autoscale_route_b (step 6) | every point from steps 4b to 5: the escapes, mo_search, newton_polish | it reports the pre-fit's point unless the fit from there gains more than the tape noise |
| smooth_sd_refit, sd_up_escape, mixture_starts (step 9) | route (b)'s point | |
| fit_recovery_starts (step 4b) | the pre-fit's warm start (returns to the cold start) | `pre_kept` stays set, so route (b) can still report the pre-fit's point |
| nl_basis_descent | nothing directly, but leaves its basis on `obj$env` | every later optimize_obj() on that objective steps in it |
| mixture_starts | prior_conflict_escape's point | the restart record is dropped when a mixture start wins (R/fit.R:2169) |
| qf$settle (step 5) | the rule quad_settle() settled inside quad_fit() | quad_settle() may already have warned about a point the fit no longer reports |
| nl_sign_probe, nl_pole_escape | the whole fit from the caller's start | the returned refit ran unannounced; frm() re-runs gp_end_warn() and elf_scan_late() for it, not mi_laplace_note() or nl_flat_message() |
| ald_polish (step 10) | every earlier point, and the convergence code (sets 0 where it proves a maximum) | |
| elf_sawtooth_mark | the code (0 becomes 1) | moves nothing |

### 4.5 Paths that assume another ran first (by reading)

- escape_stationary(), mo_search() and newton_polish() read the stop
  optimize_obj() (or the integration route) left; on the nested route
  they read a frozen tape that is not re-anchored after they move
  (filed, section 6).
- quad_sd_up_escape() calls quad_fit()'s `restart` closure; it exists
  only on the one-block route.
- sd_up_escape() runs after smooth_sd_refit() and asks about the point
  that refit left (R/fit.R:2102).
- mixture_starts() under a warm start jitters about the cold start
  (`center`, R/fit.R:2150-2154), which needs make_start() again.
- elf_scan_late() assumes the refit nl_fit_probed() returned skipped the
  scan.
- check_convergence() reads `fit$opt$elf_scan` (elf_sawtooth_mark) and
  the ald certificate (ald_polish) to decide a nonzero code is final.

## 5. What the readers reported that I did not check

Each is a reading by one row reader, cited in its row's `notes`. Not
filed; phase 1b or a probe decides.

- optimize_obj(): with `restarts > 1` a kept restart does not end the
  loop (rows-B). I read the loop (R/fit.R:4410-4437): the next pass
  starts from the kept point and stops when its gradient is below
  grad_tol, so I do not read a repeat of the same run. Withdrawn as a
  defect; recorded so it is not raised again.
- mo_search(): `near0` cannot be TRUE when `par_units` is NULL; its doc
  says "up to two refits" per term and the code can run more (rows-B).
- autoscale_starts(): the default's own start counts SE-check warnings
  the other starts cannot raise, so the warning bar is uneven (rows-A).
- make_start(): the start-name collision warning is not gated on
  `announce` and can fire twice under the pre-fit (rows-A).
- nl_domain_start() builds a tape on every make_start() call without
  `nll` for a nonlinear model (5 call sites; rows-A).
- nl_pole_escape_on() drops a refusal when the chain's last call keeps
  nothing (rows-C1).
- `opt$gp_second` is written (R/gp-start.R:1447) and read nowhere
  (rows-C2).
- quad_fit()'s `is.null(frame)` branches are dead: its one caller
  passes `frame` (rows-D).
- The integration routes differ in what they run on the Laplace warm
  start: quad_fit escapes, importance_fit runs sd_up_escape, the nested
  route runs nothing; none runs gp_second_descent, nl_basis_descent,
  prior_conflict_escape or newton_polish (rows-D).
- Backlog items that look stale (not marked closed although code
  addresses them): 4672, 798 (rows-A); 1929, 2406, 2649, 9775 (rows-B);
  9654, 1998 (rows-C1); 9597, 3527 (rows-D). Line numbers at bb39de74.

## 6. Defects filed

In `dev/test-backlog.md`, section "Filed in design round d089
(2026-12-08)", subsection "From lane dstarts": 1 HIGH, 2 MEDIUM, 3 LOW.
The HIGH and the two MEDIUM are shown by runs; the LOW items are readings I
checked against the code.

- HIGH (filed MEDIUM by reading; raised in punch round 1 by main's
  decision): a nested-quadrature fit that escape_stationary() moves
  reports a logLik above the maximum. Section 6.1.
- MEDIUM (phase 1b punch round 1): autoscale_starts() keeps a default
  fit 2.27 below another start because the default warned once (its
  warning-count clause; d-slope-grbyz, 3 of 3 draws, section 8.4).
- MEDIUM: quantile_elf()'s automatic quadrature route stops on a rule
  breakdown (no `frmtmb_quad_refused` class) instead of falling back.
  Shown by the reviewer's forced breakdown (`dev/dstarts-rev-elfquad.R`,
  log of the same name): frm() stops with class `frmtmb_error` only,
  while `quadrature = FALSE` fits the same data at logLik -115.4860181.
  No natural breakdown in 48 automatic-route fits (smoothing 0.25, 0.05,
  0.01 x group sd 0.7, 0 x 8 seeds). Stays MEDIUM until a natural case
  is found.
- LOW: the kept runs of mixture_starts() and ald_polish() skip
  check_map_unbounded() and nonfinite_not_converged().
- LOW: dead branch in mixture_starts_pick().
- LOW: unused argument `saddle_floor` of nl_restart_round().

### 6.1 The nested-quadrature runs

Script `dev/dstarts-nest.R`, log `dev/dstarts-nest.log` (rellib-r29,
frmtmb 0.88.0). Model: skew_normal, `y ~ x + (1 | ga/gb)`, 12 ga x 2
gb, 96 rows, `quadrature = TRUE` (the nested route). Arms: a `start`
with alpha = 0 (the declared stationary point) and the default start,
data seeds 20261209 to 20261213; then 20 ulp draws
(`y * (1 + 2e-15 k)`) of the alpha = 0 arm for seeds 20261209 and
20261212.

Reference, independent of frmtmb's rules: -log L by stats::integrate
over each ga effect and, inside it, each ga:gb effect (rel.tol 1e-9),
with brms's skew-normal density. `dev/dstarts-nest-probe.R` shows that
density gives frmtmb's logLik to 0 (-273.9526918741 both) on a fit
without random effects. `dev/dstarts-nest-check.R` (log of the same
name): at seed 20261209's escaped point the integral is 143.1916011;
with alpha alone at 1e3, 1e4, 1e5, 1e6 it is 143.1914698 to
143.1916239; at rel.tol 1e-6 it is 143.2281506. So it is good to
about 0.04, which is far below the effect.

Generated summary (objective = -logLik; `above_max` = best true value
found minus the reported objective, positive = the reported logLik is
above the true maximum):

```
     seed     arm         alpha  reported   true_at      above_max code
 20261209  alpha0 1.5522989e+07 141.26393 143.19160  1.84433789005    1
 20261209 default 1.5258709e+01 143.12934 143.10827 -0.02107615829    0
 20261210  alpha0 2.2776347e+07 146.12116 147.37828  1.23699140449    1
 20261210 default 1.5204696e+01 147.39903 147.35815 -0.04088075290    0
 20261211  alpha0 2.3995758e+06 147.56195 150.70108  2.64544675272    1
 20261211 default 1.5662604e+01 150.23218 150.20740 -0.02478183786    0
 20261212  alpha0 7.9695932e+00 154.65219 154.65180 -0.00043366935    0
 20261212 default 7.9893533e+00 154.65193 154.65175 -0.00017415139    0
 20261213  alpha0 2.1851535e+06 153.61972 155.15670  1.53698627116    1
 20261213 default 2.0505918e+01 155.30433 155.19529 -0.14762697802    0
```

- 4 of 5 seeds: 0 anchor rounds, the escape takes alpha to 2.2e6 to
  2.3e7, and the reported logLik is 1.26 to 3.14 above the true value
  at the reported point, 1.24 to 2.65 above the best true value found.
- What the user sees there: seeds 20261210, 20261211, 20261213 warn
  `frmtmb_conv_code`, "a Newton step from the stop gains" 4.2e-5 to
  7.3e-4 "within grad_tol"; 20261210 also loses 5 of 6 standard
  errors. Seed 20261209 raises no warning (my run muffled messages; the
  reviewer's log shows the message that the stop is treated as
  converged).
- The escaped point is not a bad point by the integral: 0.08, 0.02 and
  0.49 worse than the best point found on seeds 20261209 to 20261211,
  0.04 better on 20261213. The reviewer's 222 to 275 is the nested rule
  re-anchored at that point, so at alpha near 1e7 the rule itself breaks;
  the error is in the reported value, not only in the estimate.
- Ulp draws: seed 20261209, 20 of 20 escaped (alpha 2.4e5 to 8.8e7),
  reported logLik 1.843 to 1.844 above the true maximum; seed 20261212,
  0 of 20 (alpha 7.97 on every draw).
- The default-start nested fits of these data are also not clean: 35 to
  95 s each, and on 4 of 5 seeds they warn `frmtmb_quad_unsettled` and
  `frmtmb_conv_gradient`; their reported values are within 2e-4 to 0.11
  of the integral at their points. Recorded, not filed: whether the
  nested rule should settle there is lane dcorpus's and the design's.
- Not settled: whether the default start reaches the escape on other
  data, which would make this reachable without a user start.

## 7. Not settled

- Whether each "can" in section 4 happens on a real model: phase 1b.
- Whether the frm_allfit() refits build an autoscale plan (4.3).
- The hook slot count is an upper bound (2.3); the per-slot split above
  is from reading the owners in hooks.tsv, not a second script.
- `open_backlog_by_grep` over-reports (text rule: 512 of 1068 items
  "open" against about 179 in the 2026-12-05 triage).
- Classes raised through a helper outside the path's own helpers (a
  `*_warn()` defined elsewhere) are not counted in `n_classes`.

## 8. Phase 1b: the join, the decide runs and the generic policies

### 8.1 How it was run

Corpus of lane dcorpus (reviewed MERGEABLE), copied read-only to
`dev/dstarts-corpus-out/fitcorpus` from
`frmtmb-wt-dcorpus/dev/fitcorpus` (`data/baseline-088.tsv` md5
dd240fc1b6a966df7225f026dac7d761: 3965 rows, 199 cases). Library
rellib-r29 (frmtmb 0.88.0 at bb39de74). One detached driver,
`dev/dstarts-1b-drive.sh` (log `dev/dstarts-1b-drive.log`; output
`dev/dstarts-1b-out/`, gitignored), two R processes at a time, one
process per case: join 06:15:59 to 06:54:54, plan 06:55:10, decide to
07:09:55, policies to 07:39:47, summary 07:39:50.

- **Join**, `dev/dstarts-1b-join.R`: every case, every draw (3965),
  each classified by the corpus's own `run_draw()` (copied from its
  `run.R`, unchanged) and compared with the baseline row of the same
  draw. The 54 paths and 5 helpers are traced by `dev/dstarts-1b-lib.R`
  (section "What the trace adds" below).
- **Decides**, `dev/dstarts-1b-plan.R` (log
  `dev/dstarts-1b-out/logs/plan.log`) and `dev/dstarts-1b-decide.R`: one
  path switched off per fit by replacing its body with its input
  (`ds_off`); sample: every DEFECT and NOREPRO case where the path acted
  in the join (its first 3 such draws), and up to 15 CONTROL cases where
  it acted (first such draw, `set.seed(20261211)`). On and off in one
  process after a discarded warm-up fit. 340 runs over 80 cases.
- **Policies**, `dev/dstarts-1b-ysample.R` and `dev/dstarts-1b-policy.R`:
  16 `nlminb()` runs on the bare tape (the same call's
  `dry_run = "objective"`): the tape's own start, then 15 points of a
  shifted Halton sequence in start +- 2 on every outer parameter (the
  optimizer scale), clipped into the fit's bounds. A_k is the first k
  runs (k = 4, 8, 16); H_k adds frm()'s own point. A policy reports its
  best end and warns when fewer than 2 of its points end within 1e-3 of
  that best, or (A) the best run's code is not 0. Sample: every DEFECT
  case draws 0 to 4 (205 draws), every NOREPRO case draw 0 (7), 40
  CONTROL cases draw 0 (`set.seed(20261210)`): 252 draws, 756 rows.
- **Tables**: `dev/dstarts-1b-summ.R` (`dev/dstarts-1b-out/summary.md`)
  and `dev/dstarts-1b-summ2.R` (`dev/dstarts-1b-out/summary2.md`, log
  `dev/dstarts-1b-summ2.log`); pasted below verbatim between the marks.
  Mechanism probe: `dev/dstarts-1b-hurt.R` (log `dev/dstarts-1b-hurt.log`).

**Counted from results, not launches.** Join: 199 case files, 3965 draws
against 3965 in the baseline. Decide: 340 rows against 340 planned, 80
case files. Policies: 88 case files, 756 rows against 252 draws x 3.
Every R log ends with its DONE line. Errors and skips: no harness error.
In the decide runs the only error messages are the package's own
refusals of d-nb-cens-start40 and d-wt-reml-scale1e-3, the same on and
off. In the policy runs 0.88.0 refuses those two cases on all 10 of
their draws, so they have no frm() point and no bounds (the policy ran
unbounded); d-wt-sigma-identity-excess has no reference value (its
baseline gap is NA), so its policy rows are short or unscored by the
rule, not measured.

**The policies are scored on the objective alone**, against the
baseline's reference value of the same draw (`fn_ref_k`), on the user's
tape. Where the corpus takes the reference on the centered tape (10
cases: d-alias-slope-cor, d-cum6-centered-se, d-nl-pole-reslope,
d-slope-bnd-prop, d-slope-facyear, d-slope-grby3-noscale,
d-slope-smooth-flat, n-ar-cov-yrslope, n-slope-neg-reml,
c-real-orthodont) the user's tape is not good to 1e-3: on
d-slope-bnd-prop 0.88.0's point reads 1.5e-3 to 3.6e-3 above the
reference on the user's tape and 6e-7 on the centered one, so its
policy rows read SHORT where the fit is at the maximum. Read those
**Switch-offs that remove more than one path** (section 8.4):
gp_start_scan off also turns off gp_second_descent and the gp verdict;
autoscale_decide off also drops the plan centered_tape0() reads.

cases' policy rows with that error. 0.88.0's own row is the baseline's
(centered where the reference is).

**Timing.** Policy seconds are against frm() on the same draw in the
same process; frm() ran before and after the policy and the lower of
the two is used. The control, second over first frm() time, has median
0.958 but q1 0.347: the first fit in a fresh process pays for loading,
so the minimum is the warm time. Treat cost ratios as good to about a
factor 1.5. The objective and gradient evaluations of A are counted and
do not depend on load.

### 8.2 Generated tables

The policy tables of the two blocks below ("Generic k-start policies"
and all of the second block) are superseded by section 8.5, where the
user-start cases are rerun from the cold start and 0.88.0 is scored on
the user's tape. They stay as generated.

<!-- BEGIN DSTARTS 1B SUMMARY (dev/dstarts-1b-summ.R dev/dstarts-1b-out) -->
### Join: the run

- Draws run: 3965 of 3965 in the baseline; cases 199.
- Outcome equal to the baseline's on the same draw: 3965 of 3965. Differing draws: none.
- |objective at the fit - baseline's| over draws with both: max 4.07e-10, draws above 1e-8: 0.

### What the trace adds to the baseline's trace_calls

- The corpus traces names matching `start|restart|retry|escape|settle|certif|cert|verdict|_check|autoscale|center|multi`. Of the 54 paths, 24 match it and 30 do not: frechet_ridge_gain, gev_xi_slope, nl_limit_message, nl_flat_message, mi_laplace_note, gp_end_warn, open_end_rescue, optimizer_from_best, optimize_obj, natural_finish, nl_basis_descent, newton_polish, smooth_sd_refit, mo_search, nl_fit_off_saddle, frm_allfit, nl_sign_probe, ald_polish, elf_sawtooth_mark, elf_scan_late, gp_second_descent, elf_quad_attempt, quad_fit, importance_fit, quad_nest_fit, check_map_unbounded, run_optimizer, nonfinite_not_converged, conv_headroom, check_convergence.
- The corpus records calls and time. This trace also records, per call, whether the path ACTED (returned another point than it was given, or a path-specific signal; dev/dstarts-1b-lib.R) and the objective it gained, counts only calls inside the user's frm() (not summary(), diagnose() or the dry-run tape), and attributes each warning to the innermost path on the stack.

### Join: per path (draws)

Columns: `ran` draws where the path was called; `acted` draws where it acted (NA: the path records no act); among scored DEFECT and NOREPRO draws (value settled): `act_ok` acted and the draw is CORRECT-*; `act_bad` acted and the draw is SHORT-* or SE-WRONG-*; `miss` the draw is SHORT-* or SE-WRONG-* and the path did not act; control draws: `ctl_ran`, `ctl_act`, and `ctl_sec` the path's inclusive seconds summed over control draws (outermost calls) against `ctl_fit` all control frm() seconds.

| path | group | ran | ran_cases | acted | act_cases | act_ok | act_bad | miss | ctl_ran | ctl_act | ctl_sec |
|---|---|---|---|---|---|---|---|---|---|---|---|
| autoscale_decide |  | 3965 | 199 | 2705 | 136 | 111 | 394 | 196 | 3020 | 2100 | 6.86 |
| autoscale_prefit_verdict |  |  200 |  10 | 200 | 10 |  50 | 110 | 480 |   20 |   20 | 0 |
| autoscale_starts_plans |  | 3965 | 199 | 625 | 32 |  51 | 174 | 416 | 3020 |  360 | 2.81 |
| restart_result |  |  858 |  46 | 698 | 43 | 115 | 269 | 321 |  259 |  239 | 0.05 |
| stats::nlminb |  | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 369 |
| frmtmb.latent::hmm_warn_symmetric_start | G1 |   40 |   2 | NA | NA |   0 |   0 | NA |   40 |    0 | 0 |
| make_start | G1 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 6.71 |
| nl_domain_start | G1 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 3.15 |
| prior_nl_starts | G1 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.17 |
| prior_start_inside | G1 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.15 |
| start_ls_plan | G1 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.84 |
| unit_theta_start | G1 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.45 |
| fit_end_checks | G10 | 3925 | 197 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.51 |
| frechet_ridge_gain | G10 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| gev_xi_slope | G10 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| gp_end_warn | G10 | 3925 | 197 | NA | NA |   0 |   0 | NA | 3020 |    0 | 202 |
| mi_laplace_note | G10 | 3925 | 197 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.15 |
| mixture_ord_degenerate_check | G10 |   20 |   1 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| nl_flat_message | G10 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 15.7 |
| nl_limit_message | G10 |  241 |  14 | 0 | 0 |   0 |   0 | 590 |  100 |    0 | 17.8 |
| autoscale_choose | G2 |   20 |   1 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| autoscale_prefit | G2 |  625 |  32 | NA | NA |   0 |   0 | NA |  360 |    0 | 67.1 |
| autoscale_route_b | G2 |  160 |   8 | 23 | 2 |  23 |   0 | 590 |   20 |    0 | 0.34 |
| autoscale_starts | G2 |  625 |  32 | 18 | 5 |   1 |  15 | 575 |  360 |    0 | 113 |
| fit_recovery_starts | G3 |   41 |   3 | 1 | 1 |   0 |   1 | 589 |    0 |    0 | 0 |
| open_end_rescue | G3 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 0.65 |
| optimizer_from_best | G3 |   41 |   3 | 1 | 1 |   0 |   1 | 589 |    0 |    0 | 0 |
| natural_finish | G4 |  121 |   7 | 1 | 1 |   0 |   1 | 589 |    0 |    0 | 0 |
| newton_polish | G4 | 3925 | 197 | 39 | 2 |   2 |  17 | 573 | 3020 |    0 | 8.95 |
| nl_basis_descent | G4 | 3905 | 196 | 80 | 4 |  42 |  38 | 552 | 3020 |    0 | 4.9 |
| optimize_obj | G4 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 378 |
| escape_stationary | G5 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 0.25 |
| mo_search | G5 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 0.22 |
| nl_fit_off_saddle | G5 |  340 |  17 | NA | NA |   0 |   0 | NA |  100 |    0 | 181 |
| prior_conflict_escape | G5 | 3725 | 187 | 0 | 0 |   0 |   0 | 590 | 2920 |    0 | 0.09 |
| quad_sd_up_escape | G5 |    0 |   0 | 0 | 0 |   0 |   0 | 590 |    0 |    0 | 0 |
| sd_up_escape | G5 | 3925 | 197 | 40 | 2 |   1 |  39 | 551 | 3020 |    0 | 2.79 |
| smooth_sd_refit | G5 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 91 |
| frm_allfit | G6 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| frmtmb.latent::hmm_starts | G6 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| mixture_starts | G6 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 0.25 |
| nl_sign_probe | G6 |  220 |  11 | 79 | 4 |  50 |  18 | 572 |    0 |    0 | 0 |
| ald_polish | G7 | 3925 | 197 | 80 | 4 |  20 |  20 | 570 | 3020 |   40 | 0.13 |
| elf_sawtooth_mark | G7 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 0.24 |
| elf_scan_late | G7 |  340 |  17 | 0 | 0 |   0 |   0 | 590 |  100 |    0 | 201 |
| gp_second_descent | G7 | 3925 | 197 | 20 | 1 |   0 |  20 | 570 | 3020 |    0 | 0.1 |
| gp_start_scan | G7 | 3965 | 199 | 100 | 5 |   0 | 100 | 490 | 3020 |    0 | 0.31 |
| nl_pole_escape | G7 |  322 |  17 | 33 | 4 |  13 |   9 | 581 |  100 |    0 | 0.03 |
| nl_pole_escape_on | G7 |  202 |  11 | 33 | 4 |  13 |   9 | 581 |    0 |    0 | 0 |
| elf_quad_attempt | G8 |    0 |   0 | 0 | 0 |   0 |   0 | 590 |    0 |    0 | 0 |
| importance_fit | G8 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| quad_fit | G8 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| quad_nest_fit | G8 |    0 |   0 | NA | NA |   0 |   0 | NA |    0 |    0 | 0 |
| quad_settle | G8 |    0 |   0 | 0 | 0 |   0 |   0 | 590 |    0 |    0 | 0 |
| check_convergence | G9 | 3925 | 197 | 149 | 17 |  71 |  68 | 522 | 3020 |    0 | 15 |
| check_map_unbounded | G9 | 3925 | 197 | NA | NA |   0 |   0 | NA | 3020 |    0 | 0.09 |
| conv_headroom | G9 |  486 |  28 | NA | NA |   0 |   0 | NA |   60 |    0 | 0.42 |
| nonfinite_not_converged | G9 | 3925 | 197 | 0 | 0 |   0 |   0 | 590 | 3020 |    0 | 0.19 |
| run_optimizer | G9 | 3965 | 199 | NA | NA |   0 |   0 | NA | 3020 |    0 | 370 |

Control frm() seconds over all control draws (ctl_fit): 743. Scored DEFECT and NOREPRO draws: 805; of them SHORT-* or SE-WRONG-*: 590.

### Join: failing DEFECT cases and the paths that acted on them

| id | draws_failing | outcomes | acted |
|---|---|---|---|
| d-ald-qz-sigz | 20 | SHORT-WARNED=20 | ald_polish, autoscale_decide, check_convergence, restart_result |
| d-alias-ri-reml | 20 | SE-WRONG-SILENT=20 | autoscale_decide |
| d-cs-slope-corlim | 20 | SE-WRONG-WARNED=20 | autoscale_decide, autoscale_starts_plans, restart_result |
| d-gau1e5-sdzero |  5 | SE-WRONG-WARNED=5 | autoscale_decide, autoscale_starts_plans, check_convergence, restart_result |
| d-gp-by-step | 20 | SHORT-SILENT=20 | autoscale_decide, gp_start_scan |
| d-gp-byiso-step | 20 | SHORT-SILENT=20 | gp_second_descent, gp_start_scan |
| d-gp-hbypois | 20 | SHORT-SILENT=20 | gp_start_scan |
| d-gp-hsgp-sigz | 20 | SHORT-SILENT=20 | autoscale_decide, gp_start_scan |
| d-gp-zby-step | 20 | SHORT-SILENT=20 | gp_start_scan |
| d-ill-poly8-bound | 20 | SHORT-WARNED=20 | autoscale_decide, restart_result |
| d-nb-cens-start30 | 20 | SHORT-WARNED=20 | autoscale_decide |
| d-nb-plateau-start25 | 20 | SHORT-WARNED=20 | autoscale_decide |
| d-nl-cumpow-s22 | 20 | SHORT-SILENT=20 | check_convergence, restart_result |
| d-nl-hill-step | 20 | SHORT-SILENT=20 |  |
| d-nl-hill3-probe-dense14 |  9 | SHORT-WARNED=9 | check_convergence, nl_sign_probe, restart_result |
| d-nl-hill3-probe-hole19 |  9 | SHORT-WARNED=9 | check_convergence, nl_sign_probe, restart_result |
| d-nl-loose-pole | 20 | SHORT-SILENT=20 |  |
| d-nl-pole-four | 20 | SHORT-WARNED=20 | restart_result |
| d-nl-pole-ownside | 18 | SHORT-WARNED=18 | newton_polish, nl_basis_descent, restart_result |
| d-nl-pole-reslope | 20 | SHORT-WARNED=20 | autoscale_decide, autoscale_prefit_verdict, autoscale_starts, autoscale_starts_plans, check_convergence, fit_recovery_starts, nl_pole_escape, nl_pole_escape_on, optimizer_from_best, restart_result, sd_up_escape |
| d-nl-ridge-weakprior | 20 | SE-WRONG-SILENT=5 SHORT-SILENT=12 SHORT-WARNED=3 | autoscale_decide, nl_basis_descent |
| d-prior-start-zero-density | 20 | SHORT-WARNED=20 | autoscale_decide |
| d-sep-linear-prior | 20 | SE-WRONG-WARNED=20 | autoscale_decide |
| d-slope-bnd-prop | 17 | SE-WRONG-WARNED=17 | autoscale_decide, autoscale_prefit_verdict, autoscale_starts, autoscale_starts_plans, check_convergence, restart_result |
| d-slope-corclamp-short | 20 | SHORT-WARNED=20 |  |
| d-slope-facyear | 13 | SE-WRONG-WARNED=13 | autoscale_decide, autoscale_prefit_verdict, autoscale_starts_plans, restart_result |
| d-slope-grbyz | 19 | SHORT-WARNED=19 | autoscale_decide, autoscale_starts_plans, restart_result, sd_up_escape |
| d-slope-prior | 20 | SHORT-WARNED=20 | autoscale_decide, autoscale_prefit_verdict, autoscale_starts, autoscale_starts_plans, natural_finish, restart_result |
| d-slope-smooth-flat | 20 | SE-WRONG-WARNED=20 | autoscale_decide, autoscale_prefit_verdict, autoscale_starts_plans, check_convergence, restart_result |
| d-slope-yz30 | 20 | SHORT-WARNED=20 | autoscale_decide, autoscale_starts_plans, restart_result |
| d-wt-sigma-identity-excess | 20 | SHORT-WARNED=20 | autoscale_decide, restart_result |

### Decide runs (a path switched off)

`decides`: on CORRECT-*, off not; `hurts`: the reverse; `gains`: same class, the path lowers the objective by more than 1e-3 (gap_off - gap_on > 1e-3); `loses`: the path raises it; `changes`: another change of outcome; `none`: same outcome, gaps within 1e-3. `on_off` is the median of frm() seconds on over off on that row's draws.

| switch | runs | defect_noRepro | control | decides_cases | on_off |
|---|---|---|---|---|---|
| ald_polish |   8 | none=6 | changes=2 |  | 1.01 |
| autoscale | 108 | decides=8 gains=11 loses=3 none=71 | none=15 | d-alias-slope-cor, d-slope-bnd-prop, d-slope-facyear, n-slope-neg-reml | 1.1 |
| autoscale_route_b |   6 | changes=1 decides=5 | - | d-slope-bnd-prop, n-slope-neg-reml | 0.851 |
| autoscale_starts |  10 | decides=1 gains=5 loses=1 none=3 | - | d-slope-grbyz | 2.33 |
| fit_recovery_starts |   1 | none=1 | - |  | 1.06 |
| gp_second_descent |   3 | gains=3 | - |  | 0.957 |
| gp_start_scan |  15 | gains=6 hurts=3 none=6 | - |  | 4.52 |
| natural_finish |   1 | none=1 | - |  | 0.794 |
| newton_polish |   6 | gains=3 none=3 | - |  | 1.08 |
| nl_basis_descent |  12 | gains=3 hurts=3 none=6 | - |  | 1.23 |
| nl_fit_off_saddle |  41 | hurts=3 none=33 | none=5 |  | 1.03 |
| nl_pole_escape |  11 | decides=5 gains=6 | - | d-nl-hill3-probe-hole19, d-nl-pole-ownside | 5.21 |
| nl_sign_probe |  12 | decides=6 hurts=1 loses=1 none=4 | - | n-nl-satexp-level, n-skewn-three-bodies | 1.17 |
| optimizer_from_best |   1 | none=1 | - |  | 1.12 |
| restart_loop |  99 | changes=1 decides=2 gains=4 loses=3 none=74 | none=15 | d-slope-bnd-prop, d-slope-facyear | 0.986 |
| sd_up_escape |   6 | hurts=3 loses=3 | - |  | 1.4 |

### Generic k-start policies

- Draws: 252 (CONTROL 40, DEFECT 205, NOREPRO 7). Cost control, frm() second time over first on the same draw: median 0.958, q1 to q3 0.347 to 1.030.

Outcomes of the draws (the package's are the baseline's, which scores SEs too; the policies' are scored on the objective alone). `cost`: median (q1 to q3) of the policy's seconds over frm()'s on the same draw (A: the tape and its k runs; H: A plus frm()).

| kind | policy | outcomes | cost |
|---|---|---|---|
| DEFECT | 0.88.0 frm() | CORRECT-QUIET=5 CORRECT-WARNED=6 SHORT-WARNED=71 SHORT-SILENT=43 SE-WRONG-WARNED=27 SE-WRONG-SILENT=6 CORRECT-REFUSED=5 WRONG-REFUSED-RIGHTLY=5 UNSCORED=37 | 1 |
| DEFECT | A_4 | CORRECT-QUIET=24 CORRECT-WARNED=31 SHORT-WARNED=61 SHORT-SILENT=54 UNSCORED=35 | 0.815 (0.303 to 1.247) |
| DEFECT | H_4 | CORRECT-QUIET=38 CORRECT-WARNED=37 SHORT-WARNED=51 SHORT-SILENT=44 UNSCORED=35 | 1.81 (1.30 to 2.25) |
| DEFECT | A_8 | CORRECT-QUIET=41 CORRECT-WARNED=30 SHORT-WARNED=61 SHORT-SILENT=33 UNSCORED=40 | 1.16 (0.741 to 2.388) |
| DEFECT | H_8 | CORRECT-QUIET=56 CORRECT-WARNED=32 SHORT-WARNED=46 SHORT-SILENT=31 UNSCORED=40 | 2.16 (1.74 to 3.39) |
| DEFECT | A_16 | CORRECT-QUIET=52 CORRECT-WARNED=29 SHORT-WARNED=51 SHORT-SILENT=33 UNSCORED=40 | 2.08 (1.35 to 4.40) |
| DEFECT | H_16 | CORRECT-QUIET=65 CORRECT-WARNED=33 SHORT-WARNED=42 SHORT-SILENT=25 UNSCORED=40 | 3.08 (2.35 to 5.40) |
| NOREPRO | 0.88.0 frm() | CORRECT-QUIET=4 CORRECT-WARNED=2 SE-WRONG-WARNED=1 | 1 |
| NOREPRO | A_4 | CORRECT-QUIET=2 CORRECT-WARNED=2 SHORT-WARNED=2 SHORT-SILENT=1 | 0.327 (0.241 to 1.162) |
| NOREPRO | H_4 | CORRECT-QUIET=4 CORRECT-WARNED=3 | 1.33 (1.24 to 2.16) |
| NOREPRO | A_8 | CORRECT-QUIET=4 CORRECT-WARNED=2 SHORT-SILENT=1 | 0.664 (0.39 to 1.45) |
| NOREPRO | H_8 | CORRECT-QUIET=6 CORRECT-WARNED=1 | 1.66 (1.39 to 2.45) |
| NOREPRO | A_16 | CORRECT-QUIET=4 CORRECT-WARNED=2 SHORT-SILENT=1 | 1.01 (0.663 to 2.211) |
| NOREPRO | H_16 | CORRECT-QUIET=6 CORRECT-WARNED=1 | 2.01 (1.66 to 3.21) |
| CONTROL | 0.88.0 frm() | CORRECT-QUIET=40 | 1 |
| CONTROL | A_4 | CORRECT-QUIET=38 CORRECT-WARNED=2 | 1.47 (0.986 to 2.322) |
| CONTROL | H_4 | CORRECT-QUIET=40 | 2.47 (1.99 to 3.32) |
| CONTROL | A_8 | CORRECT-QUIET=38 CORRECT-WARNED=2 | 2.47 (1.64 to 4.52) |
| CONTROL | H_8 | CORRECT-QUIET=40 | 3.47 (2.64 to 5.52) |
| CONTROL | A_16 | CORRECT-QUIET=38 CORRECT-WARNED=2 | 4.57 (2.94 to 9.15) |
| CONTROL | H_16 | CORRECT-QUIET=40 | 5.57 ( 3.94 to 10.15) |

Per DEFECT case, draw 0 (gap in log-likelihood units; outcome):

| id | pkg | pkg_gap | A4 | A8 | A16 | A16_gap | H16 | np |
|---|---|---|---|---|---|---|---|---|
| d-ald-qz-sigz | SHORT-WARNED | 0.136 | SHORT-WARNED | CORRECT-WARNED | CORRECT-QUIET | -6e-10 | CORRECT-QUIET |  6 |
| d-alias-ri-reml | SE-WRONG-SILENT | 3.98e-13 | CORRECT-QUIET | CORRECT-QUIET | CORRECT-QUIET | 3.41e-13 | CORRECT-QUIET |  3 |
| d-alias-slope-cor | CORRECT-WARNED | -1.1e-10 | SHORT-SILENT | SHORT-WARNED | SHORT-WARNED | 2.81 | CORRECT-WARNED |  8 |
| d-cs-slope-corlim | SE-WRONG-WARNED | -3.53e-09 | CORRECT-QUIET | CORRECT-QUIET | CORRECT-QUIET | -2.93e-08 | CORRECT-QUIET |  6 |
| d-cum6-centered-se | UNSCORED | 3e-05 | UNSCORED | UNSCORED | UNSCORED | 0.273 | UNSCORED |  6 |
| d-ext-eam-wcens-rdm | UNSCORED | Inf | UNSCORED | UNSCORED | UNSCORED | -109512 | UNSCORED |  7 |
| d-ext-eam-wcens-wiener | UNSCORED | -Inf | UNSCORED | UNSCORED | UNSCORED | -Inf | UNSCORED |  4 |
| d-gau1e5-sdzero | SE-WRONG-WARNED | 0.000811 | CORRECT-QUIET | CORRECT-QUIET | CORRECT-QUIET | 6.36e-05 | CORRECT-QUIET | 10 |
| d-gp-by-step | SHORT-SILENT | 7.3 | SHORT-SILENT | CORRECT-QUIET | CORRECT-QUIET | -3.17e-11 | CORRECT-QUIET |  8 |
| d-gp-byiso-step | SHORT-SILENT | 5.26 | SHORT-SILENT | SHORT-SILENT | CORRECT-WARNED | -1.51e-08 | CORRECT-WARNED |  9 |
| d-gp-hbypois | SHORT-SILENT | 1.62 | CORRECT-QUIET | CORRECT-QUIET | CORRECT-QUIET | -4.61e-09 | CORRECT-QUIET |  8 |
| d-gp-hsgp-sigz | SHORT-SILENT | 35.5 | CORRECT-WARNED | CORRECT-WARNED | CORRECT-WARNED | 3.19e-10 | CORRECT-WARNED |  7 |
| d-gp-zby-step | SHORT-SILENT | 6.02 | SHORT-WARNED | SHORT-WARNED | SHORT-SILENT | 6.02 | SHORT-SILENT |  8 |
| d-ill-poly8-bound | SHORT-WARNED | 2644 | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | 104 | SHORT-WARNED | 10 |
| d-mix-cum-reslope | UNSCORED | -0.652 | UNSCORED | UNSCORED | UNSCORED | -5.42 | UNSCORED | 17 |
| d-nb-cens-start30 | SHORT-WARNED | 6.92 | SHORT-SILENT | SHORT-SILENT | SHORT-SILENT | 6.92 | SHORT-SILENT |  3 |
| d-nb-cens-start40 | CORRECT-REFUSED | NA | SHORT-WARNED | UNSCORED | UNSCORED | NA | UNSCORED |  3 |
| d-nb-plateau-start25 | SHORT-WARNED | 46.4 | SHORT-SILENT | SHORT-SILENT | SHORT-SILENT | 46.4 | SHORT-SILENT |  3 |
| d-nl-cumpow-s22 | SHORT-SILENT | 1.87 | SHORT-SILENT | SHORT-SILENT | SHORT-SILENT | 1.87 | SHORT-SILENT |  5 |
| d-nl-hill-step | SHORT-SILENT | 0.719 | SHORT-SILENT | SHORT-SILENT | SHORT-SILENT | 0.719 | SHORT-SILENT |  4 |
| d-nl-hill3-probe-dense14 | SHORT-WARNED | 453 | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | 406 | SHORT-WARNED |  3 |
| d-nl-hill3-probe-hole19 | SHORT-WARNED | 33.5 | SHORT-WARNED | CORRECT-WARNED | CORRECT-QUIET | 7.11e-14 | CORRECT-QUIET |  3 |
| d-nl-loose-pole | SHORT-SILENT | 6.86 | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | 6.68 | SHORT-WARNED |  3 |
| d-nl-pole-four | SHORT-WARNED | 533 | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | 238 | SHORT-WARNED |  6 |
| d-nl-pole-ownside | SHORT-WARNED | 284 | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | 284 | SHORT-WARNED |  3 |
| d-nl-pole-reslope | SHORT-WARNED | 17.2 | SHORT-SILENT | SHORT-WARNED | CORRECT-WARNED | -6.68e-10 | CORRECT-WARNED |  6 |
| d-nl-ridge-weakprior | SHORT-SILENT | 0.00201 | CORRECT-WARNED | CORRECT-WARNED | CORRECT-QUIET | -2.33e-08 | CORRECT-QUIET |  6 |
| d-ord-shift1e6-pow | UNSCORED | 8.55 | UNSCORED | UNSCORED | UNSCORED | 4.09 | UNSCORED |  5 |
| d-ord-shift1e6-prod | UNSCORED | 24.1 | UNSCORED | UNSCORED | UNSCORED | 14.2 | UNSCORED |  6 |
| d-prior-start-zero-density | SHORT-WARNED | Inf | CORRECT-WARNED | CORRECT-QUIET | CORRECT-QUIET | -2.22e-11 | CORRECT-QUIET |  3 |
| d-sep-linear-prior | SE-WRONG-WARNED | 2.49e-14 | CORRECT-QUIET | CORRECT-QUIET | CORRECT-QUIET | 2.49e-14 | CORRECT-QUIET |  2 |
| d-slope-bnd-prop | SE-WRONG-WARNED | 0.00178 | SHORT-SILENT | SHORT-WARNED | SHORT-WARNED | 0.00288 | SHORT-WARNED |  5 |
| d-slope-corclamp-short | SHORT-WARNED | 2.54 | CORRECT-WARNED | CORRECT-QUIET | CORRECT-QUIET | -7.9e-11 | CORRECT-QUIET |  5 |
| d-slope-facyear | CORRECT-WARNED | -1.86e-05 | SHORT-WARNED | SHORT-SILENT | SHORT-SILENT | 3.92 | CORRECT-WARNED | 10 |
| d-slope-grby3-noscale | UNSCORED | 62.9 | UNSCORED | UNSCORED | UNSCORED | 5.37 | UNSCORED | 11 |
| d-slope-grbyz | SHORT-WARNED | 2.27 | CORRECT-WARNED | CORRECT-WARNED | CORRECT-WARNED | -1.55e-07 | CORRECT-QUIET |  8 |
| d-slope-prior | SHORT-WARNED | 1.56 | SHORT-SILENT | SHORT-SILENT | SHORT-SILENT | 8.53 | SHORT-WARNED |  6 |
| d-slope-smooth-flat | SE-WRONG-WARNED | -2.04e-05 | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | 14.5 | CORRECT-WARNED |  8 |
| d-slope-yz30 | SHORT-WARNED | 0.374 | CORRECT-WARNED | CORRECT-WARNED | CORRECT-WARNED | 1.4e-08 | CORRECT-QUIET |  5 |
| d-wt-reml-scale1e-3 | WRONG-REFUSED-RIGHTLY | NA | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | NA | SHORT-WARNED |  2 |
| d-wt-sigma-identity-excess | SHORT-WARNED | NA | SHORT-WARNED | SHORT-WARNED | SHORT-WARNED | NA | SHORT-WARNED |  5 |


<!-- END DSTARTS 1B SUMMARY -->

<!-- BEGIN DSTARTS 1B SUMMARY2 (dev/dstarts-1b-summ2.R dev/dstarts-1b-out) -->

### Policies per draw, 0.88.0 scored the same way (objective only)

Draws: 252. `reached`: the reported point is within 1e-3 of the reference (CORRECT-QUIET or CORRECT-WARNED); `other`: UNSCORED, refused or below the reference.

| kind | policy | reached | short_warned | short_silent | other | quiet_of_reached |
|---|---|---|---|---|---|---|
| DEFECT | 0.88.0 | 46 | 71 | 43 | 45 | 13 |
| DEFECT | A_4 | 55 | 61 | 54 | 35 | 24 |
| DEFECT | H_4 | 75 | 51 | 44 | 35 | 38 |
| DEFECT | A_8 | 71 | 61 | 33 | 40 | 41 |
| DEFECT | H_8 | 88 | 46 | 31 | 40 | 56 |
| DEFECT | A_16 | 81 | 51 | 33 | 40 | 52 |
| DEFECT | H_16 | 98 | 42 | 25 | 40 | 65 |
| NOREPRO | 0.88.0 |  7 |  0 |  0 |  0 |  4 |
| NOREPRO | A_4 |  4 |  2 |  1 |  0 |  2 |
| NOREPRO | H_4 |  7 |  0 |  0 |  0 |  4 |
| NOREPRO | A_8 |  6 |  0 |  1 |  0 |  4 |
| NOREPRO | H_8 |  7 |  0 |  0 |  0 |  6 |
| NOREPRO | A_16 |  6 |  0 |  1 |  0 |  4 |
| NOREPRO | H_16 |  7 |  0 |  0 |  0 |  6 |
| CONTROL | 0.88.0 | 40 |  0 |  0 |  0 | 40 |
| CONTROL | A_4 | 40 |  0 |  0 |  0 | 38 |
| CONTROL | H_4 | 40 |  0 |  0 |  0 | 40 |
| CONTROL | A_8 | 40 |  0 |  0 |  0 | 38 |
| CONTROL | H_8 | 40 |  0 |  0 |  0 | 40 |
| CONTROL | A_16 | 40 |  0 |  0 |  0 | 38 |
| CONTROL | H_16 | 40 |  0 |  0 |  0 | 40 |

### What each policy does with 0.88.0's failing draws (DEFECT and NOREPRO)

Rows: 0.88.0's objective-only outcome; cells: the policy's draws reached / short-warned / short-silent / other.

| pkg | draws | A_4 | H_4 | A_8 | H_8 | A_16 | H_16 |
|---|---|---|---|---|---|---|---|
| SHORT-SILENT | 43 | 13/10/20/0 | 13/5/25/0 | 18/10/15/0 | 18/5/20/0 | 23/5/15/0 | 23/5/15/0 |
| SHORT-WARNED | 71 | 21/28/22/0 | 21/31/19/0 | 29/27/15/0 | 29/31/11/0 | 34/22/15/0 | 34/27/10/0 |
| CORRECT-QUIET | 17 | 8/6/3/0 | 15/2/0/0 | 12/4/1/0 | 15/2/0/0 | 12/4/1/0 | 15/2/0/0 |
| CORRECT-WARNED | 36 | 17/9/10/0 | 33/3/0/0 | 18/15/3/0 | 33/3/0/0 | 18/15/3/0 | 33/3/0/0 |

### False alarms on controls (CORRECT-WARNED of reached control draws, 95% Clopper-Pearson)

| policy | false_alarms | short |
|---|---|---|
| 0.88.0 | 0/40 (0.000 to 0.088) | 0 |
| A_4 | 2/40 (0.006 to 0.169) | 0 |
| H_4 | 0/40 (0.000 to 0.088) | 0 |
| A_8 | 2/40 (0.006 to 0.169) | 0 |
| H_8 | 0/40 (0.000 to 0.088) | 0 |
| A_16 | 2/40 (0.006 to 0.169) | 0 |
| H_16 | 0/40 (0.000 to 0.088) | 0 |

Control draws A_16 warns on: c-ald50-glm-a, c-ber-rs-b.

### DEFECT cases by A_16 and H_16 over their sampled draws (draws 0 to 4)

| id | draws | pkg_reached | A16_reached | H16_reached | A16_silent_short | H16_silent_short | unscored |
|---|---|---|---|---|---|---|---|
| d-ald-qz-sigz | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-alias-ri-reml | 5 | 5 | 5 | 5 | 0 | 0 | 0 |
| d-alias-slope-cor | 5 | 5 | 0 | 5 | 0 | 0 | 0 |
| d-cs-slope-corlim | 5 | 5 | 5 | 5 | 0 | 0 | 0 |
| d-cum6-centered-se | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-ext-eam-wcens-rdm | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-ext-eam-wcens-wiener | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-gau1e5-sdzero | 5 | 5 | 5 | 5 | 0 | 0 | 0 |
| d-gp-by-step | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-gp-byiso-step | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-gp-hbypois | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-gp-hsgp-sigz | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-gp-zby-step | 5 | 0 | 0 | 0 | 5 | 5 | 0 |
| d-ill-poly8-bound | 5 | 0 | 1 | 1 | 0 | 0 | 0 |
| d-mix-cum-reslope | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-nb-cens-start30 | 5 | 0 | 0 | 0 | 5 | 5 | 0 |
| d-nb-cens-start40 | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-nb-plateau-start25 | 5 | 0 | 0 | 0 | 5 | 5 | 0 |
| d-nl-cumpow-s22 | 5 | 0 | 0 | 0 | 5 | 5 | 0 |
| d-nl-hill-step | 5 | 0 | 0 | 0 | 5 | 5 | 0 |
| d-nl-hill3-probe-dense14 | 5 | 2 | 0 | 2 | 0 | 0 | 0 |
| d-nl-hill3-probe-hole19 | 5 | 3 | 5 | 5 | 0 | 0 | 0 |
| d-nl-loose-pole | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| d-nl-pole-four | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| d-nl-pole-ownside | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| d-nl-pole-reslope | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-nl-ridge-weakprior | 5 | 1 | 5 | 5 | 0 | 0 | 0 |
| d-ord-shift1e6-pow | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-ord-shift1e6-prod | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-prior-start-zero-density | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-sep-linear-prior | 5 | 5 | 5 | 5 | 0 | 0 | 0 |
| d-slope-bnd-prop | 5 | 5 | 0 | 0 | 0 | 0 | 0 |
| d-slope-corclamp-short | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-slope-facyear | 5 | 5 | 0 | 5 | 3 | 0 | 0 |
| d-slope-grby3-noscale | 5 | 0 | 0 | 0 | 0 | 0 | 5 |
| d-slope-grbyz | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-slope-prior | 5 | 0 | 0 | 0 | 5 | 0 | 0 |
| d-slope-smooth-flat | 5 | 5 | 0 | 5 | 0 | 0 | 0 |
| d-slope-yz30 | 5 | 0 | 5 | 5 | 0 | 0 | 0 |
| d-wt-reml-scale1e-3 | 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| d-wt-sigma-identity-excess | 5 | 0 | 0 | 0 | 0 | 0 | 0 |

Scored DEFECT cases: 33. H_16 reaches the reference on every sampled draw of 19, on some of 2, on none of 12; 0.88.0 on every draw of 8.

### By mechanism (DEFECT draws, scored ones only: not UNSCORED for 0.88.0 or H_16)

| mechanism | cases | draws | pkg_reached | A16_reached | H16_reached | H16_short_silent |
|---|---|---|---|---|---|---|
| aliased random-effect sds | 1 |  5 |  5 |  5 |  5 |  0 |
| aliased random-effect sds; correlation at a limit | 1 |  5 |  5 |  0 |  5 |  0 |
| correlation at a limit | 1 |  5 |  5 |  5 |  5 |  0 |
| correlation at a limit; random slope scale | 1 |  5 |  0 |  5 |  5 |  0 |
| dispersion plateau | 2 | 10 |  0 |  0 |  0 | 10 |
| gp length scales | 5 | 25 |  0 | 20 | 20 |  5 |
| nonlinear body | 2 | 10 |  0 |  0 |  0 | 10 |
| nonlinear poles | 6 | 30 |  5 | 10 | 12 |  0 |
| nonlinear ridge under a weak prior | 1 |  5 |  1 |  5 |  5 |  0 |
| priors and bounds | 3 | 15 |  0 |  6 |  6 |  0 |
| quantile | 1 |  5 |  0 |  5 |  5 |  0 |
| random-effect sd near 0 | 1 |  5 |  5 |  5 |  5 |  0 |
| random slope far from 0 | 3 | 15 |  0 | 10 | 10 |  0 |
| random slope far from 0; correlation at a limit | 2 | 10 | 10 |  0 |  5 |  0 |
| random slope far from 0; smooth sd near 0 | 1 |  5 |  5 |  0 |  5 |  0 |
| separation under a prior | 1 |  5 |  5 |  5 |  5 |  0 |
| weights | 1 |  5 |  0 |  0 |  0 |  0 |

### Cost per draw (seconds over 0.88.0 frm() on the same draw, median and q1 to q3; objective and gradient evaluations of A)

| kind | k | draws | A | H | A_evals_median | sum_A_over_sum_pkg |
|---|---|---|---|---|---|---|
| DEFECT |  4 | 205 | 0.815 (0.303 to 1.247) | 1.81 (1.30 to 2.25) |  361.0 | 0.822 |
| DEFECT |  8 | 205 | 1.16 (0.741 to 2.388) | 2.16 (1.74 to 3.39) |  837.0 | 1.68 |
| DEFECT | 16 | 205 | 2.08 (1.35 to 4.40) | 3.08 (2.35 to 5.40) | 1681.0 | 3.14 |
| CONTROL |  4 |  40 | 1.47 (0.986 to 2.322) | 2.47 (1.99 to 3.32) |  173.5 | 3.24 |
| CONTROL |  8 |  40 | 2.47 (1.64 to 4.52) | 3.47 (2.64 to 5.52) |  357.5 | 7.33 |
| CONTROL | 16 |  40 | 4.57 (2.94 to 9.15) | 5.57 ( 3.94 to 10.15) |  716.0 | 19 |

Timing control: frm() run twice on each draw, second over first: median 0.958, q1 to q3 0.347 to 1.030. Draws where 0.88.0 refused (no frm() point, no bounds): d-nb-cens-start40, d-wt-reml-scale1e-3.

<!-- END DSTARTS 1B SUMMARY2 -->

### 8.3 The join (item 5)

- Tracing changes nothing: 3965 of 3965 draws take the baseline's
  outcome, and the objective at the fit differs from the baseline's by at
  most 4.07e-10.
- 30 of the 54 paths fall outside the corpus's trace pattern. They
  include optimize_obj, check_convergence, newton_polish,
  nl_basis_descent, nl_sign_probe, ald_polish and the four quadrature and
  importance routes. The baseline's `trace_calls` therefore does not see
  them.
- **Not reached by the corpus at all** (0 calls in 3965 draws):
  quad_fit, quad_settle, quad_nest_fit, importance_fit,
  elf_quad_attempt, quad_sd_up_escape, frechet_ridge_gain, gev_xi_slope,
  and the two user-invoked multi-starts, frm_allfit and hmm_starts. The
  corpus has no quadrature, importance, Frechet or GEV case. Nothing
  here says G8 decides or fails on a fit.
- **Called on most fits and never acted:**

  | path | draws called |
  |---|---|
  | escape_stationary | 3925 |
  | mo_search | 3925 |
  | prior_conflict_escape | 3725 |
  | smooth_sd_refit | 3925 |
  | mixture_starts | 3925 |
  | open_end_rescue | 3925 |
  | elf_sawtooth_mark | 3925 |
  | nonfinite_not_converged | 3925 |
  | elf_scan_late | 340 |

  nl_flat_message (3925 calls) and nl_limit_message (241 calls) said
  nothing. Own time on control fits:
  - smooth_sd_refit: 91 s of the 743 control frm() seconds; 74 of the
    87 s of c-ext-coup-cw-smooth and 14 of the 19 s of
    c-ext-coup-cw-band, for no act.
  - nl_limit_message: 17.8 s on controls; 13.6 of the 141 s of
    c-ext-ode-theoph.
- **Acted** (draws / cases):

  | path | draws | cases | note |
  |---|---|---|---|
  | autoscale_decide (a plan) | 2705 | 136 | 2100 of them control draws |
  | restart_result (a restart kept) | 698 | 43 | |
  | check_convergence (accepts a nonzero code) | 149 | 17 | |
  | gp_start_scan | 100 | 5 | the five gp defect cases, every draw still short |
  | nl_basis_descent | 80 | 4 | |
  | ald_polish | 80 | 4 | 40 of them control draws |
  | nl_sign_probe | 79 | 4 | |
  | sd_up_escape | 40 | 2 | |
  | newton_polish | 39 | 2 | |
  | nl_pole_escape | 33 | 4 | |
  | autoscale_route_b | 23 | 2 | |
  | gp_second_descent | 20 | 1 | |
  | autoscale_starts (another start won) | 18 | 5 | |
  | natural_finish, fit_recovery_starts, optimizer_from_best | 1 each | 1 each | |

  nl_fit_off_saddle ran on 340 draws in 17 cases; it records no act.
- **Misses.** No path acted on any failing draw of d-nl-hill-step,
  d-nl-loose-pole or d-slope-corclamp-short. On 9 more failing cases
  only autoscale_decide, restart_result or check_convergence acted
  (d-alias-ri-reml, d-ill-poly8-bound, d-nb-cens-start30,
  d-nb-plateau-start25, d-nl-cumpow-s22, d-nl-pole-four,
  d-prior-start-zero-density, d-sep-linear-prior,
  d-wt-sigma-identity-excess; the failing-case table above).
- **Inclusive times are not costs** for elf_scan_late, gp_end_warn,
  nl_fit_off_saddle, autoscale_starts and autoscale_prefit. Each one's
  time holds whole fits: elf_scan_late and gp_end_warn force the promise
  of the nonlinear fit inside their call, and the other three call
  fit_assembled(). Their `ctl_sec` measures the fits, not the path.

### 8.4 Decides, outer-choice interactions, retirement (items 5 and 6)

From the decide table in 8.2 (340 runs). "Decides" means on is
CORRECT-*, off is not. The cost column is total on seconds over total
off seconds, one run each (awk over `decide-all.tsv`); read it as rough.

Phase 1b punch round 1 (review "## Phase 1b review", items 2 to 4)
corrected this section:
- the four "worsen" rows are now outer-choice interactions;
- sd_up_escape left the retirement list;
- each retirement candidate is classified against the corpus.

**Two switches remove more than their own path** (review item 4):
- Switching gp_start_scan off (it returns `obj`) also drops
  `.frmtmb_gp_alt` and `.frmtmb_gp_relin`, which gp_second_descent()
  reads, and `.frmtmb_gp_marginal`, which check_convergence()'s `gp_ok`
  reads. That switch therefore also turns off gp_second_descent and the
  gp verdict.
- Switching autoscale_decide off also drops the plan centered_tape0()
  reads after the fit (R/autoscale.R:2526). The 8 autoscale decides are
  value outcomes (off gaps 3.9 to 15.8), so they stand.

**Paths that decide a correct fit on the corpus:**

| switch | runs decided | cases | cost on/off |
|---|---|---|---|
| autoscale (plan off) | 8 of 93 DEFECT and NOREPRO runs | d-alias-slope-cor (3 draws, off 15.7 short), d-slope-bnd-prop, d-slope-facyear, n-slope-neg-reml (3) | 3.58 on those runs, 2.26 on 15 controls |
| nl_pole_escape | 5 | d-nl-hill3-probe-hole19 (3), d-nl-pole-ownside (2) | 5.17 |
| nl_sign_probe | 6 | n-nl-satexp-level (3), n-skewn-three-bodies (3) | 1.45 |
| autoscale_route_b | 5 (SE outcomes) | d-slope-bnd-prop (3), n-slope-neg-reml (2) | 0.86 |
| autoscale_starts | 1 | d-slope-grbyz | 3.24 |
| restart loop | 2 (SE outcomes) | d-slope-bnd-prop, d-slope-facyear | (a) |

(a) The restart switch discards only the restart's result, so its time
measures nothing.

**Where switching a path off reaches the reference, the defect is in an
outer choice or in the start, not in the path:**

- **d-slope-grbyz, sd_up_escape (3 of 3 draws): autoscale_starts()'s
  warning-count clause.** Reproduced by my own trace
  (`dev/dstarts-1b-grbyz.R`, log `dev/dstarts-1b-grbyz.log`) on draws 0
  to 2, with the same result on each draw:

  | sd_up_escape | default route | `n_old` | two centered candidates | outcome |
  |---|---|---|---|---|
  | on | 467.5305264, one `frmtmb_warning` | 1 | 465.2594413 and 465.2594400 (2.2711 better), 0 warnings, autoscale_fit_sound() FALSE: both rejected (`ok` FALSE) | SHORT-WARNED, gap 2.271 |
  | off | 468.2356481, 0 warnings | 0 | the same two pass and one is chosen | CORRECT-QUIET |

  Filed MEDIUM (backlog, "From lane dstarts"). sd_up_escape only
  triggers the clause and is not a retirement candidate.
- **d-nl-pole-ownside, nl_basis_descent and nl_fit_off_saddle (3 of 3
  draws each, both 284.45, the same off point -315.5613562): one
  interaction through nl_pole_escape.** Traced on draw 0, one process
  per arm (`dev/dstarts-1b-ownside.R`, log `dev/dstarts-1b-ownside.log`):
  - Both paths on: nl_fit_off_saddle's restarts make 4
    nl_basis_descent calls (gain 6.517) and hand nl_pole_escape the
    fit at -31.1075892. From there nl_pole_escape acts 0 times, so the
    fit stays 284.45 short.
  - Either path off: nl_pole_escape starts from the plain first fit,
    acts once, gains 285.6 and reaches -315.5613562.

  So the defect is that nl_pole_escape's search does not escape from
  the point the saddle restarts reach. Neither path is evidence against
  itself.
- **d-gp-hbypois, gp_start_scan (3 of 3 draws, on 1.62 short and
  silent).** The join shows gp_start_scan as the only path that acts on
  this case. Its start, the marginal's maximum, leads the fit to the
  lower maximum, and the tape's own start reaches the reference. That
  is the start itself, not an outer choice. As noted above, this switch
  also turns off gp_second_descent and the gp verdict.
- **d-nl-hill3-probe-hole19 draw 0, nl_sign_probe:** one draw. Not
  analysed further.

**Retirement candidates, against the corpus** (review item 3). The
design case of each path is the one its adding commit names (phase 1a
inventory, `origin` column); its tests are in the `tests_read` column.
Corpus classes are counted by `dev/dstarts-1b-classes.sh` (log
`dev/dstarts-1b-classes.log`), a grep of the case files.

| path | design case (adding commit) | corpus class | trigger met on the corpus? | verdict |
|---|---|---|---|---|
| mo_search | 1914837d, mo() fits in the wrong cone (22 of 200 chart-only fits 0.01 below) | 0 mo() cases | - | no corpus evidence |
| elf_sawtooth_mark, elf_scan_late | 4d3f0083, quantile_elf() on a tooth of the Laplace sawtooth (closed backlog 7438) | 0 quantile_elf cases | - | no corpus evidence |
| G8 routes, quad_sd_up_escape, elf_quad_attempt | the quadrature and importance rounds | 0 quadrature or importance cases | never called | no corpus evidence |
| frechet_ridge_gain, gev_xi_slope | Frechet and GEV fit checks | 0 cases | never called | no corpus evidence |
| frm_allfit, hmm_starts | user-invoked | not run by the corpus | never called | no corpus evidence |
| escape_stationary | f7bd5560, skew_normal() stalling at alpha = 0 (28 of 40 seeds, gap 24.69) | 2 skew_normal controls, 1 NOREPRO; 5 mixture or hmm controls, 1 mixture DEFECT | no fit stops at the declared point (0 acts in 3925 calls) | class present, trigger not met: no corpus evidence |
| prior_conflict_escape | 64ef4b19, a prior far from the data's slope (470 below; 3613.6 below) | 6 prior DEFECT cases, 1 NOREPRO | 0 acts in 3725 calls | class present, trigger not met |
| open_end_rescue, nonfinite_not_converged | 5abac940 and e5092b2f, a stop on a prior bound where the density is 0 or infinite | 4 cases with a prior bound | 0 acts in 3925 calls each | class present, trigger not met |
| mixture_starts | c0ed06ab, ordinal mixtures stepping to a degenerate class | 1 mixture DEFECT (unscored), 5 mixture or hmm controls | 0 acts in 3925 calls (default 0 jittered starts) | class present, trigger not met |
| smooth_sd_refit | d3b80d43, a smooth's sd on the wrong side of its boundary (0.53, 0.14, 0.59 short; backlog 7999) | 9 smooth controls and d-slope-smooth-flat (mechanism "smooth sd near 0") | the class and the boundary are present; 0 acts in 3925 calls; 91 of 743 control seconds | **the only corpus-supported retirement candidate** |

`gp_start_scan` has 5 gp cases, all DEFECT, and no gp control. Its
"decides 0" is 0 of 15 runs, all on cases that fail. So the corpus
cannot say what it does on a fit it gets right. Generic starts beat it
on the corpus (8.5), and it hurts d-gp-hbypois.

Paths that decide value outcomes on the corpus: autoscale (4 cases),
nl_pole_escape (2), nl_sign_probe (2) and autoscale_starts (1).
autoscale_route_b and the restart loop decide only SE outcomes, which
is lane dcert's ground.

### 8.5 Generic k-start policies (item 7)

Phase 1b punch round 1 (review items 1, 5 and 6) changed three things:
- every case that passes a user `start` was rerun with its starts
  spread around the cold start, the start frm() builds with no user
  start (`dev/dstarts-1b-policy-cold.R`, driver
  `dev/dstarts-1b-cold-drive.sh`, log `dev/dstarts-1b-cold-drive.log`:
  9 case files, 37 draws);
- 0.88.0 is now scored on the same tape as the policies (the user's);
- the cost is summed over draws beside the medians.

These cases pass a user start: d-nb-cens-start30, d-nb-cens-start40,
d-nb-plateau-start25, d-nl-hill-step, d-nl-pole-reslope,
d-nl-ridge-weakprior, d-prior-start-zero-density, c-ext-ode-lincmt-re
and c-ext-ode-theoph. `dev/dstarts-1b-summ3.R` writes the tables below
(`dev/dstarts-1b-out/summary3.md`, log `dev/dstarts-1b-summ3.log`).

<!-- BEGIN DSTARTS 1B SUMMARY3 (dev/dstarts-1b-summ3.R dev/dstarts-1b-out) -->

### Cases that pass a user start: starts around the user start and around the cold start

Cells: reached / short-warned / short-silent / other over the case's sampled draws. `user box`: the first run (dev/dstarts-1b-policy.R); `cold box`: the rerun (dev/dstarts-1b-policy-cold.R).

| id | draws | pkg_user_tape | H4_user_box | H4_cold_box | H16_user_box | H16_cold_box | A16_cold_box |
|---|---|---|---|---|---|---|---|
| c-ext-ode-lincmt-re | 1 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 |
| c-ext-ode-theoph | 1 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 | 1 / 0 / 0 / 0 |
| d-nb-cens-start30 | 5 | 0 / 5 / 0 / 0 | 0 / 0 / 5 / 0 | 5 / 0 / 0 / 0 | 0 / 0 / 5 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 |
| d-nb-cens-start40 | 5 | 0 / 0 / 0 / 5 | 0 / 5 / 0 / 0 | 0 / 0 / 0 / 5 | 0 / 0 / 0 / 5 | 0 / 0 / 0 / 5 | 0 / 0 / 0 / 5 |
| d-nb-plateau-start25 | 5 | 0 / 5 / 0 / 0 | 0 / 0 / 5 / 0 | 5 / 0 / 0 / 0 | 0 / 0 / 5 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 |
| d-nl-hill-step | 5 | 0 / 0 / 5 / 0 | 0 / 0 / 5 / 0 | 0 / 5 / 0 / 0 | 0 / 0 / 5 / 0 | 0 / 0 / 5 / 0 | 0 / 0 / 5 / 0 |
| d-nl-pole-reslope | 5 | 0 / 5 / 0 / 0 | 0 / 3 / 2 / 0 | 0 / 3 / 2 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 |
| d-nl-ridge-weakprior | 5 | 1 / 1 / 3 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 |
| d-prior-start-zero-density | 5 | 0 / 5 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 | 5 / 0 / 0 / 0 |

### Policies per draw (user-start cases with the cold box; everything on the user's tape)

| kind | policy | reached | short_warned | short_silent | other | quiet_of_reached |
|---|---|---|---|---|---|---|
| DEFECT | 0.88.0 |  41 | 74 | 45 | 45 | 11 |
| DEFECT | A_4 |  65 | 61 | 39 | 40 | 41 |
| DEFECT | H_4 |  85 | 51 | 29 | 40 | 55 |
| DEFECT | A_8 |  81 | 61 | 23 | 40 | 53 |
| DEFECT | H_8 |  98 | 46 | 21 | 40 | 68 |
| DEFECT | A_16 |  91 | 51 | 23 | 40 | 62 |
| DEFECT | H_16 | 108 | 42 | 15 | 40 | 75 |
| NOREPRO | 0.88.0 |   7 |  0 |  0 |  0 |  4 |
| NOREPRO | A_4 |   4 |  2 |  1 |  0 |  2 |
| NOREPRO | H_4 |   7 |  0 |  0 |  0 |  4 |
| NOREPRO | A_8 |   6 |  0 |  1 |  0 |  4 |
| NOREPRO | H_8 |   7 |  0 |  0 |  0 |  6 |
| NOREPRO | A_16 |   6 |  0 |  1 |  0 |  4 |
| NOREPRO | H_16 |   7 |  0 |  0 |  0 |  6 |
| CONTROL | 0.88.0 |  40 |  0 |  0 |  0 | 40 |
| CONTROL | A_4 |  39 |  0 |  1 |  0 | 37 |
| CONTROL | H_4 |  40 |  0 |  0 |  0 | 39 |
| CONTROL | A_8 |  39 |  0 |  1 |  0 | 37 |
| CONTROL | H_8 |  40 |  0 |  0 |  0 | 39 |
| CONTROL | A_16 |  40 |  0 |  0 |  0 | 37 |
| CONTROL | H_16 |  40 |  0 |  0 |  0 | 40 |

### What each policy does with 0.88.0's failing draws (DEFECT and NOREPRO, user's tape)

| pkg | draws | A_4 | H_4 | A_8 | H_8 | A_16 | H_16 |
|---|---|---|---|---|---|---|---|
| SHORT-SILENT | 45 | 13 / 15 / 17 / 0 | 13 / 12 / 20 / 0 | 18 / 12 / 15 / 0 | 18 / 7 / 20 / 0 | 23 / 7 / 15 / 0 | 23 / 7 / 15 / 0 |
| SHORT-WARNED | 74 | 31 / 28 / 15 / 0 | 31 / 34 / 9 / 0 | 39 / 30 / 5 / 0 | 39 / 34 / 1 / 0 | 44 / 25 / 5 / 0 | 44 / 30 / 0 / 0 |
| CORRECT-QUIET | 15 | 8 / 6 / 1 / 0 | 15 / 0 / 0 / 0 | 12 / 2 / 1 / 0 | 15 / 0 / 0 / 0 | 12 / 2 / 1 / 0 | 15 / 0 / 0 / 0 |
| CORRECT-WARNED | 33 | 17 / 9 / 7 / 0 | 33 / 0 / 0 / 0 | 18 / 12 / 3 / 0 | 33 / 0 / 0 / 0 | 18 / 12 / 3 / 0 | 33 / 0 / 0 / 0 |

H_k is the lower of frm()'s point and A_k's ends, so by construction it never ends above 0.88.0's objective: rows with H_gap > pkg_gap: 0 of 756.

### False alarms on controls (95% Clopper-Pearson)

| policy | false_alarms | short |
|---|---|---|
| 0.88.0 | 0/40 (0.000 to 0.088) | 0 |
| A_4 | 2/39 (0.006 to 0.173) | 1 |
| H_4 | 1/40 (0.001 to 0.132) | 0 |
| A_8 | 2/39 (0.006 to 0.173) | 1 |
| H_8 | 1/40 (0.001 to 0.132) | 0 |
| A_16 | 3/40 (0.016 to 0.204) | 0 |
| H_16 | 0/40 (0.000 to 0.088) | 0 |

### Agreement of starts: draws where a policy is SHORT-SILENT (its ends agree on a point short of the reference)

| id | draws | A16_silent | H16_silent | H16_gap | H16_reach | box | note |
|---|---|---|---|---|---|---|---|
| d-gp-zby-step | 5 | 5 | 5 | 6.02 to 6.02 | 4 to 4 | tape start |  |
| d-nl-cumpow-s22 | 5 | 5 | 5 | 1.87 to 1.87 | 7 to 7 | tape start | no maximum (only a supremum): no point can be correct |
| d-nl-hill-step | 5 | 5 | 5 | 0.719 to 0.719 | 5 to 5 | cold | the tape is NaN at the maximum (x^h overflows above h 308) |
| d-slope-facyear | 3 | 3 | 0 | -5.04e-05 to  8.30e-05 | 1 to 1 | tape start |  |
| d-slope-prior | 5 | 5 | 0 | 1.56 to 1.56 | 1 to 1 | tape start |  |
| n-nl-linbody-y1e6 | 1 | 1 | 0 | 2.27e-12 to 2.27e-12 | 1 to 1 | tape start |  |

### DEFECT cases (user's tape; cold box for user-start cases)

| id | draws | pkg_reached | A16_reached | H16_reached | H16_silent_short | unscored | centered_ref | cold_box |
|---|---|---|---|---|---|---|---|---|
| d-ald-qz-sigz | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-alias-ri-reml | 5 | 5 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-alias-slope-cor | 5 | 5 | 0 | 5 | 0 | 0 | TRUE | FALSE |
| d-cs-slope-corlim | 5 | 5 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-cum6-centered-se | 5 | 0 | 0 | 0 | 0 | 5 | TRUE | FALSE |
| d-ext-eam-wcens-rdm | 5 | 0 | 0 | 0 | 0 | 5 | FALSE | FALSE |
| d-ext-eam-wcens-wiener | 5 | 0 | 0 | 0 | 0 | 5 | FALSE | FALSE |
| d-gau1e5-sdzero | 5 | 5 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-gp-by-step | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-gp-byiso-step | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-gp-hbypois | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-gp-hsgp-sigz | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-gp-zby-step | 5 | 0 | 0 | 0 | 5 | 0 | FALSE | FALSE |
| d-ill-poly8-bound | 5 | 0 | 1 | 1 | 0 | 0 | FALSE | FALSE |
| d-mix-cum-reslope | 5 | 0 | 0 | 0 | 0 | 5 | FALSE | FALSE |
| d-nb-cens-start30 | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | TRUE |
| d-nb-cens-start40 | 5 | 0 | 0 | 0 | 0 | 5 | FALSE | TRUE |
| d-nb-plateau-start25 | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | TRUE |
| d-nl-cumpow-s22 | 5 | 0 | 0 | 0 | 5 | 0 | FALSE | FALSE |
| d-nl-hill-step | 5 | 0 | 0 | 0 | 5 | 0 | FALSE | TRUE |
| d-nl-hill3-probe-dense14 | 5 | 2 | 0 | 2 | 0 | 0 | FALSE | FALSE |
| d-nl-hill3-probe-hole19 | 5 | 3 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-nl-loose-pole | 5 | 0 | 0 | 0 | 0 | 0 | FALSE | FALSE |
| d-nl-pole-four | 5 | 0 | 0 | 0 | 0 | 0 | FALSE | FALSE |
| d-nl-pole-ownside | 5 | 0 | 0 | 0 | 0 | 0 | FALSE | FALSE |
| d-nl-pole-reslope | 5 | 0 | 5 | 5 | 0 | 0 | TRUE | TRUE |
| d-nl-ridge-weakprior | 5 | 1 | 5 | 5 | 0 | 0 | FALSE | TRUE |
| d-ord-shift1e6-pow | 5 | 0 | 0 | 0 | 0 | 5 | FALSE | FALSE |
| d-ord-shift1e6-prod | 5 | 0 | 0 | 0 | 0 | 5 | FALSE | FALSE |
| d-prior-start-zero-density | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | TRUE |
| d-sep-linear-prior | 5 | 5 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-slope-bnd-prop | 5 | 0 | 0 | 0 | 0 | 0 | TRUE | FALSE |
| d-slope-corclamp-short | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-slope-facyear | 5 | 5 | 0 | 5 | 0 | 0 | TRUE | FALSE |
| d-slope-grby3-noscale | 5 | 0 | 0 | 0 | 0 | 5 | TRUE | FALSE |
| d-slope-grbyz | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-slope-prior | 5 | 0 | 0 | 0 | 0 | 0 | FALSE | FALSE |
| d-slope-smooth-flat | 5 | 5 | 0 | 5 | 0 | 0 | TRUE | FALSE |
| d-slope-yz30 | 5 | 0 | 5 | 5 | 0 | 0 | FALSE | FALSE |
| d-wt-reml-scale1e-3 | 5 | 0 | 0 | 0 | 0 | 0 | FALSE | FALSE |
| d-wt-sigma-identity-excess | 5 | 0 | 0 | 0 | 0 | 0 | FALSE | FALSE |

Scored DEFECT cases: 33. H_16 reaches the reference on every sampled draw of 21, on some of 2, on none of 10; 0.88.0 (user's tape) on every draw of 7. Cases whose reference the corpus takes on the centered tape (their user-tape gaps carry its error, up to 3.6e-3 on d-slope-bnd-prop): d-alias-slope-cor, d-nl-pole-reslope, d-slope-bnd-prop, d-slope-facyear, d-slope-smooth-flat.

### Cost (seconds over 0.88.0 frm() on the same draw)

| kind | k | draws | A_median_q1_q3_max | H_median_q1_q3_max | A_summed | H_summed | A_evals_median |
|---|---|---|---|---|---|---|---|
| DEFECT |  4 | 205 | 0.804 (0.303 to 1.358; max 9.22) | 1.8 (1.30 to 2.36; max 10.2) | 0.817 | 1.82 |  342.0 |
| DEFECT |  8 | 205 | 1.35 (0.741 to 2.467; max 56.6) | 2.35 (1.74 to 3.47; max 57.6) | 1.68 | 2.68 |  836.0 |
| DEFECT | 16 | 205 | 2.22 (1.48 to 4.40; max 84.7) | 3.22 (2.48 to 5.40; max 85.7) | 3.14 | 4.14 | 1612.0 |
| CONTROL |  4 |  40 | 1.47 (0.986 to 2.261; max 4.82) | 2.47 (1.99 to 3.26; max 5.82) | 3.94 | 4.94 |  173.5 |
| CONTROL |  8 |  40 | 2.47 (1.64 to 4.62; max 10.1) | 3.47 (2.64 to 5.62; max 11.1) | 8.17 | 9.17 |  357.5 |
| CONTROL | 16 |  40 | 4.57 (2.94 to 9.44; max 26.3) | 5.57 ( 3.94 to 10.44; max 27.3) | 20.7 | 21.7 |  716.0 |

`summed`: total policy seconds over total frm() seconds over the draws; the median control frm() takes 0.0285 s, so the sum is driven by the heavy controls.

<!-- END DSTARTS 1B SUMMARY3 -->

Reading the tables:

- **The user-start box decided the plateau cases.** Started around
  the user's log shape of 30 or 25, every start stayed on the plateau
  (H_16 short-silent on 5 of 5 draws). Started around the cold start,
  A_16 and H_16 reach the reference on 5 of 5 draws of both
  d-nb-cens-start30 and d-nb-plateau-start25.
- **The earlier "agreement certifies nothing" claim is withdrawn.**
  What remains:
  - d-gp-zby-step is the one real case: 4 of 17 ends agree 6.02 short
    on 5 of 5 draws, with no warning.
  - d-nl-cumpow-s22 has no maximum, and d-nl-hill-step's tape is NaN at
    its maximum. No start can be correct there, so they say nothing
    about the certificate.
  - For starts alone (A_16) also: d-slope-prior (5 draws, ends agree
    8.53 short, where frm()'s point is better) and d-slope-facyear (3
    draws; a centered-reference case, so the user's tape error applies)
    and the control c-ext-ode-lincmt-re in the cold box (A_4 and A_8:
    all 4 and 8 ends agree on a point short of the reference, with no
    warning; A_16 reaches it).

  So agreement of ends fails as a certificate on 1 scored case for H_16
  and on 3 more for A_k (one of them a control), not on 5.
- **H_k and 0.88.0.** H_k never ends above 0.88.0's objective. That is
  true by construction: H_k is the lower of frm()'s point and A_k's
  ends (0 of 756 rows have H_gap above pkg_gap).
  - On 0.88.0's 45 short-silent draws (user's tape), H_4 reaches 13 and
    H_16 reaches 23.
  - On its 74 short-warned draws, H_4 reaches 31 and H_16 reaches 44.
  - H_16 reaches every sampled draw in 21 of 33 scored DEFECT cases,
    against 7 for 0.88.0.
  - Controls: H_16 has 0 false alarms in 40 (0.000 to 0.088). H_4 and
    H_8 have 1 in 40 (0.001 to 0.132): c-ext-ode-lincmt-re in the cold
    box, where frm()'s point is the only end at the maximum.
- **Starts alone (A_k) still cannot replace 0.88.0.** On the 48
  DEFECT and NOREPRO draws 0.88.0 gets right on the user's tape, A_16
  reaches 30. On controls it gives 3 false alarms in 40 (0.016 to
  0.204).
- **d-slope-bnd-prop** is now scored on one tape. On the user's tape
  0.88.0 reads 1.5e-3 to 3.6e-3 above the reference, while on the
  centered tape the baseline reads 4e-6 to 1e-4. So the case is short
  for 0.88.0 and for every policy alike on this tape. It carries the
  tape's error, and so do d-alias-slope-cor, d-nl-pole-reslope,
  d-slope-facyear and d-slope-smooth-flat.
- **Cost, summed over controls:** A costs 3.94, 8.17 and 20.7 times
  frm() for k = 4, 8, 16, and H costs 4.94, 9.17 and 21.7. The per-draw
  medians are 1.47, 2.47 and 4.57 (A) and 2.47, 3.47 and 5.57 (H), with
  a per-draw maximum of 27.3 (H_16). The median control frm() takes
  0.0285 s, so the sum is driven by the heavy controls. The reviewer's
  warm, interleaved runs on 5 controls (timing control 0.994 to 1.025)
  agree with the lane's per-draw values to within 20 percent.
- **Options the numbers support and rule out:**
  - Supported: 0.88.0's route plus k starts dispersed around the cold
    start, as a final check. It is paid for on every fit (summed 4.9
    to 21.7 times frm() on controls), and it needs a certificate other
    than agreement of ends where every start can fall into one basin
    (d-gp-zby-step).
  - Ruled out: a generic multi-start alone.
  - Agreement of ends is shown to fail on one case and is not ruled out
    as a certificate in general.

### 8.6 Phase 1a readings against the runs

No phase 1a reading is contradicted by a run.

Confirmed by runs:
- Rows-C1 and rows-D readings that nl_sign_probe and nl_pole_escape
  refit through `run()`: both decide cases when switched off (8.4).
- The interaction claims of 4.4, extended: a local improvement changes
  an outer choice between whole fits: autoscale_starts()'s warning
  count on d-slope-grbyz, nl_pole_escape's start on d-nl-pole-ownside
  (8.4).

Not exercised by the corpus, and still readings:
- Everything about G8.
- Section 6's quadrature items, which rest on their own runs (the
  corpus has no quadrature case).
- frm_allfit() and hmm_starts().

Section 4.4's table states what a path can replace. The runs add that
a path that only climbs (sd_up_escape, nl_basis_descent,
nl_fit_off_saddle) can trigger an outer choice that reports a worse
fit; the defect is the choice (8.4), not the path.

Withdrawn on the page in phase 1b punch round 1 (claims of phase 1b,
not 1a): "agreement of starts certifies nothing" on 5 cases (it rested
on the start box of the user-start cases; 1 case remains, 8.5); and
sd_up_escape, nl_basis_descent, nl_fit_off_saddle and gp_start_scan
as retirement candidates on the "worsen" evidence (8.4).

Nothing in phase 1a or 1b needs a user decision.

## Commit message

dev: d089 dstarts, start and escape paths: inventory and corpus join

Lane dstarts of design round d089. Phase 1a (static, with punch round
1): scripts parse the 169 R files of core and the eight extensions
(3876 functions), seed 521 candidates and triage each into 54 paths,
131 helpers, 16 start hooks or out with a reason, under six
completeness rules; ten groups by mechanism, 9638 lines, 14 acceptance
rules. Phase 1b on lane dcorpus's corpus (rellib-r29, 3965 draws, all
reproduced), with its punch round 1: the 54 paths traced with whether
each call acted; 340 runs with one path switched off; generic k-start
policies on 252 draws, user-start cases rerun from the cold start.
autoscale, nl_pole_escape, nl_sign_probe and autoscale_starts decide
value outcomes. Where switching a path off reaches the reference, the
defect is an outer choice: autoscale_starts() keeps a fit 2.27 below
another start because the default warned once (filed MEDIUM), and
nl_pole_escape does not escape from the point the saddle restarts
reach. Of the paths that never act, only smooth_sd_refit has its model
class and trigger in the corpus (91 of 743 control seconds). frm() plus
16 starts around the cold start reaches the reference on 23 of 45
silent-short draws, 0 false alarms in 40 controls, at 5.57 times frm()
per control draw (median) and 21.7 summed; starts alone lose the
random-slope cases frm() solves; agreement of ends fails on one scored
case (d-gp-zby-step). Backlog: a nested-quadrature fit moved by
escape_stationary() reports a logLik above the maximum (HIGH), the
autoscale_starts() warning clause and the quantile_elf() automatic
route's breakdown (MEDIUM), and 3 LOW.
