# Lane dcert: convergence codes, SE tiers, condition classes, support tiers

Design round d089, base bb39de74 (frmtmb 0.88.0), library
`C:/Users/adf44/source/r/rellib-r29`. Branch `wt-d89-dcert`.

Status: phase 1a (static inventory, items 1 to 5) done, and punch round 1
of its review (`dev/reviews/2026-12-09-dcert.md`, verdict FIX) applied;
the section "Punch round 1" lists each change. Phase 1b (the join to
lane dcorpus's baseline, items 6 to 8) is done: section "Phase 1b".
Two MINORs of the phase 1a re-check are applied: the S3 SE entry points
(rule (f) of section 2) and section 4 point 7 labeled a reading.

Phase 1a is mostly a reading of the code. Every count below is generated
by a script. A statement that a path catches or misses a case is a
reading of the code and is labeled a hypothesis unless a run is cited;
the runs are `dev/dcert-repro.R` and `dev/dcert-repro-hmm.R` (punch
round 1) and the reviewer's `dev/dcert-rev-*.R`.

## How each list was built

All scripts run from the worktree root with
`"C:/Program Files/R/R-4.6.1/bin/Rscript.exe" <script>`, one at a time.
Each log header prints `packageVersion("frmtmb")` and
`find.package("frmtmb")` (0.88.0, rellib-r29). Logs are in
`dev/dcert-out/` (gitignored); the blocks below are pasted from them by
`dev/dcert-paste.R`, not typed.

| Script | Builds | Completeness |
|---|---|---|
| `dev/dcert-classes-scan.R` | every string literal `"frmtmb_*"`, every argument name `frmtmb_*` and every call of a raising function (`frm_stop`, `frm_warning`, `frm_message`, `stop`, `warning`, `message`, `signalCondition`, the condition constructors, `se_boundary_act`) in `R/*.R` and `extensions/*/R/*.R`, from R's parser (`getParseData()`), with the chain of calls each sits in; a call written as an object's method (`hz$stop()`) is not counted | parser, not grep: 169 files; a literal in a comment is not a literal |
| `dev/dcert-classes.R` | `dev/design-d089/dcert-classes.tsv` (one row per condition class) and `dev/design-d089/dcert-unclassed.tsv` (every warning or message with no class of its own) | every identifier literal is put in one bucket (condition class, S3 class, attribute, registry, link, read only); the script stops on a literal left over. The reviewer's independent walker found the same 94 classes |
| `dev/design-d089/dcert-class-notes.tsv` | the manual columns of the class table: raised as, group, scope, claim, evidence, evidence kind | one row per class; the classifier reports a class with no note |
| `dev/dcert-functions.R` | `dev/design-d089/dcert-se-functions.tsv`: every function that computes, repairs or reports an SE, and the verdict functions, with route, the rule that put it in (`why`), size, callers, conditions raised and first doc sentence; also the lost-SE reasons and the optimizer-call count | by construction, six rules (below); the script stops on a function with no route |
| `dev/dcert-tiers.R` | `dev/design-d089/dcert-tiers.tsv`: every family of core and of every extension, its tier at its default link, every (family, link) pair of the T1 candidate families, one subclass row, and the structures that move a tier | core: `frmtmb:::family_registry`, `mixture()` and `custom_family()`; extensions: every export called with its defaults, the family constructors that need an argument called by hand, the rest listed; links: each T1 candidate's constructor run over 13 link names |
| `dev/dcert-repro.R`, `dev/dcert-repro-hmm.R` | punch round 1's own reproductions of the three silencing defects | 20 ulp draws where the case allows |
| `dev/dcert-paste.R` | pastes the generated blocks into this file | |

Where a column is a reading (claim, evidence, group, tier), the reading
is mine, from the raise site and the code around it; a reviewer can
check it against `dev/dcert-out/classes-work.txt`, which lists every raise
site of every class with its text.

## 1. Convergence verdicts

No extension runs an optimizer of its own; every `frm()` fit goes
through `check_convergence()` (R/fit.R:7741). Optimizer calls counted as
parser tokens (so a name inside a string does not count), including
`minqa::bobyqa()`, `nloptr::nloptr()` and `stats::optimHess()`:

<!-- gen:optimizers -->
```
optimizer calls (parser tokens) in core R/:
                      nlminb optim bobyqa nloptr optimHess
R/ald-qmodel.R             0     1      0      0         0
R/allfit.R                 0     0      1      1         0
R/autoscale.R              0     0      0      0         3
R/families-quantile.R      1     0      0      0         0
R/fit-restart.R            1     0      0      0         0
R/fit.R                    1     1      0      0         2
R/frame.R                  0     0      0      0         1
R/gp-start.R               4     1      0      0         0
optimizer calls in extensions/*/R: 0 
```
<!-- /gen:optimizers -->

That `check_convergence()` runs on every fit does not mean the user sees
its result: frmtmb.latent's `hmm_starts()` refits under
`suppressWarnings(suppressMessages())` and applies a verdict of its own
(row C7 below; run R3 below).

The verdicts a fit can carry, in the order `fit_assembled()` reaches
them (R/fit.R:2197 to 2247):

| Verdict | Set by | Evidence | What the user sees |
|---|---|---|---|
| `fit$opt$convergence`, `fit$opt$message` | the optimizer (nlminb by default) | the optimizer's own relative tolerances | fields; `diagnose()` prints them; they feed every verdict below |
| `fit$opt$restart` | `restart_result()` | a restart from the stop that ended without moving | `diagnose()` prints it |
| `fit$opt$nonfinite_trials` | `nlminb_trial_fn()` | count of trial points with a non-finite objective | `diagnose()` prints a count; no warning |
| C6 `fit$opt$ald_cert`, code 0 or `frmtmb_ald_local` | `ald_polish()` (asym_laplace without random effects) | the exact quantile-regression solution and a local proof; then a GLOBAL proof (`ald_global_case()`: concave in a reparameterization, with a fixed quantile and a constant sigma) or a GLOBAL search (`ald_quantile_search()`, `ald_scale_search()`, `ald_qmodel_search()`); only a fit proved global gets code 0 (R/ald-fixed.R:1444-1454) | code 0 and no warning when proved global; `frmtmb_ald_local` when proved local only |
| C5 `fit$opt$elf_scan`, `frmtmb_laplace_sawtooth` | `elf_sawtooth_mark()` (quantile_elf) | a scan of the objective for a HIGHER point; where it finds one it sets code 1 over the optimizer's 0 | the sawtooth warning; the code-1 is not also reported as `frmtmb_conv_code` (`elf_scan$code == 0` exemption, R/fit.R:7838) |
| `frmtmb_separation` (warning) | `check_convergence()` via `separation_check()` / `ald_cens_sep()` | a certificate along the direction the fit took, checked exactly (S9); binomial, bernoulli and beta_binomial only | warning; with a non-zero code it replaces the code verdict and returns early, and its message enters `chk$warnings` (see `se_explained` below) |
| `frmtmb_conv_code` (warning) | `check_convergence()` | code not 0, and not explained by separation, the ald proof, a boundary stop, an exact gp() whose stop matches a start-scan value (`gp_ok`), or a sawtooth scan whose optimizer code was 0; ends with the Newton-headroom clause (`conv_headroom()`, one Hessian) | warning with the gain in log-likelihood or "curvature unusable" |
| `gp_ok` (no class) | `check_convergence()` | an exact gp(): the stop is at the maximum to `grad_tol` AND its objective equals a value of the marginal's start scan (`.frmtmb_gp_marginal`, R/fit.R:7852-7853): a comparison against the scan's other maxima | the code warning is not raised |
| `frmtmb_converged_at_max` (message) | `check_convergence()` | nlminb "false convergence (8)" where `conv_headroom()` plus its flat bound is at most `min(conv_at_max_tol = 2e-5, grad_tol)`, nothing else warned, every SE finite, no gp() block | message "treated as converged" |
| `frmtmb_conv_gradient` (warning) | `grad_verdict()` | projected gradient (bounds removed, in `par_units`) above `grad_tol` as a trip-wire, then `grad_headroom()` above `grad_tol` or not finite (one Hessian) | warning with the three numbers |
| `frmtmb_conv_gradient_nonfinite` (warning) | `check_convergence()` | gradient at the stop not finite (needs a gradient that was computed) | warning |
| unclassed warning "Hessian is not positive definite" | `check_convergence()`, only under `se = TRUE`, `pdHess` FALSE and no `se_lost` | sdreport's `pdHess` | warning of class `frmtmb_warning` only |
| unclassed warning "importance correction used all its rounds" | `check_convergence()` on an `importance =` fit | round count and last move | warning of class `frmtmb_warning` only |
| boundary stop (no class of its own) | `se_boundary_stop()` | a gradient above `grad_tol` on a coefficient at the end of its range where the likelihood is level | the convergence warning is not raised; the SE check's boundary or limit message stands in |
| pre-fit boundary point (no class) | `autoscale_route_b()`, read by `check_convergence()` | the pre-fit's gradient in its centered coordinates (`fit$opt$prefit_point`) | `diagnose()` prints "in the centered coordinates" |
| `fit$cache$conv_classes` | `check_convergence()` | the names of the warnings above | read by `gp_basis_message()` and `nl_stop_warning()` to turn a message back into a warning |
| `se_explained = "convergence"` | `fit_assembled()` (R/fit.R:2228-2231) | ANY entry of `chk$warnings`, unless it is the only one and the stop was measured at the maximum, or the fit has SEs refused by name (asym_laplace). `chk$warnings` holds every `check_convergence()` message: the code and gradient warnings, the separation message when the code is not 0 (early return, R/fit.R:7777-7779), the importance-rounds warning, the "Hessian is not positive definite" warning, `frmtmb_ald_local` and the sawtooth message | the SE check (section 2) returns at once, so no boundary, limit or lost-SE verdict is raised for ANY parameter; run R1 below |
| `diagnose()` | the user | recomputes the gradient and reads the cached `grad_verdict`, `pdHess`, the SE analysis, flat directions (computed only when `pdHess` is FALSE or an SE is not finite), `|log sd| > 8`, separation (est > 10 and se > 10), dpar at the end of its link, predictor scale, singular components (sd < 1e-4 or |cor| > 1 - 1e-4, plus the SE check's boundary rows) | a printout and a list; "No convergence problems detected" when code 0, `pdHess`, no bad SE, no singular, separation, dpar or scale row, and no gradient warning |
| `frm_allfit()` | the user | refits with other optimizers; by default from the MLE (`start_from_mle = TRUE`) | a table of log-likelihoods |
| C7 `hmm_starts()` table and `$best` | frmtmb.latent | its own test on the RAW, unprojected gradient, `max|grad| / max(|logLik|, 1) <= grad_tol` (default 1e-3; R/hmm-starts.R:433-441), not `check_convergence()`'s; refits run under `suppressWarnings(suppressMessages())` (line 422) | a table with "converged" or "not converged"; the refits' own conditions, including those of the fit returned as `$best`, never reach the user; `?hmm_starts` does not say so (run R3 below) |

Verdicts raised by the start and restart paths that say whether the
returned point is the maximum (lane dstarts inventories the paths
themselves): `frmtmb_autoscale_starts`, `frmtmb_prior_multistart`,
`frmtmb_mixture_step_start`, `frmtmb_mixture_swap`, `frmtmb_nl_restart`,
`frmtmb_nl_multistart`, `frmtmb_nl_multistart_unsettled`,
`frmtmb_nl_saddle`, `frmtmb_nl_local`, `frmtmb_nl_limit`, the five
`frmtmb_nl_pole*` classes, `frmtmb_quad_runoff`, `frmtmb_quad_unsettled`,
and `frmtmb_gp_basis` (its warning form says "stopped short of its
maximum" without a convergence class). The class table has each.

What the evidence is. WITHDRAWN in punch round 1: phase 1a said "every
verdict of `check_convergence()` is local ... none asks whether another
maximum is higher". That is false. Three verdicts that
`check_convergence()` reads are global or compare maxima: the asym_laplace
proof or search (C6), the quantile_elf sawtooth scan (C5), and the exact
gp() comparison with its start scan (`gp_ok`). Every OTHER verdict of
`check_convergence()` is local: the optimizer's code, the gradient at the
stop, and the gain of one Newton step from the stop. Outside these three,
the evidence about other maxima comes from the start searches, each of
which speaks only when it finds a higher point.

The trip-wire gap is documented (`?frmtmb_control`, `grad_tol`; the
diagnostics vignette): a fit whose projected gradient stays under
`grad_tol` is never measured, however far short it is. (Phase 1b, 6.4:
on the corpus this gap is not what makes any failure silent; the silent
failures are other maxima.) A second hole, a
reading not yet run (H6): when `fit_outer_gr()` errors, `gvec` is NULL
and `g` is NA (R/fit.R:7782-7791); the gradient branch needs a finite
`g` and the non-finite branch needs a non-NULL `gvec`, so a code-0 fit
then gets no gradient verdict and no warning.

## 2. Standard-error routes and tiers

How the list is complete. Phase 1a picked functions by a name pattern
and missed 34 that the review named (`dev/dcert-rev-sefn-named.txt`),
among them the joint-covariance repair chain of R/predict.R and the
cluster-robust route of R/sandwich.R. The list is now built by six
rules, over every top-level function that R's parser finds in core and
in every extension:

- (a) every function of `R/se-check.R`, `R/se-reparam.R`,
  `R/joint-sparse.R` and `R/sandwich.R`;
- (b) every function whose code (comments removed) names an SE quantity:
  the lost-SE record (`se_lost`, `se_null`), the SE check's caches, the
  covariance (`cov.fixed`, `cov_fixed_*`), the joint covariance and its
  root, sdreport and its fields (`pdHess`, `jointPrecision`,
  `diag.cov.random`), the Hessian the check builds, and the SE routines
  by prefix (`se_boundary`, `se_edge`, `se_limit`, `se_tier`);
- (c) every exclusive helper: a function of the same package that is
  called, and whose every caller is already in the list, to a fixed
  point;
- (d) the convergence-verdict functions by name;
- (e) by hand, two functions that take the covariance as an argument and
  have a caller outside SE code (`vcov_brms_block()`,
  `joint_pos_map()`): the construction does not reach such a function,
  and any other one is a gap of it. Since rule (f), `vcov_brms_block()`
  is reached by (c), so (e) adds one;
- (f) the S3 SE entry points: every method of a covariance generic
  (`vcov`, `get_vcov`, `get_varcov`) in any package, by name (phase 1b
  re-check: the rebuild had dropped `vcov.frmtmb_fit`,
  `vcov.frmtmb_multiple`, `get_vcov.frmtmb_fit`, `get_varcov.frmtmb_fit`,
  and with them `interop_user_vcov()` and `interop_user_re()`, which (c)
  now reaches). The block below checks all six are in.

A function that only READS `vcov()`, `se.fit` or `Est.Error` (a
prediction, an interval) is a reader and is in the list only when rule
(b) or (c) puts it there. All 34 named functions are in.

<!-- gen:functions-summary -->
```
top-level functions parsed: 3876 in 169 files (core and extensions)
functions inventoried: 789  lines: 29917 
by rule: (a) whole file 175 ; (b) names an SE quantity 108 ; (c) exclusive helper 499 ; (d) verdict by name 2 ; (e) by hand 1 ; (f) S3 covariance method 4 
the six S3 entry points the phase 1b re-check named, in the table: 6 of 6; missing:  
S3 covariance methods: get_varcov.frmtmb_fit, get_vcov.frmtmb_fit, vcov.frmtmb_fit, vcov.frmtmb_multiple 
verdict functions matched by `pick` but already in by (a) to (c): 72 
the review's 34 named functions in the table: 34 of 34  missing:  
                                                           route   n lines
                 C1 check_convergence: code and gradient verdict   2   266
                    C2 Newton headroom (is the stop the maximum)  12   265
                                 C3 gradient verdict with bounds   7   229
                 C4 boundary stop (gradient above tol at an end)   2    74
                   C5 quantile_elf sawtooth scan (global search)   5   180
     C6 asym_laplace proof: local, global proof or global search   8   800
                           C7 frmtmb.latent hmm_starts() verdict   1   164
                                    D diagnose() and its readers  12   564
                                       F other fit-time verdicts  31  1564
                         G gp() verdicts and marginal covariance  77  2406
                               L latent residual reports and SEs  20   493
                                    N nonlinear verdicts and SEs  61  2234
                                      O other SE readers in core 175  7637
                                        P1 prediction SE readers  58  2717
                           P2 intervals, profiles and hypotheses   8   597
                          P3 emmeans and marginaleffects readers  27   823
                           P4 summary, vcov, ranef, coef readers  22   782
             S0 fit-time SE check driver, deferral and reporting  15   291
                      S1 outer Hessian build (AD or differences)  10   195
                     S10 asym_laplace kink route and certificate  38  1106
           S11 sdreport repair and lost-SE bookkeeping (se_lost)   9   264
                 S12 lost-SE messages and prediction SE warnings   5   299
   S13 joint covariance, its repairs and nonestimable directions  66  1606
                      S14 autoscale / pre-fit covariance mapping   5   222
 S15 reparameterized covariance (ill-conditioned design, factor)  23   627
         S16 post-fit readers (vcov, summary) and their warnings   6   269
                  S17 cluster-robust covariance (vcov_cluster())  12   461
                   S2 tiers 1 and 2 (solve, unit-diagonal solve)   4   172
                     S3 tier 3 (bound, nonfinite, flat, concave)   6   540
                                     S4 tier 3 curved-ridge test   3   123
                     S5 exact null spaces, mo() gaps, held nulls   5   152
               S6 re-measure of unresolved rows by the objective   3   233
     S7 boundary certificate (variance at 0, correlation at +-1)  26   571
  S8 limit certificate (coefficient run to the end of its range)  18   574
                                       S9 separation certificate   6   319
                                          X extension SE readers   1    98
whole-file function counts: R/se-check.R 104; R/se-reparam.R 33; R/joint-sparse.R 26; R/sandwich.R 12 
extension functions in the table, by package:

frmtmb.latent frmtmb.sample 
            1             1 
```
<!-- /gen:functions-summary -->

What each route does, read from the code (file:line of each function in
the TSV):

| Route | Computes | Runs when | Concludes | User sees | Cost (as documented, not measured here) |
|---|---|---|---|---|---|
| S0 driver (`se_check()`, `se_fit_analysis()`, `se_report()`, `se_deferred_report()`) | the analysis of S1 to S8 | after every other fit-time verdict, on the user's call, unless `check_se = "ignore"` or `se_explained = "convergence"` (any `check_convergence()` warning but a lone at-max one; section 1). With random effects it builds the Hessian at fit time only when the model has at most 10 outer parameters or `4 * np <= 0.25 * evals` (`se_check_at_fit()`); otherwise it waits for the first SE use | a named reason per lost parameter (`se_lost`) | `se_explained_pars()` drops parameters an earlier verdict explains: separation drops the parameters it names; a family fit check or the nonlinear flat message (`se_explained` = the family's name or `"nl_flat"`) sets `family = TRUE`, which drops EVERY lost parameter but a bound-held one (R/se-check.R:3629-3632; run R2 below); a latent limit drops its own. Then a grouped boundary gives the message `frmtmb_boundary_fit`; a family limit gives `frmtmb_limit_fit`; an asym_laplace kink gives `frmtmb_ald_no_se`; every other reason gives ONE unclassed warning from `re_check_act()`. Under `check_se = "stop"` the boundary and limit messages become an `frm_stop()` with no class of its own | `?frmtmb_control` (`check_se`): 8 to 23 percent of the fit on small models, 19 to 24 percent at 301 coefficients, 3 percent or less where it waited |
| S1 Hessian build | AD Hessian without random effects; central differences of the gradient with design-scaled steps and a retake of columns that rose by more than `tau_band` | inside S0, and by `conv_headroom()` and `grad_headroom()` | the matrix and its noise `E` | nothing | 2 to 4 gradients per outer parameter with random effects; about one gradient sweep per coefficient without |
| S2 tiers 1 and 2 | `solve(H)`; then the unit-diagonal solve with its smallest eigenvalue above `se_flat_tol` of the largest | always | kept only when `se_tier3_could_act()` finds nothing tier 3 would remove | sdreport's covariance bit for bit on a healthy fit | one solve, one eigen |
| S3 tier 3 | in order: bound-held, non-finite row, empty row (below the noise floor), then eigen-directions at or below `se_flat_tol` or their own noise; a negative direction is "concave" when `se_line_probe()` gains more than `grad_tol` | when S2 is refused or could be acted on | reasons `bound`, `nonfinite`, `flat`, `concave`, `illcond`; a pseudo-inverse over the kept directions | the reasons in the S0 warning; NaN in `vcov()`, `summary()`, `confint()` | one eigen; line probes |
| S4 curved ridge | Rayleigh-Ritz curvature on the ridge floor | for small eigenvalues between `se_flat_tol` and `se_ridge_screen` | a direction is flat or curved | through S3 | objective evaluations |
| S5 exact null spaces | `X d = 0` of each design; `mo()` categories with no row; null directions of held family parameters (`se_null_drop_held()`) and of boundary components (`se_null_boundary()`) | in S3 and at predictions | exactly flat directions, named | through S3 | a QR per design |
| S6 re-measure | second differences of the objective along rows the differences did not resolve (`se_axis_remeasure()`), and along small directions (`se_span_remeasure()`) | finite-difference Hessian with unresolved rows | replaces those rows; never tier 1 after | `diagnose()$remeasured`; `pdHess` of the re-measured matrix | objective evaluations |
| S7 boundary certificate | log sd at its edge (`se_at_edge()`, a doubling probe of the likelihood), a correlation past its clamp, `se_sd_gain_up()` | in S2 and S3, not under nested quadrature or importance | reason `boundary` (`se_relabel()` of `flat`); `gpwhite` for a gp() field | message `frmtmb_boundary_fit` ("Boundary (singular) fit") for a block over grouping levels; nothing for a smooth, gp() or hsgp() block (documented) | a few objective evaluations per log sd |
| S8 limit certificate | a coefficient run to the end of its range (`se_edge_limit()`), joint directions, separating rows | in S2 and S3 | reason `limit`, with six kinds (block below); quiet when every limit is a family parameter's | message `frmtmb_limit_fit`, else the S0 warning. For cumulative, categorical and poisson this is how quasi-separation shows: the reviewer's `dev/dcert-rev-sepT1.R` gave the unclassed lost-SE warning ("the maximum likelihood estimate does not exist") on 20 of 20 draws each, never `frmtmb_separation` | curvature probes; `se_limit_ranges()` up to 50 directions at up to 24 evaluations |
| S9 separation | `separation_check()`: a certificate along the fit's direction, for binomial, bernoulli and beta_binomial only; `ald_cens_sep()` | in `check_convergence()` | reason `separation`; `sdr_sep_lost()` removes the SEs on every path | warning `frmtmb_separation` | a null space of the interior rows |
| S10 asym_laplace SE | `ald_se_lost()` refuses the location SEs by name; `ald_sdr_refuse()` writes the refusal into the sdreport | every asym_laplace fit | reasons `kink`, `kinkre` | `frmtmb_ald_no_se` (keeps its class under `check_se = "stop"`), `frmtmb_ald_profile` | none |
| S11 sdreport repair | `sdr_rescue()` writes the analysis into the sdreport; `sdr_nan_nonpos()` | at the first SE use | reason `nocurv` (variance zero or negative); `sdr$se_lost` is the bookkeeping every reader uses | NaN rows | none beyond S0 |
| S12 messages | `se_lost_message()`, `se_lost_clauses()`; `se_pred_warn()` | at report time; at each prediction | one clause per reason | the S0 warning; `frmtmb_se_lost_prediction` once per prediction call | none |
| S13 joint covariance and its repairs | `get_joint_cov()` dense or sparse; the repair chain of R/predict.R (`joint_cov_repair()`, `joint_cov_lift()`, `joint_cov_lift_alias()`, `joint_move_aliases()`, `re_alias_null()`, `re_alias_dirs()`, `joint_null_add()`, `joint_cov_marginal()`, `joint_precision()`), which carries the outer repair into the joint matrix and adds the reason `repair`; `jc_nonest()`; `re_joint_cov()` for `ranef()`; the autoscale `joint_probe*()` readers that decide `frmtmb_joint_lossy` | at predictions, `ranef()`, `coef()` | a prediction that moves along a lost direction gets NaN | `frmtmb_se_lost_prediction`; `frmtmb_latres_dense` (refusal above the size limit); `frmtmb_ranef_dense`; `frmtmb_joint_lossy` | dense or sparse solves |
| S14 pre-fit covariance | the covariance of a fit reported at an autoscale pre-fit's optimum or boundary, through the exact map | autoscale route (b) | as S2 and S3 in the pre-fit's coordinates | as S0 | differences on the centered tape |
| S15 reparameterized covariance | the covariance in the QR coordinates of an ill-conditioned design, held as a factor | `hess_needs_reparam()` | the same reasons | `frmtmb_cov_products` | a second Hessian along the basis |
| S16 readers | `vcov()`, `summary()`, `par_est_se()`, `vcov_brms_block()`; `warn_nonfinite_cov()`, `solve_joint_precision()` | each call | NaN where lost | unclassed warnings "Some standard errors are not finite" (three texts), "The joint precision matrix is singular", and two ordinal-block warnings of `vcov_brms_block()` | none |
| S17 cluster-robust | `vcov_cluster()` and its helpers (R/sandwich.R): a sandwich from per-cluster scores; NaN rows for lost parameters | `vcov(fit, cluster = )` and readers that pass it | NaN where lost; a refusal or warning on too few clusters (R/sandwich.R:641, 653-659) | unclassed warning on too few clusters | one score per cluster |
| G, N, L, F, D, P1 to P4, O, X | gp() marginal covariance (`gp_marginal_cov()`), nonlinear hole SEs (`nl_hole_se()`), latent-residual SEs, other fit-time verdicts, `diagnose()`, and the readers in prediction, intervals (`hyp_par_cov()`), interop, `summary`/`ranef` methods, other core files and the extensions | see the TSV | | | |

Lost-SE reasons, from the package's own list (the loop vector of
`se_lost_clauses()`, R/se-check.R:5013-5017, read by
`dev/dcert-functions.R`), plus the joint covariance's `repair`:

<!-- gen:se-reasons -->
```
se_lost_clauses() loop entries: 19 
  bound, limit_end, limit_rise, limit_sep, limit_sep1, limit_sepother, limit_undefined, boundary, gpwhite, separation, short, flat, illcond, concave, shortcor, kinkre, nonfinite, nocurv, kink 
top-level reasons (limit_* as one): 14 
  bound, limit, boundary, gpwhite, separation, short, flat, illcond, concave, shortcor, kinkre, nonfinite, nocurv, kink 
limit kinds: 6 
  end, rise, sep, sep1, sepother, undefined 
"repair" set in R/predict.R at line(s): 125 (the joint covariance's repair; not in se_lost_clauses())
reasons with the joint covariance's: 15 
```
<!-- /gen:se-reasons -->

WITHDRAWN in punch round 1: phase 1a listed 10 reasons and 2 limit
kinds, from a reading of the assignments. The block above is the
package's own list.

What the SE evidence is. Tiers 1 to 3 read one Hessian at the stop.
S4, S6, S7 and S8 ask the likelihood itself along a few directions.
None of them asks whether the stop is the maximum: that is left to
section 1, and a fit with any `check_convergence()` warning (bar a lone
at-max one) gets no SE verdict at all.

## 3. Condition classes

<!-- gen:classes-summary -->
```
frmtmb 0.88.0 base commit bb39de74 
scanned R files: 130 with raise calls; identifier literals distinct: 149 
specific condition classes raised: 94 
  by route: class-arg literal 90 ; check_convergence msgs names 4 (not also literal)
generic classes from frm_condition_class(): 27 
non-condition frmtmb_* names: 55 
why
                                         attribute name 
                                                      8 
                                     link function name 
                                                      1 
                 read only (inherits/any), never raised 
                                                      1 
                                          registry name 
                                                      8 
                      S3 object class (methods defined) 
                                                     29 
S3 object class (structure/class<-, no condition raise) 
                                                      8 
read-only, never raised: frmtmb_conv_ 
classes by package:

       frmtmb    frmtmb.eam frmtmb.sample 
           90             2             2 
classes by kind (per class; gp and boundary classes set by hand):

          error   error,warning         message message,warning         warning 
             19               3              20               2              50 
classes whose class is lost under check_se = "stop": 4 
  frmtmb_boundary_fit, frmtmb_gp_basis, frmtmb_gp_white, frmtmb_limit_fit 
raise calls of signalCondition() or a constructor: 2 
 R/conditions.R:320 in frm_match_arg: errorCondition(paste0("`", name, "` ", what), call = sys.call(sysp))
 R/gp-start.R:1978 in gp_chol_pd: signalCondition(structure(class = c("gp_not_pd", "condition"), list(message = conditionMessage(cnd), call = NU
classes with no test naming them: 15 
  frmtmb_ald_profile, frmtmb_autoscale_prefit_error, frmtmb_cov_products, frmtmb_draw_dims, frmtmb_draw_wide_tail, frmtmb_frechet_nu_near_edge, frmtmb_gev_xi_edge, frmtmb_gev_xi_near_edge, frmtmb_gp_laplace, frmtmb_latres_dispersion, frmtmb_modes_no_condsd, frmtmb_ord_unplaced, frmtmb_osa_nonfinite, frmtmb_predict_na, frmtmb_prior_unbounded 
classes with no site found: 0 
   
classes by group:

  approximation        argument        boundary    conditioning     convergence 
              7               5               6               1               7 
           cost            data   extension API    family range     fit failure 
              4               3               3               6               3 
identifiability           limit   local optimum        post-fit      prediction 
              2               2              15               8              17 
             SE      separation 
              4               1 
classes by scope:

    api  approx    cost     fit   input postfit 
      3       7       4      42       9      29 
group x kind:
                 
                  error error,warning message message,warning warning
  approximation       3             1       0               0       3
  argument            4             0       0               0       1
  boundary            0             0       1               2       3
  conditioning        0             0       0               0       1
  convergence         0             0       1               0       6
  cost                1             0       1               0       2
  data                0             0       1               0       2
  extension API       2             0       0               0       1
  family range        1             0       3               0       2
  fit failure         2             0       0               0       1
  identifiability     0             0       0               0       2
  limit               0             0       1               0       1
  local optimum       0             0       9               0       6
  post-fit            5             0       0               0       3
  prediction          1             1       3               0      12
  SE                  0             1       0               0       3
  separation          0             0       0               0       1
group x evidence_kind:
                 
                  M-cert M-curv M-obj R-arg R-data R-est R-num
  approximation        0      2     2     1      1     1     0
  argument             0      0     0     4      1     0     0
  boundary             0      0     4     0      0     2     0
  conditioning         0      0     0     0      0     0     1
  convergence          0      3     4     0      0     0     0
  cost                 0      0     0     1      0     0     3
  data                 0      0     0     0      3     0     0
  extension API        0      0     1     2      0     0     0
  family range         0      0     2     1      0     3     0
  fit failure          0      0     2     0      0     1     0
  identifiability      0      0     1     0      0     0     1
  limit                0      0     1     0      0     1     0
  local optimum        1      0    14     0      0     0     0
  post-fit             0      0     3     4      1     0     0
  prediction           0      0    10     4      1     1     1
  SE                   0      0     1     1      0     0     2
  separation           1      0     0     0      0     0     0
scope x evidence_kind:
         
          M-cert M-curv M-obj R-arg R-data R-est R-num
  api          0      0     1     2      0     0     0
  approx       0      2     3     0      1     1     0
  cost         0      0     0     1      0     0     3
  fit          2      3    27     1      0     7     2
  input        0      0     0     6      2     0     1
  postfit      0      0    14     8      4     1     2
scope x raised_as:
         
          error error,warning message message,warning refusal refusal,error
  api         2             0       0               0       0             0
  approx      2             1       0               0       0             0
  cost        1             0       1               0       0             0
  fit         2             0      15               1       0             0
  input       0             0       1               0       4             1
  postfit     2             1       3               0       5             0
         
          warning warning,error warning,message
  api           1             0               0
  approx        4             0               0
  cost          2             0               0
  fit          22             1               1
  input         3             0               0
  postfit      18             0               0
classes about the fit (scope fit or approx): 49  of which no test names: 7 
fit/approx classes whose evidence is a reading, not a measurement: 12 
  frmtmb_ald_no_se (R-arg), frmtmb_discrete_loglik (R-est), frmtmb_frechet_nu_near_edge (R-est), frmtmb_gev_xi_edge (R-est), frmtmb_gev_xi_nonregular (R-est), frmtmb_gp_nugget (R-est), frmtmb_ill_design (R-num), frmtmb_joint_lossy (R-num), frmtmb_latres_dispersion (R-est), frmtmb_latres_laplace (R-data), frmtmb_ord_unplaced (R-est), frmtmb_quad_bound (R-est) 
local optimum classes: 15  raised as message: 9 
out of certificate scope (input, api, postfit, cost): 45 
frm_warning/frm_message calls with no class argument: 161 

frm_message frm_warning 
         43         118 
unclassed warning/message sites by group:
                                                
                                                 frm_message frm_warning
  approximation (importance ESS)                           0           2
  boundary (open end held)                                 0           1
  boundary (prior end, not shown unbounded)                0           1
  check failure (a fit-end check errored)                  0           4
  convergence (pre-fit did not converge)                   0           1
  data                                                     0           1
  deprecation                                              0          25
  family range (fit check)                                 0           4
  family range (numerics)                                  0           2
  fit failure (ODE solve)                                  0           2
  identifiability (family fit check)                       0           8
  identifiability (nonlinear flat directions)              0           1
  local optimum (autoscale start choice)                   2           2
  local optimum (symmetric start)                          0           1
  other (input, post-fit, progress)                       39          46
  SE (interval of a variance component)                    0           2
  SE (joint precision singular)                            0           1
  SE (lost standard errors: the main SE warning)           0           1
  SE (prediction draws at estimates)                       0           1
  SE (prediction draws of group effects)                   0           3
  SE (user vcov)                                           0           1
  SE (vcov block alignment)                                0           2
  SE (vcov full alignment)                                 0           1
  SE (vcov/summary non-finite)                             0           3
  start values                                             2           2
frm_stop calls: 2078  with class: 56 
bare base raisers (stop/warning/message/signalCondition): 17 
```
<!-- /gen:classes-summary -->

Reconciliation with the brief's 143. The brief's count is reproduced by
`grep -ohE '"frmtmb_[a-z_]+"' R/*.R | sort -u | wc -l` (143), the
distinct quoted `frmtmb_*` strings of core `R/`. That count mixes
condition classes with S3 object classes, attribute names and registry
names. The parser-based count above separates them (specific condition
classes, generic classes made by `frm_condition_class()`, and the
`frmtmb_*` names that are not conditions).

Condition classes that do not start with `frmtmb_`: the block above
lists every `signalCondition()` and condition-constructor call. One is a
class: `gp_not_pd` (R/gp-start.R:1978), signalled inside `gp_chol_pd()`
and caught by its own handler at line 1987. It never reaches the user,
so it is EXCLUDED from the table. The other is `frm_match_arg()`'s
`errorCondition()`, which `frm_stop()` reclasses as `frmtmb_error`.

The `kind` column is per class (punch round 1): `frmtmb_gp_laplace` is
a warning only; `frmtmb_boundary_fit` and `frmtmb_limit_fit` are
messages only; `frmtmb_gp_basis` and `frmtmb_gp_white` are a message
(at the white limit, through `se_boundary_act()`) or a warning. Under
`check_se = "stop"`, `se_boundary_act()` raises `frm_stop(msg)` with no
class argument, so those four classes are lost (column `check_se_stop`;
count in the block above). `frmtmb_ald_no_se` and
`frmtmb_mi_laplace_error` keep their class under "stop".

What the class table shows, by reading:

1. The most frequent fit-correctness warnings have no class of their
   own. The lost-SE warning of S0 (`re_check_act()`, R/fit.R:3853), the
   "Hessian is not positive definite" and the importance-rounds
   warnings of `check_convergence()`, the three `warn_nonfinite_cov()`
   texts, `solve_joint_precision()`, the nonlinear flat-direction
   warning (`nl_flat_message()`, R/fit.R:2201; class vector
   `frmtmb_warning, warning, condition` in run R2), eight family fit
   checks, and the autoscale pre-fit's non-convergence warning are all
   `frmtmb_warning` only. `dev/design-d089/dcert-unclassed.tsv` lists
   every unclassed warning and message site with a group.
2. A verdict can silence another, more widely than phase 1a said.
   WITHDRAWN: phase 1a said each verdict removes "the SE check's report
   of the parameters they explain". The mechanism, read and run:
   - `se_explained = "convergence"` is set by ANY entry of
     `chk$warnings` (section 1), and `se_check()` then returns before
     its analysis is reported, for every parameter. Run R1: with a
     separating indicator and a group sd at 0, the default fit (code 0)
     gives `frmtmb_separation` and `frmtmb_boundary_fit`; the same
     nlminb run reported with code 9 gives `frmtmb_separation` only,
     with `se_explained = "convergence"` and no lost parameter on
     record. Code 9 is what `separation_check()`'s own roxygen records
     under OpenBLAS on a separated fit, so the loss can depend on the
     platform; this lane forced the code and did not run OpenBLAS.
   - `se_explained` = a family's name or `"nl_flat"` makes
     `se_explained_pars()` return `family = TRUE`, which removes every
     lost parameter but a bound-held one, not only those the warning
     names. Run R2: a nonlinear alias `a + b` with `a ~ 1 + (1 | g)` and
     no group effect gives the unclassed alias warning and no boundary
     message on 20 of 20 ulp draws, although the analysis lost
     `boundary`; the same model without the alias gives
     `frmtmb_boundary_fit` on 20 of 20. Same objective.
   The design must keep or replace this, because the corpus sees only
   the surviving condition.
3. Messages carry fit verdicts. `frmtmb_boundary_fit` and
   `frmtmb_limit_fit` are messages under `check_se = "warning"`
   (`se_boundary_act()`, R/se-check.R:3786), as are most local-optimum
   classes (count in the block above). `suppressMessages()` hides them.
4. Evidence kinds: most classes about the fit or an approximation
   (scope `fit` or `approx`) rest on a measurement of the objective or
   its curvature. The block above lists the ones that rest on a reading
   alone. `frmtmb_gev_xi_edge` is now among them: its first site
   (R/families-extreme.R:774) fires on the estimate alone when xi has a
   predictor. `frmtmb_ill_design` claims that the optimizer "can stop
   short of the maximum and say nothing" on a design-condition rule plus
   a bound, with no measurement of the stop: a false-alarm candidate for
   phase 1b. (Phase 1b, 6.3: WITHDRAWN as a false-alarm candidate; it
   fired on no right corpus draw.)
5. Tests. "tests" in the TSV lists the test files that name the class,
   with the number of lines; it is not a proof that a test pins the
   class. The block above lists the classes no test file names.

Out of the certificate's scope (scope `input`, `api`, `postfit` or
`cost`): the count is in the block above. They stay whatever the design.

### Runs behind items 2 and C7

Run R1 and R2, `dev/dcert-repro.R` (own data and seeds, chosen by the
script as the first seed whose control arm shows the boundary message):

<!-- gen:repro -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/rellib-r29/frmtmb.latent 

== R1 separation + group sd at 0
seed 2027 w=[frmtmb_separation] m=[] 
seed 2028 w=[frmtmb_separation] m=[frmtmb_boundary_fit] 
R1 seed: 2028 
default  code=0 obj=191.631376466 se_explained=NULL w=[frmtmb_separation] m=[frmtmb_boundary_fit] lost=boundary/separation
code 9   code=1 obj=191.631376466 se_explained=convergence w=[frmtmb_separation] m=[] lost=none
R1 default optimizer, 20 ulp draws of x:
t1
code=0 w=[frmtmb_separation] m=[frmtmb_boundary_fit] 
                                                  20 
R1 code-9 report of the same run, 20 ulp draws:
t9
code=1 w=[frmtmb_separation] m=[] 
                               20 

== R2 nonlinear alias + group sd at 0
seed 77 control w=[] m=[] 
seed 78 control w=[] m=[] 
seed 79 control w=[] m=[frmtmb_boundary_fit] 
R2 seed: 79 
alias   obj=101.1147038
control obj=101.1147038
alias warning class: frmtmb_warning,warning,condition 
  text: The coefficients a_Intercept, b_Intercept of the nonlinear parameters 'a', 'b' are not identified: at the optimum the likelihood is flat along a combination of  
alias model, 20 ulp draws:
tA
w=[frmtmb_warning] m=[] se_explained=nl_flat lost=boundary/flat 
                                                             20 
control model, 20 ulp draws:
tC
w=[] m=[frmtmb_boundary_fit] 
                          20 

== R3 hmm_starts() and the winning refit's conditions

-- d4 
original fit: w=[] m=[]  logLik -1096.095756 
hmm_starts() call: w=[] m=[] 
  start    logLik     grad_rel    status
1     0 -1096.096 6.386545e-07  original
2     1 -1087.996 1.346913e-07 converged
3     2 -1087.996 5.014748e-07 converged
4     3 -1096.096 8.264107e-07 converged
5     4 -1096.096 9.756670e-07 converged
6     5 -1087.996 1.778728e-06 converged
7     6 -1096.096 9.024503e-07 converged
a refit won: TRUE  best logLik -1087.996465 
the winning call evaluated again: w=[] m=[]  logLik -1087.996465 

-- d4 + (1 | h) 
original fit: w=[] m=[]  logLik -1095.618598 
hmm_starts() call: w=[] m=[] 
  start    logLik     grad_rel    status
1     0 -1095.619 3.199029e-07  original
2     1 -1095.619 8.167982e-07 converged
3     2 -1087.505 1.145204e-07 converged
4     3 -1087.505 7.226081e-07 converged
5     4 -1095.619 1.735928e-08 converged
6     5 -1087.505 5.427868e-07 converged
7     6 -1095.619 7.499229e-08 converged
a refit won: TRUE  best logLik -1087.504597 
the winning call evaluated again: w=[] m=[]  logLik -1087.504597 
done
```
<!-- /gen:repro -->

Run R3, `dev/dcert-repro-hmm.R`: probe D4 of frmtmb.latent's
`test-hmm-starts.R`, with `frmtmb_control(grad_tol = 1e-9)` in arm
"tight". Each refit is run again alone from the same start; its
log-likelihood matches the table row, so the replication is exact.
Refits 5 and 6 of arm "tight", which `hmm_starts()` lists as
"converged", each raise `frmtmb_conv_gradient` when run alone; the
`hmm_starts()` call raises nothing. Refit 5 is at the mode that wins;
`$best` is refit 1, the first to reach it, which is clean. So the
returned fit's own conditions are muffled when it is a refit that warns,
and `hmm_starts()`'s "converged" disagrees with `check_convergence()`.

<!-- gen:repro-hmm -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/rellib-r29/frmtmb.latent 

== R3 hmm_starts() and the winning refit's conditions

-- h3 
original fit: w=[] m=[]  logLik -1096.091263 
hmm_starts() call: w=[] m=[] 
  start    logLik     grad_rel    status
1     0 -1096.091 1.257388e-08  original
2     1 -1096.091 5.624644e-07 converged
3     2 -1087.955 1.702839e-07 converged
4     3 -1087.955 6.004763e-07 converged
5     4 -1096.091 5.306714e-07 converged
6     5 -1087.955 7.041943e-07 converged
7     6 -1087.955 4.518927e-07 converged
a refit won: TRUE  best logLik -1087.954694 
the winning call evaluated again: w=[] m=[]  logLik -1087.954694 
  refit 1 alone: logLik -1096.091263 (table -1096.091263) w=[] m=[]
  refit 2 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]
  refit 3 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]
  refit 4 alone: logLik -1096.091263 (table -1096.091263) w=[] m=[]
  refit 5 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]
  refit 6 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]

-- tight 
original fit: w=[frmtmb_conv_gradient] m=[]  logLik -1096.095756 
hmm_starts() call: w=[] m=[] 
  start    logLik     grad_rel    status
1     0 -1096.096 5.628197e-07  original
2     1 -1087.996 2.655624e-07 converged
3     2 -1087.996 3.903044e-07 converged
4     3 -1096.096 1.762245e-07 converged
5     4 -1096.096 1.746460e-07 converged
6     5 -1087.996 1.233947e-06 converged
7     6 -1096.096 5.832579e-07 converged
a refit won: TRUE  best logLik -1087.996465 
the winning call evaluated again: w=[] m=[]  logLik -1087.996465 
  refit 1 alone: logLik -1087.996465 (table -1087.996465) w=[] m=[]
  refit 2 alone: logLik -1087.996465 (table -1087.996465) w=[] m=[]
  refit 3 alone: logLik -1096.095756 (table -1096.095756) w=[] m=[]
  refit 4 alone: logLik -1096.095756 (table -1096.095756) w=[] m=[]
  refit 5 alone: logLik -1087.996465 (table -1087.996465) w=[frmtmb_conv_gradient] m=[]
  refit 6 alone: logLik -1096.095756 (table -1096.095756) w=[frmtmb_conv_gradient] m=[]
done
```
<!-- /gen:repro-hmm -->

## 4. The user's view

What a user may conclude from a fit that raised no condition, read from
the code and the help pages. Each point names the code or page it rests
on.

1. The optimizer's stop is a local maximum to `grad_tol` in
   log-likelihood, IF the projected gradient reached `grad_tol` and was
   measured. A fit whose gradient stays below `grad_tol` is not
   measured at all (`grad_verdict()`; documented in `?frmtmb_control`,
   `grad_tol`, with a measured example 297 units short).
2. That the maximum is the highest is shown only for an asym_laplace fit
   proved global (code 0 from `ald_polish()`), checked for a quantile_elf
   fit by its scan and for an exact gp() against its start scan, and
   otherwise searched only by the start paths, which speak only when
   they find a higher point. `?frm` documents silent misses: 1 of 744
   gp() fits short by up to 0.56 with no warning, and 1 of 89 nonlinear
   sign-pattern fits short by 1.84.
3. Every standard error was judged, IF the check ran at fit time and no
   `check_convergence()` warning (bar a lone at-max one) stopped it. On
   a mixed model above the work rule it waits for the first SE use, so a
   fit can return with no condition and warn at `summary()` (documented
   in `?frmtmb_control` and the vignette; contradicted by `?frm`, see
   below).
4. A smooth, gp() or hsgp() block at its limit loses its SEs with no
   condition (documented under `check_se`); a boundary or limit verdict
   is also lost under a family fit check or the nonlinear flat message
   (run R2).
5. A boundary or limit fit is a message, so `suppressMessages()` or a
   quiet wrapper removes the only signal; under `check_se = "stop"` it is
   an error without its class.
6. On an `importance =` fit there is no gradient criterion at all; the
   only warnings are the ESS and round-cap ones (`check_convergence()`
   comment; `?diagnose`).
7. A fit returned by `hmm_starts()` carries none of its own conditions.
   This is a READING of R/hmm-starts.R:422 (refits under
   `suppressWarnings(suppressMessages())`). Run R3 shows muffled warnings
   only at `frm()`'s `grad_tol = 1e-9`, and there the refit returned as
   `$best` was itself clean.

Per group, what a condition of the group tells the user (claims in the
`claim` column of the class table):

- convergence: the stop is measured short of a local maximum, or could
  not be measured; the estimates and SEs are those of the stop.
- local optimum: a higher maximum was found from another start (and,
  for the message forms, returned), or the point is proved only local.
- boundary, limit: a parameter is at the edge of its range; its SE is
  NaN and the others are those of the edge model.
- separation: the maximum is at infinity along named coefficients.
- family range: a family parameter is at or near a nonregular edge.
- SE, prediction: a reported SE or band is NaN, conditional, or loses
  digits.
- approximation: the Laplace or quadrature objective is not accurate
  here.
- fit failure: the fit errored or its log-likelihood is impossible.
- identifiability, conditioning: a direction is not determined, or the
  design may let the optimizer stop short.

Claims the documentation makes that no code checks, or that the code
contradicts (readings; filed below):

1. `?frm`, argument `se`: "Either way the fit builds the Hessian at the
   optimum and warns when a parameter has no standard error". The code
   defers the build and the warning to the first SE use on mixed models
   above the work rule (`se_check_at_fit()`, R/se-check.R:3600), as
   `?frmtmb_control` (`check_se`) and the diagnostics vignette say; and
   it skips the check after any `check_convergence()` warning.
2. The diagnostics vignette, step 4: optimizers that agree under
   `frm_allfit()` "usually" mean a flat ridge, "not a wrong answer".
   `?frm` says `frm_allfit()` cannot show a higher maximum, because it
   starts every optimizer from one point (by default the MLE). No code
   measures the vignette's claim.
3. `?frm`, `@srrstats RE3.0`: "Models that fail to converge raise
   warnings". The trip-wire gap (point 1 above) and the importance route
   are exceptions that `?frmtmb_control` documents.
4. The diagnostics vignette, step 7: below a gain of 1e-3 "nothing you
   report can move". This holds under the quadratic model at the stop
   (a move of at most about sqrt(2e-3), 0.045, standard errors); it
   says nothing about another maximum, and no code checks it.
5. `diagnose()` prints "No convergence problems detected" only when the
   code is 0, so a fit that `frm()` called converged at the maximum
   (`frmtmb_converged_at_max`, code not 0) never gets the line; and the
   line ignores `extreme_theta` (R/confint.R:2089). WITHDRAWN: phase 1a
   also said it ignores `flat`; `flat` is computed only when `pdHess`
   is FALSE or an SE is not finite (R/confint.R:1867), which already
   withholds the line. `diagnose_singular()` cuts at sd < 1e-4 in the
   response's units, which R/se-check.R:3803 says misreads a binomial
   group sd of 1.35e-4 (bin15, seed 57); its `singular_from_se()` rows
   cover the SE check's boundary verdicts.
6. `?hmm_starts` does not say that the refits' conditions are muffled,
   nor that its "converged" is a relative test on the raw gradient.

## 5. Support tiers, first draft

Tiers, by what the package can show about the returned point:

- T1: a unique maximum by a known theorem, for the (family, link) pairs
  that the theorem covers. The theorems cited cover only the links in
  `t1_links` of `dev/dcert-tiers.R` (canonical links and log-concave
  CDFs); every other link the constructor accepts is T2. The theorem
  also needs a full-rank design, which frame assembly checks
  (rank-deficient columns are dropped), and no separation. Separation is
  certified (S9, `frmtmb_separation`) for binomial, bernoulli and
  beta_binomial only; for cumulative, categorical and poisson the S8
  limit certificate catches quasi-separation, but only as the unclassed
  lost-SE warning (reviewer's run, `dev/dcert-rev-sepT1.log`).
- T2: no uniqueness theorem known to this lane; the package checks a
  local maximum only (section 1) and the SE routes (section 2).
- T3: known to have several maxima or a nonregular edge, and the
  package states a search, a scan or a proof for it.
- T4: known to have several maxima, and the package states no search.
- NC: no convergence criterion applies (an `importance =` fit). This is
  another axis than T1 to T4; phase 1a put it in T4, which misused T4.
- U: not settled by this lane.

A family row gives the tier at the family's default link with no
structure added: no random effects, no nonlinear body, no distributional
submodel, no autocorrelation. The family-link rows give each accepted
link of the T1 candidates. One subclass row: asym_laplace with a fixed
quantile and a constant sigma is T1, since the package proves its
maximum global (`ald_global_case()`). A structure moves the model to the
tier given for it, or lower.

<!-- gen:tiers -->
```
families: 76 (core registry 55 names + mixture + custom_family(); extensions 19 )
tier table entries never used:  
families by tier at the default link (no structure added):
    
     frmtmb frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn
  T1     14               0          0             0            0
  T2     27               0          0             0            0
  T3      7               0          0             2            0
  T4      8               0          0             1            0
  U       1               1          5             0            8
    
     frmtmb.survival
  T1               0
  T2               2
  T3               0
  T4               0
  U                0
(family, link) pairs of the T1 candidate families, by a run of each constructor over 13 links: 68 accepted
                
                 T1 T2
  acat            1  4
  bernoulli       3  4
  binomial        3  4
  categorical     1  0
  cratio          3  2
  cumulative      3  2
  exponential     1  4
  gaussian        1  9
  geometric       1  4
  hurdle_poisson  1  4
  lognormal       1  1
  multinomial     1  0
  poisson         1  4
  sratio          3  2
T1 candidate families that accept a link outside the theorem: 12 of 14 
  gaussian:log, gaussian:logit, gaussian:probit, gaussian:cloglog, gaussian:cauchit, gaussian:inverse, gaussian:softplus, gaussian:squareplus, gaussian:probit_approx, lognormal:inverse, poisson:identity, poisson:sqrt, poisson:softplus, poisson:squareplus, binomial:identity, binomial:log, binomial:cauchit, binomial:probit_approx, bernoulli:identity, bernoulli:log, bernoulli:cauchit, bernoulli:probit_approx, exponential:identity, exponential:inverse, exponential:softplus, exponential:squareplus, geometric:identity, geometric:sqrt, geometric:softplus, geometric:squareplus, cumulative:cauchit, cumulative:probit_approx, sratio:cauchit, sratio:probit_approx, cratio:cauchit, cratio:probit_approx, acat:probit, acat:cloglog, acat:cauchit, acat:probit_approx, hurdle_poisson:identity, hurdle_poisson:sqrt, hurdle_poisson:softplus, hurdle_poisson:squareplus 
subclass rows: 1 ; structures by tier:

  NC same   T2   T3    U 
   1    2    8    6    1 
extension exports that need arguments (not called): 48 
  frmtmb.coupling::frm_phase(fit)
  frmtmb.coupling::frm_coherence(fit)
  frmtmb.coupling::frm_cross_spectrum(x, y)
  frmtmb.coupling::frm_cross_pairs(X)
  frmtmb.coupling::frm_cross_simulate(fit)
  frmtmb.eam::ndt_bound_of(fam)
  frmtmb.eam::ndt_bound(y)
  frmtmb.eam::gddm_floored(fit)
  frmtmb.eam::lba_simulate(n, v)
  frmtmb.eam::gddm_start_term(label, dpars, fn)
  frmtmb.eam::ddm_simulate(n, mu, bs, ndt)
  frmtmb.eam::gddm_conditions(data)
  frmtmb.eam::wiener_gng_simulate(n)
  frmtmb.eam::gddm_drift_term(label, dpars, fn)
  frmtmb.eam::ndt_apply(dpars)
  frmtmb.eam::ndt_bound_attach(fam, bound)
  frmtmb.eam::rdm_simulate(n, v)
  frmtmb.eam::lba(n)
  frmtmb.eam::gddm_bound_term(label, dpars, fn)
  frmtmb.eam::rdm(n)
  frmtmb.eam::ndt_time(object)
  frmtmb.eam::ndt_bound_key(x)
  frmtmb.eam::gddm_simulate(n)
  frmtmb.eam::wiener_lpdf(dt, drift, bs, bias, upper)
  frmtmb.latent::mixture_mvn(K, D)
  frmtmb.latent::hmm_probs(fit)
  frmtmb.latent::hmm_viterbi(fit)
  frmtmb.latent::lca(K)
  frmtmb.latent::lca_probs(fit)
  frmtmb.latent::hmm_starts(fit)
  frmtmb.latent::lca_profiles(fit)
  frmtmb.latent::hmm(K)
  frmtmb.learn::bandit2arm_dual(subject)
  frmtmb.learn::rlddm(subject)
  frmtmb.learn::frm_value_trace(fit)
  frmtmb.learn::ts_par7(subject)
  frmtmb.learn::igt_pvl_delta(subject)
  frmtmb.learn::prl_fictitious(subject)
  frmtmb.learn::igt_orl(subject)
  frmtmb.learn::frm_task_simulate(family, data, pars)
  frmtmb.learn::bandit2arm_delta(subject)
  frmtmb.learn::bandit4arm2_kalman_filter(subject)
  frmtmb.ode::frm_ode(dynamics, init, times)
  frmtmb.ode::frm_lincmt(parms, times)
  frmtmb.ode::frm_ode_records(d)
  frmtmb.spatial::sar(M)
  frmtmb.survival::rp_floored(object)
  frmtmb.survival::cox_baseline(fit)
```
<!-- /gen:tiers -->

The tier of each row, and the reason, is in
`dev/design-d089/dcert-tiers.tsv`. These are readings of the likelihood,
not measurements, except which links each constructor accepts, which is
a run. Phase 1b adds the corpus counts per tier.

Tie to `dev/core-boundary.md`. Parity is measured on core plus every
extension, so the tiers cover the 19 extension families too. All 14
extension families in tier U are frmtmb.eam's five, frmtmb.learn's
eight and frmtmb.coupling's `cross_wishart()`; `custom_family()` is U
in core. No extension states a uniqueness argument, and no extension
runs a check of its own beyond family `fit_check` hooks
(frmtmb.survival's `royston_parmar()`) and start searches
(frmtmb.latent's `hmm_starts()`, with its own verdict, and `lca`).
frmtmb.ode, frmtmb.spatial and frmtmb.sample add no family; `frm_ode()`
bodies and `car()`, `spde()`, `sar()` are structures. With random
effects every model is T2 at best: no concavity theorem covers the
Laplace marginal.

## Hypotheses for phase 1b

Code readings to test on the corpus or by construction:

- H1. A fit with any `check_convergence()` warning (the code and
  gradient warnings, separation with a non-zero code, the importance
  rounds, "Hessian is not positive definite", `frmtmb_ald_local`, the
  sawtooth message), bar a lone at-max one, gets no SE verdict; on
  defect cases where both the stop and an SE are wrong, only one
  condition is raised. (Run R1 shows it for separation with code 9.)
- H2. `frmtmb_ill_design` fires on correct fits (no measurement behind
  it).
- H3. `diagnose()` and `frm()` disagree on fits with
  `frmtmb_converged_at_max`.
- H4. Deferred SE checks (`se_check_at_fit()` FALSE) leave defect cases
  silent at `frm()`; the corpus harness must call an SE reader to see
  them.
- H5. The trip-wire gap: corpus cases short of the maximum with a
  projected gradient below `grad_tol` and no other condition.
- H6. A code-0 fit whose `fit_outer_gr()` errors gets no gradient
  verdict and no warning (R/fit.R:7782-7791).

Outcome of each hypothesis on the corpus (phase 1b, below): H1
CONFIRMED (195 of 570 wrong DEFECT draws carry `se_explained =
"convergence"`, so their SE check said nothing); H2 NOT SUPPORTED, see
6.3; H3 not tested (`frmtmb_converged_at_max` fired on no corpus draw);
H4 not material on the corpus (the SE check waited on 1 of 755 sampled
control draws and on no DEFECT draw); H5 NOT REFUTED (the first draft
said so; WITHDRAWN): a stop short on a ridge passes the local verdict on
d-nl-ridge-weakprior (6.4); H6 not tested (no draw's gradient errored).

## Phase 1b: the join to the corpus, the candidate tests, tiers v2

Corpus: `C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/`,
read-only (cases, `lib.R`, `data/baseline-088.tsv`, md5 in the join
block). Scripts:

- `dev/dcert-join.R`: the classes and verdicts against the baseline's
  outcomes, no fit (`dev/design-d089/dcert-join-classes.tsv`).
- `dev/dcert-probe.R`, run by `dev/dcert-probe-driver.sh` (one R process
  per case, two lanes): every draw of the 34 DEFECT cases with a scored
  draw (`dev/dcert-1b/defect-ids.txt`), and draws 0 to 4 of every CONTROL
  and NOREPRO case (`dev/dcert-1b/control-ids.txt`; the stated control
  sample: 5 of 20 draws of each of the 151 control cases, 755 draws).
  Each draw refits the case, keeps every condition's text, the SE
  check's state, and runs the candidate tests, each timed.
- `dev/dcert-probe-abs.R`, run by `dev/dcert-probe-abs-driver.sh` on the
  same draws (phase 1b punch round 1): the Hessian's curvature in
  absolute units in the optimizer's coordinates.
- `dev/dcert-tests.R`: joins the probe rows to the baseline outcomes by
  case and draw (`dev/design-d089/dcert-candidate-tests.tsv`,
  `dev/design-d089/dcert-join-unclassed.tsv`).
- `dev/dcert-tiers2.R`: every corpus case in a tier
  (`dev/design-d089/dcert-tiers-v2.tsv`).

Truth of a draw is its baseline outcome: wrong = SHORT-* or SE-WRONG-*
(a fit was returned and is short or has a wrong SE), right = CORRECT-*;
refused and UNSCORED draws are left out. A test's "true alarm" is a flag
on a wrong DEFECT draw; a "false alarm" is a flag on a right DEFECT draw
or a CONTROL draw. Intervals are 95% Clopper-Pearson. Draws of one case
are not independent, so the case counts are the ones to read.

### 6.1 The join of the classes (item 6)

<!-- gen:join-summary -->
```
baseline: C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv 
draws by kind x truth:
         
          excluded refused right wrong
  CONTROL        0       0  3020     0
  DEFECT       151      40    44   570
  NOREPRO        0       0   120    20
cohort sizes (draws): defect_wrong=570, defect_wrong_short=450, defect_wrong_se=120, defect_right=44, control=3020, norepro=140 
classes that fired anywhere: 23 ; of the 94 specific classes, fired: 21 , never fired: 73 

per class: fired on wrong DEFECT draws (true alarm), on right DEFECT draws and on CONTROL draws (false alarm), 95% Clopper-Pearson
 class                          group              
 frmtmb_conv_gradient           convergence        
 frmtmb_warning                 unclassed (generic)
 frmtmb_conv_code               convergence        
 frmtmb_gp_basis                boundary           
 frmtmb_nl_restart              local optimum      
 frmtmb_boundary_fit            boundary           
 frmtmb_ald_local               local optimum      
 frmtmb_ald_no_se               SE                 
 frmtmb_conv_gradient_nonfinite convergence        
 frmtmb_gp_white                boundary           
 frmtmb_ill_design              conditioning       
 frmtmb_nl_pole_refused         local optimum      
 frmtmb_prior_unbounded         argument           
 frmtmb_separation              separation         
 frmtmb_nl_multistart           local optimum      
 frmtmb_nl_multistart_unsettled convergence        
 frmtmb_nl_pole_start           local optimum      
 frmtmb_autoscale_starts        local optimum      
 frmtmb_converged_at_max        convergence        
 frmtmb_fit_error               fit failure        
 frmtmb_latres_laplace          approximation      
 frmtmb_ord_unplaced            boundary           
 simpleWarning                  not a frmtmb class 
 fired_defect_wrong           fired_short fired_se_wrong
 173/570 (0.304; 0.266-0.343) 103         70            
 139/570 (0.244; 0.209-0.281) 137          2            
 136/570 (0.239; 0.204-0.276)  74         62            
 40/570 (0.070; 0.051-0.094)   40          0            
 38/570 (0.067; 0.048-0.090)   38          0            
 21/570 (0.037; 0.023-0.056)   19          2            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)   20          0            
 20/570 (0.035; 0.022-0.054)    0         20            
 18/570 (0.032; 0.019-0.049)   18          0            
 18/570 (0.032; 0.019-0.049)   18          0            
 9/570 (0.016; 0.007-0.030)     9          0            
 8/570 (0.014; 0.006-0.027)     7          1            
 0/570 (0.000; 0.000-0.006)     0          0            
 0/570 (0.000; 0.000-0.006)     0          0            
 0/570 (0.000; 0.000-0.006)     0          0            
 0/570 (0.000; 0.000-0.006)     0          0            
 0/570 (0.000; 0.000-0.006)     0          0            
 fired_defect_right         fired_control                 defect_cases_wrong
 18/44 (0.409; 0.263-0.568) 0/3020 (0.000; 0.000-0.001)   11                
 9/44 (0.205; 0.098-0.353)  0/3020 (0.000; 0.000-0.001)    8                
 26/44 (0.591; 0.432-0.737) 0/3020 (0.000; 0.000-0.001)    9                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    2                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    2                
 4/44 (0.091; 0.025-0.217)  120/3020 (0.040; 0.033-0.047)  2                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    1                
 0/44 (0.000; 0.000-0.080)  40/3020 (0.013; 0.009-0.018)   1                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    1                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    1                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    1                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    2                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    1                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    1                
 10/44 (0.227; 0.115-0.378) 0/3020 (0.000; 0.000-0.001)    2                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    2                
 13/44 (0.295; 0.168-0.452) 0/3020 (0.000; 0.000-0.001)    1                
 1/44 (0.023; 0.001-0.120)  0/3020 (0.000; 0.000-0.001)    2                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    0                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    0                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    0                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    0                
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)    0                
 control_cases
 0            
 0            
 0            
 0            
 0            
 6            
 0            
 2            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            
 0            

convergence and SE verdicts against the reference (scored draws with a fit):
 verdict                                                                
 optimizer code not 0                                                   
 a convergence class (conv_code, conv_gradient, conv_gradient_nonfinite)
 any warning (warned)                                                   
 any warning or message                                                 
 diagnose(): pdHess FALSE                                               
 diagnose(): headroom > 1e-3                                            
 diagnose(): projected gradient > 1e-3                                  
 diagnose(): a bad SE                                                   
 a lost SE (se_lost not empty)                                          
 on_short                     on_se_wrong                
 112/450 (0.249; 0.210-0.292) 62/120 (0.517; 0.424-0.609)
 123/450 (0.273; 0.233-0.317) 73/120 (0.608; 0.515-0.696)
 278/450 (0.618; 0.571-0.663) 95/120 (0.792; 0.708-0.860)
 338/450 (0.751; 0.708-0.790) 95/120 (0.792; 0.708-0.860)
 244/450 (0.542; 0.495-0.589) 55/120 (0.458; 0.367-0.552)
 25/450 (0.056; 0.036-0.081)  19/120 (0.158; 0.098-0.236)
 151/450 (0.336; 0.292-0.381) 76/120 (0.633; 0.541-0.719)
 292/450 (0.649; 0.603-0.693) 56/120 (0.467; 0.375-0.560)
 270/450 (0.600; 0.553-0.646) 52/120 (0.433; 0.343-0.527)
 on_defect_right            on_control                   
 28/44 (0.636; 0.478-0.776) 60/3020 (0.020; 0.015-0.026) 
 28/44 (0.636; 0.478-0.776) 0/3020 (0.000; 0.000-0.001)  
 28/44 (0.636; 0.478-0.776) 0/3020 (0.000; 0.000-0.001)  
 44/44 (1.000; 0.920-1.000) 120/3020 (0.040; 0.033-0.047)
 31/44 (0.705; 0.548-0.832) 99/3020 (0.033; 0.027-0.040) 
 0/44 (0.000; 0.000-0.080)  0/3020 (0.000; 0.000-0.001)  
 26/44 (0.591; 0.432-0.737) 50/3020 (0.017; 0.012-0.022) 
 26/44 (0.591; 0.432-0.737) 160/3020 (0.053; 0.045-0.062)
 11/44 (0.250; 0.132-0.403) 160/3020 (0.053; 0.045-0.062)

silent wrong DEFECT draws: 197 in 10 cases; messages they carried:
  d-alias-ri-reml            aliased random-effect sds (none)=20
  d-gp-by-step               gp length scales (none)=20
  d-gp-byiso-step            gp length scales (none)=20
  d-gp-hbypois               gp length scales frmtmb_gp_basis;frmtmb_gp_white=20
  d-gp-hsgp-sigz             gp length scales frmtmb_gp_basis=20
  d-gp-zby-step              gp length scales (none)=20
  d-nl-cumpow-s22            nonlinear body frmtmb_nl_restart=20
  d-nl-hill-step             nonlinear body (none)=20
  d-nl-loose-pole            nonlinear poles (none)=20
  d-nl-ridge-weakprior       nonlinear ridge under a weak prior (none)=17

specific classes never fired in the baseline ( 73 ):
  frmtmb_ald_no_laplace, frmtmb_ald_profile, frmtmb_autocor_dense_fallback, frmtmb_autocor_gap, frmtmb_autocor_jacobian_unchecked, frmtmb_autocor_se_latent, frmtmb_autoscale_prefit_error, frmtmb_cdf_slot_renamed, frmtmb_cov_products, frmtmb_design_capped, frmtmb_discrete_loglik, frmtmb_draw_dims, frmtmb_draw_held, frmtmb_draw_narrowed, frmtmb_draw_pareto, frmtmb_draw_reweighted, frmtmb_draw_rule, frmtmb_draw_wide_tail, frmtmb_eam_contaminant_range_error, frmtmb_eam_units_warning, frmtmb_extension_missing, frmtmb_frechet_nu_edge, frmtmb_frechet_nu_near_edge, frmtmb_gev_xi_edge, frmtmb_gev_xi_near_edge, frmtmb_gev_xi_nonregular, frmtmb_gp_laplace, frmtmb_gp_nugget, frmtmb_interop_mean_na, frmtmb_interop_se_part, frmtmb_joint_lossy, frmtmb_laplace_sawtooth, frmtmb_latres_dense, frmtmb_latres_dispersion, frmtmb_latres_se_skipped, frmtmb_limit_fit, frmtmb_loglik_infinite, frmtmb_loglik_inner_prior, frmtmb_loglik_not_finite, frmtmb_me_missing, frmtmb_mean_not_finite, frmtmb_mean_unsettled, frmtmb_mi_laplace_error, frmtmb_mixture_step_start, frmtmb_mixture_swap, frmtmb_modes_conditional_se, frmtmb_modes_no_condsd, frmtmb_new_levels, frmtmb_nl_limit, frmtmb_nl_local, frmtmb_nl_new_level, frmtmb_nl_pole, frmtmb_nl_pole_carried, frmtmb_nl_pole_wall, frmtmb_nl_saddle, frmtmb_osa_nonfinite, frmtmb_osa_quadrature, frmtmb_osa_weight, frmtmb_predict_na, frmtmb_prior_ic, frmtmb_prior_multistart, frmtmb_prior_unbounded_local, frmtmb_ps_span_warning, frmtmb_quad_bound, frmtmb_quad_kinked, frmtmb_quad_nested_unsupported, frmtmb_quad_refused, frmtmb_quad_runoff, frmtmb_quad_unanchored, frmtmb_quad_unsettled, frmtmb_ranef_condvar, frmtmb_ranef_dense, frmtmb_se_lost_prediction 

by group of the never-fired classes:

  approximation        argument        boundary     convergence            cost 
              6               4               2               2               4 
           data   extension API    family range     fit failure identifiability 
              3               3               6               2               2 
          limit   local optimum        post-fit      prediction              SE 
              2               9               8              17               3 
```
<!-- /gen:join-summary -->

What the join says:

- 21 of the 94 specific classes fired on the corpus; 73 never fired
  (the block lists them by group). Most of the 73 are about input,
  prediction or post-fit methods, which the corpus does not exercise; a
  zero there is not evidence about the class.
- No class fired on a control draw except `frmtmb_boundary_fit` (a
  message on fits whose sd is at 0, which the reference agrees is at its
  limit) and the policy class `frmtmb_ald_no_se`. So the false-alarm
  rate of every warning class on the corpus is 0 of 3020 control draws,
  not counting the policy class `frmtmb_ald_no_se`, which fires on 40 of
  the 3020 (every asym_laplace control draw; block 6.2, last line).
- The convergence classes fire on about a quarter of the short draws and
  on most of the SE-wrong draws, and also on most right DEFECT draws
  (the CORRECT-WARNED draws of three cases): there they are false alarms
  on fits at the maximum.
- 197 wrong DEFECT draws in 10 cases raised no warning. Three of the 10
  carried a message (`frmtmb_gp_basis`/`frmtmb_gp_white` on two gp
  cases, `frmtmb_nl_restart` on one): a message that the package uses for
  "news that does not question the fit" was the only signal on a fit
  that is short.

### 6.2 What the unclassed conditions add

The baseline keeps the class of each condition (`fc_cond_class()`), so an
unclassed frmtmb warning reads `frmtmb_warning` there and an unclassed
message `frmtmb_message`; it was counted as warned. The probe keeps the
text and maps it to the function that builds it:

<!-- gen:tests-summary -->
```
probe files: 192  rows: 1455 
rows by kind x status:
         
          error fit
  CONTROL     0 755
  DEFECT     40 625
  NOREPRO     0  35
rows matched to a baseline row: 1455 ; same objective as the baseline fit (1e-6 relative): 1395 ; differ: 20 
  draws whose refit differs from the baseline's:
                         id  k fn_fit base_fn
 d-prior-start-zero-density  0    Inf     Inf
 d-prior-start-zero-density  1    Inf     Inf
 d-prior-start-zero-density  2    Inf     Inf
 d-prior-start-zero-density  3    Inf     Inf
 d-prior-start-zero-density  4    Inf     Inf
 d-prior-start-zero-density  5    Inf     Inf
 d-prior-start-zero-density  6    Inf     Inf
 d-prior-start-zero-density  7    Inf     Inf
 d-prior-start-zero-density  8    Inf     Inf
 d-prior-start-zero-density  9    Inf     Inf
 d-prior-start-zero-density 10    Inf     Inf
 d-prior-start-zero-density 11    Inf     Inf
 d-prior-start-zero-density 12    Inf     Inf
 d-prior-start-zero-density 13    Inf     Inf
 d-prior-start-zero-density 14    Inf     Inf
 d-prior-start-zero-density 15    Inf     Inf
 d-prior-start-zero-density 16    Inf     Inf
 d-prior-start-zero-density 17    Inf     Inf
 d-prior-start-zero-density 18    Inf     Inf
 d-prior-start-zero-density 19    Inf     Inf
absolute-curvature rows (dev/dcert-probe-abs.R) joined: 1363 of 1404 scored draws with a fit; same objective as the probe refit: 1384 
cohorts (draws): wrong=570, short=450, se=120, silent=197, defect_right=44, control=755, norepro=35 
control sample: draws 0 to 4 of each CONTROL case; 151 cases

candidate tests (alarm rule in dev/dcert-probe.R): true alarms on wrong DEFECT draws, false alarms on right DEFECT and CONTROL draws; cost = test seconds over frm() + summary() seconds of the same draw
 test               wrong                        short                       
 ss3                125/570 (0.219; 0.186-0.256) 125/450 (0.278; 0.237-0.322)
 ss3_one_start      74/570 (0.130; 0.103-0.160)  74/450 (0.164; 0.131-0.202) 
 ss3w               173/570 (0.304; 0.266-0.343) 173/450 (0.384; 0.339-0.431)
 ss0                3/570 (0.005; 0.001-0.015)   3/450 (0.007; 0.001-0.019)  
 g_raw              247/570 (0.433; 0.392-0.475) 171/450 (0.380; 0.335-0.427)
 g_opt              247/570 (0.433; 0.392-0.475) 171/450 (0.380; 0.335-0.427)
 nd                 41/570 (0.072; 0.052-0.096)  40/450 (0.089; 0.064-0.119) 
 eig_neg            273/570 (0.479; 0.437-0.521) 198/450 (0.440; 0.394-0.487)
 eig_flat           20/570 (0.035; 0.022-0.054)  20/450 (0.044; 0.027-0.068) 
 eig_any            293/570 (0.514; 0.472-0.556) 218/450 (0.484; 0.437-0.532)
 eig_flat6          98/570 (0.172; 0.142-0.205)  73/450 (0.162; 0.129-0.200) 
 se2_reference_rule 313/570 (0.549; 0.507-0.591) 199/450 (0.442; 0.396-0.489)
 abs_flat           373/570 (0.654; 0.614-0.693) 278/450 (0.618; 0.571-0.663)
 ss_any             204/570 (0.358; 0.318-0.399) 204/450 (0.453; 0.407-0.501)
 hessian            294/570 (0.516; 0.474-0.558) 219/450 (0.487; 0.440-0.534)
 all                434/570 (0.761; 0.724-0.796) 354/450 (0.787; 0.746-0.824)
 all_flat6          464/570 (0.814; 0.780-0.845) 364/450 (0.809; 0.769-0.844)
 all_abs            479/570 (0.840; 0.808-0.869) 379/450 (0.842; 0.805-0.875)
 se_wrong                     silent                       silent_cases_hit
 0/120 (0.000; 0.000-0.030)   34/197 (0.173; 0.123-0.233)  7/10            
 0/120 (0.000; 0.000-0.030)   15/197 (0.076; 0.043-0.122)  5/10            
 0/120 (0.000; 0.000-0.030)   60/197 (0.305; 0.241-0.374)  8/10            
 0/120 (0.000; 0.000-0.030)   0/197 (0.000; 0.000-0.019)   0/10            
 76/120 (0.633; 0.541-0.719)  17/197 (0.086; 0.051-0.135)  1/10            
 76/120 (0.633; 0.541-0.719)  17/197 (0.086; 0.051-0.135)  1/10            
 1/120 (0.008; 0.000-0.046)   0/197 (0.000; 0.000-0.019)   0/10            
 75/120 (0.625; 0.532-0.712)  0/197 (0.000; 0.000-0.019)   0/10            
 0/120 (0.000; 0.000-0.030)   0/197 (0.000; 0.000-0.019)   0/10            
 75/120 (0.625; 0.532-0.712)  0/197 (0.000; 0.000-0.019)   0/10            
 25/120 (0.208; 0.140-0.292)  77/197 (0.391; 0.322-0.463)  4/10            
 114/120 (0.950; 0.894-0.981) 80/197 (0.406; 0.337-0.478)  4/10            
 95/120 (0.792; 0.708-0.860)  80/197 (0.406; 0.337-0.478)  4/10            
 0/120 (0.000; 0.000-0.030)   72/197 (0.365; 0.298-0.437)  8/10            
 75/120 (0.625; 0.532-0.712)  0/197 (0.000; 0.000-0.019)   0/10            
 80/120 (0.667; 0.575-0.750)  81/197 (0.411; 0.342-0.483)  8/10            
 100/120 (0.833; 0.754-0.895) 111/197 (0.563; 0.491-0.634) 9/10            
 100/120 (0.833; 0.754-0.895) 126/197 (0.640; 0.568-0.707) 9/10            
 wrong_cases_hit false_defect_right         false_control              
 17/31           0/44 (0.000; 0.000-0.080)  0/755 (0.000; 0.000-0.005) 
 15/31           0/44 (0.000; 0.000-0.080)  0/755 (0.000; 0.000-0.005) 
 18/31           0/44 (0.000; 0.000-0.080)  4/755 (0.005; 0.001-0.014) 
 1/31            1/44 (0.023; 0.001-0.120)  0/755 (0.000; 0.000-0.005) 
 15/31           29/44 (0.659; 0.501-0.795) 19/755 (0.025; 0.015-0.039)
 15/31           29/44 (0.659; 0.501-0.795) 14/755 (0.019; 0.010-0.031)
 4/31            0/44 (0.000; 0.000-0.080)  0/755 (0.000; 0.000-0.005) 
 15/31           31/44 (0.705; 0.548-0.832) 25/755 (0.033; 0.022-0.048)
 2/31            0/44 (0.000; 0.000-0.080)  0/755 (0.000; 0.000-0.005) 
 17/31           31/44 (0.705; 0.548-0.832) 25/755 (0.033; 0.022-0.048)
 5/31            0/44 (0.000; 0.000-0.080)  0/755 (0.000; 0.000-0.005) 
 18/31           31/44 (0.705; 0.548-0.832) 35/755 (0.046; 0.032-0.064)
 21/31           31/44 (0.705; 0.548-0.832) 40/755 (0.053; 0.038-0.071)
 19/31           1/44 (0.023; 0.001-0.120)  4/755 (0.005; 0.001-0.014) 
 17/31           31/44 (0.705; 0.548-0.832) 25/755 (0.033; 0.022-0.048)
 28/31           31/44 (0.705; 0.548-0.832) 33/755 (0.044; 0.030-0.061)
 29/31           31/44 (0.705; 0.548-0.832) 33/755 (0.044; 0.030-0.061)
 29/31           31/44 (0.705; 0.548-0.832) 48/755 (0.064; 0.047-0.083)
 control_cases_hit cost_rel_median_control cost_rel_q90_control
 0/151             0.37800                 1.75000             
 0/151             0.12600                 0.58300             
 1/151             0.51200                 2.48000             
 0/151             0.12000                 0.52300             
 4/151             0.00215                 0.00646             
 3/151             0.00215                 0.00646             
 0/151             0.07960                 0.34300             
 5/151             0.07830                 0.33300             
 0/151             0.07830                 0.33300             
 5/151             0.07830                 0.33300             
 0/151             0.07830                 0.33300             
 7/151             0.07830                 0.33300             
 8/151             0.08300                 0.30600             
 1/151             1.07000                 4.70000             
 5/151             0.07960                 0.34300             
 7/151             1.13000                 4.94000             
 7/151             1.13000                 4.94000             
 10/151            1.13000                 4.94000             
 cost_rel_max_control cost_rel_median_defect
  5.8100              0.14500               
  1.9400              0.04830               
 33.3000              0.19400               
  1.2900              0.03960               
  0.0296              0.00131               
  0.0296              0.00131               
  1.0900              0.03850               
  1.0800              0.03780               
  1.0800              0.03780               
  1.0800              0.03780               
  1.0800              0.03780               
  1.0800              0.03780               
  4.7800              0.03430               
 36.4000              0.38600               
  1.0900              0.03850               
 37.0000              0.46900               
 37.0000              0.46900               
 37.0000              0.46900               

what each test adds to the conditions the fit raised (any warning, incl. unclassed): wrong draws with NO warning that the test catches
  ss3            34/197 (0.173; 0.123-0.233)
  ss3_one_start  15/197 (0.076; 0.043-0.122)
  ss3w           60/197 (0.305; 0.241-0.374)
  ss0            0/197 (0.000; 0.000-0.019)
  g_raw          17/197 (0.086; 0.051-0.135)
  g_opt          17/197 (0.086; 0.051-0.135)
  nd             0/197 (0.000; 0.000-0.019)
  eig_neg        0/197 (0.000; 0.000-0.019)
  eig_flat       0/197 (0.000; 0.000-0.019)
  eig_any        0/197 (0.000; 0.000-0.019)
  eig_flat6      77/197 (0.391; 0.322-0.463)
  se2_reference_rule 80/197 (0.406; 0.337-0.478)
  abs_flat       80/197 (0.406; 0.337-0.478)
  ss_any         72/197 (0.365; 0.298-0.437)
  hessian        0/197 (0.000; 0.000-0.019)
  all            81/197 (0.411; 0.342-0.483)
  all_flat6      111/197 (0.563; 0.491-0.634)
  all_abs        126/197 (0.640; 0.568-0.707)

SE check state by cohort (draws):
  wrong : tier: none (no analysis kept)=40, tier 1=211, tier 3=319 | deferred at frm(): 0 | se_explained: =20, convergence=195 
  short : tier: none (no analysis kept)=40, tier 1=146, tier 3=264 | deferred at frm(): 0 | se_explained: =12, convergence=123 
  se : tier: tier 1=65, tier 3=55 | deferred at frm(): 0 | se_explained: =8, convergence=72 
  silent : tier: tier 1=137, tier 3=60 | deferred at frm(): 0 | se_explained: =17 
  defect_right : tier: tier 1=13, tier 3=31 | deferred at frm(): 0 | se_explained: =12, convergence=18 
  control : tier: none (no analysis kept)=1, tier 1=714, tier 3=40 | deferred at frm(): 1 | se_explained:  

lost-SE reasons by cohort (draws carrying each reason):
  boundary     wrong 81/570 (0.142; 0.114-0.174) | se_wrong 2 | control 30/755 (0.040; 0.027-0.056)
  concave      wrong 39/570 (0.068; 0.049-0.092) | se_wrong 0 | control 0/755 (0.000; 0.000-0.005)
  flat         wrong 80/570 (0.140; 0.113-0.172) | se_wrong 2 | control 0/755 (0.000; 0.000-0.005)
  kink         wrong 20/570 (0.035; 0.022-0.054) | se_wrong 0 | control 10/755 (0.013; 0.006-0.024)
  nocurv       wrong 129/570 (0.226; 0.193-0.263) | se_wrong 34 | control 0/755 (0.000; 0.000-0.005)
  separation   wrong 20/570 (0.035; 0.022-0.054) | se_wrong 20 | control 0/755 (0.000; 0.000-0.005)

unclassed conditions by site (draws):
 site                                                      
 R/fit.R:3926 check_re_structure (raised by re_check_act)  
 R/se-check.R:5086 se_lost_message (raised by re_check_act)
 group                                            wrong                       
 (the text's builder; raised by another function) 20/570 (0.035; 0.022-0.054) 
 (the text's builder; raised by another function) 119/570 (0.209; 0.176-0.244)
 silent_wrong_note defect_right              control                   
 0                 0/44 (0.000; 0.000-0.080) 0/755 (0.000; 0.000-0.005)
 0                 9/44 (0.205; 0.098-0.353) 0/755 (0.000; 0.000-0.005)

optimizer code not 0 with no warning, by cohort and conv_classes:
         
            
  CONTROL 15
  DEFECT   2
  NOREPRO  5
  their messages:

frmtmb_boundary_fit 
                 22 

per DEFECT case with wrong draws: draws flagged by each test (of the case's wrong draws); W = warned by the package now
 id                         mech                         n  W  silent ss3 ss3w
 d-ald-qz-sigz              quantile                     20 20 0      20  20  
 d-alias-ri-reml            aliased random-effect sds    20 0  20     0   0   
 d-cs-slope-corlim          correlation at a limit       20 20 0      0   0   
 d-gau1e5-sdzero            random-effect sd near 0      5  5  0      0   0   
 d-gp-by-step               gp length scales             20 0  20     11  10  
 d-gp-byiso-step            gp length scales             20 0  20     1   5   
 d-gp-hbypois               gp length scales             20 0  20     1   12  
 d-gp-hsgp-sigz             gp length scales             20 0  20     12  17  
 d-gp-zby-step              gp length scales             20 0  20     2   5   
 d-ill-poly8-bound          priors and bounds            20 20 0      9   16  
 d-nb-cens-start30          dispersion plateau           20 20 0      0   0   
 d-nb-plateau-start25       dispersion plateau           20 20 0      0   0   
 d-nl-cumpow-s22            nonlinear body               20 0  20     0   3   
 d-nl-hill-step             nonlinear body               20 0  20     0   0   
 d-nl-hill3-probe-dense14   nonlinear poles              9  9  0      1   5   
 d-nl-hill3-probe-hole19    nonlinear poles              9  9  0      4   8   
 d-nl-loose-pole            nonlinear poles              20 0  20     1   3   
 d-nl-pole-four             nonlinear poles              20 20 0      20  20  
 d-nl-pole-ownside          nonlinear poles              18 18 0      0   0   
 d-nl-pole-reslope          nonlinear poles              20 20 0      7   10  
 d-nl-ridge-weakprior       nonlinear ridge under a weak 20 3  17     6   5   
 d-prior-start-zero-density priors and bounds            20 20 0      16  11  
 d-sep-linear-prior         separation under a prior     20 20 0      0   0   
 d-slope-bnd-prop           random slope far from 0; cor 17 17 0      0   0   
 d-slope-corclamp-short     correlation at a limit; rand 20 20 0      0   0   
 d-slope-facyear            random slope far from 0; cor 13 13 0      0   0   
 d-slope-grbyz              random slope far from 0      19 19 0      0   5   
 d-slope-prior              random slope far from 0      20 20 0      1   0   
 d-slope-smooth-flat        random slope far from 0; smo 20 20 0      0   0   
 d-slope-yz30               random slope far from 0      20 20 0      7   14  
 d-wt-sigma-identity-excess priors and bounds            20 20 0      6   4   
 ss0 g_opt nd eig_any eig_flat6 abs_flat all
 0   20    0  20      0         20       20 
 0   0     0  0       20        20       0  
 0   16    0  20      0         20       20 
 0   5     0  5       0         5        5  
 0   0     0  0       0         0        15 
 0   0     0  0       0         20       5  
 0   0     0  0       20        20       12 
 0   0     0  0       20        20       18 
 0   0     0  0       0         0        7  
 0   20    20 20      0         20       20 
 0   0     0  20      0         20       20 
 0   0     0  20      0         20       20 
 0   0     0  0       0         0        3  
 0   0     0  0       0         0        0  
 0   7     0  0       0         0        9  
 0   9     0  0       0         0        9  
 0   0     0  0       0         0        4  
 0   20    0  20      0         20       20 
 0   0     0  18      18        18       18 
 0   20    0  19      0         19       20 
 0   20    1  2       20        2        20 
 0   20    0  0       0         0        20 
 0   0     0  0       0         0        0  
 0   17    1  17      0         17       17 
 0   0     0  20      0         20       20 
 0   13    0  13      0         13       13 
 0   0     0  19      0         19       19 
 0   20    19 20      0         20       20 
 0   20    0  20      0         20       20 
 0   0     0  20      0         20       20 
 3   20    0  0       0         0        20 

CONTROL draws each test flags (false alarms), by case:
  ss3w     c-ext-lat-mvn-vvv=4
  g_opt    c-ald50-glm-a=5; c-ald80-glm-a=5; c-ext-coup-cw-pairs=4
  eig_any  c-ald50-glm-a=5; c-ald80-glm-a=5; c-ber-rs-a=5; c-ber-rs-b=5; c-poi-rs-a=5
  eig_flat6 
  abs_flat c-ald50-glm-a=5; c-ald80-glm-a=5; c-ber-crossed-b=5; c-ber-ri-a=5; c-ber-rs-a=5; c-ber-rs-b=5; c-gau-nested-b=5; c-poi-rs-a=5
  se2_reference_rule c-ald50-glm-a=5; c-ald80-glm-a=5; c-ber-crossed-b=5; c-ber-ri-a=5; c-ber-rs-a=5; c-ber-rs-b=5; c-gau-nested-b=5

silent wrong draws (no warning now): their Newton decrement and smallest scaled eigenvalue
  nd: max 0.000534 ; eig_min_rel: min 1.08e-09 ; g_opt: median 3.72e-06 , max 0.513 

per silent case (draws): scaled eigenvalue, absolute curvature in the optimizer's coordinates, gradient
  d-alias-ri-reml        n 20 | eig_min_rel 4.3e-09 to 4.4e-09 | hdiag_min 13 to 13 (theta:theta_1,theta:theta_2) | eig_abs_min 1.1e-07 to 1.1e-07 | g_opt 3.1e-06 to 3.1e-06 | abs draws matched 20
  d-gp-by-step           n 20 | eig_min_rel 0.26 to 0.26 | hdiag_min 0.069 to 0.069 (beta:gb) | eig_abs_min 0.04 to 0.04 | g_opt 5.8e-06 to 5.9e-06 | abs draws matched 20
  d-gp-byiso-step        n 20 | eig_min_rel 0.13 to 0.13 | hdiag_min 2e-08 to 2e-08 (theta:theta_6) | eig_abs_min 2e-08 to 2e-08 | g_opt 1.1e-07 to 1.2e-07 | abs draws matched 20
  d-gp-hbypois           n 20 | eig_min_rel 1.4e-08 to 1.4e-08 | hdiag_min 9.6e-07 to 9.6e-07 (theta:theta_2) | eig_abs_min 6.9e-08 to 6.9e-08 | g_opt 1.9e-06 to 1.9e-06 | abs draws matched 20
  d-gp-hsgp-sigz         n 20 | eig_min_rel 1.1e-09 to 1.1e-09 | hdiag_min 2.4 to 2.4 (theta:theta_4) | eig_abs_min 8.2e-09 to 8.2e-09 | g_opt 2.9e-08 to 2.9e-08 | abs draws matched 20
  d-gp-zby-step          n 20 | eig_min_rel 0.22 to 0.22 | hdiag_min 6.2 to 6.2 (beta:(Intercept)) | eig_abs_min 3 to 3 | g_opt 3e-06 to 3.7e-06 | abs draws matched 20
  d-nl-cumpow-s22        n 20 | eig_min_rel 0.00082 to 0.00082 | hdiag_min 93 to 93 (tau_raw:tau_raw_1) | eig_abs_min 0.41 to 0.41 | g_opt 3.8e-05 to 3.8e-05 | abs draws matched 20
  d-nl-hill-step         n 20 | eig_min_rel 0.014 to 0.014 | hdiag_min 0.0018 to 0.0018 (beta:h_(Intercept)) | eig_abs_min 9.9e-05 to 9.9e-05 | g_opt 0.0001 to 0.0001 | abs draws matched 20
  d-nl-loose-pole        n 20 | eig_min_rel 0.086 to 0.086 | hdiag_min 1e+02 to 1e+02 (betad:sigma_(Intercept)) | eig_abs_min 31 to 31 | g_opt 1e-05 to 1e-05 | abs draws matched 20
  d-nl-ridge-weakprior   n 17 | eig_min_rel 1.4e-07 to 6.7e-07 | hdiag_min 1.8 to 8.1 (beta:k_(Intercept)) | eig_abs_min 5.8e-06 to 8.1e-06 | g_opt 0.077 to 0.51 | abs draws matched 17

restarts per draw on silent wrong draws: hits, and of the hits how many reached the reference (best restart value within 1e-3 of the draw's fn_ref_k) or only a higher point still short
  ss3   silent draws hit 34/197 (0.173; 0.123-0.233); of the hits, reached 33, still short 1, reference not on the user tape 0
      d-alias-ri-reml        0/20
      d-gp-by-step           11/20; reached 11, still short 0 (residual -4.13e-11 to -2.53e-11)
      d-gp-byiso-step        1/20; reached 1, still short 0 (residual 2.61e-08 to 2.61e-08)
      d-gp-hbypois           1/20; reached 1, still short 0 (residual -1.44e-08 to -1.44e-08)
      d-gp-hsgp-sigz         12/20; reached 12, still short 0 (residual 1.96e-11 to 2.26e-08)
      d-gp-zby-step          2/20; reached 2, still short 0 (residual -6.58e-12 to 4.7e-11)
      d-nl-cumpow-s22        0/20
      d-nl-hill-step         0/20
      d-nl-loose-pole        1/20; reached 0, still short 1 (residual 5.09 to 5.09)
      d-nl-ridge-weakprior   6/17; reached 6, still short 0 (residual 9.13e-05 to 0.000894)
  ss3w  silent draws hit 60/197 (0.305; 0.241-0.374); of the hits, reached 54, still short 6, reference not on the user tape 0
      d-alias-ri-reml        0/20
      d-gp-by-step           10/20; reached 10, still short 0 (residual -4.34e-11 to -1.36e-11)
      d-gp-byiso-step        5/20; reached 5, still short 0 (residual -2.15e-08 to 6.46e-06)
      d-gp-hbypois           12/20; reached 12, still short 0 (residual -1.62e-08 to 1.67e-06)
      d-gp-hsgp-sigz         17/20; reached 17, still short 0 (residual 8.26e-14 to 3.97e-08)
      d-gp-zby-step          5/20; reached 5, still short 0 (residual -7.86e-12 to 2.43e-10)
      d-nl-cumpow-s22        3/20; reached 0, still short 3 (residual 0.611 to 1.56)
      d-nl-hill-step         0/20
      d-nl-loose-pole        3/20; reached 0, still short 3 (residual 5.09 to 5.09)
      d-nl-ridge-weakprior   5/17; reached 5, still short 0 (residual 5.56e-08 to 0.00087)

policy class: frmtmb_ald_no_se on control draws of the baseline: 40 of 3020 
```
<!-- /gen:tests-summary -->

(The block above holds 6.2 to 6.5.) On the corpus every unclassed
warning came from two sites, both raised by `re_check_act()`: the
lost-SE warning (text from `se_lost_message()`) and the
observation-level term check of `check_re_structure()`. Their draws add
up to the baseline's `frmtmb_warning` count on wrong DEFECT draws, so
the rerun adds the site and no new warned draw. No unclassed message
reached the user. The unclassed lost-SE warning fired on no control
draw.

### 6.3 SE tiers and the SE check's state

From the block: on right fits the check stays at tier 1 on most control
draws; tier 3 (with a lost-SE reason) is where the right losses
(`boundary`, `kink`) live. On wrong draws `nocurv`, `flat` and
`concave` carry no control draw at all, so on the corpus those reasons
never fire on a correct fit; `boundary` fires on both. 195 of the 570
wrong DEFECT draws, 72 of the 120 SE-wrong ones among them, had
`se_explained = "convergence"`: the SE check was skipped because a
convergence warning was raised, which confirms H1 on the corpus.

WITHDRAWN on the page (section 3 item 4 and H2): phase 1a called
`frmtmb_ill_design` a false-alarm candidate. On the corpus it fired on
the 20 wrong draws of `d-ill-poly8-bound` and on no right draw; the one
case is too few to call it a true alarm, but the false-alarm reading is
not supported.

### 6.4 The candidate tests (item 7)

Each test runs on the fit's own objective at its point (rules in
`dev/dcert-probe.R`; the absolute curvature in
`dev/dcert-probe-abs.R`, run by `dev/dcert-probe-abs-driver.sh` on the
same draws). The table is in the block above
(`dev/design-d089/dcert-candidate-tests.tsv`). One user runs one fit, so
the rates to read first are per DRAW; the case counts say how many
models a test ever reaches. What it says:

- **Restarts, per draw.** Of the 197 silent wrong draws, `ss3` (three
  starts at sd 1 on the optimizer scale) flags 34 and `ss3w` (sd 3) 60,
  about 30 percent (block, "restarts per draw"). Per case, out of its
  draws (`ss3`, then `ss3w`): d-gp-by-step 11 and 10; d-gp-hsgp-sigz 12
  and 17; d-gp-hbypois 1 and 12; d-gp-byiso-step 1 and 5; d-gp-zby-step
  2 and 5; d-nl-ridge-weakprior 6 and 5 of 17; d-nl-loose-pole 1 and 3;
  d-nl-cumpow-s22 0 and 3; d-alias-ri-reml and d-nl-hill-step 0.
- **What a hit reaches.** On the gp cases and on d-nl-ridge-weakprior
  every hit reached the draw's reference value to within 1e-3. On
  d-nl-loose-pole and d-nl-cumpow-s22 every hit found a higher point that
  is still short of the reference (residual 5.09 and 0.61 to 1.56): a
  true alarm, not the maximum. d-nl-cumpow-s22's reference is a
  SUPREMUM (`no_max`): the likelihood only approaches it as b runs toward
  -Inf, so every restart there must end short of it. (The baseline has no
  `fn_ref_k` for that case; its value is taken as the fit's value minus
  its gap to the stated supremum.) `ss3_one_start` flags 15 of
  197. `ss0` (the tape's own start) flags none: it reproduces the plain
  fit. The cost on the control sample is a median of about 0.4 to 0.5
  times the fit's own frm() plus summary() time, with a long tail.
- **A restart can be fooled by the tape.** `ss3w`'s 4 control false
  alarms are all `c-ext-lat-mvn-vvv`, a gaussian mixture whose component
  collapses, which the corpus README names as a region where the tape
  reads far from the likelihood. A restart test needs the same guard as
  the reference: a reach into a degenerate region is not a higher
  maximum.

WITHDRAWN on the page: the first draft of this section said that every
one of the 197 silent draws is at a positive-definite local maximum, so
no local test can catch them, and that H5 is refuted. That rested on the
scaled AD eigenvalue alone, which hides a coordinate with a tiny
absolute curvature (scaling sets its diagonal to 1). Per case, from
value checks (the phase 1b review's scripts `dev/dcert-rev-1b-*.R`,
logs alongside) and this lane's per-case block above:

- **d-alias-ri-reml (20 draws):** flat by construction (the case's
  `ref$alias`: only the sum of the two variances is identified); its
  scaled eigenvalue 4.3e-9 is the noise of a Richardson Hessian. Not a
  local maximum in that direction.
- **d-gp-hbypois (20):** `theta_2` has an absolute curvature of 9.6e-7
  (block, `hdiag_min`); the review's coordinate probe
  (`dev/dcert-rev-1b-coord-d-gp-hbypois.log`) finds the value level over
  steps -8 to +0.5 and a +4 step that, polished, reaches the reference
  basin, 1.62 higher. Not a strict local maximum.
- **d-nl-ridge-weakprior (17):** its 12 SHORT-SILENT draws are stops
  short on a ridge: `g_opt` 0.077 to 0.51 over the 17 silent draws
  (block), gap about 2e-3, against a Newton decrement of at most 5.3e-4
  (`dev/dcert-rev-1b-ridge.log`). So a stop short does pass the local
  verdict here: not by H5 as written (the gradient does trip `grad_tol`)
  but by its second reading, a Newton gain under `grad_tol` on a ridge
  that the quadratic model does not see. The H5 refutation is WITHDRAWN.
- **Where the claim holds, by values:** d-gp-by-step, d-nl-loose-pole and
  d-nl-cumpow-s22 (value curvature matches the AD Hessian, and 0 of 400
  random directions go lower at radii 1e-3 to 0.5; the segment to the
  reference has a barrier of 62 and 49 on the first two:
  `dev/dcert-rev-1b-d-gp-by-step.log`, `-d-nl-loose-pole.log`,
  `-d-nl-cumpow-s22.log`; cumpow's reference is a supremum, so "another
  maximum" there means the fit sits at a local maximum below a supremum
  approached as b runs toward -Inf); d-gp-zby-step (no raw coordinate step up to 8
  goes lower: `-coord-d-gp-zby-step.log`); d-gp-hsgp-sigz (one exactly
  flat symmetric direction, no raw step up to 8 goes lower, barrier 146:
  `-d-gp-hsgp-sigz.log`, `-coord-d-gp-hsgp-sigz.log`); d-gp-byiso-step
  (a flat coordinate, `theta_6` at 2e-8 absolute, but no escape within
  8: `-coord-d-gp-byiso-step.log`). d-nl-hill-step is not probed.

Local tests, read again:

- **`eig_flat6`, the scaled eigenvalue at the corpus's route-B flat
  threshold (1e-6 instead of 1e-9),** flags 77 of 197 silent draws in 4
  of 10 cases (alias, hbypois, hsgp-sigz, weakprior), with 0 of 44 right
  DEFECT and 0 of 755 control false alarms. This reproduces the review's
  `dev/dcert-rev-1b-alt.log` with this lane's script.
- **`abs_flat`, a diagonal or the smallest eigenvalue of the Hessian in
  the optimizer's coordinates below 1e-6 (absolute),** flags 80 of 197
  silent draws in 4 cases (alias, byiso, hbypois, hsgp-sigz) but also 31
  of 44 right DEFECT and 40 of 755 control draws (8 cases: an sd at 0 on
  a correct fit has a tiny absolute curvature too). It is not usable
  alone; the scaled reading at 1e-6 is, though it misses d-gp-byiso-step
  (`theta_6` at 2e-8 absolute, a scaled diagonal of 1), which only the
  absolute reading sees (phase 1b re-check).
- The other local tests flag no silent draw except `g_opt` (17, all in
  d-nl-ridge-weakprior) and false-alarm on right fits: the eigenvalue
  test at 1e-9 flags 31 of 44 right DEFECT draws and 25 of 755 control
  draws (5 cases: two asym_laplace fits, whose kinked likelihood has no
  Hessian by design, and three random-slope binary or poisson fits);
  `g_opt` flags the two asym_laplace controls and a coupling control.
- **`se2_reference_rule` is not a test.** It applies the reference's own
  rule (`fc_se_from_H()`) and the corpus's own `se_rel = 0.05` at the
  fit's point, which on an SE-wrong draw is the reference point, so it
  restates the label. It is reported as "agreement with the reference
  rule" only and is in no combination. (The first draft folded it into
  `all`; WITHDRAWN.)
- **Combinations** (none uses `se2`): `all` (restarts, gradient, Newton
  decrement, eigenvalue at 1e-9) flags 434 of 570 wrong draws, 80 of 120
  SE-wrong, and 81 of 197 silent draws in 8 of 10 cases, at 31 of 44
  right DEFECT and 33 of 755 control draws (7 cases); `all_flat6` adds
  the flat test: 111 of 197 silent draws in 9 of 10 cases at the same
  false alarms. No test reaches d-nl-hill-step (its body overflows above
  h 308; the reference is taken on a twin likelihood).

Options the numbers support, for lane dsynth:

1. A guarded second start on the fit's own objective. Per draw, three
   jittered starts at sd 3 flag 60 of 197 silent draws (about 30
   percent), and at sd 1 34 of 197; on the gp cases and the ridge case
   every hit reached the maximum, on two nonlinear cases a hit found a
   higher point still short of it (on d-nl-cumpow-s22 necessarily: its
   reference is a supremum). False alarms: 0 of 755 control draws
   at sd 1, 4 (one degenerate mixture) at sd 3. Cost: a median of 0.4 to
   0.5 times the fit. It needs the box and degeneracy guard of the
   corpus's route A and a stated budget; more starts buy more draws, at
   a cost to measure.
2. A flat-direction test read at the corpus's 1e-6 on the scaled
   Hessian: 77 of 197 silent draws, 4 of 10 cases, no false alarm on the
   probed sample (755 control and 44 right DEFECT draws, draws 0 to 4 of
   each control). It misses d-gp-byiso-step, whose flat coordinate
   (`theta_6`, absolute curvature 2e-8) only the absolute reading sees,
   since scaling sets its diagonal to 1.
   A certificate can use it to say "not certified: a direction
   the data do not determine" where the package now says nothing.
3. The SE side: `nocurv`, `flat` and `concave` never fired on a correct
   control fit; `boundary` and `kink` are right on controls. The
   SE-wrong defects are mostly warned already (95 of 120). The silent
   ones are `d-alias-ri-reml` (an alias, which `eig_flat6` flags on 20
   of 20 draws) and 5 draws of `d-nl-ridge-weakprior`.

Options the numbers rule out: a certificate built on the gradient, the
Newton decrement or the eigenvalue at 1e-9 alone (together they flag
no silent draw outside d-nl-ridge-weakprior, and false-alarm on 31 of
44 right DEFECT draws); an absolute-curvature threshold alone (40 of 755
control false alarms); and a restart test without a degeneracy guard
(its only false alarms are a degenerate region).

### 6.5 What one certificate must say (item 7, first part)

The corpus separates five outcomes: correct and quiet; correct with a
parameter at its edge (the `boundary` and `kink` right losses: an SE that
does not exist, said as such); short of the maximum; at the maximum with
a wrong or lost SE; refused. The smallest set of verdict levels that
keeps them apart, and the classes that would collapse into each:

| Level | Evidence it needs (measured above) | Classes that collapse into it |
|---|---|---|
| certified | local verdict passes; a second start (with guard) finds nothing higher; SE routes agree | none raised; `frmtmb_converged_at_max`; the start-path messages whose point is the one returned (`frmtmb_autoscale_starts`, `frmtmb_nl_multistart`, `frmtmb_nl_restart`, `frmtmb_nl_pole_start`, `frmtmb_mixture_step_start`, `frmtmb_mixture_swap`, `frmtmb_prior_multistart`) |
| certified, with named edge parameters | the boundary and limit certificates (S7, S8) | `frmtmb_boundary_fit`, `frmtmb_limit_fit`, the message forms of `frmtmb_gp_basis` and `frmtmb_gp_white`, `frmtmb_ald_no_se` (policy) |
| not certified: short, with the reason | a higher point found (second start) or a Newton gain | `frmtmb_conv_code`, `frmtmb_conv_gradient`, `frmtmb_conv_gradient_nonfinite`, `frmtmb_nl_multistart_unsettled`, `frmtmb_nl_pole`, `frmtmb_nl_pole_wall`, `frmtmb_nl_pole_refused`, `frmtmb_nl_saddle`, `frmtmb_nl_local`, `frmtmb_nl_limit`, `frmtmb_ald_local`, `frmtmb_laplace_sawtooth`, `frmtmb_quad_runoff`, `frmtmb_quad_unsettled`, the warning forms of `frmtmb_gp_basis`/`frmtmb_gp_white`, the family-range edge warnings |
| not certified: SE, naming the parameters | the SE routes (S2 to S9), and the flat test at 1e-6 for aliases | the unclassed lost-SE warning, `frmtmb_separation`, `frmtmb_cov_products`, `frmtmb_joint_lossy`, `frmtmb_ord_unplaced`, the approximation classes (`frmtmb_gp_laplace`, `frmtmb_latres_laplace`, `frmtmb_mi_laplace_error`, `frmtmb_quad_unanchored`) |
| refused | the model or input check | `frmtmb_quad_refused`, `frmtmb_ald_no_laplace`, `frmtmb_fit_error` and every input-scope class |

Classes that stay whatever the design, because they are about input,
arguments, the extension interface, a post-fit method or cost: the 45
counted out of the certificate's scope in section 3. This table is an
option with the corpus counts behind it, not a design; lane dsynth
writes the design. The two "not certified" levels must both be able to
fire on one fit: on the corpus 72 SE-wrong draws had their SE verdict
suppressed by a convergence warning (H1).

### 6.6 Support tiers, second draft (item 8)

<!-- gen:tiers2-summary -->
```
cases: 199 ; with a family from dry_run = "spec": 199 ; tier NA (no family read): 0 
cases by tier and kind:
    
     CONTROL DEFECT NOREPRO
  T1      16      5       0
  T2      98     10       0
  T3       4     23       7
  T4       4      0       0
  U       29      3       0

per tier: cases, DEFECT cases with a wrong draw, with a silent draw, CONTROL cases, control draws warned (false alarm)
  T1  cases  21 | DEFECT  5, wrong  3, silent  0 | CONTROL  16, draws  320, false alarms 0 | NOREPRO 0
  T2  cases 108 | DEFECT 10, wrong  7, silent  1 | CONTROL  98, draws 1960, false alarms 0 | NOREPRO 0
  T3  cases  34 | DEFECT 23, wrong 21, silent  9 | CONTROL   4, draws   80, false alarms 0 | NOREPRO 7
  T4  cases   4 | DEFECT  0, wrong  0, silent  0 | CONTROL   4, draws   80, false alarms 0 | NOREPRO 0
  U   cases  32 | DEFECT  3, wrong  0, silent  0 | CONTROL  29, draws  580, false alarms 0 | NOREPRO 0
  NA  cases   0 | DEFECT  0, wrong  0, silent  0 | CONTROL   0, draws    0, false alarms 0 | NOREPRO 0

NC (importance =) cases: 0 

DEFECT cases by tier (id: wrong/silent of draws):
  T1 : d-ill-poly8-bound 20/0, d-ord-shift1e6-pow 0/0, d-ord-shift1e6-prod 0/0, d-prior-start-zero-density 20/0, d-sep-linear-prior 20/0 
  T2 : d-alias-ri-reml 20/20, d-alias-slope-cor 0/0, d-cs-slope-corlim 20/0, d-gau1e5-sdzero 5/0, d-nb-cens-start30 20/0, d-nb-cens-start40 0/0, d-nb-plateau-start25 20/0, d-slope-corclamp-short 20/0, d-wt-reml-scale1e-3 0/0, d-wt-sigma-identity-excess 20/0 
  T3 : d-ald-qz-sigz 20/0, d-cum6-centered-se 0/0, d-gp-by-step 20/20, d-gp-byiso-step 20/20, d-gp-hbypois 20/20, d-gp-hsgp-sigz 20/20, d-gp-zby-step 20/20, d-nl-cumpow-s22 20/20, d-nl-hill-step 20/20, d-nl-hill3-probe-dense14 9/0, d-nl-hill3-probe-hole19 9/0, d-nl-loose-pole 20/20, d-nl-pole-four 20/0, d-nl-pole-ownside 18/0, d-nl-pole-reslope 20/0, d-nl-ridge-weakprior 20/17, d-slope-bnd-prop 17/0, d-slope-facyear 13/0, d-slope-grby3-noscale 0/0, d-slope-grbyz 19/0, d-slope-prior 20/0, d-slope-smooth-flat 20/0, d-slope-yz30 20/0 
  U : d-ext-eam-wcens-rdm 0/0, d-ext-eam-wcens-wiener 0/0, d-mix-cum-reslope 0/0 

T1 cases (all kinds): c-acat-glm-a, c-ber-glm-a, c-ber-glm-b, c-bin-glm-a, c-bin-glm-b, c-cat-glm-a, c-cum-glm-a, c-cum-glm-b, c-expo-glm-a, c-gau-glm-a, c-gau-glm-b, c-hup-glm-a, c-logn-glm-a, c-poi-glm-a, c-poi-glm-b, c-srat-glm-a, d-ill-poly8-bound, d-ord-shift1e6-pow, d-ord-shift1e6-prod, d-prior-start-zero-density, d-sep-linear-prior 

families of the corpus by family tier:

 T1  T2  T3  T4   U 
129  32   7   4  27 
```
<!-- /gen:tiers2-summary -->

What the counts say (draws and cases from the baseline; tiers by
`dev/dcert-tiers2.R`, readings of the likelihood):

- T1: 21 cases. Its 16 controls are all quiet. 3 DEFECT cases have
  wrong draws, all warned, none silent: an ill-conditioned design under a
  bound, a prior whose density is 0 at the start, separation under a
  prior. The theorem promises one maximum; these fail on numerics or on
  the prior, and the package says so.
- T2: 108 cases; 7 DEFECT cases wrong, 1 silent (`d-alias-ri-reml`, an
  alias the likelihood cannot identify, an SE failure, not a maximum).
- T3: 34 cases hold 21 of the 31 wrong DEFECT cases and 9 of the 10
  silent ones (every gp, nonlinear-body and pole case). The tier that
  states several maxima is where the silent failures are; its searches
  miss them.
- U: 32 cases (29 controls, mostly extensions), no wrong draw scored;
  its 3 DEFECT cases are unscored.
- The `link` column reads the mu link of the spec; for ordinal and
  categorical families it reads identity, and the family row (at the
  family's default link, which every corpus ordinal case uses, a reading
  of the case files) gives the tier.

## Punch round 1 (review 2026-12-09, verdict FIX)

Item by item, what changed:

1. SE inventory: `dev/dcert-functions.R` now builds the list by the five
   rules of section 2 over every parsed function of core and the
   extensions; all 34 named functions are in; R/sandwich.R is a whole
   file (route S17); the joint-covariance repair chain is in S13. The
   lost-SE reasons come from `se_lost_clauses()` (block in section 2);
   the 10-reason list is withdrawn on the page.
2. "Every check_convergence() verdict is local" withdrawn on the page;
   the global verdicts (C5, C6, `gp_ok`) and `hmm_starts()`'s own
   verdict (C7) added. `hmm_starts()` muffling confirmed by run R3 and
   filed MEDIUM.
3. `se_explained` rewritten (section 1 row, section 2 S0, section 3
   item 2); both reviewer cases reproduced with own data (R1, R2) and
   filed MEDIUM; H1 names the triggers.
4. Tiers: T1 is per (family, link); links accepted by a run; the
   theorem's links recorded in the script; S9 credited for binomial,
   bernoulli and beta_binomial only, S8 for cumulative, categorical and
   poisson as an unclassed warning.
5. Bare base raisers: the scan drops `hz$stop()`-style method calls
   (block in section 3).
6. Optimizer count from parser tokens, with `bobyqa`, `nloptr` and
   `optimHess` (block in section 1).
7. `kind` per class, `check_se_stop` column, and the loss of class under
   `check_se = "stop"` (section 3).
8. `frmtmb_gev_xi_edge` evidence now `R-est`, with both sites described.
9. `frmtmb_conv_code` note and section 1 row name the `elf_scan` code-0
   exemption.
10. `diagnose()` and `flat`: corrected in section 4 item 5 and in the
    backlog (item amended in place; it is this lane's own item).
11. H6 added (NA gradient).
12. `gp_not_pd` listed and excluded (section 3).
13. `custom_family()` row (U); `importance =` moved from T4 to NC;
    asym_laplace subclass row (T1); hurdle_poisson T1 at the log link of
    mu (a reading: both parts concave).

## Defects filed

In `dev/test-backlog.md`, section "Filed in design round d089
(2026-12-08)", subsection "From lane dcert": four LOW items from phase
1a (the third amended in punch round 1), three MEDIUM items from punch
round 1 (runs R1, R2, R3; the `hmm_starts()` headline now says it holds
at `grad_tol = 1e-9`), and one MEDIUM item from phase 1b (the
"Boundary fit" gp() message on short fits).

## What I could not settle

- The tier of 14 extension families and `custom_family()` (U) and of
  ODE bodies: no statement in the code or the help.
- Whether separation reaches code 9 on this machine's OpenBLAS: R1
  forces the code; the platform dependence rests on
  `separation_check()`'s roxygen.
- Whether the start-path message classes count as convergence verdicts
  for the certificate. They say whether the returned point is the
  maximum, so the table groups them as "local optimum"; lane dsynth
  decides where they collapse.
- Whether a winning `hmm_starts()` refit that warns occurs on natural
  data: R3 shows muffled warnings on refits at the winning mode under a
  tight `grad_tol`, and the first refit to reach the mode was clean.
- `evidence_kind`, `group` and `claim` are my reading of each raise
  site; the raise sites are in `dev/dcert-out/classes-work.txt`.
- The SE list's rule (b) token set is a choice; rule (e) shows the
  construction misses a function that only takes a covariance as an
  argument and has a non-SE caller. The list is complete for rules (a)
  to (d) by construction, not for every reader.
- Phase 1b: the probe refit each draw in a fresh process; 1395 of 1455
  rows had the baseline objective to 1e-6 relative, 20 had an infinite
  objective on both sides (`d-prior-start-zero-density`) and 40 were
  refused as in the baseline (block 6.2). The candidate tests run on
  draws 0 to 4 of each control, not on all 20 (five draws per control
  case); the per-draw rates come first. `se2` restates the
  reference rule and is reported only as agreement with it; the
  absolute-curvature test runs on the same draws from a second refit
  (`dev/dcert-probe-abs.R`; block 6.2 counts the draws whose objective
  matches the probe's).
- H3 and H6 are not tested: no corpus draw raised
  `frmtmb_converged_at_max` or had a gradient that errored.

## Needs the user

Nothing.

## Files

- `dev/dcert-findings.md` (this file)
- `dev/dcert-classes-scan.R`, `dev/dcert-classes.R`,
  `dev/dcert-functions.R`, `dev/dcert-tiers.R`, `dev/dcert-paste.R`,
  `dev/dcert-repro.R`, `dev/dcert-repro-hmm.R`
- phase 1b: `dev/dcert-join.R`, `dev/dcert-probe.R`,
  `dev/dcert-probe-driver.sh`, `dev/dcert-probe-abs.R`,
  `dev/dcert-probe-abs-driver.sh`, `dev/dcert-tests.R`, `dev/dcert-tiers2.R`,
  and the case lists `dev/dcert-1b/defect-ids.txt`,
  `dev/dcert-1b/control-ids.txt` (the probe rows `dev/dcert-1b/probe/`
  and logs are local)
- `dev/design-d089/dcert-classes.tsv`,
  `dev/design-d089/dcert-class-notes.tsv`,
  `dev/design-d089/dcert-unclassed.tsv`,
  `dev/design-d089/dcert-se-functions.tsv`,
  `dev/design-d089/dcert-tiers.tsv`; phase 1b:
  `dev/design-d089/dcert-join-classes.tsv`,
  `dev/design-d089/dcert-join-unclassed.tsv`,
  `dev/design-d089/dcert-candidate-tests.tsv`,
  `dev/design-d089/dcert-tiers-v2.tsv`
- logs (gitignored): `dev/dcert-out/`

## Commit message

dev: d089 dcert inventory, corpus join and candidate tests
