# Lane aldglobal: a global search for asym_laplace with `sigma ~` or `quantile ~`

Round of 2026-11-22, base 00c68f48 (frmtmb 0.84.0), worktree
`frmtmb-wt-aldglobal`, library `wt-aldglobal-lib`, base build
`rellib-r23`. Brief: `round-briefs/r085-aldglobal.md`. Status:
DONE (kept current as the lane
went).

Scripts (tracked): `dev/aldglobal-common.R` (setup, alternating
maximization), `dev/aldglobal-multistart.R` (the multi-start table),
`dev/aldglobal-proto.R` and `-proto-run.R` (the prototype search),
`dev/aldglobal-bound.R` (5695), `dev/aldglobal-run.sh`,
`-install.sh`, `-test.sh`. Logs in `dev/aldglobal-out/` (gitignored).

## 5108: the multi-start table, before

`Rscript dev/aldglobal-multistart.R base D,E,F5,F2,H5,H2 1:40` (log
`ms-base.txt`). Designs: D `bf(y ~ x, sigma ~ z)`, quantile estimated
(seed 4000 + s, sd exp(0.4 z)); E `bf(y ~ x, quantile ~ z)` (seed
5000 + s); F5/F2 `sigma ~ z` with the quantile fixed at 0.5/0.2 (seed
4000 + s, sd exp(0.4 z)); H5/H2 the same with sd exp(1.2 z). 200 rows.
The reference is the best of the fit and a multi-start alternating
maximization (rq.wfit at weights 1 / sigma, then BFGS on the scale and
quantile coefficients; 27 starts for D and E, 15 for F and H).
"short" means more than 1e-6 below the reference.

    SUMMARY D: n 40 | short > 1e-6: 18 | short and silent: 0 | max gap 6.709e-01 | global 0 | local-warned 40
    SUMMARY E: n 40 | short > 1e-6: 17 | short and silent: 0 | max gap 1.885e+00 | global 0 | local-warned 40
    SUMMARY F2: n 40 | short > 1e-6: 1 | short and silent: 0 | max gap 1.656e-03 | global 0 | local-warned 40
    SUMMARY F5: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 9.283e-11 | global 0 | local-warned 40
    SUMMARY H2: n 40 | short > 1e-6: 5 | short and silent: 0 | max gap 1.526e-01 | global 0 | local-warned 40
    SUMMARY H5: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 7.662e-11 | global 0 | local-warned 40

Every fit is code 1 with `frmtmb_ald_local` (loud, not silent). On seeds
1:20 the counts agree with the records: D 9 of 20 short (seeds 1, 2, 6,
7, 9, 10, 15, 16, 18; the review's 9 of 20), H2 3 of 20 and F2 1 of 20
(`alapse-fixsig.R`'s 4 of 40 at quantile 0.2). E is 11 of 20 here
against the review's 9 of 20: this multi-start is stronger (27 starts,
the slope too). In 1 D and 1 E fit the fit was above the multi-start.

## 5108: the search

### The profile in the scale model's slope

With `sigma ~ z` on the log link, log sigma_i = c + g z_i with z
centered (`sum(w z) = 0`; any two-column design whose span holds the
constant is put in this form, `ald_scale_dir()`). For fixed (p, g), the
negative log-likelihood is `W c + exp(-c) sum w_i exp(-g z_i)
rho_p(r_i) - W log p(1 - p)` (the `g sum w z` term is 0 by the
centering). So c and the location profile out exactly: the location is
the weighted LP `S(p, g) = min_b sum w_i exp(-g z_i) rho_p(y_i - x_i
b)`, and `exp(c) = S / W`. The log-likelihood is

    W (log p + log(1 - p) - log(S(p, g) / W) - 1),

the same form as the constant-sigma search, with S the least sum at
weights `w exp(-g z)`.

The profile in g is NOT unimodal: H2 seed 12 stops 0.153 below and F2
seed 5 0.0017 below a higher maximum (base table). So it is bounded
instead (`ald_scale_search()`, branch and bound on g):

- On `[gm - h, gm + h]` each weight `exp(-g z_i)` lies above its
  tangent at gm, `exp(-gm z_i) (1 - (g - gm) z_i)`, which is positive
  while `h |z_i| < 1` (the code requires `h max|z| <= 0.5`). The LP at
  tangent weights is a minimum over b of functions linear in g, so
  concave in g, and below S; so its value at the two ends bounds S from
  below on the whole interval. The bound is short of S by a factor of
  about `exp(h^2 z^2 / 2)`: second order, so the intervals near the
  maximum close at a fixed width (no cluster problem).
- Beyond a far end G (g >= G), only the rows with z_i < 0 are kept, at
  weights `w exp(-G z_i)`; each grows with g, and dropping rows only
  lowers the LP, so that LP bounds S on all of `[G, Inf)`. G doubles
  away from the fit until the bound is below the best value found. If
  the rows on one side can be fitted exactly by the location (sigma to
  0 along them, no maximum), the LP is 0 and the search fails: the fit
  stays local.
- Intervals whose bound is within tol of the best value found are
  dropped; the others are halved. tol is the fit's own
  `min(conv_at_max_tol, grad_tol)` = 2e-5, as for the quantile search.

### The estimated quantile with a scale model

`M(p) = min over g of S(p, g)` is a minimum over (g, b) of functions
linear in p, so concave in p, with M(0) = M(1) = 0: exactly the
structure the existing quantile search uses for S(p). So the outer
search is `ald_quantile_search()` with M(p) from the inner search at
tolerance tol / 4, the chord read at the inner search's proved lower
value `M exp(-(tol / 4) / W)`. A first attempt that bounded (p, g)
boxes jointly (4 LPs per box) did not settle in 20,000 LPs on 9 of 10
D fits (`proto2.txt`); the nested form settled all 10 in 2,676 to 3,912
LPs (`proto3.txt`).

### Bounds on the parameters (5695)

A smooth parameter the optimizer leaves at a bound of its box is held
there (`ald_local(held = )`), and the local proof adds a check that the
likelihood does not rise from the bound into the box (`ald_held_ok()`:
the gradient points out of the box, or a Newton step back inside gains
at most tol). The global proofs read the box: the concave case is
concave on the box (an interval in t = 1 / sigma); the quantile search
runs over the box's quantiles (`range`). A box on sigma with a searched
quantile or slope leaves the fit local (both searches profile sigma
freely), with its own reason and advice.

### Several responses (5178)

`ald_global_case()` now returns one case per response; responses whose
parameter sets are disjoint and together cover every parameter
separate, and each is searched alone; a higher point in any of them
starts one joint local run from the combined point.

## 5108: the multi-start table, after

`Rscript dev/aldglobal-multistart.R lane D,E,F5,F2,H5,H2 1:40` (log
`ms-lane2.txt`, the final search code: outer grid 1/8, work cap):

    SUMMARY D: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 3.064e-11 | global 40 | local-warned 0 | fit above multistart by > 1e-6: 3
    SUMMARY E: n 40 | short > 1e-6: 17 | short and silent: 0 | max gap 1.885e+00 | global 0 | local-warned 40 | fit above multistart by > 1e-6: 1
    SUMMARY F2: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 4.292e-11 | global 40 | local-warned 0
    SUMMARY F5: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 9.283e-11 | global 40 | local-warned 0
    SUMMARY H2: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 5.974e-11 | global 40 | local-warned 0
    SUMMARY H5: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 7.662e-11 | global 40 | local-warned 0

| design | before: short / 40 (max) | after: short / 40 (max) | after: proved global |
|---|---|---|---|
| D `sigma ~ z`, quantile estimated | 18 (0.671) | 0 (3.1e-11) | 40 |
| E `quantile ~ z` | 17 (1.885) | 17 (1.885), all warned | 0 (no search; see below) |
| F2 `sigma ~ z`, quantile 0.2 | 1 (1.66e-3) | 0 (4.3e-11) | 40 |
| F5 `sigma ~ z`, quantile 0.5 | 0 | 0 | 40 |
| H2 `sigma ~ z`, quantile 0.2, sd exp(1.2 z) | 5 (0.153) | 0 (6.0e-11) | 40 |
| H5 the same at 0.5 | 0 | 0 | 40 |

Before, every fit was code 1 and warned `frmtmb_ald_local`; after,
every D, F and H fit is code 0 with only the refusal `frmtmb_ald_no_se`,
and no E fit changed. In 3 D fits the search is above the 27-start
multi-start (D7 by 0.0213, `proto3.txt`): the multi-start is not a
complete reference, the search is.

### The search's time

`Rscript dev/aldglobal-cost.R <base|lane> "c(200,1000,5000)" 1:3`
(logs `cost-base.txt`, `cost-lane2.txt`; seeds 4001 to 4003; the
minimum of 3 fits after a warm-up, elapsed seconds; five lanes share
the machine, so the clock reads load too):

| rows | design | base (no search) | lane | linear programs |
|---|---|---|---|---|
| 200 | F2 | 0.02 to 0.03 | 0.03 | 141 |
| 200 | D | 0.02 to 0.03 | 0.23 to 0.33 | 1,866 to 2,910 |
| 1000 | F2 | 0.02 to 0.03 | 0.09 to 0.12 | 153 |
| 1000 | D | 0.01 to 0.03 | 0.98 to 1.17 | 2,403 to 2,781 |
| 5000 | F2 | 0.09 to 0.16 | 0.55 to 0.72 | 165 to 185 |
| 5000 | D | 0.14 to 0.19 | 6.79 to 9.14 | 3,090 to 3,689 |

A linear program warm-started from a neighbour's basis takes 2.1 to 2.4
pivots on average (`prof-1000.txt`, `prof-5000.txt`, Rprof), so its
cost is the O(n) vector work around each pivot. The first version
(outer grid 1/16, `X[idx, ]` copied every time) took 10.94 to 14.81 s
at 5000 rows (`cost-lane.txt`). The cap `ald_scale_work` = 5e7 linear
programs times rows bounds a search that does not settle at about 25 s
on this machine; the largest measured search used 1.8e7 (37 percent).
A data set much larger than 5000 rows with an estimated quantile can
reach the cap and stay local; that is documented, not measured.

### quantile ~ z: why no search

The constant-quantile search rests on two facts: S(p), the least check
sum, is concave in p (a minimum of functions linear in p), and it is 0
at p = 0 and 1, so on the end intervals the chord through 0 bounds the
profile although its supremum may lie at the end of the range. With
`quantile ~ z` on the logit link, `p_i = plogis(d0 + d1 z_i)`:

- Inside any bounded box of (d0, d1) a bound exists: S is concave in
  the vector of p_i, each p_i and `1 - p_i` lie above linear functions
  of (d0, d1) to second order on the box, and `sum w log p_i (1 - p_i)`
  is concave in (d0, d1) and lies below its tangent plane. The bound
  is then concave on the box and is read at its corners.
- The domain is unbounded, and the profile need not fall toward its
  edges: as d0 goes to -Inf with d1 held, S goes to 0 like
  `exp(d0)` and the log term rises like `-d0`, so the profile tends to
  a finite limit along a whole family of directions (one per d1), and
  as d1 grows the p_i become a step in z, with other limits. Closing
  the domain needs a bound uniform over those directions, per face of
  a compactification; I did not find one I could prove in this lane's
  time, so `quantile ~ z` stays local, warned, as before. Refiled
  (MEDIUM) with this analysis.

## 5695: a binding bound

`Rscript dev/aldglobal-bound.R <base|lane>` (the release review's data,
seed 8411; logs `bound-base.txt`, `bound-lane.txt`):

| case | base | lane |
|---|---|---|
| quantile box, held at its upper bound | ll -126.5546585715, code 0, `conv_gradient` (7.48 at x) | ll -126.5546585665, code 0, global "inside the bounds", no other warning |
| the fixed-quantile fit at that p | -126.5546585665, global | the same |
| sigma box held, quantile estimated | code 1, `conv_code` + `conv_gradient` | code 1, `frmtmb_ald_local` only ("a bound on sigma limits the profile the search reads") |
| sigma box held, quantile 0.2 | code 1, `conv_code` + `conv_gradient` | code 0, global (concave) |

The lane's quantile-box fit equals the fixed-quantile fit at the bound
to 1e-12 relative; the quantile process restricted to the box tops at
-126.5546587178 (the `optimize()` tolerance), below it.

## 5381: the cause of the sawtooth

`Rscript dev/aldglobal-elfre.R base "c(0.1, 0.25, 1)"` (log
`elfre-1.txt`; design g4, quantile 0.9, seed 20261123, the fit's other
parameters held, log sd at 251 offsets from -1.5 to +1):

    h 0.10: max |tmb - lapl| 1.223e-06 | local maxima along log sd: tmb 3 lapl 3 exact 1 | argmax offset tmb -0.32 exact +0.42
    h 0.25: max |tmb - lapl| 3.844e-07 | local maxima along log sd: tmb 5 lapl 5 exact 1 | argmax offset tmb -0.22 exact +0.06
    h 1.00: max |tmb - lapl| 1.391e-07 | local maxima along log sd: tmb 1 lapl 1 exact 1 | argmax offset tmb +0.00 exact +0.04

`tmb` is the fit's objective, `lapl` the Laplace approximation computed
on doubles in R (each group's mode by `optimize()`, its curvature in
closed form, `s (1 - s) / (lambda sigma^2)` summed over the group's
rows plus `1 / sd^2`), `exact` each group's integral by `integrate()`.
TMB equals the independent Laplace approximation to 1.2e-6, so neither
the inner solve nor the tape makes the sawtooth: the approximation
itself does, through the smoothing. The integrated likelihood has one
maximum at every smoothing, and at 0.1 it is 0.74 log sd away from the
approximation's highest point, so a search for the highest Laplace
point would not fix the estimate either. Hence detect and warn
(`elf_laplace_scan()`, class `frmtmb_laplace_sawtooth`), pointing to
`smoothing = 1` and `quadrature = TRUE`.

## 5381: the check, and the counts

`elf_laplace_scan()` (R/families-quantile.R), called from
`check_convergence()` (one hunk in R/fit.R): on a `quantile_elf()` fit
with random effects on the Laplace approximation (not quadrature, not
importance), along each `theta` coordinate, the objective with the
others held at offsets -1.5 to 1.5 by 0.025, then (if nothing higher)
with the others re-optimized by `nlminb()` (100 iterations) at -1,
-0.5, 0.5, 1. A point higher than the fit by more than `grad_tol` warns
`frmtmb_laplace_sawtooth`. Every point read is a point of the
objective, so a warning is a proof that the fit is not the
approximation's highest maximum; a miss is possible.

A first version read only the held line (`elfcount-lane.txt`): silent
short at smoothing 0.1 fell from 7 to 4 of 50 by the 10-point profile.
A second line along the profile's tangent (from the outer Hessian at
the fit) found nothing more (`elfcount-lane2.txt`, the same counts);
the re-optimized points replaced it.

`Rscript dev/aldglobal-elfcount2.R <base|lane> "c(0.1, 0.25, 0.5, 1)"`
(logs `elfcount2-base.txt`, `elfcount2-lane.txt`; 5449's designs g4,
g10, g2 and al4 at quantile 0.5 and g4 at 0.9, seeds 20261114 to
20261123, 50 fits per smoothing). "Short" is a point of a re-optimized
profile in log sd above the fit by more than 1e-3; the 10-point profile
of `dev/squant-re.R` (offsets -3 to 8) or a second one at -1.25, -0.75,
-0.25, 0.25, 0.75, 1.25, offsets the check does not read:

    base: SUMMARY h 0.10: n 50 | short (either profile) 10, silent 10 | short (6-point only) 9, silent 9 | sawtooth warned 0
    base: SUMMARY h 0.25: n 50 | short (either profile) 3, silent 3 | short (6-point only) 3, silent 3 | sawtooth warned 0
    base: SUMMARY h 0.50: n 50 | short (either profile) 1, silent 1 | short (6-point only) 1, silent 1 | sawtooth warned 0
    base: SUMMARY h 1.00: n 50 | short (either profile) 0, silent 0 | short (6-point only) 0, silent 0 | sawtooth warned 0
    lane: SUMMARY h 0.10: n 50 | short (either profile) 10, silent 2 | short (6-point only) 9, silent 2 | sawtooth warned 8 (not short by either: 0) | median time 0.36 max 0.91
    lane: SUMMARY h 0.25: n 50 | short (either profile) 3, silent 1 | short (6-point only) 3, silent 1 | sawtooth warned 2 (not short by either: 0) | median time 0.24 max 0.52
    lane: SUMMARY h 0.50: n 50 | short (either profile) 1, silent 0 | short (6-point only) 1, silent 0 | sawtooth warned 1 (not short by either: 0) | median time 0.21 max 0.32
    lane: SUMMARY h 1.00: n 50 | short (either profile) 0, silent 0 | short (6-point only) 0, silent 0 | sawtooth warned 0 (not short by either: 0) | median time 0.19 max 0.33

(Base median time 0.05 to 0.06 s.) The squant record's 7, 2, 1, 0 of 50
(10-point profile) is reproduced on rellib-r23 by `elfcount-base.txt`;
the second profile raises it to 10, 3, 1, 0. After: 2, 1, 0, 0 silent,
no false alarm (every warned fit is short by a profile it does not
read, or by its own proof). Cost: the median fit rose from 0.05 s to
0.19 to 0.36 s on these 80 to 100 row models; it grows with the cost of
one objective evaluation (about 240 of them plus 4 short re-fits per
variance parameter).

## LOW items

- 5695 (MEDIUM), above.
- 5178: `ald_global_case()` returns one case per response; responses
  whose parameter sets are disjoint and cover every parameter separate.
  Test: two `y ~ x` responses, global, code 0, logLik equal to the sum
  of the single fits to 1e-10 relative; the absent case (one response
  with `quantile ~ z`) stays local with that response's advice.
- 5173: `ald_cens_unbounded()`, called from `ald_cens_sep()` when the
  rows are not all censored on one side. A construction, not a search:
  the least change of the stop's location that passes through every
  exact row; if every censored row then lies strictly on its censored
  side and sigma's model has a constant column on a link that reaches
  0 with no lower bound, the likelihood has no maximum. `dev/aldglobal-low.R
  lane` (`low-lane2.txt`): the review's one-exact-above case warns
  `frmtmb_separation` ("the likelihood has no maximum") alone, where
  base gave `conv_code`, `conv_gradient` and the kink's refusal; the
  one-exact-below case (a maximum exists) is unchanged.
- 5167: `se_lost_clauses()` relabels a location coefficient of an
  asym_laplace() response (identity link, linear) lost as "flat" to
  "kinkre": "the asym_laplace() log density is linear in mu on each
  side of its mode, so the likelihood's curvature along them is 0 by
  its kinks, not because the data do not determine them ...", with the
  routes. On the review's data (`dev/reviews/alapse-review-readers.R`,
  `sigma ~ (1 | gg)`) `(Intercept)` and `x` are lost that way.
  `ald_family_names()` falls back to these families on a fit the
  refusal by name does not reach.
- 5159: `confint(method = "profile")` and `"uniroot"` refuse a location
  coefficient of an asym_laplace() response on a fit with random effects
  too (`frmtmb_ald_no_se`, reason `ald_profile_why()`), as they already
  did without; for the other parameters of such a fit, TMB's "collapsing
  to unique 'x' values" and "NA/NaN function evaluation" are muffled and
  said once in a warning of class `frmtmb_ald_profile` naming the cause.
  On the review's data the sd profile gave both TMB warnings
  (`low-lane1.txt`); now one classed warning (`low-lane2.txt`). A
  ZI-ALD `zi_x` profile gives no warning before or after.
- 5148 (the random-effect refusal leaves models with no proof): not
  done. It needs a proof per model class (another link, censored rows,
  RE in sigma, exact gp(), rr(), me() in a varying slope), size M at
  least, outside this lane's time after 5108.
- 5409 and 5414 (quantile_elf in the autoscale and gp-start lists;
  `rel.tol`): not done. 5409 edits `R/autoscale.R`, slopecenter's file,
  and its effect is unmeasured, so it is not cheap; 5414 needs a
  measurement of qgam's stop first.
- 5128 is quadanchor's; `R/quad*.R` not touched.

## Tests and runs

New and changed test blocks: `tests/testthat/test-ald-fixed.R` ("a scale
model sigma ~ z is searched for the highest maximum", "the scale
model's search holds on every rounding" (21 roundings, k = 0 to 20),
"a quantile model is a local maximum, and says so" (was "a quantile or
scale model ..."; D7 is now global, so it keeps E18 and adds a
two-term scale model), "a bound keeps the fit inside it" (the quantile
box is now global inside it), "a binding bound is read at the bound
(backlog item 5695)" with the guard's absent case for `ald_held_ok()`,
"responses that share no parameter are proved one by one" (was "the
local warning's advice fits the model") with its absent case, "one
exact row above every censoring point has no maximum" with its absent
case, "with a random effect outside mu the location's words are the
kink's"); `tests/testthat/test-families-quantile.R` ("a stop on a
tooth of the Laplace sawtooth is warned", 21 roundings at smoothing
0.25 and the absent case at smoothing 1 on each).

Seen failing on rellib-r23 (`tf-ald-fixed-base2.txt`,
`tf-fq-base.txt`):

    RESULT test-ald-fixed.R pass=182 fail=72 err=3 skip=0 warn=2
    RESULT test-families-quantile.R pass=157 fail=21 err=0 skip=0 warn=0

Every new block fails there as behavior (the fits local with code 1,
`conv_gradient` at the bound, the generic words, no sawtooth warning);
the 3 errors are missing symbols beside behavioral failures in the
same blocks.

Lane, final build (one file per process; `tf-*.txt`):

    RESULT test-ald-fixed.R pass=260 fail=0 err=0 skip=0 warn=0
    RESULT test-families-quantile.R pass=178 fail=0 err=0 skip=0 warn=0
    RESULT test-se-check.R pass=134 fail=0 err=0 skip=0 warn=0
    RESULT test-bracket-access.R pass=36 fail=0 err=0 skip=0 warn=0
    RESULT test-message-uniqueness.R pass=6 fail=0 err=0 skip=0 warn=0
    RESULT test-no-superassign.R pass=16 fail=0 err=0 skip=0 warn=0

Every suite, one file per process, gated tier on (`bash
dev/release/run-par.sh aldglobal-all dev/aldglobal-jobs-all.txt 2`, log
`dev/release/aldglobal-all.log`, "ALDGLOBAL-ALL ran 553 of 553"; every
`lib:` line names `wt-aldglobal-lib`):

    frmtmb files=353 pass=29963 fail=2 err=0 skip=15 warn=0
    frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
    frmtmb.eam files=33 pass=1861 fail=0 err=0 skip=3 warn=0
    frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
    frmtmb.learn files=16 pass=545 fail=0 err=0 skip=2 warn=0
    frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
    frmtmb.sample files=92 pass=4651 fail=0 err=0 skip=1 warn=0
    frmtmb.spatial files=8 pass=634 fail=0 err=0 skip=0 warn=0
    frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0

The 2 failures were test-message-uniqueness.R: the new location refusal
in `confint()` repeated the template of the existing one. Reworded
("has no interval for the location coefficients"); the file then passes
6 of 6. The skips are the tier gates (drmTMB agreement 13, scale,
fuzz). Three small edits came after this run (the restart's start
clamped into the box, `ald_kink_names()` returning early without an
asym_laplace() response, its call in `se_lost_clauses()` under
`tryCatch()`); the files above and the session runs below are on the
final build.

## Files touched

- R/ald-fixed.R: `ald_vertex()` and `ald_vertex_ties()` return the
  residuals; `ald_lp_blocks()` records the response length;
  `ald_local(held = )`; new `ald_scale_dir()`, `ald_case_one()`,
  `ald_chord_bound()` (moved out of `ald_quantile_search()`),
  `ald_scale_search()`, `ald_scale_work`, `ald_case_value()`,
  `ald_case_search()`, `ald_held_ok()`, `ald_kink_names()`,
  `ald_cens_unbounded()`, `ald_profile_why()`,
  `ald_profile_kink_message()`; rewritten `ald_global_case()` (per
  response) and `ald_polish()` (bounds, several responses, the scale
  search); `ald_quantile_search(range =, z =, g_fit =)`;
  `ald_family_names()` falls back; `ald_se_report()` and
  `ald_local_message()` wording; `ald_cens_sep()` calls the new branch.
- R/fit.R: one hunk in `check_convergence()`, the
  `frmtmb_laplace_sawtooth` message before the warnings are raised.
- R/se-check.R: `se_lost_clauses()`, the "kinkre" relabel, its text
  and one line in the order vector (`"kinkre",` on its own line).
- R/confint.R: the location refusal on fits with random effects, the
  held TMB warnings (`frmtmb_ald_profile`), diagnose()'s "inside the
  bounds".
- R/families-quantile.R: `elf_scan_offsets`, `elf_scan_reopt`,
  `elf_laplace_scan()`; `?quantile_elf` "Group-level terms".
- R/families.R: `?frmtmb-families` quantile regression paragraph.
- man/frmtmb-families.Rd, man/quantile_elf.Rd (roxygen).
- NEWS.md (a new top section), dev/test-backlog.md (7 CLOSED lines, a
  new section with 4 items), tests/testthat/test-ald-fixed.R,
  tests/testthat/test-families-quantile.R.
- dev/aldglobal-*.R, -*.sh, this file.

Outside my lane's area: R/se-check.R (shared with slopecenter,
quadanchor, cumse: a relabel line after the gpwhite relabel, a text
entry before `kink =`, one order-vector line) and R/fit.R (one hunk at
the end of `check_convergence()`). No compat rows, no brms-suite ledger
rows changed.

## Bump and floors

Minor: behavior changes marked BREAKING (fits that were code 1 with
`frmtmb_ald_local` are now code 0 at a different, higher point; bound
fits lose a warning; two new warning classes). No new dependency, no
floor change.

Every suite in one session, three orders, final build (`bash
dev/release/run-sessions.sh aldglobal-sess 2`, log
`dev/release/aldglobal-sess.log`, "ALDGLOBAL-SESS ran 27 of 27"):

    SESSION frmtmb forward files=353/353 pass=28325 fail=0 err=78 skip=15 warn=624
    SESSION frmtmb reverse files=353/353 pass=30101 fail=6 err=5 skip=15 warn=74
    SESSION frmtmb preload files=353/353 pass=30238 fail=0 err=0 skip=17 warn=0
    every extension session (8 packages x 3 orders): fail=0 err=0 warn=0
    (coupling 551, eam 1861, latent 700, learn 545, ode 549, sample 4651,
    survival 575, spatial 634 passes in each order)

The core forward and reverse sessions ran while the disk was full:
their warnings are 95 "Problem closing connection: No space left on
device" and 43 "problem writing to connection", and every error and
failure is a temporary file, a Stan DLL that did not load ("not a valid
Win32 application"), a `compileCode()` failure or a child process
(test-registry-helper.R) that could not write; the one untagged LEAK
(`test-latres-newrow-brms.R envvars: USE_CXX17`) is in the forward
session, from a Stan compile that died. Free space was 77 GB after and
140 GB at the rerun. The core sessions were rerun (below).

Core rerun in one session (`bash dev/release/run-sessions.sh
aldglobal-sess2 2 frmtmb`, session files in
`dev/release/aldglobal-sess2-sessions/`; 136 to 140 GB free):

    SESSION frmtmb forward files=353/353 pass=29964 fail=0 err=0 skip=15 warn=0
    SESSION frmtmb reverse files=353/353 pass=30132 fail=0 err=0 skip=15 warn=0

48 and 49 LEAK lines, none untagged. The rerun's preload session was
stopped by me (its processes matched on this worktree's path) since
the first run's preload session had passed (pass=30238 fail=0 err=0
warn=0); so the driver's assembled log `aldglobal-sess2.log` was not
written, and the SESSION lines above come from the session files.

OpenBLAS with LAPACK (`bash dev/ciharden-openblas.sh <ver> lapack`,
then `bash dev/aldglobal-ob.sh <ver> <files>`, logs
`ob<ver>-<file>.txt`):

    0.3.26: RESULT test-ald-fixed.R pass=260 fail=0 err=0 skip=0 warn=0
    0.3.26: RESULT test-families-quantile.R pass=178 fail=0 err=0 skip=0 warn=0
    0.3.26: RESULT test-ald-laplace.R pass=58 fail=0 err=0 skip=0 warn=0
    0.3.32: RESULT test-ald-fixed.R pass=260 fail=0 err=0 skip=0 warn=0
    0.3.32: RESULT test-families-quantile.R pass=178 fail=0 err=0 skip=0 warn=0
    0.3.32: RESULT test-ald-laplace.R pass=58 fail=0 err=0 skip=0 warn=0

The first 0.3.26 pass found two things, both fixed and rerun above:
(1) on the 5167 data the location is lost as flat on reference BLAS but
not under 0.3.26 (a rounding-decided branch), so the test now checks
the words where it is lost and reads `se_lost_clauses()` directly on a
constructed vector, with the absent case (a non-location parameter
keeps the generic words); (2) the sd profile there ended in TMB's
`approx()` error "need at least two non-NA values to interpolate",
which escaped `confint()`; it is now held like the two warnings, the
interval end is NA and `frmtmb_ald_profile` says so. (The reference
BLAS count of test-ald-fixed.R is 262: the two conditional assertions
run there.) `dev/ciharden-out/` deleted.

Files that call `confint(method = "profile")`, rerun after the last
confint edit (reference BLAS): test-boot.R 49, test-ce-bands.R 170,
test-design-offset.R 80, test-effects.R 54, test-family-fitend.R 54,
test-importance.R 344, test-portability.R 97, test-quadrature-nested.R
69, test-sandwich.R 58, test-v14.R 81, test-compat.R 878,
test-confint-anova.R 35, test-message-uniqueness.R 6; each fail 0 err 0
skip 0 warn 0.

## What this lane did not do, and what needs the user

- 5108 is closed for `sigma ~ z` (one log-linear term) only; `quantile ~
  z`, a scale model with more terms or another link, and a box on sigma
  with a searched quantile or slope stay local, warned. Refiled.
- 5381: detected and warned, not fixed; the misses (2 and 1 of 50 at
  smoothing 0.1 and 0.25) are refiled. A search for the highest Laplace
  point was not built, since that point is not the integrated
  likelihood's either.
- 5148, 5409, 5414: not done (above).
- Nothing needs a user decision. One judgment the reviewer should check:
  the sawtooth check costs about 0.15 to 0.3 s per quantile_elf() fit
  with a group-level term on these small models, and more on large ones
  (about 240 objective evaluations and 4 short re-fits per variance
  parameter); it runs at every such fit.

## R CMD check

`bash dev/aldglobal-check.sh frmtmb` (`--as-cran`, built and checked
inside `dev/aldglobal-check/`, `_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`,
pandoc and TinyTeX on PATH, `R_LIBS` = the lane library, rellib-r23,
the user library; log kept as `dev/aldglobal-out/check-frmtmb.txt`,
check tree deleted): tests "[46m] ... [47m] OK", vignettes "[313s] OK",
`Status: 1 NOTE` (the expected V8 math-rendering NOTE). No extension
changed, so no extension was checked.

## Fix round 1 (review dev/reviews/2026-11-24-aldglobal.md, verdict FIX)

The 5108 search is unchanged in what it proves; three edits touch it
(the far end's first step, the no-maximum proof, early stops at
quantiles far below the best). The review's independent reference
(`dev/reviews/aldglobal-review-scale.R`, not edited) was rerun on the
final build: `fr1-scale-fixed.txt` (15 designs x 20 seeds),
`fr1-scale-est.txt` (9 designs x 12 seeds) and `fr1-scale-collE.txt`
(3 seeds). No proved fit is below the reference (a summary "proved-
below-ref" above 0 in no line):

    fr1-scale-fixed.txt:SUMMARY base     n 20 | global 20 | proved-below-ref 0 | max gap among global 4.871e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY bin      n 20 | global 20 | proved-below-ref 0 | max gap among global 7.367e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY coll     n 20 | global 20 | proved-below-ref 0 | max gap among global 8.191e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY heavy    n 20 | global 20 | proved-below-ref 0 | max gap among global 8.941e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY mix      n 20 | global 20 | proved-below-ref 0 | max gap among global 8.606e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY offmu    n 20 | global 20 | proved-below-ref 0 | max gap among global 4.866e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY p02      n 20 | global 20 | proved-below-ref 0 | max gap among global 4.388e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY p98      n 20 | global 20 | proved-below-ref 0 | max gap among global 3.149e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY scaled   n 20 | global 20 | proved-below-ref 0 | max gap among global 3.513e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY ties     n 20 | global 20 | proved-below-ref 0 | max gap among global 4.798e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY tiny     n 20 | global 19 | proved-below-ref 0 | max gap among global 9.569e-11 | local 1 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY tiny5    n 20 | global 10 | proved-below-ref 0 | max gap among global 6.124e-12 | local 10 | short&local 6 
    fr1-scale-fixed.txt:SUMMARY wts      n 20 | global 20 | proved-below-ref 0 | max gap among global 5.821e-11 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY wtsint   n 20 | global 20 | proved-below-ref 0 | max gap among global 9.095e-13 | local 0 | short&local 0 
    fr1-scale-fixed.txt:SUMMARY yties    n 20 | global 20 | proved-below-ref 0 | max gap among global 5.952e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY baseE    n 12 | global 12 | proved-below-ref 0 | max gap among global 5.326e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY binE     n 12 | global 12 | proved-below-ref 0 | max gap among global 3.962e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY heavyE   n 12 | global 11 | proved-below-ref 0 | max gap among global 3.013e-12 | local 1 | short&local 1 
    fr1-scale-est.txt:SUMMARY mixE     n 12 | global 12 | proved-below-ref 0 | max gap among global 2.547e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY tiesE    n 12 | global 12 | proved-below-ref 0 | max gap among global 4.138e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY tinyE    n 12 | global 9 | proved-below-ref 0 | max gap among global 4.121e-13 | local 3 | short&local 3 
    fr1-scale-est.txt:SUMMARY wtsE     n 12 | global 12 | proved-below-ref 0 | max gap among global 6.128e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY wtsintE  n 12 | global 12 | proved-below-ref 0 | max gap among global 6.844e-11 | local 0 | short&local 0 
    fr1-scale-est.txt:SUMMARY ytiesE   n 12 | global 12 | proved-below-ref 0 | max gap among global 3.428e-11 | local 0 | short&local 0 
    fr1-scale-collE.txt:SUMMARY collE    n 3 | global 3 | proved-below-ref 0 | max gap among global 1.705e-13 | local 0 | short&local 0 

396 of these 411 fits are proved global, against 377 of the same 411 in
the review's run: scaled 20 of 20 (0 of 20 before, finding 6), and tinyE
seed 3 now local (a correction: fix round 2, S4). Every other summary
line is the review's to the digit. The multi-start table (`fr1-ms-lane.txt`): D,
F2 and H2 40 of 40 global, largest gaps 3.1e-11, 4.3e-11, 6.0e-11, as
before.

### Finding 1 (HIGH): the sawtooth scan read points outside the box

`elf_laplace_scan(fit, control, bounds)` reads only held offsets inside
the optimizer's box and gives `nlminb()` the box for the others.
`Rscript dev/reviews/aldglobal-review-elf.R lane 1`
(`fr1-elf1-lane.txt`): every bound case at smoothing 1 and 0.5 now
gives only the bound's standard-error warning ("warning" in the log,
class `frmtmb_warning`), no `frmtmb_laplace_sawtooth`; and
`-elfbound.R lane` (`fr1-elfbound-lane.txt`) gives "theta_1: a bound
holds it, so the fit is a constrained optimum there", base's words.
Test: "the sawtooth scan reads only points inside the bounds" (passes
on base, which has no scan; the lane's first build failed it by the
review's `-elfbound-lane.txt`).

### Finding 2 (HIGH): the censoring construction ignored a location bound

`ald_cens_unbounded()` returns NULL when any location coefficient has a
finite bound. `-cens2.R` (`fr1-cens2-lane.txt`): the bounded case is
back to base's fit and words (logLik -3.340262, `frmtmb_ald_no_se`),
and the unbounded case still says "no maximum". Test: "a bound on the
location keeps the censored fit's maximum".

### Finding 3 (MEDIUM): the scan's cost

- It runs on the user's own call only (`announce_start`), in
  `fit_assembled()` before `check_convergence()`; refit(),
  frm_bootstrap() replicates, the influence refits and the autoscale
  pre-fit do not run it. Test: a refit of the tooth fit has no
  `elf_scan` and no warning.
- The held line is now -1 to 1 by 0.05 (41 points, fewer near a
  bound); the four re-optimizations run only where that line has a
  valley (a point both sides rise above by more than `grad_tol`).
- A first screen, the ratio of the kernel width to each effect's
  posterior width, was tried and removed: it was 0 to 0.46 on every
  design of the review (screening out none), so it bought nothing.
- Cost inside one process (`dev/aldglobal-scancost.R`,
  `fr1-scancost.txt`; "fit" includes the scan): the scan took 0.05 to
  3.36 s, 0.15 to 2.10 times the fit without it (median about 0.9); it
  was 10 to 40 times on the review's run. With the review's own script
  (`fr1-elf23-lane.txt`, against its `-elf23-base.txt`): 1000 rows
  0.15 to 0.84 s (base 0.09 to 0.81), 5000 rows 1.07 to 5.38 s (base
  0.72 to 2.90); the quantile_elf bootstrap 1.33 s (base 1.45).
- Detection (`fr1-elfcount2-lane.txt`):

      SUMMARY h 0.10: n 50 | short (either profile) 10, silent 3 | short (6-point only) 9, silent 2 | sawtooth warned 7 (not short by either: 0) | median time 0.11 max 0.73
      SUMMARY h 0.25: n 50 | short (either profile) 3, silent 1 | short (6-point only) 3, silent 1 | sawtooth warned 2 (not short by either: 0) | median time 0.08 max 0.12
      SUMMARY h 0.50: n 50 | short (either profile) 1, silent 1 | short (6-point only) 1, silent 1 | sawtooth warned 0 (not short by either: 0) | median time 0.08 max 0.11
      SUMMARY h 1.00: n 50 | short (either profile) 0, silent 0 | short (6-point only) 0, silent 0 | sawtooth warned 0 (not short by either: 0) | median time 0.06 max 0.10

  Silent short 3, 1, 1, 0 (base 10, 3, 1, 0; the first lane build 2,
  1, 0, 0 at many times this cost). A gate on peaks strictly above
  both neighbours (an intermediate version) missed more (silent 6, 1,
  1); `dev/aldglobal-heldline.R` (`fr1-heldline.txt`) shows the flat
  peaks it missed. No `frmtmb_control()` switch was added: the user
  decided on 2026-11-24 that the scan stays always on; the final cost
  is above.

### Finding 4 (MEDIUM): the 5108 search in the bootstrap and at its cap

- The search stays in replicates (they must be at their maxima).
- Cost: quantiles whose profile is proved more than
  `ald_scale_coarse` = 1 below the best point so far stop their inner
  search there (the chord next to them reads that proved bound, so the
  proof is unchanged), and the fit's own quantile is read first.
  `dev/aldglobal-cost.R lane` (`fr1-cost-lane.txt`): design D 1,724 to
  2,699 LPs at 200 rows, 1,690 to 2,001 at 1000, 2,208 to 2,543 at
  5000 (were 1,866 to 2,910; 2,403 to 2,781; 3,090 to 3,689), 6.04 to
  6.92 s at 5000 rows. The review's bootstrap (`fr1-elf23-lane.txt`,
  1000 rows, nsim 20): 21.70 s (review 24.11, base 0.99). Not solved;
  filed MEDIUM.
- The cap: `options(frmtmb.ald_scale_work = )` (default
  `ald_scale_work`, 5e7) through `ald_scale_work_limit()`; the outer
  search checks it before each inner search. A search that reaches it
  says "reached its work cap before it settled (5e+07 linear programs
  times rows; options(frmtmb.ald_scale_work = ) raises it, and the time
  with it)". `-cap.R lane` (`fr1-cap.txt`): 20000 rows, estimated
  quantile, 2,501 LPs, work 5.00e7, 37.8 s, local with those words;
  fixed quantile 187 LPs, 4.3 s, global. The roxygen says "about 40 s
  here (38 s at 20000 rows)".

### Finding 5 (MEDIUM): the held parameter's gain

`ald_held_ok(..., free =)` takes the Newton gain the held parameters
add over the free smooth ones (the Schur complement's), from the
Cholesky factor of `H[c(free, held_in), c(free, held_in)]`;
`ald_polish()` passes the free smooth parameters. Test: the review's
`zi ~ x1 + x2` case, zi_x1 0.02 below its optimum: refused with `free`
(the step gains more than 5 times tol), and NULL at the optimum. With
`free` empty the old 1-D reading passes it, as the review showed
(`-held.txt`: 1-D gain 1.464e-06, Schur gain 1.538e-04).

### Findings 6 to 10 (LOW)

- 6, units of z: the far end starts at `g0 +- 1 / max|z|`. scaled 20 of
  20 global (`fr1-scale-fixed.txt`); test "the scale search does not
  depend on the units of z" (z and z / 1000 agree to 1e-10).
- 7, no maximum: when the tail LP is 0 or has too few rows, and the
  rows on that side (z of 0 included) are fitted exactly by the
  location (full row rank, or an LP solution with zero residuals), the
  search returns `nomax` and the warning says "the likelihood has no
  maximum: the location fits every row on one side of the scale
  model's term exactly, so sigma can go to 0 there while the likelihood
  grows". tiny5: 8 of the 10 local fits say that
  (`fr1-scale-fixed.txt`); the other 2 fail the local proof. Test: "a
  scale model with no maximum says so" (seed 4) with the absent case
  (seed 2, global).
- 8, restart: kept as it is (the fit stays at the proved local maximum)
  and the warning now gives the gap: heavyE seed 3 "the likelihood is
  0.291 higher at a point the search found, but the run from it did not
  settle" (the review's grid reference reaches only 0.005 above the
  fit; the search's value is an achieved point, so the grid missed
  it; corrected in fix round 2, S3: the point is a spike). tinyE seed 3
  moved from global to local (corrected in fix round 2, S4: it has no
  maximum, and the first build's global was wrong).
  Filed LOW. NEWS gives the measured times (heavy-tailed
  z up to 1.2 s at 200 rows).
- 9, kinkre: `ald_kink_names()` names a response's location only when
  its design has full column rank on the rows read. `-kinkre.R lane`
  (`fr1-kinkre-lane.txt`): the clause for the 1e-9 columns is now the
  generic "flat ... the data do not determine them" (the script's last
  part then stops in `obj$he()` on a random-effect fit, as in the
  review's own log). Test: the clause read directly, with the absent
  case.
- 10, code: a fit the scan proves is not the approximation's highest
  point gets code 1 (`elf_sawtooth_mark()`; the optimizer's code is kept
  in `opt$elf_scan$code`), as an asym_laplace() fit not proved global
  has; `check_convergence()` does not add the generic "did not report
  convergence" there. The test accepts a stop on a tooth (warned, code
  1) or at the highest point any rounding's scan found (no warning), on
  21 roundings.

### Files touched in fix round 1

R/ald-fixed.R, R/families-quantile.R, R/fit.R (the scan moved out of
`check_convergence()` into `fit_assembled()` before it, gated by
`announce_start`; `check_convergence()` reads `opt$elf_scan` and skips
the generic code warning when the scan set the code), R/confint.R (the
profile handler rethrows with frm_stop()), R/families.R
(help), NEWS.md, dev/test-backlog.md (my own new items rewritten, one
CLOSED line's counts), tests/testthat/test-ald-fixed.R (5 new blocks),
tests/testthat/test-families-quantile.R (the tooth test rewritten, the
bound test), dev/aldglobal-scancost.R, dev/aldglobal-heldline.R,
dev/aldglobal-fr1-*.sh, this file.

### Fix round 1: tests and runs

Lane, one file per process (`fr1-tf-*.txt`):

    RESULT test-ald-fixed.R pass=278 fail=0 err=0 skip=0 warn=0
    RESULT test-families-quantile.R pass=230 fail=0 err=0 skip=0 warn=0

Base (rellib-r23): test-ald-fixed.R pass=189 fail=81 err=4 warn=2
(every new 5108, 5695, 5178, 5173, 5167 block, the units and
no-maximum blocks); test-families-quantile.R pass=207 fail=2 (the
tooth block). The bound blocks (findings 1 and 2) pass on base, which
has neither check; the lane's first build failed them (the review's
logs).

OpenBLAS with LAPACK (`fr1-ob-build-0*.txt`, then
`dev/aldglobal-ob.sh`), 0.3.26 and 0.3.32 each: test-ald-fixed.R 276,
test-families-quantile.R 230, test-ald-laplace.R 58, all fail 0 err 0
warn 0 (276 against 278: the two conditional words assertions of the
kink test do not run where rounding keeps the location's standard
error). `dev/ciharden-out/` deleted.

Every suite, one file per process, gated tier on (`bash
dev/release/run-par.sh aldglobal-fr1-all dev/aldglobal-jobs-all.txt 2`,
log `dev/release/aldglobal-fr1-all.log`, "ALDGLOBAL-FR1-ALL ran 553 of
553"; every `lib:` line names `wt-aldglobal-lib`):

    frmtmb files=353 pass=30033 fail=1 err=0 skip=15 warn=0
    frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
    frmtmb.eam files=33 pass=1861 fail=0 err=0 skip=3 warn=0
    frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
    frmtmb.learn files=16 pass=545 fail=0 err=0 skip=2 warn=0
    frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
    frmtmb.sample files=92 pass=4651 fail=0 err=0 skip=1 warn=0
    frmtmb.spatial files=8 pass=634 fail=0 err=0 skip=0 warn=0
    frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0

The one failure was test-conditions-census.R: the `confint()` profile
handler of the first round's OpenBLAS fix rethrew with a bare
`stop(e)`. It now rethrows with `frm_stop(e)`; rerun on the final
build: test-conditions-census.R 11, test-ald-fixed.R 278,
test-confint-anova.R 35, test-message-uniqueness.R 6, each fail 0 err
0 warn 0.

The review's other reference scripts on the final build
(`fr1-mv.txt`, `fr1-cens.txt`, `fr1-class.txt`): two responses 6 of 6
global at the reference (largest gap 9.1e-13); the three quantile boxes
with `sigma ~ z` global at the bounded reference (largest 1.7e-13); the
ZI-ALD with `sigma ~ z` at its reference (gap 5.7e-13).

Every suite in one session, three orders, final build (`bash
dev/release/run-sessions.sh aldglobal-fr1-sess 2`, log
`dev/release/aldglobal-fr1-sess.log`, "ALDGLOBAL-FR1-SESS ran 27 of
27"):

    SESSION frmtmb forward files=353/353 pass=30034 fail=0 err=0 skip=15 warn=0
    SESSION frmtmb reverse files=353/353 pass=30202 fail=0 err=0 skip=15 warn=0
    SESSION frmtmb preload files=353/353 pass=30308 fail=0 err=0 skip=17 warn=0
    every extension session (8 packages x 3 orders): fail=0 err=0 warn=0
    (coupling 551, eam 1861, latent 700, learn 545, ode 549, sample 4651,
    survival 575, spatial 634 passes in each order)

218 LEAK lines, 0 untagged.

R CMD check --as-cran on the fix-round tree (`bash dev/aldglobal-check.sh
frmtmb`, log kept as `dev/aldglobal-out/fr1-check-frmtmb.txt`, check
tree deleted): tests "[49m] OK", vignettes "[358s] OK", `Status: 1
NOTE` (the expected V8 math-rendering NOTE).

## Fix round 2 (short review dev/reviews/2026-11-24-aldglobal-short.md, verdict FIX)

The scan stays always on, with no `frmtmb_control()` switch (the
user's decision of 2026-11-24).

### S1 (MEDIUM): a quantile run out to 0 or 1 called the highest maximum

`ald_quantile_search()` now returns `end` (-1 or 1 when its best point
is the outermost one read toward an open end of (0, 1), so it lies in
the end interval; 0 otherwise). `ald_case_search()` then reads the
profile halfway from that point to the end (one linear program with a
constant sigma, one inner search with `sigma ~ z`). If it is not lower
(to 1e-12 relative with the exact LP, to the inner search's tol / 4
with `sigma ~ z`), the profile still rises toward the end: the
likelihood's highest value is the limit at quantile 0 or 1, which no
quantile reaches. The fit is then local, code 1, `frmtmb_ald_local`,
"the likelihood has no maximum: it still rises as the quantile of
response y goes to 0 (the highest point the search found is at
quantile ...)". With a constant sigma S is linear on the first piece,
so the profile there is `W (log(1 - p) - log(c / W) - 1)`, strictly
falling in p, so the profile does rise toward 0 there. The check is
that measurement at one point; it does not prove that no interior
quantile comes within the search's tolerance of the limit. A
box on the quantile (`range` not reaching 0 or 1) is not an open end,
and keeps the bounded maximum.

`Rscript dev/reviews/aldglobal-short-pend.R lane 1:40`
(`fr2-pend.txt`, against the review's `-short-pend.txt`):

    before: SUMMARY scale: n 40 | global 31 | ... within 1e-3 of an end 2 | of them profile still rising 2
    before: SUMMARY const: n 40 | global 11 | ... within 1e-3 of an end 7 | of them profile still rising 7
    after:  SUMMARY const: n 40 | global 4 | global with quantile within 1e-3 of an end 0 | of them profile still rising 0
    after:  SUMMARY scale: n 40 | global 29 | global with quantile within 1e-3 of an end 0 | of them profile still rising 0

Test: "a quantile that runs out to 0 or 1 has no maximum" (`sigma ~ z`
seeds 23 and 24, constant sigma seeds 7 and 17, each "no maximum" and
code 1; the absent case seed 2, global, for both models). The constant
sigma part was 0.84.0's (base reports the 7 as global).

### S2 (MEDIUM): the valley gate missed fits short by 0.1 to 0.4

The re-optimizations at -0.5 and 0.5 now always run; -1 and 1 only
where the held line has a valley. First version (every theta read,
the correlation of a `(1 + x | g1)` term included, because the
filter on "sd_" names matched no outer name):

    lane seeds (fr2-elfcount2-lane.txt, first version): silent short 2, 1, 0, 0; warned 8, 2, 1, 0; none not short
    review seeds (fr2-short-elfcount.txt, first version): silent short 3, 1, 2, 0; warned 13, 7, 0, 0 (1 not short by the profiles at 0.25, the scan's own point is higher)
    in-process cost (fr2-scancost.txt, first version): the scan 0.28 to 25.84 s, 0.72 to 12.98 times the fit without it

The group sds are now read through `par_alias_index()` ("sd_" names),
so a correlation is no longer read. The final numbers follow.

Final version (group sds only), `bash dev/aldglobal-fr2-count.sh`
(logs `fr2-elfcount2-lane.txt`, `fr2-short-elfcount.txt`,
`fr2-elf23-lane.txt`, `fr2-scancost.txt`):

    lane seeds:   SUMMARY h 0.10: short 10, silent 2 | warned 8 (not short by either: 0) | median time 0.27
                  SUMMARY h 0.25: short 3, silent 1 | warned 2 (0) | median time 0.14
                  SUMMARY h 0.50: short 1, silent 0 | warned 1 (0) | median time 0.13
                  SUMMARY h 1.00: short 0, silent 0 | warned 0 (0) | median time 0.11
    review seeds: SUMMARY h 0.10: short 16 | silent short 3 | warned 13 (not short 0) | old found, final silent, short > 0.1: 0
                  SUMMARY h 0.25: short 7 | silent short 1 | warned 7 (not short 1) | 0
                  SUMMARY h 0.50: short 2 | silent short 2 | warned 0 | 0
                  SUMMARY h 1.00: short 0 | silent short 0 | warned 0 | 0

Silent short: lane seeds 2, 1, 0, 0 (fix round 1: 3, 1, 1, 0; base
10, 3, 1, 0); review seeds 3, 1, 2, 0 (fix round 1: 7, 2, 2, 0), as the
review predicted. The one warning at 0.25 that neither profile shows
short names the scan's own higher point (a proof).

Cost, in one process (`fr2-scancost.txt`; "fit" includes the scan):
the scan made 80 to 434 objective evaluations (80 to 96 per group sd
with one sd) and took 0.23 to 19.51 s, 0.70 to 6.99 times the fit
without it (fix round 1: 0.15 to 2.10). The review's F3 rows, its
script in separate processes (`fr2-elf23-lane.txt`, against the
review's base `-elf23-base.txt` and its final-build `-short-elf23.txt`):

| rows | model | smoothing | base | fix round 1 | now |
|---|---|---|---|---|---|
| 1000 | (1 + x \| g1) + (1 \| g2) | 0.25 | 0.22 | 1.36 | 2.47 |
| 5000 | (1 + x \| g1) + (1 \| g2) | 0.25 | 2.90 | 6.81 | 13.47 |
| 5000 | (1 \| g1) + (1 \| g2) | 0.25 | 1.25 | 3.22 | 6.52 |
| 100, bootstrap nsim 40 | (1 \| g) | | 1.45 | 1.46 | 1.37 |

The two always-on re-optimizations cost most of it. The scan stays
always on (the user's decision); this is its cost.

### S3 (LOW): heavyE seed 3's higher point

The restart-failure warning now looks at the search's point: when
sigma there, `(S / W) exp(g z_i)`, is below 64 times the rounding of
some rows' values (`64 eps (1 + |y_i|)`), it says "the likelihood is
0.291 higher at a point the search found, where sigma is below the
rounding of the residuals on some rows (a spike that floating-point
arithmetic cannot reach)"; otherwise "but the run from it did not
reach that point". `dev/aldglobal-heavy3msg.R` (`fr2-heavy3msg.txt`):
heavyE seed 3 now gives the spike words, code 1.

### S4 (LOW): tinyE seed 3 is a correction

The short review's `-short-tiny3.txt`: the profile rises toward
quantile 1 at every scale (-11.0855 at 1 - 1e-2, -10.99509659 at
1 - 1e-10); the first build's global fit was the optimizer run out to
1 - 1e-8, S1's case. The final build's local verdict is right, so it is
a correction, not a regression; the fix round 1 text above says so
now, and the backlog item is rewritten.

### S5 (LOW): a nonlinear model's refit skipped the scan

`Rscript dev/aldglobal-nlscan.R lane` (`fr2-nlscan.txt`), the tooth
data: `y ~ a + b * x` and the linear model were scanned (one call, the
warning); `y ~ a + exp(lb) * x` came back from the sign probe as a
refit, which ran unannounced: the scan ran once, on the fit that was
replaced, and the returned fit was never read. Fix, in frm()'s own hunk
around `nl_fit_probed()` (which is nlpole's, not edited):
`fit_assembled()` marks a scanned fit (`fit$cache$elf_scanned`), and
`elf_scan_late()` scans a returned fit without the mark and raises its
warning there. After: two calls, the returned fit scanned (no tooth on
it). Test: "a nonlinear fit that a refit replaced is scanned too"
(fails on base, which has no mark).

### Fix round 2: tests and runs

Rounding (`dev/aldglobal-fr2-ulps.R`, `fr2-ulps.txt`, 21 roundings):
"no maximum" on 21 of 21 for `sigma ~ z` seed 24 and constant sigma
seeds 7 and 17; global on 21 of 21 for both absent cases (seed 2);
`sigma ~ z` seed 23 says "no maximum" on 3 of 21 and otherwise stops
at quantile 0.0128 where the local proof fails (`fr2-s23.txt`: "the
curvature ... is not positive definite", code 1, the generic
warnings). The test therefore asks for the words on 24, 7 and 17 and,
on every case, for no global claim and a nonzero code.

Lane (`fr2-tf-*.txt`): test-ald-fixed.R pass=296, test-families-quantile.R
pass=231, both fail 0 err 0 warn 0. Base: test-ald-fixed.R pass=193
fail=84 err=5 warn=2 (the new S1 block fails: constant sigma seed 7 is
global with code 0 there); test-families-quantile.R pass=207 fail=3 (the
tooth block and the S5 block).

OpenBLAS with LAPACK (`fr2-ob-build-0*.txt`, `ob0.3.*-*.txt`), 0.3.26
and 0.3.32 each: test-ald-fixed.R 294, test-families-quantile.R 231,
test-ald-laplace.R 58, all fail 0 err 0 warn 0. `dev/ciharden-out/`
deleted.

Files touched in fix round 2: R/ald-fixed.R (`end` in
ald_quantile_search(), the end check in ald_case_search(), the "no
maximum" reason in ald_polish(), the spike words), R/families-quantile.R
(the scan's offsets and sd parameters, `elf_scan_late()`, help),
R/fit.R (the `elf_scanned` mark beside the scan in fit_assembled(); the
call `elf_scan_late(gp_end_warn(nl_fit_probed(...)), control)` in
frm()), NEWS.md, dev/test-backlog.md (my own items), the two test
files, dev/aldglobal-nlscan.R, dev/aldglobal-heavy3msg.R,
dev/aldglobal-fr2-*.R/.sh, this file.

Every suite, one file per process, gated tier on (`bash
dev/release/run-par.sh aldglobal-fr2-all dev/aldglobal-jobs-all.txt 2`,
log `dev/release/aldglobal-fr2-all.log`, "ALDGLOBAL-FR2-ALL ran 553 of
553"; every `lib:` line names `wt-aldglobal-lib`):

    frmtmb files=353 pass=30053 fail=0 err=0 skip=15 warn=0
    frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
    frmtmb.eam files=33 pass=1861 fail=0 err=0 skip=3 warn=0
    frmtmb.latent files=13 pass=700 fail=0 err=0 skip=2 warn=0
    frmtmb.learn files=16 pass=545 fail=0 err=0 skip=2 warn=0
    frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
    frmtmb.sample files=92 pass=4651 fail=0 err=0 skip=1 warn=0
    frmtmb.spatial files=8 pass=634 fail=0 err=0 skip=0 warn=0
    frmtmb.survival files=16 pass=575 fail=0 err=0 skip=0 warn=0

A process note: once in this round an install ran in the background
while two foreground jobs read the library (a shell precedence slip);
both were rerun after it finished (`fr2-nlscan.txt`, the test files),
and every number above comes from a run on the finished install.

### Fix round 2: blocked after the shutdown of 2026-11-24

On resuming (2026-11-29 06:47) the shared libraries were damaged: in the
user library `C:/Users/adf44/AppData/Local/R/win-library/4.6`, 219 of
411 package directories are empty (no DESCRIPTION; among them Matrix,
RTMB, RTMBdist, Rcpp, RcppEigen, rlang, R6), all with a modification
time of 2026-11-29 05:50, and `rellib-r23/drmTMB` is empty too (05:50).
That was before this lane resumed; my installs go only to
`wt-aldglobal-lib`, whose frmtmb is the build of 2026-11-24 11:00 and is
intact. The roxygenise step failed on the missing rlang, so the last
edit (the "80 to 100" evaluations in `?quantile_elf`, R source only)
is not in man/quantile_elf.Rd or the library yet. Both libraries are
read-only to the lane, so nothing was repaired. Not run because of
this: the three-order session runs (the run of 2026-11-24 was stopped
by the shutdown, its results void) and R CMD check --as-cran. Every
other fix-round-2 run above was completed before the shutdown.

### Fix round 2: finished after the library restore (2026-11-29)

The user library was restored (218 packages reinstalled as CRAN
binaries, drmTMB 0.7.0 back in rellib-r23; verified by a fit, as the
coordinator reports). Then, on this lane:

- roxygenise and install into `wt-aldglobal-lib` (`install-core.txt`:
  DONE); `man/quantile_elf.Rd` now has the "80 to 100" edit.
- On that build (`fr2-tf-ald-fixed3.txt`, `fr2-tf-fq3.txt`):

      RESULT test-ald-fixed.R pass=296 fail=0 err=0 skip=0 warn=0
      RESULT test-families-quantile.R pass=231 fail=0 err=0 skip=0 warn=0

- Every suite in one session, three orders (`bash
  dev/release/run-sessions.sh aldglobal-fr2-sess 2`, log
  `dev/release/aldglobal-fr2-sess.log`, "ALDGLOBAL-FR2-SESS ran 27 of
  27"):

      SESSION frmtmb forward files=353/353 pass=30052 fail=1 err=0 skip=15 warn=0
      SESSION frmtmb reverse files=353/353 pass=30220 fail=1 err=0 skip=15 warn=0
      SESSION frmtmb preload files=353/353 pass=30326 fail=1 err=0 skip=17 warn=0
      every extension session (8 packages x 3 orders): fail=0 err=0 warn=0
      (coupling 551, eam 1861, latent 700, learn 545, ode 549, sample 4651,
      survival 575, spatial 634 passes in each order)

  218 LEAK lines, 0 untagged. The one failure in each core session is
  test-curve-gratia.R, "the max-deviation simulation is gratia's, on
  gratia's own inputs" (`abs(mine$crit - theirs)` 0.23 against
  3 x mcse 0.01). It fails the same way on base, one file per process,
  with the restored library (`fr2-tf-gratia-base.txt`: pass=12 fail=1;
  the lane `fr2-tf-gratia-lane.txt` the same), and it passed in this
  round's one-file-per-process suite run before the restore: the
  restored gratia is 0.12.1 (packaged 2026-11-23), so the reference the
  test reads has moved. Not this lane's code; for the user.
- R CMD check --as-cran (`bash dev/aldglobal-check.sh frmtmb`, log
  `dev/aldglobal-out/fr2-check-frmtmb.txt`, the test output
  `fr2-check-testthat.Rout.fail.txt`, check tree deleted): `Status: 1
  ERROR, 1 NOTE`. The NOTE is the expected V8 one. The ERROR is the
  tests: `[ FAIL 1 | WARN 0 | SKIP 279 | PASS 26679 ]`, the one failure
  test-curve-gratia.R:64 (0.23 >= 0.01), the gratia reference above,
  which fails on base too. Examples OK, vignettes OK.
