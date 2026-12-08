# Lane aldglobal2: asym_laplace() local maxima and quantile families

Round of 2026-12-05, base 259949fc (frmtmb 0.87.1), worktree
`frmtmb-wt-aldglobal2`, library `wt-aldglobal2-lib`, base build
`rellib-r27`, brms 2.24.0. Brief: `round-briefs/r088-aldglobal2.md`.
Status: DONE, with the user's decisions of 2026-12-05; final runs of
`dev/aldglobal2-final2.sh` (log `dev/aldglobal2-out/final2.txt`) at the
end, before the commit message.

Scripts (tracked): `dev/aldglobal2-common.R` (setup, alternating
maximization, design E), `dev/aldglobal2-qsearch.R` and
`-proto-run.R` (the prototype search), `dev/aldglobal2-multistart.R`
(the multi-start table through `frm()`), `dev/aldglobal2-ms.sh`,
`dev/aldglobal2-reprofile.R` (item 3), `dev/aldglobal2-install.sh`,
`dev/aldglobal2-roxy.R`. Logs in `dev/aldglobal2-out/` (gitignored).

## Item 1 (backlog 5900): `quantile ~ z` has several local maxima

Verdict: FIXED. A proved global search over the quantile model's two
coefficients, `ald_qmodel_search()` in the new `R/ald-qmodel.R`, for a
quantile model of one term on the logit link with a constant sigma
(kind "qmodel" in `ald_case_one()`).

### The search

With sigma and the location profiled the log-likelihood is
`L = sum w log p_i (1 - p_i) - W log(S(p) / W) - W`, `S(p)` the least
check sum with a quantile per row (one linear program), a minimum of
functions linear in the vector `p`, so concave in `p`. Coordinates:
`qa` and `qb`, the linear predictor at the least and the largest `z`;
row `i` reads `(1 - lam_i) qa + lam_i qb`, `lam_i` in `[0, 1]`.

- A box: the interval bound (one LP: each row's positive residual at
  its least `p`, its negative residual at its least `1 - p`; the log
  term below its tangent plane and below each row's own maximum), first
  order in the width; and the sandwich (one LP per vertex): each `p_i`
  above a concave minorant and below a convex majorant of `plogis` on
  the row's interval, so the least sum at those weights is concave in
  `(qa, qb)` and least at a vertex, and the tangent plane less `W log`
  of it is convex, so largest at a vertex. Second order: on design E
  seed 1 the sandwich's excess over the box's maximum (9 x 9 grid) was
  0.06, 0.39, 2.1, 12, 82 at widths 0.1, 0.25, 0.5, 1, 2, against 5.2,
  13, 27, 56, 124 for the interval bound (`dev/aldglobal2-gapdiag.R`,
  `gapdiag.txt`, centre (0, 0.1); the other four centres alike).
- The plane is unbounded, and the profile tends to finite limits
  along whole families of directions (the reason the earlier lane
  stopped). Beyond a box of half-width 3, regions are a base polygon
  moved along a cone of one or two directions, bounded by one LP each:
  along a direction a row's linear predictor moves at rate `delta_i`;
  `plogis(e - c) >= exp(-c) plogis(e)` makes `p_i` fall no faster than
  `exp(-delta_i^- t)`, so keeping only the terms whose rates are at
  most `theta` gives `S >= exp(-theta t) LP(base)`; the log term of a
  row is at most its linear predictor (or minus it) where that only
  falls (rises), and `theta` is the rate those bounds fall at, so the
  bound does not rise along the cone. Four strips off the box's sides;
  toward `p = 0` (and 1) on every row, where the profile tends to a
  finite limit along the diagonal, diagonal strips (split only at their
  base) and two tails beside them; two sectors where the quantile turns
  into a step in `z` (split by angle, and into a box near the base and
  a farther sector).
- Branch and bound to `tol` = 2e-5 (the fit's own, as the other
  searches); a box that stays open is read at its centre, a centre that
  raises the best point is polished by Nelder-Mead.
- The linear programs: `ald_vertex()` takes `q = 1 - p` apart (far in
  the tails `p` rounds to 1 and the weight on the negative residuals
  was lost: the first prototype reported 600 at `(37.5, 36.7)`) and a
  per-row vertex tolerance `mtol`; the search passes `1e-10 min(p, q)`,
  and turns any remaining violation `v_j` into a proved lower value
  `S (1 - sum v_j / min(p_j, q_j))` (a violation's shortfall is at most
  `w_j v_j |r_j*|` and `|r_j*| <= S / (w_j min(p_j, q_j))`). The
  defaults reproduce the old arithmetic bit for bit (`p - 1` and
  `-(1 - p)` round alike).

### The multi-start table

`bash dev/aldglobal2-ms.sh ms1` (`Rscript dev/aldglobal2-multistart.R
<base|lane> <designs> <seeds>`; logs `ms1-*.txt`). Designs (200 rows):
E the earlier lane's (y ~ x + N(0, 1), quantile ~ z, seed 5000 + s);
Q a quantile that truly moves with z (asymmetric Laplace errors at
quantile plogis(0.5 + 1.5 z), seed 6000 + s); B a binary z (seed 7000 +
s); T t(3) errors and z = exp(N(0, 1)) (seed 8000 + s); W case weights
1 to 3 (seed 9000 + s). Reference: the best of the fit and a 27-start
alternating maximization (quantreg at the quantiles held, BFGS on the
quantile's and sigma's coefficients). "short" is more than 1e-6 below
it.

    base: SUMMARY E n 200: n 40 | short > 1e-6: 17 | short and silent: 0 | max gap 1.885e+00 | global 0 | local-warned 40 | other warnings 0 | fit above multistart by > 1e-6: 1 | elapsed median 0.05 max 0.61 | cpu median 0.04 max 0.61
    lane: SUMMARY E n 200: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 9.135e-11 | global 40 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 5 | elapsed median 1.96 max 2.64 | cpu median 1.97 max 2.62
    base: SUMMARY B n 200: n 20 | short > 1e-6: 6 | short and silent: 0 | max gap 3.710e-01 | global 0 | local-warned 20 | other warnings 0 | fit above multistart by > 1e-6: 2 | elapsed median 0.03 max 0.04 | cpu median 0.02 max 0.04
    base: SUMMARY Q n 200: n 20 | short > 1e-6: 1 | short and silent: 0 | max gap 2.109e-02 | global 0 | local-warned 20 | other warnings 0 | fit above multistart by > 1e-6: 0 | elapsed median 0.05 max 0.33 | cpu median 0.04 max 0.35
    base: SUMMARY T n 200: n 20 | short > 1e-6: 5 | short and silent: 0 | max gap 7.710e-02 | global 0 | local-warned 20 | other warnings 0 | fit above multistart by > 1e-6: 2 | elapsed median 0.04 max 0.06 | cpu median 0.04 max 0.07
    base: SUMMARY W n 200: n 20 | short > 1e-6: 5 | short and silent: 0 | max gap 4.767e+00 | global 0 | local-warned 20 | other warnings 0 | fit above multistart by > 1e-6: 0 | elapsed median 0.04 max 0.06 | cpu median 0.04 max 0.07
    lane: SUMMARY B n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 1.404e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 4 | elapsed median 0.91 max 1.17 | cpu median 0.89 max 1.15
    lane: SUMMARY Q n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 9.015e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 0 | elapsed median 2.95 max 4.69 | cpu median 2.94 max 4.66
    lane: SUMMARY T n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 4.763e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 4 | elapsed median 1.82 max 4.06 | cpu median 1.77 max 3.31
    lane: SUMMARY W n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 3.979e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 1 | elapsed median 2.19 max 3.13 | cpu median 2.07 max 2.49

| design | before: short / n (max) | after: short / n (max) | after: proved global |
|---|---|---|---|
| E | 17 / 40 (1.885) | 0 / 40 (9.1e-11) | 40 |
| Q | 1 / 20 (0.021) | 0 / 20 (9.0e-11) | 20 |
| B | 6 / 20 (0.371) | 0 / 20 (1.4e-11) | 20 |
| T | 5 / 20 (0.077) | 0 / 20 (4.8e-11) | 20 |
| W | 5 / 20 (4.767) | 0 / 20 (4.0e-11) | 20 |

Before, every fit was code 1 and warned `frmtmb_ald_local`; after, every
fit is code 0 with only `frmtmb_ald_no_se`. The search is above the
multi-start in 14 fits (E 5, B 4, T 4, W 1): the multi-start is not a
complete reference. "One maximum" (Q) is not a guarantee: base was
short on 1 of 20 there. Linear programs per search (from the logs):
E 2,486 to 4,414, Q 2,607 to 8,543, B 1,494 to 2,115, T 2,015 to
5,205, W 2,565 to 3,830.

The prototype (`dev/aldglobal2-qsearch.R`, run outside `frm()` by
`dev/aldglobal2-proto-run.R`, logs `p40-a.txt`, `p40-b.txt`) proved all
40 E fits and matched the multi-start to 3.9e-6 (its best point was a
box centre, within the search's tolerance); the package code adds the
local run's restart, which lands on the maximum (gaps above 1e-10).

### Every rounding

`Rscript dev/aldglobal2-ulps.R lane "c(18, 2, 22)"` (`ulps-lane.txt`;
y * (1 + 2e-15 k), k = 0 to 20, on the three E seeds the search moved
most or least):

    E 18 n 200: proved global 21 of 21 | logLik range 8.185e-12 (min -296.29999829)
    E 2 n 200: proved global 21 of 21 | logLik range 7.958e-12 (min -287.11711198)
    E 22 n 200: proved global 21 of 21 | logLik range 7.901e-12 (min -287.60917057)

### What it costs

Final build, `bash dev/aldglobal2-run4.sh` (`Rscript
dev/aldglobal2-cost.R lane E <n> <seeds> <reps>`, logs
`cost2-lane-E*.txt`; the 1000- and 200-row runs beside the 5000-row
one, so each read a loaded machine; elapsed seconds, the minimum of the
repetitions):

    E n 200 seed 1: elapsed min 1.61 cpu min 1.58 evals 2872 global TRUE
    E n 200 seed 2: elapsed min 1.93 cpu min 1.98 evals 3479 global TRUE
    E n 200 seed 3: elapsed min 2.17 cpu min 2.12 evals 3557 global TRUE
    E n 200 seed 4: elapsed min 2.47 cpu min 2.43 evals 4414 global TRUE
    E n 200 seed 5: elapsed min 1.82 cpu min 1.78 evals 3169 global TRUE
    E n 1000 seed 1: elapsed min 6.59 cpu min 6.43 evals 3804 global TRUE
    E n 1000 seed 2: elapsed min 7.11 cpu min 7.00 evals 4274 global TRUE
    E n 1000 seed 3: elapsed min 7.86 cpu min 7.69 evals 4508 global TRUE
    E n 5000 seed 1: elapsed min 44.49 cpu min 43.75 evals 4758 global TRUE
    E n 5000 seed 2: elapsed min 50.92 cpu min 49.83 evals 5419 global TRUE

Before (base, `ms1-base-E.txt`): 0.03 to 0.61 s at 200 rows. The number
of linear programs does not grow with the rows; each one is O(n) R
vector work (about 9 ms at 5000 rows). Rprof of the search alone at
1000 rows (`dev/aldglobal2-qmprof.R 1000 1`): `ald_vertex()` 58 percent
of the total, `plogis` 15. Three changes to the search's own overhead
(`log p (1 - p)` from one `exp`, no `ifelse()`, the bounds kept in a
vector) cut its time at 1000 rows from 7.5 and 9.1 s to 4.6 and 5.2 s
(`dev/aldglobal2-qmtime.R 1000 1:2` against `cost-lane-E1000.txt`).
The work cap is the scale search's (`ald_scale_work_limit()`, 5e7
linear programs times rows: 10,000 at 5000 rows); a search that does
not settle within it stays local and says "reached its work cap". A
cap of a quarter of that was tried first: at 5000 rows it stopped the
search after 2,510 linear programs and 28 s, local
(`time-lane-E-5000.txt`), so it cost the time and gave no proof.
Filed MEDIUM.

## Item 3 (backlog 6508): the random-effect refusal leaves models open

Verdict: NARROWED where a proof holds; the rest recorded with why not.

The refusal's proof (`check_ald_laplace()`): with mu linear in the
effects on the identity link and every row exact, the data add no
curvature, the inner Hessian is the effects' prior alone, and the
Laplace approximation is `max_b (l(b) - b' Sigma^-1 b / 2)` plus a
constant, which never falls as a free scale of `Sigma` grows.

- An exact `gp()`: its field is `sdgp L(lscale) z` with `z` standard
  normal (`gp_field()`, `R/covstruct.R`; the nugget is inside `L`, so
  `sdgp` scales all of it), so the approximation is
  `max_z (l(sdgp L z) - z'z / 2)`, nondecreasing in `sdgp`. Added to
  `ald_scaled_covstructs`.
- `rr()`: its coefficients are `Lambda f`, `f` standard normal, and
  every loading is a free parameter (`rr_loadings()`), so scaling all
  loadings by `c` is in the parameter space and the approximation is
  nondecreasing in `c`. Added.
- `me()`: the latent values are inner parameters with a gaussian
  density (`normal(meanme, sdme)` and the measurement
  `normal(x; Xn, sdx)`); where only this mu reads them, each through a
  single latent term (a fixed slope, also times data), the data add no
  curvature in them either and the inner Hessian stays the priors'
  constant. Now refused there (`ald_laplace_blocks()`); a product of two
  latent values, or a latent value read by sigma or another response,
  stays open. (`me()` inside a group-level term is refused by name
  already, `R/me.R`.)

Profiles (`Rscript dev/aldglobal2-reprofile.R base`, log
`reprofile2-base.txt`; seed 20261205, 80 rows, 20 groups of 4; the
fit's other outer parameters held, the block's scale moved by e^0, e^1,
e^2, e^4, e^8; where TMB's value fell, the joint negative
log-likelihood at TMB's inner mode is compared with the best mode
carried from the step before, scaled by `c_prev / c`, the point the
proof uses; the inner Hessian is the prior's constant, so the
objective differs by that joint's difference):

    gp scale +0..+8: TMB -objective -84.022 -69.899 -164.431 -1559.400 -98394.869
                     at the better mode -84.022 -69.899 -67.404 -67.020 -67.013
                     (TMB's mode short by 97.027, 1492.379, 98327.855 at +2, +4, +8)
    gp: TMB's value never falls FALSE | the carried value never falls TRUE
    rr scale +0..+8: TMB -objective -118.092 -114.361 -114.705 -113.671 -113.911
                     at the better mode -118.092 -114.361 -113.833 -113.671 -113.670
    rr: TMB's value never falls FALSE | the carried value never falls TRUE
    me (1 | g) beside me(xo, sx): -222.871 -222.596 -222.559 -222.553 -222.553, never falls TRUE

So the fall the earlier lane saw for the exact `gp()` is TMB's inner
search missing the mode (by 97 at 7.4 times the fit's sdgp), as it
guessed, and the approximation itself rises. On base all three fit with
code 1 and both convergence warnings (gp also `frmtmb_gp_laplace`).

Left open, with the earlier lane's measurements (`dev/alapse-findings.md`,
"5449"): another link (`rho'(u) f''(eta)` curves mu in b; its profile
went non-finite), censored rows (a tail probability is log-concave, so
`-1/2 log |I + Sigma C|` falls; profile -98.461 to -138.404), a random
effect in sigma (smooth there, and it couples with mu's effects; profile
-131.4 to -133.7), a Student-t block (curvature depends on its mode;
fell by 10.4), another package's block (no density known). Those have
curvature, so a maximum can exist, and a refusal would not be a proof.

Compat rows (`R/compat.R`): the loop over `ald_scaled_covstructs` adds
`gp x asym_laplace` and `rr x asym_laplace` ("conditional", the
refusal note); the note's me() clause changed ("no me() value read
anywhere but through a fixed slope of that mu"); the `gp_pred() x
asym_laplace` row now says an exact gp() is refused too.

## Item 2 (backlogs 5912 and 5939): the scale search's cost, its spike

5912, verdict: NOT FIXED; measured, needs the user (below).

`Rscript dev/aldglobal2-scaleprof.R base 5000 D` (Rprof of one
`bf(y ~ x, sigma ~ z)` fit, seed 4001): 6.11 s, 2,266 linear programs;
the profile's self time is in `ald_vertex()` and its vector work
(`which`, `%*%`, `order`), the linear programs' O(n) steps at 2.7 ms
each here. A partial sort of the line search's crossings (only the
rows up to the pivot, same pivot bit for bit) was tried
(`dev/aldglobal2-cost.R`, `cost-*-D*.txt`, base and lane in parallel):
the same estimates to the last digit and the same 2,266 / 2,208 linear
programs, but no faster (5000 rows 6.76 and 6.90 s against base 6.20
and 6.44; 1000 rows 0.93 to 1.25 against 0.80 to 1.11), so it was
taken out. The time is the number of linear programs times their O(n)
R vector work; the package has no compiled code to move it to. The
backlog's two routes (an exact close of the optimal basis's cell, a
replicate proof warm from the original fit's bracket) each need a new
proof, not a tuning, and are larger than this item's size.

5939, verdict: needs the user; recommendation: close as a decision.
The search's highest point on heavyE seed 3 puts sigma near 3e-17 on
two basis rows, below the rounding of their residuals: it is a real
point in exact arithmetic (the likelihood's supremum is approached by a
spike) that no fit in doubles can represent. The fit stays at its
proved local maximum with code 1 and says so in the words "where sigma
is below the rounding of the residuals on some rows (a spike that
floating-point arithmetic cannot reach)". That is the right report: a
code 0 would claim a maximum the fit is not at, and a refusal would
refuse a model whose fit is a valid local maximum. Recommendation:
close 5939 as working as intended.

## Item 5 (backlogs 6791 and 6796)

### 6791: quantile_elf() in the per-family lists. Verdict: FIXED.

`quantile_elf` added on its own line to `predictor_unit_families`
(`R/autoscale.R`, slopes2's file) and to the response-scale families of
the gp() start (`R/gp-start.R`, gpjoint's file). Its density reads
`(y - mu) / sigma` (`elf_lpdf()`), a location-scale family like the
others there.

`Rscript dev/aldglobal2-elfunits.R <base|lane> 1:20` (logs
`elfunits-*.txt`): y ~ x + (1 | g), 20 groups of 5, quantile 0.5 and
0.9, smoothing 1, y in units 1, 1e3 and 1e-3 (seed 20261205 + s); the
logLik of a fit on `y k` plus `n log k` against the best of the three:

    base: SUMMARY units 1: n 40 | short > 1e-4: 0 | max short 6.700e-06 | code != 0: 0 | warned 0
    base: SUMMARY units 1000: n 40 | short > 1e-4: 2 | max short 6.697e-04 | code != 0: 0 | warned 16
    base: SUMMARY units 0.001: n 40 | short > 1e-4: 0 | max short 6.698e-06 | code != 0: 0 | warned 0
    lane: SUMMARY units 1: n 40 | short > 1e-4: 0 | max short 5.018e-09 | code != 0: 0 | warned 0
    lane: SUMMARY units 1000: n 40 | short > 1e-4: 0 | max short 1.787e-08 | code != 0: 0 | warned 0
    lane: SUMMARY units 0.001: n 40 | short > 1e-4: 0 | max short 8.293e-09 | code != 0: 0 | warned 0

The 16 warnings at 1e3 on base are the standard-error check's
"(Intercept): the likelihood is flat along it" and "(at 1071, toward
+Inf)" (`dev/aldglobal2-elfwarn.R base`), read on the intercept's
absolute scale.

The gp() start (`Rscript dev/aldglobal2-elfgp.R <base|lane>`, logs
`elfgp-*.txt`; y ~ x + gp(z), 60 rows, quantile 0.5, smoothing 1,
seeds 20261206 to 20261211): five fits the same logLik to 1e-6; seed 3
stopped on a tooth on base (-41.643275, code 1,
`frmtmb_laplace_sawtooth`) and reaches -41.443486, code 0, no warning,
on the lane. Times alike (2.1 to 3.7 s; seed 2 139 s on base and 171 s
on the lane, both in TMB's inner search on that data).

### 6796: `optCtrl = list(rel.tol = 1e-14)` does not move a stop. Verdict: CLOSED, not a frmtmb defect.

`Rscript dev/aldglobal2-reltol.R base` (`reltol-base.txt`; the earlier
lane's parametric case, `mgcv::gamSim(1)` seed 2, 400 rows, quantile
and sigma held, smoothing 0.5 and 2): the option reaches nlminb. At
every quantile the run with `rel.tol = 1e-14` stops at the same
iterate (same iterations and evaluations, identical estimates) but
with nlminb's message "singular convergence (7)" in place of "relative
convergence (4)", so the code goes from 0 to 1 and frm() warns
`frmtmb_conv_code`. nlminb's own `sing.tol` defaults to `rel.tol`, and
from that iterate its model predicts no reduction it can resolve; the
stop is nlminb's, and the option plumbing is right. The score left
(3.2e-4 at quantile 0.1, smoothing 0.5) is worth about 5e-9 of
log-likelihood (the earlier lane's comparison with qgam), far below
the fit's own tolerance.

## Item 4 (backlog 5929): the sawtooth check's misses. Verdict: first SCOPED (plan below); DONE after the user's decision, see the end.

The misses are fits whose Laplace objective has a higher local maximum
the scan does not read. The earlier lane showed that the
approximation's highest point is not the integrated likelihood's
either (0.74 log sd apart at smoothing 0.1), so no search of the
approximation fixes the estimate. A plan:

1. For one grouping factor, integrate by adaptive Gauss-Hermite
   quadrature, which frm() has (`quadrature = TRUE`). The fix would be
   to read the integrated likelihood at the scan's points with
   quadrature (the scan already reads the objective along each sd): a
   scan point where the quadrature likelihood is higher than at the
   fit is a proof that the fit is not the integrated maximum, which the
   Laplace scan cannot give. Size M for the check alone.
2. To fix the estimate, not just warn, a fit with a group-level term at
   a smoothing below 1 would have to use quadrature; under the rule of
   no special-case defaults that is a user decision (the advice already
   names `quadrature = TRUE` and `smoothing = 1`).
3. Several grouping factors or crossed terms have no quadrature route;
   they keep the Laplace scan.

Not started: items 1 to 3 took the lane's time, and step 2 needs the
user.

## Tests and runs

New and changed test blocks:

- `tests/testthat/test-ald-fixed.R`: "a quantile model is searched for
  the highest maximum" (seed 5018: no warning but the refusal of the
  standard error, code 0, global, logLik not below an independent
  reference, quantreg's exact solution at a quantile per row maximized
  by Nelder-Mead from 15 starts; the absent case seed 5001, where the
  first maximum is the highest); "a quantile model the search does not
  read is a local maximum" (two terms, a bound on the model, the work
  cap, each with its words); "a scale model with two terms ..." keeps
  the old block's second half; the two-response absent case now uses
  `quantile ~ z + x`.
- `tests/testthat/test-ald-laplace.R`: "an exact gp(), rr() and a me()
  value in a fixed slope are refused" with the absent cases (gaussian,
  a prior on sdgp); the open list gains a me() value read by sigma and
  a product of two me() values, and loses the exact gp().
- `tests/testthat/test-families-quantile.R`: "a fit does not depend on
  the units of the response" (y and y x 1e3, seed 20261208, relative
  logLik difference at most 1e-7, no warning).

Seen failing on rellib-r27 (`bash dev/aldglobal2-key.sh key2`,
`dev/release/aldglobal2-key2-base.log`):

    RESULT test-ald-fixed.R pass=299 fail=9 err=0 skip=0 warn=0
    RESULT test-ald-laplace.R pass=63 fail=4 err=0 skip=0 warn=0
    RESULT test-families-quantile.R pass=231 fail=2 err=0 skip=0 warn=0
    RESULT test-compat.R pass=898 fail=0 err=0 skip=0 warn=0

Every failure is behavioral: the quantile model local with code 1 and
`frmtmb_ald_local`, the new words absent, the four refusals not raised
(gp, rr, me, me times data), the fit at y x 1e3 warned and 4.4e-6
apart.

Lane, final build (`dev/release/aldglobal2-key2-lane.log`):

    RESULT test-ald-fixed.R pass=308 fail=0 err=0 skip=0 warn=0
    RESULT test-ald-laplace.R pass=71 fail=0 err=0 skip=0 warn=0
    RESULT test-families-quantile.R pass=233 fail=0 err=0 skip=0 warn=0
    RESULT test-compat.R pass=898 fail=0 err=0 skip=0 warn=0

And on the build before the last edits (`aldglobal2-key1-lane.log`):
test-bracket-access.R 36, test-message-uniqueness.R 6,
test-no-superassign.R 16, test-compat-extensions.R 2, each fail 0 err 0
warn 0.

The scale search on the final build (the driver's step 0,
`cost3-lane-D1000.txt` against `cost-base-D1000.txt`, design D seeds 1
to 3 at 1000 rows): "STEP0 same par as base: TRUE", every estimate
equal to the last printed digit (`%.17g`).

That driver was stopped after step 0 (see the end); the final runs are
the second driver's, under "Final runs" at the end.

## Files touched

- `R/ald-qmodel.R` (new): `ald_qmodel_dir()`, `ald_qm_*()` helpers,
  `ald_qmodel_search()`.
- `R/ald-fixed.R`: `ald_vertex()`, `ald_vertex_ties()`,
  `ald_vertex_try()` take `q` and `mtol` and return `s` (defaults keep
  the old arithmetic: the scale search's estimates and linear-program
  counts are identical to the last digit, `cost-*-D*.txt`);
  `ald_case_one()` kind "qmodel" and its local reasons;
  `ald_case_value()`, `ald_case_search()`, `ald_polish()`'s messages;
  `ald_global_case()` doc; `ald_local_message()` words.
- `R/ald-laplace.R`: `ald_scaled_covstructs` gains "gp" and "rr" (own
  lines); the me() rule in `ald_laplace_blocks()`; the gp label.
- `R/compat.R` (shared): the `ald_note` me() clause and the
  `gp_pred() x asym_laplace` text (two lines).
- `R/families.R` (shared): the quantile regression paragraph of
  `?frmtmb-families`; `man/frmtmb-families.Rd` (roxygen).
- `R/autoscale.R` (slopes2's): `"quantile_elf"` on its own line in
  `predictor_unit_families` (and the comma after
  `"gen_extreme_value"`).
- `R/gp-start.R` (gpjoint's): `"quantile_elf"` on its own line in the
  response-scale family list (and the comma after `"beta"`).
- `R/families-quantile.R`: `elf_quad_route()`, `elf_quad_attempt()`,
  the `?quantile_elf` group-level section; `man/quantile_elf.Rd`.
- `R/fit.R` (shared): the default route in `frm()`, the fallback, the
  `frmtmb_quad_refused` class on 10 refusals, the `mm()` refusal in
  `quad_check_blocks()`. `R/quadrature-nested.R` (16 refusals),
  `R/ps.R` (1), `R/structure.R` (the quadrature structure gate): the
  class.
- `R/bootstrap.R`: the "Time" section of `?frm_bootstrap`;
  `man/frm_bootstrap.Rd`.
- `tests/testthat/test-conditions-census.R`: three exemptions for
  `elf_quad_attempt()`.
- `NEWS.md`, `dev/test-backlog.md` (six CLOSED lines; a new
  subsection with four items), the three test files above,
  `dev/aldglobal2-*`.

Compat rows changed: `gp x asym_laplace` and `rr x asym_laplace` (new,
by the loop), the `ald_note` of every `<structure> x asym_laplace` row
(me() clause), `gp_pred() x asym_laplace`. No brms-suite ledger row
changed.

Provenance grep of the added lines of every shipped file (`R/`, `man/`,
`tests/`, `NEWS.md`, `R/ald-qmodel.R` whole) for `dev/`, `aldglobal`,
`lane`, `round`, `rellib`, `backlog` and the seven item numbers: the
only hits are the words "plane" and "rounding".

## Bump and floors

Minor: behavior changes marked BREAKING (quantile-model fits move to a
higher maximum and get code 0; three model classes newly refused). No
new dependency, no floor change.

## What this lane did not do, and what needs the user

- 5912 (the scale search's cost): not fixed. Needs the user: accept the
  cost (the search is a proof; the work cap bounds it), or ask for a
  faster linear program (compiled code, which the package has none of).
  Recommendation: accept, and keep the item open for a faster LP.
- 5939 (the scale search's unreachable spike): recommendation, close as
  a decision; the warning says what is true (above).
- 5929 (the sawtooth's misses): scoped as L, with a plan (above); not
  started. Step 2 of the plan needs the user.
- A quantile model with a scale model, more terms or another link stays
  local; the quantile model's search is slow at large n (filed).
- One judgment for the reviewer: the quantile-model search costs 1.6 to
  2.5 s at 200 rows and about 45 to 51 s at 5000 (against 0.05 s), in
  every fit and refit with such a model (a bootstrap replicate too).

## After the user's decisions of 2026-12-05

The final driver of the first hand-back (`dev/aldglobal2-final.sh`) was
stopped by me at the coordinator's request after its step 0 (the scale
search on the final build equals base to the last digit, kept above);
its later steps would have validated code that the work below changes.

### Item 1, profiled (user: keep the search as the default, profile it)

`Rscript dev/aldglobal2-qmprof.R <n> 1` (Rprof of the search alone,
design E seed 1, logs `qmprof-1000.txt`, `qmprof-5000.txt`):

    1000 rows: 4.67 s, 3,802 linear programs (1.2 ms each); ald_vertex() 55 percent of the total, plogis 13, solve 12
    5000 rows: 26.82 s, 4,758 linear programs (5.6 ms each); ald_vertex() 53 percent, plogis 22, pmax 10, order 7

Within `ald_vertex()` the time is O(n) vector work per pivot
(residuals, the subgradient sum, the crossing rows and their order);
its three small `solve()` calls in `tryCatch()` are about 15 percent at
1000 rows and 3 at 5000, and replacing them by one inverse would change
the scale search's rounding, so it was left. Three changes to the
search's own bounds (it proves the same thing):

- A box no wider than 1 in the linear predictor skips the interval
  bound (one linear program) and keeps its parent's bound, which holds
  on it: on 200 rows the interval bound closed 15 of the 509 boxes the
  sandwich closed (`dev/aldglobal2-boxdiag.R 4`).
- The sandwich reads the vertex with the highest tangent plane first,
  so a box that stays open shows it in one linear program.
- Fewer `plogis()` calls in the minorants.

`Rscript dev/aldglobal2-qmtime.R <n> <seeds>` (the search alone, before
`qmprof-*` and `qmtime` logs of the build before, after
`qmtime-B-*.txt`):

| rows, seed | before: s, LPs | after: s, LPs |
|---|---|---|
| 1000, 1 | 4.67, 3,802 | 3.98, 3,249 |
| 1000, 2 | 5.22, 4,274 | 4.62, 3,723 |
| 1000, 3 | (4,508 in `cost2`) | 4.45, 3,673 |
| 5000, 1 | 26.82, 4,758 | 22.97, 3,970 |

The same proved maxima (value -1494.4846689632, -1520.4804786553,
-1487.7287677666, -7346.2804605003). The times inside `frm()` on the
final build are in the final driver's step 1 and in "What it costs".

### 5912 (user: accepted unless a cheap win applies there too)

The profile's answer: the scale search spends its time in the same
place, `ald_vertex()`'s O(n) vector work per pivot (Rprof at 5000 rows,
`scaleprof-base-D-5000.txt`: `ald_vertex` 75 percent of the total,
`which` 22, `%*%` 9, `order` 8). The three wins above are in the
quantile model's own bounds and do not reach it; the partial sort
(above) did not help it. No change; the item stays open as the record
of where its time goes.

### 5939: CLOSED as a decision (user 2026-12-05)

The backlog line: "decision, user 2026-12-05: the warning is accurate;
a spike at sigma 3e-17 is not a usable estimate".

### 5929 (user: do it this round, with step 2 of the plan)

`elf_quad_route()` (`R/families-quantile.R`), read in `frm()` (one
hunk in `R/fit.R`): when the call does not set `quadrature` and a
quantile_elf() response's group-level terms are what the quadrature
rule integrates (scalar terms of one grouping factor, or two nested;
no `mi()`, `me()`, `trunc()`, smooth, residual correlation term,
structured family, REML, profiling, importance sampling or unfitted
objective), the fit uses `quadrature = TRUE`. Otherwise, and with
`quadrature = FALSE`, the Laplace fit and its sawtooth scan stay.

The two risks first:

1. Accuracy and cost at small smoothing (the integrand nearly kinked):
   `Rscript dev/aldglobal2-elfquad.R base "c(0.1, 0.5)" 1:2`
   (`elfquad-pilot-a.txt`): 20 fits, every one code 0, no warning,
   0.22 to 1.11 s, the logLik within 2.8e-5 of integrate(). It did not
   bite. The full count below found larger gaps (1.1e-3 at smoothing
   0.1): `Rscript dev/aldglobal2-elfexact.R lane` (`elfexact.txt`)
   shows they are the Gauss-Kronrod rule's, not integrate()'s: one
   range, a split at each row's kink, and a 200001-point trapezoid
   agree to 1e-8:

       g4 q 0.5 seed 7 h 0.10: fit -116.92814959 | integrate -116.92928900 | split at kinks -116.92928900 | trapezoid -116.92928900
       g4 q 0.9 seed 9 h 0.10: fit -133.90708613 | integrate -133.90750066 | split at kinks -133.90750066 | trapezoid -133.90750066
       g10 q 0.5 seed 1 h 0.10: fit -152.80705913 | integrate -152.80705928 | split at kinks -152.80705928 | trapezoid -152.80705928
       g4 q 0.9 seed 7 h 1.00: fit -122.59161012 | integrate -122.59178254 | split at kinks -122.59178254 | trapezoid -122.59178254

   Filed LOW; the Laplace approximation is 3.4 to 10.9 off on the same
   designs.
2. A no-error version of the quadrature checks: `elf_quad_route()`
   mirrors them as one predicate (crossed blocks through
   `quad_check_blocks()` in `tryCatch()`), so the hunk in the shared
   `R/fit.R` is six lines.

The 150 stops and smoothing 1 (`bash dev/aldglobal2-elfrun.sh`,
`Rscript dev/aldglobal2-elfcount3.R <base|lane> "c(0.1, 0.25, 0.5, 1)"`,
logs `elfcount3-*.txt`; the earlier lane's designs and seeds; "short" a
point of either re-optimized profile of the fit's own objective in the
log group sd above the fit by more than 1e-3; "exact" each group's
integral by integrate() at the fit's parameters):

    base: SUMMARY h 0.10: n 50 | quadrature 0 | short 10, silent 2 | warned 8 (sawtooth 8) | max |logLik - exact| 8.70e+00 | median time 0.24 max 0.89
    base: SUMMARY h 0.25: n 50 | quadrature 0 | short 3, silent 1 | warned 2 (sawtooth 2) | max |logLik - exact| 1.09e+01 | median time 0.14 max 0.31
    base: SUMMARY h 0.50: n 50 | quadrature 0 | short 1, silent 0 | warned 1 (sawtooth 1) | max |logLik - exact| 6.40e+00 | median time 0.12 max 0.20
    base: SUMMARY h 1.00: n 50 | quadrature 0 | short 0, silent 0 | warned 0 (sawtooth 0) | max |logLik - exact| 3.36e+00 | median time 0.11 max 0.16
    lane: SUMMARY h 0.10: n 50 | quadrature 50 | short 0, silent 0 | warned 0 (sawtooth 0) | max |logLik - exact| 1.14e-03 | median time 0.47 max 1.12
    lane: SUMMARY h 0.25: n 50 | quadrature 50 | short 0, silent 0 | warned 0 (sawtooth 0) | max |logLik - exact| 1.45e-04 | median time 0.31 max 0.54
    lane: SUMMARY h 0.50: n 50 | quadrature 50 | short 0, silent 0 | warned 0 (sawtooth 0) | max |logLik - exact| 1.65e-05 | median time 0.29 max 0.44
    lane: SUMMARY h 1.00: n 50 | quadrature 50 | short 0, silent 0 | warned 0 (sawtooth 0) | max |logLik - exact| 1.72e-04 | median time 0.28 max 0.36

Base reproduces the earlier lane's record (short 10, 3, 1, 0; silent 2,
1, 0, 0). On the grid where nothing is short (smoothing 1) the lane
adds no warning; its values change, as they must: the fit is now the
integrated likelihood's maximum, not the approximation's. Where the
route does not apply it is not taken and nothing warns; the values
move only by 6791's start in the response's units (the final driver's
step 3, below). Roundings: step 2. OpenBLAS: step 7 adds
`test-families-quantile.R` and `test-quad-anchor.R`.

Tests: `test-families-quantile.R` "a group-level term is integrated by
quadrature" (the tooth data: route taken, code 0, no warning, logLik
within 1e-6 relative of the per-group integrate(); absent cases
`quadrature = FALSE` and crossed terms keep the Laplace route); the
sawtooth and Laplace-maximum blocks now pass `quadrature = FALSE`, the
behavior they pin. On the lane build: `test-families-quantile.R`
pass=239 fail=0 err=0 skip=0 warn=0, `test-ald-fixed.R` pass=308 fail=0
err=0 skip=0 warn=0 (`dev/release/aldglobal2-pre.log`).

Docs: `?quantile_elf` "Group-level terms" and the smoothing steps;
NEWS (BREAKING).

### Cost of the quantile model's search inside frm(), final code

`Rscript dev/aldglobal2-cost.R lane E <n> <seeds> <reps>` (logs
`cost4-lane-E*.txt`; the 1000- and 5000-row runs side by side):

    E n 200 seed 1: elapsed min 1.54 cpu min 1.51 evals 2439
    E n 200 seed 2: elapsed min 1.74 cpu min 1.71 evals 2897
    E n 200 seed 3: elapsed min 1.84 cpu min 1.83 evals 3002
    E n 200 seed 4: elapsed min 2.02 cpu min 2.00 evals 3830
    E n 200 seed 5: elapsed min 1.61 cpu min 1.56 evals 2713
    E n 1000 seed 1: elapsed min 5.58 cpu min 5.47 evals 3251
    E n 1000 seed 2: elapsed min 6.63 cpu min 6.49 evals 3723
    E n 1000 seed 3: elapsed min 6.95 cpu min 6.83 evals 3748
    E n 5000 seed 1: elapsed min 38.34 cpu min 37.72 evals 3970
    E n 5000 seed 2: elapsed min 45.14 cpu min 44.32 evals 4539

Every fit global, the same logLik as before the changes to the last
printed digit (`cost2-lane-E*.txt`). Before the changes: 1.61 to 2.47 s,
6.59 to 7.86 s and 44.49 to 50.92 s (2,872 to 5,419 linear programs).
`?asym_laplace` and NEWS state the new times.

Files touched since the first hand-back: `R/ald-qmodel.R` (box bound,
vertex order, minorants), `R/families-quantile.R`
(`elf_quad_route()`, help), `R/fit.R` (six lines in `frm()`, shared),
`R/families.R` (the times), `man/quantile_elf.Rd`,
`man/frmtmb-families.Rd`, `NEWS.md`, `dev/test-backlog.md` (5939 and
5929 CLOSED lines, the cost item's numbers, a new LOW item),
`tests/testthat/test-families-quantile.R`.

## Final runs (`dev/aldglobal2-final2.sh`, log `final2.txt`)

Final build (all changes, installed in `wt-aldglobal2-lib`); 2026-12-05
19:47 to 2026-12-06 08:31.

Step 1, the multi-start table on the final build (`ms2-lane-*.txt`;
base is `ms1-base-*.txt` above):

    SUMMARY E n 200: n 40 | short > 1e-6: 0 | short and silent: 0 | max gap 9.135e-11 | global 40 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 5 | elapsed median 1.83 max 2.45 | cpu median 1.73 max 2.21
    SUMMARY B n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 1.404e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 4 | elapsed median 0.77 max 1.14 | cpu median 0.75 max 1.14
    SUMMARY Q n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 9.015e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 0 | elapsed median 2.64 max 4.21 | cpu median 2.56 max 3.82
    SUMMARY T n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 4.763e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 4 | elapsed median 1.41 max 2.75 | cpu median 1.34 max 2.70
    SUMMARY W n 200: n 20 | short > 1e-6: 0 | short and silent: 0 | max gap 3.979e-11 | global 20 | local-warned 0 | other warnings 0 | fit above multistart by > 1e-6: 1 | elapsed median 1.77 max 2.11 | cpu median 1.72 max 1.99

Step 2, roundings (`ulps2-lane.txt`, `elfulps-lane.txt`):

    E 18 n 200: proved global 21 of 21 | logLik range 8.185e-12 (min -296.29999829)
    E 2 n 200: proved global 21 of 21 | logLik range 7.958e-12 (min -287.11711198)
    E 22 n 200: proved global 21 of 21 | logLik range 7.901e-12 (min -287.60917057)
    seed 20261123 groups of 4 q 0.9 smoothing 0.10: quadrature 21 of 21 | code 0 and silent 21 of 21 | logLik range 3.183e-12 | log sd range 1.898e-11
    seed 20261123 groups of 4 q 0.9 smoothing 0.25: quadrature 21 of 21 | code 0 and silent 21 of 21 | logLik range 3.439e-12 | log sd range 5.276e-14
    seed 20261114 groups of 2 q 0.5 smoothing 0.10: quadrature 21 of 21 | code 0 and silent 21 of 21 | logLik range 3.155e-12 | log sd range 1.748e-11
    seed 20261114 groups of 2 q 0.5 smoothing 0.25: quadrature 21 of 21 | code 0 and silent 21 of 21 | logLik range 3.268e-12 | log sd range 1.937e-12

Step 3, quantile_elf() fits the route does not take
(`elfsame-*.txt`; g4 design, seeds 20261114 to 20261118, smoothing
0.25 and 1; fixed effects only, `(1 | g) + (1 | hh)` crossed, and
`(1 | g)` with `quadrature = FALSE`): 30 of 30 fits on each build take
the Laplace route with code 0 and no warning. The driver's line "STEP3
same lines: FALSE" is the logLik moving by -3.2e-9 to +5.5e-9 (relative
at most 4.4e-11; fixed 5.5e-9, crossed 2.7e-9, Laplace 2.8e-9): 6791's
start of sigma in the response's units changes the optimizer's path in
every quantile_elf() fit; the stops are the same maximum to the
optimizer's tolerance.

Step 4, the key files (`aldglobal2-key3-*.log`):

    lane: test-ald-fixed.R pass=308 fail=0 err=0 skip=0 warn=0
    lane: test-ald-laplace.R pass=71 fail=0 err=0 skip=0 warn=0
    lane: test-families-quantile.R pass=239 fail=0 err=0 skip=0 warn=0
    lane: test-compat.R pass=898 fail=0 err=0 skip=0 warn=0
    base: test-ald-fixed.R pass=299 fail=9 err=0 skip=0 warn=0
    base: test-ald-laplace.R pass=63 fail=4 err=0 skip=0 warn=0
    base: test-families-quantile.R pass=233 fail=6 err=0 skip=0 warn=0
    base: test-compat.R pass=898 fail=0 err=0 skip=0 warn=0

(base fails the new blocks: the quantile model, the four refusals, the
units test and the quadrature route test.)

Step 5, every test file, one per process, gated tier on
(`dev/release/aldglobal2-all.log`, "ALDGLOBAL2-ALL ran 579 of 579";
every per-file log names `wt-aldglobal2-lib`), summed from its RESULT
lines:

    frmtmb files=376 pass=33130 fail=1 err=0 skip=15 warn=0
    frmtmb.coupling files=11 pass=551 fail=0 err=0 skip=5 warn=0
    frmtmb.eam files=34 pass=1865 fail=0 err=0 skip=3 warn=0
    frmtmb.latent files=14 pass=704 fail=0 err=0 skip=2 warn=0
    frmtmb.learn files=16 pass=545 fail=0 err=0 skip=2 warn=0
    frmtmb.ode files=11 pass=549 fail=0 err=0 skip=1 warn=0
    frmtmb.sample files=93 pass=4777 fail=0 err=0 skip=1 warn=0
    frmtmb.spatial files=8 pass=634 fail=0 err=0 skip=0 warn=0
    frmtmb.survival files=16 pass=833 fail=0 err=0 skip=0 warn=0

The one failure is `test-codemeta.R` ("codemeta.json carries the
version of DESCRIPTION": 0.87.0 against 0.87.1), pre-existing at the
base and not this lane's.

Step 6, every suite in one session, three orders
(`dev/release/aldglobal2-sess.log`, "ran 27 of 27"):

    SESSION frmtmb forward files=376/376 pass=33130 fail=1 err=0 skip=15 warn=0
    SESSION frmtmb reverse files=376/376 pass=33304 fail=1 err=0 skip=15 warn=0
    SESSION frmtmb preload files=376/376 pass=33414 fail=1 err=0 skip=17 warn=0
    every extension session (8 packages x 3 orders): fail=0 err=0 warn=0
    (coupling 551, eam 1865, latent 704, learn 545, ode 549, sample 4777,
    survival 833, spatial 634 passes in each order)

The one failure in each core session is `test-codemeta.R` again. 224
LEAK lines, 0 untagged.

Step 7, OpenBLAS with LAPACK (`ob*.txt`; `dev/ciharden-out/` deleted):

    0.3.26: test-ald-fixed.R pass=306 | test-ald-laplace.R pass=71 | test-families-quantile.R pass=239 | test-quad-anchor.R pass=62; each fail 0 err 0 skip 0 warn 0
    0.3.32: the same counts, each fail 0 err 0 skip 0 warn 0

(306 against 308 on reference BLAS: the two conditional words
assertions of the kink test, as at 0.85.0.)

Step 8, R CMD check --as-cran on core (`check-frmtmb.txt`; check tree
deleted): tests "[58m]", examples OK, vignettes "[342s] OK", `Status: 1
NOTE`, the expected "Skipping checking math rendering: package 'V8'
unavailable" on the HTML manual.

The branch-and-bound profile at 5000 rows (design E seed 1, the search
alone): before, Rprof `qmprof-5000.txt`, 26.82 s and 4,758 linear
programs (5.6 ms each; `ald_vertex()` 53 percent, `plogis` 22, `pmax`
10, `order` 7); after, `qmtime-B-5000.txt`, 22.97 s and 3,970 linear
programs (timed, not profiled again). Inside `frm()`: 44.49 and 50.92 s
before, 38.34 and 45.14 s after (seeds 1 and 2, `cost2`, `cost4`).

## Tolerances and thresholds that decide a route

- `tol` = `min(conv_at_max_tol, grad_tol)` = 2e-5, the existing
  searches' own: a region closes when its bound is within `tol` of the
  best point; the fit restarts from the search's point when that is
  more than `tol` higher. Measured: every final fit within 9.1e-11 of
  the multi-start reference or above it (step 1), every rounding
  proved (step 2).
- The work cap, `ald_scale_work_limit()` = 5e7 (shared with the scale
  search; `options(frmtmb.ald_scale_work = )`); the quantile-model
  search counts linear programs times `rows + ald_qm_lp_rows`, with
  `ald_qm_lp_rows` = 500 (a linear program took 0.8 ms at 12 rows and
  33.7 ms at 20,000, about the time of 500 more rows). Past it the fit
  keeps the best point read, stays local and says so. Measured: capped
  searches ended at 90.3 s (12 rows), 86.9 s (200 rows, chisq seed 7)
  and at 20,000 rows 83.6 s (allowance 200, 2,483 linear programs) and
  161.2 s (allowance 500, 2,442 linear programs, in the final driver
  under load: 66 ms a linear program against 34); uncapped searches used 2,674 to 14,444 linear
  programs.
- `ald_qm_half()` = `max(log(2 W), 1 + max(|qa0|, |qb0|))`, the box's
  half-width (replaces the fixed 3): a diagonal strip's excess at the
  box edge, about `2 W exp(-A)`, is then below 1, and the local fit is
  inside. Efficiency only (any value keeps the proof).
- `ald_qm_nomax()`: the "no maximum" stop when every open region above
  the best point reaches the same corner, the best point lies beyond the
  box toward it, and the profile twice as far along the diagonal is not
  lower. Measured: 9 of the 43 skewed fits that search (exp 2, 4, 8;
  lnorm 4 to 7; chisq 1, 5), each with a profile that rises to the
  corner limit (chisq 1 checked against the review's independent
  quantreg profile).
- `parent_ub` in `ald_qm_box_ub()`: a narrow box whose sandwich
  linear program fails falls back to `min(parent_ub, interval())`, not
  the parent's bound alone (a far box never closed). Efficiency only.
- `mtol = 1e-10 min(p, q)` per basic row in the search's linear
  programs: it decides when a vertex is accepted, not what is proved;
  any violation that passes is charged to the bound
  (`S (1 - sum v_j / min(p_j, q_j))`).
- Efficiency only (any value keeps the proof): `ald_qm_narrow` = 1 (the
  interval bound closed 15 of 509
  boxes the sandwich closed), the sandwich skipped past an eta width of
  6 (the minorants are 0 on most rows), a strip's base split above a
  width of 1e-6, a sector split while its angle's cosine is below 1 -
  1e-6, the diagonal test `|abs(g1) - abs(g2)| < 1e-12` on the four
  fixed directions.
- `elf_quad_route()`: no numeric threshold. It asks only whether a
  quantile_elf() response has group-level terms, with no importance
  sampling and no unfitted objective; the quadrature rule's own refusals
  (condition class `frmtmb_quad_refused`, including the nested memory
  guard) decide the fallback, and every other error stops the fit.
- The me() rule of the refusal, and the two family lists of 6791: no
  numeric threshold.

## Fix round 1 (review dev/reviews/2026-12-06-aldglobal2.md, verdict FIX)

Measurements: `dev/aldglobal2-fixrun.sh` (log
`dev/aldglobal2-out/fixrun.txt`), then `dev/aldglobal2-refusetime.R`
(`refusetime-lane.txt`). Final verification: `dev/aldglobal2-final3.sh`
(log `final3.txt`, results in "### Final runs of fix round 1" below).

### HIGH 2, MEDIUM 5: the cause

`Rscript dev/aldglobal2-skewdiag.R <class|E> <seed> <lps> [box]` (the
worktree's search with the open regions printed at the cap):

- E18 at box 1.5 (`skew-E18-b15.txt`): 15,002 linear programs, 102
  regions open, 89 of them diagonal strips whose base had been halved
  down to the corner point (1.5, 1.5), each 63.86 above the best point.
  A diagonal strip was split only at its base; its bound bounds each
  row's log term by its linear predictor, short by about `2 exp(-|eta|)`
  a row at the base, 0.4 a row at eta 1.5, which no halving of the base
  removes.
- lnorm seed 1 (`skew-lnorm1.txt`, box 3): the same, diagonal strips at
  base (-3.3, -3) 12.56 above the best point; the best point read,
  -280.80584961 at (-4.38, -3.13), outside the box, 1.9555 above the
  local fit.
- The corner along the diagonal (`dev/aldglobal2-corner.R lnorm 1
  -4.3786 -3.1259`): the profile falls from -280.806 to its limit
  -283.2206 (t = 16 to 64), and the limit's best over the slope is
  -283.19106 (qa -20 and -60): a true maximum, 2.385 above the corner
  limit, so a strip whose excess is below that closes.

A first fix, moving a diagonal strip's base out as other strips do,
settled E18 and E7 at box 1.5 (3,818 and 8,139 linear programs,
`skew2-*.txt`) but put boxes deep in the corner (eta -9 to -40), which
closed slowly (the narrow-box rule kept their parent's bound where the
sandwich's linear program failed: fixed too, see below). The fix kept:

- The box's half-width is derived from the data: `max(log(2 W), 1 +
  max(|qa0|, |qb0|))` (`ald_qm_half()`), so a diagonal strip's excess
  at the box edge, about `2 W exp(-A)`, is below 1, and the local fit
  is inside. No fixed half-width.
- A diagonal strip still splits at its base only, and an open one is
  read twice as far out as its base, so the best point follows the
  profile toward its limit.
- A narrow box whose sandwich fails falls back to its interval bound
  (it had kept its parent's bound, so a far box never closed).

After (`skew4-*.txt`): lnorm seed 1 proved global in 6,540 linear
programs, 2.0 s, at -280.80584961 (1.9555 above the local fit); E18
proved in 3,641; chi-square seed 1 stops after 4,166 (below).

### MEDIUM 3: no maximum

`ald_qm_nomax()`: when every region still open reaches the same corner
(a diagonal strip or a tail) and the best point lies beyond the box
toward it with the profile not lower twice as far out, the search stops
and the fit says "the likelihood has no maximum: it still rises as the
quantile ... goes to 0 at every value of the quantile model's term".
Chi-square seed 1: stopped after 4,166 linear programs, best point
-402.92043899 at (-30.1, -29.9), 2.779 above the local fit (the review's
independent profile: -402.93518 at intercept -20 and -25).

### HIGH 2: the kept best point, the budget

- A search that does not settle returns the best point it read; the fit
  moves there when it is above the local run's point and stays local.
- The cap counts linear programs times `rows + ald_qm_lp_rows`. At 200
  the first fixrun pass took 449.8 s at chisq seed 7 (125,001 linear
  programs): the open-region list was copied on every push and pop.
  With a preallocated store (doubled when full) and
  `ald_qm_lp_rows` = 500 (measured: 0.8 ms per linear program at 12
  rows, 33.7 ms at 20,000):
  - chisq seed 7, 200 rows: 86.9 s, 71,429 linear programs, local,
    +0.046 over base (base 0.6 s).
  - 12 rows (seed 42): 90.3 s, 97,659 linear programs, local, the same
    logLik as base (base 0.59 s); was 188.8 s at 200.
  - 20,000 rows, at 200: 83.6 s, 2,483 linear programs, local, +0.001
    over base (base 1.25 s). At 500 (`edge3-lane.txt`, final driver): 161.2 s,
    2,442 linear programs, local, logLik -29498.519978835557. The count
    barely moves; the time per linear program doubled with the load.

### The skewed table (`dev/aldglobal2-skewtab.R`, 200 rows, seeds 1 to 8)

Base: every row local or unproved, 0.02 to 0.64 s. Lane:

| errors | result | time | linear programs | higher than base |
|---|---|---|---|---|
| gaussian | 8 global | 1.61 to 2.31 s | 3,109 to 4,215 | s1 +0.156, s4 +0.003, s6 +0.623 |
| exp | s1, 3, 5, 6, 7 stop before the search (as base); s2, 4, 8 no maximum | 1.78 to 2.28 s | 3,824 to 5,668 | none |
| lnorm | s1, 2, 3, 8 global; s4 to 7 no maximum | 1.37 to 3.06 s | 3,789 to 7,570 | s1 +1.9555 |
| t(3) | 8 global | 1.30 to 1.90 s | 2,674 to 3,649 | s5 +1.5e-4, s8 +8.1e-4 |
| gaussian, outliers in z | 8 global | 4.96 to 7.67 s | 9,035 to 14,444 | s6 +0.012, s7 +0.404 |
| chi-square | s2, 3, 4, 6, 8 global; s1, 5 no maximum; s7 capped | 1.50 to 2.86 s; s7 86.9 s | 4,166 to 7,429; s7 71,429 | s3 +0.537, s6 +0.683, s7 +0.046 |

So 43 fits searched: 32 global, 9 no maximum, 1 capped (plus the 5
that stop before the search); 11 higher than base, by 1.5e-4 to 1.96.

The review's default fits (`dflt-*.txt`): lnorm 1 base local 0.8 s,
lane -280.8058496099 global, 6,540 linear programs, 2.8 s; chisq 1 base
local 0.8 s, lane no maximum, 4,166, 2.2 s; zout 1 base local 0.8 s,
lane global, 13,186, 8.0 s.

### Other fixrun numbers

- Design E cost (`cost5-*.txt`, CPU / elapsed on the loaded machine):
  200 rows 1.44 to 1.95 s / 2.36 to 3.61 s (3,271 to 4,781 linear
  programs); 1000 rows 5.31 to 6.37 s / 8.11 to 11.95 s (4,431 to
  5,255); 5000 rows 35.3 and 43.3 s / 67.2 and 79.6 s (5,825 and
  6,629). All global.
- Multi-start (`ms3-*.txt`): E 40 of 40 (largest gap 9.135e-11, 5 above
  the multi-start), B 20 of 20 (1.404e-11), Q 20 of 20 (9.015e-11), T
  20 of 20 (4.763e-11), W 20 of 20 (4.468e-11).
- Roundings (`ulps3-lane.txt`): 21 of 21 proved on each of E18, E2 and
  E22; logLik ranges 7.844e-12, 7.958e-12, 8.072e-12.
- Bootstrap (`boot-*.txt`, design E seed 1): 200 rows x 20 replicates,
  base 0.5 s (0 of 20 global), lane 31.6 and 33.9 s (1.58 to 1.69 s a
  replicate, 20 of 20 global); 1000 rows x 5, base 0.4 s (0 of 5), lane
  26.5 s (5.29 s a replicate, 5 of 5). Stated in NEWS, `?frm_bootstrap`
  (new section "Time") and `?frmtmb-families`.
- Key files before the class change (`key4-driver.txt`): lane
  test-ald-fixed 317, test-ald-laplace 71, test-families-quantile 244,
  test-compat 898, all fail 0; base 303 (14 fail), 63 (4), 238 (6), 898
  (0), the failures being the new behavior.

### HIGH 1: the route

`elf_quad_route()` no longer mirrors the quadrature checks: it asks only
whether a quantile_elf() response has group-level terms (and no
importance sampling or unfitted objective); `elf_quad_attempt()` fits
with `quadrature = TRUE`. On the coordinator's change, it falls back
only on the rule's own refusals: every quadrature refusal now has class
`frmtmb_quad_refused` (10 in R/fit.R including "left N random effects"
and the new `mm()` check in `quad_check_blocks()`, 16 in
R/quadrature-nested.R including the memory guard, R/ps.R, and the
structure gate in R/structure.R); `frm()` then fits by the Laplace
approximation with the checks `quadrature = FALSE` runs. Any other error
is re-raised, after the attempt's held warnings and messages. An
explicit `quadrature = TRUE` still errors. Tests: the refusal
expectations check the class; a mocked `quad_check_blocks()` that
raises a plain error propagates, one that raises the class falls back.

Route (`route-*.txt`): every model that fits by default on base fits by
default on the lane; refused models (mm, crossed, slopes, sigma_re,
smooth, ar) fall back with base's logLik to 1e-8. nest2000: base 2.2 s,
lane 2.6 s, logLik -3067.83233231 on both. Slower default fits: nested
120 rows 0.2 to 4.0 s, cens 7.6 to 24.2 s.

Refused attempt cost (`refusetime-lane.txt`, two rounds, minimum,
machine loaded): mm() 120 rows, refused attempt 0.12 s, default 0.65 s
against `quadrature = FALSE` 0.45 s; nested 2000 rows, memory guard
("11 x 15 nodes would need about 6.03 GB"), 0.89 s, default 7.32 s
against 6.83 s. Same logLik on both arms. The guard refuses before any
heavy work.

### LOW 7

`elf_note` (R/compat.R) rewritten for the default route; the route's
doc says 1.14e-3; the refusal no longer offers quadrature for an exact
gp(), rr() or a smooth (only where every refused term is a scalar us,
diag or homdiag block); "centre" is "center"; the test comments say what
they pin without a release.

### LOW 6

The sigma start in the response's units IS the 6791 fix (2 of 40 fits
short and 16 warned at y x 1e3 without it), so it stays; every
quantile_elf() fit's path moves. `same-*.txt`: every asym_laplace() fit
is identical; quantile_elf() logLik moves -4.6e-9 (fixed effects),
-2.0e-10 (quantile 0.9), -7.6e-9 (sigma ~ z), -1.3e-9 ((1 | g)
Laplace), +3.7e-9 ((1 | g) quadrature); with the earlier 30-fit check
(-3.2e-9 to +5.5e-9) the range is -7.6e-9 to +5.5e-9, coefficients by
up to 1.9e-5. Stated in the commit message.

### Final runs of fix round 1 (`dev/aldglobal2-final3.sh`, log `final3.txt`)

Ran 10:21 to 17:07 on 2026-12-06, at most two R processes.

- Step 0: reinstall, INSTALL DONE.
- Step 1: refused attempts (`refusetime2-lane.txt`, minimum of two
  rounds): mm() 120 rows 0.08 s (default 0.44 s, `quadrature = FALSE`
  0.47 s); nested 2000 rows, memory guard, 0.68 s (default 6.42 s,
  6.32 s). E1n20000 at allowance 500: 161.2 s, 2,442 linear programs,
  local with the work-cap reason (see HIGH 2 above).
- Step 2, key files (key5). Lane: test-ald-fixed 317, test-ald-laplace
  71, test-families-quantile 246, test-compat 898, all fail 0 err 0.
  Base: 303 (14 fail), 63 (4 fail), 236 (7 fail, 1 err), 898 (0); the
  base failures are the new behavior (the err: base fits an mm() term by
  quadrature until "left 19 random effects", an error without the
  refusal class; the mock test fails because base has no route).
- Step 3, every file of core and the eight extensions, one per process,
  gated tier on: 579 of 579 ran; red only test-codemeta.R
  (codemeta.json 0.87.0 against 0.87.1, pre-existing) and
  test-conditions-census.R (1 fail: the three re-raises in
  `elf_quad_attempt()`, bare `warning(cnd)`, `message(cnd)`,
  `stop(held$error)`).
- Step 4, sessions (forward, reverse, preload): 27 of 27; every
  extension session fail 0 err 0; the three core sessions fail 2 each,
  the same two files. 224 LEAK lines, every one tagged ("with load of"
  an extension, or "extension session state"); the same count as the
  run before the fix round.
- Step 5, OpenBLAS 0.3.26 and 0.3.32 with LAPACK: test-ald-fixed 315,
  test-ald-laplace 71, test-families-quantile 246, test-quad-anchor 62,
  test-quad-escape-record 22, test-quadrature-defects 99,
  test-quadrature-nested 70, all fail 0 err 0 warn 0 on both. 315
  against 317 plain: the `if (length(loc))` branch of the sigma-group
  test, whose location is lost as flat on reference BLAS only
  (pre-existing).
- Step 6, R CMD check --as-cran: Status 1 NOTE, "Skipping checking
  math rendering: package 'V8' unavailable" (pre-existing).

The census fix: the re-raises give back a non-refusal attempt's held
conditions and its error unchanged, as `nl_fit_probed()` does, so they
take three exemptions in tests/testthat/test-conditions-census.R (the
extensions' census copies read their own R/ only). Rerun after the fix
(`dev/release/aldglobal2-census.log`): test-conditions-census 11 pass,
test-families-quantile 246 pass, fail 0 err 0. The cap-time wording in
NEWS and `?frmtmb-families` now says 1.5 to 3 minutes; the Rd was
regenerated (`roxy-final.txt`).

## Commit message

frmtmb: global search for asym_laplace quantile ~ z; elf quadrature

Search the highest maximum of an asym_laplace() fit with a quantile
model of one term on the logit link and a constant sigma (new
R/ald-qmodel.R). The likelihood has several local maxima there: on 40
data sets of 200 rows (y = 1 + x / 2 + N(0, 1), quantile ~ z, seeds
5001 to 5040) 17 fits stopped below a 27-start multi-start maximum, by
up to 1.885 (seed 18), all warned frmtmb_ald_local with code 1. With
sigma and the location profiled exactly, the search bounds the profile
on boxes of the model's two coefficients by linear programs (a first-
order interval bound, and a second-order sandwich: concave minorants
and convex majorants of plogis make the least check sum concave in the
coefficients), and on the unbounded rest of the plane by cones along
which each row's quantile falls no faster than exp(-rate t), which
bounds the check sum by one linear program at the cone's base. The box
is sized from the data, max(log(2 W), 1 + the local fit's largest
|eta|), so a diagonal strip's excess at its edge (about 2 W exp(-A)) is
below 1; an open diagonal strip is read twice as far out as its base,
so the best point follows a profile that rises toward a corner. After:
0 of 40 short (largest gap 9.1e-11), all 40 proved global with code 0;
on four more designs (asymmetric Laplace errors at a quantile that
moves with z, a binary z, t(3) errors with a skewed z, case weights; 20
seeds each) base was short on 1, 6, 5 and 5 fits (by up to 0.021,
0.371, 0.077, 4.767) and the change on none, 120 of 120 proved (largest
gap 9.0e-11). Every rounding of three seeds (y (1 + 2e-15 k), k = 0 to
20) is proved, its logLik within 8.1e-12.

On 48 data sets of 200 rows with exponential, lognormal, chi-square(3),
t(3) and gaussian errors, and gaussian errors with one z at 50 (seeds
70101 to 70608), 5 exponential fits stop before the search as before;
of the 43 searched, 32 are proved global, 9 stop with "the likelihood
has no maximum" (it rises as one response's quantile goes to 0 at every
value of the term; when every open region reaches the same corner and
the profile twice as far out is not lower), and 1 reaches the work cap;
11 are higher than base, by 1.5e-4 to 1.956 (lognormal seed 1). The
searches took 1.3 to 7.7 s; base left every one local. A
search that reaches the cap keeps the highest point it read.
The cap counts linear programs times (rows + 500): a linear program
took 0.8 ms at 12 rows and 33.7 ms at 20,000, about the time of 500
more rows, so a capped search ends after 1.5 to 3 minutes at any size
(90.3 s at 12 rows, 86.9 s at 200, 83.6 to 161.2 s at 20,000 as the
machine's load varied).
The open regions live in a preallocated store: copying a growing list
on every push had made the capped 200-row search take 449.8 s.

Profiled (Rprof, 1000 and 5000 rows): the time is the linear programs'
O(n) vector work in ald_vertex() (55 percent) and plogis() (13 to 22);
a box no wider than 1 skips the interval bound (it closed 15 of 509
boxes the sandwich closed), the sandwich reads its highest vertex
first, and fewer plogis() calls cut the search alone from 4.67 to 3.98
s at 1000 rows and 26.8 to 23.0 s at 5000 (seed 1). In frm(), CPU time:
1.44 to 1.95 s at 200 rows, 5.31 to 6.37 s at 1000, 35.3 to 43.3 s at
5000 (0.05 s with no search). frm_bootstrap() pays the search in every
replicate: 20 replicates of 200 rows took 31.6 to 33.9 s against 0.5 s,
5 of 1000 rows 26.5 s against 0.4 s, and every replicate is proved
global (none before); NEWS, ?frm_bootstrap and ?frmtmb-families say so.
The user kept the search as the default (2026-12-05). ald_vertex()
takes the quantile's complement apart (far in the tails p rounds to 1)
and a per-row vertex tolerance; its defaults reproduce the old
arithmetic bit for bit (the scale search's estimates at 1000 rows,
seeds 4001 to 4003, equal base's to the last digit). The scale search's
own profile (75 percent in ald_vertex() at 5000 rows) found no cheap
win there, and the user accepted its cost.

Integrate the group-level terms of a quantile_elf() model by
quadrature when the call does not set quadrature (elf_quad_route();
user decision 2026-12-05). At a small smoothing the Laplace
approximation is a sawtooth in the group sd whose highest point is not
the integrated likelihood's. On the 150 fits at smoothing 0.1, 0.25 and
0.5 (80 or 100 rows, groups of 2, 4 and 10, gaussian and asymmetric
Laplace errors, seeds 20261114 to 20261123) the Laplace fit stopped
short of its own profile on 10, 3 and 1 (2, 1 and 0 silently) and was
up to 8.7, 10.9 and 6.4 from the integrated log-likelihood; with
quadrature none is short, none warns (smoothing 1 too), and the
log-likelihood is within 1.1e-3, 1.5e-4, 1.7e-5 (1.7e-4 at smoothing 1)
of each group's integral, the Gauss-Kronrod rule's own error. A fit
takes 0.3 to 1.1 s against 0.1 to 0.9; at 120 rows a nested (1 | g / k)
4.0 s against 0.2 and a cens() model 24.2 s against 7.6. The route
does not repeat the rule's checks: it fits with quadrature = TRUE and
falls back to the Laplace approximation only on the rule's own
refusals, which now carry the condition class frmtmb_quad_refused (the
scope checks, the nested rule's memory guard, "left N random effects",
the structure gate, and a new refusal of an mm() term read at several
levels on a row, which quadrature had fitted as one level). Any other
error stops the fit, after the attempt's held warnings and messages.
Every model that fit by default before still does, the refused ones
(mm, crossed, slopes, a group term in sigma, smooth, ar) at base's
logLik to 1e-8; a refused attempt costs 0.12 s (mm(), 120 rows) to
0.89 s (nested, 2000 rows, the memory guard). quadrature = FALSE keeps
the Laplace route and its sawtooth check.

Refuse under the Laplace approximation an asym_laplace() model with an
exact gp() or rr() term in mu, or a group-level term beside a me()
value that only mu reads through a fixed slope. Their effects are
standard normal factors (or a gaussian latent value) that a free scale
multiplies, read linearly by mu, so the approximation never falls as
the scale grows. Profiled on 80 rows (seed 20261205) at e^0 to e^8
times the fitted scale, the approximation at the better of TMB's inner
mode and the scaled previous mode never falls (gp -84.022 to -67.013,
rr -118.092 to -113.670, me -222.871 to -222.553); TMB's own value fell
because its inner search missed the mode, by 97.0 at e^2 for gp and
0.87 for rr. Another link, censored rows, a random effect in sigma and
a Student-t block have curvature and stay open. The refusal offers
quadrature only where every refused term is a scalar block.

Add quantile_elf to predictor_unit_families and to the gp() start's
response-scale families. On y ~ x + (1 | g) (20 groups of 5, quantile
0.5 and 0.9, smoothing 1, seeds 20261206 to 20261225) with y 1000 times
larger, 2 of 40 fits stopped up to 6.7e-4 short and 16 warned that the
intercept's standard error was lost; now 0 and 0. Every quantile_elf()
fit's optimizer path moves with the start in the response's units: on
35 fits in units 1 the logLik moved by -7.6e-9 to +5.5e-9 and the
coefficients by up to 1.9e-5; every asym_laplace() fit the change does
not search is identical. With y ~ x + gp(z) (60 rows, seeds 20261206 to
20261211) one of six fits left a tooth of the Laplace sawtooth (-41.643
with the warning, now -41.443 at code 0), the others unchanged.

Validated on the final build: core and the eight extensions, one file
per process, 579 files, fail 0 but test-codemeta.R (codemeta.json
0.87.0, pre-existing) and test-conditions-census.R, whose three new
exemptions (elf_quad_attempt() gives back a non-refusal attempt's
conditions unchanged, as nl_fit_probed() does) were added after the run
and pass on rerun; the same in one session in three orders (224 LEAK
lines, all tagged); the ALD and quadrature test files clean under
OpenBLAS 0.3.26 and 0.3.32 with LAPACK; R CMD check --as-cran 1 NOTE
(V8). A refused quadrature attempt cost 0.08 s (mm(), 120 rows) and
0.68 s (nested, 2000 rows, memory guard) in the final run.

No change for three reports, by decision or measurement: optCtrl =
list(rel.tol = 1e-14) on a quantile_elf() fit does reach nlminb, which
stops at the same iterate with "singular convergence (7)"; the scale
search's warning at a spike of sigma 3e-17 is accurate, since that
spike is not a usable estimate (user decision); the scale search's cost
stays, with its profile (the user accepted it). Open: the
quantile-model search's cost, quantile ~ z beside sigma ~ z (still
local), a slow quantile_elf() gp() fit, and the quadrature rule's
1.1e-3 error on quantile_elf().

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
