# Adversarial review of lane aldglobal (round of 2026-11-22)

Reviewer, 2026-11-24. Worktree `frmtmb-wt-aldglobal` (base 00c68f48),
build `wt-aldglobal-lib`, base build `rellib-r23`. Scripts and logs:
`dev/reviews/aldglobal-review-*` (logs gitignored; the numbers here are
copied from them). Read-only on package code; nothing installed.

## Verdict: FIX

The core of 5108 holds. The `sigma ~ z` search was never below an
independent global reference on 424 fits (15 fixed-quantile designs x
20 seeds, 9 estimated-quantile designs x 12 seeds and collE x 3, 6 two-response
fits, 3 fits of 5000 rows, 3 quantile boxes, 1 ZI-ALD). The tangent bound and the
tail bound are valid for every row the proof admits. Two of the new
checks are not proofs, and both are wrong on correct fits: the sawtooth
scan reads points outside the box (finding 1), and the censoring
refusal ignores bounds on the location (finding 2). Both are small
fixes. The cost of the sawtooth scan is also much larger than the
findings say (finding 3).

## The reference used for 5108

`dev/reviews/aldglobal-review-common.R` is an independent global search
that shares no code with the lane:

- Fixed quantile: the profile in the slope g,
  `W log p(1-p) - W log(T(g)/W) - g sum(w z) - W` (z not centered, so
  the term `g sum w z` stays). T is the least weighted check sum, from
  `quantreg::rq.wfit(method = "br")` (exact simplex). The grid has 3001
  values of g over `[-8/sd(z), 8/sd(z)]`, then `optimize()` runs around
  the 8 best grid peaks.
- Estimated quantile: at each of 801 grid values of g, the exact maximum
  over p from the whole quantile process (`rq.fit.br(tau = -1)` on the
  weighted rows). On each interval of p the solution is fixed, so the
  sum is linear in p, and the maximum is at an end or at a root of
  `c1 p^2 + 2 c0 p - c0`.

Each reference value is the likelihood at an actual point (b, g, p), so
it is a lower bound on the true maximum. A proved fit below it is a
real failure.

Note: `rq.fit.br(tau = -1)` crashed R (exit 139) on design collE seed 4
(z equal to x) inside the reference. This is quantreg's defect, not
frmtmb's. collE has 3 seeds in the log. The fixed-quantile coll design
ran 20 of 20.

## Findings

### 1. HIGH: `elf_laplace_scan()` reads points outside the box and warns on the box's maximum

`dev/reviews/aldglobal-review-elf.R lane 1` (`-elf1-lane.txt`),
`-elfbound.R` (`-elfbound-{lane,base}.txt`). Data: 80 rows in groups of
4, seed 20261114, group sd 1.5, quantile 0.5. The free fit has sd
1.4156 (smoothing 1). With `set_prior("", class = "sd", ub = u)` the fit
stops at the bound, code 0. That is the constrained maximum. The scan
then reads `theta` beyond the bound and warns:

    ub = 0.30 x sd: code 0 sd 0.4247 (ub 0.4247) | laplace_sawtooth
     "... 10.3 higher at theta_1 = 0.2686 than at the estimate (-0.8564) ..."
    ub = 0.60 x sd: code 0 sd 0.8494 (ub 0.8494) | laplace_sawtooth
    lb = 2 x sd:    code 0                        | laplace_sawtooth

Each case warns at smoothing 1 and at 0.5. At smoothing 1 the message
says "At smoothing = 1 the approximation is a sawtooth ... Use
smoothing = 1". On base, the same fit (ub 0.85) gives one correct
warning: "theta_1: a bound holds it, so the fit is a constrained
optimum there". On the lane that warning is GONE. The only warning left
is the false sawtooth warning. The finding's claim "every point read is
a point of the objective, so a warning is a proof" is false for a
bounded model: a point outside the box is not in the model. The
re-optimized line has the same defect, because `nlminb()` runs with no
`lower`/`upper`.

Fix: read the box (`fit$cache$bounds`, or `fit_outer_box(fit)`). Skip
every held offset outside it, or clamp it to the bound. Pass
`lower`/`upper` (all but j) to `nlminb()`. Add a test with a bound that
holds the sd at smoothing 1, and expect no sawtooth warning and the
bound's SE clause.

### 2. HIGH: `ald_cens_unbounded()` says "no maximum" on a model with a maximum (a bound on the location)

`dev/reviews/aldglobal-review-cens2.R` (`-cens2.txt`,
`-cens2-base.txt`). Data: the 5173 test's data (seed 20261021; 79 rows
right censored at their minimum, one exact row 1 above it), `mu ~ 1`,
quantile fixed at 0.5, and `set_prior("", class = "Intercept", ub =
min + 0.5)`, below the exact row. In the box the exact row's density
falls to 0 as sigma goes to 0, so the likelihood has a maximum:

    lane: code 0 ll -3.340262, (Intercept) -0.60996 (at ub), log sigma -2.76644
          frmtmb_separation: "... the likelihood has no maximum, and the
          maximum likelihood estimates do not exist ..."  (and nothing else)
    base: code 0 ll -3.340262, the same point, frmtmb_ald_no_se only
    independent: max over log sigma at mu = ub: ll -3.340262 at -2.76644;
          ll -33.49 at log sigma -5, -5498 at -10

The construction moves the location by the least change that passes
through the exact rows. It does not check that this location is inside
the box, or that the location coefficients are free. On the lane, the
correct kink refusal is replaced by a false "no maximum". The test has
only one absent case (an exact row below), and that case does not
cover bounds.

Fix: return NULL when a location coefficient (`pos`) has a finite
bound, or when `b0 + db` is outside the box. The first is simpler, and
it is a proof. Add a test for this case.

### 3. MEDIUM: the sawtooth scan costs 10 to 40 times the fit on larger models, at every smoothing, and in every bootstrap replicate

`dev/reviews/aldglobal-review-elf.R <lane|base> 2,3`
(`-elf23-{lane,base}.txt`). The data are n rows, g1 with n/10 levels,
g2 with 40 levels, and quantile 0.5. The values are elapsed seconds for
one fit (base / lane):

| n | model | smoothing 0.25 | smoothing 1 |
|---|---|---|---|
| 1000 | (1 \| g1) | 0.81 / 1.60 | 0.09 / 0.56 |
| 1000 | (1 \| g1) + (1 \| g2) | 0.17 / 2.72 | 0.16 / 1.75 |
| 1000 | (1 + x \| g1) + (1 \| g2) | 0.22 / 9.53 | 0.19 / 5.48 |
| 5000 | (1 \| g1) + (1 \| g2) | 1.25 / 13.44 | 0.96 / 7.44 |
| 5000 | (1 + x \| g1) + (1 \| g2) | 2.90 / 28.64 | 2.09 / 18.12 |

`check_convergence()` runs on every `refit()`, so `frm_bootstrap()`
pays the cost too. A quantile_elf (1 | g) fit with 100 rows and nsim 40
took 1.45 s on base and 4.34 s on the lane. The findings and NEWS say
"0.05 s to 0.19 to 0.36 s". That is true only for 80 to 100 row
models with one group term. The scan also runs at smoothing 1 and
above, where the lane's own measurement found one maximum
(`elfre-1.txt`). It costs 5 to 18 s there and has never warned.

Fix (choose one, and measure): run the scan only at the user's call
(`announce_start`), not in refits. Run the held line first, and run the
4 nlminb re-optimizations only when a cheap screen fires, or keep them
behind a control option. Correct the NEWS numbers either way.

### 4. MEDIUM: the 5108 search is very expensive inside the bootstrap, and at its cap it is 40 s for a local warning

`dev/reviews/aldglobal-review-elf.R` part 3 and `-cap.R`
(`-cap.txt`). `frm_bootstrap()` is one of the routes `ald_se_routes`
recommends. With `asym_laplace()`, `sigma ~ z`, an estimated quantile,
1000 rows and nsim 20, the bootstrap took 0.99 s on base and 24.11 s on
the lane (24 times). At the default nsim 500 that is about 10 minutes.
At 20000 rows (design D, seed 4001) the estimated-quantile search ran
for 42.2 s, used 2633 LPs (work 5.27e7, the cap), and then left the fit
local. The warning says "the search over the scale model of response y
did not settle": it does not say that the work cap stopped the search.
With a fixed quantile at 20000 rows: 5.1 s, global.

A cap hit leaves a correct local warning (lowered in session by
`assignInNamespace`: caps 2e5 and 2e4 gave code 1 and `frmtmb_ald_local`
on all 12 fits). The cap scales as documented. But the "about 25
seconds" in the roxygen is 42 s on this machine at 20000 rows, because
the cap is checked between scale searches.

Fix: make the message name the cap ("reached its work cap
(ald_scale_work)"). Consider a lower cap in replicates (refit) or skip
the search there. Correct "about 25 seconds".

### 5. MEDIUM: `ald_held_ok()` reads a 1-D gain, so a held parameter correlated with a free one passes while the likelihood rises 48 times tol into the box

`dev/reviews/aldglobal-review-held.R` (`-held.txt`). This is a ZI-ALD
with `zi ~ x1 + x2` (corr about 0.995). zi_x1 is held at a lower bound
below its optimum, and the rest is re-optimized (the state that
`ald_local()` leaves):

    delta 0.02: 1-D gain 1.464e-06, Schur gain 1.538e-04, true gain 1.542e-04 (tol 2e-05) -> passes
    delta 0.05: 1-D gain 9.180e-06, Schur gain 9.638e-04, true gain 9.643e-04 (tol 2e-05) -> passes
    delta 0.10: 1-D gain 3.628e-05 -> refused

`inward^2 / (2 H[j, j])` holds the free parameters. The gain of the step
that moves them too is `g^2 / (2 S)`, with S the Schur complement of the
free block, larger by `1 / (1 - rho^2)`. In the convex case this can
reach a fit called "the highest maximum inside the bounds" when the
model has a zi model with 2 or more terms. Sigma alone is exact
(its cross terms with zi are 0). I did not find a natural fit that
stops in this state. The demonstration calls the function directly.

Fix: compute the Newton gain on `free` plus the held parameters with an
inward gradient, from the full `H[c(free, held_in), c(free, held_in)]`,
and compare it with tol. The change is a few lines.

### 6. LOW: the scale search is not invariant to the units of z

`dev/reviews/aldglobal-review-scale.R lane scaled 1:20` and `-class.R`.
With z in units of 1000 (sd 1000), 20 of 20 fits are local ("did not
settle", 2 LPs). Two of them are short and warned. With z times 100 all
fits are global. The first far end is `g0 +- 1` whatever the scale of z,
so `exp(-G z)` underflows and the tail LP has too few rows. Fix: start
the doubling at `d = 1 / max|z|`. The box rule `h max|z| <= 0.5` is
already invariant to scale. Common covariates in raw units, such as
income or altitude, hit this case.

### 7. LOW: a scale model with no maximum says "did not settle"

`-scale-fixed.txt` tiny5 (6 rows): 10 of 20 fits are local with "the
search over the scale model ... did not settle" after 1 LP. One side of
z has no more rows than the location has columns, so sigma goes to 0
there and the likelihood has no maximum (the reference rises at the
edge of its grid in 4 of them). The fits are warned and the code is 1,
so nothing is silent, but the words are wrong. Say "no maximum" when the
tail LP is 0 or has too few rows.

### 8. LOW: a proved higher point that the restart does not reach is left behind

`-scale-est1.txt` heavyE s3 (z ~ t with 1.5 df). The search proved a
point 0.0051 higher (19035 LPs, 4.3 s), but the run from it "did not
settle". The fit is code 1 and warned, at the lower point. Heavy-tailed
z also costs 1.7 to 4.3 s at 200 rows (NEWS says up to 1 s). This is
acceptable as it is. Consider keeping the search's point when it is
higher, with the warning.

### 9. LOW: the "kinkre" relabel is unconditional

`-kinkre.R` (`-kinkre-lane.txt`). On an ALD fit with `sigma ~ (1 | gg)`
and two location columns equal to 1e-9, `se_lost_clauses(f, c(x =
"flat", xz = "flat"))` says "is 0 by its kinks, not because the data do
not determine them". This is false for a direction the data really do
not determine. Relabel only when the location design has full column
rank on its rows, as `ald_lp_blocks()` already checks. On this data the
fit itself ends with conv_code and conv_gradient (lane and base the
same), so the clause shows only when it is called directly.

### 10. LOW: the sawtooth test pins one optimizer path; a proved non-maximum keeps code 0

`-tooth.R` (`-tooth.txt`): the test's fit warned on 45 of 45
perturbations (2e-15, 1e-13 and 1e-11, 15 of each), so in practice it is
robust. It still needs the stop on the tooth. Per the env rules, it
should accept a stop at the scan's highest point too. Separately, a
fit that the scan proves is not the highest Laplace point keeps code 0.
In the same release, `asym_laplace()` gives code 1 to any fit that is
not proved global. Choose one convention.

## What holds (checked, no finding)

- Tangent bound, every row: the check loss `rho_p >= 0` for p in (0,
  1), whatever the sign of the residual. The tangent weight is at most
  the true weight, so the tangent LP is at most S for each b. h max|z|
  <= 0.5 keeps the weights positive, so the LP is bounded below. Rows
  with weight 0 leave the LP, which only lowers it. Censored rows are
  refused (`ald_lp_blocks()`). An offset in mu is subtracted from y
  (offmu: 20 of 20 global, at the reference). An offset in sigma is
  refused (local). Weights: wts and wtsint, 20 of 20 and 12 of 12
  global, at the reference.
- Tail bound: for g >= G each weight on z < 0 grows, so the LP over
  those rows at G bounds S. Valid.
- Termination: near a maximum S is a lower envelope of smooth branches.
  Its local minima are smooth, so the end values and the tangent loss
  are both O(h^2), and the boxes close. Measured: at most 19035 LPs
  (heavyE). The cap stops the rest.
- No proved fit below the reference on 424 fits. Fixed quantile
  (`-scale-fixed.txt`), the largest gap among global fits: base 4.9e-11,
  heavy 8.9e-11, ties 4.8e-11, bin 7.4e-11, coll 8.2e-11, tiny (9 rows)
  9.6e-11, tiny5 6.1e-12, p02 4.4e-11, p98 3.1e-11, mix 8.6e-11, yties
  6.0e-11, wts 5.8e-11, wtsint 9.1e-13, offmu 4.9e-11. Estimated
  quantile (`-scale-est1.txt`, `-est2.txt`): baseE 5.3e-11, heavyE
  3.0e-12 (11 of 12 global), tiesE 4.1e-11, binE 4.0e-11, collE 2.3e-13
  (3), tinyE 4.1e-13 (10 of 12), mixE 2.5e-11, ytiesE 3.4e-11, wtsE
  6.1e-11, wtsintE 6.8e-11. Two responses (`-mv.txt`): 6 of 6 at the
  sum of the references (largest gap 9.1e-13). ZI-ALD with sigma ~ z
  (`-class.txt`): gap 5.7e-13. Quantile boxes [0.6, 0.8], [0.05, 0.15]
  and [0.45, 0.47] with sigma ~ z (`-cens.txt`): at the bounded
  reference to 1.7e-13. 5000 rows, quantile 0.2 (`-scale-big.txt`): 3 of
  3 global, largest gap 5.8e-11, 159 to 165 LPs, 0.7 to 1.2 s.
- Item 2, the class (`-class.txt`). These stay local or unproved:
  `sigma ~ z + x2`, `sigma ~ z + (1|g)`, `sigma ~ s(z)`, `sigma ~ z +
  offset(o)`, `quantile ~ z`, the softplus link, a prior density on any
  coefficient, a bound on the sigma slope or on a mu slope, censored
  rows, and asym_laplace with a gaussian response. These are global and
  correct: `sigma ~ 0 + zb` and `sigma ~ zb` (two levels).
- Item 7: no textual conflict. The lane's hunks are at
  `se_lost_clauses()` base lines 4157, 4273 and 4280. cumse's nearest
  hunk is at 4329 (`ill_short_clause()`). slopecenter, nlpole and
  quadanchor are far away. smoothsd and parity3 do not touch
  se-check.R. In R/fit.R the lane adds one hunk at the end of
  `check_convergence()` (base 7007). The other lanes' hunks end at 4930
  (quadanchor), 6587 (slopecenter, `reparam` in another function) and
  1971 (smoothsd). parity3's R/families.R hunk (9331, huber) is 58
  lines from the lane's (9265). cumse's R/confint.R hunks (3598 and
  later) are far from the lane's (636 to 701, 1829). I found no
  semantic conflict. A note for consolidation: parity3 writes that
  `frm_bootstrap()` does not correct a working likelihood. The lane's
  new kinkre and profile texts reuse `ald_se_routes`, which already
  qualifies `frm_bootstrap()` ("only where the data are asymmetric
  Laplace"), so they agree.
- Item 8: the base failures are behavioral (`tf-ald-fixed-base2.txt`:
  72 failures in 9 blocks, codes, classes and words. The 3 errors are
  missing symbols beside behavioral failures in the same blocks.
  `tf-fq-base.txt`: 21 failures, no sawtooth warning). The tests use
  ratios. The scale-search test has 21 roundings.
