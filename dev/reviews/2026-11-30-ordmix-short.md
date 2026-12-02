# Short check of lane ordmix, fix round 1 (2026-11-30)

Scope: the coordinator's three questions about fix round 1
(`opt_fn_scale()` = `min(mean positive weight, 1)`; the deferred check in
`sdr_of()` and `se_flush_deferred()`; NEWS). Lane build `wt-ordmix-lib`
against `rellib-r23`. I ran no git command. Base copies of the files are
the ones taken for the first review (`dev/reviews/ordmix-rv-base/`).
Scripts are `dev/reviews/ordmix-rv-*.R`; logs are in
`dev/reviews/ordmix-rv-out/`.

## Verdict: SHIP

Two LOW notes follow. Neither blocks.

## 1. min(s, 1): no new short stop or warning below 1, and no step at 1

The battery of the first review was rerun with one extension family
added: `frmtmb.survival::royston_parmar(df = 2)` with right censoring.
That gives 13 models. They are gaussian, poisson and bernoulli with
`(1 | g)`, REML, quadrature, importance sampling, a prior, a raw degree-6
polynomial, cumulative with `(1 | g)`, Gamma, negbinomial,
`mixture(gaussian(), gaussian())` and royston_parmar. Each ran on 3 seeds
with 3 weight patterns: continuous, integer frequencies with zeros, and
half zeros.

Raw patterns, scales 1e-3, 1e-2, 0.99 and 1.01
(`ordmix-rv-w2.R`, `ordmix-rv-w2.sh`; summary `ordmix-rv-w2-sum.R`,
`w2-sum.txt`):

```text
scale 0.001  n 117 | warn base 9 lane 9 | lane only 0 base only 0 | ll identical 4 | lane lower >1e-6 rel 0, higher 0 | max |d| 4.23e-09 | lost-SE count differs 0 | errors base 9 lane 9
scale 0.01   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 4 | lane lower >1e-6 rel 0, higher 0 | max |d| 3.39e-06 | lost-SE count differs 0 | errors base 0 lane 0
scale 0.99   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 117 | ...
scale 1.01   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 117 | ...
```

The 9 at 1e-3 are the known gaussian REML "NA/NaN gradient" errors,
which occur on both builds. Below 1, the largest absolute logLik
difference is 3.4e-6: prior, freq, seed 1, scale 1e-2, where the lane is
lower. The lane is higher on prior freq seeds 2 and 3, by 5.2e-7 and
2.3e-7. All differences are far below `grad_tol`. No warning and no
lost-SE count changes.

The raw patterns have a positive mean above 1 (1.25 to 2.3), so their
0.99 and 1.01 runs do not cross 1. For that reason `ordmix-rv-w3.R`
divides each pattern by its positive mean first. It then runs at scales
0.98, 0.999, 1, 1.001 and 1.02 (`w3-sum.txt`):

```text
scale 0.98   n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 4 | lane lower >1e-6 rel 0, higher 0 | max |d| 1.94e-05 | lost-SE count differs 0
scale 0.999  n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 7 | lane lower >1e-6 rel 0, higher 0 | max |d| 3.58e-06 | lost-SE count differs 0
scale 1      n 117 | warn base 0 lane 0 | lane only 0 base only 0 | ll identical 107 | lane lower >1e-6 rel 0, higher 0 | max |d| 7.61e-10 | lost-SE count differs 0
scale 1.001  n 117 | ... ll identical 117 | max |d| 0
scale 1.02   n 117 | ... ll identical 117 | max |d| 0
```

The jump in the per-unit logLik from 0.999 to 1.001 is the same on both
builds, case by case:
- Models whose likelihood the weights only scale: 1e-16 to 1e-12
  relative.
- Random-effect models and the prior: 7e-6 to 1e-4 relative. Here the
  weights change the model, and the change is identical on base and lane
  (for example pois_re cont 1: 8.365e-05 on both).

So the rule has no discontinuity at 1. The lane is never looser than
base anywhere in 1053 weighted fits. "A special case in disguise" is not
what I see. The scale is one continuous function, `min(s, 1)`, and the
fit at `s` from 1 up is 0.84.0's.

**LOW A.** At a mean weight that is 1 in exact arithmetic,
`mean(w[w > 0])` can round to 1 - 1 ulp. `fs == 1` is then false and the
fit takes the divided path. Scale 1 above shows this: 10 of 117 fits not
identical to base, by at most 7.6e-10 in logLik. It is harmless. It does
mean that "a fit whose positive weights have a mean of 1 ... is
unchanged" holds only up to rounding.

## 2. The deferred check from sdr_of()

`ordmix-rv-defer2.R` repeats the reader probe of the first review. Each
reader runs on a waiting copy whose `se_check()` returned early
(`se_explained = "convergence"`), which is item 5's path. Log
`defer2-lane.log`.
- seed 38 cum_sratio: `se_deferred` stays NULL and the check is pending.
  The flat threshold is said once, at the first reader that builds the
  covariance: print, fitted, predict, summary, vcov, fixef, confint,
  `frm_linpred(se.fit = TRUE)` and diagnose. logLik, ranef and coef do
  not trigger it, and the summary() after them does. A second summary()
  is silent on every row. A user's `suppressWarnings(vcov())` takes it.
- seed 2 cum_cum (placed thresholds): no degenerate warning on any of the
  14 rows. Base gives no degenerate warning on any row of either case.

The case at scale: fits that really stop short go through the new branch.
`dev/ordmix-r86-defer.R` ran on the lane build with `(1 + x | g)`,
n = 300 and seeds 1 to 40 (`r86defer-*.tsv`):
- cum_cum: 35 of 40 stop short. 0 gain a degenerate or "do not place"
  warning at summary(). The first lane build also had 0.
- cum_sratio: 37 of 40 stop short. 0 gain one at summary(). Base also
  had 0.

The new branch gives no false alarm on short stops.

## 3. NEWS

The rewritten bullet is accurate. It now covers below 1 only, says the
change holds on a model the weights only scale, covers random effects
and priors, says the positive mean is used, and names the custom
optimizer. There are no lane names, no `dev/` paths and no em dashes, and
it is in US English.

**LOW B.** "The objectives of `quadrature = TRUE` and `importance =` are
not divided" is true of their final objectives. However, their Laplace
warm start is divided. In `frm()`, `obj` is `lap_obj` when either is on
(R/fit.R near line 1662), and `.frmtmb_fn_scale` is set on it. Wording
only: quadrature and importance sampling at 1e-3 and 1e-2 differ from
base by at most 3.4e-6, with no new warning.

## Process

At most two R processes of mine ran at once (two sequential drivers),
each well under 4 GB by design (n = 600). I touched no lane file. All my
watchers have ended.
