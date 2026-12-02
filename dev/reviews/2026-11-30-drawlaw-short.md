# Short review of lane drawlaw, fix round 1 (2026-11-30)

Build: `C:/Users/adf44/source/r/wt-drawlaw-lib-fr1` (installed 16:11;
the worktree's `R/predict-brms.R` dated 16:10). Record: section 7 of
`dev/drawlaw-findings.md`. First review:
`dev/reviews/2026-11-30-drawlaw.md`. Driver
`dev/reviews/drawlaw-rv-driver3.sh`, logs in `dev/reviews/drawlaw-rv-out/`
(gitignored); every number below is pasted from them.

## Verdict: FIX (one MEDIUM, small)

The four cases of the first review now hold. The new pool rule makes a
call's draws depend on the calls that came before it on the same fit
object (finding 1). Fix that, and the round can ship. The other items
are LOW and can be filed.

## Did the first review's cases hold?

- Review 1 (heavy-mean warning on correct fits): the warning is gone,
  and 6474 is open again. The lane's rerun of my corpus on fr1
  (`dev/drawlaw-out/fr1-heavy-*.txt`) shows no such warning on the 180
  fits, for example `pglmm:20 ... newdata none`. Holds.
- Review 2 (the per-replicate copy): poisson GLM, 20000 rows, 1000
  draws (`drawlaw-rv-route.R` on fr1, log `route-fr1.txt`): 8.54 s and
  8.32 s at a `gc()` max of 758 and 759 MB. Base was 9.86 s and 8.97 s
  at 758 and 759 MB; the first build was 57.4 s and 59.0 s at 1975 MB.
  Holds.
- Unfired fits are bit-identical to base (`drawlaw-rv-cmp2.R`, log
  `cmp2.txt`): on four fits (a gaussian GLMM, a poisson GLM, a
  lognormal, and a side-law fit), the draws, the summary and the
  stream after both calls are identical, max rel 0.00e+00. Holds.
- 5514 on fr1 (`route-fr1.txt` against `route-base.txt`): the ten
  routes give the same outcomes as base. A fired fit with a seen level,
  or with a new level allowed, still says the direction law's message,
  now `M:frmtmb_draw_narrowed` (review 7). Holds.
- Reviews 3 and 4 (the pool's k and size): see findings 1 to 3.

## Findings

### 1. MEDIUM. A call's draws now depend on the fit's call history

`dev/reviews/drawlaw-rv-hist.R`, `pdc_mix_fit()` (reweighted), the
parameter draws of `predict_par_drawer()`. Fit A: seed 5 with 400
draws, then seed 6 with 6000 draws, then seed 5 with 400 draws again.
Fit B is built the same way and gets only seed 5 with 400 draws. Logs
`hist-fr1.txt` and `hist-base.txt`:

    fr1:  history: A first == B TRUE | A after a 6000-draw call == A first FALSE (max abs diff 25.4) | predict Estimate A vs B max rel 0.0767 | pool A 6000 B 4000
    base: history: A first == B TRUE | A after a 6000-draw call == A first TRUE (max abs diff 0) | predict Estimate A vs B max rel 0 | pool A 0 B 0

A call for more draws than the pool holds grows the pool, and every
later call resamples from the grown pool with weights recomputed over
all of it. So `set.seed(5); predict(fit, ndraws = 400)` gives Estimates
up to 7.7% apart depending on whether an earlier call asked for more
than 4000 draws. A fit saved after such a call keeps the grown pool
too. The same script, with one extra call or the calls reordered, no
longer reproduces.

Fix: let a call of `n` draws resample from the first
`max(draw_pool_n, n)` proposals only, with the weights computed over
that prefix. Keep `lw` for every proposal evaluated; one `loo::psis()`
per call is cheap next to the evaluations. A call's draws then depend
only on `n` and the seed, and growth still evaluates each proposal
once. Add a test that compares A's second call with its first.

### 2. LOW. The 0.5 margin is no proof in either direction, and on this corpus it changed one verdict

`dev/reviews/drawlaw-rv-fr1k.R`, logs `fr1k-*.txt`. Each reweighted fit
gets `predict()` (1000 draws, seed 1), which reads the pool's k (first
4000 proposals). It also gets a reference k on 16000 proposals of
another private seed (777001). The designs were zinb seeds 1 to 20, the
mixture designs poisson:boundary and gaussian:boundary seeds 1 to 40,
and cumulative:interior seeds 1 to 20. Counted with awk over the
`k4000` lines:

    reweighted 56 | kref<=0.7 0 | message (k4000<=0.5) 1 of which kref>0.7 1 | k4000 in (0.5,0.7] 1 all kref>0.7 1 | at tol 0.7 alone: message with kref>0.7 2 | warn with kref<=0.7 0

- No fit warns where k is truly below 0.7. That is because none of the
  56 has a reference k at or below 0.7; the smallest is 0.780
  (mixture_poisson:boundary:15). So the margin cost no well-behaved
  fit its message here, and this corpus cannot show that it never
  will.
- The margin changed one verdict for the better:
  mixture_cumulative:interior:19 read k4000 0.686 against a reference
  of 0.964, and now warns.
- It missed one: mixture_poisson:boundary:20 read k4000 0.467 against
  a reference of 0.887 and still gets the message ("reliable"). The
  4000-proposal k can be low by 0.4 where the pool did not reach the
  tail, and a margin set on the spread of 8 seeds does not bound that.
- The pool's k and the reference disagree by more than 0.2 on 17 of
  the 56 fits. Examples: zinb:14 at 1.147 against 0.785;
  mixture_cumulative:interior:6 at 0.741 against 1.155.

The rule is a heuristic, as the record says. File it LOW next to 6494:
reweighting warns on 55 of these 56 fits either way.

### 3. LOW. The 116 s first call is acceptable; a cheap growth rule saves little

The record measures 115.98 s for the first call on the 2000-level
poisson GLMM (4001 evaluations), and 9.00 s for later calls. Base
costs 33.0 s on every call. The two break even on the fourth call.

A sequential rule would start the pool at 1000 (base's cost) and grow
it to 4000 only where k at 1000 is ambiguous, say inside
0.7 +/- 0.4. On this corpus it would grow on 50 of the 56 fits
(k4000 > 1.1 on 6). The k at 1000 is noisier still (sd 0.15 to 0.22 in
the record), so the saving is small and the rule adds a branch that
rounding can decide.

Reweighting fired on no GLMM with many levels in any corpus of this
round or the last, so LOW as filed is right. The NEWS bullet should
state the first-call cost.

### 4. Option (c) against brms on the GLMM fires: narrower at 90%, LOW

`dev/reviews/drawlaw-rv-brms.R` on fr1, log `brms2.txt` (brms 2.23.0
with default priors, 20000 draws). The widths are integers, so the
ratios are coarse:

    pslope:14 maps 1 | lane w90 1.000 w98 1.214 | norm w90 1.067 w98 2.214
    pslope:23 maps 2 | lane w90 0.846 w98 0.818 | norm w90 1.769 w98 28.000
    pslope:27 maps 1 | lane w90 0.857 w98 0.833 | norm w90 2.571 w98 50893.750
    bslope:24 maps 1 | lane w90 0.833 w98 1.000 | norm w90 1.333 w98 1.250
    bslope:43 maps 1 | lane w90 0.857 w98 1.000 | norm w90 1.143 w98 1.250

At 90% the lane is 0.83 to 0.86 of brms's width on 4 of the 5 fires,
where the gaussian fires were 0.94 to 1.03. With the parameters known
it still covers on average: first review, finding 6, warn-only fires,
pslope 0.928/0.992 and bslope 0.949/0.999. Only one fire is below
nominal, pslope:23 at 0.851/0.956. brms's prior widens these fits; the
lane follows the likelihood. pslope:23 and :27 show what the 0.84.0
law did (98% widths 28 and 50894 times brms's).

pslope:43, which stopped the first coverage run (log `hist-*.txt`):

- base: 2 of 4000 new-level draws are NA (the warning "a simulated
  parameter draw was not finite"), and the largest finite draw is
  5.664e+251.
- fr1: 0 of 4000 are NA, and the largest is 799, with
  `frmtmb_draw_narrowed`.

Option (c) mends a real defect there. The fit has `theta` -3.70 (a
slope log sd) and direction excess 109.9.

### 5. LOW, still open from the first review

- The sequential law's dependence on the order of its ends (first
  review, finding 6a): up to 12% in the 98% width where two ends'
  excesses are close. The fix round did not change the direction law.
  File it.

## Not run

- The reworked tests on fr1, on rellib-r23 and under OpenBLAS. The
  lane's section 7e reports them; I did not rerun them.
- The full suites, sessions and R CMD check on fr1. The lane's final
  driver runs those on `wt-drawlaw-lib`.
