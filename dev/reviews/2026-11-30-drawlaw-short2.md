# Short review 2 of lane drawlaw, fix round 2 (2026-11-30)

Build: `C:/Users/adf44/source/r/wt-drawlaw-lib` (installed 17:20; the
worktree's `R/predict-brms.R` dated 17:15). Record: section 8 of
`dev/drawlaw-findings.md`. Earlier reviews:
`dev/reviews/2026-11-30-drawlaw.md`, `-short.md`. Driver
`dev/reviews/drawlaw-rv-driver4.sh`, logs in `dev/reviews/drawlaw-rv-out/`
(gitignored); the numbers below are pasted from them.

## Verdict: SHIP

The MEDIUM of short review 1 is fixed, and the prefix rule is a valid
importance resample. Unfired fits are still bit-identical to base. What
is left is wording (LOW, below), which can go in with the
consolidation's edits.

## Checks

### History (short review 1, finding 1): fixed

`dev/reviews/drawlaw-rv-hist.R`, log `hist-fr2.txt`:

    history: A first == B TRUE | A after a 6000-draw call == A first TRUE (max abs diff 0) | predict Estimate A vs B max rel 0 | pool A 6000 B 4000

On fr1 the same line read FALSE, with a max abs diff of 25.4 and a max
rel of 0.0767. A 400-draw call is now identical before and after a call
that grows the pool, and identical to the same call on a fresh fit.

### The prefix is a valid importance resample

`dev/reviews/drawlaw-rv-fr2.R`, log `fr2-prefix.txt`. Each call's
parameter draws are matched to the pool's columns by value:

    mix    pool 4000 k 0.972 | prefix 4000 stratum weight sums 1 ess 26.3 | 400-draw call: unmatched 0, max source index 4000, distinct 181
    mix    after 6000-draw call: pool 6000 k 0.972 | call draws from columns > 4000: 0.5160, their weight in the 6000 prefix 0.5159 | unmatched 0
    mix    400-draw call after growth identical TRUE, max source index 4000
    slpw12 pool 4000 k 0.752 | prefix 4000 stratum weight sums 1 ess 132.1 | 400-draw call: unmatched 0, max source index 4000, distinct 305
    slpw12 after 6000-draw call: pool 6000 k 0.752 | call draws from columns > 4000: 0.3855, their weight in the 6000 prefix 0.3855 | unmatched 0
    slpw12 400-draw call after growth identical TRUE, max source index 4000

- The weights over a prefix sum to 1 within each stratum.
- A call of n ≤ 4000 draws reads only the first 4000 columns, before
  and after the pool grows.
- A 6000-draw call uses the grown columns. The share of its draws from
  columns 4001 to 6000 (0.5160 and 0.3855) equals those columns' weight
  in the 6000 prefix (0.5159 and 0.3855). That is the expected share
  under systematic resampling.
- k stays the one read on the first 4000 (0.972, 0.752).

A prefix of an iid sequence of proposals is itself an iid sample from
the proposal law. Each log ratio depends on its own proposal alone. So
the Pareto-smoothed weights over any prefix are a valid importance
sample, and storing `lw` rather than weights loses nothing.

### Pool size at 20000 draws: the fr1 gains hold, and the ESS improves

The same log:

    mix    ndraws 20000: pool 20000 distinct parameter draws 3441, prefix ess 54.8 | ndraws 400 distinct 181, ess at 4000 26.3
    mix    said at 20000: from 20000 proposals with an effective sample size of 54.8
    slpw12 ndraws 20000: pool 20000 distinct parameter draws 7020, prefix ess 309.2 | ndraws 400 distinct 305, ess at 4000 132.1
    slpw12 said at 20000: from 20000 proposals with an effective sample size of 309.2

The distinct vectors at 20000 draws match fr1 (3441 and 7020). The
effective sample size is now the 20000-proposal prefix's (54.8 and
309.2). In fr1 it was 26.3 and 132.1 for every call, and the first
build gave 14.8 and 51.7. The message reports the call's own ESS.

### Unfired fits, cost and 5514

- Bit-identical to base (`drawlaw-rv-cmp3.R`, log `cmp3.txt`): on all
  four fits the draws, the summary and the stream after are identical
  (max rel 0.00e+00).
- Poisson GLM, 20000 rows, 1000 draws, summary (`route-fr2.txt`):
  7.33 s and 6.98 s, `gc()` max 758 and 759 MB. Base: 9.86 s and
  8.97 s at 758 and 759 MB.
- The ten routes give the same outcomes as base. A fired fit with a
  seen or allowed new level still says `frmtmb_draw_narrowed`.
- pslope:43 is unchanged from fr1: 0 NA draws in 4000, largest 799.
  Base had 2 NA draws and a largest of 5.664e+251.

## Wording (LOW)

1. NEWS, second bullet: "the weights are now computed once per fit, on
   a pool of 4000 draws ..., and each call resamples its draws from that
   pool". What is computed once is each proposal's log-likelihood. The
   weights are recomputed per call over the call's prefix. Suggested:
   "the log-likelihood at each proposal is evaluated once per fit ...;
   a call weights the pool's first max(4000, n) proposals and resamples
   from them". The bullet also says "so it has at least as many as it
   had before". Make it "at least as many proposals as 0.84.0 drew for
   that call".
2. `?predict.frmtmb_fit`: "Where k is above 0.5 ... the weights are not
   reliable" states as fact what the next sentences call a heuristic,
   for k in (0.5, 0.7]. Suggested: "the weights are treated as not
   reliable".
3. `?predict.frmtmb_fit`: the effective sample size "bounds the Monte
   Carlo error of every interval". It sets the scale of that error; it
   is no bound. Suggested: "sets the Monte Carlo error".
4. NEWS and the help say nothing about two calls with different seeds
   sharing parameter vectors. Both resample one pool: 181 distinct per
   400 draws on the mixture, out of an ESS of 26.3. A user who repeats
   `predict()` with new seeds to judge Monte Carlo error sees too
   little of it. One sentence would do, for example: "calls with
   different seeds resample the same proposals".
5. Backlog, "### From lane drawlaw", the GLMM width item: "poisson and
   bernoulli random-slope fires". The design is binomial with 10 trials
   (`bslope`). Its pool-spread item gives "0.16 to 0.22 at 1000", where
   NEWS and the roxygen give "0.15 to 0.22".

6474's CLOSED line is gone from the backlog. NEWS has no lane names, no
`dev/` paths and no em dashes.

## Not run

The lane's final driver runs the suites, the sessions, OpenBLAS and
R CMD check on this build. I did not rerun the tests.
