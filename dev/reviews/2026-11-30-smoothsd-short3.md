# Short review 3 of lane smoothsd, fix round 3 (2026-11-30)

Scope: "Fix round 3" of `dev/smoothsd-findings.md`; `smooth_sd_start()`
and `smooth_sd_retry` in `R/fit-smooth-sd.R`; the new test in
`tests/testthat/test-smooth-sd-refit.R`; the NEWS bullets. I read the
current files, not a diff: this round forbids every git command, and I
ran none. Script and log: `dev/reviews/smoothsd-short3-nan.R` and
`-nan.log`, written in `dev/reviews/` only. One Rscript process, run
alone in its command, on the lane library.

## Verdict: SHIP

Fix round 3 fixes finding 1 of short review 2 on every real stop where
it matters. The two findings below are LOW. Neither shows a wrong fit
on real data, and both need a non-finite objective at the far start,
which none of the 380 sds of short review 2 gave.

## The forced-NaN probe on the real fits

`smoothsd-short3-nan.R` makes the objective NaN at the far run-down
start only (`log(scale) - 10`, clamped as the code clamps it). It does
this on four kinds of stop:

- the 16 real stops whose run down gains, from
  `smoothsd-short2-dirs-*.log`;
- f11 seed 46, an sd at the boundary;
- `y ~ exp(B)` at y * 1000, whose B scale is still a guess (log scale
  5.9).

On each stop it compares the start that three rules pick:

- **lane:** `smooth_sd_start()` as installed.
- **far1st:** the same offsets tried farthest first (10, 5, 2).
- **stop:** offsets below min(stop, log(scale)), skipping a start that
  equals the stop.

```
16 real gaining stops, lane: every start below the stop, every run gains
  as with no NaN (binom 1: 0.001599; f11 5, 8, 14: 0.532335, 0.141838,
  0.589451; f11 25, 35; f11dup 5, 8, 9, 10; f11reml 5, 7 (two sds), 8;
  musig2 10, 18); the smallest df at the start the lane picks is 0.0132
  (binom 1, 13 times grad_tol; f11dup 9: 0.0882)
f11 seed 46 (sd at the boundary): up from 0.00 under all three, gain 0.109587
nlexp1000 seeds 1-3 (sd inside, stop -0.61, -0.70, -0.27; log scale 5.9):
  lane up from 5.95 (gain 0), far1st up (gain 0), stop down from -10.6
  (that run ends lower, by 4.3 to 16.3, and is dropped)
```

### Retry correctness (questions 1 and 2)

- **When the -2 start is above the stop:** the start is clamped to the
  stop, and the value read there is the stop's own. That is a tie, so
  the run goes up, and the -5 retry is never tried. This is what
  happens on nlexp1000: an sd inside is sent up.
- **When the start is clamped to a bound:** it is clamped to the lower
  bound when that bound is above log(scale) - 2. Every retry then reads
  the same point. If the stop sits on the bound, that is again a tie,
  so up. If the bound is an open end, every value is non-finite, so up.
  No design here has such a bound; this is from reading the code.
- **Can a finite value at -2 mislead where -10 would have been right?**
  Not on these fits. On every real gaining stop, the value at -2 read
  the same side as the value at -10 (smallest df 0.0132 against
  `grad_tol` 1e-3).
  - The risk is a stop just above log(scale) - 2. There the -2 start
    nears the stop, and its df goes to 0.
  - It is the same failure as the clamp in finding 1.

## Findings

### 1. LOW. A retry clamped to the stop reads a tie and sends an sd inside up

`for (off in c(se_sd_far, smooth_sd_retry)) q[j] <- max(min(p[j],
log(sc) - off), lower[j])`: when `log(sc) - 2 >= p[j]`, the retry start
is the stop, `fq == f0`, and the loop breaks there with a tie.

- **Shown:** nlexp1000 seeds 1 to 3. Those fits are at their maximum,
  so nothing is lost.
- **Not shown:** a short stop that needs the run down while its scale
  sits more than 2 above it.
- **Fix (a few lines):** skip a retry whose start equals the stop.
  Where `log(sc) - off` is not below the stop, retry below the stop
  instead (`p[j] - off`). In the probe this "stop" rule gave the same
  side and gains on all 16 real stops, and the run down on nlexp1000.
- Filing it as LOW is also acceptable.

### 2. LOW. NEWS text

- **Cost sentence: correct.**
  - Median 0.49 s against 0.24 s: fix round 2's no-move set gave 0.490
    against 0.240.
  - add8, "20 to 23 s against 4.3 to 5.2 s": fix round 2's cost table
    gave 19.98 to 22.83 s on and 4.33 to 5.23 s off.
  - t2by, "3.7 to 4.8 s against 0.7 to 1.1 s": 3.65 to 4.84 s on, 0.66
    to 1.10 s off.
  - The pre-test evidence is my short review 2's: a 20 to 30 percent
    saving, and a missed gain of 0.001139, which NEWS gives as 0.0011.
- **"The side is read off the likelihood at one point":** this is now
  "at one point, or at up to three where it is not finite".
- **Line 11 of NEWS.md is 100 columns,** against the project's 80.

### Test

The new test mocks NaN for `x[j] <= far * (1 - 1e-12)`, so only at the
far start. It asserts the start is below the stop and that a run from
it gains more than `grad_tol` on seeds 5, 8 and 14. That matches the
probe's lane column. It failed for the behavioral reason on the
fix-round-2 build (the lane's `fx3-t-ssr-fx2build.txt`, 6 failures).
