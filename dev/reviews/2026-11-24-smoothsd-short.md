# Short review of lane smoothsd, fix round 1 (2026-11-24)

Scope: the "Fix round 1" section of `dev/smoothsd-findings.md` and the
changed code (`se_sd_scale()`, `se_sd_on_y_scale()`, `smooth_sd_refit()`,
the `fit_assembled()` hunk, `frmtmb_control(smooth_sd_refit = )`).
Scripts and logs: `dev/reviews/smoothsd-short-*` (new), and the first
review's `dev/reviews/smoothsd-review-*.R` scripts rerun unchanged on the
lane build into `smoothsd-short-*.log`. Every file of this review is
under `dev/reviews/`. At most 2 R processes; the largest peak working
set seen was 1.9 GB (f11n1e4).

Status: DONE.

## Verdict: FIX (small)

F1, F2 and F4 are fixed, the option does what its docs say, and the run
up is real and cheap to accept. One thing is left: the direction of the
one run per sd is still chosen by `se_sd_scale()`, and that scale is
still wrong for nonlinear parameters off y's scale and for mixtures
(finding 1), where the NEWS sentence on the scale is also untrue.

## Findings

### 1. MEDIUM. The scale is still wrong for a nonlinear parameter off y's scale and for a mixture's locations; the run then goes the wrong way

`se_sd_on_y_scale()` counts as "on y's scale" every dpar in the
response's `primary_dpars` whose link is identity. For a nonlinear
location body `primary_dpars` is the nonlinear parameters the body
reaches (`R/parse.R`, `primary_dpars <- ...nl_reachable_pars()`), each on
the identity link, whatever its units. For a mixture the location is
counted correctly, but the sigma lookup reads `dp[["sigma"]]`, and a
mixture's are `sigma1`, `sigma2`, so it reads 1.

`smoothsd-short-scale.R` / `-scale2.R` (`-scale.log`, `-scale2.log`),
y times c, one fit each:

```
spelling                        c      scale     log sd   run
gaussian(log), mu ~ s(x)        1      1          0.196   down
nl y ~ exp(B), B ~ s(x)         1      0.5116     0.196   down
gaussian(log), mu ~ s(x)        1000   1          0.415   down
nl y ~ exp(B), B ~ s(x)         1000   496.8      0.415   up
nl y ~ A * exp(B * z), B ~ s(x) 1000   693        0.886   up
mixture, mu1 ~ s(x)             1      1          1.146   down
mixture, mu1 ~ s(x)             1000   1          8.110   down
mixture, mu1 ~ s(x)             0.001  1         -4.247   down
poisson(identity), mean 1000    1      1          5.635   down
```

The first four rows are one model in two spellings on the same data:
the same log sd 0.415 gets the run down as gaussian(log) and the run up
as the nonlinear body. B is on the log scale; its sd does not change
with y's units, and the scale read for it moves by c. In the mixture the
smooth's log sd moves with log(c) (1.146 to 8.110 to -4.247) and the
scale stays 1, so at c = 1e-4 (log sd about -6.55, below the line at
-4.6) an sd inside gets the run up. Poisson on the identity link reads 1
against a residual sd near 32.

Each sd gets ONE run, in the direction the line picks, so a wrong
side means the run that could reach the maximum is never made: a stop
inside below a maximum at zero (5923) on B at large y, or a stop at zero
below a maximum inside (seed 46) in a mixture at large y. No wrong fit
was built: `smoothsd-short-nlsearch.R` (the two spellings, log-scale
mean from gamSim 6, seeds 1:30 at c = 1 and c = 1000;
`-nlsearch-c1.log`, `-nlsearch-c1000.log`) found 0 short fits of 120
(60 per spelling), every fit at its own reference, and each nonlinear
fit at the gaussian(log) fit's log-likelihood. Two nonlinear fits at
c = 1000 (seeds 21 and 27) were rescued by a kept run, gains 388.3 and
408.6. Their stops were far short for another reason, and the run
reached the maximum from the wrong side's start anyway. The fit time
of the two spellings (`smoothsd-short-nltime.R 1:3 1000`,
`-nltime.log`): gaussian(log) 0.26 to 0.96 s off and 0.46 to 0.61 s on;
the nonlinear body 4.2 to 5.2 s off and 4.3 to 5.5 s on.

The NEWS bullet ("the residual sd only for a term in the response's
location predictor on the identity link, and 1 on the term's own
predictor scale for any other") is untrue for these two cases.

Fix: choose the direction without the scale. Evaluate the objective at
the run-down start (one evaluation, the one the run down makes first):
where it is within `grad_tol` of the stop, the sd is already where the
likelihood is flat in it, so run up; else run down. That is a fact of
the fit, not of the units. Keep `se_sd_scale()` only for the starts,
and read `sigma<k>` for a mixture's component `mu<k>`. Correct the NEWS
sentence. If the coordinator prefers, file this (MEDIUM, no wrong fit
built) and ship; I recommend the fix, which is a few lines.

### 2. LOW (agree). `sd_up_escape()`'s kept path still skips the end checks

Unchanged, and still not constructed (it needs a prior with an
infinite-density bound beside a variance component). LOW is right; I
did not build a wrong result.

## Checks

### F1, F2, F4 against my own scripts

- F1, y * 100 (`smoothsd-review-repro.R "c(5,8,14,11)" 100`,
  `-short-repro-y100.log`): seeds 5, 8, 14 gap -0.000000 against the
  many-start reference (refit gains 0.532335, 0.141838, 0.589451); seed
  11 untouched. y * 10 (`-short-repro-y10.log`): the same three gains,
  every gap -0.000000. First build: -0.532335, -0.141838, -0.589451.
  FIXED.
- F2, f11 seed 46 (`smoothsd-review-s46.R`, `-short-s46.log`): ll
  -597.492207, the reference (first build -0.109587 short), refit
  0.1095869. smre seed 20 (`smoothsd-review-designs.R smre 20`,
  `-short-smre20.log`): gap -0.000000, refit 0.092167 (first build
  -0.092167). musig2 seeds 10 and 18 (`-short-musig2.log`): gap
  -0.000000. FIXED.
- F4: `check_map_unbounded()` and `nonfinite_not_converged()` now run on
  the kept run before `newton_polish()` (R/fit.R, the lane's hunk).
  FIXED by reading; no case built (as in the first review).

### The run up (question 3)

- f11reml seeds 2 and 3 (`smoothsd-short-checks.R` part A,
  `-short-checks.log`), minus the REML objective: raw stop (refit and
  `sd_up_escape()` both mocked off) -587.5946844626 and -571.3050435717;
  refit on -587.5812864540 and -571.3039044360; refit off (then
  `sd_up_escape()` acts) -587.5812864540 and -571.3039044366; many-start
  REML reference -587.5812862769 and -571.3039043690. The reach is real:
  the raw stop is 0.0134 and 0.00114 short; both routes end at the same
  point (1.4e-11, 5.6e-10) and within 1.8e-7 and 6.7e-8 of the
  reference.
- A fit at its maximum cannot move: a run is kept only when it gains
  more than `grad_tol` in the objective the fit maximizes. A kept run
  cannot be worse; a kept run with a nonzero code keeps its convergence
  warning, and now goes through `check_map_unbounded()` and
  `nonfinite_not_converged()`. I found no move that leaves a fit lower.

### Cost (question 4)

`smoothsd-review-cost.R` (`-short-cost-add8.log`,
`-short-cost-f11n1e4.log`), refit off and on in one process, 2 seeds:

```
add8     seed 1 off  6.92 on 26.17 s (in the refit 19.87)
add8     seed 2 off  5.69 on 26.34 s (in the refit 20.79)
f11n1e4  seed 1 off 19.93 on 35.00 s (in the refit 17.66)
f11n1e4  seed 2 off 16.21 on 32.60 s (in the refit 17.39)
```

Confirmed (my "off" times run higher than the lane's: the two probes
shared the machine). `smoothsd-short-prof.R add8 2`
(`-short-prof-add8.log`): 8 runs for 8 smooth sds. The fit's own run
took 72 iterations, 93 evaluations, 4.38 s. The run down took 3
iterations, 1.94 s. The seven runs up took 71 to 77 iterations, 91 to
113 evaluations, 2.00 to 2.66 s each, and six of them ended back at the
stop's objective 729.0078. That is one re-optimization per smooth sd,
each 0.45 to 0.6 of the fit's own time because the inner modes start
warm. This is the "about one fit per smooth sd" the user accepted, not
more; add8 pays it eight times.

Starting nearer the boundary (`smoothsd-short-upstart.R`,
`-short-upstart.log`, a run from log(scale) + off):

```
case        off:  0      -0.5   -1     -1.5   -2     -3
f11 46            gain   gain   gain   gain   gain   lost
smre 20           gain   lost   lost   lost   lost   lost
f11reml 2, 3      at the max already (sd_up_escape() acted); no gain from any start
```

f11 46 gains 0.109587 down to off -2 and nothing at -3; smre 20 gains
0.092167 only at off 0. Run times 0.03 to 0.25 s with no trend in
`off`. So a start nearer the boundary loses reach (smre 20 at -0.5) and
saves no time on these designs: keep log(scale).

### smooth_sd_refit = FALSE (question 5)

`smoothsd-short-checks.R` part B: on f11 seed 5, f11 seed 46, f11reml
seed 2, f11 seed 5 at y * 100, smre seed 20 and musig2 seed 10, FALSE
is identical to the fit with `smooth_sd_refit()` mocked off (`opt$par`,
objective, estimates, SEs, warning texts). FALSE is short of TRUE by
0.5323, 0.1096, 1.4e-11, 0.5323, 0.09217 and 1.124. On f11reml seed 2
FALSE equals TRUE to 1.4e-11, because `sd_up_escape()` still acts, as
the docs say. `refit()` of a FALSE fit keeps FALSE. The `@param` text
and the NEWS bullet for the option are true as far as checked.
