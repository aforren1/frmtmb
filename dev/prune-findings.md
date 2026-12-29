# The pruning round (R3), 2026-12-29

Question: which of 11 special fit paths can go, now that the start check
runs on tier-T3 fits (design-certification.md, "Round R3")? Rule: a path
whose switch-off loses a maximum, an honest message or a fit stays.

Result: one path goes, `optimizer_from_best()`. The other ten stay, and so
does every part of the exact gp() start code. Build measured:
`rellib-r32` (0.90.0). Paths were switched off in the loaded namespace
(`dev/prune-lib.R`), off against on for the same model.

## Verdicts

| Path | Verdict | Evidence |
|---|---|---|
| gp_start_scan | stays | off, `gp(x, by = f)` stops 65.4 short on the defaults (test-gp-by.R) |
| gp_second_descent | stays | off, 9 of 221 generated gp() fits stop short, worst 19.3, all silent (`dev/prune-gp.R`) |
| autoscale_starts | stays | off, 49 of 240 slope designs stop short, worst 35.2, mostly silent (`dev/prune-slope-sweep.R`) |
| open_end_rescue | stays | off, valid models with an open-ended prior are refused, and a start on the end stays at an infinite objective |
| nl_fit_off_saddle | stays | off, a cumulative body under `quadrature = TRUE` stops 2.64 short (`dev/prune-noprobe.R`) |
| natural_finish | stays | off, d-slope-prior k5 is 1.23 short, and 87 of 123 polynomial fits report code 1 at the maximum |
| elf_scan_late | stays | off, a refit is not scanned (test-families-quantile.R) |
| fit_recovery_starts | stays | off, brms's fit2 model stops with an error, 16 of 16 variants (`dev/prune-fit2.R`) |
| nonfinite_not_converged | stays | off, a caller's own optimizer started on a bound returns code 0 at an infinite objective, still warned (`dev/prune-userbox.R`) |
| gev_xi_slope | stays | off, a true maximum at xi = -0.999092 is told that the edge stopped it |
| optimizer_from_best | goes | see below |

Parts of the gp() start code, each off alone: 336 generated models
(`dev/prune-gp.R`) and the 51 test files that use gp()
(`dev/prune-tests.sh`, "starts").

| Part | Acted | Short | Worst |
|---|---|---|---|
| second descent | 221 | 9 | 19.3 |
| working response | 192 | 12 | 14.6 |
| unit scan | 192 | 5 | 14.6 |
| marginal alternatives | 204 | 1 | 14.6 |
| body start | 24 | 3 | 10.4 |
| relinearization | 52 | 3 | 10.4 |
| AR marginal | 24 | 6 | 3.9 |
| exact marginal | 120 | 8 | 3.9 |
| joint sweep | 13 | 1 | 0.41 |
| marginal polish | 288 | 1 | 0.18 |
| profile start | 48 | 0 | 23.6 in test-gp-start.R |
| mean relinearization | tests only | 3 files | 23.6, 6.6 on a refit(), 1.6 in test-gp-field.R |
| approximate-field relinearization | tests only | 1 file | 0.94 in test-gp-field.R |

## optimizer_from_best()

It ran the optimizer once more from the best point reached after the
optimizer raised. Off against on:

- 91 generated models where it acted (48 fuzz, 40 Hill curves, 3 with more
  than one body): the same fit on all 91. With the start check off it acts
  on 0 of 1,200 fuzz models, so on the defaults it served the check's own
  starts. The Hill curves reach it from nl_sign_probe().
- 480 fits from a poor `start` (`dev/prune-badstart.R`): it ran on 79. 37
  end at the same fit without it, and 42 fail with and without it.
- The failures it was written for (dev/fuzz-findings.md R4): neither it nor
  fit_recovery_starts() runs on 96 fits at and near their seeds
  (`dev/prune-recov.R`).

Limit: every run is on Windows with R's own BLAS. One failure of this kind
was recorded only under OpenBLAS (fuzz seed 20379118); a failed restart is
still caught there, by the restart's own handler.

## What misled the measurement

1. The corpus alone called all 11 paths nearly free (6 of 458 draws worse).
   It had no gp() by-terms at three levels, no outlier or zero-block slope
   column, no start on an open end and no field in a nonlinear body.
2. The generated sweeps (2,880 models) then called four paths free. Three
   were not: the models each path was written for were in its commit
   message, its comment or its findings file, and not in the sweep. Replay
   a path's own design case before a verdict.
3. Two of those three had no test: the suite passed with them off. Tests
   added: test-nl.R (a placed slope), test-family-fitend.R (the GEV
   maximum), test-nl-family.R (a saddle under quadrature).

Eight controls were added to the corpus: c-slope-outlier-dose,
c-slope-zeroblock-year, c-map-openend-start0, c-nl-placed-slope,
c-gev-near-edge, c-gp-by3-gau, c-gp-sigz-step, c-gp-nlbody. All 40 draws
(5 each) are at the maximum. The quadrature saddle is a test and not a
case: its reference does not settle (the two multi-starts differ by 3.14).
