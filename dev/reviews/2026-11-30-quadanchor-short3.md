# Short check 3 of lane quadanchor, fix round 3 (build fr17), 2026-11-30

This check covers the "Fix round 3" section of
`dev/quadanchor-findings.md` and the changed code. The code was compared
against my fix-round-2 copy (`dev/reviews/quadanchor-short3-files/`)
with no git commands.

- Scripts are `dev/reviews/quadanchor-short3-*`. Logs are in
  `dev/reviews/quadanchor-short3-log/`.
- Each Rscript call ran alone, through `quadanchor-short3-run.sh`, with
  at most 2 R processes at a time, under the reference BLAS.
- The lane arm used `wt-quadanchor-lib`. The base arm used rellib-r23,
  read-only.

## Verdict: SHIP

None of the five focus points shows a defect that blocks the release.
Three LOW items follow. Each is either filed already or optional.

## (a) Does the rescan restriction leave a misread end silent? Not found

- 44 new draws from the alpha stall (`quadanchor-short3-gain.R`, logs
  `gain-weak.txt` and `gain-sym.txt`):
  - WEAK's layout, true alpha 10, 30 and 100, seeds 7 to 14 (24 fits).
  - SYMSMALL's layout, true alpha 10 and 30, seeds 1 to 10 (20 fits).
- 17 fits end with |alpha| above 30. Against the exact value (method
  B), the largest reported-minus-exact gap is 6.5e-4. No fit is off by
  more than 1e-3, warned or silent.
- The rescan path ran on 6 fits, and each warns
  `frmtmb_quad_runoff`.
- The other 27 fits end at alpha -1.5 to 22, with no rule escape.

**LOW (filed by the lane).** Ends that gain but are misread do still
reach the report. In fr16 under the reference BLAS
(`sw-fr16-ref-alphax.txt`), ALPHAX k = 9 and k = 17 are not pulled.
They report 0.0198 and 0.0228 above the exact value:

- k = 9 has code 0, and its only warning is `frmtmb_quad_unsettled`.
- k = 17 also warns `frmtmb_conv_code` and `frmtmb_conv_gradient`.

Neither is silent. But if quad_settle() had called k = 9 settled, it
would have been. This is the backlog item the lane filed for ALPHAX's
5 of 63.

## (b) Does quad_keep_best() now pick a worse candidate? No change found

I ran 144 quadrature fits that never run off
(`quadanchor-short3-ident.R`, compared by `quadanchor-short3-identcmp.R`;
logs `ident-{base,lib}.txt`, `identcmp.txt`):

- Families: poisson, bernoulli, binomial(6), gaussian, negbinomial and
  Gamma(log), each with `(1 | g)`.
- Layouts: 20 groups of 5, 50 groups of 2, 8 groups of 25.
- Group sd 0, 0.05, 0.5 and 1.5, with 2 seeds each.

Result: 144 of 144 are `identical()` to base in estimates and logLik,
with the same warning classes. Total time is 55.2 s on base and 54.9 s
on the lane. No fit is more than 1.5 times slower.

Every case in this set either reaches a stationary candidate first or
picks the same one. A non-stationary candidate whose end tapes and
reads worse would still win over a correct one that does not tape.
That case is a logic risk only: I did not construct it.

## (c) The WEAK max and ALPHAX regressions are real, small, and warned

**WEAK under the reference BLAS, k = 20.**

- fr8: alpha 1830, 0.0013 below the half-normal limit.
- fr16: alpha 37451, 0.0048 below, reported 1.4e-4 above its exact
  value, warned `frmtmb_quad_runoff`.
- So the 0.0048 is a real loss on one rounding, not noise, and it is
  warned. Under both OpenBLAS builds WEAK's maximum shortfall is 0.0012.

**ALPHAX.** The estimates improved, the reported values got worse, and
every off fit is warned. Exact value at the estimate, fr8 against fr16:

| BLAS | fr8 mean | fr16 mean | fr8 min | fr16 min |
|---|---|---|---|---|
| reference | -84.9807 | -84.9762 | -85.0393 | -85.0030 |
| OpenBLAS 0.3.32 | -84.9853 | -84.9742 | -85.0393 | -84.9882 |

- Reported-minus-exact max: 0.0228 on fr16, against 0.0064 on fr8.
- The off fits are reference BLAS k = 6, 9 and 17 and OpenBLAS k = 9
  (0.3.26 is identical). Each warns: k = 9 under the reference BLAS by
  `frmtmb_quad_unsettled` only, the others by two or more classes.
- I counted 0 silent ALPHAX fits in either sweep (`sw-fr8-*-alphax`
  and `sw-fr16-*-alphax`).

## (d) Cost is confined to run-off fits; one cheap cut remains

**Fits that do not run off.** The 144 fits in (b) run at a time ratio
of 1.00.

**Skew-normal quadrature.** The density cost is the lane's measurement,
not mine: 1.69 s against 0.96 s on base. I confirmed in (e) that the
fewer-node form is exact.

**Run-off fits.** I profiled SYMSMALL with its groups copied twice, 120
rows (`quadanchor-short3-prof.R 2`, log `prof-c2.txt`). The fit took
62.9 s under Rprof:

| Part | Share or time |
|---|---|
| RTMB::MakeADFun | 81 percent |
| escape_pullback() | 18.3 s |
| check_convergence() (fit-end probes that tape rules) | 9.8 s |
| quad_settle() | 8.2 s |
| hold | about 12 s |

**The cut.** On SYMSMALL at 15 groups (`quadanchor-short3-dup.R`, log
`dup.txt`), 12 of 32 rule tapes repeat a parameter template that was
already taped. They take 6.4 s of a 26.9 s fit. Caching the tape object
by template in `tape_at()`, as `score()` already caches its values,
would cut about a quarter of a run-off fit.

**LOW, optional.** Before adopting the cache, check identity on the
sweep: callers share the object's state.

## (e) pnorm_log_tape() exactness: confirmed

I reran the review's script on fr17 (log `pnorm.txt`).

**Inside ±1000.** Identical to RTMB's pnorm on the tape: 10005 of 10005
values and first derivatives, 2000 of 2000 second derivatives.

**From the code.** The new terms are exactly 0 inside the clamp:

- `log1p(0)` is 0.
- `cap * cap - m * m` is 0 at `m = -cap`.
- `log((m + 1/m) / (-cap - 1/cap))` is log(1), because `-cap + (-1/cap)`
  and `-cap - 1/cap` round to the same double.

**Lower tail.** The value equals R's pnorm to the last digit at -1001,
-1100, -2000, -1e4 and -1e5. At -1e6 the difference is 6.1e-5, one
rounding of a value near -5e11. The first derivative matches the Mills
ratio with relative error 0.

**Upper side.** The value is 0 with derivative 0 from 999 to 1e9, and 0
at 1e200.

**Special cases.** At -1e160 the value is -Inf, and the density at an
infinite response is -Inf, as dskewnorm2() gives. At w = ±Inf the
function returns NaN, as documented.
