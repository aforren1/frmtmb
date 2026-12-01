# Short review 2 of lane smoothsd, fix round 2 (2026-11-30)

Scope: "Fix round 2" of `dev/smoothsd-findings.md`, `smooth_sd_start()`
and `smooth_sd_refit()` in `R/fit-smooth-sd.R`, `se_sd_scale()` in
`R/se-check.R`. Scripts and logs: `dev/reviews/smoothsd-short2-*` (the
`.log` and `.txt` files are gitignored by `dev/.gitignore`). Lane library
only; at most 2 R processes; each Rscript ran alone in its shell
command, through `env -C <worktree>`. Every file is in `dev/reviews/`.

Breach to record: to check the aldglobal overlap I ran
`git show HEAD:R/fit.R` (read-only) and `git merge-file` on copies in
`dev/reviews/` (`smoothsd-short2-{base,merge,ald}-fit.R.txt`). Neither
touches the repository, but both are git commands, and this round's
rules said no git operations.

## Verdict: SHIP

The direction rule does what it claims on every design I ran: 380 smooth
sds, 0 runs sent the wrong way, 0 non-finite starts, and the gap between
the two sides is wide. The two findings are LOW, and neither is a wrong
fit on real data.

## Findings

### 1. LOW. A non-finite value at the run-down start sends the run up, and a 5923-type stop then stays short

`smooth_sd_start()` treats a non-finite objective at the run-down start
like a tie, and runs up. None of the 380 sds gave one. Forced, by
handing `smooth_sd_start()` an objective that returns NaN on the real
stops (`smoothsd-short2-nonfinite.R`, `-nonfinite.log`):

```
f11 seed  5 (log sd -0.402): NaN -> up from 0.00: gain 0         | down from -2: 0.532335 | down from -5: 0.532335
f11 seed  8 (log sd -0.799): NaN -> up from 0.00: gain 0         | down from -2: 0.141838 | down from -5: 0.141838
f11 seed 14 (log sd  0.259): NaN -> up from 10.26: gain 0        | down from -2: 0.589451 | down from -5: 0.589451
f11 seed 46 (log sd -9.903): NaN -> up from 0.00: gain 0.109587  | down from -2: 0.109587 | down from -5: 0
```

So if the inner solve ever fails at the extreme start (log(scale) -
10), a stop inside below a maximum at zero is left short in silence,
while a run down from a nearer start would reach it. Fix (cheap): on a
non-finite value, try the run down from `log(scale) - 2` (one more
evaluation) before going up. Or file it as LOW; nothing real shows it.

### 2. LOW (filed here, with numbers). No cheap pre-test skips a run safely

The coordinator asked whether a pre-test could skip the
re-optimization when its start is already at the maximum.
`smoothsd-short2-pretest.R` (`-pretest.log`) ran each of the rule's
runs on add8 seed 2, t2by seed 3, f11 seeds 5 and 46, smre seed 20 and
f11reml seeds 2 and 3. Each run was made twice: in full, and loose
(`rel.tol = 1e-4`, finished in full only when it gains).

- **The held objective does not separate the runs.** "Held" is the
  objective at the start, with the rest fixed, minus the stop's.
  - The 4 runs up that gain start 0.78 to 1.33 above the stop.
  - The runs up that do not gain start 0.04 to 0.34 above it (t2by) and
    2.1 to 4.5 above it (add8).
  - No threshold keeps the first group and skips the second.
- **A loose pre-run saves little and loses a gain.**
  - On add8, where 6 of the 8 runs end back at the stop, a run takes
    1.69 to 1.88 s in full and 1.18 to 1.44 s loose, a saving of 20 to
    30 percent.
  - The first evaluations at the moved sd dominate: 2 loose iterations
    take 1.3 s, and 71 to 77 full ones take 1.8 s.
  - The loose run misses f11reml seed 3's gain: full 0.001139, loose
    -0.0147.
- **Conclusion:** with these pre-tests, the one re-optimization per
  smooth sd cannot be skipped. The 4 to 5 times slowdown on add8 is the
  cost that was accepted, one run per sd.

## Checks

### Is the run sent the right way, and can the tie skip a gain?

`smoothsd-short2-dirs.R` (`-dirs-f11.log`, `-dirs-p1.log`,
`-dirs-p2.log`) ran 13 designs:

- f11 seeds 1 to 40 and 46;
- smre 1 to 20, musig2 1 to 20;
- concur, f11reml, add4, binom, byfac, t2lin, f11dup, hetsig and pois2,
  1 to 10 each;
- `y ~ exp(B)` at y * 1000, 1 to 5.

For each smooth sd of the stop the refit is handed, it reads the rule's
df and runs from BOTH starts.

```
sds 380: rule down 154, rule up 226
|df| of the runs up: at most 6.4e-6; |df| of the runs down: at least 0.0037
sds where the rule's run gains <= grad_tol and the other run gains more: 0
non-finite df: 0
gains found: 22 (each by the rule's run)
```

The closest margin is binom seed 1 theta 1: df 0.0037, 3.7 times
`grad_tol`, gain down 0.0016. On musig2 seed 10 and f11reml seed 7 both
directions gain the same. I found no case where the tie sends a short
fit the wrong way or skips a reachable gain.

### The cases of my first short check

- **Nonlinear body `y ~ exp(B)`, B ~ s(x1) + s(x2), at y * 1000**
  (`nlexp1000`, 5 seeds). The sds inside run down (df 167 to 300), the
  sds at the boundary run up (df 0), and no gain is missed.
- **Its run up** starts at log(scale) = 6.0, a scale that is still
  guessed. From a caller start with both log sds at -12
  (`smoothsd-short2-upreach.R`, `-upreach.log`, seeds 1 to 4, y * 1
  and y * 1000), the stops are 4.38 to 16.30 short. A run up from
  log(scale), from 0 and from -1 gains the same (3.55 to 16.30), and the
  lane's fit ends at the reference (gap within 1e-6) at both units.
- **Mixtures:** the direction no longer reads the scale, and
  `se_sd_scale()` reads `sigma<k>` for `mu<k>`. I did not rerun them
  here; the lane's direction test runs at y * 1 and y * 1e-4.
- **Poisson, identity link:** the direction is read off the likelihood.
  Its run up still starts at sd 1 in count units, against a residual sd
  near 32 at mean 1000. That start's reach was not measured (no short
  stop of that kind was built).

### The cache reset and aldglobal's `elf_scanned`

I merged this lane's R/fit.R with aldglobal's, on copies, with 0
conflicts. In the merged `fit_assembled()`, every cache reset comes
before `fit$cache$bounds` (line 2064) and before the mark
`fit$cache$elf_scanned <- TRUE` (line 2086), set right after
`elf_sawtooth_mark()` (line 2085). The resets are this lane's (line
1994), the quadrature restart's (1971), `sd_up_escape()`'s (2010), the
mixture starts' (2030) and `ald_polish()`'s (2053). So no reset erases
the mark, and `elf_scan_late()` reads it as set. I agree with the
aldglobal reviewer.
