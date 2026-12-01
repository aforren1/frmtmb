# Short review of lane aldglobal, fix round 1

Reviewer, 2026-11-24. Final build in `wt-aldglobal-lib`, base
`rellib-r23`. Scripts and logs: `dev/reviews/aldglobal-short-*` (new),
and the first review's scripts `dev/reviews/aldglobal-review-*.R`,
rerun unchanged, with their output in `aldglobal-short-*.txt`. Read-only
on package code; nothing installed; at most 2 R processes.

## Verdict: FIX (one MEDIUM proof gap, new in this lane for sigma ~ z; the rest is SHIP)

Every HIGH finding of the first review is fixed. The early stop keeps the
proof. Finding S1 below is the one thing to fix before shipping: a fit
whose estimated quantile runs to 0 or 1, where the likelihood has no
maximum, is called the highest maximum (code 0). This is new with
`sigma ~ z`; the constant-sigma search on 0.84.0 has the same defect.
The detection gap of the valley gate (S2) has a cheap fix.

## 1. The first review's findings, on the final build

| # | first review | now | evidence |
|---|---|---|---|
| F1 HIGH | sawtooth warned outside the box | fixed: every bound case at smoothing 1 and 0.5 gives only the bound's SE clause; base's words ("a bound holds it, so the fit is a constrained optimum there") | `-short-elf1.txt`, `-short-elfbound.txt` |
| F2 HIGH | "no maximum" with a location bound | fixed: code 0, ll -3.340262, `frmtmb_ald_no_se` only (base's); the unbounded case still warns `frmtmb_separation` | `-short-cens2.txt` |
| F3 MEDIUM | scan cost 10 to 40 times | mostly fixed: in separate processes (base / first build / final, s): 1000 rows `(1+x|g1)+(1|g2)` h 0.25: 0.22 / 9.53 / 1.36; 5000 rows the same: 2.90 / 28.64 / 6.81; 5000 rows `(1|g1)+(1|g2)`: 1.25 / 13.44 / 3.22; the elf bootstrap 1.45 / 4.34 / 1.46. Final/base 1.6 to 6.2 times across processes (the lane's in-process 0.15 to 2.10 times the fit is consistent with that) | `-short-elf23.txt` |
| F4 MEDIUM | ALD bootstrap and cap | message fixed ("reached its work cap before it settled", 12 of 12 at lowered caps, and 20000 rows: 2501 LPs, work 5.00e7, 46.8 s, local); cost open: bootstrap 25.30 s against base 0.99 (lane 21.70; machine load), filed MEDIUM by the lane | `-short-cap.txt`, `-short-elf23.txt` |
| F5 MEDIUM | 1-D held gain | fixed: with `free =` the review's case passes at delta 0.005 (true gain 0.5 x tol), and is refused at 0.01 (1.9 x tol), 0.02 (7.7 x), 0.05 (48 x); the outward-gradient case passes | `-short-held.txt` |
| F6 LOW | units of z | fixed: scaled 20 of 20 global, largest gap 3.5e-11 | `-short-scale-fixed.txt` |
| F7 LOW | "did not settle" for no maximum | fixed: tiny5 8 of 10 local fits say "the likelihood has no maximum: the location fits every row on one side ..."; 2 fail the local proof | same |
| F8 LOW | proved higher point left behind | message now gives the gap; see item 5 for what that point is | `-short-heavy3.txt` |
| F9 LOW | kinkre unconditional | fixed: the 1e-9 columns get the generic "the data do not determine them" | `-short-kinkre.txt` |
| F10 LOW | test pins one path; code 0 | fixed: warned fits have code 1 (`-short-announce-lane.txt`); the tooth fit warned on 45 of 45 perturbations (2e-15, 1e-13, 1e-11) | `-short-tooth.txt` |

The independent reference, rerun on the final build: no proved fit below
it. Fixed quantile 300 fits (15 designs x 20), largest gap among global
9.6e-11; estimated quantile 60 fits (baseE, binE, heavyE, mixE, tinyE x
12), largest 5.3e-11 (`-short-scale-fixed.txt`, `-short-scale-est.txt`);
the summary lines equal the lane's `fr1-*` lines.

## 2. The early stop (ald_scale_coarse = 1): still a proof

The bound it stops on, `lower = min(c(lbs, best$logS - ltol))` in
`ald_scale_search()`, is a valid lower bound on log M(p): each box's
bound is valid on its box, and beyond the far ends the tail LPs were at
least the best value then less ltol, and the best only falls. The
quantile search reads `S_lo = exp(min(lower, logS - tin / W))` in its
chords, which is a lower bound of the concave M, so the chord bounds stay
valid. The value of an early-stopped point uses the best S found there,
an achieved point. So the proof is unchanged in kind.

Tried to break it (`aldglobal-short-coarse.R`, `-short-coarse.txt`):
designs with a profile in p that has maxima far apart, sigma ~ z, seeds
1:8, each against the reference, each also refitted with the early stop
off (`ald_scale_coarse = Inf` in session), and each with a quantile box
away from the fit's quantile:

    bimod     n 8 | global 8 | proved-below-ref 0 | max gap 2.3e-11 | max |coarse - no-stop| 3.4e-13
    gap       n 8 | global 8 | proved-below-ref 0 | max gap 7.0e-12 | 0
    boxes     n 32 | global 32 | proved-below-ref 0 | max gap 4.2e-11

LPs with the early stop 876 to 1745, without 1810 to 2367 on bimod.
skewR and skewL (errors `+-rexp^2`) fail the local proof on all 16 fits
(the quantile runs to 1e-5 to 0.001 or 0.999 to 1, "curvature ... not
positive definite"), 0.14 to 0.25 below the reference, warned
(conv_code, conv_gradient): the same on base (`-short-skew-*.txt`), so
not this round's.

## 3. The valley gate, on my seeds

`aldglobal-short-elfcount.R` (`-short-elfcount.txt`): the lane's
designs (g4, g10, g2, al4 at 0.5, g4 at 0.9), seeds 20270000 + 1..10,
"short" a point of either reference profile above the fit by more than
1e-3, plus an emulation of the first build's scan (held line -1.5..1.5
by 0.025; the 4 re-optimized points when the held line found nothing):

    h 0.10: n 50 | short 16 | silent short (final) 7 | warned 9 (not short 0) | old scan found 13 | old found, final silent, short > 0.1: 3
    h 0.25: n 50 | short 7  | silent short (final) 2 | warned 6 (not short 1) | old scan found 7  | old found, final silent, short > 0.1: 1
    h 0.50: n 50 | short 2  | silent short (final) 2 | warned 0 | old scan found 0
    h 1.00: n 50 | short 0  | silent short (final) 0 | warned 0 | old scan found 0

The lane's own seeds on the final build (`dev/aldglobal-elfcount2.R
lane`, `-short-elfcount2-lane.txt`): silent short 3, 1, 1, 0; warned
7, 2, 0, 0; no false warning. This confirms the lane's counts to the
digit. On my seeds the gap is larger: 7, 2, 2, 0 silent short. The first
build's scan, emulated, would have left 4, 1, 2, 0 silent (it found 13
and 7 at smoothing 0.1 and 0.25). At smoothing 0.25 one fit warned that
neither reference profile shows short (g4 q0.9 s7): the scan's own
point is higher (held +0.2308), so the warning is still a proof.

## Findings

### S1. MEDIUM: an estimated quantile that runs to 0 or 1 is called the highest maximum where the likelihood has none

`aldglobal-short-pend.R lane 1:40` (`-short-pend.txt`) and `base`
(`-short-pend-base.txt`). 9 rows (design tinyE). The fit's quantile ends
at 1.2e-8 or 1 - 2e-8, code 0, "the highest maximum", and the profile is
still rising toward that end:

    scale s23 code 0 global TRUE quantile 0.0000000121 ll -5.30097622
       profile at p 1e-3, 1e-6, 1e-9: -5.30998051 -5.30098501 -5.30097602
    scale s24 code 0 global TRUE quantile 0.9999999794 ll 0.67396328
       profile at 1-1e-3, 1-1e-6, 1-1e-9: 0.66495915 0.67395465 0.67396360
    SUMMARY scale: n 40 | global 31 | with quantile within 1e-3 of an end 2 | profile still rising 2
    SUMMARY const: n 40 | global 11 | with quantile within 1e-3 of an end 7 | profile still rising 7

On base the two sigma ~ z fits are local (`frmtmb_ald_local`; s24 at
quantile 0.72). The 7 constant-sigma fits are global on base too: that
part is 0.84.0's. The value is within tol of the supremum, so the bound
the search proves is true. But the supremum is not attained: there is no
maximum, and the quantile estimate is degenerate. The final build says
exactly that for tinyE seed 3 ("higher ... at quantile 1, toward the end
of its range, where it need not have a maximum"), where the fit stopped
inside. It says nothing when the fit is already at the end.

Fix: in `ald_case_search()` (or `ald_polish()`), when the proved top
point's quantile lies in the end interval ([0, first point] or [last
point, 1]) and the profile still rises toward the end, say "no maximum
toward quantile 0 (or 1)" with code 1 (or the separation class). That
covers both the scale and the constant-sigma searches. File the
constant-sigma part under 0.84.0's item if this lane does not fix it.

### S2. MEDIUM (cheap fix): the valley gate drops 4 fits on my seeds that the first build warned, each short by 0.09 to 0.39

The five fits the first build's emulation found and the final build
leaves silent, with the re-optimized gains at offsets -1, -0.5, +0.5,
+1 (`-short-elfcount.txt`):

    h 0.10 g2  q0.5 s6 : +0.017 +0.386 -4.178 -6.914   (reference gap 0.386)
    h 0.10 al4 q0.5 s2 : -2.810 -2.148 +0.125 -2.644   (0.125)
    h 0.10 al4 q0.5 s3 : +0.009 +0.098 -1.201 -4.512   (0.098)
    h 0.10 g4  q0.9 s9 : +0.265 +0.094 -2.282 -10.665  (0.265)
    h 0.25 g2  q0.5 s4 : -4.048 -2.020 +0.300 +0.055   (0.300)

In all five the held line found nothing (the old held line too, gain
+0.0000), and the valley gate stopped the re-optimizations. Every one is
caught by the re-optimization at -0.5 or +0.5 (gains 0.386, 0.125, 0.098,
0.094, 0.300). The cheap test: run the two re-optimizations at +-0.5
always, and gate only +-1 on the valley. On my seeds that takes silent
short from 7, 2, 2, 0 to 3, 1, 2, 0 at smoothing 0.1, 0.25, 0.5, 1. It
costs 2 nlminb runs per group sd (the 4 cost 0.09 to 0.55 s on these
fits, so about half that). The other 6 silent short fits are found only
at the reference's off-grid offsets (+-0.25, +-0.75, +-1.25), and the
first build missed them too.

### S3. LOW: heavyE seed 3's "0.291 higher" point is real only in exact arithmetic

`aldglobal-short-heavy3.R` (`-short-heavy3.txt`), `-short-regress.txt`.
The search's point is at p 0.506198, g 0.275991, value -243.79327, and
the lane's LP there gives that value. Its two basis rows carry the
largest weight (z = -133.4, g z about -36.8). Every other row has
weight 1e-14 or less, so the normalized S is 8.28e-15. S from the
vertex's residuals (basis rows exactly 0) is 8.2759e-15. At the same b
with the basis rows' rounded residuals it is 8.3582e-15, and quantreg
gives 8.3040e-15. The 1 percent spread is W x 0.01, about 2 in
log-likelihood. So my reference cannot see this point (the reference's
limit, as the lane says), and the lane's value is the exact-arithmetic
one. But sigma on the two dominant rows there is about 0.31 x e^-36.8,
about 3e-17, below the rounding of their residuals. No floating-point
fit can reach the point, and the restart cannot either. It is not a
regression: the first build had the same fit (ll -244.08436609, local).
Fix: say that the higher point puts sigma below the rounding of the
residuals on some rows (a spike), not that "the run from it did not
settle".

### S4. LOW (not a regression): tinyE seed 3 has no maximum, and the first build's "global" was wrong

`aldglobal-short-tiny3.R` (`-short-tiny3.txt`). The profile rises toward
p = 1 at every scale: -11.0855 at 1 - 1e-2, -10.99599663 at 1 - 1e-4,
-10.99509668 at 1 - 1e-8, -10.99509659 at 1 - 1e-10. The first build's
global fit (-10.99509668) was the optimizer run out to p = 1 - 1e-8
(finding S1's case). The final build's local verdict ("toward the end of
its range, where it need not have a maximum") is the right one. The
lane's findings call it a regression from the far-end change; it is a
correction.

### S5. LOW: nonlinear fits

`frm()` returns `nl_fit_probed()`'s fit for a model with a nonlinear
body, and that can be an unannounced refit (a sign probe's, a saddle
restart's; R/fit.R near line 1148). A quantile_elf() model with a
nonlinear body and a group term can then skip the scan. Not measured.

## The other items

- 4, announce_start (`aldglobal-short-announce.R`, lane and base):
  `update(fit, data = )`, `update(fit, newdata = )`, `update(fit)`,
  `update(fit, formula. = ~ .)` and both imputations of
  `frm_multiple()` run the scan (code 1, `elf_scan`, the warning). Base
  gives code 0 and no warning on all of them. `refit()` does not run it,
  by design.
- 6, check_convergence(): the new condition is
  `!identical(fit$opt$elf_scan$code, 0L)`, and `elf_scan` is set only by
  `elf_sawtooth_mark()`. It skips the generic code warning only where
  the scan itself turned the code from 0 to 1. Gaussian `(1|g)`,
  quantile_elf without a group term, and quantile_elf `(1|g)` stopped by
  `iter.max = 3` all keep `conv_code` and `conv_gradient` on the lane, as
  on base. The last also gets the sawtooth warning, beside them.
- 7, bootstrap: confirmed, 25.30 s against base 0.99 s (1000 rows,
  `sigma ~ z`, quantile estimated, nsim 20).
