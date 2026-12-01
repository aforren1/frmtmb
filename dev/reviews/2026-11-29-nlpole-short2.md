# Second short check of lane nlpole, fix round 2 (2026-11-29)

Build `wt-nlpole-lib` (install 18, read only) against `rellib-r23`. The
user library loaded frmtmb and its dependencies in every run below.
Scripts and logs are `dev/reviews/nlpole-short2-*`. The round-1 script
`nlpole-short-carried.R` was rerun unedited into
`nlpole-short2-carried-{a,b}.log`. At most 2 R processes; package code
not touched.

## Verdict: FIX

The certificate is now sound under every prior I tried, and the false
carried warnings fell from 41 to 5 as the lane says. But the carried
rule misses the case it exists for when two outlying rows are involved:
7 of 7 kept fits on two adjacent outliers do not warn. In one of the 5
remaining false warnings, the lead of 0 is an artifact of the two refits
meeting at the same point.

## (1) Round-1 findings

- F1 (carried): `nlpole-short2-carried-{a,b}.log` match the lane's
  "after" column on all 13 rows. Warned on true pole models: loose60
  4 of 21 kept, dense n15 sd 1 1 of 8, every other pole design 0
  (poisson 0 of 12, was 11). One-row designs: poisson outlier 10 of 10.
  The t2 seed 11 miss is confirmed (below).
- F2 (certificate): `nlpole-short2-sepcert.R`, 48 fits. The 24 prior
  and bound fits of round 1, cauchy(0, 1) seed 804 among them, are line
  for line as on rellib-r23. Only flatfar 1, 3 and 4 (no prior, far
  start) differ: they warn `frmtmb_separation`, as they should.
- F3 (level-both ends): the lane's 20000-row runs
  (`fr2/large.txt`) answer the range I left open; I did not rerun them.

## Findings

### 1. MEDIUM: two outlying rows escape the carried warning

`nlpole-short2-carried2.R pair` (log `-pair`). Data: `c + a / (x + b)`,
gaussian, n 400, pole outside the span. Each kept fit is judged with
the package's `nl_rows_refit()` and with a thorough refit (restarts from
its own end and 3 jittered starts).

- Two adjacent rows both moved by +8 (40 sd; a double entry), seeds 7001
  to 7005: 5 of 5 kept, 0 warned.
  - Seeds 1 to 3 (gains 238, 242, 25): without the top two rows the pole
    fit trails by 107 to 131. By the package's own test they are
    carried by two rows. But the second row lies beyond the first, on
    the pole's same side, so its wall does not bound the gap, and
    `if (!all(s %in% bound)) break` stops the test.
  - Seeds 4 and 5: the pole fits one of the pair. Without that row, the
    refit moves the pole beside the other outlier and leads by 101 to
    207. The rows of largest gain are not the rows that carry the fit.
- Two adjacent rows moved +8 and -8, seeds 7101 to 7103: 2 kept, 0
  warned. Same mechanism: the pole fits one, and the refit moves to the
  other (lead 181 to 198 without the top row).
- t2 seed 11 (`-a` log): the top row (608, x 3.8952, gain 63.3) is not
  a bounding row (the bounds are rows 575 and 782; the pole is at
  3.9007). Without it the pole fit trails by 59.6, so this is a real miss.
- A single outlier at the data's edge (seeds 7202, 7203) warns
  correctly.

The bound condition does not protect against false warnings here. In
loose60 seed 513, the case it was added for, the refit alone already
says the fit is not carried (lead +0.82 without the top row, +0.39
without the top two).

Fix:
- drop the bound condition, or relax it to "within the pole's two
  neighbor gaps";
- choose the second row as the top-gain row of the refit without the
  first (the row the pole moves to), not the second-largest gain at the
  kept fit;
- rerun the 241 pole fits to confirm that no new false warning appears.

### 2. MEDIUM: a lead of 0 when the two refits meet

Dense n 15, sd 1, seed 2 (`nlpole-short2-probe15.R`, log beside it):

- The fit beaten (`fit0`) is itself a pole fit in the next gap (b
  -2.4498). Without rows 14 and 15, both refits share the piece
  (-2.5984, -1.7028) and end at the same point (b -2.168043, ll
  -14.57544). The lead is therefore -6e-14, and the rule warns "carried
  by two rows ... puts the pole beside those rows to fit them".
- The remaining 13 rows still place a pole there (at 2.17; the true
  pole is at 2.0), and the kept pole sits at 2.0012, the true location.
- Edge seed 7202 shows the same exact 0 at two rows, though r = 1 had
  already decided it.

Fix: where both refits end at one point, or the piece of `fit0` after
removal holds the kept fit's coefficient, the comparison says nothing,
so read the fit as not carried.

### 3. LOW: the refits stop short

The package and the thorough refit disagree on 4 of 12 kept
outlier-like fits, the package being low by 12 to 84 log-likelihood
units:

| fit | rows left out | package | thorough |
|---|---|---|---|
| pair-same 2 | top 1 | 185.3 | 197.6 |
| pair-same 5 | top 1 | 101.9 | 186.2 |
| pair-same 5 | top 2 | 101.5 | 187.6 |
| pair-opposite 1 | top 2 | 127.9 | 196.7 |

No decision flipped: every lead there is far from 0.01. Where the two
refits meet (finding 2) the lead sits at the threshold, so a stop short
of either refit decides the warning. Fix: restart `nlminb` once from its
own end, or pass the gradient.

### 4. LOW: the warning text

The 4 loose60 warnings (`-a` log, seeds 501, 512, 514, 518) are right
in substance. The kept pole is at 2.2051 to 2.2373, beside row 46 (x
2.23745, the hole's upper edge), not at the true x 2. Without that row
the pole fit trails by 0.18 to 2.08. But the text says "the fit with the
pole leads by -0.856": it should say "trails by 0.856" or "no longer
leads". For dense n 15, "puts the pole beside those rows to fit them" is
wrong (finding 2).

### 5. LOW, pre-existing: a runaway capped by a bound

With `set_prior("", nlpar = "a", ub = 200)` (about 50x a start of 4),
seed 2 stops at a 46.8, code 0, with SE 1.97e5 and no warning, on both
arms. The likelihood is saturated (penalized ll -0.918939 there and at
every larger a I read). The 10x to 1000x points lie outside the box, so
the certificate rightly does not claim "without end", but nothing says
the coefficient runs to its bound either. File it; it is not this
lane's change.

## (4) The ray check

- student_t(1, 0, 1) on a, starts (1, -2), (0.05, -2) and (1221,
  -2.01), seeds 801 to 804: 12 of 12 fits as on rellib-r23, with no
  certificate. Seed 4 from (1, -2) is the seed-804 case. The fits from
  (0.05, -2) that stop short keep their convergence warnings, for
  example seed 1: code 1, ray 31.85, 18.79, 6.71, 11.13.
- A bound near 50x: flat prior with `ub = 200` (see 5), and
  `normal(0, 1e4)` with `ub = 200`: 8 of 8 as on rellib-r23, with no
  certificate. The normal-prior fits rise at 2x or 10x.

## (5) Cost

`nlpole-short2-carried2.R cost`, 10 kept gap fits (dense 1 to 3,
outlier 1, 2, 4, t2 2, 3, 5, 16): `nl_pole_carried()` took 0.07 to
0.86 s, 0.17 to 0.86 of the fit's time (median 0.74). One more: pair
seed 7005 took 1.25 s of 1.44, above the lane's 0.95 s maximum.
